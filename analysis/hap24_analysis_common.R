# Shared cohort, descriptive table and regression routines for the HAP manuscript.

analysis_paths <- function(script) {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- paste("Usage: Rscript", script, "<raw-extract.dta> <new-output-directory>")
  if (length(args) == 1L && args == "--help") {
    cat(usage, "\n")
    quit(save = "no")
  }
  if (length(args) != 2L) stop(usage, call. = FALSE)
  for (package in c("haven", "survey")) {
    if (!requireNamespace(package, quietly = TRUE))
      stop("Install the R package '", package, "' before running this analysis.", call. = FALSE)
  }
  if (!file.exists(args[1])) stop("Raw extract not found: ", args[1], call. = FALSE)
  if (file.exists(args[2])) stop("Output directory already exists: ", args[2], call. = FALSE)
  list(input = args[1], output = args[2])
}

load_cohorts <- function(path) {
  raw <- as.data.frame(haven::zap_labels(haven::read_dta(path)))
  columns <- c("site", "sex", "age", "hseid", "year", "curinsk", "indsmoke", "yrinsmok",
               "hrinsmok", "educat", "occupation", "hosmoke", "vented", "BMIgroup",
               "asthma", "hypertension", "remdbp", "diabp", "falung", "molung",
               "alcohol", "pacat", "mobp", "fabp", "resmoke")
  missing <- setdiff(columns, names(raw))
  if (length(missing)) stop("Missing raw variables: ", paste(missing, collapse = ", "))
  women <- subset(raw, sex == 1 & site %in% c(1, 2))[, columns]
  education <- c(`0` = 0, `1` = 0, `2` = 1, `3` = 1, `4` = 1, `5` = 2, `6` = 3)
  women$edu <- unname(education[as.character(women$educat)])
  women$hypertension_measured <- women$hypertension
  medication <- women$remdbp
  positive <- women$hypertension_measured %in% 1 | medication %in% 1
  negative <- women$hypertension_measured %in% 0 &
    (medication %in% 0 | (is.na(medication) & women$diabp %in% 0))
  women$hypertension <- ifelse(positive, 1L, ifelse(negative, 0L, NA_integer_))
  adults <- subset(women, age >= 18)
  current <- subset(adults, curinsk %in% c(0, 1))

  # Preserve the recorded history coding and the published exclusion rules.
  adults$yrinsmok[adults$yrinsmok %in% 999] <- NA
  adults$hrinsmok[adults$hrinsmok %in% 99] <- NA
  after_age_rule <- subset(adults, is.na(yrinsmok) | age - yrinsmok >= 12)
  after_hours_rule <- subset(after_age_rule, hrinsmok <= 12)
  after_hours_rule$expoindexstd <- with(after_hours_rule, yrinsmok * hrinsmok / 100)
  after_hours_rule$expoindexstd[after_hours_rule$indsmoke %in% 0] <- 0
  cumulative <- subset(after_hours_rule, !is.na(expoindexstd))
  if (!nrow(current) || nrow(cumulative) < 3L) stop("Too few records to construct the analysis cohorts.")
  values <- sort(cumulative$expoindexstd)
  cutoffs <- values[floor(length(values) * c(1, 2) / 3) + 1L]
  if (anyDuplicated(cutoffs)) stop("The cumulative data do not have two distinct tertile cutoffs.")
  # Values equal to a cutoff enter the higher tertile, keeping ties together.
  cumulative$hapcat_std <- findInterval(cumulative$expoindexstd, cutoffs)

  flow <- lapply(list(women_in_extract = women, adult_women = adults, current_use = current,
                      current_exposed = subset(current, curinsk == 1),
                      current_unexposed = subset(current, curinsk == 0),
                      current_yes_history_no = subset(current, curinsk == 1 & indsmoke %in% 0),
                      after_cooking_age_rule = after_age_rule, after_cooking_hours_rule = after_hours_rule,
                      cumulative_exposure = cumulative), function(data) {
    c(Karonga = sum(data$site == 1), Lilongwe = sum(data$site == 2), Total = nrow(data))
  })
  list(women = women, current = current, cumulative = cumulative, flow = do.call(rbind, flow),
       cutoffs = data.frame(middle_starts_at = cutoffs[1], highest_starts_at = cutoffs[2]))
}

fit_clustered <- function(data, sample, outcome, model, predictor, covariates = character()) {
  continuous <- c("age", "expoindexstd")
  variables <- c(predictor, covariates)
  terms <- ifelse(variables %in% continuous, variables, paste0("factor(", variables, ")"))
  formula <- reformulate(terms, response = outcome)
  fields <- unique(c(outcome, variables, "site", "hseid"))
  data <- data[complete.cases(data[, fields]), fields]
  if (!setequal(unique(data[[outcome]]), c(0, 1))) stop("The outcome must contain both 0 and 1.")
  data$household <- interaction(data$site, data$hseid, drop = TRUE)
  if (nlevels(data$household) < 2L) stop("At least two households are required.")
  data$unit_weight <- 1
  design <- survey::svydesign(ids = ~household, weights = ~unit_weight, data = data)
  fitted <- survey::svyglm(formula, design = design, family = quasibinomial(),
                           control = glm.control(epsilon = 1e-12))
  beta <- coef(fitted)
  n <- nrow(data)
  if (!fitted$converged || any(!is.finite(beta)) || n <= length(beta))
    stop("Model failed or is rank deficient: ", outcome, " / ", model, " / ", sample)
  # survey supplies the household-count correction. Apply the additional
  # residual degrees-of-freedom correction used in the manuscript analysis.
  se <- sqrt(diag(vcov(fitted)) * (n - 1) / (n - length(beta)))
  term <- sub("^factor\\((\\w+)\\)(.+)$", "\\1[\\2]", names(beta))
  term[term == "(Intercept)"] <- "intercept"
  data.frame(sample, outcome, model, term, estimate = exp(beta),
             lower95 = exp(beta - qnorm(.975) * se), upper95 = exp(beta + qnorm(.975) * se),
             se_on_model_scale = se, n, cases = sum(data[[outcome]]),
             households = nlevels(data$household), formula = paste(deparse(formula), collapse = " "),
             row.names = NULL)
}

adjustment_set <- function(outcome, specification, harmonized = FALSE) {
  education <- "edu"
  health <- c("BMIgroup", "falung", "molung")
  if (outcome == "asthma" && specification == "continuous" && !harmonized)
    health <- "BMIgroup"
  if (outcome != "asthma") {
    health <- c("alcohol", "pacat", "mobp", "fabp", "BMIgroup")
    if (specification == "tertiles" && !harmonized)
      education <- c("educat", "resmoke")
  }
  c("age", "year", education, "occupation", "hosmoke", "vented", health, "site")
}

exposure_models <- function(data, sample, outcome, specification) {
  predictors <- c(current = "curinsk", tertiles = "hapcat_std", continuous = "expoindexstd")
  predictor <- predictors[[specification]]
  covariates <- adjustment_set(outcome, specification)
  if (specification != "current") covariates <- c("curinsk", covariates)
  rbind(
    fit_clustered(data, sample, outcome, paste0("crude_", predictor), predictor),
    fit_clustered(data, sample, outcome, paste0(specification, "_adjusted"), predictor, covariates)
  )
}

display_age_per_decade <- function(estimates) {
  age <- estimates$term == "age"
  columns <- c("estimate", "lower95", "upper95")
  estimates[age, columns] <- estimates[age, columns] ^ 10
  estimates$se_on_model_scale[age] <- estimates$se_on_model_scale[age] * 10
  estimates$term[age] <- "Age, per 10-year increase"
  estimates
}

describe_cohorts <- function(groups, data = NULL, exposure = NULL, include_index = FALSE) {
  # For an exposure comparison, data contains the combined cohort.
  compare <- !is.null(exposure)
  rows <- list()
  categorical_test <- function(data, variable) {
    counts <- table(data[[variable]], data[[exposure]])
    if (min(dim(counts)) < 2L) return("")
    test <- suppressWarnings(chisq.test(counts, correct = FALSE))
    if (min(test$expected) < 1 || mean(test$expected < 5) > .2) return("—")
    format_p(test$p.value)
  }
  format_p <- function(p) if (p < .001) "<0.001" else sprintf("%.3f", p)
  add_row <- function(label, values, p = "") {
    rows[[length(rows) + 1L]] <<- c(Characteristic = label, values, if (compare) c("P-value" = p))
  }
  add_levels <- function(variable, label, levels = NULL) {
    cohorts <- groups
    tested <- data
    if (variable == "remdbp") {
      eligible <- function(x) subset(x, diabp %in% 1 & remdbp %in% c(0, 1))
      cohorts <- lapply(cohorts, eligible)
      if (compare) tested <- eligible(tested)
    }
    p <- if (compare) categorical_test(tested, variable) else ""
    if (!is.null(levels)) add_row(label, vapply(cohorts, function(x) "", ""), p)
    codes <- if (is.null(levels)) setNames(1, label) else levels
    for (name in names(codes)) {
      values <- vapply(cohorts, function(x) {
        v <- x[[variable]]
        n <- sum(!is.na(v))
        count <- sum(v %in% codes[[name]])
        if (n) sprintf("%s (%.1f)", format(count, big.mark = ","), 100 * count / n) else "—"
      }, "")
      add_row(name, values, if (is.null(levels)) p else "")
    }
  }
  add_median <- function(variable, label, digits) {
    values <- vapply(groups, function(x) {
      q <- quantile(x[[variable]], c(.5, .25, .75), na.rm = TRUE, names = FALSE)
      q <- formatC(q, format = "f", digits = digits)
      paste0(q[1], " [", q[2], ", ", q[3], "]")
    }, "")
    p <- if (compare) format_p(kruskal.test(data[[variable]], data[[exposure]])$p.value) else ""
    add_row(label, values, p)
  }
  add_levels("site", "Study site", c(Karonga = 1, Lilongwe = 2))
  add_median("age", "Age, years, median [IQR]", 0)
  add_levels("edu", "Education", c(None = 0, Primary = 1, Secondary = 2, Tertiary = 3))
  add_levels("occupation", "Occupation", c(Unemployed = 0, Housework = 1, "Farming/fishing" = 2,
                                           "Self-employed" = 3, Employed = 4))
  add_levels("resmoke", "Smoking status", c(Never = 0, Former = 1, Current = 2))
  add_levels("hosmoke", "Smoker in household")
  add_levels("indsmoke", "Indoor biomass fire", c("No" = 0, "Inside the house" = 1, "Separate kitchen area" = 2))
  add_levels("vented", "Stove vented to outside")
  add_levels("alcohol", "Alcohol consumption in past 12 months")
  add_levels("asthma", "Reported asthma diagnosis")
  add_levels("hypertension", "Hypertension (BP or medication)")
  add_levels("diabp", "Reported high BP diagnosis")
  add_levels("remdbp", "Medication for high blood pressure")
  add_levels("BMIgroup", "BMI category", c(Underweight = 10, Normal = 18, Overweight = 25, Obese = 30))
  if (include_index) add_median("expoindexstd", "Biomass index, median [IQR]", 2)
  table <- as.data.frame(do.call(rbind, rows))
  names(table)[seq_along(groups) + 1L] <- paste0(names(groups), " (N=", vapply(groups, nrow, 1L), ")")
  table
}

save_outputs <- function(output, tables) {
  if (!dir.create(output, recursive = TRUE))
    stop("Could not create output directory: ", output, call. = FALSE)
  for (name in names(tables))
    write.csv(tables[[name]], file.path(output, paste0(name, ".csv")), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output, "R_session_info.txt"))
  message("Results written to ", normalizePath(output))
}
