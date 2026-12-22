#!/usr/bin/env Rscript
# Supplementary tables and sensitivity analyses from the original MEIRU Stata extract.
# Run with --help for input and output arguments.

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "hap24_analysis_common.R"))
paths <- analysis_paths(basename(script))
cohorts <- load_cohorts(paths$input)
current <- cohorts$current
cumulative <- cohorts$cumulative

outcomes <- c("asthma", "hypertension")
tertile_models <- do.call(rbind, lapply(outcomes, function(outcome)
  exposure_models(cumulative, "cumulative_exposure", outcome, "tertiles")))
index_models <- do.call(rbind, lapply(outcomes, function(outcome)
  exposure_models(cumulative, "cumulative_exposure", outcome, "continuous")))

current_subset <- do.call(rbind, lapply(outcomes, function(outcome)
  exposure_models(cumulative, "current_use_cumulative_subset", outcome, "current")))
measured <- rbind(
  exposure_models(current, "current_use", "hypertension_measured", "current"),
  exposure_models(cumulative, "current_use_cumulative_subset", "hypertension_measured", "current"),
  exposure_models(cumulative, "cumulative_exposure", "hypertension_measured", "tertiles"),
  exposure_models(cumulative, "cumulative_exposure", "hypertension_measured", "continuous")
)

# Repeat the specifications that differed from each outcome's current-use adjustment set.
harmonized <- rbind(
  fit_clustered(cumulative, "cumulative_exposure", "asthma", "continuous_adjusted_harmonized",
                "expoindexstd", c("curinsk", adjustment_set("asthma", "continuous", harmonized = TRUE))),
  fit_clustered(cumulative, "cumulative_exposure", "hypertension", "tertiles_adjusted_harmonized",
                "hapcat_std", c("curinsk", adjustment_set("hypertension", "tertiles", harmonized = TRUE)))
)

table_s1 <- describe_cohorts(
  list(Lowest = subset(cumulative, hapcat_std == 0), Middle = subset(cumulative, hapcat_std == 1),
       Highest = subset(cumulative, hapcat_std == 2), Total = cumulative),
  cumulative, "hapcat_std", include_index = TRUE)
table_s4 <- describe_cohorts(list("Cumulative sample" = cumulative, "Current-use sample" = current,
                                  "Women in survey extract" = cohorts$women))

save_outputs(paths$output, list(
  Table_S1 = table_s1, Table_S2_estimates = display_age_per_decade(subset(tertile_models, term != "intercept")),
  Table_S3_estimates = display_age_per_decade(subset(index_models, term != "intercept")), Table_S4 = table_s4,
  current_use_cumulative_subset = current_subset, measured_bp_only = measured,
  harmonized_covariates = harmonized,
  model_estimates = rbind(tertile_models, index_models, current_subset, measured)
))
