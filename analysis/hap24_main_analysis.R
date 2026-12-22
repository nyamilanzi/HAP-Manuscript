#!/usr/bin/env Rscript
# Main manuscript analysis from the original MEIRU Stata extract.
# Run with --help for input and output arguments.

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "hap24_analysis_common.R"))
paths <- analysis_paths(basename(script))
cohorts <- load_cohorts(paths$input)
current <- cohorts$current
cumulative <- cohorts$cumulative

outcomes <- c("asthma", "hypertension")
current_models <- do.call(rbind, lapply(outcomes, function(outcome)
  exposure_models(current, "current_use", outcome, "current")))
tertile_models <- do.call(rbind, lapply(outcomes, function(outcome)
  exposure_models(cumulative, "cumulative_exposure", outcome, "tertiles")))

table_1 <- describe_cohorts(
  list("Currently unexposed" = subset(current, curinsk == 0),
       "Currently exposed" = subset(current, curinsk == 1), Total = current),
  current, "curinsk")
table_2 <- display_age_per_decade(subset(current_models, term != "intercept"))
flow <- data.frame(stage = rownames(cohorts$flow), cohorts$flow, row.names = NULL)
figure_2 <- subset(tertile_models, model == "tertiles_adjusted" & term %in% c("hapcat_std[1]", "hapcat_std[2]"),
                   select = c(outcome, term, estimate, lower95, upper95))
figure_2$tertile <- c("Middle", "Highest")[match(figure_2$term, c("hapcat_std[1]", "hapcat_std[2]"))]
reference <- data.frame(outcome = outcomes, term = "hapcat_std[0]", estimate = 1,
                        lower95 = NA_real_, upper95 = NA_real_, tertile = "Lowest")

save_outputs(paths$output, list(Table_1 = table_1, Table_2_estimates = table_2,
                                Figure_1_counts = flow, Figure_2_estimates = rbind(reference, figure_2),
                                tertile_cutoffs = cohorts$cutoffs,
                                model_estimates = rbind(current_models, tertile_models)))
