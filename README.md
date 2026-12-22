# Household air pollution, asthma and hypertension in Malawian women

This repository accompanies a population-based cross-sectional study of adult women in urban Lilongwe and rural Karonga, Malawi, using the 2013–2017 MEIRU non-communicable disease survey. The study examined whether current use of biomass fuels for cooking and cumulative exposure estimated from cooking history were associated with asthma and hypertension.

## Analysis scripts

| File | Contents |
| --- | --- |
| [Main analyses](analysis/hap24_main_analysis.R) | Table 1, Table 2 estimates, sample counts for Figure 1 and estimates for Figure 2 |
| [Supplementary analyses](analysis/hap24_supplementary_analysis.R) | Tables S1–S4, continuous exposure models and sensitivity analyses |
| [Shared functions](analysis/hap24_analysis_common.R) | Eligibility, exposure and outcome coding, model adjustment sets, household clustering and table summaries |

## Analysis

Current biomass use was classified from the current-use response in 18,852 women aged 18 years or older. A positive response was retained even when historical use was reported as absent.

For the cumulative analysis, reported durations implying a start before age 12 were excluded, as were missing cooking hours and values above 12 hours per day. A calculable index was required. The resulting sample included 3,625 women, 3,373 from Lilongwe and 252 from Karonga. The index was calculated as cooking years × hours per day ÷ 100. Tertile boundaries were 0.14 and 0.40, with ties assigned to the higher group.

The outcomes were reported clinician-diagnosed asthma or related bronchitis and hypertension defined by elevated measured blood pressure (systolic ≥140 or diastolic ≥90 mmHg) or reported antihypertensive medication use. Logistic models used complete cases for the variables in each model and accounted for clustering by household within site. Age was fitted linearly and its odds ratio is reported per decade in the tables. Adjusted cumulative models included current biomass use. Sensitivity analyses examined current use within the cumulative sample, hypertension based on measured blood pressure alone, and consistent covariate adjustment within each outcome.

## Reproducing the results

The analysis used R 4.5.0 with `haven` 2.5.5 and `survey` 4.5. Authorised researchers can use the original MEIRU Stata extract, `NCD_data_edith27Aug21.dta`. Keep the extract in a restricted location outside this repository. Access is managed through the [MEIRU Microdata Portal](https://meiru.mw/microdataportal/index.php/catalog/24).

From the repository root, set the paths below to the authorised extract and a local results directory. Each script creates its own new output folder.

```sh
HAP_INPUT="/path/to/restricted/NCD_data_edith27Aug21.dta"
HAP_RESULTS="/path/to/local/results"
Rscript analysis/hap24_main_analysis.R "$HAP_INPUT" "$HAP_RESULTS/main"
Rscript analysis/hap24_supplementary_analysis.R "$HAP_INPUT" "$HAP_RESULTS/supplement"
```

Each run writes CSV summaries and an R session information file. The main script writes figure counts and odds ratios with confidence intervals.
