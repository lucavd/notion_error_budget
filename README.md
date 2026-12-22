# NOTION error budget

R code for the article "Bite detection and individual bite size both limit smartwatch estimates of energy intake in laboratory meals" (Vedovelli L, Bhuyan MJ, Sabbatini D, Lanera C, Baldi I, Berchialla P, Gregori D, NOTION Working Group; Frontiers in Digital Health, in press).

The analysis separates the error of a smartwatch estimate of energy intake into the number of bites, the mass of each bite and the energy density of the food. Bites are counted from the video, by three wrist detectors and by duration rules, and parameters and population constants are estimated with leave-one-subject-out (LOSO) validation.

## Data

This repository contains code only.

The wrist signal is distributed separately as the R package [denotion](https://github.com/UBESP-DCTV/denotion). The scripts read it from the zip archive of that repository:

```sh
mkdir -p data/raw
curl -L -o data/raw/denotion-master.zip https://github.com/UBESP-DCTV/denotion/archive/refs/heads/master.zip
```

The other raw files of the NOTION study (bite annotations of the two raters, weighed bites, calorimetry, anthropometry and the watch exports) contain participant-level information and are not distributed. The complete pipeline cannot be run without them, because `R/01_assemble.R` needs both sources. The code documents how every result of the article was computed. For questions about these data, contact the corresponding author of the article.

## Setup

The analysis was run with R 4.5.3 on macOS. Package versions are recorded in `renv.lock` and can be installed with:

```r
install.packages("renv")
renv::restore()
```

The scripts are run from the root of the repository. `R/00_setup.R` is sourced by almost all of them and needs the path of the raw archive:

```sh
export NOTION_ROOT=/path/to/notion/archive
Rscript R/01_assemble.R
```

Intermediate files are written to `data/derived/` and figures to `figures/`, both excluded from version control. Some scripts use `parallel::mclapply` with 8 cores, which is not supported on Windows.

## Order of execution

1. Data and bite mass: `01_assemble.R`, `01b_figures_step01.R`, `02_bite_mass.R`, `03_oracle_budget.R`.
2. Wrist detectors: `04_segments.R`, `04a_detectors_rules.R`, `04b_detectors_ml.R`, `04c_events_eval.R`, `04d_signal_checks.R`.
3. Energy and main results: `05_kcal.R`, `05b_decomp_boot.R`, `04f_review_checks.R`, `08_paper_figures.R`, `08b_tables.R`.
4. Sensitivity analyses: `06a_meal_streams.R`, `04e_dup_blocks_fit.R`, the detector runs listed below, then `06b_sensitivity.R`.
5. Checks against the independent re-implementation and repeated runs: `07_compare.R`, `07b_determinism.R`. They read stored outputs that are not distributed.
6. Post hoc analyses: `10a_sex_mass.R`, `10b0_w3_oof.R`, `10b_tuning_objective.R`, `10c_design_checks.R`, `10d_covariate_mass.R`, `10e_lomo.R`, `11_review_round1.R`.

The sensitivity analyses rerun the detectors with options set through environment variables, for example `REF_LABEL=Brev Rscript R/04a_detectors_rules.R`.

| Analysis | `04a_detectors_rules.R` | `04b_detectors_ml.R` |
|---|---|---|
| Revised rater B as reference | `REF_LABEL=Brev` | `TRAIN_LABEL=Brev REF_LABEL=Brev` |
| Classifier trained on the labels of both raters | not needed | `TRAIN_LABEL=AiB` |
| Without participant 02 | `EXCLUDE_SUBJ=02` | `EXCLUDE_SUBJ=02` |
| Extended parameter grids | `GRID_EXT=1` | `PP_EXT=1` |
| Non-strict time conditions | `W1_GE=1` | not needed |
| No food segmentation | `SEGS_FILE=segs_meal.rds` | `SEGS_FILE=segs_meal.rds` |
| Replicates of the inner partition | not needed | `INNER_SEED_OFFSET=1` to `19` |

## Where each result is computed

| Result | Script |
|---|---|
| Table 1, Table 2, Table S1 | `08b_tables.R` |
| Figures 1 and 2 | `08_paper_figures.R` |
| Figures 3 and 5, Figure S10 | `05_kcal.R` |
| Figure 4, Figures S7 to S9 | `04c_events_eval.R` |
| Figure 6, Figure S14, Table S2 | `06b_sensitivity.R` |
| Figures S1 to S3 | `01b_figures_step01.R` |
| Figures S4 and S5 | `02_bite_mass.R` |
| Figure S6 | `03_oracle_budget.R` |
| Figure S11 | `10b_tuning_objective.R` |
| Figure S12 | `10a_sex_mass.R` |
| Figure S13 | `10e_lomo.R` |
| Table S3 | `10a_sex_mass.R` to `10d_covariate_mass.R` |

The scripts write the values of the tables as CSV files; the formatted tables of the article were assembled separately.

## Names used in the code

| Code | Article |
|---|---|
| `Oracle (video count)`, `n_A` | Count from the video (rater A) |
| `W1`, `W2`, `W3` | Roll-velocity, pitch-peak and LightGBM detectors |
| `C1`, `C2`, `C3` | Duration x global bite rate, duration x food bite rate, mean count per food |
| `m_subj`, `m_pop` | Own bite mass, population bite mass (LOSO) |

Comments that mention PLAN, decisions numbered D-nn or review rounds refer to internal working documents that are not part of this repository.

`verify/` holds the comparison of the signal functions in `R/utils_signal.R` with NumPy and SciPy. It uses `verify/signal_check_input.csv`, which `R/04_segments.R` writes.

## Use of generative AI

As stated in the article, generative AI (Claude Opus 5.5, Anthropic) was used under the supervision of the authors to write and run the analysis code.

## License

The code is released under the MIT License (see `LICENSE`). The license does not cover the study data or the `denotion` package.
