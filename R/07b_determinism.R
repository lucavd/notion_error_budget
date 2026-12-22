# 07b_determinism.R: compare classifier outputs stored before the manuscript review with reruns of the current
# 04b_detectors_ml.R (D-33). Copies of the earlier outputs are in data/derived_check/.
source("R/00_setup.R")
CK <- file.path(PROJECT_DIR, "data", "derived_check")
cmp <- function(run, old, new, what = "n_W3") {
  a <- readRDS(file.path(CK, old)); b <- readRDS(file.path(DERIVED, new))
  tibble(run = run, file = new, n_segments = nrow(b), identical = identical(a[[what]], b[[what]]), max_abs_diff = max(abs(a[[what]] - b[[what]])))
}
out <- bind_rows(
  cmp("primary (all 20)", "primary_run1/counts_ml.rds", "counts_ml.rds"),
  cmp("without subject 02", "counts_ml_no02_run1.rds", "counts_ml_no02.rds"),
  cmp("rater B revised", "counts_ml_trainBrev_refBrev_run1.rds", "counts_ml_trainBrev_refBrev.rds"))
ea <- readRDS(file.path(CK, "primary_run1/events_ml.rds")); eb <- readRDS(file.path(DERIVED, "events_ml.rds"))
out <- bind_rows(out, tibble(run = "primary: sample probabilities", file = "events_ml.rds", n_segments = length(eb$probs),
                             identical = identical(ea$probs, eb$probs), max_abs_diff = max(abs(unlist(ea$probs) - unlist(eb$probs)))))
write_csv(out, file.path(PROJECT_DIR, "verify", "determinism_reruns.csv"))
print(out)
