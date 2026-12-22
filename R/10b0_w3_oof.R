# 10b0_w3_oof.R: preparation for 10b_tuning_objective.R (post hoc sensitivity S13, second review round).
# Re-runs the INNER loop of the nested tuning of W3 (as in R/04b_detectors_ml.R: same features, labels,
# LightGBM parameters, 5 inner groups with seed SEED + fold index) and saves what 04b does not save:
# the inner out-of-fold counts for all 420 post-processing combinations, per outer fold.
# Two label sets: "A" (primary: trained and tuned on rater A) and "Brev" (S1a: trained and tuned on rater B revised).
# The outer fit (19 subjects) is re-run only for fold 1, as a determinism check against events_ml*.rds.
# Writes: data/derived/step10b_w3_oof.rds, data/derived/input_manifest_step10b0.csv. Runtime ~10 min per label set.
source("R/00_setup.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(lightgbm))

LABELS <- strsplit(Sys.getenv("W3_LABELS", "A,Brev"), ",")[[1]]
segs <- readRDS(log_input(file.path(DERIVED, "segs.rds")))
X <- readRDS(log_input(file.path(DERIVED, "ml_features.rds")))
subj <- map_chr(segs, "subject"); subs <- sort(unique(subj))
stopifnot(length(X) == length(segs), ncol(X[[1]]) == 104)

PAR <- list(objective = "binary", learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 200,
            feature_fraction = 0.7, bagging_fraction = 0.7, bagging_freq = 1, verbose = -1,
            num_threads = 8, seed = SEED, deterministic = TRUE, force_row_wise = TRUE)
NR <- 250
# post-processing grid and vectorised counts: copied from R/04b_detectors_ml.R (PP_EXT = FALSE)
SIGv <- c(0, 1, 2); THv <- c(0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5); MINDv <- c(0, 0.4, 0.8, 1.2, 1.6); GAPv <- c(0, 0.4, 1, 2)
PP <- expand.grid(gap = GAPv, mind = MINDv, th = THv, sig = SIGv)[, 4:1]
stopifnot(nrow(PP) == 420)
runs <- function(q, t, th) {
  on <- q > th
  if (!any(on)) return(list(a = numeric(0), b = numeric(0)))
  r <- rle(on); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  list(a = t[s[r$values]], b = t[e[r$values]])
}
merge_runs <- function(a, b, gap) {
  n <- length(a); if (n == 0) return(list(a = a, b = b))
  grp <- cumsum(c(TRUE, a[-1] - b[-n] > gap))
  list(a = a[!duplicated(grp)], b = b[!duplicated(grp, fromLast = TRUE)])
}
pp_counts <- function(p, t) {
  out <- numeric(nrow(PP)); k <- 0
  for (sg in SIGv) {
    q <- if (sg > 0) gaussian_filter1d(p, sg) else p
    for (th in THv) {
      r <- runs(q, t, th)
      mg <- lapply(GAPv, function(g) merge_runs(r$a, r$b, g))
      for (md in MINDv) for (gi in seq_along(GAPv)) { k <- k + 1; out[k] <- sum(mg[[gi]]$b - mg[[gi]]$a >= md) }
    }
  }
  out
}

res <- list()
for (LAB in LABELS) {
  Y <- lapply(segs, function(s) as.integer(s[[paste0("lab_", LAB)]]))
  nref <- map_int(segs, ~ nrow(.x[[paste0("bites_", LAB)]]))
  fit <- function(idx) lgb.train(params = PAR, data = lgb.Dataset(do.call(rbind, X[idx]), label = unlist(Y[idx])), nrounds = NR, verbose = -1)
  CM <- vector("list", 20); jj <- integer(20); t0 <- Sys.time(); p1 <- NULL
  for (k in seq_along(subs)) {
    sb <- subs[k]; tr <- which(subj != sb); te <- which(subj == sb); trs <- sort(unique(subj[tr]))
    set.seed(SEED + k - 1); perm <- sample(trs); grp <- split(perm, rep(1:5, c(4, 4, 4, 4, 3)))
    oof <- vector("list", length(segs))
    for (g in grp) {
      itr <- tr[!(subj[tr] %in% g)]; ite <- tr[subj[tr] %in% g]
      stopifnot(!(sb %in% subj[itr]), !(sb %in% subj[ite]))
      m <- fit(itr); for (i in ite) oof[[i]] <- predict(m, X[[i]])
    }
    Cm <- sapply(tr, function(i) pp_counts(oof[[i]], segs[[i]]$t)); colnames(Cm) <- tr
    jj[k] <- which.min(colSums(abs(t(Cm) - nref[tr]))); CM[[k]] <- Cm
    if (k == 1) { m <- fit(tr); p1 <- lapply(te, function(i) predict(m, X[[i]])) }
    cat(sprintf("%s fold %s %.0f s j=%d\n", LAB, sb, as.numeric(difftime(Sys.time(), t0, units = "secs")), jj[k]))
  }
  sfx <- if (LAB == "A") "" else "_trainBrev_refBrev"
  ja <- read_csv(log_input(file.path(DERIVED, paste0("step04_ml_params", sfx, ".csv"))), show_col_types = FALSE)$j
  ev <- readRDS(log_input(file.path(DERIVED, paste0("events_ml", sfx, ".rds"))))
  res[[LAB]] <- list(CM = CM, j_inner_mae = jj, j_equal_author = sum(jj == ja),
                     outer_fold1_maxabs_prob_diff = max(abs(unlist(p1) - unlist(ev$probs[which(subj == subs[1])]))))
  cat(LAB, ": j equal to author", res[[LAB]]$j_equal_author, "/ 20; outer fold-1 max |dp|", res[[LAB]]$outer_fold1_maxabs_prob_diff, "\n")
}
saveRDS(res, file.path(DERIVED, "step10b_w3_oof.rds"))
write_manifest(file.path(DERIVED, "input_manifest_step10b0.csv"))
cat("10b0_w3_oof.R done\n")
