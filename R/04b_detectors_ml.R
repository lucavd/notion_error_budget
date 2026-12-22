# 04b_detectors_ml.R: LightGBM per-sample classifier -> events -> counts, nested LOSO (step 4).
# Outer loop: leave one subject out. Inner loop: the 19 training subjects in 5 groups
# (permutation with seed SEED + fold index), out-of-fold probabilities on the 19, post-processing
# chosen on those; then refit on the 19 and apply to the left-out subject. The left-out subject
# never enters the fit, the post-processing choice, or any constant.
# Env vars: TRAIN_LABEL = A (primary) | AiB (A intersect B original); REF_LABEL = A | Brev (tuning target).
source("R/00_setup.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(lightgbm))

SEGS_FILE <- Sys.getenv("SEGS_FILE", "segs.rds")    # segs_meal.rds: whole meals, no oracle food segmentation (step 6)
MEAL <- SEGS_FILE != "segs.rds"
TRAIN_LABEL <- Sys.getenv("TRAIN_LABEL", "A"); REF <- Sys.getenv("REF_LABEL", "A")
SEED_OFF <- as.integer(Sys.getenv("INNER_SEED_OFFSET", "0"))   # Monte Carlo replicates of the inner split (step 7 follow-up)
PP_EXT <- Sys.getenv("PP_EXT", "0") == "1"      # declared extension (D-20): mind and sig on the grid edge
sfx <- paste0(if (TRAIN_LABEL == "A") "" else paste0("_train", TRAIN_LABEL), if (REF == "A") "" else paste0("_ref", REF),
              if (PP_EXT) "_ppext" else "", if (MEAL) "_meal" else "", if (nzchar(Sys.getenv("EXCLUDE_SUBJ", ""))) paste0("_no", Sys.getenv("EXCLUDE_SUBJ")) else "",
              if (SEED_OFF > 0) paste0("_seed", SEED_OFF) else "")
segs <- readRDS(file.path(DERIVED, SEGS_FILE))
EXCL <- Sys.getenv("EXCLUDE_SUBJ", "")          # e.g. "02": subject removed from training and evaluation (step 6)
if (nzchar(EXCL)) segs <- segs[map_chr(segs, "subject") != EXCL]
subj <- map_chr(segs, "subject"); subs <- sort(unique(subj))
nref <- map_int(segs, ~ nrow(.x[[paste0("bites_", REF)]]))

feats <- function(s) {
  base <- list(pitch = s$pitch, roll = s$roll, ax = s$ax, ay = s$ay, az = s$az, power = s$power,
               rv = np_gradient(s$roll) * FS, pv = np_gradient(s$pitch) * FS)
  out <- list()
  for (w in c(5, 15, 25, 45)) for (cn in names(base)) {
    ms <- roll_mean_sd(base[[cn]], w)
    out[[paste0(cn, "_m", w)]] <- ms$mean
    out[[paste0(cn, "_s", w)]] <- ifelse(is.na(ms$sd), 0, ms$sd)
    if (w %in% c(15, 25)) {
      out[[paste0(cn, "_mx", w)]] <- roll_extreme(base[[cn]], w, pmax)
      out[[paste0(cn, "_mn", w)]] <- roll_extreme(base[[cn]], w, pmin)
    }
  }
  for (cn in c("pitch", "roll", "ax", "ay", "az")) out[[cn]] <- base[[cn]]
  for (cn in c("pitch", "roll", "ay")) out[[paste0(cn, "_dev")]] <- base[[cn]] - roll_median(base[[cn]], 151)
  m <- do.call(cbind, out)
  storage.mode(m) <- "double"
  m
}
fcache <- file.path(DERIVED, if (MEAL) "ml_features_meal.rds" else "ml_features.rds")
if (!file.exists(fcache)) {
  if (nzchar(EXCL)) stop("build the feature cache without EXCLUDE_SUBJ first")
  X <- lapply(segs, feats); saveRDS(X, fcache)
} else {
  X <- readRDS(fcache)
  if (nzchar(EXCL)) { full <- readRDS(file.path(DERIVED, SEGS_FILE)); X <- X[map_chr(full, "subject") != EXCL]; rm(full) }
}
stopifnot(length(X) == length(segs), all(map_int(X, nrow) == map_int(segs, ~ length(.x$t))))
Y <- lapply(segs, function(s) as.integer(s[[paste0("lab_", TRAIN_LABEL)]]))
stopifnot(ncol(X[[1]]) == 104)

PAR <- list(objective = "binary", learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 200,
            feature_fraction = 0.7, bagging_fraction = 0.7, bagging_freq = 1, verbose = -1,
            num_threads = 8, seed = SEED, deterministic = TRUE, force_row_wise = TRUE)
NR <- 250
fit <- function(idx) {
  lgb.train(params = PAR, data = lgb.Dataset(do.call(rbind, X[idx]), label = unlist(Y[idx])), nrounds = NR, verbose = -1)
}

# post-processing grid in itertools.product order (sig, th, mind, gap; gap fastest)
SIGv <- if (PP_EXT) c(0, 1, 2, 3) else c(0, 1, 2)
THv <- c(0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)
MINDv <- if (PP_EXT) c(0, 0.4, 0.8, 1.2, 1.6, 2, 2.4) else c(0, 0.4, 0.8, 1.2, 1.6)
GAPv <- c(0, 0.4, 1, 2)
PP <- expand.grid(gap = GAPv, mind = MINDv, th = THv, sig = SIGv)[, 4:1]
if (!PP_EXT) stopifnot(nrow(PP) == 420)
# vectorised event extraction: runs above threshold -> merge gaps (a[i] - b[i-1] <= gap) -> keep b - a >= mind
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
pp_counts <- function(p, t) {   # counts for all 420 combinations, in PP order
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
# sanity: vectorised counts equal the loop implementation in utils_signal.R
local({
  set.seed(1); p <- stats::filter(runif(600), rep(1 / 5, 5), circular = TRUE); tt <- seq(0, by = 0.2, length.out = 600)
  cv <- pp_counts(as.numeric(p), tt)
  cl <- sapply(seq_len(nrow(PP)), function(j) { q <- if (PP$sig[j] > 0) gaussian_filter1d(as.numeric(p), PP$sig[j]) else as.numeric(p)
    nrow(prob_events(q, tt, PP$th[j], PP$mind[j], PP$gap[j])) })
  stopifnot(all(cv == cl))
})
pp_events <- function(p, t, j) {
  q <- if (PP$sig[j] > 0) gaussian_filter1d(p, PP$sig[j]) else p
  prob_events(q, t, PP$th[j], PP$mind[j], PP$gap[j])
}

log_file <- file.path(DERIVED, paste0("ml_log", sfx, ".txt")); cat("", file = log_file)
pred <- numeric(length(segs)); probs <- vector("list", length(segs)); ev_ml <- vector("list", length(segs))
chosen <- list(); t0 <- Sys.time()
for (k in seq_along(subs)) {
  sb <- subs[k]
  tr <- which(subj != sb); te <- which(subj == sb)
  trs <- sort(unique(subj[tr]))
  set.seed(SEED + k - 1 + 1000L * SEED_OFF)     # fold index 0-based, as in PLAN (seed = 20260925 + index); offset only for replicates
  perm <- sample(trs)
  grp <- split(perm, rep(1:5, c(4, 4, 4, 4, 3)))
  oof <- vector("list", length(segs))
  for (g in grp) {
    itr <- tr[!(subj[tr] %in% g)]; ite <- tr[subj[tr] %in% g]
    stopifnot(!(sb %in% subj[itr]), !(sb %in% subj[ite]))
    m <- fit(itr)
    for (i in ite) oof[[i]] <- predict(m, X[[i]])
  }
  Cm <- sapply(tr, function(i) pp_counts(oof[[i]], segs[[i]]$t))       # 420 x |tr|
  loss <- colSums(abs(t(Cm) - nref[tr]))
  j <- which.min(loss)
  m <- fit(tr)
  for (i in te) {
    probs[[i]] <- predict(m, X[[i]])
    ev_ml[[i]] <- pp_events(probs[[i]], segs[[i]]$t, j)
    pred[i] <- nrow(ev_ml[[i]])
  }
  chosen[[k]] <- tibble(subject = sb, j = j, PP[j, ], loss_train_mae = loss[j] / length(tr), n_ties = sum(loss == loss[j]))
  cat(sprintf("fold %s done %.0f s  j=%d sig=%g th=%g mind=%g gap=%g\n", sb, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              j, PP$sig[j], PP$th[j], PP$mind[j], PP$gap[j]), file = log_file, append = TRUE)
}
chosen <- bind_rows(chosen)
# sample-level AUC on concatenated LOSO probabilities (Mann-Whitney)
yy <- unlist(lapply(segs, function(s) as.integer(s$lab_A))); pp <- unlist(probs)
auc <- { r <- rank(pp); n1 <- as.numeric(sum(yy == 1)); n0 <- as.numeric(sum(yy == 0)); (sum(r[yy == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }  # as.numeric: n1 * n0 overflows integer
counts <- tibble(subject = subj, meal = map_chr(segs, "meal"), food = map_chr(segs, "food"), n_ref = nref, n_W3 = pred)
saveRDS(counts, file.path(DERIVED, paste0("counts_ml", sfx, ".rds")))
saveRDS(list(W3 = lapply(ev_ml, function(e) if (nrow(e)) rowMeans(e) else numeric(0)), W3_intervals = ev_ml, probs = probs),
        file.path(DERIVED, paste0("events_ml", sfx, ".rds")))
write_csv(chosen, file.path(DERIVED, paste0("step04_ml_params", sfx, ".csv")))
write_csv(tibble(auc_vs_A = auc, n_samples = length(yy), prevalence_A = mean(yy), seg_mae = mean(abs(pred - nref)),
                 seg_bias = mean(pred - nref), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
          file.path(DERIVED, paste0("step04_ml_summary", sfx, ".csv")))
cat("ML done: AUC", auc, "MAE", mean(abs(pred - nref)), "\n", file = log_file, append = TRUE)
