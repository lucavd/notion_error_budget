# 04a_detectors_rules.R: rule-based wrist detectors tuned LOSO (step 4).
# W1 roll-velocity state machine (Dong/Hoover), W2 pitch peaks. Grids fixed in PLAN sez. 3 (D-04);
# grid order = itertools.product order of the reference (last factor fastest); ties -> first (D-05).
# Leakage: the count matrices C[j, i] depend only on segment i and parameter j; the choice of j for
# fold s uses only columns i with subject != s (see audit in reports/step_04.qmd).
source("R/00_setup.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(parallel))
NCORES <- 8

SEGS_FILE <- Sys.getenv("SEGS_FILE", "segs.rds")    # segs_meal.rds: whole meals, no oracle food segmentation (step 6)
MEAL <- SEGS_FILE != "segs.rds"
segs <- readRDS(file.path(DERIVED, SEGS_FILE))
EXCL <- Sys.getenv("EXCLUDE_SUBJ", "")          # e.g. "02": subject removed from training and evaluation (step 6)
if (nzchar(EXCL)) segs <- segs[map_chr(segs, "subject") != EXCL]
subj <- map_chr(segs, "subject"); subs <- sort(unique(subj))
REF <- Sys.getenv("REF_LABEL", "A")          # "A" (primary) or "Brev" (sensitivity)
nref <- map_int(segs, ~ nrow(.x[[paste0("bites_", REF)]]))

W1_GE <- Sys.getenv("W1_GE", "0") == "1"          # sensitivity (D-26): T3/T4 conditions as ">=" in whole samples
GRID_EXT <- Sys.getenv("GRID_EXT", "0") == "1"   # declared extension (D-19): parameters on the grid edge
T3v <- if (GRID_EXT) c(0.4, 1, 2, 3, 4) else c(0.4, 1, 2)
T4v <- if (GRID_EXT) c(2, 4, 6, 8, 10, 12, 16) else c(2, 4, 6, 8)
S2v <- if (GRID_EXT) c(0, 1, 2, 3, 4) else c(0, 1, 2)
G1 <- expand.grid(sgn = c(1, -1), sig = c(0, 1), T4 = T4v, T3 = T3v,
                  T2 = c(5, 10, 20, 30, 45), T1 = c(5, 10, 20, 30, 45))[, 6:1]
G2 <- expand.grid(sig = S2v, D = c(1, 2, 3, 4, 5, 6, 8), P = c(3, 5, 8, 12, 16, 20, 25, 30, 40))[, 3:1]
if (!GRID_EXT) stopifnot(nrow(G1) == 1200, nrow(G2) == 189)

w1_events <- function(s, p) {
  x <- if (p$sig > 0) gaussian_filter1d(s$roll, p$sig) else s$roll
  hoover_events(s$t, np_gradient(x) * FS * p$sgn, p$T1, p$T2, p$T3, p$T4, ge = W1_GE)
}
w1_counts_seg <- function(s) {
  rv <- list()
  for (sg in c(0, 1)) for (sn in c(1, -1)) {
    x <- if (sg > 0) gaussian_filter1d(s$roll, sg) else s$roll
    rv[[paste(sg, sn)]] <- np_gradient(x) * FS * sn
  }
  vapply(seq_len(nrow(G1)), function(j) {
    p <- G1[j, ]
    length(hoover_events(s$t, rv[[paste(p$sig, p$sgn)]], p$T1, p$T2, p$T3, p$T4, ge = W1_GE))
  }, integer(1))
}
w2_prep <- function(s, sig) {
  x <- if (sig > 0) gaussian_filter1d(s$pitch, sig) else s$pitch
  pk <- local_maxima(x)
  list(x = x, pk = pk, prom = peak_prominence(x, pk))
}
w2_events_from <- function(s, pr, P, D) {
  keep <- select_by_distance(pr$pk, pr$x[pr$pk], max(1, floor(D * FS)))
  sel <- pr$pk[keep][pr$prom[keep] >= P]
  s$t[sel]
}
w2_counts_seg <- function(s) {
  prs <- lapply(S2v, function(sg) w2_prep(s, sg)); names(prs) <- as.character(S2v)
  vapply(seq_len(nrow(G2)), function(j) {
    p <- G2[j, ]; length(w2_events_from(s, prs[[as.character(p$sig)]], p$P, p$D))
  }, integer(1))
}

gsfx <- paste0(if (W1_GE) "_w1ge" else "", if (GRID_EXT) "_gridext" else "", if (MEAL) "_meal" else "", if (nzchar(EXCL)) paste0("_no", EXCL) else "")
cache1 <- file.path(DERIVED, paste0("W1_count_matrix", gsfx, ".rds")); cache2 <- file.path(DERIVED, paste0("W2_count_matrix", gsfx, ".rds"))
t0 <- Sys.time()
if (!file.exists(cache1)) {
  C1 <- do.call(cbind, mclapply(segs, w1_counts_seg, mc.cores = NCORES)); saveRDS(C1, cache1)
} else C1 <- readRDS(cache1)
cat("W1 counts:", format(Sys.time() - t0), "\n")
if (!file.exists(cache2)) {
  C2 <- do.call(cbind, mclapply(segs, w2_counts_seg, mc.cores = NCORES)); saveRDS(C2, cache2)
} else C2 <- readRDS(cache2)
cat("W2 counts:", format(Sys.time() - t0), "\n")
stopifnot(dim(C1) == c(nrow(G1), length(segs)), dim(C2) == c(nrow(G2), length(segs)))

loso_select <- function(C, grid) {
  pred <- numeric(length(segs)); chosen <- vector("list", length(subs))
  for (k in seq_along(subs)) {
    tr <- subj != subs[k]
    loss <- colSums(abs(t(C[, tr, drop = FALSE]) - nref[tr]))   # sum over training segments
    j <- which.min(loss)                                         # first minimum = first in grid order
    pred[!tr] <- C[j, !tr]
    chosen[[k]] <- tibble(subject = subs[k], j = j, loss_train_mae = loss[j] / sum(tr), grid[j, ],
                          n_ties = sum(loss == loss[j]))
  }
  list(pred = pred, chosen = bind_rows(chosen))
}
s1 <- loso_select(C1, G1); s2 <- loso_select(C2, G2)

# events of the chosen parameters for the left-out subject's segments
ev_W1 <- ev_W2 <- vector("list", length(segs))
for (k in seq_along(subs)) {
  p1 <- s1$chosen[k, ]; p2 <- s2$chosen[k, ]
  for (i in which(subj == subs[k])) {
    ev_W1[[i]] <- w1_events(segs[[i]], p1)
    ev_W2[[i]] <- w2_events_from(segs[[i]], w2_prep(segs[[i]], p2$sig), p2$P, p2$D)
  }
}
stopifnot(all(map_int(ev_W1, length) == s1$pred), all(map_int(ev_W2, length) == s2$pred))

edge <- function(ch, grid, cols) {
  map_dfr(cols, function(cn) tibble(param = cn, n_folds_at_min = sum(ch[[cn]] == min(grid[[cn]])),
                                    n_folds_at_max = sum(ch[[cn]] == max(grid[[cn]])), n_distinct = n_distinct(ch[[cn]])))
}
edges <- bind_rows(W1 = edge(s1$chosen, G1, c("T1", "T2", "T3", "T4", "sig", "sgn")),
                   W2 = edge(s2$chosen, G2, c("P", "D", "sig")), .id = "method")

sfx <- paste0(if (REF == "A") "" else paste0("_ref", REF), gsfx)
counts <- tibble(subject = subj, meal = map_chr(segs, "meal"), food = map_chr(segs, "food"),
                 n_ref = nref, n_W1 = s1$pred, n_W2 = s2$pred)
saveRDS(counts, file.path(DERIVED, paste0("counts_rules", sfx, ".rds")))
saveRDS(list(W1 = ev_W1, W2 = ev_W2), file.path(DERIVED, paste0("events_rules", sfx, ".rds")))
write_csv(bind_rows(W1 = s1$chosen %>% select(subject, j, loss_train_mae, n_ties, T1, T2, T3, T4, sig, sgn),
                    W2 = s2$chosen %>% select(subject, j, loss_train_mae, n_ties, P, D, sig), .id = "method"),
          file.path(DERIVED, paste0("step04_loso_params", sfx, ".csv")))
write_csv(edges, file.path(DERIVED, paste0("step04_grid_edges", sfx, ".csv")))
cat("rules: W1 MAE", mean(abs(s1$pred - nref)), "bias", mean(s1$pred - nref),
    "| W2 MAE", mean(abs(s2$pred - nref)), "bias", mean(s2$pred - nref), "\n")
