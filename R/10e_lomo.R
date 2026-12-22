# 10e_lomo.R: post hoc validation on new foods, leave-one-menu-out (LOMO), requested by the internal review
# (second round, PoW2-2). Nothing here changes the primary analysis.
# Each fold is one menu (A or B, 10 participants each; the two menus share only the yogurt). Everything that is
# tuned or fitted uses only the 10 participants of the OTHER menu:
#   W1, W2: same planned grids, same objective as the primary (sum of |count - reference| over the training segments,
#           first minimum in grid order), from the count matrices of 04a;
#   W3:     LightGBM refitted on the other menu with the primary features and hyperparameters (250 rounds); the
#           post-processing (420 combinations) is chosen on inner out-of-fold probabilities (5 inner groups of 2
#           participants of the other menu, seed SEED + 100 + fold index), then applied to the refitted model;
#   C1:     duration x global bite rate, rate estimated on the other menu.
#   C2 (duration x food rate) is not estimable on new foods: only the yogurt is served in both menus (reported
#   for the yogurt segments only, at count level).
# Bite mass: the primary population mass (LOSO, all other participants and pilots), so that only the transfer of the
# count is tested. LOSO rows are the primary counts (counts_detectors / seg_all). Control for the training size:
# LOSO within menu (trained/tuned on the other 9 participants of the same menu), all four methods.
# Intervals: cluster bootstrap over participants stratified by menu (10 + 10, B_BOOT, seed SEED; the same construction
# as S18 in 10c), because every LOMO fold is a menu; the LOSO rows are also given with step05_boot_idx for reference.
# Reads only derived files; writes only data/derived/step10e_* and figures/step10e_*.
# Run from the project root: Rscript R/10e_lomo.R > data/derived/step10e_run.txt 2>&1
source("R/00_setup.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(lightgbm))
rd <- function(name) { p <- file.path(DERIVED, name); log_input(p); if (grepl("\\.rds$", p)) readRDS(p) else read_csv(p, show_col_types = FALSE) }

seg <- rd("seg_all.rds") %>% arrange(subject, meal, food) %>% mutate(menu = toupper(arm))
C1m <- rd("W1_count_matrix.rds"); C2m <- rd("W2_count_matrix.rds")
segs <- rd("segs.rds"); X <- rd("ml_features.rds"); idx <- rd("step05_boot_idx.rds")
w3p <- rd("step04_ml_params.csv"); lp <- rd("step04_loso_params.csv")
stopifnot(nrow(seg) == 140, identical(map_chr(segs, "subject"), seg$subject), identical(map_chr(segs, "food"), seg$food),
          all(map_int(segs, ~ nrow(.x$bites_A)) == seg$n_A), dim(C1m) == c(1200, 140), dim(C2m) == c(189, 140), length(X) == 140, dim(idx) == c(20, B_BOOT))
subs <- sort(unique(seg$subject)); menu_s <- seg %>% distinct(subject, menu) %>% arrange(subject) %>% pull(menu)
stopifnot(length(subs) == 20, sum(menu_s == "A") == 10, sum(menu_s == "B") == 10,
          identical(sort(unique(seg$food[seg$menu == "A"])) %>% intersect(unique(seg$food[seg$menu == "B"])), "02"))
G1 <- expand.grid(sgn = c(1, -1), sig = c(0, 1), T4 = c(2, 4, 6, 8), T3 = c(0.4, 1, 2), T2 = c(5, 10, 20, 30, 45), T1 = c(5, 10, 20, 30, 45))[, 6:1]
G2 <- expand.grid(sig = c(0, 1, 2), D = c(1, 2, 3, 4, 5, 6, 8), P = c(3, 5, 8, 12, 16, 20, 25, 30, 40))[, 3:1]
day_e <- function(cnt, mass = seg$m_pop) as.numeric(tapply(cnt * mass * seg$dens, seg$subject, sum) / tapply(seg$kcal, seg$subject, sum) - 1)
colsd <- function(M) sqrt(colSums((M - rep(colMeans(M), each = nrow(M)))^2) / (nrow(M) - 1))
bsd <- function(e, ix) colsd(matrix(e[ix], nrow(ix))); bmean <- function(e, ix) colMeans(matrix(e[ix], nrow(ix)))
q <- function(x) unname(quantile(x, c(.025, .975), type = 7))

# ---------------------------------------------------------------- reference rows (primary LOSO)
E_loso <- list(W1 = day_e(seg$n_W1), W2 = day_e(seg$n_W2), W3 = day_e(seg$n_W3), C1 = day_e(seg$n_C1), C2 = day_e(seg$n_C2), video = day_e(seg$n_A))
ref <- c(W1 = 36.4, W2 = 39.6, W3 = 33.4, C1 = 31.3, C2 = 26.6, video = 27.9)
got <- sapply(names(ref), function(m) 100 * sd(E_loso[[m]]))
d_ref <- 100 * (sd(E_loso$W1) - sd(E_loso$C2)); d_ref_ci <- 100 * q(bsd(E_loso$W1, idx) - bsd(E_loso$C2, idx))
if (any(abs(got - ref) > 0.05 + 1e-9) || any(abs(c(d_ref, d_ref_ci) - c(9.8, 1.9, 18.8)) > 0.05 + 1e-9))
  stop("reference rows not reproduced: ", paste(sprintf("%.3f", c(got, d_ref, d_ref_ci)), collapse = " "))

# ---------------------------------------------------------------- LOMO: W1, W2 (count matrices) and C1
fold_menus <- c("A", "B")
n_lomo <- list(W1 = numeric(140), W2 = numeric(140), W3 = numeric(140), C1 = numeric(140))
params <- list()
for (k in seq_along(fold_menus)) {
  te <- seg$menu == fold_menus[k]; tr <- !te
  for (dn in c("W1", "W2")) {
    C <- if (dn == "W1") C1m else C2m; G <- if (dn == "W1") G1 else G2
    loss <- colSums(abs(t(C[, tr, drop = FALSE]) - seg$n_A[tr])); j <- which.min(loss)
    n_lomo[[dn]][te] <- C[j, te]
    params[[length(params) + 1]] <- tibble(detector = dn, test_menu = fold_menus[k], j = j, n_ties = sum(loss == loss[j]),
      train_count_mae = loss[j] / sum(tr), params = paste(names(G), unlist(G[j, ]), sep = "=", collapse = "; "))
  }
  rate <- sum(seg$n_A[tr]) / sum(seg$dur_s[tr]); n_lomo$C1[te] <- seg$dur_s[te] * rate
  params[[length(params) + 1]] <- tibble(detector = "C1", test_menu = fold_menus[k], j = NA_integer_, n_ties = NA_integer_, train_count_mae = NA_real_,
                                         params = sprintf("global bite rate = %.5f bites/s (other menu)", rate))
}
# C2 on the only shared food (yogurt, food 02): food rate from the other menu, count level only
yo <- seg$food == "02"; n_C2_yog_lomo <- rep(NA_real_, 140)
for (M in fold_menus) { te <- yo & seg$menu == M; tr <- yo & seg$menu != M; n_C2_yog_lomo[te] <- seg$dur_s[te] * sum(seg$n_A[tr]) / sum(seg$dur_s[tr]) }

# ---------------------------------------------------------------- LOMO: W3 (refit on the other menu)
PAR <- list(objective = "binary", learning_rate = 0.05, num_leaves = 31, min_data_in_leaf = 200,
            feature_fraction = 0.7, bagging_fraction = 0.7, bagging_freq = 1, verbose = -1,
            num_threads = 8, seed = SEED, deterministic = TRUE, force_row_wise = TRUE)
NR <- 250
Y <- lapply(segs, function(s) as.integer(s$lab_A))
fit <- function(ii) lgb.train(params = PAR, data = lgb.Dataset(do.call(rbind, X[ii]), label = unlist(Y[ii])), nrounds = NR, verbose = -1)
# post-processing grid and vectorised counts: copied from R/04b_detectors_ml.R (PP_EXT = FALSE)
SIGv <- c(0, 1, 2); THv <- c(0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5); MINDv <- c(0, 0.4, 0.8, 1.2, 1.6); GAPv <- c(0, 0.4, 1, 2)
PP <- expand.grid(gap = GAPv, mind = MINDv, th = THv, sig = SIGv)[, 4:1]; stopifnot(nrow(PP) == 420)
runs <- function(q, t, th) { on <- q > th; if (!any(on)) return(list(a = numeric(0), b = numeric(0)))
  r <- rle(on); e <- cumsum(r$lengths); s <- e - r$lengths + 1; list(a = t[s[r$values]], b = t[e[r$values]]) }
merge_runs <- function(a, b, gap) { n <- length(a); if (n == 0) return(list(a = a, b = b))
  grp <- cumsum(c(TRUE, a[-1] - b[-n] > gap)); list(a = a[!duplicated(grp)], b = b[!duplicated(grp, fromLast = TRUE)]) }
pp_counts <- function(p, t) { out <- numeric(nrow(PP)); k <- 0
  for (sg in SIGv) { qq <- if (sg > 0) gaussian_filter1d(p, sg) else p
    for (th in THv) { r <- runs(qq, t, th); mg <- lapply(GAPv, function(g) merge_runs(r$a, r$b, g))
      for (md in MINDv) for (gi in seq_along(GAPv)) { k <- k + 1; out[k] <- sum(mg[[gi]]$b - mg[[gi]]$a >= md) } } }
  out }
# sanity: the copied post-processing reproduces the primary W3 counts from the saved LOSO probabilities
em <- rd("events_ml.rds")
stopifnot(all(sapply(1:140, function(i) pp_counts(em$probs[[i]], segs[[i]]$t)[w3p$j[match(seg$subject[i], subs)]]) == seg$n_W3))
w3_store <- list(); t0 <- Sys.time()
for (k in seq_along(fold_menus)) {
  te <- which(seg$menu == fold_menus[k]); tr <- which(seg$menu != fold_menus[k]); trs <- sort(unique(seg$subject[tr]))
  set.seed(SEED + 100 + k - 1); perm <- sample(trs); grp <- split(perm, rep(1:5, each = 2))
  oof <- vector("list", 140)
  for (g in grp) { itr <- tr[!(seg$subject[tr] %in% g)]; ite <- tr[seg$subject[tr] %in% g]
    stopifnot(!any(seg$menu[c(itr, ite)] == fold_menus[k])); m <- fit(itr); for (i in ite) oof[[i]] <- predict(m, X[[i]]) }
  Cin <- sapply(tr, function(i) pp_counts(oof[[i]], segs[[i]]$t))
  loss <- colSums(abs(t(Cin) - seg$n_A[tr])); j <- which.min(loss)
  m <- fit(tr); pr <- lapply(te, function(i) predict(m, X[[i]]))
  Cout <- sapply(seq_along(te), function(ii) pp_counts(pr[[ii]], segs[[te[ii]]]$t))
  n_lomo$W3[te] <- Cout[j, ]
  w3_store[[fold_menus[k]]] <- list(test = te, train = tr, groups = grp, j = j, inner_counts = Cin, outer_probs = pr, outer_counts = Cout)
  params[[length(params) + 1]] <- tibble(detector = "W3", test_menu = fold_menus[k], j = j, n_ties = sum(loss == loss[j]), train_count_mae = loss[j] / length(tr),
    params = paste(names(PP), unlist(PP[j, ]), sep = "=", collapse = "; "))
  cat(sprintf("W3 LOMO fold %s done, %.0f s, j = %d\n", fold_menus[k], as.numeric(difftime(Sys.time(), t0, units = "secs")), j))
}
saveRDS(w3_store, file.path(DERIVED, "step10e_w3_lomo.rds"))

# ---------------------------------------------------------------- control for the training size: LOSO within menu
# Same procedures, trained/tuned on the other 9 participants of the SAME menu (same foods, about the training size
# of LOMO): LOMO minus this row isolates the transfer to new foods from the loss of training participants.
n_wm <- list(W1 = numeric(140), W2 = numeric(140), W3 = numeric(140), C1 = numeric(140)); t0 <- Sys.time()
for (k in seq_along(subs)) {
  te <- which(seg$subject == subs[k]); tr <- which(seg$menu == menu_s[k] & seg$subject != subs[k]); fl <- paste0("subject ", subs[k])
  for (dn in c("W1", "W2")) {
    C <- if (dn == "W1") C1m else C2m; G <- if (dn == "W1") G1 else G2
    loss <- colSums(abs(t(C[, tr, drop = FALSE]) - seg$n_A[tr])); j <- which.min(loss); n_wm[[dn]][te] <- C[j, te]
    params[[length(params) + 1]] <- tibble(detector = dn, test_menu = fl, j = j, n_ties = sum(loss == loss[j]), train_count_mae = loss[j] / length(tr),
      params = paste(names(G), unlist(G[j, ]), sep = "=", collapse = "; "))
  }
  rate <- sum(seg$n_A[tr]) / sum(seg$dur_s[tr]); n_wm$C1[te] <- seg$dur_s[te] * rate
  trs <- sort(unique(seg$subject[tr])); stopifnot(length(trs) == 9)
  set.seed(SEED + 200 + k - 1); perm <- sample(trs); grp <- split(perm, rep(1:5, c(2, 2, 2, 2, 1)))
  oof <- vector("list", 140)
  for (g in grp) { itr <- tr[!(seg$subject[tr] %in% g)]; ite <- tr[seg$subject[tr] %in% g]
    stopifnot(!(subs[k] %in% seg$subject[c(itr, ite)])); m <- fit(itr); for (i in ite) oof[[i]] <- predict(m, X[[i]]) }
  Cin <- sapply(tr, function(i) pp_counts(oof[[i]], segs[[i]]$t)); loss <- colSums(abs(t(Cin) - seg$n_A[tr])); j <- which.min(loss)
  m <- fit(tr); n_wm$W3[te] <- sapply(te, function(i) pp_counts(predict(m, X[[i]]), segs[[i]]$t)[j])
  params[[length(params) + 1]] <- tibble(detector = "W3", test_menu = fl, j = j, n_ties = sum(loss == loss[j]), train_count_mae = loss[j] / length(tr),
    params = paste(names(PP), unlist(PP[j, ]), sep = "=", collapse = "; "))
}
cat(sprintf("LOSO within menu done, %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
params <- bind_rows(params) %>% mutate(scheme = ifelse(grepl("^subject", test_menu), "LOSO within menu", "LOMO"), .before = 1)
write_csv(params, file.path(DERIVED, "step10e_params_by_fold.csv"))
write_csv(seg %>% select(subject, meal, food, menu, n_A, dur_s) %>% mutate(n_W1_lomo = n_lomo$W1, n_W2_lomo = n_lomo$W2, n_W3_lomo = n_lomo$W3, n_C1_lomo = n_lomo$C1,
                                                                         n_C2_yogurt_lomo = n_C2_yog_lomo, n_W1_wm = n_wm$W1, n_W2_wm = n_wm$W2, n_W3_wm = n_wm$W3, n_C1_wm = n_wm$C1, n_W1_loso = seg$n_W1, n_W2_loso = seg$n_W2, n_W3_loso = seg$n_W3, n_C1_loso = seg$n_C1),
          file.path(DERIVED, "step10e_counts.csv"))

# ---------------------------------------------------------------- results
E_lomo <- lapply(n_lomo, day_e); E_wm <- lapply(n_wm, day_e)
set.seed(SEED)
iA <- which(menu_s == "A"); iB <- which(menu_s == "B")
sidx <- replicate(B_BOOT, c(iA[sample.int(10, 10, TRUE)], iB[sample.int(10, 10, TRUE)]))
sm <- list()
add <- function(key, analysis, method, scenario, stat, estimate, lo = NA, hi = NA, note = "")
  sm[[length(sm) + 1]] <<- tibble(key = key, analysis = analysis, method = method, scenario = scenario, stat = stat, estimate = estimate, lo = lo, hi = hi, note = note)
NS <- "pp; 95% percentile cluster bootstrap stratified by menu (10 + 10), B = 2000, seed SEED"
for (m in c("video", "C2")) { e <- E_loso[[m]]
  add(paste0("REF|", m, "|SD"), "REF", m, "LOSO", "SD", 100 * sd(e), 100 * q(bsd(e, idx))[1], 100 * q(bsd(e, idx))[2], "pp; step05_boot_idx") }
add("REF|W1-C2|dSD", "REF", "W1-C2", "LOSO", "dSD", d_ref, d_ref_ci[1], d_ref_ci[2], "pp; step05_boot_idx; manuscript +9.8 (+1.9 to +18.8)")
tab <- list()
for (m in c("W1", "W2", "W3", "C1")) for (val in c("LOSO", "LOSOwm", "LOMO")) {
  e <- switch(val, LOSO = E_loso[[m]], LOSOwm = E_wm[[m]], LOMO = E_lomo[[m]]); cnt <- switch(val, LOSO = seg[[paste0("n_", m)]], LOSOwm = n_wm[[m]], LOMO = n_lomo[[m]])
  mae <- mean(abs(cnt - seg$n_A)); bs <- bsd(e, sidx); bb <- bmean(e, sidx)
  row <- tibble(method = m, validation = val, count_mae = mae, count_bias = mean(cnt - seg$n_A), sd = 100 * sd(e), sd_lo = 100 * q(bs)[1], sd_hi = 100 * q(bs)[2],
                bias = 100 * mean(e), bias_lo = 100 * q(bb)[1], bias_hi = 100 * q(bb)[2], n_over25 = sum(abs(e) > 0.25),
                bias_menuA = 100 * mean(e[menu_s == "A"]), bias_menuB = 100 * mean(e[menu_s == "B"]),
                sd_menuA = 100 * sd(e[menu_s == "A"]), sd_menuB = 100 * sd(e[menu_s == "B"]))
  if (val == "LOSO") { bo <- bsd(e, idx); row$sd_lo_step05 <- 100 * q(bo)[1]; row$sd_hi_step05 <- 100 * q(bo)[2] } else { row$sd_lo_step05 <- NA; row$sd_hi_step05 <- NA }
  tab[[length(tab) + 1]] <- row
  b <- paste0("S19|", m, "|", val)
  add(paste0(b, "|count_MAE"), "S19", m, val, "count MAE", mae, NA, NA, "bites per segment against rater A")
  add(paste0(b, "|SD"), "S19", m, val, "SD", row$sd, row$sd_lo, row$sd_hi, NS)
  add(paste0(b, "|bias"), "S19", m, val, "bias", row$bias, row$bias_lo, row$bias_hi, NS)
  add(paste0(b, "|n_over25"), "S19", m, val, "participants beyond 25%", row$n_over25, NA, NA, "count out of 20")
  add(paste0(b, "|bias_menuA"), "S19", m, val, "bias, menu A", row$bias_menuA, NA, NA, "pp; mean over the 10 participants of menu A")
  add(paste0(b, "|bias_menuB"), "S19", m, val, "bias, menu B", row$bias_menuB, NA, NA, "pp; mean over the 10 participants of menu B")
}
tab <- bind_rows(tab)
pairs <- list()
for (m in c("W1", "W2", "W3")) {
  for (val in c("LOSO", "LOSOwm", "LOMO")) {
    EE <- switch(val, LOSO = E_loso, LOSOwm = E_wm, LOMO = E_lomo); ea <- EE[[m]]; eb <- EE$C1
    d <- bsd(ea, sidx) - bsd(eb, sidx); db <- bmean(ea, sidx) - bmean(eb, sidx)
    pairs[[length(pairs) + 1]] <- tibble(contrast = paste0(m, " - C1"), validation = val, d_sd = 100 * (sd(ea) - sd(eb)), lo = 100 * q(d)[1], hi = 100 * q(d)[2],
                                         d_bias = 100 * (mean(ea) - mean(eb)), bias_lo = 100 * q(db)[1], bias_hi = 100 * q(db)[2])
    add(paste0("S19|", m, "-C1|", val, "|dSD"), "S19", paste0(m, "-C1"), val, "SD difference", 100 * (sd(ea) - sd(eb)), 100 * q(d)[1], 100 * q(d)[2], NS)
  }
}
for (m in c("W1", "W2", "W3", "C1")) {     # degradation from LOSO to LOMO, same participants
  d <- bsd(E_lomo[[m]], sidx) - bsd(E_loso[[m]], sidx); th <- 100 * (sd(E_lomo[[m]]) - sd(E_loso[[m]]))
  pairs[[length(pairs) + 1]] <- tibble(contrast = paste0(m, " LOMO - LOSO"), validation = "LOMO - LOSO", d_sd = th, lo = 100 * q(d)[1], hi = 100 * q(d)[2], d_bias = NA, bias_lo = NA, bias_hi = NA)
  add(paste0("S19|", m, "|LOMO-LOSO|dSD"), "S19", m, "LOMO - LOSO", "SD difference", th, 100 * q(d)[1], 100 * q(d)[2], NS)
}
for (m in c("W1", "W2", "W3")) {           # does the detector degrade more than the duration control?
  d <- (bsd(E_lomo[[m]], sidx) - bsd(E_loso[[m]], sidx)) - (bsd(E_lomo$C1, sidx) - bsd(E_loso$C1, sidx))
  th <- 100 * ((sd(E_lomo[[m]]) - sd(E_loso[[m]])) - (sd(E_lomo$C1) - sd(E_loso$C1)))
  pairs[[length(pairs) + 1]] <- tibble(contrast = paste0("(", m, " - C1) LOMO minus LOSO"), validation = "difference in differences", d_sd = th, lo = 100 * q(d)[1], hi = 100 * q(d)[2], d_bias = NA, bias_lo = NA, bias_hi = NA)
  add(paste0("S19|", m, "-C1|LOMO-LOSO|dSD"), "S19", paste0(m, "-C1"), "LOMO - LOSO", "difference in SD differences", th, 100 * q(d)[1], 100 * q(d)[2], NS)
}
for (m in c("W1", "W2", "W3", "C1")) {     # transfer to new foods at similar training size: LOMO minus LOSO within menu
  d <- bsd(E_lomo[[m]], sidx) - bsd(E_wm[[m]], sidx); th <- 100 * (sd(E_lomo[[m]]) - sd(E_wm[[m]]))
  pairs[[length(pairs) + 1]] <- tibble(contrast = paste0(m, " LOMO - LOSO within menu"), validation = "LOMO - LOSOwm", d_sd = th, lo = 100 * q(d)[1], hi = 100 * q(d)[2], d_bias = NA, bias_lo = NA, bias_hi = NA)
  add(paste0("S19|", m, "|LOMO-LOSOwm|dSD"), "S19", m, "LOMO - LOSO within menu", "SD difference", th, 100 * q(d)[1], 100 * q(d)[2], NS)
}
for (m in c("W1", "W2", "W3")) {
  d <- (bsd(E_lomo[[m]], sidx) - bsd(E_wm[[m]], sidx)) - (bsd(E_lomo$C1, sidx) - bsd(E_wm$C1, sidx))
  th <- 100 * ((sd(E_lomo[[m]]) - sd(E_wm[[m]])) - (sd(E_lomo$C1) - sd(E_wm$C1)))
  pairs[[length(pairs) + 1]] <- tibble(contrast = paste0("(", m, " - C1) LOMO minus LOSO within menu"), validation = "difference in differences (within menu)", d_sd = th, lo = 100 * q(d)[1], hi = 100 * q(d)[2], d_bias = NA, bias_lo = NA, bias_hi = NA)
  add(paste0("S19|", m, "-C1|LOMO-LOSOwm|dSD"), "S19", paste0(m, "-C1"), "LOMO - LOSO within menu", "difference in SD differences", th, 100 * q(d)[1], 100 * q(d)[2], NS)
}
pairs <- bind_rows(pairs)
yv <- which(yo)
add("S19|C2_yogurt|LOMO|count_MAE", "S19", "C2 (yogurt only)", "LOMO", "count MAE", mean(abs(n_C2_yog_lomo[yv] - seg$n_A[yv])), NA, NA, "bites per segment, 20 yogurt segments; food rate from the other menu")
add("S19|C2_yogurt|LOSO|count_MAE", "S19", "C2 (yogurt only)", "LOSO", "count MAE", mean(abs(seg$n_C2[yv] - seg$n_A[yv])), NA, NA, "bites per segment, 20 yogurt segments")
for (i in which(params$scheme == "LOMO")) add(paste0("S19|", params$detector[i], "|LOMO|params_fold", params$test_menu[i]), "S19", params$detector[i], paste0("test menu ", params$test_menu[i]),
                                     "chosen parameters", params$j[i], NA, NA, params$params[i])
for (dn in c("W1", "W2")) { lj <- lp %>% filter(method == dn) %>% count(j, sort = TRUE)
  add(paste0("S19|", dn, "|LOSO|modal_j"), "S19", dn, "LOSO", "modal grid index over 20 folds", lj$j[1], NA, NA, sprintf("folds with the modal combination: %d of 20", lj$n[1])) }
summ <- bind_rows(sm)
stopifnot(!anyDuplicated(summ$key), !any(grepl("[\u2013\u2014]", unlist(summ))))
write_csv(tab, file.path(DERIVED, "step10e_results.csv")); write_csv(pairs, file.path(DERIVED, "step10e_paired.csv"))
write_csv(summ, file.path(DERIVED, "step10e_summary.csv"))

# ---------------------------------------------------------------- figure: day-level SD, LOSO vs LOMO
fd <- tab %>% mutate(method = factor(method, levels = rev(c("W1", "W2", "W3", "C1")),
                                     labels = rev(c("Wrist: roll velocity (Dong)", "Wrist: pitch peaks", "Wrist: LightGBM events", "Duration x global bite rate"))),
                     validation = factor(validation, levels = c("LOSO", "LOSOwm", "LOMO"), labels = c("Leave one subject out", "Leave one subject out within menu (9 training)", "Leave one menu out (new foods)")))
pf <- ggplot(fd, aes(y = method, x = sd, colour = validation)) +
  geom_errorbar(aes(xmin = sd_lo, xmax = sd_hi), width = 0, linewidth = 0.55, orientation = "y", position = position_dodge(width = 0.6)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c(unname(OKABE["blue"]), unname(OKABE["skyblue"]), unname(OKABE["vermillion"])), name = NULL) + guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Day-level SD of the relative energy error (%), population bite mass", y = NULL,
       title = "Validation on new foods: counts tuned or trained on the other menu (n = 20; menu-stratified bootstrap)") +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom", plot.title = element_text(size = 8))
ggsave(file.path(FIGURES, "step10e_lomo.pdf"), pf, width = 6.5, height = 3.4, device = cairo_pdf)
ggsave(file.path(FIGURES, "step10e_lomo.png"), pf, width = 6.5, height = 3.4, dpi = 300)
write_manifest(file.path(DERIVED, "input_manifest_step10e.csv"))
cat("10e_lomo.R done\n")
