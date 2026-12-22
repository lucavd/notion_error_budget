# 10b_tuning_objective.R: post hoc sensitivity S13 (energy-aligned tuning objective) and interval methods
# (second internal review round, PoW-2 and PoW-5). Nothing here changes the primary analysis.
#
# S13. In every LOSO fold the grid combination (W1, W2) or the post-processing combination (W3) is chosen by
#   the RMSE of the day-level relative energy error of the 19 training subjects, instead of the count MAE.
#   For training subject u in the fold of subject s the population bite mass is recomputed without u AND s
#   (pilots included, as in the primary m_pop), so the left-out subject never enters the choice.
#   Secondary objectives (primary analysis only): relative count MAE; SD of the day log ratio with |bias| < 10%;
#   and the same energy objectives with the standard LOSO mass (without u only).
#   W1/W2 from the count matrices (primary, S1a, S2, S4, S7, S8, S9); W3 from the inner out-of-fold counts of
#   R/10b0_w3_oof.R (primary, S1a, S4, S7). Not feasible without retraining: W3 in S2 (needs the inner loop without
#   subject 02), W3 in S8 (extended post-processing grid), S1b and S5/S5b (meal-level energy model).
# Intervals. For the Table 2 SDs and the main paired differences: percentile (as in the manuscript), BCa with
#   jackknife acceleration over subjects, chi-square (SDs), Pitman-Morgan normal-theory interval for the ratio of
#   paired SDs; bootstrap with complete re-selection (grid/post-processing of W1-W3, C1-C3 constants and population
#   masses re-derived inside every resample, LOSO by subject identity so that no copy of s trains its own fold),
#   percentile and BCa; Monte Carlo error of the percentile limits (20 seeds, B = 2000 and 10000).
# Reads data/derived only (inputs logged with log_input). Writes data/derived/step10b_* and figures/figS_tuning_objective.*
source("R/00_setup.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(parallel))
NCORES <- 8
rd <- function(f) readRDS(log_input(file.path(DERIVED, f)))
rc <- function(f) read_csv(log_input(file.path(DERIVED, f)), show_col_types = FALSE)

# ---------------------------------------------------------------- inputs and segment table (recomputed)
segments <- rd("segments.rds"); spat <- rd("spat.rds"); lab <- rd("lab.rds")
cdet <- rd("counts_detectors.rds"); seg_all <- rd("seg_all.rds")
idx <- rd("step05_boot_idx.rds")
set.seed(SEED); stopifnot(identical(unname(replicate(B_BOOT, sample(20, 20, replace = TRUE))), unname(idx)))
spat_sf <- spat %>% group_by(subject, pilot, food) %>% summarise(n_spat = n(), sum_spat = sum(mass_g), .groups = "drop")
KEY <- c("subject", "meal", "food")
seg <- segments %>% arrange(subject, meal, food) %>%
  left_join(cdet %>% select(all_of(KEY), n_W1, n_W2, n_W3), by = KEY)
stopifnot(nrow(seg) == 140, identical(paste(seg$subject, seg$meal, seg$food), paste(seg_all$subject, seg_all$meal, seg_all$food)))
subs <- sort(unique(seg$subject)); subj <- seg$subject

# ---------------------------------------------------------------- core functions
day_e <- function(sg, count, mass, dens = sg$dens, kcal = sg$kcal) {
  as.numeric(tapply(count * mass * dens, sg$subject, sum) / tapply(kcal, sg$subject, sum) - 1)
}
pct <- function(x, p = c(.025, .975)) unname(quantile(x, p, type = 7, na.rm = TRUE))
colsd <- function(M) sqrt(colSums((M - rep(colMeans(M), each = nrow(M)))^2) / (nrow(M) - 1))
bsd <- function(e, ix) colsd(matrix(e[ix], nrow(ix)))
bmean <- function(e, ix) colMeans(matrix(e[ix], nrow(ix)))
bca <- function(th, tb, tj, alpha = c(.025, .975)) {
  z0 <- qnorm(mean(tb < th) + 0.5 * mean(tb == th)); d <- mean(tj) - tj; a <- sum(d^3) / (6 * sum(d^2)^1.5)
  za <- qnorm(alpha); adj <- pnorm(z0 + (z0 + za) / (1 - a * (z0 + za)))
  c(lo = unname(quantile(tb, adj[1], type = 7)), hi = unname(quantile(tb, adj[2], type = 7)), z0 = z0, a = a)
}
chisq_sd <- function(e) { n <- length(e); s <- sd(e); c(lo = s * sqrt((n - 1) / qchisq(.975, n - 1)), hi = s * sqrt((n - 1) / qchisq(.025, n - 1))) }
pitman_morgan <- function(ea, eb) {
  n <- length(ea); F <- var(ea) / var(eb); r <- cor(ea, eb); K <- 1 + 2 * (1 - r^2) * qt(.975, n - 2)^2 / (n - 2)
  c(ratio = sqrt(F), lo = sqrt(F * (K - sqrt(K^2 - 1))), hi = sqrt(F * (K + sqrt(K^2 - 1))))
}

# Structure for the weighted LOSO. ref = reference count column (tuning target, oracle count, C1-C3).
# dens_fun(excl) returns, if given, the energy density by food computed without the subjects in excl (S7).
prep_struct <- function(sg, sp, CMs, ref = "n_A", dens_fun = NULL) {
  ss <- sort(unique(sg$subject)); foods <- sort(unique(sg$food))
  si <- match(sg$subject, ss); fi <- match(sg$food, foods)
  main <- sp %>% filter(subject %in% ss)
  Ssub <- matrix(0, length(ss), length(foods)); Nsub <- Ssub
  Ssub[cbind(match(main$subject, ss), match(main$food, foods))] <- main$sum_spat
  Nsub[cbind(match(main$subject, ss), match(main$food, foods))] <- main$n_spat
  oth <- sp %>% filter(!(subject %in% ss), food %in% foods) %>% group_by(food) %>% summarise(S = sum(sum_spat), N = sum(n_spat), .groups = "drop")
  Spil <- setNames(rep(0, length(foods)), foods); Npil <- Spil; Spil[oth$food] <- oth$S; Npil[oth$food] <- oth$N
  own <- sp %>% filter(subject %in% ss)
  msubj <- (own$sum_spat / own$n_spat)[match(paste(sg$subject, sg$food), paste(own$subject, own$food))]
  segsof <- split(seq_len(nrow(sg)), si); n <- sg[[ref]]
  dens <- sg$dens; kcal <- sg$kcal
  if (!is.null(dens_fun)) { dens <- map2_dbl(sg$subject, sg$food, ~ dens_fun(.x)[[.y]]); kcal <- sg$grams * dens }
  det <- lapply(CMs, function(C) list(C = C,
    A = sapply(segsof, function(ii) colSums(abs(t(C[, ii, drop = FALSE]) - n[ii]))),
    R = sapply(segsof, function(ii) colSums(abs(t(C[, ii, drop = FALSE]) - n[ii]) / n[ii]))))
  list(subs = ss, foods = foods, si = si, fi = fi, Ssub = Ssub, Nsub = Nsub, Spil = Spil, Npil = Npil, segsof = segsof,
       n = n, dur = sg$dur_s, dens = dens, grams = sg$grams, true_u = as.numeric(tapply(kcal, si, sum)), msubj = msubj,
       det = det, dens_fun = dens_fun)
}
mass_food <- function(st, ww) (st$Spil + colSums(st$Ssub * ww)) / (st$Npil + colSums(st$Nsub * ww))
# day errors of training subject u (columns) for every row of count matrix C, in the fold of s
train_E <- function(st, C_u_fun, w, s, tr_u, mass_mode) {
  sapply(tr_u, function(u) {
    x <- if (mass_mode == "pair") { y <- w; y[s] <- 0; y[u] <- 0; y } else { y <- w; y[u] <- 0; y }
    mu <- mass_food(st, x); iu <- st$segsof[[u]]
    if (is.null(st$dens_fun)) { du <- st$dens[iu]; tu <- st$true_u[u] } else {
      dd <- st$dens_fun(st$subs[c(u, s)]); du <- dd[st$foods[st$fi[iu]]]; tu <- sum(st$grams[iu] * du) }
    as.numeric(C_u_fun(iu) %*% (mu[st$fi[iu]] * du)) / tu - 1
  })
}
select_j <- function(ob, D, Eu, wt, tr_u) {
  if (ob == "mae") return(which.min(as.numeric(D$A %*% wt)))
  if (ob == "relmae") return(which.min(as.numeric(D$R %*% wt)))
  ww <- wt[tr_u]
  if (ob == "rmse") return(which.min(sqrt(as.numeric(Eu^2 %*% ww) / sum(ww))))
  lr <- suppressWarnings(log1p(Eu)); bias <- as.numeric(Eu %*% ww) / sum(ww); m <- as.numeric(lr %*% ww) / sum(ww)
  v <- as.numeric((lr - m)^2 %*% ww) / (sum(ww) - 1); v[!is.finite(v)] <- Inf; ok <- abs(bias) < 0.10
  which.min(if (any(ok & is.finite(v))) ifelse(ok, v, Inf) else v)
}
# full LOSO with multiplicities w (w = 1: point estimate; w = resample multiplicities: re-selection bootstrap)
# objs: named list detector -> character vector of "objective" or "objective:massmode"
run_loso <- function(st, w, objs, w3 = NULL, keep_j = FALSE) {
  nS <- length(st$subs); out <- list(); jout <- list()
  put <- function(k, s, v) { if (is.null(out[[k]])) out[[k]] <<- rep(NA_real_, nS); out[[k]][s] <<- v }
  putj <- function(k, s, v) { if (is.null(jout[[k]])) jout[[k]] <<- rep(NA_integer_, nS); jout[[k]][s] <<- v }
  for (s in which(w > 0)) {
    wt <- w; wt[s] <- 0; tr_u <- which(wt > 0)
    mpop <- mass_food(st, wt); ii <- st$segsof[[s]]; fs <- st$fi[ii]
    ev <- function(cnt) sum(cnt * mpop[fs] * st$dens[ii]) / st$true_u[s] - 1
    put("video_own", s, sum(st$n[ii] * st$msubj[ii] * st$dens[ii]) / st$true_u[s] - 1)
    put("video_pop", s, ev(st$n[ii]))
    wseg <- wt[st$si]
    nf <- tapply(wseg * st$n, st$fi, sum); df <- tapply(wseg * st$dur, st$fi, sum); cf <- tapply(wseg, st$fi, sum)
    put("C1", s, ev(st$dur[ii] * sum(wseg * st$n) / sum(wseg * st$dur)))
    put("C2", s, ev(st$dur[ii] * (nf / df)[as.character(fs)])); put("C3", s, ev((nf / cf)[as.character(fs)]))
    for (dn in names(objs)) for (om in objs[[dn]]) {
      ob <- sub(":.*", "", om); mm <- if (grepl(":", om)) sub(".*:", "", om) else "pair"
      if (dn == "W3") {
        Cin <- w3$CMin[[s]]; cols <- as.integer(colnames(Cin))
        if (ob == "mae") j <- which.min(as.numeric(abs(Cin - rep(st$n[cols], each = nrow(Cin))) %*% wt[st$si[cols]]))
        else j <- select_j(ob, NULL, train_E(st, function(iu) Cin[, match(iu, cols), drop = FALSE], w, s, tr_u, mm), wt, tr_u)
        cnt <- w3$CMo[j, ii]
      } else {
        D <- st$det[[dn]]
        Eu <- if (ob %in% c("rmse", "sdlog")) train_E(st, function(iu) D$C[, iu, drop = FALSE], w, s, tr_u, mm) else NULL
        j <- select_j(ob, D, Eu, wt, tr_u); cnt <- D$C[j, ii]
      }
      k <- paste0(dn, "_", ob, if (mm == "std") "_std" else ""); put(k, s, ev(cnt)); if (keep_j) putj(k, s, j)
    }
  }
  if (keep_j) attr(out, "j") <- jout
  out
}

# ---------------------------------------------------------------- grids, count matrices, W3 structures
G1 <- expand.grid(sgn = c(1, -1), sig = c(0, 1), T4 = c(2, 4, 6, 8), T3 = c(0.4, 1, 2), T2 = c(5, 10, 20, 30, 45), T1 = c(5, 10, 20, 30, 45))[, 6:1]
G2 <- expand.grid(sig = c(0, 1, 2), D = c(1, 2, 3, 4, 5, 6, 8), P = c(3, 5, 8, 12, 16, 20, 25, 30, 40))[, 3:1]
G1x <- expand.grid(sgn = c(1, -1), sig = c(0, 1), T4 = c(2, 4, 6, 8, 10, 12, 16), T3 = c(0.4, 1, 2, 3, 4), T2 = c(5, 10, 20, 30, 45), T1 = c(5, 10, 20, 30, 45))[, 6:1]
G2x <- expand.grid(sig = c(0, 1, 2, 3, 4), D = c(1, 2, 3, 4, 5, 6, 8), P = c(3, 5, 8, 12, 16, 20, 25, 30, 40))[, 3:1]
CM <- list(W1 = rd("W1_count_matrix.rds"), W2 = rd("W2_count_matrix.rds"), W1_no02 = rd("W1_count_matrix_no02.rds"), W2_no02 = rd("W2_count_matrix_no02.rds"),
           W1_x = rd("W1_count_matrix_gridext.rds"), W2_x = rd("W2_count_matrix_gridext.rds"), W1_ge = rd("W1_count_matrix_w1ge.rds"))
stopifnot(nrow(CM$W1) == nrow(G1), nrow(CM$W2) == nrow(G2), nrow(CM$W1_x) == nrow(G1x), nrow(CM$W2_x) == nrow(G2x))
SIGv <- c(0, 1, 2); THv <- c(0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5); MINDv <- c(0, 0.4, 0.8, 1.2, 1.6); GAPv <- c(0, 0.4, 1, 2)
PP <- expand.grid(gap = GAPv, mind = MINDv, th = THv, sig = SIGv)[, 4:1]
runs <- function(q, t, th) { on <- q > th; if (!any(on)) return(list(a = numeric(0), b = numeric(0)))
  r <- rle(on); e <- cumsum(r$lengths); s <- e - r$lengths + 1; list(a = t[s[r$values]], b = t[e[r$values]]) }
merge_runs <- function(a, b, gap) { n <- length(a); if (n == 0) return(list(a = a, b = b))
  grp <- cumsum(c(TRUE, a[-1] - b[-n] > gap)); list(a = a[!duplicated(grp)], b = b[!duplicated(grp, fromLast = TRUE)]) }
pp_counts <- function(p, t) { out <- numeric(nrow(PP)); k <- 0
  for (sg in SIGv) { q <- if (sg > 0) gaussian_filter1d(p, sg) else p
    for (th in THv) { r <- runs(q, t, th); mg <- lapply(GAPv, function(g) merge_runs(r$a, r$b, g))
      for (md in MINDv) for (gi in seq_along(GAPv)) { k <- k + 1; out[k] <- sum(mg[[gi]]$b - mg[[gi]]$a >= md) } } }
  out }
segs <- rd("segs.rds"); oof <- rd("step10b_w3_oof.rds")
stopifnot(identical(map_chr(segs, "subject"), subj), all(map_int(segs, ~ nrow(.x$bites_A)) == seg$n_A), all(map_int(segs, ~ nrow(.x$bites_Brev)) == seg$n_B_rev))
w3_of <- function(evfile, pfile, cnt_file, cnt_col, lab) {
  ev <- rd(evfile); CMo <- sapply(seq_along(segs), function(i) pp_counts(ev$probs[[i]], segs[[i]]$t))
  ja <- rc(pfile)$j; nw3 <- rd(cnt_file)[[cnt_col]]
  stopifnot(oof[[lab]]$j_equal_author == 20, oof[[lab]]$outer_fold1_maxabs_prob_diff == 0,
            all(CMo[cbind(ja[match(subj, subs)], seq_along(segs))] == nw3))
  list(CMo = CMo, CMin = oof[[lab]]$CM)
}
w3A <- w3_of("events_ml.rds", "step04_ml_params.csv", "counts_ml.rds", "n_W3", "A")
w3B <- w3_of("events_ml_trainBrev_refBrev.rds", "step04_ml_params_trainBrev_refBrev.csv", "counts_ml_trainBrev_refBrev.rds", "n_W3", "Brev")

# ---------------------------------------------------------------- primary structure and reference rows
st <- prep_struct(seg, spat_sf, list(W1 = CM$W1, W2 = CM$W2))
OBJ_P <- list(W1 = c("mae", "relmae", "rmse", "sdlog", "rmse:std", "sdlog:std"), W2 = c("mae", "relmae", "rmse", "sdlog", "rmse:std", "sdlog:std"), W3 = c("mae", "rmse"))
pt <- run_loso(st, rep(1, 20), OBJ_P, w3A, keep_j = TRUE)
J <- attr(pt, "j")
stopifnot(max(abs(c(pt$video_pop - day_e(seg_all, seg_all$n_A, seg_all$m_pop), pt$C2 - day_e(seg_all, seg_all$n_C2, seg_all$m_pop),
                    pt$C1 - day_e(seg_all, seg_all$n_C1, seg_all$m_pop), pt$C3 - day_e(seg_all, seg_all$n_C3, seg_all$m_pop),
                    pt$video_own - day_e(seg_all, seg_all$n_A, seg_all$m_subj),
                    pt$W1_mae - day_e(seg_all, seg_all$n_W1, seg_all$m_pop), pt$W2_mae - day_e(seg_all, seg_all$n_W2, seg_all$m_pop),
                    pt$W3_mae - day_e(seg_all, seg_all$n_W3, seg_all$m_pop)))) < 1e-12)
lp <- rc("step04_loso_params.csv")
stopifnot(all(J$W1_mae == lp$j[lp$method == "W1"]), all(J$W2_mae == lp$j[lp$method == "W2"]))
dsd <- function(ea, eb) { d <- bsd(ea, idx) - bsd(eb, idx); c(est = 100 * (sd(ea) - sd(eb)), lo = 100 * pct(d)[1], hi = 100 * pct(d)[2]) }
ref <- c(video_pop = 27.9, C2 = 26.6, W1_mae = 36.4, W2_mae = 39.6, W3_mae = 33.4)
got <- sapply(names(ref), function(m) 100 * sd(pt[[m]]))
w1c2 <- dsd(pt$W1_mae, pt$C2)
if (any(abs(got - ref) > 0.05 + 1e-9) || any(abs(w1c2 - c(9.8, 1.9, 18.8)) > 0.05 + 1e-9))
  stop("reference rows of the manuscript not reproduced: ", paste(sprintf("%.3f", c(got, w1c2)), collapse = " "))
seg$n_C1 <- NA_real_; seg$n_C2 <- NA_real_; seg$n_C3 <- NA_real_
for (s in subs) { tr <- subj != s; te <- !tr
  rf <- tapply(seg$n_A[tr], seg$food[tr], sum) / tapply(seg$dur_s[tr], seg$food[tr], sum)
  seg$n_C1[te] <- seg$dur_s[te] * sum(seg$n_A[tr]) / sum(seg$dur_s[tr]); seg$n_C2[te] <- seg$dur_s[te] * rf[seg$food[te]]
  seg$n_C3[te] <- tapply(seg$n_A[tr], seg$food[tr], mean)[seg$food[te]] }
own_row <- function(cc) day_e(seg, seg[[cc]], st$msubj)
rows <- list(video_own = pt$video_own, C1_own = own_row("n_C1"), C2_own = own_row("n_C2"), W1_own = own_row("n_W1"), W2_own = own_row("n_W2"),
             W3_own = own_row("n_W3"), video_pop = pt$video_pop, C1_pop = pt$C1, C2_pop = pt$C2, W1_pop = pt$W1_mae, W2_pop = pt$W2_mae,
             W3_pop = pt$W3_mae, C3_pop = pt$C3)
stopifnot(all(lengths(rows) == 20), !anyNA(unlist(rows)), max(abs(rows$C2_own - day_e(seg_all, seg_all$n_C2, seg_all$m_subj))) < 1e-12)

# ---------------------------------------------------------------- S13: energy-aligned tuning in each analysis
dens_cal_fun <- local({
  cache <- list()
  function(excl) { k <- paste(sort(excl), collapse = ","); if (is.null(cache[[k]])) {
    l <- lab %>% filter(!(subject %in% excl), !is.na(kcal_g)) %>% group_by(food) %>% summarise(d = median(kcal_g), .groups = "drop")
    cache[[k]] <<- setNames(l$d, l$food) }; cache[[k]] }
})
seg19 <- seg %>% filter(subject != "02")
set.seed(SEED); idx19 <- replicate(B_BOOT, sample(19, 19, replace = TRUE))
ANALYSES <- list(
  list(code = "Primary", label = "Primary", sg = seg, sp = spat_sf, CMs = list(W1 = CM$W1, W2 = CM$W2), ref = "n_A", w3 = w3A, dens_fun = NULL, idx = idx,
       grids = list(W1 = G1, W2 = G2)),
  list(code = "S1a", label = "S1a Rater B (revised) as reference", sg = seg, sp = spat_sf, CMs = list(W1 = CM$W1, W2 = CM$W2), ref = "n_B_rev", w3 = w3B, dens_fun = NULL, idx = idx,
       grids = list(W1 = G1, W2 = G2)),
  list(code = "S2", label = "S2 Without subject 02 (n = 19)", sg = seg19, sp = spat_sf, CMs = list(W1 = CM$W1_no02, W2 = CM$W2_no02), ref = "n_A", w3 = NULL, dens_fun = NULL, idx = idx19,
       grids = list(W1 = G1, W2 = G2)),
  list(code = "S4", label = "S4 Population bite without pilots", sg = seg, sp = spat_sf %>% filter(!pilot), CMs = list(W1 = CM$W1, W2 = CM$W2), ref = "n_A", w3 = w3A, dens_fun = NULL, idx = idx,
       grids = list(W1 = G1, W2 = G2)),
  list(code = "S7", label = "S7 Calorimetric energy density", sg = seg, sp = spat_sf, CMs = list(W1 = CM$W1, W2 = CM$W2), ref = "n_A", w3 = w3A, dens_fun = dens_cal_fun, idx = idx,
       grids = list(W1 = G1, W2 = G2)),
  list(code = "S8", label = "S8 Extended parameter grids", sg = seg, sp = spat_sf, CMs = list(W1 = CM$W1_x, W2 = CM$W2_x), ref = "n_A", w3 = NULL, dens_fun = NULL, idx = idx,
       grids = list(W1 = G1x, W2 = G2x)),
  list(code = "S9", label = "S9 W1 with non-strict time conditions", sg = seg, sp = spat_sf, CMs = list(W1 = CM$W1_ge), ref = "n_A", w3 = NULL, dens_fun = NULL, idx = idx,
       grids = list(W1 = G1)))
sensp <- rc("step06_sensitivity_paired.csv") %>% filter(grepl("/ population$", a))
DETLAB <- c(W1 = "W1 roll velocity (Dong)", W2 = "W2 pitch peaks", W3 = "W3 LightGBM -> events")
s13 <- list(); s13_params <- list(); s13_check <- list(); s13_e <- list()
for (A in ANALYSES) {
  sa <- prep_struct(A$sg, A$sp, A$CMs, ref = A$ref, dens_fun = A$dens_fun)
  objs <- if (A$code == "Primary") OBJ_P else c(lapply(A$CMs, function(x) c("mae", "rmse")), if (!is.null(A$w3)) list(W3 = c("mae", "rmse")))
  e <- run_loso(sa, rep(1, length(sa$subs)), objs, A$w3, keep_j = TRUE); jj <- attr(e, "j"); s13_e[[A$code]] <- e
  ix <- A$idx
  for (k in setdiff(names(e), c("video_own", "video_pop", "C1", "C2", "C3"))) {
    dn <- substr(k, 1, 2); ob <- sub("^W[123]_", "", k)
    C <- if (dn == "W3") A$w3$CMo else sa$det[[dn]]$C
    G <- if (dn == "W3") PP else A$grids[[dn]]
    dC2 <- bsd(e[[k]], ix) - bsd(e$C2, ix); dV <- bsd(e[[k]], ix) - bsd(e$video_pop, ix)
    jk <- function(eb) sapply(seq_along(e[[k]]), function(i) sd(e[[k]][-i]) - sd(eb[-i]))
    bc2 <- bca(sd(e[[k]]) - sd(e$C2), dC2, jk(e$C2)); bcv <- bca(sd(e[[k]]) - sd(e$video_pop), dV, jk(e$video_pop))
    s13[[length(s13) + 1]] <- tibble(analysis = A$code, detector = dn, objective = ob, n_subj = length(e[[k]]),
      bias = 100 * mean(e[[k]]), bias_lo = 100 * pct(bmean(e[[k]], ix))[1], bias_hi = 100 * pct(bmean(e[[k]], ix))[2],
      sd = 100 * sd(e[[k]]), sd_lo = 100 * pct(bsd(e[[k]], ix))[1], sd_hi = 100 * pct(bsd(e[[k]], ix))[2],
      n_over25 = sum(abs(e[[k]]) > 0.25), count_mae = mean(abs(C[cbind(jj[[k]][sa$si], seq_len(ncol(C)))] - sa$n)),
      n_distinct_combos = n_distinct(jj[[k]]),
      dsd_C2 = 100 * (sd(e[[k]]) - sd(e$C2)), dsd_C2_lo = 100 * pct(dC2)[1], dsd_C2_hi = 100 * pct(dC2)[2],
      dsd_C2_bca_lo = 100 * bc2[["lo"]], dsd_C2_bca_hi = 100 * bc2[["hi"]],
      dsd_video = 100 * (sd(e[[k]]) - sd(e$video_pop)), dsd_video_lo = 100 * pct(dV)[1], dsd_video_hi = 100 * pct(dV)[2],
      dsd_video_bca_lo = 100 * bcv[["lo"]], dsd_video_bca_hi = 100 * bcv[["hi"]])
    g <- G[jj[[k]], , drop = FALSE]
    s13_params[[length(s13_params) + 1]] <- tibble(analysis = A$code, detector = dn, objective = ob, subject = sa$subs, j = jj[[k]],
      params = apply(g, 1, function(r) paste(names(g), r, sep = "=", collapse = "; ")))
    if (ob == "mae") {        # the primary objective must reproduce the author's paired differences of this analysis
      au <- sensp %>% filter(analysis == A$label, a == paste(DETLAB[[dn]], "/ population"))
      au_c2 <- au %>% filter(grepl("^C2", b)); au_v <- au %>% filter(grepl("^Oracle", b))
      dd <- c(sd(e[[k]]) - sd(e$C2) - au_c2$d_sd, pct(dC2) - c(au_c2$d_sd_lo, au_c2$d_sd_hi), sd(e[[k]]) - sd(e$video_pop) - au_v$d_sd)
      s13_check[[length(s13_check) + 1]] <- tibble(analysis = A$code, detector = dn, max_abs_diff_vs_step06 = max(abs(dd)))
      if (length(dd) != 4 || max(abs(dd)) > 1e-9) stop("primary objective does not reproduce step06 for ", A$code, " ", dn)
    }
  }
}
s13 <- bind_rows(s13); s13_params <- bind_rows(s13_params); s13_check <- bind_rows(s13_check)
write_csv(s13, file.path(DERIVED, "step10b_s13_results.csv"))
write_csv(s13_params, file.path(DERIVED, "step10b_s13_params_by_fold.csv"))
write_csv(s13_check, file.path(DERIVED, "step10b_s13_check_primary_objective.csv"))
cat("S13 done\n")

# ---------------------------------------------------------------- bootstrap with complete re-selection (primary analysis)
OBJ_B <- list(W1 = c("mae", "relmae", "rmse", "sdlog"), W2 = c("mae", "relmae", "rmse", "sdlog"), W3 = c("mae", "rmse"))
stats_of <- function(e, pos) { x <- lapply(e, function(v) v[pos]); c(setNames(sapply(x, sd), paste0("sd:", names(x))), setNames(sapply(x, mean), paste0("bias:", names(x)))) }
BR <- do.call(rbind, mclapply(seq_len(ncol(idx)), function(b) {
  w <- tabulate(idx[, b], nbins = 20); stats_of(run_loso(st, w, OBJ_B, w3A), idx[, b]) }, mc.cores = NCORES))
JK <- do.call(rbind, mclapply(1:20, function(i) { w <- rep(1, 20); w[i] <- 0; stats_of(run_loso(st, w, OBJ_B, w3A), setdiff(1:20, i)) }, mc.cores = NCORES))
stopifnot(!anyNA(BR), !anyNA(JK), nrow(BR) == B_BOOT)
saveRDS(list(BR = BR, JK = JK), file.path(DERIVED, "step10b_boot_reselect.rds"))
BRsd <- function(m) BR[, paste0("sd:", m)]; JKsd <- function(m) JK[, paste0("sd:", m)]
# each Table 2 row -> its column in the re-selection bootstrap (own-mass rows other than the video count are not re-selected here)
RKEY <- c(video_own = "video_own", video_pop = "video_pop", C1_pop = "C1", C2_pop = "C2", C3_pop = "C3", W1_pop = "W1_mae", W2_pop = "W2_mae", W3_pop = "W3_mae")
cat("re-selection bootstrap done\n")

# ---------------------------------------------------------------- interval methods
ci_sd <- map_dfr(names(rows), function(m) {
  e <- rows[[m]]; th <- sd(e); bs <- bsd(e, idx); bc <- bca(th, bs, sapply(1:20, function(i) sd(e[-i]))); cq <- chisq_sd(e); r <- RKEY[m]
  br <- if (!is.na(r)) c(pct(BRsd(r)), bca(th, BRsd(r), JKsd(r))[c("lo", "hi")]) else rep(NA, 4)
  tibble(quantity = paste0("SD ", m), estimate = 100 * th, pct_lo = 100 * pct(bs)[1], pct_hi = 100 * pct(bs)[2], bca_lo = 100 * bc[["lo"]], bca_hi = 100 * bc[["hi"]],
         bca_z0 = bc[["z0"]], bca_a = bc[["a"]], chisq_lo = 100 * cq[["lo"]], chisq_hi = 100 * cq[["hi"]],
         resel_pct_lo = 100 * br[1], resel_pct_hi = 100 * br[2], resel_bca_lo = 100 * br[3], resel_bca_hi = 100 * br[4],
         pm_ratio = NA_real_, pm_lo = NA_real_, pm_hi = NA_real_)
})
PAIRS <- list(c("W1_pop", "C2_pop"), c("W2_pop", "C2_pop"), c("W3_pop", "C2_pop"), c("W1_pop", "video_pop"), c("W2_pop", "video_pop"), c("W3_pop", "video_pop"),
              c("C2_pop", "video_pop"), c("C1_pop", "video_pop"), c("video_pop", "video_own"), c("W1_own", "video_own"), c("W2_own", "video_own"), c("W3_own", "video_own"))
ci_d <- map_dfr(PAIRS, function(p) {
  ea <- rows[[p[1]]]; eb <- rows[[p[2]]]; th <- sd(ea) - sd(eb); bs <- bsd(ea, idx) - bsd(eb, idx)
  bc <- bca(th, bs, sapply(1:20, function(i) sd(ea[-i]) - sd(eb[-i]))); pm <- pitman_morgan(ea, eb); ra <- RKEY[p[1]]; rb <- RKEY[p[2]]
  br <- if (!is.na(ra) && !is.na(rb)) { d <- BRsd(ra) - BRsd(rb); c(pct(d), bca(th, d, JKsd(ra) - JKsd(rb))[c("lo", "hi")]) } else rep(NA, 4)
  tibble(quantity = paste0("dSD ", p[1], " - ", p[2]), estimate = 100 * th, pct_lo = 100 * pct(bs)[1], pct_hi = 100 * pct(bs)[2],
         bca_lo = 100 * bc[["lo"]], bca_hi = 100 * bc[["hi"]], bca_z0 = bc[["z0"]], bca_a = bc[["a"]], chisq_lo = NA_real_, chisq_hi = NA_real_,
         resel_pct_lo = 100 * br[1], resel_pct_hi = 100 * br[2], resel_bca_lo = 100 * br[3], resel_bca_hi = 100 * br[4],
         pm_ratio = pm[["ratio"]], pm_lo = pm[["lo"]], pm_hi = pm[["hi"]])
})
# the same for the energy-aligned objectives (tuning repeated inside every resample with the same objective)
ci_obj <- map_dfr(c("W1_relmae", "W1_rmse", "W1_sdlog", "W2_relmae", "W2_rmse", "W2_sdlog", "W3_rmse"), function(m) map_dfr(c(C2 = "C2", video = "video_pop"), function(r) {
  ea <- pt[[m]]; eb <- pt[[r]]; th <- sd(ea) - sd(eb); bs <- bsd(ea, idx) - bsd(eb, idx)
  bc <- bca(th, bs, sapply(1:20, function(i) sd(ea[-i]) - sd(eb[-i]))); d <- BRsd(m) - BRsd(r); bcr <- bca(th, d, JKsd(m) - JKsd(r))
  tibble(quantity = paste0("dSD ", m, " - ", r), estimate = 100 * th, pct_lo = 100 * pct(bs)[1], pct_hi = 100 * pct(bs)[2], bca_lo = 100 * bc[["lo"]], bca_hi = 100 * bc[["hi"]],
         bca_z0 = bc[["z0"]], bca_a = bc[["a"]], chisq_lo = NA_real_, chisq_hi = NA_real_, resel_pct_lo = 100 * pct(d)[1], resel_pct_hi = 100 * pct(d)[2],
         resel_bca_lo = 100 * bcr[["lo"]], resel_bca_hi = 100 * bcr[["hi"]], pm_ratio = NA_real_, pm_lo = NA_real_, pm_hi = NA_real_)
}))
ci <- bind_rows(ci_sd, ci_d, ci_obj) %>% mutate(width_ratio_resel_vs_pct = (resel_pct_hi - resel_pct_lo) / (pct_hi - pct_lo))
write_csv(ci, file.path(DERIVED, "step10b_ci_methods.csv"))

# Monte Carlo error of the percentile limits (conditional bootstrap), 20 seeds x B in {2000, 10000}
MCP <- list(c("W1_pop", "C2_pop"), c("W2_pop", "C2_pop"), c("W3_pop", "C2_pop"), c("video_pop", "video_own"))
mc <- map_dfr(c(2000L, 10000L), function(B) map_dfr(1:20, function(k) {
  set.seed(SEED + k); ix <- matrix(sample.int(20, 20 * B, replace = TRUE), 20)
  map_dfr(MCP, function(p) { d <- bsd(rows[[p[1]]], ix) - bsd(rows[[p[2]]], ix)
    tibble(B = B, seed = SEED + k, pair = paste(p, collapse = " - "), lo = 100 * pct(d)[1], hi = 100 * pct(d)[2]) })
}))
mc_sum <- mc %>% group_by(B, pair) %>% summarise(lo_mean = mean(lo), lo_mcsd = sd(lo), lo_min = min(lo), lo_max = max(lo),
  hi_mean = mean(hi), hi_mcsd = sd(hi), hi_min = min(hi), hi_max = max(hi), n_seeds_lo_gt0 = sum(lo > 0), .groups = "drop")
write_csv(mc, file.path(DERIVED, "step10b_mc_error_by_seed.csv")); write_csv(mc_sum, file.path(DERIVED, "step10b_mc_error.csv"))
cat("interval methods done\n")

# ---------------------------------------------------------------- long summary for the manuscript
OBJ_NAME <- c(mae = "count MAE (primary)", relmae = "relative count MAE", rmse = "day energy RMSE", sdlog = "SD of day log ratio with |bias| < 10%",
              rmse_std = "day energy RMSE, standard LOSO mass", sdlog_std = "SD of day log ratio, standard LOSO mass")
OBJ_KEY <- c(mae = "countMAE", relmae = "relMAE", rmse = "energyRMSE", sdlog = "SDlog", rmse_std = "energyRMSE_stdmass", sdlog_std = "SDlog_stdmass")
PCT <- "percentage points; 95% percentile cluster bootstrap, B = 2000 (step05_boot_idx)"
sm <- list()
addr <- function(key, analysis, method, scenario, stat, estimate, lo = NA, hi = NA, note = "")
  sm[[length(sm) + 1]] <<- tibble(key = key, analysis = analysis, method = method, scenario = scenario, stat = stat, estimate = estimate, lo = lo, hi = hi, note = note)
for (m in names(rows)) { e <- rows[[m]]; addr(paste0("REF|", m, "|SD"), "Table 2 reference", sub("_(own|pop)$", "", m), ifelse(grepl("own", m), "own bite mass", "population bite mass"),
  "SD", 100 * sd(e), 100 * pct(bsd(e, idx))[1], 100 * pct(bsd(e, idx))[2], PCT)
  addr(paste0("REF|", m, "|bias"), "Table 2 reference", sub("_(own|pop)$", "", m), ifelse(grepl("own", m), "own bite mass", "population bite mass"),
  "bias", 100 * mean(e), 100 * pct(bmean(e, idx))[1], 100 * pct(bmean(e, idx))[2], PCT) }
for (i in seq_len(nrow(s13))) { r <- s13[i, ]; base <- paste0("S13|", r$analysis, "|", r$detector, "|", OBJ_KEY[[r$objective]])
  sc <- paste0("tuning objective: ", OBJ_NAME[[r$objective]])
  addr(paste0(base, "|SD"), r$analysis, r$detector, sc, "SD", r$sd, r$sd_lo, r$sd_hi, paste0(PCT, "; n = ", r$n_subj))
  addr(paste0(base, "|bias"), r$analysis, r$detector, sc, "bias", r$bias, r$bias_lo, r$bias_hi, PCT)
  addr(paste0(base, "|n_over25"), r$analysis, r$detector, sc, "participants beyond 25%", r$n_over25, NA, NA, paste0("count out of ", r$n_subj))
  addr(paste0(base, "|count_MAE"), r$analysis, r$detector, sc, "count MAE", r$count_mae, NA, NA, "bites per segment against the reference count of the analysis")
  addr(paste0(base, "|n_combos"), r$analysis, r$detector, sc, "distinct combinations over folds", r$n_distinct_combos, NA, NA, "count out of 20 (19 in S2) folds")
  addr(paste0(base, "|dSD_vs_C2"), r$analysis, r$detector, sc, "SD difference vs duration x food rate", r$dsd_C2, r$dsd_C2_lo, r$dsd_C2_hi, PCT)
  addr(paste0(base, "|dSD_vs_C2_BCa"), r$analysis, r$detector, sc, "SD difference vs duration x food rate", r$dsd_C2, r$dsd_C2_bca_lo, r$dsd_C2_bca_hi, "percentage points; BCa, same resamples, jackknife over subjects")
  addr(paste0(base, "|dSD_vs_video"), r$analysis, r$detector, sc, "SD difference vs video count", r$dsd_video, r$dsd_video_lo, r$dsd_video_hi, PCT) }
CI_NOTE <- c(pct = PCT, bca = "percentage points; BCa on the same 2000 resamples, acceleration from the jackknife over subjects (tuning fixed)",
             chisq = "percentage points; normal-theory chi-square interval, 19 df",
             resel_pct = "percentage points; percentile, bootstrap with complete re-selection of tuning and constants (same 2000 resamples, LOSO by subject identity)",
             resel_bca = "percentage points; BCa of the re-selection bootstrap, jackknife with re-selection")
for (i in seq_len(nrow(ci))) { r <- ci[i, ]; q <- sub("^(SD|dSD) ", "", r$quantity); st_ <- if (startsWith(r$quantity, "SD")) "SD" else "dSD"
  for (mth in c("pct", "bca", "chisq", "resel_pct", "resel_bca")) { lo <- r[[paste0(mth, "_lo")]]; hi <- r[[paste0(mth, "_hi")]]
    if (!is.na(lo)) addr(paste0("CI|", st_, "|", gsub(" ", "", q), "|", mth), "Interval methods (primary analysis)", q, mth, st_, r$estimate, lo, hi, CI_NOTE[[mth]]) }
  if (!is.na(r$pm_ratio)) addr(paste0("CI|SDratio|", gsub(" ", "", q), "|pitman_morgan"), "Interval methods (primary analysis)", q, "pitman_morgan", "ratio of paired SDs",
                               r$pm_ratio, r$pm_lo, r$pm_hi, "ratio (unitless); Pitman-Morgan normal-theory interval for paired variances")
  if (!is.na(r$width_ratio_resel_vs_pct)) addr(paste0("CI|widthratio|", gsub(" ", "", q)), "Interval methods (primary analysis)", q, "resel_pct vs pct", "interval width ratio",
                                               r$width_ratio_resel_vs_pct, NA, NA, "ratio (unitless) of percentile interval widths, re-selection over tuning fixed") }
for (i in seq_len(nrow(mc_sum))) { r <- mc_sum[i, ]; q <- gsub(" ", "", r$pair)
  addr(paste0("MC|", q, "|lower|B", r$B), "Monte Carlo error", r$pair, paste0("B = ", r$B), "lower percentile limit", r$lo_mean, r$lo_min, r$lo_max,
       sprintf("percentage points; mean (min, max) over 20 seeds; MC SD %.2f; seeds with lower limit > 0: %d", r$lo_mcsd, r$n_seeds_lo_gt0))
  addr(paste0("MC|", q, "|upper|B", r$B), "Monte Carlo error", r$pair, paste0("B = ", r$B), "upper percentile limit", r$hi_mean, r$hi_min, r$hi_max,
       sprintf("percentage points; mean (min, max) over 20 seeds; MC SD %.2f", r$hi_mcsd)) }
summ_tab <- bind_rows(sm)
stopifnot(!anyDuplicated(summ_tab$key), !any(grepl("[\u2013\u2014]", unlist(summ_tab))))
write_csv(summ_tab, file.path(DERIVED, "step10b_summary.csv"))

# ---------------------------------------------------------------- figure: W - C2 by tuning objective and interval method
fo <- tibble(detector = c(rep("W1", 4), rep("W2", 4), "W3", "W3"), objective = c("mae", "relmae", "rmse", "sdlog", "mae", "relmae", "rmse", "sdlog", "mae", "rmse"))
DETN <- c(W1 = "Wrist: roll velocity (Dong)", W2 = "Wrist: pitch peaks", W3 = "Wrist: LightGBM events")  # display labels only
OBJN <- c(mae = "count MAE (primary)", relmae = "relative count MAE", rmse = "day energy RMSE", sdlog = "SD log ratio, abs(bias) < 10%")
fd <- pmap_dfr(fo, function(detector, objective) {
  q <- if (objective == "mae") paste0("dSD ", detector, "_pop - C2_pop") else paste0("dSD ", detector, "_", objective, " - C2")
  r <- ci %>% filter(quantity == q); stopifnot(nrow(r) == 1)
  tibble(detector, objective, label = paste0(DETN[[detector]], "; ", OBJN[[objective]]), est = r$estimate,
         method = c("Percentile, tuning fixed (manuscript)", "BCa, tuning fixed", "Percentile, tuning repeated in resamples", "BCa, tuning repeated in resamples"),
         lo = c(r$pct_lo, r$bca_lo, r$resel_pct_lo, r$resel_bca_lo), hi = c(r$pct_hi, r$bca_hi, r$resel_pct_hi, r$resel_bca_hi))
}) %>% mutate(label = factor(label, levels = rev(unique(label))),
              method = factor(method, levels = c("Percentile, tuning fixed (manuscript)", "BCa, tuning fixed", "Percentile, tuning repeated in resamples", "BCa, tuning repeated in resamples")))
COLM <- setNames(unname(OKABE[c("grey", "blue", "orange", "vermillion")]), levels(fd$method))
theme_paper <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), axis.text = element_text(size = 6.5),
  legend.text = element_text(size = 7), legend.title = element_blank(), plot.title = element_text(size = 8, hjust = 0), legend.position = "bottom")
pf <- ggplot(fd, aes(y = label, colour = method)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.55, orientation = "y", position = position_dodge(width = 0.7)) +
  geom_point(aes(x = est), size = 1.1, position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = COLM) + guides(colour = guide_legend(ncol = 2, reverse = FALSE)) +
  labs(x = "Difference in day-level SD, detector minus duration x food bite rate (pp; positive = detector worse)", y = NULL,
       title = "Paired SD difference by tuning objective and interval method (population bite mass, n = 20)") + theme_paper +
  theme(plot.margin = margin(5.5, 30, 5.5, 5.5))   # wider right margin: the x-axis title is not cut after the longer method labels
ggsave(file.path(FIGURES, "figS_tuning_objective.pdf"), pf, width = 7, height = 5, device = cairo_pdf)
ggsave(file.path(FIGURES, "figS_tuning_objective.png"), pf, width = 7, height = 5, dpi = 300)

write_manifest(file.path(DERIVED, "input_manifest_step10b.csv"))
cat("10b_tuning_objective.R done\n")
