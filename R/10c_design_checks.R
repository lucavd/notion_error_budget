# 10c_design_checks.R: post hoc design and heterogeneity checks requested by the internal review (second round).
# S16 wrist-derived duration control (definition c: first-to-last classifier event in the segment)
# S17 LOSO multiplicative food-level correction of detector counts (k_{-s,f})
# S18 menu-stratified bootstrap of the main paired differences
# J   subject jackknife of SDs and paired differences
# K   count error by food and cutlery (mixed model), compensation of food errors within the day
# T   tolerance curve (5-50%) and MAPE
# Reads only derived files (seg_all.rds, events_ml.rds, lab.rds, step04_loso_params.csv, step04_ml_params.csv,
# step05_boot_idx.rds); writes only data/derived/step10c_* and figures/step10c_*.
# Run from the project root: Rscript R/10c_design_checks.R > data/derived/step10c_run.txt 2>&1
source("R/00_setup.R")
suppressPackageStartupMessages({library(lme4); library(patchwork)})

rd <- function(name) { p <- file.path(DERIVED, name); log_input(p); if (grepl("\\.rds$", p)) readRDS(p) else read_csv(p, show_col_types = FALSE) }
seg <- rd("seg_all.rds") %>% arrange(subject, meal, food)
em  <- rd("events_ml.rds")
lab <- rd("lab.rds")
w12 <- rd("step04_loso_params.csv")
w3p <- rd("step04_ml_params.csv")
idx <- rd("step05_boot_idx.rds")
stopifnot(nrow(seg) == 140, dim(idx) == c(20, B_BOOT), length(em$W3_intervals) == 140,
          all(sapply(em$W3_intervals, nrow) == seg$n_W3), all(sapply(em$probs, length) == seg$n_samples))
subs <- sort(unique(seg$subject)); stopifnot(length(subs) == 20)
menu_s <- seg %>% distinct(subject, arm) %>% arrange(subject) %>% pull(arm) %>% toupper()
cutl <- lab %>% count(food, cutlery) %>% group_by(food) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>% select(food, cutlery)
seg <- seg %>% left_join(cutl, by = "food") %>% mutate(menu = toupper(arm))
stopifnot(!anyNA(seg$cutlery))
q025 <- function(x) pct_ci(x)[1]; q975 <- function(x) pct_ci(x)[2]

# ---------------------------------------------------------------- LOSO helpers
loso_rate <- function(dur) {                      # count = duration x pooled bites per unit duration of the same food (other subjects)
  out <- numeric(nrow(seg))
  for (s in subs) { tr <- seg$subject != s; te <- !tr
    rf <- tapply(seg$n_A[tr], seg$food[tr], sum) / tapply(dur[tr], seg$food[tr], sum); out[te] <- dur[te] * rf[seg$food[te]] }
  out
}
loso_k <- function(nh, grp) {                     # k_{-s,g} = sum(detector count) / sum(video count), other subjects in group g
  k <- numeric(nrow(seg))
  for (s in subs) { tr <- seg$subject != s; te <- !tr
    kk <- tapply(nh[tr], grp[tr], sum) / tapply(seg$n_A[tr], grp[tr], sum); k[te] <- kk[as.character(grp[te])] }
  k
}
seg$dur_c <- sapply(em$W3_intervals, function(m) if (nrow(m)) max(m[, 2]) - min(m[, 1]) else 0)
seg$n_Dc  <- loso_rate(seg$dur_c)
for (m in c("W1", "W2", "W3")) seg[[paste0("n_", m, "k")]] <- seg[[paste0("n_", m)]] / loso_k(seg[[paste0("n_", m)]], seg$food)

COLS <- c(video = "n_A", C1 = "n_C1", C2 = "n_C2", W1 = "n_W1", W2 = "n_W2", W3 = "n_W3", Dc = "n_Dc", W1k = "n_W1k", W2k = "n_W2k", W3k = "n_W3k")
MASS <- c(pop = "m_pop", own = "m_subj")
day_e <- function(cn, mn) seg %>% mutate(est = .data[[cn]] * .data[[mn]] * dens) %>% group_by(subject) %>%
  summarise(e = (sum(est) - sum(kcal)) / sum(kcal), .groups = "drop") %>% arrange(subject) %>% pull(e)
E <- list(); for (m in names(COLS)) for (sc in names(MASS)) E[[paste(m, sc)]] <- day_e(COLS[[m]], MASS[[sc]])

# ---------------------------------------------------------------- summary collector (pp for percentages)
S <- list()
add <- function(analysis, method, scenario, stat, est, lo = NA_real_, hi = NA_real_, note = "") {
  key <- paste(analysis, method, paste0(stat, if (nzchar(scenario)) paste0("_", scenario) else ""), sep = "|")
  S[[length(S) + 1]] <<- tibble(key = key, analysis = analysis, method = method, scenario = scenario, stat = stat,
                                estimate = unname(est), lo = unname(lo), hi = unname(hi), note = note)
}
boot_sd <- function(e, ix = idx) apply(ix, 2, function(ii) sd(e[ii]))
boot_mean <- function(e, ix = idx) apply(ix, 2, function(ii) mean(e[ii]))
row_stats <- function(analysis, m, sc, note = "") { e <- E[[paste(m, sc)]]; bs <- boot_sd(e); bb <- boot_mean(e)
  add(analysis, m, sc, "SD", 100 * sd(e), 100 * q025(bs), 100 * q975(bs), paste("pp; 95% percentile cluster bootstrap, step05_boot_idx.rds", note))
  add(analysis, m, sc, "bias", 100 * mean(e), 100 * q025(bb), 100 * q975(bb), paste("pp; 95% percentile cluster bootstrap, step05_boot_idx.rds", note))
  add(analysis, m, sc, "n_over25", sum(abs(e) > 0.25), note = "participants out of 20 with |e| > 25%") }
pdiff <- function(analysis, a, b, sc, ix = idx, note = "") {
  ea <- E[[paste(a, sc)]]; eb <- E[[paste(b, sc)]]
  bs <- apply(ix, 2, function(ii) sd(ea[ii]) - sd(eb[ii])); bb <- apply(ix, 2, function(ii) mean(ea[ii]) - mean(eb[ii]))
  add(analysis, paste0(a, "-", b), sc, "dSD", 100 * (sd(ea) - sd(eb)), 100 * q025(bs), 100 * q975(bs), paste("pp; paired", note))
  add(analysis, paste0(a, "-", b), sc, "dbias", 100 * (mean(ea) - mean(eb)), 100 * q025(bb), 100 * q975(bb), paste("pp; paired", note))
  invisible(c(sd(ea) - sd(eb), q025(bs), q975(bs)))
}

# ---------------------------------------------------------------- 0. reference rows (values updated 2026-09-26 after the portion correction) (stop if not reproduced within 0.05 pp)
ref <- c("video pop" = 27.9, "C2 pop" = 26.6, "W1 pop" = 36.4, "W2 pop" = 39.6, "W3 pop" = 33.4)
got <- sapply(names(ref), function(k) 100 * sd(E[[k]]))
d0 <- pdiff("REF", "W1", "C2", "pop", note = "reference row, manuscript +9.8 (+1.9 to +18.8)")
chk <- c(got - ref, 100 * d0 - c(9.8, 1.9, 18.8))
print(round(c(got, 100 * d0), 3))
if (any(abs(chk) > 0.05 + 1e-9)) stop("reference rows not reproduced within 0.05 pp: ", paste(round(chk, 3), collapse = ", "))
for (m in c("video", "C2", "W1", "W2", "W3")) for (sc in names(MASS)) row_stats("REF", m, sc, "(reference row)")
for (p in list(c("W2", "C2"), c("W3", "C2"), c("W1", "video"), c("W2", "video"), c("W3", "video"), c("C2", "video")))
  pdiff("REF", p[1], p[2], "pop", note = "reference row")

# ---------------------------------------------------------------- S16 wrist-derived duration (definition c)
LEAK <- "second-order leakage: the rate uses the classifier intervals of the other 19 subjects, whose LOSO models were trained with the evaluated subject"
add("S16", "Dc", "", "cor_log_duration_wrist_video", cor(log(pmax(seg$dur_c, 1 / FS)), log(seg$dur_s)), note = "Pearson r over 140 segments, log durations (zero durations floored at one sample)")
add("S16", "Dc", "", "n_segments_no_event", sum(seg$dur_c == 0), note = "segments with no classifier event (count 0)")
add("S16", "Dc", "", "count_MAE", mean(abs(seg$n_Dc - seg$n_A)), note = "bites per segment vs video count")
for (sc in names(MASS)) { row_stats("S16", "Dc", sc, paste(";", LEAK))
  for (cmp in c("C2", "W3", "video")) pdiff("S16", "Dc", cmp, sc, note = paste("2000 author resamples;", LEAK)) }
Et <- seg %>% group_by(subject) %>% summarise(E = sum(kcal), .groups = "drop") %>% arrange(subject) %>% pull(E)
dayE <- function(cn, mn) seg %>% group_by(subject) %>% summarise(E = sum(.data[[cn]] * .data[[mn]] * dens), .groups = "drop") %>% arrange(subject) %>% pull(E)
Rt <- log(dayE("n_A", "m_subj") / Et); St <- log(dayE("n_A", "m_pop") / dayE("n_A", "m_subj"))
for (m in c("C2", "W3", "Dc")) { Ct <- log(dayE(COLS[[m]], "m_pop") / dayE("n_A", "m_pop"))
  cb <- apply(idx, 2, function(ii) cor(Ct[ii], Rt[ii] + St[ii])); vb <- apply(idx, 2, function(ii) var(Ct[ii]))
  add("S16", m, "pop", "cor_C_RS", cor(Ct, Rt + St), q025(cb), q975(cb), "correlation of the counting term with R + S (log scale), percentile bootstrap")
  add("S16", m, "pop", "var_C", var(Ct), q025(vb), q975(vb), "variance of the counting term (log scale), percentile bootstrap") }

# ---------------------------------------------------------------- S17 LOSO food-level count correction
LEAK17 <- "k_{-s,f} from the other subjects' LOSO counts (second-order leakage for tuning/training that included s)"
for (m in c("W1", "W2", "W3")) {
  k <- loso_k(seg[[paste0("n_", m)]], seg$food)
  add("S17", paste0(m, "k"), "", "k_range", NA, min(k), max(k), "min-max of k_{-s,f} over 140 segments (ratio)")
  add("S17", paste0(m, "k"), "", "count_MAE", mean(abs(seg[[paste0("n_", m, "k")]] - seg$n_A)), note = "bites per segment vs video count")
  for (sc in names(MASS)) { row_stats("S17", paste0(m, "k"), sc, paste(";", LEAK17))
    for (cmp in c("C2", "video")) pdiff("S17", paste0(m, "k"), cmp, sc, note = paste("2000 author resamples;", LEAK17))
    pdiff("S17", paste0(m, "k"), m, sc, note = "corrected minus uncorrected") } }
cmb <- function(d, cols) { key <- do.call(paste, d[cols]); tb <- sort(table(key), decreasing = TRUE); c(n_modal = unname(tb[1]), n_distinct = length(tb)) }
x1 <- cmb(w12 %>% filter(method == "W1"), c("T1", "T2", "T3", "T4", "sig", "sgn"))
x2 <- cmb(w12 %>% filter(method == "W2"), c("P", "D", "sig"))
x3 <- cmb(w3p, c("sig", "th", "mind", "gap"))
add("S17", "W1", "", "folds_with_modal_parameters", x1[["n_modal"]], note = sprintf("of 20 folds (%d distinct combinations): where the combination is the same, the other subjects' W1 counts do not depend on s", x1[["n_distinct"]]))
add("S17", "W2", "", "folds_with_modal_parameters", x2[["n_modal"]], note = sprintf("of 20 folds (%d distinct combinations)", x2[["n_distinct"]]))
add("S17", "W3", "", "folds_with_modal_postprocessing", x3[["n_modal"]], note = sprintf("of 20 folds (%d distinct combinations); W3 models are refitted in every fold, so leakage is not excluded", x3[["n_distinct"]]))

# ---------------------------------------------------------------- S18 menu-stratified bootstrap
set.seed(SEED)
iA <- which(menu_s == "A"); iB <- which(menu_s == "B"); stopifnot(length(iA) == 10, length(iB) == 10)
sidx <- replicate(B_BOOT, c(iA[sample.int(10, 10, TRUE)], iB[sample.int(10, 10, TRUE)]))
for (p in list(c("W1", "C2"), c("W2", "C2"), c("W3", "C2"), c("W1", "video"), c("W2", "video"), c("W3", "video"), c("C2", "video")))
  pdiff("S18", p[1], p[2], "pop", ix = sidx, note = "menu-stratified bootstrap (10 + 10, B_BOOT, seed SEED)")
{ ea <- E[["video pop"]]; eb <- E[["video own"]]; bs <- apply(sidx, 2, function(ii) sd(ea[ii]) - sd(eb[ii]))
  add("S18", "video pop-video own", "", "dSD", 100 * (sd(ea) - sd(eb)), 100 * q025(bs), 100 * q975(bs), "pp; paired, menu-stratified bootstrap") }
for (m in c("video", "C2", "W1", "W2", "W3", "W1k", "W2k", "W3k")) { e <- E[[paste(m, "pop")]]
  for (mn in c("A", "B")) { rows <- if (mn == "A") 1:10 else 11:20; bb <- apply(sidx[rows, ], 2, function(ii) mean(e[ii]))
    add("S18", m, "pop", paste0("bias_menu", mn), 100 * mean(e[menu_s == mn]), 100 * q025(bb), 100 * q975(bb), "pp; bootstrap within menu (n = 10)") }
  bd <- apply(sidx, 2, function(ii) { g <- menu_s[ii]; mean(e[ii][g == "B"]) - mean(e[ii][g == "A"]) })
  add("S18", m, "pop", "bias_B_minus_A", 100 * (mean(e[menu_s == "B"]) - mean(e[menu_s == "A"])), 100 * q025(bd), 100 * q975(bd), "pp; menu-stratified bootstrap") }

# ---------------------------------------------------------------- J jackknife
JR <- c(paste(c("video", "C2", "W1", "W2", "W3"), "pop"), paste(c("video", "C2", "W1", "W2", "W3"), "own"))
JP <- list(c("W1 pop", "C2 pop"), c("W2 pop", "C2 pop"), c("W3 pop", "C2 pop"), c("W1 pop", "video pop"), c("W2 pop", "video pop"),
           c("W3 pop", "video pop"), c("C2 pop", "video pop"), c("video pop", "video own"))
jk <- list()
for (j in 1:20) {
  for (k in JR) jk[[length(jk) + 1]] <- tibble(left_out = subs[j], quantity = paste("SD", k), full = sd(E[[k]]), jack = sd(E[[k]][-j]))
  for (p in JP) jk[[length(jk) + 1]] <- tibble(left_out = subs[j], quantity = paste0("dSD ", p[1], "-", p[2]), full = sd(E[[p[1]]]) - sd(E[[p[2]]]),
                                               jack = sd(E[[p[1]]][-j]) - sd(E[[p[2]]][-j])) }
jk <- bind_rows(jk) %>% mutate(change = jack - full)
write_csv(jk, file.path(DERIVED, "step10c_jackknife.csv"))
for (q in unique(jk$quantity)) { d <- jk %>% filter(quantity == q); i <- which.max(abs(d$change))
  mq <- gsub(" ", "_", sub("^(SD|dSD) ", "", q)); st <- sub(" .*", "", q)
  add("J", mq, "", paste0(st, "_max_abs_change"), 100 * abs(d$change[i]), note = paste0("pp; leave-one-subject-out, largest change when subject ", d$left_out[i], " is removed (", sprintf("%+.1f", 100 * d$change[i]), " pp)"))
  add("J", mq, "", paste0(st, "_jack_range"), NA, 100 * min(d$jack), 100 * max(d$jack), "pp; range of the 20 leave-one-out values")
  flip <- d %>% filter(sign(jack) != sign(full))
  if (nrow(flip)) add("J", mq, "", paste0(st, "_without_sign_flip_subject"), 100 * flip$jack[1], note = paste0("pp; value without subject ", paste(flip$left_out, collapse = ","), " (sign reversed)")) }

# ---------------------------------------------------------------- K count error by food and cutlery
cf <- list()
for (m in c("W1", "W2", "W3")) { nh <- seg[[paste0("n_", m)]]
  d <- seg %>% mutate(nh = nh, y = log((nh + 0.5) / (n_A + 0.5)), err = nh - n_A, rel = (nh - n_A) / n_A,
                      cutlery = factor(cutlery, levels = c("fork", "hand", "spoon")))
  per_s <- d %>% group_by(subject) %>% summarise(se = sum(err), ns = n(), .groups = "drop") %>% arrange(subject)
  bb <- apply(idx, 2, function(ii) sum(per_s$se[ii]) / sum(per_s$ns[ii]))
  add("K", m, "", "mean_count_error", mean(d$err), q025(bb), q975(bb), "bites per segment (detector - video); cluster bootstrap")
  fit <- lmer(y ~ cutlery + (1 | subject) + (1 | food), data = d, REML = TRUE); ci <- confint(fit, method = "Wald")
  add("K", m, "", "lmm_spoon_vs_fork", fixef(fit)[["cutleryspoon"]], ci["cutleryspoon", 1], ci["cutleryspoon", 2], "log ratio of (count + 0.5), Wald 95% CI, lmer REML")
  add("K", m, "", "lmm_hand_vs_fork", fixef(fit)[["cutleryhand"]], ci["cutleryhand", 1], ci["cutleryhand", 2], "log ratio of (count + 0.5), Wald 95% CI, lmer REML")
  f0 <- lmer(y ~ 1 + (1 | subject) + (1 | food), data = d, REML = FALSE); f1 <- update(fit, REML = FALSE); lr <- anova(f0, f1)
  add("K", m, "", "lmm_LRT_cutlery_p", lr$`Pr(>Chisq)`[2], note = sprintf("likelihood-ratio test of cutlery, chi2 = %.2f, df = 2", lr$Chisq[2]))
  pf <- d %>% group_by(food, food_name, cutlery) %>% summarise(mean_rel_err = mean(rel), mean_err = mean(err), n_seg = n(), .groups = "drop") %>% mutate(method = m)
  cf[[m]] <- pf
  add("K", m, "", "food_mean_rel_err_min", 100 * min(pf$mean_rel_err), note = paste("%; food:", pf$food_name[which.min(pf$mean_rel_err)]))
  add("K", m, "", "food_mean_rel_err_max", 100 * max(pf$mean_rel_err), note = paste("%; food:", pf$food_name[which.max(pf$mean_rel_err)]))
  add("K", m, "", "n_foods_overcounted", sum(pf$mean_rel_err > 0), note = "foods (of 13) with positive mean relative count error")
  d$dk <- d$err * d$m_subj * d$dens
  comp <- function(ii) { vd <- 0; vs <- 0
    for (mn in c("A", "B")) { ss <- subs[ii][menu_s[ii] == mn]
      w <- d %>% filter(menu == mn) %>% select(subject, food, dk) %>% pivot_wider(names_from = food, values_from = dk)
      W <- as.matrix(w[match(ss, w$subject), -1]); vd <- vd + var(rowSums(W)); vs <- vs + sum(apply(W, 2, var)) }
    vd / vs }
  bc <- apply(sidx, 2, comp)
  add("K", m, "", "ratio_var_day_over_sum_var_food", comp(1:20), q025(bc), q975(bc), "ratio; kcal-scale count error with own bite mass, within menu; menu-stratified bootstrap; > 1 means no compensation") }
write_csv(bind_rows(cf), file.path(DERIVED, "step10c_count_error_by_food.csv"))

# ---------------------------------------------------------------- T tolerance curve
TH <- seq(0.05, 0.50, by = 0.01)
auc <- function(e) mean(sapply(TH, function(t) mean(abs(e) <= t)))
tol <- map_dfr(c("video", "C2", "W1", "W2", "W3", "Dc"), function(m) { e <- E[[paste(m, "pop")]]
  tibble(method = m, thr = TH, prop_within = sapply(TH, function(t) mean(abs(e) <= t)), n_beyond = sapply(TH, function(t) sum(abs(e) > t))) })
write_csv(tol, file.path(DERIVED, "step10c_tolerance_curve.csv"))
for (m in c("video", "C2", "W1", "W2", "W3")) { e <- E[[paste(m, "pop")]]
  a <- apply(idx, 2, function(ii) auc(e[ii])); b <- apply(idx, 2, function(ii) mean(abs(e[ii])))
  add("T", m, "pop", "AUC_tolerance", auc(e), q025(a), q975(a), "mean proportion within tolerance over 5-50% (1 pp steps); percentile bootstrap")
  add("T", m, "pop", "MAPE", 100 * mean(abs(e)), 100 * q025(b), 100 * q975(b), "pp; mean absolute day-level relative error") }
for (p in list(c("W1", "C2"), c("W2", "C2"), c("W3", "C2"), c("W3", "video"))) { ea <- E[[paste(p[1], "pop")]]; eb <- E[[paste(p[2], "pop")]]
  a <- apply(idx, 2, function(ii) auc(ea[ii]) - auc(eb[ii])); b <- apply(idx, 2, function(ii) mean(abs(ea[ii])) - mean(abs(eb[ii])))
  add("T", paste0(p[1], "-", p[2]), "pop", "dAUC_tolerance", auc(ea) - auc(eb), q025(a), q975(a), "difference in proportion units; paired")
  add("T", paste0(p[1], "-", p[2]), "pop", "dMAPE", 100 * (mean(abs(ea)) - mean(abs(eb))), 100 * q025(b), 100 * q975(b), "pp; paired")
  tt <- tol %>% filter(method %in% p) %>% select(method, thr, n_beyond) %>% pivot_wider(names_from = method, values_from = n_beyond)
  dd <- tt[[p[1]]] - tt[[p[2]]]
  add("T", paste0(p[1], "-", p[2]), "pop", "n_thresholds_first_fewer_beyond", sum(dd < 0),
      note = sprintf("of 46 thresholds; fewer at %s; ties %d; more %d", paste(sprintf("%.0f%%", 100 * tt$thr[dd < 0]), collapse = " "), sum(dd == 0), sum(dd > 0))) }

summ <- bind_rows(S)
stopifnot(!anyDuplicated(summ$key))
write_csv(summ, file.path(DERIVED, "step10c_summary.csv"))
write_csv(tibble(subject = subs, menu = menu_s, !!!lapply(E, identity)), file.path(DERIVED, "step10c_day_errors.csv"))

# ---------------------------------------------------------------- figures
theme_paper <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 6.5),
  plot.title = element_text(size = 8, face = "bold", hjust = 0), legend.text = element_text(size = 7),
  strip.background = element_blank(), strip.text = element_text(size = 7.5, hjust = 0))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
LABM <- c(video = "Video count (oracle)", C2 = "Duration x food bite rate", W1 = "Wrist: roll velocity (Dong)", W2 = "Wrist: pitch peaks",
          W3 = "Wrist: LightGBM events", Dc = "Wrist duration (first to last event)", W1k = "Wrist: roll velocity (Dong), food-corrected",
          W2k = "Wrist: pitch peaks, food-corrected", W3k = "Wrist: LightGBM events, food-corrected")
GRP <- c(video = "Video", C2 = "Video", W1 = "Wrist count", W2 = "Wrist count", W3 = "Wrist count", Dc = "Wrist duration",
         W1k = "Wrist count, LOSO food correction", W2k = "Wrist count, LOSO food correction", W3k = "Wrist count, LOSO food correction")
COLG <- c(Video = unname(OKABE["blue"]), `Wrist count` = unname(OKABE["black"]), `Wrist duration` = unname(OKABE["vermillion"]),
          `Wrist count, LOSO food correction` = unname(OKABE["green"]))
sdtab <- map_dfr(names(LABM), function(m) { e <- E[[paste(m, "pop")]]; bs <- boot_sd(e)
  tibble(m = m, sd = sd(e), lo = q025(bs), hi = q975(bs)) }) %>% mutate(lab = factor(LABM[m], levels = rev(LABM)), grp = GRP[m])
pA <- ggplot(sdtab, aes(sd, lab, colour = grp)) +
  geom_vline(xintercept = sd(E[["C2 pop"]]), linetype = 3, colour = OKABE["blue"]) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.4) + geom_point(size = 1.8) +
  scale_colour_manual(values = COLG, name = NULL) + scale_x_continuous(labels = scales::percent) +
  labs(x = "Day-level SD of relative error (95% CI), population bite mass", y = NULL,
       title = "a  Neither wrist duration nor LOSO food correction beats video duration") +
  theme_paper + theme(legend.position = "bottom", panel.grid.major.y = element_blank(), plot.title.position = "plot") + guides(colour = guide_legend(nrow = 2))
SHORT <- c(W1 = "Roll velocity", W2 = "Pitch peaks", W3 = "LightGBM", Dc = "Wrist duration", W1k = "Roll velocity corr.", W2k = "Pitch peaks corr.", W3k = "LightGBM corr.")
dd <- summ %>% filter(stat == "dSD", scenario == "pop", method %in% c("Dc-C2", "W1k-C2", "W2k-C2", "W3k-C2", "Dc-W3")) %>%
  bind_rows(summ %>% filter(analysis == "REF", stat == "dSD", method %in% c("W1-C2", "W2-C2", "W3-C2"))) %>%
  mutate(a = sub("-.*", "", method), lab = paste(SHORT[a], "-", c(C2 = "video duration", W3 = "LightGBM")[sub(".*-", "", method)]),
         grp = GRP[a]) %>% mutate(lab = factor(lab, levels = rev(unique(lab[order(match(a, names(LABM)))]))))
pB <- ggplot(dd, aes(estimate, lab, colour = grp)) + geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.4) + geom_point(size = 1.8) +
  scale_colour_manual(values = COLG, guide = "none") +
  labs(x = "Difference in SD, pp (95% CI)", y = NULL, title = "b  Paired differences in SD") +
  theme_paper + theme(panel.grid.major.y = element_blank())
save_fig(pA + pB + plot_layout(widths = c(1, 0.8)), "step10c_duration_correction", 7.5, 3.8)

mb <- summ %>% filter(analysis == "S18", stat %in% c("bias_menuA", "bias_menuB"), method %in% c("video", "C2", "W1", "W2", "W3", "W1k", "W2k", "W3k")) %>%
  mutate(menu = paste("Menu", sub("bias_menu", "", stat)), lab = factor(LABM[method], levels = rev(LABM[c("video", "C2", "W1", "W1k", "W2", "W2k", "W3", "W3k")])),
         yy = as.numeric(lab) + ifelse(menu == "Menu A", 0.15, -0.15))
pM <- ggplot(mb, aes(estimate, yy, colour = menu)) + geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.12, linewidth = 0.4) +
  geom_point(size = 1.6) +
  scale_y_continuous(breaks = seq_along(levels(mb$lab)), labels = levels(mb$lab)) +
  scale_colour_manual(values = c(`Menu A` = unname(OKABE["blue"]), `Menu B` = unname(OKABE["vermillion"])), name = NULL) +
  labs(x = "Day-level bias, % (95% CI, participants resampled within menu), population bite mass", y = NULL,
       title = "Rule-based detectors over-estimate menu B; LOSO food correction removes most of the gap") +
  theme_paper + theme(legend.position = "bottom", panel.grid.major.y = element_blank(), plot.title.position = "plot")
save_fig(pM, "step10c_menu", 6.5, 3.6)

jq <- c("dSD W1 pop-C2 pop" = "Roll velocity - video duration", "dSD W2 pop-C2 pop" = "Pitch peaks - video duration",
        "dSD W3 pop-C2 pop" = "LightGBM - video duration", "dSD W3 pop-video pop" = "LightGBM - video count",
        "dSD video pop-video own" = "Video count: population - own mass", "dSD C2 pop-video pop" = "Video duration - video count")
jd <- jk %>% filter(quantity %in% names(jq)) %>% mutate(lab = factor(jq[quantity], levels = rev(jq)), big = abs(change) > 0.03 | sign(jack) != sign(full))
pJ <- ggplot(jd, aes(100 * jack, lab)) + geom_vline(xintercept = 0, linetype = 3) +
  geom_tile(data = jd %>% distinct(lab, full), aes(x = 100 * full, y = lab, width = 6, height = 0.6), fill = "grey92", inherit.aes = FALSE) +
  geom_point(aes(colour = big), position = position_jitter(height = 0.12, width = 0, seed = SEED), size = 1.2) +
  geom_point(data = jd %>% distinct(lab, full), aes(x = 100 * full, y = lab), shape = 124, size = 5, inherit.aes = FALSE) +
  geom_text(data = jd %>% filter(big) %>% group_by(lab) %>% mutate(vj = ifelse(row_number() %% 2 == 1, -0.9, 1.9)) %>% ungroup(),
            aes(label = paste0("s", left_out), colour = big, vjust = vj), size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = unname(OKABE["grey"]), `TRUE` = unname(OKABE["vermillion"])),
                      labels = c(`FALSE` = "change <= 3 pp", `TRUE` = "change > 3 pp or sign reversed"), name = NULL) +
  labs(x = "Paired difference in day-level SD, pp (each point: one participant left out; bar: all 20; band: +-3 pp)", y = NULL,
       title = "A single participant moves a paired difference by up to about 6 pp") +
  theme_paper + theme(legend.position = "bottom", panel.grid.major.y = element_blank())
save_fig(pJ, "step10c_jackknife", 6.5, 3.4)

tl <- tol %>% mutate(lab = factor(LABM[method], levels = LABM[c("video", "C2", "Dc", "W3", "W2", "W1")]))   # legend order as with the former labels
pT <- ggplot(tl, aes(100 * thr, 100 * prop_within, colour = lab, linetype = lab)) + geom_step(linewidth = 0.6) +
  geom_vline(xintercept = 25, colour = "grey60", linewidth = 0.3) +
  scale_colour_manual(values = setNames(unname(OKABE[c("blue", "skyblue", "black", "grey", "purple", "vermillion")]), LABM[c("video", "C2", "W1", "W2", "W3", "Dc")]), name = NULL) +
  scale_linetype_manual(values = setNames(c(2, 1, 3, 4, 1, 1), LABM[c("video", "C2", "W1", "W2", "W3", "Dc")]), name = NULL) +
  labs(x = "Tolerance on |day-level relative error|, %", y = "Participants within tolerance, %",
       title = "The order of LightGBM and video duration depends on the tolerance (population bite mass)") +
  theme_paper + theme(legend.position = "right")
save_fig(pT, "step10c_tolerance", 6.5, 3.2)

write_manifest(file.path(DERIVED, "input_manifest_step10c.csv"))
cat("10c done:", nrow(summ), "summary rows\n")
