# 06b_sensitivity.R: sensitivity analyses (PLAN sez. 5) and forest plot (step 6).
source("R/00_setup.R"); source("R/utils_budget.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(patchwork))

seg <- read_derived("seg_all")                          # primary: counts n_A, n_C1-3, n_W1-3, masses
spat_sf <- read_derived("spat_sf")
dens_meas <- read_csv(file.path(DERIVED, "step02_density.csv"), show_col_types = FALSE, col_types = cols(food = "c")) %>% select(food, dens_cal = cal_median)
KEY <- c("subject", "meal", "food")
rd <- function(f) readRDS(file.path(DERIVED, f))
POP <- c(population = "m_pop")
MAIN <- c("Oracle (video count)" = "n_A", "C1 duration x global rate" = "n_C1", "C2 duration x food rate" = "n_C2",
          "W1 roll velocity (Dong)" = "n_W1", "W2 pitch peaks" = "n_W2", "W3 LightGBM -> events" = "n_W3")
rows <- list()
add <- function(tab, analysis, n_subj_note = "") {
  rows[[length(rows) + 1]] <<- tab %>% mutate(analysis = analysis, note = n_subj_note)
}
# paired contrasts within each analysis (post hoc, added after the manuscript review): each detector vs the
# duration x food-rate control (C2; C1 in S5) and vs the video count, same bootstrap resamples within the analysis
prs <- list()
DETS <- c("W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events")
add_pairs <- function(bt, analysis, dets = DETS, bases = c("C2 duration x food rate", "Oracle (video count)")) {
  for (b in intersect(bases, unique(bt$days$method))) for (d in intersect(dets, unique(bt$days$method)))
    for (bm in unique(bt$days$bite_mass))
      prs[[length(prs) + 1]] <<- paired_diff(bt$days, bt$boot_idx, c(d, bm), c(b, bm)) %>% mutate(analysis = analysis)
}

# ---- primary
p0 <- budget_table(seg, MAIN, masses = c(subject = "m_subj", population = "m_pop"))
add(p0$table, "Primary"); add_pairs(p0, "Primary")

# ---- S1a: rater B revised as reference (oracle count, tuning of C1/C2 and of the detectors)
sB <- seg %>% select(-n_C1, -n_C2, -n_C3) %>% mutate(n_A_orig = n_A) %>%
  mutate(n_A = n_B_rev) %>% add_sensor_free(ref = "n_A") %>%
  select(-n_W1, -n_W2, -n_W3) %>%
  left_join(rd("counts_rules_refBrev.rds") %>% select(all_of(KEY), n_W1, n_W2), by = KEY) %>%
  left_join(rd("counts_ml_trainBrev_refBrev.rds") %>% select(all_of(KEY), n_W3), by = KEY)
stopifnot(!anyNA(sB$n_W3))
bt_ <- budget_table(sB, MAIN, POP); add(bt_$table, "S1a Rater B (revised) as reference"); add_pairs(bt_, "S1a Rater B (revised) as reference")

# ---- S1b: ML trained on A intersect B-original labels (tuning on A)
s1b <- seg %>% select(-n_W3) %>% left_join(rd("counts_ml_trainAiB.rds") %>% select(all_of(KEY), n_W3), by = KEY)
bt_ <- budget_table(s1b, MAIN, POP); add(bt_$table %>% filter(method == "W3 LightGBM -> events"), "S1b ML trained on A intersect B labels"); add_pairs(bt_, "S1b ML trained on A intersect B labels", dets = "W3 LightGBM -> events")

# ---- S2: without subject 02 (left-handed, mirrored signal): LOSO among 19 subjects
s2 <- seg %>% filter(subject != "02") %>% select(-n_C1, -n_C2, -n_C3, -n_W1, -n_W2, -n_W3) %>% add_sensor_free(ref = "n_A") %>%
  left_join(rd("counts_rules_no02.rds") %>% select(all_of(KEY), n_W1, n_W2), by = KEY) %>%
  left_join(rd("counts_ml_no02.rds") %>% select(all_of(KEY), n_W3), by = KEY)
stopifnot(!anyNA(s2$n_W3), n_distinct(s2$subject) == 19)
bt_ <- budget_table(s2, MAIN, POP); add(bt_$table, "S2 Without subject 02 (n = 19)"); add_pairs(bt_, "S2 Without subject 02 (n = 19)")

# ---- S4: population bite from the other main subjects only (no pilots)
bt_ <- budget_table(seg, MAIN, c(population = "m_pop19")); add(bt_$table, "S4 Population bite without pilots"); add_pairs(bt_, "S4 Population bite without pilots")

# ---- S7: calorimetric energy density for both truth and estimate; LOSO median over the other subjects
# (the independent audit noted that a median including the evaluated subject is a formal leak)
lab <- rd("lab.rds")
s7 <- seg %>% mutate(dens_cal = map2_dbl(subject, food, ~ median(lab$kcal_g[lab$food == .y & lab$subject != .x], na.rm = TRUE)),
                     kcal_cal = grams * dens_cal)
stopifnot(!anyNA(s7$dens_cal))
bt_ <- budget_table(s7, MAIN, POP, dens_col = "dens_cal", truth_col = "kcal_cal"); add(bt_$table, "S7 Calorimetric energy density"); add_pairs(bt_, "S7 Calorimetric energy density")

# ---- S8: declared grid extensions (W1, W2 grid; W3 post-processing)
s8 <- seg %>% select(-n_W1, -n_W2, -n_W3) %>%
  left_join(rd("counts_rules_gridext.rds") %>% select(all_of(KEY), n_W1, n_W2), by = KEY) %>%
  left_join(rd("counts_ml_ppext.rds") %>% select(all_of(KEY), n_W3), by = KEY)
bt_ <- budget_table(s8, MAIN, POP); add(bt_$table %>% filter(method %in% names(MAIN)[4:6]), "S8 Extended parameter grids"); add_pairs(bt_, "S8 Extended parameter grids")

# ---- S9: W1 time conditions as "at least" (>=) instead of strict (D-26)
s9 <- seg %>% select(-n_W1) %>% left_join(rd("counts_rules_w1ge.rds") %>% select(all_of(KEY), n_W1), by = KEY)
bt_ <- budget_table(s9, MAIN, POP); add(bt_$table %>% filter(method == "W1 roll velocity (Dong)"), "S9 W1 with non-strict time conditions"); add_pairs(bt_, "S9 W1 with non-strict time conditions", dets = "W1 roll velocity (Dong)")

# ---- S5: no oracle food segmentation (meal-level signal from the FIT exports)
al <- read_csv(file.path(DERIVED, "step06_meal_alignment.csv"), show_col_types = FALSE, col_types = cols(subject = "c", meal = "c"))
ms <- rd("segs_meal.rds")
mcount <- tibble(subject = map_chr(ms, "subject"), meal = map_chr(ms, "meal"), n_A = map_int(ms, ~ nrow(.x$bites_A)),
                 dur_s = map_dbl(ms, ~ tail(.x$t, 1) - .x$t[1])) %>%
  left_join(rd("counts_rules_meal.rds") %>% select(subject, meal, n_W1, n_W2), by = c("subject", "meal")) %>%
  left_join(rd("counts_ml_meal.rds") %>% select(subject, meal, n_W3), by = c("subject", "meal"))
meal_truth <- seg %>% group_by(subject, meal, arm) %>% summarise(kcal = sum(kcal), n_A_seg = sum(n_A), .groups = "drop")
mc <- mcount %>% inner_join(meal_truth, by = c("subject", "meal"))
stopifnot(all(mc$n_A == mc$n_A_seg))
complete <- mc %>% count(subject) %>% filter(n == 4) %>% pull(subject)
mc <- mc %>% filter(subject %in% complete)
# LOSO constants: kcal per bite of the menu-meal (pooled), and bites per second of meal (pooled)
mc$K <- NA_real_; mc$n_D <- NA_real_
for (s in unique(mc$subject)) {
  tr <- mc$subject != s; te <- !tr
  kk <- mc[tr, ] %>% group_by(arm, meal) %>% summarise(K = sum(kcal) / sum(n_A), .groups = "drop")
  mc$K[te] <- kk$K[match(paste(mc$arm[te], mc$meal[te]), paste(kk$arm, kk$meal))]
  mc$n_D[te] <- mc$dur_s[te] * sum(mc$n_A[tr]) / sum(mc$dur_s[tr])
}
stopifnot(!anyNA(mc$K))
mc <- mc %>% mutate(one = 1, food = "meal")
MEALM <- c("Oracle (video count)" = "n_A", "C1 duration x global rate" = "n_D", "W1 roll velocity (Dong)" = "n_W1",
           "W2 pitch peaks" = "n_W2", "W3 LightGBM -> events" = "n_W3")
s5 <- budget_table(mc, MEALM, masses = c(population = "K"), dens_col = "one", truth_col = "kcal")
add(s5$table, paste0("S5 No food segmentation (meal level, n = ", length(complete), ")")); add_pairs(s5, paste0("S5 No food segmentation (meal level, n = ", length(complete), ")"), bases = c("C1 duration x global rate", "Oracle (video count)"))
bt_ <- budget_table(seg %>% filter(subject %in% complete), MAIN, POP); add(bt_$table, paste0("S5 reference: primary on the same ", length(complete), " subjects")); add_pairs(bt_, paste0("S5 reference: primary on the same ", length(complete), " subjects"), bases = c("C1 duration x global rate", "C2 duration x food rate", "Oracle (video count)"))
# S5 restricted to participants whose four rebuilt meals reproduce >= 99% of the distributed samples (post hoc, review)
good <- al %>% filter(status == "ok") %>% group_by(subject) %>% summarise(n_ok = n(), all_good = all(match_share >= 0.99), .groups = "drop") %>%
  filter(n_ok == 4, all_good) %>% pull(subject)
good <- intersect(good, complete)
lab5b <- paste0("S5b No food segmentation, meals aligned >= 99% (n = ", length(good), ")")
bt_ <- budget_table(mc %>% filter(subject %in% good), MEALM, masses = c(population = "K"), dens_col = "one", truth_col = "kcal")
add(bt_$table, lab5b); add_pairs(bt_, lab5b, bases = c("C1 duration x global rate", "Oracle (video count)"))
lab5r <- paste0("S5b reference: primary on the same ", length(good), " subjects")
bt_ <- budget_table(seg %>% filter(subject %in% good), MAIN, POP); add(bt_$table, lab5r)
add_pairs(bt_, lab5r, bases = c("C1 duration x global rate", "C2 duration x food rate", "Oracle (video count)"))
write_csv(mc %>% select(subject, meal, arm, n_A, dur_s, n_D, n_W1, n_W2, n_W3, K, kcal), file.path(DERIVED, "step06_meal_counts.csv"))
meal_cnt <- mc %>% pivot_longer(c(n_D, n_W1, n_W2, n_W3), names_to = "method", values_to = "n_hat") %>%
  group_by(method) %>% summarise(mae = mean(abs(n_hat - n_A)), bias = mean(n_hat - n_A), rel_mae = mean(abs(n_hat - n_A) / n_A), .groups = "drop")
write_csv(meal_cnt, file.path(DERIVED, "step06_meal_count_agreement.csv"))

sens <- bind_rows(rows)
write_csv(sens, file.path(DERIVED, "step06_sensitivity.csv"))
write_csv(bind_rows(prs), file.path(DERIVED, "step06_sensitivity_paired.csv"))

# ---- S6: sample size to distinguish methods (paired difference in day-level SD)
days <- p0$days
pairs <- list(c("W1 roll velocity (Dong)", "Oracle (video count)"), c("W2 pitch peaks", "Oracle (video count)"),
              c("W3 LightGBM -> events", "Oracle (video count)"), c("W1 roll velocity (Dong)", "C2 duration x food rate"),
              c("W2 pitch peaks", "C2 duration x food rate"), c("W3 LightGBM -> events", "C2 duration x food rate"))
getE <- function(m) days %>% filter(method == m, bite_mass == "population") %>% arrange(subject) %>% pull(e)
Ns <- c(20, 50, 100, 200, 400); set.seed(SEED); Bsim <- 2000
ss <- map_dfr(pairs, function(pr) {
  ea <- getE(pr[1]); eb <- getE(pr[2]); d_obs <- sd(ea) - sd(eb)
  sa <- sd(ea); sb <- sd(eb); rho <- cor(ea, eb)
  map_dfr(Ns, function(N) {
    # nonparametric: resample N paired subjects from the 20 observed
    np <- replicate(Bsim, { i <- sample(20, N, replace = TRUE); sd(ea[i]) - sd(eb[i]) })
    # parametric: bivariate normal with observed SDs and correlation
    L <- chol(matrix(c(sa^2, rho * sa * sb, rho * sa * sb, sb^2), 2))
    pa <- replicate(Bsim, { z <- matrix(rnorm(2 * N), ncol = 2) %*% L; sd(z[, 1]) - sd(z[, 2]) })
    se_an <- sqrt((sa^2 + sb^2 - 2 * rho^2 * sa * sb) / (2 * (N - 1)))
    tibble(a = pr[1], b = pr[2], N = N, d_obs = d_obs, rho = rho,
           se_nonpar = sd(np), se_par = sd(pa), se_analytic = se_an,
           mdd80_nonpar = 2.8 * sd(np), mdd80_par = 2.8 * sd(pa), power_obs_nonpar = mean(np - 1.96 * sd(np) > 0))
  })
})
# N needed for 80% power to detect the observed difference (analytic, normal approximation)
nreq <- map_dfr(pairs, function(pr) {
  ea <- getE(pr[1]); eb <- getE(pr[2]); sa <- sd(ea); sb <- sd(eb); rho <- cor(ea, eb); d <- sa - sb
  tibble(a = pr[1], b = pr[2], d_obs = d, rho = rho, N_80 = ceiling(1 + (2.8 / d)^2 * (sa^2 + sb^2 - 2 * rho^2 * sa * sb) / 2))
})
write_csv(ss, file.path(DERIVED, "step06_samplesize.csv")); write_csv(nreq, file.path(DERIVED, "step06_samplesize_nreq.csv"))

# ---------------------------------------------------------------- figures
theme_paper <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 6.5),
                                             strip.background = element_blank(), strip.text = element_text(size = 7.5, hjust = 0, face = "bold"),
                                             legend.text = element_text(size = 7))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
LAB <- c("Oracle (video count)" = "Video count\n(oracle)", "C1 duration x global rate" = "Duration x global\nbite rate",
         "C2 duration x food rate" = "Duration x food\nbite rate", "W1 roll velocity (Dong)" = "Wrist: roll\nvelocity (Dong)",
         "W2 pitch peaks" = "Wrist: pitch\npeaks", "W3 LightGBM -> events" = "Wrist: LightGBM\nevents")
# display names of the analyses: S -> A numbering (review round 2) and participant instead of subject (display only)
an_disp <- function(x) {
  x <- sub("^S\\d+[ab]? ", "", x)
  x <- sub("reference: primary on the same", "Primary analysis on the same", x, fixed = TRUE)
  x <- gsub("subject", "participant", x, fixed = TRUE)
  x <- sub("ML trained on A intersect B labels", "Classifier trained on labels of both raters", x, fixed = TRUE)
  x <- sub("W1 with non-strict time conditions", "Roll velocity with non-strict time conditions", x, fixed = TRUE)
  x <- sub("Population bite without pilots", "Population bite mass without pilots", x, fixed = TRUE)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}
an_lev <- c("Primary", "S1a Rater B (revised) as reference", "S1b ML trained on A intersect B labels", "S2 Without subject 02 (n = 19)",
            "S4 Population bite without pilots", "S7 Calorimetric energy density", "S8 Extended parameter grids", "S9 W1 with non-strict time conditions",
            unique(sens$analysis[grepl("^S5 reference", sens$analysis)]), unique(sens$analysis[grepl("^S5 No food", sens$analysis)]),
            unique(sens$analysis[grepl("^S5b reference", sens$analysis)]), unique(sens$analysis[grepl("^S5b No food", sens$analysis)]))
stopifnot(all(unique(sens$analysis) %in% an_lev))
fp <- sens %>% filter(bite_mass == "population", method %in% names(LAB)) %>%
  mutate(m = factor(LAB[method], levels = LAB), a = factor(an_disp(analysis), levels = rev(an_disp(an_lev))), prim = analysis == "Primary")  # display labels without analysis codes
pf1 <- ggplot(fp, aes(day_sd, a)) +
  geom_vline(data = fp %>% filter(prim), aes(xintercept = day_sd), linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = sd_lo, xmax = sd_hi), height = 0.3, linewidth = 0.35) +
  geom_point(aes(fill = prim), shape = 21, size = 1.6) + scale_fill_manual(values = c(`TRUE` = unname(OKABE["vermillion"]), `FALSE` = "white"), guide = "none") +
  facet_wrap(~m, nrow = 1) + scale_x_continuous(labels = scales::percent, breaks = c(0.2, 0.3, 0.4, 0.5)) +
  labs(x = "SD of day-level relative error (95% CI), population bite", y = NULL) + theme_paper + theme(panel.spacing = unit(3, "mm"))
pf2 <- ggplot(fp, aes(day_bias, a)) + geom_vline(xintercept = 0, colour = "grey70") +
  geom_vline(data = fp %>% filter(prim), aes(xintercept = day_bias), linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = bias_lo, xmax = bias_hi), height = 0.3, linewidth = 0.35) +
  geom_point(aes(fill = prim), shape = 21, size = 1.6) + scale_fill_manual(values = c(`TRUE` = unname(OKABE["vermillion"]), `FALSE` = "white"), guide = "none") +
  facet_wrap(~m, nrow = 1) + scale_x_continuous(labels = scales::percent, breaks = c(-0.2, 0, 0.2)) +
  labs(x = "Bias of day-level relative error (95% CI), population bite", y = NULL) + theme_paper + theme(panel.spacing = unit(3, "mm"))
save_fig(pf1 / pf2, "fig6_sensitivity_forest", 9.5, 7.4)

ssp <- ss %>% mutate(pair = paste(gsub("\n", " ", LAB[a]), "vs", gsub("\n", " ", LAB[b]))) %>%
  ggplot(aes(N, mdd80_nonpar, colour = pair)) + geom_line() + geom_point(size = 1) +
  geom_line(aes(y = mdd80_par), linetype = 2) +
  geom_hline(data = ss %>% distinct(a, b, d_obs) %>% mutate(pair = paste(gsub("\n", " ", LAB[a]), "vs", gsub("\n", " ", LAB[b]))), aes(yintercept = d_obs, colour = pair), linetype = 3) +
  scale_x_log10(breaks = Ns) + scale_y_continuous(labels = scales::percent) +
  scale_colour_manual(values = unname(OKABE[c("vermillion", "purple", "blue", "orange", "skyblue", "green")]), name = NULL) +
  labs(x = "Number of participants (log scale)", y = "Minimum detectable difference in SD (80% power)",
       caption = "Solid: nonparametric bootstrap from the 20 participants; dashed: bivariate normal; dotted: observed difference.") +
  theme_paper + theme(legend.position = "right")
save_fig(ssp, "figS_samplesize", 8, 3.8)
cat("06b done\n")
