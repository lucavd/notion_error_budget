# 10a_sex_mass.R: post hoc sensitivity analyses on bite mass and on the reference (internal review, second round).
#   S12  population bite mass LOSO restricted to the same sex, pilots included (pilot sex from archivio_lab.xlsx, majority rule)
#   S12b same, main participants only
#   S14  leftovers bounding: L_sf = max(0, 1 - n_video x m_own / portion grams) per segment; uniform-L rescaling check
#   S15  implied bite mass LOSO (portion / video count of the other participants); subject ICC of log(spat / implied mass)
# Reads: seg_all.rds, spat.rds, anthro.rds, step05_boot_idx.rds (derived); archivio_lab.xlsx (raw, columns SOGGETTO, ALICOD, M_F, SEX only).
# Writes only files with prefix step10a_ in data/derived, input_manifest_step10a.csv, figures/figS_sex_mass.(pdf|png).
# Units in step10a_summary.csv: bias, SD and their differences in percentage points (pp); variances of log ratios in natural units;
# shares in %; counts in participants. CIs: 95% percentile, same 2000 subject resamples as the main table (step05_boot_idx.rds).
source("R/00_setup.R"); source("R/utils_budget.R")
suppressPackageStartupMessages({library(lme4); library(patchwork)})

seg <- read_derived("seg_all"); log_input(file.path(DERIVED, "seg_all.rds"))
spat <- read_derived("spat"); log_input(file.path(DERIVED, "spat.rds"))
anthro <- read_derived("anthro"); log_input(file.path(DERIVED, "anthro.rds"))
idx <- readRDS(file.path(DERIVED, "step05_boot_idx.rds")); log_input(file.path(DERIVED, "step05_boot_idx.rds"))
subs <- sort(unique(seg$subject))
stopifnot(nrow(seg) == 140, length(subs) == 20, identical(dim(idx), c(20L, B_BOOT)))
seg <- seg %>% arrange(subject, meal, food)

# ---------------------------------------------------------------- sex: register (main) and laboratory archive (pilots)
log_input(F_LAB)
hl <- header_all(F_LAB, sheet = "ARCHIVIO")
labx <- read_excel(F_LAB, sheet = "ARCHIVIO", col_types = ifelse(hl %in% c("SOGGETTO", "ALICOD", "M_F", "SEX"), "text", "skip"),
                   range = cellranger::cell_cols(seq_along(hl)))
stopifnot(identical(sort(names(labx)), sort(c("SOGGETTO", "ALICOD", "M_F", "SEX"))))
labx <- labx %>% transmute(subject = sprintf("%02d", as.integer(SOGGETTO)), food = sprintf("%02d", as.integer(ALICOD)),
                           M_F = toupper(trimws(M_F)), SEX = trimws(SEX))
maj <- labx %>% count(subject, M_F) %>% group_by(subject) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>% select(subject, sex_majority = M_F)
sex_check <- labx %>% left_join(maj, by = "subject") %>%
  group_by(subject, sex_majority) %>%
  summarise(n_rows = n(), n_MF_M = sum(M_F == "M"), n_MF_F = sum(M_F == "F"), n_SEX_1 = sum(SEX == "1"), n_SEX_0 = sum(SEX == "0"),
            n_rows_MF_not_majority = sum(M_F != sex_majority),
            n_rows_SEX_not_majority = sum(SEX != ifelse(sex_majority == "M", "1", "0")),
            foods_incoherent = paste(sort(unique(food[M_F != sex_majority | SEX != ifelse(sex_majority == "M", "1", "0")])), collapse = " "),
            .groups = "drop") %>%
  left_join(anthro %>% select(subject, pilot, sex_register = sex), by = "subject") %>%
  mutate(agree_register = ifelse(pilot, NA, sex_majority == sex_register)) %>%
  select(subject, pilot, sex_register, sex_majority, agree_register, everything())
write_csv(sex_check, file.path(DERIVED, "step10a_sex_check.csv"))
stopifnot(all(sex_check$agree_register[!sex_check$pilot]), sum(!sex_check$pilot) == 20, sum(sex_check$pilot) == 10)
sexmap <- setNames(ifelse(sex_check$pilot, sex_check$sex_majority, sex_check$sex_register), sex_check$subject)
seg$sex <- unname(sexmap[seg$subject])

# ---------------------------------------------------------------- bite-mass scenarios
sf <- spat %>% group_by(subject, pilot, food) %>% summarise(n = n(), s = sum(mass_g), mean_bite = mean(mass_g), .groups = "drop") %>%
  mutate(sex = unname(sexmap[subject]))
stopifnot(!anyNA(sf$sex))
pool_mass <- function(keep_fun) {
  out <- matrix(NA_real_, nrow(seg), 3, dimnames = list(NULL, c("m", "n_subj", "n_bites")))
  for (i in seq_len(nrow(seg))) {
    x <- sf[sf$food == seg$food[i] & sf$subject != seg$subject[i], ]
    x <- x[keep_fun(x, seg[i, ]), ]
    stopifnot(nrow(x) > 0, !(seg$subject[i] %in% x$subject))
    out[i, ] <- c(sum(x$s) / sum(x$n), nrow(x), sum(x$n))
  }
  out
}
m_pop_author <- seg$m_pop
own <- sf[match(paste(seg$subject, seg$food), paste(sf$subject, sf$food)), ]
seg$m_own <- own$s / own$n
SCEN <- list(pop = function(x, r) rep(TRUE, nrow(x)), S12 = function(x, r) x$sex == r$sex, S12b = function(x, r) x$sex == r$sex & !x$pilot)
pools <- list()
for (sc in names(SCEN)) {
  pm <- pool_mass(SCEN[[sc]]); seg[[paste0("m_", sc)]] <- pm[, "m"]
  pools[[sc]] <- tibble(scenario = sc, subject = seg$subject, meal = seg$meal, food = seg$food, sex = seg$sex,
                        pool_subjects = pm[, "n_subj"], pool_bites = pm[, "n_bites"])
}
stopifnot(max(abs(seg$m_own - seg$m_subj)) < 1e-10, max(abs(seg$m_pop - m_pop_author)) < 1e-10)   # own and pooled masses = 05_kcal.R
# S15: implied bite mass = portion grams / video count; LOSO mean over the other participants eating the food
seg$m_impl <- seg$grams / seg$n_A
seg$m_S15 <- sapply(seq_len(nrow(seg)), function(i) mean(seg$m_impl[seg$food == seg$food[i] & seg$subject != seg$subject[i]]))
pools[["S15"]] <- tibble(scenario = "S15", subject = seg$subject, meal = seg$meal, food = seg$food, sex = seg$sex,
                         pool_subjects = sapply(seq_len(nrow(seg)), function(i) sum(seg$food == seg$food[i] & seg$subject != seg$subject[i])), pool_bites = NA_real_)
pools_df <- bind_rows(pools)
write_csv(pools_df, file.path(DERIVED, "step10a_pools.csv"))

# ---------------------------------------------------------------- day-level machinery (paired on idx)
METH <- c(video = "n_A", C1 = "n_C1", C2 = "n_C2", C3 = "n_C3", W1 = "n_W1", W2 = "n_W2", W3 = "n_W3")
dayE <- function(cc, mc, L = 0) {
  d <- seg %>% mutate(est = .data[[cc]] * .data[[mc]] * dens, true = kcal * (1 - L)) %>% group_by(subject) %>%
    summarise(est = sum(est), true = sum(true), .groups = "drop") %>% arrange(subject)
  stopifnot(identical(d$subject, subs)); d
}
err <- function(cc, mc, L = 0) { d <- dayE(cc, mc, L); d$est / d$true - 1 }
S <- list()          # summary rows
put <- function(key, analysis, method, scenario, stat, estimate, lo = NA_real_, hi = NA_real_, note = "") {
  S[[length(S) + 1]] <<- tibble(key, analysis, method, scenario, stat, estimate, lo, hi, note)
}
ci <- function(x) pct_ci(x)
put_row <- function(an, sc, m, e) {
  bs <- apply(idx, 2, function(ii) c(mean(e[ii]), sd(e[ii])))
  kk <- function(stat) paste(c(an, if (sc != an) sc, m, stat), collapse = "|")
  put(kk("bias"), an, m, sc, "bias", 100 * mean(e), 100 * ci(bs[1, ])[1], 100 * ci(bs[1, ])[2], "pp")
  put(kk("SD"), an, m, sc, "SD", 100 * sd(e), 100 * ci(bs[2, ])[1], 100 * ci(bs[2, ])[2], "pp")
  put(kk("n_over25"), an, m, sc, "n_over25", sum(abs(e) > 0.25), NA, NA, "participants of 20 beyond +/-25%")
}
put_diff <- function(an, sc, lab, ea, eb, stat = "dSD") {
  bs <- apply(idx, 2, function(ii) sd(ea[ii]) - sd(eb[ii]))
  put(paste(an, lab, stat, sep = "|"), an, lab, sc, stat, 100 * (sd(ea) - sd(eb)), 100 * ci(bs)[1], 100 * ci(bs)[2], "pp, paired bootstrap")
}
days <- list()
block <- function(an, mc, L = 0, methods = names(METH), own_methods = c("video", "C1", "C2", "W1", "W2", "W3"), sc_label = an) {
  E <- lapply(METH[methods], function(cc) err(cc, mc, L)); names(E) <- methods
  for (m in methods) { put_row(an, sc_label, m, E[[m]]); days[[paste(an, m)]] <<- tibble(analysis = an, bite_mass = sc_label, method = m, subject = subs, e = E[[m]]) }
  for (m in own_methods) { e <- err(METH[[m]], "m_own", L); put_row(an, "own", m, e)
    days[[paste(an, "own", m)]] <<- tibble(analysis = an, bite_mass = "own", method = m, subject = subs, e = e) }
  for (m in intersect(c("W1", "W2", "W3", "C1"), methods)) {
    if (m != "C1") put_diff(an, sc_label, paste0(m, "-C2"), E[[m]], E[["C2"]])
    put_diff(an, sc_label, paste0(m, "-video"), E[[m]], E[["video"]]) }
  put_diff(an, sc_label, "C2-video", E[["C2"]], E[["video"]])
  invisible(E)
}
decomp <- function(an, mc, L = 0) {
  d0 <- dayE("n_A", "m_own", L); R <- log(d0$est / d0$true); Sx <- log(dayE("n_A", mc, L)$est / d0$est)
  st <- function(ii) c(var_R = var(R[ii]), var_S = var(Sx[ii]), cov_RS2 = 2 * cov(R[ii], Sx[ii]))
  est <- st(1:20); bs <- apply(idx, 2, st)
  for (k in names(est)) put(paste(an, "video", k, sep = "|"), an, "video", an, k, est[[k]], ci(bs[k, ])[1], ci(bs[k, ])[2], "log-scale variance, natural units")
  for (m in c("C1", "C2", "W1", "W2", "W3")) {
    C <- log(dayE(METH[[m]], mc, L)$est / dayE("n_A", mc, L)$est)
    st2 <- function(ii) c(var_C = var(C[ii]), varS_minus_varC = var(Sx[ii]) - var(C[ii]), cor_C_RS = cor(C[ii], R[ii] + Sx[ii]))
    est <- st2(1:20); bs <- apply(idx, 2, st2)
    for (k in names(est)) put(paste(an, m, k, sep = "|"), an, m, an, k, est[[k]], ci(bs[k, ])[1], ci(bs[k, ])[2],
                              ifelse(k == "cor_C_RS", "correlation", "log-scale variance, natural units"))
  }
  list(R = R, S = Sx)
}

# ---------------------------------------------------------------- reference (aggregate population mass) and check vs manuscript
Eref <- block("REF", "m_pop")
dref <- decomp("REF", "m_pop")
Sdf <- bind_rows(S)
g <- function(k) Sdf$estimate[Sdf$key == k]; gl <- function(k) Sdf$lo[Sdf$key == k]; gh <- function(k) Sdf$hi[Sdf$key == k]
refchk <- tibble(item = c("video pop SD", "C2 pop SD", "W1 pop SD", "W2 pop SD", "W3 pop SD", "W1-C2 dSD", "W1-C2 dSD lo", "W1-C2 dSD hi"),
  claimed = c(27.9, 26.6, 36.4, 39.6, 33.4, 9.8, 1.9, 18.8),
  recomputed = c(g("REF|video|SD"), g("REF|C2|SD"), g("REF|W1|SD"), g("REF|W2|SD"), g("REF|W3|SD"),
                 g("REF|W1-C2|dSD"), gl("REF|W1-C2|dSD"), gh("REF|W1-C2|dSD"))) %>%
  mutate(abs_diff_pp = abs(recomputed - claimed), within_0.05pp = abs_diff_pp <= 0.05)
print(refchk)
if (!all(refchk$within_0.05pp)) stop("Reference rows of the manuscript not reproduced within 0.05 pp")
write_csv(refchk, file.path(DERIVED, "step10a_reference_check.csv"))

# ---------------------------------------------------------------- S12 / S12b: same-sex population mass
S_pop <- dref$S
for (an in c("S12", "S12b")) {
  mc <- paste0("m_", an)
  block(an, mc, own_methods = character(0))
  dd <- decomp(an, mc)
  S2 <- dd$S; st <- function(ii) 100 * (1 - var(S2[ii]) / var(S_pop[ii])); bs <- apply(idx, 2, st)
  put(paste(an, "video", "share_varS_explained_by_sex", sep = "|"), an, "video", an, "share_varS_explained", st(1:20), ci(bs)[1], ci(bs)[2],
      "%, 1 - var(S_scenario)/var(S_aggregate), paired bootstrap")
  put_diff(an, an, "video_scenario-video_aggregate", err("n_A", mc), err("n_A", "m_pop"))
}
# bias of the video count by sex with the aggregate mass (and with S12b for contrast)
fem <- unname(sexmap[subs] == "F")
for (sc in c("pop", "S12b")) {
  e <- err("n_A", paste0("m_", sc)); lab <- ifelse(sc == "pop", "REF", sc)
  st <- function(ii) { f <- fem[ii]; 100 * c(mean(e[ii][f]), mean(e[ii][!f]), mean(e[ii][f]) - mean(e[ii][!f])) }
  est <- st(1:20); bs <- apply(idx, 2, st); tt <- t.test(e[fem], e[!fem])
  nm <- c("bias_women", "bias_men", "bias_women_minus_men")
  nt <- c(sprintf("pp, n = %d", sum(fem)), sprintf("pp, n = %d", sum(!fem)), sprintf("pp, cluster bootstrap; Welch p = %.2g", tt$p.value))
  for (k in 1:3) put(paste(lab, "video", nm[k], sep = "|"), lab, "video", sc, nm[k], est[k], ci(bs[k, ])[1], ci(bs[k, ])[2], nt[k])
}
# M/F ratio of bite mass: log(mean bite per subject x food) ~ food + sex
f_all <- lm(log(mean_bite) ~ food + sex, data = sf)
put("MASS|main+pilots|ratio_M_F", "MASS", "lm log(mean bite) ~ food + sex", "main+pilots", "ratio_M_F", exp(coef(f_all)[["sexM"]]),
    exp(confint(f_all)["sexM", 1]), exp(confint(f_all)["sexM", 2]), "ratio; OLS CI on 30 participants x foods, not clustered")
sf19 <- sf %>% filter(!pilot)
rat <- function(ids) { d <- map_dfr(seq_along(ids), ~ sf19 %>% filter(subject == ids[.x]) %>% mutate(cl = .x)); exp(coef(lm(log(mean_bite) ~ food + sex, data = d))[["sexM"]]) }
bs_rat <- apply(idx, 2, function(ii) rat(subs[ii]))
put("MASS|main|ratio_M_F", "MASS", "lm log(mean bite) ~ food + sex", "main", "ratio_M_F", rat(subs), ci(bs_rat)[1], ci(bs_rat)[2],
    "ratio; cluster bootstrap over the 20 main participants (same resamples)")
# pool sizes
for (sc in c("pop", "S12", "S12b", "S15")) {
  p <- pools_df %>% filter(scenario == sc)
  put(paste("POOL", sc, "subjects", sep = "|"), "POOL", "pool", sc, "median_pool_subjects", median(p$pool_subjects), min(p$pool_subjects), max(p$pool_subjects),
      "participants in the LOSO pool per segment; lo = min, hi = max")
}

# ---------------------------------------------------------------- S14: leftovers bounding
seg$L_sf <- pmax(0, 1 - seg$n_A * seg$m_own / seg$grams)
block("S14", "m_pop", L = seg$L_sf, methods = c("video", "C2", "W1", "W2", "W3"), own_methods = c("video", "C2", "W1", "W2", "W3"))
invisible(decomp("S14", "m_pop", L = seg$L_sf))
put("S14|segments|n_L_gt0", "S14", "segments", "S14", "n_segments_L_gt0", sum(seg$L_sf > 0), NA, NA, "segments of 140")
put("S14|segments|mean_L", "S14", "segments", "S14", "mean_L", 100 * mean(seg$L_sf), NA, NA, "%, mean over 140 segments")
uni <- map_dfr(c(0.05, 0.10, 0.20), function(L) map_dfr(c("video", "C1", "C2", "C3", "W1", "W2", "W3"), function(m)
  tibble(L, m, d = abs(sd(err(METH[[m]], "m_pop", L)) - sd(err(METH[[m]], "m_pop")) / (1 - L)))))
stopifnot(max(uni$d) < 1e-12)
put("S14|uniform_L|max_abs_dev_SD", "S14", "all methods", "uniform L 5, 10, 20%", "max_abs(SD_L - SD_0/(1-L))", max(uni$d), NA, NA,
    "natural units; uniform leftovers rescale every SD by 1/(1-L) and leave the order of methods and var(R) unchanged")

# ---------------------------------------------------------------- S15: implied bite mass and spat vs implied mass
block("S15", "m_S15", methods = c("video", "C2", "W1", "W2", "W3"), own_methods = character(0))
seg$lr <- log(seg$m_own / seg$m_impl)
m1 <- lmer(lr ~ food + (1 | subject), data = seg, REML = TRUE)
v1 <- as.data.frame(VarCorr(m1)); ci1 <- confint(m1, parm = "theta_", method = "profile", signames = FALSE)
m1f <- lmer(lr ~ food + (1 | subject), data = seg, REML = FALSE); m1n <- lm(lr ~ food, data = seg)
p_subj <- 0.5 * pchisq(as.numeric(2 * (logLik(m1f) - logLik(m1n))), 1, lower.tail = FALSE)
vs <- v1$vcov[v1$grp == "subject"]; ve <- v1$vcov[v1$grp == "Residual"]
put("S15|spat_vs_implied|var_subject", "S15", "lmer lr ~ food + (1|subject)", "S15", "var_subject", vs, ci1[1, 1]^2, ci1[1, 2]^2,
    sprintf("log-scale variance, profile CI; LRT subject p = %.2g (boundary-corrected); lr = log(n_video x m_own / portion grams)", p_subj))
put("S15|spat_vs_implied|var_residual", "S15", "lmer lr ~ food + (1|subject)", "S15", "var_residual", ve, ci1[2, 1]^2, ci1[2, 2]^2, "log-scale variance, profile CI")
put("S15|spat_vs_implied|ICC_subject", "S15", "lmer lr ~ food + (1|subject)", "S15", "ICC_subject", 100 * vs / (vs + ve),
    100 * ci1[1, 1]^2 / (ci1[1, 1]^2 + ve), 100 * ci1[1, 2]^2 / (ci1[1, 2]^2 + ve), "%, CI from the profile CI of var_subject with var_residual fixed (approximate)")

# ---------------------------------------------------------------- outputs
summ <- bind_rows(S)
stopifnot(!anyDuplicated(summ$key))
write_csv(summ, file.path(DERIVED, "step10a_summary.csv"))
write_csv(bind_rows(days), file.path(DERIVED, "step10a_days.csv"))
bad <- c(summ$key, summ$note, summ$method, summ$scenario)
stopifnot(!any(grepl("\u2013|\u2014", bad)))

# ---------------------------------------------------------------- figure: SD by method and mass scenario
LABM <- c(video = "Video count (oracle)", C1 = "Duration x global bite rate", C2 = "Duration x food bite rate",
          W1 = "Wrist: roll velocity (Dong)", W2 = "Wrist: pitch peaks", W3 = "Wrist: LightGBM events")
LABS <- c(REF = "Population, pooled (manuscript)", S12 = "Same sex, pilots included", S12b = "Same sex, main participants only")
fd <- summ %>% filter(stat == "SD", analysis %in% names(LABS), scenario == analysis, method %in% names(LABM)) %>%
  mutate(method = factor(LABM[method], levels = rev(LABM)), scen = factor(LABS[analysis], levels = LABS))
stopifnot(nrow(fd) == 18)
pd <- position_dodge(width = 0.6)
p <- ggplot(fd, aes(estimate, method, colour = scen)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.5, position = pd, orientation = "y") +
  geom_point(size = 1.8, position = pd) +
  scale_colour_manual(values = c(unname(OKABE["vermillion"]), unname(OKABE["green"]), unname(OKABE["skyblue"])), name = NULL) +
  scale_x_continuous(limits = c(0, 55), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "SD of day-level relative error in energy intake, % (95% CI)", y = NULL,
       title = "Sex-specific population bite mass lowers the SD of every method",
       caption = "n = 20 participants; leave-one-subject-out bite mass; 95% percentile cluster-bootstrap CI (B = 2,000, same resamples for all rows).") +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom",
                                  plot.title = element_text(size = 8, hjust = 0), plot.caption = element_text(size = 6, hjust = 0, colour = "grey30"))
ggsave(file.path(FIGURES, "figS_sex_mass.pdf"), p, width = 6, height = 3.6, device = cairo_pdf)
ggsave(file.path(FIGURES, "figS_sex_mass.png"), p, width = 6, height = 3.6, dpi = 300)

write_manifest(file.path(DERIVED, "input_manifest_step10a.csv"))
cat("10a_sex_mass.R done:", nrow(summ), "summary rows\n")
