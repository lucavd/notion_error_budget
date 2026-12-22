# 10d_covariate_mass.R: post hoc sensitivity analysis (internal review, second round, PoW2-1).
# S19 population bite mass predicted from covariates known at the time of use, PRE-SPECIFIED as the Salley 2016 set:
#     age, sex, height, weight (standardised). No other covariate combination is fitted.
#     Model: lmer(log(bite mass, g) ~ food + age + sex + height + weight + (1 | subject) + (1 | subject:food)), REML,
#     on single weighed spat bites of main participants and pilots.
#     LOSO: for each main participant s the model is refitted without any bite of s (standardisation also computed without s);
#     predicted mean bite mass of s for food f = exp(fixed part + (var_subject + var_subject:food + var_residual) / 2),
#     i.e. the marginal arithmetic mean bite mass of a new participant with those covariates (log-normal retransformation with
#     the total variance, the analogue of the pooled mean of the other participants' bites; same transformation in every fold).
# S19b sensitivity only: the same model fitted on main participants only.
# S19c sensitivity only (added 2026-09-26, review n.2 round 5): the same model with the waist-to-hip ratio as a fifth covariate
#     (the fifth covariate of Salley 2016; waist and hip circumference are in REG_01 and REG_01_PILOTA for all 30 participants).
# Sex: register for main participants (anthro.rds), archivio_lab majority rule for pilots (step10a_sex_check.csv, as in S12).
# Anthropometry (age, height, weight): anthro.rds (REG_01 and REG_01_PILOTA).
# Reads only derived files; writes only data/derived/step10d_* and input_manifest_step10d.csv.
# Run from the project root: Rscript R/10d_covariate_mass.R > data/derived/step10d_run.txt 2>&1
# Units in step10d_summary.csv: bias, SD and their differences in percentage points (pp); variances of log ratios in natural
# units; shares in %; counts in participants. CIs: 95% percentile, same 2000 subject resamples as the main table.
source("R/00_setup.R")
suppressPackageStartupMessages(library(lme4))

# ---- md5 of existing derived outputs and scripts at start (checked again at the end)
md5_snapshot <- function() {
  f <- c(list.files(DERIVED, full.names = TRUE), list.files(file.path(PROJECT_DIR, "R"), full.names = TRUE))
  f <- f[!grepl("step10d_|input_manifest_step10d|10d_covariate_mass\\.R$", basename(f)) & !dir.exists(f)]
  tibble(file = sub(paste0(PROJECT_DIR, "/"), "", f), md5 = unname(tools::md5sum(f)))
}
md5_before <- md5_snapshot()

rd <- function(name) { p <- file.path(DERIVED, name); log_input(p); if (grepl("\\.rds$", p)) readRDS(p) else read_csv(p, show_col_types = FALSE, col_types = cols(.default = "c")) }
seg <- rd("seg_all.rds") %>% arrange(subject, meal, food)
spat <- rd("spat.rds")
anthro <- rd("anthro.rds")
sexc <- rd("step10a_sex_check.csv")
idx <- rd("step05_boot_idx.rds")
subs <- sort(unique(seg$subject))
stopifnot(nrow(seg) == 140, length(subs) == 20, identical(dim(idx), c(20L, B_BOOT)), nrow(spat) == 1850)

# ---- covariates per participant
sexc <- sexc %>% mutate(pilot = as.logical(pilot))
cov <- anthro %>% select(subject, pilot, sex_reg = sex, age, height, weight, waist, hip) %>% mutate(whr = waist / hip) %>%
  left_join(sexc %>% select(subject, sex_majority), by = "subject") %>%
  mutate(sex = ifelse(pilot, sex_majority, sex_reg))
stopifnot(nrow(cov) == 30, !anyNA(cov$sex), !anyNA(cov$age), !anyNA(cov$height), !anyNA(cov$weight), !anyNA(cov$whr),
          all(cov$sex_reg[!cov$pilot] == cov$sex_majority[!cov$pilot]))
bites <- spat %>% select(subject, food, mass_g) %>% left_join(cov %>% select(subject, pilot, sex, age, height, weight, whr), by = "subject") %>%
  mutate(food = factor(food), sex = factor(sex, levels = c("F", "M")), sf = paste(subject, food))
stopifnot(!anyNA(bites$sex), all(bites$mass_g > 0))

# ---- LOSO predictions
fit_pred <- function(train, test, covs = c("age", "height", "weight")) {
  mu <- sapply(train[, covs], mean); sdv <- sapply(train[, covs], sd)
  z <- function(d) { for (v in names(mu)) d[[paste0("z_", v)]] <- (d[[v]] - mu[[v]]) / sdv[[v]]; d }
  tr <- z(train); te <- z(test)
  rhs <- paste(c("food", "z_age", "sex", paste0("z_", setdiff(covs, "age"))), collapse = " + ")
  m <- lmer(as.formula(paste("log(mass_g) ~", rhs, "+ (1 | subject) + (1 | sf)")), data = tr, REML = TRUE)
  vc <- as.data.frame(VarCorr(m)); vtot <- sum(vc$vcov)
  te$food <- factor(te$food, levels = levels(droplevels(tr$food)))
  X <- model.matrix(as.formula(paste("~", rhs)), data = te)
  stopifnot(identical(colnames(X), names(fixef(m))))
  list(pred = exp(drop(X %*% fixef(m)) + vtot / 2), vtot = vtot, model = m)
}
loso <- function(use_pilots, covs = c("age", "height", "weight")) {
  out <- numeric(nrow(seg)); vt <- numeric(length(subs)); names(vt) <- subs
  for (s in subs) {
    train <- bites %>% filter(subject != s, use_pilots | !pilot)
    stopifnot(!(s %in% train$subject))
    te <- seg %>% filter(subject == s) %>% select(subject, meal, food) %>%
      left_join(cov %>% select(subject, sex, age, height, weight, whr), by = "subject") %>% mutate(sex = factor(sex, levels = c("F", "M")))
    fp <- fit_pred(train, te, covs)
    out[seg$subject == s] <- fp$pred; vt[s] <- fp$vtot
  }
  list(m = out, vtot = vt)
}
L19 <- loso(TRUE); L19b <- loso(FALSE); L19c <- loso(TRUE, c("age", "height", "weight", "whr"))
seg$m_S19 <- L19$m; seg$m_S19b <- L19b$m; seg$m_S19c <- L19c$m
own <- spat %>% group_by(subject, food) %>% summarise(m = mean(mass_g), .groups = "drop")
stopifnot(max(abs(seg$m_subj - own$m[match(paste(seg$subject, seg$food), paste(own$subject, own$food))])) < 1e-10)

# ---- day-level machinery (as in 10a)
METH <- c(video = "n_A", C1 = "n_C1", C2 = "n_C2", C3 = "n_C3", W1 = "n_W1", W2 = "n_W2", W3 = "n_W3")
dayE <- function(cc, mc) {
  d <- seg %>% mutate(est = .data[[cc]] * .data[[mc]] * dens, true = kcal) %>% group_by(subject) %>%
    summarise(est = sum(est), true = sum(true), .groups = "drop") %>% arrange(subject)
  stopifnot(identical(d$subject, subs)); d
}
err <- function(cc, mc) { d <- dayE(cc, mc); d$est / d$true - 1 }
S <- list()
put <- function(key, analysis, method, scenario, stat, estimate, lo = NA_real_, hi = NA_real_, note = "")
  S[[length(S) + 1]] <<- tibble(key, analysis, method, scenario, stat, estimate, lo, hi, note)
ci <- function(x) pct_ci(x)
put_row <- function(an, sc, m, e) {
  bs <- apply(idx, 2, function(ii) c(mean(e[ii]), sd(e[ii])))
  kk <- function(stat) paste(c(an, if (sc != an) sc, m, stat), collapse = "|")
  put(kk("bias"), an, m, sc, "bias", 100 * mean(e), 100 * ci(bs[1, ])[1], 100 * ci(bs[1, ])[2], "pp")
  put(kk("SD"), an, m, sc, "SD", 100 * sd(e), 100 * ci(bs[2, ])[1], 100 * ci(bs[2, ])[2], "pp")
  put(kk("n_over25"), an, m, sc, "n_over25", sum(abs(e) > 0.25), NA, NA, "participants of 20 beyond +/-25%")
}
put_diff <- function(an, sc, lab, ea, eb) {
  bs <- apply(idx, 2, function(ii) sd(ea[ii]) - sd(eb[ii])); bb <- apply(idx, 2, function(ii) mean(ea[ii]) - mean(eb[ii]))
  put(paste(an, lab, "dSD", sep = "|"), an, lab, sc, "dSD", 100 * (sd(ea) - sd(eb)), 100 * ci(bs)[1], 100 * ci(bs)[2], "pp, paired bootstrap")
  put(paste(an, lab, "dbias", sep = "|"), an, lab, sc, "dbias", 100 * (mean(ea) - mean(eb)), 100 * ci(bb)[1], 100 * ci(bb)[2], "pp, paired bootstrap")
}
days <- list()
d0 <- dayE("n_A", "m_subj"); R <- log(d0$est / d0$true)
S_pool <- log(dayE("n_A", "m_pop")$est / d0$est)

# ---- reference rows of the manuscript (pooled population mass) and stop if not reproduced within 0.05 pp
Eref <- lapply(METH, function(cc) err(cc, "m_pop"))
for (m in names(METH)) put_row("REF", "REF", m, Eref[[m]])
put_row("REF", "own", "video", err("n_A", "m_subj"))
put_diff("REF", "REF", "W1-C2", Eref$W1, Eref$C2)
Sdf <- bind_rows(S); g <- function(k, col = "estimate") Sdf[[col]][Sdf$key == k]
refchk <- tibble(item = c("video pop SD", "C2 pop SD", "W1 pop SD", "W2 pop SD", "W3 pop SD", "W1-C2 dSD", "W1-C2 dSD lo", "W1-C2 dSD hi"),
  claimed = c(27.9, 26.6, 36.4, 39.6, 33.4, 9.8, 1.9, 18.8),
  recomputed = c(g("REF|video|SD"), g("REF|C2|SD"), g("REF|W1|SD"), g("REF|W2|SD"), g("REF|W3|SD"),
                 g("REF|W1-C2|dSD"), g("REF|W1-C2|dSD", "lo"), g("REF|W1-C2|dSD", "hi"))) %>%
  mutate(abs_diff_pp = abs(recomputed - claimed), within_0.05pp = abs_diff_pp <= 0.05)
print(refchk)
if (!all(refchk$within_0.05pp)) stop("Reference rows of the manuscript not reproduced within 0.05 pp")
write_csv(refchk, file.path(DERIVED, "step10d_reference_check.csv"))

# ---- S19 (main + pilots in the fit) and S19b (main only, sensitivity)
fem <- unname(setNames(cov$sex, cov$subject)[subs] == "F")
for (an in c("S19", "S19b", "S19c")) {
  mc <- paste0("m_", an)
  E <- lapply(METH, function(cc) err(cc, mc))
  for (m in names(METH)) { put_row(an, an, m, E[[m]]); days[[paste(an, m)]] <- tibble(analysis = an, method = m, subject = subs, e = E[[m]]) }
  for (m in c("W1", "W2", "W3")) put_diff(an, an, paste0(m, "-C2"), E[[m]], E$C2)
  put_diff(an, an, "video_cov-video_pooled", E$video, Eref$video)
  put_diff(an, an, "video_cov-video_own", E$video, err("n_A", "m_subj"))
  # decomposition R/S/C with the covariate mass
  Sx <- log(dayE("n_A", mc)$est / d0$est)
  st <- function(ii) c(var_R = var(R[ii]), var_S = var(Sx[ii]), cov_RS2 = 2 * cov(R[ii], Sx[ii]), var_S_pooled = var(S_pool[ii]),
                       share_varS_removed = 100 * (1 - var(Sx[ii]) / var(S_pool[ii])))
  est <- st(1:20); bs <- apply(idx, 2, st)
  for (k in names(est)) put(paste(an, "video", k, sep = "|"), an, "video", an, k, est[[k]], ci(bs[k, ])[1], ci(bs[k, ])[2],
    ifelse(k == "share_varS_removed", "%, 1 - var(S_cov)/var(S_pooled), paired bootstrap", "log-scale variance, natural units"))
  for (m in c("C1", "C2", "W1", "W2", "W3")) {
    C <- log(dayE(METH[[m]], mc)$est / dayE("n_A", mc)$est)
    st2 <- function(ii) c(var_C = var(C[ii]), varS_minus_varC = var(Sx[ii]) - var(C[ii]), cor_C_RS = cor(C[ii], R[ii] + Sx[ii]))
    est <- st2(1:20); bs <- apply(idx, 2, st2)
    for (k in names(est)) put(paste(an, m, k, sep = "|"), an, m, an, k, est[[k]], ci(bs[k, ])[1], ci(bs[k, ])[2],
                              ifelse(k == "cor_C_RS", "correlation", "log-scale variance, natural units"))
  }
  # bias of the video count by sex
  e <- E$video
  st3 <- function(ii) { f <- fem[ii]; 100 * c(mean(e[ii][f]), mean(e[ii][!f]), mean(e[ii][f]) - mean(e[ii][!f])) }
  est <- st3(1:20); bs <- apply(idx, 2, st3); tt <- t.test(e[fem], e[!fem])
  nm <- c("bias_women", "bias_men", "bias_women_minus_men")
  nt <- c(sprintf("pp, n = %d", sum(fem)), sprintf("pp, n = %d", sum(!fem)), sprintf("pp, cluster bootstrap; Welch p = %.2g", tt$p.value))
  for (k in 1:3) put(paste(an, "video", nm[k], sep = "|"), an, "video", an, nm[k], est[k], ci(bs[k, ])[1], ci(bs[k, ])[2], nt[k])
  vt <- switch(an, S19 = L19$vtot, S19b = L19b$vtot, S19c = L19c$vtot)
  put(paste(an, "model", "retransformation_factor", sep = "|"), an, "model", an, "exp(vtot/2), median over folds", median(exp(vt / 2)),
      min(exp(vt / 2)), max(exp(vt / 2)), "ratio; lo = min, hi = max over the 20 LOSO fits; vtot = var_subject + var_subject:food + var_residual")
}
# bias by sex with the pooled mass, for contrast (same as step10a)
e <- Eref$video; st3 <- function(ii) { f <- fem[ii]; 100 * c(mean(e[ii][f]), mean(e[ii][!f]), mean(e[ii][f]) - mean(e[ii][!f])) }
est <- st3(1:20); bs <- apply(idx, 2, st3)
for (k in 1:3) put(paste("REF", "video", c("bias_women", "bias_men", "bias_women_minus_men")[k], sep = "|"), "REF", "video", "REF",
                   c("bias_women", "bias_men", "bias_women_minus_men")[k], est[k], ci(bs[k, ])[1], ci(bs[k, ])[2], "pp, cluster bootstrap")
put("REF|video|var_S", "REF", "video", "REF", "var_S", var(S_pool), ci(apply(idx, 2, function(ii) var(S_pool[ii])))[1],
    ci(apply(idx, 2, function(ii) var(S_pool[ii])))[2], "log-scale variance, natural units")

# ---- descriptive fit on all 30 participants (coefficients per SD of covariate; Wald CI)
full <- fit_pred(bites, bites[1, ])$model
fe <- fixef(full); cw <- confint(full, parm = c("z_age", "sexM", "z_height", "z_weight"), method = "Wald")
for (p in rownames(cw)) put(paste("MODEL", "all30", p, sep = "|"), "MODEL", "lmer all 30 participants", "all30", paste0("ratio_", p),
                            exp(fe[[p]]), exp(cw[p, 1]), exp(cw[p, 2]), "multiplicative effect on bite mass (per SD for age, height, weight; M vs F); Wald CI, descriptive")
vc <- as.data.frame(VarCorr(full))
for (gname in vc$grp) put(paste("MODEL", "all30", paste0("var_", gsub(":", "_", gname)), sep = "|"), "MODEL", "lmer all 30 participants", "all30",
                          paste0("var_", gname), vc$vcov[vc$grp == gname], NA, NA, "log-scale variance, REML")
put("MODEL|all30|n_bites", "MODEL", "lmer all 30 participants", "all30", "n_bites", nrow(bites), NA, NA, "weighed spat bites")

# ---- outputs
summ <- bind_rows(S)
stopifnot(!anyDuplicated(summ$key), !any(grepl("\u2013|\u2014", c(summ$key, summ$note, summ$method, summ$scenario, summ$stat))))
write_csv(summ, file.path(DERIVED, "step10d_summary.csv"))
write_csv(bind_rows(days), file.path(DERIVED, "step10d_day_errors.csv"))
write_csv(seg %>% select(subject, meal, food, m_subj, m_pop, m_S19, m_S19b, m_S19c), file.path(DERIVED, "step10d_masses.csv"))
md5_after <- md5_snapshot()
chk <- full_join(md5_before, md5_after, by = "file", suffix = c("_before", "_after")) %>%
  mutate(unchanged = !is.na(md5_before) & !is.na(md5_after) & md5_before == md5_after)
write_csv(chk, file.path(DERIVED, "step10d_md5_check.csv"))
cat("md5 check: ", sum(chk$unchanged), "of", nrow(chk), "existing files unchanged\n")
write_manifest(file.path(DERIVED, "input_manifest_step10d.csv"))
cat("10d_covariate_mass.R done:", nrow(summ), "summary rows\n")
