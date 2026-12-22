# 05b_decomp_boot.R: bootstrap CIs for the terms of the day-level log decomposition (post hoc, after the manuscript review).
# Same subject resamples as the main table (step05_boot_idx.rds, seed SEED, B = B_BOOT).
# log(E_hat/E) = R + S + C (population bite mass), log(E_hat_own/E) = R + C_own (own bite mass)
#   R = log(E_or_subj / E), S = log(E_or_pop / E_or_subj), C = log(E_m_pop / E_or_pop), C_own = log(E_m_subj / E_or_subj)
source("R/00_setup.R"); source("R/utils_budget.R")

seg <- read_derived("seg_all")
idx <- readRDS(file.path(DERIVED, "step05_boot_idx.rds"))
stopifnot(nrow(seg) == 140, ncol(idx) == B_BOOT)
day_E <- function(cc, mc) seg %>% group_by(subject) %>% summarise(E = sum(.data[[cc]] * .data[[mc]] * dens), .groups = "drop") %>% arrange(subject) %>% pull(E)
Etrue <- seg %>% group_by(subject) %>% summarise(E = sum(kcal), .groups = "drop") %>% arrange(subject) %>% pull(E)
Rt <- log(day_E("n_A", "m_subj") / Etrue); St <- log(day_E("n_A", "m_pop") / day_E("n_A", "m_subj"))
methods <- c("C1 duration x global rate" = "n_C1", "C2 duration x food rate" = "n_C2",
             "W1 roll velocity (Dong)" = "n_W1", "W2 pitch peaks" = "n_W2", "W3 LightGBM -> events" = "n_W3")
stat_fun <- function(ii, Ct, Co) {
  R <- Rt[ii]; S <- St[ii]; C <- Ct[ii]; O <- Co[ii]
  c(var_R = var(R), var_S = var(S), var_C = var(C), cov_C_RS2 = 2 * cov(C, R + S), var_total = var(R + S + C),
    S_minus_C = var(S) - var(C), var_C_own = var(O), Cown_minus_R = var(O) - var(R), cor_C_RS = cor(C, R + S))
}
out <- map_dfr(names(methods), function(lab) {
  Ct <- log(day_E(methods[[lab]], "m_pop") / day_E("n_A", "m_pop"))
  Co <- log(day_E(methods[[lab]], "m_subj") / day_E("n_A", "m_subj"))
  est <- stat_fun(seq_along(Rt), Ct, Co)
  bs <- apply(idx, 2, stat_fun, Ct = Ct, Co = Co)
  tibble(method = lab, term = names(est), estimate = unname(est),
         lo = apply(bs, 1, function(x) pct_ci(x)[1]), hi = apply(bs, 1, function(x) pct_ci(x)[2]))
})
# consistency with the point estimates of 05_kcal.R
dec <- read_csv(file.path(DERIVED, "step05_decomposition.csv"), show_col_types = FALSE)
chk <- out %>% filter(term %in% c("var_R", "var_S", "var_C", "cov_C_RS2", "var_total")) %>%
  left_join(dec %>% pivot_longer(-method, names_to = "term", values_to = "ref"), by = c("method", "term"))
stopifnot(max(abs(chk$estimate - chk$ref)) < 1e-12)
write_csv(out, file.path(DERIVED, "step05_decomp_boot.csv"))
cat("05b done\n")
