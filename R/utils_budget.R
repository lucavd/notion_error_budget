# utils_budget.R: counts x bite mass x energy density -> kcal; day-level error summaries.
# Population constants never include the subject being evaluated.

# Adds m_subj (own spat bites), m_pop (all other subjects incl. pilots, pooled),
# m_pop19 (other main subjects only, pooled) to a segment table (subject, food).
add_bite_mass <- function(seg, spat_sf) {
  tot <- spat_sf %>% group_by(food) %>% summarise(S = sum(sum_spat), N = sum(n_spat), .groups = "drop")
  tot19 <- spat_sf %>% filter(!pilot) %>% group_by(food) %>% summarise(S19 = sum(sum_spat), N19 = sum(n_spat), .groups = "drop")
  own <- spat_sf %>% select(subject, food, n_own = n_spat, s_own = sum_spat)
  seg %>% left_join(own, by = c("subject", "food")) %>% left_join(tot, by = "food") %>% left_join(tot19, by = "food") %>%
    mutate(m_subj = s_own / n_own,
           m_pop = (S - s_own) / (N - n_own),
           m_pop19 = (S19 - s_own) / (N19 - n_own)) %>%
    select(-S, -N, -S19, -N19, -s_own)
}

# LOSO sensor-free counts: C1 duration x global rate, C2 duration x food rate, C3 food mean count
add_sensor_free <- function(seg, ref = "n_A") {
  seg$n_C1 <- NA_real_; seg$n_C2 <- NA_real_; seg$n_C3 <- NA_real_
  for (s in unique(seg$subject)) {
    tr <- seg$subject != s; te <- !tr
    rate <- sum(seg[[ref]][tr]) / sum(seg$dur_s[tr])
    rf <- tapply(seg[[ref]][tr], seg$food[tr], sum) / tapply(seg$dur_s[tr], seg$food[tr], sum)
    fm <- tapply(seg[[ref]][tr], seg$food[tr], mean)
    seg$n_C1[te] <- seg$dur_s[te] * rate
    seg$n_C2[te] <- seg$dur_s[te] * rf[seg$food[te]]
    seg$n_C3[te] <- fm[seg$food[te]]
  }
  seg
}

day_errors <- function(seg, count_col, mass_col, dens_col = "dens", truth_col = "kcal") {
  seg %>% mutate(est = .data[[count_col]] * .data[[mass_col]] * .data[[dens_col]], true = .data[[truth_col]]) %>%
    group_by(subject) %>% summarise(true = sum(true), est = sum(est), .groups = "drop") %>%
    mutate(e = (est - true) / true)
}

summ_e <- function(e) {
  c(bias = mean(e), sd = sd(e), mean_abs = mean(abs(e)), loa_lo = mean(e) - 1.96 * sd(e),
    loa_hi = mean(e) + 1.96 * sd(e), n_over25 = sum(abs(e) > 0.25), n = length(e))
}

# One row per method x bite-mass scenario. `methods`: named character vector label -> count column.
# The same bootstrap resamples (seed SEED) are used for every row, so rows are paired.
budget_table <- function(seg, methods, masses = c(subject = "m_subj", population = "m_pop"),
                         ref = "n_A", dens_col = "dens", truth_col = "kcal", B = B_BOOT, seed = SEED) {
  subs <- sort(unique(seg$subject))
  set.seed(seed)
  idx <- replicate(B, sample(length(subs), length(subs), replace = TRUE))
  rows <- list(); days <- list()
  for (lab in names(methods)) for (sc in names(masses)) {
    cc <- methods[[lab]]; mc <- masses[[sc]]
    de <- day_errors(seg, cc, mc, dens_col, truth_col) %>% arrange(subject)
    stopifnot(identical(de$subject, subs))
    e <- de$e
    bs <- apply(idx, 2, function(ii) { x <- e[ii]; c(mean(x), sd(x), mean(abs(x))) })
    s <- summ_e(e)
    segm <- seg %>% mutate(est = .data[[cc]] * .data[[mc]] * .data[[dens_col]],
                           rel = est / .data[[truth_col]] - 1)
    rows[[length(rows) + 1]] <- tibble(
      method = lab, bite_mass = sc,
      day_bias = s[["bias"]], bias_lo = pct_ci(bs[1, ])[1], bias_hi = pct_ci(bs[1, ])[2],
      day_sd = s[["sd"]], sd_lo = pct_ci(bs[2, ])[1], sd_hi = pct_ci(bs[2, ])[2],
      day_mean_abs = s[["mean_abs"]], mabs_lo = pct_ci(bs[3, ])[1], mabs_hi = pct_ci(bs[3, ])[2],
      loa_lo = s[["loa_lo"]], loa_hi = s[["loa_hi"]], n_over25 = s[["n_over25"]], n_subj = s[["n"]],
      seg_count_mae = mean(abs(seg[[cc]] - seg[[ref]])), seg_count_bias = mean(seg[[cc]] - seg[[ref]]),
      seg_rel_median_abs = median(abs(segm$rel)), seg_rel_bias = mean(segm$rel), seg_rel_sd = sd(segm$rel))
    days[[length(days) + 1]] <- de %>% mutate(method = lab, bite_mass = sc)
  }
  list(table = bind_rows(rows), days = bind_rows(days), boot_idx = idx)
}

# Paired bootstrap CI for the difference in day-level SD (and bias) between two rows of `days`
paired_diff <- function(days, idx, a, b) {
  ea <- days %>% filter(method == a[1], bite_mass == a[2]) %>% arrange(subject) %>% pull(e)
  eb <- days %>% filter(method == b[1], bite_mass == b[2]) %>% arrange(subject) %>% pull(e)
  bs_sd <- apply(idx, 2, function(ii) sd(ea[ii]) - sd(eb[ii]))
  bs_bias <- apply(idx, 2, function(ii) mean(ea[ii]) - mean(eb[ii]))
  # note: tibble() evaluates sequentially, so bootstrap vectors must not share names with output columns
  tibble(a = paste(a, collapse = " / "), b = paste(b, collapse = " / "),
         d_sd = sd(ea) - sd(eb), d_sd_lo = pct_ci(bs_sd)[1], d_sd_hi = pct_ci(bs_sd)[2],
         d_bias = mean(ea) - mean(eb), d_bias_lo = pct_ci(bs_bias)[1], d_bias_hi = pct_ci(bs_bias)[2])
}
