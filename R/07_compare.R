# 07_compare.R: comparison of the lead analysis with the independent re-implementation (step 7).
# The independent outputs (Python, written from PLAN.md without access to results; frozen 2026-09-26 00:46 CEST)
# are in verify/independent/. Zero tolerance on counts; floats compared to 1e-6 (deterministic quantities);
# W3 (random inner split) compared against the pre-registered +-2 pp tolerance.
source("R/00_setup.R"); source("R/utils_signal.R"); source("R/utils_budget.R")
VI <- file.path(PROJECT_DIR, "verify", "independent")
vs <- read_csv(file.path(VI, "verify_segments.csv"), show_col_types = FALSE, col_types = cols(subject = "c", meal = "c", food = "c")) %>%
  mutate(across(c(subject, meal, food), ~ sprintf("%02d", as.integer(.x))))
vd <- read_csv(file.path(VI, "verify_day_table.csv"), show_col_types = FALSE)
ve <- read_csv(file.path(VI, "verify_events.csv"), show_col_types = FALSE)
seg <- read_derived("seg_all")
w1ge <- read_derived("counts_rules_w1ge")
KEY <- c("subject", "meal", "food")
j <- seg %>% select(all_of(KEY), n_A, dur_s, m_subj, m_pop, m_pop19, n_C1, n_C2, n_C3, n_W1, n_W2, n_W3) %>%
  left_join(w1ge %>% select(all_of(KEY), n_W1_ge = n_W1), by = KEY) %>%
  inner_join(vs, by = KEY, suffix = c("", "_ind"))
stopifnot(nrow(j) == 140)
cmp_seg <- function(a, b, tol = 0) tibble(n = nrow(j), n_differ = sum(abs(j[[a]] - j[[b]]) > tol), max_abs_diff = max(abs(j[[a]] - j[[b]])))
segc <- bind_rows(
  n_A = cmp_seg("n_A", "n_A_ind"), duration = cmp_seg("dur_s", "dur_s_ind", 1e-6),
  m_subj = cmp_seg("m_subj", "m_subj_ind", 1e-6), m_pop = cmp_seg("m_pop", "m_pop_ind", 1e-6), m_pop_no_pilots = cmp_seg("m_pop19", "m_pop_no_pilots", 1e-6),
  n_C1 = cmp_seg("n_C1", "n_C1_ind", 1e-6), n_C2 = cmp_seg("n_C2", "n_C2_ind", 1e-6), n_C3 = cmp_seg("n_C3", "n_C3_ind", 1e-6),
  n_W1_strict = cmp_seg("n_W1", "n_W1_strict_gt_sensitivity"), n_W1_at_least = cmp_seg("n_W1_ge", "n_W1_ind"),
  n_W2 = cmp_seg("n_W2", "n_W2_ind"), n_W3 = cmp_seg("n_W3", "n_W3_ind"), .id = "quantity") %>%
  mutate(tolerance = case_when(quantity %in% c("n_A", "n_W1_strict", "n_W1_at_least", "n_W2") ~ "0 (counts)",
                               quantity == "n_W3" ~ "not expected identical (random inner split)", TRUE ~ "1e-6"),
         agree = ifelse(quantity == "n_W3", NA, n_differ == 0))
w3cor <- cor(j$n_W3, j$n_W3_ind)
write_csv(segc, file.path(PROJECT_DIR, "verify", "step07_segments_comparison.csv"))

# day-level rows
map_m <- c(oracle_A = "Oracle (video count)", C1_duration_x_global_rate = "C1 duration x global rate", C2_duration_x_food_rate = "C2 duration x food rate",
           `C3_food_mean_count(design_control)` = "C3 food mean count (design control)", W1_strict_gt_sensitivity = "W1 roll velocity (Dong)",
           W2_pitch_peaks = "W2 pitch peaks", W3_LightGBM_events = "W3 LightGBM -> events")
mt <- read_csv(file.path(DERIVED, "step05_main_table.csv"), show_col_types = FALSE)
dayc <- vd %>% filter(method %in% names(map_m)) %>% mutate(method_lead = map_m[method]) %>%
  inner_join(mt, by = c("method_lead" = "method", "bite_mass"), suffix = c("_ind", "_lead")) %>%
  transmute(method = method_lead, bite_mass, bias_lead = day_bias, bias_ind = bias, sd_lead = day_sd, sd_ind = sd,
            over25_lead = n_over25_lead, over25_ind = n_over25_ind,
            d_bias_pp = 100 * (bias_ind - bias_lead), d_sd_pp = 100 * (sd_ind - sd_lead),
            criterion = ifelse(grepl("W3", method), "+-2 pp", "identical (1e-3)"),
            agree = ifelse(grepl("W3", method), abs(d_bias_pp) <= 2 & abs(d_sd_pp) <= 2,
                           abs(d_bias_pp) < 0.1 & abs(d_sd_pp) < 0.1 & over25_lead == over25_ind))
write_csv(dayc, file.path(PROJECT_DIR, "verify", "step07_day_comparison.csv"))

# events (tolerance 1 s): W2 identical expected; W1 compared on the ">=" variant (independent primary); W3 approximate
segs <- readRDS(file.path(DERIVED, "segs.rds")); eg <- readRDS(file.path(DERIVED, "events_rules_w1ge.rds"))
m1 <- map_dfr(seq_along(segs), function(i) { r <- match_events(eg$W1[[i]], segs[[i]]$bites_A, segs[[i]]$drinks, 1); as_tibble(as.list(r)) })
evl <- read_csv(file.path(DERIVED, "step04_event_prf.csv"), show_col_types = FALSE) %>% filter(tol == 1)
evc <- bind_rows(
  tibble(method = "W1 (>= variant)", TP_lead = sum(m1$tp), FP_lead = sum(m1$fp), FN_lead = sum(m1$fn)),
  evl %>% filter(method == "W2") %>% transmute(method = "W2", TP_lead = TP, FP_lead = FP, FN_lead = FN),
  evl %>% filter(method == "W3") %>% transmute(method = "W3", TP_lead = TP, FP_lead = FP, FN_lead = FN)) %>%
  mutate(F1_lead = 2 * TP_lead / (2 * TP_lead + FP_lead + FN_lead)) %>%
  bind_cols(ve %>% filter(tol_s == 1, method %in% c("W1", "W2", "W3")) %>% arrange(match(method, c("W1", "W2", "W3"))) %>%
              transmute(TP_ind = TP, FP_ind = FP, FN_ind = FN, F1_ind = F1)) %>%
  mutate(agree = ifelse(method == "W3", abs(F1_lead - F1_ind) <= 0.02, TP_lead == TP_ind & FP_lead == FP_ind & FN_lead == FN_ind))
write_csv(evc, file.path(PROJECT_DIR, "verify", "step07_events_comparison.csv"))

# long table used by the verification log
inv <- read_csv(file.path(DERIVED, "inventory.csv"), show_col_types = FALSE)
vinv <- read_csv(file.path(VI, "verify_inventory.csv"), show_col_types = FALSE)
gi <- function(k) vinv$value[vinv$item == k]
agr <- read_csv(file.path(DERIVED, "label_agreement.csv"), show_col_types = FALSE)
auc <- read_csv(file.path(DERIVED, "step04_auc.csv"), show_col_types = FALSE)
auc_ind <- ve$value[!is.na(ve$metric) & ve$metric == "sample_AUC_LOSO"]
long <- tribble(
  ~item, ~lead, ~independent,
  "subjects", inv$observed[1], gi("subjects_with_signal"),
  "segments", inv$observed[2], gi("segments_subject_meal_food"),
  "bites_A", inv$observed[4], gi("raterA_food_bites_inside_segment_pm1s"),
  "drinks", inv$observed[6], gi("raterA_drink_rows_inside_segment_same_subject_meal_pm1s"),
  "spat", inv$observed[7], gi("spat_valid_numeric_total"),
  "label_agreement", round(agr$agreement[1], 5), round(gi("eating_union_agreement_AunionBorig_dominant"), 5),
  "AUC", round(auc$auc, 3), round(auc_ind, 3)) %>%
  mutate(agree = ifelse(item == "AUC", abs(lead - independent) <= 0.01, lead == independent), lead = as.character(lead), independent = as.character(independent))
long <- bind_rows(long,
  dayc %>% transmute(item = paste(method, bite_mass, sep = "|"), lead = sprintf("%+.1f%% / %.1f%%", 100 * bias_lead, 100 * sd_lead),
                     independent = sprintf("%+.1f%% / %.1f%%", 100 * bias_ind, 100 * sd_ind), agree),
  evc %>% transmute(item = paste0("F1_", substr(method, 1, 2)), lead = sprintf("%.3f", F1_lead), independent = sprintf("%.3f", F1_ind), agree),
  segc %>% filter(quantity %in% c("n_W1_strict", "n_W2", "n_W3")) %>%
    transmute(item = paste0("MAE_", c(n_W1_strict = "W1", n_W2 = "W2", n_W3 = "W3")[quantity]),
              lead = sprintf("%.2f", c(mean(abs(j$n_W1 - j$n_A)), mean(abs(j$n_W2 - j$n_A)), mean(abs(j$n_W3 - j$n_A)))),
              independent = sprintf("%.2f", c(mean(abs(j$n_W1_strict_gt_sensitivity - j$n_A)), mean(abs(j$n_W2_ind - j$n_A)), mean(abs(j$n_W3_ind - j$n_A)))),
              agree = c(n_differ[1] == 0, n_differ[2] == 0, NA)))
write_csv(long, file.path(PROJECT_DIR, "verify", "step07_comparison.csv"))
write_csv(tibble(w3_count_correlation = w3cor), file.path(PROJECT_DIR, "verify", "step07_w3_correlation.csv"))
# W3 Monte Carlo replicates of the inner split (same R pipeline, INNER_SEED_OFFSET 0-19) plus the independent run(s)
seeds <- list.files(DERIVED, pattern = "^counts_ml(_seed[0-9]+)?\\.rds$", full.names = TRUE)
reps <- map_dfr(seeds, function(f) {
  cm <- readRDS(f); s2 <- seg %>% select(-n_W3) %>% left_join(cm %>% select(all_of(KEY), n_W3), by = KEY)
  budget_table(s2, c(W3 = "n_W3"), c(subject = "m_subj", population = "m_pop"))$table %>%
    mutate(replicate = sub("\\.rds$", "", basename(f)), mae = mean(abs(cm$n_W3 - cm$n_ref)))
})
ind_rows <- vd %>% filter(method %in% c("W3_LightGBM_events", "W3_sensitivity_inner_seed_0based")) %>%
  transmute(replicate = paste0("independent_", method), bite_mass, day_bias = bias, day_sd = sd, sd_lo, sd_hi, n_over25, mae = seg_count_mae)
write_csv(bind_rows(reps %>% select(replicate, bite_mass, day_bias, day_sd, sd_lo, sd_hi, n_over25, mae), ind_rows),
          file.path(PROJECT_DIR, "verify", "step07_w3_replicates.csv"))
cat("07 done\n")
