# 04c_events_eval.R: event-level agreement (precision, recall, F1), FP on drinks, count agreement,
# parameter stability and example traces (step 4 checkpoint).
source("R/00_setup.R"); source("R/utils_signal.R")
suppressPackageStartupMessages(library(patchwork))

segs <- readRDS(file.path(DERIVED, "segs.rds"))
er <- readRDS(file.path(DERIVED, "events_rules.rds")); em <- readRDS(file.path(DERIVED, "events_ml.rds"))
cr <- readRDS(file.path(DERIVED, "counts_rules.rds")); cm <- readRDS(file.path(DERIVED, "counts_ml.rds"))
subj <- map_chr(segs, "subject"); subs <- sort(unique(subj))
EV <- list(W1 = er$W1, W2 = er$W2, W3 = em$W3)
MLAB <- c(W1 = "Wrist: roll velocity (Dong)", W2 = "Wrist: pitch peaks", W3 = "Wrist: LightGBM events")  # display labels only

# per segment TP / FP / FN / FP on drinks, for each method and tolerance
ev_seg <- map_dfr(names(EV), function(m) map_dfr(c(0.5, 1, 2), function(tol) map_dfr(seq_along(segs), function(i) {
  r <- match_events(EV[[m]][[i]], segs[[i]]$bites_A, segs[[i]]$drinks, tol)
  tibble(method = m, tol = tol, i = i, subject = subj[i], food = segs[[i]]$food, tp = r[["tp"]], fp = r[["fp"]], fn = r[["fn"]], fp_drink = r[["fp_drink"]])
})))
saveRDS(ev_seg, file.path(DERIVED, "step04_event_matching.rds"))

prf <- function(d) { P <- sum(d$tp) / (sum(d$tp) + sum(d$fp)); R <- sum(d$tp) / (sum(d$tp) + sum(d$fn)); c(P = P, R = R, F1 = 2 * P * R / (P + R)) }
set.seed(SEED); idx <- replicate(B_BOOT, sample(subs, length(subs), replace = TRUE))
ev_tab <- ev_seg %>% group_by(method, tol) %>% group_modify(function(d, key) {
  by_s <- split(d, d$subject)
  bs <- apply(idx, 2, function(ss) prf(bind_rows(by_s[ss])))
  pt <- prf(d)
  tibble(TP = sum(d$tp), FP = sum(d$fp), FN = sum(d$fn), FP_on_drinks = sum(d$fp_drink),
         precision = pt[["P"]], p_lo = pct_ci(bs["P", ])[1], p_hi = pct_ci(bs["P", ])[2],
         recall = pt[["R"]], r_lo = pct_ci(bs["R", ])[1], r_hi = pct_ci(bs["R", ])[2],
         F1 = pt[["F1"]], f_lo = pct_ci(bs["F1", ])[1], f_hi = pct_ci(bs["F1", ])[2],
         share_FP_on_drinks = sum(d$fp_drink) / sum(d$fp))
}) %>% ungroup()
write_csv(ev_tab, file.path(DERIVED, "step04_event_prf.csv"))

# drinks detected: share of drinks that attract at least one FP (tol 1 s)
n_drinks <- sum(map_int(segs, ~ nrow(.x$drinks)))

# counts per segment
counts <- cr %>% select(subject, meal, food, n_ref, n_W1, n_W2) %>% left_join(cm %>% select(subject, meal, food, n_W3), by = c("subject", "meal", "food"))
stopifnot(nrow(counts) == 140, !anyNA(counts$n_W3))
saveRDS(counts, file.path(DERIVED, "counts_detectors.rds"))
cnt_tab <- counts %>% pivot_longer(c(n_W1, n_W2, n_W3), names_to = "method", values_to = "n_hat") %>% mutate(method = sub("n_", "", method), d = n_hat - n_ref) %>%
  group_by(method) %>% summarise(mae = mean(abs(d)), bias = mean(d), sd = sd(d), loa_lo = bias - 1.96 * sd, loa_hi = bias + 1.96 * sd,
                                 rel_mae = mean(abs(d) / n_ref), cor = cor(n_hat, n_ref), .groups = "drop")
write_csv(cnt_tab, file.path(DERIVED, "step04_count_agreement.csv"))

# per-subject F1 (tol 1) and count MAE, for best / median / worst subjects
subj_perf <- ev_seg %>% filter(tol == 1) %>% group_by(subject, method) %>% summarise(tp = sum(tp), fp = sum(fp), fn = sum(fn), .groups = "drop") %>%
  mutate(F1 = 2 * tp / (2 * tp + fp + fn)) %>% group_by(subject) %>% summarise(F1_mean = mean(F1), .groups = "drop") %>% arrange(desc(F1_mean))
write_csv(subj_perf, file.path(DERIVED, "step04_subject_F1.csv"))

# sample-level AUC of the LOSO probabilities (vs rater-A labels), with cluster bootstrap CI.
# (04b wrote NA in step04_ml_summary.csv because n1 * n0 overflowed integers; recomputed here from the saved probabilities.)
auc_fun <- function(y, p) { r <- rank(p); n1 <- as.numeric(sum(y == 1)); n0 <- as.numeric(sum(y == 0)); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
yl <- lapply(segs, function(s) as.integer(s$lab_A)); pl <- em$probs
by_sub <- split(seq_along(segs), subj)
auc_pt <- auc_fun(unlist(yl), unlist(pl))
auc_bs <- apply(idx, 2, function(ss) { ii <- unlist(by_sub[ss]); auc_fun(unlist(yl[ii]), unlist(pl[ii])) })
write_csv(tibble(auc = auc_pt, auc_lo = pct_ci(auc_bs)[1], auc_hi = pct_ci(auc_bs)[2], n_boot = length(auc_bs),
                 n_samples = length(unlist(yl)), prevalence = mean(unlist(yl))), file.path(DERIVED, "step04_auc.csv"))

# ---------------------------------------------------------------- figures
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
MCOL <- c(W1 = unname(OKABE["vermillion"]), W2 = unname(OKABE["purple"]), W3 = unname(OKABE["blue"]))

# Bland-Altman of segment counts
ba <- counts %>% pivot_longer(c(n_W1, n_W2, n_W3), names_to = "method", values_to = "n_hat") %>% mutate(method = sub("n_", "", method),
                                                                                                     m = (n_hat + n_ref) / 2, d = n_hat - n_ref) %>%
  left_join(cnt_tab %>% select(method, bias, loa_lo, loa_hi), by = "method") %>% mutate(lab = factor(MLAB[method], levels = MLAB))
p_ba <- ggplot(ba, aes(m, d)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_hline(aes(yintercept = bias), colour = "black") + geom_hline(aes(yintercept = loa_lo), linetype = 2) + geom_hline(aes(yintercept = loa_hi), linetype = 2) +
  geom_point(aes(colour = method), size = 1, alpha = 0.7) + facet_wrap(~lab) + scale_colour_manual(values = MCOL, guide = "none") +
  labs(x = "Mean of detected and video count (bites per segment)", y = "Detected - video count")
save_fig(p_ba, "step04_count_BA", 8, 3.2)

# parameter stability across LOSO folds
pr <- read_csv(file.path(DERIVED, "step04_loso_params.csv"), show_col_types = FALSE, col_types = cols(subject = "c"))
pm <- read_csv(file.path(DERIVED, "step04_ml_params.csv"), show_col_types = FALSE, col_types = cols(subject = "c"))
stab <- bind_rows(
  pr %>% filter(method == "W1") %>% select(subject, T1, T2, T3, T4, sig, sgn) %>% pivot_longer(-subject) %>% mutate(method = "Wrist: roll velocity\n(Dong)"),
  pr %>% filter(method == "W2") %>% select(subject, P, D, sig) %>% pivot_longer(-subject) %>% mutate(method = "Wrist: pitch peaks"),
  pm %>% select(subject, sig, th, mind, gap) %>% pivot_longer(-subject) %>% mutate(method = "Wrist: LightGBM events\n(post-processing)")) %>%
  mutate(method = factor(method, levels = c("Wrist: roll velocity\n(Dong)", "Wrist: pitch peaks", "Wrist: LightGBM events\n(post-processing)")))  # keeps the W1-W2-W3 panel order; two lines keep the strip narrow
p_st <- ggplot(stab, aes(subject, value)) + geom_point(size = 1.2, colour = OKABE["blue"]) +
  facet_grid(method + name ~ ., scales = "free_y", switch = "y") +
  labs(x = "Left-out participant (fold)", y = NULL) + theme(strip.text.y.left = element_text(angle = 0, size = 6), strip.placement = "outside")
save_fig(p_st, "step04_param_stability", 7, 9)

# example traces: best, median, worst subject (mean F1 over the three detectors); segment with most bites
sel <- subj_perf$subject[c(1, ceiling(nrow(subj_perf) / 2), nrow(subj_perf))]
tr_panel <- function(sb, tag) {
  ii <- which(subj == sb); i <- ii[which.max(map_int(segs[ii], ~ nrow(.x$bites_A)))]; s <- segs[[i]]
  sig <- tibble(t = s$t, Pitch = s$pitch, `Roll (unwrapped)` = s$roll) %>% pivot_longer(-t, names_to = "signal")
  rng <- sig %>% group_by(signal) %>% summarise(lo = min(value), hi = max(value), .groups = "drop")
  bites <- tibble(a = s$bites_A[, 1], b = s$bites_A[, 2]) %>% tidyr::crossing(rng)
  drinks <- tibble(a = s$drinks[, 1], b = s$drinks[, 2]) %>% tidyr::crossing(rng)
  evs <- bind_rows(lapply(names(EV), function(m) tibble(method = m, x = EV[[m]][[i]]))) %>%
    tidyr::crossing(rng) %>% mutate(y = hi + (hi - lo) * c(W1 = 0.06, W2 = 0.12, W3 = 0.18)[method])
  ggplot(sig, aes(t, value)) +
    geom_rect(data = bites, aes(xmin = a, xmax = b, ymin = lo, ymax = hi), fill = OKABE["orange"], alpha = 0.3, inherit.aes = FALSE) +
    geom_rect(data = drinks, aes(xmin = a, xmax = b, ymin = lo, ymax = hi), fill = "grey50", alpha = 0.4, inherit.aes = FALSE) +
    geom_line(linewidth = 0.3) + geom_point(data = evs, aes(x, y, colour = method), shape = 25, size = 1.3, fill = NA, inherit.aes = FALSE) +
    facet_grid(signal ~ ., scales = "free_y") + scale_colour_manual(values = MCOL, labels = MLAB, name = "Detected") +
    labs(x = "Video time (s)", y = "Degrees", title = sprintf("%s participant (%s), %s, meal %s: %d bites (orange), %d %s (grey)",
                                                              tag, sb, PORTIONS$food_name[PORTIONS$food == s$food], s$meal, nrow(s$bites_A), nrow(s$drinks), ifelse(nrow(s$drinks) == 1, "drink", "drinks"))) +
    theme(plot.title = element_text(size = 8), legend.position = "bottom")
}
p_tr <- tr_panel(sel[1], "Best") / tr_panel(sel[2], "Median") / tr_panel(sel[3], "Worst") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p_tr, "step04_traces", 8, 10)

# precision / recall / F1 by tolerance
p_prf <- ev_tab %>% select(method, tol, precision, p_lo, p_hi, recall, r_lo, r_hi, F1, f_lo, f_hi) %>%
  pivot_longer(c(precision, recall, F1), names_to = "metric", values_to = "v") %>%
  mutate(lo = case_when(metric == "precision" ~ p_lo, metric == "recall" ~ r_lo, TRUE ~ f_lo),
         hi = case_when(metric == "precision" ~ p_hi, metric == "recall" ~ r_hi, TRUE ~ f_hi),
         metric = factor(metric, levels = c("precision", "recall", "F1"), labels = c("Precision", "Recall", "F1"))) %>%
  ggplot(aes(factor(tol), v, colour = method)) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.25) +
  facet_wrap(~metric) + scale_colour_manual(values = MCOL, labels = MLAB, name = NULL) + labs(x = "Matching tolerance (s)", y = NULL) +
  coord_cartesian(ylim = c(0, 1)) + theme(legend.position = "bottom")
save_fig(p_prf, "step04_prf", 7, 3.5)
cat("04c done\n")
