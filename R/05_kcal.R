# 05_kcal.R: propagation of counts to day-level kcal; main table and main figures (step 5).
source("R/00_setup.R"); source("R/utils_budget.R")
suppressPackageStartupMessages(library(patchwork))

seg <- read_derived("seg_oracle")
cd <- read_derived("counts_detectors")
seg <- seg %>% left_join(cd %>% select(subject, meal, food, n_W1, n_W2, n_W3), by = c("subject", "meal", "food"))
stopifnot(!anyNA(seg$n_W3), nrow(seg) == 140)
save_derived(seg, "seg_all")

methods <- c("Oracle (video count)" = "n_A",
             "C1 duration x global rate" = "n_C1", "C2 duration x food rate" = "n_C2",
             "W1 roll velocity (Dong)" = "n_W1", "W2 pitch peaks" = "n_W2", "W3 LightGBM -> events" = "n_W3",
             "C3 food mean count (design control)" = "n_C3")
bt <- budget_table(seg, methods)
evp <- read_csv(file.path(DERIVED, "step04_event_prf.csv"), show_col_types = FALSE) %>% filter(tol == 1)
f1 <- setNames(evp$F1, c(W1 = "W1 roll velocity (Dong)", W2 = "W2 pitch peaks", W3 = "W3 LightGBM -> events")[evp$method])
main <- bt$table %>% mutate(F1 = unname(f1[method]))
write_csv(main, file.path(DERIVED, "step05_main_table.csv"))
write_csv(bt$days, file.path(DERIVED, "step05_days.csv"))
saveRDS(bt$boot_idx, file.path(DERIVED, "step05_boot_idx.rds"))

expect <- tribble(~method, ~bite_mass, ~exp_bias, ~exp_sd, ~exp_over25,
  "Oracle (video count)", "subject", 0.05, 0.15, 2,
  "Oracle (video count)", "population", 0.11, 0.28, 10,
  "C1 duration x global rate", "population", 0.22, 0.31, 11,
  "C2 duration x food rate", "population", 0.11, 0.27, 8,
  "W1 roll velocity (Dong)", "population", 0.11, 0.36, 10,
  "W2 pitch peaks", "population", 0.17, 0.39, 10,
  "W3 LightGBM -> events", "population", 0.10, 0.33, 9)
chk <- expect %>% left_join(main %>% select(method, bite_mass, day_bias, day_sd, n_over25), by = c("method", "bite_mass")) %>%
  mutate(d_bias_pp = 100 * (day_bias - exp_bias), d_sd_pp = 100 * (day_sd - exp_sd),
         within_tol = abs(d_bias_pp) <= 2 & abs(d_sd_pp) <= 2)
write_csv(chk, file.path(DERIVED, "step05_check.csv"))

# paired comparisons (same bootstrap resamples): each count method vs oracle-population and vs C2
comp <- bind_rows(
  map_dfr(c("W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events", "C1 duration x global rate", "C2 duration x food rate"),
          ~ paired_diff(bt$days, bt$boot_idx, c(.x, "population"), c("Oracle (video count)", "population"))),
  map_dfr(c("W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events"),
          ~ paired_diff(bt$days, bt$boot_idx, c(.x, "population"), c("C2 duration x food rate", "population"))),
  paired_diff(bt$days, bt$boot_idx, c("Oracle (video count)", "population"), c("Oracle (video count)", "subject")),
  map_dfr(c("W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events"),
          ~ paired_diff(bt$days, bt$boot_idx, c(.x, "subject"), c("Oracle (video count)", "subject"))))
write_csv(comp, file.path(DERIVED, "step05_paired.csv"))

# ---- decomposition on the log scale, day level:
# log(E_hat/E) = log(E_or_subj/E)            [R: calibration residual (spat vs real bites, annotation, complete consumption, label density)]
#              + log(E_or_pop/E_or_subj)     [S: individual bite size vs population]
#              + log(E_m_pop/E_or_pop)       [C: counting error of method m]
day_E <- function(cc, mc) seg %>% group_by(subject) %>% summarise(E = sum(.data[[cc]] * .data[[mc]] * dens), .groups = "drop") %>% arrange(subject) %>% pull(E)
Etrue <- seg %>% group_by(subject) %>% summarise(E = sum(kcal), .groups = "drop") %>% arrange(subject) %>% pull(E)
Rt <- log(day_E("n_A", "m_subj") / Etrue); St <- log(day_E("n_A", "m_pop") / day_E("n_A", "m_subj"))
dec <- map_dfr(c("C1 duration x global rate", "C2 duration x food rate", "W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events"), function(lab) {
  Ct <- log(day_E(methods[[lab]], "m_pop") / day_E("n_A", "m_pop"))
  tibble(method = lab, var_R = var(Rt), var_S = var(St), var_C = var(Ct), cov_RS2 = 2 * cov(Rt, St),
         cov_C_RS2 = 2 * cov(Ct, Rt + St), var_total = var(Rt + St + Ct),
         sd_R = sd(Rt), sd_RS = sd(Rt + St), sd_RSC = sd(Rt + St + Ct), sd_C = sd(Ct), cor_C_RS = cor(Ct, Rt + St))
})
stopifnot(all(abs(dec$var_R + dec$var_S + dec$var_C + dec$cov_RS2 + dec$cov_C_RS2 - dec$var_total) < 1e-10))
write_csv(dec, file.path(DERIVED, "step05_decomposition.csv"))
write_csv(tibble(subject = sort(unique(seg$subject)), R = Rt, S = St), file.path(DERIVED, "step05_decomp_terms_RS.csv"))

# ---------------------------------------------------------------- figures (paper style)
theme_paper <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 6.5),
                                             legend.text = element_text(size = 7), plot.title = element_text(size = 8, hjust = 0),
                                             strip.background = element_blank(), strip.text = element_text(size = 7.5, hjust = 0))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
COL_SC <- c("Participant-calibrated bite" = unname(OKABE["blue"]), "Population bite (LOSO)" = unname(OKABE["vermillion"]))
LAB <- c("Oracle (video count)" = "Video count (oracle)", "C1 duration x global rate" = "Duration x global bite rate",
         "C2 duration x food rate" = "Duration x food bite rate", "W1 roll velocity (Dong)" = "Wrist: roll velocity (Dong)",
         "W2 pitch peaks" = "Wrist: pitch peaks", "W3 LightGBM -> events" = "Wrist: LightGBM events",
         "C3 food mean count (design control)" = "Mean count per food")
blocks <- list(
  list(title = "Participant-calibrated bite mass", sc = "subject",
       m = c("Oracle (video count)", "W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events")),
  list(title = "Population bite mass (leave-one-subject-out)", sc = "population",
       m = c("Oracle (video count)", "C1 duration x global rate", "C2 duration x food rate", "W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events")),
  list(title = "Design control: reconstructs the fixed portion, not a method", sc = "population", m = c("C3 food mean count (design control)")))
panel4 <- function(bl, show_x) {
  d <- bt$days %>% filter(bite_mass == bl$sc, method %in% bl$m) %>% mutate(y = factor(LAB[method], levels = rev(LAB[bl$m])))
  s <- main %>% filter(bite_mass == bl$sc, method %in% bl$m) %>% mutate(y = factor(LAB[method], levels = rev(LAB[bl$m])))
  col <- if (bl$sc == "subject") COL_SC[1] else COL_SC[2]
  ggplot(d, aes(e, y)) +
    annotate("rect", xmin = -0.25, xmax = 0.25, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_point(colour = col, position = position_jitter(height = 0.13, width = 0, seed = 7), size = 0.9, alpha = 0.6) +
    geom_errorbarh(data = s, aes(y = y, xmin = bias_lo, xmax = bias_hi), inherit.aes = FALSE, height = 0.35, linewidth = 0.4) +
    geom_point(data = s, aes(x = day_bias, y = y), inherit.aes = FALSE, shape = 23, size = 1.9, fill = "white") +
    annotate("rect", xmin = 1.03, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "white") +
    geom_text(data = s, aes(x = 1.30, y = y, label = sprintf("%.0f%% (%.0f-%.0f)", 100 * day_sd, 100 * sd_lo, 100 * sd_hi)),
              inherit.aes = FALSE, size = 2.3, hjust = 1) +
    geom_text(data = s, aes(x = 1.63, y = y, label = sprintf("%d/20", n_over25)), inherit.aes = FALSE, size = 2.3, hjust = 1) +
    coord_cartesian(xlim = c(-0.62, 1.66), expand = FALSE, clip = "off") +
    scale_x_continuous(labels = scales::percent, breaks = seq(-0.5, 1, 0.25)) +
    labs(x = if (show_x) "Day-level relative error in energy intake, (estimated - true) / true" else NULL, y = NULL, title = bl$title) +
    theme_paper + theme(plot.title = element_text(size = 7.5, face = "bold"), panel.grid.major.y = element_blank(),
                        axis.text.x = if (show_x) element_text(size = 6.5) else element_blank(),
                        axis.ticks.x = if (show_x) element_line() else element_blank())
}
hdr <- ggplot() + annotate("text", x = 1.30, y = 0, label = "SD (95% CI)", size = 2.3, hjust = 1, fontface = "bold") +
  annotate("text", x = 1.63, y = 0, label = "Beyond \u00b125%", size = 2.3, hjust = 1, fontface = "bold") +
  annotate("text", x = -0.62, y = 0, label = "Points: participants (n = 20); diamond and bar: bias with 95% CI; grey band: \u00b125%",
           size = 2.2, hjust = 0, colour = "grey30") +
  coord_cartesian(xlim = c(-0.62, 1.66), expand = FALSE, clip = "off") + theme_void()
p4 <- hdr / panel4(blocks[[1]], FALSE) / panel4(blocks[[2]], FALSE) / panel4(blocks[[3]], TRUE) +
  plot_layout(heights = c(0.35, 4, 6, 1.1))
save_fig(p4, "fig4_day_error", 7, 5.2)

# decomposition figure: SD of the log day error when each source is added
dec_long <- dec %>% transmute(method, `Calibration residual` = sd_R, `+ individual bite size (population bite)` = sd_RS,
                              `+ counting error of the method` = sd_RSC) %>%
  pivot_longer(-method, names_to = "stage", values_to = "sd") %>%
  mutate(stage = factor(stage, levels = c("Calibration residual", "+ individual bite size (population bite)", "+ counting error of the method")),
         method = factor(method, levels = rev(c("C1 duration x global rate", "C2 duration x food rate", "W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events")),
                         labels = rev(c("Duration x global bite rate", "Duration x food bite rate", "Wrist: roll velocity (Dong)", "Wrist: pitch peaks", "Wrist: LightGBM events"))))
p5a <- ggplot(dec_long, aes(sd, method, colour = stage)) +
  geom_line(aes(group = method), colour = "grey70", linewidth = 0.5) + geom_point(size = 2) +
  scale_colour_manual(values = c(unname(OKABE["blue"]), unname(OKABE["vermillion"]), unname(OKABE["black"])), name = NULL) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "SD of log(estimated / true) day energy", y = NULL, title = "a  Error accumulates from bite size and counting") +
  guides(colour = guide_legend(ncol = 1)) + theme_paper + theme(legend.position = "bottom")
vl <- dec %>% transmute(method, `Calibration residual` = var_R, `Individual bite size` = var_S, `Counting` = var_C,
                        `2cov(R, S)` = cov_RS2, `2cov(C, R + S)` = cov_C_RS2) %>% pivot_longer(-method, names_to = "term", values_to = "v") %>%
  mutate(term = factor(term, levels = c("Calibration residual", "Individual bite size", "Counting", "2cov(R, S)", "2cov(C, R + S)")),
         method = factor(method, levels = rev(c("C1 duration x global rate", "C2 duration x food rate", "W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events")),
                         labels = rev(c("Duration x global bite rate", "Duration x food bite rate", "Wrist: roll velocity (Dong)", "Wrist: pitch peaks", "Wrist: LightGBM events"))))
p5b <- ggplot(vl, aes(v, method, fill = term)) + geom_col(width = 0.6) + geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c(`Calibration residual` = unname(OKABE["blue"]), `Individual bite size` = unname(OKABE["vermillion"]),
                               Counting = "grey25", `2cov(R, S)` = unname(OKABE["yellow"]),
                               `2cov(C, R + S)` = unname(OKABE["purple"])), name = NULL) +
  labs(x = "Variance of log(estimated / true), additive terms", y = NULL, title = "b  Variance budget (population bite)") +
  guides(fill = guide_legend(ncol = 2)) + theme_paper + theme(legend.position = "bottom", axis.text.y = element_blank())
save_fig(p5a + p5b + plot_layout(widths = c(1, 1)), "fig5_decomposition", 7, 3.4)

# Supplementary Figure S7 (file name kept as figS_day_BA): day-level relative error by method and menu,
# population bite mass; points are participants, diamond and bar the menu bias with a 95% percentile bootstrap CI
# (participants resampled within menu, B_BOOT, seed SEED). Drawn after every derived file above is written, so the
# random draws here cannot change any derived output.
mmenu <- seg %>% distinct(subject, arm) %>% mutate(menu = paste("Menu", toupper(arm)))
s7m <- c("Oracle (video count)", "C1 duration x global rate", "C2 duration x food rate", "W1 roll velocity (Dong)", "W2 pitch peaks", "W3 LightGBM -> events")
s7 <- bt$days %>% filter(bite_mass == "population", method %in% s7m) %>% left_join(mmenu, by = "subject") %>%
  mutate(y = factor(LAB[method], levels = rev(LAB[s7m])))
set.seed(SEED)
s7s <- s7 %>% group_by(y, menu) %>% summarise(bias = mean(e), bs = list(replicate(B_BOOT, mean(sample(e, length(e), replace = TRUE)))),
                                              n = n(), .groups = "drop") %>%
  mutate(lo = map_dbl(bs, ~ pct_ci(.x)[1]), hi = map_dbl(bs, ~ pct_ci(.x)[2])) %>% select(-bs)
COL_MENU <- c("Menu A" = unname(OKABE["blue"]), "Menu B" = unname(OKABE["vermillion"]))
off <- c("Menu A" = 0.15, "Menu B" = -0.15)
s7 <- s7 %>% mutate(yy = as.numeric(y) + off[menu])
s7s <- s7s %>% mutate(yy = as.numeric(y) + off[menu])
set.seed(SEED); s7$yj <- s7$yy + runif(nrow(s7), -0.06, 0.06)
ps7 <- ggplot(s7, aes(e, yj, colour = menu)) +
  annotate("rect", xmin = -0.25, xmax = 0.25, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_point(size = 0.9, alpha = 0.6) +
  geom_errorbarh(data = s7s, aes(y = yy, xmin = lo, xmax = hi, colour = menu), inherit.aes = FALSE, height = 0.12, linewidth = 0.4) +
  geom_point(data = s7s, aes(x = bias, y = yy, colour = menu), inherit.aes = FALSE, shape = 23, size = 1.9, fill = "white") +
  scale_colour_manual(values = COL_MENU, name = NULL) +
  scale_y_continuous(breaks = seq_along(levels(s7$y)), labels = levels(s7$y), expand = expansion(add = 0.4)) +
  scale_x_continuous(labels = scales::percent, breaks = seq(-0.5, 1, 0.25)) +
  labs(x = "Day-level relative error in energy intake, (estimated - true) / true", y = NULL,
       title = "Day-level error by menu, population bite mass (leave-one-subject-out)",
       subtitle = "Points: participants (10 per menu); diamond and bar: menu bias with 95% bootstrap CI (participants resampled within menu); grey band: +-25%") +
  theme_paper + theme(legend.position = "bottom", panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank(),
                      plot.subtitle = element_text(size = 6.5, colour = "grey30"))
save_fig(ps7, "figS_day_BA", 7, 4.5)
cat("05_kcal.R done\n")
