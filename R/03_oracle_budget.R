# 03_oracle_budget.R: error budget with the video count (oracle) and sensor-free controls (step 3).
source("R/00_setup.R"); source("R/utils_budget.R")
suppressPackageStartupMessages({library(lme4); library(patchwork)})

seg <- read_derived("segments"); spat_sf <- read_derived("spat_sf")
seg <- seg %>% add_bite_mass(spat_sf) %>% add_sensor_free(ref = "n_A")
stopifnot(!anyNA(seg$m_subj), !anyNA(seg$m_pop), all(seg$n_own >= 3))
save_derived(seg, "seg_oracle")

methods <- c("Oracle (video, rater A)" = "n_A", "C1 duration x global rate" = "n_C1",
             "C2 duration x food rate" = "n_C2", "C3 food mean count (design control)" = "n_C3")
bt <- budget_table(seg, methods)
write_csv(bt$table, file.path(DERIVED, "step03_budget.csv"))
write_csv(bt$days, file.path(DERIVED, "step03_days.csv"))

# expectations (PLAN sez. 1) and tolerance +-2 pp on bias and SD
expect <- tribble(~method, ~bite_mass, ~exp_bias, ~exp_sd, ~exp_over25,
  "Oracle (video, rater A)", "subject", 0.05, 0.15, 2,
  "Oracle (video, rater A)", "population", 0.11, 0.28, 10,
  "C1 duration x global rate", "population", 0.22, 0.31, 11,
  "C2 duration x food rate", "population", 0.11, 0.27, 8,
  "C3 food mean count (design control)", "population", NA, 0.05, NA)
chk <- expect %>% left_join(bt$table %>% select(method, bite_mass, day_bias, day_sd, n_over25), by = c("method", "bite_mass")) %>%
  mutate(d_bias_pp = 100 * (day_bias - exp_bias), d_sd_pp = 100 * (day_sd - exp_sd),
         within_tol = (is.na(d_bias_pp) | abs(d_bias_pp) <= 2) & abs(d_sd_pp) <= 2)
write_csv(chk, file.path(DERIVED, "step03_check.csv"))

# paired differences
pd <- bind_rows(
  paired_diff(bt$days, bt$boot_idx, c("Oracle (video, rater A)", "population"), c("Oracle (video, rater A)", "subject")),
  paired_diff(bt$days, bt$boot_idx, c("C2 duration x food rate", "population"), c("Oracle (video, rater A)", "population")),
  paired_diff(bt$days, bt$boot_idx, c("C1 duration x global rate", "population"), c("Oracle (video, rater A)", "population")))
write_csv(pd, file.path(DERIVED, "step03_paired_diff.csv"))

# ---- variance decomposition: crossed random effects subject x food on log(E_hat / E), 140 segments
vdec <- map_dfr(c(subject = "m_subj", population = "m_pop"), function(mc) {
  d <- seg %>% mutate(lr = log(n_A * .data[[mc]] * dens / kcal))
  m <- lmer(lr ~ 1 + (1 | subject) + (1 | food), data = d, REML = TRUE)
  v <- as.data.frame(VarCorr(m))
  tibble(component = v$grp, sd_log = v$sdcor, var = v$vcov, share = v$vcov / sum(v$vcov), intercept = fixef(m)[[1]])
}, .id = "bite_mass")
write_csv(vdec, file.path(DERIVED, "step03_vardecomp.csv"))
# the same decomposition for the mass-ratio term only: log(m_subj / m_pop) (bite-size of subject vs population)
d_m <- seg %>% mutate(lm = log(m_subj / m_pop))
m_m <- lmer(lm ~ 1 + (1 | subject) + (1 | food), data = d_m, REML = TRUE)
v_m <- as.data.frame(VarCorr(m_m))
write_csv(tibble(component = v_m$grp, sd_log = v_m$sdcor, share = v_m$vcov / sum(v_m$vcov)),
          file.path(DERIVED, "step03_vardecomp_massratio.csv"))

# food-level errors (oracle)
food_err <- seg %>% mutate(rel_subj = n_A * m_subj / grams - 1, rel_pop = n_A * m_pop / grams - 1) %>%
  group_by(food, food_name) %>%
  summarise(n = n(), med_abs_subj = median(abs(rel_subj)), bias_subj = mean(rel_subj), sd_subj = sd(rel_subj),
            med_abs_pop = median(abs(rel_pop)), bias_pop = mean(rel_pop), sd_pop = sd(rel_pop), .groups = "drop")
write_csv(food_err, file.path(DERIVED, "step03_food_errors.csv"))

# ---- figures
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
dd <- bt$days %>% filter(method == "Oracle (video, rater A)") %>%
  mutate(bite_mass = factor(bite_mass, levels = c("subject", "population"), labels = c("Participant-calibrated", "Population")))
st <- bt$table %>% filter(method == "Oracle (video, rater A)") %>%
  mutate(bite_mass = factor(bite_mass, levels = c("subject", "population"), labels = c("Participant-calibrated", "Population")))
p1 <- ggplot(dd, aes(bite_mass, e)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.25, ymax = 0.25, fill = OKABE["green"], alpha = 0.1) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_line(aes(group = subject), colour = OKABE["grey"], linewidth = 0.3) +
  geom_point(aes(colour = bite_mass), size = 1.6) +
  geom_errorbar(data = st, aes(x = bite_mass, ymin = bias_lo, ymax = bias_hi), inherit.aes = FALSE, width = 0.08,
                position = position_nudge(x = 0.18)) +
  geom_point(data = st, aes(x = bite_mass, y = day_bias), inherit.aes = FALSE, shape = 18, size = 3,
             position = position_nudge(x = 0.18)) +
  geom_text(data = st, aes(x = bite_mass, y = 0.72, label = sprintf("bias %+.0f%%\nSD %.0f%% (%.0f-%.0f)", 100 * day_bias, 100 * day_sd, 100 * sd_lo, 100 * sd_hi)),
            inherit.aes = FALSE, size = 2.6) +
  scale_colour_manual(values = c("Participant-calibrated" = unname(OKABE["blue"]), "Population" = unname(OKABE["vermillion"])), guide = "none") +
  scale_y_continuous(labels = scales::percent, limits = c(-0.6, 0.85)) +
  labs(x = "Bite mass", y = "Day-level relative error in kcal (video count)")
save_fig(p1, "step03_paired", 4.5, 4.5)

p2 <- bt$days %>% filter(method == "Oracle (video, rater A)") %>%
  mutate(bite_mass = factor(bite_mass, levels = c("subject", "population"), labels = c("Participant-calibrated bite", "Population bite")),
         m = (est + true) / 2, d = est - true) %>%
  group_by(bite_mass) %>% mutate(mb = mean(d), lo = mb - 1.96 * sd(d), hi = mb + 1.96 * sd(d)) %>% ungroup() %>%
  ggplot(aes(m, d)) + geom_hline(yintercept = 0, colour = OKABE["grey"]) +
  geom_hline(aes(yintercept = mb), linetype = 1, colour = OKABE["blue"]) +
  geom_hline(aes(yintercept = lo), linetype = 2, colour = OKABE["blue"]) + geom_hline(aes(yintercept = hi), linetype = 2, colour = OKABE["blue"]) +
  geom_point(size = 1.4) + facet_wrap(~bite_mass) +
  labs(x = "Mean of estimated and true day kcal", y = "Estimated - true (kcal)")
save_fig(p2, "step03_blandaltman", 7, 3.5)

ve <- vdec %>% mutate(component = recode(component, subject = "Participant", food = "Food", Residual = "Residual (participant x food)"),
                      bite_mass = recode(bite_mass, subject = "Participant-calibrated bite", population = "Population bite")) %>%
  mutate(component = factor(component, levels = c("Food", "Residual (participant x food)", "Participant")),   # same order as with the former labels
         bite_mass = factor(bite_mass, levels = c("Population bite", "Participant-calibrated bite")))
p3 <- ggplot(ve, aes(bite_mass, var, fill = component)) + geom_col(width = 0.6) +
  scale_fill_manual(values = c(Participant = unname(OKABE["vermillion"]), Food = unname(OKABE["skyblue"]), `Residual (participant x food)` = unname(OKABE["grey"])), name = NULL) +
  labs(x = NULL, y = "Variance of log(estimated / true), food level") + theme(legend.position = "right")
save_fig(p3, "step03_vardecomp", 5.5, 3.5)
cat("03_oracle_budget.R done\n")
