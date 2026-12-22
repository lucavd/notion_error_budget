# 02_bite_mass.R: bite mass and energy (step 2).
# Spat-bite masses per subject x food, label vs calorimetric energy density,
# cutlery colours as in Figure 2 (review round 2)
# representativeness of the spat bites (video count x mean spat mass vs portion mass).
source("R/00_setup.R")
suppressPackageStartupMessages({library(patchwork); library(lme4)})

spat <- read_derived("spat"); lab <- read_derived("lab"); seg <- read_derived("segments")
cutlery <- lab %>% count(food, cutlery) %>% group_by(food) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>% select(food, cutlery)
stopifnot(nrow(lab %>% distinct(food, cutlery)) == 13)  # cutlery is a property of the food

# ---- spat summary per subject x food (pilots included)
spat_sf <- spat %>% group_by(subject, pilot, food) %>%
  summarise(n_spat = n(), sum_spat = sum(mass_g), mean_bite = mean(mass_g), sd_bite = sd(mass_g), .groups = "drop")
save_derived(spat_sf, "spat_sf")

# ---- food-level description of bite mass (main subjects and pilots)
food_mass <- spat %>% group_by(food) %>%
  summarise(n_bites = n(), n_subjects = n_distinct(subject), n_pilots = n_distinct(subject[pilot]),
            mean_g = mean(mass_g), sd_g = sd(mass_g), cv = sd_g / mean_g, .groups = "drop")
# within- and between-subject variance of log mass per food (random intercept)
vc <- map_dfr(sort(unique(spat$food)), function(f) {
  d <- spat %>% filter(food == f)
  m <- lmer(log(mass_g) ~ 1 + (1 | subject), data = d, REML = TRUE)
  v <- as.data.frame(VarCorr(m))
  tibble(food = f, sd_between_log = v$sdcor[v$grp == "subject"], sd_within_log = v$sdcor[v$grp == "Residual"],
         icc = v$vcov[v$grp == "subject"] / sum(v$vcov))
})
food_mass <- food_mass %>% left_join(vc, by = "food") %>% left_join(PORTIONS, by = "food") %>% left_join(cutlery, by = "food")
write_csv(food_mass, file.path(DERIVED, "step02_food_mass.csv"))

# pooled variance decomposition across foods: log mass ~ food + (1|subject) + (1|subject:food)
m_all <- lmer(log(mass_g) ~ food + (1 | subject) + (1 | subject:food), data = spat, REML = TRUE)
v_all <- as.data.frame(VarCorr(m_all)) %>% transmute(component = grp, sd_log = sdcor, var = vcov, share = vcov / sum(vcov))
write_csv(v_all, file.path(DERIVED, "step02_varcomp_logmass.csv"))

# ---- energy density: label vs calorimetry (laboratory archive, 2 bites per subject x food)
dens <- lab %>% filter(!is.na(kcal_g)) %>% group_by(food) %>%
  summarise(n_cal = n(), cal_median = median(kcal_g), cal_q1 = quantile(kcal_g, .25), cal_q3 = quantile(kcal_g, .75),
            cal_mean = mean(kcal_g), .groups = "drop") %>%
  left_join(PORTIONS %>% select(food, food_name, dens), by = "food") %>%
  mutate(ratio_cal_label = cal_median / dens, over_10pct = abs(ratio_cal_label - 1) > 0.10)
write_csv(dens, file.path(DERIVED, "step02_density.csv"))

# ---- representativeness: rater-A count x subject mean spat mass vs portion grams
rep <- seg %>% select(subject, meal, food, food_name, grams, kcal, dens, n_A) %>%
  left_join(spat_sf %>% select(subject, food, n_spat, mean_bite), by = c("subject", "food")) %>%
  left_join(cutlery, by = "food") %>%
  mutate(recon_g = n_A * mean_bite, ratio = recon_g / grams, bias = ratio - 1)
stopifnot(!anyNA(rep$mean_bite), nrow(rep) == 140)
save_derived(rep, "step02_representativeness")
rep_food <- rep %>% group_by(food, food_name, cutlery) %>%
  summarise(n = n(), median_bias = median(bias), mean_bias = mean(bias), q1 = quantile(bias, .25), q3 = quantile(bias, .75), .groups = "drop")
rep_cut <- rep %>% group_by(cutlery) %>% summarise(n = n(), median_bias = median(bias), mean_bias = mean(bias), .groups = "drop")
# cluster bootstrap CI of the overall median bias (subjects resampled)
bs <- cluster_boot(rep$subject, function(ids) {
  d <- map_dfr(ids, ~ rep[rep$subject == .x, ])
  c(median = median(d$bias), mean = mean(d$bias))
})
cor_nm <- rep %>% group_by(food) %>% summarise(r_count_mass = cor(log(n_A), log(mean_bite), method = "pearson"), .groups = "drop")
write_csv(cor_nm, file.path(DERIVED, "step02_cor_count_mass.csv"))
rep_overall <- tibble(n_segments = nrow(rep), median_bias = median(rep$bias), median_lo = pct_ci(bs[, "median"])[1],
                      median_hi = pct_ci(bs[, "median"])[2], mean_bias = mean(rep$bias), mean_lo = pct_ci(bs[, "mean"])[1],
                      mean_hi = pct_ci(bs[, "mean"])[2], n_food_median_outside_10 = sum(abs(rep_food$median_bias) > 0.10),
                      criterion_pass = abs(median(rep$bias)) <= 0.10)
write_csv(rep_food, file.path(DERIVED, "step02_repr_food.csv"))
write_csv(rep_cut, file.path(DERIVED, "step02_repr_cutlery.csv"))
write_csv(rep_overall, file.path(DERIVED, "step02_repr_overall.csv"))

# ---- figures
theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
flev <- PORTIONS %>% mutate(lab = paste(food, food_name)) %>% pull(lab)
sp <- spat %>% left_join(PORTIONS %>% select(food, food_name), by = "food") %>% mutate(lab = factor(paste(food, food_name), levels = flev),
                                                                                 group = ifelse(pilot, "Pilot (90-99)", "Main (1-20)"))
sm <- spat_sf %>% left_join(PORTIONS %>% select(food, food_name), by = "food") %>% mutate(lab = factor(paste(food, food_name), levels = flev),
                                                                                    group = ifelse(pilot, "Pilot (90-99)", "Main (1-20)"))
p1 <- ggplot(sp, aes(lab, mass_g)) +
  geom_jitter(width = 0.25, height = 0, size = 0.4, alpha = 0.35, colour = OKABE["grey"]) +
  geom_point(data = sm, aes(y = mean_bite, colour = group), position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.3) +
  scale_colour_manual(values = c("Main (1-20)" = unname(OKABE["blue"]), "Pilot (90-99)" = unname(OKABE["orange"])), name = "Participant mean") +
  scale_y_log10() + labs(x = NULL, y = "Spat-bite mass (g, log scale)") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
save_fig(p1, "step02_bitemass", 8, 4.5)

p2 <- ggplot(dens, aes(dens, cal_median)) + geom_abline(linetype = 2) +
  geom_abline(slope = 1.1, linetype = 3, colour = OKABE["grey"]) + geom_abline(slope = 0.9, linetype = 3, colour = OKABE["grey"]) +
  geom_errorbar(aes(ymin = cal_q1, ymax = cal_q3), width = 0, colour = OKABE["blue"]) + geom_point(colour = OKABE["blue"]) +
  geom_text(aes(label = food_name), size = 2.4, hjust = -0.1, vjust = -0.5) +
  labs(x = "Label energy density (kcal/g)", y = "Bomb calorimetry, median and IQR (kcal/g)") + coord_equal()
save_fig(p2, "step02_density", 5, 5)

rp <- rep %>% mutate(lab = factor(paste(food, food_name), levels = flev))
# portions are fixed, so "reconstructed vs portion" collapses to a vertical line per food:
# show count (x) against mean spat mass (y) with the curve count x mass = portion (identity of the reconstruction)
curves <- rp %>% distinct(lab, grams) %>%
  left_join(rp %>% group_by(lab) %>% summarise(xmin = min(n_A) * 0.8, xmax = max(n_A) * 1.2, .groups = "drop"), by = "lab") %>%
  mutate(x = map2(xmin, xmax, ~ seq(.x, .y, length.out = 100))) %>% unnest(x) %>% mutate(y = grams / x)
p3 <- ggplot(rp, aes(n_A, mean_bite)) +
  geom_line(data = curves, aes(x, y), linetype = 2, inherit.aes = FALSE) +
  geom_point(aes(colour = cutlery), size = 1.4, alpha = 0.85) +
  facet_wrap(~lab, scales = "free", ncol = 5) +
  scale_colour_manual(values = c(fork = unname(OKABE["green"]), hand = unname(OKABE["purple"]), spoon = unname(OKABE["black"])), name = "Cutlery") +
  labs(x = "Bites counted from video (rater A)", y = "Participant mean spat-bite mass (g)",
       caption = "Dashed curve: count x mass = portion mass (perfect reconstruction). Points above the curve over-reconstruct the portion.") +
  theme(legend.position = "top")
save_fig(p3, "step02_representativeness", 9, 6)

p3b <- ggplot(rp, aes(lab, bias)) + geom_hline(yintercept = 0, linetype = 2) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.1, ymax = 0.1, alpha = 0.12, fill = OKABE["green"]) +
  geom_boxplot(aes(fill = cutlery), outlier.shape = NA, alpha = 0.5, linewidth = 0.3) +
  geom_jitter(width = 0.15, height = 0, size = 0.8) +
  scale_fill_manual(values = c(fork = unname(OKABE["green"]), hand = unname(OKABE["purple"]), spoon = unname(OKABE["black"])), name = "Cutlery") +
  scale_y_continuous(labels = scales::percent) + labs(x = NULL, y = "Reconstructed / portion - 1") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
save_fig(p3b, "step02_representativeness_bias", 8, 4.5)
cat("02_bite_mass.R done\n")
