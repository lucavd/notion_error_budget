# 08_paper_figures.R: Figure 1 (design and error chain) and Figure 2 (bite mass) for the manuscript.
source("R/00_setup.R")
suppressPackageStartupMessages(library(patchwork))
theme_paper <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 6.5),
                                             plot.title = element_text(size = 8, face = "bold", hjust = 0),
                                             legend.text = element_text(size = 7), strip.background = element_blank(),
                                             strip.text = element_text(size = 7, hjust = 0))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

# ---------------------------------------------------------------- Figure 1: error chain
bx <- tribble(
  ~id, ~x, ~y, ~w, ~h, ~lab, ~kind,
  "video", 1, 3, 1.7, 0.75, "Video of the meal\n(2 raters)", "ref",
  "wrist", 1, 1.6, 1.7, 0.75, "Dominant-wrist smartwatch\n(pitch, roll, acc; 5 Hz)", "sensor",
  "spat",  1, 0.2, 1.7, 0.75, "Fake eating: up to 10 bites\nper food spat and weighed", "ref",
  "seg",   3.3, 2.3, 1.8, 0.7, "Food segments\n(boundaries from video)", "oracle",
  "count", 5.6, 3, 1.9, 0.75, "Bite count n\nvideo / duration rules / wrist", "term",
  "mass",  5.6, 1.6, 1.9, 0.75, "Bite mass m (g)\nown / population (LOSO)", "term",
  "dens",  5.6, 0.2, 1.9, 0.75, "Energy density d\n(label kcal/g)", "term",
  "kcal",  8.1, 1.6, 1.6, 0.9, "Estimated energy\nn x m x d per food,\nsummed over the four meals", "out",
  "true",  8.1, 0.1, 1.6, 0.7, "True energy\n(standard portions)", "out")
ar <- tribble(~x, ~y, ~xend, ~yend,
  1.85, 3, 4.65, 3,          # video -> count
  1.85, 1.6, 2.4, 2.1,       # wrist -> seg
  1.85, 2.9, 2.4, 2.45,      # video -> seg
  4.2, 2.45, 4.65, 2.9,      # seg -> count
  1.85, 0.2, 4.65, 1.5,      # spat -> mass
  6.55, 3, 7.3, 1.85,        # count -> kcal
  6.55, 1.6, 7.3, 1.6,       # mass -> kcal
  6.55, 0.2, 7.3, 1.35,      # dens -> kcal
  8.1, 0.45, 8.1, 1.15)      # true vs kcal
fillk <- c(ref = "#E8F1F8", sensor = "#FBEBDD", oracle = "#F3F3F3", term = "white", out = "#EAF5EF")
p1 <- ggplot() +
  geom_segment(data = ar, aes(x = x, y = y, xend = xend, yend = yend), arrow = arrow(length = unit(1.6, "mm"), type = "closed"),
               linewidth = 0.35, colour = "grey30") +
  geom_tile(data = bx, aes(x = x, y = y, width = w, height = h, fill = kind), colour = "grey30", linewidth = 0.3,
            linetype = ifelse(bx$kind == "oracle", 2, 1)) +
  geom_text(data = bx, aes(x = x, y = y, label = lab), size = 2.3, lineheight = 0.9) +
  annotate("text", x = 3.3, y = 1.72, label = "optimistic: given to all methods", size = 2.1, fontface = "italic", colour = "grey30") +
  annotate("text", x = 8.1, y = 0.8, label = "relative error\n(day level)", size = 2.1, colour = "grey30", hjust = -0.25) +
  annotate("text", x = 5.6, y = 3.62, label = "error terms", size = 2.3, fontface = "bold") +
  scale_fill_manual(values = fillk, guide = "none") +
  coord_cartesian(xlim = c(0.1, 9.1), ylim = c(-0.4, 3.7), expand = FALSE) + theme_void()
save_fig(p1, "fig1_design", 7, 3)

# ---------------------------------------------------------------- Figure 2: bite mass
spat <- read_derived("spat"); sf <- read_derived("spat_sf"); rep <- read_derived("step02_representativeness")
flev <- PORTIONS %>% mutate(lab = food_name) %>% pull(lab)
sp <- spat %>% left_join(PORTIONS %>% select(food, food_name), by = "food") %>% mutate(lab = factor(food_name, levels = flev))
sm <- sf %>% left_join(PORTIONS %>% select(food, food_name), by = "food") %>% mutate(lab = factor(food_name, levels = flev),
                                                                                grp = ifelse(pilot, "Pilot participant mean", "Main participant mean"))
rat <- sm %>% group_by(food) %>% summarise(ratio = max(mean_bite) / min(mean_bite), .groups = "drop")
write_csv(rat, file.path(DERIVED, "fig2_subject_mean_ratio.csv"))
p2a <- ggplot(sp, aes(lab, mass_g)) +
  geom_point(position = position_jitter(width = 0.22, height = 0, seed = SEED), size = 0.35, alpha = 0.3, colour = "grey55") +
  geom_point(data = sm, aes(y = mean_bite, colour = grp), position = position_jitter(width = 0.1, height = 0, seed = 3), size = 1.1) +
  scale_colour_manual(values = c("Main participant mean" = unname(OKABE["blue"]), "Pilot participant mean" = unname(OKABE["orange"])), name = NULL) +
  scale_y_log10(breaks = c(1, 3, 10, 30)) + labs(x = NULL, y = "Spat-bite mass (g, log scale)",
                                                 title = sprintf("a  Mean bite mass differs between participants within every food (max/min of participant means %.1f-%.1f)", min(rat$ratio), max(rat$ratio))) +
  theme_paper + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = c(0.99, 0.02),
                      legend.justification = c(1, 0), legend.background = element_blank())
# cutlery palette distinct from panel A (blue = main, orange = pilot subject means)
COL_CUT <- c(fork = unname(OKABE["green"]), hand = unname(OKABE["purple"]), spoon = unname(OKABE["black"]))
# pooled compensation plot: centred log count vs centred log own bite mass
cp <- rep %>% group_by(food) %>% mutate(lc = log(n_A) - mean(log(n_A)), lm = log(mean_bite) - mean(log(mean_bite))) %>% ungroup()
r_all <- cor(cp$lc, cp$lm); b_all <- coef(lm(lm ~ lc, data = cp))[2]
write_csv(tibble(r_pooled = r_all, slope_pooled = b_all, n = nrow(cp)), file.path(DERIVED, "fig2_compensation.csv"))
p2b <- ggplot(cp, aes(lc, lm)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_abline(slope = -1, linetype = 2) + geom_point(aes(colour = cutlery), size = 1, alpha = 0.8) +
  scale_colour_manual(values = COL_CUT, name = "Cutlery") +
  annotate("text", x = 0.62, y = 0.7, label = "slope -1 = portion\nreproduced exactly", size = 2.2, hjust = 1) +
  labs(x = "log bite count (centred within food)", y = "log own bite mass (centred within food)",
       title = sprintf("b  Bite count and bite mass, centred within food (r = %.2f, n = %d)", r_all, nrow(cp))) +
  coord_equal() + theme_paper + theme(legend.position = "bottom")
rp <- rep %>% mutate(lab = factor(food_name, levels = rev(flev)))
p2c <- ggplot(rp, aes(bias, lab)) +
  annotate("rect", xmin = -0.1, xmax = 0.1, ymin = -Inf, ymax = Inf, fill = "grey92") + geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_point(aes(colour = cutlery), size = 0.9, alpha = 0.7, position = position_jitter(height = 0.15, width = 0, seed = 2)) +
  stat_summary(fun = median, geom = "point", shape = 124, size = 4.5, colour = unname(OKABE["grey"])) +
  scale_colour_manual(values = COL_CUT, name = "Cutlery") +
  scale_x_continuous(labels = scales::percent) + labs(x = "Video count x own spat-bite mass / portion mass - 1", y = NULL,
                                                      title = sprintf("c  Portion reconstruction: median %+.1f%%, varies by food", 100 * median(rep$bias))) + theme_paper +
  theme(legend.position = "bottom")
save_fig(p2a / (p2b | p2c) + plot_layout(heights = c(1, 1.25)), "fig2_bitemass", 7.2, 7)
cat("08 done\n")
