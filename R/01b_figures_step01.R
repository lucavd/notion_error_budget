# 01b_figures_step01.R: checkpoint figures of step 1 (alignment, counts, durations).
source("R/00_setup.R")
source("R/utils_signal.R")
suppressPackageStartupMessages(library(patchwork))

stream <- read_derived("stream_dom"); segments <- read_derived("segments")
A <- read_derived("events_A"); Brev <- read_derived("events_B_rev"); drinks <- read_derived("drinks_A")

theme_set(theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGURES, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGURES, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

# ---- 1. example traces: 3 random subjects (seed fixed), one random segment each
set.seed(SEED)
subs <- sort(sample(unique(segments$subject), 3))
pick <- map_dfr(subs, function(s) { x <- segments %>% filter(subject == s); x[sample(nrow(x), 1), ] })
write_csv(pick %>% select(subject, meal, food, food_name, n_A, n_B_rev, n_drinks, dur_s), file.path(DERIVED, "step01_example_segments.csv"))

trace_panel <- function(k) {
  sg <- pick[k, ]
  st <- stream %>% filter(subject == sg$subject, meal == sg$meal, food == sg$food)
  sgn <- if (sg$wrist == "left") -1 else 1
  st <- st %>% mutate(roll_u = unwrap_deg(roll) * sgn)
  long <- st %>% select(video_time, pitch, roll_u) %>%
    pivot_longer(-video_time, names_to = "signal", values_to = "deg") %>%
    mutate(signal = recode(signal, pitch = "Pitch", roll_u = "Roll (unwrapped)"))
  a <- A %>% filter(subject == sg$subject, meal == sg$meal, food == sg$food)
  b <- Brev %>% filter(subject == sg$subject, meal == sg$meal, food == sg$food, in_segment)
  d <- drinks %>% filter(subject == sg$subject, meal == sg$meal, food == sg$food)
  rng <- long %>% group_by(signal) %>% summarise(lo = min(deg), hi = max(deg), .groups = "drop")
  bands <- bind_rows(
    a %>% transmute(xmin = start_s, xmax = stop_s, who = "Rater A"),
    b %>% transmute(xmin = start_s, xmax = stop_s, who = "Rater B (revised)")) %>%
    tidyr::crossing(rng) %>%
    mutate(ymin = ifelse(who == "Rater A", lo + (hi - lo) / 2, lo), ymax = ifelse(who == "Rater A", hi, lo + (hi - lo) / 2))
  dd <- d %>% tidyr::crossing(rng)
  ggplot(long, aes(video_time, deg)) +
    geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = who),
              inherit.aes = FALSE, alpha = 0.35) +
    geom_rect(data = dd, aes(xmin = start_s, xmax = stop_s, ymin = lo, ymax = hi), fill = OKABE["grey"],
              alpha = 0.5, inherit.aes = FALSE) +
    geom_line(linewidth = 0.3) +
    facet_grid(signal ~ ., scales = "free_y") +
    scale_fill_manual(values = c("Rater A" = unname(OKABE["orange"]), "Rater B (revised)" = unname(OKABE["blue"])), name = NULL) +
    labs(x = "Video time (s)", y = "Degrees",
         title = sprintf("Participant %s, meal %s, %s: A = %d bites, B revised = %d, drinks = %d (grey)",
                         sg$subject, sg$meal, sg$food_name, sg$n_A, sg$n_B_rev, sg$n_drinks)) +
    theme(legend.position = "bottom", plot.title = element_text(size = 8))
}
p1 <- trace_panel(1) / trace_panel(2) / trace_panel(3) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p1, "step01_traces", 7.5, 9)

# ---- 1b. lift alignment: pitch averaged around rater-A bite start and stop (all bites)
sd_all <- stream %>% group_by(subject, meal, food) %>% mutate(i = row_number()) %>% ungroup()
evt <- A %>% select(subject, meal, food, start_s, stop_s)
lag_grid <- seq(-4, 4, by = 0.2)
align_stat <- function(anchor) {
  x <- evt %>% mutate(anchor_t = .data[[anchor]]) %>%
    inner_join(stream %>% select(subject, meal, food, video_time, pitch), by = c("subject", "meal", "food"),
               relationship = "many-to-many") %>%
    mutate(lag = round(video_time - anchor_t, 1)) %>% filter(abs(lag) <= 4) %>%
    group_by(subject, meal, food, start_s) %>% mutate(pitch_c = pitch - mean(pitch)) %>% ungroup()
  x %>% group_by(lag) %>% summarise(m = mean(pitch_c), se = sd(pitch_c) / sqrt(n()), .groups = "drop") %>% mutate(anchor = anchor)
}
al <- bind_rows(align_stat("start_s"), align_stat("stop_s")) %>%
  mutate(anchor = recode(anchor, start_s = "Aligned on bite start (rater A)", stop_s = "Aligned on bite stop (rater A)"))
write_csv(al, file.path(DERIVED, "step01_alignment_pitch.csv"))
p1b <- ggplot(al, aes(lag, m)) + geom_ribbon(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), fill = OKABE["skyblue"], alpha = 0.4) +
  geom_line() + geom_vline(xintercept = 0, linetype = 2) + facet_wrap(~anchor) +
  labs(x = "Time from annotation (s)", y = "Pitch, centred within bite window (deg)")
save_fig(p1b, "step01_alignment", 7, 3)

# ---- 2. heatmaps of counts
foods_lab <- PORTIONS %>% mutate(lab = paste(food, food_name))
hm <- segments %>% mutate(food_lab = factor(paste(food, food_name), levels = foods_lab$lab), diff = n_B_rev - n_A)
p2a <- ggplot(hm, aes(food_lab, subject, fill = n_A)) + geom_tile(colour = "white") + geom_text(aes(label = n_A), size = 2.3) +
  scale_fill_viridis_c(option = "cividis", name = "Bites (A)") + labs(x = NULL, y = "Participant") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p2b <- ggplot(hm, aes(food_lab, subject, fill = diff)) + geom_tile(colour = "white") + geom_text(aes(label = diff), size = 2.3) +
  scale_fill_gradient2(low = OKABE["blue"], mid = "white", high = OKABE["vermillion"], midpoint = 0, name = "B rev - A") +
  labs(x = NULL, y = "Participant") + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p2a | p2b, "step01_heatmaps", 10, 5.5)

# ---- 3. bite duration and inter-bite interval per food (rater A)
dur <- A %>% arrange(subject, meal, food, start_s) %>% group_by(subject, meal, food) %>%
  mutate(duration = stop_s - start_s, ibi = start_s - lag(stop_s)) %>% ungroup() %>%
  left_join(foods_lab %>% select(food, lab), by = "food") %>% mutate(lab = factor(lab, levels = foods_lab$lab))
write_csv(dur %>% group_by(food, lab) %>% summarise(n = n(), dur_median = median(duration), dur_p5 = quantile(duration, .05),
                                                    dur_p95 = quantile(duration, .95), ibi_median = median(ibi, na.rm = TRUE),
                                                    n_ibi_negative = sum(ibi < 0, na.rm = TRUE), .groups = "drop"),
          file.path(DERIVED, "step01_durations.csv"))
p3a <- ggplot(dur, aes(duration)) + geom_histogram(binwidth = 0.5, fill = OKABE["blue"], colour = "white", linewidth = 0.1) +
  facet_wrap(~lab, scales = "free_y", ncol = 5) + labs(x = "Bite duration, stop - start (s)", y = "Bites") + coord_cartesian(xlim = c(0, 20))
p3b <- ggplot(filter(dur, !is.na(ibi)), aes(ibi)) + geom_histogram(binwidth = 2, fill = OKABE["green"], colour = "white", linewidth = 0.1) +
  facet_wrap(~lab, scales = "free_y", ncol = 5) + labs(x = "Inter-bite interval, next start - previous stop (s)", y = "Intervals") +
  coord_cartesian(xlim = c(-5, 80))
save_fig(p3a / p3b, "step01_durations", 9, 8)

# ---- 4. roll unwrap check: raw vs unwrapped roll velocity range per segment
rv <- stream %>% group_by(subject, meal, food, wrist) %>%
  summarise(raw = max(abs(np_gradient(roll) * FS)), unwrapped = max(abs(np_gradient(unwrap_deg(roll)) * FS)), .groups = "drop")
write_csv(rv, file.path(DERIVED, "step01_rollvel_check.csv"))
p4 <- rv %>% pivot_longer(c(raw, unwrapped)) %>%
  ggplot(aes(subject, value, colour = name)) + geom_point(position = position_dodge(width = 0.5), size = 1) +
  scale_y_log10() + scale_colour_manual(values = c(raw = unname(OKABE["vermillion"]), unwrapped = unname(OKABE["blue"])), name = "Roll") +
  labs(x = "Participant", y = "Max |roll velocity| in segment (deg/s, log)")
save_fig(p4, "step01_unwrap", 7, 3)
cat("figures step 1 done\n")
