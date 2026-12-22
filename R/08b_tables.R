# 08b_tables.R: manuscript tables (Table 1 participants and data inventory; Table 2 main error table).
source("R/00_setup.R")
an <- read_derived("anthro"); seg <- read_derived("segments"); spat <- read_derived("spat"); A <- read_derived("events_A")
inv <- read_csv(file.path(DERIVED, "inventory.csv"), show_col_types = FALSE)
arm <- seg %>% distinct(subject, arm)
m20 <- an %>% filter(!pilot) %>% left_join(arm, by = "subject")
stopifnot(nrow(m20) == 20, all(!is.na(m20$arm)))
msd <- function(x, d = 1) sprintf(paste0("%.", d, "f (%.", d, "f)"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
rng <- function(x, d = 0) sprintf(paste0("%.", d, "f-%.", d, "f"), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
t1_col <- function(d) c(n = nrow(d), female = sum(d$sex == "F"), male = sum(d$sex == "M"), left_handed = sum(d$left_handed, na.rm = TRUE),
                        age = msd(d$age), age_range = rng(d$age), bmi = msd(d$bmi), weight = msd(d$weight), height = msd(d$height, 2))
t1 <- bind_rows(`Menu A` = t1_col(m20 %>% filter(arm == "a")), `Menu B` = t1_col(m20 %>% filter(arm == "b")),
                `All main subjects` = t1_col(m20), .id = "group")
pil <- an %>% filter(pilot)
t1 <- bind_rows(t1, tibble(group = "Pilot subjects (bite mass only)", n = as.character(nrow(pil)), age = msd(pil$age), age_range = rng(pil$age),
                           bmi = msd(pil$bmi), weight = msd(pil$weight), height = msd(pil$height, 2)))
write_csv(t1, file.path(DERIVED, "table1_participants.csv"))

# data inventory per menu: foods, portion energy, bites, segment duration
foods_menu <- seg %>% group_by(arm, food, food_name, kcal, grams) %>%
  summarise(n_subjects = n(), bites_median = median(n_A), bites_range = paste(min(n_A), max(n_A), sep = "-"),
            dur_median_s = median(dur_s), .groups = "drop") %>%
  left_join(spat %>% group_by(food) %>% summarise(spat_bites_all = n(), .groups = "drop"), by = "food")
day_kcal <- seg %>% group_by(arm, subject) %>% summarise(k = sum(kcal), .groups = "drop") %>% distinct(arm, k)
write_csv(foods_menu, file.path(DERIVED, "table1b_foods.csv")); write_csv(day_kcal, file.path(DERIVED, "table1c_daykcal.csv"))

# Table 2: main error table (population rows first, subject-calibrated rows, design control)
mt <- read_csv(file.path(DERIVED, "step05_main_table.csv"), show_col_types = FALSE)
lab <- c("Oracle (video count)" = "Video count (oracle)", "C1 duration x global rate" = "Duration x global bite rate",
         "C2 duration x food rate" = "Duration x food bite rate", "W1 roll velocity (Dong)" = "Wrist: roll velocity (Dong)",
         "W2 pitch peaks" = "Wrist: pitch peaks", "W3 LightGBM -> events" = "Wrist: LightGBM events",
         "C3 food mean count (design control)" = "Mean count per food (design control)")
pc <- function(x) sub("^[-+]0\\.0$", "0.0", sprintf("%+.1f", 100 * x)); qc <- function(x) sprintf("%.1f", 100 * x)
t2 <- mt %>% filter(!(method == "C3 food mean count (design control)" & bite_mass == "subject")) %>%
  mutate(order = match(method, names(lab)) + ifelse(bite_mass == "subject", 0, 10) + ifelse(grepl("C3", method), 100, 0)) %>%
  arrange(order) %>%
  transmute(`Bite count` = lab[method], `Bite mass` = ifelse(bite_mass == "subject", "Own (calibrated)", "Population (LOSO)"),
            `Bias, % (95% CI)` = sprintf("%s (%s to %s)", pc(day_bias), pc(bias_lo), pc(bias_hi)),
            `SD, % (95% CI)` = sprintf("%s (%s to %s)", qc(day_sd), qc(sd_lo), qc(sd_hi)),
            `95% LoA, %` = sprintf("%s to %s", pc(loa_lo), pc(loa_hi)),
            `|e| > 25%, n/20` = as.character(n_over25),
            `Count MAE, bites/segment` = ifelse(method == "Oracle (video count)", "0 (reference)", sprintf("%.2f", seg_count_mae)),
            `F1 (1 s)` = ifelse(is.na(F1), "-", sprintf("%.2f", F1)))
write_csv(t2, file.path(DERIVED, "table2_main.csv"))
cat("08b done\n")
