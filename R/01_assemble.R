# 01_assemble.R: inventory, pseudonymisation, alignment (step 1).
# Reads: denotion.rda (from data/raw zip), rater A / B files, orari_drink,
#        ARCHIVIO_01 (selected columns only), archivio_lab, REG_01 (selected columns only).
# Writes (data/derived): stream_dom.rds, events_A/B_old/B_rev.rds, drinks_file.rds,
#        segments.rds, spat.rds, lab.rds, anthro.rds, inventory.csv, label_agreement.csv,
#        input_manifest.csv.
# Names, surnames and dates are never read (col_types = "skip").

source("R/00_setup.R")

# ---------------------------------------------------------------- denotion
log_input(F_DENOTION_ZIP)
td <- file.path(tempdir(), "denotion"); dir.create(td, showWarnings = FALSE)
unzip(F_DENOTION_ZIP, files = "denotion-master/data/denotion.rda", exdir = td)
e <- new.env(); load(file.path(td, "denotion-master/data/denotion.rda"), envir = e)
den <- e$denotion
stopifnot(nrow(den) == 400)
flat <- den %>%
  filter(delta_s == 1) %>%
  mutate(nd = map(nested_data, bind_rows)) %>%
  select(arm, subject, meal, nd) %>%
  unnest(nd)
n_flat <- nrow(flat)
flat <- flat[!duplicated(flat[, c("subject", "meal", "food", "wrist", "video_time")]), ]
n_dup <- n_flat - nrow(flat)
stream <- flat %>%
  filter(wrist == dominant) %>%
  arrange(subject, meal, food, video_time) %>%
  select(arm, subject, meal, food, wrist, video_time, acc_x, acc_y, acc_z, pitch, roll,
         power, total_energy, eating_union, eating_intersect)
rm(e, den, flat)
save_derived(stream, "stream_dom")

segments <- stream %>%
  group_by(subject, meal, food) %>%
  summarise(arm = first(arm), wrist = first(wrist), t0 = min(video_time), t1 = max(video_time),
            n_samples = n(), max_dt = max(diff(video_time)), .groups = "drop") %>%
  mutate(dur_s = t1 - t0)

# ---------------------------------------------------------------- raters
read_rater <- function(f) {
  p <- log_input(file.path(DIR_BITES, f))
  hdr <- header_all(p)
  ct <- case_when(hdr %in% c("data", "note") ~ "skip",
                  hdr %in% c("start_s", "stop_s", "delta_t", "ml_tot") ~ "numeric",
                  TRUE ~ "text")
  x <- suppressWarnings(read_excel(p, col_types = ct, range = cellranger::cell_cols(seq_along(hdr))))
  n_raw <- nrow(x)
  x <- x %>%
    transmute(id = suppressWarnings(as.integer(id)), meal_i = suppressWarnings(as.integer(pasto)),
              food_i = suppressWarnings(as.integer(alimento)),
              start_s, stop_s, ml_tot = replace_na(ml_tot, 0), mano_dom, src = f) %>%
    filter(!is.na(id), !is.na(start_s), !is.na(stop_s)) %>%
    mutate(subject = sprintf("%02d", id), meal = sprintf("%02d", meal_i), food = sprintf("%02d", food_i)) %>%
    select(subject, meal, food, start_s, stop_s, ml_tot, mano_dom, src)
  attr(x, "n_raw") <- n_raw
  x
}
rd_set <- function(files, subj_filter = NULL) {
  l <- map(files, read_rater)
  tibble(file = files, n_rows_raw = map_int(l, ~ attr(.x, "n_raw")), n_rows_kept = map_int(l, nrow)) -> info
  x <- bind_rows(l)
  list(x = x, info = info)
}
A <- rd_set(FILES_A); Bold <- rd_set(FILES_B_OLD); Brev <- rd_set(FILES_B_REV)
rater_files <- bind_rows(A = A$info, B_original = Bold$info, B_revised = Brev$info, .id = "set")
A <- A$x; Bold <- Bold$x; Brev <- Brev$x

# attach each event to its segment and flag membership (1 s tolerance)
attach_seg <- function(ev) {
  ev %>% left_join(segments %>% select(subject, meal, food, t0, t1), by = c("subject", "meal", "food")) %>%
    mutate(in_segment = !is.na(t0) & start_s >= t0 - 1 & stop_s <= t1 + 1)
}
A_food <- attach_seg(A %>% filter(food != "14"))
Bold_food <- attach_seg(Bold %>% filter(food != "14"))
Brev_food <- attach_seg(Brev %>% filter(food != "14"))

# drinks (rater A, food 14): inside a segment of the same subject and meal, by time
drinks_in_seg <- function(dr) {
  dr %>% select(-any_of(c("food"))) %>%
    inner_join(segments %>% select(subject, meal, seg_food = food, t0, t1),
               by = c("subject", "meal"), relationship = "many-to-many") %>%
    filter(start_s >= t0 - 1, stop_s <= t1 + 1) %>%
    select(subject, meal, food = seg_food, start_s, stop_s, ml_tot, src)
}
A_drinks <- drinks_in_seg(A %>% filter(food == "14"))
# one drink row is duplicated verbatim in the rater-A file (subject 10, meal 02): kept as in the
# file for the inventory count, flagged; it does not affect the drink-FP flag (any overlap)
A_drinks <- A_drinks %>% mutate(dup_row = duplicated(A_drinks[, c("subject", "meal", "start_s", "stop_s")]))
n_drink_dup <- sum(A_drinks$dup_row)

save_derived(A_food, "events_A"); save_derived(Bold_food, "events_B_old"); save_derived(Brev_food, "events_B_rev")
save_derived(A_drinks, "drinks_A")

# drinks and cleanings from orari_drink.xlsx (cross-check, descriptive)
log_input(F_DRINK)
hdr <- header_all(F_DRINK)
ct <- case_when(hdr %in% c("Data", "note") ~ "skip",
                hdr %in% c("START(s)", "STOP(s)", "ml ingeriti", "first_clap") ~ "numeric", TRUE ~ "text")
drf <- suppressWarnings(read_excel(F_DRINK, col_types = ct, range = cellranger::cell_cols(seq_along(hdr)))) %>%
  transmute(subject = sprintf("%02d", as.integer(ID)), meal = sprintf("%02d", as.integer(PASTO)),
            food_file = sprintf("%02d", as.integer(ALIMENTO)), start_s = `START(s)`, stop_s = `STOP(s)`,
            type = `drink/clean`, ml = `ml ingeriti`) %>%
  filter(!is.na(start_s), !is.na(stop_s))
drf_seg <- drf %>% inner_join(segments %>% select(subject, meal, food, t0, t1), by = c("subject", "meal"),
                              relationship = "many-to-many") %>%
  filter(start_s >= t0 - 1, stop_s <= t1 + 1)
save_derived(drf_seg, "drinks_file")

# ---------------------------------------------------------------- spat bites (ARCHIVIO, names never read)
log_input(F_ARCH)
hdr <- header_all(F_ARCH, sheet = "Soggetto 01")
keep <- c("ID soggetto", "Pasto", "ID alimento", "Boccone", "Massa al netto (g)", "Potere calorico (cal/g)")
ct <- ifelse(hdr %in% keep, "text", "skip")
stopifnot(all(ct[hdr %in% c("Cognome", "Nome", "Data (A_MM_GG)", "Codice Identificativo")] == "skip"))
arch <- read_excel(F_ARCH, sheet = "Soggetto 01", col_types = ct, range = cellranger::cell_cols(seq_along(hdr)))
stopifnot(identical(names(arch), keep))
spat_all <- arch %>%
  transmute(subject_i = suppressWarnings(as.integer(`ID soggetto`)),
            meal = suppressWarnings(sprintf("%02d", as.integer(Pasto))),
            food_i = suppressWarnings(as.integer(`ID alimento`)),
            bite = Boccone,
            mass_g = suppressWarnings(as.numeric(`Massa al netto (g)`)),
            cal_per_g = suppressWarnings(as.numeric(`Potere calorico (cal/g)`)),
            mass_raw_is_hash = str_detect(coalesce(`Massa al netto (g)`, ""), "#"))
n_arch_rows <- nrow(spat_all)
spat <- spat_all %>% filter(!is.na(mass_g), !is.na(subject_i), !is.na(food_i)) %>%
  mutate(subject = sprintf("%02d", subject_i), food = sprintf("%02d", food_i), pilot = subject_i >= 90) %>%
  select(subject, pilot, meal, food, bite, mass_g, cal_per_g)
calor <- spat_all %>% filter(!is.na(cal_per_g), !is.na(subject_i)) %>%
  transmute(subject = sprintf("%02d", subject_i), food = sprintf("%02d", food_i), mass_g, cal_per_g)
save_derived(spat, "spat"); save_derived(calor, "calorimetry_archivio")
rm(arch)

# ---------------------------------------------------------------- laboratory archive (no names in file)
log_input(F_LAB)
# archivio_lab.xlsx has no name, surname or date columns (header checked on 2026-09-26: SEQ, ALIMENTO, ..., Waist_cm),
# so it is read in full and reduced with transmute(); the col_types = "skip" rule applies to the registers that contain them.
lab <- read_excel(F_LAB, sheet = "ARCHIVIO") %>%
  transmute(subject = sprintf("%02d", as.integer(SOGGETTO)), food = sprintf("%02d", as.integer(ALICOD)),
            meal = sprintf("%02d", as.integer(PASTO)), menu = MENU, sex = SEX,
            mass_g = as.numeric(MASSA_G), kcal_100g = as.numeric(KCAL_100G), kcal_bite = as.numeric(KCAL_BOCCONE),
            kcal_g = as.numeric(KCAL_G), cutlery = recode(CUTLERY, spoo = "spoon"))
save_derived(lab, "lab")

# ---------------------------------------------------------------- anthropometry (names, dates, notes never read)
log_input(F_REG)
hdr <- header_all(F_REG)
keepr <- c("ID", "Sesso", "Mancino", hdr[str_detect(hdr, "^Et")], "Peso", "Altezza", "BMI", "Circ_vita", "Circ_fianchi")
reg <- read_excel(F_REG, col_types = ifelse(hdr %in% keepr, "text", "skip"), range = cellranger::cell_cols(seq_along(hdr)))
names(reg) <- c("id", "sex", "left_handed", "age", "weight", "height", "bmi", "waist", "hip")
log_input(F_REGP)
hdrp <- header_all(F_REGP)
keepp <- c("ID", "eta", "peso", "altezza", "bmi", "circ_vita", "circ_fianchi")
regp <- read_excel(F_REGP, col_types = ifelse(hdrp %in% keepp, "text", "skip"), range = cellranger::cell_cols(seq_along(hdrp)))
names(regp) <- c("id", "age", "weight", "height", "bmi", "waist", "hip")
anthro <- bind_rows(reg %>% mutate(pilot = FALSE), regp %>% mutate(pilot = TRUE)) %>%
  mutate(subject = sprintf("%02d", as.integer(id)), across(c(age, weight, height, bmi, waist, hip), ~ suppressWarnings(as.numeric(.x)))) %>%
  mutate(left_handed = case_when(toupper(left_handed) == "SI" ~ TRUE, toupper(left_handed) == "NO" ~ FALSE)) %>%
  filter(!is.na(as.integer(id))) %>% select(subject, pilot, sex, left_handed, age, weight, height, bmi, waist, hip)
save_derived(anthro, "anthro")
rm(reg, regp)

# ---------------------------------------------------------------- per-segment counts
cnt <- function(ev, nm) ev %>% filter(in_segment) %>% count(subject, meal, food, name = nm)
segments <- segments %>%
  left_join(cnt(A_food, "n_A"), by = c("subject", "meal", "food")) %>%
  left_join(cnt(Bold_food, "n_B_old"), by = c("subject", "meal", "food")) %>%
  left_join(cnt(Brev_food, "n_B_rev"), by = c("subject", "meal", "food")) %>%
  left_join(A_drinks %>% count(subject, meal, food, name = "n_drinks"), by = c("subject", "meal", "food")) %>%
  mutate(across(c(n_A, n_B_old, n_B_rev, n_drinks), ~ replace_na(.x, 0L))) %>%
  left_join(PORTIONS %>% select(food, food_name, kcal, grams, dens), by = "food")
save_derived(segments, "segments")

# ---------------------------------------------------------------- label agreement with denotion
label_vec <- function(st, ev) {
  lab <- logical(nrow(st))
  evs <- split(ev[, c("start_s", "stop_s")], paste(ev$subject, ev$meal, ev$food))
  key <- paste(st$subject, st$meal, st$food)
  for (k in intersect(unique(key), names(evs))) {
    ii <- which(key == k); t <- st$video_time[ii]; m <- logical(length(ii))
    iv <- evs[[k]]
    for (r in seq_len(nrow(iv))) m <- m | (t >= iv$start_s[r] - 1e-6 & t <= iv$stop_s[r] + 1e-6)
    lab[ii] <- m
  }
  lab
}
la <- label_vec(stream, A_food); lbo <- label_vec(stream, Bold_food); lbr <- label_vec(stream, Brev_food)
agree <- tibble(
  comparison = c("A union B_original vs eating_union", "A intersect B_original vs eating_intersect",
                 "A only vs eating_union", "A union B_revised vs eating_union"),
  agreement = c(mean((la | lbo) == stream$eating_union),
                mean((la & lbo) == coalesce(stream$eating_intersect, FALSE)),
                mean(la == stream$eating_union),
                mean((la | lbr) == stream$eating_union)),
  n_samples = nrow(stream))
write_csv(agree, file.path(DERIVED, "label_agreement.csv"))

# ---------------------------------------------------------------- inventory
spat20 <- spat %>% filter(!pilot)
inv <- tribble(
  ~item, ~expected, ~observed,
  "Subjects with signal (denotion)", 20, n_distinct(stream$subject),
  "Segments subject x meal x food", 140, nrow(segments),
  "Distinct subject x food (one meal each)", 140, nrow(distinct(segments, subject, food)),
  "Rater A food bites", 2013, nrow(A_food),
  "Rater A food bites inside segment (+-1 s)", 2013, sum(A_food$in_segment),
  "Drinks (rater A, food 14) inside segments", 184, nrow(A_drinks),
  "Weighed spat bites, all subjects", 1850, nrow(spat),
  "Weighed spat bites, IDs 1-20", 1246, nrow(spat20),
  "Subjects with spat bites (incl. pilots)", 30, n_distinct(spat$subject),
  "Label agreement A u B_original vs eating_union >= 0.9999", 1, as.numeric(agree$agreement[1] >= 0.9999)
) %>% mutate(match = expected == observed)
extra <- tribble(
  ~item, ~observed,
  "Duplicated rows removed from denotion (delta_s = 1)", n_dup,
  "Dominant-wrist samples", nrow(stream),
  "Rater B original food bites", nrow(Bold_food),
  "Rater B original food bites inside segment", sum(Bold_food$in_segment),
  "Rater B revised food bites", nrow(Brev_food),
  "Rater B revised food bites inside segment", sum(Brev_food$in_segment),
  "Segments with n_B_rev != n_A", sum(segments$n_B_rev != segments$n_A),
  "Segments with n_B_old != n_A", sum(segments$n_B_old != segments$n_A),
  "Drink rows duplicated verbatim in rater-A file (inside segments)", n_drink_dup,
  "Drinks orari_drink type D inside segments", sum(drf_seg$type == "D", na.rm = TRUE),
  "Cleanings orari_drink type C inside segments", sum(drf_seg$type == "C", na.rm = TRUE),
  "Rows in ARCHIVIO sheet", n_arch_rows,
  "ARCHIVIO mass cells with '#'", sum(spat_all$mass_raw_is_hash),
  "Calorimetry values (ARCHIVIO)", nrow(calor),
  "Laboratory archive rows", nrow(lab),
  "Max within-segment sampling step (s)", max(segments$max_dt)
)
write_csv(inv, file.path(DERIVED, "inventory.csv"))
write_csv(extra, file.path(DERIVED, "inventory_extra.csv"))
write_csv(rater_files, file.path(DERIVED, "rater_files.csv"))

# ---------------------------------------------------------------- pseudonymisation test (whitelist)
# Every character value in every derived table must match a known non-identifying pattern.
allowed <- "^([0-9]{1,3}|[0-9]{2}|[ab]|left|right|[DSC]|[MF]|fork|hand|spoon|meal|W[1-3]|[A-Za-z ]+ and [a-z]+|[A-Z][a-z]+|bocconi_[A-Za-z0-9_]+\\.xlsx|[0-9]+[a-z]?|[A-Z])$"
bad <- c()
for (f in list.files(DERIVED, pattern = "\\.rds$", full.names = TRUE)) {
  x <- readRDS(f)
  if (!is.data.frame(x)) next
  if (any(tolower(names(x)) %in% c("nome", "cognome", "name", "surname", "data", "date", "note", "codice identificativo")))
    bad <- c(bad, paste(basename(f), "has a forbidden column"))
  for (cn in names(x)[map_lgl(x, is.character)]) {
    v <- unique(na.omit(x[[cn]]))
    v_bad <- v[!str_detect(v, allowed) & !(v %in% PORTIONS$food_name)]
    if (length(v_bad)) bad <- c(bad, paste0(basename(f), "$", cn, ": ", length(v_bad), " non-whitelisted values"))
  }
}
writeLines(if (length(bad)) bad else "PASS: no non-whitelisted character value in data/derived", file.path(DERIVED, "pseudonymisation_check.txt"))
if (length(bad)) stop("Pseudonymisation check failed: ", paste(bad, collapse = "; "))

write_manifest()
cat("01_assemble.R done\n")
