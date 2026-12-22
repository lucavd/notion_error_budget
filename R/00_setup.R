# 00_setup.R: paths, constants, seed, input manifest, mounted-disk check.
# Sourced by every numbered script. Reads nothing by itself except the disk check.

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

PROJECT_DIR <- normalizePath(".")
NOTION_ROOT <- Sys.getenv("NOTION_ROOT", "")   # folder of the raw NOTION archive (not distributed, see README.md)
if (!dir.exists(NOTION_ROOT)) stop("Raw NOTION archive not found: set the environment variable NOTION_ROOT (see README.md)")

PROC   <- file.path(NOTION_ROOT, "NOTION Procedure, schede registrazione e fogli di caldolo")
DIR_BITES <- file.path(PROC, "analisi_sta", "dati_bocconi")
F_ARCH <- file.path(PROC, "Registri e schede", "ARCHIVIO_01_NOTION.xlsx")
F_REG  <- file.path(PROC, "Registri e schede", "REG_01_NOTION.xlsx")
F_REGP <- file.path(PROC, "Registri e schede", "REG_01_PILOTA NOTION.xlsx")
F_DRINK <- file.path(NOTION_ROOT, "Analisi_statistiche", "analisi_paper_classification", "row_data", "orari_drink.xlsx")
F_LAB  <- file.path(NOTION_ROOT, "Analisi_statistiche", "analisi_laboratorio", "row_data", "archivio_lab.xlsx")
F_DENOTION_ZIP <- file.path(PROJECT_DIR, "data", "raw", "denotion-master.zip")

FILES_A     <- c("bocconi_newed_afb_15.xlsx", "bocconi_afb_615.xlsx", "bocconi_afb_1620.xlsx")
FILES_B_OLD <- c("bocconi_newed_gp_11mar_primi_5_sogg_completed.xlsx", "bocconi_gp_615.xlsx", "bocconi_gp_1620.xlsx")
FILES_B_REV <- c("bocconi_newed_gp_11mar_primi_5_sogg_completed.xlsx", "bocconi_newed_620_14_maggio_gp_fine.xlsx")

DERIVED <- file.path(PROJECT_DIR, "data", "derived")
FIGURES <- file.path(PROJECT_DIR, "figures")
dir.create(DERIVED, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURES, recursive = TRUE, showWarnings = FALSE)

SEED <- 20260925L
B_BOOT <- 2000L
FS <- 5          # Hz
TOL_MATCH <- 1   # s, primary matching tolerance

# Standard portions: food code -> label, kcal, grams. Values of the protocol food lists
# (Notion_Documents/Report, Allegato 5.2 menu A and 5.3 menu B) checked against the label photographs
# (Etichette/etichette alimenti IN--COMPLETO). Corrected on 2026-09-26 (internal review n.2, round 4):
# 01 rusks 20 g 81 kcal + jam 20 g 44.8 kcal (was 114 kcal/41 g); 03 brioche 98 (was 99); 08 biscuits 277 (was 278);
# 09 one shrimp sandwich, label 273 kcal/100 g x 65 g (was 195 kcal/70 g); 10 soup, label 77 kcal/100 g, 310 g = 240 kcal (was 135).
PORTIONS <- tribble(
  ~food, ~food_name,              ~kcal, ~grams,
  "01",  "Rusks and jam",        125.8,   40,
  "02",  "Yogurt",                 186,  170,
  "03",  "Brioche",                 98,   28,
  "04",  "Risotto",                471,  300,
  "05",  "Taglierini",             546,  300,
  "06",  "Mozzarella",             242,  100,
  "07",  "Meatballs",              135,  120,
  "08",  "Biscuits",               277,   55,
  "09",  "Sandwich",             177.4,   65,
  "10",  "Soup",                   240,  310,
  "11",  "Chicken and artichoke",  199,  120,
  "12",  "Parmigiana",             309,  300,
  "13",  "Stracchino",             269,  100
) %>% mutate(dens = kcal / grams)

# Okabe-Ito palette
OKABE <- c(orange = "#E69F00", skyblue = "#56B4E9", green = "#009E73", yellow = "#F0E442",
           blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999", black = "#000000")

# ---- input manifest: every file read is logged with size and md5 ----
.manifest <- new.env()
.manifest$rows <- list()
log_input <- function(path) {
  p <- normalizePath(path)
  rel <- if (startsWith(p, NOTION_ROOT)) paste0("NOTION_ROOT/", substring(p, nchar(NOTION_ROOT) + 2)) else
    sub(paste0("^", PROJECT_DIR, "/"), "", p)
  .manifest$rows[[rel]] <- tibble(path = rel, size_bytes = file.size(p), md5 = unname(tools::md5sum(p)))
  invisible(p)
}
write_manifest <- function(file = file.path(DERIVED, "input_manifest.csv")) {
  new <- bind_rows(.manifest$rows)
  if (file.exists(file)) {
    old <- read_csv(file, show_col_types = FALSE, col_types = "cdc")
    chk <- inner_join(old, new, by = "path", suffix = c("_old", "_new"))
    changed <- chk %>% filter(md5_old != md5_new)
    if (nrow(changed)) stop("Input file changed since the manifest was written: ", paste(changed$path, collapse = "; "))
    new <- bind_rows(old, anti_join(new, old, by = "path"))
  }
  write_csv(arrange(new, path), file)
  invisible(new)
}

# All header cells of the first row, including columns with a blank header
# (read_excel(n_max = 0) drops trailing blank-header columns and breaks col_types).
header_all <- function(path, sheet = NULL) {
  h <- suppressMessages(read_excel(path, sheet = sheet, col_names = FALSE, n_max = 1, col_types = "text"))
  v <- unlist(h[1, ], use.names = FALSE)
  v[is.na(v)] <- ""
  v
}

save_derived <- function(x, name) {
  saveRDS(x, file.path(DERIVED, paste0(name, ".rds")))
  invisible(x)
}
read_derived <- function(name) readRDS(file.path(DERIVED, paste0(name, ".rds")))

# Cluster bootstrap over subjects: returns B x length(stat) matrix.
# `fun` takes a vector of resampled subject ids (with repetition) and returns a named numeric vector.
cluster_boot <- function(subjects, fun, B = B_BOOT, seed = SEED) {
  set.seed(seed)
  subjects <- unique(subjects)
  out <- vector("list", B)
  for (b in seq_len(B)) out[[b]] <- fun(sample(subjects, length(subjects), replace = TRUE))
  do.call(rbind, out)
}
pct_ci <- function(x, probs = c(0.025, 0.975)) unname(quantile(x, probs, na.rm = TRUE, type = 7))

fmt_pct <- function(x, digits = 1) sprintf(paste0("%+.", digits, "f%%"), 100 * x)
