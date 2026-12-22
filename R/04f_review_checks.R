# 04f_review_checks.R: small derived tables requested by the manuscript review (post hoc; no new analysis choices).
# (1) W1: training loss of the chosen and of the modal combination in every fold (near tie in fold 20)
# (2) segment-level representativeness: video count x own mean spat-bite mass / portion mass
# (3) per-food pool sizes of the LOSO population bite mass (with and without pilots)
source("R/00_setup.R")
segs <- readRDS(file.path(DERIVED, "segs.rds"))
subj <- map_chr(segs, "subject"); subs <- sort(unique(subj)); nref <- map_int(segs, ~ nrow(.x$bites_A))
C1 <- readRDS(file.path(DERIVED, "W1_count_matrix.rds"))
lp <- read_csv(file.path(DERIVED, "step04_loso_params.csv"), show_col_types = FALSE, col_types = cols(subject = "c")) %>% filter(method == "W1")
modal <- as.integer(names(which.max(table(lp$j))))
w1 <- map_dfr(subs, function(s) {
  tr <- subj != s; loss <- colSums(abs(t(C1[, tr, drop = FALSE]) - nref[tr]))
  j <- lp$j[lp$subject == s]
  tibble(subject = s, j_chosen = j, j_modal = modal, loss_chosen = loss[j], loss_modal = loss[modal], n_train_seg = sum(tr))
})
stopifnot(all(w1$loss_chosen <= w1$loss_modal))
write_csv(w1, file.path(DERIVED, "step04_w1_fold_losses.csv"))

seg <- read_derived("seg_all")
rep_seg <- seg %>% transmute(subject, meal, food, n_A, m_subj, grams, repr = n_A * m_subj / grams - 1)
write_csv(rep_seg, file.path(DERIVED, "step02_repr_segment.csv"))

fm <- read_csv(file.path(DERIVED, "step02_food_mass.csv"), show_col_types = FALSE, col_types = cols(food = "c"))
pool <- fm %>% transmute(food, n_subjects, n_pilots, pool_pop = n_subjects - 1, pool_pop19 = n_subjects - n_pilots - 1)
write_csv(pool, file.path(DERIVED, "step02_pop_pool.csv"))
cat("04f done\n")
