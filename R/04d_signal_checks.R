# 04d_signal_checks.R: data-quality checks on the wrist signal (step 4).
# (1) wrist-swap check: movement during annotated eating vs not eating, dominant vs non-dominant wrist;
# (2) duplicated 1-s blocks (all five channels identical to the preceding block).
source("R/00_setup.R"); source("R/utils_signal.R")
td <- file.path(tempdir(), "denotion"); dir.create(td, showWarnings = FALSE)
unzip(F_DENOTION_ZIP, files = "denotion-master/data/denotion.rda", exdir = td)
e <- new.env(); load(file.path(td, "denotion-master/data/denotion.rda"), envir = e)
flat <- e$denotion %>% filter(delta_s == 1) %>% mutate(nd = map(nested_data, bind_rows)) %>% select(subject, meal, nd) %>% unnest(nd)
flat <- flat[!duplicated(flat[, c("subject", "meal", "food", "wrist", "video_time")]), ] %>% arrange(subject, meal, food, wrist, video_time)
act <- flat %>% group_by(subject, meal, food, wrist) %>%
  mutate(pv = abs(np_gradient(pitch)) * FS, dom = wrist == dominant) %>% ungroup()
wr <- act %>% group_by(subject, dom) %>%
  summarise(pv_eating = median(pv[eating_union]), pv_not = median(pv[!eating_union]), .groups = "drop") %>%
  mutate(ratio = pv_eating / pv_not, wrist = ifelse(dom, "dominant", "non_dominant")) %>%
  select(subject, wrist, ratio) %>% pivot_wider(names_from = wrist, values_from = ratio)
write_csv(wr, file.path(DERIVED, "step04_wrist_check.csv"))

segs <- readRDS(file.path(DERIVED, "segs.rds"))
dq <- map_dfr(segs, function(s) {
  n <- length(s$t); m <- floor(n / 5)
  M <- cbind(s$pitch, s$roll, s$ax, s$ay, s$az)[1:(5 * m), ]
  key <- vapply(1:m, function(b) paste(round(M[((b - 1) * 5 + 1):(b * 5), ], 6), collapse = ","), character(1))
  tibble(subject = s$subject, meal = s$meal, food = s$food, blocks = m, dup_prev = sum(key[-1] == key[-m]))
})
write_csv(dq, file.path(DERIVED, "step04_duplicated_blocks.csv"))
cat("04d done\n")
