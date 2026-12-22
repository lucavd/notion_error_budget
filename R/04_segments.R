# 04_segments.R: per-segment processed signals for the wrist detectors (step 4).
# roll unwrapped (deg), left wrist mirrored (roll and acc_y sign flipped); labels per sample
# for rater A (primary), rater B revised, A intersect B original; bite and drink intervals.
source("R/00_setup.R"); source("R/utils_signal.R")

stream <- read_derived("stream_dom"); seg <- read_derived("segments")
A <- read_derived("events_A") %>% filter(in_segment)
Bo <- read_derived("events_B_old") %>% filter(in_segment)
Br <- read_derived("events_B_rev") %>% filter(in_segment)
dr <- read_derived("drinks_A") %>% filter(!dup_row)

ivl <- function(ev, s, m, f) {
  x <- ev[ev$subject == s & ev$meal == m & ev$food == f, c("start_s", "stop_s")]
  x <- x[order(x$start_s), ]
  matrix(c(x$start_s, x$stop_s), ncol = 2)
}
lab_of <- function(t, iv) {
  l <- logical(length(t))
  for (r in seq_len(nrow(iv))) l <- l | (t >= iv[r, 1] - 1e-6 & t <= iv[r, 2] + 1e-6)
  l
}
st_split <- split(stream, paste(stream$subject, stream$meal, stream$food))
segs <- vector("list", nrow(seg))
for (i in seq_len(nrow(seg))) {
  k <- seg[i, ]
  g <- st_split[[paste(k$subject, k$meal, k$food)]]
  g <- g[order(g$video_time), ]
  sgn <- if (g$wrist[1] == "left") -1 else 1
  bA <- ivl(A, k$subject, k$meal, k$food); bBr <- ivl(Br, k$subject, k$meal, k$food); bBo <- ivl(Bo, k$subject, k$meal, k$food)
  t <- g$video_time
  segs[[i]] <- list(
    subject = k$subject, meal = k$meal, food = k$food, wrist = g$wrist[1], t = t,
    roll = unwrap_deg(g$roll) * sgn, pitch = g$pitch, ax = g$acc_x, ay = g$acc_y * sgn, az = g$acc_z, power = g$power,
    bites_A = bA, bites_Brev = bBr, bites_Bold = bBo,
    lab_A = lab_of(t, bA), lab_Brev = lab_of(t, bBr), lab_AiB = lab_of(t, bA) & lab_of(t, bBo),
    drinks = ivl(dr, k$subject, k$meal, k$food))
}
stopifnot(sum(map_int(segs, ~ nrow(.x$bites_A))) == 2013, sum(map_int(segs, ~ nrow(.x$drinks))) == 183)
saveRDS(segs, file.path(DERIVED, "segs.rds"))
# export a few segments for the scipy cross-check of the signal helpers
set.seed(SEED)
pick <- sort(sample(length(segs), 6))
ex <- map_dfr(pick, function(i) tibble(seg_id = i, t = segs[[i]]$t, roll = segs[[i]]$roll, pitch = segs[[i]]$pitch,
                                       roll_raw = stream$roll[stream$subject == segs[[i]]$subject & stream$meal == segs[[i]]$meal & stream$food == segs[[i]]$food]))
write_csv(ex, file.path(PROJECT_DIR, "verify", "signal_check_input.csv"))
cat("04_segments.R done:", length(segs), "segments\n")
