# 06a_meal_streams.R: continuous meal-level wrist signal (no oracle food segmentation), step 6 sensitivity 5.
# denotion contains only the food segments; the time between foods is rebuilt from the FIT exports
# (file.FIT/<ID><YMMDD><meal><D|S>_data.csv; 5 samples per 1-s record, '|'-separated).
# Alignment FIT time -> video time: exact match of the pitch sequence of each denotion segment inside the
# FIT stream of the same subject, meal and wrist; the offset must agree across the segments of a meal.
# The meal window runs from the start of the first food segment to the end of the last one.
source("R/00_setup.R"); source("R/utils_signal.R")
DIR_FIT <- file.path(PROC, "Dati_garmin_video", "file.FIT")

segs <- readRDS(file.path(DERIVED, "segs.rds"))
seg <- read_derived("segments")
A <- read_derived("events_A"); dr <- read_derived("drinks_A")
Araw <- A  # all rater-A food bites (all inside segments, step 1)

files <- tibble(f = list.files(DIR_FIT, pattern = "_data\\.csv$")) %>%
  mutate(stem = sub("_data\\.csv$", "", f), n = nchar(stem),
         subject = sprintf("%02d", as.integer(substr(stem, 1, n - 7))), date5 = substr(stem, n - 6, n - 2),
         meal = sprintf("%02d", as.integer(substr(stem, n - 1, n - 1))), side = substr(stem, n, n)) %>%
  filter(!is.na(as.integer(substr(stem, 1, n - 7))))

read_fit <- function(path) {
  log_input(path)
  hdr <- names(read_csv(path, n_max = 0, show_col_types = FALSE))
  keep <- c("record.timestamp[s]", "record.developer.0.Accelerometer X[mG]", "record.developer.0.Accelerometer Y[mG]",
            "record.developer.0.Accelerometer Z[mG]", "record.developer.0.Pitch[rad]", "record.developer.0.Roll[rad]",
            "record.developer.0.Power[Watt]")
  stopifnot(all(keep %in% hdr))
  x <- read_csv(path, col_select = all_of(keep), col_types = cols(.default = "c"), show_col_types = FALSE)
  names(x) <- c("ts", "ax", "ay", "az", "pitch", "roll", "power")
  x <- x %>% filter(!is.na(ts), !is.na(pitch)) %>% mutate(ts = as.numeric(ts)) %>% distinct(ts, .keep_all = TRUE) %>% arrange(ts)
  sp <- function(v) strsplit(v, "|", fixed = TRUE)
  ok <- lengths(sp(x$pitch)) == 5 & lengths(sp(x$roll)) == 5 & lengths(sp(x$ax)) == 5
  x <- x[ok, ]
  tibble(t_fit = rep(x$ts, each = 5) + rep((0:4) / 5, nrow(x)),
         ax = as.numeric(unlist(sp(x$ax))), ay = as.numeric(unlist(sp(x$ay))), az = as.numeric(unlist(sp(x$az))),
         pitch = as.numeric(unlist(sp(x$pitch))), roll = as.numeric(unlist(sp(x$roll))), power = as.numeric(unlist(sp(x$power))))
}

anchor_offsets <- function(fit, s, L = 15) {
  # offsets implied by exact matches of L-sample pitch windows taken at 5 anchor positions of segment s
  n <- length(s$t); pos <- unique(pmax(1, floor(seq(1, n - L, length.out = 5))))
  unlist(lapply(pos, function(p0) {
    target <- s$pitch[p0:(p0 + L - 1)]
    if (length(unique(target)) < 5) return(numeric(0))           # skip flat windows
    cand <- which(abs(fit$pitch - target[1]) < 1e-4)
    hits <- cand[vapply(cand, function(i) i + L - 1 <= nrow(fit) && all(abs(fit$pitch[i:(i + L - 1)] - target) < 1e-4), logical(1))]
    fit$t_fit[hits] - s$t[p0]
  }))
}
meals <- seg %>% distinct(subject, meal, wrist) %>% arrange(subject, meal)
out <- list(); align <- list()
for (r in seq_len(nrow(meals))) {
  m <- meals[r, ]; side <- if (m$wrist == "left") "S" else "D"
  ff <- files %>% filter(subject == m$subject, meal == m$meal, side == !!side)
  ii <- which(map_chr(segs, "subject") == m$subject & map_chr(segs, "meal") == m$meal)
  if (nrow(ff) == 0) { align[[r]] <- tibble(subject = m$subject, meal = m$meal, n_files = 0, status = "file not found"); next }
  best <- NULL
  for (fi in seq_len(nrow(ff))) {
    fit_i <- read_fit(file.path(DIR_FIT, ff$f[fi]))
    ao <- lapply(ii, function(i) anchor_offsets(fit_i, segs[[i]]))
    allo <- round(unlist(ao) / 0.2) * 0.2
    if (!length(allo)) next
    mode_o <- as.numeric(names(which.max(table(allo))))
    raw <- unlist(ao); mode_o <- median(raw[abs(raw - mode_o) <= 0.11])   # exact offset (not rounded to the 0.2 s grid)
    # per segment: does the segment have at least one anchor within 1 s of the meal mode?
    seg_ok <- vapply(ao, function(o) length(o) > 0 && any(abs(o - mode_o) <= 1.01), logical(1))
    seg_exact <- vapply(ao, function(o) length(o) > 0 && any(abs(o - mode_o) <= 0.11), logical(1))
    agree <- mean(abs(allo - mode_o) <= 1.01)
    if (is.null(best) || agree > best$agree) best <- list(fit = fit_i, file = ff$f[fi], mode_o = mode_o, seg_ok = seg_ok, seg_exact = seg_exact, agree = agree)
  }
  if (is.null(best)) { align[[r]] <- tibble(subject = m$subject, meal = m$meal, n_files = nrow(ff), status = "segment not found in FIT"); next }
  fit <- best$fit; offs <- best$mode_o
  status <- if (!all(best$seg_ok)) "segment not found in FIT" else "ok"
  align[[r]] <- tibble(subject = m$subject, meal = m$meal, n_files = nrow(ff), file = best$file, n_segments = length(ii), status = status,
                       offset = best$mode_o, anchors_agree = best$agree, segments_exact = sum(best$seg_exact))
  if (status != "ok") next
  off <- offs
  t0 <- min(map_dbl(segs[ii], ~ .x$t[1])); t1 <- max(map_dbl(segs[ii], ~ tail(.x$t, 1)))
  w <- fit %>% mutate(t = round(t_fit - off, 1)) %>% filter(t >= t0 - 1e-6, t <= t1 + 1e-6) %>% arrange(t)
  # check: inside the food segments the rebuilt stream reproduces denotion's samples
  chk <- map_dbl(ii, function(i) { s <- segs[[i]]; j <- match(round(s$t, 1), w$t); mean(abs(w$pitch[j] - s$pitch) < 1e-4, na.rm = TRUE) })
  sgn <- if (m$wrist == "left") -1 else 1
  bA <- Araw %>% filter(subject == m$subject, meal == m$meal) %>% arrange(start_s)
  bA <- matrix(c(bA$start_s, bA$stop_s), ncol = 2)
  dk <- dr %>% filter(subject == m$subject, meal == m$meal, !dup_row) %>% arrange(start_s)
  lab <- logical(nrow(w)); for (k in seq_len(nrow(bA))) lab <- lab | (w$t >= bA[k, 1] - 1e-6 & w$t <= bA[k, 2] + 1e-6)
  out[[length(out) + 1]] <- list(subject = m$subject, meal = m$meal, food = "meal", wrist = m$wrist, t = w$t,
    roll = unwrap_deg(w$roll) * sgn, pitch = w$pitch, ax = w$ax, ay = w$ay * sgn, az = w$az, power = w$power,
    bites_A = bA, lab_A = lab, drinks = matrix(c(dk$start_s, dk$stop_s), ncol = 2),
    foods = map_chr(segs[ii], "food"), in_food_share = mean(map_lgl(w$t, ~ any(map_lgl(segs[ii], function(s) .x >= s$t[1] - 1e-6 && .x <= tail(s$t, 1) + 1e-6)))),
    match_share = mean(chk), max_step = max(diff(w$t)))
  align[[r]]$match_share <- mean(chk); align[[r]]$dur_meal <- t1 - t0; align[[r]]$max_step <- max(diff(w$t))
}
align <- bind_rows(align)
write_csv(align, file.path(DERIVED, "step06_meal_alignment.csv"))
saveRDS(out, file.path(DERIVED, "segs_meal.rds"))
write_manifest()
cat("meals aligned:", sum(align$status == "ok"), "of", nrow(align), "\n")
