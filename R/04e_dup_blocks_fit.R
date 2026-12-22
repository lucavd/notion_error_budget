# 04e_dup_blocks_fit.R: are the duplicated 1-s blocks of the distributed signal also present in the watch export?
# (post hoc check requested by the manuscript review; the V09 note was previously a manual observation)
# For each 5-sample block of a denotion segment that repeats the preceding block (as in 04d), locate the same
# video times in the continuous meal stream rebuilt from the FIT *_data.csv exports (06a) and test whether the
# export repeats the preceding 5 samples too (pitch, roll, three accelerations; tolerance 1e-4).
source("R/00_setup.R")
segs <- readRDS(file.path(DERIVED, "segs.rds"))
ms <- readRDS(file.path(DERIVED, "segs_meal.rds"))
mkey <- paste(map_chr(ms, "subject"), map_chr(ms, "meal"))
chan <- function(o, j) cbind(o$pitch[j], o$roll[j], o$ax[j], o$ay[j], o$az[j])
res <- map_dfr(segs, function(s) {
  n <- length(s$t); m <- floor(n / 5)
  M <- cbind(s$pitch, s$roll, s$ax, s$ay, s$az)[1:(5 * m), ]
  key <- vapply(1:m, function(b) paste(round(M[((b - 1) * 5 + 1):(b * 5), ], 6), collapse = ","), character(1))
  dup <- which(key[-1] == key[-m]) + 1                   # block index b repeats block b - 1
  if (!length(dup)) return(tibble())
  k <- match(paste(s$subject, s$meal), mkey)
  map_dfr(dup, function(b) {
    i0 <- (b - 1) * 5 + 1; tb <- round(s$t[i0], 1)
    out <- tibble(subject = s$subject, meal = s$meal, food = s$food, block = b, t_video = tb,
                  in_rebuilt_meal = !is.na(k), located = FALSE, repeated_in_export = NA)
    if (is.na(k)) return(out)
    w <- ms[[k]]; j <- match(tb, round(w$t, 1))
    if (is.na(j) || j <= 5 || j + 4 > length(w$t)) return(out)
    same_as_denotion <- all(abs(chan(w, j:(j + 4)) - M[i0:(i0 + 4), ]) < 1e-4)
    out$located <- same_as_denotion
    if (same_as_denotion) out$repeated_in_export <- all(abs(chan(w, j:(j + 4)) - chan(w, (j - 5):(j - 1))) < 1e-4)
    out
  })
})
dq <- read_csv(file.path(DERIVED, "step04_duplicated_blocks.csv"), show_col_types = FALSE)
stopifnot(nrow(res) == sum(dq$dup_prev))
write_csv(res, file.path(DERIVED, "step04_dup_blocks_fit.csv"))
cat(sprintf("duplicated blocks %d; in rebuilt meals %d; located exactly %d; repeated in export %d\n",
            nrow(res), sum(res$in_rebuilt_meal), sum(res$located), sum(res$repeated_in_export, na.rm = TRUE)))
