# Compare R/utils_signal.R with numpy/scipy outputs (verify/check_utils_signal.py).
source("R/00_setup.R"); source("R/utils_signal.R")
ref <- jsonlite::fromJSON("verify/signal_check_scipy.json", simplifyVector = FALSE)
d <- read_csv("verify/signal_check_input.csv", show_col_types = FALSE)
res <- list()
for (sid in unique(d$seg_id)) {
  g <- d[d$seg_id == sid, ]; k <- as.character(sid)
  res[[length(res) + 1]] <- tibble(seg_id = sid,
    unwrap = max(abs(unwrap_deg(g$roll_raw) - unlist(ref$unwrap[[k]]))),
    unwrap_vs_segs = max(abs(unwrap_deg(g$roll_raw) * ifelse(all(abs(g$roll - unwrap_deg(g$roll_raw)) < 1e-9), 1, -1) - g$roll)),
    g1 = max(abs(gaussian_filter1d(g$roll, 1) - unlist(ref$g1[[k]]))),
    g2 = max(abs(gaussian_filter1d(g$pitch, 2) - unlist(ref$g2[[k]]))),
    grad = max(abs(np_gradient(g$roll) - unlist(ref$grad[[k]]))))
}
num <- bind_rows(res)
hv <- map_dfr(ref$hoover, function(r) {
  g <- d[d$seg_id == r$seg_id, ]
  x <- if (r$sig > 0) gaussian_filter1d(g$roll, r$sig) else g$roll
  rv <- np_gradient(x) * FS * r$sgn
  e <- hoover_events(g$t, rv, r$T1, r$T2, r$T3, r$T4)
  er <- unlist(r$ev); if (is.null(er)) er <- numeric(0)
  tibble(seg_id = r$seg_id, j = r$j, n_r = length(e), n_py = length(er),
         same = length(e) == length(er) && (length(e) == 0 || max(abs(e - er)) < 1e-9))
})
pk <- map_dfr(ref$pitch, function(r) {
  g <- d[d$seg_id == r$seg_id, ]
  x <- if (r$sig > 0) gaussian_filter1d(g$pitch, r$sig) else g$pitch
  p <- local_maxima(x); keep <- select_by_distance(p, x[p], max(1, floor(r$D * FS)))
  p <- p[keep]; pr <- peak_prominence(x, p); p <- p[pr >= r$P]
  e <- g$t[p]; er <- unlist(r$ev); if (is.null(er)) er <- numeric(0)
  tibble(seg_id = r$seg_id, j = r$j, n_r = length(e), n_py = length(er),
         same = length(e) == length(er) && (length(e) == 0 || max(abs(e - er)) < 1e-9))
})
out <- tibble(check = c("unwrap max abs diff (deg)", "gaussian sigma 1 max abs diff", "gaussian sigma 2 max abs diff",
                        "gradient max abs diff", "hoover cases identical", "pitch-peak cases identical"),
              value = c(max(num$unwrap), max(num$g1), max(num$g2), max(num$grad), mean(hv$same), mean(pk$same)),
              n = c(nrow(num), nrow(num), nrow(num), nrow(num), nrow(hv), nrow(pk)))
print(out); print(hv %>% filter(!same)); print(pk %>% filter(!same))
write_csv(out, "verify/check_utils_signal_result.csv")
