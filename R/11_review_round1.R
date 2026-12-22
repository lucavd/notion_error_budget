# 11_review_round1.R: analyses requested in the first review round (Nov 2026).
# Rater agreement on segment counts (ICC(A,1), Bland-Altman) and day-level RMSE/MAE with the Table 2 bootstrap resamples.
# Run from the project root: Rscript R/11_review_round1.R
suppressPackageStartupMessages({library(dplyr); library(readr)})
D <- "data/derived"
bi <- readRDS(file.path(D, "step05_boot_idx.rds")); cat("boot_idx:", class(bi), dim(bi), "\n")
seg <- readRDS(file.path(D, "seg_oracle.rds"))
icc_a1 <- function(x, y) {           # two-way random, absolute agreement, single measure (McGraw & Wong ICC(A,1))
  Y <- cbind(x, y); n <- nrow(Y); k <- 2; gm <- mean(Y)
  msr <- k * sum((rowMeans(Y) - gm)^2) / (n - 1); msc <- n * sum((colMeans(Y) - gm)^2) / (k - 1)
  sse <- sum((Y - outer(rowMeans(Y), rep(1, k)) - outer(rep(1, n), colMeans(Y)) + gm)^2); mse <- sse / ((n - 1) * (k - 1))
  (msr - mse) / (msr + (k - 1) * mse + k / n * (msc - mse))
}
subj <- sort(unique(seg$subject))
agree <- function(d, a, b, B = 2000, seed = 20261104) {
  dd <- d[[b]] - d[[a]]; est <- c(icc = icc_a1(d[[a]], d[[b]]), md = mean(dd), loa_lo = mean(dd) - 1.96 * sd(dd), loa_hi = mean(dd) + 1.96 * sd(dd),
                                  n_diff = sum(dd != 0), n = nrow(d), mad = mean(abs(dd)))
  set.seed(seed); ss <- unique(d$subject)
  bs <- t(replicate(B, { s <- sample(ss, replace = TRUE); x <- bind_rows(lapply(s, function(i) d[d$subject == i, ])); dx <- x[[b]] - x[[a]]
                         c(icc_a1(x[[a]], x[[b]]), mean(dx)) }))
  c(est, icc_lo = quantile(bs[, 1], .025, names = FALSE), icc_hi = quantile(bs[, 1], .975, names = FALSE),
    md_lo = quantile(bs[, 2], .025, names = FALSE), md_hi = quantile(bs[, 2], .975, names = FALSE))
}
res <- bind_rows(
  c(comp = "A vs B original, all 140", agree(seg, "n_A", "n_B_old")),
  c(comp = "A vs B revised, all 140", agree(seg, "n_A", "n_B_rev")),
  c(comp = "A vs B revised, participants 06-20", agree(seg %>% filter(as.integer(subject) >= 6), "n_A", "n_B_rev")))
print(as.data.frame(res)); write_csv(res, file.path(D, "rev1_rater_agreement.csv"))
# RMSE and MAE of day-level relative error, same bootstrap resamples as Table 2
days <- read_csv(file.path(D, "step05_days.csv"), show_col_types = FALSE, col_types = cols(subject = "c"))
ids <- sort(unique(days$subject))
out <- days %>% group_by(method, bite_mass) %>% group_modify(function(g, k) {
  g <- g[match(ids, g$subject), ]; e <- g$e
  bt <- apply(bi, 2, function(r) { ee <- e[r]; c(sqrt(mean(ee^2)), mean(abs(ee))) })
  tibble(rmse = sqrt(mean(e^2)), rmse_lo = quantile(bt[1, ], .025), rmse_hi = quantile(bt[1, ], .975),
         mae = mean(abs(e)), mae_lo = quantile(bt[2, ], .025), mae_hi = quantile(bt[2, ], .975), n = length(e))
}) %>% ungroup()
print(as.data.frame(out %>% mutate(across(where(is.numeric), ~ round(.x, 4)))))
write_csv(out, file.path(D, "rev1_rmse_mae.csv"))
