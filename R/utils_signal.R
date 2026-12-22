# utils_signal.R: base-R signal helpers used by steps 1 and 4.
# Semantics follow numpy/scipy where the exploratory reference used them
# (np.unwrap, np.gradient, scipy.ndimage.gaussian_filter1d mode='reflect',
# scipy.signal.find_peaks with distance then prominence). Cross-checked
# against scipy in verify/check_utils_signal.* (see report of step 4).

# np.unwrap on radians, discont = pi
unwrap_rad <- function(p) {
  n <- length(p)
  if (n < 2) return(p)
  d <- diff(p)
  dd <- ((d + pi) %% (2 * pi)) - pi
  dd[dd == -pi & d > 0] <- pi
  corr <- dd - d
  corr[abs(d) < pi] <- 0
  p + c(0, cumsum(corr))
}
unwrap_deg <- function(x_deg) unwrap_rad(x_deg * pi / 180) * 180 / pi

# np.gradient with unit spacing, edge_order = 1
np_gradient <- function(x) {
  n <- length(x)
  if (n < 2) return(rep(0, n))
  g <- numeric(n)
  g[1] <- x[2] - x[1]
  g[n] <- x[n] - x[n - 1]
  if (n > 2) g[2:(n - 1)] <- (x[3:n] - x[1:(n - 2)]) / 2
  g
}

# scipy 'reflect' index mapping (d c b a | a b c d | d c b a), handles any overshoot
reflect_index <- function(i, n) {
  # i is 0-based, may be outside [0, n-1]
  period <- 2 * n
  j <- i %% period
  ifelse(j < n, j, period - 1 - j)
}

# scipy.ndimage.gaussian_filter1d(x, sigma, mode='reflect', truncate=4.0)
gaussian_filter1d <- function(x, sigma, truncate = 4) {
  if (sigma <= 0) return(x)
  r <- as.integer(floor(truncate * sigma + 0.5))
  k <- -r:r
  w <- exp(-0.5 * k^2 / sigma^2); w <- w / sum(w)
  n <- length(x)
  idx <- reflect_index((-r):(n - 1 + r), n) + 1
  xp <- x[idx]
  out <- numeric(n)
  for (j in seq_along(k)) out <- out + w[j] * xp[(1:n) + (j - 1)]
  out
}

# Centered rolling statistics with partial windows at the edges
# (pandas rolling(w, center=True, min_periods=1)); w odd.
roll_bounds <- function(n, w) {
  h <- (w - 1) %/% 2
  i <- seq_len(n)
  list(lo = pmax(1L, i - h), hi = pmin(n, i + h))
}
roll_mean_sd <- function(x, w) {
  n <- length(x); b <- roll_bounds(n, w)
  # shift for numerical stability
  x0 <- x - mean(x)
  cs <- c(0, cumsum(x0)); cs2 <- c(0, cumsum(x0^2))
  m <- b$hi - b$lo + 1
  s1 <- cs[b$hi + 1] - cs[b$lo]
  s2 <- cs2[b$hi + 1] - cs2[b$lo]
  mu <- s1 / m
  v <- (s2 - m * mu^2) / (m - 1)
  v[m < 2] <- NA
  v[!is.na(v) & v < 0] <- 0
  list(mean = mu + mean(x), sd = sqrt(v))
}
roll_extreme <- function(x, w, fun = pmax) {
  n <- length(x); h <- (w - 1) %/% 2
  out <- x
  for (s in seq_len(h)) {
    fwd <- c(x[(1 + s):n], rep(NA, s))[1:n]
    bwd <- c(rep(NA, s), x[1:(n - s)])[1:n]
    out <- fun(out, fwd, bwd, na.rm = TRUE)
  }
  out
}
roll_median <- function(x, w) {
  n <- length(x); h <- (w - 1) %/% 2
  if (n >= w) {
    out <- stats::runmed(x, w, endrule = "keep", algorithm = "Turlach")
    edge <- c(seq_len(h), (n - h + 1):n)
  } else {
    out <- numeric(n); edge <- seq_len(n)
  }
  for (i in edge) out[i] <- stats::median(x[max(1, i - h):min(n, i + h)])
  as.numeric(out)
}

# ---- W1: roll-velocity state machine (Dong / Hoover) ----
# Loop over events rather than samples; identical decisions to the sample loop:
# start at first i with rv > T1 and t - last > T4; end at first later i with
# rv < -T2 and t - ts > T3; event at the midpoint.
hoover_events <- function(t, rv, T1, T2, T3, T4, ge = FALSE) {
  # ge = TRUE: time conditions as "at least" (>=) in whole samples (sensitivity, D-26); default strict ">" as Dong/Hoover and the reference
  up <- which(rv > T1); dn <- which(rv < -T2)
  n <- length(t); ev <- numeric(0)
  last <- -1e9; pos <- 1L
  repeat {
    cand <- up[up >= pos]
    if (!length(cand)) break
    ok <- cand[if (ge) round((t[cand] - last) * 5) >= round(T4 * 5) else t[cand] - last > T4]
    if (!length(ok)) break
    s <- ok[1]; ts <- t[s]
    cd <- dn[dn > s]
    if (!length(cd)) break
    ok2 <- cd[if (ge) round((t[cd] - ts) * 5) >= round(T3 * 5) else t[cd] - ts > T3]
    if (!length(ok2)) break
    e <- ok2[1]
    ev <- c(ev, 0.5 * (ts + t[e]))
    last <- t[e]; pos <- e + 1L
    if (pos > n) break
  }
  ev
}

# ---- W2: scipy.signal.find_peaks(x, prominence = P, distance = D) ----
# local maxima with plateau handling (midpoint, floor), as scipy _local_maxima_1d
local_maxima <- function(x) {
  n <- length(x); pk <- integer(0)
  if (n < 3) return(pk)
  r <- rle(x)
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  k <- length(r$values)
  if (k < 3) return(pk)
  v <- r$values
  isp <- c(FALSE, v[2:(k - 1)] > v[1:(k - 2)] & v[2:(k - 1)] > v[3:k], FALSE)
  # scipy: plateau midpoint (left + right) // 2 on 0-based indices
  mid0 <- ((starts[isp] - 1) + (ends[isp] - 1)) %/% 2
  as.integer(mid0 + 1)
}
peak_prominence <- function(x, peaks) {
  n <- length(x)
  vapply(peaks, function(p) {
    xp <- x[p]
    # left
    i <- p; lmin <- xp
    while (i >= 1 && x[i] <= xp) { if (x[i] < lmin) lmin <- x[i]; i <- i - 1 }
    i <- p; rmin <- xp
    while (i <= n && x[i] <= xp) { if (x[i] < rmin) rmin <- x[i]; i <- i + 1 }
    xp - max(lmin, rmin)
  }, numeric(1))
}
select_by_distance <- function(peaks, heights, distance) {
  m <- length(peaks)
  if (m == 0) return(logical(0))
  d <- ceiling(distance)
  keep <- rep(TRUE, m)
  ord <- order(heights, seq_len(m))   # ascending priority, ties by position (numpy argsort is not stable)
  for (ii in rev(seq_len(m))) {
    j <- ord[ii]
    if (!keep[j]) next
    k <- j - 1
    while (k >= 1 && peaks[j] - peaks[k] < d) { keep[k] <- FALSE; k <- k - 1 }
    k <- j + 1
    while (k <= m && peaks[k] - peaks[j] < d) { keep[k] <- FALSE; k <- k + 1 }
  }
  keep
}

# ---- W3: probability -> intervals (threshold runs, gap merge, min duration) ----
prob_events <- function(q, t, th, mind, gap) {
  on <- q > th
  if (!any(on)) return(matrix(numeric(0), ncol = 2))
  r <- rle(on); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  a <- t[starts[r$values]]; b <- t[ends[r$values]]
  # merge gaps
  ma <- a[1]; mb <- b[1]; A <- numeric(0); Bv <- numeric(0)
  if (length(a) > 1) for (i in 2:length(a)) {
    if (a[i] - mb <= gap) { mb <- b[i] } else { A <- c(A, ma); Bv <- c(Bv, mb); ma <- a[i]; mb <- b[i] }
  }
  A <- c(A, ma); Bv <- c(Bv, mb)
  keep <- Bv - A >= mind
  cbind(A[keep], Bv[keep])
}

# ---- matching: greedy one-to-one in time order of detected events ----
# x: detected instants; bites: matrix [start, stop]; drinks: matrix [start, stop]
match_events <- function(x, bites, drinks = matrix(numeric(0), ncol = 2), tol = 1) {
  x <- sort(x)
  nb <- nrow(bites)
  used <- rep(FALSE, nb)
  tp <- 0L; fp <- 0L; fpd <- 0L
  if (nb > 0) o <- order(bites[, 1], seq_len(nb)) else o <- integer(0)
  for (xi in x) {
    hit <- o[!used[o] & bites[o, 1] - tol <= xi & xi <= bites[o, 2] + tol]
    if (length(hit)) { used[hit[1]] <- TRUE; tp <- tp + 1L } else {
      fp <- fp + 1L
      if (nrow(drinks) && any(drinks[, 1] - tol <= xi & xi <= drinks[, 2] + tol)) fpd <- fpd + 1L
    }
  }
  c(tp = tp, fp = fp, fn = sum(!used), fp_drink = fpd)
}
