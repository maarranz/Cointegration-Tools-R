# Critical values and p-values from the package's own response surfaces.
#
# Copied from unitroottools (R/calibration.R, decisions D11, D15, D16, D21);
# keep the two in step. Changed here (audit M03, 26 Nov 2026): a statistic
# equal to a tabulated quantile gets exactly that probability, so p = alpha
# at the alpha critical value (before, rounding could give p < alpha). A surface `rs` (estimated in data-raw/ and stored in
# R/sysdata.rda) gives, for each tabulated probability p, the p-quantile of a
# statistic computed from a series of length T with k lagged differences:
#   q_p(T, k) = theta_inf(p) + a_k(p) / T + b_k(p) / T^2 + c_k(p) / T^3.
# Fields: probs, intercept, slopes [k, p, 3], ks, design (k, Tmin).
# Object here: eg_rs[[nvars]][[case]] (Engle-Granger, data-raw/eg_*.R).

# Fitted quantiles at all tabulated probabilities. Outside the simulation
# design the surface is not extrapolated: k is capped at the largest
# simulated order and T is raised to the smallest sample size simulated for
# that k (rs_design_warnings() says so).
rs_quantiles <- function(rs, T, k) {
  kk <- min(k, max(rs$ks))
  T <- max(T, rs$design$Tmin[match(kk, rs$design$k)])
  if (identical(rs$type, "table")) return(table_quantiles(rs, T, kk))
  drop(rs$intercept + rs$slopes[match(kk, rs$ks), , ] %*% c(1 / T, 1 / T^2, 1 / T^3))
}

table_quantiles <- function(rs, T, k) {
  tab <- rs$table[match(k, rs$ks), , ]
  ok <- !is.na(tab[, 1])
  Ts <- rs$Tgrid[ok]
  tab <- tab[ok, , drop = FALSE]
  i <- findInterval(T, Ts)                # Ts[i] <= T < Ts[i + 1]
  if (i >= length(Ts)) {                  # beyond the grid: towards the limit
    lo <- tab[length(Ts), ]; hi <- rs$limit
    x0 <- 1 / Ts[length(Ts)]; x1 <- 0
  } else {
    lo <- tab[i, ]; hi <- tab[i + 1L, ]
    x0 <- 1 / Ts[i]; x1 <- 1 / Ts[i + 1L]
  }
  w <- (1 / T - x0) / (x1 - x0)
  unname((1 - w) * lo + w * hi)
}

# Critical values for a lower-tail test (reject for small values) or an
# upper-tail test (reject for large values), at the levels given.
rs_critical_values <- function(rs, T, k, tail = "lower", levels = c(0.01, 0.05, 0.10)) {
  q <- rs_quantiles(rs, T, k)
  probs <- if (tail == "lower") levels else 1 - levels
  cv <- vapply(probs, function(p) q[[which.min(abs(rs$probs - p))]], numeric(1))
  names(cv) <- format_levels(levels)
  cv
}

# p-value and decision from a calibration (M03, L01 of the second audit).
# The distribution function F at the statistic is interpolated linearly in
# qnorm(p) between the tabulated quantiles (monotone in the statistic, exact
# at the 117 simulated probabilities: a statistic equal to a tabulated
# quantile gets exactly its probability). Beyond the simulated quantiles F is
# not extrapolated: the p-value is only known to lie below the smallest
# probability (0.001) or above the largest (0.999), recorded in `censored`
# ("none", "below", "above") and printed "< 0.001" or "> 0.999". Decision:
# p < alpha; when the p-value is censored and alpha lies on the unknown side
# of the bound, the tables cannot decide and `reject` is NA.
rs_inference <- function(rs, stat, T, k, alpha = NULL, tail = "lower") {
  q <- rs_quantiles(rs, T, k)
  pr <- rs$probs
  side <- "none"
  knot <- which(stat == q)
  F <- if (length(knot)) pr[knot[1]]
       else if (stat < q[1]) { side <- "low"; pr[1] }
       else if (stat > q[length(q)]) { side <- "high"; pr[length(pr)] }
       else stats::pnorm(stats::approx(q, stats::qnorm(pr), xout = stat, ties = mean)$y)
  p <- if (tail == "lower") F else 1 - F
  censored <- if (side == "none") "none"
              else if ((side == "low") == (tail == "lower")) "below" else "above"
  reject <- if (is.null(alpha)) NA
            else if (censored == "below") { if (alpha > p) TRUE else NA }
            else if (censored == "above") { if (alpha <= p) FALSE else NA }
            else p < alpha
  list(p = p, censored = censored, reject = reject)
}

rs_p_value <- function(rs, stat, T, k, tail = "lower") {
  rs_inference(rs, stat, T, k, tail = tail)$p
}

# Note for a result whose p-value is censored, or NULL.
p_value_note <- function(censored) {
  if (censored == "none") return(NULL)
  sprintf("the statistic lies beyond the simulated quantiles: the p-value is only known to be %s",
          if (censored == "below") "below 0.001 (0.001 is reported)" else "above 0.999 (0.999 is reported)")
}

# Warnings when (T, k) lies outside the simulation design.
rs_design_warnings <- function(rs, T, k) {
  w <- character()
  if (k > max(rs$ks)) {
    w <- c(w, sprintf(paste("k = %d exceeds the largest simulated lag order (%d);",
                            "critical values and p-value use k = %d."), k, max(rs$ks), max(rs$ks)))
  }
  kk <- min(k, max(rs$ks))
  tmin <- rs$design$Tmin[match(kk, rs$design$k)]
  if (T < tmin) {
    w <- c(w, sprintf(paste("T = %d is below the smallest sample size simulated for",
                            "k = %d (T = %d); critical values and p-value are those for T = %d."),
                      T, kk, tmin, tmin))
  }
  w
}

format_levels <- function(levels) {
  vapply(levels, function(l) as.character(l), character(1))
}

