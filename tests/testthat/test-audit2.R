# Fixtures of the second audit (29 Nov 2026): IDs as in the audit report.

test_that("N03: the ECM printout keeps the sign of the adjustment", {
  set.seed(57)
  x <- cumsum(rnorm(40))
  d <- data.frame(t = 1:40, x = x, y = 1.25^(1:40))
  e <- coint_ecm(coint_reg(y ~ x, d, time = "t"), p = 0, q = 0)
  expect_gt(e$adjustment[["estimate"]], 0)
  out <- capture.output(print(e))
  expect_false(any(grepl("corrected", out)))
  expect_true(any(grepl("away from equilibrium", out)))
  expect_true(any(grepl("b = 0.2511", out, fixed = TRUE)))
  # negative b: direction, not stability
  d2 <- simulate_coint(150, rho = 0.5, seed = 1)
  out2 <- capture.output(print(coint_ecm(coint_reg(y ~ x, d2), p = 1, q = 1)))
  expect_true(any(grepl("towards equilibrium", out2)))
  expect_true(any(grepl("does not establish", out2)))
  expect_equal(cointegrationtools:::adjustment_text(-1.5), "overshoots")
  expect_equal(cointegrationtools:::adjustment_text(-2.5), "overshoots by more than the gap")
  expect_equal(cointegrationtools:::adjustment_text(-0.3), "towards equilibrium")
})

test_that("N01: the Gregory-Hansen grid of break dates and the trim", {
  set.seed(2)
  d <- data.frame(t = 1:99, x = cumsum(rnorm(99)), w = cumsum(rnorm(99)))
  d$y <- d$x + d$w + rnorm(99)
  expect_error(gh_test(y ~ x + w, d, trim = 0.499, lags = 0, time = "t"), "break dates")
  g <- gh_test(y ~ x + w, d, trim = 0.25, lags = 0, time = "t")
  expect_match(g$warnings, "trim = 0.15", all = FALSE)
  expect_equal(range(g$path$tb), c(25, 74))
  g15 <- gh_test(y ~ x + w, d, lags = 0, time = "t")
  expect_false(any(grepl("trim = 0.15", g15$warnings)))
})

test_that("N02: an exact fit at a candidate date is dropped and reported", {
  set.seed(3)
  x <- cumsum(rnorm(100))
  d <- data.frame(t = 1:100, x = x, y = x + 2 * x * (1:100 > 50))
  g <- gh_test(y ~ x, d, model = "C/S", lags = 0, time = "t")
  expect_false(50 %in% g$path$tb)
  expect_match(g$warnings, "fits exactly", all = FALSE)
  expect_equal(g$dropped$tb, 50)
  # exact everywhere: no date left
  d$y <- 2 + 3 * d$x
  expect_error(gh_test(y ~ x, d, model = "C", lags = 0, time = "t"), "exactly")
})

test_that("N05: single-candidate searches and lag checks", {
  d <- simulate_coint(120, seed = 4)
  a <- ecm_test(y ~ x, d, max_p = 0)
  b <- ecm_test(y ~ x, d, p = 0)
  expect_equal(a$p, 0)
  expect_equal(a$statistic, b$statistic)
  expect_error(gh_test(y ~ x, d, lags = 1, max_lags = 3), "not both")
  expect_error(gh_test(y ~ x, d, lags = 1.5), "whole number")
  expect_error(gh_test(y ~ x, d, max_lags = 200), "too large")
  expect_error(gh_test(y ~ x, d, max_lags = 200, criterion = "MAIC"), "too large")
  expect_error(coint_weak_exogeneity_test(coint_reg(y ~ x, d), lags = 60), "Too few")
})

test_that("M03 / L01: lower and upper censoring and exact knots", {
  set.seed(3)
  n <- 100
  x <- cumsum(rnorm(n))
  d <- data.frame(t = 1:n, x = x, y = x + 1.08^(1:n))
  r <- eg_test(y ~ x, d, time = "t", lags = 0, alpha = 0.9999)
  expect_equal(r$p_censored, "above")
  expect_true(is.na(r$reject_null))
  expect_output(print(r), "> 0.999")
  expect_output(print(r), "above 0.999")
  expect_false(eg_test(y ~ x, d, time = "t", lags = 0)$reject_null)
  rs <- cointegrationtools:::eg_rs[["2"]][["c"]]
  cv <- cointegrationtools:::rs_critical_values(rs, 100, 1)
  inf <- cointegrationtools:::rs_inference(rs, cv[["0.05"]], 100, 1, alpha = 0.05)
  expect_equal(inf$p, 0.05)
  expect_equal(inf$censored, "none")
  expect_false(inf$reject)
  # a statistic just below the knot is a different number with p < 0.05
  inf2 <- cointegrationtools:::rs_inference(rs, cv[["0.05"]] - 1e-9, 100, 1, alpha = 0.05)
  expect_lt(inf2$p, 0.05)
  expect_true(inf2$reject)
  low <- cointegrationtools:::rs_inference(rs, -50, 100, 1, alpha = 0.001)
  expect_equal(low$censored, "below")
  expect_true(is.na(low$reject))
  expect_true(cointegrationtools:::rs_inference(rs, -50, 100, 1, alpha = 0.01)$reject)
})

test_that("H01: small but real equilibrium errors are tested, exact fits are not", {
  set.seed(5)
  n <- 200
  x <- cumsum(rnorm(n))
  u <- as.numeric(arima.sim(list(ar = 0.5), n))
  for (s in c(1e-3, 1, 1e4)) {
    d <- data.frame(t = 1:n, x = s * x, y = s * (2 + 3 * x + 1e-10 * u))
    expect_no_error(eg_test(y ~ x, d, time = "t"))
    expect_no_error(po_test(y ~ x, d, time = "t"))
    d$y <- s * (2 + 3 * x)
    expect_error(eg_test(y ~ x, d, time = "t"), "exactly")
    expect_error(po_test(y ~ x, d, time = "t"), "exactly")
  }
})

test_that("M04: 'trend' is a regressor name unless the model has a trend", {
  d <- simulate_coint(100, seed = 6)
  d2 <- transform(d, trend = x)
  expect_no_error(coint_reg(y ~ trend, d2, trend = "n"))
  expect_no_error(coint_reg(y ~ trend, d2, trend = "c"))
  expect_error(coint_reg(y ~ trend, d2, trend = "ct"), "rename")
})

test_that("M05: break settings of simulate_coint() are checked", {
  expect_error(simulate_coint(100, type = "break", beta_post = Inf, seed = 5), "finite")
  expect_error(simulate_coint(100, type = "break", break_frac = NA, seed = 5), "break_frac")
  expect_error(simulate_coint(100, type = "break", break_frac = c(0.3, 0.6)), "break_frac")
  a <- simulate_coint(100, type = "break", break_frac = 0.4, beta_post = 2, seed = 5)
  expect_equal(a$y[41] - a$z[41], 2 * a$x[41])
})

test_that("N04: malformed Wald restrictions are refused", {
  f <- coint_reg(y ~ x, simulate_coint(150, seed = 7), method = "FM")
  expect_error(coint_wald_test(f, "x=1="), "exactly one")
  expect_error(coint_wald_test(f, "=x=1"), "exactly one")
  expect_error(coint_wald_test(f, "x==1"), "exactly one")
  expect_error(coint_wald_test(f, character(0)), "at least one")
  expect_error(coint_wald_test(f, matrix(numeric(0), 0, 2)), "at least one")
  expect_error(coint_wald_test(f, "1e308*1e308*x=1"), "finite")
  expect_no_error(coint_wald_test(f, "-x/2 = -0.5"))
})
