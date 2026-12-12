# Verify custom OLS, HC3, CR1, and CR3 formulas against lm() and sandwich.

source("R/functions.R")
stopifnot(requireNamespace("sandwich", quietly = TRUE))

set.seed(901506)
grid <- expand.grid(G = c(10, 20, 50, 100), m = c(20, 100), rho = c(0, 0.1, 0.3))
max_diff <- numeric(nrow(grid))

for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  dat <- generate_data(g$G, g$m, g$rho)
  actual <- infer_risk(dat)

  fit <- lm(y ~ risk + borrower, data = dat)
  beta_hat <- unname(coef(fit)[2])

  # Direct leave-one-cluster-out jackknife via lm() for CR3 verification
  beta_lo <- vapply(seq_len(g$G), function(cl) {
    unname(coef(lm(y ~ risk + borrower, data = dat[dat$region != cl, ]))[2])
  }, numeric(1))
  se_cr3_ref <- sqrt((g$G - 1) / g$G * sum((beta_lo - beta_hat)^2))

  expected_se <- c(
    sqrt(vcov(fit)[2, 2]),
    sqrt(sandwich::vcovHC(fit, type = "HC3")[2, 2]),
    sqrt(sandwich::vcovCL(fit, cluster = dat$region, type = "HC1", cadjust = TRUE)[2, 2]),
    se_cr3_ref
  )

  max_diff[i] <- max(abs(actual$se - expected_se))
  stopifnot(
    max_diff[i] < 1e-10,
    max(abs(actual$estimate - beta_hat)) < 1e-10
  )
}

cat(sprintf(
  "Validation passed across %d scenarios (max abs SE diff = %.2e).\n",
  nrow(grid), max(max_diff)
))
