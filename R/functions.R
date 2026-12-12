# Data-generating process and inference helpers for the regional dependence simulation.

generate_data <- function(G, m, rho) {
  stopifnot(G >= 4, m >= 2, rho >= 0, rho < 1)
  region <- rep(seq_len(G), each = m)
  risk <- rnorm(G)[region]
  borrower <- rnorm(G * m)
  shock <- rnorm(G)[region]
  error <- sqrt(rho) * shock + sqrt(1 - rho) * rnorm(G * m)
  data.frame(
    y = 1 + 0 * risk + 0.5 * borrower + error,
    risk = risk,
    borrower = borrower,
    region = region
  )
}

# Leave-one-cluster-out slope estimates for CR3 (cluster jackknife / CV3).
# Uses cluster-level cross-product sums to solve the G 3x3 normal equations
# without refitting lm() G times.
jackknife_risk_coef <- function(X, y, region, XtX, Xty) {
  x2 <- X[, 2]
  x3 <- X[, 3]
  sums <- rowsum(
    cbind(1, x2, x3, x2^2, x2 * x3, x3^2, y, x2 * y, x3 * y),
    region,
    reorder = FALSE
  )

  a <- XtX[1, 1] - sums[, 1]
  b <- XtX[1, 2] - sums[, 2]
  c <- XtX[1, 3] - sums[, 3]
  d <- XtX[2, 2] - sums[, 4]
  e <- XtX[2, 3] - sums[, 5]
  f <- XtX[3, 3] - sums[, 6]

  r1 <- Xty[1] - sums[, 7]
  r2 <- Xty[2] - sums[, 8]
  r3 <- Xty[3] - sums[, 9]

  det_A <- a * (d * f - e^2) - b * (b * f - c * e) + c * (b * e - c * d)
  ((c * e - b * f) * r1 + (a * f - c^2) * r2 + (b * c - a * e) * r3) / det_A
}

# Fit OLS and compute four inference procedures for the regional risk slope:
# OLS (homoskedastic), HC3, CR1 (Stata/sandwich default), and CR3 (cluster jackknife).
infer_risk <- function(dat) {
  X <- cbind(1, dat$risk, dat$borrower)
  y <- dat$y
  n <- nrow(X)
  k <- ncol(X)
  G <- length(unique(dat$region))

  XtX <- crossprod(X)
  Xty <- drop(crossprod(X, y))
  bread <- chol2inv(chol(XtX))
  beta <- drop(bread %*% Xty)
  e <- y - drop(X %*% beta)
  estimate <- beta[2]

  # Influence weights for the regional-risk coefficient
  h <- rowSums((X %*% bread) * X)
  a_w <- drop(X %*% bread[, 2])
  cluster_score <- rowsum(a_w * e, dat$region, reorder = FALSE)

  # Leave-one-cluster-out jackknife variance (CV3 / CR3)
  beta_lo <- jackknife_risk_coef(X, y, dat$region, XtX, Xty)
  v_cr3 <- (G - 1) / G * sum((beta_lo - estimate)^2)

  v <- c(
    sum(e^2) / (n - k) * bread[2, 2],
    sum((a_w * e / (1 - h))^2),
    G / (G - 1) * (n - 1) / (n - k) * sum(cluster_score^2),
    v_cr3
  )
  se <- sqrt(v)
  df <- c(n - k, n - k, G - 1, G - 1)
  crit <- qt(0.975, df)

  data.frame(
    method = c("OLS", "HC3", "CR1", "CR3"),
    estimate = estimate,
    se = se,
    df = df,
    reject = abs(estimate / se) > crit,
    width = 2 * crit * se
  )
}

# Summarize Monte Carlo replications for one (G, m, rho, method) cell.
summarize_cell <- function(d) {
  B <- nrow(d)
  p <- mean(d$reject)
  z <- qnorm(0.975)
  center <- (p + z^2 / (2 * B)) / (1 + z^2 / B)
  half <- z * sqrt(p * (1 - p) / B + z^2 / (4 * B^2)) / (1 + z^2 / B)
  emp_sd <- sd(d$estimate)
  avg_se <- mean(d$se)

  data.frame(
    G = d$G[1],
    m = d$m[1],
    rho = d$rho[1],
    n = d$G[1] * d$m[1],
    method = d$method[1],
    B = B,
    rejection = p,
    rejection_mcse = sqrt(p * (1 - p) / B),
    rejection_lo = center - half,
    rejection_hi = center + half,
    coverage = 1 - p,
    mean_width = mean(d$width),
    width_mcse = sd(d$width) / sqrt(B),
    bias = mean(d$estimate),
    bias_mcse = emp_sd / sqrt(B),
    empirical_sd = emp_sd,
    mean_se = avg_se,
    se_sd_ratio = avg_se / emp_sd
  )
}
