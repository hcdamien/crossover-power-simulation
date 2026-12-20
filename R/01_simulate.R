# 01_simulate.R
# Power of a two-period crossover vs. a parallel-group design
# under varying sample size, within-subject correlation, and carryover.
#
# All data are simulated. No participant data are used.
#
# Run from the repository root:  Rscript R/01_simulate.R

set.seed(20261220)

# ---- Data-generating model -------------------------------------------------
# Y_ij = s_i + delta * trt_ij + lambda * carry_ij + e_ij
#   s_i  ~ N(0, rho)        subject effect
#   e_ij ~ N(0, 1 - rho)    residual
# Total variance is 1, so delta is a standardized effect (Cohen's d) and
# rho is the correlation between a subject's two measurements.
#
# Sequence AB: active in period 1, control in period 2.
#              Period 2 keeps a residual effect lambda = carry_frac * delta.
# Sequence BA: control (waitlist) in period 1, active in period 2.
#
# The outcome is coded so that a positive delta favors the active arm.

simulate_cell <- function(n_total, delta, rho, carry_frac,
                          n_sim = 5000, alpha = 0.05) {
  stopifnot(n_total %% 2 == 0)
  n <- n_total / 2                      # per sequence
  lambda <- carry_frac * delta

  gen <- function(mean1, mean2) {
    s  <- matrix(rnorm(n_sim * n, 0, sqrt(rho)), n_sim, n)
    y1 <- mean1 + s + matrix(rnorm(n_sim * n, 0, sqrt(1 - rho)), n_sim, n)
    y2 <- mean2 + s + matrix(rnorm(n_sim * n, 0, sqrt(1 - rho)), n_sim, n)
    list(y1 = y1, y2 = y2)
  }
  ab <- gen(delta, lambda)              # active, then control + carryover
  ba <- gen(0, delta)                   # control, then active

  # Crossover analysis: two-sample t-test on within-subject period
  # differences (period 1 - period 2) between sequences. Half the difference
  # in means estimates the treatment effect and removes any period effect.
  cross <- two_sample_t(ab$y1 - ab$y2, ba$y1 - ba$y2, alpha)
  cross$est <- cross$est / 2
  cross$se  <- cross$se / 2

  # Parallel analysis: period 1 only, same number of participants.
  # Carryover cannot affect it.
  par <- two_sample_t(ab$y1, ba$y1, alpha)

  summarise <- function(x, design) {
    crit <- qt(1 - alpha / 2, df = 2 * n - 2)
    data.frame(
      design     = design,
      n_total    = n_total,
      delta      = delta,
      rho        = rho,
      carry_frac = carry_frac,
      power      = mean(x$reject),
      mean_est   = mean(x$est),
      bias       = mean(x$est) - delta,
      coverage   = mean(abs(x$est - delta) <= crit * x$se),
      n_sim      = n_sim
    )
  }
  rbind(summarise(cross, "Crossover"), summarise(par, "Parallel"))
}

# Vectorized pooled-variance t-test: each row of a and b is one simulated trial.
two_sample_t <- function(a, b, alpha) {
  n  <- ncol(a)
  ma <- rowMeans(a); mb <- rowMeans(b)
  va <- rowSums((a - ma)^2) / (n - 1)
  vb <- rowSums((b - mb)^2) / (n - 1)
  se <- sqrt((va + vb) / 2 * (2 / n))
  est <- ma - mb
  p <- 2 * pt(-abs(est / se), df = 2 * n - 2)
  list(est = est, se = se, reject = p < alpha)
}

# ---- Simulation grid -------------------------------------------------------
grid <- expand.grid(
  n_total    = seq(20, 60, by = 10),
  delta      = c(0, 0.3, 0.5, 0.8),   # delta = 0 checks the type I error rate
  rho        = c(0.3, 0.6),
  carry_frac = c(0, 0.25, 0.5)
)

results <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  with(grid[i, ], simulate_cell(n_total, delta, rho, carry_frac))
}))

dir.create("results", showWarnings = FALSE)
write.csv(results, "results/power_grid.csv", row.names = FALSE)

# ---- Check against closed-form power (no carryover) ------------------------
# Parallel: two-sample t-test with sd = 1.
# Crossover: equivalent to a two-sample t-test on period differences, whose
# sd is sqrt(2 * (1 - rho)) and whose mean difference is 2 * delta.
check <- subset(results, carry_frac == 0 & delta > 0)
check$analytic <- mapply(function(design, n_total, delta, rho) {
  if (design == "Parallel") {
    power.t.test(n = n_total / 2, delta = delta, sd = 1)$power
  } else {
    power.t.test(n = n_total / 2, delta = 2 * delta,
                 sd = sqrt(2 * (1 - rho)))$power
  }
}, check$design, check$n_total, check$delta, check$rho)
check$diff <- check$power - check$analytic
write.csv(check, "results/analytic_check.csv", row.names = FALSE)

cat("Largest |simulated - analytic| power:",
    round(max(abs(check$diff)), 4), "\n")
cat("Type I error range (delta = 0):",
    paste(round(range(subset(results, delta == 0)$power), 4), collapse = " to "),
    "\n")
