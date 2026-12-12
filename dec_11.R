############################################################
# Numerical illustration:
# Identifiability and stability of the sequential
# quantile estimator for the Gaussian peak model
#
# Diagnostics:
#   1. Smallest singular value of J_T(theta_0)
#   2. Absolute peak-location estimation error
#   3. Euclidean parameter error versus stability bound
#
# Base R only
############################################################

# rm(list = ls())

set.seed(123)

#-----------------------------------------------------------
# 1. Model and simulation parameters
#-----------------------------------------------------------

A0 <- 10
L0 <- 30
S0 <- 8

theta0 <- c(A = A0, L = L0, S = S0)

tau <- 0.50
c_tau <- min(tau, 1 - tau)

Tmax <- 60
Tseq <- 3:Tmax

nrep <- 100

noise_scale <- 0.5

# Compact parameter space and estimation grids
Amin <- 0.01
Amax <- 20

L_grid <- seq(15, 45, by = 0.5)
S_grid <- seq(5, 12, by = 0.5)

#-----------------------------------------------------------
# 2. Gaussian peak model
#-----------------------------------------------------------

peak_model <- function(t, A, L, S) {
  
  A * exp(-((t - L)^2) / S^2)
  
}

#-----------------------------------------------------------
# 3. Laplace errors
#-----------------------------------------------------------

rLaplace <- function(n, scale = 1) {
  
  sign <- sample(c(-1, 1), n, replace = TRUE)
  
  sign * rexp(n, rate = 1 / scale)
  
}

#-----------------------------------------------------------
# 4. Weighted quantile
#-----------------------------------------------------------

weighted_quantile <- function(x, weights, tau) {
  
  ord <- order(x)
  
  x <- x[ord]
  weights <- weights[ord]
  
  cumulative_weights <- cumsum(weights)
  
  index <- which(
    cumulative_weights >= tau * sum(weights)
  )[1]
  
  x[index]
  
}

#-----------------------------------------------------------
# 5. Quantile loss
#-----------------------------------------------------------

rho_tau <- function(u, tau) {
  
  u * (tau - as.numeric(u < 0))
  
}

#-----------------------------------------------------------
# 6. Profile estimation of A, L and S
#-----------------------------------------------------------

estimate_peak <- function(y, t, tau,
                          L_grid, S_grid,
                          Amin, Amax) {
  
  best_loss <- Inf
  
  best_par <- c(A = NA, L = NA, S = NA)
  
  for (L in L_grid) {
    
    for (S in S_grid) {
      
      w <- exp(-((t - L)^2) / S^2)
      
      A_hat <- weighted_quantile(
        x = y / w,
        weights = w,
        tau = tau
      )
      
      A_hat <- max(Amin, min(Amax, A_hat))
      
      fitted <- A_hat * w
      
      loss <- mean(rho_tau(y - fitted, tau))
      
      if (loss < best_loss) {
        
        best_loss <- loss
        
        best_par <- c(
          A = A_hat,
          L = L,
          S = S
        )
        
      }
      
    }
    
  }
  
  list(
    estimate = best_par,
    objective = best_loss
  )
  
}

#-----------------------------------------------------------
# 7. Jacobian matrix
#-----------------------------------------------------------

jacobian_peak <- function(t, theta) {
  
  A <- theta[1]
  L <- theta[2]
  S <- theta[3]
  
  g <- peak_model(t, A, L, S)
  
  J <- cbind(
    A = g / A,
    L = g * 2 * (t - L) / S^2,
    S = g * 2 * (t - L)^2 / S^3
  )
  
  J
  
}

#-----------------------------------------------------------
# 8. Smallest singular value
#-----------------------------------------------------------

smallest_sv <- function(t, theta) {
  
  J <- jacobian_peak(t, theta)
  
  sv <- svd(J, nu = 0, nv = 0)$d
  
  min(sv)
  
}

#-----------------------------------------------------------
# 9. Theoretical Jacobian diagnostics
#-----------------------------------------------------------

sigma_min <- numeric(length(Tseq))

for (i in seq_along(Tseq)) {
  
  T <- Tseq[i]
  
  sigma_min[i] <- smallest_sv(
    t = 1:T,
    theta = theta0
  )
  
}

#-----------------------------------------------------------
# 10. Monte Carlo simulation
#-----------------------------------------------------------

L_estimates <- matrix(
  NA_real_, nrep, length(Tseq)
)

A_estimates <- matrix(
  NA_real_, nrep, length(Tseq)
)

S_estimates <- matrix(
  NA_real_, nrep, length(Tseq)
)

theta_errors <- matrix(
  NA_real_, nrep, length(Tseq)
)

stability_bounds <- matrix(
  NA_real_, nrep, length(Tseq)
)

peak_errors <- matrix(
  NA_real_, nrep, length(Tseq)
)

bound_holds <- matrix(
  FALSE, nrep, length(Tseq)
)

for (r in 1:nrep) {
  
  cat("Replication:", r, "/", nrep, "\n")
  
  t_all <- 1:Tmax
  
  signal <- peak_model(
    t_all, A0, L0, S0
  )
  
  errors <- rLaplace(
    Tmax, scale = noise_scale
  )
  
  observations <- signal + errors
  
  for (i in seq_along(Tseq)) {
    
    T <- Tseq[i]
    
    t <- 1:T
    
    y <- observations[1:T]
    
    e_T <- errors[1:T]
    
    # Sequential estimation
    fit <- estimate_peak(
      y = y,
      t = t,
      tau = tau,
      L_grid = L_grid,
      S_grid = S_grid,
      Amin = Amin,
      Amax = Amax
    )
    
    theta_hat <- fit$estimate
    
    # Store estimates
    A_estimates[r, i] <- theta_hat["A"]
    L_estimates[r, i] <- theta_hat["L"]
    S_estimates[r, i] <- theta_hat["S"]
    
    # Euclidean parameter error
    theta_errors[r, i] <- sqrt(
      sum((theta_hat - theta0)^2)
    )
    
    # Absolute peak-location error
    peak_errors[r, i] <- abs(
      theta_hat["L"] - L0
    )
    
    # Theoretical stability bound
    stability_bounds[r, i] <-
      2 * sum(abs(e_T)) /
      (c_tau * sigma_min[i])
    
    # Check the theoretical inequality
    bound_holds[r, i] <-
      theta_errors[r, i] <=
      stability_bounds[r, i] + 1e-10
    
  }
  
}

#-----------------------------------------------------------
# 11. Monte Carlo summaries
#-----------------------------------------------------------

results <- data.frame(
  
  T = Tseq,
  
  sigma_min = sigma_min,
  
  median_peak_error = apply(
    peak_errors, 2, median
  ),
  
  mean_peak_error = colMeans(
    peak_errors
  ),
  
  median_theta_error = apply(
    theta_errors, 2, median
  ),
  
  mean_theta_error = colMeans(
    theta_errors
  ),
  
  median_bound = apply(
    stability_bounds, 2, median
  ),
  
  mean_bound = colMeans(
    stability_bounds
  ),
  
  bound_coverage = colMeans(
    bound_holds
  )
  
)

print(head(results, 15))

#-----------------------------------------------------------
# 12. Verify the stability inequality
#-----------------------------------------------------------

cat("\n----------------------------------------\n")
cat("Stability inequality verification\n")
cat("----------------------------------------\n")

cat(
  "Overall proportion satisfying the bound:",
  mean(bound_holds), "\n"
)

cat(
  "Number of violations:",
  sum(!bound_holds), "\n"
)


#-----------------------------------------------------------
# 13-15. Three-panel figure: EPS output
#-----------------------------------------------------------

# postscript(
#   file = "sequential_quantile_illustration.eps",
#   width = 12,
#   height = 4.5,
#   horizontal = FALSE,
#   onefile = FALSE,
#   paper = "special",
#   family = "Helvetica"
# )

pdf(
  file = "sequential_quantile_illustration.pdf",
  width = 12,
  height = 4.5,
  family = "Helvetica"
)

par(
  mfrow = c(1, 3),
  mar = c(4.5, 4.5, 3, 1),
  cex = 0.9,
  lwd = 1.5
)

#-----------------------------------------------------------
# Panel 1: Smallest singular value
#-----------------------------------------------------------

plot(
  Tseq,
  sigma_min,
  type = "l",
  lwd = 2,
  xlab = "Observation horizon T",
  ylab = expression(sigma[min](J[T](theta[0]))),
  main = "(a) Jacobian conditioning"
)

abline(
  v = L0,
  lty = 2,
  col = "gray40"
)

#-----------------------------------------------------------
# Panel 2: Peak-location estimation error
#-----------------------------------------------------------

error_10 <- apply(
  peak_errors, 2, quantile, probs = 0.10
)

error_90 <- apply(
  peak_errors, 2, quantile, probs = 0.90
)

plot(
  Tseq,
  results$median_peak_error,
  type = "n",
  ylim = range(c(0, error_90)),
  xlab = "Observation horizon T",
  ylab = expression(abs(hat(L)[T] - L[0])),
  main = "(b) Peak-location error"
)

polygon(
  c(Tseq, rev(Tseq)),
  c(error_10, rev(error_90)),
  col = "gray85",
  border = NA
)

lines(
  Tseq,
  results$median_peak_error,
  lwd = 2
)

lines(
  Tseq,
  results$mean_peak_error,
  lwd = 2,
  lty = 2
)

abline(
  v = L0,
  lty = 2,
  col = "gray40"
)

legend(
  "topright",
  legend = c(
    "Median error",
    "Mean error",
    "10%-90% interval"
  ),
  lty = c(1, 2, NA),
  lwd = c(2, 2, NA),
  fill = c(NA, NA, "gray85"),
  border = NA,
  bty = "n",
  cex = 0.75
)

#-----------------------------------------------------------
# Panel 3: Euclidean error versus stability bound
#-----------------------------------------------------------

median_theta_error <- apply(
  theta_errors, 2, median
)

median_stability_bound <- apply(
  stability_bounds, 2, median
)

positive_values <- c(
  median_theta_error,
  median_stability_bound
)

positive_values <- positive_values[
  positive_values > 0
]

plot(
  Tseq,
  median_theta_error,
  type = "l",
  lwd = 2,
  log = "y",
  ylim = range(positive_values),
  xlab = "Observation horizon T",
  ylab = "Error and theoretical bound",
  main = "(c) Stability inequality"
)

lines(
  Tseq,
  median_stability_bound,
  lwd = 2,
  lty = 2
)

abline(
  v = L0,
  lty = 3,
  col = "gray40"
)

legend(
  "topright",
  legend = c(
    "Median parameter error",
    "Median theoretical bound"
  ),
  lty = c(1, 2),
  lwd = c(2, 2),
  bty = "n",
  cex = 0.75
)

#-----------------------------------------------------------
# Close EPS device
#-----------------------------------------------------------

dev.off()

#-----------------------------------------------------------
# 16. Save results
#-----------------------------------------------------------

write.csv(
  results,
  file = "sequential_quantile_results.csv",
  row.names = FALSE
)

saveRDS(
  list(
    results = results,
    theta_errors = theta_errors,
    stability_bounds = stability_bounds,
    peak_errors = peak_errors,
    sigma_min = sigma_min
  ),
  file = "sequential_quantile_simulation.rds"
)

############################################################
# End of script
############################################################