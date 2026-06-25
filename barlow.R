#------------------------------------------------------------------------------#
# Barlow-Hsiung benchmark SIG calculations
#------------------------------------------------------------------------------#
# This file provides:
#   1. barlow_SIG(): benchmark Shannon information gain calculation
#   2. Benchmark curve for censoring time Tc with fixed n = 20
#   3. Benchmark curve for sample size n with fixed Tc = 2
#   4. Cutoff values used for comparison with MC and APS/MH estimates
#------------------------------------------------------------------------------#


#------------------------------------------------------------------------------#
# 1. Barlow-Hsiung benchmark Shannon information gain
#------------------------------------------------------------------------------#

barlow_SIG <- function(n, Tc, alpha, beta, kappa = 1,
                       rel.tol = 1e-6, abs.tol = 0) {
  
  stopifnot(n >= 1, Tc > 0, alpha > 2, beta > 0, kappa > 0)
  
  #----------------------------- Helper function ------------------------------#
  # D_r(t) term used in the Barlow-Hsiung expression.
  
  D_r <- function(t, r) {
    
    if (r == 0) return(0)
    
    coef <- choose(n, r) / factorial(r - 1)
    
    inner <- vapply(
      0:r,
      function(i) {
        choose(r, i) * (-1)^i *
          pmax(0, t - Tc^kappa * (n - r + i))^(r - 1)
      },
      numeric(length(t))
    )
    
    coef * rowSums(inner)
  }
  
  #-------------------------- Closed-form first terms --------------------------#
  
  term0 <- -alpha * beta^alpha * n * Tc^kappa /
    (beta + n * Tc^kappa)^(alpha + 1)
  
  term1 <- -alpha * beta^alpha /
    (beta + n * Tc^kappa)^alpha *
    log(beta / (beta + n * Tc^kappa))
  
  #----------------------------- Integrand ------------------------------------#
  
  integrand_r <- function(t, r) {
    
    Dr <- D_r(t, r)
    
    core <- beta^alpha *
      exp(lgamma(alpha + r) - lgamma(alpha)) /
      (beta + t)^(alpha + r)
    
    bracket <- r * digamma(alpha + r) -
      t * (alpha + r) / (beta + t) -
      alpha * log(beta / (beta + t)) -
      (lgamma(alpha + r) - lgamma(alpha))
    
    Dr * core * bracket
  }
  
  #-------------------------- Numerical integration ----------------------------#
  # The integrand is zero beyond n * Tc^kappa.
  
  upper <- n * Tc^kappa
  int_sum <- 0
  
  for (r in 1:n) {
    int_sum <- int_sum +
      integrate(
        integrand_r,
        lower = 0,
        upper = upper,
        r = r,
        rel.tol = rel.tol,
        abs.tol = abs.tol
      )$value
  }
  
  term0 + term1 + int_sum
}


#------------------------------------------------------------------------------#
# 2. Barlow-Hsiung benchmark curve for varying Tc
#------------------------------------------------------------------------------#
# Here n is fixed at 20 and Tc varies from 0.1 to 10.

times <- seq(0.1, 10, length.out = 50)

G_barlow <- sapply(
  times,
  function(tc_item) {
    barlow_SIG(
      n = 20,
      Tc = tc_item,
      alpha = 2.79,
      beta = 4.78,
      kappa = 1
    )
  }
)

Gb <- max(G_barlow)

# Scale any curve to the same maximum as the Barlow-Hsiung Tc benchmark.
norm_barlow <- function(a) {
  Gb * a / max(a, na.rm = TRUE)
}

# Information-retention cutoff levels for Tc.
cutoff_90 <- 0.90 * Gb
cutoff_95 <- 0.95 * Gb
cutoff_99 <- 0.99 * Gb

# Barlow-Hsiung benchmark cutoff times.
barlow_Tc_90 <- times[max(which(G_barlow < cutoff_90))]
barlow_Tc_95 <- times[max(which(G_barlow < cutoff_95))]
barlow_Tc_99 <- times[max(which(G_barlow < cutoff_99))]

# Backward-compatible names used in earlier Tc scripts.
barlow_90 <- barlow_Tc_90
barlow_95 <- barlow_Tc_95
barlow_99 <- barlow_Tc_99


#------------------------------------------------------------------------------#
# 3. Barlow-Hsiung benchmark curve for varying n
#------------------------------------------------------------------------------#
# Here Tc is fixed at 2 and n varies from 1 to 50.

N.vec <- seq(1, 50, by = 1)
n_vec <- N.vec

G_barlow_N <- sapply(
  N.vec,
  function(n_item) {
    barlow_SIG(
      n = n_item,
      Tc = 2,
      alpha = 2.79,
      beta = 4.78,
      kappa = 1
    )
  }
)

Gb_N <- max(G_barlow_N)


#------------------------------------------------------------------------------#
# 4. Cutoff function for sample size n
#------------------------------------------------------------------------------#

Cutoff_N <- function(y, x, level) {
  
  ratio <- y / max(y, na.rm = TRUE)
  
  idx <- which(ratio >= level)[1]
  
  if (is.na(idx)) return(NA_real_)
  
  x[idx]
}


#------------------------------------------------------------------------------#
# 5. Barlow-Hsiung benchmark cutoff sample sizes
#------------------------------------------------------------------------------#

barlow_N_80 <- Cutoff_N(G_barlow_N, N.vec, 0.80)
barlow_N_90 <- Cutoff_N(G_barlow_N, N.vec, 0.90)
barlow_N_98 <- Cutoff_N(G_barlow_N, N.vec, 0.98)

# Backward-compatible names used in earlier n scripts.
barlow_80 <- barlow_N_80
barlow_98 <- barlow_N_98