#------------------------------------------------------------------------------#
# Direct Monte Carlo SIG functions
#------------------------------------------------------------------------------#
# In the manuscript, this part is referred to as the Monte Carlo method.
# The functions below estimate Shannon information gain for the Type-I
# censored exponential lifetime model with Gamma prior.
#
# Main functions:
#   Y.sim_bf()          : simulate Type-I censored data
#   Y.sim_bf_anti()     : simulate Type-I censored data using antithetic uniforms
#   utility()           : direct Monte Carlo SIG estimate
#   utility_anti()      : antithetic Monte Carlo SIG estimate
#   utility.time()      : time-budgeted direct MC estimate
#   utility.time_anti() : time-budgeted antithetic MC estimate
#------------------------------------------------------------------------------#


#------------------------------------------------------------------------------#
# 1. Simulate Type-I censored exponential data
#------------------------------------------------------------------------------#
# For each theta value, this simulates n exponential lifetimes and returns:
#   d = number of observed failures before Tc
#   z = total observed time on test
#     = sum(failure times before Tc) + censored units * Tc
#------------------------------------------------------------------------------#

Y.sim_bf <- function(theta, n, Tc) {
  
  len_theta <- length(theta)
  
  x <- array(
    rexp(n * len_theta, rate = theta),
    c(len_theta, n)
  )
  
  t.f <- x < Tc
  
  d <- rowSums(t.f)
  z <- rowSums(x * t.f) + (n - d) * Tc
  
  cbind(d = d, z = z)
}


#------------------------------------------------------------------------------#
# 2. Antithetic simulation of Type-I censored exponential data
#------------------------------------------------------------------------------#
# This version generates antithetic exponential samples using U and 1 - U.
# It keeps exactly n columns, so it works for both even and odd n.
#------------------------------------------------------------------------------#

Y.sim_bf_anti <- function(theta, n, Tc) {
  
  len_theta <- length(theta)
  n_half <- ceiling(n / 2)
  
  U <- array(
    runif(n_half * len_theta),
    c(len_theta, n_half)
  )
  
  X1 <- -log(U) / theta
  X2 <- -log(1 - U) / theta
  
  x <- cbind(X1, X2)
  
  # Keep exactly n simulated lifetimes.
  x <- x[, 1:n, drop = FALSE]
  
  t.f <- x < Tc
  
  d <- rowSums(t.f)
  z <- rowSums(x * t.f) + (n - d) * Tc
  
  cbind(d = d, z = z)
}


#------------------------------------------------------------------------------#
# 3. Alternative antithetic simulator
#------------------------------------------------------------------------------#
# Kept for compatibility with earlier scripts.
# The main antithetic simulator used in the current scripts is Y.sim_bf_anti().
#------------------------------------------------------------------------------#

Y.sim_bf_anti_new <- function(theta, n, Tc) {
  
  len_theta <- length(theta)
  n_half <- floor(n / 2)
  
  U <- matrix(
    runif(len_theta * n_half),
    nrow = len_theta
  )
  
  X1 <- -log(U) / theta
  X2 <- -log(1 - U) / theta
  
  x <- cbind(X1, X2)
  
  t.f <- x < Tc
  
  d <- rowSums(t.f)
  z <- rowSums(x * t.f) + (n - d) * Tc
  
  cbind(d = d, z = z)
}


#------------------------------------------------------------------------------#
# 4. Direct Monte Carlo SIG estimate
#------------------------------------------------------------------------------#
# Prior:
#   theta ~ Gamma(a, b)
#
# Data:
#   Type-I censored exponential data summarized by (d, z)
#
# Posterior:
#   theta | data ~ Gamma(a + d, b + z)
#
# Utility:
#   log posterior density - log prior density
#------------------------------------------------------------------------------#

utility <- function(num_iterations, n, Tc, a, b) {
  
  # Prior samples
  theta_true <- rgamma(num_iterations, shape = a, rate = b)
  
  # Simulated Type-I censored data
  obs <- Y.sim_bf(theta_true, n, Tc)
  
  # Posterior parameters
  a_post <- a + obs[, "d"]
  b_post <- b + obs[, "z"]
  
  # Posterior samples
  theta_post <- rgamma(num_iterations, shape = a_post, rate = b_post)
  
  # Utility values
  u <- dgamma(theta_post, a_post, b_post, log = TRUE) -
    dgamma(theta_post, a, b, log = TRUE)
  
  # Average utility
  avg_u <- sum(u) / length(u)
  
  return(avg_u)
}


#------------------------------------------------------------------------------#
# 5. Antithetic Monte Carlo SIG estimate
#------------------------------------------------------------------------------#
# This version uses antithetic prior samples to reduce Monte Carlo variability.
#------------------------------------------------------------------------------#

utility_anti <- function(num_iterations, n, Tc, a, b) {
  
  m <- ceiling(num_iterations / 2)
  
  # Antithetic prior samples
  u_theta1 <- runif(m)
  u_theta2 <- runif(m)
  
  theta_11 <- qgamma(u_theta1,     shape = a, rate = b)
  theta_12 <- qgamma(1 - u_theta1, shape = a, rate = b)
  
  theta_22 <- qgamma(u_theta2,     shape = a, rate = b)
  theta_21 <- qgamma(1 - u_theta2, shape = a, rate = b)
  
  # Simulate Type-I censored data
  obs11 <- Y.sim_bf(theta_11, n, Tc)
  obs12 <- Y.sim_bf(theta_12, n, Tc)
  obs21 <- Y.sim_bf(theta_21, n, Tc)
  obs22 <- Y.sim_bf(theta_22, n, Tc)
  
  # Posterior parameters
  a_post_11 <- a + obs11[, "d"]
  b_post_11 <- b + obs11[, "z"]
  
  a_post_12 <- a + obs12[, "d"]
  b_post_12 <- b + obs12[, "z"]
  
  a_post_21 <- a + obs21[, "d"]
  b_post_21 <- b + obs21[, "z"]
  
  a_post_22 <- a + obs22[, "d"]
  b_post_22 <- b + obs22[, "z"]
  
  # Utility values
  u11 <- dgamma(theta_11, a_post_11, b_post_11, log = TRUE) -
    dgamma(theta_11, a, b, log = TRUE)
  
  u12 <- dgamma(theta_12, a_post_12, b_post_12, log = TRUE) -
    dgamma(theta_12, a, b, log = TRUE)
  
  u21 <- dgamma(theta_21, a_post_21, b_post_21, log = TRUE) -
    dgamma(theta_21, a, b, log = TRUE)
  
  u22 <- dgamma(theta_22, a_post_22, b_post_22, log = TRUE) -
    dgamma(theta_22, a, b, log = TRUE)
  
  # Average over paired samples
  avg_u <- sum(u11, u12, u21, u22) / 4
  
  return(avg_u)
}


#------------------------------------------------------------------------------#
# 6. Time-budgeted direct Monte Carlo estimate
#------------------------------------------------------------------------------#
# Repeatedly calls utility() until max.time seconds have elapsed.
# Returns:
#   1. average SIG estimate
#   2. number of repeated batches
#   3. same count, kept for compatibility with earlier scripts
#------------------------------------------------------------------------------#

utility.time <- function(max.time, n, Tc, a, b) {
  
  count_bf <- 0
  num_iterations <- 10
  
  ans_vec <- numeric()
  start_time <- Sys.time()
  
  while (Sys.time() - start_time < max.time) {
    
    ans_vec <- append(
      ans_vec,
      utility(
        num_iterations = num_iterations,
        n = n,
        Tc = Tc,
        a = a,
        b = b
      )
    )
    
    count_bf <- count_bf + 1
  }
  
  c(sum(ans_vec) / length(ans_vec), length(ans_vec), count_bf)
}


#------------------------------------------------------------------------------#
# 7. Time-budgeted antithetic Monte Carlo estimate
#------------------------------------------------------------------------------#
# Repeatedly calls utility_anti() until max.time seconds have elapsed.
# Returns:
#   1. average SIG estimate
#   2. number of repeated batches
#   3. same count, kept for compatibility with earlier scripts
#------------------------------------------------------------------------------#

utility.time_anti <- function(max.time, n, Tc, a, b) {
  
  count_bf <- 0
  num_iterations <- 10
  
  ans_vec <- numeric()
  start_time <- Sys.time()
  
  while (Sys.time() - start_time < max.time) {
    
    ans_vec <- append(
      ans_vec,
      utility_anti(
        num_iterations = num_iterations,
        n = n,
        Tc = Tc,
        a = a,
        b = b
      )
    )
    
    count_bf <- count_bf + 1
  }
  
  c(sum(ans_vec) / length(ans_vec), length(ans_vec), count_bf)
}