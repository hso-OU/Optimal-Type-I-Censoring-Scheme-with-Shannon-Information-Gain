#------------------------------------------------------------------------------#
# APS/MH functions for Shannon information gain
#------------------------------------------------------------------------------#
# This file contains Metropolis-Hastings samplers used for the APS-based
# estimation of the design distribution induced by Shannon information gain.
#
# Main design settings:
#   1. Varying censoring time Tc with fixed sample size n
#   2. Varying sample size n with fixed censoring time Tc
#   3. Jointly varying (n, Tc)
#
# Important:
# Some functions use global design limits such as tc_min, tc_max, n_min, n_max.
# These should be defined in the calling script before running those functions.
#------------------------------------------------------------------------------#


#------------------------------------------------------------------------------#
# 1. Simulate Type-I censored sufficient statistics
#------------------------------------------------------------------------------#
# For a given exponential rate lambda, sample size n, and censoring time tc,
# this function returns:
#   d = number of observed failures before tc
#   z = total time on test
#------------------------------------------------------------------------------#

Y.sim_mh <- function(lambda, n, tc) {
  
  x <- rexp(n, rate = lambda)
  
  t.f <- x[x < tc]
  
  d <- length(t.f)
  z <- sum(t.f) + (n - d) * tc
  
  list(d = d, z = z)
}


#------------------------------------------------------------------------------#
# 2. Closed-form KL utility
#------------------------------------------------------------------------------#
# Utility:
#   u(d, z) = KL[ Gamma(a + d, b + z) || Gamma(a, b) ]
#
# Shape-rate parametrization is used.
# This nonnegative closed-form utility is used in the APS/MH acceptance ratio.
#------------------------------------------------------------------------------#

u_KL <- function(d, z, a, b) {
  
  a1 <- a + d
  b1 <- b + z
  
  (a1 - a) * digamma(a1) -
    lgamma(a1) + lgamma(a) +
    a * log(b1 / b) +
    a1 * (b / b1 - 1)
}


#------------------------------------------------------------------------------#
# 3. Independence APS/MH sampler for censoring time Tc
#------------------------------------------------------------------------------#
# Proposal:
#   Tc*     ~ Uniform(tc_min, tc_max)
#   lambda* ~ Gamma(a, b)
#   y*      ~ p(y | lambda*, Tc*)
#
# Acceptance probability:
#   alpha = min{1, u(y*, Tc*) / u(y, Tc)}
#------------------------------------------------------------------------------#

gen_tc <- function(num_iterations, n, a, b) {
  
  i_max <- num_iterations
  
  tc <- numeric(i_max)
  yd <- integer(i_max)
  yz <- numeric(i_max)
  
  # Initialize
  tc[1] <- runif(1, min = tc_min, max = tc_max)
  
  lambda0 <- b / a
  temp_y <- Y.sim_mh(lambda0, n, tc[1])
  
  yd[1] <- temp_y$d
  yz[1] <- temp_y$z
  
  count <- 0L
  
  for (i in 2:i_max) {
    
    # Propose design from the design prior
    tc.dash <- runif(1, min = tc_min, max = tc_max)
    
    # Simulate data from the prior predictive distribution
    lambda.dash <- rgamma(1, shape = a, rate = b)
    temp_y1 <- Y.sim_mh(lambda.dash, n, tc.dash)
    
    yd.dash <- temp_y1$d
    yz.dash <- temp_y1$z
    
    # APS acceptance ratio
    u_new <- u_KL(yd.dash, yz.dash, a, b)
    u_cur <- u_KL(yd[i - 1], yz[i - 1], a, b)
    
    alpha <- min(1, u_new / u_cur)
    
    if (runif(1) < alpha) {
      
      tc[i] <- tc.dash
      yd[i] <- yd.dash
      yz[i] <- yz.dash
      
      count <- count + 1L
      
    } else {
      
      tc[i] <- tc[i - 1]
      yd[i] <- yd[i - 1]
      yz[i] <- yz[i - 1]
    }
  }
  
  list(
    tc = tc,
    d = yd,
    z = yz,
    count = count,
    accept_rate = count / (i_max - 1)
  )
}


#------------------------------------------------------------------------------#
# 4. Time-budgeted independence APS/MH sampler for Tc
#------------------------------------------------------------------------------#

gen_tc.time <- function(max.time, n, a, b, batch_iter = 10) {
  
  start_time <- Sys.time()
  
  tc_all <- numeric()
  d_all  <- integer()
  z_all  <- numeric()
  
  accept_total <- 0L
  prop_total   <- 0L
  
  while (Sys.time() - start_time < max.time) {
    
    out <- gen_tc(
      num_iterations = batch_iter,
      n = n,
      a = a,
      b = b
    )
    
    tc_all <- c(tc_all, out$tc)
    d_all  <- c(d_all, out$d)
    z_all  <- c(z_all, out$z)
    
    accept_total <- accept_total + out$count
    prop_total   <- prop_total + (batch_iter - 1L)
  }
  
  list(
    tc = tc_all,
    d = d_all,
    z = z_all,
    batches = prop_total / (batch_iter - 1L),
    total_iter = length(tc_all),
    accept_rate = if (prop_total > 0) accept_total / prop_total else NA_real_
  )
}


#------------------------------------------------------------------------------#
# 5. Random-walk APS/MH sampler for censoring time Tc
#------------------------------------------------------------------------------#
# Random-walk proposal:
#   Tc* = Tc + Normal(0, prop_sd^2)
#
# A wrap-around adjustment keeps Tc inside [tc_min, tc_max].
#------------------------------------------------------------------------------#

gen_tc_rw <- function(num_iterations, n, a, b, prop_sd = 10) {
  
  i_max <- num_iterations
  
  tc <- numeric(i_max)
  yd <- integer(i_max)
  yz <- numeric(i_max)
  
  # Initialize
  tc[1] <- runif(1, min = tc_min, max = tc_max)
  
  lambda0 <- b / a
  temp_y <- Y.sim_mh(lambda0, n, tc[1])
  
  yd[1] <- temp_y$d
  yz[1] <- temp_y$z
  
  count <- 0L
  
  for (i in 2:i_max) {
    
    # Random-walk proposal for Tc
    tc.dash <- tc[i - 1] + rnorm(1, mean = 0, sd = prop_sd)
    
    # Wrap-around adjustment
    range_tc <- tc_max - tc_min
    tc.dash <- ((tc.dash - tc_min) %% range_tc) + tc_min
    
    # Prior predictive simulation under proposed design
    lambda.dash <- rgamma(1, shape = a, rate = b)
    temp_y1 <- Y.sim_mh(lambda.dash, n, tc.dash)
    
    yd.dash <- temp_y1$d
    yz.dash <- temp_y1$z
    
    u_new <- u_KL(yd.dash, yz.dash, a, b)
    u_cur <- u_KL(yd[i - 1], yz[i - 1], a, b)
    
    alpha <- min(1, u_new / u_cur)
    
    if (runif(1) < alpha) {
      
      tc[i] <- tc.dash
      yd[i] <- yd.dash
      yz[i] <- yz.dash
      
      count <- count + 1L
      
    } else {
      
      tc[i] <- tc[i - 1]
      yd[i] <- yd[i - 1]
      yz[i] <- yz[i - 1]
    }
  }
  
  list(
    tc = tc,
    d = yd,
    z = yz,
    count = count,
    accept_rate = count / (i_max - 1)
  )
}


#------------------------------------------------------------------------------#
# 6. Time-budgeted random-walk APS/MH sampler for Tc
#------------------------------------------------------------------------------#
# This version initializes once and runs until run_seconds has elapsed.
# Burn-in and thinning are applied at the end.
#------------------------------------------------------------------------------#

gen_tc_rw_time <- function(run_seconds, n, a, b,
                           tc_min = 0.1, tc_max = 10,
                           prop_sd = 0.75,
                           check_every = 100,
                           burn_prop = 0.10,
                           thin = 1) {
  
  start_time <- Sys.time()
  
  # Storage
  tc_all <- numeric()
  d_all  <- integer()
  z_all  <- numeric()
  
  # Initialize once
  tc_cur <- runif(1, min = tc_min, max = tc_max)
  
  lambda_cur <- rgamma(1, shape = a, rate = b)
  y_cur <- Y.sim_mh(lambda_cur, n, tc_cur)
  
  d_cur <- y_cur$d
  z_cur <- y_cur$z
  u_cur <- u_KL(d_cur, z_cur, a, b)
  
  accept <- 0L
  total  <- 0L
  eps <- 1e-12
  
  repeat {
    
    for (j in seq_len(check_every)) {
      
      # Random-walk proposal for Tc
      tc_new <- tc_cur + rnorm(1, mean = 0, sd = prop_sd)
      
      # Wrap-around adjustment
      range_tc <- tc_max - tc_min
      tc_new <- ((tc_new - tc_min) %% range_tc) + tc_min
      
      # Prior predictive simulation under proposed design
      lambda_new <- rgamma(1, shape = a, rate = b)
      y_new <- Y.sim_mh(lambda_new, n, tc_new)
      
      d_new <- y_new$d
      z_new <- y_new$z
      u_new <- u_KL(d_new, z_new, a, b)
      
      # MH acceptance ratio
      log_alpha <- log(u_new + eps) - log(u_cur + eps)
      
      if (log(runif(1)) < min(0, log_alpha)) {
        
        tc_cur <- tc_new
        d_cur  <- d_new
        z_cur  <- z_new
        u_cur  <- u_new
        
        accept <- accept + 1L
      }
      
      total <- total + 1L
      
      # Store every iteration, including repeated states after rejection
      tc_all <- c(tc_all, tc_cur)
      d_all  <- c(d_all, d_cur)
      z_all  <- c(z_all, z_cur)
    }
    
    if (as.numeric(difftime(Sys.time(), start_time, units = "secs")) >= run_seconds) {
      break
    }
  }
  
  # Burn-in and thinning
  burn <- floor(burn_prop * length(tc_all))
  
  if (burn > 0) {
    keep_index <- seq(burn + 1, length(tc_all), by = thin)
  } else {
    keep_index <- seq(1, length(tc_all), by = thin)
  }
  
  list(
    tc = tc_all[keep_index],
    d  = d_all[keep_index],
    z  = z_all[keep_index],
    tc_raw = tc_all,
    d_raw  = d_all,
    z_raw  = z_all,
    total_iter = total,
    kept_iter = length(keep_index),
    accept_rate = accept / total,
    elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
    settings = list(
      run_seconds = run_seconds,
      tc_min = tc_min,
      tc_max = tc_max,
      prop_sd = prop_sd,
      burn_prop = burn_prop,
      thin = thin
    )
  )
}


#------------------------------------------------------------------------------#
# 7. Independence APS/MH sampler for sample size n
#------------------------------------------------------------------------------#

gen_N <- function(num_iterations, tc, a, b) {
  
  i_max <- num_iterations
  
  n  <- numeric(i_max)
  yd <- integer(i_max)
  yz <- numeric(i_max)
  
  # Initialize
  n[1] <- sample(1:n_max, 1, replace = TRUE)
  
  lambda0 <- b / a
  temp_y <- Y.sim_mh(lambda0, n[1], tc)
  
  yd[1] <- temp_y$d
  yz[1] <- temp_y$z
  
  count <- 0L
  
  for (i in 2:i_max) {
    
    # Propose design from the design prior
    n.dash <- sample(1:n_max, 1, replace = TRUE)
    
    # Prior predictive simulation under proposed design
    lambda.dash <- rgamma(1, shape = a, rate = b)
    temp_y1 <- Y.sim_mh(lambda.dash, n.dash, tc)
    
    yd.dash <- temp_y1$d
    yz.dash <- temp_y1$z
    
    # APS acceptance ratio
    u_new <- u_KL(yd.dash, yz.dash, a, b)
    u_cur <- u_KL(yd[i - 1], yz[i - 1], a, b)
    
    alpha <- min(1, u_new / u_cur)
    
    if (runif(1) < alpha) {
      
      n[i] <- n.dash
      yd[i] <- yd.dash
      yz[i] <- yz.dash
      
      count <- count + 1L
      
    } else {
      
      n[i] <- n[i - 1]
      yd[i] <- yd[i - 1]
      yz[i] <- yz[i - 1]
    }
  }
  
  list(
    n = n,
    d = yd,
    z = yz,
    count = count,
    accept_rate = count / (i_max - 1)
  )
}


#------------------------------------------------------------------------------#
# 8. Time-budgeted independence APS/MH sampler for sample size n
#------------------------------------------------------------------------------#

gen_N.time <- function(max.time, tc, a, b, batch_iter = 500) {
  
  start_time <- Sys.time()
  
  n_all <- numeric()
  d_all <- integer()
  z_all <- numeric()
  
  accept_total <- 0L
  prop_total   <- 0L
  
  while (Sys.time() - start_time < max.time) {
    
    out <- gen_N(
      num_iterations = batch_iter,
      tc = tc,
      a = a,
      b = b
    )
    
    n_all <- c(n_all, out$n)
    d_all <- c(d_all, out$d)
    z_all <- c(z_all, out$z)
    
    accept_total <- accept_total + out$count
    prop_total   <- prop_total + (batch_iter - 1L)
  }
  
  list(
    n = n_all,
    d = d_all,
    z = z_all,
    batches = prop_total / (batch_iter - 1L),
    total_iter = length(n_all),
    accept_rate = if (prop_total > 0) accept_total / prop_total else NA_real_
  )
}


#------------------------------------------------------------------------------#
# 9. Random-walk APS/MH sampler for sample size n
#------------------------------------------------------------------------------#
# Discrete random-walk proposal:
#   n* = n + step
# where step is generated from a centered binomial proposal.
#
# A wrap-around adjustment keeps n inside [n_min, n_max].
#------------------------------------------------------------------------------#

gen_N_rw <- function(num_iterations, tc, a, b,
                     n_min = 1,
                     n_max = 50,
                     m_prop = 10) {
  
  i_max <- num_iterations
  
  n  <- integer(i_max)
  yd <- integer(i_max)
  yz <- numeric(i_max)
  u  <- numeric(i_max)
  
  # Initialize
  n[1] <- sample(n_min:n_max, 1)
  
  lambda0 <- rgamma(1, shape = a, rate = b)
  temp_y <- Y.sim_mh(lambda0, n[1], tc)
  
  yd[1] <- temp_y$d
  yz[1] <- temp_y$z
  u[1]  <- u_KL(yd[1], yz[1], a, b)
  
  count <- 0L
  eps <- 1e-12
  
  for (i in 2:i_max) {
    
    # Discrete random-walk proposal for n
    step <- rbinom(1, size = m_prop, prob = 0.5) - m_prop / 2
    n.dash <- n[i - 1] + step
    
    # Wrap-around adjustment
    range_n <- n_max - n_min + 1
    n.dash <- ((n.dash - n_min) %% range_n) + n_min
    n.dash <- as.integer(n.dash)
    
    # Prior predictive simulation under proposed design
    lambda.dash <- rgamma(1, shape = a, rate = b)
    temp_y1 <- Y.sim_mh(lambda.dash, n.dash, tc)
    
    yd.dash <- temp_y1$d
    yz.dash <- temp_y1$z
    
    u_new <- u_KL(yd.dash, yz.dash, a, b)
    u_cur <- u[i - 1]
    
    # MH acceptance ratio
    log_alpha <- log(u_new + eps) - log(u_cur + eps)
    
    if (log(runif(1)) < min(0, log_alpha)) {
      
      n[i]  <- n.dash
      yd[i] <- yd.dash
      yz[i] <- yz.dash
      u[i]  <- u_new
      
      count <- count + 1L
      
    } else {
      
      n[i]  <- n[i - 1]
      yd[i] <- yd[i - 1]
      yz[i] <- yz[i - 1]
      u[i]  <- u[i - 1]
    }
  }
  
  list(
    n = n,
    d = yd,
    z = yz,
    u = u,
    count = count,
    accept_rate = count / (i_max - 1)
  )
}


#------------------------------------------------------------------------------#
# 10. Time-budgeted random-walk APS/MH sampler for sample size n
#------------------------------------------------------------------------------#

gen_N_rw_time <- function(run_seconds, tc, a, b,
                          n_min = 1,
                          n_max = 50,
                          m_prop = 10,
                          check_every = 100,
                          burn_prop = 0.10,
                          thin = 1) {
  
  start_time <- Sys.time()
  
  # Storage
  n_all <- integer()
  d_all <- integer()
  z_all <- numeric()
  
  # Initialize once
  n_cur <- sample(n_min:n_max, 1)
  
  lambda_cur <- rgamma(1, shape = a, rate = b)
  y_cur <- Y.sim_mh(lambda_cur, n_cur, tc)
  
  d_cur <- y_cur$d
  z_cur <- y_cur$z
  u_cur <- u_KL(d_cur, z_cur, a, b)
  
  accept <- 0L
  total  <- 0L
  eps <- 1e-12
  
  repeat {
    
    for (j in seq_len(check_every)) {
      
      # Discrete random-walk proposal for n
      step <- rbinom(1, size = m_prop, prob = 0.5) - m_prop / 2
      n_new <- n_cur + step
      
      # Wrap-around adjustment
      range_n <- n_max - n_min + 1
      n_new <- ((n_new - n_min) %% range_n) + n_min
      n_new <- as.integer(n_new)
      
      # Prior predictive simulation under proposed design
      lambda_new <- rgamma(1, shape = a, rate = b)
      y_new <- Y.sim_mh(lambda_new, n_new, tc)
      
      d_new <- y_new$d
      z_new <- y_new$z
      u_new <- u_KL(d_new, z_new, a, b)
      
      # MH acceptance ratio
      log_alpha <- log(u_new + eps) - log(u_cur + eps)
      
      if (log(runif(1)) < min(0, log_alpha)) {
        
        n_cur <- n_new
        d_cur <- d_new
        z_cur <- z_new
        u_cur <- u_new
        
        accept <- accept + 1L
      }
      
      total <- total + 1L
      
      # Store every iteration, including repeated states after rejection
      n_all <- c(n_all, n_cur)
      d_all <- c(d_all, d_cur)
      z_all <- c(z_all, z_cur)
    }
    
    if (as.numeric(difftime(Sys.time(), start_time, units = "secs")) >= run_seconds) {
      break
    }
  }
  
  # Burn-in and thinning
  burn <- floor(burn_prop * length(n_all))
  
  if (burn > 0) {
    keep_index <- seq(burn + 1, length(n_all), by = thin)
  } else {
    keep_index <- seq(1, length(n_all), by = thin)
  }
  
  list(
    n = n_all[keep_index],
    d = d_all[keep_index],
    z = z_all[keep_index],
    n_raw = n_all,
    d_raw = d_all,
    z_raw = z_all,
    total_iter = total,
    kept_iter = length(keep_index),
    accept_rate = accept / total,
    elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
    settings = list(
      run_seconds = run_seconds,
      tc = tc,
      n_min = n_min,
      n_max = n_max,
      m_prop = m_prop,
      burn_prop = burn_prop,
      thin = thin
    )
  )
}


#------------------------------------------------------------------------------#
# 11. Independence APS/MH sampler for joint design (n, Tc)
#------------------------------------------------------------------------------#

gen_NTc <- function(num_iterations, a, b) {
  
  i_max <- num_iterations
  
  tc <- numeric(i_max)
  n  <- numeric(i_max)
  yd <- integer(i_max)
  yz <- numeric(i_max)
  
  # Initialize
  n[1]  <- sample(1:n_max, 1, replace = TRUE)
  tc[1] <- runif(1, min = tc_min, max = tc_max)
  
  lambda0 <- b / a
  temp_y <- Y.sim_mh(lambda0, n[1], tc[1])
  
  yd[1] <- temp_y$d
  yz[1] <- temp_y$z
  
  count <- 0L
  
  for (i in 2:i_max) {
    
    # Propose joint design from the design prior
    n.dash  <- sample(1:n_max, 1, replace = TRUE)
    tc.dash <- runif(1, min = tc_min, max = tc_max)
    
    # Prior predictive simulation under proposed design
    lambda.dash <- rgamma(1, shape = a, rate = b)
    temp_y1 <- Y.sim_mh(lambda.dash, n.dash, tc.dash)
    
    yd.dash <- temp_y1$d
    yz.dash <- temp_y1$z
    
    # APS acceptance ratio
    u_new <- u_KL(yd.dash, yz.dash, a, b)
    u_cur <- u_KL(yd[i - 1], yz[i - 1], a, b)
    
    alpha <- min(1, u_new / u_cur)
    
    if (runif(1) < alpha) {
      
      n[i]  <- n.dash
      tc[i] <- tc.dash
      yd[i] <- yd.dash
      yz[i] <- yz.dash
      
      count <- count + 1L
      
    } else {
      
      n[i]  <- n[i - 1]
      tc[i] <- tc[i - 1]
      yd[i] <- yd[i - 1]
      yz[i] <- yz[i - 1]
    }
  }
  
  list(
    n = n,
    tc = tc,
    d = yd,
    z = yz,
    count = count,
    accept_rate = count / (i_max - 1)
  )
}


#------------------------------------------------------------------------------#
# 12. Random-walk APS/MH sampler for joint design (n, Tc)
#------------------------------------------------------------------------------#
# Joint proposal:
#   n*  = n + discrete centered-binomial step
#   Tc* = Tc + Normal(0, prop_sd^2)
#
# Both proposals use wrap-around adjustment to remain inside the design space.
#------------------------------------------------------------------------------#

gen_NTc_rw <- function(num_iterations, a, b, m_prop = 10, prop_sd = 10) {
  
  i_max <- num_iterations
  
  tc <- numeric(i_max)
  n  <- integer(i_max)
  yd <- integer(i_max)
  yz <- numeric(i_max)
  u  <- numeric(i_max)
  
  # Initialize
  n[1]  <- sample(n_min:n_max, 1)
  tc[1] <- runif(1, min = tc_min, max = tc_max)
  
  lambda0 <- rgamma(1, shape = a, rate = b)
  temp_y <- Y.sim_mh(lambda0, n[1], tc[1])
  
  yd[1] <- temp_y$d
  yz[1] <- temp_y$z
  u[1]  <- u_KL(yd[1], yz[1], a, b)
  
  count <- 0L
  eps <- 1e-12
  
  for (i in 2:i_max) {
    
    # Random-walk proposal for n
    step_n <- rbinom(1, size = m_prop, prob = 0.5) - m_prop / 2
    n.dash <- n[i - 1] + step_n
    
    # Wrap-around adjustment for n
    range_n <- n_max - n_min + 1
    n.dash <- ((n.dash - n_min) %% range_n) + n_min
    n.dash <- as.integer(n.dash)
    
    # Random-walk proposal for Tc
    tc.dash <- tc[i - 1] + rnorm(1, mean = 0, sd = prop_sd)
    
    # Wrap-around adjustment for Tc
    range_tc <- tc_max - tc_min
    tc.dash <- ((tc.dash - tc_min) %% range_tc) + tc_min
    
    # Prior predictive simulation under proposed design
    lambda.dash <- rgamma(1, shape = a, rate = b)
    temp_y1 <- Y.sim_mh(lambda.dash, n.dash, tc.dash)
    
    yd.dash <- temp_y1$d
    yz.dash <- temp_y1$z
    
    u_new <- u_KL(yd.dash, yz.dash, a, b)
    u_cur <- u[i - 1]
    
    # MH acceptance ratio
    log_alpha <- log(u_new + eps) - log(u_cur + eps)
    
    if (log(runif(1)) < min(0, log_alpha)) {
      
      n[i]  <- n.dash
      tc[i] <- tc.dash
      yd[i] <- yd.dash
      yz[i] <- yz.dash
      u[i]  <- u_new
      
      count <- count + 1L
      
    } else {
      
      n[i]  <- n[i - 1]
      tc[i] <- tc[i - 1]
      yd[i] <- yd[i - 1]
      yz[i] <- yz[i - 1]
      u[i]  <- u[i - 1]
    }
  }
  
  list(
    n = n,
    tc = tc,
    d = yd,
    z = yz,
    u = u,
    accept_rate = count / (i_max - 1)
  )
}