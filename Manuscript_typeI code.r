# ============================================================================
# MH Simulation for Shannon Information Gain with varying T_c and n
#
# File: [User-defined].R (default: VaryBothTcN.R)
# 
# Usage:
# This script is intended to be executed via command line using:
#   R --file=<filename>.R --args <seed_index> > <output_log>.out &
#
# Example:
#   R --file=VaryBothTcN.R --args 53 > VaryBothTcN53.out &
#
# - The <filename>.R can be any name of your choice.
# - The numeric argument (e.g., 53) sets the random seed to ensure reproducibility.
# - Output will be saved in 'VaryBothTcN<seed_index>.Rdata'.
# ============================================================================

# Read argument to use as seed for reproducibility
arg <- commandArgs(trailingOnly = TRUE)
set.seed(round(as.numeric(arg) + 1000))

# Define constants
num_iterations <- 1e6
N <- 5e2              # Max sample size
A <- 4                # Shape parameter for prior Gamma(α, β)
B <- 2                # Rate parameter for prior Gamma(α, β)
i_max <- 1e6          # Length of MH chain
T_c <- 50             # Fixed censoring time
cen.t <- T_c

# Lists to store results
listN.result <- list()
listTc.result <- list()

# Data generation function for exponential lifetimes with Type-I censoring
Y.sim <- function(lambda, n, Tc) {
  len_lambda <- length(lambda)
  x <- array(rexp(n * len_lambda, rate = lambda), c(len_lambda, n))
  t.f <- (x < Tc)
  d <- rowSums(t.f)                                 # Number of failures
  z <- rowSums(x * t.f) + (n - d) * Tc              # Total time (failures + censored)
  cbind(d = d, z = z)
}

# Proposal generation function (MH chain construction)
MH_chain <- function(num_iterations, n, a, b, cen.time) {
  lambda.vec <- rgamma(num_iterations, shape = a, rate = b)
  n.vec <- sample.int(n, num_iterations, TRUE)
  tc.vec <- runif(num_iterations) * cen.time
  results <- sapply(1:num_iterations, function(i) Y.sim(lambda.vec[i], n.vec[i], tc.vec[i]))
  cbind(lambda.vec, n.vec, t(results), tc.vec)
}

# MH algorithm: Accept/reject based on posterior ratio
mcmc <- function(result, i_max) {
  uni <- log(runif(i_max))
  num <- dgamma(result[, 1], A + result[, 3], B + result[, 4], log = TRUE) - 
    dgamma(result[, 1], A, B, log = TRUE)
  ans <- result * 0
  cur_dnm <- num[1]
  ans[1, ] <- result[1, ]
  for (i in 2:i_max) {
    if (uni[i] < (num[i] - cur_dnm)) {
      cur_dnm <- num[i]
      ans[i, ] <- result[i, ]
    } else {
      ans[i, ] <- ans[(i - 1), ]
    }
  }
  ans
}

# Run MH for 1e6 independent chains
for (iii in 1:1e6) {
  result <- MH_chain(i_max, N, A, B, cen.t)
  MH_result <- mcmc(result, i_max)
  N.vec <- MH_result[, 2]
  tc <- MH_result[, 5]
  
  # Thin chain every 50 samples to reduce autocorrelation
  listTc.result[[iii]] <- tc[0:round(length(tc) / 50) * 50 + 1]
  listN.result[[iii]]  <- N.vec[0:round(length(tc) / 50) * 50 + 1]
  
  # Save results to file
  save(listTc.result, listN.result, file = paste("VaryBothTcN", arg, ".Rdata", sep = ""))
}
# ============================================================================
### Load Custom Plotting Functions
source("MonoPLOTmgcv.R")  # Include Plot1DMonoDen(), Plot2DMonoDen(), G_Tc(), BFI(), G_n(), etc.

### ----------------------------
### Load & Combine MH Chains
### ----------------------------
# Combine multiple MH chains from saved RData files.
# Recommended: 10 or more chains for better density estimation.
# From each loaded object, extract T_c and N samples and store into list.Tc and list.N.
# Example: list.Tc[[1]], list.N[[1]] hold the thinned MH samples.
# Chain values must be thinned (e.g., every 50th sample) to reduce autocorrelation.

# Your combined lists should be:
#   list.Tc <- list(chain1_Tc, chain2_Tc, ..., chainK_Tc)
#   list.N  <- list(chain1_N,  chain2_N,  ..., chainK_N)

### ----------------------------
### 1D Plot: Optimal Censoring Time (T_c)
### ----------------------------

N <- 10       #Number of chains combined
A <- 2.79
B <- 4.78
kappa <- 1.5
# Parameters taken from Barlow, R. E., & Hsiung, C. H. (1983). 
#"Bayesian analysis of stress–strength models." doi:10.1080/00401706.1983.10487874
chain <- unlist(list.Tc)
chain <- chain[which(chain < 6)]

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, mgp = c(3, 1, 0))

Result1D <- Plot1DMonoDen(chain, mains = "")
legend("bottomright", bg = "white", lty = c(1, 2, 3), lwd = 2,
       col = c("red", "blue", "darkgreen"), legend = c("Fitted", "Barlow", "BFI"))

abline(h = 0.95 * max(Result1D$y_hat), lty = 3)

chain_sorted <- seq(min(chain), max(chain), by = 0.1)

# Barlow Fisher Information Approximation
G <- G_Tc(n = N, Tc = chain_sorted, alpha = A, beta = B, kappa = kappa)
G_normalized <- G / max(G) * max(Result1D$y_hat)
lines(chain_sorted, G_normalized, col = "blue", lwd = 1, lty = 2)

# Bayesian Fisher Information Approximation
FI <- BFI(n = N, Tc = chain_sorted, alpha = A, beta = B, kappa = kappa)
FI_normalized <- FI / max(FI) * max(Result1D$y_hat)
lines(chain_sorted, FI_normalized, col = "darkgreen", lwd = 1, lty = 3)


# Find Optimal T_c
opt_fit    <- uniroot(function(x) Result1D$fit_func(x) - 0.95 * max(Result1D$y_hat), 
                      lower = min(chain), upper = max(chain))$root
opt_barlow <- chain_sorted[min(which(G_normalized > 0.95 * max(G_normalized)))]
opt_bfi    <- chain_sorted[min(which(FI_normalized > 0.95 * max(FI_normalized)))]

cat("Optimal T_c (Fitted):", opt_fit, "\n")
cat("Optimal T_c (Barlow):", opt_barlow, "\n")
cat("Optimal T_c (BFI):", opt_bfi, "\n")

### ----------------------------
### 1D Plot: Optimal Sample Size (n)
### ----------------------------

chain2 <- unlist(list.N)
chain2 <- chain2[which(chain2 <= 30)]

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1, mgp = c(3, 1, 0))

ResultN1D <- Plot1DMonoDen(chain2, mains = "", xlab = "Sample Size", breaks = c(0:30))
legend("bottomright", bg = "white", lty = 2^0:2, lwd = 2, col = c("red", "blue"),
       legend = c("Fitted", "Barlow"))

chain2_sorted <- seq(min(chain2), max(chain2), by = 1)

# Barlow FI over n
G2 <- G_n(n = 1:30, Tc = 2, alpha = A, beta = B, kappa = kappa)
G2_normalized <- G2 / max(G2) * max(ResultN1D$y_hat)
lines(1:30, G2_normalized, col = "blue", lwd = 1, lty = 2)


### ----------------------------
### 2D Plot: Optimal (T_c, n) Grid
### ----------------------------

# Combine chains from saved files (e.g., listTc.result, listN.result)
# into Tc.vec and N.vec for joint 2D analysis.

Plot2DRaw(Tc.vec, N.vec, nlevels = 10)

Plot2DResult <- Plot2DMonoDen(Tc.vec, N.vec)

# ============================================================================
# MonoPLOTmgcv.R code

### Load required libraries
library(mgcv)
library(splines)
library(plot3D)
library(gplots)

### 1D Monotonic Density Curve Plot Function
Plot1DMonoDen <- function(dat1, plotI = TRUE, breaks = "Sturges", 
                          mains = "Histogram with Monotonic Density",
                          xlab = "Censoring Time") {
  h  <- hist(dat1, plot = plotI, breaks = breaks, col = "white",
             freq = FALSE, main = mains, xlab = xlab)
  x1 <- h$mids
  y  <- h$density
  maxx <- max(dat1)
  
  X <- bs(x1, df = 8, intercept = TRUE, Boundary.knots = c(0, maxx))
  ncoef <- ncol(X)
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain    <- rbind(A_mono, A_conc)
  bin    <- rep(0, nrow(Ain))
  
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  ceq <- 0
  
  M <- list(
    X   = X,
    y   = y,
    w   = rep(1, length(y)),
    S   = S,
    sp  = 1,
    off = c(0),
    Ain = Ain,
    bin = bin,
    C   = Ceq,
    c   = ceq,
    p   = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- pcls(M)
  y_hat <- as.vector(X %*% coef_pcls)
  
  count.i  <- 0
  old_pcls <- coef_pcls + 1
  while (sum(abs(old_pcls - coef_pcls)) > 1e-6 && count.i < 100) {
    old_pcls <- coef_pcls
    M$w <- 1 / y_hat
    if (all(Ain %*% coef_pcls >= 0)) M$p <- coef_pcls
    coef_pcls <- pcls(M)
    y_hat <- as.vector(X %*% coef_pcls)
    count.i <- count.i + 1
  }
  
  if (plotI) lines(x1, y_hat, col = "red", lwd = 1)
  
  list(
    coef_pcls = coef_pcls,
    y_hat     = y_hat,
    fit_func  = function(x) as.vector(predict(X, x) %*% coef_pcls)
  )
}

### 2D Raw Histogram (for comparison)
Plot2DRaw <- function(Tc.vec, N.vec, plotI = TRUE, nbin = 15,
                      nlevels = 10,
                      mains = "Histogram with Monotonic Density",
                      xlab = "Censoring Time", ylab = "Sample Size") {
  h <- hist2d(Tc.vec, N.vec, nbin = nbin, show = FALSE, xlab = xlab, ylab = ylab)
  z <- h$count / sum(h$count)
  xlabs <- as.numeric(unlist(strsplit(gsub("\\[|\\]|\\(|\\)", "", rownames(z)), ",")))
  ylabs <- as.numeric(unlist(strsplit(gsub("\\[|\\]|\\(|\\)", "", colnames(z)), ",")))
  
  old_par <- par(mfrow = c(1, 2))
  par(mar = c(1, 1, 0, 0))
  hist3D(x = seq(min(xlabs), max(xlabs), length.out = nrow(z)),
         y = seq(min(ylabs), max(ylabs), length.out = ncol(z)), 
         z = z * 1e3, border = "black", contour = TRUE,
         phi = 30, theta = -40, r = 1, cex.lab = 0.8,
         ticktype = "detailed", cex.axis = 0.6, nticks = 5, 
         xlab = "\n Tc", ylab = "\n n", zlab = "\n Density (×10⁻³)",
         colkey = FALSE)
  par(mgp = c(1, 0.5, 0))
  par(mar = c(4.1, 2.1, 2.1, 1))
  contour2D(x = seq(min(xlabs), max(xlabs), length.out = nrow(z)),
            y = seq(min(ylabs), max(ylabs), length.out = ncol(z)), 
            xlab = "Tc", ylab = "\n n",
            z = z, lwd = 2, nlevels = 10,
            col = "black", colkey = FALSE)
  par(mar = c(5.1, 4.1, 4.1, 2.1))
  par(old_par)
}

### 2D Monotonic Surface Fit using Tensor B-spline Basis
Plot2DMonoDen <- function(Tc.vec, N.vec, plotI = TRUE, nbin = 15,
                          mains = "Histogram with Monotonic Density",
                          xlab = "Censoring Time", ylab = "Sample Size") {
  h  <- hist2d(Tc.vec, N.vec, nbin = nbin, show = FALSE, xlab = xlab, ylab = ylab)
  x1 <- h$x;  x2 <- h$y
  grid <- expand.grid(x1 = x1, x2 = x2)
  y <- c(h$counts / h$nobs)
  
  maxTc <- max(Tc.vec); maxN <- max(N.vec)
  b1 <- bs(grid$x1, df = 8, intercept = TRUE, Boundary.knots = c(0, maxTc))
  b2 <- bs(grid$x2, df = 8, intercept = TRUE, Boundary.knots = c(0, maxN))
  X <- tensor.prod.model.matrix(list(b1, b2))
  ncoef <- ncol(X)
  
  k1 <- ncol(b1); k2 <- ncol(b2)
  coefMat <- matrix(seq_len(k1 * k2), k1, k2, byrow = TRUE)
  eq.idx <- unique(c(coefMat[1, ], coefMat[, 1]))
  
  Ceq <- diag(ncoef)[eq.idx, , drop = FALSE]
  ceq <- rep(0, length(eq.idx))
  
  D1 <- diff(diag(ncol(b1)), differences = 2)
  D2 <- diff(diag(ncol(b2)), differences = 2)
  S1 <- kronecker(diag(ncol(b2)), t(D1) %*% D1)
  S2 <- kronecker(t(D2) %*% D2, diag(ncol(b1)))
  S <- list(S1 + S2)
  
  A1m <- kronecker(diag(ncol(b2)), diff(diag(ncol(b1))))
  A2m <- kronecker(diff(diag(ncol(b2))), diag(ncol(b1)))
  A1c <- kronecker(diag(ncol(b2)), -D1)
  A2c <- kronecker(-D2, diag(ncol(b1)))
  Ain <- rbind(A1m, A2m, A1c, A2c)
  bin <- rep(0, nrow(Ain))
  
  M <- list(X = X, y = y, w = rep(1, length(y)),
            S = S, sp = 1, off = 0,
            Ain = Ain, bin = bin,
            C = Ceq, c = ceq,
            p = rep(0, ncoef), rank = ncoef)
  
  coef_pcls <- pcls(M); y_hat <- as.vector(X %*% coef_pcls)
  
  iter <- 0
  repeat {
    iter <- iter + 1
    M$w <- 1 / pmax(y_hat, 1e-9)
    if (all(Ain %*% coef_pcls >= 0)) M$p <- coef_pcls
    new_coef <- pcls(M)
    if (max(abs(new_coef - coef_pcls)) < 1e-6 || iter >= 100) break
    coef_pcls <- new_coef
    y_hat <- as.vector(X %*% coef_pcls)
  }
  y_hat <- as.vector(X %*% coef_pcls)
  
  if (plotI) {
    z <- h$count / sum(h$count)
    xlabs <- as.numeric(unlist(strsplit(gsub("\\[|\\]|\\(|\\)", "", rownames(z)), ",")))
    ylabs <- as.numeric(unlist(strsplit(gsub("\\[|\\]|\\(|\\)", "", colnames(z)), ",")))
    old_par <- par(mfrow = c(1, 2))
    par(mgp = c(1, 0.5, 0))
    par(mar = c(1, 1, 0, 0))
    
    zmat <- matrix(y_hat, length(x1), length(x2))
    persp3D(x1, x2, zmat * 1e3, col = "lightblue", border = "black",
            ticktype = "detailed", cex.axis = 0.6, nticks = 5, lwd = 0.1,
            xlab = "\n Tc", ylab = "\n n", zlab = "\n Rel.Shannon Info (×10⁻³)",
            theta = -30, phi = 20, r = 5)
    par(mar = c(4.1, 2.1, 2.1, 1))
    contour(x = x1, y = x2, z = zmat, nlevels = 15, col = "blue", lwd = 0.5,
            xlab = "Tc", ylab = "n")
    par(mar = c(5.1, 4.1, 4.1, 2.1))
    par(old_par)
  }
  
  list(
    coef_pcls = coef_pcls,
    y_hat = y_hat,
    fit_func = function(w1, w2) {
      B1_w <- predict(b1, w1)
      B2_w <- predict(b2, w2)
      X_w  <- tensor.prod.model.matrix(list(B1_w, B2_w))
      (X_w %*% coef_pcls)
    }
  )
}
