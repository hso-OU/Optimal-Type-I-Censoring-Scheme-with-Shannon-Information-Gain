#------------------------------------------------------------------------------#
# Monotone smoothing and plotting functions for SIG examples
#------------------------------------------------------------------------------#
# This file contains functions used to smooth and plot one-dimensional and
# two-dimensional Shannon information gain curves/surfaces.
#
# Main functions:
#   Plot1DMonoDen()       : 1D monotone density fit for Tc APS/MH samples
#   fit_function()        : 1D monotone density fit returning histogram-grid values
#   fit_function_new()    : robust 1D monotone density fit on a fixed grid
#   Plot2DRaw()           : raw 2D APS/MH histogram surface/contour plot
#   Plot2DMonoDen()       : 2D monotone density fit for APS/MH samples
#   Plot2DMonoDen_SD()    : robust 2D monotone density fit for APS/MH samples
#   Plot2DRawSIG()        : raw 2D direct-MC SIG ratio surface/contour
#   Smooth_Curve_1D()     : monotone-concave smoothing of a 1D SIG curve
#   Smooth_Curve_1D_new() : 1D SIG smoothing with optional zero boundary
#   Plot2DSmoothSIG()     : smooth 2D direct-MC SIG ratio surface/contour
#   Plot1DMonoDen_N()     : 1D monotone density fit for N APS/MH samples
#   Plot1DMonoDen_N_new() : robust discrete-N monotone density fit
#------------------------------------------------------------------------------#

#------------------------------- Load Packages --------------------------------#

library(mgcv)
library(splines)
library(plot3D)
library(gplots)


#------------------------------------------------------------------------------#
# 1. One-dimensional monotone density fit for censoring time Tc
#------------------------------------------------------------------------------#

Plot1DMonoDen <- function(dat1, plotI = TRUE, breaks = "Sturges",
                          mains = " ",
                          xlab = expression("Censoring time " * T[c]),
                          ylab = "Relative information",
                          xlim = c(0, 10),
                          ylim = c(0, 0.13)) {
  
  # Histogram estimate of the APS/MH sampled design distribution.
  h <- hist(
    dat1,
    plot = plotI,
    breaks = breaks,
    col = "white",
    freq = FALSE,
    main = mains,
    xlab = xlab,
    ylab = ylab,
    xlim = xlim,
    ylim = ylim
  )
  
  x1 <- h$mids
  y  <- h$density
  maxx <- max(dat1, na.rm = TRUE)
  
  # B-spline basis.
  X <- bs(x1, df = 8, intercept = TRUE, Boundary.knots = c(0, maxx))
  ncoef <- ncol(X)
  
  # Smoothness penalty.
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  # Monotonicity and concavity constraints.
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  # Boundary constraint f(0) = 0.
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  ceq <- 0
  
  # PCLS problem.
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = c(0),
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  # Iteratively reweighted fit.
  coef_pcls <- pcls(M)
  y_hat <- as.vector(X %*% coef_pcls)
  
  count.i <- 0
  old_pcls <- coef_pcls + 1
  
  while (sum(abs(old_pcls - coef_pcls)) > 1e-6 && count.i < 100) {
    old_pcls <- coef_pcls
    M$w <- 1 / pmax(y_hat, 1e-8)
    if (all(Ain %*% coef_pcls >= 0)) M$p <- coef_pcls
    coef_pcls <- pcls(M)
    y_hat <- as.vector(X %*% coef_pcls)
    count.i <- count.i + 1
  }
  
  # Evaluate fitted spline on a fine grid.
  x_grid <- seq(0, maxx, length.out = 100)
  X_grid <- predict(X, x_grid)
  y_grid <- as.vector(X_grid %*% coef_pcls)
  
  if (plotI) {
    lines(x_grid, y_grid, col = "red", lwd = 1)
  }
  
  list(
    x = x_grid,
    y_hat = y_grid
  )
}


#------------------------------------------------------------------------------#
# 2. One-dimensional monotone density fit on histogram midpoints
#------------------------------------------------------------------------------#

fit_function <- function(dat1, plotI = FALSE, breaks = "Sturges",
                         mains = " ",
                         xlab = "Censoring Time") {
  
  h <- hist(
    dat1,
    plot = plotI,
    breaks = breaks,
    col = "white",
    freq = FALSE,
    main = mains,
    xlab = xlab
  )
  
  x1 <- h$mids
  y  <- h$density
  maxx <- max(dat1, na.rm = TRUE)
  
  X <- bs(x1, df = 8, intercept = TRUE, Boundary.knots = c(0, maxx))
  ncoef <- ncol(X)
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  ceq <- 0
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = c(0),
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- pcls(M)
  y_hat <- as.vector(X %*% coef_pcls)
  
  count.i <- 0
  old_pcls <- coef_pcls + 1
  
  while (sum(abs(old_pcls - coef_pcls)) > 1e-6 && count.i < 100) {
    old_pcls <- coef_pcls
    M$w <- 1 / pmax(y_hat, 1e-8)
    if (all(Ain %*% coef_pcls >= 0)) M$p <- coef_pcls
    coef_pcls <- pcls(M)
    y_hat <- as.vector(X %*% coef_pcls)
    count.i <- count.i + 1
  }
  
  list(
    x1 = x1,
    y_hat = y_hat
  )
}


#------------------------------------------------------------------------------#
# 3. Robust one-dimensional monotone density fit on a fixed grid
#------------------------------------------------------------------------------#

fit_function_new <- function(dat1, plotI = FALSE, breaks = "Sturges",
                             mains = " ",
                             xlab = "Censoring Time",
                             grid_n = 100,
                             grid_min = 0,
                             grid_max = NULL) {
  
  dat1 <- dat1[is.finite(dat1)]
  
  if (length(dat1) < 5) {
    if (is.null(grid_max)) grid_max <- 1
    x_grid <- seq(grid_min, grid_max, length.out = grid_n)
    return(list(x = x_grid, y_hat = rep(NA_real_, grid_n)))
  }
  
  if (is.null(grid_max)) {
    grid_max <- max(dat1, na.rm = TRUE)
  }
  
  h <- hist(
    dat1,
    plot = plotI,
    breaks = breaks,
    col = "white",
    freq = FALSE,
    main = mains,
    xlab = xlab
  )
  
  x1 <- h$mids
  y  <- h$density
  
  keep <- is.finite(x1) & is.finite(y)
  x1 <- x1[keep]
  y  <- y[keep]
  
  if (length(x1) < 5) {
    x_grid <- seq(grid_min, grid_max, length.out = grid_n)
    return(list(x = x_grid, y_hat = rep(NA_real_, grid_n)))
  }
  
  basis_max <- max(c(x1, dat1, grid_max), na.rm = TRUE)
  
  X <- bs(x1, df = 8, intercept = TRUE, Boundary.knots = c(0, basis_max))
  ncoef <- ncol(X)
  
  if (any(!is.finite(X))) {
    x_grid <- seq(grid_min, grid_max, length.out = grid_n)
    return(list(x = x_grid, y_hat = rep(NA_real_, grid_n)))
  }
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  ceq <- 0
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = c(0),
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- tryCatch(
    pcls(M),
    error = function(e) {
      warning("Initial pcls failed inside fit_function_new")
      rep(NA_real_, ncoef)
    }
  )
  
  if (any(!is.finite(coef_pcls))) {
    x_grid <- seq(grid_min, grid_max, length.out = grid_n)
    return(list(x = x_grid, y_hat = rep(NA_real_, grid_n)))
  }
  
  y_hat <- as.vector(X %*% coef_pcls)
  
  eps <- 1e-8
  count.i <- 0
  old_pcls <- coef_pcls + 1
  
  while (isTRUE(sum(abs(old_pcls - coef_pcls)) > 1e-6) && count.i < 100) {
    old_pcls <- coef_pcls
    
    y_hat_safe <- pmax(y_hat, eps)
    y_hat_safe[!is.finite(y_hat_safe)] <- eps
    M$w <- 1 / y_hat_safe
    
    if (all(is.finite(coef_pcls)) && all(Ain %*% coef_pcls >= -1e-8)) {
      M$p <- coef_pcls
    }
    
    coef_new <- tryCatch(
      pcls(M),
      error = function(e) {
        warning("pcls failed during IRLS; keeping previous coefficients")
        old_pcls
      }
    )
    
    if (any(!is.finite(coef_new))) {
      warning("pcls produced NA/NaN coefficients; stopping IRLS")
      coef_pcls <- old_pcls
      break
    }
    
    coef_pcls <- coef_new
    y_hat <- as.vector(X %*% coef_pcls)
    count.i <- count.i + 1
  }
  
  x_grid <- seq(grid_min, grid_max, length.out = grid_n)
  X_grid <- predict(X, x_grid)
  y_grid <- as.vector(X_grid %*% coef_pcls)
  
  if (plotI) {
    lines(x_grid, y_grid, col = "red", lwd = 2)
  }
  
  list(
    x = x_grid,
    y_hat = y_grid
  )
}


#------------------------------------------------------------------------------#
# 4. Raw 2D histogram surface and contour plot for APS/MH samples
#------------------------------------------------------------------------------#

Plot2DRaw <- function(Tc.vec, N.vec, plotI = TRUE, nbin = 25,
                      nlevels = 10,
                      mains = "Histogram with Monotonic Density",
                      xlab = "Censoring Time",
                      ylab = "Sample Size") {
  
  h <- hist2d(Tc.vec, N.vec, nbin = nbin, show = FALSE,
              xlab = xlab, ylab = ylab)
  
  z <- h$count / sum(h$count)
  
  xlabs <- as.numeric(unlist(strsplit(gsub("\\[|\\]|\\(|\\)", "", rownames(z)), ",")))
  ylabs <- as.numeric(unlist(strsplit(gsub("\\[|\\]|\\(|\\)", "", colnames(z)), ",")))
  
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  
  par(mfrow = c(1, 2))
  
  x_grid <- seq(min(xlabs), max(xlabs), length.out = nrow(z))
  y_grid <- seq(min(ylabs), max(ylabs), length.out = ncol(z))
  
  par(mar = c(1, 1, 0, 0))
  hist3D(
    x = x_grid,
    y = y_grid,
    z = z * 1e3,
    border = "black",
    contour = TRUE,
    phi = 30,
    theta = -40,
    r = 1,
    cex.lab = 0.8,
    ticktype = "detailed",
    cex.axis = 0.6,
    nticks = 5,
    xlab = "\n Tc",
    ylab = "\n n",
    zlab = "\n Density (×10⁻³)",
    colkey = FALSE
  )
  
  par(mgp = c(1, 0.5, 0))
  par(mar = c(4.1, 2.1, 2.1, 1))
  
  contour2D(
    x = x_grid,
    y = y_grid,
    z = z,
    lwd = 2,
    nlevels = nlevels,
    col = "black",
    xlab = "Tc",
    ylab = "\n n",
    colkey = FALSE
  )
}


#------------------------------------------------------------------------------#
# 5. Two-dimensional monotone density fit for APS/MH samples
#------------------------------------------------------------------------------#

Plot2DMonoDen <- function(Tc.vec, N.vec, plotI = TRUE, nbin = 15,
                          mains = "Histogram with Monotonic Density",
                          xlab = "Censoring Time",
                          ylab = "Sample Size") {
  
  # 2D histogram of APS/MH samples.
  h <- hist2d(Tc.vec, N.vec, nbin = nbin, show = FALSE,
              xlab = xlab, ylab = ylab)
  
  x1 <- h$x
  x2 <- h$y
  grid <- expand.grid(x1 = x1, x2 = x2)
  y <- c(h$counts / h$nobs)
  
  # Tensor-product B-splines.
  maxTc <- max(Tc.vec, na.rm = TRUE)
  maxN  <- max(N.vec, na.rm = TRUE)
  
  b1 <- bs(grid$x1, df = 8, intercept = TRUE,
           Boundary.knots = c(0, maxTc))
  b2 <- bs(grid$x2, df = 8, intercept = TRUE,
           Boundary.knots = c(0, maxN))
  
  X <- tensor.prod.model.matrix(list(b1, b2))
  ncoef <- ncol(X)
  
  # Equality constraints: f(0, n) = 0 and f(Tc, 0) = 0.
  k1 <- ncol(b1)
  k2 <- ncol(b2)
  coefMat <- matrix(seq_len(k1 * k2), k1, k2, byrow = TRUE)
  eq.idx <- unique(c(coefMat[1, ], coefMat[, 1]))
  
  Ceq <- diag(ncoef)[eq.idx, , drop = FALSE]
  ceq <- rep(0, length(eq.idx))
  
  # Smoothness penalty.
  D1 <- diff(diag(k1), differences = 2)
  D2 <- diff(diag(k2), differences = 2)
  
  S1 <- kronecker(diag(k2), t(D1) %*% D1)
  S2 <- kronecker(t(D2) %*% D2, diag(k1))
  S <- list(S1 + S2)
  
  # Monotonicity and concavity constraints.
  A1m <- kronecker(diag(k2), diff(diag(k1)))
  A2m <- kronecker(diff(diag(k2)), diag(k1))
  
  A1c <- kronecker(diag(k2), -D1)
  A2c <- kronecker(-D2, diag(k1))
  
  Ain <- rbind(A1m, A2m, A1c, A2c)
  bin <- rep(0, nrow(Ain))
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = 0,
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- pcls(M)
  y_hat <- as.vector(X %*% coef_pcls)
  
  # Iteratively reweighted fit.
  iter <- 0
  repeat {
    iter <- iter + 1
    M$w <- 1 / pmax(y_hat, 1e-9)
    if (all(Ain %*% coef_pcls >= 0)) M$p <- coef_pcls
    
    new_coef <- pcls(M)
    diff_val <- max(abs(new_coef - coef_pcls), na.rm = TRUE)
    
    if (anyNA(new_coef) || anyNA(coef_pcls) || is.infinite(diff_val) || iter >= 100) break
    if (diff_val < 1e-6) break
    
    coef_pcls <- new_coef
    y_hat <- as.vector(X %*% coef_pcls)
  }
  
  y_hat <- as.vector(X %*% coef_pcls)
  
  if (plotI) {
    zmat <- matrix(y_hat, length(x1), length(x2))
    
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    
    par(mfrow = c(1, 2))
    par(mgp = c(1, 0.5, 0))
    par(mar = c(1, 1, 0, 0))
    
    persp3D(
      x1,
      x2,
      zmat * 1e3,
      col = "lightblue",
      border = "black",
      ticktype = "detailed",
      cex.axis = 0.6,
      nticks = 5,
      lwd = 0.1,
      xlab = "\n Tc",
      ylab = "\n n",
      zlab = "\n Rel.Shannon Info (×10⁻³)",
      theta = -30,
      phi = 20,
      r = 5
    )
    
    par(mar = c(4.1, 2.1, 2.1, 1))
    
    contour(
      x = x1,
      y = x2,
      z = zmat,
      nlevels = 15,
      col = "blue",
      lwd = 0.5,
      xlab = "Tc",
      ylab = "n"
    )
  }
  
  list(
    coef_pcls = coef_pcls,
    y_hat = y_hat,
    fit_func = function(w1, w2) {
      B1_w <- predict(b1, w1)
      B2_w <- predict(b2, w2)
      X_w <- tensor.prod.model.matrix(list(B1_w, B2_w))
      X_w %*% coef_pcls
    }
  )
}


#------------------------------------------------------------------------------#
# 6. Barlow-Hsiung-style SIG functions and Bayesian Fisher information
#------------------------------------------------------------------------------#

G_n_Tc_1 <- function(n, Tc, alpha, beta, kappa = 1,
                     rel.tol = 1e-6, abs.tol = 0) {
  
  stopifnot(n >= 1, Tc > 0, alpha > 2, beta > 0, kappa > 0)
  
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
  
  term0 <- -alpha * beta^alpha * n * Tc^kappa /
    (beta + n * Tc^kappa)^(alpha + 1)
  
  term1 <- -alpha * beta^alpha /
    (beta + n * Tc^kappa)^alpha *
    log(beta / (beta + n * Tc^kappa))
  
  integrand_r <- function(t, r) {
    Dr <- D_r(t, r)
    
    core <- beta^alpha * exp(lgamma(alpha + r) - lgamma(alpha)) /
      (beta + t)^(alpha + r)
    
    bracket <- r * digamma(alpha + r) -
      t * (alpha + r) / (beta + t) -
      alpha * log(beta / (beta + t)) -
      (lgamma(alpha + r) - lgamma(alpha))
    
    Dr * core * bracket
  }
  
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

G_Tc <- function(n, Tc, alpha, beta, kappa = 1,
                 rel.tol = 1e-6, abs.tol = 0) {
  sapply(
    Tc,
    G_n_Tc_1,
    n = n,
    alpha = alpha,
    beta = beta,
    kappa = kappa,
    rel.tol = rel.tol,
    abs.tol = abs.tol
  )
}

G_n <- function(n, Tc, alpha, beta, kappa = 1,
                rel.tol = 1e-6, abs.tol = 0) {
  sapply(
    n,
    G_n_Tc_1,
    Tc = Tc,
    alpha = alpha,
    beta = beta,
    kappa = kappa,
    rel.tol = rel.tol,
    abs.tol = abs.tol
  )
}

BFI <- function(n, Tc, alpha, beta, kappa = 1) {
  A <- alpha
  B <- beta
  N <- n
  
  (B^2 - (B^A / ((Tc^kappa + B)^(A - 2)))) *
    (N / (A^2 - 3 * A + 2))
}


#------------------------------------------------------------------------------#
# 7. One-dimensional monotone-concave smoothing of SIG curves
#------------------------------------------------------------------------------#

Smooth_Curve_1D <- function(x, y) {
  
  X <- bs(x, df = 8, intercept = TRUE,
          Boundary.knots = c(0, max(x, na.rm = TRUE)))
  ncoef <- ncol(X)
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  # Force through (0, 0).
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 0.5,
    off = 0,
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = 0,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- pcls(M)
  as.vector(X %*% coef_pcls)
}

Smooth_Curve_1D_new <- function(x, y, zero.boundary = TRUE, sp.val = 0.5) {
  
  X <- bs(x, df = 8, intercept = TRUE,
          Boundary.knots = c(0, max(x, na.rm = TRUE)))
  ncoef <- ncol(X)
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  if (zero.boundary) {
    Ceq <- matrix(predict(X, 0), 1, ncoef)
    ceq <- 0
  } else {
    Ceq <- matrix(0, 0, ncoef)
    ceq <- numeric(0)
  }
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = sp.val,
    off = 0,
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- pcls(M)
  as.vector(X %*% coef_pcls)
}


#------------------------------------------------------------------------------#
# 8. Smooth 2D direct-MC SIG ratio surface and contour
#------------------------------------------------------------------------------#

Plot2DSmoothSIG <- function(Tc.vec, N.vec, SIG.vec,
                            plotI = TRUE,
                            df.tc = 6,
                            df.n = 6,
                            sp.val = 0.01,
                            theta = -35,
                            phi = 20,
                            add.constraint = TRUE,
                            constraint.a = 180,
                            constraint.b = -6,
                            tc.opt = NULL,
                            n.opt = NULL,
                            zero.boundary = FALSE,
                            surface.points = 25) {
  
  # Sort data and create raw SIG matrix.
  dat <- data.frame(Tc = Tc.vec, N = N.vec, SIG = SIG.vec)
  dat <- dat[order(dat$Tc, dat$N), ]
  
  tc.u <- sort(unique(dat$Tc))
  n.u  <- sort(unique(dat$N))
  
  z_obs <- matrix(NA_real_, nrow = length(tc.u), ncol = length(n.u))
  
  for (i in seq_along(tc.u)) {
    for (j in seq_along(n.u)) {
      idx <- which(dat$Tc == tc.u[i] & dat$N == n.u[j])
      if (length(idx) > 0) z_obs[i, j] <- dat$SIG[idx[1]]
    }
  }
  
  if (any(is.na(z_obs))) {
    stop("Missing (Tc, N) combinations in the grid.")
  }
  
  # Scale predictors to [0, 1].
  tc.s <- (tc.u - min(tc.u)) / (max(tc.u) - min(tc.u))
  n.s  <- (n.u  - min(n.u))  / (max(n.u)  - min(n.u))
  
  grid <- expand.grid(tc = tc.s, n = n.s)
  y <- c(z_obs)
  
  # Tensor-product B-spline basis.
  b1 <- splines::bs(grid$tc, df = df.tc, intercept = TRUE,
                    Boundary.knots = c(0, 1))
  b2 <- splines::bs(grid$n, df = df.n, intercept = TRUE,
                    Boundary.knots = c(0, 1))
  
  X <- mgcv::tensor.prod.model.matrix(list(b1, b2))
  k1 <- ncol(b1)
  k2 <- ncol(b2)
  ncoef <- ncol(X)
  
  # Smoothness penalty.
  D1 <- diff(diag(k1), differences = 2)
  D2 <- diff(diag(k2), differences = 2)
  
  S1 <- kronecker(diag(k2), t(D1) %*% D1)
  S2 <- kronecker(t(D2) %*% D2, diag(k1))
  S  <- list(S1 + S2)
  
  # Monotonicity and concavity constraints.
  A1m <- kronecker(diag(k2), diff(diag(k1)))
  A2m <- kronecker(diff(diag(k2)), diag(k1))
  
  A1c <- kronecker(diag(k2), -D1)
  A2c <- kronecker(-D2, diag(k1))
  
  Ain <- rbind(A1m, A2m, A1c, A2c)
  bin <- rep(0, nrow(Ain))
  
  # Optional zero-boundary constraints.
  if (zero.boundary) {
    coefMat <- matrix(seq_len(k1 * k2), k1, k2, byrow = TRUE)
    eq.idx <- unique(c(coefMat[1, ], coefMat[, 1]))
    Cmat <- diag(ncoef)[eq.idx, , drop = FALSE]
    cvec <- rep(0, length(eq.idx))
  } else {
    Cmat <- matrix(0, 0, ncoef)
    cvec <- numeric(0)
  }
  
  # Fit constrained spline.
  p0 <- rep(mean(y), ncoef)
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = sp.val,
    off = 0,
    Ain = Ain,
    bin = bin,
    C = Cmat,
    c = cvec,
    p = p0,
    rank = ncoef
  )
  
  coef_pcls <- mgcv::pcls(M)
  y_hat <- as.vector(X %*% coef_pcls)
  z_hat <- matrix(y_hat, nrow = length(tc.u), ncol = length(n.u))
  z_ratio <- z_hat / max(z_hat, na.rm = TRUE)
  
  if (plotI) {
    oldpar <- par(no.readonly = TRUE)
    on.exit({
      layout(1)
      par(oldpar)
    })
    
    layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1.2))
    par(oma = c(0, 0, 0, 0))
    
    ix <- unique(round(seq(1, length(tc.u), length.out = surface.points)))
    iy <- unique(round(seq(1, length(n.u), length.out = surface.points)))
    
    # Left panel: smoothed 3D SIG-ratio surface.
    par(mar = c(1.2, 1.0, 0.6, 0.4),
        mgp = c(1.3, 0.35, 0))
    
    plot3D::persp3D(
      x = tc.u[ix],
      y = n.u[iy],
      z = z_ratio[ix, iy, drop = FALSE],
      col = "lightblue",
      border = "black",
      lwd = 0.8,
      shade = 0,
      lighting = FALSE,
      ticktype = "detailed",
      nticks = 4,
      cex.axis = 0.65,
      cex.lab = 0.75,
      expand = 0.9,
      theta = theta,
      phi = phi,
      r = 2.5,
      xlab = expression(T[c]),
      ylab = "n",
      zlab = "SIG ratio",
      xlim = c(0, max(tc.u)),
      ylim = c(0, max(n.u)),
      zlim = c(0, 1)
    )
    
    # Right panel: smoothed SIG-ratio contour.
    par(mar = c(4, 4, 2, 1),
        mgp = c(1.7, 0.45, 0))
    
    contour(
      x = tc.u,
      y = n.u,
      z = z_ratio,
      xlim = c(0, max(tc.u)),
      ylim = c(0, max(n.u)),
      levels = seq(0, 1, by = 0.1),
      col = "blue",
      lwd = 0.5,
      labcex = 0.55,
      xlab = expression("Censoring time " * T[c]),
      ylab = expression("Sample size " * n),
      cex.axis = 0.65,
      cex.lab = 0.80
    )
    
    if (add.constraint) {
      abline(a = constraint.a, b = constraint.b, col = "red", lwd = 1.5)
    }
    
    if (!is.null(tc.opt) && !is.null(n.opt)) {
      points(tc.opt, n.opt,
             pch = 21, bg = "white", col = "black",
             lwd = 2, cex = 1.1)
      
      segments(x0 = tc.opt, y0 = 0,
               x1 = tc.opt, y1 = n.opt,
               lty = 3, col = "black", lwd = 1)
      
      segments(x0 = 0, y0 = n.opt,
               x1 = tc.opt, y1 = n.opt,
               lty = 3, col = "black", lwd = 1)
    }
  }
  
  # Prediction function for smoothed SIG.
  fit_func <- function(w1, w2) {
    w1s <- (w1 - min(tc.u)) / (max(tc.u) - min(tc.u))
    w2s <- (w2 - min(n.u))  / (max(n.u)  - min(n.u))
    
    B1 <- predict(
      splines::bs(tc.s, df = df.tc, intercept = TRUE,
                  Boundary.knots = c(0, 1)),
      w1s
    )
    
    B2 <- predict(
      splines::bs(n.s, df = df.n, intercept = TRUE,
                  Boundary.knots = c(0, 1)),
      w2s
    )
    
    Xw <- mgcv::tensor.prod.model.matrix(list(B1, B2))
    as.vector(Xw %*% coef_pcls)
  }
  
  # Prediction function for normalized smoothed SIG ratio.
  fit_ratio_func <- function(w1, w2) {
    fit_func(w1, w2) / max(z_hat, na.rm = TRUE)
  }
  
  list(
    tc = tc.u,
    n = n.u,
    z_obs = z_obs,
    z_hat = z_hat,
    z_ratio = z_ratio,
    coef_pcls = coef_pcls,
    fit_func = fit_func,
    fit_ratio_func = fit_ratio_func,
    zero.boundary = zero.boundary
  )
}


#------------------------------------------------------------------------------#
# 9. Cost line helper
#------------------------------------------------------------------------------#

Nline <- function(tc) {
  180 - 6 * tc
}


#------------------------------------------------------------------------------#
# 10. One-dimensional monotone density fit for sample size N
#------------------------------------------------------------------------------#

Plot1DMonoDen_N <- function(dat1, plotI = TRUE, breaks = "Sturges",
                            mains = "",
                            xlab = "Sample Size",
                            ylab = "Relative information",
                            xlim = c(0, 50),
                            ylim = c(0, 0.03)) {
  
  h <- hist(
    dat1,
    plot = plotI,
    breaks = breaks,
    col = "white",
    freq = FALSE,
    main = mains,
    xlab = xlab,
    ylab = ylab,
    xlim = xlim,
    ylim = ylim
  )
  
  x1 <- h$mids
  y  <- h$density
  maxx <- max(dat1, na.rm = TRUE)
  
  X <- bs(x1, df = 8, intercept = TRUE, Boundary.knots = c(0, maxx))
  ncoef <- ncol(X)
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  ceq <- 0
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = c(0),
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- pcls(M)
  y_hat <- as.vector(X %*% coef_pcls)
  
  count.i <- 0
  old_pcls <- coef_pcls + 1
  
  while (sum(abs(old_pcls - coef_pcls)) > 1e-6 && count.i < 100) {
    old_pcls <- coef_pcls
    M$w <- 1 / pmax(y_hat, 1e-8)
    if (all(Ain %*% coef_pcls >= 0)) M$p <- coef_pcls
    coef_pcls <- pcls(M)
    y_hat <- as.vector(X %*% coef_pcls)
    count.i <- count.i + 1
  }
  
  if (plotI) {
    lines(x1, y_hat, col = "red", lwd = 1)
  }
  
  list(
    x1 = x1,
    y_hat = y_hat,
    fit_func = function(x) as.vector(predict(X, x) %*% coef_pcls)
  )
}


#------------------------------------------------------------------------------#
# 11. Robust discrete sample-size monotone density fit
#------------------------------------------------------------------------------#

Plot1DMonoDen_N_new <- function(dat1, plotI = FALSE,
                                mains = " ",
                                xlab = "Sample Size",
                                ylab = "Relative information",
                                xlim = c(0, 50),
                                ylim = c(0, 0.03),
                                grid_n = 50) {
  
  # Histogram for discrete sample size n.
  breaks_n <- seq(0.5, grid_n + 0.5, by = 1)
  
  h <- hist(
    dat1,
    plot = plotI,
    breaks = breaks_n,
    col = "white",
    freq = FALSE,
    main = mains,
    xlab = xlab,
    ylab = ylab,
    xlim = xlim,
    ylim = ylim
  )
  
  x1 <- h$mids
  y  <- h$density
  
  X <- bs(x1, df = 8, intercept = TRUE,
          Boundary.knots = c(0, grid_n))
  ncoef <- ncol(X)
  
  D1 <- diff(diag(ncoef), differences = 2)
  S  <- list(t(D1) %*% D1)
  
  A_mono <- diff(diag(ncoef))
  A_conc <- -diff(diag(ncoef), differences = 2)
  Ain <- rbind(A_mono, A_conc)
  bin <- rep(0, nrow(Ain))
  
  Ceq <- matrix(predict(X, 0), 1, ncoef)
  ceq <- 0
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = c(0),
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  coef_pcls <- tryCatch(
    pcls(M),
    error = function(e) {
      warning("Initial pcls failed inside Plot1DMonoDen_N_new")
      rep(NA_real_, ncoef)
    }
  )
  
  if (any(!is.finite(coef_pcls))) {
    n_grid <- 1:grid_n
    return(list(
      n_grid = n_grid,
      y_hat = rep(NA_real_, length(n_grid)),
      fit_func = function(n) rep(NA_real_, length(n))
    ))
  }
  
  y_hat <- as.vector(X %*% coef_pcls)
  
  eps <- 1e-8
  count.i <- 0
  old_pcls <- coef_pcls + 1
  
  while (isTRUE(sum(abs(old_pcls - coef_pcls)) > 1e-6) && count.i < 100) {
    old_pcls <- coef_pcls
    
    y_hat_safe <- pmax(y_hat, eps)
    y_hat_safe[!is.finite(y_hat_safe)] <- eps
    M$w <- 1 / y_hat_safe
    
    if (all(is.finite(coef_pcls)) && all(Ain %*% coef_pcls >= -1e-8)) {
      M$p <- coef_pcls
    }
    
    coef_new <- tryCatch(
      pcls(M),
      error = function(e) {
        warning("pcls failed during IRLS; keeping previous coefficients")
        old_pcls
      }
    )
    
    if (any(!is.finite(coef_new))) {
      warning("pcls produced NA/NaN coefficients; stopping IRLS")
      coef_pcls <- old_pcls
      break
    }
    
    coef_pcls <- coef_new
    y_hat <- as.vector(X %*% coef_pcls)
    count.i <- count.i + 1
  }
  
  n_grid <- 1:grid_n
  X_grid <- predict(X, n_grid)
  y_grid <- as.vector(X_grid %*% coef_pcls)
  
  if (plotI) {
    lines(n_grid, y_grid, col = "red", lwd = 2)
  }
  
  list(
    n_grid = n_grid,
    y_hat = y_grid,
    fit_func = function(n) as.vector(predict(X, n) %*% coef_pcls)
  )
}


#------------------------------------------------------------------------------#
# 12. Robust 2D monotone density fit for APS/MH samples
#------------------------------------------------------------------------------#

Plot2DMonoDen_SD <- function(Tc.vec, N.vec, plotI = TRUE, nbin = 15,
                             mains = "Histogram with Monotonic Density",
                             xlab = "Censoring Time",
                             ylab = "Sample Size",
                             add.constraint = TRUE,
                             constraint.a = 180,
                             constraint.b = -6,
                             tc.opt = NULL,
                             n.opt = NULL) {
  
  # 2D histogram of APS/MH samples.
  h <- hist2d(Tc.vec, N.vec, nbin = nbin, show = FALSE,
              xlab = xlab, ylab = ylab)
  
  x1 <- h$x
  x2 <- h$y
  grid <- expand.grid(x1 = x1, x2 = x2)
  y <- c(h$counts / h$nobs)
  
  keep <- is.finite(y)
  grid <- grid[keep, , drop = FALSE]
  y <- y[keep]
  
  # Tensor-product B-splines.
  maxTc <- max(Tc.vec, na.rm = TRUE)
  maxN  <- max(N.vec, na.rm = TRUE)
  
  b1 <- bs(grid$x1, df = 8, intercept = TRUE,
           Boundary.knots = c(0, maxTc))
  b2 <- bs(grid$x2, df = 8, intercept = TRUE,
           Boundary.knots = c(0, maxN))
  
  X <- tensor.prod.model.matrix(list(b1, b2))
  ncoef <- ncol(X)
  
  # Equality constraints: f(0, N) = 0 and f(Tc, 0) = 0.
  k1 <- ncol(b1)
  k2 <- ncol(b2)
  coefMat <- matrix(seq_len(k1 * k2), k1, k2, byrow = TRUE)
  
  eq.idx <- unique(c(coefMat[1, ], coefMat[, 1]))
  Ceq <- diag(ncoef)[eq.idx, , drop = FALSE]
  ceq <- rep(0, length(eq.idx))
  
  # Smoothness penalty.
  D1 <- diff(diag(k1), differences = 2)
  D2 <- diff(diag(k2), differences = 2)
  
  S1 <- kronecker(diag(k2), t(D1) %*% D1)
  S2 <- kronecker(t(D2) %*% D2, diag(k1))
  S <- list(S1 + S2)
  
  # Monotonicity and concavity constraints.
  A1m <- kronecker(diag(k2), diff(diag(k1)))
  A2m <- kronecker(diff(diag(k2)), diag(k1))
  
  A1c <- kronecker(diag(k2), -D1)
  A2c <- kronecker(-D2, diag(k1))
  
  Ain <- rbind(A1m, A2m, A1c, A2c)
  bin <- rep(0, nrow(Ain))
  
  M <- list(
    X = X,
    y = y,
    w = rep(1, length(y)),
    S = S,
    sp = 1,
    off = 0,
    Ain = Ain,
    bin = bin,
    C = Ceq,
    c = ceq,
    p = rep(0, ncoef),
    rank = ncoef
  )
  
  # Initial PCLS fit.
  coef_pcls <- try(pcls(M), silent = TRUE)
  if (inherits(coef_pcls, "try-error") || any(!is.finite(coef_pcls))) {
    stop("Initial pcls fit failed.")
  }
  
  y_hat <- as.vector(X %*% coef_pcls)
  
  # Iteratively reweighted fit.
  iter <- 0
  repeat {
    iter <- iter + 1
    
    y_safe <- pmax(y_hat, 1e-6)
    M$w <- 1 / y_safe
    
    if (all(Ain %*% coef_pcls >= -1e-8)) {
      M$p <- coef_pcls
    }
    
    new_coef <- try(pcls(M), silent = TRUE)
    
    if (inherits(new_coef, "try-error") || any(!is.finite(new_coef))) {
      warning("pcls failed at iteration ", iter, "; stopping iteration.")
      break
    }
    
    diff_val <- max(abs(new_coef - coef_pcls), na.rm = TRUE)
    
    if (!is.finite(diff_val)) {
      warning("Non-finite coefficient difference at iteration ", iter)
      break
    }
    
    coef_pcls <- new_coef
    y_hat <- as.vector(X %*% coef_pcls)
    
    if (diff_val < 1e-6 || iter >= 100) break
  }
  
  y_hat <- as.vector(X %*% coef_pcls)
  
  if (plotI) {
    zmat <- matrix(y_hat, length(x1), length(x2))
    
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    
    par(mfrow = c(1, 2))
    par(mar = c(2, 2, 1, 1))
    
    persp3D(
      x1,
      x2,
      zmat * 1e3,
      col = "lightblue",
      border = "black",
      ticktype = "detailed",
      cex.axis = 0.6,
      nticks = 5,
      lwd = 0.1,
      xlab = expression(T[c]),
      ylab = "\n N",
      zlab = "\n Rel.Shannon Info (×10⁻³)",
      theta = -30,
      phi = 20,
      r = 5
    )
    
    par(mar = c(4, 4, 2, 1))
    
    contour(
      x = x1,
      y = x2,
      z = zmat,
      nlevels = 15,
      col = "blue",
      lwd = 0.5,
      xlab = expression(T[c]),
      ylab = "N"
    )
    
    if (add.constraint) {
      abline(a = constraint.a, b = constraint.b, col = "red", lwd = 2)
    }
    
    if (!is.null(tc.opt) && !is.null(n.opt)) {
      points(tc.opt, n.opt,
             pch = 21, bg = "white", col = "black",
             lwd = 1.5, cex = 1.3)
      
      segments(x0 = min(Tc.vec, na.rm = TRUE), y0 = n.opt,
               x1 = tc.opt, y1 = n.opt,
               lty = 3, col = "black", lwd = 1)
      
      segments(x0 = tc.opt, y0 = min(N.vec, na.rm = TRUE),
               x1 = tc.opt, y1 = n.opt,
               lty = 3, col = "black", lwd = 1)
    }
  }
  
  list(
    coef_pcls = coef_pcls,
    y_hat = y_hat,
    fit_func = function(w1, w2) {
      newgrid <- expand.grid(x1 = w1, x2 = w2)
      
      B1_w <- predict(b1, newgrid$x1)
      B2_w <- predict(b2, newgrid$x2)
      
      X_w <- tensor.prod.model.matrix(list(B1_w, B2_w))
      as.vector(X_w %*% coef_pcls)
    }
  )
}


#------------------------------------------------------------------------------#
# 13. Raw 2D direct-MC SIG ratio surface and contour
#------------------------------------------------------------------------------#

Plot2DRawSIG <- function(Tc.vec, N.vec, SIG.vec,
                         theta = -35,
                         phi = 20,
                         add.constraint = TRUE,
                         constraint.a = 180,
                         constraint.b = -6,
                         tc.opt = NULL,
                         n.opt = NULL,
                         surface.points = 25) {
  
  # Arrange raw SIG values into matrix.
  dat <- data.frame(Tc = Tc.vec, N = N.vec, SIG = SIG.vec)
  dat <- dat[order(dat$Tc, dat$N), ]
  
  tc.u <- sort(unique(dat$Tc))
  n.u  <- sort(unique(dat$N))
  
  z_obs <- matrix(NA_real_, nrow = length(tc.u), ncol = length(n.u))
  
  for (i in seq_along(tc.u)) {
    for (j in seq_along(n.u)) {
      idx <- which(dat$Tc == tc.u[i] & dat$N == n.u[j])
      if (length(idx) > 0) z_obs[i, j] <- dat$SIG[idx[1]]
    }
  }
  
  if (any(is.na(z_obs))) {
    stop("Missing (Tc, N) combinations in the grid.")
  }
  
  # Convert raw SIG to SIG ratio.
  z_ratio <- z_obs / max(z_obs, na.rm = TRUE)
  
  oldpar <- par(no.readonly = TRUE)
  on.exit({
    layout(1)
    par(oldpar)
  })
  
  layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1.2))
  par(oma = c(0, 0, 0, 0))
  
  ix <- unique(round(seq(1, length(tc.u), length.out = surface.points)))
  iy <- unique(round(seq(1, length(n.u), length.out = surface.points)))
  
  # Left panel: raw SIG-ratio surface.
  par(mar = c(1.2, 1.0, 0.6, 0.4),
      mgp = c(1.3, 0.35, 0))
  
  persp3D(
    x = tc.u[ix],
    y = n.u[iy],
    z = z_ratio[ix, iy, drop = FALSE],
    col = "lightblue",
    border = "black",
    lwd = 0.8,
    shade = 0,
    lighting = FALSE,
    ticktype = "detailed",
    nticks = 4,
    cex.axis = 0.65,
    cex.lab = 0.75,
    expand = 0.9,
    theta = theta,
    phi = phi,
    r = 2.5,
    xlab = "Tc",
    ylab = "n",
    zlab = "SIG ratio",
    xlim = c(0, max(tc.u)),
    ylim = c(0, max(n.u)),
    zlim = c(0, 1)
  )
  
  # Right panel: raw SIG-ratio contour.
  par(mar = c(4, 4, 2, 1),
      mgp = c(1.7, 0.45, 0))
  
  contour(
    x = tc.u,
    y = n.u,
    z = z_ratio,
    xlim = c(0, max(tc.u)),
    ylim = c(0, max(n.u)),
    levels = seq(0, 1, by = 0.1),
    col = "blue",
    lwd = 0.5,
    labcex = 0.55,
    xlab = expression("Censoring time " * T[c]),
    ylab = expression("Sample size " * n),
    cex.axis = 0.65,
    cex.lab = 0.80
  )
  
  if (add.constraint) {
    abline(a = constraint.a, b = constraint.b, col = "red", lwd = 1.5)
  }
  
  if (!is.null(tc.opt) && !is.null(n.opt)) {
    points(tc.opt, n.opt,
           pch = 21, bg = "white", col = "black",
           lwd = 2, cex = 1.1)
    
    segments(x0 = tc.opt, y0 = 0,
             x1 = tc.opt, y1 = n.opt,
             lty = 3, col = "black", lwd = 1)
    
    segments(x0 = 0, y0 = n.opt,
             x1 = tc.opt, y1 = n.opt,
             lty = 3, col = "black", lwd = 1)
  }
  
  invisible(list(
    tc = tc.u,
    n = n.u,
    z_obs = z_obs,
    z_ratio = z_ratio
  ))
}
