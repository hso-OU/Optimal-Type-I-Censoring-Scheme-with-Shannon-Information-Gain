# R Code Guide

This repository contains R functions for the Type-I censored exponential lifetime model with a Gamma prior. The code is organized around three tasks: direct Monte Carlo estimation of Shannon information gain, APS/Metropolis--Hastings sampling for design variables, and plotting or smoothing information curves and surfaces.

## Files to include

| File | Purpose |
|---|---|
| `MH_Function.R` | Defines APS/Metropolis--Hastings functions used to sample design variables according to Shannon information gain. |
| `brute_force_function.R` | Defines direct Monte Carlo functions for estimating Shannon information gain. |
| `barlow.R` | Computes the Barlow--Hsiung benchmark Shannon information gain and benchmark cutoff values. |
| `monoplot_mgcv.R` | Defines smoothing and plotting functions for one-dimensional and two-dimensional information curves and surfaces. |

 
## Suggested loading order

Use a fresh R session and source the files in this order:

```r
source("brute_force_function.R")
source("MH_Function.R")
source("barlow.R")
source("monoplot_mgcv.R")
```

The plotting file requires the following R packages:

```r
library(mgcv)
library(splines)
library(plot3D)
library(gplots)
```

## `brute_force_function.R`

This file contains direct Monte Carlo functions for estimating Shannon information gain under the Type-I censored exponential model with Gamma prior.

### Main functions

| Function | Use |
|---|---|
| `Y.sim_bf(theta, n, Tc)` | Simulates Type-I censored exponential data for rate parameter `theta`, sample size `n`, and censoring time `Tc`. It returns the sufficient statistics `d`, the number of failures, and `z`, the total time on test. |
| `Y.sim_bf_anti(theta, n, Tc)` | Simulates the same censored data using antithetic uniforms. This is used to reduce Monte Carlo variability. |
| `Y.sim_bf_anti_new(theta, n, Tc)` | Alternative antithetic simulator kept for compatibility with earlier scripts. In most cases, use `Y.sim_bf_anti()`. |
| `utility(num_iterations, n, Tc, a, b)` | Estimates Shannon information gain by direct Monte Carlo simulation. The prior is `Gamma(a, b)` in shape-rate form. |
| `utility_anti(num_iterations, n, Tc, a, b)` | Antithetic version of `utility()`. |
| `utility.time(max.time, n, Tc, a, b)` | Time-budgeted direct Monte Carlo estimate. |
| `utility.time_anti(max.time, n, Tc, a, b)` | Time-budgeted antithetic Monte Carlo estimate. |

### Typical use

```r
source("brute_force_function.R")

set.seed(1)
utility(num_iterations = 10000, n = 20, Tc = 2, a = 2.79, b = 4.78)
utility_anti(num_iterations = 10000, n = 20, Tc = 2, a = 2.79, b = 4.78)
```

## `MH_Function.R`

This file contains APS/Metropolis--Hastings functions used to sample design variables with probability proportional to Shannon information gain.

Some functions require global design limits to be defined before use. For example:

```r
tc_min <- 0.1
tc_max <- 10
n_min <- 1
n_max <- 50
```

### Main functions

| Function | Use |
|---|---|
| `Y.sim_mh(lambda, n, tc)` | Simulates Type-I censored exponential data and returns sufficient statistics `d` and `z`. |
| `u_KL(d, z, a, b)` | Computes the closed-form KL utility from the Gamma prior to the Gamma posterior. |
| `gen_tc(num_iterations, n, a, b)` | Independence APS/MH sampler for censoring time `Tc` with fixed sample size `n`. |
| `gen_tc.time(max.time, n, a, b, batch_iter = 10)` | Time-budgeted version of `gen_tc()`. |
| `gen_tc_rw(num_iterations, n, a, b, prop_sd = 10)` | Random-walk APS/MH sampler for censoring time `Tc`. |
| `gen_tc_rw_time(run_seconds, n, a, b, ...)` | Time-budgeted random-walk sampler for `Tc`. |
| `gen_N(num_iterations, tc, a, b)` | Independence APS/MH sampler for sample size `n` with fixed censoring time `tc`. |
| `gen_N.time(max.time, tc, a, b, batch_iter = 500)` | Time-budgeted version of `gen_N()`. |
| `gen_N_rw(num_iterations, tc, a, b, ...)` | Random-walk APS/MH sampler for sample size `n`. |
| `gen_N_rw_time(run_seconds, tc, a, b, ...)` | Time-budgeted random-walk sampler for `n`. |
| `gen_NTc(num_iterations, a, b)` | Independence APS/MH sampler for joint design variables `(n, Tc)`. |
| `gen_NTc_rw(num_iterations, a, b, m_prop = 10, prop_sd = 10)` | Random-walk APS/MH sampler for joint design variables `(n, Tc)`. |

### Typical use

```r
source("MH_Function.R")

set.seed(1)
tc_min <- 0.1
tc_max <- 10
out_tc <- gen_tc(num_iterations = 10000, n = 20, a = 2.79, b = 4.78)

n_min <- 1
n_max <- 50
out_n <- gen_N(num_iterations = 10000, tc = 2, a = 2.79, b = 4.78)
```

## `barlow.R`

This file computes benchmark Shannon information gain using the Barlow--Hsiung expression.

### Main functions and objects

| Function or object | Use |
|---|---|
| `barlow_SIG(n, Tc, alpha, beta, kappa = 1, ...)` | Computes the Barlow--Hsiung benchmark Shannon information gain for sample size `n` and censoring time `Tc`. |
| `norm_barlow(a)` | Scales a curve to the same maximum as the Barlow--Hsiung censoring-time benchmark. |
| `Cutoff_N(y, x, level)` | Finds the first sample-size value where the normalized information reaches a chosen level. |
| `G_barlow` | Benchmark information curve for varying `Tc` with fixed `n = 20`. |
| `G_barlow_N` | Benchmark information curve for varying `n` with fixed `Tc = 2`. |
| `barlow_Tc_90`, `barlow_Tc_95`, `barlow_Tc_99` | Censoring-time cutoffs based on 90%, 95%, and 99% of the benchmark maximum. |
| `barlow_N_80`, `barlow_N_90`, `barlow_N_98` | Sample-size cutoffs based on 80%, 90%, and 98% of the benchmark maximum. |

### Typical use

```r
source("barlow.R")

barlow_SIG(n = 20, Tc = 2, alpha = 2.79, beta = 4.78, kappa = 1)
barlow_Tc_95
barlow_N_90
```

## `monoplot_mgcv.R`

This file defines plotting and smoothing functions for APS/MH samples and direct Monte Carlo information estimates. It uses `mgcv::pcls()` and spline bases to fit constrained monotone or smooth curves and surfaces.

### Main functions

| Function | Use |
|---|---|
| `Plot1DMonoDen(dat1, ...)` | Fits and plots a one-dimensional monotone density estimate for APS/MH samples of censoring time `Tc`. |
| `fit_function(dat1, ...)` | Fits a one-dimensional monotone density and returns grid values. |
| `fit_function_new(dat1, ...)` | More robust one-dimensional monotone fit on a fixed grid. |
| `Plot2DRaw(Tc.vec, N.vec, ...)` | Plots a raw two-dimensional histogram or contour surface from sampled `(Tc, n)` values. |
| `Plot2DMonoDen(Tc.vec, N.vec, ...)` | Fits and plots a two-dimensional monotone density surface from sampled `(Tc, n)` values. |
| `Plot2DMonoDen_SD(Tc.vec, N.vec, ...)` | Robust version of the two-dimensional monotone density fit. |
| `G_n_Tc_1(n, Tc, alpha, beta, kappa = 1, ...)` | Computes information for a given `(n, Tc)` setting. |
| `G_Tc(n, Tc, alpha, beta, kappa = 1)` | Computes information as a function of `Tc` for fixed `n`. |
| `G_n(n, Tc, alpha, beta, kappa = 1)` | Computes information as a function of `n` for fixed `Tc`. |
| `BFI(n, Tc, alpha, beta, kappa = 1)` | Computes a benchmark information value. |
| `Smooth_Curve_1D(x, y)` | Smooths a one-dimensional information curve. |
| `Smooth_Curve_1D_new(x, y, zero.boundary = TRUE, sp.val = 0.5)` | Smooths a one-dimensional information curve with optional zero-boundary constraint. |
| `Plot2DSmoothSIG(Tc.vec, N.vec, SIG.vec, ...)` | Plots a smoothed two-dimensional information surface from direct Monte Carlo information values. |
| `Nline(tc)` | Defines a sample-size boundary line as a function of censoring time. |
| `Plot1DMonoDen_N(dat1, ...)` | Fits and plots a one-dimensional monotone density for APS/MH samples of sample size `n`. |
| `Plot1DMonoDen_N_new(dat1, ...)` | More robust discrete-sample-size monotone density fit. |
| `Plot2DRawSIG(Tc.vec, N.vec, SIG.vec, ...)` | Plots a raw two-dimensional direct-Monte-Carlo information surface. |

### Typical use

```r
source("monoplot_mgcv.R")

# Example: plot a fitted curve from sampled censoring times
# Plot1DMonoDen(out_tc$tc)

# Example: plot a raw two-dimensional surface from sampled designs
# Plot2DRaw(Tc.vec = out_joint$tc, N.vec = out_joint$n)
```

## Recommended repository layout

```text
.
├── README.md
├── brute_force_function.R
├── MH_Function.R
├── barlow.R
└── monoplot_mgcv.R
```

The analysis script that generates the manuscript tables or figures should be kept as a separate file if available. It should source the four function files above and then call the needed functions with fixed seeds and reported parameter values.****
