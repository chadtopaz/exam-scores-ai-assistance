#!/usr/bin/env Rscript
################################################################################
# serrano_data_pipeline.R
#
# Analysis pipeline for: "What exam scores can and cannot prove about
# unauthorized AI assistance: Evidence from a highly public classroom
# episode" (Topaz & Bahl, 2026). Reproduces every number, table, and
# figure input in the paper from the released dataset.
#
# The pipeline implements the jointly censored bivariate likelihood of the
# paper's latent-ability model and the two-component mixture with a
# decoupled component; an expanded model comparison separating
# within-student coupling from marginal flexibility, including a
# constrained product-of-margins anchor and a matched-margin
# Gaussian-copula comparator with a correlation profile and a
# product-bound sensitivity; margin-preserving permutation tests,
# including a distance-covariance omnibus test; raw-grid and mean-matched
# assistance-free nulls evaluated with a joint optimizer-free diagnostic;
# an assumed-constant sweep of the mixture; a leave-one-out influence
# analysis with aggregate-only output; a rounding sensitivity with
# interval-censored interior scores; a case bootstrap with full
# re-optimization of every replicate and per-replicate records; a power
# analysis of the pairing permutation test; and a
# simulation study of assistance-free generators and row-dependence
# sensitivities with one-sided and symmetric joint diagnostics and a
# complete optimization audit. Expensive stages run in parallel via
# purrr/furrr/future, and a results manifest lists every released file.
# One-time setup:
#
#     install.packages(c("purrr", "furrr", "future"))
#
# Run from the project root:
#
#     Rscript code/serrano_data_pipeline.R
#
# Runtime: expect roughly 65-95 minutes on about 23 workers, longer with
# fewer cores; the power-curve section runs sequentially in about five
# minutes.
#
# REPRODUCIBILITY UNDER PARALLELISM. Results do not depend on the number of
# workers. Every random draw is either (a) made sequentially in the main
# session under the fixed global seed, before any parallel map that needs it
# (resample indices, optimizer starting points), or (b) generated inside a
# parallel map under furrr's per-element L'Ecuyer-CMRG seed streams
# (furrr_options(seed = TRUE)), which assign one deterministic stream per
# grid cell regardless of scheduling. The parallel maps that draw no random
# numbers run with seed = FALSE, which also asks future to flag any
# accidental RNG use in a worker.
#
# INPUT
#   data/ihe_finishers_scores.csv -- midterm and final scores for the 59
#   course finishers, anonymized S1..S59. Provenance: the dataset underlying
#   the interactive Datawrapper chart (ID sEvtb) embedded in Inside Higher
#   Ed's 2026-07-08 article, reported as the data Prof. Serrano submitted to
#   Brown's Standing Committee on the Academic Code in May 2026.
#
# OUTPUT (written to results/)
#   descriptives.csv            summary statistics of M, F, and the gap M-F
#   verification_vs_press.csv   dataset vs press-reported aggregates
#   likelihood_selftest.csv     internal validation of the likelihood code
#   start_diagnostics.csv       per-start log likelihood + convergence codes
#   mixture_fit.csv             ML estimates of the two-component mixture
#   mixture_corr_assisted.csv   A5 sensitivity: assisted component with free
#                               within-pair correlation
#   model_comparison.csv        five candidate models: logLik, AIC, AICc
#   profile_p.csv               profile log likelihood over the mixture weight q
#   profile_p_ci.csv            naive LR crossing points (EXPLORATORY; 12d)
#   model_comparison_full.csv   expanded candidate set: coupling separated
#                               from marginal flexibility (Sec. 12c)
#   product_margins_fit.csv     constrained product-of-margins anchor (12c;
#                               boundary-adjacent, see 12c-b)
#   copula_fit.csv              matched-margin Gaussian-copula fit, all
#                               eight parameters (12c)
#   product_bound_sensitivity.csv  anchor refit under lower bounds on the
#                               low-weight (1-q) final-component mean
#                               (12c-b; all parameters released)
#   copula_selftest.csv         rho = 0 factorization check over all nine
#                               censoring patterns (12c)
#   copula_profile.csv          profile of the copula correlation, margins
#                               refit at each fixed rho (12c-c)
#   permutation_test.csv        margin-preserving permutation tests, incl.
#                               distance-covariance omnibus (12d)
#   power_curve.csv             power of the Pearson permutation test vs
#                               latent between-exam correlation (12k)
#   calibration_sweep.csv       mixture q_hat over tau = 4..20 x sigma (12e)
#   influence_summary.csv       LOO + drop-within-10 (aggregates only; 12f)
#   rounding_sensitivity.csv    interval-censored interior refit (12g)
#   simple_estimators.csv       descriptive companions only (12h)
#   validation_study.csv        full q_hat distributions: assistance-free
#                               generators plus a collaboration-like
#                               row-dependence sensitivity (12i); the
#                               lambda = 0 construct cells are by design
#                               statistically decoupled; incl. Wilson 95%
#                               intervals for the joint rates
#   validation_replicates.csv   replicate-level validation records (12i),
#                               incl. one-sided and symmetric joint flags
#   validation_audit.csv        validation optimization audit, all
#                               replicates (12i)
#   bootstrap_q_corrected.csv   full re-optimization of all 2,000 bootstrap
#                               replicates, per-replicate records (12j)
#   bootstrap_summary_corrected.csv  corrected stability range (12j)
#   gap_prediction.csv (+meta)  censored recorded-gap prediction, Fig. 2
#   bootstrap_p.csv             2000 bootstrap replicates: q, negative log
#                               likelihood, convergence code for every replicate
#   bootstrap_summary.csv       point estimate, intervals, boundary counts
#   bootstrap_multistart_audit.csv  warm-start vs multistart agreement checks
#   sensitivity.csv             limited grid + zeros-excluded fit; the
#                               full sweep is calibration_sweep.csv
#   null_grid.csv               assistance-free null swept over a raw grid
#   null_summary.csv            most favorable raw-grid cells, joint diagnostic
#   null_matched.csv            mean-matched null: both observed average
#                               scores conceded by calibration, then the
#                               joint diagnostic applied
#   unassisted_gap_profile.csv  best-fitting single-shift model for the gaps
#   example_unassisted_class.csv  simulated assistance-free class (Figure 1a)
#   fig1_stats.csv              settings and statistics of that example draw
#   session_info.txt
#
# ETHICS NOTE. The dataset is public and anonymized. This script computes
# per-student posterior probabilities INTERNALLY as part of the mixture
# machinery but deliberately writes NO DERIVED PER-STUDENT OUTPUT for the
# real data: no posteriors, no classifications, no expected counts, and no
# row-level influence values (only the public raw scores and rows of
# SIMULATED classes appear at row level anywhere in results/). Do not
# modify it to emit per-student classifications; that would be a misuse of
# distribution-level evidence (see the paper's "Limits of the evidence").
#
# MODEL (see paper Sec. 4). Latent scores before clamping to [0, 100]:
#   Unassisted pair: (M*, F*) bivariate normal with means (m_u, m_u - S_u),
#                    common variance v^2 = sigma^2 + tau^2, and correlation
#                    rho = sigma^2 / (sigma^2 + tau^2), because both exams
#                    share the student's theta_i. Regression to the mean is
#                    therefore built into the component.
#   Assisted pair:   M* ~ N(m_M, s_M^2), F* ~ N(m_F, s_F^2), independent.
#   Recorded scores are the latent scores clamped to [0, 100]; boundary
#   observations contribute censored probability masses, including proper
#   joint treatment of pairs censored in both coordinates.
#   Mixing weight q = weight of the decoupled (ability-
#   decoupled) type. (The paper reserves p for p-values.)
#   Component spreads are constrained to (2, 50) points (disclosed in the
#   paper): unconstrained normal mixtures have degenerate likelihood maxima.
#   Calibration constants sigma = 12, tau = 7; both varied in sensitivity.
################################################################################

## ---------------------------------------------------------------------------
## 0. Setup
## ---------------------------------------------------------------------------
need <- c("purrr", "furrr", "future")
miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
if (length(miss)) stop("Please run: install.packages(c(",
                       paste0('"', miss, '"', collapse = ", "), "))")
suppressPackageStartupMessages({ library(purrr); library(furrr); library(future) })
nc_det <- parallel::detectCores()
if (is.na(nc_det) || !is.finite(nc_det)) nc_det <- 2L   # detectCores() can be NA
N_WORKERS <- max(1L, min(nc_det - 1L, 23L))
plan(multisession, workers = N_WORKERS)

set.seed(20260716)
OUT <- "results"
dir.create(OUT, showWarnings = FALSE)
## Remove files that earlier runs may have left in results/ but that this
## pipeline does not write, so the directory always contains exactly this
## run's outputs.
stale <- file.path(OUT, c("lrt_p1.csv", "lrt_p1_replicates.csv",
                          "posterior_aggregate.csv", "class_level.csv",
                          "bootstrap_boundary_audit.csv"))
if (any(file.exists(stale))) {
  file.remove(stale[file.exists(stale)])
  message("Removed stale files from results/.")
}
t_start <- proc.time()[3]

SIGMA <- 12                       # ability spread (points); sensitivity: 9, 15
TAU   <- 7                        # occasion noise SD (points); sensitivity: 10, 14
V_CAL   <- sqrt(SIGMA^2 + TAU^2)  # marginal score SD at calibration
RHO_CAL <- SIGMA^2 / (SIGMA^2 + TAU^2)  # implied between-exam correlation

dat <- read.csv("data/ihe_finishers_scores.csv", check.names = FALSE,
                fileEncoding = "UTF-8-BOM")
stopifnot(nrow(dat) == 59, ncol(dat) == 3,
          identical(names(dat), c("Student", "Midterm Score",
                                  "Final Exam Score")))
M  <- as.numeric(dat[["Midterm Score"]])
F_ <- as.numeric(dat[["Final Exam Score"]])
stopifnot(!anyNA(M), !anyNA(F_))
n  <- length(M)
gap <- M - F_
stopifnot(all(M >= 0 & M <= 100), all(F_ >= 0 & F_ <= 100))

message("Setup complete. n = ", n, "; workers = ", N_WORKERS)

## ---------------------------------------------------------------------------
## 1. Descriptive statistics
## ---------------------------------------------------------------------------
desc <- data.frame(
  quantity = c("n", "midterm mean", "midterm median", "midterm sd",
               "final mean", "final median", "final sd",
               "gap mean", "gap median", "gap sd", "gap min", "gap max",
               "perfect midterms", "finals of zero", "finals below 40",
               "students who improved", "within 10 pts (strict <10)",
               "within 10 pts (inclusive <=10)",
               "Pearson r(M,F)", "Spearman rho(M,F)",
               "Pearson r excluding zeros", "Pearson r, non-perfect midterms"),
  value = c(n, mean(M), median(M), sd(M),
            mean(F_), median(F_), sd(F_),
            mean(gap), median(gap), sd(gap), min(gap), max(gap),
            sum(M == 100), sum(F_ == 0), sum(F_ < 40),
            sum(F_ > M), sum(abs(gap) < 10), sum(abs(gap) <= 10),
            cor(M, F_), cor(M, F_, method = "spearman"),
            cor(M[F_ > 0], F_[F_ > 0]),
            cor(M[M < 100], F_[M < 100]))
)
write.csv(desc, file.path(OUT, "descriptives.csv"), row.names = FALSE)
r_obs   <- cor(M, F_)
gsd_obs <- sd(gap)

## ---------------------------------------------------------------------------
## 2. Verification against the press-reported record
## ---------------------------------------------------------------------------
verif <- data.frame(
  statistic = c("final mean", "finals below 40", "finals of zero",
                "students who improved", "within 10 points",
                "perfect midterms among finishers"),
  in_data   = c(round(mean(F_), 2), sum(F_ < 40), sum(F_ == 0), sum(F_ > M),
                paste0(sum(abs(gap) < 10), " strict / ",
                       sum(abs(gap) <= 10), " inclusive"),
                sum(M == 100)),
  press     = c("48.6", "19", "~3", "1", "2",
                "18 implied (40 of 86 minus 22 of 27 leavers)"),
  verdict   = c("close; differs by 0.2", "exact", "exact", "exact",
                "consistent under a strict <10 reading (one gap is exactly 10.0)",
                "23 in data vs 18 implied; at least one press round number is approximate")
)
write.csv(verif, file.path(OUT, "verification_vs_press.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 3. Censored bivariate-normal likelihood machinery
## ---------------------------------------------------------------------------
## Latent (X*, Y*) ~ bivariate normal; recorded scores clamp each coordinate
## to [0, 100]. Contributions:
##   both interior:      f(x) * f(y | x)                       (densities)
##   one at a boundary:  f(interior coord) * P(other beyond boundary | it)
##   both at boundaries: P(joint corner rectangle), by 1-D integration
##                       (closed form when rho = 0).

corner_logprob <- function(mval, fval, mux, muy, sx, sy, rho) {
  ## log P(M* in its censored region, F* in its censored region)
  ## mval, fval are the recorded boundary values (0 or 100).
  if (abs(rho) < 1e-12) {
    lpx <- if (mval >= 100) pnorm(100, mux, sx, lower.tail = FALSE, log.p = TRUE)
           else             pnorm(0,   mux, sx, log.p = TRUE)
    lpy <- if (fval >= 100) pnorm(100, muy, sy, lower.tail = FALSE, log.p = TRUE)
           else             pnorm(0,   muy, sy, log.p = TRUE)
    return(lpx + lpy)
  }
  xl  <- if (mval >= 100) 100 else -Inf
  xu  <- if (mval >= 100) Inf else 0
  csy <- sy * sqrt(1 - rho^2)
  g <- function(t) {
    cmy <- muy + rho * (sy / sx) * (t - mux)
    py  <- if (fval >= 100) pnorm(100, cmy, csy, lower.tail = FALSE)
           else             pnorm(0,   cmy, csy)
    dnorm(t, mux, sx) * py
  }
  val <- tryCatch(integrate(g, xl, xu, rel.tol = 1e-9)$value,
                  error = function(e) -1)
  if (val < 0) return(NA_real_)  # integration FAILURE (distinct from a tiny
                                 # probability); every nll below maps any NA
                                 # to +Inf so the fit rejects the region
  log(max(val, 1e-300))          # floor guards true underflow of a success
}

biv_loglik <- function(M, F_, mux, muy, sx, sy, rho) {
  ## Vector of per-pair log-likelihood contributions.
  nn  <- length(M); out <- numeric(nn)
  iM  <- M > 0 & M < 100
  iF  <- F_ > 0 & F_ < 100
  csx <- sx * sqrt(1 - rho^2)
  csy <- sy * sqrt(1 - rho^2)
  k <- iM & iF                          # both interior
  if (any(k)) {
    cmy    <- muy + rho * (sy / sx) * (M[k] - mux)
    out[k] <- dnorm(M[k], mux, sx, log = TRUE) +
              dnorm(F_[k], cmy, csy, log = TRUE)
  }
  k <- (!iM) & iF                       # M censored, F interior
  if (any(k)) {
    cmx    <- mux + rho * (sx / sy) * (F_[k] - muy)
    lhi    <- pnorm(100, cmx, csx, lower.tail = FALSE, log.p = TRUE)
    llo    <- pnorm(0,   cmx, csx, log.p = TRUE)
    out[k] <- dnorm(F_[k], muy, sy, log = TRUE) + ifelse(M[k] >= 100, lhi, llo)
  }
  k <- iM & (!iF)                       # F censored, M interior
  if (any(k)) {
    cmy    <- muy + rho * (sy / sx) * (M[k] - mux)
    lhi    <- pnorm(100, cmy, csy, lower.tail = FALSE, log.p = TRUE)
    llo    <- pnorm(0,   cmy, csy, log.p = TRUE)
    out[k] <- dnorm(M[k], mux, sx, log = TRUE) + ifelse(F_[k] >= 100, lhi, llo)
  }
  for (j in which((!iM) & (!iF)))       # both censored (corner)
    out[j] <- corner_logprob(M[j], F_[j], mux, muy, sx, sy, rho)
  out
}

## Parameter transforms (working scale -> natural scale)
sd_lo <- 2; sd_hi <- 50
sd_from_u  <- function(u) sd_lo + (sd_hi - sd_lo) * plogis(u)
u_from_sd  <- function(s) qlogis((s - sd_lo) / (sd_hi - sd_lo))
p_from_u   <- function(u) pmin(pmax(plogis(u), 1e-12), 1 - 1e-12)
rho_from_u <- function(u) tanh(u)
u_from_rho <- function(r) atanh(r)

## --- 3b. Internal validation of the likelihood code -------------------------
## (i) At rho = 0 the bivariate contributions must equal the product of the
##     univariate censored contributions. (ii) Simulated boundary-cell
##     frequencies must match the model's censored probability masses.
st <- list()
tstM <- c(50, 100, 100, 30, 0)
tstF <- c(40, 60, 0, 0, 100)
uni_log <- function(z, mu, s) {
  ifelse(z >= 100, pnorm(100, mu, s, lower.tail = FALSE, log.p = TRUE),
  ifelse(z <= 0,   pnorm(0, mu, s, log.p = TRUE),
                   dnorm(z, mu, s, log = TRUE)))
}
d1 <- biv_loglik(tstM, tstF, 80, 45, 15, 22, 0)
d2 <- uni_log(tstM, 80, 15) + uni_log(tstF, 45, 22)
st$rho0_max_abs_err <- max(abs(d1 - d2))
sim_check <- local({
  mux <- 90; muy <- 50; sx <- 10; sy <- 20; rho <- 0.6; NBIG <- 200000
  x <- rnorm(NBIG, mux, sx)
  y <- muy + rho * (sy / sx) * (x - mux) + rnorm(NBIG, 0, sy * sqrt(1 - rho^2))
  xm <- pmin(pmax(x, 0), 100); ym <- pmin(pmax(y, 0), 100)
  emp_hi   <- mean(xm == 100)
  emp_corn <- mean(xm == 100 & ym == 0)
  mod_hi   <- pnorm(100, mux, sx, lower.tail = FALSE)
  mod_corn <- exp(corner_logprob(100, 0, mux, muy, sx, sy, rho))
  c(emp_hi = emp_hi, mod_hi = mod_hi, emp_corner = emp_corn, mod_corner = mod_corn)
})
st$ceiling_emp <- sim_check["emp_hi"];   st$ceiling_mod <- sim_check["mod_hi"]
st$corner_emp  <- sim_check["emp_corner"]; st$corner_mod <- sim_check["mod_corner"]

## Deterministic checks against an INDEPENDENT evaluation: the explicit
## bivariate-normal density integrated by 2-D Riemann sum (a different code
## path from the conditional factorization used in the likelihood). Each
## configuration is chosen so the checked probability is of moderate size,
## so a broken branch cannot hide behind a near-zero target.
bvn_dens <- function(x, y, mux, muy, sx, sy, rho) {
  q <- ((x - mux)/sx)^2 - 2*rho*((x - mux)/sx)*((y - muy)/sy) + ((y - muy)/sy)^2
  exp(-q / (2 * (1 - rho^2))) / (2 * pi * sx * sy * sqrt(1 - rho^2))
}
rect2d <- function(xlo, xhi, ylo, yhi, mux, muy, sx, sy, rho, nstep = 1200) {
  ## midpoint rule: O(h^2), and it treats the cut boundaries exactly (an
  ## endpoint rule over-counts the half-cells that straddle the cut)
  xa <- max(xlo, mux - 9*sx); xb <- min(xhi, mux + 9*sx)
  ya <- max(ylo, muy - 9*sy); yb <- min(yhi, muy + 9*sy)
  dx <- (xb - xa) / nstep; dy <- (yb - ya) / nstep
  xs <- xa + (seq_len(nstep) - 0.5) * dx
  ys <- ya + (seq_len(nstep) - 0.5) * dy
  z <- outer(xs, ys, bvn_dens, mux = mux, muy = muy, sx = sx, sy = sy, rho = rho)
  sum(z) * dx * dy
}
corner_checks <- rbind(
  c(100,   0, 98, 15, 10, 18, 0.6),   # ceiling midterm, floor final
  c(  0, 100,  5, 92, 12, 10, 0.4),   # floor midterm, ceiling final
  c(100, 100, 95, 95,  8,  8, 0.5),   # both at ceiling
  c(  0,   0,  6,  8, 10, 12, 0.7))   # both at floor
st$corner_max_rel_err <- max(apply(corner_checks, 1, function(cc) {
  model <- exp(corner_logprob(cc[1], cc[2], cc[3], cc[4], cc[5], cc[6], cc[7]))
  xlo <- if (cc[1] >= 100) 100 else -Inf; xhi <- if (cc[1] >= 100) Inf else 0
  ylo <- if (cc[2] >= 100) 100 else -Inf; yhi <- if (cc[2] >= 100) Inf else 0
  ref <- rect2d(xlo, xhi, ylo, yhi, cc[3], cc[4], cc[5], cc[6], cc[7])
  abs(model - ref) / ref
}))
## one-boundary (edge) branches: model contribution vs 1-D Riemann sum of the
## explicit joint density across the censored coordinate
edge_ref_Mhi <- local({           # M censored at 100, F = 55 interior
  mux <- 95; muy <- 50; sx <- 10; sy <- 20; rho <- 0.65
  xs <- seq(100, mux + 10*sx, length.out = 20000)
  ref <- sum(bvn_dens(xs, 55, mux, muy, sx, sy, rho)) * (xs[2] - xs[1])
  model <- exp(biv_loglik(100, 55, mux, muy, sx, sy, rho))
  abs(model - ref) / ref
})
edge_ref_Flo <- local({           # M = 88 interior, F censored at 0
  mux <- 90; muy <- 12; sx <- 9; sy <- 16; rho <- 0.55
  ys <- seq(muy - 10*sy, 0, length.out = 20000)
  ref <- sum(bvn_dens(88, ys, mux, muy, sx, sy, rho)) * (ys[2] - ys[1])
  model <- exp(biv_loglik(88, 0, mux, muy, sx, sy, rho))
  abs(model - ref) / ref
})
st$edge_max_rel_err <- max(edge_ref_Mhi, edge_ref_Flo)

st$pass <- (st$rho0_max_abs_err < 1e-10) &&
           (abs(st$ceiling_emp - st$ceiling_mod) < 0.005) &&
           (abs(st$corner_emp - st$corner_mod) < 0.005) &&
           (st$corner_max_rel_err < 2e-3) &&
           (st$edge_max_rel_err < 2e-3)
write.csv(data.frame(check = names(st), value = unlist(lapply(st, as.numeric))),
          file.path(OUT, "likelihood_selftest.csv"), row.names = FALSE)
if (!isTRUE(as.logical(st$pass)))
  stop("Likelihood self-test FAILED; see results/likelihood_selftest.csv")
message("Likelihood self-test passed.")

## ---------------------------------------------------------------------------
## 4. Candidate models and fitting helpers
## ---------------------------------------------------------------------------
## Model 1 (mix7): mixture. Unassisted component = shared-shift bivariate at
##   the calibration (v, rho fixed); assisted component = independent normals.
##   Working parameters: (u_q, m_u, S_u, m_M, u_sM, m_F, u_sF).
## Model 2 (un2):  unassisted-only, calibrated. (m_u, S_u).
## Model 3 (un4):  unassisted-only, flexible: shared-shift means but free
##   overall spread AND free between-exam correlation. (m_u, S_u, u_v, u_rho).
## Model 4 (gen5): general censored bivariate normal, all free.
##   (mu_M, mu_F, u_sM, u_sF, u_rho). Contains heterogeneous-shift and
##   nonparallel-forms assistance-free stories with jointly normal scores.
## Model 5 (ind4): independence for every pair (the mixture at q = 1).
##   (mu_M, u_sM, mu_F, u_sF).

logsumexp2 <- function(a, b) {
  m <- pmax(a, b)
  bad <- !is.finite(m)                 # both -Inf
  out <- m + log(exp(a - m) + exp(b - m))
  out[bad] <- -Inf
  out
}

nll_mix <- function(u, Mv, Fv, v = V_CAL, rho = RHO_CAL) {
  p  <- p_from_u(u[1])
  lu <- biv_loglik(Mv, Fv, u[2], u[2] - u[3], v, v, rho)
  la <- biv_loglik(Mv, Fv, u[4], u[6], sd_from_u(u[5]), sd_from_u(u[7]), 0)
  if (anyNA(lu) || anyNA(la)) return(Inf)  # integration failure in EITHER
                                           # component rejects the vector
  -sum(logsumexp2(log(p) + la, log1p(-p) + lu))
}
nll_un2 <- function(u, Mv, Fv, v = V_CAL, rho = RHO_CAL) {
  ll <- biv_loglik(Mv, Fv, u[1], u[1] - u[2], v, v, rho)
  if (anyNA(ll)) return(Inf)
  -sum(ll)
}
nll_un4 <- function(u, Mv, Fv) {
  vv <- sd_from_u(u[3])
  ll <- biv_loglik(Mv, Fv, u[1], u[1] - u[2], vv, vv, rho_from_u(u[4]))
  if (anyNA(ll)) return(Inf)
  -sum(ll)
}
nll_gen5 <- function(u, Mv, Fv) {
  ll <- biv_loglik(Mv, Fv, u[1], u[2], sd_from_u(u[3]), sd_from_u(u[4]),
                   rho_from_u(u[5]))
  if (anyNA(ll)) return(Inf)
  -sum(ll)
}
nll_ind4 <- function(u, Mv, Fv) {
  ll <- biv_loglik(Mv, Fv, u[1], u[3], sd_from_u(u[2]), sd_from_u(u[4]), 0)
  if (anyNA(ll)) return(Inf)
  -sum(ll)
}

fit_multistart <- function(nll, starts, Mv, Fv, maxit = 4000,
                           parallel = TRUE, ...) {
  ## Runs optim from every row of `starts`. No random numbers are drawn here,
  ## so parallel execution is exactly reproducible (seed = FALSE additionally
  ## asks future to flag any accidental RNG use in a worker).
  dots <- list(...)
  one <- function(i) {
    tryCatch(
      do.call(optim, c(list(par = starts[i, ], fn = nll, Mv = Mv, Fv = Fv,
                            method = "Nelder-Mead",
                            control = list(maxit = maxit, reltol = 1e-10)),
                       dots)),
      error = function(e) list(value = Inf, convergence = 99L,
                               par = starts[i, ]))
  }
  res <- if (parallel) future_map(seq_len(nrow(starts)), one,
                                  .options = furrr_options(seed = FALSE))
         else map(seq_len(nrow(starts)), one)
  vals <- vapply(res, function(r) r$value, 0)
  conv <- vapply(res, function(r) as.integer(r$convergence), 0L)
  list(best = res[[which.min(vals)]], values = vals, convergence = conv)
}

## Polish a fit only if the polished objective is at
## least as good; on deterioration, error, or nonfinite value the previous
## solution is retained. Extra ... arguments are passed to the objective.
## Wilson 95% score interval for a binomial share,
## used for the validation joint-rate uncertainty columns.
wilson_ci <- function(k, n, z = qnorm(0.975)) {
  p <- k / n; den <- 1 + z^2 / n
  ctr <- p + z^2 / (2 * n)
  hw  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  c((ctr - hw) / den, (ctr + hw) / den)
}

polish_if_better <- function(best, nll, ..., maxit = 30000, reltol = 1e-12) {
  cand <- tryCatch(
    optim(best$par, nll, ..., method = "Nelder-Mead",
          control = list(maxit = maxit, reltol = reltol)),
    error = function(e) NULL)
  if (!is.null(cand) && is.finite(cand$value) && cand$value <= best$value)
    cand else best
}

rand_starts_mix <- function(k) cbind(
  qlogis(runif(k, 0.50, 0.99)),          # q
  runif(k, 50, 100),                     # m_u
  runif(k, 0, 40),                       # S_u
  runif(k, 90, 104),                     # m_M
  u_from_sd(runif(k, 3, 15)),            # s_M
  runif(k, 30, 70),                      # m_F
  u_from_sd(runif(k, 10, 35)))           # s_F

## ---------------------------------------------------------------------------
## 5. Fit all candidates; start-level diagnostics; model comparison
## ---------------------------------------------------------------------------
message("Fitting candidate models ...")
N_STARTS <- 40
mix_starts <- rand_starts_mix(N_STARTS)
fit_mix <- fit_multistart(nll_mix, mix_starts, M, F_)

st_un2  <- cbind(runif(25, 50, 100), runif(25, 0, 45))
fit_un2 <- fit_multistart(nll_un2, st_un2, M, F_)
st_un4  <- cbind(runif(25, 50, 100), runif(25, 0, 45),
                 u_from_sd(runif(25, 5, 40)), u_from_rho(runif(25, -0.5, 0.9)))
fit_un4 <- fit_multistart(nll_un4, st_un4, M, F_)
st_gen5 <- cbind(runif(25, 80, 100), runif(25, 30, 70),
                 u_from_sd(runif(25, 3, 20)), u_from_sd(runif(25, 10, 35)),
                 u_from_rho(runif(25, -0.5, 0.9)))
fit_gen5 <- fit_multistart(nll_gen5, st_gen5, M, F_)
st_ind4 <- cbind(runif(25, 80, 100), u_from_sd(runif(25, 3, 20)),
                 runif(25, 30, 70), u_from_sd(runif(25, 10, 35)))
fit_ind4 <- fit_multistart(nll_ind4, st_ind4, M, F_)

start_diag <- rbind(
  data.frame(model = "mixture (7 par)", start = seq_len(N_STARTS),
             neg_loglik = fit_mix$values, convergence = fit_mix$convergence),
  data.frame(model = "unassisted calibrated (2 par)", start = 1:25,
             neg_loglik = fit_un2$values, convergence = fit_un2$convergence),
  data.frame(model = "unassisted flexible (4 par)", start = 1:25,
             neg_loglik = fit_un4$values, convergence = fit_un4$convergence),
  data.frame(model = "general bivariate (5 par)", start = 1:25,
             neg_loglik = fit_gen5$values, convergence = fit_gen5$convergence),
  data.frame(model = "independence, q=1 (4 par)", start = 1:25,
             neg_loglik = fit_ind4$values, convergence = fit_ind4$convergence))
write.csv(start_diag, file.path(OUT, "start_diagnostics.csv"), row.names = FALSE)

z  <- fit_mix$best$par
p_hat <- p_from_u(z[1])
mix_row <- data.frame(
  q_hat = p_hat, unassisted_mid_mean = z[2], S_u = z[3],
  assisted_mid_mean = z[4], assisted_mid_sd = sd_from_u(z[5]),
  assisted_fin_mean = z[6], assisted_fin_sd = sd_from_u(z[7]),
  neg_loglik = fit_mix$best$value,
  sigma = SIGMA, tau = TAU, rho_calibration = RHO_CAL,
  n_starts = N_STARTS,
  starts_within_0.01 = sum(fit_mix$values <= min(fit_mix$values) + 0.01),
  starts_converged   = sum(fit_mix$convergence == 0))
write.csv(mix_row, file.path(OUT, "mixture_fit.csv"), row.names = FALSE)

aic  <- function(nl, k) 2 * k + 2 * nl
aicc <- function(nl, k) aic(nl, k) + 2 * k * (k + 1) / (n - k - 1)
mods <- data.frame(
  model = c("mixture (7 par)", "unassisted calibrated (2 par)",
            "unassisted flexible (4 par)", "general bivariate (5 par)",
            "independence, q=1 (4 par)"),
  k = c(7, 2, 4, 5, 4),
  neg_loglik = c(fit_mix$best$value, fit_un2$best$value, fit_un4$best$value,
                 fit_gen5$best$value, fit_ind4$best$value),
  structure = c(
    "shared-shift unassisted component (v, rho calibrated) + independent assisted component",
    "shared shift; v and rho fixed at calibration",
    "shared shift; overall spread and between-exam correlation free",
    "all five bivariate-normal parameters free (contains heterogeneous-shift and nonparallel-forms accounts)",
    "midterm and final independent for every pair"))
mods$aic  <- aic(mods$neg_loglik, mods$k)
mods$aicc <- aicc(mods$neg_loglik, mods$k)
mods$delta_aic_vs_best  <- mods$aic - min(mods$aic)
mods$delta_aicc_vs_best <- mods$aicc - min(mods$aicc)
## extra columns for the flexible/general fits' fitted values
u4 <- fit_un4$best$par; g5 <- fit_gen5$best$par
mods$fitted_note <- c(
  sprintf("q=%.4f", p_hat), "",
  sprintf("fitted spread=%.1f, fitted rho=%.3f", sd_from_u(u4[3]), rho_from_u(u4[4])),
  sprintf("muM=%.1f muF=%.1f sM=%.1f sF=%.1f rho=%.3f",
          g5[1], g5[2], sd_from_u(g5[3]), sd_from_u(g5[4]), rho_from_u(g5[5])),
  sprintf("muM=%.1f sM=%.1f muF=%.1f sF=%.1f",
          fit_ind4$best$par[1], sd_from_u(fit_ind4$best$par[2]),
          fit_ind4$best$par[3], sd_from_u(fit_ind4$best$par[4])))
write.csv(mods, file.path(OUT, "model_comparison.csv"), row.names = FALSE)
message("Model comparison written.")

## No expected count, aggregate or otherwise, is computed or written.

## ---------------------------------------------------------------------------
## 7. Profile likelihood for q
## ---------------------------------------------------------------------------
message("Profiling q ...")
nll_mix_fixp <- function(u6, pfix, Mv, Fv) {
  lu <- biv_loglik(Mv, Fv, u6[1], u6[1] - u6[2], V_CAL, V_CAL, RHO_CAL)
  la <- biv_loglik(Mv, Fv, u6[3], u6[5], sd_from_u(u6[4]), sd_from_u(u6[6]), 0)
  -sum(logsumexp2(log(pfix) + la, log1p(-pfix) + lu))
}
p_grid <- c(seq(0.50, 0.90, by = 0.02), seq(0.905, 0.9995, by = 0.0025))
warm <- z[-1]
prof <- data.frame(q = p_grid, neg_loglik = NA_real_, convergence = NA_integer_)
for (i in seq_along(p_grid)) {
  r <- optim(warm, nll_mix_fixp, pfix = p_grid[i], Mv = M, Fv = F_,
             method = "Nelder-Mead",
             control = list(maxit = 3000, reltol = 1e-10))
  prof$neg_loglik[i] <- r$value; prof$convergence[i] <- r$convergence
  warm <- r$par
}
## q = 1 endpoint: the mixture at q = 1 is exactly the independence model.
prof <- rbind(prof, data.frame(q = 1, neg_loglik = fit_ind4$best$value,
                               convergence = 0L))
write.csv(prof, file.path(OUT, "profile_p.csv"), row.names = FALSE)
ll_min  <- min(c(prof$neg_loglik, fit_mix$best$value))
in_ci   <- prof$q[2 * (prof$neg_loglik - ll_min) <= qchisq(0.95, 1)]
write.csv(data.frame(
  ci_lo = min(in_ci), ci_hi = max(in_ci),
  note = paste("EXPLORATORY naive chi-square crossings; regularity fails",
               "as q -> 1 -- the pairing is tested nonparametrically in permutation_test.csv (Sec. 12d)")),
  file.path(OUT, "profile_p_ci.csv"), row.names = FALSE)
message("Profile complete: LR interval [", round(min(in_ci), 4), ", ",
        round(max(in_ci), 4), "]")


## ---------------------------------------------------------------------------
## 8. Bootstrap (2,000 case resamples, warm-started, with diagnostics)
## ---------------------------------------------------------------------------
message("Bootstrapping (multistart per replicate, parallel) ...")
B_BOOT <- 2000
## All randomness for this section is drawn HERE, sequentially: resample
## indices, then three fresh random starts per replicate, then the audit
## start matrices. The parallel maps below draw nothing.
boot_idx <- matrix(sample.int(n, n * B_BOOT, replace = TRUE), nrow = B_BOOT)
BOOT_EXTRA <- lapply(seq_len(B_BOOT), function(b) rand_starts_mix(3))
AUDIT_AT <- seq(100, B_BOOT, by = 100)
AUDIT_STARTS <- lapply(AUDIT_AT, function(k) rand_starts_mix(10))
boot_res <- future_map(seq_len(B_BOOT), function(b) {
  ii <- boot_idx[b, ]
  ## warm start at the full-data MLE plus three fresh random starts;
  ## keep the best, then polish once with a larger iteration cap if the
  ## winning run did not report convergence
  f <- fit_multistart(nll_mix, rbind(z, BOOT_EXTRA[[b]]), M[ii], F_[ii],
                      maxit = 6000, parallel = FALSE)
  r <- f$best
  if (r$convergence != 0) {
    r2 <- optim(r$par, nll_mix, Mv = M[ii], Fv = F_[ii],
                method = "Nelder-Mead",
                control = list(maxit = 20000, reltol = 1e-10))
    if (r2$value <= r$value) r <- r2
  }
  c(p = p_from_u(r$par[1]), value = r$value,
    conv = r$convergence, spread01 = sum(f$values <= min(f$values) + 0.01))
}, .options = furrr_options(seed = FALSE), .progress = TRUE)
boot_p    <- vapply(boot_res, function(x) x[["p"]], 0)
boot_val  <- vapply(boot_res, function(x) x[["value"]], 0)
boot_conv <- vapply(boot_res, function(x) as.integer(x[["conv"]]), 0L)
ok_boot   <- boot_conv == 0
## audit: best-of-(warm + 3 + polish) vs ten fresh random starts, with the
## stored fit retained among the candidates so gaps are nonnegative
audit_rows <- future_map(seq_along(AUDIT_AT), function(k) {
  b <- AUDIT_AT[k]; ii <- boot_idx[b, ]
  fa <- fit_multistart(nll_mix, AUDIT_STARTS[[k]], M[ii], F_[ii],
                       maxit = 6000, parallel = FALSE)
  best_val <- min(fa$best$value, boot_val[b])
  best_p <- if (fa$best$value < boot_val[b]) p_from_u(fa$best$par[1]) else boot_p[b]
  best_cv <- if (fa$best$value < boot_val[b]) fa$best$convergence else boot_conv[b]
  data.frame(replicate = b, stored_neg_loglik = boot_val[b],
             audit_best_neg_loglik = best_val,
             loglik_gap = boot_val[b] - best_val,
             stored_q = boot_p[b], audit_best_q = best_p,
             audit_conv = best_cv)
}, .options = furrr_options(seed = FALSE))
audit <- do.call(rbind, audit_rows)
write.csv(data.frame(replicate = seq_len(B_BOOT), q = boot_p,
                     neg_loglik = boot_val, convergence = boot_conv),
          file.path(OUT, "bootstrap_p.csv"), row.names = FALSE)
write.csv(audit, file.path(OUT, "bootstrap_multistart_audit.csv"),
          row.names = FALSE)
write.csv(data.frame(
  q_hat = p_hat, n_used = sum(ok_boot), n_excluded_nonconverged = sum(!ok_boot),
  boot_mean = mean(boot_p[ok_boot]),
  ci90_lo = quantile(boot_p[ok_boot], .05),  ci90_hi = quantile(boot_p[ok_boot], .95),
  ci95_lo = quantile(boot_p[ok_boot], .025), ci95_hi = quantile(boot_p[ok_boot], .975),
  n_q_above_0.999 = sum(boot_p[ok_boot] > 0.999),
  max_audit_gap = max(audit$loglik_gap),
  note = "percentile intervals over converged replicates only; nonregular near q=1 -- pairing tested nonparametrically in permutation_test.csv"),
  file.path(OUT, "bootstrap_summary.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 9. Sensitivity: sigma x tau grid; zeros excluded; lattice note
## ---------------------------------------------------------------------------
message("Sensitivity fits ...")
SENS_GRID <- expand.grid(tau = c(7, 10, 14), sigma = c(9, 12, 15))
SENS_GRID <- SENS_GRID[order(SENS_GRID$sigma, SENS_GRID$tau), ]
## Pre-draw all start matrices sequentially (same order as the loop they
## replace), so the parallel map below draws nothing.
SENS_STARTS <- lapply(seq_len(nrow(SENS_GRID) + 1),
                      function(j) rbind(z, rand_starts_mix(14)))
sens_rows <- future_map(seq_len(nrow(SENS_GRID)), function(j) {
  sg <- SENS_GRID$sigma[j]; tt <- SENS_GRID$tau[j]
  vv <- sqrt(sg^2 + tt^2); rr <- sg^2 / (sg^2 + tt^2)
  ft <- fit_multistart(nll_mix, SENS_STARTS[[j]], M, F_,
                       parallel = FALSE, v = vv, rho = rr)
  data.frame(variant = sprintf("sigma=%g, tau=%g", sg, tt),
             q_hat = p_from_u(ft$best$par[1]), S_u = ft$best$par[3],
             neg_loglik = ft$best$value, n = n,
             starts_converged = sum(ft$convergence == 0))
}, .options = furrr_options(seed = FALSE))
keep <- F_ > 0
fz <- fit_multistart(nll_mix, SENS_STARTS[[nrow(SENS_GRID) + 1]],
                     M[keep], F_[keep])
sens <- rbind(do.call(rbind, sens_rows), data.frame(
  variant = "zeros excluded (sigma=12, tau=7)",
  q_hat = p_from_u(fz$best$par[1]), S_u = fz$best$par[3],
  neg_loglik = fz$best$value, n = sum(keep),
  starts_converged = sum(fz$convergence == 0)))
write.csv(sens, file.path(OUT, "sensitivity.csv"), row.names = FALSE)

## The data do not identify the mixture weight as a prevalence, so no
## class-level arithmetic is performed.

## ---------------------------------------------------------------------------
## 10. Assistance-free null: full grid sweep with a joint diagnostic
## ---------------------------------------------------------------------------
## For each cell: simulate 86 students, apply generous shifts (B=20 lost on
## the final; D=12 harder; A=6 anxiety), remove 27 by one of two attrition
## rules, and record (r, gap SD) among the remaining 59. The joint tail is
## the share of simulated classes at least as extreme as the data on BOTH
## diagnostics at once: r <= r_obs AND gap SD >= gsd_obs.
message("Null grid sweep (parallel, per-cell seed streams) ...")
null_cell <- function(tau, sigma, mu, attrit, n_sim = 2000,
                      B = 20, D = 12, A = 6) {
  r_v <- numeric(n_sim); g_v <- numeric(n_sim)
  mid_mean <- numeric(n_sim); mid_perf <- numeric(n_sim)
  for (kk in seq_len(n_sim)) {
    theta <- rnorm(86, mu, sigma)
    m_all <- pmin(pmax(theta + B + rnorm(86, 0, tau), 0), 100)
    if (attrit == "latent") {
      keep <- order(theta)[1:59]                 # 27 highest abilities leave
    } else {                                     # "observed"
      keep <- order(-m_all, runif(86))[28:86]    # 27 highest midterms leave
    }
    m <- m_all[keep]
    f <- pmin(pmax(theta[keep] - D - A + rnorm(59, 0, tau), 0), 100)
    r_v[kk] <- if (sd(m) > 0 && sd(f) > 0) cor(m, f) else NA_real_
    g_v[kk] <- sd(m - f)
    mid_mean[kk] <- mean(m); mid_perf[kk] <- sum(m == 100)
  }
  ok <- !is.na(r_v)
  data.frame(tau = tau, sigma = sigma, mu = mu, attrition = attrit,
             n_sim = n_sim, n_degenerate = sum(!ok),
             r_mean = mean(r_v[ok]), r_q05 = quantile(r_v[ok], .05),
             r_q95 = quantile(r_v[ok], .95),
             gapsd_mean = mean(g_v), gapsd_q05 = quantile(g_v, .05),
             gapsd_q95 = quantile(g_v, .95),
             n_r_as_low = sum(r_v[ok] <= r_obs),
             n_gapsd_as_high = sum(g_v >= gsd_obs),
             n_joint = sum(ok & r_v <= r_obs & g_v >= gsd_obs),
             joint_freq = mean(ok & r_v <= r_obs & g_v >= gsd_obs),
             sim_mid_mean = mean(mid_mean), sim_perfect_share = mean(mid_perf) / 59,
             implied_reliability = sigma^2 / (sigma^2 + tau^2))
}
grid <- expand.grid(tau = c(4, 6, 7, 8, 10, 12, 14, 16, 18, 20),
                    sigma = c(9, 12, 15), mu = c(65, 72.5, 80),
                    attrit = c("latent", "observed"),
                    stringsAsFactors = FALSE)
null_grid <- do.call(rbind, future_map(seq_len(nrow(grid)), function(i)
  null_cell(grid$tau[i], grid$sigma[i], grid$mu[i], grid$attrit[i]),
  .options = furrr_options(seed = TRUE), .progress = TRUE))
write.csv(null_grid, file.path(OUT, "null_grid.csv"), row.names = FALSE)

best_joint <- null_grid[which.max(null_grid$joint_freq), ]
matched <- null_grid[abs(null_grid$sim_mid_mean - mean(M)) <= 2 &
                     null_grid$sim_perfect_share >= 0.20, ]
best_matched <- if (nrow(matched)) matched[which.max(matched$joint_freq), ] else NULL
ref <- null_grid[null_grid$sigma == 12 & null_grid$mu == 72.5 &
                 null_grid$attrit == "latent" & null_grid$tau %in% c(7, 14), ]
summ <- rbind(
  cbind(which_row = "reference tau=7 (calibration)", ref[ref$tau == 7, ]),
  cbind(which_row = "reference tau=14", ref[ref$tau == 14, ]),
  cbind(which_row = "max joint_freq over entire grid", best_joint),
  if (!is.null(best_matched))
    cbind(which_row = "max joint_freq among midterm-matched cells", best_matched))
write.csv(summ, file.path(OUT, "null_summary.csv"), row.names = FALSE)
message("Null grid done. Max joint frequency over grid: ",
        signif(best_joint$joint_freq, 3), " at tau=", best_joint$tau,
        ", sigma=", best_joint$sigma, ", mu=", best_joint$mu,
        ", attrition=", best_joint$attrition)

## ---------------------------------------------------------------------------
## 10b. Mean-matched assistance-free null
## ---------------------------------------------------------------------------
## The raw grid above holds the shifts at fixed scenario values, so its cells
## generally do not reproduce the observed score AVERAGES. This section
## concedes the assistance-free account both observed averages: for every
## (tau, sigma, attrition) cell, the latent midterm location L and the total
## shift S are calibrated so the expected simulated finisher midterm and
## final MEANS match the observed 95.70 and 48.81, with no literature bound
## on S (numerical search approx. 18.5-81.5). The calibration matches means
## only -- not spreads or boundary masses, which are recorded per cell so the
## mismatch is visible -- and the joint diagnostic (r as low as observed AND
## gap SD as high as observed) is then applied.
## Latent model per student: M* = eta + e1, F* = eta - S + e2,
## eta ~ N(L, sigma^2), e ~ N(0, tau^2); scores clamped to [0, 100].
message("Mean-matched null (calibrating both observed average scores) ...")
matched_cell <- function(tau, sigma, attrit, n_sim = 2000, n_cal = 400) {
  sim_margins <- function(L, S, nsim) {
    mm <- ff <- numeric(nsim)
    for (k in seq_len(nsim)) {
      eta <- rnorm(86, L, sigma)
      m_all <- pmin(pmax(eta + rnorm(86, 0, tau), 0), 100)
      keep <- if (attrit == "latent") order(eta)[1:59]
              else order(-m_all, runif(86))[28:86]
      mm[k] <- mean(m_all[keep])
      ff[k] <- mean(pmin(pmax(eta[keep] - S + rnorm(59, 0, tau), 0), 100))
    }
    c(mid = mean(mm), fin = mean(ff))
  }
  target_m <- mean(M); target_f <- mean(F_)
  ## coarse-to-fine calibration of L against the observed midterm mean
  Ls <- seq(70, 120, by = 1.5)
  em <- vapply(Ls, function(L) sim_margins(L, 47, n_cal)[["mid"]], 0)
  L1 <- Ls[which.min(abs(em - target_m))]
  Ls2 <- seq(L1 - 1.5, L1 + 1.5, by = 0.25)
  em2 <- vapply(Ls2, function(L) sim_margins(L, 47, n_cal)[["mid"]], 0)
  L_star <- Ls2[which.min(abs(em2 - target_m))]
  ## coarse-to-fine calibration of S against the observed final mean
  Ss <- seq(20, 80, by = 1.5)
  ef <- vapply(Ss, function(S) sim_margins(L_star, S, n_cal)[["fin"]], 0)
  S1 <- Ss[which.min(abs(ef - target_f))]
  Ss2 <- seq(S1 - 1.5, S1 + 1.5, by = 0.25)
  ef2 <- vapply(Ss2, function(S) sim_margins(L_star, S, n_cal)[["fin"]], 0)
  S_star <- Ss2[which.min(abs(ef2 - target_f))]
  ## evaluation at the calibrated cell
  r_v <- g_v <- numeric(n_sim)
  mid_mean <- fin_mean <- ceil_share <- floor_share <- numeric(n_sim)
  for (k in seq_len(n_sim)) {
    eta <- rnorm(86, L_star, sigma)
    m_all <- pmin(pmax(eta + rnorm(86, 0, tau), 0), 100)
    keep <- if (attrit == "latent") order(eta)[1:59]
            else order(-m_all, runif(86))[28:86]
    m <- m_all[keep]
    f <- pmin(pmax(eta[keep] - S_star + rnorm(59, 0, tau), 0), 100)
    r_v[k] <- if (sd(m) > 0 && sd(f) > 0) cor(m, f) else NA_real_
    g_v[k] <- sd(m - f)
    mid_mean[k] <- mean(m); fin_mean[k] <- mean(f)
    ceil_share[k] <- mean(m == 100); floor_share[k] <- mean(f == 0)
  }
  ok <- !is.na(r_v)
  data.frame(tau = tau, sigma = sigma, attrition = attrit,
             L_star = L_star, S_star = S_star,
             ach_mid_mean = mean(mid_mean), ach_ceiling_share = mean(ceil_share),
             ach_fin_mean = mean(fin_mean), ach_floor_share = mean(floor_share),
             r_mean = mean(r_v[ok]), gapsd_mean = mean(g_v),
             n_r_as_low = sum(r_v[ok] <= r_obs),
             n_gapsd_as_high = sum(g_v >= gsd_obs),
             n_joint = sum(ok & r_v <= r_obs & g_v >= gsd_obs),
             joint_freq = mean(ok & r_v <= r_obs & g_v >= gsd_obs),
             n_degenerate = sum(!ok),
             implied_reliability = sigma^2 / (sigma^2 + tau^2))
}
mgrid <- expand.grid(tau = c(4, 6, 7, 8, 10, 12, 14, 16, 18, 20),
                     sigma = c(9, 12, 15),
                     attrit = c("latent", "observed"), stringsAsFactors = FALSE)
null_matched <- do.call(rbind, future_map(seq_len(nrow(mgrid)), function(i)
  matched_cell(mgrid$tau[i], mgrid$sigma[i], mgrid$attrit[i]),
  .options = furrr_options(seed = TRUE), .progress = TRUE))
write.csv(null_matched, file.path(OUT, "null_matched.csv"), row.names = FALSE)
best_m <- null_matched[which.max(null_matched$joint_freq), ]
message("Mean-matched null done. Max joint frequency: ",
        signif(best_m$joint_freq, 3), " at tau=", best_m$tau,
        ", sigma=", best_m$sigma, ", attrition=", best_m$attrition,
        " (implied reliability ", round(best_m$implied_reliability, 2), ")")

## ---------------------------------------------------------------------------
## 11. Best-fitting single-shift model with tau free (full censored likelihood)
## ---------------------------------------------------------------------------
## PRIMARY: fit the jointly censored shared-shift bivariate model to the
## score pairs with location, shift, and tau all free (sigma fixed at the
## calibration), so clamping and the pairing structure are handled exactly.
## Deterministic multistart (no random draws).
nll_freetau <- function(par, Mv, Fv) {
  m <- par[1]; S <- par[2]; tau2 <- par[3]
  if (tau2 <= 0.5 || tau2 > 60) return(Inf)
  v <- sqrt(SIGMA^2 + tau2^2); rho <- SIGMA^2 / (SIGMA^2 + tau2^2)
  ll <- biv_loglik(Mv, Fv, m, m - S, v, v, rho)
  if (anyNA(ll)) return(Inf)
  -sum(ll)
}
ft_starts <- as.matrix(expand.grid(m = c(80, 90, 98), S = mean(gap),
                                   tau = c(8, 12, 16, 20)))
ft_fits <- lapply(seq_len(nrow(ft_starts)), function(i)
  optim(ft_starts[i, ], nll_freetau, Mv = M, Fv = F_, method = "Nelder-Mead",
        control = list(maxit = 8000, reltol = 1e-10)))
ft_best <- ft_fits[[which.min(vapply(ft_fits, `[[`, 0, "value"))]]
ft_best <- polish_if_better(ft_best, nll_freetau, Mv = M, Fv = F_,
                            maxit = 20000, reltol = 1e-10)
## SECONDARY (heuristic, retained for comparison): uncensored normal fit to
## the raw change vector, N(S, 2 tau^2), ignoring clamping and selection.
gp <- optim(c(mean(gap), 10), function(par) {
  if (par[2] <= 0.1) return(Inf)
  -sum(dnorm(gap, par[1], sqrt(2) * par[2], log = TRUE))
}, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-10))
write.csv(data.frame(
  method = c("censored bivariate, primary", "uncensored gap-only, heuristic"),
  m_hat = c(ft_best$par[1], NA),
  S_hat = c(ft_best$par[2], gp$par[1]),
  tau_hat = c(ft_best$par[3], gp$par[2]),
  implied_test_retest_r = SIGMA^2 / (SIGMA^2 + c(ft_best$par[3], gp$par[2])^2),
  neg_loglik = c(ft_best$value, gp$value),
  convergence = c(ft_best$convergence, gp$convergence)),
  file.path(OUT, "unassisted_gap_profile.csv"), row.names = FALSE)
message(sprintf("Free-tau censored fit: tau = %.2f (reliability %.3f)",
        ft_best$par[3], SIGMA^2 / (SIGMA^2 + ft_best$par[3]^2)))

## ---------------------------------------------------------------------------
## 12. Example assistance-free class for Figure 1(a)
## ---------------------------------------------------------------------------
## Generous shared-shift class at the calibration, with the class mean mu
## chosen so the simulated finisher midterm mean matches the observed one,
## and attrition on OBSERVED midterms (the rule most favorable to the
## assistance-free account). The draw's own statistics are recorded so the
## figure caption can report them exactly.
message("Choosing mu for the example class ...")
target <- mean(M)
mu_grid <- seq(70, 96, by = 0.5)
set.seed(20260719)   # own stream, independent of everything above
mm <- future_map_dbl(mu_grid, function(mu) {
  v <- replicate(60, {
    theta <- rnorm(86, mu, SIGMA)
    m_all <- pmin(pmax(theta + 20 + rnorm(86, 0, TAU), 0), 100)
    mean(m_all[order(-m_all, runif(86))[28:86]])
  })
  mean(v)
}, .options = furrr_options(seed = TRUE))
mu_star <- mu_grid[which.min(abs(mm - target))]
set.seed(20260717)
theta <- rnorm(86, mu_star, SIGMA)
m_all <- pmin(pmax(theta + 20 + rnorm(86, 0, TAU), 0), 100)
keep  <- order(-m_all, runif(86))[28:86]
ex <- data.frame(
  mid = m_all[keep],
  fin = pmin(pmax(theta[keep] - 18 + rnorm(59, 0, TAU), 0), 100))
write.csv(ex, file.path(OUT, "example_unassisted_class.csv"), row.names = FALSE)
write.csv(data.frame(
  mu_star = mu_star, B = 20, D = 12, A = 6, sigma = SIGMA, tau = TAU,
  attrition = "observed", example_r = cor(ex$mid, ex$fin),
  example_mid_mean = mean(ex$mid), example_perfect = sum(ex$mid == 100),
  example_gap_sd = sd(ex$mid - ex$fin)),
  file.path(OUT, "fig1_stats.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 12b. Sensitivity: assisted component with free within-pair correlation
## ---------------------------------------------------------------------------
## A5 assumes the two scores in an assisted pair are independent. This fit
## frees that assumption: the assisted component becomes a censored bivariate
## normal with its own correlation, estimated from the data (the mixture
## gains one parameter, k = 8).
## The baseline MLE with rho = 0 is included among the starts, so the fitted
## log likelihood can only match or beat the independent-assisted baseline.
## This and every later section use their own explicit seeds, so each is
## reproducible independently and cannot perturb any earlier output.
set.seed(20260801)
message("Correlated-assisted sensitivity fit ...")
nll_mix_corr <- function(u, Mv, Fv, v = V_CAL, rho = RHO_CAL) {
  p  <- p_from_u(u[1])
  lu <- biv_loglik(Mv, Fv, u[2], u[2] - u[3], v, v, rho)
  la <- biv_loglik(Mv, Fv, u[4], u[6], sd_from_u(u[5]), sd_from_u(u[7]),
                   rho_from_u(u[8]))
  if (anyNA(lu) || anyNA(la)) return(Inf)
  -sum(logsumexp2(log(p) + la, log1p(-p) + lu))
}
corr_starts <- rbind(c(z, u_from_rho(0)),
                     cbind(rand_starts_mix(40), u_from_rho(runif(40, -0.5, 0.9))))
fit_corr <- fit_multistart(nll_mix_corr, corr_starts, M, F_)
zc <- fit_corr$best$par
write.csv(data.frame(
  q_hat = p_from_u(zc[1]), rho_assisted_hat = rho_from_u(zc[8]),
  unassisted_mid_mean = zc[2], S_u = zc[3],
  assisted_mid_mean = zc[4], assisted_mid_sd = sd_from_u(zc[5]),
  assisted_fin_mean = zc[6], assisted_fin_sd = sd_from_u(zc[7]),
  neg_loglik = fit_corr$best$value,
  nll_gain_vs_independent = fit_mix$best$value - fit_corr$best$value,
  aicc_8par = aicc(fit_corr$best$value, 8),
  aicc_7par_baseline = aicc(fit_mix$best$value, 7),
  q_hat_baseline = p_hat,
  n_starts = nrow(corr_starts),
  starts_within_0.01 = sum(fit_corr$values <= min(fit_corr$values) + 0.01),
  starts_converged = sum(fit_corr$convergence == 0),
  note = "A5 sensitivity: assisted component with free within-pair correlation; baseline MLE (rho = 0) included among starts, so the gain is nonnegative"),
  file.path(OUT, "mixture_corr_assisted.csv"), row.names = FALSE)
message(sprintf(
  "Correlated-assisted fit: q_hat = %.4f (baseline %.4f), rho_a = %.3f, nll gain = %.4f",
  p_from_u(zc[1]), p_hat, rho_from_u(zc[8]),
  fit_mix$best$value - fit_corr$best$value))

## ---------------------------------------------------------------------------
## 12c. Expanded candidate set: separating coupling from marginal flexibility
## ---------------------------------------------------------------------------
## A mixture-vs-independence comparison can confound within-pair coupling
## with the flexibility of the midterm margin, and a mixture with zero
## within-class correlations is still NOT globally independent, because
## shared latent class membership itself induces marginal dependence. The controls:
##   prod_margins (k = 7): the EXACT-MARGIN global-independence model, the
##     product of the mixture's two marginal distributions with no pair-level
##     class at all. Fitted both unconstrained (its supremum is approached at
##     a boundary where the low-weight final component migrates below the
##     floor; disclosed) and with component means constrained to the score
##     scale.
##   ind_flexM (k = 7): every pair independent; the midterm margin is a
##     two-component censored-normal mixture; the final one censored normal.
##   mix_condind (k = 7): the paper's mixture with within-class correlations
##     forced to zero -- conditionally independent GIVEN class, but dependent
##     through shared class membership.
## model_comparison_full.csv assembles all ten fitted candidates.
set.seed(20260802)
message("Expanded candidate set ...")
## rand_starts_mix draws mixing weights in [0.50, 0.99], which suits the
## released data but would trap the optimizer in the high-q region on data
## whose true weight is low. Sections 12c-12i therefore use a symmetric
## start generator covering the whole (0, 1) range.
rand_starts_mix_wide <- function(k) {
  s <- rand_starts_mix(k)
  s[, 1] <- qlogis(runif(k, 0.02, 0.98))
  s
}
cens1_loglik <- function(x, m, s) {
  out <- numeric(length(x))
  hi <- x >= 100; lo <- x <= 0; mid <- !hi & !lo
  out[mid] <- dnorm(x[mid], m, s, log = TRUE)
  out[hi]  <- pnorm(100, m, s, lower.tail = FALSE, log.p = TRUE)
  out[lo]  <- pnorm(0, m, s, log.p = TRUE)
  out
}
nll_indflexM <- function(u, Mv, Fv) {
  w   <- plogis(u[1])
  lm1 <- cens1_loglik(Mv, u[2], sd_from_u(u[3]))
  lm2 <- cens1_loglik(Mv, u[4], sd_from_u(u[5]))
  lf  <- cens1_loglik(Fv, u[6], sd_from_u(u[7]))
  s <- logsumexp2(log(w) + lm1, log1p(-w) + lm2) + lf
  if (anyNA(s)) return(Inf)
  -sum(s)
}
ifm_starts <- cbind(qlogis(runif(200, .05, .95)),
                    runif(200, 85, 104), u_from_sd(runif(200, 2, 15)),
                    runif(200, 40, 110), u_from_sd(runif(200, 5, 30)),
                    runif(200, 30, 70),  u_from_sd(runif(200, 10, 35)))
fit_ifm <- fit_multistart(nll_indflexM, ifm_starts, M, F_)
fit_ifm_best <- polish_if_better(fit_ifm$best, nll_indflexM, Mv = M, Fv = F_,
                                 maxit = 20000, reltol = 1e-10)
nc_starts <- rbind(z, rand_starts_mix(20), rand_starts_mix_wide(20))
fit_nc <- fit_multistart(nll_mix, nc_starts, M, F_, rho = 0)
fit_nc_best <- polish_if_better(fit_nc$best, nll_mix, Mv = M, Fv = F_,
                                rho = 0, maxit = 20000, reltol = 1e-10)
## exact-margin product-of-margins global independence: the mixture's two
## marginal mixtures, midterm and final, with NO shared pair-level class.
## CONSTRAINED fit: bounded
## reparameterization with EXACT stated bounds -- coupled-component means
## in [0, 100] for both exams, decoupled midterm mean in [0, 110] (latent
## means may sit modestly above the ceiling), decoupled final mean in
## [0, 100]. No penalty branch is needed, but the fitted optimum is NOT
## interior: the low-weight (1-q) final-component mean is driven to the
## lower boundary (m_uF ~ 0 to numerical precision), so this is a
## boundary-adjacent regularized fit, and fine AICc differences within the
## flexible-margin cluster depend on this regularization choice. Sec.
## 12c-b profiles the fit's sensitivity to the lower bound on that mean.
## th = (u_q, a, b, c, u_sM, d, u_sF): m_u = 100 plogis(a),
## m_uF = 100 plogis(b) (so S_u = m_u - m_uF), m_M = 110 plogis(c),
## m_F = 100 plogis(d).
pm_unpack <- function(th) {
  list(q = p_from_u(th[1]), m_u = 100 * plogis(th[2]),
       m_uF = 100 * plogis(th[3]), m_M = 110 * plogis(th[4]),
       s_M = sd_from_u(th[5]), m_F = 100 * plogis(th[6]),
       s_F = sd_from_u(th[7]))
}
nll_pm_t <- function(th, Mv, Fv) {
  P <- pm_unpack(th)
  lM <- logsumexp2(log(P$q) + cens1_loglik(Mv, P$m_M, P$s_M),
                   log1p(-P$q) + cens1_loglik(Mv, P$m_u, V_CAL))
  lF <- logsumexp2(log(P$q) + cens1_loglik(Fv, P$m_F, P$s_F),
                   log1p(-P$q) + cens1_loglik(Fv, P$m_uF, V_CAL))
  sll <- lM + lF
  if (anyNA(sll)) return(Inf)
  -sum(sll)
}
pm_t_starts <- rbind(
  c(qlogis(0.94), qlogis(0.64), qlogis(0.57), qlogis(0.985 * 100/110),
    u_from_sd(6), qlogis(0.48), u_from_sd(23)),
  c(qlogis(0.95), qlogis(0.60), qlogis(0.02), qlogis(0.90),
    u_from_sd(6), qlogis(0.48), u_from_sd(23)),   # boundary-adjacent low m_uF
  cbind(qlogis(runif(300, .02, .98)), qlogis(runif(300, .2, .99)),
        qlogis(runif(300, .01, .95)), qlogis(runif(300, .6, .98)),
        u_from_sd(runif(300, 2, 15)), qlogis(runif(300, .1, .8)),
        u_from_sd(runif(300, 8, 35))))
fit_pmt <- fit_multistart(nll_pm_t, pm_t_starts, M, F_, maxit = 8000)
fit_pmt_best <- fit_pmt$best
for (kk in 1:3) fit_pmt_best <- polish_if_better(fit_pmt_best, nll_pm_t,
                                                 Mv = M, Fv = F_)
pmt <- pm_unpack(fit_pmt_best$par)
write.csv(data.frame(
  q = pmt$q, m_u = pmt$m_u, m_uF = pmt$m_uF, S_u = pmt$m_u - pmt$m_uF,
  m_M = pmt$m_M, s_M = pmt$s_M, m_F = pmt$m_F, s_F = pmt$s_F,
  neg_loglik = fit_pmt_best$value, convergence = fit_pmt_best$convergence,
  n_starts = nrow(pm_t_starts),
  starts_within_0.01 = sum(fit_pmt$values <= min(fit_pmt$values) + 0.01),
  note = "constrained product of margins on bounded transform; bounds: coupled means [0,100], decoupled midterm mean [0,110], decoupled final mean [0,100]; fitted optimum is boundary-adjacent (m_uF ~ 0 to numerical precision); see product_bound_sensitivity.csv"),
  file.path(OUT, "product_margins_fit.csv"), row.names = FALSE)
## UNCONSTRAINED product (diagnostic only; supremum approached at boundary)
nll_pm <- function(u, Mv, Fv) {
  q <- p_from_u(u[1]); m_u <- u[2]; S_u <- u[3]
  lM <- logsumexp2(log(q) + cens1_loglik(Mv, u[4], sd_from_u(u[5])),
                   log1p(-q) + cens1_loglik(Mv, m_u, V_CAL))
  lF <- logsumexp2(log(q) + cens1_loglik(Fv, u[6], sd_from_u(u[7])),
                   log1p(-q) + cens1_loglik(Fv, m_u - S_u, V_CAL))
  sll <- lM + lF
  if (anyNA(sll)) return(Inf)
  -sum(sll)
}
pm_starts_u <- rbind(z, cbind(qlogis(runif(200, .02, .98)),
                            runif(200, 30, 100), runif(200, 0, 60),
                            runif(200, 85, 105), u_from_sd(runif(200, 2, 15)),
                            runif(200, 20, 70), u_from_sd(runif(200, 8, 35))))
fit_pm_free <- fit_multistart(nll_pm, pm_starts_u, M, F_)
fit_pm_free_best <- polish_if_better(fit_pm_free$best, nll_pm, Mv = M,
                                     Fv = F_, maxit = 25000, reltol = 1e-10)
## Gaussian-copula comparator (k = 8): the SAME MARGINAL FAMILIES as the
## constrained product model (all seven marginal parameters REFIT JOINTLY
## with the copula correlation, so the likelihood gain combines dependence
## and marginal readjustment), plus one Gaussian-copula correlation.
## Reduces exactly to the product model at rho = 0, so it is the
## matched-margin dependent comparator. Censoring is handled on the copula
## scale, censoring masks are computed function-locally from the supplied
## data so the likelihood is safe for reuse on resampled or simulated
## data, and the jointly censored corner integrates at full resolution.
clip01 <- function(u) pmin(pmax(u, 1e-12), 1 - 1e-12)
nll_cop <- function(th, Mv, Fv) {
  P <- pm_unpack(th[1:7]); rho <- tanh(th[8])
  if (abs(rho) > 0.995) return(Inf)
  ## ALL NINE censoring patterns are implemented
  ## (interior/floor/ceiling on each margin), so a future dataset with a
  ## floor midterm or ceiling final cannot silently contribute probability
  ## one. A factorization self-test at rho = 0 covering all nine patterns
  ## is written to copula_selftest.csv below.
  Mlo <- Mv <= 0; Mhi <- Mv >= 100; Mint <- !Mlo & !Mhi
  Flo <- Fv <= 0; Fhi <- Fv >= 100; Fint <- !Flo & !Fhi
  ii_int    <- which(Mint & Fint)
  ii_mhi    <- which(Mhi & Fint)
  ii_mlo    <- which(Mlo & Fint)
  ii_flo    <- which(Mint & Flo)
  ii_fhi    <- which(Mint & Fhi)
  ii_hl     <- which(Mhi & Flo)
  ii_hh     <- which(Mhi & Fhi)
  ii_ll     <- which(Mlo & Flo)
  ii_lh     <- which(Mlo & Fhi)
  G1 <- function(x) clip01(P$q * pnorm(x, P$m_M, P$s_M) +
                           (1 - P$q) * pnorm(x, P$m_u, V_CAL))
  G2 <- function(y) clip01(P$q * pnorm(y, P$m_F, P$s_F) +
                           (1 - P$q) * pnorm(y, P$m_uF, V_CAL))
  lg1 <- function(x) logsumexp2(log(P$q) + dnorm(x, P$m_M, P$s_M, log = TRUE),
                                log1p(-P$q) + dnorm(x, P$m_u, V_CAL, log = TRUE))
  lg2 <- function(y) logsumexp2(log(P$q) + dnorm(y, P$m_F, P$s_F, log = TRUE),
                                log1p(-P$q) + dnorm(y, P$m_uF, V_CAL, log = TRUE))
  s2 <- 1 - rho^2
  ll <- numeric(length(Mv))
  if (length(ii_int)) {
    z1 <- qnorm(G1(Mv[ii_int])); z2 <- qnorm(G2(Fv[ii_int]))
    logc <- -0.5 * log(s2) - (rho^2 * (z1^2 + z2^2) - 2 * rho * z1 * z2) / (2 * s2)
    ll[ii_int] <- lg1(Mv[ii_int]) + lg2(Fv[ii_int]) + logc
  }
  zM1 <- qnorm(G1(100))   # copula-scale midterm ceiling threshold
  zM0 <- qnorm(G1(0))     # copula-scale midterm floor threshold
  zF1 <- qnorm(G2(100))   # copula-scale final ceiling threshold
  zF0 <- qnorm(G2(0))     # copula-scale final floor threshold
  ## one-boundary edges: interior coordinate density times the conditional
  ## tail probability of the censored coordinate given the interior one
  if (length(ii_mhi)) {
    z2 <- qnorm(G2(Fv[ii_mhi]))
    ll[ii_mhi] <- lg2(Fv[ii_mhi]) +
      pnorm((zM1 - rho * z2) / sqrt(s2), lower.tail = FALSE, log.p = TRUE)
  }
  if (length(ii_mlo)) {
    z2 <- qnorm(G2(Fv[ii_mlo]))
    ll[ii_mlo] <- lg2(Fv[ii_mlo]) +
      pnorm((zM0 - rho * z2) / sqrt(s2), log.p = TRUE)
  }
  if (length(ii_flo)) {
    z1 <- qnorm(G1(Mv[ii_flo]))
    ll[ii_flo] <- lg1(Mv[ii_flo]) +
      pnorm((zF0 - rho * z1) / sqrt(s2), log.p = TRUE)
  }
  if (length(ii_fhi)) {
    z1 <- qnorm(G1(Mv[ii_fhi]))
    ll[ii_fhi] <- lg1(Mv[ii_fhi]) +
      pnorm((zF1 - rho * z1) / sqrt(s2), lower.tail = FALSE, log.p = TRUE)
  }
  ## double-boundary corners: standard-bivariate-normal rectangle masses
  ## (the 9-standard-deviation offsets make the outer edge effectively
  ## infinite on the copula scale)
  if (length(ii_hl)) {
    pc <- rect2d(zM1, zM1 + 9, zF0 - 9, zF0, 0, 0, 1, 1, rho, nstep = 1200)
    ll[ii_hl] <- log(max(pc, 1e-300))
  }
  if (length(ii_hh)) {
    pc <- rect2d(zM1, zM1 + 9, zF1, zF1 + 9, 0, 0, 1, 1, rho, nstep = 1200)
    ll[ii_hh] <- log(max(pc, 1e-300))
  }
  if (length(ii_ll)) {
    pc <- rect2d(zM0 - 9, zM0, zF0 - 9, zF0, 0, 0, 1, 1, rho, nstep = 1200)
    ll[ii_ll] <- log(max(pc, 1e-300))
  }
  if (length(ii_lh)) {
    pc <- rect2d(zM0 - 9, zM0, zF1, zF1 + 9, 0, 0, 1, 1, rho, nstep = 1200)
    ll[ii_lh] <- log(max(pc, 1e-300))
  }
  if (anyNA(ll) || any(!is.finite(ll))) return(Inf)
  -sum(ll)
}
## Self-test: at rho = 0 the copula likelihood must factorize into the
## product of the two censored marginal mixture likelihoods for EVERY
## censoring pattern. Synthetic 9-row dataset covering all nine patterns.
st_M <- c(55, 100,   0, 55,  55, 100, 100,   0,   0)
st_F <- c(50,  50,  50,  0, 100,   0, 100,   0, 100)
st_th <- c(qlogis(0.9), qlogis(0.6), qlogis(0.4), qlogis(0.9),
           u_from_sd(8), qlogis(0.5), u_from_sd(20))
cop_ref <- local({
  P <- pm_unpack(st_th)
  lM <- logsumexp2(log(P$q) + cens1_loglik(st_M, P$m_M, P$s_M),
                   log1p(-P$q) + cens1_loglik(st_M, P$m_u, V_CAL))
  lF <- logsumexp2(log(P$q) + cens1_loglik(st_F, P$m_F, P$s_F),
                   log1p(-P$q) + cens1_loglik(st_F, P$m_uF, V_CAL))
  -sum(lM + lF)
})
cop_zero <- nll_cop(c(st_th, atanh(0)), st_M, st_F)
write.csv(data.frame(
  check = "copula factorization at rho = 0, all nine censoring patterns",
  product_nll = cop_ref, copula_nll_at_rho0 = cop_zero,
  abs_err = abs(cop_ref - cop_zero),
  pass = as.integer(abs(cop_ref - cop_zero) < 1e-4)),
  file.path(OUT, "copula_selftest.csv"), row.names = FALSE)
stopifnot(abs(cop_ref - cop_zero) < 1e-4)
cop_starts <- rbind(
  t(vapply(c(-0.4, -0.2, -0.1, 0, 0.1, 0.2, 0.4, 0.6),
           function(r) c(fit_pmt_best$par, atanh(r)), numeric(8))),
  cbind(pm_t_starts[sample.int(nrow(pm_t_starts), 40), ],
        atanh(runif(40, -0.5, 0.7))))
fit_cop <- fit_multistart(nll_cop, cop_starts, M, F_, maxit = 9000)
fit_cop_best <- fit_cop$best
for (kk in 1:3) fit_cop_best <- polish_if_better(fit_cop_best, nll_cop,
                                                 Mv = M, Fv = F_)
rho_cop <- tanh(fit_cop_best$par[8])
copP <- pm_unpack(fit_cop_best$par[1:7])
write.csv(data.frame(
  rho_copula = rho_cop, q = copP$q, m_u = copP$m_u, m_uF = copP$m_uF,
  S_u = copP$m_u - copP$m_uF, m_M = copP$m_M, s_M = copP$s_M,
  m_F = copP$m_F, s_F = copP$s_F,
  neg_loglik = fit_cop_best$value,
  convergence = fit_cop_best$convergence,
  nll_gain_vs_product = fit_pmt_best$value - fit_cop_best$value,
  n_starts = nrow(cop_starts),
  starts_within_0.01 = sum(fit_cop$values <= min(fit_cop$values) + 0.01),
  note = "Gaussian copula over the constrained product model's marginal FAMILIES, all seven marginal parameters refit jointly with rho; reduces to the product model at rho = 0; corner cells integrated at nstep = 1200"),
  file.path(OUT, "copula_fit.csv"), row.names = FALSE)
ui <- fit_ifm_best$par
full_mods <- data.frame(
  model = c("product of margins, constrained (7 par)",
            "product margins + Gaussian copula (8 par)",
            "independence, flexible midterm margin (7 par)",
            "mixture, within-class independence (7 par)",
            "mixture, calibrated coupling (7 par)",
            "mixture, free assisted correlation (8 par)",
            "independence, one normal per margin (4 par)",
            "general censored bivariate normal (5 par)",
            "shared shift, spread and correlation free (4 par)",
            "shared shift, calibrated (2 par)",
            "product of margins, unconstrained (boundary diagnostic)"),
  dependence = c("none (global independence)", "fitted copula correlation",
                 "none (global independence)", "shared latent class",
                 "shared latent class + calibrated within-class",
                 "shared latent class + calibrated + fitted",
                 "none (global independence)", "one population, fitted",
                 "one population, shared", "one population, shared",
                 "none (global independence)"),
  k = c(7, 8, 7, 7, 7, 8, 4, 5, 4, 2, 7),
  in_ranking = c(rep(TRUE, 10), FALSE),
  neg_loglik = c(fit_pmt_best$value, fit_cop_best$value, fit_ifm_best$value,
                 fit_nc_best$value, fit_mix$best$value, fit_corr$best$value,
                 fit_ind4$best$value, fit_gen5$best$value, fit_un4$best$value,
                 fit_un2$best$value, fit_pm_free_best$value))
full_mods$aicc <- aicc(full_mods$neg_loglik, full_mods$k)
best_rank <- min(full_mods$aicc[full_mods$in_ranking])
full_mods$delta_aicc <- ifelse(full_mods$in_ranking,
                               full_mods$aicc - best_rank, NA_real_)
full_mods$fitted_note <- c(
  sprintf("q=%.4f; bounds: coupled means [0,100], decoupled midterm mean [0,110], decoupled final mean [0,100]", pmt$q),
  sprintf("rho=%.3f; same marginal families as constrained product, refit jointly with rho", rho_cop),
  sprintf("w=%.3f M1=(%.1f,%.1f) M2=(%.1f,%.1f) F=(%.1f,%.1f)",
          plogis(ui[1]), ui[2], sd_from_u(ui[3]), ui[4], sd_from_u(ui[5]),
          ui[6], sd_from_u(ui[7])),
  sprintf("q=%.4f; conditionally independent given class, dependent through shared class",
          p_from_u(fit_nc_best$par[1])),
  sprintf("q=%.4f", p_hat),
  sprintf("q=%.4f rho_a=%.3f", p_from_u(zc[1]), rho_from_u(zc[8])),
  "", "", "", "",
  sprintf("q=%.4f; supremum approached at boundary (low-weight final component below floor); EXCLUDED from AICc ranking",
          p_from_u(fit_pm_free_best$par[1])))
write.csv(full_mods, file.path(OUT, "model_comparison_full.csv"),
          row.names = FALSE)
message(sprintf(
  "Expanded set: PM-con NLL=%.4f, copula NLL=%.4f (rho=%.3f), flexM NLL=%.4f, mixture NLL=%.4f",
  fit_pmt_best$value, fit_cop_best$value, rho_cop, fit_ifm_best$value,
  fit_mix$best$value))

## ---------------------------------------------------------------------------
## 12c-b. Product-bound sensitivity
## ---------------------------------------------------------------------------
## The constrained product anchor presses its low-weight (1-q)
## final-component mean against the lower boundary (m_uF ~ 0). Refit the
## same seven-
## parameter model under a range of lower bounds L on that mean, to show
## how the anchor's likelihood -- and therefore the fine AICc ordering
## within the flexible-margin cluster -- depends on this regularization
## choice. Own seed so no earlier stream is perturbed.
message("Product-bound sensitivity ...")
set.seed(20260809)
nll_pm_L <- function(th, Mv, Fv, Lb) {
  P <- list(q = p_from_u(th[1]), m_u = 100 * plogis(th[2]),
            m_uF = Lb + (100 - Lb) * plogis(th[3]),
            m_M = 110 * plogis(th[4]), s_M = sd_from_u(th[5]),
            m_F = 100 * plogis(th[6]), s_F = sd_from_u(th[7]))
  lM <- logsumexp2(log(P$q) + cens1_loglik(Mv, P$m_M, P$s_M),
                   log1p(-P$q) + cens1_loglik(Mv, P$m_u, V_CAL))
  lF <- logsumexp2(log(P$q) + cens1_loglik(Fv, P$m_F, P$s_F),
                   log1p(-P$q) + cens1_loglik(Fv, P$m_uF, V_CAL))
  sll <- lM + lF
  if (anyNA(sll)) return(Inf)
  -sum(sll)
}
pb_bounds <- c(0, 0.1, 1, 2, 5, 10, 15)
pb_starts <- lapply(pb_bounds, function(Lb) rbind(
  fit_pmt_best$par,
  cbind(qlogis(runif(150, .02, .98)), qlogis(runif(150, .2, .99)),
        qlogis(runif(150, .01, .95)), qlogis(runif(150, .6, .98)),
        u_from_sd(runif(150, 2, 15)), qlogis(runif(150, .1, .8)),
        u_from_sd(runif(150, 8, 35)))))
pb_rows <- lapply(seq_along(pb_bounds), function(i) {
  Lb <- pb_bounds[i]
  f <- fit_multistart(nll_pm_L, pb_starts[[i]], M, F_, maxit = 8000, Lb = Lb)
  b <- f$best
  for (kk in 1:2) b <- polish_if_better(b, nll_pm_L, Mv = M, Fv = F_, Lb = Lb)
  ## Release ALL fitted parameters and start diagnostics so mode or
  ## component-role switches across bounds are interpretable
  data.frame(lower_bound_m_uF = Lb, neg_loglik = b$value,
             aicc = aicc(b$value, 7), convergence = b$convergence,
             q = p_from_u(b$par[1]), m_u = 100 * plogis(b$par[2]),
             m_uF_fitted = Lb + (100 - Lb) * plogis(b$par[3]),
             m_M = 110 * plogis(b$par[4]), s_M = sd_from_u(b$par[5]),
             m_F = 100 * plogis(b$par[6]), s_F = sd_from_u(b$par[7]),
             n_starts = nrow(pb_starts[[i]]),
             starts_within_0.01 = sum(f$values <= min(f$values) + 0.01))
})
pb <- do.call(rbind, pb_rows)
pb$delta_aicc_vs_L0 <- pb$aicc - pb$aicc[1]
pb$note <- c("anchor (released constrained fit bound)",
             rep("", length(pb_bounds) - 1))
write.csv(pb, file.path(OUT, "product_bound_sensitivity.csv"),
          row.names = FALSE)
message("Product-bound sensitivity written.")

## ---------------------------------------------------------------------------
## 12c-c. Copula correlation profile
## ---------------------------------------------------------------------------
## Profile the Gaussian-copula correlation: at each fixed rho on a grid,
## refit the seven marginal parameters and record the best negative log
## likelihood. Descriptive only -- the margins are boundary-adjacent and
## the setting nonregular, so no formal profile-interval coverage is
## claimed. Own seed so no earlier stream is perturbed.
message("Copula correlation profile ...")
set.seed(20260810)
rho_prof_grid <- seq(-0.20, 0.45, by = 0.05)
prof_extra <- lapply(seq_along(rho_prof_grid), function(i)
  pm_t_starts[sample.int(nrow(pm_t_starts), 20), ])
cop_prof_rows <- lapply(seq_along(rho_prof_grid), function(i) {
  r <- rho_prof_grid[i]
  nll_fix <- function(th, Mv, Fv) nll_cop(c(th, atanh(r)), Mv, Fv)
  sts <- rbind(fit_cop_best$par[1:7], fit_pmt_best$par, prof_extra[[i]])
  f <- fit_multistart(nll_fix, sts, M, F_, maxit = 8000)
  b <- polish_if_better(f$best, nll_fix, Mv = M, Fv = F_)
  data.frame(rho = r, neg_loglik = b$value, convergence = b$convergence)
})
cop_prof <- do.call(rbind, cop_prof_rows)
cop_prof$delta_nll_vs_min <- cop_prof$neg_loglik - min(cop_prof$neg_loglik)
write.csv(cop_prof, file.path(OUT, "copula_profile.csv"), row.names = FALSE)
message("Copula profile written.")

## ---------------------------------------------------------------------------
## 12d. Permutation test of the pairing (margins preserved exactly)
## ---------------------------------------------------------------------------
## Shuffling the finals against the midterms destroys any within-pair
## dependence while preserving both marginal distributions exactly. No
## optimizer is involved, so the test has no missed-optimum failure mode.
set.seed(20260803)
message("Permutation test of the pairing ...")
N_PERM <- 100000
rM <- rank(M); rF <- rank(F_)
rho_s_obs <- cor(rM, rF)
perm_r  <- numeric(N_PERM); perm_rs <- numeric(N_PERM)
for (b in seq_len(N_PERM)) {
  jj <- sample.int(n)
  perm_r[b]  <- cor(M, F_[jj])
  perm_rs[b] <- cor(rM, rF[jj])
}
## Omnibus check: distance covariance (Szekely, Rizzo, and Bakirov 2007)
## is zero if and only if the two variables are independent, so a
## permutation test on it probes ARBITRARY dependence, not just linear or
## monotone association. Same margin-preserving permutation scheme.
dc_center <- function(x) {
  D <- as.matrix(dist(x))
  D - outer(rowMeans(D), rep(1, length(x))) -
    outer(rep(1, length(x)), colMeans(D)) + mean(D)
}
A_dc <- dc_center(M); B_dc <- dc_center(F_)
dcov2_obs <- mean(A_dc * B_dc)
N_PERM_DC <- 10000
perm_dc <- numeric(N_PERM_DC)
for (b in seq_len(N_PERM_DC)) {
  jj <- sample.int(n)
  perm_dc[b] <- mean(A_dc * B_dc[jj, jj])
}
p_dcov <- (1 + sum(perm_dc >= dcov2_obs)) / (N_PERM_DC + 1)
write.csv(data.frame(
  n_perm = N_PERM, r_obs = r_obs, spearman_obs = rho_s_obs,
  p_two_sided_pearson  = (1 + sum(abs(perm_r)  >= abs(r_obs)))  / (N_PERM + 1),
  p_two_sided_spearman = (1 + sum(abs(perm_rs) >= abs(rho_s_obs))) / (N_PERM + 1),
  perm_r_q025 = quantile(perm_r, .025), perm_r_q975 = quantile(perm_r, .975),
  perm_r_sd = sd(perm_r),
  dcov2_obs = dcov2_obs, n_perm_dcov = N_PERM_DC, p_dcov = p_dcov,
  note = "pairing permutation; both margins preserved exactly; add-one p-values; dCov permutation is an omnibus independence test"),
  file.path(OUT, "permutation_test.csv"), row.names = FALSE)
message(sprintf("Permutation tests: r p=%.3f; Spearman p=%.3f; dCov p=%.3f",
        (1 + sum(abs(perm_r) >= abs(r_obs))) / (N_PERM + 1),
        (1 + sum(abs(perm_rs) >= abs(rho_s_obs))) / (N_PERM + 1), p_dcov))

## ---------------------------------------------------------------------------
## 12e. Full calibration sweep: the mixture over tau = 4..20, all sigma
## ---------------------------------------------------------------------------
## The fitted index is calibration-dependent above tau = 14. This
## sweep covers the complete noise range used by both assistance-free null
## analyses, reports the fitted mixture index per cell, and records how spread out
## the near-optimal solutions are (multimodality diagnostic).
set.seed(20260804)
message("Calibration sweep (mixture over the full tau x sigma grid) ...")
sweep_grid <- expand.grid(tau = c(4, 6, 7, 8, 10, 12, 14, 16, 18, 20),
                          sigma = c(9, 12, 15))
SWEEP_STARTS <- lapply(seq_len(nrow(sweep_grid)), function(i)
  rbind(rand_starts_mix(20), rand_starts_mix_wide(20)))
sweep_rows <- future_map(seq_len(nrow(sweep_grid)), function(i) {
  tau_i <- sweep_grid$tau[i]; sig_i <- sweep_grid$sigma[i]
  v_i <- sqrt(sig_i^2 + tau_i^2); rho_i <- sig_i^2 / (sig_i^2 + tau_i^2)
  st <- rbind(z, SWEEP_STARTS[[i]])
  ff <- lapply(seq_len(nrow(st)), function(s)
    tryCatch(optim(st[s, ], nll_mix, Mv = M, Fv = F_, v = v_i, rho = rho_i,
                   method = "Nelder-Mead",
                   control = list(maxit = 8000, reltol = 1e-10)),
             error = function(e) list(value = Inf, convergence = 99L,
                                      par = st[s, ])))
  vals <- vapply(ff, `[[`, 0, "value")
  bb <- ff[[which.min(vals)]]
  for (kk in 1:2) {
    if (bb$convergence == 0) break
    b2 <- optim(bb$par, nll_mix, Mv = M, Fv = F_, v = v_i, rho = rho_i,
                method = "Nelder-Mead",
                control = list(maxit = 20000, reltol = 1e-10))
    if (b2$value <= bb$value) bb <- b2 else break
  }
  qs_near <- vapply(ff[vals <= min(vals) + 2], function(r) p_from_u(r$par[1]), 0)
  data.frame(tau = tau_i, sigma = sig_i,
             implied_reliability = rho_i,
             q_hat = p_from_u(bb$par[1]), neg_loglik = bb$value,
             convergence = bb$convergence,
             n_starts_within_0.01 = sum(vals <= min(vals) + 0.01),
             q_min_within2nll = min(qs_near), q_max_within2nll = max(qs_near))
}, .options = furrr_options(seed = FALSE), .progress = TRUE)
write.csv(do.call(rbind, sweep_rows),
          file.path(OUT, "calibration_sweep.csv"), row.names = FALSE)
message("Calibration sweep written.")

## ---------------------------------------------------------------------------
## 12f. Influence: leave-one-out and dropping the within-ten pairs
## ---------------------------------------------------------------------------
## How much does q_hat depend on individual observations, in particular the
## few whose two scores are close? ETHICS: only aggregate summaries are
## written; per-row influence values are deliberately not saved, because a
## per-row influence table would be a per-student quantity.
set.seed(20260805)
message("Influence analysis (leave-one-out; aggregate summaries only) ...")
LOO_STARTS  <- lapply(seq_len(n), function(i) rand_starts_mix_wide(3))
DROP_STARTS <- lapply(1:2, function(i) rand_starts_mix_wide(5))
fit_subset <- function(Ms, Fs, extra) {
  f <- fit_multistart(nll_mix, rbind(z, extra), Ms, Fs,
                      maxit = 6000, parallel = FALSE)
  bb <- f$best
  for (kk in 1:2) {
    if (bb$convergence == 0) break
    b2 <- optim(bb$par, nll_mix, Mv = Ms, Fv = Fs, method = "Nelder-Mead",
                control = list(maxit = 20000, reltol = 1e-10))
    if (b2$value <= bb$value) bb <- b2 else break
  }
  c(q = p_from_u(bb$par[1]), conv = bb$convergence)
}
loo <- future_map(seq_len(n), function(i)
  fit_subset(M[-i], F_[-i], LOO_STARTS[[i]]),
  .options = furrr_options(seed = FALSE), .progress = TRUE)
loo_q    <- vapply(loo, `[[`, 0, "q")
loo_conv <- vapply(loo, `[[`, 0, "conv")
w10s <- abs(gap) < 10          # strict within-ten pairs (2 rows)
w10i <- abs(gap) <= 10         # inclusive (3 rows)
drop_s <- fit_subset(M[!w10s], F_[!w10s], DROP_STARTS[[1]])
drop_i <- fit_subset(M[!w10i], F_[!w10i], DROP_STARTS[[2]])
write.csv(data.frame(
  n_loo = n, n_loo_converged = sum(loo_conv == 0),
  loo_q_mean = mean(loo_q), loo_q_sd = sd(loo_q),
  loo_q_min = min(loo_q), loo_q_max = max(loo_q),
  max_abs_delta_vs_full = max(abs(loo_q - p_hat)),
  q_drop_within10_strict = drop_s[["q"]], conv_drop_strict = drop_s[["conv"]],
  q_drop_within10_incl = drop_i[["q"]], conv_drop_incl = drop_i[["conv"]],
  q_full = p_hat,
  note = "aggregate summaries only; per-row influence deliberately not written"),
  file.path(OUT, "influence_summary.csv"), row.names = FALSE)
message(sprintf(
  "Influence: LOO q in [%.4f, %.4f]; drop-within-10 q = %.4f (strict) / %.4f (incl.)",
  min(loo_q), max(loo_q), drop_s[["q"]], drop_i[["q"]]))

## ---------------------------------------------------------------------------
## 12g. Rounding sensitivity: interval-censored interior scores
## ---------------------------------------------------------------------------
## Scores lie on a half-point lattice. Refit the mixture with each interior
## coordinate contributing the probability of its 0.5-wide rounding bin.
## Both-interior pairs use a 0.5 x 0.5 cell; one-boundary pairs integrate
## the interior coordinate over its bin and the boundary coordinate over
## its censoring region (wide-rectangle approximation of the tail).
## Double-boundary corners are unchanged (censoring dominates rounding).
## Deterministic (warm starts only).
message("Rounding sensitivity (interval-censored interior and edges) ...")
int_idx  <- which(M > 0 & M < 100 & F_ > 0 & F_ < 100)
mhi_idx  <- which(M >= 100 & F_ > 0 & F_ < 100)   # ceiling midterm, interior final
flo_idx  <- which(M > 0 & M < 100 & F_ <= 0)      # interior midterm, zero final
cell2 <- function(xlo, xhi, ylo, yhi, mx, my, sx, sy, rho, nstep) {
  log(max(rect2d(xlo, xhi, ylo, yhi, mx, my, sx, sy, rho, nstep), 1e-300))
}
nll_mix_round <- function(u, Mv, Fv) {
  p  <- p_from_u(u[1])
  lu <- biv_loglik(Mv, Fv, u[2], u[2] - u[3], V_CAL, V_CAL, RHO_CAL)
  la <- biv_loglik(Mv, Fv, u[4], u[6], sd_from_u(u[5]), sd_from_u(u[7]), 0)
  if (anyNA(lu) || anyNA(la)) return(Inf)
  mu_u <- c(u[2], u[2] - u[3]); s_u <- c(V_CAL, V_CAL)
  mu_a <- c(u[4], u[6]); s_a <- c(sd_from_u(u[5]), sd_from_u(u[7]))
  for (i in int_idx) {
    lu[i] <- cell2(Mv[i]-.25, Mv[i]+.25, Fv[i]-.25, Fv[i]+.25,
                   mu_u[1], mu_u[2], s_u[1], s_u[2], RHO_CAL, 4)
    la[i] <- cell2(Mv[i]-.25, Mv[i]+.25, Fv[i]-.25, Fv[i]+.25,
                   mu_a[1], mu_a[2], s_a[1], s_a[2], 0, 4)
  }
  for (i in mhi_idx) {
    xh_u <- max(101, mu_u[1] + 12 * s_u[1]); xh_a <- max(101, mu_a[1] + 12 * s_a[1])
    lu[i] <- cell2(100, xh_u, Fv[i]-.25, Fv[i]+.25,
                   mu_u[1], mu_u[2], s_u[1], s_u[2], RHO_CAL, 32)
    la[i] <- cell2(100, xh_a, Fv[i]-.25, Fv[i]+.25,
                   mu_a[1], mu_a[2], s_a[1], s_a[2], 0, 32)
  }
  for (i in flo_idx) {
    yl_u <- min(-1, mu_u[2] - 12 * s_u[2]); yl_a <- min(-1, mu_a[2] - 12 * s_a[2])
    lu[i] <- cell2(Mv[i]-.25, Mv[i]+.25, yl_u, 0,
                   mu_u[1], mu_u[2], s_u[1], s_u[2], RHO_CAL, 32)
    la[i] <- cell2(Mv[i]-.25, Mv[i]+.25, yl_a, 0,
                   mu_a[1], mu_a[2], s_a[1], s_a[2], 0, 32)
  }
  -sum(logsumexp2(log(p) + la, log1p(-p) + lu))
}
rd_starts <- rbind(z, z + 0.15, z - 0.15)
rd_fits <- lapply(seq_len(nrow(rd_starts)), function(i)
  optim(rd_starts[i, ], nll_mix_round, Mv = M, Fv = F_,
        method = "Nelder-Mead", control = list(maxit = 6000, reltol = 1e-10)))
rd_best <- rd_fits[[which.min(vapply(rd_fits, `[[`, 0, "value"))]]
write.csv(data.frame(
  q_hat_rounded = p_from_u(rd_best$par[1]), q_hat_baseline = p_hat,
  delta_q = p_from_u(rd_best$par[1]) - p_hat,
  convergence = rd_best$convergence,
  note = "interval-censored interior cells AND one-boundary edges; objective not on the density scale, so its value is not comparable to other NLLs"),
  file.path(OUT, "rounding_sensitivity.csv"), row.names = FALSE)
message(sprintf("Rounding sensitivity: q = %.5f (baseline %.5f)",
        p_from_u(rd_best$par[1]), p_hat))

## ---------------------------------------------------------------------------
## 12h. Simple descriptive companions to the mixture
## ---------------------------------------------------------------------------
## Only clearly descriptive quantities are written; no finite-sample bound
## is attempted (a data-selected threshold without censoring, attrition,
## or sampling corrections would not support one).
write.csv(data.frame(
  quantity = c("proportion of finishers whose two scores differ by at least 10 points (observed, descriptive)",
               "mixture q_hat (descriptive index, baseline calibration)"),
  value = c(1 - sum(abs(gap) < 10) / n, p_hat),
  note = "descriptive only; neither is a calibrated prevalence estimate"),
  file.path(OUT, "simple_estimators.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 12i. Validation study: simulated classes and row-dependence sensitivities
## ---------------------------------------------------------------------------
## Simulate classes and record (a) an optimizer-free joint diagnostic (the
## PRIMARY endpoint, in one-sided and symmetric variants) and (b) the FULL
## distribution of the fitted mixture index. The designs fall in TWO GROUPS:
##   GROUP 1 (no unauthorized assistance; every response generated from the
##   simulated student's own latent traits): hetero_shift,
##   construct_overlap, duplicate_rows.
##   GROUP 2 (row-dependence / collaboration-like sensitivity, authorization
##   deliberately unspecified): shared_product, in which each partner's
##   midterm draws on BOTH partners' abilities, so responses are NOT
##   generated solely from the submitting student's own traits.
## IMPORTANT: "no unauthorized assistance"
## is NOT the same as "no statistical decoupling". The low-lambda
## construct_overlap cells intentionally weaken the statistical coupling
## between the two exams, and at lambda = 0 the final is by construction
## statistically INDEPENDENT of the midterm -- full statistical decoupling
## produced by assistance-free construct divergence. The study therefore
## measures (i) how often mechanisms that preserve substantial shared
## signal reproduce the observed joint configuration, and (ii) whether the
## fitted index identifies cause or conduct (it does not). The omega = 0
## cell coincides with the mixture's own q = 0 boundary; every other
## generator lies outside the fitted family. Designs (sigma = 12, tau = 7
## for the midterm construct, observed-midterm attrition, locations/shifts
## calibrated to the observed averages):
##   hetero_shift:      student-specific honest shifts S_i ~ N(S, omega^2),
##                      omega in {0, 5, 10, 15, 20}
##   construct_overlap: the final measures a construct correlated lambda
##                      with the midterm's, lambda in {0.9,...,0}; the final
##                      construct's spread is CALIBRATED to the observed
##                      final-score spread, so this design does not
##                      underpredict dispersion by construction
##   duplicate_rows:    duos whose two rows are identical complete
##                      observations before attrition (ability, midterm
##                      noise, shift, and final noise all shared) -- an
##                      effective-sample-size sensitivity
##   shared_product:    duos of DISTINCT students submitting one shared
##                      midterm product drawing equally on both partners'
##                      abilities (collaboration-like dependence
##                      sensitivity; no row fully decoupled)
## Replicate-level outputs are released (simulated classes only), and an
## optimization audit refits ALL replicates in every cell from 30 extra
## wide starts.
set.seed(20260807)
message("Validation study (this is the long section) ...")
val_cells <- rbind(
  data.frame(design = "hetero_shift", par = c(0, 5, 10, 15, 20)),
  data.frame(design = "construct_overlap", par = c(0.9, 0.75, 0.5, 0.25, 0)),
  data.frame(design = "duplicate_rows", par = 0),
  data.frame(design = "shared_product", par = 0))
N_REP_VAL <- 300
gen_val <- function(design, par, L, S, sigF = SIGMA) {
  if (design == "duplicate_rows") {
    ## FULL row duplication -- ability, midterm noise, honest shift,
    ## and final noise are all shared within a duo, so the two rows of a
    ## duo are identical complete observations before attrition (attrition
    ## on observed midterms, with random tie-breaks, may split duos).
    eta <- rep(rnorm(43, L, SIGMA), each = 2)
    m_all <- pmin(pmax(eta + rep(rnorm(43, 0, TAU), each = 2), 0), 100)
    e2dup <- rep(rnorm(43, 0, TAU), each = 2)
    keep <- order(-m_all, runif(86))[28:86]
    f <- pmin(pmax(eta[keep] - S + e2dup[keep], 0), 100)
    return(list(m = m_all[keep], f = f))
  }
  eta <- rnorm(86, L, SIGMA)
  if (design == "shared_product") {
    ## One shared midterm product per duo, drawing on BOTH partners'
    ## abilities equally (their average, rescaled to keep spread sigma),
    ## so no row's midterm is fully decoupled from its own ability.
    io <- seq(1, 86, by = 2); ie <- io + 1
    eta_sh <- L + (eta[io] - L + eta[ie] - L) / sqrt(2)
    m_shared <- pmin(pmax(eta_sh + rnorm(43, 0, TAU), 0), 100)
    m_all <- rep(m_shared, each = 2)
  } else {
    m_all <- pmin(pmax(eta + rnorm(86, 0, TAU), 0), 100)
  }
  keep <- order(-m_all, runif(86))[28:86]
  f_lat <- if (design == "construct_overlap") {
    etaF <- L + par * (sigF / SIGMA) * (eta - L) +
      sqrt(max(0, 1 - par^2)) * rnorm(86, 0, sigF)
    etaF[keep] - S
  } else {
    om <- if (design == "hetero_shift") par else 0
    eta[keep] - rnorm(59, S, om)
  }
  list(m = m_all[keep],
       f = pmin(pmax(f_lat + rnorm(59, 0, TAU), 0), 100))
}
cal_val <- function(design, par, n_cal = 300) {
  simm <- function(L, S, sigF = SIGMA) {
    v <- vapply(seq_len(n_cal), function(k) {
      g <- gen_val(design, par, L, S, sigF)
      c(mean(g$m), mean(g$f), sd(g$f)) }, c(0, 0, 0))
    rowMeans(v)
  }
  pickL <- function(sigF) {
    Ls <- seq(60, 120, by = 1.5)
    em <- vapply(Ls, function(L) simm(L, 47, sigF)[1], 0)
    L1 <- Ls[which.min(abs(em - mean(M)))]
    Ls2 <- seq(L1 - 1.5, L1 + 1.5, by = 0.25)
    Ls2[which.min(abs(vapply(Ls2, function(L) simm(L, 47, sigF)[1], 0) - mean(M)))]
  }
  pickS <- function(L, sigF) {
    Ss <- seq(10, 90, by = 1.5)
    ef <- vapply(Ss, function(S) simm(L, S, sigF)[2], 0)
    S1 <- Ss[which.min(abs(ef - mean(F_)))]
    Ss2 <- seq(S1 - 1.5, S1 + 1.5, by = 0.25)
    Ss2[which.min(abs(vapply(Ss2, function(S) simm(L, S, sigF)[2], 0) - mean(F_)))]
  }
  sigF_star <- SIGMA
  L_star <- pickL(SIGMA); S_star <- pickS(L_star, SIGMA)
  if (design == "construct_overlap") {
    ## calibrate the final construct's spread to the observed final SD,
    ## then re-tune the shift at the chosen spread
    Vs <- seq(8, 40, by = 2)
    es <- vapply(Vs, function(v) simm(L_star, S_star, v)[3], 0)
    V1 <- Vs[which.min(abs(es - sd(F_)))]
    Vs2 <- seq(max(4, V1 - 2), V1 + 2, by = 0.5)
    sigF_star <- Vs2[which.min(abs(vapply(Vs2, function(v)
      simm(L_star, S_star, v)[3], 0) - sd(F_)))]
    S_star <- pickS(L_star, sigF_star)
  }
  ach <- simm(L_star, S_star, sigF_star)
  c(L = L_star, S = S_star, sigF = sigF_star,
    ach_mid = ach[1], ach_fin = ach[2], ach_fin_sd = ach[3])
}
val_cal <- future_map(seq_len(nrow(val_cells)), function(i)
  cal_val(val_cells$design[i], val_cells$par[i]),
  .options = furrr_options(seed = TRUE), .progress = TRUE)
val_out <- future_map(seq_len(nrow(val_cells) * N_REP_VAL), function(idx) {
  ci <- ((idx - 1) %/% N_REP_VAL) + 1
  cal <- val_cal[[ci]]
  g <- gen_val(val_cells$design[ci], val_cells$par[ci],
               cal[["L"]], cal[["S"]], cal[["sigF"]])
  st_low <- c(qlogis(0.05), mean(g$m), mean(g$m - g$f),
              98, u_from_sd(6), 45, u_from_sd(20))
  st_mid <- c(qlogis(0.5), mean(g$m), mean(g$m - g$f),
              98, u_from_sd(6), 45, u_from_sd(20))
  f <- fit_multistart(nll_mix, rbind(z, st_low, st_mid, rand_starts_mix_wide(21)),
                      g$m, g$f, maxit = 6000, parallel = FALSE)
  bb <- f$best
  if (bb$convergence != 0) {
    b2 <- optim(bb$par, nll_mix, Mv = g$m, Fv = g$f, method = "Nelder-Mead",
                control = list(maxit = 12000, reltol = 1e-10))
    if (b2$value <= bb$value) bb <- b2
  }
  list(cell = ci, q = p_from_u(bb$par[1]), val = bb$value,
       conv = bb$convergence,
       r = if (sd(g$m) > 0 && sd(g$f) > 0) cor(g$m, g$f) else NA_real_,
       gsd = sd(g$m - g$f),
       jd = as.integer(!is.na(cor(g$m, g$f)) && cor(g$m, g$f) <= r_obs &&
                       sd(g$m - g$f) >= gsd_obs),
       ## symmetric variant: |r| no larger than the
       ## observed |r|, i.e. near-zero association, rather than the
       ## one-sided lower tail (which also counts strongly negative r)
       js = as.integer(!is.na(cor(g$m, g$f)) &&
                       abs(cor(g$m, g$f)) <= abs(r_obs) &&
                       sd(g$m - g$f) >= gsd_obs),
       m = g$m, f = g$f)
}, .options = furrr_options(seed = TRUE), .progress = TRUE)
## optimization audit: ALL replicates of every cell, 30 extra wide
## starts each
N_AUD_VAL <- N_REP_VAL
aud_items <- unlist(lapply(seq_len(nrow(val_cells)), function(ci)
  (ci - 1) * N_REP_VAL + seq_len(N_AUD_VAL)))
AUDV_STARTS <- lapply(seq_along(aud_items), function(i) rand_starts_mix_wide(30))
val_aud <- future_map(seq_along(aud_items), function(k) {
  o <- val_out[[aud_items[k]]]
  st_mid <- c(qlogis(0.5), mean(o$m), mean(o$m - o$f),
              98, u_from_sd(6), 45, u_from_sd(20))
  fa <- fit_multistart(nll_mix, rbind(st_mid, AUDV_STARTS[[k]]), o$m, o$f,
                       maxit = 6000, parallel = FALSE)
  ba <- fa$best
  if (ba$convergence != 0) {
    b2 <- optim(ba$par, nll_mix, Mv = o$m, Fv = o$f, method = "Nelder-Mead",
                control = list(maxit = 20000, reltol = 1e-10))
    if (b2$value <= ba$value) ba <- b2
  }
  c(idx = aud_items[k], gap = max(0, o$val - ba$value),
    q_new = if (ba$value < o$val) p_from_u(ba$par[1]) else o$q,
    nll_new = min(ba$value, o$val),
    conv_new = if (ba$value < o$val) ba$convergence else o$conv)
}, .options = furrr_options(seed = FALSE), .progress = TRUE)
## assemble replicate table, applying audit improvements where found
vr <- data.frame(
  cell = vapply(val_out, `[[`, 0, "cell"),
  design = val_cells$design[vapply(val_out, `[[`, 0, "cell")],
  par = val_cells$par[vapply(val_out, `[[`, 0, "cell")],
  q_main = vapply(val_out, `[[`, 0, "q"),
  neg_loglik_main = vapply(val_out, `[[`, 0, "val"),
  convergence_main = vapply(val_out, `[[`, 0, "conv"),
  r = vapply(val_out, `[[`, 0, "r"),
  gap_sd = vapply(val_out, `[[`, 0, "gsd"),
  joint_extreme = vapply(val_out, `[[`, 0, "jd"),
  joint_extreme_sym = vapply(val_out, `[[`, 0, "js"))
vr$rep <- ((seq_len(nrow(vr)) - 1) %% N_REP_VAL) + 1   # cells are contiguous blocks
vr$audited <- FALSE; vr$audit_gap <- NA_real_
vr$q_final <- vr$q_main
vr$neg_loglik_final <- vr$neg_loglik_main
vr$convergence_final <- vr$convergence_main
for (a in val_aud) {
  i <- a[["idx"]]
  vr$audited[i] <- TRUE; vr$audit_gap[i] <- a[["gap"]]
  vr$q_final[i] <- a[["q_new"]]
  vr$neg_loglik_final[i] <- a[["nll_new"]]
  vr$convergence_final[i] <- a[["conv_new"]]
}
write.csv(vr, file.path(OUT, "validation_replicates.csv"), row.names = FALSE)
aud_by_cell <- do.call(rbind, lapply(seq_len(nrow(val_cells)), function(ci) {
  sa <- vr[vr$cell == ci & vr$audited, ]
  data.frame(design = val_cells$design[ci], par = val_cells$par[ci],
             n_audited = nrow(sa),
             n_gap_gt_0.01 = sum(sa$audit_gap > 0.01),
             max_gap = max(sa$audit_gap),
             max_abs_dq = max(abs(sa$q_final - sa$q_main)))
}))
write.csv(aud_by_cell, file.path(OUT, "validation_audit.csv"), row.names = FALSE)
val_summary <- do.call(rbind, lapply(seq_len(nrow(val_cells)), function(ci) {
  sv <- vr[vr$cell == ci, ]
  cal <- val_cal[[ci]]
  data.frame(design = val_cells$design[ci], par = val_cells$par[ci],
             L_star = cal[["L"]], S_star = cal[["S"]],
             sigmaF_star = cal[["sigF"]],
             ach_mid_mean = cal[["ach_mid"]], ach_fin_mean = cal[["ach_fin"]],
             ach_fin_sd = cal[["ach_fin_sd"]],
             n_rep = nrow(sv), n_converged = sum(sv$convergence_final == 0),
             n_joint_extreme = sum(sv$joint_extreme),
             share_joint_extreme = mean(sv$joint_extreme),
             joint_wilson_lo = wilson_ci(sum(sv$joint_extreme), nrow(sv))[1],
             joint_wilson_hi = wilson_ci(sum(sv$joint_extreme), nrow(sv))[2],
             n_joint_extreme_sym = sum(sv$joint_extreme_sym),
             share_joint_extreme_sym = mean(sv$joint_extreme_sym),
             joint_sym_wilson_lo = wilson_ci(sum(sv$joint_extreme_sym), nrow(sv))[1],
             joint_sym_wilson_hi = wilson_ci(sum(sv$joint_extreme_sym), nrow(sv))[2],
             mean_r = mean(sv$r, na.rm = TRUE), mean_gap_sd = mean(sv$gap_sd),
             q_mean = mean(sv$q_final), q_sd = sd(sv$q_final),
             q_median = median(sv$q_final),
             q_q10 = quantile(sv$q_final, .10), q_q90 = quantile(sv$q_final, .90),
             n_q_gt_0.5 = sum(sv$q_final > 0.5),
             n_q_gt_0.9 = sum(sv$q_final > 0.9),
             n_q_ge_0.965 = sum(sv$q_final >= 0.965),
             share_q_gt_0.5 = mean(sv$q_final > 0.5),
             share_q_gt_0.9 = mean(sv$q_final > 0.9),
             share_q_ge_0.965 = mean(sv$q_final >= 0.965))
}))
write.csv(val_summary, file.path(OUT, "validation_study.csv"), row.names = FALSE)
message("Validation study written.")
## Figure 2 prediction: pooled recorded gaps from the calibrated honest
## shared-shift generator (hetero_shift with omega = 0), censored + selected.
set.seed(20260808)
cal0 <- val_cal[[which(val_cells$design == "hetero_shift" & val_cells$par == 0)]]
gp_gaps <- future_map(seq_len(500), function(k) {
  g <- gen_val("hetero_shift", 0, cal0[["L"]], cal0[["S"]]); g$m - g$f
}, .options = furrr_options(seed = TRUE))
gp_pool <- unlist(gp_gaps)
dd <- density(gp_pool, n = 512)
write.csv(data.frame(x = dd$x, density = dd$y),
          file.path(OUT, "gap_prediction.csv"), row.names = FALSE)
write.csv(data.frame(
  L_star = cal0[["L"]], S_star = cal0[["S"]], sigma = SIGMA, tau = TAU,
  attrition = "observed", n_classes = 500,
  mean_recorded_gap_sd = mean(vapply(gp_gaps, sd, 0)),
  mean_gap = mean(gp_pool)),
  file.path(OUT, "gap_prediction_meta.csv"), row.names = FALSE)
message("Figure 2 gap prediction written.")

## ---------------------------------------------------------------------------
## 12j. Full bootstrap re-optimization and corrected per-replicate records
## ---------------------------------------------------------------------------
## A partial boundary audit cannot establish the corrected distribution,
## and corrected per-replicate values must be released. This
## section refits ALL 2,000 case-bootstrap replicates from the warm start
## plus ten wide starts each, applies every improvement, and writes one row
## per replicate with original and final estimate, objective, and
## convergence code. Figure 3 and the reported stability range use these
## corrected values.
set.seed(20260806)
message("Full bootstrap re-optimization (all 2,000 replicates) ...")
BREFIT_STARTS <- lapply(seq_len(B_BOOT), function(i) rand_starts_mix_wide(10))
bref <- future_map(seq_len(B_BOOT), function(b) {
  ii <- boot_idx[b, ]
  fa <- fit_multistart(nll_mix, rbind(z, BREFIT_STARTS[[b]]), M[ii], F_[ii],
                       maxit = 6000, parallel = FALSE)
  ba <- fa$best
  if (ba$convergence != 0) {
    b2 <- optim(ba$par, nll_mix, Mv = M[ii], Fv = F_[ii],
                method = "Nelder-Mead",
                control = list(maxit = 20000, reltol = 1e-10))
    if (b2$value <= ba$value) ba <- b2
  }
  improved <- ba$value < boot_val[b] - 1e-8
  c(q_final = if (improved) p_from_u(ba$par[1]) else boot_p[b],
    nll_final = min(ba$value, boot_val[b]),
    conv_final = if (improved) ba$convergence else boot_conv[b],
    gap = max(0, boot_val[b] - ba$value))
}, .options = furrr_options(seed = FALSE), .progress = TRUE)
bq_final    <- vapply(bref, `[[`, 0, "q_final")
bnll_final  <- vapply(bref, `[[`, 0, "nll_final")
bconv_final <- vapply(bref, `[[`, 0, "conv_final")
## Merge the Section-8 audit candidates, so that the
## corrected record always retains the best fit the pipeline has found for
## each replicate (best of: original warm+3 fit, audit ten-start fit, and
## the ten-wide-start refit above).
for (k in seq_len(nrow(audit))) {
  b <- audit$replicate[k]
  if (audit$audit_best_neg_loglik[k] < bnll_final[b] - 1e-12) {
    bq_final[b]    <- audit$audit_best_q[k]
    bnll_final[b]  <- audit$audit_best_neg_loglik[k]
    bconv_final[b] <- audit$audit_conv[k]
  }
}
bgap <- pmax(0, boot_val - bnll_final)
write.csv(data.frame(
  replicate = seq_len(B_BOOT),
  q_original = boot_p, nll_original = boot_val, conv_original = boot_conv,
  q_final = bq_final, nll_final = bnll_final, conv_final = bconv_final,
  improvement = bgap),
  file.path(OUT, "bootstrap_q_corrected.csv"), row.names = FALSE)
ok_corr <- bconv_final == 0
write.csv(data.frame(
  q_hat = p_hat, n_refit = B_BOOT, n_used = sum(ok_corr),
  n_improved_gt_0.01 = sum(bgap > 0.01), max_improvement = max(bgap),
  ci90_lo = quantile(bq_final[ok_corr], .05),
  ci90_hi = quantile(bq_final[ok_corr], .95),
  ci95_lo = quantile(bq_final[ok_corr], .025),
  ci95_hi = quantile(bq_final[ok_corr], .975),
  n_q_above_0.999 = sum(bq_final[ok_corr] > 0.999),
  note = "all replicates refit from warm + 10 wide starts, with Section-8 audit candidates merged so the best known fit is retained; per-replicate records in bootstrap_q_corrected.csv; stability range, not a confidence interval"),
  file.path(OUT, "bootstrap_summary_corrected.csv"), row.names = FALSE)
message(sprintf(
  "Bootstrap refit: %d improved > 0.01 (max %.2f); corrected 95%% range [%.4f, %.4f]; pile > 0.999: %d",
  sum(bgap > 0.01), max(bgap), quantile(bq_final[ok_corr], .025),
  quantile(bq_final[ok_corr], .975), sum(bq_final[ok_corr] > 0.999)))

## ---------------------------------------------------------------------------
## 12k. Power of the pairing permutation test at n = 59
## ---------------------------------------------------------------------------
## Failing to reject independence is not evidence that dependence is
## absent, so this section reports what association the Pearson
## permutation test of Section 12d could actually detect at this sample
## size, under this censoring and attrition. Classes are simulated with
## latent score pairs drawn bivariate normal at a correlation rho_latent
## swept over a grid; for each rho_latent, the location and shift are
## calibrated (as in the mean-matched null) so recorded finisher means
## match both observed averages; censoring and observed-midterm attrition
## are applied; and each class receives a two-sided Pearson permutation
## test (999 shuffles, add-one p-value) at alpha = 0.05. The rejection
## rate over 1,000 classes per rho_latent estimates power, with Wilson
## 95% intervals. The mean recorded finisher correlation is released
## alongside, because censoring and attrition attenuate it below
## rho_latent. At rho_latent = sigma^2/(sigma^2 + tau^2) this generator
## coincides with the mean-matched shared-shift null at the baseline
## constants.
set.seed(20260901)
message("Permutation-test power curve ...")
gen_pow <- function(L, S, rho) {
  z1 <- rnorm(86); z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(86)
  m_all <- pmin(pmax(L + V_CAL * z1, 0), 100)
  keep  <- order(-m_all, runif(86))[28:86]
  list(m = m_all[keep], f = pmin(pmax((L - S) + V_CAL * z2[keep], 0), 100))
}
cal_pow <- function(rho, n_cal = 300) {
  simm <- function(L, S) {
    v <- vapply(seq_len(n_cal), function(k) {
      g <- gen_pow(L, S, rho); c(mean(g$m), mean(g$f)) }, c(0, 0))
    rowMeans(v)
  }
  Ls <- seq(60, 120, by = 1.5)
  L1 <- Ls[which.min(abs(vapply(Ls, function(L) simm(L, 47)[1], 0) - mean(M)))]
  Ls2 <- seq(L1 - 1.5, L1 + 1.5, by = 0.25)
  L_star <- Ls2[which.min(abs(vapply(Ls2, function(L) simm(L, 47)[1], 0) - mean(M)))]
  Ss <- seq(10, 90, by = 1.5)
  S1 <- Ss[which.min(abs(vapply(Ss, function(S) simm(L_star, S)[2], 0) - mean(F_)))]
  Ss2 <- seq(S1 - 1.5, S1 + 1.5, by = 0.25)
  S_star <- Ss2[which.min(abs(vapply(Ss2, function(S) simm(L_star, S)[2], 0) - mean(F_)))]
  c(L = L_star, S = S_star)
}
perm_reject <- function(m, f, n_perm = 999L, alpha = 0.05) {
  r_obs <- suppressWarnings(cor(m, f))
  if (!is.finite(r_obs)) return(c(NA, NA))
  rp <- vapply(seq_len(n_perm), function(k)
    suppressWarnings(cor(m, sample(f))), 0)
  rp <- rp[is.finite(rp)]
  c((1 + sum(abs(rp) >= abs(r_obs))) / (length(rp) + 1) <= alpha, r_obs)
}
POW_RHOS      <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
N_POW_CLASSES <- 1000L
pow_rows <- lapply(POW_RHOS, function(rho) {
  cal <- cal_pow(rho)
  res <- vapply(seq_len(N_POW_CLASSES), function(k) {
    g <- gen_pow(cal["L"], cal["S"], rho)
    c(perm_reject(g$m, g$f), mean(g$m), mean(g$f))
  }, c(0, 0, 0, 0))
  ok  <- !is.na(res[1, ])
  ci  <- wilson_ci(sum(res[1, ok]), sum(ok))
  data.frame(rho_latent = rho, n_classes = sum(ok),
             calibrated_L = cal["L"], calibrated_S = cal["S"],
             achieved_m_mean = mean(res[3, ok]),
             achieved_f_mean = mean(res[4, ok]),
             mean_r_recorded = mean(res[2, ok]),
             sd_r_recorded   = sd(res[2, ok]),
             power = mean(res[1, ok]),
             power_wilson_lo = ci[1], power_wilson_hi = ci[2])
})
pow <- do.call(rbind, pow_rows)
rownames(pow) <- NULL
pow$note <- paste("two-sided Pearson permutation test, 999 shuffles,",
                  "alpha = .05; margins calibrated per rho to both",
                  "observed averages; censoring and observed-midterm",
                  "attrition applied; power is a Monte Carlo estimate")
write.csv(pow, file.path(OUT, "power_curve.csv"), row.names = FALSE)
message("Power curve written.")

## ---------------------------------------------------------------------------
## 12l. Results manifest: current vs legacy outputs
## ---------------------------------------------------------------------------
## The manifest lists EVERY file this pipeline writes to results/,
## including session_info.txt and the manifest itself.
manifest <- data.frame(
  file = c("descriptives.csv", "verification_vs_press.csv",
           "likelihood_selftest.csv", "start_diagnostics.csv",
           "mixture_fit.csv", "model_comparison.csv",
           "model_comparison_full.csv", "product_margins_fit.csv",
           "copula_fit.csv", "copula_selftest.csv",
           "product_bound_sensitivity.csv",
           "copula_profile.csv", "profile_p.csv", "profile_p_ci.csv",
           "bootstrap_p.csv", "bootstrap_summary.csv",
           "bootstrap_multistart_audit.csv", "bootstrap_q_corrected.csv",
           "bootstrap_summary_corrected.csv", "sensitivity.csv",
           "calibration_sweep.csv", "influence_summary.csv",
           "rounding_sensitivity.csv", "simple_estimators.csv",
           "permutation_test.csv", "null_grid.csv", "null_summary.csv",
           "null_matched.csv", "unassisted_gap_profile.csv",
           "example_unassisted_class.csv", "fig1_stats.csv",
           "validation_study.csv", "validation_replicates.csv",
           "validation_audit.csv", "gap_prediction.csv",
           "gap_prediction_meta.csv", "mixture_corr_assisted.csv",
           "power_curve.csv",
           "session_info.txt", "results_manifest.csv"),
  status = c("current", "current", "current", "current",
             "current", "legacy: superseded by model_comparison_full.csv",
             "current", "current",
             "current", "current", "current",
             "current", "current (exploratory)", "current (exploratory)",
             "legacy: original refits; corrected values in bootstrap_q_corrected.csv",
             "legacy: superseded by bootstrap_summary_corrected.csv",
             "current (initial audit)", "current",
             "current", "legacy: limited grid superseded by calibration_sweep.csv (zeros-excluded fit still current)",
             "current", "current",
             "current", "current",
             "current", "current", "current",
             "current", "current",
             "current", "current",
             "current", "current",
             "current", "current",
             "current", "current",
             "current",
             "current (run record; written after the manifest)",
             "current (this file)"))
write.csv(manifest, file.path(OUT, "results_manifest.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 13. Session info
## ---------------------------------------------------------------------------
writeLines(c(capture.output(sessionInfo()),
             sprintf("Workers: %d (plan: multisession)", N_WORKERS),
             sprintf("Elapsed: %.1f minutes", (proc.time()[3] - t_start) / 60),
             sprintf("Completed: %s", format(Sys.time()))),
           file.path(OUT, "session_info.txt"))
plan(sequential)
message("Pipeline complete.")
