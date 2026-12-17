library(stats)
library(utils)

local({
  result <- function(name) read.csv(file.path("results", paste0(name, ".csv")))
  output <- "submission/iree/tools/author-output"
  scores <- read.csv("data/ihe_finishers_scores.csv", check.names = FALSE,
                     fileEncoding = "UTF-8-BOM")
  mid <- scores[["Midterm Score"]]
  fin <- scores[["Final Exam Score"]]
  n <- length(mid)
  stopifnot(n == 59L, length(fin) == n, all(is.finite(mid)), all(is.finite(fin)))
  r_obs <- cor(mid, fin)
  gap_sd_obs <- sd(mid - fin)
  level <- 0.95

  # B1. Resample pairs as units. Both intervals assume independent student pairs.
  set.seed(202612071)
  n_boot <- 10000L
  boot_r <- replicate(n_boot, {
    i <- sample.int(n, n, replace = TRUE)
    if (sd(mid[i]) > 0 && sd(fin[i]) > 0) cor(mid[i], fin[i]) else NA_real_
  })
  valid_boot <- is.finite(boot_r)
  stopifnot(sum(valid_boot) > 0L)
  pearson_interval <- quantile(boot_r[valid_boot], c(0.025, 0.975), names = FALSE)
  perfect <- mid == 100
  contrast <- t.test(fin[perfect], fin[!perfect], conf.level = level)
  recorded <- data.frame(
    statistic = c("pearson", "mean_final_perfect_minus_nonperfect"),
    estimate = c(r_obs, mean(fin[perfect]) - mean(fin[!perfect])),
    lower_95 = c(pearson_interval[1L], contrast$conf.int[1L]),
    upper_95 = c(pearson_interval[2L], contrast$conf.int[2L]),
    method = c("paired-row percentile bootstrap", "Welch two-sample interval"),
    n_pairs = n, n_perfect = c(NA_integer_, sum(perfect)),
    n_nonperfect = c(NA_integer_, sum(!perfect)),
    requested_bootstrap = c(n_boot, NA_integer_),
    valid_bootstrap = c(sum(valid_boot), NA_integer_)
  )

  wilson <- function(count, denominator) {
    interval <- matrix(NA_real_, nrow = length(count), ncol = 2L)
    ok <- !is.na(count) & denominator > 0
    p <- count[ok] / denominator[ok]
    z <- qnorm(1 - (1 - level) / 2)
    d <- 1 + z^2 / denominator[ok]
    center <- (p + z^2 / (2 * denominator[ok])) / d
    half <- z * sqrt(p * (1 - p) / denominator[ok] +
                       z^2 / (4 * denominator[ok]^2)) / d
    interval[ok, ] <- cbind(pmax(0, center - half), pmin(1, center + half))
    interval
  }
  with_intervals <- function(table) {
    for (name in c("low_r", "near_zero_r", "large_change_sd", "joint", "joint_symmetric")) {
      denominator <- if (name == "large_change_sd") table$n_classes else table$n_valid_r
      limits <- wilson(table[[name]], denominator)
      table[[paste0(name, "_wilson_lo")]] <- limits[, 1L]
      table[[paste0(name, "_wilson_hi")]] <- limits[, 2L]
    }
    table
  }

  # B2 and B3. Grid means/boundary shares are evaluation summaries. The
  # validation file's ach_* fields come from the separate calibration check.
  grid <- result("null_matched")
  validation <- result("validation_study")
  reps <- result("validation_replicates")
  stopifnot(nrow(grid) == 60L, nrow(validation) == 12L, nrow(reps) == 3600L)
  grid_rows <- data.frame(
    design = "mean_matched", setting = NA_real_, sigma = grid$sigma, tau = grid$tau,
    attrition = grid$attrition, n_classes = 2000L, n_valid_r = 2000L - grid$n_degenerate,
    midterm_location = grid$L_star, total_shift = grid$S_star,
    calibration_target = "recorded means",
    moment_sample = "saved evaluation draws",
    midterm_mean = grid$ach_mid_mean, final_mean = grid$ach_fin_mean,
    calibration_check_final_sd = NA_real_,
    midterm_ceiling_share = grid$ach_ceiling_share, final_floor_share = grid$ach_floor_share,
    observed_midterm_ceiling_share = mean(perfect), observed_final_floor_share = mean(fin == 0),
    latent_midterm_sd = sqrt(grid$sigma^2 + grid$tau^2),
    latent_final_sd = sqrt(grid$sigma^2 + grid$tau^2),
    latent_r = grid$implied_reliability, mean_recorded_r = grid$r_mean,
    low_r = grid$n_r_as_low, near_zero_r = NA_integer_,
    large_change_sd = grid$n_gapsd_as_high, joint = grid$n_joint,
    joint_symmetric = NA_integer_,
    high_reliability_grid_check = grid$implied_reliability >= 0.6
  )
  validation_rows <- lapply(seq_len(nrow(validation)), function(i) {
    cell <- validation[i, ]
    draws <- reps[reps$design == cell$design & reps$par == cell$par, ]
    ok <- is.finite(draws$r)
    low <- ok & draws$r <= r_obs
    near_zero <- ok & abs(draws$r) <= abs(r_obs)
    spread <- draws$gap_sd >= gap_sd_obs
    joint <- sum(low & spread)
    joint_symmetric <- sum(near_zero & spread)
    stopifnot(nrow(draws) == cell$n_rep, joint == cell$n_joint_extreme,
              joint_symmetric == cell$n_joint_extreme_sym)
    # Provide analytical moments only for the independent-row designs.
    sigma <- 12
    tau <- 7
    mid_sd <- sqrt(sigma^2 + tau^2)
    final_sd <- latent_r <- NA_real_
    if (cell$design == "hetero_shift") {
      final_sd <- sqrt(sigma^2 + tau^2 + cell$par^2)
      latent_r <- sigma^2 / (mid_sd * final_sd)
    }
    if (cell$design == "construct_overlap") {
      final_sd <- sqrt(cell$sigmaF_star^2 + tau^2)
      latent_r <- cell$par * sigma * cell$sigmaF_star / (mid_sd * final_sd)
    }
    data.frame(
      design = cell$design, setting = cell$par, sigma = sigma, tau = tau,
      attrition = "observed", n_classes = cell$n_rep, n_valid_r = sum(ok),
      midterm_location = cell$L_star, total_shift = cell$S_star,
      calibration_target = if (cell$design == "construct_overlap") {
        "recorded means and final SD"
      } else {
        "recorded means"
      },
      moment_sample = "saved calibration-check draws",
      midterm_mean = cell$ach_mid_mean, final_mean = cell$ach_fin_mean,
      calibration_check_final_sd = cell$ach_fin_sd,
      midterm_ceiling_share = NA_real_, final_floor_share = NA_real_,
      observed_midterm_ceiling_share = mean(perfect), observed_final_floor_share = mean(fin == 0),
      latent_midterm_sd = mid_sd, latent_final_sd = final_sd, latent_r = latent_r,
      mean_recorded_r = cell$mean_r, low_r = sum(low), near_zero_r = sum(near_zero),
      large_change_sd = sum(spread), joint = joint, joint_symmetric = joint_symmetric,
      high_reliability_grid_check = NA
    )
  })
  calibration <- with_intervals(rbind(grid_rows, do.call(rbind, validation_rows)))
  high <- grid_rows[grid_rows$high_reliability_grid_check, ]
  for (rule in unique(high$attrition)) {
    rows <- high[high$attrition == rule, ]
    message(rule, " selection, reliability >= 0.6: ", nrow(rows),
            " grid cells, maximum low-r count ", max(rows$low_r), ".")
  }

  # B4 to B6. Audit the saved candidate fits, with no new fitting.
  fit <- result("mixture_fit")
  sweep <- result("calibration_sweep")
  free <- result("unassisted_gap_profile")
  early_audit <- result("bootstrap_multistart_audit")
  corrected <- result("bootstrap_summary_corrected")
  product <- result("product_margins_fit")
  copula <- result("copula_fit")
  profile <- result("copula_profile")
  factorization <- result("copula_selftest")
  sweep <- sweep[sweep$convergence == 0, ]
  free <- free[free$method == "censored bivariate, primary", ]
  profile_zero <- profile[profile$rho == 0, ]
  improved <- early_audit[early_audit$loglik_gap > 0.01, ]
  stopifnot(nrow(fit) == 1L, nrow(free) == 1L, nrow(profile_zero) == 1L,
            nrow(sweep) > 0L, nrow(improved) > 0L)
  q <- fit$q_hat
  shared_var <- fit$sigma^2 + fit$tau^2
  delta_mid <- fit$assisted_mid_mean - fit$unassisted_mid_mean
  delta_fin <- fit$assisted_fin_mean - (fit$unassisted_mid_mean - fit$S_u)
  between <- q * (1 - q)
  covariance <- (1 - q) * shared_var * fit$rho_calibration + between * delta_mid * delta_fin
  mid_var <- (1 - q) * shared_var + q * fit$assisted_mid_sd^2 + between * delta_mid^2
  fin_var <- (1 - q) * shared_var + q * fit$assisted_fin_sd^2 + between * delta_fin^2
  aicc <- function(nll, k) 2 * nll + 2 * k + 2 * k * (k + 1) / (n - k - 1)
  rows <- function(source, values) {
    data.frame(source = source, statistic = names(values), value = unname(values))
  }
  fit_audit <- rbind(
    rows("mixture_fit.csv", c(small_component_weight = 1 - q,
                             small_component_latent_midterm_mean = fit$unassisted_mid_mean,
                             overall_latent_r = covariance / sqrt(mid_var * fin_var))),
    rows("calibration_sweep.csv", c(cells = nrow(sweep), weight_min = min(sweep$q_hat),
                                  weight_max = max(sweep$q_hat),
                                  nll_min = min(sweep$neg_loglik), nll_max = max(sweep$neg_loglik),
                                  aicc_min = min(aicc(sweep$neg_loglik, 7)),
                                  aicc_max = max(aicc(sweep$neg_loglik, 7)))),
    rows("unassisted_gap_profile.csv", c(tau = free$tau_hat,
                                       implied_reliability = free$implied_test_retest_r,
                                       negative_log_likelihood = free$neg_loglik,
                                       aicc = aicc(free$neg_loglik, 3))),
    rows("bootstrap_multistart_audit.csv (initial fits)", c(n_audited = nrow(early_audit),
              n_improved_over_0.01 = nrow(improved), improved_gap_min = min(improved$loglik_gap),
              improved_gap_max = max(improved$loglik_gap),
              improved_original_weight_min = min(improved$stored_q),
              improved_original_weight_max = max(improved$stored_q),
              improved_weight_min = min(improved$audit_best_q),
              improved_weight_max = max(improved$audit_best_q))),
    rows("bootstrap_summary_corrected.csv (merged searches)", c(n_used = corrected$n_used,
              n_improved_over_0.01 = corrected$n_improved_gt_0.01,
              stability_lower_95 = corrected$ci95_lo, stability_upper_95 = corrected$ci95_hi,
              n_weight_above_0.999 = corrected$n_q_above_0.999)),
    rows("product_margins_fit.csv", c(starts = product$n_starts,
                                    starts_within_0.01 = product$starts_within_0.01)),
    rows("copula_fit.csv; pipeline selection of starts", c(starts = copula$n_starts,
              starts_within_0.01 = copula$starts_within_0.01,
              starts_with_product_margins = 8, starts_at_nested_product = 1,
              log_likelihood_gain = copula$nll_gain_vs_product)),
    rows("copula_profile.csv versus product_margins_fit.csv",
         c(absolute_nll_difference_at_zero = abs(profile_zero$neg_loglik - product$neg_loglik))),
    rows("copula_selftest.csv", c(absolute_nll_error_at_zero = factorization$abs_err,
                                 selftest_pass = factorization$pass))
  )

  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(recorded, file.path(output, "iree_feedback_recorded_uncertainty.csv"), row.names = FALSE)
  write.csv(calibration, file.path(output, "iree_feedback_calibration_audit.csv"), row.names = FALSE)
  write.csv(fit_audit, file.path(output, "iree_feedback_fit_audit.csv"), row.names = FALSE)
})
