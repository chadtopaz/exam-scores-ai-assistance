library(stats)
library(utils)

local({
  output <- "submission/iree/tools/author-output"
  scores <- read.csv("data/ihe_finishers_scores.csv", check.names = FALSE,
                     fileEncoding = "UTF-8-BOM")
  mid <- scores[["Midterm Score"]]
  fin <- scores[["Final Exam Score"]]
  stopifnot(length(mid) == 59L, length(fin) == 59L,
            all(is.finite(mid)), all(is.finite(fin)))
  restricted <- mid >= 80
  observed <- c(mid_mean = mean(mid), final_mean = mean(fin), mid_sd = sd(mid),
                final_sd = sd(fin), ceiling_share = mean(mid == 100),
                floor_share = mean(fin == 0), r = cor(mid, fin),
                spearman = cor(mid, fin, method = "spearman"),
                restricted_n = sum(restricted), restricted_r = cor(mid[restricted], fin[restricted]),
                change_sd = sd(mid - fin))
  SIGMA <- 12
  TAU <- 7
  n_calibration <- 400L

  # §10b of the pipeline. The latent and observed rules preserve the order
  # of draws and score generation. C3 changes only how the 27 leavers are chosen.
  gen_benchmark <- function(sigma, tau, attrition, L, S) {
    eta <- rnorm(86, L, sigma)
    m_all <- pmin(pmax(eta + rnorm(86, 0, tau), 0), 100)
    if (attrition == "latent") {
      keep <- order(eta)[1:59]
    } else if (attrition == "observed") {
      keep <- order(-m_all, runif(86))[28:86]
    } else {
      stopifnot(attrition == "mixed")
      leavers <- sample.int(86L, 27L, replace = FALSE, prob = ifelse(m_all == 100, 4, 1))
      keep <- setdiff(seq_len(86L), leavers)
    }
    m <- m_all[keep]
    f <- pmin(pmax(eta[keep] - S + rnorm(59, 0, tau), 0), 100)
    list(m = m, f = f, leaver_perfect_share = mean(m_all[-keep] == 100))
  }

  # gen_val from §12i, with the pipeline's baseline SIGMA and TAU above.
  # Keep this generator independent of the calibration and diagnostic code.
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

  # Repeat the same random stream at each trial point within a calibration,
  # then evaluate on a different stream. The generated scores at each point
  # still use the same censoring and selection as the main evaluation.
  calibration_moments <- function(draw, seed) {
    set.seed(seed)
    moments <- replicate(n_calibration, {
      scores <- draw()
      c(mid_mean = mean(scores$m), final_mean = mean(scores$f), final_sd = sd(scores$f))
    })
    rowMeans(moments)
  }

  match_target <- function(moment, target, interval) {
    uniroot(function(parameter) unname(moment(parameter) - target),
            interval = interval, tol = 0.02)$root
  }

  correlation <- function(m, f, method = "pearson") {
    if (length(m) >= 2L && sd(m) > 0 && sd(f) > 0) cor(m, f, method = method) else NA_real_
  }
  mean_if_available <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  sd_mcse <- function(x) sd(x) / sqrt(length(x))
  wilson <- function(count, denominator) {
    if (denominator == 0L) return(c(NA_real_, NA_real_))
    z <- qnorm(0.975)
    p <- count / denominator
    d <- 1 + z^2 / denominator
    c(pmax(0, (p + z^2 / (2 * denominator) -
                z * sqrt(p * (1 - p) / denominator + z^2 / (4 * denominator^2))) / d),
      pmin(1, (p + z^2 / (2 * denominator) +
                z * sqrt(p * (1 - p) / denominator + z^2 / (4 * denominator^2))) / d))
  }

  cell <- function(family, design, setting, sigma, tau, attrition, L, S,
                   sigma_final = NA_real_, saved_low_r = NA_integer_,
                   saved_n_classes = NA_integer_, calibration = "saved",
                   calibration_seed = NA_integer_, cal_check = NULL) {
    if (is.null(cal_check)) {
      cal_check <- c(mid_mean = NA_real_, final_mean = NA_real_, final_sd = NA_real_)
    }
    data.frame(family = family, design = design, setting = setting, sigma = sigma,
               tau = tau, attrition = attrition, location = L, shift = S,
               final_proficiency_sd = sigma_final,
               calibration = calibration, calibration_seed = calibration_seed,
               calibration_trials = if (is.na(calibration_seed)) NA_integer_ else n_calibration,
               calibration_midterm_mean = unname(cal_check["mid_mean"]),
               calibration_final_mean = unname(cal_check["final_mean"]),
               calibration_final_sd = unname(cal_check["final_sd"]),
               saved_low_r = saved_low_r, saved_n_classes = saved_n_classes)
  }

  evaluate <- function(parameters, draw, n, seed) {
    set.seed(seed)
    samples <- t(vapply(seq_len(n), function(i) {
      pair <- draw()
      eligible <- pair$m >= 80
      leaver_share <- pair$leaver_perfect_share
      if (is.null(leaver_share)) leaver_share <- NA_real_
      c(r = correlation(pair$m, pair$f),
        spearman = correlation(pair$m, pair$f, method = "spearman"),
        restricted_r = correlation(pair$m[eligible], pair$f[eligible]),
        restricted_n = sum(eligible),
        mid_mean = mean(pair$m), final_mean = mean(pair$f),
        mid_sd = sd(pair$m), final_sd = sd(pair$f), change_sd = sd(pair$m - pair$f),
        ceiling_share = mean(pair$m == 100), floor_share = mean(pair$f == 0),
        leaver_perfect_share = leaver_share)
    }, numeric(12L)))
    samples <- as.data.frame(samples)
    valid_r <- is.finite(samples$r)
    valid_rank <- is.finite(samples$spearman)
    valid_restricted <- is.finite(samples$restricted_r)
    low <- valid_r & samples$r <= observed[["r"]]
    near_zero <- valid_r & abs(samples$r) <= abs(observed[["r"]])
    low_rank <- valid_rank & samples$spearman <= observed[["spearman"]]
    low_restricted <- valid_restricted & samples$restricted_r <= observed[["restricted_r"]]
    spread <- samples$change_sd >= observed[["change_sd"]]
    counts <- c(low_r = sum(low), near_zero_r = sum(near_zero), low_spearman = sum(low_rank),
                low_restricted_r = sum(low_restricted), large_change_sd = sum(spread),
                joint = sum(low & spread), joint_symmetric = sum(near_zero & spread))
    denominators <- c(sum(valid_r), sum(valid_r), sum(valid_rank), sum(valid_restricted),
                      n, sum(valid_r), sum(valid_r))
    summary <- cbind(parameters, data.frame(
      evaluation_seed = seed, n_classes = n,
      valid_r = sum(valid_r), undefined_r = n - sum(valid_r),
      valid_spearman = sum(valid_rank), undefined_spearman = n - sum(valid_rank),
      valid_restricted_r = sum(valid_restricted),
      undefined_restricted_r = n - sum(valid_restricted),
      restricted_n_mean = mean(samples$restricted_n), restricted_n_min = min(samples$restricted_n),
      restricted_n_max = max(samples$restricted_n),
      n_below_80_mean = 59 - mean(samples$restricted_n),
      observed_r = observed[["r"]], observed_spearman = observed[["spearman"]],
      observed_restricted_n = observed[["restricted_n"]],
      observed_restricted_r = observed[["restricted_r"]],
      observed_change_sd = observed[["change_sd"]],
      observed_midterm_sd = observed[["mid_sd"]], observed_final_sd = observed[["final_sd"]],
      observed_midterm_mean = observed[["mid_mean"]], observed_final_mean = observed[["final_mean"]],
      observed_midterm_ceiling_share = observed[["ceiling_share"]],
      observed_final_floor_share = observed[["floor_share"]],
      mean_r = mean_if_available(samples$r), mean_spearman = mean_if_available(samples$spearman),
      mean_restricted_r = mean_if_available(samples$restricted_r),
      midterm_mean = mean(samples$mid_mean), final_mean = mean(samples$final_mean),
      midterm_sd_mean = mean(samples$mid_sd), final_sd_mean = mean(samples$final_sd),
      midterm_sd_mcse = sd_mcse(samples$mid_sd), final_sd_mcse = sd_mcse(samples$final_sd),
      change_sd_mean = mean(samples$change_sd),
      midterm_ceiling_share = mean(samples$ceiling_share),
      final_floor_share = mean(samples$floor_share),
      leaver_perfect_share = mean_if_available(samples$leaver_perfect_share)
    ))
    for (i in seq_along(counts)) {
      name <- names(counts)[i]
      limits <- wilson(counts[[i]], denominators[[i]])
      summary[[name]] <- counts[[i]]
      summary[[paste0(name, "_denominator")]] <- denominators[[i]]
      summary[[paste0(name, "_wilson_lo")]] <- limits[1L]
      summary[[paste0(name, "_wilson_hi")]] <- limits[2L]
    }
    summary
  }

  grid <- read.csv("results/null_matched.csv")
  stress <- read.csv("results/validation_study.csv")
  saved_draws <- read.csv("results/validation_replicates.csv")
  stopifnot(nrow(grid) == 60L, nrow(stress) == 12L, nrow(saved_draws) == 3600L)
  displayed <- (grid$sigma == 12 & grid$tau %in% c(7, 12, 14, 16)) |
               (grid$sigma == 9 & grid$tau == 12)
  selected <- grid[displayed, ]
  stopifnot(nrow(selected) == 10L, all(table(selected$attrition) == 5L))

  message("C4: evaluating the five displayed grid settings under each selection rule.")
  grid_checks <- do.call(rbind, lapply(seq_len(nrow(selected)), function(i) {
    row <- selected[i, ]
    parameters <- cell("C4_grid", "mean_matched", NA_real_, row$sigma, row$tau,
                       row$attrition, row$L_star, row$S_star,
                       saved_low_r = row$n_r_as_low, saved_n_classes = 2000L)
    draw <- function() gen_benchmark(row$sigma, row$tau, row$attrition, row$L_star, row$S_star)
    evaluate(parameters, draw, 2000L, 202612200L + i)
  }))

  message("C4: evaluating the twelve saved stress-test settings.")
  stress_checks <- do.call(rbind, lapply(seq_len(nrow(stress)), function(i) {
    row <- stress[i, ]
    saved <- saved_draws[saved_draws$design == row$design & saved_draws$par == row$par, ]
    stopifnot(nrow(saved) == row$n_rep)
    saved_count <- sum(saved$r <= observed[["r"]], na.rm = TRUE)
    parameters <- cell("C4_stress", row$design, row$par, SIGMA, TAU, "observed",
                       row$L_star, row$S_star,
                       sigma_final = if (row$design == "construct_overlap") row$sigmaF_star else NA_real_,
                       saved_low_r = saved_count, saved_n_classes = row$n_rep,
                       cal_check = c(mid_mean = row$ach_mid_mean, final_mean = row$ach_fin_mean,
                                     final_sd = row$ach_fin_sd))
    draw <- function() gen_val(row$design, row$par, row$L_star, row$S_star, row$sigmaF_star)
    evaluate(parameters, draw, row$n_rep, 202612300L + i)
  }))

  message("C1: calibrating the two new comparators and three overlap anchors.")
  common_midterm_seed <- 202612400L
  # All C1 rows have the same midterm distribution and selection at any L.
  L <- match_target(function(location) {
    calibration_moments(function() gen_val("hetero_shift", 0, location, 47),
                        common_midterm_seed)[["mid_mean"]]
  }, observed[["mid_mean"]], c(60, 135))
  anchors <- data.frame(design = c("hetero_shift", rep("construct_overlap", 4L)),
                        lambda = c(NA_real_, 1, 0.50, 0.25, 0))
  comparators <- do.call(rbind, lapply(seq_len(nrow(anchors)), function(i) {
    design <- anchors$design[i]
    lambda <- anchors$lambda[i]
    calibration_seed <- 202612410L + i
    generate <- function(scale, shift) {
      if (design == "hetero_shift") {
        gen_val(design, scale, L, shift)
      } else {
        gen_val(design, lambda, L, shift, scale)
      }
    }
    # Re-match the recorded final mean at every trial SD because censoring
    # couples the two targets. Scale is omega or the final proficiency SD.
    match_shift <- function(scale) {
      match_target(function(shift) {
        calibration_moments(function() generate(scale, shift), calibration_seed)[["final_mean"]]
      }, observed[["final_mean"]], c(-150, 250))
    }
    scale <- match_target(function(scale) {
      shift <- match_shift(scale)
      calibration_moments(function() generate(scale, shift), calibration_seed)[["final_sd"]]
    }, observed[["final_sd"]], c(0, 80))
    shift <- match_shift(scale)
    draw <- function() generate(scale, shift)
    parameters <- cell("C1", design, if (design == "hetero_shift") scale else lambda,
                       SIGMA, TAU, "observed", L, shift,
                       sigma_final = if (design == "construct_overlap") scale else NA_real_,
                       calibration = "common recorded means and final SD",
                       calibration_seed = calibration_seed,
                       cal_check = calibration_moments(draw, calibration_seed))
    evaluate(parameters, draw, 2000L, 202612500L + i)
  }))

  message("C3: evaluating the prespecified weighted attrition rule.")
  mixed <- do.call(rbind, lapply(c(7L, 12L, 16L), function(tau) {
    seed <- 202612600L + tau
    generate <- function(location, shift) gen_benchmark(SIGMA, tau, "mixed", location, shift)
    location <- match_target(function(L) {
      calibration_moments(function() generate(L, 47), seed)[["mid_mean"]]
    }, observed[["mid_mean"]], c(60, 135))
    shift <- match_target(function(S) {
      calibration_moments(function() generate(location, S), seed)[["final_mean"]]
    }, observed[["final_mean"]], c(-150, 250))
    draw <- function() generate(location, shift)
    parameters <- cell("C3", "mean_matched", NA_real_, SIGMA, tau, "mixed",
                       location, shift, calibration = "recorded means under weighted attrition",
                       calibration_seed = seed, cal_check = calibration_moments(draw, seed))
    evaluate(parameters, draw, 2000L, 202612700L + tau)
  }))
  references <- grid_checks[grid_checks$sigma == SIGMA & grid_checks$attrition == "observed" &
                              grid_checks$tau %in% c(7, 12, 16), ]
  stopifnot(nrow(comparators) == 5L, nrow(mixed) == 3L, nrow(references) == 3L)
  mixed_comparison <- rbind(mixed, references)
  mixed_comparison <- mixed_comparison[order(mixed_comparison$tau, mixed_comparison$attrition), ]

  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(comparators, file.path(output, "iree_feedback_comparators.csv"), row.names = FALSE)
  write.csv(rbind(grid_checks, stress_checks, comparators),
            file.path(output, "iree_feedback_pairing_sensitivity.csv"), row.names = FALSE)
  write.csv(mixed_comparison, file.path(output, "iree_feedback_mixed_selection.csv"), row.names = FALSE)
})
