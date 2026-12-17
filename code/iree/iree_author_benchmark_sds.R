library(stats)
library(utils)

# Reuse the saved location and shift in each cell. These are fresh draws.
set.seed(20261207)
grid <- read.csv("results/null_matched.csv")
stopifnot(nrow(grid) == 60L, all(grid$attrition %in% c("latent", "observed")))
n_sim <- 2000L

summaries <- lapply(seq_len(nrow(grid)), function(i) {
  cell <- grid[i, ]
  spread <- replicate(n_sim, {
    proficiency <- rnorm(86, cell$L_star, cell$sigma)
    mid <- pmin(pmax(proficiency + rnorm(86, 0, cell$tau), 0), 100)
    keep <- if (cell$attrition == "latent") {
      order(proficiency)[seq_len(59)]
    } else {
      order(-mid, runif(86))[28:86]
    }
    final <- pmin(pmax(proficiency[keep] - cell$S_star + rnorm(59, 0, cell$tau), 0), 100)
    c(midterm = sd(mid[keep]), final = sd(final))
  })
  data.frame(tau = cell$tau, sigma = cell$sigma, attrition = cell$attrition,
             saved_location = cell$L_star, saved_total_shift = cell$S_star,
             n_classes = n_sim, midterm_sd_mean = mean(spread["midterm", ]),
             final_sd_mean = mean(spread["final", ]),
             midterm_sd_monte_carlo_se = sd(spread["midterm", ]) / sqrt(n_sim),
             final_sd_monte_carlo_se = sd(spread["final", ]) / sqrt(n_sim))
})
output <- "submission/iree/tools/author-output"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, summaries),
          file.path(output, "iree_mean_matched_recorded_sds.csv"), row.names = FALSE)
