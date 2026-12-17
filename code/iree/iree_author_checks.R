library(stats)
library(utils)

output <- "submission/iree/tools/author-output"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

scores <- read.csv("data/ihe_finishers_scores.csv", check.names = FALSE,
                   fileEncoding = "UTF-8-BOM")
mid <- scores[["Midterm Score"]]
fin <- scores[["Final Exam Score"]]
stopifnot(length(mid) == 59L, length(fin) == 59L, !anyNA(mid), !anyNA(fin))
drop <- mid - fin

# Finding 3: write group summaries only.
groups <- list(all = rep(TRUE, length(mid)),
               midterm_at_least_80 = mid >= 80,
               midterm_80_to_below_100 = mid >= 80 & mid < 100,
               midterm_at_least_90 = mid >= 90,
               perfect_midterm = mid == 100,
               below_perfect_midterm = mid < 100,
               final_above_zero = fin > 0)
pairing <- do.call(rbind, lapply(names(groups), function(group) {
  keep <- groups[[group]]
  r <- if (sd(mid[keep]) > 0 && sd(fin[keep]) > 0) cor(mid[keep], fin[keep]) else NA_real_
  data.frame(group = group, n = sum(keep), pearson_r = r,
             final_mean = mean(fin[keep]))
}))
write.csv(pairing, file.path(output, "iree_pairing_checks.csv"), row.names = FALSE)

# Finding 5: recover the separate counts from the saved simulated classes.
replicates <- read.csv("results/validation_replicates.csv")
observed_r <- cor(mid, fin)
observed_drop_sd <- sd(drop)
replicates$r_low <- as.integer(!is.na(replicates$r) & replicates$r <= observed_r)
replicates$abs_r_low <- as.integer(!is.na(replicates$r) & abs(replicates$r) <= abs(observed_r))
replicates$sd_high <- as.integer(replicates$gap_sd >= observed_drop_sd)
replicates$both <- replicates$r_low * replicates$sd_high
replicates$both_sym <- replicates$abs_r_low * replicates$sd_high
replicates$n <- 1L
stopifnot(all(replicates$both == replicates$joint_extreme),
          all(replicates$both_sym == replicates$joint_extreme_sym))
counts <- aggregate(cbind(n, r_low, abs_r_low, sd_high, both, both_sym) ~ cell + design + par,
                    data = replicates, FUN = sum)
write.csv(counts, file.path(output, "iree_validation_threshold_counts.csv"), row.names = FALSE)

# Finding 16: replace only the unit-mismatched row in the draft audit copy.
press <- read.csv("results/verification_vs_press.csv", colClasses = "character")
row <- which(press$statistic == "within 10 points")
stopifnot(length(row) == 1L)
press$statistic[row] <- "within 10% of own midterm"
press$in_data[row] <- as.character(sum(10 * abs(drop) <= mid))
press$verdict[row] <- if (press$in_data[row] == press$press[row]) "count agrees" else "counts differ"
write.csv(press, file.path(output, "verification_vs_press.csv"), row.names = FALSE)
