library(grDevices)
library(graphics)
library(stats)
library(utils)

output <- "submission/iree/tools/author-output"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
scores <- read.csv("data/ihe_finishers_scores.csv", check.names = FALSE,
                   fileEncoding = "UTF-8-BOM")
mid <- scores[["Midterm Score"]]
fin <- scores[["Final Exam Score"]]
stopifnot(length(mid) == 59L, length(fin) == 59L, !anyNA(mid), !anyNA(fin))
pairs <- aggregate(list(count = rep.int(1L, length(mid))),
                   by = list(midterm = mid, final = fin), FUN = sum)

plot_pairs <- function(x_limits, x_ticks, heading) {
  plot(NULL, xlim = x_limits, ylim = c(-2, 102), xaxs = "i", yaxs = "i",
       xaxt = "n", xlab = "Midterm score", ylab = "Final exam score",
       main = heading, las = 1)
  axis(1, at = x_ticks)
  abline(h = seq(0, 100, 20), v = x_ticks, col = "#E1E1E1")
  abline(a = 0, b = 1, col = "#606060", lty = 2)
  points(pairs$midterm, pairs$final, pch = 21,
         bg = adjustcolor("#2A78D6", alpha.f = 0.85), col = "white",
         cex = 1.15 * sqrt(pairs$count), lwd = 0.8)
  box()
}

pdf(file.path(output, "observed-pairs.pdf"), width = 8.2, height = 4.2,
    title = "Paired examination scores")
par(mfrow = c(1, 2), mar = c(4.1, 4.3, 2.3, 0.9), mgp = c(2.45, 0.7, 0))
plot_pairs(c(-2, 102), seq(0, 100, 20), "All midterms")
plot_pairs(c(79.5, 100.7), seq(80, 100, 5), "Midterms 80 to 100")
invisible(dev.off())

density_curve <- read.csv("results/gap_prediction.csv")
pdf(file.path(output, "fig2_gap_distribution.pdf"), width = 7.6, height = 4.2,
    title = "Recorded and simulated score changes")
par(mar = c(4.3, 4.5, 0.9, 1), mgp = c(2.7, 0.7, 0))
hist(mid - fin, breaks = seq(-10, 105, 5), freq = TRUE, col = "#2A78D6",
     border = "white", main = "", xlab = "Midterm minus final (points)",
     ylab = "Number of students", ylim = c(0, 14), las = 1)
lines(density_curve$x, density_curve$density * length(mid) * 5,
      lwd = 2, col = "#B64135")
legend("topright", legend = c("Recorded changes", "Simulated shared-shift comparison"),
       col = c("#2A78D6", "#B64135"), pch = c(15, NA), lty = c(NA, 1),
       lwd = c(NA, 2), bty = "n")
box()
invisible(dev.off())
