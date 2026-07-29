#!/usr/bin/env Rscript
################################################################################
# serrano_figures.R
#
# Generates the four manuscript figures from the outputs of
# serrano_data_pipeline.R (run that first) and the released dataset.
# Base R graphics only; no packages. Run from the project root:
#
#     Rscript code/serrano_figures.R
#
# Writes, into figures/, each of the four figures TWICE:
#   figN_*.png  raster, >= 300 dpi at 170 mm (full-page) final width
#   figN_*.pdf  vector, drawn at exactly 170 mm final width, fonts embedded
# The two devices render identical geometry; the PDF's pointsize is scaled so
# that the vector version reproduces the raster version's appearance at the
# journal's final print width. Springer Nature / IJEI prefer vector PDF; the
# PNGs are retained for the preprint, README, and any raster-only venue.
#
# Figure conventions (accessibility): no titles embedded in images (captions
# live in the manuscript), all text pure black, large type. Marks use one
# colorblind-safe blue (#2A78D6) plus red (#E34948) for a single model curve.
################################################################################

BLUE <- "#2A78D6"; RED <- "#E34948"; GREY <- "#D9D9D9"

OUTDIR <- "figures"
dir.create(OUTDIR, showWarnings = FALSE)

## Journal full-page figure width (Springer Nature: 170 mm), in inches.
SN_WIDTH_IN <- 170 / 25.4
PNG_RES     <- 200          # raster resolution of the design canvas
PNG_PTSIZE  <- 12           # R's default device pointsize

## emit(): render one figure to both devices from a single drawing function.
## `wpx`/`hpx` define the design canvas in pixels at PNG_RES dots per inch.
emit <- function(stem, wpx, hpx, draw) {
  design_w_in <- wpx / PNG_RES
  design_h_in <- hpx / PNG_RES
  scale       <- SN_WIDTH_IN / design_w_in   # design canvas -> 170 mm

  png(file.path(OUTDIR, paste0(stem, ".png")),
      width = wpx, height = hpx, res = PNG_RES)
  draw()
  dev.off()

  ## cairo_pdf embeds its fonts, which the journal requires; the base pdf()
  ## device references the non-embedded base-14 fonts instead. Fall back only
  ## if this build of R was compiled without cairo.
  pdf_path <- file.path(OUTDIR, paste0(stem, ".pdf"))
  if (isTRUE(capabilities("cairo"))) {
    cairo_pdf(pdf_path, width = SN_WIDTH_IN, height = design_h_in * scale,
              pointsize = PNG_PTSIZE * scale)
  } else {
    warning("cairo unavailable: ", pdf_path,
            " will not have embedded fonts; embed them before submission.")
    pdf(pdf_path, width = SN_WIDTH_IN, height = design_h_in * scale,
        pointsize = PNG_PTSIZE * scale, useDingbats = FALSE)
  }
  draw()
  dev.off()

  invisible(NULL)
}

dat <- read.csv("data/ihe_finishers_scores.csv", check.names = FALSE,
                fileEncoding = "UTF-8-BOM")
stopifnot(identical(names(dat), c("Student", "Midterm Score", "Final Exam Score")))
M <- as.numeric(dat[["Midterm Score"]]); F_ <- as.numeric(dat[["Final Exam Score"]])
gap <- M - F_
ex <- read.csv("results/example_unassisted_class.csv")

## panel helper: scatter of final vs midterm with y = x +/- 10 band.
## Duplicate (midterm, final) pairs are drawn once with the marker area
## scaled by multiplicity, so ceiling pile-ups stay visible.
panel_scatter <- function(m, f, tag) {
  plot(NULL, xlim = c(0, 104), ylim = c(-3, 104), xlab = "Midterm score",
       ylab = "Final exam score", cex.lab = 1.35, cex.axis = 1.2, las = 1)
  grid(col = GREY, lty = 1, lwd = 0.8)
  polygon(c(-20, 120, 120, -20), c(-30, 110, 130, -10), col = adjustcolor(GREY, 0.5),
          border = NA)
  abline(0, 1, col = "black", lwd = 1)
  agg <- aggregate(list(k = rep(1, length(m))),
                   by = list(m = m, f = f), FUN = sum)
  points(agg$m, agg$f, pch = 21, bg = adjustcolor(BLUE, 0.85), col = "white",
         cex = 1.6 * sqrt(agg$k), lwd = 1.2)
  text(2, 100, tag, font = 2, cex = 1.6, adj = c(0, 1))
  box()
}

## ---------------------------------------------------------------- Figure 1
emit("fig1_real_vs_model", 2200, 1100, function() {
par(mfrow = c(1, 2), mar = c(4.5, 4.6, 1, 1), mgp = c(2.9, 0.8, 0))
panel_scatter(ex$mid, ex$fin, "(a)")
panel_scatter(M, F_, "(b)")
})

## ---------------------------------------------------------------- Figure 2
gpred <- read.csv("results/gap_prediction.csv")
emit("fig2_gap_distribution", 1900, 1050, function() {
par(mar = c(4.5, 4.6, 1, 1), mgp = c(2.9, 0.8, 0))
h <- hist(gap, breaks = seq(-10, 105, 5), plot = FALSE)
plot(h, col = BLUE, border = "white", main = "",
     xlab = "Score drop from midterm to final (points)",
     ylab = "Number of students", ylim = c(0, 14),
     cex.lab = 1.35, cex.axis = 1.2, las = 1)
grid(col = GREY, lty = 1, lwd = 0.8)
plot(h, col = BLUE, border = "white", add = TRUE)   # redraw over grid
## shared-shift assistance-free prediction at tau = 7 from the CENSORED,
## attrition-aware simulation (pipeline Sec. 12i), scaled to counts
lines(gpred$x, gpred$density * length(gap) * 5, col = RED, lwd = 3.5)
legend("topright", legend = c("observed changes",
                              expression(paste("simulated shared-shift prediction, ", tau == 7))),
       col = c(BLUE, RED), pch = c(15, NA), lty = c(NA, 1), lwd = c(NA, 3.5),
       pt.cex = 2, cex = 1.2, bty = "n", text.col = "black")
box()
})

## ---------------------------------------------------------------- Figure 3
if (file.exists("results/bootstrap_q_corrected.csv")) {
  bp <- read.csv("results/bootstrap_q_corrected.csv")   # corrected refits
  boot <- bp$q_final[bp$conv_final == 0]
} else {
  bp <- read.csv("results/bootstrap_p.csv")
  pcol <- if ("q" %in% names(bp)) bp$q else bp$p
  boot <- if ("convergence" %in% names(bp)) pcol[bp$convergence == 0] else pcol
}
bs <- if (file.exists("results/bootstrap_summary_corrected.csv")) {
  read.csv("results/bootstrap_summary_corrected.csv")   # audit-corrected range
} else read.csv("results/bootstrap_summary.csv")
emit("fig3_bootstrap", 1900, 1000, function() {
par(mar = c(4.5, 4.6, 1, 1), mgp = c(2.9, 0.8, 0))
lo <- floor(min(boot) / 0.005) * 0.005     # span all replicates
h <- hist(boot, breaks = seq(lo, 1.0025, 0.005), plot = FALSE)
plot(h, col = NA, border = NA, main = "",
     xlab = expression(paste("Mixture index  ", hat(q), "  among the 59 finishers")),
     ylab = "Bootstrap replicates (of 2,000)",
     cex.lab = 1.35, cex.axis = 1.2, las = 1, xlim = c(min(0.80, lo), 1.005))
grid(col = GREY, lty = 1, lwd = 0.8)
rect(bs$ci95_lo, 0, bs$ci95_hi, max(h$counts) * 1.02,
     col = adjustcolor(GREY, 0.55), border = NA)
plot(h, col = BLUE, border = "white", add = TRUE)
abline(v = if ("q_hat" %in% names(bs)) bs$q_hat else bs$p_hat, col = "black", lwd = 2.5)
legend("topleft", legend = c("full-data estimate", "95% stability range (case resampling)"),
       col = c("black", adjustcolor(GREY, 0.8)), lty = c(1, NA), lwd = c(2.5, NA),
       pch = c(NA, 15), pt.cex = 2, cex = 1.2, bty = "n", text.col = "black")
box()
})

## ---------------------------------------------------------------- Figure 4
## Fitted mixture index across the full calibration sweep,
## plotted against the implied test-retest reliability of each cell.
cs <- read.csv("results/calibration_sweep.csv")
emit("fig4_calibration", 1900, 1050, function() {
par(mar = c(4.5, 4.6, 1, 1), mgp = c(2.9, 0.8, 0))
plot(NULL, xlim = c(0.1, 0.95), ylim = c(0, 1.02),
     xlab = expression(paste("Implied reliability  ", sigma^2/(sigma^2 + tau^2))),
     ylab = expression(paste("Fitted mixture index  ", hat(q))),
     cex.lab = 1.35, cex.axis = 1.2, las = 1)
grid(col = GREY, lty = 1, lwd = 0.8)
sig_pch <- c("9" = 24, "12" = 21, "15" = 22)
for (sg in c(9, 12, 15)) {
  d <- cs[cs$sigma == sg, ]; d <- d[order(d$implied_reliability), ]
  lines(d$implied_reliability, d$q_hat, col = BLUE, lwd = 2)
  points(d$implied_reliability, d$q_hat, pch = sig_pch[[as.character(sg)]],
         bg = BLUE, col = "white", cex = 1.5, lwd = 1.1)
}
b <- cs[cs$sigma == 12 & cs$tau == 7, ]
points(b$implied_reliability, b$q_hat, pch = 21, bg = RED, col = "white",
       cex = 1.9, lwd = 1.2)
legend("bottomright", legend = c(expression(sigma == 9), expression(sigma == 12),
                                 expression(sigma == 15), "baseline calibration"),
       pch = c(24, 21, 22, 21), pt.bg = c(BLUE, BLUE, BLUE, RED),
       col = "white", pt.cex = 1.5, cex = 1.2, bty = "n", text.col = "black")
box()
})

message("Figures written to ", OUTDIR, "/ (PNG and vector PDF).")
