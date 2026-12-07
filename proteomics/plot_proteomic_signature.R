#!/usr/bin/env Rscript
# Rscript proteomics/plot_proteomic_signature.R /controlled/full_results /new/path/Figure_5.pdf
# Vector scientific reconstruction; no borrowed smoking/liver illustrations.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply a completed result directory and a NEW .pdf filename.")
source_dir <- normalizePath(args[1], mustWork = TRUE)
destination <- normalizePath(args[2], mustWork = FALSE)
if (file.exists(destination)) stop("Refusing to overwrite an existing figure.")
if (tolower(tools::file_ext(destination)) != "pdf") stop("The output must be a .pdf file.")
if (!file.exists(file.path(source_dir, "COMPLETE.txt"))) stop("Analysis is incomplete.")
d <- read.csv(file.path(source_dir, "protein_principal_results.csv"))
m <- read.csv(file.path(source_dir, "overall_mediation.csv"))
top <- read.csv(file.path(source_dir, "Figure6_top10_source.csv"))
if (!capabilities("cairo")) stop("A Cairo-enabled R build is required to embed figure fonts.")
cairo_pdf(destination, width = 10, height = 12, family = "sans", onefile = TRUE)
layout(matrix(c(1, 2, 3, 3, 4, 5), nrow = 3, byrow = TRUE), heights = c(1, .65, 1))
volcano <- function(beta, logp, adjusted_p, panel, xlab) {
  col <- ifelse(adjusted_p < .05, ifelse(beta > 0, "#BC3C48", "#3C629A"), "#C7C7C7")
  par(mar = c(4, 4.5, 2, 1))
  plot(beta, -logp / log(10), pch = 16, cex = .45, col = col,
       xlab = xlab, ylab = "-log10(P)", main = panel, bty = "l")
  abline(v = 0, h = -log10(.05 / nrow(d)), lty = 3, col = "grey60")
  legend("topleft", c("Positive association", "Not significant", "Negative association"),
         col = c("#BC3C48", "#C7C7C7", "#3C629A"), pch = 16, bty = "n", cex = .7)
  ix <- head(order(logp), 6)
  labels <- toupper(d$protein[ix])
  xx <- beta[ix]; yy <- -logp[ix] / log(10)
  usr <- par("usr"); height <- strheight("Mg", cex = .65)
  widths <- strwidth(paste0("  ", labels, "  "), cex = .65)
  lx <- pmin(pmax(xx, usr[1] + widths / 2), usr[2] - widths / 2)
  ly <- yy
  for (i in seq_along(ix)) {
    offsets <- c(0, as.vector(rbind(seq_len(20), -seq_len(20))))
    for (offset in offsets) {
      candidate <- min(usr[4] - height, max(usr[3] + height, yy[i] + (1.5 + offset) * height))
      previous <- seq_len(i - 1L)
      overlap <- length(previous) && any(abs(lx[i] - lx[previous]) < (widths[i] + widths[previous]) / 2 &
                                          abs(candidate - ly[previous]) < 1.4 * height)
      if (!overlap) {ly[i] <- candidate; break}
    }
  }
  segments(xx, yy, lx, ly - height / 2, col = "grey65", lwd = .5)
  text(lx, ly, labels, cex = .65)
}
volcano(d$TWFC_beta, d$TWFC_log_p, d$TWFC_p_bonferroni, "a", "TWFC coefficient (protein SD / score unit)")
volcano(d$MASLD_beta_logOR, d$MASLD_log_p, d$MASLD_p_bonferroni, "b", "MASLD coefficient (log OR / protein SD)")
par(mar = c(1, 1, 2, 1)); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
sig <- m[m$branch == "lambda.1se", ]
get <- function(effect, field) sig[match(effect, sig$effect), field]
format_effect <- function(effect, label) {
  sprintf("%s %.5f (95%% CI %.5f to %.5f)", label, get(effect, "est"),
          get(effect, "lower"), get(effect, "upper"))
}
text(.02, .97, "c", adj = c(0, 1), font = 2)
text(.5, .84, "Exploratory cross-sectional statistical decomposition", cex = .95)
box <- function(x, y, label) {rect(x - .12, y - .09, x + .12, y + .09, border = "grey35"); text(x, y, label, cex = .8)}
box(.16, .39, "TWFC score\n0 to 1 contrast"); box(.5, .6, "Standardised\nprotein score"); box(.84, .39, "MASLD\nscreening positivity")
arrows(.28, .42, .38, .56, length = .08); arrows(.62, .56, .72, .42, length = .08)
arrows(.29, .34, .71, .34, length = .08)
text(.5, .245, format_effect("te", "TE"), cex = .77)
text(.5, .155, paste(format_effect("pnie", "PNIE"), format_effect("pnde", "PNDE"),
                     "(approximate log-OR)", sep = "  |  "), cex = .72)
text(.5, .07, sprintf("PM %.2f%% (95%% CI %.2f to %.2f%%)", 100 * get("pm", "est"), 100 * get("pm", "lower"), 100 * get("pm", "upper")), cex = .9, font = 2)
radial <- function(x, panel, colour) {
  x <- x[order(x$rank), ]; n <- nrow(x)
  par(mar = c(2, 2, 2, 2)); plot.new(); plot.window(xlim = c(-1.5, 1.5), ylim = c(-1.5, 1.5), asp = 1)
  radius <- .25 + .8 * abs(x$primary_PNIE) / max(abs(x$primary_PNIE))
  angle <- pi / 2 - (seq_len(n) - 1) * 2 * pi / n
  for (i in seq_len(n)) {
    a <- seq(angle[i] - pi / n * .85, angle[i] + pi / n * .85, length.out = 30)
    polygon(c(.25 * cos(rev(a)), radius[i] * cos(a)),
            c(.25 * sin(rev(a)), radius[i] * sin(a)), col = colour, border = "white")
    text(1.27 * cos(angle[i]), 1.27 * sin(angle[i]), toupper(x$protein[i]), cex = .65)
    text((radius[i] + .1) * cos(angle[i]), (radius[i] + .1) * sin(angle[i]),
         sprintf("%+.3f", x$primary_PNIE[i]), cex = .55)
  }
  title(main = panel); mtext("Single-protein PNIE (approximate log-OR)", side = 1, cex = .7)
}
radial(top[top$direction == "positive", ], "d", "#BC3C48")
radial(top[top$direction == "negative", ], "e", "#3C629A")
invisible(dev.off())
cat("Wrote vector Figure 5 reconstruction with data-derived Top10: ", destination, "\n", sep = "")
