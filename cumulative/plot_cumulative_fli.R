# Figure 3 uses the archived grid layout and the five current manuscript estimates.
library(grid)
stem <- file.path(tmp, "Figure_3")
score <- data.frame(Measure = c("Baseline TWFC", "Repeat TWFC", "Cumulative score"),
                    Minimum = c(1, 1, 2), Maximum = c(5, 5, 10))
settings <- data.frame(Value = c(paper$N[1], paper$m[1]))
effect <- data.frame(Model = c("Primary ANCOVA", "Baseline BMI adjustment", "Dual-spline ANCOVA",
                              "Dual-spline bootstrap", "Fractional logit (AME)"),
                     Beta = paper$beta, check.names = FALSE)
effect[["CI lower"]] <- paper$lo
effect[["CI upper"]] <- paper$hi
effect[["P display"]] <- sprintf("%.3f", paper$p)
effect[["BH q display"]] <- sprintf("%.3f", paper$q)
# The 190-mm-wide figure shares the reference's palette and left-side panel gutter.
design_w <- 1774
design_h <- 859
page_w <- 190 / 25.4
page_h <- page_w * design_h / design_w
burgundy <- "#861322"
box_pink <- "#FDF1F3"
row_pink <- "#FDF1F3"
black <- "#000000"
white <- "#FFFFFF"
family <- "Arial"

ux <- function(x) unit(x / design_w, "npc")
uy <- function(y) unit(1 - y / design_h, "npc")
dx <- function(x) unit(x / design_w, "npc")
dy <- function(y) unit(y / design_h, "npc")

label <- function(value, x, y, size, align = "left", face = "plain", colour = black,
                  max_width = Inf) {
  g <- gpar(fontfamily = family, fontface = face, fontsize = size, col = colour)
  text <- textGrob(value, x = ux(x), y = uy(y), just = c(align, "center"), gp = g)
  if (is.finite(max_width)) {
    actual <- convertWidth(grobWidth(text), "inches", valueOnly = TRUE) * design_w / page_w
    if (actual > max_width) stop("Text does not fit: ", value, " (", round(actual, 1), " > ", max_width, ")")
  }
  grid.draw(text)
}
band <- function(x, y, w, h, fill, radius = 0) {
  gp <- gpar(fill = fill, col = NA)
  if (radius > 0) {
    grid.roundrect(x = ux(x), y = uy(y), width = dx(w), height = dy(h),
      just = c("left", "top"), r = unit(radius * page_w / design_w, "inches"), gp = gp)
  } else {
    grid.rect(x = ux(x), y = uy(y), width = dx(w), height = dy(h),
      just = c("left", "top"), gp = gp)
  }
}
line <- function(x1, y1, x2, y2, width, dash = "solid") {
  grid.segments(ux(x1), uy(y1), ux(x2), uy(y2),
    gp = gpar(col = black, lwd = width, lty = dash, lineend = "butt"))
}
heading <- function(letter, title, title_y, panel_y) {
  label(letter, 13, panel_y, 18.8, face = "bold", max_width = 66)
  label(title, 95, title_y, 12.4, face = "bold")
}
format_number <- function(x, digits) {
  sub("^-", "\u2212", sprintf(paste0("%.", digits, "f"), x))
}

draw <- function() {
  grid.newpage()
  band(0, 0, design_w, design_h, white)

  heading("A", "Cumulative TWFC score", 38, 40)
  box_left <- c(95, 672, 1249)
  box_width <- 504
  box_top <- 76
  box_height <- 67
  group_text <- sprintf("%s (%d\u2013%d)", score$Measure, score$Minimum, score$Maximum)
  for (i in seq_len(nrow(score))) {
    result_box <- i == 3L
    band(box_left[i], box_top, box_width, box_height,
      if (result_box) burgundy else box_pink, radius = 4)
    label(group_text[i], box_left[i] + box_width / 2, box_top + box_height / 2,
      10.5, align = "centre", face = "bold", colour = if (result_box) white else black,
      max_width = box_width - 26)
  }
  operators <- (box_left[-1] + head(box_left, -1) + box_width) / 2
  label("+", operators[1], 109, 14.1, align = "centre", face = "bold", max_width = 54)
  label("=", operators[2], 109, 14.1, align = "centre", face = "bold", max_width = 54)
  label(sprintf("N = %d, %d imputations", settings$Value[1], settings$Value[2]),
    95, 171, 9.6)

  heading("B", "Follow-up FLI", 290, 290)
  table_left <- 95
  table_width <- 1657
  header_top <- 324
  header_h <- 61
  row_height <- 71
  band(table_left, header_top, table_width, header_h, burgundy)
  row_top <- header_top + header_h + row_height * (seq_len(nrow(effect)) - 1)
  row_mid <- row_top + row_height / 2
  for (i in seq_len(nrow(effect))) {
    band(table_left, row_top[i], table_width, row_height, if (i %% 2L) row_pink else white)
  }

  model_left <- 110
  summary_center <- 1275
  p_center <- 1552
  q_center <- 1688
  header_y <- header_top + header_h / 2
  label("Model", model_left, header_y, 10.55, face = "bold", colour = white, max_width = 266)
  label("\u03B2 / AME (95% CI)", summary_center, header_y, 10.55, align = "centre", face = "bold", colour = white)
  label("P", p_center, header_y, 10.55, align = "centre", face = "bold", colour = white)
  label("BH q", q_center, header_y, 10.55, align = "centre", face = "bold", colour = white)

  forest_left <- 606
  forest_right <- 1045
  x_min <- -0.5
  x_max <- 2.0
  forest_x <- function(value) forest_left + (value - x_min) / (x_max - x_min) * (forest_right - forest_left)
  axis_y <- 754
  line(forest_x(0), row_top[1], forest_x(0), axis_y, 1.05, "dashed")

  for (i in seq_len(nrow(effect))) {
    lcl <- forest_x(effect[["CI lower"]][i])
    ucl <- forest_x(effect[["CI upper"]][i])
    point <- forest_x(effect$Beta[i])
    y <- row_mid[i]
    line(lcl, y, ucl, y, 1.18)
    line(lcl, y - 8, lcl, y + 8, 1.18)
    line(ucl, y - 8, ucl, y + 8, 1.18)
    band(point - 10, y - 10, 20, 20, burgundy)
    label(effect$Model[i], model_left, y, 10, face = if (i == 1L) "bold" else "plain",
          max_width = forest_left - model_left - 12)
    summary <- sprintf("%s (%s to %s)", format_number(effect$Beta[i], 3),
      format_number(effect[["CI lower"]][i], 3), format_number(effect[["CI upper"]][i], 3))
    label(summary, summary_center, y, 10.2, align = "centre", max_width = 440)
    label(effect[["P display"]][i], p_center, y, 10.0, align = "centre", max_width = 141)
    label(effect[["BH q display"]][i], q_center, y, 10.0, align = "centre", max_width = 141)
  }

  line(forest_left, axis_y, forest_right, axis_y, 1.10)
  for (tick in seq(x_min, x_max, by = 0.5)) {
    x <- forest_x(tick)
    line(x, axis_y, x, axis_y + 11, 1.10)
    label(format_number(tick, 1), x, 786, 9.1, align = "centre", max_width = 95)
  }
  label("FLI difference per score point", (forest_left + forest_right) / 2, 824, 9.15,
    align = "centre", face = "bold", max_width = 550)
}

render <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
}
render(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = page_w,
  height = page_h, family = family, bg = white))
