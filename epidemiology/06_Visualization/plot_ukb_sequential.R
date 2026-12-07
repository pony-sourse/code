# Reuse the manuscript forest layout with coefficients and P values from fitted models.
render_ukb_sequential <- function(cross, prospective, destination) {
  suppressPackageStartupMessages({library(dplyr); library(patchwork)})
  subgroup <- c("Non-smokers", ">15 min", "5-15 min", "<5 min")
  models <- paste("Model", 1:3)
  base_model <- rep(gsub(" ", "", models, fixed=TRUE), each=length(subgroup))
  base_group <- rep(subgroup, times=length(models))
  format_p <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "<0.001", sprintf("%.3f", p)))
  from_fit <- function(fit) {
    index <- match(paste(base_model,base_group),paste(fit$Model,fit$TWFC_category))
    stopifnot(!anyNA(index))
    z <- fit[index, ]
    ref <- base_group == "Non-smokers"
    data.frame(model=rep(models,each=length(subgroup)), subgroup=base_group,
      estimate=z$Effect, lower=ifelse(ref,NA_real_,z$Lower_95CI),
      upper=ifelse(ref,NA_real_,z$Upper_95CI), p_value=format_p(z$P_value_numeric))
  }
  panel_trends <- function(fit) {
    q <- fit[fit$TWFC_category == "Non-smokers", ]
    x <- trend_data
    x$p_trend <- format_p(q$P_trend_numeric[match(gsub(" ", "", models, fixed=TRUE), q$Model)])
    x
  }
  cross_panel <- from_fit(cross)
  prospective_panel <- from_fit(prospective)
  FONT_FAMILY <- "Arial"
  COL_RED     <- "#861322"
  COL_PINK    <- "#FDF1F3"
  COL_BLACK   <- "#000000"
  COL_WHITE   <- "#FFFFFF"

  SIZE_HEADER <- 5.40
  SIZE_GROUP  <- 5.15
  SIZE_BODY   <- 4.80
  SIZE_P      <- 4.70
  SIZE_AXIS   <- 4.70

  LW_REFERENCE <- 1.00
  LW_CI        <- 1.00
  LW_AXIS      <- 1.00
  LW_TICK      <- 1.25
  AXIS_END_TRIM <- 0.30

  POINT_SIZE     <- 3.90
  REFERENCE_SIZE <- 4.00

  ROW_GAP          <- 5.6
  TITLE_ROW_GAP    <- 5.2
  BLOCK_PAD_TOP    <- 1.6
  BLOCK_PAD_BOTTOM <- ROW_GAP / 2
  INTER_MODEL_GAP  <- 2.0

  Y_HEADER_BOTTOM <- 89.3
  Y_HEADER_TOP    <- 97.4
  Y_HEADER_TEXT   <- mean(c(Y_HEADER_BOTTOM, Y_HEADER_TOP))

  # The first and third shading bands share the adjacent header or row spacing.
  Y_MODEL1_TITLE <- 86.2
  Y_MODEL1_ROWS <- c(81, 75.4, 69.8, 64.2)
  Y_MODEL1_BOTTOM <- min(Y_MODEL1_ROWS) - BLOCK_PAD_BOTTOM

  Y_MODEL2_TOP <- Y_MODEL1_BOTTOM - INTER_MODEL_GAP
  Y_MODEL2_TITLE <- Y_MODEL2_TOP - BLOCK_PAD_TOP
  Y_MODEL2_ROWS <- Y_MODEL2_TITLE - TITLE_ROW_GAP - ROW_GAP * 0:3
  Y_MODEL2_BOTTOM <- min(Y_MODEL2_ROWS) - BLOCK_PAD_BOTTOM

  Y_MODEL3_TOP <- Y_MODEL2_BOTTOM - INTER_MODEL_GAP
  Y_MODEL3_TITLE <- Y_MODEL3_TOP - BLOCK_PAD_TOP
  Y_MODEL3_ROWS <- Y_MODEL3_TITLE - TITLE_ROW_GAP - ROW_GAP * 0:3
  Y_MODEL3_BOTTOM <- min(Y_MODEL3_ROWS) - BLOCK_PAD_BOTTOM

  row_y <- c(Y_MODEL1_ROWS, Y_MODEL2_ROWS, Y_MODEL3_ROWS)

  model_title_data <- data.frame(
    model = c("Model 1", "Model 2", "Model 3"),
    y = c(Y_MODEL1_TITLE, Y_MODEL2_TITLE, Y_MODEL3_TITLE),
    stringsAsFactors = FALSE
  )

  trend_data <- data.frame(
    model = c("Model 1", "Model 2", "Model 3"),
    y = c(mean(Y_MODEL1_ROWS), mean(Y_MODEL2_ROWS), mean(Y_MODEL3_ROWS)),
    p_trend = NA_character_,
    stringsAsFactors = FALSE
  )

  Y_DASH_TOP    <- 83.0
  Y_DASH_BOTTOM <- Y_MODEL3_BOTTOM - 1.6
  Y_AXIS        <- Y_MODEL3_BOTTOM - 2.4
  Y_AXIS_TICK_BOTTOM <- Y_AXIS - 1.45
  Y_AXIS_LABEL  <- Y_AXIS - 4.5
  Y_VIEW_MAX    <- Y_HEADER_TOP + 0.5
  Y_VIEW_MIN    <- Y_AXIS_LABEL - 2.5

  X_LEFT         <- 2.2
  X_SUBGROUP     <- 5.2
  X_EFFECT_TEXT  <- 29.0
  X_FOREST_LEFT  <- 52.5
  X_FOREST_RIGHT <- 76.6
  X_PVALUE       <- 86.5
  X_TREND_END      <- 98.7

  FIG_WIDTH <- 7.47
  FIG_HEIGHT <- 5.17 * ((Y_VIEW_MAX - Y_VIEW_MIN) / (100 - 19.1)) * 0.95

  prepare_panel_data <- function(dat) {
    dat %>%
      mutate(
        y = row_y,
        is_reference = subgroup == "Non-smokers",
        effect_text = ifelse(
          is_reference,
          "1 [Reference]",
          sprintf("%.2f (%.2f-%.2f)", estimate, lower, upper)
        )
      )
  }

  cross_panel <- prepare_panel_data(cross_panel)
  prospective_panel <- prepare_panel_data(prospective_panel)

  get_axis_max <- function(dat) {
    max(3, ceiling(max(dat$upper, na.rm = TRUE)))
  }

  make_forest_panel <- function(dat, effect_header, axis_max, trend_data) {

    effect_to_x <- function(x) {
      X_FOREST_LEFT +
        ((x - 1) / (axis_max - 1)) *
        (X_FOREST_RIGHT - X_FOREST_LEFT)
    }

    dat2 <- dat %>%
      mutate(
        x_effect = effect_to_x(estimate),
        x_lower = effect_to_x(lower),
        x_upper = effect_to_x(upper)
      )

    axis_breaks <- seq(1, axis_max, by = 1)
    tick_dat <- data.frame(
      value = axis_breaks,
      label = as.character(axis_breaks),
      x = effect_to_x(axis_breaks)
    )

    shade <- function(bottom, top, color) {
      annotate("rect", xmin = 1.2, xmax = 101.8, ymin = bottom, ymax = top,
               fill = color, colour = NA)
    }
    header <- function(x, label, parse = FALSE) {
      annotate("text", x = x, y = Y_HEADER_TEXT, label = label, parse = parse,
               hjust = if (parse) 0.5 else 0, vjust = 0.5, family = FONT_FAMILY,
               fontface = if (parse) "plain" else "bold", size = SIZE_HEADER, colour = COL_WHITE)
    }
    body_text <- function(data, x, label, size, hjust = 0, face = "plain") {
      geom_text(data = data, aes(x = !!x, y = y, label = {{ label }}),
                hjust = hjust, vjust = 0.5, family = FONT_FAMILY,
                fontface = face, size = size, colour = COL_BLACK)
    }

    ggplot() +
      annotate("rect", xmin = 0, xmax = 103, ymin = Y_VIEW_MIN, ymax = 100,
               fill = COL_WHITE, colour = NA) +
      shade(Y_MODEL1_BOTTOM, Y_HEADER_BOTTOM, COL_PINK) +
      shade(Y_MODEL2_BOTTOM, Y_MODEL2_TOP, COL_WHITE) +
      shade(Y_MODEL3_BOTTOM, Y_MODEL3_TOP + 1.2, COL_PINK) +
      shade(Y_HEADER_BOTTOM, Y_HEADER_TOP, COL_RED) +
      header(X_LEFT, "TWFC category") +
      header(X_EFFECT_TEXT, effect_header) +
      header(81.8, "bolditalic(P)~bold(value)", parse = TRUE) +
      header(95.2, "bolditalic(P)~bold(trend)", parse = TRUE) +
      body_text(model_title_data, X_LEFT, model, SIZE_GROUP, face = "bold") +
      body_text(dat2, X_SUBGROUP, ifelse(is_reference, "Never smokers", subgroup), SIZE_BODY) +
      body_text(dat2, X_EFFECT_TEXT, effect_text, SIZE_BODY) +
      annotate(
        "segment",
        x = effect_to_x(1), xend = effect_to_x(1),
        y = Y_DASH_BOTTOM, yend = Y_DASH_TOP,
        linewidth = LW_REFERENCE,
        linetype = "longdash", lineend = "butt",
        colour = COL_BLACK
      ) +

      geom_segment(
        data = dat2 %>% filter(!is_reference),
        aes(x = x_lower, xend = x_upper, y = y, yend = y),
        linewidth = LW_CI, lineend = "butt",
        colour = COL_BLACK
      ) +

      geom_point(
        data = dat2 %>% filter(!is_reference),
        aes(x = x_effect, y = y),
        shape = 16, size = POINT_SIZE,
        colour = COL_RED
      ) +

      geom_point(
        data = dat2 %>% filter(is_reference),
        aes(x = x_effect, y = y),
        shape = 15, size = REFERENCE_SIZE,
        colour = COL_RED
      ) +

      body_text(dat2, X_PVALUE, p_value, SIZE_P, hjust = 1) +
      body_text(trend_data, X_TREND_END, p_trend, SIZE_P, hjust = 1) +
      annotate(
        "segment",
        x = effect_to_x(min(axis_breaks)) + AXIS_END_TRIM,
        xend = effect_to_x(max(axis_breaks)) - AXIS_END_TRIM,
        y = Y_AXIS, yend = Y_AXIS,
        linewidth = LW_AXIS, lineend = "butt",
        colour = COL_BLACK
      ) +
      geom_segment(
        data = tick_dat,
        aes(x = x, xend = x, y = Y_AXIS, yend = Y_AXIS_TICK_BOTTOM),
        linewidth = LW_TICK, lineend = "butt",
        colour = COL_BLACK
      ) +
      geom_text(
        data = tick_dat,
        aes(x = x, y = Y_AXIS_LABEL, label = label),
        family = FONT_FAMILY,
        fontface = "bold", size = SIZE_AXIS,
        colour = COL_BLACK
      ) +
      coord_cartesian(
        xlim = c(0, 103),
        ylim = c(Y_VIEW_MIN, Y_VIEW_MAX),
        expand = FALSE,
        clip = "off"
      ) +
      theme_void(base_family = FONT_FAMILY) +
      theme(
        aspect.ratio = (461 / 574) * ((Y_VIEW_MAX - Y_VIEW_MIN) / 100),
        plot.margin = margin(t = 0, r = 2.5, b = 0, l = 2.5, unit = "mm"),
        plot.background = element_rect(fill = COL_WHITE, colour = NA),
        panel.background = element_rect(fill = COL_WHITE, colour = NA)
      )

  }

  panel_a <- make_forest_panel(
    dat = cross_panel,
    effect_header = "OR (95% CI)",
    axis_max = get_axis_max(cross_panel),
    trend_data = panel_trends(cross)
  )

  panel_b <- make_forest_panel(
    dat = prospective_panel,
    effect_header = "HR (95% CI)",
    axis_max = get_axis_max(prospective_panel),
    trend_data = panel_trends(prospective)
  )

  add_panel_label <- function(plot, label) {
    plot +
      annotate(
        "text",
        x = -1.5, y = Y_HEADER_TEXT,
        label = label,
        hjust = 1, vjust = 0.5,
        family = "Arial Black", fontface = "bold",
        size = 10.2, colour = COL_BLACK
      ) +
      theme(
        plot.margin = margin(t = 0, r = 2.5, b = 0, l = 10, unit = "mm")
      )
  }

  panel_a <- add_panel_label(panel_a, "A")
  panel_b <- add_panel_label(panel_b, "B")

  figure <- panel_a + panel_b + plot_layout(ncol = 2, widths = c(1, 1))

  ggplot2::ggsave(destination,figure,width=FIG_WIDTH*2,height=FIG_HEIGHT,
                  units="in",device=grDevices::cairo_pdf,bg="white",limitsize=FALSE)
}
