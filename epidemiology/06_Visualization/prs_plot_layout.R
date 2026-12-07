# Layout used by the archived PRS figure.
FONT_FAMILY <- "Arial"
COL_RED <- "#861322"
COL_PINK <- "#FDF1F3"
COL_BLACK <- "#000000"
COL_WHITE <- "#FFFFFF"
SIZE_HEADER <- 5.4
SIZE_GROUP <- 5.15
SIZE_BODY <- 4.8
SIZE_P <- 4.7
SIZE_AXIS <- 4.7
SIZE_BOTTOM <- 3.9
LW_REFERENCE <- 1
LW_CI <- 1
LW_AXIS <- 1
LW_TICK <- 1.25
AXIS_END_TRIM <- 0.3
POINT_SIZE <- 3.9
REFERENCE_SIZE <- 4
ROW_GAP <- 5.6
MOVE_UP <- 1.5
LOW_ROW1 <- 80 + MOVE_UP
TITLE_ROW_GAP <- 5.2
BLOCK_PAD_TOP <- 1.6
BLOCK_PAD_BOTTOM <- ROW_GAP/2
INTER_GROUP_GAP <- 2
Y_LOW_TITLE <- LOW_ROW1 + TITLE_ROW_GAP
LOW_ROWS <- c(LOW_ROW1, LOW_ROW1 - ROW_GAP, LOW_ROW1 - ROW_GAP * 2, LOW_ROW1 - ROW_GAP * 3)
LOW_LAST <- min(LOW_ROWS)
Y_LOW_TOP_BASE <- Y_LOW_TITLE + BLOCK_PAD_TOP
Y_LOW_BOTTOM_BASE <- LOW_LAST - BLOCK_PAD_BOTTOM
Y_HIGH_TOP_BASE <- Y_LOW_BOTTOM_BASE - INTER_GROUP_GAP
Y_HIGH_TITLE <- Y_HIGH_TOP_BASE - BLOCK_PAD_TOP
HIGH_ROW1 <- Y_HIGH_TITLE - TITLE_ROW_GAP
HIGH_ROWS <- c(HIGH_ROW1, HIGH_ROW1 - ROW_GAP, HIGH_ROW1 - ROW_GAP * 2, HIGH_ROW1 - ROW_GAP * 3)
HIGH_LAST <- min(HIGH_ROWS)
Y_HIGH_BOTTOM <- HIGH_LAST - BLOCK_PAD_BOTTOM
WHITE_BOTTOM_EXTEND <- 0.8
PINK_TOP_EXTEND <- 2
Y_LOW_TOP_DRAW <- Y_LOW_TOP_BASE
Y_LOW_BOTTOM_DRAW <- Y_LOW_BOTTOM_BASE - WHITE_BOTTOM_EXTEND
Y_HIGH_TOP_DRAW <- Y_HIGH_TOP_BASE + PINK_TOP_EXTEND
Y_HIGH_BOTTOM_DRAW <- Y_HIGH_BOTTOM
Y_DASH_BOTTOM <- Y_HIGH_BOTTOM - 1.6
Y_AXIS <- Y_HIGH_BOTTOM - 2.4
Y_AXIS_TICK_BOTTOM <- Y_AXIS - 1.45
Y_AXIS_LABEL <- Y_AXIS - 4.5
Y_INTERACTION <- Y_AXIS - 0.8
Y_ADDITIVE <- Y_INTERACTION - 5.7
Y_VIEW_MIN <- Y_ADDITIVE - 2
Y_VIEW_MAX <- 97.9
Y_DASH_TOP <- LOW_ROW1 + 3
Y_HEADER_BOTTOM <- 89.3
Y_HEADER_TOP <- 97.4
Y_HEADER_TEXT <- mean(c(Y_HEADER_BOTTOM, Y_HEADER_TOP))
Y_TREND_LOW <- mean(LOW_ROWS)
Y_TREND_HIGH <- mean(HIGH_ROWS)
FIG_WIDTH <- 7.47
FIG_HEIGHT <- 4.6
joint_categories <- c("Low PRS + Non-smokers", "Low PRS + >15 min", "Low PRS + 5-15 min", "Low PRS + <5 min",
    "High PRS + Non-smokers", "High PRS + >15 min", "High PRS + 5-15 min", "High PRS + <5 min")

row_y <- c(LOW_ROWS, HIGH_ROWS)

names(row_y) <- joint_categories

format_p <- function(p) ifelse(is.na(p), NA_character_, ifelse(p < .001, "<0.001", sprintf("%.3f", p)))
prepare_panel <- function(cohort_id) {
  effects <- state$effects[cohort == cohort_id & scope == "Joint8_All" & stage == "B"]
  trends <- state$trends[cohort == cohort_id & stage == "B"]
  tests <- state$multiplicative[cohort == cohort_id & scope == "Joint8_All" & stage == "B"]
  additive <- state$additive[cohort == cohort_id & stage == "B"]
  group <- match(joint_categories, effects$label)
  stopifnot(nrow(effects) == length(joint_categories), !anyNA(group), sum(effects$reference) == 1L,
            nrow(trends) == 2L, setequal(trends$PRS_group, c("Low PRS", "High PRS")),
            nrow(tests) == 1L, nrow(additive) == 1L)
  effects <- effects[group]
  prs_group <- ifelse(startsWith(effects$label, "Low PRS"), "Low PRS", "High PRS")
  data <- data.frame(
    twfc = sub("^[^+]+[+] ", "", effects$label),
    y = unname(row_y[effects$label]),
    estimate = effects$estimate,
    lower = ifelse(effects$reference, NA, effects$lower),
    upper = ifelse(effects$reference, NA, effects$upper),
    is_reference = effects$reference,
    p_value_text = format_p(effects$p),
    effect_text = ifelse(effects$reference, "1 [Reference]",
                         sprintf("%.2f (%.2f-%.2f)", effects$estimate, effects$lower, effects$upper))
  )
  stopifnot(all(prs_group == rep(c("Low PRS", "High PRS"), each=4L)))
  list(data = data,
       trends = format_p(trends$p[match(c("Low PRS", "High PRS"), trends$PRS_group)]),
       interaction = format_p(tests$p),
       additive = sprintf("RERI=%.2f (%.2f, %.2f); AP=%.2f (%.2f, %.2f)",
                          additive$RERI, additive$RERI_L, additive$RERI_U, additive$AP, additive$AP_L, additive$AP_U))
}

get_axis_max <- function(dat) {
    x <- dat$upper[is.finite(dat$upper)]
    if (length(x) == 0) {
        return(3)
    }
    return(max(3, ceiling(max(x))))
}

format_axis_label <- function(x) {
    sapply(x, function(v) {
        if (abs(v - round(v)) < 1e-08) {
            return(as.character(round(v)))
        }
        else {
            return(format(v, nsmall = 1, trim = TRUE))
        }
    })
}

make_forest_panel <- function(panel, effect_header) {
    dat <- panel$data
    axis_max <- get_axis_max(dat)
    p_interaction <- panel$interaction
    additive_text <- panel$additive
    X_LEFT <- 2.2
    X_SUBGROUP <- 5.2
    X_EFFECT_TEXT <- 29
    X_FOREST_LEFT <- 52.5
    X_FOREST_RIGHT <- 76.6
    X_PVALUE <- 86.5
    X_PTR_END <- 99
    effect_to_x <- function(x) {
        X_FOREST_LEFT + ((x - 1)/(axis_max - 1)) * (X_FOREST_RIGHT - X_FOREST_LEFT)
    }
    dat2 <- dat %>% mutate(x_effect = effect_to_x(estimate), x_lower = effect_to_x(lower), x_upper = effect_to_x(upper))
    trend_low <- panel$trends[1L]
    trend_high <- panel$trends[2L]
    axis_breaks <- seq(1, axis_max, by = 1)
    tick_dat <- tibble(value = axis_breaks, label = format_axis_label(axis_breaks), x = effect_to_x(axis_breaks))
    p <- ggplot() + annotate("rect", xmin = 0, xmax = 103, ymin = Y_VIEW_MIN, ymax = Y_VIEW_MAX,
        fill = COL_WHITE, colour = NA) + annotate("rect", xmin = 1.2, xmax = 101.8, ymin = Y_LOW_BOTTOM_DRAW,
        ymax = Y_LOW_TOP_DRAW, fill = COL_WHITE, colour = NA) + annotate("rect", xmin = 1.2, xmax = 101.8,
        ymin = Y_HIGH_BOTTOM_DRAW, ymax = Y_HIGH_TOP_DRAW, fill = COL_PINK, colour = NA) + annotate("rect",
        xmin = 1.2, xmax = 101.8, ymin = Y_HEADER_BOTTOM, ymax = Y_HEADER_TOP, fill = COL_RED,
        colour = NA) + annotate("text", x = X_LEFT, y = Y_HEADER_TEXT, label = "Subgroups", hjust = 0,
        vjust = 0.5, family = FONT_FAMILY, fontface = "bold", size = SIZE_HEADER, colour = COL_WHITE) +
        annotate("text", x = X_EFFECT_TEXT, y = Y_HEADER_TEXT, label = effect_header, hjust = 0,
            vjust = 0.5, family = FONT_FAMILY, fontface = "bold", size = SIZE_HEADER, colour = COL_WHITE) +
        annotate("text", x = 81.8, y = Y_HEADER_TEXT, label = "bolditalic(P)~bold(value)", parse = TRUE,
            hjust = 0.5, vjust = 0.5, family = FONT_FAMILY, size = SIZE_HEADER, colour = COL_WHITE) +
        annotate("text", x = 95.5, y = Y_HEADER_TEXT, label = "bolditalic(P)~bold(trend)", parse = TRUE,
            hjust = 0.5, vjust = 0.5, family = FONT_FAMILY, size = SIZE_HEADER, colour = COL_WHITE) +
        annotate("text", x = X_LEFT, y = Y_LOW_TITLE, label = "Low PRS", hjust = 0, vjust = 0.5,
            family = FONT_FAMILY, fontface = "bold", size = SIZE_GROUP, colour = COL_BLACK) + annotate("text",
        x = X_LEFT, y = Y_HIGH_TITLE, label = "High PRS", hjust = 0, vjust = 0.5, family = FONT_FAMILY,
        fontface = "bold", size = SIZE_GROUP, colour = COL_BLACK) + geom_text(data = dat2, aes(x = X_SUBGROUP,
        y = y, label = twfc), hjust = 0, vjust = 0.5, family = FONT_FAMILY, size = SIZE_BODY, colour = COL_BLACK) +
        geom_text(data = dat2, aes(x = X_EFFECT_TEXT, y = y, label = effect_text), hjust = 0, vjust = 0.5,
            family = FONT_FAMILY, size = SIZE_BODY, colour = COL_BLACK) + annotate("segment", x = effect_to_x(1),
        xend = effect_to_x(1), y = Y_DASH_BOTTOM, yend = Y_DASH_TOP, linewidth = LW_REFERENCE,
        linetype = "longdash", lineend = "butt", colour = COL_BLACK) + geom_segment(data = dat2 %>%
        filter(!is_reference, !is.na(lower), !is.na(upper)), aes(x = x_lower, xend = x_upper, y = y,
        yend = y), linewidth = LW_CI, lineend = "butt", colour = COL_BLACK) + geom_point(data = dat2 %>%
        filter(!is_reference), aes(x = x_effect, y = y), shape = 16, size = POINT_SIZE, colour = COL_RED) +
        geom_point(data = dat2 %>% filter(is_reference), aes(x = x_effect, y = y), shape = 15,
            size = REFERENCE_SIZE, colour = COL_RED) + geom_text(data = dat2, aes(x = X_PVALUE,
        y = y, label = ifelse(is.na(p_value_text), "", p_value_text)), hjust = 1, vjust = 0.5,
        family = FONT_FAMILY, size = SIZE_P, colour = COL_BLACK)
    if (!is.na(trend_low)) {
        p <- p + annotate("text", x = X_PTR_END, y = Y_TREND_LOW, label = trend_low, hjust = 1,
            vjust = 0.5, family = FONT_FAMILY, size = SIZE_P, colour = COL_BLACK)
    }
    if (!is.na(trend_high)) {
        p <- p + annotate("text", x = X_PTR_END, y = Y_TREND_HIGH, label = trend_high, hjust = 1,
            vjust = 0.5, family = FONT_FAMILY, size = SIZE_P, colour = COL_BLACK)
    }
    p <- p + annotate("segment", x = effect_to_x(min(axis_breaks)) + AXIS_END_TRIM, xend = effect_to_x(max(axis_breaks)) -
        AXIS_END_TRIM, y = Y_AXIS, yend = Y_AXIS, linewidth = LW_AXIS, lineend = "butt", colour = COL_BLACK) +
        geom_segment(data = tick_dat, aes(x = x, xend = x, y = Y_AXIS, yend = Y_AXIS_TICK_BOTTOM),
            linewidth = LW_TICK, lineend = "butt", colour = COL_BLACK) + geom_text(data = tick_dat,
        aes(x = x, y = Y_AXIS_LABEL, label = label), family = FONT_FAMILY, fontface = "bold", size = SIZE_AXIS,
        colour = COL_BLACK)
    if (!is.na(p_interaction)) {
        interaction_label <- paste0("italic(P)", "~' multiplicative interaction='~'", p_interaction,
            "'")
        p <- p + annotate("text", x = X_LEFT, y = Y_INTERACTION, label = interaction_label, parse = TRUE,
            hjust = 0, vjust = 0.5, family = FONT_FAMILY, size = SIZE_BOTTOM, colour = COL_BLACK)
    }
    if (!is.na(additive_text)) {
        p <- p + annotate("text", x = X_LEFT, y = Y_ADDITIVE, label = additive_text, hjust = 0,
            vjust = 0.5, family = FONT_FAMILY, size = SIZE_BOTTOM, colour = COL_BLACK)
    }
    p <- p + coord_cartesian(xlim = c(0, 103), ylim = c(Y_VIEW_MIN, Y_VIEW_MAX), expand = FALSE,
        clip = "off") + theme_void(base_family = FONT_FAMILY) + theme(aspect.ratio = (461/574) *
        ((Y_VIEW_MAX - Y_VIEW_MIN)/100), plot.margin = margin(t = 0, r = 2.5, b = 0, l = 2.5, unit = "mm"),
        plot.background = element_rect(fill = COL_WHITE, colour = NA), panel.background = element_rect(fill = COL_WHITE,
            colour = NA))
    return(p)
}

add_panel_label <- function(plot, label) {
    plot + annotate("text", x = -1.5, y = Y_HEADER_TEXT, label = label, hjust = 1, vjust = 0.5,
        family = "Arial Black", fontface = "bold", size = 10.2, colour = COL_BLACK) + theme(plot.margin = margin(t = 0,
        r = 2.5, b = 0, l = 10, unit = "mm"))
}

panel_a <- add_panel_label(make_forest_panel(prepare_panel("cs"), "OR (95% CI)"), "A")
panel_b <- add_panel_label(make_forest_panel(prepare_panel("pr"), "HR (95% CI)"), "B")
figure <- panel_a + panel_b + plot_layout(ncol = 2, widths = c(1, 1))
