# Render the two PRS panels from fitted Model B statistics.
render_prs <- function(state, layout_path, destination) {
  suppressPackageStartupMessages({library(dplyr); library(patchwork)})
  state <- lapply(state, as.data.table)
  draw <- new.env(parent=environment())
  source(layout_path, local=draw, encoding="UTF-8")
  ggplot2::ggsave(destination, draw$figure, width=2*draw$FIG_WIDTH, height=draw$FIG_HEIGHT,
                  units="in", device=grDevices::cairo_pdf, bg="white", limitsize=FALSE)
}
