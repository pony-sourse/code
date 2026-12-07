arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
stage_root <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
repo_root <- dirname(stage_root)
source(file.path(repo_root, "config.R"), encoding = "UTF-8")
tmp <- file.path(output_root, "cumulative")
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
for (step in c("inputs", "impute", "bootstrap", "models", "selection_weighting", "results", "plot_cumulative_fli")) {
  message("Cumulative TWFC: ", step)
  source(file.path(stage_root, paste0(step, ".R")), local = TRUE, encoding = "UTF-8")
}
