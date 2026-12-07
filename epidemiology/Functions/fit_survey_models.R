# Fit the cohort-specific survey models for Models 1–3.
if (module_name == "CHARLS") {
  source(file.path(package, "04_CHARLS", "01_data_preparation.R"), local=TRUE, encoding="UTF-8")
} else {
  prepared <- prepare_survey(module_name, input_paths(module_name))
}
fit_external(module_name, prepared, external_out)
