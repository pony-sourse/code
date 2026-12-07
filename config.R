# Use a UTF-8 locale for the original worksheet and field names on Windows.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(try(Sys.setlocale("LC_CTYPE", ".UTF-8"), silent = TRUE))
}
# Run inputs and outputs belong in an authorized analysis location.
data_root <- Sys.getenv("TWFC_DATA_ROOT", file.path(repo_root, "data"))
output_root <- Sys.getenv("TWFC_OUTPUT_ROOT", file.path(repo_root, "results"))
epi_data <- Sys.getenv("TWFC_EPI_DATA", data_root)
epi_output <- file.path(output_root, "epidemiology")
epi_manifest <- file.path(repo_root, "epidemiology", "input_checksums.csv")
ukb_recruitment <- file.path(epi_data, "UKB", "UKB_recruitment.xlsx")
external_flow <- file.path(epi_data, "FrozenProject", "IPD_results.rds")
repeat_root <- file.path(data_root, "repeat_visit")
network_root <- Sys.getenv("TWFC_NETWORK_ROOT", file.path(data_root, "network"))

ukb_worksheet <- c(cross_sectional = "\u6A2A\u65AD\u9762\u6570\u636E",
                   prospective = "\u524D\u77BB\u6027\u6570\u636E")

ukb_seed <- 123L
pif_seed <- 20261104L
pif_reps <- 200L

survey_raw <- list(nhanes = file.path(data_root, "raw_surveys", "NHANES"),
                   usda = file.path(data_root, "raw_surveys", "USDA"),
                   knhanes = file.path(data_root, "raw_surveys", "KNHANES"),
                   charls = file.path(data_root, "raw_surveys", "CHARLS"),
                   seed = 123L, charls_seed = 123L)

cumulative <- list(
  prior_mids = file.path(repeat_root, "prior_joint_mids.rds"),
  prior_draws = file.path(repeat_root, "prior_joint_draws.rds"),
  spline_mids = file.path(repeat_root, "spline_mids_50.rds"),
  visits = file.path(repeat_root, "adjudicated_visit_records.rds"),
  baseline_age_sex = file.path(repeat_root, "baseline_age_sex.csv"),
  bh_reference = file.path(repeat_root, "historical_bh_family.csv"),
  seed = 123L, m = 10L, iterations = 10L, reps = 2000L,
  fli_knots = c(8.407, 43.423, 89.456),
  bmi_knots = c(20.881, 25.817, 31.883)
)

proteomic <- list(
  study_root = Sys.getenv("TWFC_STUDY_ROOT", file.path(data_root, "proteomics")),
  reference_root = Sys.getenv("TWFC_REFERENCE_ROOT", ""),
  output_dir = Sys.getenv("TWFC_OUTPUT_DIR", file.path(output_root, "proteomics")),
  raw_csv = file.path(data_root, "proteomics", "olink_data.csv"),
  clinical_xlsx = file.path(epi_data, "UKB", "MASLD \u5df2\u63d2\u8865.xlsx"),
  clinical_sheet = ukb_worksheet[["cross_sectional"]],
  seed = 20261105L, folds = 10L, alpha = 0.05,
  association_block_size = 64L, workers = 2L, resume = FALSE,
  factor_columns = c("Sex", "Alcohol", "Ethnic", "IPAQ", "Education"),
  covariate_formula = ~ Age + Sleep + BMI + Townsend + pack + diet.Score +
    Sex + Alcohol + Ethnic + IPAQ + Education,
  a0 = 0, a1 = 1, m_cde = 0,
  reuse_archived_cv = FALSE, fold_mode = "seed", keep_individual_scores = FALSE,
  compute_current_smoker_log2npx = TRUE
)

# Optional local path overrides. Keep the local settings file outside the repository.
override <- Sys.getenv("TWFC_LOCAL_CONFIG")
if (nzchar(override)) source(override, local = TRUE, encoding = "UTF-8")
