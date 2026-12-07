#!/usr/bin/env Rscript
# Usage: Rscript run.R --stage validate|associations|full
main <- function() {
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default) {
  at <- match(flag, args)
  if (is.na(at)) return(default)
  if (at == length(args)) stop("Missing value for ", flag)
  args[at + 1L]
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this entry point using Rscript.")
code_root <- dirname(normalizePath(sub("^--file=", "", script_arg)))
options(twfc.code_root = code_root)
repo_root <- dirname(code_root)
source(file.path(repo_root, "config.R"), local = TRUE, encoding = "UTF-8")
config <- proteomic
stage <- arg_value("--stage", "validate")
if (!stage %in% c("validate", "associations", "full")) stop("Stage must be validate, associations or full.")
if (!nzchar(config$study_root)) stop("Set TWFC_STUDY_ROOT or config$study_root.")
for (pkg in c("glmnet", "regmedint", "sandwich", "digest", "jsonlite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Required R package: ", pkg)
}
options(contrasts = c("contr.treatment", "contr.poly"), digits = 16)
for (name in c("inputs", "associations", "lasso", "mediation", "functional", "validation", "ranking")) {
  source(file.path(code_root, "R", paste0(name, ".R")), local = TRUE)
}
config$study_root <- normalizePath(config$study_root, mustWork = TRUE)
config$output_dir <- normalizePath(config$output_dir, mustWork = FALSE)
config$resume <- isTRUE(config$resume) || "--resume" %in% args
source_paths <- sort(c(list.files(file.path(code_root, "R"), pattern = "[.]R$", full.names = TRUE),
                       file.path(code_root, "run.R"), file.path(repo_root, "config.R")))
config$implementation_sha256 <- setNames(lapply(source_paths, sha256_file), basename(source_paths))
if ((dir.exists(config$output_dir) || file.exists(config$output_dir)) && !isTRUE(config$resume)) {
  stop("Output already exists; use a NEW TWFC_OUTPUT_DIR. No files overwritten.")
}
inputs <- read_analysis_inputs(config)
dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
lock_dir <- file.path(config$output_dir, ".run_lock")
if (!dir.create(lock_dir, showWarnings = FALSE)) {
  stop("Run lock already exists. Do not run two processes in the same output directory.\n",
       "After confirming that no process is using it, manually remove ONLY the empty .run_lock directory.")
}
on.exit({
  # Transient synchronization directory; never remove a nonempty directory.
  if (dir.exists(lock_dir) && length(list.files(lock_dir, all.files = TRUE, no.. = TRUE)) == 0L &&
      identical(normalizePath(dirname(lock_dir)), normalizePath(config$output_dir))) {
    unlink(lock_dir, recursive = TRUE)
  }
}, add = TRUE)
context_path <- file.path(config$output_dir, "run_context.json")
context_key <- checkpoint_key(inputs, config, list(stage = stage, seed = config$seed,
                                                  folds = config$folds, reuse_cv = config$reuse_archived_cv))
if (file.exists(context_path)) {
  old <- jsonlite::read_json(context_path, simplifyVector = TRUE)
  if (!identical(old$key, context_key)) stop("Resume refused: inputs, implementation or settings changed.")
} else {
  jsonlite::write_json(list(key = context_key, stage = stage, input_sha256 = inputs$manifest,
                            code_sha256 = config$implementation_sha256), context_path,
                       auto_unbox = TRUE, pretty = TRUE)
}
config$checkpoint_dir <- NULL
if (stage %in% c("associations", "full")) {
  config$checkpoint_dir <- file.path(config$output_dir, "checkpoints")
  dir.create(config$checkpoint_dir, showWarnings = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(config$output_dir, "sessionInfo.txt"))
if (stage == "validate") {
  result <- validate_against_archive(inputs, config)
  jsonlite::write_json(result, file.path(config$output_dir, "validation.json"),
                       auto_unbox = TRUE, pretty = TRUE, digits = 16)
  if (!isTRUE(result$passed)) stop("Validation did not pass; inspect validation.json.")
  cat("VALIDATION PASSED. Full association/individual-mediation pipeline was NOT run.\n")
} else {
  associations <- fit_associations(inputs, config)
  candidates <- associations$protein[associations$candidate]
  if (stage == "associations") {
    write.csv(associations, file.path(config$output_dir, "protein_associations.csv"),
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
    writeLines(toupper(candidates), file.path(config$output_dir, "candidate_proteins_for_Metascape.txt"))
    if (any(!associations$MASLD_converged)) stop("Incomplete association fits.")
    return(invisible(NULL))
  }
  if (length(candidates) < 2L) stop("Fewer than two candidates; LASSO not estimable.")
  lasso <- fit_lasso(inputs, candidates, config)
  mediation <- fit_mediation(inputs, lasso, config)
  principal <- assemble_principal_table(associations, lasso, mediation)
  write.csv(principal, file.path(config$output_dir, "protein_principal_results.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(mediation$overall, file.path(config$output_dir, "overall_mediation.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(rank_primary_mediators(principal), file.path(config$output_dir, "Figure6_top10_source.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  writeLines(toupper(candidates), file.path(config$output_dir, "candidate_proteins_for_Metascape.txt"))
  if (isTRUE(config$compute_current_smoker_log2npx)) {
    write.csv(fit_current_smoker_trend(inputs, config),
              file.path(config$output_dir, "current_smoker_log2NPX.csv"), row.names = FALSE)
  }
  if (isTRUE(config$keep_individual_scores)) {
    # This file contains participant-level data. Never place it in a public repo.
    write.csv(data.frame(analysis_row = seq_len(nrow(inputs$clinical)),
                        score_lambda1se = lasso$branches$lambda.1se$score,
                        score_lambdamin = lasso$branches$lambda.min$score),
              file.path(config$output_dir, "PRIVATE_participant_scores.csv"), row.names = FALSE)
  }
  # Essential fitted coefficients, covariance matrices, CV curve and folds only;
  # no duplicate raw protein matrix and no participant IDs in this RDS.
  lasso$branches <- lapply(lasso$branches, function(x) { x$score <- NULL; x })
  saveRDS(list(lasso = lasso, mediation = mediation),
          file.path(config$output_dir, "model_objects.rds"))
  metadata <- list(
    stage = "full", cohort_n = nrow(inputs$clinical), proteins = length(inputs$proteins),
    TWFC_significant = sum(associations$TWFC_p_bonferroni < config$alpha, na.rm = TRUE),
    MASLD_significant = sum(associations$MASLD_p_bonferroni < config$alpha & associations$MASLD_converged, na.rm = TRUE),
    overlap = length(candidates), seed = config$seed, folds = config$folds,
    primary_lambda = "lambda.1se", sensitivity_lambda = "lambda.min",
    lasso_action = lasso$action, input_sha256 = inputs$manifest,
    implementation_sha256 = config$implementation_sha256, workers = config$workers,
    failed_MASLD_models = sum(!associations$MASLD_converged),
    failed_mediation_models = sum(!mediation$single$converged),
    mediation_effect_scale = "regmedint approximate log-OR; PM on proportion scale",
    input_boundary = "Post-QC/KNN data; raw preprocessing supplied separately in Python",
    packages = setNames(lapply(c("glmnet", "regmedint", "sandwich", "digest", "jsonlite"),
                              function(p) as.character(utils::packageVersion(p))),
                        c("glmnet", "regmedint", "sandwich", "digest", "jsonlite"))
  )
  jsonlite::write_json(metadata, file.path(config$output_dir, "run_metadata.json"),
                       auto_unbox = TRUE, pretty = TRUE, digits = 16)
  if (metadata$failed_MASLD_models || metadata$failed_mediation_models) {
    stop("Incomplete fits were retained in the result table. Do not describe the run as complete.")
  }
  writeLines("Completed protein association and decomposition fits.", file.path(config$output_dir, "COMPLETE.txt"))
}
}
main()
