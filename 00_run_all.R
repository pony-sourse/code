arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- dirname(normalizePath(sub("^--file=", "", arg), mustWork = TRUE))
source(file.path(repo_root, "config.R"), encoding = "UTF-8")

modules <- c("ukb", "external", "cumulative", "sensitivity", "pif", "genetics",
             "proteomics", "network", "figures")
selected <- commandArgs(TRUE)
if (any(selected %in% c("--help", "-h"))) {
  cat("Usage: Rscript --vanilla 00_run_all.R [MODULE ...]\n",
      "Default order:", paste(modules, collapse = ", "), "\n",
      "Other modules: ukb-prepare ukb-imputation raw-nhanes raw-knhanes raw-charls raw-protein-qc raw-protein-knn",
      "protein-associations protein-validation protein-figure figure2\n")
  quit(save = "no")
}
if (!length(selected)) selected <- modules

check <- identical(selected, "--check")
if (check) {
  scripts <- list.files(repo_root, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
  for (script in scripts) {
    parse(text = readLines(script, encoding = "UTF-8", warn = FALSE), encoding = "UTF-8")
  }
  software <- read.csv(file.path(repo_root, "SOFTWARE.csv"))
  packages <- unique(software$component[software$type == "R package" & software$scope == "direct"])
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  cat(length(scripts), "R scripts parsed. All listed R packages load.\n")
  quit(save = "no")
}

run <- function(program, args) {
  status <- system2(program, args = shQuote(args))
  if (!identical(status, 0L)) stop("Module failed with exit code ", status, call. = FALSE)
}
r <- function(name, args = character()) {
  exe <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  run(file.path(R.home("bin"), exe), c("--vanilla", "--encoding=UTF-8", file.path(repo_root, name), args))
}
epi <- function(...) r("epidemiology/run_all.R", c(...))
prot <- function(stage) r("proteomics/run.R", c("--stage", stage))
python <- function(script, args) {
  run(Sys.getenv("TWFC_PYTHON", "python"), c(file.path(repo_root, script), args))
}
protein_figure <- function() r("proteomics/plot_proteomic_signature.R", c(proteomic$output_dir, file.path(proteomic$output_dir, "Figure_5.pdf")))

for (module in unique(selected)) {
  message("Running ", module)
  switch(module,
    ukb = epi("UKBFlow", "UKBBaseline", "UKBCrossSectional", "UKBProspective", "UKBCurrentSmokers", "UKBMissingness"),
    external = epi("NHANES", "KNHANES", "CHARLS", "UKBMetaInputs", "Meta", "ExternalTables"),
    cumulative = r("cumulative/run.R"),
    sensitivity = epi("UKBSubgroup", "UKBSensitivity", "UKBPH", "UKBJoint"),
    pif = epi("PIF"),
    genetics = epi("UKBPRS"),
    proteomics = prot("full"),
    network = {
      r("run_pathway_network.R")
      python("proteomics/assemble_pathway_figure.py", file.path(output_root, "network"))
    },
    figure2 = epi("Figure2"),
    figures = {
      epi("Figure2", "Figures")
      python("epidemiology/06_Visualization/plot_external_meta_forest.py", epi_output)
      protein_figure()
    },
    `ukb-prepare` = epi("UKBPrepare"),
    `ukb-imputation` = epi("UKBImputation"),
    `raw-nhanes` = r("epidemiology/raw_surveys/run.R", "NHANES"),
    `raw-knhanes` = r("epidemiology/raw_surveys/run.R", "KNHANES"),
    `raw-charls` = r("epidemiology/raw_surveys/run.R", "CHARLS"),
    `protein-associations` = prot("associations"),
    `protein-validation` = prot("validate"),
    `protein-figure` = protein_figure(),
    `raw-protein-qc` = {
      dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
      python("proteomics/preprocessing/qc_only.py", c("--protein-csv", proteomic$raw_csv,
             "--output", file.path(output_root, "protein_raw_qc.json")))
    },
    `raw-protein-knn` = python("proteomics/preprocessing/prepare_raw.py",
      c("--protein-csv", proteomic$raw_csv, "--clinical-xlsx", proteomic$clinical_xlsx,
        "--sheet", proteomic$clinical_sheet, "--output", file.path(output_root, "protein_preprocessing"))),
    stop("Unknown module: ", module, call. = FALSE)
  )
}
