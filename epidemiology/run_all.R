# Run with Rscript --vanilla run_all.R [--check] [modules...].
arg <- commandArgs(TRUE)
if(any(arg %in% c("--help","-h"))) {
  cat("Usage: Rscript --vanilla run_all.R [--check] [UKB NHANES KNHANES CHARLS UKBMetaInputs Meta Figure2 Figures]\n",
      "UKB modules: UKBPrepare UKBImputation UKBBaseline UKBCrossSectional UKBProspective UKBCurrentSmokers UKBMetaInputs\n",
      "             UKBSubgroup UKBSensitivity UKBPH UKBFlow UKBMissingness UKBJoint UKBPRS PIF PIFTables\n",
      "PIF and imputation run only when explicitly selected. --check validates code, packages, and inputs.\n")
  quit(save="no")
}
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
package <- dirname(normalizePath(script,winslash="/",mustWork=TRUE))
repo_root <- dirname(package)
source(file.path(repo_root,"config.R"),encoding="UTF-8")
data_root <- epi_data
output_root <- epi_output
source(file.path(package,"paths.R"),encoding="UTF-8")
check_only <- "--check" %in% arg
requested <- arg[!arg%in%"--check"]
if(!length(requested)) requested <- c("UKB","NHANES","KNHANES","CHARLS","UKBMetaInputs","Meta","Figure2","Figures")

primary_ukb <- c("UKBBaseline","UKBCrossSectional","UKBProspective","UKBCurrentSmokers",
                "UKBSubgroup","UKBSensitivity","UKBJoint","UKBPRS")
modules <- unique(unlist(lapply(requested,function(x) if(x=="UKB") primary_ukb else x)))
steps <- c(UKBPrepare="01_UKB/01_data_preparation.R",UKBImputation="01_UKB/02_multiple_imputation.R",
  UKBBaseline="01_UKB/03_baseline_characteristics.R",UKBCrossSectional="01_UKB/04_cross_sectional.R",
  UKBProspective="01_UKB/05_prospective.R",UKBCurrentSmokers="01_UKB/06_current_smokers.R",
  UKBSubgroup="01_UKB/07_subgroup_interaction.R",UKBSensitivity="01_UKB/08_sensitivity_analysis.R",
  PIF="01_UKB/09_counterfactual_PIF.R",UKBJoint="01_UKB/10_joint_association.R",UKBPRS="01_UKB/11_prs_analysis.R",
  UKBPH="01_UKB/05_ph_diagnostics.R", UKBFlow="01_UKB/recruitment_flow.R",
  UKBMissingness="01_UKB/missingness.R", UKBMetaInputs="01_UKB/fit_ukb_harmonized.R",
  NHANES="Functions/fit_survey_models.R", KNHANES="Functions/fit_survey_models.R",
  CHARLS="Functions/fit_survey_models.R", Meta="05_Meta_analysis/meta_analysis.R",
  ExternalTables="06_Visualization/external_tables_and_flow.R",
  Figure2="06_Visualization/plot_four_cohort_forest.R",
  Figures="06_Visualization/manuscript_figures.R",PIFTables="06_Visualization/pif_tables.R")
unknown <- setdiff(modules,names(steps))
if(length(unknown)) stop("Unknown module: ",paste(unknown,collapse=", "))
if(getRversion()!="4.5.2") warning("The verified analysis used R 4.5.2.")
dependencies <- c("data.table","readxl","survival","mice","miceadds","openxlsx","survey","metafor",
                  "emmeans","digest","jsonlite","numDeriv","nortest","ggplot2")
missing <- dependencies[!vapply(dependencies,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Missing R packages. See SOFTWARE.csv: ",paste(missing,collapse=", "))
for(path in list.files(package,pattern="[.]R$",recursive=TRUE,full.names=TRUE)) parse(text=readLines(path,encoding="UTF-8",warn=FALSE),encoding="UTF-8")
for(dep in c("data.table","survival","mice","survey","emmeans")) suppressPackageStartupMessages(library(dep,character.only=TRUE))
setDTthreads(1L)
options(survey.lonely.psu="adjust",survey.adjust.domain.lonely=TRUE)
for(f in c("imputation_functions.R","regression_functions.R","statistical_functions.R","survey_design.R","survey_regression.R"))
  source(file.path(package,"Functions",f),encoding="UTF-8")
required <- list(UKBImputation="ukb_raw",UKBBaseline="pif_workbook",UKBCrossSectional="ukb_mids",
  UKBProspective="ukb_mids",UKBCurrentSmokers="ukb_mids",UKBMetaInputs="ukb_mids",UKBSubgroup=c("ukb_mids","pif_workbook"),
  UKBSensitivity="ukb_mids",UKBPH="ukb_mids",UKBFlow=c("pif_workbook","ukb_mids"),UKBMissingness="ukb_raw",PIF="pif_workbook",UKBJoint="pif_workbook",
  UKBPRS=c("pif_workbook","genetics"),NHANES=c("nhanes_mids","nhanes_design"),
  KNHANES=c("knhanes_mids","knhanes_design"),CHARLS=c("charls_mids","charls_design"),
  ExternalTables=c("nhanes_mids","nhanes_design","knhanes_mids","knhanes_design","charls_mids","charls_design"))
for(key in unique(unlist(required[modules],use.names=FALSE))) {
  path <- input_files[[key]]
  if(!file.exists(path)) stop("Missing authorized input [",key,"]: ",path,call.=FALSE)
  if(digest::digest(file=path,algo="sha256")!=expected_hash[[key]]) stop("SHA-256 mismatch [",key,"]: ",path,call.=FALSE)
}
if ("UKBFlow" %in% modules && !file.exists(ukb_recruitment))
  stop("Missing controlled UKB recruitment export: ", ukb_recruitment)
if("UKBPrepare"%in%modules && !all(file.exists(raw_ukb)))
  stop("Missing harmonized UKB preparation input: ",paste(raw_ukb[!file.exists(raw_ukb)],collapse=", "))
require_results <- function(consumer, producer, paths) {
  consumer_index <- match(consumer, modules)
  if (is.na(consumer_index)) return(invisible(NULL))
  producer_index <- match(producer, modules)
  if (!is.na(producer_index)) {
    if (producer_index >= consumer_index) stop("Run ", producer, " before ", consumer, call.=FALSE)
    return(invisible(NULL))
  }
  missing <- paths[!file.exists(paths)]
  if (length(missing))
    stop(consumer, " needs output from ", producer, ": ", paste(missing, collapse=", "), call.=FALSE)
}
for (cohort in c("UKB", "NHANES", "KNHANES", "CHARLS")) {
  producer <- if (cohort=="UKB") "UKBMetaInputs" else cohort
  require_results("Meta", producer, file.path(external_out, paste0(cohort, "_models.csv")))
}
require_results("Figure2", "Meta", file.path(external_out,
  c("four_cohort_first_stage.csv", "four_cohort_meta.csv", "four_cohort_weights.csv")))
require_results("Figure2", "UKBProspective", file.path(ukb_out, "prospective.csv"))
require_results("Figure2", "UKBCurrentSmokers", file.path(ukb_out, c("UKB_counts.csv", "UKB_current_models.csv")))
if(check_only) {
  cat("Preflight passed for ",paste(modules,collapse=", "),". No models run.\n",sep="")
  quit(save="no")
}
Sys.setenv(NHB_UKB_OUTPUT=ukb_out,UKB_NHB_MIDS=input_files[["ukb_mids"]],UKB_PIF_WORKBOOK=input_files[["pif_workbook"]],
  UKB_NHB_RAW_EXCEL=input_files[["ukb_raw"]],NHB_UKB_MICE_OUTPUT=file.path(output_root,"private","Historical_MICE"),
  UKB_NHB_GENETICS=input_files[["genetics"]],
  UKB_NHB_RECRUITMENT=ukb_recruitment, NHB_STRATA_WORKERS=workers("TWFC_STRATA_WORKERS"),NHB_PH_WORKERS=workers("TWFC_PH_WORKERS"))
for(path in c(ukb_out,external_out,pif_out,figure_out)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
for(module in modules) {
  cat("Running ",module,"\n",sep="")
  Sys.setenv(TWFC_MODULE_SCRIPT=file.path(package,steps[[module]]))
  stage <- new.env(parent=globalenv())
  stage$module_name <- module
  sys.source(file.path(package,steps[[module]]),envir=stage,keep.source=FALSE)
  if(module=="PIF") {
    stage$run_historical_pif()
    sys.source(file.path(package,steps[["PIFTables"]]),envir=stage,keep.source=FALSE)
  }
}
