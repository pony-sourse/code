args <- commandArgs(TRUE)
if (length(args) != 1L || !args %in% c("NHANES", "KNHANES", "CHARLS")) {
  stop("Supply NHANES, KNHANES or CHARLS.")
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
module_root <- dirname(normalizePath(script, mustWork = TRUE))
repo_root <- dirname(dirname(module_root))
source(file.path(repo_root, "config.R"), encoding = "UTF-8")
suppressPackageStartupMessages({ library(data.table); library(haven); library(readxl); library(mice) })
out <- file.path(output_root, "raw_surveys", args)
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Choose a new output directory for survey reconstruction.")
}
scratch <- file.path(out, "intermediate")
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)

if (args == "CHARLS") {
  source(file.path(module_root, "charls_phenotype_mice.R"), encoding = "UTF-8")
} else {
  source(file.path(module_root, "survey_fields.R"), encoding = "UTF-8")
  source(file.path(module_root, "survey_phenotypes_mice.R"), encoding = "UTF-8")
  if (args == "KNHANES") {
    prepandemic <- FALSE
    raw <- rbind0(lapply(kr_years, kr_raw))
    diet <- rbind0(lapply(kr_years, function(y) diet_kr(raw[year == y], y)))
    # The source common frame carries NHANES-only variables as structural NA in KNHANES.
    diet[, (c("ggt","ogtt","tg_mmol","wt_fast")) := NA_real_]
    cohort <- make_cohort(diet, "KNHANES_HSI")
    saveRDS(list(kr = raw), file.path(out, "raw.rds"))
    fit_mice(cohort$data, "KNHANES_HSI")
  } else {
    # Earlier waves contribute to the archived imputation fit. Survey
    # regression subsequently restricts the reported domain to 2005 onward.
    old_years <- seq(2001L, 2015L, 2L)
    prepandemic <- FALSE
    raw_old <- rbind0(lapply(old_years, nh_raw))
    diet_old <- rbind0(lapply(old_years, function(y) diet_nh(raw_old[year == y], y)))
    previous <- make_cohort(diet_old, "NHANES_FLI")
    # The revised CDC files have pre-pandemic-specific weights and BP fields.
    lines <- readLines(file.path(module_root, "survey_fields.R"), encoding = "UTF-8")
    code <- lines[seq.int(grep("^nh_raw <-", lines), grep("^kr_raw <-", lines) - 1L)]
    code <- gsub("WTMEC2YR", "WTMECPRP", code, fixed = TRUE)
    code <- gsub("WTINT2YR", "WTINTPRP", code, fixed = TRUE)
    code <- gsub("WTSAF2YR", "WTSAFPRP", code, fixed = TRUE)
    code <- gsub('WTDRD1"', 'WTDRD1PP"', code, fixed = TRUE)
    code <- sub('BPX=setNames(c(paste0("BPXSY",1:4),paste0("BPXDI",1:4))',
                'BPXO=setNames(c(paste0("BPXOSY",1:4),paste0("BPXODI",1:4))', code, fixed = TRUE)
    fresh <- get_cdc
    get_cdc <- function(y,m,optional=FALSE) fresh(y,m,optional,prepandemic=TRUE)
    eval(parse(text = code, encoding = "UTF-8"))
    prepandemic <- TRUE
    raw_prp <- nh_raw(2017L)
    added <- make_cohort(diet_nh(copy(raw_prp), 2017L), "NHANES_FLI")
    combined <- rbind0(list(previous$data, added$data))
    raw <- rbind0(list(raw_old, raw_prp))
    stopifnot(!anyDuplicated(combined$eid), !anyDuplicated(raw$id))
    combined[, Weight.scaled.for.pool := ifelse(Survey.year == 2017L, 3.2, 2)]
    raw[, Weight.scaled.for.pool := ifelse(year == 2017L, 3.2, 2)]
    for (v in c("wt_fast","mec","wt_diet","wt_diet2")) {
      combined[, (v) := get(v) * Weight.scaled.for.pool]
      raw[, (v) := get(v) * Weight.scaled.for.pool]
    }
    combined[, Survey.weight := wt_fast / sum(c(rep(2, 8), 3.2))]
    for (v in c("Sex","TWFC","Education","Ethnic.background","Alcohol.drinker.status","IPAQ.activity.group")) {
      combined[, (v) := as.integer(as.character(get(v)))]
    }
    saveRDS(list(raw = raw, data = combined), file.path(out, "nhanes_expanded_raw.rds"))
    cohort <- list(flow = rbind0(list(previous$flow, added$flow)))
    fit_mice(combined, "NHANES_FLI_expanded")
  }
  fwrite(cohort$flow, file.path(out, "survey_flow.csv"))
}
