# Preserve row order and factor levels from the study's paired-visit freeze.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
write_tab <- function(data, name) fwrite(data, file.path(tmp, paste0(name, ".csv")))
require_file <- function(path) {
  if (!file.exists(path)) stop("Missing controlled repeat-visit input: ", path, call. = FALSE)
  path
}
mids_prior <- readRDS(require_file(cumulative$prior_mids))$joint
base <- as.data.table(readRDS(require_file(cumulative$prior_draws))$joint[[1L]])
old_aligned <- readRDS(require_file(cumulative$spline_mids))
long <- as.data.table(readRDS(require_file(cumulative$visits)))
paired <- long[instance %in% 0:1 & eid %in% base$eid & date_ok & TWFC_valid]
stopifnot(!anyDuplicated(base$eid), !anyDuplicated(paired, by = c("eid", "instance")),
          nrow(paired) == 2L * nrow(base), all(paired$TWFC_raw %in% 1:5))
source(file.path(repo_root,"epidemiology","Functions","phenotype_helpers.R"),local=TRUE,encoding="UTF-8")
paired[, measured_FLI := ukb_fli(TG_mmol * 88.57,BMI,GGT,Waist)]
stopifnot(all(is.finite(paired$measured_FLI)), max(abs(paired$measured_FLI - paired$FLI)) < 1e-8)
paired[, FLI := measured_FLI]
wide <- dcast(paired, eid ~ instance, value.var = c("TWFC_raw", "visit_date", "FLI", "BMI"))
wide <- wide[match(base$eid, eid)]
stopifnot(identical(base$eid, wide$eid), all(wide$visit_date_1 > wide$visit_date_0))
rank1 <- 6 - wide$TWFC_raw_0
rank2 <- 6 - wide$TWFC_raw_1
sum5 <- rank1 + rank2
sum3 <- 6 - pmin(wide$TWFC_raw_0 - 1, 2) - pmin(wide$TWFC_raw_1 - 1, 2)
joint <- mids_prior$data
years <- as.numeric(wide$visit_date_1 - wide$visit_date_0) / 365.25
stopifnot(length(sum5) == nrow(joint), all(sum5 == joint$sum5),
          max(abs(joint$years - years)) < 1e-8,
          max(abs(wide$FLI_0 - joint$FLI_T1), abs(wide$FLI_1 - joint$FLI_T2)) < 1e-8,
          max(abs(wide$BMI_0 - joint$BMI_T1)) < 1e-8)
base[, `:=`(sum3 = sum3, pack = joint$pack)]
selection <- is.finite(joint$pack)
data409 <- base[selection]

rcs3 <- function(x, k) {
  (pmax(x-k[1],0)^3-((k[3]-k[1])*pmax(x-k[2],0)^3-
     (k[2]-k[1])*pmax(x-k[3],0)^3)/(k[3]-k[2]))/(k[3]-k[1])^2
}
adjust <- c("FLI_T1", "years", "Age", "Sex", "Ethnicity", "Education", "Townsend",
            "Alcohol", "pack", "IPAQ", "Diet")
terms_by <- list(M4 = adjust, M5 = c(adjust, "BMI_T1"),
                 B4 = c(adjust, "BMI_T1", "FLI_rcs"),
                 Both_RCS = c(adjust, "BMI_T1", "FLI_rcs", "BMI_rcs"))
forms <- lapply(terms_by, function(v) reformulate(c("sum5", v), "FLI_T2"))
imp_input <- joint[selection, ]
imp_input$sum5 <- sum5[selection]
imp_input$FLI_rcs <- rcs3(imp_input$FLI_T1, cumulative$fli_knots)
imp_input$BMI_rcs <- rcs3(imp_input$BMI_T1, cumulative$bmi_knots)
rownames(imp_input) <- NULL
imp_method <- setNames(rep("", ncol(imp_input)), names(imp_input))
missing_here <- names(which(colSums(is.na(imp_input)) > 0L))
imp_method[missing_here] <- mids_prior$method[missing_here]
stopifnot(all(imp_method[missing_here] != ""))
imp_pred <- mice::make.predictorMatrix(imp_input)
imp_pred[imp_method == "", ] <- 0L
stopifnot(identical(imp_input, old_aligned$data),
          identical(imp_pred, old_aligned$predictorMatrix),
          identical(imp_method, old_aligned$method))

ci <- function(b,u,df, null=0) {
  m <- length(b)
  B <- if(m>1) var(b) else 0
  U <- mean(u)
  est <- mean(b)
  V <- U+(1+1/m)*B
  o <- if(B>0) mice::pool.scalar(b,u,n=df+1,k=1) else NULL
  rdf <- if(is.null(o)) df else o$df
  SE <- sqrt(V)
  c(beta=est,se=SE,lo=est-qt(.975,rdf)*SE,hi=est+qt(.975,rdf)*SE,
    p=2*pt(-abs((est-null)/SE),rdf),df=rdf,fmi=if(is.null(o)) 0 else o$fmi,
    within=U,between=B,total=V)
}
