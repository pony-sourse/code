input_manifest <- read.csv(epi_manifest,stringsAsFactors=FALSE)
input_files <- setNames(file.path(data_root,input_manifest$Path),input_manifest$Key)
expected_hash <- setNames(input_manifest$SHA256,input_manifest$Key)
raw_ukb <- file.path(data_root,"UKB",c("baseline_covariates.csv","hospital_events.csv","adjudicated_censoring.csv"))
external_out <- file.path(output_root,"External")
ukb_out <- file.path(output_root,"UKB")
pif_out <- file.path(output_root,"PIF")
figure_out <- file.path(output_root,"Figures")
workers <- function(env, default=1L) {
  value <- as.integer(Sys.getenv(env,as.character(default)))
  if(is.na(value) || value<1L) stop("Invalid worker count for ",env)
  value
}
