# UKB phenotype interface for authorised baseline and inpatient extracts.

source(file.path(package,"Functions","phenotype_helpers.R"),local=TRUE,encoding="UTF-8")

ukb_baseline <- function(d) {
  needed <- c("eid","smoking","twfc_raw","sex","bmi","waist_cm","tg_mg_dl","ggt","glucose_mg_dl",
              "diabetes","glucose_therapy","sbp","dbp","bp_therapy","hdl_mg_dl","lipid_therapy",
              "cigarettes_day","age_at_baseline","age_at_start")
  stopifnot(all(needed%in%names(d)),!anyNA(d$eid),!anyDuplicated(d$eid),
            all(is.na(d$sex)|d$sex%in%c("Male","Female")))
  d$fli <- with(d,ukb_fli(tg_mg_dl,bmi,ggt,waist_cm))
  d$cmrf <- with(d,bmi>=25 | (sex=="Male" & waist_cm>94) | (sex=="Female" & waist_cm>80) |
    glucose_mg_dl>=100 | diabetes | glucose_therapy | sbp>=130 | dbp>=85 | bp_therapy |
    tg_mg_dl>=150 | lipid_therapy | (sex=="Male" & hdl_mg_dl<40) | (sex=="Female" & hdl_mg_dl<50))
  d$masld <- with(d,ifelse(is.na(fli),NA_integer_,as.integer(fli>=60 & cmrf)))
  d$pack_years <- ifelse(d$smoking=="Never",0,with(d,cigarettes_day/20*(age_at_baseline-age_at_start)))
  d$pack_years[is.finite(d$pack_years)&d$pack_years<0] <- NA_real_
  d$twfc4 <- ifelse(d$smoking=="Never",0L,c(3L,2L,1L,1L,1L)[match(d$twfc_raw,1:5)])
  d$eligible <- with(d,smoking=="Never" | (smoking=="Current" & !is.na(twfc4) & is.finite(pack_years))) %in% TRUE &
    !is.na(d$masld)
  d
}

ukb_follow_up <- function(baseline,diagnoses,censoring) {
  stopifnot(all(c("eid","baseline_date","eligible","masld")%in%names(baseline)),
    all(c("eid","icd10","diagnosis_date")%in%names(diagnoses)),
    all(c("eid","censor_date","censor_reason")%in%names(censoring)),!anyDuplicated(censoring$eid))
  b <- baseline[which(baseline$eligible & baseline$masld==0L),]
  b$baseline_date <- as.Date(b$baseline_date)
  idx <- match(b$eid,censoring$eid)
  stopifnot(!anyNA(idx),!anyNA(b$baseline_date),!anyNA(censoring$censor_date[idx]))
  b$censor_date <- as.Date(censoring$censor_date[idx]); b$censor_reason <- censoring$censor_reason[idx]
  event <- diagnoses[toupper(gsub("[. ]","",diagnoses$icd10))%in%c("K760","K758"),]
  event$diagnosis_date <- as.Date(event$diagnosis_date)
  event <- event[!is.na(event$diagnosis_date),]
  event <- merge(event,b[,c("eid","baseline_date","censor_date")],by="eid")
  event <- event[which(event$diagnosis_date>event$baseline_date & event$diagnosis_date<=event$censor_date),]
  event <- event[order(event$diagnosis_date),]
  first <- event$diagnosis_date[match(b$eid,event$eid)]
  end <- b$censor_date; end[!is.na(first)] <- first[!is.na(first)]
  b$event <- as.integer(!is.na(first))
  b$years <- as.numeric(end-as.Date(b$baseline_date))/365.25
  stopifnot(all(is.finite(b$years)&b$years>0))
  b
}

# Optional harmonized-input interface. The archived primary models read the frozen MIDS.
read_ukb_input <- function(path) fread(path,colClasses=c(eid="character"),data.table=FALSE)
baseline <- ukb_baseline(read_ukb_input(raw_ukb[1L]))
followup <- ukb_follow_up(baseline,read_ukb_input(raw_ukb[2L]),read_ukb_input(raw_ukb[3L]))
private_out <- file.path(output_root,"private","UKB_preparation")
dir.create(private_out,recursive=TRUE,showWarnings=FALSE)
fwrite(baseline[baseline$eligible,],file.path(private_out,"cross_sectional.csv"))
fwrite(followup,file.path(private_out,"prospective.csv"))
