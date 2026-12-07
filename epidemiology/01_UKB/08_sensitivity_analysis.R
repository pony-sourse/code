# Supplementary Tables 2–4: the archived fixed complete-case masks and first-year exclusion.
set.seed(ukb_seed)
bundle <- readRDS(input_files[["ukb_mids"]])
EARLY_EVENT_CUTOFF <- 1
cs <- bundle$Sheet2
pr <- bundle$Sheet1
stopifnot(cs$m==10L,pr$m==10L)
cross <- run_mi_analysis(cs,"logistic",logistic_formulas,"Sensitivity 1 Logistic complete-case",
  complete_case_mask=make_complete_case_mask(cs,"Cross-sectional"))
pros <- run_mi_analysis(pr,"cox",cox_formulas,"Sensitivity 2 Cox complete-case",
  complete_case_mask=make_complete_case_mask(pr,"Prospective"))
early <- run_mi_analysis(pr,"cox",cox_formulas,"Sensitivity 3 Cox excluding first-year events",
  exclude_early_events=TRUE)
write_ukb_model(cross,"OR",file.path(ukb_out,"complete_case_logistic"))
write_ukb_model(pros,"HR",file.path(ukb_out,"complete_case_cox"))
write_ukb_model(early,"HR",file.path(ukb_out,"first_year_excluded"))
