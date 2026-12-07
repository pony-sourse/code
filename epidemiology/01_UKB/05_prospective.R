# Figure 2b. Full cohort Cox models with per-imputation Schoenfeld diagnostics.
set.seed(ukb_seed)
draws <- readRDS(input_files[["ukb_mids"]])$Sheet1
stopifnot(inherits(draws,"mids"),draws$m==10L)
result <- run_mi_analysis(draws,"cox",cox_formulas,"Primary prospective Cox",run_ph_test=TRUE)
write_ukb_model(result,"HR",file.path(ukb_out,"prospective"))
fwrite(result$ph_tests,file.path(ukb_out,"prospective_PH.csv"))
