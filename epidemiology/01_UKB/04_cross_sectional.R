# Figure 2a. Fit the three archived logistic models in each of the ten imputations.
set.seed(ukb_seed)
draws <- readRDS(input_files[["ukb_mids"]])$Sheet2
stopifnot(inherits(draws,"mids"),draws$m==10L)
result <- run_mi_analysis(draws,"logistic",logistic_formulas,"Primary cross-sectional Logistic")
write_ukb_model(result,"OR",file.path(ukb_out,"cross_sectional"))
