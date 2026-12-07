# Supplementary Tables 5–6 from fitted aggregate estimates.
pif_table_input <- file.path(pif_out,"PIF_scenarios.csv")
if(!file.exists(pif_table_input))
  stop("PIF tables require computed PIF_scenarios.csv. Run the PIF module first.")
pif <- fread(pif_table_input)
stopifnot(nrow(pif)==12L,!anyDuplicated(pif[,.(Population,Outcome,Scenario)]),
          all(pif$Bootstrap.success==200L))
cols <- c("Population","Outcome","Scenario","N","Reassigned","Observed.predicted","Counterfactual.predicted",
          "PIF.percent","PIF.lower","PIF.upper","Cases.prevented","Cases.lower","Cases.upper")
# Annual US cost inputs stated in Supplementary Methods. These are illustrative equivalents.
direct <- 1612.18
combined <- direct+2947.36
cost <- pif[,.(Population,Outcome,Scenario,
  Direct.USD=Cases.prevented*direct,Direct.lower=Cases.lower*direct,Direct.upper=Cases.upper*direct,
  Combined.USD=Cases.prevented*combined,Combined.lower=Cases.lower*combined,Combined.upper=Cases.upper*combined)]
tables <- merge(pif[,..cols],cost,by=c("Population","Outcome","Scenario"),sort=FALSE)
fwrite(tables[Population=="Full cohort"&Scenario=="S3"],file.path(figure_out,"Supplementary_Table_5_PIF.csv"))
fwrite(tables,file.path(figure_out,"Supplementary_Table_6_economic_equivalents.csv"))
cat("PIF tables read aggregate estimates from ",basename(pif_table_input),".\n",sep="")
