# Render manuscript estimands from computed aggregate results.
library(ggplot2)
need <- function(path) {
  if(!file.exists(path)) stop("Figure input missing: ",path,". Run the corresponding analysis module first.")
  fread(path)
}
renderer <- file.path(package,"06_Visualization")
source(file.path(renderer,"plot_ukb_sequential.R"),local=TRUE,encoding="UTF-8")
render_ukb_sequential(need(file.path(ukb_out,"cross_sectional.csv")),need(file.path(ukb_out,"prospective.csv")),
               file.path(figure_out,"Supplementary_Figure_4_UKB.pdf"))
subgroup <- need(file.path(ukb_out,"UKB_strata_effects.csv"))
subgroup_tests <- need(file.path(ukb_out,"UKB_strata_interaction.csv"))
source(file.path(renderer,"subgroup_figures.R"),local=TRUE,encoding="UTF-8")
render_subgroups(subgroup,subgroup_tests,file.path(figure_out,"Supplementary_Figure_1_subgroups.pdf"))
joint <- fread(file.path(ukb_out,"joint_effects.csv"),colClasses=c(group="character"))[variant=="Historical"]
joint_additive <- need(file.path(ukb_out,"joint_additive.csv"))[variant=="Historical"]
joint_interaction <- need(file.path(ukb_out,"joint_interaction.csv"))
render_joint(joint,joint_additive,file.path(figure_out,"Supplementary_Figure_2_joint_associations.pdf"))
prs_results <- jsonlite::fromJSON(file.path(ukb_out,"Numerical_Results.json"))
source(file.path(renderer,"plot_prs.R"),local=TRUE,encoding="UTF-8")
render_prs(prs_results,file.path(renderer,"prs_plot_layout.R"),file.path(figure_out,"Figure_4_PRS.pdf"))
tables <- list(Table1_Cross_sectional=need(file.path(ukb_out,"UKB_Table1_Cross-sectional.csv")),
               Table1_Prospective=need(file.path(ukb_out,"UKB_Table1_Prospective.csv")),
               Supplementary_Table_2=need(file.path(ukb_out,"complete_case_logistic.csv")),
               Supplementary_Table_3=need(file.path(ukb_out,"complete_case_cox.csv")),
               Supplementary_Table_4=need(file.path(ukb_out,"first_year_excluded.csv")),
               Subgroup_interactions=need(file.path(ukb_out,"UKB_strata_interaction.csv")),
               Joint_additive=joint_additive,Joint_multiplicative=joint_interaction,
               PRS_additive=prs_results$additive,PRS_multiplicative=prs_results$multiplicative,
               PRS_trends=prs_results$trends)
openxlsx::write.xlsx(tables,file.path(figure_out,"Manuscript_epidemiology_tables.xlsx"),overwrite=TRUE)
