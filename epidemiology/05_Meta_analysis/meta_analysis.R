# Two-stage inverse-variance pooling on log ORs from independently fitted cohorts.
run_meta_four <- function(first_stage) {
  cohort_order <- c("UKB","NHANES","KNHANES","CHARLS")
  datasets <- list(
    Four_cohorts=cohort_order,
    Leave_out_UKB=setdiff(cohort_order,"UKB"),
    Leave_out_NHANES=setdiff(cohort_order,"NHANES"),
    Leave_out_KNHANES=setdiff(cohort_order,"KNHANES"),
    Leave_out_CHARLS=setdiff(cohort_order,"CHARLS"),
    FLI_only=c("UKB","NHANES"),
    HSI_and_LAP=c("KNHANES","CHARLS"))
  x <- copy(first_stage)
  comparisons <- c("Short:Reference", "Long:Reference", "Short:Long")
  x[, Comparison := match(paste(Contrast, Reference, sep=":"), comparisons)]
  expected <- CJ(Cohort=cohort_order, Model=1:3, Comparison=1:3)
  observed <- x[, .(Cohort, Model, Comparison)]
  stopifnot(nrow(x)==nrow(expected), fsetequal(observed, expected),
            all(x$Imputations==10L), all(is.finite(x$Beta)), all(is.finite(x$SE) & x$SE>0),
            all(is.finite(x$L) & x$L>0 & x$L<=x$OR & x$OR<=x$U & is.finite(x$U)),
            all(x$Cases.exp>=0 & x$Cases.exp<=x$N.exp & x$N.exp<=x$N),
            all(x$Cases.ref>=0 & x$Cases.ref<=x$N.ref & x$N.ref<=x$N))
  counts <- dcast(x, Cohort + Model ~ Comparison, value.var=c("N", "Cases", "N.exp", "N.ref", "Cases.exp", "Cases.ref"))
  stopifnot(counts[,all(N_1==N_2 & Cases_1==Cases_2 & N.ref_1==N.ref_2 & Cases.ref_1==Cases.ref_2 &
                       N.exp_1+N.exp_2==N_3 & Cases.exp_1+Cases.exp_2==Cases_3 &
                       N.exp_1==N.exp_3 & N.exp_2==N.ref_3 &
                       Cases.exp_1==Cases.exp_3 & Cases.exp_2==Cases.ref_3 &
                       N_1==N.ref_1+N_3 & Cases_1==Cases.ref_1+Cases_3)])
  arms <- lapply(datasets, function(ids) x[Cohort %in% ids])
  pooled <- list(); weights <- list()
  for (arm in names(arms)) for (m in 1:3) for (cmp in 1:3) {
    d <- arms[[arm]][Model==m & Comparison==cmp]
    d <- d[match(intersect(cohort_order,d$Cohort),Cohort)]
    common <- metafor::rma.uni(yi=d$Beta,sei=d$SE,method="FE")
    random <- metafor::rma.uni(yi=d$Beta,sei=d$SE,method="REML",test="adhoc")
    i2 <- if(common$QE>0)100*max(0,1-(nrow(d)-1)/common$QE) else 0
    chosen <- if(i2>50)"REML + modified Knapp–Hartung" else "Common effect"
    for(method in c("Common effect","REML + modified Knapp–Hartung")) {
      fit <- if(method=="Common effect")common else random
      w <- 1/(d$SE^2+fit$tau2)
      pooled[[length(pooled)+1L]] <- data.table(Analysis=arm,Model=m,Comparison=cmp,Method=method,
        Selected=method==chosen,K=nrow(d),N=sum(d$N),Cases=sum(d$Cases),Beta=as.numeric(coef(fit)),
        SE=as.numeric(fit$se),OR=exp(as.numeric(coef(fit))),L=exp(fit$ci.lb),U=exp(fit$ci.ub),
        P=fit$pval,I2=i2,Q=common$QE,Q.df=nrow(d)-1L,Q.P=common$QEp,Tau2=fit$tau2)
      weights[[length(weights)+1L]] <- data.table(Analysis=arm,Model=m,Comparison=cmp,Method=method,
        Selected=method==chosen,Cohort=d$Cohort,Weight_pct=100*w/sum(w))
    }
  }
  list(effects=x,pooled=rbindlist(pooled),weights=rbindlist(weights))
}

cohorts <- c("UKB", "NHANES", "KNHANES", "CHARLS")
files <- file.path(external_out, paste0(cohorts, "_models.csv"))
tables <- Map(function(path, cohort) {
  rows <- fread(path)
  if (!identical(unique(rows$Cohort), cohort)) stop("Cohort does not match input file: ", path)
  rows
}, files, cohorts)
result <- run_meta_four(rbindlist(tables, use.names=TRUE, fill=TRUE))
fwrite(result$effects, file.path(external_out, "four_cohort_first_stage.csv"))
fwrite(result$pooled, file.path(external_out, "four_cohort_meta.csv"))
fwrite(result$weights, file.path(external_out, "four_cohort_weights.csv"))
print(result$pooled[Analysis=="Four_cohorts" & Model==3L & Selected])
