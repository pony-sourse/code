stopifnot(!any(impute_vars <- c("sum5","FLI_T1","FLI_T2","BMI_T1","pack","FLI_rcs","BMI_rcs") %in% missing_here))
set.seed(cumulative$seed)
new_mi <- mice::mice(imp_input,m=cumulative$m,maxit=cumulative$iterations,seed=cumulative$seed,method=imp_method,
 predictorMatrix=imp_pred,printFlag=FALSE)
stopifnot(new_mi$m==cumulative$m,new_mi$iteration==cumulative$iterations,new_mi$seed==cumulative$seed,
 identical(new_mi$predictorMatrix,old_aligned$predictorMatrix),
 identical(new_mi$method,old_aligned$method))
as_draws <- function(obj) lapply(seq_len(obj$m),function(i) {
 d <- mice::complete(obj,i)
 for(v in names(imp_input)){
   obs <- !is.na(imp_input[[v]])
   stopifnot(identical(d[[v]][obs],imp_input[[v]][obs]),!anyNA(d[[v]]))
 }
 setDT(d)
 d[,eid:=data409$eid]
 setcolorder(d,c("eid",names(imp_input)))
 d
})
final10 <- as_draws(new_mi)
final50 <- as_draws(old_aligned)
saveRDS(list(m10=final10,m50=final50),file.path(tmp,"aligned_draws.rds"))
saveRDS(list(imp_input=imp_input,imp_method=imp_method,imp_pred=imp_pred,forms=forms,reference=list(m10=final10,m50=final50)),
 file.path(tmp,"bootstrap_input.rds"))
events <- function(obj,label) {
 x <- if(NROW(obj$loggedEvents)) as.data.table(obj$loggedEvents) else data.table(status="No recorded events")
 cbind(mi=label,x)
}
write_tab(rbindlist(list(events(new_mi,"m10"),events(old_aligned,"m50")),fill=TRUE),"imputation_events")
trace <- function(obj,label) {
 dims <- dimnames(obj$chainMean)
 tab <- data.table(expand.grid(variable=dims[[1]],iteration=seq_len(obj$iteration),chain=seq_len(obj$m)))
 tab[,":="(mi=label,Mean=as.vector(obj$chainMean),Var=as.vector(obj$chainVar))]
 tab[variable%in%missing_here]
}
tr <- rbind(trace(new_mi,"m10"),trace(old_aligned,"m50"))
flags <- tr[iteration>=6,.(W=mean(tapply(Mean,chain,var)),B=5*var(tapply(Mean,chain,mean)),
 constant_chains=sum(tapply(Mean,chain,var)==0),mean_drift=mean(Mean[iteration==10])-mean(Mean[iteration==6]),
 chain_means_min=min(tapply(Mean,chain,mean)),chain_means_max=max(tapply(Mean,chain,mean))),by=.(mi,variable)]
flags[,rhat_last5:=ifelse(W>0,sqrt(((5-1)*W+B)/(5*W)),NA_real_)]
flags[,note:="Last-five mean-trace diagnostic on coded categories; rare and short traces can give undefined or elevated values."]
write_tab(tr,"imputation_traces");write_tab(flags,"imputation_convergence")
