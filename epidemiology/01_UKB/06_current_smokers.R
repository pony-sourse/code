# UKB current-smoker regressions and Supplementary Tables 2–4 audit.
suppressPackageStartupMessages({library(data.table); library(survival); library(mice)})
script <- Sys.getenv("TWFC_MODULE_SCRIPT")
module <- dirname(normalizePath(script,winslash="/",mustWork=TRUE))
source(file.path(dirname(module),"Functions/regression_functions.R"),encoding="UTF-8")
setDTthreads(1)
out <- Sys.getenv("NHB_UKB_OUTPUT",file.path(getwd(),"UKB_outputs"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bundle <- readRDS(Sys.getenv("UKB_NHB_MIDS"))
models <- list(ukb_model3_covariates[1:2],head(ukb_model3_covariates,-1),ukb_model3_covariates)

summarize_fit <- function(fit,term,n,k) {
  b <- coef(fit)[term]; v <- vcov(fit)[term,term]
  crit <- qnorm(.975)*sqrt(v)
  data.table(Beta=unname(b),Var=v,N=n,Events=k,Estimate=unname(exp(b)),
    L=unname(exp(b-crit)),U=unname(exp(b+crit)),P=unname(2*pnorm(-abs(b/sqrt(v)))))
}

fit_one <- function(d,vars,prospective,term,check_ph=FALSE) {
  f <- reformulate(c(term,vars),if(prospective)"Surv(years,y)" else "y")
  if(prospective) {
    fit <- coxph(f,d,ties="efron",na.action=na.fail,x=check_ph)
  } else {
    mx <- model.matrix(f,d)
    fit <- glm.fit(mx,d$y,family=binomial())
    class(fit) <- c("glm","lm")
    stopifnot(fit$converged,fit$rank==ncol(mx))
  }
  stopifnot(all(is.finite(coef(fit))))
  fit
}

# Counts are evaluated before fitting and follow-up status stays fixed across imputations.
sets <- list(`Cross-sectional`=bundle$Sheet2,Prospective=bundle$Sheet1)
cc <- list(); model_rows <- list(); ph <- list(); sizes <- list(); counts <- list(); mi <- list()
for(outcome in names(sets)) {
  object <- sets[[outcome]]
  stopifnot(object$m==10L)
  is_cox <- outcome=="Prospective"
  observed <- as.data.frame(lapply(object$data[,c("MASLD","TWFC",ukb_model3_covariates,if(is_cox)"MASLD.T")],as_numeric_safe))
  observed$pack.year[observed$TWFC==0L] <- 0
  ordinary <- complete.cases(observed)
  strict <- ordinary & observed$IPAQ.activity.group %in% 1:3 & observed$Sleep.duration>0
  early <- if(is_cox) observed$MASLD==1L & observed$MASLD.T<=1 else rep(FALSE,nrow(observed))
  missing <- vapply(observed,function(x)sum(is.na(x)),0L)
  missing["IPAQ.activity.group"] <- sum(!observed$IPAQ.activity.group%in%1:3)
  missing["Sleep.duration"] <- sum(is.na(observed$Sleep.duration)|observed$Sleep.duration<=0)
  mi[[outcome]] <- data.table(Outcome=outcome,N=nrow(observed),M=object$m,Iterations=object$iteration,
    Variable=names(missing),Missing=as.integer(missing),Method=unname(object$method[names(missing)]))
  sizes[[outcome]] <- data.table(Outcome=outcome,N=nrow(observed),Events=sum(observed$MASLD),
    Registered_complete=sum(ordinary),Strict_complete=sum(strict),Strict_excluding_early=sum(strict & !early),
    Entire_sample_excluding_early=sum(!early),Mean.time=if(is_cox)mean(observed$MASLD.T) else NA_real_,
    Median.time=if(is_cox)median(observed$MASLD.T) else NA_real_)
  counts[[outcome]] <- as.data.table(observed)[,.(N=.N,Events=sum(MASLD)),by=TWFC][,Outcome:=outcome]
  for(rule in c("Archive complete covariates","Strict complete covariates",
                if(is_cox)"Strict complete excluding early events")) {
    keep <- switch(rule,`Archive complete covariates`=ordinary,`Strict complete covariates`=strict,strict & !early)
    d <- droplevels(prepare_ukb_model_data(observed[keep,],outcome,FALSE))
    fit <- fit_one(d,ukb_model3_covariates,is_cox,"TWFC")
    tab <- rbindlist(lapply(grep("^TWFC",names(coef(fit)),value=TRUE),function(term)
      summarize_fit(fit,term,nrow(d),sum(d$y))[,TWFC:=sub("^TWFC","",term)]))
    cc[[length(cc)+1L]] <- tab[,`:=`(Outcome=outcome,Rule=rule)]
  }
  for(i in seq_len(object$m)) {
    completed <- mice::complete(object,i)
    d <- prepare_ukb_model_data(completed,outcome,TRUE)
    for(contrast in c("Shortest v all remaining","Two shorter v longest")) {
      as_short <- if(contrast=="Shortest v all remaining") d$TWFC=="<5 min" else d$TWFC%in%c("5–15 min","<5 min")
      d$Short <- as.integer(as_short)
      for(m in seq_along(models)) {
        fit <- fit_one(d,models[[m]],is_cox,"Short",check_ph=is_cox)
        s <- summarize_fit(fit,"Short",nrow(d),sum(d$y))
        model_rows[[length(model_rows)+1L]] <- s[,`:=`(Outcome=outcome,Comparison=contrast,Model=m,Imputation=i)]
        if(is_cox) {
          z <- as.data.table(cox.zph(fit)$table,keep.rownames="Term")
          ph[[length(ph)+1L]] <- z[,`:=`(Comparison=contrast,Model=m,Imputation=i)]
        }
      }
    }
    cat(outcome,"current smokers, draw",i,"\n"); flush.console()
  }
}
pooled <- rbindlist(model_rows)[,{
  q <- pool.scalar(Beta,Var,n=N[1L],k=1L)
  se <- sqrt(q$t); h <- qt(.975,q$df)*se
  .(N=N[1L],Events=Events[1L],Beta=q$qbar,SE=se,Estimate=exp(q$qbar),L=exp(q$qbar-h),U=exp(q$qbar+h),
    P=2*pt(-abs(q$qbar/se),q$df),M=q$m)
},by=.(Outcome,Comparison,Model)]
for(name in c("cc","sizes","counts","mi","ph")) fwrite(rbindlist(get(name)),file.path(out,paste0("UKB_",name,".csv")))
fwrite(pooled,file.path(out,"UKB_current_models.csv"))
print(rbindlist(sizes)); print(pooled); print(sessionInfo())

