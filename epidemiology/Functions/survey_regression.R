# Survey-weighted logistic fits within imputation.
fit_external <- function(cohort, prepared, out) {
  draws <- prepared$draws; terms <- prepared$terms; designs <- prepared$designs
  weight <- prepared$weight; input <- basename(prepared$input)
  g <- as.integer(as.character(draws[[1L]]$TWFC))
  y <- as.integer(draws[[1L]]$MASLD)
  stopifnot(all(g %in% 0:4),all(y %in% 0:1))
  groups <- data.table(TWFC=c("Survey reference",">60 min","31–60 min","6–30 min","≤5 min")[g+1L],Y=y)
  sizes <- groups[,.(N=.N,Cases=sum(Y)),by=TWFC]

  fit_domain <- function(model,current) {
    keep <- !current | g>0L
    exp <- ifelse(g==0L,"Reference",ifelse(g==4L,"Short","Long"))
    level <- if(current)c("Long","Short") else c("Reference","Long","Short")
    form <- reformulate(c("Exposure",terms[[model]]),"MASLD")
    fits <- rbindlist(lapply(seq_along(draws),function(i) {
      d <- designs[[i]]
      d$variables$in_domain <- keep
      d <- subset(d,in_domain)
      x <- as.data.frame(draws[[i]])
      stopifnot(identical(as.integer(as.character(x$TWFC)),g),identical(as.integer(x$MASLD),y))
      x <- x[keep,c("MASLD",terms[[model]]),drop=FALSE]
      x$Exposure <- factor(exp[keep],levels=level)
      d$variables <- as.data.frame(x)
      fit <- svyglm(form,d,family=quasibinomial(),na.action=na.fail)
      stopifnot(fit$converged,nobs(fit)==sum(keep),fit$df.residual>0)
      coeff <- paste0("Exposure",level[-1L])
      data.table(Imputation=i,Contrast=level[-1L],Beta=unname(coef(fit)[coeff]),
                 Var=unname(diag(vcov(fit))[coeff]),DF=fit$df.residual)
    }))
    ans <- fits[, pool_survey_log_or(Beta, Var, DF), by=Contrast]
    ans[, `:=`(Cohort=cohort,Model=model,N=sum(keep),Cases=sum(y[keep]),
               N.exp=vapply(Contrast,function(s)sum(exp[keep]==s),0L),
               Cases.exp=vapply(Contrast,function(s)sum(y[keep & exp==s]),0L),
               N.ref=sum(exp[keep]==level[1L]),Cases.ref=sum(y[keep & exp==level[1L]]),
               Reference=level[1L],Formula=deparse1(form),Weight=weight,Input=input)]
    cat(cohort,"Model",model,if(current)"current" else "full",sum(keep),sum(y[keep]),"\n")
    flush.console()
    ans
  }
  rows <- rbindlist(lapply(1:3,function(m)rbindlist(lapply(c(FALSE,TRUE),function(i)fit_domain(m,i)))))
  stopifnot(nrow(rows)==9L)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  fwrite(rows,file.path(out,paste0(cohort,"_models.csv")))
  fwrite(sizes,file.path(out,paste0(cohort,"_counts.csv")))
  print(rows[,.(Cohort,Model,Contrast,Reference,N,Cases,OR,L,U,P)])
  print(sessionInfo())
  invisible(rows)
}
