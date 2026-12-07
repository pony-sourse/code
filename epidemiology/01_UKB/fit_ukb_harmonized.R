# Shortest category (<5 min) and the other current smokers in the UKB freeze.
fit_ukb_harmonized <- function(mids_path, output) {
  object <- readRDS(mids_path)$Sheet2
  stopifnot(inherits(object,"mids"),object$m==10L)
  covariates <- list(ukb_model3_covariates[1:2], head(ukb_model3_covariates, -1L), ukb_model3_covariates)
  exposure_counts <- list()
  results <- lapply(seq_len(object$m),function(i) {
    d <- prepare_ukb_model_data(mice::complete(object,i),"Cross-sectional",FALSE)
    d$Exposure <- factor(ifelse(d$TWFC=="Never","Reference",ifelse(d$TWFC=="<5 min","Short","Long")),
                         levels=c("Reference","Long","Short"))
    n <- with(d,table(Exposure))
    cases <- with(d,tapply(y,Exposure,sum))
    stopifnot(all(n > 0L), all(cases > 0L & cases < n))
    exposure_counts[[i]] <<- list(N=n, Cases=cases)
    current <- droplevels(d[d$Exposure!="Reference",])
    ans <- rbindlist(lapply(1:3,function(m) {
      rbindlist(lapply(c(FALSE,TRUE),function(within) {
        x <- if(within)current else d
        formula <- reformulate(c("Exposure",covariates[[m]]),"y")
        design <- model.matrix(formula,x)
        fit <- glm.fit(design,x$y,family=binomial())
        class(fit) <- c("glm","lm")
        stopifnot(fit$converged,fit$rank==ncol(design),nrow(design)==nrow(x))
        terms <- paste0("Exposure",levels(x$Exposure)[-1])
        b <- coef(fit)[terms]; v <- diag(vcov(fit))[terms]
        stopifnot(all(is.finite(b)),all(is.finite(v)&v>0))
        data.table(Imputation=i,Cohort="UKB",Model=m,Reference=levels(x$Exposure)[1],
          Contrast=sub("^Exposure","",terms),Beta=unname(b),Var=unname(v),N=nrow(x),Cases=sum(x$y),
          Formula=sub("^y", "MASLD",deparse1(formula)))
      }))
    }))
    cat("UKB harmonized categories, imputation",i,"complete\n");flush.console()
    ans
  })
  counts <- exposure_counts[[1L]]
  stopifnot(all(vapply(exposure_counts, identical, logical(1), counts)))
  draws <- rbindlist(results)
  pooled <- draws[,{
    stopifnot(.N==10L,uniqueN(N)==1L,uniqueN(Cases)==1L)
    # Preserve the archived main-model and within-smoker complete-data DF conventions.
    r <- mice::pool.scalar(Beta,Var,n=if(Reference[1]=="Long")N[1] else Inf,k=1)
    se <- sqrt(r$t); h <- qt(.975,r$df)*se
    .(Beta=r$qbar,SE=se,DF=r$df,OR=exp(r$qbar),L=exp(r$qbar-h),U=exp(r$qbar+h),
      P=2*pt(-abs(r$qbar/se),r$df),Imputations=r$m,N=N[1],Cases=Cases[1],
      Within=r$ubar,Between=r$b,Total=r$t,Formula=Formula[1])
  },by=.(Cohort,Model,Contrast,Reference)]
  pooled[, `:=`(N.exp=as.integer(counts$N[Contrast]),Cases.exp=as.integer(counts$Cases[Contrast]),
    N.ref=as.integer(counts$N[Reference]),Cases.ref=as.integer(counts$Cases[Reference]),
    Weight="Unweighted logistic",Input="UKB_main_mids.rds (Sheet2)")]
  dir.create(output,showWarnings=FALSE,recursive=TRUE)
  fwrite(pooled,file.path(output,"UKB_models.csv"))
  fwrite(draws,file.path(output,"UKB_model_draws.csv"))
  invisible(pooled)
}

fit_ukb_harmonized(input_files[["ukb_mids"]], external_out)
