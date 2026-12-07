# Frozen-workbook standardization and the historical participant-bootstrap algorithm.
suppressPackageStartupMessages({library(data.table);library(survival)})
build_design <- function(d, outcome, current) {
  d <- prepare_ukb_model_data(d,outcome,current)
  sample_map <- NULL
  if(outcome=="Prospective") {
    original_order <- order(d$years,d$y)
    d <- d[original_order,]
    sample_map <- order(original_order)
  }
  f <- reformulate(c("TWFC",ukb_model3_covariates))
  x <- model.matrix(f,d)
  if(outcome=="Prospective") x <- x[,-1L,drop=FALSE]
  cols <- grep("^TWFC",colnames(x))
  lv <- levels(d$TWFC)
  # With treatment contrasts, the reference contribution is zero.
  stopifnot(identical(colnames(x)[cols],paste0("TWFC",lv[-1L])))
  groups <- match(as.character(d$TWFC),c("Never",">15 min","5–15 min","<5 min"))-1L
  shifts <- list(S1=c(0L,1L,2L,2L),S2=c(0L,1L,1L,3L),S3=c(0L,1L,1L,1L))
  stopifnot(all(vapply(shifts,function(s)s[1L]==0L,logical(1))))
  list(x=x,y=d$y,years=d$years,cols=cols,groups=groups,shifts=shifts,
       coefficients.group=match(lv[-1L],c("Never",">15 min","5–15 min","<5 min")),
       outcome=outcome,population=if(current)"Current smokers" else "Full cohort",
       reference=lv[1L],n=nrow(d),event=sum(d$y),sample_map=sample_map)
}

hazard_efron <- function(years,event,lp,horizon) {
  # years is sorted and duplicated participant rows are retained for Efron ties.
  i <- which(event==1 & years<=horizon)
  if(!length(i)) stop("No events by the fixed horizon.")
  sets <- rle(years[i])
  ends <- cumsum(sets$lengths)
  starts <- ends-sets$lengths+1L
  risk <- exp(lp)
  suffix <- rev(cumsum(rev(risk)))
  riskset <- suffix[match(sets$values,years)]
  died <- cumsum(c(0,risk[i]))
  died <- died[ends+1L]-died[starts]
  tie <- sequence(sets$lengths)-1L
  sum(1/(rep(riskset,sets$lengths)-tie*rep(died/sets$lengths,sets$lengths)))
}

estimate_pif <- function(design, horizon, ix=NULL, check=FALSE) {
  n <- design$n
  if(is.null(ix)) ix <- seq_len(n)
  stopifnot(length(ix)==n,all(ix>=1L & ix<=n))
  if(design$outcome=="Cross-sectional") {
    w <- tabulate(ix,nbins=n)
    fit <- glm.fit(design$x,design$y,weights=w,start=design$start,
      family=binomial(),control=glm.control(epsilon=1e-10))
    if(!fit$converged || fit$rank!=ncol(design$x)) stop("Logistic fit failed or was rank-deficient.")
    beta <- fit$coefficients
    eta <- drop(design$x %*% beta)
    horizon_hazard <- NA_real_
    risk <- plogis
    grp <- design$groups
  } else {
    ix <- sort.int(ix,method="radix")
    x <- design$x[ix,,drop=FALSE]
    y <- design$y[ix]
    years <- design$years[ix]
    surv <- Surv(years,y)
    fit <- survival::coxph.fit(x,surv,strata=NULL,offset=NULL,init=design$start,
      control=coxph.control(eps=1e-9),weights=NULL,method="efron",
      rownames=as.character(seq_len(n)),resid=FALSE)
    beta <- fit$coefficients
    if(any(!is.finite(beta))) stop("Cox fit failed or was rank-deficient.")
    eta <- drop(x %*% beta)
    horizon_hazard <- hazard_efron(years,y,eta,horizon)
    risk <- function(lp) -expm1(-horizon_hazard*exp(lp))
    if(check) {
      dx <- as.data.frame(x)
      names(dx) <- make.names(names(dx),unique=TRUE)
      ref <- coxph(surv~.,data=dx,ties="efron",model=TRUE)
      bh <- basehaz(ref,centered=FALSE)
      h <- bh$hazard[findInterval(horizon,bh$time)]
      stopifnot(isTRUE(all.equal(as.numeric(coef(ref)),as.numeric(beta),tolerance=1e-7)),
                isTRUE(all.equal(h,horizon_hazard,tolerance=1e-7)))
      patient <- unique(c(which.min(eta),which.max(eta),which(design$groups[ix]==3L)[1L]))
      ref_surv <- summary(survfit(ref,newdata=dx[patient,,drop=FALSE]),times=horizon)$surv
      stopifnot(max(abs(1-as.numeric(ref_surv)-risk(eta[patient])))<1e-7)
    }
    grp <- design$groups[ix]
    w <- rep.int(1,n)
  }
  if(any(!is.finite(beta))) stop("Non-finite model coefficient.")
  observed <- sum(w*risk(eta))
  if(!is.finite(observed)||observed<=0) stop("Undefined observed predicted-case denominator.")
  effect <- numeric(4)
  effect[design$coefficients.group] <- beta[design$cols]
  rows <- lapply(names(design$shifts),function(scenario) {
    target <- design$shifts[[scenario]][grp+1L]
    changed <- target!=grp
    stopifnot(!any(changed & grp==0L))
    diff <- sum(w[changed]*(risk(eta[changed])-risk(eta[changed]+effect[target[changed]+1L]-effect[grp[changed]+1L])))
    data.table(Scenario=scenario,N=n,Resampled.events=sum(design$y[ix]),
      Reassigned=sum(w[changed]),Observed.predicted=observed,Counterfactual.predicted=observed-diff,
      Cases.prevented=diff,PIF.percent=100*diff/observed,H0.10=horizon_hazard,
      TWFC.2.vs.1=effect[3]-effect[2],TWFC.3.vs.2=effect[4]-effect[3])
  })
  ans <- rbindlist(rows)
  if(check) attr(ans,"coefficients") <- beta
  ans
}

run_point_pif <- function(opt,input) {
  point <- lapply(input$designs,function(d)estimate_pif(d,opt$horizon,check=TRUE)[,
    `:=`(Population=d$population,Outcome=d$outcome,Reference=d$reference,
       Input=opt$input,Imputation.draw=if(opt$input=="mids") opt$draw else NA_integer_)])
  out <- rbindlist(point)
  attr(out,"start") <- lapply(point,attr,"coefficients")
  out
}
bootstrap_pif <- function(design,opt,participants,state=NULL) {
  seed <- if(is.null(state)) opt$seed+participants*10000L else opt$seed
  if(is.null(state)) set.seed(seed) else assign(".Random.seed",state,envir=.GlobalEnv)
  warnings <- character()
  estimate <- tryCatch(withCallingHandlers({
    sample <- sample.int(design$n,design$n,replace=TRUE)
    if(!is.null(state) && !is.null(design$sample_map)) sample <- design$sample_map[sample]
    z <- estimate_pif(design,opt$horizon,sample)
    status <- if(length(warnings))"Success with warning" else "Success"
    z[, `:=`(Status=status,Detail=paste(unique(warnings),collapse=" | "))]
  },warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w))
    invokeRestart("muffleWarning")
  }),error=function(e) data.table(Scenario=names(design$shifts),N=design$n,Status="Failed",
      Detail=paste(c(conditionMessage(e),unique(warnings)),collapse=" | ")))
  estimate[, `:=`(Population=design$population,Outcome=design$outcome,Replicate=participants%%10000L,
    Seed=seed)]
  if(participants%%25L==0L) cat(design$outcome,design$population,"completed replicate",participants%%10000L,"\n")
  estimate
}

run_bootstrap_pif <- function(opt,input) {
  stopifnot(opt$replicates==200L)
  dir.create(opt$out,recursive=TRUE,showWarnings=FALSE)
  # Original code uses one serial RNG stream: cross full, cross current, Cox full, Cox current.
  order <- if(opt$schedule=="historical") c(1L,3L,2L,4L) else seq_along(input$designs)
  jobs <- unlist(lapply(order,function(i)i*10000L+seq_len(opt$replicates)))
  states <- vector("list",length(jobs))
  if(opt$schedule=="historical") {
    set.seed(opt$seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
    for(i in seq_along(jobs)) {
      states[[i]] <- .Random.seed
      n <- input$designs[[jobs[i]%/%10000L]]$n
      invisible(sample.int(n,n,replace=TRUE))
    }
  }
  draws <- lapply(seq_along(jobs),function(i) {
    j <- jobs[i]
    bootstrap_pif(input$designs[[j%/%10000L]],opt,j,states[[i]])
  })
  z <- rbindlist(draws,fill=TRUE)
  stopifnot(nrow(z)==2400L,!anyDuplicated(z[,.(Population,Outcome,Scenario,Replicate)]),
    all(z[,uniqueN(Replicate),by=.(Population,Outcome)]$V1==200L))
  if(opt$schedule=="historical") attr(z,"random_states") <- setNames(states,as.character(jobs))
  z
}

summarize_bootstrap <- function(point, draws) {
  q <- function(x,p) if(length(x)>1L) unname(quantile(x,p,type=7)) else NA_real_
  ci <- draws[,{
    v <- .SD[Status!="Failed"]
    .(Bootstrap.attempted=.N,Bootstrap.success=nrow(v),Bootstrap.failed=.N-nrow(v),
      Bootstrap.warned=sum(v$Status=="Success with warning"),
      PIF.lower=q(v$PIF.percent,.025),PIF.upper=q(v$PIF.percent,.975),
      Cases.lower=q(v$Cases.prevented,.025),Cases.upper=q(v$Cases.prevented,.975))
  },by=.(Population,Outcome,Scenario)]
  merge(point,ci,by=c("Population","Outcome","Scenario"),sort=FALSE)
}

# Only the full historical schedule is exposed through the public driver.
run_historical_pif <- function() {
  opt <- list(input="workbook",seed=pif_seed,horizon=10,replicates=pif_reps,
              schedule="historical",out=pif_out)
  cross <- readxl::read_excel(input_files[["pif_workbook"]],sheet=ukb_worksheet[["cross_sectional"]],col_types="text")
  follow <- readxl::read_excel(input_files[["pif_workbook"]],sheet=ukb_worksheet[["prospective"]],col_types="text")
  match_base <- match(follow$eid,cross$eid)
  stopifnot(!anyNA(match_base),!anyNA(cross$eid),!anyNA(follow$eid),!anyDuplicated(cross$eid),!anyDuplicated(follow$eid),
            all(cross$MASLD[match_base]=="0"),all(cross$TWFC[match_base]==follow$TWFC))
  designs <- list(build_design(cross,"Cross-sectional",FALSE),build_design(follow,"Prospective",FALSE),
                  build_design(cross,"Cross-sectional",TRUE),build_design(follow,"Prospective",TRUE))
  stopifnot(all(vapply(designs,function(d)d$n,1L) > 0L))
  input <- list(designs=designs)
  point <- run_point_pif(opt,input)
  for(i in seq_along(input$designs)) input$designs[[i]]$start <- attr(point,"start")[[i]]
  attr(point,"start") <- NULL
  boot <- run_bootstrap_pif(opt,input)
  summary <- summarize_bootstrap(point,boot)
  stopifnot(all(summary$Bootstrap.success==200L))
  fwrite(summary,file.path(pif_out,"PIF_scenarios.csv"))
  fwrite(boot,file.path(pif_out,"PIF_bootstrap.csv"))
}
