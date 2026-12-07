# Refit the eight Supplementary Figure 1 strata with the available 10-draw freeze.
# See the audit workbook for the older source freeze and alternative stratification definitions.
suppressPackageStartupMessages({library(data.table);library(mice);library(survival)})
script <- Sys.getenv("TWFC_MODULE_SCRIPT")
module <- dirname(normalizePath(script,winslash="/",mustWork=TRUE))
source(file.path(dirname(module),"Functions/regression_functions.R"),encoding="UTF-8")
setDTthreads(1L)
out <- Sys.getenv("NHB_UKB_OUTPUT",file.path(getwd(),"UKB_outputs"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
path <- Sys.getenv("UKB_NHB_MIDS")
cutpoint <- median(as_numeric_safe(readxl::read_excel(Sys.getenv("UKB_PIF_WORKBOOK"),sheet=ukb_worksheet[["cross_sectional"]],
  col_types=ifelse(names(readxl::read_excel(Sys.getenv("UKB_PIF_WORKBOOK"),sheet=ukb_worksheet[["cross_sectional"]],n_max=0))==
    "Townsend.deprivation.index","text","skip"))[[1L]]),na.rm=TRUE)
bundle <- readRDS(path)

scan_one <- function(raw,draw,outcome,cutpoint) {
  d <- prepare_ukb_model_data(raw,outcome,FALSE)
  follow <- outcome=="Prospective"
  if(follow) d <- d[order(d$years,d$y),]
  defs <- list(
    list("Age,y","Age.at.recruitment",ifelse(d$Age.at.recruitment<60,"<60","≥60")),
    list("Sex","Sex",c("Male","Female")[as.integer(d$Sex)]),
    list("BMI,kg/m²","BMI",ifelse(d$BMI<25,"BMI <25","BMI ≥25")),
    list("Education level","Education",c("College or above","Below College")[as.integer(d$Education)]),
    list("Healthy Diet Score","Healthy.Diet.Score",ifelse(d$Healthy.Diet.Score<3,"<3","≥3")),
    list("Sleep Duration","Sleep.duration",ifelse(d$Sleep.duration<7,"< 7","≥7")),
    list("Townsend Deprivation","Townsend.deprivation.index",ifelse(d$Townsend.deprivation.index<cutpoint,"< median","≥ median")),
    list("Physical activity","IPAQ.activity.group",c("Low","Moderate","High","Not reported")[as.integer(d$IPAQ.activity.group)]))
  rows <- list(); interactions <- list()
  perform_fit <- function(x,which) {
    if(follow) {
      x <- x[,-1L,drop=FALSE]
      f <- survival::coxph.fit(x,Surv(d$years[which],d$y[which]),strata=NULL,offset=NULL,init=NULL,
        control=coxph.control(),weights=NULL,method="efron",rownames=as.character(seq_along(which)),resid=FALSE)
      list(f=f,loglik=f$loglik[2L],rank=sum(!is.na(f$coefficients)))
    } else {
      f <- glm.fit(x,d$y[which],family=binomial())
      stopifnot(f$converged)
      list(f=f,loglik=-f$deviance/2,rank=f$rank)
    }
  }
  for(spec in defs) {
    d$Group <- factor(spec[[3L]])
    covars <- setdiff(ukb_model3_covariates,spec[[2L]])
    shared <- model.matrix(reformulate(c("TWFC","Group",covars)),d)
    interaction <- model.matrix(reformulate(c("TWFC*Group",covars)),d)
    rows_all <- seq_len(nrow(d))
    null <- perform_fit(shared,rows_all)
    full <- perform_fit(interaction,rows_all)
    interactions[[spec[[1L]]]] <- data.table(Outcome=outcome,Imputation=draw,Stratum=spec[[1L]],
      Chi=max(0,2*(full$loglik-null$loglik)),Df=full$rank-null$rank,Adjustment=paste(covars,collapse=" + "))
    rows[[spec[[1L]]]] <- rbindlist(lapply(levels(d$Group),function(level) {
      ix <- which(d$Group==level)
      ds <- droplevels(d[ix,])
      x <- model.matrix(reformulate(c("TWFC",covars)),ds)
      fit <- perform_fit(x,ix)$f
      term <- grep("^TWFC",names(fit$coefficients),value=TRUE)
      variance <- if(follow) setNames(diag(fit$var),names(fit$coefficients)) else {
        v <- chol2inv(qr.R(fit$qr)[seq_len(fit$rank),seq_len(fit$rank),drop=FALSE]);
        setNames(diag(v),names(fit$coefficients)[fit$qr$pivot[seq_len(fit$rank)]])
      }
      stopifnot(length(term)==3L,all(is.finite(fit$coefficients[term])),all(is.finite(variance[term])))
      data.table(Outcome=outcome,Imputation=draw,Stratum=spec[[1L]],Label=level,Exposure=sub("^TWFC","",term),
                 Beta=unname(fit$coefficients[term]),Var=unname(variance[term]),N=length(ix),Events=sum(ds$y))
    }))
  }
  cat(outcome,"draw",draw,"complete\n"); flush.console()
  list(effects=rbindlist(rows),interactions=rbindlist(interactions))
}

workers <- as.integer(Sys.getenv("NHB_STRATA_WORKERS","4"))
cl <- parallel::makePSOCKcluster(workers,outfile=file.path(out,"UKB_strata_workers.log"))
ans <- tryCatch({
  parallel::clusterExport(cl,c("scan_one","path","module","cutpoint"),envir=environment())
  parallel::clusterEvalQ(cl,{
    suppressPackageStartupMessages({library(data.table);library(mice);library(survival)})
    source(file.path(dirname(module),"Functions/regression_functions.R"),encoding="UTF-8")
    setDTthreads(1L)
    cached <- readRDS(path); NULL
  })
  parallel::parLapplyLB(cl,1:20,function(i) {
    o <- if(i<=10L)"Cross-sectional" else "Prospective"
    j <- ((i-1L)%%10L)+1L
    m <- if(i<=10L)cached$Sheet2 else cached$Sheet1
    scan_one(complete(m,j),j,o,cutpoint)
  },chunk.size=1L)
},finally=parallel::stopCluster(cl))
effects <- rbindlist(lapply(ans,`[[`,"effects"))
interactions <- rbindlist(lapply(ans,`[[`,"interactions"))
eff <- effects[,{
  stopifnot(.N==10L)
  q <- pool.scalar(Beta,Var,n=min(N),k=1)
  se <- sqrt(q$t); h <- qt(.975,q$df)*se
  .(N.min=min(N),N.max=max(N),Events.min=min(Events),Events.max=max(Events),
    Effect=exp(q$qbar),Lower_95CI=exp(q$qbar-h),Upper_95CI=exp(q$qbar+h),P_value=2*pt(-abs(q$qbar/se),q$df))
},by=.(Outcome,Stratum,Label,Exposure)]
test <- interactions[,{
  stopifnot(.N==10L,uniqueN(Df)==1L)
  z <- miceadds::micombine.chisquare(Chi,df=Df[1L],display=FALSE,version=1)
  .(D2=unname(z[1L]),P_interaction=unname(z[2L]),Df=unique(Df),Cutpoint.Townsend=cutpoint,
    Adjustment=unique(Adjustment))
},by=.(Outcome,Stratum)]
fwrite(eff,file.path(out,"UKB_strata_effects.csv"))
fwrite(test,file.path(out,"UKB_strata_interaction.csv"))
fwrite(interactions,file.path(out,"UKB_strata_LRT_draws.csv"))
print(test); print(sessionInfo())
