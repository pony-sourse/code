# Diagnostic and fixed-window sensitivity, with the original Cox main model retained.
suppressPackageStartupMessages({library(data.table);library(survival);library(mice)})
script <- Sys.getenv("TWFC_MODULE_SCRIPT")
module <- dirname(normalizePath(script,winslash='/',mustWork=TRUE))
source(file.path(dirname(module),"Functions/regression_functions.R"),encoding='UTF-8')
setDTthreads(1L)
out <- file.path(Sys.getenv('NHB_UKB_OUTPUT'),'PH')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
mids_file <- Sys.getenv('UKB_NHB_MIDS')
draws <- readRDS(mids_file)$Sheet1
stopifnot(draws$m==10L)
# One fixed cut at five years separates earlier from later follow-up. Chosen before reviewing these diagnostics.
cut <- 5

fit_draw <- function(i,plot_dir=NULL) {
  x <- complete(draws,i)
  formula <- reformulate(c('TWFC',ukb_model3_covariates),'Surv(years,y)')
  tables <- list(); windows <- list()
  for(current in c(FALSE,TRUE)) {
    d <- prepare_ukb_model_data(x,'Prospective',current)
    label <- if(current)'Current smokers' else 'Full cohort'
    f <- coxph(formula,d,ties='efron',x=TRUE)
    z <- cox.zph(f,transform='km',terms=TRUE,global=TRUE)
    tt <- as.data.table(z$table,keep.rownames='Term')
    tables[[label]] <- tt[,`:=`(Population=label,Imputation=i,N=f$n,Events=f$nevent)]
    if(!is.null(plot_dir)) {
      grDevices::pdf(file.path(plot_dir,paste0('Schoenfeld_',gsub(' ','_',label),'.pdf')),width=9,height=7,onefile=TRUE)
      par(mfrow=c(2,2),mar=c(4,4,3,1))
      for(term in colnames(z$y)) {
        plot(z,var=term,main=paste(label,term),xlab='Follow-up years (KM transform)',ylab='Time-varying coefficient')
      }
      grDevices::dev.off()
    }
    early <- d; early$y <- as.integer(d$y==1L & d$years<=cut); early$years <- pmin(d$years,cut)
    late <- d[d$years>cut,]; late$years <- late$years-cut
    windows[[label]] <- rbindlist(lapply(list(`0–5 years`=early,`>5 years`=late),function(y){
      a <- coxph(formula,y,ties='efron')
      b <- coef(a); k <- grep('^TWFC',names(b)); v <- diag(vcov(a))
      data.table(Term=names(b)[k],Beta=unname(b[k]),Var=unname(v[k]),N=a$n,Events=a$nevent)
    }),idcol='Window')[,`:=`(Population=label,Imputation=i)]
  }
  cat('PH and fixed windows, imputation',i,'complete\n');flush.console()
  list(ph=rbindlist(tables),windows=rbindlist(windows))
}

first <- fit_draw(1L,out)
workers <- as.integer(Sys.getenv('NHB_PH_WORKERS','4'))
if(workers<=1L){
  rest <- lapply(2:10,fit_draw)
} else {
  cl <- parallel::makePSOCKcluster(workers,outfile=file.path(out,'worker.log'))
  rest <- tryCatch({
    parallel::clusterExport(cl,c('module','mids_file','cut','fit_draw'),envir=environment())
    parallel::clusterEvalQ(cl,{
      suppressPackageStartupMessages({library(data.table);library(survival);library(mice)})
      source(file.path(dirname(module),"Functions/regression_functions.R"),encoding='UTF-8')
      setDTthreads(1L);draws <- readRDS(mids_file)$Sheet1;NULL
    })
    parallel::parLapplyLB(cl,2:10,fit_draw,chunk.size=1L)
  },finally=parallel::stopCluster(cl))
}
all <- c(list(first),rest)
ph <- rbindlist(lapply(all,`[[`,'ph')); window <- rbindlist(lapply(all,`[[`,'windows'))
summary <- ph[,.(Draws=.N,Below05=sum(p<.05),Min.P=min(p),Median.P=median(p),Max.P=max(p)),by=.(Population,Term)]
sensitivity <- window[,{
  stopifnot(.N==10L,uniqueN(N)==1L,uniqueN(Events)==1L)
  m <- pool.scalar(Beta,Var,n=N[1L],k=1L)
  se <- sqrt(m$t); h <- qt(.975,m$df)*se
  .(N=N[1L],Events=Events[1L],Beta=m$qbar,SE=se,HR=exp(m$qbar),L=exp(m$qbar-h),U=exp(m$qbar+h),
    P=2*pt(-abs(m$qbar/se),m$df))
},by=.(Population,Window,Term)]
fwrite(ph,file.path(out,'Model3_time_by_covariate.csv'))
fwrite(summary,file.path(out,'Model3_PH_summary.csv'))
fwrite(window,file.path(out,'Fixed_window_draws.csv'))
fwrite(sensitivity,file.path(out,'Fixed_window_HR.csv'))
print(summary);print(sensitivity);print(sessionInfo())
