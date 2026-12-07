# UKB Table 1 from the archived completed workbook, with observed cohort counts.
suppressPackageStartupMessages({library(data.table);library(readxl)})
setDTthreads(1L)
out <- Sys.getenv("NHB_UKB_OUTPUT",file.path(getwd(),"UKB_outputs"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input <- Sys.getenv("UKB_PIF_WORKBOOK")
variables <- c(Age="Age.at.recruitment",Sex="Sex",Ethnicity="Ethnic.background",Education="Education",
  Townsend="Townsend.deprivation.index",BMI="BMI",IPAQ="IPAQ.activity.group",Sleep="Sleep.duration",
  Alcohol="Alcohol.drinker.status",Diet="Healthy.Diet.Score",Pack="pack.year",TWFC="TWFC")
categories <- list(Sex=c("Male","Female"),Ethnicity=c("White","Non-white"),
  Education=c("College or above","Below college"),IPAQ=c("Low","Moderate","High","Not Reported"),
  Alcohol=c("Never","Previous","Current"),TWFC=c("Non-smokers",">15 min","5-15 min","<5 min"))
for(sheet in unname(ukb_worksheet)) {
  fields <- names(read_excel(input,sheet=sheet,n_max=0L))
  columns <- unique(c("MASLD","eid",unname(variables)))
  d <- as.data.table(read_excel(input,sheet=sheet,col_types=ifelse(fields%in%columns,"text","skip")))
  stopifnot(!anyNA(d$eid),!anyDuplicated(d$eid),all(d$MASLD%in%c("0","1")))
  cohort <- if(sheet==ukb_worksheet[["cross_sectional"]])"Cross-sectional" else "Prospective"
  ans <- rbindlist(lapply(names(variables),function(v) {
    x <- as.numeric(d[[variables[[v]]]])
    y <- d$MASLD
    if(v=="Pack") x[d$TWFC=="0"] <- NA
    if(v%in%names(categories)) {
      levels <- seq_along(categories[[v]])-as.integer(v%in%c("Ethnicity","Education","TWFC"))
      tab <- table(factor(x,levels=levels),y)
      neg <- tab[,"0"]; pos <- tab[,"1"]
      return(data.table(Variable=v,Level=categories[[v]],Negative=sprintf("%s (%.1f)",neg,100*neg/sum(neg)),
        Positive=sprintf("%s (%.1f)",pos,100*pos/sum(pos)),P=chisq.test(tab)$p.value,
        N.negative=sum(neg),N.positive=sum(pos),Count.negative=unname(neg),Count.positive=unname(pos)))
    }
    z <- split(x,y)
    z <- lapply(z,function(a)a[is.finite(a)])
    AD <- vapply(z,function(a)nortest::ad.test(a)$p.value,0)
    if(v%in%c("Townsend","Pack")) {
      format <- function(a) paste0(sprintf("%.1f",median(a))," [",paste(sprintf("%.1f",quantile(a,c(.25,.75))),collapse=", "),"]")
      p <- wilcox.test(z[[1L]],z[[2L]],exact=FALSE)$p.value
    } else {
      format <- function(a) sprintf("%.1f (%.1f)",mean(a),sd(a))
      p <- t.test(z[[1L]],z[[2L]],var.equal=TRUE)$p.value
    }
    data.table(Variable=v,Level="",Negative=format(z[[1L]]),Positive=format(z[[2L]]),P=p,
      N.negative=length(z[[1L]]),N.positive=length(z[[2L]]),AD.negative=AD[1L],AD.positive=AD[2L])
  }),fill=TRUE)
  ans[,Outcome:=cohort]
  fwrite(ans,file.path(out,paste0("UKB_Table1_",cohort,".csv")))
  cat(cohort,nrow(d),sum(d$MASLD=="1"),"\n")
}
print(sessionInfo())
