core <- c("eid","Sex","Sleep.duration","Alcohol.drinker.status","Ethnic.background","BMI",
          "Age.at.recruitment","IPAQ.activity.group","Townsend.deprivation.index","Education",
          "pack.year","Healthy.Diet.Score","TWFC","MASLD","MASLD.T")
labels <- c("从不吸烟",">60分钟","31–60分钟","6–30分钟","≤5分钟")
read_module <- function(key,wave="w11",cols=NULL) {
 path <- list.files(file.path(survey_raw$charls, wave),full.names=TRUE,recursive=TRUE)
 f <- path[tolower(basename(path))==tolower(paste0(key,".dta"))]
 stopifnot(length(f)==1L)
 as.data.table(read_dta(f,col_select=if(is.null(cols)) tidyselect::everything() else tidyselect::all_of(cols)))
}
number <- function(x) suppressWarnings(as.numeric(x))
within_range <- function(x,low,high) {
 x <- number(x)
 x[!is.finite(x) | x<low | x>high] <- NA_real_
 x
}
code_value <- function(x,allowed) {
 x <- number(x)
 x[!x %in% allowed] <- NA_real_
 x
}
is_true <- function(x) !is.na(x) & x
means <- function(...) {
 x <- rowMeans(cbind(...),na.rm=TRUE)
 replace(x,is.nan(x),NA_real_)
}
merge_id <- function(x,y) {
 stopifnot(is.character(y$ID),!anyNA(y$ID),!anyDuplicated(y$ID))
 n <- nrow(x)
 for (v in intersect(c("communityID","householdID"),names(y))) {
   idx <- match(x$ID,y$ID)
   a <- x[[v]]
   b <- y[[v]][idx]
   ok <- !is.na(a)&!is.na(b)&nzchar(a)&nzchar(b)
   stopifnot(all(a[ok]==b[ok]))
   y[, (v):=NULL]
 }
 z <- merge(x,y,by="ID",all.x=TRUE,sort=FALSE)
 stopifnot(nrow(z)==n,identical(x$ID,z$ID))
 z
}
hh_keys <- c("ID","communityID","householdID")
w <- read_module("weight")
stopifnot(is.character(w$ID),!anyDuplicated(w$ID))
demo <- read_module("demographic_background",cols=c(hh_keys,"rgender","ba002_1","ba002_2","ba002_3","ba003","ba004","bd001","bd009","bd011","be001"))
h <- read_module("health_status_and_functioning")
hcols <- c(hh_keys,grep("^da(007_[1236]_\\b|010_[26]_s[1-4]$|01[14]s[1-4]$|0(49|50|5[1-9]|6[0-9]|7[0-8])($|_|s))|^proxy$",names(h),value=TRUE))
h <- h[,..hcols]
p <- read_module("biomarkers",cols=c(hh_keys,"qi002","qi003","ql002","ql005","qm002","qm004","qa003","qa004","qa007","qa008","qa011","qa012"))
blood <- read_module("Blood_20140429")
eco <- read_module("exp_income_wealth",cols=c(hh_keys,"PCE2","IM_PCE2","INCOME_PC"))
psu <- read_module("PSU")
cmod <- read_module("community",cols="communityID")
w[,Interview.eligible:=is.finite(ind_weight_ad2)&ind_weight_ad2>0]
a <- copy(w)
mods <- list(Demography=demo,Health=h,Physical=p,Blood=blood,Economics=eco)
for (name in names(mods)) {
 a[, (paste0("Has.",name)):=ID %chin% mods[[name]]$ID]
 a <- merge_id(a,copy(mods[[name]]))
}
stopifnot(is.character(psu$communityID),!anyDuplicated(psu$communityID))
a[,Has.Community:=communityID %chin% cmod$communityID]
a[,Has.PSU:=communityID %chin% psu$communityID]
a <- merge(a,psu[,setdiff(names(psu),"versionID"),with=FALSE],by="communityID",sort=FALSE,all.x=TRUE)
stopifnot(nrow(a)==nrow(w), !anyDuplicated(a$ID))
setorder(a,ID)
stopifnot(all(grepl("^[0-9]{11}$",a$ID[a$Has.Blood])),all(grepl("^[0-9]{9}$",a$householdID)),
          all(substr(a$ID,1,9)==a$householdID),all(substr(a$ID,1,7)==a$communityID))
a[, ':='(eid=ID, Survey.wave=2011L, Interview.year=number(iyear),Interview.month=number(imonth),
          PSU=as.character(communityID),County.PSU=substr(communityID,1,6),Stratum=NA_character_,
          Weight=number(bloodweight),Sex=code_value(rgender,1:2))]
# CHARLS public baseline has interview month, but no interview day in the weights file.
a[, Age.at.recruitment:=Interview.year-number(ba002_1)-
    as.integer(number(ba003)==1 & number(ba002_2)%in%1:12 & number(ba002_2)>Interview.month)]
a[is.na(Age.at.recruitment),Age.at.recruitment:=number(Interview.year)-number(ba002_1)]
a[is.na(Age.at.recruitment),Age.at.recruitment:=number(ba004)]
a[, Age.at.recruitment:=within_range(Age.at.recruitment,18,110)]
a[, Age.method:=fcase(!is.na(ba002_1)&number(ba003)==1&number(ba002_2)%in%1:12,
 "Solar birth year and month; interview month resolution",!is.na(ba002_1),"Interview year minus reported birth year",
 !is.na(ba004),"Questionnaire age fallback",default=NA_character_)]
a[, Fasting.status:=fcase(number(qc1_va003)==1,"Fasting",number(qc1_va003)==2,"Nonfasting",default=NA_character_)]
a[, ':='(TG=within_range(newtg,.01,Inf),TG.unit="mg/dL",
         Waist.circumference=within_range(qm002,40,200),
         Height.cm=within_range(fifelse(number(qi002)>=1 & number(qi002)<2.5,100*number(qi002),number(qi002)),100,230),
         Weight.kg=within_range(ql002,20,300),Glucose=within_range(newglu,1,Inf),
         HbA1c=within_range(newhba1c,1,30),HDL=within_range(newhdl,1,Inf),
         Diabetes=code_value(da007_3_,1:2)==1,Liver.disease=code_value(da007_6_,1:2)==1,
         SBP=means(within_range(qa003,50,300),within_range(qa007,50,300),within_range(qa011,50,300)),
         DBP=means(within_range(qa004,25,180),within_range(qa008,25,180),within_range(qa012,25,180)))]
a[, ':='(BMI=within_range(Weight.kg/(Height.cm/100)^2,10,80),TG.mmol.L=TG/88.57,
          Fasting.glucose=fifelse(Fasting.status=="Fasting",Glucose,NA_real_))]
a[, ':='(LAP.waist=fifelse((Sex==1&Waist.circumference<=65)|(Sex==2&Waist.circumference<=58),
                           fifelse(Sex==1,66,59),Waist.circumference),
          LAP.raw=(Waist.circumference-fifelse(Sex==1,65,58))*TG.mmol.L)]
a[, LAP:=(LAP.waist-fifelse(Sex==1,65,58))*TG.mmol.L]
a[, LAP.positive:=as.integer(LAP>=fifelse(Sex==1,30.5,23))]
a[, ':='(CMRF.waist=Waist.circumference>=fifelse(Sex==1,90,80),
          HTN.treatment=fcase(!is.na(da011s1)|!is.na(da011s2),TRUE,
                              !is.na(da011s3)|number(da007_1_)==2,FALSE,default=NA),
          Diabetes.treatment=fcase(!is.na(da014s1)|!is.na(da014s2)|!is.na(da014s3),TRUE,
                                   !is.na(da014s4)|number(da007_3_)==2,FALSE,default=NA),
          Lipid.drug.unspecified=fcase(!is.na(da010_2_s1)|!is.na(da010_2_s2)|!is.na(da010_2_s3),TRUE,
                                      !is.na(da010_2_s4)|number(da007_2_)==2,FALSE,default=NA))]
a[, ':='(CMRF1=as.integer(BMI>=23 | CMRF.waist),
          CMRF2=as.integer(Fasting.glucose>=100 | HbA1c>=5.7 | Diabetes | Diabetes.treatment),
          CMRF3=as.integer(SBP>=130 | DBP>=85 | HTN.treatment),
          CMRF4=as.integer(fifelse(TG>=150,TRUE,fifelse(Lipid.drug.unspecified==FALSE,FALSE,NA))),
          CMRF5=as.integer(fifelse(HDL<fifelse(Sex==1,40,50),TRUE,fifelse(Lipid.drug.unspecified==FALSE,FALSE,NA))))]
a[, CMRF.any:=as.integer(CMRF1==1|CMRF2==1|CMRF3==1|CMRF4==1|CMRF5==1)]
a[, MASLD:=as.integer(LAP.positive==1 & CMRF.any==1)]
a[, ':='(MASLD.T=NA_real_, Ethnic.background=NA_real_,Healthy.Diet.Score=NA_real_,
         TWFC.raw=code_value(da066,1:4), Smoking.frequency=NA_character_,Smoking.product=code_value(da060,1:6),
         Sleep.duration=within_range(da049,0,24),Nap.minutes=within_range(da050,0,180),
         Alcohol.drinker.status=fcase(number(da067)%in%1:2,3L,number(da067)==3&number(da069)==1,1L,
                                      number(da067)==3&number(da069)%in%2:3,2L,default=NA_integer_),
         Education=fcase(number(bd001)%in%9:11|number(bd011)==3,1L,number(bd001)%in%1:8,0L,default=NA_integer_),
         Townsend.deprivation.index=-log1p(within_range(PCE2,0,Inf)),
         Smoking.status=fcase(number(da059)==2,"Never",number(da059)==1&number(da061)==2,"Former",
                              number(da059)==1&number(da061)==1,"Current",default=NA_character_))]
a[, Smoking.skip.conflict:=number(da059)==2 & (!is.na(da060)|!is.na(da061)|!is.na(da066)|!is.na(da063))]
a[Smoking.skip.conflict==TRUE, Smoking.status:="Unresolved"]
a[, TWFC:=fcase(Smoking.status=="Never",0,Smoking.status=="Current"&Smoking.product%in%c(3,4)&!is.na(TWFC.raw),5-TWFC.raw)]
a[, ':='(TWFC.label=labels[TWFC+1],TWFC.raw.label=c("Within 5 minutes","Within 6-30 minutes","Within 31-60 minutes","More than 1 hour")[TWFC.raw],
         Cigarettes.per.day=fifelse(Smoking.status=="Never",0,within_range(da063,1,120)),
         Age.started.smoking=fcoalesce(within_range(da065_1,1,110),within_range(number(da065_2)-number(ba002_1),1,110)))]
a[, Smoking.duration:=fifelse(Smoking.status=="Never",0,within_range(Age.at.recruitment-Age.started.smoking,0,110))]
a[, pack.year:=Cigarettes.per.day*Smoking.duration/20]
for (j in 1:3) {
 v <- function(k) number(a[[paste0("da0",k,"_",j,"_")]])
 yes <- v(51); days <- v(52); two <- v(53); half <- v(54); four <- v(55)
 # Use category lower endpoints in minutes, giving a conservative IPAQ proxy.
 mins <- fcase(yes==2,0,yes==1&two==1&half==1,10,yes==1&two==1&half==2,30,
    yes==1&two==2&four==1,120,yes==1&two==2&four==2,240)
 a[, (paste0("PA.days",j)):=fifelse(yes==2,0,days)]
 a[, (paste0("PA.minutes",j)):=mins]
}
a[, PA.observed.routing:=!is.na(da051_1_)|!is.na(da051_2_)|!is.na(da051_3_)]
a[, PA.household.evidence:=any(PA.observed.routing),by=householdID]
a[, PA.MET.minutes:=PA.days1*PA.minutes1*8+PA.days2*PA.minutes2*4+PA.days3*PA.minutes3*3.3]
a[, IPAQ.activity.group:=fcase(
 !is.na(PA.MET.minutes)&((PA.days1>=3&PA.days1*PA.minutes1*8>=1500)|((PA.days1+PA.days2+PA.days3)>=7&PA.MET.minutes>=3000)),3L,
 !is.na(PA.MET.minutes)&((PA.days1>=3&PA.minutes1>=20)|((PA.days2+PA.days3)>=5 & (PA.days2*(PA.minutes2>=30)+PA.days3*(PA.minutes3>=30))>=5)|
   ((PA.days1+PA.days2+PA.days3)>=5&PA.MET.minutes>=600)),2L,!is.na(PA.MET.minutes),1L,default=NA_integer_)]
a[, PA.status:=fcase(!is.na(IPAQ.activity.group),"Classifiable",PA.household.evidence,"Household observed; individual unspecified",
                    default="No public routing evidence")]
a[, ':='(Design.valid=Has.Blood&is.finite(Weight)&Weight>0&Has.PSU,
          LAP.fasting=Fasting.status=="Fasting",
          AlcoholLiver.restricted=Alcohol.drinker.status%in%1:2 & is_true(Liver.disease==FALSE))]
a[, Eligible:=Design.valid&Interview.eligible&!is.na(Sex)&!is.na(Age.at.recruitment)&
    !is.na(TWFC)&is_true(LAP.fasting)&!is.na(LAP)&!is.na(MASLD)]
setcolorder(a,c(core,setdiff(names(a),core)))
stopifnot(all(a$Smoking.status[a$TWFC%in%0]=="Never"),
          all(a$Smoking.product[a$TWFC%in%1:4]%in%c(3,4)),all(a$MASLD[a$Eligible]%in%0:1),
          all(a$Weight[a$Design.valid]>0),sum(a$Eligible&a$TWFC%in%1:4)>0)
tele <- a[Eligible & Age.at.recruitment>=45, .(N=.N,Cases=sum(MASLD),rawTWFC=sum(!is.na(TWFC.raw))),by=.(TWFC,TWFC.label)][order(TWFC)]
print(tele)
cat("fasting codes",capture.output(print(table(a$qc1_va003,useNA="always"))),"\n")
cat("PSU",uniqueN(a$County.PSU),"community",uniqueN(a$PSU),"\n")
saveRDS(a,file.path(scratch,"linked_2011.rds"))





linked <- readRDS(file.path(scratch,"linked_2011.rds"))
d <- linked[Eligible & Age.at.recruitment>=39]
stopifnot(nrow(d)>0L,!anyDuplicated(d$eid),all(d$MASLD%in%0:1))
numeric_vars <- c("Sleep.duration","BMI","Townsend.deprivation.index","Cigarettes.per.day","Smoking.duration")
impute_vars <- c(numeric_vars,"Education","Alcohol.drinker.status")
mi <- as.data.frame(d[,..impute_vars])
mi$Education <- factor(mi$Education,levels=0:1)
mi$Alcohol.drinker.status <- factor(mi$Alcohol.drinker.status,levels=1:3)
mi$MASLD <- d$MASLD
mi$Age <- d$Age.at.recruitment
mi$Sex <- factor(d$Sex)
mi$TWFC <- factor(d$TWFC,levels=0:4)
mi$Current <- as.integer(d$TWFC>0)
mi$Log.weight <- log(d$Weight)
mi$Waist <- d$Waist.circumference
mi$Log.TG <- log(d$TG)
mi$County.logweight <- ave(mi$Log.weight,d$County.PSU,FUN=mean)
mi$Urban <- factor(haven::zap_labels(d$urban_nbs))
stopifnot(all(complete.cases(mi[setdiff(names(mi),impute_vars)])))
rownames(mi) <- d$eid
mice.impute.pmm_smoker <- function(y,ry,x,wy=NULL,...) {
 if(is.null(wy)) wy <- !ry
 current <- mi$Current==1
 stopifnot(all(current[wy]),any(ry&current))
 stopifnot(length(current)==nrow(x), identical(rownames(x),rownames(mi)))
 xs <- x[current,,drop=FALSE]
 # Remove constant predictors in current smokers. A QR basis with an intercept
 # avoids rank loss from the complete collection of smoking-group indicators.
 q <- qr(cbind(Intercept=1,xs[ry[current],,drop=FALSE]))
 keep <- sort(q$pivot[seq_len(q$rank)])
 xs <- xs[,keep[keep>1]-1,drop=FALSE]
 mice::mice.impute.pmm(y[current],ry[current],xs,wy[current],...)
}
predictor <- make.predictorMatrix(mi)
predictor[setdiff(names(mi),impute_vars),] <- 0
predictor[,"Current"] <- 0
predictor["Alcohol.drinker.status",] <- 0
predictor["Alcohol.drinker.status",c("MASLD","Age","Sex","TWFC","Log.weight","Urban")] <- 1
predictor["Education",] <- 0
predictor["Education",c("MASLD","Age","Sex","TWFC","Log.weight","Urban","Townsend.deprivation.index")] <- 1

meth <- make.method(mi)
meth[numeric_vars] <- "pmm"
meth[c("Cigarettes.per.day","Smoking.duration")] <- "pmm_smoker"
meth["Education"] <- "logreg"
meth["Alcohol.drinker.status"] <- "polyreg"
meth[!colSums(is.na(mi))] <- ""
active <- names(meth)[nzchar(meth)]
stopifnot(!anyNA(mi$Current),all(d$Cigarettes.per.day[d$TWFC==0]==0),all(d$Smoking.duration[d$TWFC==0]==0))
notes <- data.table(Iteration=integer(),Message=character())
with_log <- function(expr,step) {
 withCallingHandlers(expr,warning=function(w) {
  notes <<- rbind(notes,data.table(Iteration=step,Message=conditionMessage(w)))
  invokeRestart("muffleWarning")
 })
}
if (requireNamespace("posterior",quietly=TRUE)) message("Using rank-normalized PSRF diagnostics.")
checkpoint <- file.path(scratch,"mids_checkpoint.rds")
fit <- if(Sys.getenv("CHARLS_RESUME")=="1"&&file.exists(checkpoint)) readRDS(checkpoint) else with_log(mice(mi,m=10,maxit=10,seed=survey_raw$charls_seed,method=meth,predictorMatrix=predictor,
                 printFlag=TRUE,remove.collinear=FALSE),10L)
diagnostics <- function(fit) {
 stat <- function(arr,moment) {
  rbindlist(lapply(active,function(v) {
   mat <- arr[v,,]
   ac <- vapply(2:nrow(mat),function(i) {
    z <- suppressWarnings(cor(mat[i-1,],mat[i,],use="pairwise.complete.obs"))
    if(is.finite(z)) z else 0
   },0)
   psrf <- vapply(seq_len(nrow(mat)),function(i) {
    if(i<4 || any(!is.finite(mat[seq_len(i),]))) return(NA_real_)
    suppressWarnings(posterior::rhat(mat[seq_len(i),,drop=FALSE]))
   },0)
   data.table(.it=seq_len(nrow(mat)),vrb=v,ac=c(NA_real_,cumsum(ac)/seq_along(ac)),psrf=psrf,Moment=moment)
  }))
 }
 rbind(stat(fit$chainMean,"mean"),stat(sqrt(fit$chainVar),"sd"))
}

history <- data.table()
repeat {
 saveRDS(fit,file.path(scratch,"mids_checkpoint.rds"))
 traces <- diagnostics(fit)
 last <- traces[.it==fit$iteration]
 history <- rbind(history,last)
 metric <- if(any(is.finite(last$psrf))) max(last$psrf[is.finite(last$psrf)]) else Inf
 cat("MI rounds",fit$iteration,"max PSRF",metric,"events",nrow(fit$loggedEvents),"\n")
 if(metric<=1.10||fit$iteration>=40) break
 fit <- with_log(mice.mids(fit,maxit=10,printFlag=TRUE),fit$iteration+10L)
}
complete_one <- function(i) {
 vals <- complete(fit,i)
 stopifnot(identical(rownames(vals),as.character(d$eid)))
 z <- copy(d)
 for (v in impute_vars) set(z,j=v,value=if(is.factor(vals[[v]])) as.integer(as.character(vals[[v]])) else vals[[v]])
 z[, Smoking.duration:=pmin(Smoking.duration,Age.at.recruitment-1)]
 z[, pack.year:=Cigarettes.per.day*Smoking.duration/20]
 stopifnot(!anyNA(z[,..impute_vars]),all(z$pack.year[z$TWFC==0]==0),all(z$pack.year[z$TWFC>0]>=0),
           identical(z$MASLD,d$MASLD),identical(z$TWFC,d$TWFC),identical(z$Age.at.recruitment,d$Age.at.recruitment),
           identical(z$Weight,d$Weight),all(z$Education%in%0:1),all(z$Alcohol.drinker.status%in%1:3))
 z
}
sets <- lapply(1:10,complete_one)
stopifnot(length(sets)==10L,all(vapply(sets,function(z)identical(z$eid,d$eid),TRUE)))
events <- if(is.null(fit$loggedEvents)) data.table(it=integer(),im=integer(),dep=character(),meth=character(),out=character()) else as.data.table(fit$loggedEvents)
missing <- data.table(Variable=impute_vars,Method=meth[impute_vars],Missing=sapply(d[,..impute_vars],function(x)sum(is.na(x))))
distribution <- rbindlist(lapply(impute_vars,function(v) {
 qfun <- function(x) if(length(x)) {q<-quantile(x,c(.05,.5,.95),names=FALSE); c(length(x),mean(x),q)} else rep(NA_real_,5)
 idx <- is.na(d[[v]])
 obs <- qfun(d[[v]][!idx])
 imp <- qfun(unlist(lapply(sets,function(s)s[[v]][idx])))
 data.table(Variable=v,Type=c("Observed","Imputed draws"),N=c(obs[1],imp[1]),Mean=c(obs[2],imp[2]),
     P05=c(obs[3],imp[3]),P50=c(obs[4],imp[4]),P95=c(obs[5],imp[5]))
}))
trace_values <- rbindlist(lapply(list(mean=fit$chainMean,sd=fit$chainVar),function(x) {
  z <- as.data.table(as.table(x))
  setnames(z,c("Variable","Iteration","Chain","Value"))
  z[as.character(Variable)%in%active]
}),idcol="Moment")
trace_values[Moment=="sd",Value:=sqrt(Value)]
if (length(active)) {
 png(file.path(out,"mice_trace.png"),width=1600,height=1400,res=125)
 print(plot(fit, y=as.formula(paste("~",paste(active,collapse="+")))))
 dev.off()
}
saveRDS(list(mids=fit,completed=sets,eligibility="Age >=39 and valid endpoint/exposure/design",
       diagnostics=traces,diagnostic.history=history,chain.values=trace_values,warnings=notes,events=events,
       missing=missing,distribution=distribution,seed=survey_raw$charls_seed,initial.maxit=10,actual.maxit=fit$iteration,
       postprocess="Cap imputed duration at participant age minus one year before calculating pack-years"),
       file.path(out,"03_CHARLS_LAP_MICE_m10_maxit10.rds"),compress="gzip")
cat("Retained",nrow(d),"participants in each of 10 imputed data sets\n")
