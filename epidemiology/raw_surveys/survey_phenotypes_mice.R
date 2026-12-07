prepare_usda <- function(y) {
  period <- if (isTRUE(prepandemic)) "1720" else sprintf("%02d%02d",y%%100,(y+1)%%100)
  pattern <- switch(as.character(y),
    "2001" = "^pyr_tot[.]sas7bdat$",
    "2003" = "^pyr_tot_d1[.]sas7bdat$",
    paste0("^fped_dr1tot_",period,"[.]sas7bdat$"))
  hit <- list.files(survey_raw$usda, pattern, ignore.case=TRUE, recursive=TRUE, full.names=TRUE)
  if (length(hit) != 1L) stop("Need one extracted USDA dietary file for period ", period)
  hit
}
diet_nh <- function(d,y) {
 p <- prepare_usda(y)
 r <- read_sas(p)
 names(r) <- toupper(names(r))
 if(y==2001 && "SDDSRVYR"%in%names(r)) r <- r[r$SDDSRVYR==2,]
 stopifnot(!anyNA(r$SEQN),!anyDuplicated(r$SEQN))
 record_file("NHANES",y,p,"USDA Day 1",r)
 if(y>=2005){
  map <- c(fruit="DR1T_F_TOTAL",juice="DR1T_F_JUICE",veg="DR1T_V_TOTAL",
           fish1="DR1T_PF_SEAFD_HI",fish2="DR1T_PF_SEAFD_LOW",red="DR1T_PF_MEAT",proc="DR1T_PF_CUREDMEAT")
 } else {
  map <- c(fruit="F_TOTAL",veg="V_TOTAL",fish1="M_FISH_HI",fish2="M_FISH_LO",red="M_MEAT",proc="M_FRANK")
 }
 stopifnot(all(map%in%names(r)))
 fields(r,"NHANES",y,if(y<=2003)"USDA MPED" else "USDA FPED",map)
 idx <- match(d$id,r$SEQN)
 eligibility <- is.finite(d$wt_diet)&d$wt_diet>0
 status <- if(y==2001) if("DRDDRSTZ"%in%names(r)) "DRDDRSTZ" else "DR1DRSTZ" else "DR1DRSTZ"
 if(status%in%names(r)) eligibility <- eligibility & val(r,status)[idx]%in%1
 idx[!eligibility] <- NA_integer_
 get <- function(k) val(r,map[k])[idx]
 d[, let(Diet.fruit=if(y<=2003)get("fruit") else get("fruit")-get("juice"),
   Diet.vegetables=get("veg"),Diet.fish=get("fish1")+get("fish2"),
   Diet.red.meat=get("red"),Diet.processed.meat=get("proc"),
   Diet.measure=if(y<=2003)"USDA MPED servings and oz eq/day; fruit includes juice" else "USDA FPED cup eq and oz eq/day")]
 d[, let(Diet.point.fruit=as.integer(Diet.fruit>=if(y<=2003)3 else 1.5),
   Diet.point.vegetables=as.integer(Diet.vegetables>=if(y<=2003).5 else .25),
   Diet.point.fish=as.integer(Diet.fish>=6/7),Diet.point.red=as.integer(Diet.red.meat<=6/7),
   Diet.point.processed=as.integer(Diet.processed.meat<=6/7),diet_available=TRUE)]
 d
}
diet_kr <- function(d,y) {
 r <- as.data.table(get_kr(y,"24RC","^(id|n_kindg1|n_fcode|n_fname|nf_intk)$"))
 stopifnot(all(c("id","n_kindg1","n_fcode","n_fname","nf_intk")%in%names(r)))
 fields(r,"KNHANES",y,"24RC",setNames(names(r),names(r)))
 stopifnot(!anyNA(r$id),all(trimws(r$id)%in%d$id))
 r[, let(Group=num(n_kindg1), Ingredient=trimws(as.character(n_fname)), Grams=rng(nf_intk,0,10000))]
 # Assign grams for clearly named red meat and processed meat ingredients.
 # KDCA's top-level group 15 otherwise combines all meat, including poultry.
 r[, proc:=Group%in%15 & grepl("햄|소시지|쏘시지|소세지|베이컨|살라미|페퍼로니|육포|훈제|스팸|런천|프랑크|부어스트|핫도그",Ingredient)]
 r[, red:=Group%in%15 & !proc &
     grepl("쇠고기|소고기|돼지|돈육|우육|한우|양고기|염소|송아지|사슴|말고기",Ingredient) &
     !grepl("내장|곱창|양지곱창|소간|돼지간|돼지귀|허파|족발|순대|천엽|콩팥|심장|신장|뼈|비계|껍질|돈까스|돈가스|햄버거",Ingredient)]
 r[, fruit:=Group%in%8 & !grepl("주스|쥬스|과즙|넥타|잼|청,|시럽|농축액",Ingredient)]
 r[, veg:=Group%in%6:7]
 r[, fish:=Group%in%17]
 # Keep the food-code assignment traceable without retaining the participant food lines.
 food_audit <- unique(r[Group%in%c(6:8,15,17),.(Year=y,Food.code=n_fcode,Ingredient,Group,fruit,veg,fish,red,proc)])
 saveRDS(food_audit,file.path(scratch,paste0("food_codes_",y,".rds")))
 totals <- r[,.(Diet.fruit=sum(Grams[fruit]),Diet.vegetables=sum(Grams[veg]),Diet.fish=sum(Grams[fish]),
     Diet.red.meat=sum(Grams[red]),Diet.processed.meat=sum(Grams[proc])),by=id]
 idx <- match(d$id,trimws(totals$id))
 idx[is.na(d$wt_diet)|d$wt_diet<=0] <- NA_integer_
 for(v in setdiff(names(totals),"id")) set(d,j=v,value=totals[[v]][idx])
 d[, let(Diet.measure="KDCA Day 1 ingredient grams/day, food-group proxy",
    Diet.point.fruit=as.integer(Diet.fruit>=240),Diet.point.vegetables=as.integer(Diet.vegetables>=60),
    Diet.point.fish=as.integer(Diet.fish>=6*28.349523125/7),Diet.point.red=as.integer(Diet.red.meat<=6*28.349523125/7),
    Diet.point.processed=as.integer(Diet.processed.meat<=6*28.349523125/7))]
 d
}
make_cohort <- function(d,kind) {
 d <- copy(d)
 us <- d$Country[1]=="NHANES"
 fli <- kind=="NHANES_FLI"
 d[, let(bmi=rng(bmi,8,100), waist=rng(waist,30,250),alt=rng(alt,.01,6000),ast=rng(ast,.01,6000),
   ggt=rng(ggt,.01,6000),hdl=rng(hdl,1,250),tg_reported=rng(tg,1,5000),
   Fasting.glucose.mg.dL=ifelse(fast_ok,rng(glu,1,1500),NA_real_),
   OGTT.mg.dL=ifelse(fast_ok,rng(ogtt,1,1500),NA_real_),HbA1c.pct=rng(hba1c,1,30),
   sbp=rng(sbp,40,300),dbp=rng(dbp,0,200),sex=valid(sex,1:2))]
 d[, Triglycerides.mg.dL:=ifelse(fast_ok,prefer(tg_reported,rng(tg_mmol,0.01,55)*88.57),NA_real_)]
 if(!us) d[, alc_g_week:=NA_real_]
 if(us) d[dm_dx%in%2:3 & (is.na(dm_ins)|dm_ins%in%2) & (is.na(dm_pill)|dm_pill%in%2), dm_rx:=0L]
 d[, Diabetes:=if(us) any3(dm_known,dm_rx,as.integer(HbA1c.pct>=6.5)) else
         any3(dm_known,dm_rx,as.integer(HbA1c.pct>=6.5),as.integer(Fasting.glucose.mg.dL>=126))]
 d[, HSI:=8*alt/ast+bmi+2*(sex==2)+2*Diabetes]
 d[, FLI:=100*plogis(.953*log(Triglycerides.mg.dL)+.139*bmi+.718*log(ggt)+.053*waist-15.745)]
 d[, let(Waist.threshold=if(!us)ifelse(sex==1,90,85) else if(fli)ifelse(sex==1,94,80) else
                  ifelse(asian==1,ifelse(sex==1,90,80),ifelse(sex==1,94,80)),
         BMI.threshold=if(fli)25 else ifelse(asian==1,23,25))]
 if(fli){
  d[, CMRF1:=any3(as.integer(bmi>=25),as.integer(waist>Waist.threshold))]
  d[, CMRF2:=any3(dm_known,dm_rx,as.integer(Fasting.glucose.mg.dL>=100))]
 } else {
  a <- with(d,any3(as.integer(bmi>=23),as.integer(waist>=ifelse(sex==1,90,80))))
  o <- with(d,any3(as.integer(bmi>=25),as.integer(waist>=ifelse(sex==1,94,80))))
  d[, CMRF1:=if(us) ifelse(asian%in%1,a,ifelse(asian%in%0,o,ifelse(!is.na(a)&a==o,a,NA_integer_)))
              else any3(as.integer(bmi>=BMI.threshold),as.integer(waist>=Waist.threshold))]
  d[, CMRF2:=if(us) any3(dm_known,dm_rx,as.integer(HbA1c.pct>=5.7)) else
                any3(dm_known,dm_rx,as.integer(HbA1c.pct>=5.7),as.integer(Fasting.glucose.mg.dL>=100))]
 }
 d[, CMRF3:=any3(as.integer(sbp>=130),as.integer(dbp>=85),bp_rx)]
 d[, CMRF4:=if(us && !fli) ifelse(lip_rx%in%1,1L,NA_integer_) else
         any3(as.integer(Triglycerides.mg.dL>=150),lip_rx)]
 d[, CMRF5:=any3(as.integer(hdl<ifelse(sex==1,40,50)),lip_rx)]
 d[, CMRF.any:=any3(CMRF1,CMRF2,CMRF3,CMRF4,CMRF5)]
 d[, index_positive:=if(fli)FLI>=60 else HSI>36]
 d[, MASLD:=ifelse(index_positive,CMRF.any,0L)]
 # Separate HSI phenotype for a common fasting domain when fasting variables are admitted.
 d[, Diabetes.fasting:=if(us)any3(dm_known,dm_rx,as.integer(HbA1c.pct>=6.5),as.integer(Fasting.glucose.mg.dL>=126)) else Diabetes]
 d[, HSI.fasting:=8*alt/ast+bmi+2*(sex==2)+2*Diabetes.fasting]
 if(fli){
   asian_risk <- with(d,any3(as.integer(bmi>=23),as.integer(waist>=ifelse(sex==1,90,80))))
   other_risk <- with(d,any3(as.integer(bmi>=25),as.integer(waist>=ifelse(sex==1,94,80))))
   d[, CMRF1.HSI:=ifelse(asian%in%1,asian_risk,ifelse(asian%in%0,other_risk,
                          ifelse(!is.na(asian_risk)&asian_risk==other_risk,asian_risk,NA_integer_)))]
 } else d[, CMRF1.HSI:=CMRF1]
 d[, CMRF2.fasting:=any3(dm_known,dm_rx,as.integer(HbA1c.pct>=5.7),as.integer(Fasting.glucose.mg.dL>=100))]
 d[, MASLD.HSI.fasting:=ifelse(HSI.fasting>36,
    any3(CMRF1.HSI,CMRF2.fasting,CMRF3,any3(as.integer(Triglycerides.mg.dL>=150),lip_rx),CMRF5),0L)]
 d[, primary_raw:=if(fli)wt_fast else mec]
 d[, Design.valid:=is.finite(primary_raw)&primary_raw>0&!is.na(strata)&!is.na(psu)&nzchar(as.character(psu))]
 flow <- list()
 selected <- d[, {
   passed <- rep(TRUE,.N)
   criteria <- list("Original cohort"=passed,"Age ≥20"=age>=20,"Known smoking status"=Smoke!="Unknown",
     "Exclude former smokers"=Smoke!="Former","Exclude nondaily smokers"=Smoke!="SomeDays",
     "Valid TWFC in daily smokers"=Smoke=="Never"|twfc%in%1:4,"Recorded sex"=sex%in%1:2,
     "Calculable primary score"=!is.na(index_positive),"Classifiable primary outcome"=!is.na(MASLD),
     "Valid survey design"=Design.valid)
   for(i in seq_along(criteria)){
     before <- sum(passed)
     passed <- passed & (criteria[[i]]%in%TRUE)
     flow[[length(flow)+1L]] <<- data.table(Year=.BY$year,Order=i,Step=names(criteria)[i],
         Remaining=sum(passed),Excluded=before-sum(passed),Never=sum(passed&Smoke=="Never"),
         Daily=sum(passed&Smoke=="Daily"),Cases=sum(passed&MASLD%in%1))
   }
   .(selected=passed)
 },by=year]$selected
 a <- d[selected]
 a[, let(eid=if(us)id else paste(year,id,sep=":"),
   Sex=as.integer(sex),Sleep.duration=sleep,Alcohol.drinker.status=as.integer(alc),
   Ethnic.background=as.integer(ethnicity),BMI=bmi,Age.at.recruitment=age,
   IPAQ.activity.group=fcase(pa_met<600,1L,pa_met>=600&pa_met<3000,2L,pa_met>=3000,3L,default=NA_integer_),
   Townsend.deprivation.index=ses,Education=as.integer(education),
   Cigarettes.per.day=ifelse(Smoke=="Daily",cp,NA_real_),Smoking.duration=ifelse(Smoke=="Daily",duration,NA_real_),
   Healthy.Diet.Score=Diet.point.fruit+Diet.point.vegetables+Diet.point.fish+Diet.point.red+Diet.point.processed,
   TWFC=as.integer(twfc),MASLD.T=NA_real_,Survey.year=year,
   Survey.cycle=if(us)paste(year,year+1,sep="–") else as.character(year),
   Survey.weight=primary_raw/(if(us)length(us_years) else length(kr_years)),
   Survey.strata=if(us)as.character(strata) else paste(year,strata,sep=":"),
   Survey.PSU=if(us)as.character(psu) else paste(year,psu,sep=":"),
   Survey.weight.type=if(fli)"WTSAF2YR" else if(us)"WTMEC2YR" else "wt_itvex",
   Smoking.status=Smoke,Smoking.frequency=ifelse(Smoke=="Daily","Every day","Never/reference"),
   TWFC.raw=ifelse(Smoke=="Daily",twfc_raw,NA_real_),
   TWFC.field=if(us)ifelse(year<=2011,"SMQ077","SMQ078") else "BS5_4",
   TWFC.product.scope=if(us)"Conventional cigarettes" else ifelse(year==2016,"Conventional cigarette route","First tobacco product unspecified"),
   Original.eid=id)]
 a[, TWFC.label:=c("Never/reference",">60 min","31–60 min","6–30 min","≤5 min")[TWFC+1L]]
 a[!us & year==2022 & TWFC==1,TWFC.label:="≥60 min"]
 a[, pack.year:=ifelse(Smoke=="Never",0,Cigarettes.per.day/20*Smoking.duration)]
 a[, let(Sleep.structural=!sleep_available,Ethnicity.structural=!us,Diet.structural=!diet_available,
   Diet.weight.eligible=is.finite(wt_diet)&wt_diet>0,
   Diet.design.weight=if(us && fli)NA_real_ else ifelse(is.finite(wt_diet)&wt_diet>0,wt_diet/(if(us)9 else 3),NA_real_),
   Fasting.design.weight=if(us)wt_fast/9 else NA_real_,
   outcome_definition=if(fli)"FLI-defined MASLD" else "HSI-defined suspected MASLD")]
 a[, Study.design.weight.raw:=primary_raw]
 setcolorder(a,c(core,design))
 stopifnot(!anyDuplicated(a$eid),!anyNA(a$eid),all(a$MASLD%in%0:1),all(a$Survey.weight>0),
    all(a$Smoking.status%in%c("Never","Daily")),all((a$TWFC==0)==(a$Smoke=="Never")))
 list(data=a,flow=rbind0(flow))
}

suppressPackageStartupMessages(library(mice))
model2 <- c("Age.at.recruitment","Sex","Ethnic.background","Education","Townsend.deprivation.index","BMI",
            "IPAQ.activity.group","Sleep.duration","Alcohol.drinker.status","Healthy.Diet.Score")
model3 <- c(model2,"pack.year")
nutrient <- c("Diet.fruit","Diet.vegetables","Diet.fish","Diet.red.meat","Diet.processed.meat")
point <- c("Diet.point.fruit","Diet.point.vegetables","Diet.point.fish","Diet.point.red","Diet.point.processed")
extras <- c("Original.eid","TWFC.raw","TWFC.raw.label","TWFC.label","TWFC.field","TWFC.product.scope","Smoking.status",
 "Smoking.frequency","NHANES.Common.sample","outcome_definition","FLI","HSI","Diabetes",
 "CMRF1","CMRF2","CMRF3","CMRF4","CMRF5","CMRF.any","BMI.threshold","Waist.threshold","waist","ggt","alt","ast",
 "Triglycerides.mg.dL","tg_reported","tg_mmol","Fasting.glucose.mg.dL","OGTT.mg.dL","HbA1c.pct","hdl","sbp","dbp",
 "dm_dx","dm_official","dm_rx","bp_rx","lip_rx","fast_hour","fast_ok","alt_original","ast_original","tg_original","hba1c_original",
 "Diabetes.fasting","HSI.fasting","MASLD.HSI.fasting","Study.design.weight.raw","strata","psu","int_weight","mec","wt_fast","wt_glu","wt_ogtt",
 "wt_diet","wt_diet2","wt_ntr","Diet.weight.eligible","Diet.design.weight","Fasting.design.weight",
 "Sleep.structural","Ethnicity.structural","Diet.structural","sleep_type","sleep_week","sleep_weekend","pa_met","pa_type",
 "pir","income","edu","edu_level","edu_completion","race","race3","asian","sm_life","smnow","vape","heated","smoke_days",
 "Cigarettes.per.day","Smoking.duration","cpd","cpd_now","start","hbv01","hcv_ab01","hcv_rna01","hbv_dx","hcv_dx","liver_history",
 "cirrhosis","al_ever","al_12yr","al_count","al_unit","al_freq","al_qty","al_qty_exact","frequency","alc_g_week",
 "kcal","recall_status","Diet.measure",nutrient,point,paste0(nutrient,".ratio"))
excel_cols <- c(core,design,extras)
imputation_frame <- function(d) {
 x <- as.data.frame(d)
 modern <- x$Country=="NHANES" & x$Survey.year>=2017 & x$al_freq %in% 0:10
 x$frequency[modern] <- c(0,365,312,182,104,52,30,12,9,4.5,1.5)[x$al_freq[modern]+1]
 current <- modern & x$al_freq>0
 x$alc_g_week[current] <- x$frequency[current]*rng(x$al_qty[current],1,15)*14/52
 korea <- x$Country=="KNHANES" & x$al_freq %in% 1:6
 x$frequency[korea] <- c(0,6,12,36,130,208)[x$al_freq[korea]]
 us <- x$Country[1]=="NHANES"
 x$TWFC.raw.label <- ifelse(is.na(x$TWFC.raw), NA_character_, x$TWFC.label)
 if(us){
   precise <- c("≤5 min", "6–30 min", "31–60 min", ">1 to 2 hours", ">2 to 3 hours", ">3 to 4 hours", ">4 hours")
   use <- x$Survey.year>=2013 & !is.na(x$TWFC.raw)
   x$TWFC.raw.label[use] <- precise[x$TWFC.raw[use]]
 }
 x$MI.Cycle <- factor(x$Survey.year)
 x$MI.exposure <- factor(x$TWFC,levels=0:4)
 x$MI.logWeight <- log(x$Survey.weight)
 if (us) x$MI.PSU <- factor(x$Survey.PSU)
 x$Sex <- factor(x$Sex,levels=1:2)
 x$Education <- factor(x$Education,levels=0:1)
 x$Ethnic.background <- factor(x$Ethnic.background,levels=0:1)
 x$Alcohol.drinker.status <- factor(x$Alcohol.drinker.status,levels=1:3)
 x$IPAQ.activity.group <- ordered(x$IPAQ.activity.group,levels=1:3)
 if(!us) x$Townsend.deprivation.index <- ordered(x$Townsend.deprivation.index,levels=1:4)
 x$MI.Duration.fraction <- x$Smoking.duration/x$Age.at.recruitment
 thresholds <- list(if(us)ifelse(x$Survey.year<=2003,3,1.5) else 240,
                    if(us)ifelse(x$Survey.year<=2003,.5,.25) else 60,
                    if(us)6/7 else 6*28.349523125/7,
                    if(us)6/7 else 6*28.349523125/7,
                    if(us)6/7 else 6*28.349523125/7)
 for(i in seq_along(nutrient)) x[[paste0(nutrient[i],".ratio")]] <- x[[nutrient[i]]]/thresholds[[i]]
 for(v in setdiff(excel_cols,names(x))) x[[v]] <- NA_real_
 x[,c(excel_cols,setdiff(names(x)[startsWith(names(x),"MI.")],excel_cols)),drop=FALSE]
}
fit_mice <- function(d,key) {
 x <- imputation_frame(d)
 us <- x$Country[1]=="NHANES"
 method <- setNames(rep("",ncol(x)),names(x))
 where <- matrix(FALSE,nrow(x),ncol(x),dimnames=list(NULL,names(x)))
 ratio <- paste0(nutrient,".ratio")
 candidate <- c(Sleep.duration="pmm",Alcohol.drinker.status="polyreg",Ethnic.background="logreg",
               IPAQ.activity.group="polr",Townsend.deprivation.index=if(us)"pmm" else "polr",
               Education="logreg",Cigarettes.per.day="pmm",MI.Duration.fraction="pmm",
               setNames(rep("pmm",length(ratio)),ratio),Smoking.duration="~I(MI.Duration.fraction*Age.at.recruitment)",
               pack.year="~I(Cigarettes.per.day*Smoking.duration/20)")
 for(i in seq_along(point)) candidate[point[i]] <- sprintf("~I(as.integer(%s%s1))",ratio[i],if(i<=3)">=" else "<=")
 candidate["Healthy.Diet.Score"] <- paste0("~I(",paste(point,collapse="+"),")")
 structural <- list(Sleep.duration=x$Sleep.structural,Ethnic.background=x$Ethnicity.structural)
 for(v in c(ratio,point,"Healthy.Diet.Score")) structural[[v]] <- x$Diet.structural
 for(v in c("Cigarettes.per.day","MI.Duration.fraction","Smoking.duration","pack.year"))
   structural[[v]] <- x$Smoking.status=="Never"
 for(v in names(candidate)){
  excluded <- if(is.null(structural[[v]])) FALSE else structural[[v]] %in% TRUE
  missing <- is.na(x[[v]]) & !excluded
  if(any(missing) && any(!is.na(x[[v]]))){
   where[missing,v] <- TRUE
   method[v] <- candidate[v]
  } else if(any(missing)) stop("No donor observations for ",key," ",v)
 }
 prediction <- matrix(0L,ncol(x),ncol(x),dimnames=list(names(x),names(x)))
 base <- intersect(c("MI.Cycle","MI.exposure","MI.logWeight","MI.PSU","Sex","BMI","Age.at.recruitment","MASLD"),names(x))
 shared <- c("Alcohol.drinker.status","Education","Townsend.deprivation.index","IPAQ.activity.group")
 if(us) shared <- c(shared,"Ethnic.background") else shared <- c(shared,"Sleep.duration")
 direct <- names(method)[method!="" & !startsWith(method,"~")]
 for(v in direct){
   predictor <- setdiff(c(base,shared),v)
   if(v%in%ratio) predictor <- c(predictor,setdiff(ratio,v))
   if(v%in%c("MI.Duration.fraction","Cigarettes.per.day"))
     predictor <- c(setdiff(predictor,"MI.exposure"),"MI.exposure",setdiff(c("MI.Duration.fraction","Cigarettes.per.day"),v))
   prediction[v,predictor] <- 1L
 }
 visits <- names(candidate)[method[names(candidate)]!=""]
 if("pack.year"%in%visits && "Smoking.duration"%in%visits)
   stopifnot(match("Smoking.duration",visits)<match("pack.year",visits))
 say(key,"MICE targets",paste(paste(visits,colSums(where)[visits],sep="="),collapse=", "))
 warn <- character()
 imp <- withCallingHandlers(mice(x,m=10,maxit=10,seed=survey_raw$seed,method=method,where=where,predictorMatrix=prediction,
             visitSequence=visits,remove.constant=FALSE,remove.collinear=FALSE,printFlag=TRUE),
            warning=function(w){warn <<- c(warn,conditionMessage(w));invokeRestart("muffleWarning")})
 stopifnot(imp$m==10,imp$iteration==10)
 for(i in seq_len(imp$m)){
  z <- complete(imp,i)
  for(v in names(x)){
   observed <- !is.na(x[[v]])
   if(!identical(z[[v]][observed],x[[v]][observed]))
     stop("Observed data changed: ",key," ",v)
   if(anyNA(z[[v]][where[,v]])) stop("Missing imputation: ",key," ",v)
   if(any(!is.na(z[[v]][!observed & !where[,v]]))) stop("Protected missing data changed: ",key," ",v)
  }
  stopifnot(all(z$Healthy.Diet.Score[!is.na(z$Healthy.Diet.Score)]%in%0:5),
    all(z$pack.year[z$Smoking.status=="Never"]==0),
    all(z$Cigarettes.per.day[z$Smoking.status=="Daily"]>=1),
    all(z$Smoking.duration[z$Smoking.status=="Daily"]>=0),
    all(z$Smoking.duration[z$Smoking.status=="Daily"]<=z$Age.at.recruitment[z$Smoking.status=="Daily"]),
    isTRUE(all.equal(z$pack.year[z$Smoking.status=="Daily"],
      with(z,(Cigarettes.per.day*Smoking.duration/20)[Smoking.status=="Daily"]),tolerance=1e-10)))
 }
 attr(imp,"MASLD.audit") <- list(warnings=warn,excel_columns=excel_cols,seed=survey_raw$seed,key=key)
 saveRDS(imp,file.path(out,paste0(key,"_MICE_m10_maxit10.rds")),compress="gzip")
 say(key,"complete",length(warn),"warnings",if(is.null(imp$loggedEvents))0 else nrow(imp$loggedEvents),"logged events")
 invisible(imp)
}
