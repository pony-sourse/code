setDTthreads(2)
us_years <- seq(2001,2017,2)
kr_years <- c(2016,2019,2022)
core <- c("eid","Sex","Sleep.duration","Alcohol.drinker.status","Ethnic.background","BMI","Age.at.recruitment","IPAQ.activity.group","Townsend.deprivation.index","Education","pack.year","Healthy.Diet.Score","TWFC","MASLD","MASLD.T")
design <- c("Survey.year","Survey.cycle","Survey.weight","Survey.strata","Survey.PSU","Survey.weight.type","Country")
num <- function(x) suppressWarnings(as.numeric(x))
val <- function(d,k) if(k %in% names(d)) num(d[[k]]) else rep(NA_real_,nrow(d))
rng <- function(x,l,u) ifelse(is.finite(x)&x>=l&x<=u,x,NA_real_)
valid <- function(x,s) ifelse(x%in%s,x,NA_real_)
prefer <- function(x,y) ifelse(is.na(x),y,x)
yn <- function(x) ifelse(x%in%c(1,2),as.integer(x==1),NA_integer_)
any3 <- function(...) {
 a <- do.call(cbind,list(...))
 ifelse(rowSums(a==1,na.rm=TRUE)>0,1L,ifelse(rowSums(a==0,na.rm=TRUE)==ncol(a),0L,NA_integer_))
}
rbind0 <- function(x) rbindlist(x,use.names=TRUE,fill=TRUE)
say <- function(...) {cat(format(Sys.time(),"%H:%M:%S"), ...,"\n");flush.console()}
manifest <- list()
dictionary <- list()
record_file <- function(country,period,path,member,data) {
 f <- file.info(path)
 manifest[[length(manifest)+1L]] <<- list(Country=country,Year=period,Source=path,Member=member,
      Rows=nrow(data),Fields=ncol(data),Bytes=f$size)
}
fields <- function(d,country,year,module,map) {
 for(i in seq_along(map)) {
  field <- unname(map[i]); key <- names(map)[i]
  col <- d[[field]]
  dictionary[[length(dictionary)+1L]] <<- list(Country=country,Year=year,Module=module,
    Unified=key,Field=field,Label=if(length(attr(col,"label")))attr(col,"label") else "",
    Nonmissing=if(is.null(col)) 0L else sum(!is.na(col)),Raw_N=nrow(d),Found=!is.null(col))
 }
}

get_cdc <- function(y,m,optional=FALSE,prepandemic=FALSE) {
  code <- LETTERS[2+(y-2001)/2]
  filename <- paste0(if (prepandemic) paste0("P_", m) else paste0(m, "_", code), ".xpt")
  paths <- unlist(lapply(survey_raw$nhanes, function(folder) file.path(folder,c(file.path(y,filename),filename))))
  found <- paths[file.exists(paths)]
  if (length(found)) return(found[1])
  if (!optional) stop("Missing required NHANES input: ", filename)
  NA_character_
}

get_kr <- function(y,module,cols=NULL) {
  filename <- sprintf("HN%02d_%s(SPSS).zip",y%%100,module)
  path <- file.path(survey_raw$knhanes, filename)
  member <- unzip(path,list=TRUE)$Name
  member <- member[grepl(paste0("_",module,"[.]sav$"),member,ignore.case=TRUE)]
  stopifnot(length(member)==1L)
  destination <- file.path(scratch, paste0("KDCA",y))
  dir.create(destination,showWarnings=FALSE,recursive=TRUE)
  extracted <- unzip(path,files=member,junkpaths=TRUE,exdir=destination)
  d <- if (is.null(cols)) read_sav(extracted,user_na=FALSE) else
    read_sav(extracted,user_na=FALSE,col_select=tidyselect::matches(cols,ignore.case=TRUE))
  record_file("KNHANES",y,path,member,d)
  names(d) <- tolower(names(d))
  d
}

meanbp <- function(d, cols) {
 a <- sapply(cols,function(v)val(d,v))
 drop_first <- rowSums(!is.na(a[,-1,drop=FALSE]))>0
 a[drop_first,1] <- NA_real_
 x <- rowMeans(a,na.rm=TRUE)
 ifelse(is.finite(x),x,NA_real_)
}
activity_domain <- function(yn,d,min) ifelse(yn%in%2,0,ifelse(yn%in%1,rng(d,1,7)*rng(min,10,960),NA_real_))
nh_raw <- function(y) {
 old <- y<=2003
 modules <- list(
  DEMO=c(age="RIDAGEYR",sex="RIAGENDR",edu="DMDEDUC2",pir="INDFMPIR",race="RIDRETH1",race3="RIDRETH3",
    strata="SDMVSTRA",psu="SDMVPSU",mec="WTMEC2YR",int_weight="WTINT2YR"),
  SMQ=c(sm_life="SMQ020",smnow="SMQ040",start="SMD030",twfc_raw=if(y<=2011)"SMQ077" else "SMQ078",
    cpd=if(y==2001)"SMD070" else "SMD650",cpd_now="SMD070",smoke_days=if(y==2001)"SMD080" else "SMD641"),
  BMX=c(bmi="BMXBMI",waist="BMXWAIST",height="BMXHT",body_weight="BMXWT"),
  DIQ=c(dm_dx="DIQ010",dm_ins="DIQ050",dm_pill="DIQ070"),
  BPQ=c(bp_dx="BPQ020",bp_advice="BPQ040A",bp_med="BPQ050A",
    chol_dx="BPQ080",lip_advice="BPQ090D",lip_med="BPQ100D"),
  BPX=setNames(c(paste0("BPXSY",1:4),paste0("BPXDI",1:4)),c(paste0("s",1:4),paste0("b",1:4))),
  ALQ=c(al_ever=if(y>=2017)"ALQ111" else "ALQ110",al_12yr="ALQ101",
    al_freq="ALQ121",al_qty="ALQ130",al_count="ALQ120Q",al_unit="ALQ120U"),
  MCQ=c(liver_history="MCQ160L",cirrhosis="MCQ510A"),
  HEQ=c(hbv_dx="HEQ010",hcv_dx="HEQ030"), FASTQX=c(fast_hours="PHAFSTHR",fast_min="PHAFSTMN"),
  OGTT=c(ogtt="LBXGLT",wt_ogtt="WTSOG2YR"),
  SLQ=c(sleep_week=if(y>=2015)"SLD012" else "SLD010H",sleep_weekend="SLD013"),
  PAQ=setNames(c("PAD020","PAQ050Q","PAQ050U","PAD080","PAQ100","PAD120","PAD160",
    "PAD200","PAD320","PAQ605","PAQ610","PAD615","PAQ620","PAQ625","PAD630",
    "PAQ635","PAQ640","PAD645","PAQ650","PAQ655","PAD660","PAQ665","PAQ670","PAD675"),
    c("commute_old","commute_days_old","commute_unit_old","commute_min_old","home","home_n","home_min",
      "vig_old","mod_old",paste0("pa",1:15))))
 modules[[if(y==2001)"DRXTOT" else "DR1TOT"]] <- c(wt_diet="WTDRD1",wt_diet2="WTDR2D",
      recall_status=if(y==2001)"DRDDRSTZ" else "DR1DRSTZ",kcal=if(y==2001)"DRXTKCAL" else "DR1TKCAL")
 modules[[if(old)"L40" else "BIOPRO"]]<-c(alt="LBXSATSI",ast="LBXSASSI",ggt="LBXSGTSI")
 modules[[if(old)"L10" else "GHB"]]<-c(hba1c="LBXGH")
 modules[[if(old)"L10AM" else "GLU"]]<-c(glu="LBXGLU",wt_glu="WTSAF2YR",glu_fast_hr="PHAFSTHR",glu_fast_min="PHAFSTMN")
 modules[[if(old)"L13AM" else "TRIGLY"]]<-c(tg="LBXTR",tg_mmol="LBDTRSI",wt_fast="WTSAF2YR")
 modules[[if(old)"L13" else "HDL"]]<-c(hdl=if(y==2001)"LBDHDL" else if(y==2003)"LBXHDD" else "LBDHDD")
 if(old) modules$L02 <- c(hbv="LBDHBG",hcv_antibody="LBDHCV",hcv_rna="LBDHCI")
 else {
   modules$HEPBD <- c(hbv="LBDHBG")
   modules$HEPC <- c(hcv_antibody="LBDHCV",hcv_rna="LBDHCI")
 }
 d <- NULL
 for(m in names(modules)) {
  if((m=="SLQ" && y<2005) || (m=="HEQ" && y<2013) || (m=="FASTQX" && old) ||
       (m=="OGTT" && (y<2005 || y>2015))) { f <- NA_character_ }
  else f <- get_cdc(y,m,optional=m%in%c("HEPC","HEPBD","HEQ"))
  raw <- if(is.na(f)) NULL else read_xpt(f)
  if(!is.null(raw)) {
   stopifnot(!anyNA(raw$SEQN),!anyDuplicated(raw$SEQN))
   record_file("NHANES",y,f,"",raw)
   fields(raw,"NHANES",y,m,modules[[m]])
   if(is.null(d)) d <- data.table(id=num(raw$SEQN),year=y)
   stopifnot(all(raw$SEQN%in%d$id))
  }
  for(n in names(modules[[m]])) {
   d[[n]] <- if(is.null(raw)) rep(NA_real_,nrow(d)) else val(raw,modules[[m]][[n]])[match(d$id,raw$SEQN)]
  }
 }
 d[, let(sbp=meanbp(d,paste0("s",1:4)),dbp=meanbp(d,paste0("b",1:4)),
    fast_hour=prefer(rng(fast_hours,0,48)+rng(fast_min,0,59)/60,
                   rng(glu_fast_hr,0,48)+rng(glu_fast_min,0,59)/60))]
 d[, fast_ok:=if(old) wt_fast>0 else between(fast_hour,8,24,incbounds=TRUE)]
 d[, Smoke:=fcase(sm_life==2 & (is.na(smnow)|smnow==3),"Never",
                  sm_life==1 & smnow==1,"Daily",sm_life==1 & smnow==2,"SomeDays",
                  sm_life==1 & smnow==3,"Former",default="Unknown")]
 d[, twfc:=fifelse(Smoke=="Never",0,fifelse(Smoke=="Daily",5-pmin(valid(twfc_raw,1:if(y<=2011)4 else 7),4),NA_real_))]
 d[, let(ethnicity=fcase(race==3,0,race%in%c(1,2,4,5),1,default=NA_real_),
         asian=fcase(race3==6,1,race3%in%1:4,0,race%in%1:4,0,default=NA_real_),
         education=fcase(edu==5,1,edu%in%1:4,0,default=NA_real_),
         ses=-rng(pir,0,5), cp=prefer(rng(cpd,1,95),rng(cpd_now,1,95)),
         duration=rng(age-rng(start,1,80),0,85), sleep_week=rng(sleep_week,1,16),sleep_weekend=rng(sleep_weekend,1,16))]
 d[, let(sleep=sleep_week, sleep_type=if(y<2005)"Not collected" else if(y<2015)"Reported weekday/workday usual night" else "Derived weekday/workday sleep interval",
         sleep_available=y>=2005)]
 d[, frequency:=if(y>=2017) c(0,365,312,182,104,52,30,12,9,4.5,1.5)[valid(al_freq,0:10)+1] else
                 ifelse(al_count%in%0,0,rng(al_count,1,365)*c(52,12,1)[valid(al_unit,1:3)])]
 d[frequency>366,frequency:=NA_real_]
 d[, alc:=if(y>=2017) fcase(al_ever==2,1,al_ever==1 & al_freq==0,2,al_ever==1 & al_freq%in%1:10,3,default=NA_real_) else
      fcase(frequency>0,3,frequency==0 & (al_ever%in%1 | al_12yr%in%1),2,
            al_ever==2 & !(al_12yr%in%1),1,default=NA_real_)]
 d[, alc_g_week:=fcase((y>=2017 & al_ever==2)|frequency==0,0,
                      frequency>0,frequency*rng(al_qty,1,90)*14/52,default=NA_real_)]
 d[, let(dm_known=fcase(dm_dx==1,1L,dm_dx%in%2:3,0L,default=NA_integer_),
  dm_rx=fcase(dm_ins%in%1|dm_pill%in%1,1L,
    (dm_dx%in%2:3 & is.na(dm_ins) & is.na(dm_pill))|(dm_ins%in%2 & dm_pill%in%2),0L,default=NA_integer_),
  bp_rx=prefer(yn(bp_med),ifelse(bp_dx%in%2|bp_advice%in%2,0L,NA_integer_)),
  lip_rx=prefer(yn(lip_med),ifelse(lip_advice%in%2,0L,NA_integer_)),
  hbv01=yn(hbv),hcv_ab01=yn(hcv_antibody),hcv_rna01=yn(hcv_rna))]
 if(y>=2007){
  d[, pa_met:=8*(activity_domain(pa1,pa2,pa3)+activity_domain(pa10,pa11,pa12))+
     4*(activity_domain(pa4,pa5,pa6)+activity_domain(pa7,pa8,pa9)+activity_domain(pa13,pa14,pa15))]
 } else {
  f <- get_cdc(y,"PAQIAF")
  raw <- read_xpt(f); record_file("NHANES",y,f,"",raw)
  map <- c(times="PADTIMES",minutes="PADDURAT",met="PADMETS")
  fields(raw,"NHANES",y,"PAQIAF",map)
  leisure <- data.table(id=num(raw$SEQN),times=val(raw,map[1]),min=val(raw,map[2]),met=val(raw,map[3]))
  leisure <- leisure[,.(leisure_met=sum(rng(times,1,300)*rng(min,10,960)*rng(met,1,25))*7/30),by=id]
  d[, leisure_met:=leisure$leisure_met[match(id,leisure$id)]]
  d[is.na(leisure_met) & vig_old%in%2 & mod_old%in%2,leisure_met:=0]
  d[, pa_met:=leisure_met+
      fifelse(commute_old%in%2,0,ifelse(commute_old%in%1,rng(commute_days_old,1,300)*c(7,1,7/30)[valid(commute_unit_old,1:3)]*rng(commute_min_old,10,960)*4,NA_real_))+
      fifelse(home%in%2,0,ifelse(home%in%1,rng(home_n,1,300)*rng(home_min,10,960)*4*7/30,NA_real_))]
 }
 d[, pa_type:=if(y<2007)"30-day recall, leisure + travel + home proxy" else "GPAQ all domains"]
 d[, diet_available:=FALSE]
 d[, Country:="NHANES"]
 d
}
kr_raw <- function(y) {
 r <- get_kr(y,"ALL")
 stopifnot(!anyNA(r$id),!anyDuplicated(r$id),all(r$year==y))
 map <- c(age="age",sex="sex",edu="edu",edu_level="educ",edu_completion="graduat",
  income="ho_incm",strata="kstrata",sm_life="bs1_1",smnow="bs3_1",cpd="bs3_2",smoke_days="bs3_3",
  start="bs2_1",twfc_raw="bs5_4",vape="bs12_2",heated="bs12_47",
  bmi="he_bmi",waist="he_wc",height="he_ht",body_weight="he_wt",sbp="he_sbp",dbp="he_dbp",
  alt="he_alt",ast="he_ast",tg="he_tg",hdl="he_hdl_st2",glu="he_glu",hba1c="he_hba1c",fast_hour="he_fst",
  dm_dx="de1_dg",dm_ins="de1_31",dm_pill="de1_32",dm_official=if(y==2016)"he_dm" else "he_dm_hba1c",
  bp_dx="di1_dg",bp_med="di1_2",chol_dx="di2_dg",lip_med="di2_2",
  hbv="he_hepab",hcv_antibody="he_hepac",hbv_dx="dk8_dg",hcv_dx="dk9_dg",liver_history="dk4_dg",
  al_ever="bd1",al_freq="bd1_11",al_qty="bd2_1",al_qty_exact="bd2_14",
  wt_diet="wt_tot",wt_ntr="wt_ntr",mec="wt_itvex",sleep_week_report="bp16_1",sleep_weekend_report="bp16_2",
  kcal="n_en",setNames(paste0("bp16_",c(11:14,21:24)),paste0("sleep_clock",1:8)),
  setNames(paste0("be3_",c(71:74,81:84,91:94,75:78,85:88)),paste0("pa",1:20)))
 fields(r,"KNHANES",y,"ALL",c(map,id="id",psu="psu"))
 d <- as.data.table(setNames(lapply(map,function(v)val(r,v)),names(map)))
 d[, let(id=trimws(as.character(r$id)),year=y,psu=trimws(as.character(r$psu)),Country="KNHANES")]
 stopifnot(all(nzchar(d$id)),all(is.finite(d$year)))
 d[, Smoke:=fcase(sm_life==3 & (is.na(smnow)|smnow%in%c(3,8)),"Never",
         sm_life%in%1:2 & smnow==1,"Daily",sm_life%in%1:2 & smnow==2,"SomeDays",
         sm_life%in%1:2 & smnow==3,"Former",default="Unknown")]
 d[, twfc:=fifelse(Smoke=="Never",0,fifelse(Smoke=="Daily",5-valid(twfc_raw,1:4),NA_real_))]
 d[, let(ethnicity=NA_real_,asian=1,education=fcase(edu==4,1,edu%in%1:3,0,default=NA_real_),
  ses=5-valid(income,1:4),cp=rng(cpd,1,95),duration=rng(age-rng(start,1,80),0,85),
  sleep_available=TRUE,fast_ok=between(fast_hour,8,24),
  alc=fcase(al_ever==1,1,al_ever==2&al_freq==1,2,al_ever==2&al_freq%in%2:6,3,default=NA_real_),
  frequency=fcase(al_ever==1|al_freq==1,0,al_freq%in%2:6,c(0,6,12,36,130,208)[valid(al_freq,1:6)],default=NA_real_))]
 clockdiff <- function(h1,m1,h2,m2) ((rng(h2,0,24)*60+rng(m2,0,59))-(rng(h1,0,24)*60+rng(m1,0,59)))%%1440/60
 d[, let(sleep_week=if(y==2016) rng(clockdiff(sleep_clock1,sleep_clock2,sleep_clock3,sleep_clock4),1,16) else rng(sleep_week_report,1,16),
   sleep_weekend=if(y==2016) rng(clockdiff(sleep_clock5,sleep_clock6,sleep_clock7,sleep_clock8),1,16) else rng(sleep_weekend_report,1,16),
   sleep_type=if(y==2016)"Derived weekday/weekend sleep interval" else "Reported hours on weekdays and weekends")]
 d[, sleep:=(5*sleep_week+2*sleep_weekend)/7]
 mins <- function(h,m) rng(h,0,16)*60+rng(m,0,59)
 d[, pa_met:=8*(activity_domain(pa1,pa2,mins(pa3,pa4))+activity_domain(pa13,pa14,mins(pa15,pa16)))+
   4*(activity_domain(pa5,pa6,mins(pa7,pa8))+activity_domain(pa9,pa10,mins(pa11,pa12))+
   activity_domain(pa17,pa18,mins(pa19,pa20)))]
 d[, let(pa_type="GPAQ all domains",diet_available=TRUE,
   alt_original=alt,ast_original=ast,tg_original=tg,hba1c_original=hba1c,
   dm_known=valid(dm_dx,0:1),
   dm_rx=any3(fcase(dm_ins==1,1L,dm_ins==0|(dm_ins==8&dm_dx==0),0L,default=NA_integer_),
              fcase(dm_pill==1,1L,dm_pill==0|(dm_pill==8&dm_dx==0),0L,default=NA_integer_)),
   bp_rx=fcase(bp_med%in%1:4,1L,bp_med==5|(bp_med==8&bp_dx==0),0L,default=NA_integer_),
   lip_rx=fcase(lip_med%in%1:4,1L,lip_med==5|(lip_med==8&chol_dx==0),0L,default=NA_integer_),
   hbv01=valid(hbv,0:1),hcv_ab01=valid(hcv_antibody,0:1))]
 if(y==2022) d[, let(ast=1.057*ast+1.849,alt=1.091*alt-0.6364,hba1c=1.034*hba1c-0.0448)]
 if(y<=2019) d[, tg:=0.99*tg+11.94]
 d
}
