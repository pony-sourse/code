# Figure 4 models using the archived hepatic-fat score and adjustment for array and PC1–PC10.
if(.Platform$OS.type=='windows')Sys.setlocale('LC_CTYPE','Chinese (Simplified)_China.utf8')
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(data.table);library(readxl);library(survival);library(jsonlite);library(numDeriv)})
out <- Sys.getenv('NHB_UKB_OUTPUT')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sink(file.path(out,'Analysis_Run_Log.txt'),split=TRUE)
cat('FIGURE 4 GENETIC ADJUSTMENT\n',format(Sys.time()),'\n',R.version.string,'\n')
input<-Sys.getenv('UKB_PIF_WORKBOOK')
input_md5<-unname(tools::md5sum(input));cat('Input MD5:',input_md5,'\n')
aliases<-list(eid='eid',Sex='Sex',Sleep=c('Sleep.duration','Sleep'),Alcohol=c('Alcohol.drinker.status','Alcohol'),Ethnic=c('Ethnic.background','Ethnic'),BMI='BMI',Age=c('Age.at.recruitment','Age'),IPAQ=c('IPAQ.activity.group','IPAQ'),Townsend=c('Townsend.deprivation.index','Townsend'),Education='Education',Pack=c('pack.year','pack'),Diet=c('Healthy.Diet.Score','diet.score'),TWFC='TWFC',Outcome='MASLD',Time='MASLD.T',PRS='PRS',StoredPRS='PRS.Median')
levels_cov<-list(Sex=c('1','2'),Alcohol=c('1','2','3'),Ethnic=c('0','1'),IPAQ=c('1','2','3','4'),Education=c('0','1'))
ds<-list()
for(sh in excel_sheets(input)){
 cat('Read',sh,'\n');flush.console()
 d<-as.data.table(read_excel(input,sheet=sh,guess_max=10000))
 mp<-rbindlist(lapply(names(aliases),function(v){nm<-intersect(aliases[[v]],names(d));data.table(sheet=sh,variable=v,source_column=if(length(nm)==1)nm else NA_character_,status=if(length(nm)==1)'Mapped'else'Unavailable')}))
 stopifnot(all(mp[variable!='Time',status]=='Mapped'))
 z<-data.table(eid=as.character(d$eid))
 for(v in setdiff(names(aliases),'eid')){nm<-mp[variable==v,source_column];if(!is.na(nm))z[[v]]<-suppressWarnings(as.numeric(as.character(d[[nm]])))}
 for(v in names(levels_cov)){stopifnot(all(is.na(z[[v]])|as.character(z[[v]])%in%levels_cov[[v]]));set(z,j=v,value=factor(as.character(z[[v]]),levels=levels_cov[[v]]))}
 imp<-grep('^\\.imp$|^imp_id$|^imputation$',names(d),ignore.case=TRUE,value=TRUE)
 stopifnot(!anyDuplicated(z$eid),!anyNA(z$eid),!length(imp),all(z$Outcome%in%0:1),all(z$TWFC%in%0:3),all(is.na(z$StoredPRS)|z$StoredPRS%in%1:2))
 ds[[sh]]<-z
}
pi<-which(vapply(ds,function(d)'Time'%in%names(d),logical(1)));ci<-which(!vapply(ds,function(d)'Time'%in%names(d),logical(1)))
stopifnot(length(pi)==1,length(ci)==1)
cs<-ds[[ci]];pr<-ds[[pi]]
stopifnot(setequal(cs[Outcome==0,eid],pr$eid),all(cs$Outcome[match(pr$eid,cs$eid)]==0))
cohorts<-rbindlist(lapply(c('cs','pr'),function(co){d<-get(co);valid<-is.finite(d$PRS)&d$StoredPRS%in%1:2;data.table(cohort=co,n=nrow(d),events=sum(d$Outcome),noncases=sum(d$Outcome==0),PRS_valid=sum(valid),PRS_missing=sum(!valid),PRS_cases_events=sum(d$Outcome[valid]),PRS_smokers=sum(valid&d$TWFC>0),invalid_followup=if(co=='pr')sum(!is.finite(d$Time)|d$Time<=0)else NA_integer_)}))
print(cohorts)
prs_ids_equal<-setequal(cs[Outcome==0&is.finite(PRS)&StoredPRS%in%1:2,eid],pr[is.finite(PRS)&StoredPRS%in%1:2,eid])
stopifnot(prs_ids_equal,all(cohorts$PRS_cases_events<=cohorts$events))
basecov<-c('Age','Sex','Sleep','Alcohol','Ethnic','BMI','Townsend','IPAQ','Diet','Education','Pack')
g8<-c('L_NS','L_GT15','L_5_15','L_LT5','H_NS','H_GT15','H_5_15','H_LT5')
labels8<-c('Low PRS + Non-smokers','Low PRS + >15 min','Low PRS + 5-15 min','Low PRS + <5 min','High PRS + Non-smokers','High PRS + >15 min','High PRS + 5-15 min','High PRS + <5 min')
g4<-c('00','10','01','11')
labels4<-c('Low PRS + Long TWFC','High PRS + Long TWFC','Low PRS + Short TWFC','High PRS + Short TWFC')
prep<-function(d,smokers=FALSE){
 x<-copy(d[is.finite(PRS)&StoredPRS%in%1:2])
 # Pack-years is structurally inapplicable to the non-smoking reference group.
 # Historical model parameterization sets these entries to zero; do not impute smoker values.
 x[TWFC==0&is.na(Pack),Pack:=0]
 if(smokers)x<-x[TWFC>0]
 x[,`:=`(High=as.integer(StoredPRS==2),TWFCcat=factor(TWFC,levels=0:3),Short=as.integer(TWFC%in%2:3))]
 x[,Joint8:=factor(paste0(ifelse(High==0,'L_','H_'),c('NS','GT15','5_15','LT5')[TWFC+1]),levels=g8)]
 x[,Joint4:=factor(paste0(High,Short),levels=g4)]
 needed<-c('Outcome','Joint8',basecov,if('Time'%in%names(x))'Time')
 ok<-complete.cases(x[,..needed]);if('Time'%in%names(x))ok<-ok&is.finite(x$Time)&x$Time>0
 list(data=x[ok],eligible=nrow(x),excluded=sum(!ok))
}
fitfun<-function(x,co,terms){
 f<-as.formula(paste(if(co=='cs')'Outcome'else'Surv(Time,Outcome)','~',paste(terms,collapse=' + ')))
 w<-character()
 fit<-withCallingHandlers(if(co=='cs')glm(f,data=x,family=binomial(),control=glm.control(maxit=100))else coxph(f,data=x,ties='efron',x=TRUE,y=TRUE,model=TRUE,singular.ok=FALSE),warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')})
 stopifnot(all(is.finite(coef(fit))),all(diag(vcov(fit))>0),if(co=='cs')fit$converged else TRUE)
 attr(fit,'captured_warnings')<-w;fit
}
contrast_rows<-function(fit,x,co,scope,key,joint,groups,labels){
 b<-coef(fit);v<-vcov(fit);se<-sqrt(diag(v));rr<-rbindlist(lapply(seq_along(groups),function(k){g<-groups[k];ref<-k==1;term<-paste0(joint,g);B<-if(ref)0 else unname(b[term]);S<-if(ref)0 else unname(se[term]);ii<-as.character(x[[joint]])==g;data.table(model=key,cohort=co,scope=scope,group=g,label=labels[k],n=sum(ii),events=sum(x$Outcome[ii]),noncases=sum(ii)-sum(x$Outcome[ii]),PRS_mean=mean(x$PRS[ii]),PRS_median=median(x$PRS[ii]),TWFC_codes=paste(sort(unique(x$TWFC[ii])),collapse=';'),measure=if(co=='cs')'OR'else'HR',beta=B,se=S,estimate=exp(B),lower=exp(B-qnorm(.975)*S),upper=exp(B+qnorm(.975)*S),p=if(ref)NA_real_ else 2*pnorm(-abs(B/S)),reference=ref)}))
 rr
}

# Source columns are mapped by eid. Ten repeated PC headers were explicitly confirmed by user.
pcpath<-Sys.getenv('UKB_NHB_GENETICS')
pc_md5<-unname(tools::md5sum(pcpath));pc<-fread(pcpath,check.names=FALSE,showProgress=FALSE)
pc_headers<-names(pc);stopifnot(ncol(pc)==12,grepl('eid|participant|id',pc_headers[1],ignore.case=TRUE),grepl('batch|22000',pc_headers[2],ignore.case=TRUE),all(grepl('Genetic principal components|22009|PC',pc_headers[3:12],ignore.case=TRUE)))
setnames(pc,c('eid','Genotype_Batch',paste0('PC',1:10)));pc[,eid:=as.character(eid)]
duplicate_genetic<-pc[,.(rows=.N),by=eid][rows>1]
stopifnot(!anyNA(pc$eid),!nrow(duplicate_genetic))
dictionary<-data.table(code=c(-11:-1,1:95,1000,2000),meaning=c(paste0('UKBiLEVEAX_b',11:1),sprintf('Batch_b%03d',1:95),'BiLEVE parent','Axiom parent'),parent=c(rep(1000,11),rep(2000,95),NA,NA),Genotyping_Array=c(rep('UK BiLEVE Axiom',11),rep('UK Biobank Axiom',95),'UK BiLEVE Axiom','UK Biobank Axiom'),source='https://biobank.ndph.ox.ac.uk/ukb/coding.cgi?id=22000')
stopifnot(all(is.na(pc$Genotype_Batch)|pc$Genotype_Batch%in%dictionary$code))
pc[,Genotyping_Array:=factor(dictionary$Genotyping_Array[match(Genotype_Batch,dictionary$code)],levels=c('UK Biobank Axiom','UK BiLEVE Axiom'))]
pc_fields<-paste0('PC',1:10);genfields<-c(pc_fields,'Genotyping_Array')
pc_qa<-rbindlist(lapply(pc_fields,function(v){a<-pc[[v]];a<-a[is.finite(a)];data.table(variable=v,n=nrow(pc),observed=length(a),missing=nrow(pc)-length(a),mean=mean(a),sd=sd(a),min=min(a),p01=quantile(a,.01),median=median(a),p99=quantile(a,.99),max=max(a),unique=uniqueN(a),outside_6SD=sum(abs(a-mean(a))>6*sd(a)),action='Extreme values audited, not automatically excluded; PCs capture ancestry variation')}))
stopifnot(all(pc_qa$unique>1),all(pc_qa$sd>0))
matching<-list()
for(co in c('cs','pr')){
 d<-get(co);i<-match(d$eid,pc$eid)
 d[,Genetic_EID_Matched:=!is.na(i)]
 for(v in c('Genotype_Batch',genfields))d[[v]]<-pc[[v]][i]
 d[,Genetic_Complete:=Genetic_EID_Matched&complete.cases(d[,..genfields])&apply(as.matrix(d[,..pc_fields]),1,function(z)all(is.finite(z)))]
 valid<-is.finite(d$PRS)&d$StoredPRS%in%1:2
 matching[[co]]<-data.table(cohort=co,main_rows=nrow(d),main_unique_eid=uniqueN(d$eid),main_duplicate_eid=sum(duplicated(d$eid)),genetic_rows=nrow(pc),genetic_unique_eid=uniqueN(pc$eid),genetic_duplicate_eid=nrow(duplicate_genetic),eid_matched=sum(!is.na(i)),eid_unmatched=sum(is.na(i)),PRS_valid=sum(valid),PRS_missing=sum(!valid),PC_missing_any=sum(!complete.cases(d[,..pc_fields])),array_missing=sum(is.na(d$Genotyping_Array)),excluded_genetic_among_PRS=sum(valid&!d$Genetic_Complete),genetic_complete_PRS=sum(valid&d$Genetic_Complete),genetic_complete_PRS_events=sum(d$Outcome[valid&d$Genetic_Complete]))
 assign(co,d)
}
print(rbindlist(matching))
E<-list();M<-list();PH<-list();LRT<-list();AD<-list();TREND<-list();DIAG<-list();PH_PRS<-list();
stage <- 'B'
for(co in c('cs','pr'))for(scope in c('Joint8_All','Joint4_Smokers')){
 key<-paste(co,stage,scope,sep='_');pp<-prep(get(co),scope=='Joint4_Smokers');x<-pp$data
 x<-x[Genetic_Complete==TRUE]
 joint<-if(scope=='Joint8_All')'Joint8'else'Joint4';groups<-if(joint=='Joint8')g8 else g4;labs<-if(joint=='Joint8')labels8 else labels4
 arrays<-uniqueN(x$Genotyping_Array,na.rm=TRUE);extra<-c(pc_fields,if(arrays>1)'Genotyping_Array')
 stopifnot(all(table(x[[joint]])>0));cv<-c(basecov,extra)
 cat('FIT',key,'N',nrow(x),'events',sum(x$Outcome),'array levels',arrays,'\n');flush.console()
 fit<-fitfun(x,co,c(joint,cv))
 er<-contrast_rows(fit,x,co,scope,key,joint,groups,labs);er[,stage:=stage];E[[key]]<-er
 mm<-model.matrix(fit);mm2<-mm[,apply(mm,2,sd)>0,drop=FALSE];rank<-qr(mm2)$rank;ks<-kappa(scale(mm2),exact=FALSE)
 DIAG[[key]]<-data.table(model=key,stage=stage,cohort=co,scope=scope,n=nrow(x),events=sum(x$Outcome),n_coef=length(coef(fit)),rank=rank,columns_without_intercept=ncol(mm2),scaled_condition_number=ks,converged=if(co=='cs')fit$converged else TRUE,glm_iterations=if(co=='cs')fit$iter else NA_integer_,constant_columns=paste(colnames(mm)[apply(mm,2,sd)==0],collapse=';'),array_levels=arrays,array_in_formula='Genotyping_Array'%in%extra,warnings=paste(attr(fit,'captured_warnings'),collapse=';'))
 stopifnot(rank==ncol(mm2));rm(mm,mm2);gc()
 M[[key]]<-data.table(model=key,stage=stage,cohort=co,scope=scope,eligible=pp$eligible,n=nrow(x),events=sum(x$Outcome),excluded_total=pp$eligible-nrow(x),formula=paste(deparse(formula(fit)),collapse=' '),genetic_covariates=paste(extra,collapse=';'),array_handling=if(arrays>1)'Two-category factor, UK Biobank Axiom reference'else'One observed array level: omitted as constant; recorded',PRS_group='Original PRS.Median: 1 Low, 2 High; unchanged',ties=if(co=='pr')'Efron'else'NA')
 if(co=='pr'){
  ph<-cox.zph(fit,transform='km',terms=TRUE,singledf=FALSE);PH[[key]]<-as.data.table(ph$table,keep.rownames='term')[,`:=`(model=key,stage=stage,scope=scope)]
 }
 null<-fitfun(x,co,c(if(joint=='Joint8')c('High','TWFCcat')else c('High','Short'),cv))
 stopifnot(nobs(fit)==nobs(null),identical(rownames(model.frame(fit)),rownames(model.frame(null))))
 ss<-2*(as.numeric(logLik(fit))-as.numeric(logLik(null)));df<-attr(logLik(fit),'df')-attr(logLik(null),'df');stopifnot(df==if(joint=='Joint8')3 else 1,ss>=-1e-6)
 LRT[[key]]<-data.table(model=key,stage=stage,cohort=co,scope=scope,n=nrow(x),events=sum(x$Outcome),statistic=max(0,ss),df=df,p=pchisq(max(0,ss),df,lower.tail=FALSE),full_formula=paste(deparse(formula(fit)),collapse=' '),null_formula=paste(deparse(formula(null)),collapse=' '),identical_sample=TRUE)
 if(co=='pr')PH_PRS[[key]]<-as.data.table(cox.zph(null,transform='km',terms=TRUE,singledf=FALSE)$table,keep.rownames='term')[,model:=paste0(key,'_main_effects_PRS_check')]
 if(joint=='Joint4'){
  ts<-paste0('Joint4',c('10','01','11'));bb<-coef(fit)[ts];V<-vcov(fit)[ts,ts];ee<-exp(bb);R<-unname(ee[3]-ee[1]-ee[2]+1);A<-R/ee[3];gr<-c(-ee[1],-ee[2],ee[3]);ga<-c(-ee[1]/ee[3],-ee[2]/ee[3],1-A);sr<-sqrt(drop(t(gr)%*%V%*%gr));sa<-sqrt(drop(t(ga)%*%V%*%ga))
  num<-numDeriv::jacobian(function(b){e<-exp(b);r<-e[3]-e[1]-e[2]+1;c(r,r/e[3])},as.numeric(bb));err<-max(abs(num-rbind(gr,ga)));stopifnot(err<1e-6)
  AD[[key]]<-data.table(model=key,stage=stage,cohort=co,n=nrow(x),events=sum(x$Outcome),E10=unname(ee[1]),E01=unname(ee[2]),E11=unname(ee[3]),RERI=R,RERI_SE=sr,RERI_L=R-qnorm(.975)*sr,RERI_U=R+qnorm(.975)*sr,RERI_P=2*pnorm(-abs(R/sr)),AP=unname(A),AP_SE=sa,AP_L=unname(A-qnorm(.975)*sa),AP_U=unname(A+qnorm(.975)*sa),AP_P=unname(2*pnorm(-abs(A/sa))),gradient_error=err,method='Delta method using full coefficient covariance',scale=if(co=='cs')'OR-based approximate contrast'else'HR-based approximate contrast')
 }else for(high in 0:1){
  xx<-x[High==high];tt<-fitfun(xx,co,c('TWFC',cv));b<-coef(tt)['TWFC'];se<-sqrt(vcov(tt)['TWFC','TWFC']);TREND[[paste(key,high)]]<-data.table(model=key,stage=stage,cohort=co,PRS_group=if(high==0)'Low PRS'else'High PRS',n=nrow(xx),events=sum(xx$Outcome),beta=unname(b),se=se,p=unname(2*pnorm(-abs(b/se))),coding='TWFC ordinal score 0,1,2,3 including non-smokers; adjusted model separately within each original PRS group',formula=paste(deparse(formula(tt)),collapse=' '))
 }
 rm(fit,null,x);gc()
}
effects<-rbindlist(E);models<-rbindlist(M);ph_tests<-rbindlist(PH);multiplicative<-rbindlist(LRT);additive<-rbindlist(AD);trends<-rbindlist(TREND);diagnostics<-rbindlist(DIAG)
print(effects[stage=='B'&scope=='Joint8_All']);print(multiplicative[,.(model,n,events,df,p)]);print(additive);print(ph_tests[term=='GLOBAL'])
write_json(list(effects=effects,multiplicative=multiplicative,additive=additive,trends=trends,ph_tests=ph_tests,ph_prs=rbindlist(PH_PRS)),file.path(out,'Numerical_Results.json'),pretty=TRUE,digits=NA,na='null')
fwrite(effects,file.path(out,'prs_effects.csv'))
fwrite(models,file.path(out,'Model_Formulas.csv'));fwrite(diagnostics,file.path(out,'Model_Diagnostics.csv'))
stopifnot(identical(input_md5,unname(tools::md5sum(input))),identical(pc_md5,unname(tools::md5sum(pcpath))))
cat('PRIMARY GENETIC MODEL RUN COMPLETE\n');print(sessionInfo());writeLines(capture.output(sessionInfo()),file.path(out,'R_Session_Info.txt'));sink()
