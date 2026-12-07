suppressPackageStartupMessages({library(readxl);library(data.table);library(survival);library(openxlsx);library(jsonlite);library(numDeriv)})

out <- Sys.getenv("NHB_UKB_OUTPUT")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input<-Sys.getenv('UKB_PIF_WORKBOOK')
aliases<-list(eid='eid',Sex='Sex',Sleep=c('Sleep.duration','Sleep'),Alcohol=c('Alcohol.drinker.status','Alcohol'),Ethnic=c('Ethnic.background','Ethnic'),BMI='BMI',Age=c('Age.at.recruitment','Age'),IPAQ=c('IPAQ.activity.group','IPAQ'),Townsend=c('Townsend.deprivation.index','Townsend'),Education='Education',Pack=c('pack.year','pack'),Diet=c('Healthy.Diet.Score','diet.score'),TWFC='TWFC',Outcome='MASLD',Time='MASLD.T',Pheno='phenoage_accel')
factorlevels<-list(Sex=c('1','2'),Alcohol=c('1','2','3'),Ethnic=c('0','1'),IPAQ=c('1','2','3','4'),Education=c('0','1'))
coding<-data.table(variable=c('Sex','Alcohol','Ethnic','IPAQ','Education','TWFC','Pheno'),coding=c('1 Male; 2 Female','1 Never; 2 Previous; 3 Current','0 White; 1 Non-white','1 Low; 2 Moderate; 3 High; 4 Not Reported','0 College or above; 1 Below college','0 Non-smokers; 1 >15 min; 2 5-15 min; 3 <5 min','Read saved phenoage_accel; <=0 younger, >0 older; NA excluded'),evidence='Explicit user-supplied historical scripts; original field recoding not independently recovered')
ds<-list();inventory<-list();mapping<-list();columns<-list()
for(sh in excel_sheets(input)){
 cat('Read sheet:',sh,'\n');flush.console()
 d<-as.data.table(read_excel(input,sheet=sh,guess_max=10000))
 mp<-rbindlist(lapply(names(aliases),function(v){cl<-intersect(aliases[[v]],names(d));data.table(sheet=sh,variable=v,column=if(length(cl)==1)cl else NA_character_,status=if(length(cl)==1)'Mapped'else'Absent or ambiguous')}));mapping[[sh]]<-mp
 stopifnot(all(mp[!variable%in%'Time',status]=='Mapped'))
 z<-data.table(eid=as.character(d$eid))
 for(v in setdiff(names(aliases),'eid')){cl<-mp[variable==v,column];if(!is.na(cl))z[[v]]<-suppressWarnings(as.numeric(as.character(d[[cl]])))}
 for(v in names(factorlevels)){if(any(!is.na(z[[v]])&!as.character(z[[v]])%in%factorlevels[[v]]))stop('Unexpected category code:',sh,v);z[[v]]<-factor(as.character(z[[v]]),levels=factorlevels[[v]])}
 stopifnot(all(z$Outcome%in%0:1),all(z$TWFC%in%0:3))
 impcols<-grep('^\\.imp$|^imp_id$|^imputation$',names(d),ignore.case=TRUE,value=TRUE)
 inventory[[sh]]<-data.table(sheet=sh,rows=nrow(d),cols=ncol(d),unique_eid=uniqueN(z$eid),duplicate_eid=sum(duplicated(z$eid)),missing_eid=sum(is.na(z$eid)),imputation_columns=paste(impcols,collapse=';'),columns=paste(names(d),collapse='; '))
 columns[[sh]]<-rbindlist(lapply(names(d),function(v){x<-d[[v]];data.table(sheet=sh,column=v,type=class(x)[1],n=nrow(d),missing=sum(is.na(x)),unique=uniqueN(x),values=if(uniqueN(x)<=40)paste(sort(unique(x)),collapse='; ')else paste(range(x,na.rm=TRUE),collapse=' .. '))}))
 if(anyDuplicated(z$eid)||anyNA(z$eid)||length(impcols))stop('Repeated/missing eid or imputation copies require separate handling before analysis')
 ds[[sh]]<-z
}
inventory<-rbindlist(inventory);columns<-rbindlist(columns);mapping<-rbindlist(mapping)
pidx<-which(vapply(ds,function(x)'Time'%in%names(x),logical(1)));cidx<-which(!vapply(ds,function(x)'Time'%in%names(x),logical(1)))
if(length(pidx)!=1||length(cidx)!=1)stop('Ambiguous population roles')
cs<-ds[[cidx]];pr<-ds[[pidx]];prbase<-cs$Outcome[match(pr$eid,cs$eid)]
sameids<-setequal(cs[Outcome==0,eid],pr$eid)
cohorts<-data.table(cohort=c('Cross-sectional','Prospective'),sheet=c(names(ds)[cidx],names(ds)[pidx]),n=c(nrow(cs),nrow(pr)),smokers=c(sum(cs$TWFC%in%1:3),sum(pr$TWFC%in%1:3)),outcomes=c(sum(cs$Outcome),sum(pr$Outcome)),baseline_positive_in_prospective=c(NA,sum(prbase==1,na.rm=TRUE)),baseline_unmatched=c(NA,sum(is.na(prbase))),id_sets_equal=c(sameids,sameids),nonpositive_time=c(NA,sum(pr$Time<=0|is.na(pr$Time))))
print(cohorts)
if(!sameids||any(prbase!=0)||any(pr$Time<=0))stop('Cohort eligibility/time audit failed; no silent filtering')
basecov<-c('Age','Sex','Sleep','Alcohol','Ethnic','BMI','Townsend','IPAQ','Diet','Education')
levels_joint<-c('00','01','10','11')
group_labels<-function(mod)if(mod=='Pack')c('Long TWFC + pack-years <20','Long TWFC + pack-years >=20','Short TWFC + pack-years <20','Short TWFC + pack-years >=20')else c('Long TWFC + Biologically younger','Long TWFC + Biologically older','Short TWFC + Biologically younger','Short TWFC + Biologically older')
prep<-function(d,mod,variant='Historical'){
 x<-copy(d[TWFC%in%1:3]);x[,Short:=as.integer(TWFC%in%2:3)]
 x[,Modifier:=if(mod=='Pack')as.integer(Pack>=20)else ifelse(is.na(Pheno),NA_integer_,as.integer(Pheno>0))]
 x[,Joint:=factor(ifelse(is.na(Modifier),NA_character_,paste0(Short,Modifier)),levels=levels_joint)]
 cov<-c(basecov,if(mod=='Pack'&&variant=='Historical')'Pheno'else if(mod=='Pheno')'Pack')
 needed<-c('Outcome','Joint',cov,if('Time'%in%names(x))'Time')
 ok<-complete.cases(x[,..needed]);excluded<-x[!ok,.(eid,missing_variables=vapply(which(!ok),function(i)paste(needed[vapply(needed,function(v)is.na(x[[v]][i]),logical(1))],collapse='; '),character(1)))]
 list(data=x[ok],cov=cov,before=nrow(x),excluded=excluded,pheno_missing=sum(is.na(x$Pheno)),pheno_zero=sum(x$Pheno==0,na.rm=TRUE))
}
interaction <- list()
effects<-list();adds<-list();counts<-list();models<-list();diag<-list();phchecks<-list();covariances<-list();fitlist<-list();exclusions<-list();warninglog<-list()
for(co in c('cs','pr'))for(mod in c('Pack','Pheno'))for(variant in if(mod=='Pack')c('Historical','NoPhenoSensitivity')else'Historical'){
 key<-paste(co,mod,variant,sep='_');d<-if(co=='cs')cs else pr;p<-prep(d,mod,variant);x<-p$data
 cat('Fit',key,'N=',nrow(x),'events=',sum(x$Outcome),'\n');flush.console()
 form<-as.formula(paste(if(co=='cs')'Outcome'else'Surv(Time, Outcome)','~',paste(c('Joint',p$cov),collapse=' + ')))
 warnings<-character()
 fit<-withCallingHandlers(if(co=='cs')glm(form,data=x,family=binomial(),control=glm.control(maxit=100))else coxph(form,data=x,ties='efron',x=TRUE,y=TRUE,model=TRUE,singular.ok=FALSE),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 stopifnot(!anyNA(coef(fit)),all(is.finite(coef(fit))),all(diag(vcov(fit))>0),if(co=='cs')fit$converged else TRUE)
 b<-coef(fit);se<-sqrt(diag(vcov(fit)));labs<-group_labels(mod)
 for(k in seq_along(levels_joint)){g<-levels_joint[k];term<-paste0('Joint',g);ref<-g=='00';B<-if(ref)0 else b[term];S<-if(ref)0 else se[term];pv<-if(ref)NA_real_ else 2*pnorm(-abs(B/S))
  effects[[length(effects)+1]]<-data.table(model=key,cohort=co,modifier=mod,variant=variant,group=g,label=labs[k],n=sum(x$Joint==g),events=sum(x$Outcome[x$Joint==g]),event_proportion=mean(x$Outcome[x$Joint==g]),measure=if(co=='cs')'OR'else'HR',beta=unname(B),se=unname(S),estimate=exp(unname(B)),lower=exp(unname(B-qnorm(.975)*S)),upper=exp(unname(B+qnorm(.975)*S)),p=pv,reference=ref)
 }
 ad<-additive(fit);ad[,`:=`(model=key,cohort=co,modifier=mod,variant=variant,scale=if(co=='cs')'OR-based approximation'else'HR-based approximation',n=nrow(x),events=sum(x$Outcome))];adds[[key]]<-ad
 # Same sample, binary interaction parametrization must reproduce four-category coefficients.
 form2<-as.formula(paste(if(co=='cs')'Outcome'else'Surv(Time, Outcome)','~',paste(c('Short*Modifier',p$cov),collapse=' + ')))
 fit2<-if(co=='cs')glm(form2,data=x,family=binomial(),control=glm.control(maxit=100))else coxph(form2,data=x,ties='efron',singular.ok=FALSE)
 c2<-coef(fit2);transform_beta<-c(c2['Modifier'],c2['Short'],c2['Short']+c2['Modifier']+c2['Short:Modifier']);param_error<-max(abs(unname(b[paste0('Joint',c('01','10','11'))])-unname(transform_beta)))
 stopifnot(param_error<1e-6)
 term <- "Short:Modifier"
 interaction_se <- sqrt(vcov(fit2)[term,term])
 interaction[[key]] <- data.table(model=key,N=nrow(x),Events=sum(x$Outcome),
   Beta=unname(c2[term]),SE=interaction_se,P=2*pnorm(-abs(c2[term]/interaction_se)))
 models[[key]]<-data.table(model=key,cohort=co,modifier=mod,variant=variant,smokers_before=p$before,n=nrow(x),excluded=p$before-nrow(x),events=sum(x$Outcome),missing_pheno=p$pheno_missing,zero_pheno=p$pheno_zero,formula=paste(deparse(form),collapse=' '),ties=if(co=='pr')'efron'else'NA',warning=paste(warnings,collapse='; '),parameterization_max_error=param_error,primary=variant=='Historical')
 if(co=='pr'){zph<-cox.zph(fit,transform='km',terms=TRUE,singledf=FALSE);phchecks[[key]]<-as.data.table(zph$table,keep.rownames='term')[,model:=key]}
 V<-as.data.table(as.table(vcov(fit)));setnames(V,c('term1','term2','covariance'));V[,model:=key];covariances[[key]]<-V
 cf<-data.table(model=key,term=names(b),beta=as.numeric(b),se=as.numeric(se),p=2*pnorm(-abs(b/se)));diag[[key]]<-cf

}
effects<-rbindlist(effects);adds<-rbindlist(adds);models<-rbindlist(models);phchecks<-rbindlist(phchecks);covariances<-rbindlist(covariances);coefficients<-rbindlist(diag)

write.csv(effects,file.path(out,"joint_effects.csv"),row.names=FALSE)
write.csv(adds,file.path(out,"joint_additive.csv"),row.names=FALSE)
write.csv(models,file.path(out,"joint_models.csv"),row.names=FALSE)
write.csv(phchecks,file.path(out,"joint_PH.csv"),row.names=FALSE)
fwrite(rbindlist(interaction),file.path(out,"joint_interaction.csv"))
