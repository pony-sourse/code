# Report pre-imputation missingness using the archived study rules.
epi_path <- input_files[["ukb_raw"]]
ipaq_missing_code <- 4
sheet_names<-readxl::excel_sheets(epi_path)
ds<-setNames(lapply(sheet_names,function(s)as.data.table(readxl::read_excel(epi_path,sheet=s,guess_max=300000,.name_repair='unique'))),sheet_names)
pros_names<-names(ds)[vapply(ds,function(d)'MASLD.T'%in%names(d),logical(1))]
cross_names<-setdiff(names(ds)[vapply(ds,function(d)all(c('eid','TWFC','MASLD')%in%names(d)),logical(1))],pros_names)
if(length(pros_names)!=1L||length(cross_names)!=1L)stop('Population mapping ambiguous; inspect inventory. No population assumed.')
pr<-ds[[pros_names]]; cs<-ds[[cross_names]]
subset_n<-sum(pr$eid%in%cs$eid)
baseline_negative_match<-setequal(pr$eid,cs$eid[!is.na(cs$MASLD)&cs$MASLD==0])
if(!baseline_negative_match)stop('Cohort assignment requires review: prospective ID set differs from baseline-negative subset')
stopifnot(all(cs$TWFC%in%0:3),all(pr$TWFC%in%0:3))
pops<-list('Cross-sectional'=cs,'Prospective'=pr,'Cross-sectional current smokers'=cs[TWFC%in%1:3],'Prospective current smokers'=pr[TWFC%in%1:3])
allvars<-unique(unlist(lapply(ds,names)))
stored_missing<-function(x){if(is.character(x))is.na(x)|trimws(x)=='' else is.na(x)}
special_missing<-function(x){if(!is.character(x))return(rep(FALSE,length(x)));tolower(trimws(x))%in%c('do not know','prefer not to answer','refused','refuse to answer','dont know','not reported','na','n/a','nan','null')}
get_masks<-function(d,v){
 x<-d[[v]]; sm<-stored_missing(x); sp<-!sm&special_missing(x)
 catmiss<-rep(FALSE,nrow(d));if(v=='IPAQ.activity.group')catmiss<-!sm&x==ipaq_missing_code
 structural<-rep(FALSE,nrow(d));if(v=='pack.year')structural<-sm&!is.na(d$TWFC)&d$TWFC==0
 # Numeric negative values are never automatically recoded.
 list(raw=sm,special=sp,category=catmiss,structural=structural,missing=(sm|sp|catmiss)&!structural)
}
detail<-rbindlist(lapply(names(pops),function(p){d<-pops[[p]];rbindlist(lapply(allvars,function(v){
 if(!v%in%names(d))return(data.table(Population=p,Variable=v,Total_N=nrow(d),Status='Variable not found'))
 a<-get_masks(d,v); n<-nrow(d)
 data.table(Population=p,Variable=v,Total_N=n,Stored_NA_blank_n=sum(a$raw),Special_response_n=sum(a$special),Missing_category_n=sum(a$category),Structural_NA_n=sum(a$structural),Missing_n=sum(a$missing),Missing_pct=100*sum(a$missing)/n,Observed_n=sum(!(a$missing|a$structural)),Nonmissing_including_structural_n=sum(!a$missing),NaN_n=if(is.numeric(d[[v]]))sum(is.nan(d[[v]]))else 0L,Inf_n=if(is.numeric(d[[v]]))sum(is.infinite(d[[v]]))else 0L,Status='Available')
 }),fill=TRUE)}),fill=TRUE)
stopifnot(all(detail[Status=='Available',Missing_n+Observed_n+Structural_NA_n==Total_N]))
detail[,Display:=ifelse(Status=='Available',sprintf('%s (%.2f%%)',format(Missing_n,big.mark=',',trim=TRUE),Missing_pct),'Variable not found')]
s1<-dcast(detail,Variable~Population,value.var='Display')
setcolorder(s1,c('Variable',names(pops)))
fwrite(s1, file.path(figure_out, "Supplementary_Table_7_missingness.csv"))
