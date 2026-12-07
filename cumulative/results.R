rd <- function(n)fread(file.path(tmp,paste0(n,".csv")))
wr <- function(d,n)fwrite(d,file.path(tmp,paste0(n,".csv")),bom=TRUE,na="")
fit <- rd("fitted_models")
ip <- rd("ipsw_result")
paired <- rd("ipsw_difference")
companions <- rd("a4_locked_companion")
boot <- rd("bootstrap_summary")
archive <- fread(require_file(cumulative$bh_reference))
locked <- archive[group %in% c("Archived409","Archived414"), .(id, p)]
stopifnot(nrow(locked) == 6L, !anyDuplicated(locked$id), all(is.finite(locked$p)))
sboot <- boot[,.(id=paste0(imputation,"_Boot_",model),group=imputation,model,
 analysis="Bootstrap",family="FLI sensitivity",unit="FLI units / point",N,m,beta,se,lo,hi,p,
 B,valid,failed,m_inner,df,fmi,within,between,total,relative_efficiency,
 mc_beta,mc_over_SE,bootstrap_SE_MC_approx)]
sboot[,formula:=fit$formula[match(paste0(group,"_",model),fit$id)]]
fit[,legacy_tag:=fcase(analysis=="Linear"&model!="M4",paste0("Spline_MI409_",model),
  analysis=="Fractional","Fractional_Both_RCS", analysis=="Component",paste0("Component_",model),
  default="Original_M4")]
ip[,legacy_tag:="IPSW_Both_RCS"];sboot[,legacy_tag:=paste0("Boot_",model)]
all <- rbindlist(list(fit,ip,sboot),fill=TRUE)
all[,endpoint:=fifelse(analysis=="Component",model,"FLI")]
stopifnot(!anyDuplicated(all$id), all(all$N == nrow(data409)), all(is.finite(all$p)))
# Maintain the 14-member A4R2 family exactly. Six out-of-scope historical tests retain their published raw P values.
# M4, M5 and B4 also carry the original A4 two-encoding BH result, calculated with the matching new Sum3 companion.
family_audit <- list()
for(g in c("m10","m50")){
 ii <- which(all$group==g & all$family=="FLI sensitivity")
 aa <- which(all$group==g & all$analysis=="Linear" & all$model%in%c("M4","M5","B4"))
 stopifnot(length(ii)==8L,length(aa)==3L)
 q14 <- p.adjust(c(all$p[ii],locked$p),"BH")
 set(all,i=ii,j="q",value=q14[seq_along(ii)])
 set(all,i=ii,j="family_n",value=14L)
 set(all,i=ii,j="family_label",value="A4R2 FLI sensitivity, 8 re-estimated and 6 historical")
 family_audit[[length(family_audit)+1L]] <- data.table(group=g,family="A4R2 FLI sensitivity",
   member=c(all$id[ii],locked$id),source=c(rep("re-estimated",8),rep("historical reference",6)),
   p=c(all$p[ii],locked$p),q=q14,family_n=14L)
 for(i in aa){
  match_i <- which(companions$group==g & companions$model==all$model[i])
  p_vals <- c(all$p[i],companions$p[match_i])
  qq <- p.adjust(p_vals,"BH")
  set(all,i=i,j="q_A4",value=qq[[1L]])
  set(companions,i=match_i,j="q_A4",value=qq[[2L]])
  fam <- paste("A4 two encodings",all$model[i])
  family_audit[[length(family_audit)+1L]] <- data.table(group=g,family=fam,
    member=c(all$id[i],companions$id[match_i]),source="re-estimated",p=p_vals,q=qq,family_n=2L)
  if(all$model[i]=="M4"){
   set(all,i=i,j="q",value=qq[[1L]]);set(all,i=i,j="family_n",value=2L)
   set(all,i=i,j="family_label",value="A4 continuous Sum5 and Sum3, M4")
  }
 }
}

stopifnot(all(is.finite(all$q)))
all[, analysis_key := sub("^m(10|50)_", "", id)]
display <- c(M4="Primary ANCOVA", M5="Additional baseline BMI adjustment",
             Both_RCS="Dual-spline ANCOVA", Boot_Both_RCS="Dual-spline bootstrap",
             Fractional_Both_RCS="Fractional logit AME")
paper <- copy(all[group == "m10"][match(names(display), analysis_key)])
paper[, display_model := unname(display[analysis_key])]
stopifnot(identical(paper$analysis_key, names(display)))
wr(all, "final_all_results")
wr(paper[, .(analysis_key, display_model, N, m, beta, se, lo, hi, p, q)], "Supplementary_Table_12")
wr(rbindlist(family_audit), "fdr_members")
