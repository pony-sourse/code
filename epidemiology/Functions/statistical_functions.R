additive<-function(fit){
 terms<-paste0('Joint',c('01','10','11'));b<-coef(fit)[terms];V<-vcov(fit)[terms,terms,drop=FALSE];e<-exp(b)
 R<-e[3]-e[1]-e[2]+1;AP<-R/e[3]
 gr<-c(-e[1],-e[2],e[3]);ga<-c(-e[1]/e[3],-e[2]/e[3],1-AP)
 sr<-sqrt(drop(t(gr)%*%V%*%gr));sa<-sqrt(drop(t(ga)%*%V%*%ga));z<-qnorm(.975)
 numeric_grad<-numDeriv::jacobian(function(t){E<-exp(t);r<-E[3]-E[1]-E[2]+1;c(r,r/E[3])},unname(b))
 err<-max(abs(numeric_grad-rbind(gr,ga)))
 stopifnot(err<1e-6,abs(AP*e[3]-R)<1e-12,all(is.finite(c(b,V))))
 data.table(E01=e[1],E10=e[2],E11=e[3],RERI=unname(R),RERI_SE=sr,RERI_L=unname(R-z*sr),RERI_U=unname(R+z*sr),RERI_P=2*pnorm(-abs(R/sr)),AP=unname(AP),AP_SE=sa,AP_L=unname(AP-z*sa),AP_U=unname(AP+z*sa),AP_P=2*pnorm(-abs(AP/sa)),CI_method='Delta; full model covariance',gradient_max_error=err,identity_error=abs(AP*e[3]-R))
}

write_ukb_model <- function(result, measure, stem) {
  fwrite(build_forest_table(result,measure),paste0(stem,".csv"))
  fwrite(result$pooled_contrasts,paste0(stem,"_pooled.csv"))
  fwrite(result$pooled_trends,paste0(stem,"_trend.csv"))
}

input_paths <- function(cohort) {
  keys <- paste0(tolower(cohort),c("_mids","_design"))
  setNames(input_files[keys],c("mids","design"))
}
