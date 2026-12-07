library(sandwich)
library(lmtest)
stats_row <- function(f,V,d,estimate,var,kind,mu){
 X <- f$x
 vif <- setNames(diag(solve(cor(X[,-1,drop=FALSE]))),colnames(X)[-1])
 h <- hatvalues(f)
 cook <- cooks.distance(f)
 dfb <- dfbetas(f)
 out_fli <- kind%in%c("FLI","Fractional")
 stopifnot(nrow(X)==nrow(d),f$rank==ncol(X),max(h)<.98,all(is.finite(V)),var>0)
 ev <- min(eigen(V,symmetric=TRUE,only.values=TRUE)$values)
 stopifnot(ev>0)
 data.table(N=nrow(d),rank=f$rank,resid_df=df.residual(f),estimate=estimate,variance=var,
   RMSE=sqrt(mean(((if(out_fli)d$FLI_T2 else f$y)-mu)^2)),
   adjusted_R2=if(kind=="Fractional")NA_real_ else summary(f)$adj.r.squared,
   AIC=if(kind=="Fractional")NA_real_ else AIC(f),min_prediction=min(mu),max_prediction=max(mu),
   out_below0=if(out_fli)sum(mu<0) else NA_integer_,out_above100=if(out_fli)sum(mu>100) else NA_integer_,
   VIF_max=max(vif),VIF_term=names(which.max(vif)),VIF_sum5=vif[["sum5"]],
   condition=kappa(scale(X[,-1,drop=FALSE]),exact=TRUE),max_leverage=max(h),leverage_flag=sum(h>2*f$rank/nrow(d)),
   max_Cook=max(cook),Cook_flag=sum(cook>4/nrow(d)),max_abs_DFBETA_sum5=max(abs(dfb[,"sum5"])),
   DFBETA_sum5_flag=sum(abs(dfb[,"sum5"])>2/sqrt(nrow(d))),
   BP_p=if(kind=="Fractional")NA_real_ else bptest(f)$p.value,HC3_min_eigen=ev)
}
pool <- function(d){
 ans <- as.data.table(as.list(ci(d$estimate,d$variance,min(d$resid_df))))
 m <- nrow(d)
 jack <- vapply(seq_len(m),function(j){
   p <- ci(d$estimate[-j],d$variance[-j],min(d$resid_df[-j]))
   as.numeric(p[c("se","lo","hi")])
 },numeric(3))
 ans[,":="(mc_beta=sqrt(between/m),mc_over_SE=sqrt(between/m)/se,
   relative_efficiency=1/(1+fmi/m),MC_SE_jack= sqrt((m-1)/m*sum((jack[1,]-mean(jack[1,]))^2)),
   MC_LCL_jack=sqrt((m-1)/m*sum((jack[2,]-mean(jack[2,]))^2)),
   MC_UCL_jack=sqrt((m-1)/m*sum((jack[3,]-mean(jack[3,]))^2)))]
 ans
}
fits <- function(dl,form,id,model,group,family,kind="FLI",unit="FLI units / point"){
 ds <- lapply(seq_along(dl),function(i){
  d <- copy(dl[[i]])
  if(kind=="Fractional"){
   stopifnot(all(between(d$FLI_T2,0,100)))
   d[,FLI_fraction:=FLI_T2/100]
   f <- glm(form,data=d,family=quasibinomial(),x=TRUE,y=TRUE,na.action=na.fail)
   stopifnot(f$converged)
  } else f <- lm(form,data=d,x=TRUE,y=TRUE,na.action=na.fail)
  V <- vcovHC(f,"HC3")
  b <- coef(f); idx <- match("sum5",names(b))
  e <- unname(b[idx]); v <- V[idx,idx]; mu <- fitted(f)
  if(kind=="Fractional") {
   X <- f$x
   marginal <- function(b){g <- plogis(drop(X%*%b)); 100*b[idx]*mean(g*(1-g))}
   h <- mu*(1-mu)
   g <- 100*b[idx]*colMeans(X*(h*(1-2*mu)))
   g[idx] <- g[idx]+100*mean(h)
   e <- marginal(b)
   v <- drop(crossprod(g,V%*%g))
   check <- vapply(seq_along(b),function(j){diff <- replace(numeric(length(b)),j,1e-6)
      (marginal(b+diff)-marginal(b-diff))/2e-6},numeric(1))
   stopifnot(max(abs(g-check))<1e-6)
   mu <- 100*mu
  }
  z <- stats_row(f,V,d,e,v,kind,mu)
  z[,id:=id];z[,draw:=i]
  z[,native_beta:=unname(b[idx])];z[,native_var:=V[idx,idx]]
  list(diag=z)
 })
 d <- rbindlist(lapply(ds,"[[","diag"))
 res <- pool(d)
 native <- ci(d$native_beta,d$native_var,min(d$resid_df))
 res[,native_beta:=native[["beta"]]];res[,native_se:=native[["se"]]]
 res[,N:=d$N[1]];res[,m:=nrow(d)];res[,id:=id];res[,model:=model];res[,group:=group];res[,family:=family]
 res[,formula:=paste(deparse(form),collapse=" ")];res[,unit:=unit]
 list(res=res,diag=d)
}

draws <- readRDS(file.path(tmp,"aligned_draws.rds"))
stopifnot(identical(lengths(draws),c(m10=10L,m50=50L)),
 all(vapply(unlist(draws,recursive=FALSE),function(d)identical(d$eid,data409$eid),logical(1))))
all <- list()
f_link <- reformulate(c("sum5",terms_by$Both_RCS),"FLI_fraction")
companion <- list()
for(run in names(draws)){
 for(m in names(forms)){
  key <- paste0(run,"_",m)
  all[[key]] <- fits(draws[[run]],forms[[m]],key,m,run,if(m=="M4")"Primary" else "FLI sensitivity")
  all[[key]]$res[,analysis:="Linear"]
 }
 key <- paste0(run,"_Fractional_Both_RCS")
 all[[key]] <- fits(draws[[run]],f_link,key,"Both_RCS",run,"FLI sensitivity","Fractional","FLI units / point")
 all[[key]]$res[,analysis:="Fractional"]
 # Preserve the original A4 two-encoding family for M4, M5 and B4 on the same draws.
 # Sum3 is a locked family companion and is not used in the updated main figure.
 for(m in c("M4","M5","B4")){
  ff <- reformulate(c("sum3",terms_by[[m]]),"FLI_T2")
  d <- rbindlist(lapply(draws[[run]],function(dd){
   x <- copy(dd); x[,sum3:=data409$sum3[match(eid,data409$eid)]]
   f <- lm(ff,data=x,na.action=na.fail)
   stopifnot(!anyNA(coef(f)),f$rank==length(coef(f)))
   data.table(estimate=unname(coef(f)["sum3"]),variance=unname(vcovHC(f,"HC3")["sum3","sum3"]),resid_df=df.residual(f))
  }))
  r <- pool(d); r[,":="(model=m,group=run,analysis="Locked A4 family companion",N=nrow(data409),m=nrow(d),
    id=paste0(run,"_Sum3_",m),family="A4 companion",formula=paste(deparse(ff),collapse=" "),unit="FLI units / Sum3 point")]
  companion[[length(companion)+1L]] <- r
 }
}

write_tab(rbindlist(lapply(all, "[[", "res"), fill = TRUE), "fitted_models")
write_tab(rbindlist(companion, fill = TRUE), "a4_locked_companion")
write_tab(rbindlist(lapply(all, "[[", "diag"), fill = TRUE), "model_diagnostics")
