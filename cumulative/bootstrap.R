artifact <- readRDS(file.path(tmp,"bootstrap_input.rds"))
models <- artifact$forms[c("M5","B4","Both_RCS")]
ref <- artifact$reference
set.seed(cumulative$seed)
B <- cumulative$reps
N <- nrow(artifact$imp_input)
indices <- replicate(B,sample.int(N,replace=TRUE),simplify=FALSE)
frequency <- vapply(indices,tabulate,integer(N),nbins=N)
# Draw participants within each completed dataset using the same indices across all imputations.
# The bootstrap covariance replaces the analytic within-imputation variance in Rubin pooling.
fit_one <- function(d){
 original <- lm(models$Both_RCS,data=d,x=TRUE,y=TRUE,na.action=na.fail)
 X <- original$x
 y <- original$y
 keys <- lapply(models,function(f)match(c("(Intercept)",colnames(model.matrix(f,d))[-1]),colnames(X)))
 stopifnot(all(vapply(keys,function(x)!anyNA(x),logical(1))),nrow(X)==N,original$rank==ncol(X))
 centers <- vapply(keys,function(k)unname(lm.fit(X[,k],y)$coefficients["sum5"]),numeric(1))
 fit_boot <- function(w){
   ax <- crossprod(X,X*w)
   ay <- drop(crossprod(X,y*w))
   vapply(keys,function(k){
    coef <- tryCatch(solve(ax[k,k],ay[k]), error=function(e)rep(NA_real_,length(k)))
    unname(coef[match("sum5",colnames(X)[k])])
   },numeric(1))
 }
 vals <- vapply(seq_len(B),function(b)fit_boot(frequency[,b]),numeric(length(models)))
 stopifnot(max(abs(vals[,1]-vapply(models,function(f)unname(coef(lm(f,d[indices[[1]],]))["sum5"]),numeric(1))))<1e-7)
 list(center=centers,replicates=vals,df=nrow(X)-lengths(keys))
}
mi_pool <- function(Q,U,n_complete){
 m <- length(Q)
 b <- var(Q); w <- mean(U); total <- w+(1+1/m)*b
 lambda <- (1+1/m)*b/total
 old <- if(lambda==0)Inf else (m-1)/lambda^2
 obs <- ((n_complete+1)/(n_complete+3))*n_complete*(1-lambda)
 df <- 1/(1/old+1/obs)
 # fmi uses the Rubin fraction with finite-degrees-of-freedom adjustment.
 r <- (1+1/m)*b/w
 fmi <- (r+2/(df+3))/(1+r)
 est <- mean(Q); se <- sqrt(total)
 data.table(beta=est,se=se,lo=est-qt(.975,df)*se,hi=est+qt(.975,df)*se,
   p=2*pt(-abs(est/se),df),df=df,fmi=fmi,within=w,between=b,total=total,
   mc_beta=sqrt(b/m),mc_over_SE=sqrt(b/m)/se,relative_efficiency=1/(1+fmi/m))
}
fits <- lapply(ref,function(arm){
 lapply(seq_along(arm), function(i) {
   r <- fit_one(arm[[i]])
   if(i%%5L==0L) {cat("Completed bootstrap for",i,"of",length(arm),"imputations.\n");flush.console()}
   r
 })
})
results <- list()
for(arm in names(fits)){
 f <- fits[[arm]]
 for(j in seq_along(models)){
  z <- do.call(cbind,lapply(f,function(v)v$replicates[j,]))
  ok <- complete.cases(z)
  u <- apply(z[ok,,drop=FALSE],2,var)
  center <- vapply(f,function(v)v$center[j],numeric(1))
  df <- min(vapply(f,function(v)v$df[j],numeric(1)))
  ans <- mi_pool(center,u,df)
  ans[,":="(B=B,valid=sum(ok),failed=sum(!ok),N=N,m=length(f),m_inner=NA_integer_,
   model=names(models)[j],imputation=arm,seed=cumulative$seed,
   bootstrap_SE_MC_approx=sqrt(mean(u))/sqrt(2*(sum(ok)-1L)),
   mean_boot_bias=mean(colMeans(z[ok,,drop=FALSE])-center),
   method="Impute, then participant bootstrap, then Rubin pooling")]
  results[[length(results)+1L]] <- ans
 }
}
res <- rbindlist(results)
stopifnot(all(res$valid>=.98*B),all(is.finite(res$beta)))
fwrite(res,file.path(tmp,"bootstrap_summary.csv"))
