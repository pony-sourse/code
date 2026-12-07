baseline <- long[instance==0L & date_ok & TWFC_valid & is.finite(FLI) & is.finite(pack_c) & pack_c>=0,
 .(eid,visit_date,FLI,BMI,pack_c,TWFC_level)]
repeat_dates <- long[instance==1L & date_ok,.(eid,date1=visit_date)]
raw_sex <- fread(require_file(cumulative$baseline_age_sex),
  select=c("eid","age","sex"),colClasses=c(eid="character"))
stopifnot(!anyDuplicated(baseline$eid),!anyDuplicated(repeat_dates$eid),!anyDuplicated(raw_sex$eid))
selected <- base[is.finite(pack),eid]
baseline[,S:=as.integer(eid%in%selected)]
baseline[,attended:=repeat_dates$date1[match(eid,repeat_dates$eid)]>visit_date]
baseline[is.na(attended),attended:=FALSE]
baseline[,Age:=suppressWarnings(as.numeric(raw_sex$age[match(eid,raw_sex$eid)]))]
baseline[,Sex:=factor(raw_sex$sex[match(eid,raw_sex$eid)],levels=1:2)]
stopifnot(sum(baseline$S)==nrow(data409),all(baseline[S==1,attended]))
baseline[,baseline_rank:=factor(TWFC_level,levels=1:5)]
xframe <- baseline[complete.cases(Age,Sex)]
stopifnot(sum(xframe$S)==nrow(data409))
s_formula <- S~baseline_rank+Age+Sex+FLI+BMI+pack_c
ps <- glm(s_formula,data=xframe,family=binomial(),x=TRUE,na.action=na.fail)
prob <- fitted(ps); S <- xframe$S; Z <- ps$x
stopifnot(ps$converged,ps$rank==ncol(Z),all(prob>0 & prob<1))
xframe[,prob:=prob]
xframe[,w:=mean(S)/prob]
sw <- xframe[S==1,w]
ess <- sum(sw)^2/sum(sw^2)
wt <- data.table(N_target=nrow(xframe),N_selected=sum(S),min_probability=min(prob),max_probability=max(prob),
 selected_prob_min=min(prob[S==1]),selected_prob_max=max(prob[S==1]),max_weight=max(sw),median_weight=median(sw),
 weight_p99=unname(quantile(sw,.99)),ESS=ess,selection_formula=paste(deparse(s_formula),collapse=" "))

stopifnot(wt$ESS >= .5 * wt$N_selected, wt$max_weight <= 20 * wt$median_weight)
write_tab(wt, "ipsw_weights")
Aps <- crossprod(Z,Z*(prob*(1-prob)))
gz <- Z*(S-prob)

draws <- readRDS(file.path(tmp,"aligned_draws.rds"))
outcome <- list(); changes <- list(); diag <- list()
for(arm in names(draws)){
# Both models use the same people. The influence-function difference preserves the pairing.
results <- rbindlist(lapply(seq_along(draws[[arm]]),function(i){
 d <- copy(draws[[arm]][[i]])
 idx <- match(d$eid,xframe$eid)
 w <- xframe$w[idx]
 d[,ip_weight:=w]
 f <- lm(forms$Both_RCS,d,weights=ip_weight,x=TRUE,na.action=na.fail)
 g <- lm(forms$Both_RCS,d,x=TRUE,na.action=na.fail)
 X <- f$x; e <- residuals(f)
 bread <- solve(crossprod(X,X*w))
 cross <- -crossprod(X,Z[idx,,drop=FALSE]*(w*(1-prob[idx])*e))
 score <- matrix(0,nrow=nrow(Z),ncol=ncol(X))
 score[idx,] <- X*(w*e)
 joint <- (score+gz%*%solve(Aps,t(cross)))%*%bread
 unweighted <- matrix(0,nrow=nrow(Z),ncol=ncol(X))
 unweighted[idx,] <- (X*residuals(g))%*%solve(crossprod(X))
 jj <- match("sum5",names(coef(f)))
 hc3 <- sandwich::vcovHC(f,"HC3")
 ev <- min(eigen(crossprod(joint),symmetric=TRUE,only.values=TRUE)$values)
 stopifnot(ev>0,max(hatvalues(f))<.98,f$rank==ncol(X))
 data.table(draw=i,N=nrow(d),rank=f$rank,resid_df=df.residual(f),estimate=unname(coef(f)[jj]),
  variance=sum(joint[,jj]^2),variance_fixed_weight_HC3=hc3[jj,jj],
  unweighted_beta=unname(coef(g)[jj]),difference=unname(coef(f)[jj]-coef(g)[jj]),
  difference_variance=sum((joint[,jj]-unweighted[,jj])^2),max_leverage=max(hatvalues(f)),
  max_Cook=max(cooks.distance(f)),min_prediction=min(fitted(f)),max_prediction=max(fitted(f)),
  out_below0=sum(fitted(f)<0),out_above100=sum(fitted(f)>100),
  weighted_RMSE=sqrt(weighted.mean(e^2,w)),joint_eigen_min=ev)
}))
 results[,arm:=arm]
 weighted <- pool(results)
 weighted[,":="(id=paste0(arm,"_IPSW_Both_RCS"),group=arm,model="Both_RCS",analysis="IPSW",
  family="FLI sensitivity", N=results$N[1],m=nrow(results),formula=paste(deparse(forms$Both_RCS),collapse=" "),unit="FLI units / point")]
 paired <- pool(results[,.(estimate=difference,variance=difference_variance,resid_df)])
 paired[,":="(id=paste0(arm,"_IPSW_paired_difference"), group=arm,model="Both_RCS",analysis="IPSW paired difference",
  family="Paired IPSW contrast", N=results$N[1],m=nrow(results),formula=weighted$formula,unit="FLI units / point",
  fixed_weight_HC3_SE=ci(results$estimate,results$variance_fixed_weight_HC3,min(results$resid_df))[["se"]])]
 outcome[[arm]] <- weighted; changes[[arm]] <- paired; diag[[arm]] <- results
}
write_tab(rbindlist(outcome),"ipsw_result");write_tab(rbindlist(changes),"ipsw_difference");write_tab(rbindlist(diag),"ipsw_diagnostics")
