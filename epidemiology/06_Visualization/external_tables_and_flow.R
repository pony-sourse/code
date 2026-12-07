out <- figure_out
fn <- function(n) format(n,big.mark=",",scientific=FALSE,trim=TRUE)
key_list <- c("NHANES","KNHANES","CHARLS")
periods <- c("2005–March 2020","2016, 2019 and 2022","2011 baseline")
index <- c("FLI","HSI","LAP")

load_one <- function(key) {
  inputs <- input_paths(key)
  if (key == "CHARLS") {
    stage <- new.env(parent = parent.frame())
    source(file.path(package, "04_CHARLS", "01_data_preparation.R"), local = stage, encoding = "UTF-8")
    des <- stage$prepared$designs[[1L]]
    linked <- stage$a
    ix <- match(as.character(des$variables$eid), as.character(linked$eid))
    stopifnot(!anyNA(ix))
    return(list(obs = linked[ix], des = des))
  }
  korea <- key == "KNHANES"
  observed <- readRDS(inputs[["mids"]])$data
  raw <- readRDS(inputs[["design"]])
  universe <- if (korea) list(kr = raw$kr) else list(us = raw$raw)
  plan <- design_plan(survey_design_spec(korea), observed, universe)
  list(obs = as.data.table(observed)[plan$map], des = plan$design)
}

fmt_p <- function(p) if(is.na(p)) "—" else if(p<.001) "<0.001" else sprintf("%.3f",p)
stratify <- function(key,j) {
  a <- load_one(key)
  d <- a$obs
  sw <- as.numeric(weights(a$des))
  y <- as.integer(d$MASLD)
  z <- as.integer(as.character(d$TWFC))
  twfc <- fifelse(z==0L,0L,fifelse(z==4L,1L,2L))
  stopifnot(!anyNA(y),!anyNA(z),all(y%in%0:1),all(z%in%0:4),length(sw)==nrow(d))
  numeric_value <- function(n) as.numeric(as.character(d[[n]]))
  vars <- list(age=numeric_value("Age.at.recruitment"),sex=numeric_value("Sex"),education=numeric_value("Education"),
    bmi=d$BMI,waist=d[[if(key=="CHARLS")"Waist.circumference" else "waist"]],
    tg=d[[if(key=="CHARLS")"TG" else "Triglycerides.mg.dL"]],diabetes=as.integer(d$Diabetes),
    activity=numeric_value("IPAQ.activity.group"),sleep=d$Sleep.duration,alcohol=numeric_value("Alcohol.drinker.status"),
    exposure=twfc,pack=d$pack.year,cpd=d$Cigarettes.per.day,duration=d$Smoking.duration,score=d[[index[j]]])
  if(key=="NHANES") vars$ethnicity <- numeric_value("Ethnic.background")
  if(key!="CHARLS") vars$diet <- d$Healthy.Diet.Score
  sizes <- c(length(y),sum(y==0),sum(y==1))
  mask <- list(rep(TRUE,length(y)),y==0,y==1)
  row <- function(label,v=c("","",""),p="",kind="normal") list(label=label,values=unname(as.list(v)),p=p,kind=kind)
  stat <- function(var,label,type,levels=NULL,current=FALSE,test=TRUE) {
    x <- vars[[var]]
    eligible <- if(current) twfc>0 else rep(TRUE,length(y))
    valid <- is.finite(x) & eligible
    if(!is.null(levels)) valid <- valid & x%in%as.numeric(names(levels))
    a$des$variables$.x <- if(type=="cat") factor(x,levels=as.numeric(names(levels))) else x
    a$des$variables$.y <- factor(y,levels=0:1)
    a$des$variables$.valid <- valid
    ds <- subset(a$des,.valid)
    p <- if(!test) NA_real_ else tryCatch({
      switch(type,cat=svychisq(~.x+.y,ds,statistic="F")$p.value,mean=svyttest(.x~.y,ds)$p.value,
        median=svyranktest(.x~.y,ds,test="wilcoxon")$p.value)
    },error=function(e)stop(key," ",var," design test: ",conditionMessage(e)))
    if(test) stopifnot(length(p)==1L,is.finite(p),p>=0,p<=1)
    groups0 <- lapply(mask,function(g) which(g & valid))
    if(type=="cat") {
      child <- lapply(seq_along(levels),function(i) {
        n <- as.numeric(names(levels)[i])
        v <- vapply(groups0,function(ix) {
          has <- ix[x[ix]==n]
          sprintf("%s (%.1f)",fn(length(has)),100*sum(sw[has])/sum(sw[ix]))
        },"")
        row(unname(levels[i]),v,kind="child")
      })
      return(c(list(row(label,p=fmt_p(p),kind="group")),child))
    }
    v <- vapply(groups0,function(ix) {
      xx <- x[ix]; ww <- sw[ix]
      if(type=="median") {
        ord <- order(xx)
        cw <- cumsum(ww[ord])/sum(ww)
        q <- vapply(c(.25,.50,.75),function(prob) xx[ord[which(cw>=prob)[1L]]],0)
        return(sprintf("%.1f (%.1f–%.1f)",q[2],q[1],q[3]))
      }
      mn <- weighted.mean(xx,ww)
      sprintf("%.1f (%.1f)",mn,sqrt(weighted.mean((xx-mn)^2,ww)))
    },"")
    list(row(label,v,fmt_p(p)))
  }
  res <- c(list(row("Sample size, n",fn(sizes))),
    stat("age","Age, years","mean"),
    stat("sex","Sex","cat",c("1"="Male","2"="Female")),
    if(key=="NHANES")stat("ethnicity","Ethnic background","cat",c("0"="Non-Hispanic White","1"="Other")),
    stat("education","Education","cat",c("0"="Below college threshold","1"="College or equivalent")),
    stat("bmi","BMI, kg/m²","mean"),stat("waist","Waist circumference, cm","mean"),
    stat("tg","Triglycerides, mg/dL","median"),
    stat("diabetes","Diabetes","cat",c("0"="No","1"="Yes")),
    if(key!="CHARLS")stat("activity","Physical activity","cat",c("1"="Low","2"="Moderate","3"="High")),
    stat("sleep","Sleep duration, h","mean"),
    stat("alcohol","Alcohol use","cat",c("1"="Never or low lifetime use","2"="Former","3"="Current")),
    if(key!="CHARLS")stat("diet","Healthy diet score, 0–5","median"),
    stat("exposure","Smoking and TWFC","cat",c("0"="Survey reference","1"="Current, ≤5 min","2"="Current, >5 min")),
    stat("pack","Pack-years, current smokers","median",current=TRUE),
    stat("cpd","Cigarettes/day, current smokers","median",current=TRUE),
    stat("duration","Years smoked, current smokers","median",current=TRUE),
    stat("score",paste(index[j],"screening index"),"median",test=FALSE))
  list(cohort=key,period=periods[j],index=index[j],total=sizes[1L],negative=sizes[2L],positive=sizes[3L],
    rows=res)
}
tables <- lapply(seq_along(key_list),function(i) stratify(key_list[i],i))

for (j in seq_along(tables)) {
  rows <- rbindlist(lapply(tables[[j]]$rows, function(x) {
    data.table(Variable = x$label, Total = x$values[[1]], Negative = x$values[[2]],
               Positive = x$values[[3]], P = x$p, Row = x$kind)
  }))
  fwrite(rows, file.path(out, paste0("Supplementary_Table_", 8 + j, "_", key_list[j], ".csv")))
}
if (!file.exists(external_flow)) {
  message("Survey tables written. Supply the archived IPD flow object for Supplementary Figure 3.")
} else {
closed <- readRDS(external_flow)


draw_flow <- function(key,j,tbl) {
  a <- closed$flow[Cohort==key,.(N=sum(Remaining),Excluded=sum(Excluded,na.rm=TRUE)),by=Order][order(Order)]
  stopifnot(all(-diff(a$N)==a$Excluded[-1L]),tail(a$N,1L)==tbl$total)
  is_charls <- key=="CHARLS"
  stages <- if(is_charls)c(1,2,4,6) else c(1,2,7,10,11)
  if(key=="NHANES") stages <- stages[-5L]
  retained <- c(paste0(key,"\n",periods[j]),
    if(is_charls) "Adults aged ≥45 years\nwith recorded sex" else "Adults aged ≥20 years",
    "Participants with eligible\nsmoking status and TWFC",
    if(key=="KNHANES")"Participants with classifiable\nHSI-MASLD and a valid design",
    "Participants in the\ncross-sectional analysis")
  excluded <- if(is_charls) list(
    paste0("Age <45 years or missing age or sex (n = ",fn(a[Order==2,Excluded]),")"),
    c(paste0("Former, unknown or ineligible tobacco use (n = ",fn(a[Order==3,Excluded]),")"),
      paste0("Missing or invalid TWFC (n = ",fn(a[Order==4,Excluded]),")")),
    c("Unavailable fasting blood data or unclassifiable",
      paste0("LAP-MASLD status (n = ",fn(a[Order==5,Excluded]),")"))) else list(
    paste0("Age <20 years or missing age (n = ",fn(a[Order==2,Excluded]),")"),
    c(paste0("Former smokers (n = ",fn(a[Order==4,Excluded]),")"),
      paste0("Unknown smoking status (n = ",fn(a[Order==3,Excluded]),")"),
      paste0("Non-daily smoking (n = ",fn(a[Order==5,Excluded]),")"),
      paste0("Missing or invalid TWFC (n = ",fn(a[Order==6,Excluded]),")")),
    c(paste0("Missing ",index[j]," or unclassifiable outcome (n = ",fn(sum(a[Order%in%8:9,Excluded])),")"),
      if(key=="NHANES")paste0("Invalid fasting survey design (n = ",fn(a[Order==10,Excluded]),")")),
    c(paste0("Outside the Model 3 survey-weight domain (n = ",fn(a[Order==11,Excluded]),")")))
  excluded <- excluded[seq_len(length(stages)-1L)]
  stopifnot(length(stages)==length(retained),length(excluded)==length(stages)-1L)
  width <- 9.45
  hh <- c(.70,rep(.68,length(stages)-2L),.73)
  gap <- .64
  top <- .085+c(0,cumsum(head(hh,-1L)+gap))
  bottom <- top+hh
  height <- tail(bottom,1L)+.085
  grDevices::cairo_pdf(file.path(out,paste0("Supplementary_Figure_3_",key,".pdf")),
    width=width,height=height,pointsize=11,bg="white")
  on.exit(invisible(dev.off()))
  par(mar=rep(0,4),family="Arial",xaxs="i",yaxs="i",lend="butt")
  plot.new(); plot.window(c(0,width),c(height,0))
  arrow <- function(x1,y1,x2,y2) {
    segments(x1,y1,x2,y2,col="#181818",lwd=1.08)
    if(x1==x2) polygon(x2+c(-.033,0,.033),y2+c(-.076,0,-.076),col="#181818",border=NA)
    else polygon(x2+c(-.076,0,-.076),y2+c(-.033,0,.033),col="#181818",border=NA)
  }
  main <- c(3.28,5.49)
  center <- mean(main)
  right <- c(5.65,9.35)
  left <- c(.10,2.94)
  for(i in seq_along(excluded)) {
    mid <- bottom[i]+gap/2
    arrow(center,bottom[i],center,top[i+1L])
    arrow(center,mid,right[1],mid)
    labels <- c("Excluded",excluded[[i]])
    y <- mid+(seq_along(labels)-mean(seq_along(labels)))*.153
    pad <- (max(y)-min(y))/2+.139
    rect(right[1],mid-pad,right[2],mid+pad,border="#943d46",col="#fff6f7",lwd=1.35)
    stopifnot(all(strwidth(labels,cex=.90)<diff(right)-.12))
    text(mean(right),y,labels,cex=.90,col="#191919")
  }
  for(i in seq_along(stages)) {
    final <- i==length(stages)
    n <- fn(a[Order==stages[i],N])
    label <- paste0(retained[i],"\n(n = ",n,")")
    font <- if(final)2 else 1
    size <- min(.94,.94*(diff(main)-.20)/strwidth(label,cex=.94,font=font))
    rect(main[1],top[i],main[2],bottom[i],border="#8c4e28",col="#fff7f0",lwd=1.35)
    text(center,mean(c(top[i],bottom[i])),label,cex=size,font=font,col="#191919")
  }
  y <- mean(c(tail(top,1L),tail(bottom,1L)))
  arrow(left[2],y,main[1],y)
  rect(left[1],y-.321,left[2],y+.321,border="#314f7d",col="#f4f8fb",lwd=1.35)
  text(mean(left),y,paste0(index[j],"-MASLD screening status\nPositive (n = ",fn(tbl$positive),
    ")\nNegative (n = ",fn(tbl$negative),")"),cex=.94,col="#191919")
}
for(j in seq_along(key_list))draw_flow(key_list[j],j,tables[[j]])
}
