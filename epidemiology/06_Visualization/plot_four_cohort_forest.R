# Figure 2 uses the selected four-cohort meta-analysis and UKB Cox Model 3.
make_panel_a <- function(meta) {
  w <- meta$weights[Analysis=="Four_cohorts" & Model==3 & Selected==TRUE]
  p <- meta$pooled[Analysis=="Four_cohorts" & Model==3 & Selected==TRUE]
  d <- merge(meta$effects[Model==3,.(Cohort,Comparison,OR,L,U,N.exp,Cases.exp,N.ref,Cases.ref)],
             w[,.(Cohort,Comparison,Weight_pct,Method)],by=c("Cohort","Comparison"))
  d[,I2:=NA_real_]
  rbindlist(list(d,p[,.(Cohort="Pooled",Comparison,OR,L,U,Weight_pct=100,Method,I2)]),use.names=TRUE,fill=TRUE)
}

# The standard UKB regression and current-smoker runners populate these aggregate files.
extract_prospective_figure <- function(ukb_out) {
  result <- fread(file.path(ukb_out,"prospective.csv"))[Model=="Model3"]
  groups <- fread(file.path(ukb_out,"UKB_counts.csv"))[Outcome=="Prospective"]
  within <- fread(file.path(ukb_out,"UKB_current_models.csv"))[
    Outcome=="Prospective"&Comparison=="Two shorter v longest"&Model==3]
  stopifnot(nrow(result)==4L, nrow(within)==1L, setequal(groups$TWFC, 0:3),
            nrow(groups)==4L, all(result$N==sum(groups$N)),
            all(result$Cases_or_events==sum(groups$Events)))
  labels <- c("Never smokers",">15 min","5–15 min","<5 min")
  by_score <- groups[match(0:3,TWFC)]
  m <- result[match(c("Non-smokers",">15 min","5-15 min","<5 min"),TWFC_category)]
  x <- data.table(Population="All participants",Category=labels,N=by_score$N,Events=by_score$Events,
    HR=m$Effect,L=m$Lower_95CI,U=m$Upper_95CI,P=m$P_value_numeric,Reference=c(TRUE,FALSE,FALSE,FALSE),
    P_trend=m$P_trend_numeric)
  x[Reference==TRUE,`:=`(L=NA_real_,U=NA_real_,P=NA_real_)]
  d <- data.table(Population="Current smokers",Category=c(">15 min","Two shorter TWFC categories"),
    N=c(by_score$N[2],sum(by_score$N[3:4])),Events=c(by_score$Events[2],sum(by_score$Events[3:4])),
    HR=c(1,within$Estimate),L=c(NA_real_,within$L),U=c(NA_real_,within$U),
    P=c(NA_real_,within$P),Reference=c(TRUE,FALSE),P_trend=NA_real_)
  stopifnot(sum(d$N)==within$N,sum(d$Events)==within$Events)
  rbind(x,d)
}

draw_integrated_forest <- function(a, b, path) {
  within <- b[!b$Reference, ]
  stopifnot(nrow(a)==15L, nrow(b)==6L, all(table(a$Comparison)==5L),
            all(is.finite(a$L) & a$L>0 & a$L<=a$OR & a$OR<=a$U & is.finite(a$U)),
            all(is.finite(within$L) & within$L>0 & within$L<=within$HR & within$HR<=within$U & is.finite(within$U)),
            all(b$HR[b$Reference]==1), all(is.na(b$L[b$Reference])))
  cohort_order <- c("UKB","NHANES","KNHANES","CHARLS","Pooled")
  stopifnot(all(vapply(split(a,a$Comparison),function(d)setequal(d$Cohort,cohort_order),logical(1))))
  check <- aggregate(Weight_pct~Comparison,data=a[a$Cohort!="Pooled",],sum)
  stopifnot(all(abs(check$Weight_pct-100)<1e-9))
  cols <- c("UKB"="UK Biobank","NHANES"="NHANES","KNHANES"="KNHANES","CHARLS"="CHARLS")
  group_name <- c("Shortest TWFC category vs reference","Other current smokers vs reference",
                  "Shortest TWFC category vs other current smokers")
  width <- 504.5669
  left <- 27.2; right <- 498.9
  coords <- c(study=30.9,exposed=167.4,reference=246.5,estimate=365.4,weight=494.8)
  forest <- c(257.6,356)
  limits <- c(min(.5,a$L,b$L,na.rm=TRUE),max(4,a$U,b$U,na.rm=TRUE))
  tick <- c(.5,1,2,4)
  if(limits[1]<.5) {limits[1]<-min(.4,limits[1]*.94);if(limits[1]<=.25) tick<-c(.25,tick)}
  if(limits[2]>4) {limits[2]<-max(4.5,limits[2]*1.06);if(limits[2]>=8) tick<-c(tick,8)}
  x <- function(v) forest[1]+diff(forest)*(log(v)-log(limits[1]))/diff(log(limits))
  row_h <- 14.82; header_h <- 18.3
  a_header <- 21.8; a_start <- a_header+header_h
  group_h <- 94.18
  axis_a <- a_start+3*group_h+6.1
  b_header <- axis_a+43.6
  b_start <- b_header+header_h
  b_smokers <- b_start+94.18
  axis_b <- b_smokers+50+5.2
  height <- axis_b+21.2
  burgundy <- "#861322"; pink <- "#FDF1F3"
  black <- "#000000"; white <- "#FFFFFF"
  family <- "Arial"
  count <- function(cases,n) paste0(formatC(cases,format="d",big.mark=","),"/",formatC(n,format="d",big.mark=","))
  interval <- function(q,l,u) sprintf("%.2f (%.2f–%.2f)",q,l,u)
  print_p <- function(p) if(p<.001)"< 0.001" else sprintf("= %.3f",p)
  draw <- function() {
    grid::grid.newpage()
    px <- function(z) grid::unit(z,"bigpts")
    py <- function(z) grid::unit(height-z,"bigpts")
    rect <- function(x0,y0,w,h,col) grid::grid.rect(px(x0),py(y0),px(w),px(h),
      just=c("left","top"),gp=grid::gpar(fill=col,col=NA))
    text <- function(label,pos,y,sz=8.45,bold=FALSE,align="left",col=black) {
      grid::grid.text(label,px(pos),py(y),just=c(align,"center"),
        gp=grid::gpar(fontfamily=family,fontsize=sz,fontface=if(bold)"bold" else "plain",col=col))
    }
    line <- function(x0,y0,x1,y1,width=1.308,dash="solid") {
      grid::grid.lines(px(c(x0,x1)),py(c(y0,y1)),gp=grid::gpar(col=black,lwd=width/.75,lty=dash,lineend="butt"))
    }
    head <- function(letter,title,y,headers) {
      text(letter,7.5,y-10.6,14.24,TRUE)
      text(title,left,y-10.6,10.68,TRUE)
      rect(left,y,right-left,header_h,burgundy)
      for(key in names(headers)) text(headers[[key]],coords[[key]],y+header_h/2,9.35,TRUE,
        if(key%in%c("exposed","reference","weight"))"right" else "left",white)
    }
    axis <- function(start,base) {
      line(x(1),start,x(1),base,dash="73")
      line(forest[1],base,forest[2],base,1.395)
      for(v in tick) {
        line(x(v),base,x(v),base+3.5,1.395)
        text(format(v,trim=TRUE,scientific=FALSE),x(v),base+9.9,bold=TRUE,align="center")
      }
    }
    head("A","Cross-sectional meta-analysis across four cohorts",a_header,
         c(study="Study",exposed="Exposed",reference="Reference",estimate="OR (95% CI)",weight="Weight, %"))
    for(g in 1:3) rect(left,a_start+(g-1)*group_h,right-left,group_h,if(g%%2L) pink else white)
    axis(a_start+15.7,axis_a)
    for(g in 1:3) {
      top <- a_start+(g-1)*group_h
      text(group_name[g],coords[["study"]],top+8.5,8.9,TRUE)
      d <- a[a$Comparison==g,]
      d <- d[match(cohort_order,d$Cohort),]
      for(j in seq_len(nrow(d))) {
        r <- d[j,]; y <- top+23.6+(j-1)*row_h
        pooled <- r$Cohort=="Pooled"
        if(pooled) {
          grid::grid.polygon(px(x(c(r$L,r$OR,r$U,r$OR))),py(c(y,y-3.8,y,y+3.8)),
                             gp=grid::gpar(col=NA,fill=burgundy))
        } else {
          line(x(r$L),y,x(r$U),y)
          side <- 5.9*sqrt(r$Weight_pct/(100/3))
          rect(x(r$OR)-side/2,y-side/2,side,side,burgundy)
          text(count(r$Cases.exp,r$N.exp),coords[["exposed"]],y,align="right")
          text(count(r$Cases.ref,r$N.ref),coords[["reference"]],y,align="right")
        }
        label <- if(pooled) sprintf("Pooled · I² %.1f%%",r$I2) else cols[[r$Cohort]]
        text(label,coords[["study"]]+if(pooled)0 else 7.5,y,bold=pooled)
        text(interval(r$OR,r$L,r$U),coords[["estimate"]],y,bold=pooled)
        text(sprintf("%.1f",r$Weight_pct),coords[["weight"]],y,bold=pooled,align="right")
      }
    }
    head("B","Prospective analysis in UK Biobank",b_header,
         c(study="TWFC category",reference="Events/N",estimate="HR (95% CI)"))
    rect(left,b_start,right-left,94.18,pink)
    rect(left,b_smokers,right-left,50,white)
    axis(b_start+15.7,axis_b)
    for(group in c("All participants","Current smokers")) {
      top <- if(group=="All participants")b_start else b_smokers
      text(group,coords[["study"]],top+8.5,8.9,TRUE)
      d <- b[b$Population==group,]
      for(j in seq_len(nrow(d))) {
        r <- d[j,]; y <- top+23.6+(j-1)*row_h
        text(r$Category,coords[["study"]]+7.5,y)
        text(count(r$Events,r$N),coords[["reference"]],y,align="right")
        if(r$Reference) {
          text("1.00 (Reference)",coords[["estimate"]],y)
        } else {
          line(x(r$L),y,x(r$U),y)
          grid::grid.circle(px(x(r$HR)),py(y),px(2.45),gp=grid::gpar(col=NA,fill=burgundy))
          text(interval(r$HR,r$L,r$U),coords[["estimate"]],y)
          if(group=="Current smokers") text(paste("P",print_p(r$P)),coords[["weight"]],y,align="right")
        }
      }
      if(group=="All participants") text(paste("P for trend",print_p(d$P_trend[1])),
        coords[["study"]]+7.5,top+23.6+4*row_h,bold=TRUE)
    }
  }
  grDevices::cairo_pdf(path, width=width/72, height=height/72, family=family)
  on.exit(grDevices::dev.off(), add=TRUE)
  draw()
  invisible(path)
}

meta <- list(
  effects=fread(file.path(external_out, "four_cohort_first_stage.csv")),
  pooled=fread(file.path(external_out, "four_cohort_meta.csv")),
  weights=fread(file.path(external_out, "four_cohort_weights.csv"))
)
draw_integrated_forest(make_panel_a(meta), extract_prospective_figure(ukb_out),
                       file.path(figure_out, "Figure_2.pdf"))
