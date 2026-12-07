# Use the archived layouts with fitted table entries and model intervals.
draw_subgroup_table <- function(sections,
                                measure = c("OR", "HR"),
                                font_family = "sans",
                                design_width_in = 12.69) {
  measure <- match.arg(measure)
  
  label_x    <- 0.003
  subgroup_x <- 0.008
  
  data_x <- c(
    NA,
    0.180,  # Non-smoker
    0.300,  # >15min
    0.420,  # 5-15min
    0.540,  # <5min
    0.660   # P-interaction
  )
  
  
  n_body_rows <- sum(vapply(sections, function(s) 1L + nrow(s$rows), integer(1)))
  header_h <- 0.090
  row_h <- (1 - header_h) / n_body_rows
  
  header_fill <- "#D9D9D9"
  stripe_fill <- "#ECECEC"
  white_fill  <- "#FFFFFF"
  text_col    <- "#000000"
  
  grid.newpage()
  pushViewport(viewport(
    x = unit(0, "npc"), y = unit(0.5, "npc"),
    width = unit(design_width_in, "in"), height = unit(1, "npc"),
    just = c("left", "center"), clip = "off"
  ))
  
  grid.rect(gp = gpar(fill = white_fill, col = NA))
  
  grid.rect(
    x = 0.5, y = 1 - header_h / 2,
    width = 1, height = header_h,
    gp = gpar(fill = header_fill, col = NA)
  )
  
  y_top <- 1 - header_h * 0.28
  y_bottom <- 1 - header_h * 0.76
  y_rule <- 1 - header_h * 0.50
  
  header1 <- c("", "Non-smoker", ">15min", "5-15min", "<5min", "")
  header2 <- c("", paste0(measure, "  (95%CI)"), paste0(measure, "  (95%CI)"),
               paste0(measure, "  (95%CI)"), paste0(measure, "  (95%CI)"),
               "P-interaction")
  
  
  ref_grob <- textGrob(
    "1  [reference]",
    gp = gpar(fontfamily = font_family, fontsize = 9.5)
  )
  est_grob <- textGrob(
    "0.00 (0.00 to 0.00)",
    gp = gpar(fontfamily = font_family, fontsize = 9.5)
  )
  
  ref_width <- convertWidth(grobWidth(ref_grob), "npc", valueOnly = TRUE)
  est_width <- convertWidth(grobWidth(est_grob), "npc", valueOnly = TRUE)
  
  anchor_step <- data_x[4] - data_x[3]       # 0.120
  target_gap  <- anchor_step - est_width
  corrected_g1_x <- data_x[2] + ref_width + target_gap
  shift_left <- data_x[3] - corrected_g1_x
  
  p_x_fixed <- data_x[6] - shift_left
  
  data_x[3:4] <- data_x[3:4] - shift_left
  data_x[6] <- p_x_fixed
  
  text_width_npc <- function(txt) {
    convertWidth(
      grobWidth(textGrob(txt,
                         gp = gpar(fontfamily = font_family, fontsize = 9.5))),
      "npc", valueOnly = TRUE
    )
  }
  
  g2_values <- unlist(lapply(sections, function(s) s$rows$g2), use.names = FALSE)
  g3_values <- unlist(lapply(sections, function(s) s$rows$g3), use.names = FALSE)
  g2_width_mean <- mean(vapply(g2_values, text_width_npc, numeric(1)))
  g3_width_mean <- mean(vapply(g3_values, text_width_npc, numeric(1)))
  
  data_x[5] <- (data_x[6] + data_x[4] + g2_width_mean - g3_width_mean) / 2
  
  header_x <- c(NA,
                data_x[2] + ref_width / 2,
                data_x[3] + est_width / 2,
                data_x[4] + est_width / 2,
                data_x[5] + est_width / 2,
                data_x[6])
  
  for (j in 2:5) {
    grid.text(
      header1[j], x = header_x[j], y = y_top,
      just = "centre",
      gp = gpar(fontfamily = font_family, fontsize = 10.2,
                fontface = "bold", col = text_col)
    )
  }
  
  for (j in 2:5) {
    grid.lines(
      x = unit(c(header_x[j] - est_width / 2,
                 header_x[j] + est_width / 2), "npc"),
      y = unit(c(y_rule, y_rule), "npc"),
      gp = gpar(col = text_col, lwd = 1.35)
    )
  }
  
  for (j in 2:5) {
    grid.text(
      header2[j], x = header_x[j], y = y_bottom,
      just = "centre",
      gp = gpar(fontfamily = font_family, fontsize = 9.8,
                fontface = "bold", col = text_col)
    )
  }
  
  grid.text(
    header2[6], x = data_x[6], y = y_bottom,
    just = "left",
    gp = gpar(fontfamily = font_family, fontsize = 9.8,
              fontface = "bold", col = text_col)
  )
  
  current_row <- 0L
  
  for (s_idx in seq_along(sections)) {
    s <- sections[[s_idx]]
    section_n <- 1L + nrow(s$rows)
    sec_y_top <- 1 - header_h - current_row * row_h
    sec_y_bottom <- sec_y_top - section_n * row_h
    sec_y_mid <- (sec_y_top + sec_y_bottom) / 2
    
    fill <- if (s_idx %% 2 == 0) stripe_fill else white_fill
    grid.rect(
      x = 0.5, y = sec_y_mid,
      width = 1, height = section_n * row_h,
      gp = gpar(fill = fill, col = NA)
    )
    
    y_group <- sec_y_top - row_h / 2
    grid.text(
      s$name,
      x = label_x,
      y = y_group,
      just = "left",
      gp = gpar(fontfamily = font_family, fontsize = 9.8, fontface = "bold", col = text_col)
    )
    grid.text(
      s$p,
      x = data_x[6],
      y = y_group,
      just = "left",
      gp = gpar(fontfamily = font_family, fontsize = 9.6, col = text_col)
    )
    
    for (i in seq_len(nrow(s$rows))) {
      y <- sec_y_top - (i + 0.5) * row_h
      r <- s$rows[i, ]
      
      grid.text(
        r$subgroup,
        x = subgroup_x,
        y = y,
        just = "left",
        gp = gpar(fontfamily = font_family, fontsize = 9.5, col = text_col)
      )
      
      vals <- c(r$ref, r$g1, r$g2, r$g3)
      for (j in 2:5) {
        grid.text(
          vals[j - 1],
          x = data_x[j],
          y = y,
          just = "left",
          gp = gpar(fontfamily = font_family, fontsize = 9.5, col = text_col)
        )
      }
    }
    
    current_row <- current_row + section_n
  }
  
  popViewport()
}


render_subgroups <- function(effects, tests, destination) {
  library(grid)
  exposure_order <- c(">15 min","5–15 min","<5 min")
  category_order <- c("Age,y","Sex","BMI,kg/m²","Education level","Healthy Diet Score",
                      "Sleep Duration","Townsend Deprivation","Physical activity")
  grDevices::cairo_pdf(destination, width=9.08, height=8.12, family="Arial", bg="white")
  on.exit(grDevices::dev.off(), add=TRUE)
  for (endpoint in c("Cross-sectional","Prospective")) {
    strata <- effects[Outcome==endpoint]
    p_table <- tests[Outcome==endpoint]
    sections <- lapply(category_order,function(category) {
      z <- strata[Stratum==category]
      z[, interval := sprintf("%.2f (%.2f to %.2f)",Effect,Lower_95CI,Upper_95CI)]
      wide <- dcast(z,Label~Exposure,value.var="interval")
      stopifnot(all(exposure_order%in%names(wide)))
      p <- p_table[Stratum==category,P_interaction]
      stopifnot(length(p)==1L)
      list(name=category, p=format.pval(p,digits=3,eps=.001),
           rows=data.frame(subgroup=wide$Label,ref="1 [reference]",
             g1=wide[[exposure_order[1L]]],g2=wide[[exposure_order[2L]]],g3=wide[[exposure_order[3L]]]))
    })
    draw_subgroup_table(sections, if(endpoint=="Cross-sectional") "OR" else "HR", "Arial", 12.69)
  }
}

render_joint <- function(eff, add, destination) {
  red <- '#851126'; pink <- '#FAEFF2'
  fmtp <- function(p) if(is.na(p)) '' else if(p<.001) '<0.001' else sprintf('%.3f',p)
  draw <- function(){
   par(mfrow=c(2,1),mar=c(.35,.05,.2,.05),oma=c(.1,.1,.1,.1),family='Arial',las=1,xpd=FALSE)
   forest <- c(.450,.560)
   xp <- function(v) forest[1]+log(v/.5)/log(6)*diff(forest)
   for(co in c('cs','pr')){
    plot.new();plot.window(xlim=c(0,1),ylim=c(0,11.55),xaxs='i',yaxs='i')
    text(.006,10.85,if(co=='cs')'A' else 'B',font=2,cex=1.9,adj=0)
    rect(.051,10.40,.995,11.30,col=red,border=NA)
    text(.063,10.85,'Subgroups',col='white',font=2,cex=1.01,adj=0)
    text(.300,10.85,if(co=='cs')'OR (95% CI)'else'HR (95% CI)',col='white',font=2,cex=1.00,adj=0)
    text(.600,10.85,expression(italic(P)~value),col='white',font=2,cex=.98)
    text(.730,10.85,'RERI (95% CI)',col='white',font=2,cex=1.00)
    text(.909,10.85,'AP (95% CI)',col='white',font=2,cex=1.00)
    rect(.051,1.0,.995,5.65,col=pink,border=NA)
    # Draw one uninterrupted reference path over both blocks, down to the axis.
    segments(xp(1),.54,xp(1),9.52,lty=2,lwd=1.25)
    for(mod in c('Pack','Pheno')){
     z <- eff[cohort==co & modifier==mod][order(group)]
     stopifnot(identical(as.character(z$group),c('00','01','10','11')))
     yy <- if(mod=='Pack')c(9.14,8.16,7.18,6.20)else c(4.50,3.52,2.54,1.56)
     yh <- if(mod=='Pack')9.98 else 5.34
     text(.063,yh,if(mod=='Pack')'Smoking pack-years'else'Biological aging status',font=2,cex=.99,adj=0)
     for(i in 1:4){
      tw <- if(z$group[i]%in%c('00','01'))'Long TWFC'else'Short TWFC'
      modifier <- if(mod=='Pack')if(z$group[i]%in%c('00','10'))'pack-years <20'else'pack-years \u226520'else if(z$group[i]%in%c('00','10'))'biologically younger'else'biologically older'
      lab <- paste0(tw,' + ',modifier)
      if(strwidth(lab,cex=.94)>.232)lab <- paste0(tw,' +\n',modifier)
      stopifnot(all(strwidth(strsplit(lab,'\n')[[1]],cex=.94)<.232))
      text(.063,yy[i],lab,adj=c(0,.5),cex=.94)
      val <- if(z$reference[i])'1 [Reference]'else sprintf('%.2f (%.2f, %.2f)',z$estimate[i],z$lower[i],z$upper[i])
      text(.300,yy[i],val,adj=c(0,.5),cex=.94)
      stopifnot(strwidth(val,cex=.94)<.145)
      segments(xp(z$lower[i]),yy[i],xp(z$upper[i]),yy[i],lwd=1.35,col='black')
      points(xp(z$estimate[i]),yy[i],pch=if(z$reference[i])15 else 16,col=red,cex=1.00)
      text(.600,yy[i],fmtp(z$p[i]),cex=.94)
     }
     az <- add[cohort==co & modifier==mod]
     cy <- mean(range(yy))
     for(metric in c('RERI','AP')){
      xx <- if(metric=='RERI').730 else .909
      interval <- sprintf('%.3f (%.3f, %.3f)',az[[metric]],az[[paste0(metric,'_L')]],az[[paste0(metric,'_U')]])
      stopifnot(strwidth(interval,cex=.94)<.170)
      text(xx,cy,interval,cex=.94)
     }
    }
    ay <- .54
    segments(forest[1],ay,forest[2],ay,lwd=1.65)
    for(v in c(.5,1,2,3)){
     segments(xp(v),ay,xp(v),ay-.17,lwd=1.45)
     text(xp(v),ay-.40,as.character(v),cex=.88,font=2)
    }
   }
  }

  grDevices::cairo_pdf(destination,width=9,height=7.4,pointsize=10,family="Arial")
  on.exit(grDevices::dev.off(), add=TRUE)
  draw()
}
