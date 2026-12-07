# Shared renderer for the three archived pathway diagram layouts.
draw_pathway_chord <- function(terms, edges, nodes, destination) {
  lim <- 1
  stopifnot(all(is.finite(nodes$log2FoldChange)), all(abs(nodes$log2FoldChange) <= lim))
  col_fun <- circlize::colorRamp2(c(-lim, 0, lim), c("#3C75A2", "#F6F5F0", "#BB3D53"))
  draw_chord <- function(npath) {
    selected <- terms[seq_len(npath),]
    ed <- edges[edges$Pathway_ID %in% selected$Pathway_ID,]
    gn <- nodes[nodes$Gene %in% ed$Gene,]
    # Group genes by their first selected pathway, then membership pattern and t.
    signature <- vapply(gn$Gene,function(g)paste(which(selected$Pathway_ID %in%
      ed$Pathway_ID[ed$Gene==g]),collapse='-'),character(1))
    gn <- gn[order(signature,-gn$TWFC_t,gn$Gene),]
    sectors <- c(gn$Gene,selected$Pathway_ID)
    grid_col <- c(setNames(col_fun(gn$log2FoldChange),gn$Gene),
                  setNames(selected$Pathway_color,selected$Pathway_ID))
    path_col <- setNames(selected$Pathway_color,selected$Pathway_ID)
    gaps <- c(rep(0.10,nrow(gn)-1),5,rep(0.8,npath-1),5)
    # Upper panel: chord. Lower panel: full pathway-name legend.
    layout(matrix(c(1,2),ncol=1),heights=c(0.84,
                                          0.16))
    par(mar=c(0.2,0.2,0.3,0.2),family='sans',fg='black',xpd=NA)
    circlize::circos.clear()
    circlize::circos.par(start.degree=180,clock.wise=TRUE,gap.after=gaps,
      cell.padding=c(0,0,0,0),track.margin=c(0.001,0.001),
      canvas.xlim=c(-1.28,1.55),canvas.ylim=c(-1.13,1.31),
      points.overflow.warning=FALSE)
    # Equal angular width for gene sectors prevents labels of low-degree genes
    # from colliding. Pathway sectors remain proportional to their hit counts.
    counts <- table(factor(c(ed$Gene,ed$Pathway_ID),levels=sectors))
    sector_width <- c(rep(1/nrow(gn),nrow(gn)),
      as.numeric(counts[selected$Pathway_ID])/nrow(ed))
    circlize::circos.initialize(factor(sectors,levels=sectors),
      xlim=cbind(rep(0,length(sectors)),as.numeric(counts)),sector.width=sector_width)
    circlize::circos.trackPlotRegion(ylim=c(0,1),track.height=0.14,bg.border=NA,panel.fun=function(x,y){
      sector <- circlize::CELL_META$sector.index
      if(sector %in% gn$Gene) {
        circlize::circos.text(circlize::CELL_META$xcenter,0.08,sector,facing='clockwise',
          niceFacing=TRUE,adj=c(0,0.5),cex=min(0.61,56/nrow(gn)),
          col='black',font=1)
      } else {
        circlize::circos.rect(circlize::CELL_META$xlim[1],0,circlize::CELL_META$xlim[2],1,
          col=path_col[sector],border='#888888',lwd=0.5)
      }
    })
    circlize::circos.trackPlotRegion(ylim=c(0,1),track.height=0.035,bg.border=NA,panel.fun=function(x,y){
      sector <- circlize::CELL_META$sector.index
      circlize::circos.rect(circlize::CELL_META$xlim[1],0,circlize::CELL_META$xlim[2],1,
        col=grid_col[sector],border='#888888',lwd=0.4)
    })
    used <- setNames(rep(0,length(sectors)),sectors)
    ed <- ed[order(match(ed$Gene,gn$Gene),match(ed$Pathway_ID,selected$Pathway_ID)),]
    for(i in seq_len(nrow(ed))) {
      gene <- ed$Gene[i]; path <- ed$Pathway_ID[i]
      circlize::circos.link(gene,c(used[gene],used[gene]+1),
        path,c(counts[path]-used[path]-1,counts[path]-used[path]),
        col=adjustcolor(path_col[path],alpha.f=0.48),
        border=adjustcolor('#847D7E',alpha.f=0.22),lwd=0.25)
      used[gene] <- used[gene]+1;used[path] <- used[path]+1
    }
    stopifnot(all(used==as.numeric(counts)))
    # Adjusted log2FC color legend; original t only retained for unchanged gene ordering.
    yy <- seq(-0.98,-0.48,length.out=101)
    cc <- col_fun(seq(-lim,lim,length.out=100))
    rect(1.16,yy[-101],1.22,yy[-1],col=cc,border=NA)
    rect(1.16,min(yy),1.22,max(yy),border='#777777',lwd=0.5)
    text(1.15,-0.40,expression(log[2]("fold change")),adj=c(0,0.5),cex=0.64,col='black')
    text(1.25,c(-0.98,-0.73,-0.48),labels=c(-lim,0,lim),adj=c(0,0.5),cex=0.65)
    segments(1.22,c(-0.98,-0.73,-0.48),1.24,c(-0.98,-0.73,-0.48),lwd=0.5)
    circlize::circos.clear()
    par(mar=c(0.1,0.9,0,0.4),xpd=NA)
    plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
    text(0.01,0.96,'Pathway',adj=c(0,1),font=2,cex=0.91)
    ys <- seq(0.80,0.21,length.out=npath)
    for(i in seq_len(npath)) {
      points(0.025,ys[i],pch=21,bg=selected$Pathway_color[i],col='#777777',cex=1.05,lwd=0.5)
      text(0.047,ys[i],paste(strwrap(selected$Term[i],width=84),collapse='\n'),adj=c(0,0.5),cex=0.84)
    }
    invisible(NULL)
  }

  grDevices::cairo_pdf(destination, width = 10, height = 11, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_chord(nrow(terms))
}

plot_enrichment <- function(tab, destination) {
  tab <- tab[tab[["#GeneInGOAndHitList"]] >= 3L, ]
  tab <- head(tab[order(tab$LogP, tab$Description), ], 10L)
  data <- data.frame(term = factor(tab$Description, levels = rev(tab$Description)),
                     adjusted = -tab[["Log(q-value)"]], raw = -tab$LogP,
                     hits = tab[["#GeneInGOAndHitList"]])
  p <- ggplot2::ggplot(data, ggplot2::aes(adjusted, term)) +
    ggplot2::geom_point(ggplot2::aes(size = hits, colour = raw)) +
    ggplot2::scale_y_discrete(labels = function(z) vapply(strwrap_each(z), paste, "", collapse = "\n")) +
    ggplot2::scale_size_continuous(name = "Gene count", range = c(2.5, 8)) +
    ggplot2::scale_colour_gradientn(colours = c("#3520FF", "#A420D8", "#FF2727"),
                                   name = expression(-log[10](P))) +
    ggplot2::labs(x = expression(-log[10]("Adjusted P")), y = NULL) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(aspect.ratio = 1.5, panel.grid.minor = ggplot2::element_blank())
  ggplot2::ggsave(destination, p, width = 9.2, height = 8.6, device = grDevices::cairo_pdf)
}

strwrap_each <- function(x) lapply(x, strwrap, width = 44L)

plot_hubs <- function(top10, edges, xy, destination) {
  stopifnot(setequal(xy$protein, top10$at_least_seven), !anyDuplicated(xy$protein),
            all(c(edges$source, edges$target) %in% xy$protein))
  x <- setNames(xy$new_x_svg_pt, xy$protein)
  y <- setNames(-xy$new_y_svg_pt, xy$protein)
  pdf <- grDevices::cairo_pdf
  pdf(destination, width = 5, height = 5, bg = "white")
  on.exit(grDevices::dev.off())
  par(mar = c(1, 1, 1, 1))
  plot.new()
  plot.window(range(x) + c(-48, 48), range(y) + c(-48, 48), asp = 1)
  segments(x[edges$source], y[edges$source], x[edges$target], y[edges$target],
           col = "grey50", lwd = 2 * edges$combined_score)
  symbols(x, y, circles = xy$radius_pt, inches = FALSE, add = TRUE, bg = xy$fill, fg = "black")
  text(x, y, xy$protein, font = 2)
}

plot_upset <- function(top10, destination) {
  membership <- top10$membership[rowSums(top10$membership) >= 5L, , drop = FALSE]
  pattern <- apply(membership, 1L, paste0, collapse = "")
  groups <- split(seq_along(pattern), pattern)
  columns <- membership[vapply(groups, "[[", 1L, 1L), , drop = FALSE]
  order <- order(rowSums(columns), rownames(columns), decreasing = TRUE)
  columns <- columns[order, , drop = FALSE]
  groups <- groups[order]
  n <- nrow(columns)
  algorithms <- ncol(columns)
  grDevices::cairo_pdf(destination, width = 10, height = 5.4, bg = "white")
  on.exit(grDevices::dev.off())
  layout(matrix(1:2, ncol = 1L), heights = c(2, 3))
  par(mar = c(0, 9, 1, 2))
  plot.new()
  plot.window(c(.5, n + .5), c(0, max(lengths(groups)) + 1))
  rect(seq_len(n)-.32, 0, seq_len(n)+.32, lengths(groups),
       col = ifelse(rowSums(columns) == algorithms, "#861322", "black"), border = NA)
  text(seq_len(n), lengths(groups), lengths(groups), pos = 3, cex = .8)
  axis(2, las = 1)
  mtext("Intersection size", 2, line = 2.5)
  par(mar = c(2, 9, 0, 2))
  plot.new()
  plot.window(c(.5, n + .5), c(.5, algorithms + .5))
  y <- rev(seq_len(algorithms))
  axis(2, at = y, labels = colnames(columns), las = 2, tick = FALSE)
  for (i in seq_len(n)) {
    selected <- y[columns[i, ]]
    points(rep(i, algorithms), y, pch = 16, col = "grey85")
    segments(i, min(selected), i, max(selected), lwd = 1.4)
    points(rep(i, length(selected)), selected, pch = 16)
  }
}
