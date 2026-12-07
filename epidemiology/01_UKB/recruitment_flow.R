# Verify recruitment exclusions and the selected baseline IDs using the frozen export.
suppressPackageStartupMessages({library(readxl);library(data.table)})
input <- Sys.getenv("UKB_NHB_RECRUITMENT")
baseline <- Sys.getenv("UKB_PIF_WORKBOOK")
out <- Sys.getenv("NHB_UKB_OUTPUT",file.path(getwd(),"UKB_outputs"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read <- function(x,s,cols) {
  header <- names(read_excel(x,sheet=s,n_max=0L))
  stopifnot(all(cols%in%header))
  as.data.table(read_excel(x,sheet=s,col_types=ifelse(header%in%cols,"text","skip")))
}
d <- read(input,"data",c("ID","Smoking.status","TWFC","pack.year"))
b <- read(baseline,ukb_worksheet[["cross_sectional"]],c("eid","TWFC","MASLD"))
stopifnot(!anyNA(d$ID),!anyDuplicated(d$ID),!anyNA(b$eid),!anyDuplicated(b$eid))
pack <- suppressWarnings(as.numeric(d$pack.year))
groups <- suppressWarnings(as.integer(d$TWFC))
status <- d$Smoking.status
usable <- status%in%c("Never","Current")
eligible <- status%in%"Never" | (status%in%"Current" & groups%in%1:5 & is.finite(pack) & pack>=0)
id <- match(b$eid,d$ID)
linked <- ifelse(status[id]=="Never",0L,c(3L,2L,1L,1L,1L)[match(groups[id],1:5)])
z <- data.table(Step=c("Recruitment","Former excluded","Declined excluded","Missing smoking excluded",
  "Never and current","Current invalid TWFC or pack-years","Remaining after TWFC and pack-years",
  "Remaining after FLI eligibility","Screen positive in baseline","Selected IDs outside smoking eligibility",
  "Selected IDs not linked","Selected TWFC codes missing or disagreeing",
  "Current with valid TWFC and pack-years equal to zero","Selected current with valid TWFC and pack-years equal to zero"),
  N=c(nrow(d),sum(status%in%"Previous"),sum(status%in%"Prefer not to answer"),sum(is.na(status)),
    sum(usable),sum(usable&!eligible),sum(eligible),nrow(b),sum(b$MASLD=="1"),sum(!eligible[id],na.rm=TRUE),
    sum(is.na(id)),sum(is.na(linked)|(as.integer(b$TWFC)!=linked)),
    sum(status%in%"Current" & groups%in%1:5 & pack%in%0),
    sum(status[id]%in%"Current" & groups[id]%in%1:5 & pack[id]%in%0)))

prospective <- read(input_files[["pif_workbook"]], ukb_worksheet[["prospective"]], c("eid","MASLD"))
stopifnot(!anyDuplicated(prospective$eid), all(prospective$eid %in% b$eid))
z <- rbind(z, data.table(Step = c("Prospective cohort", "Observed prospective events"),
                         N = c(nrow(prospective), sum(prospective$MASLD == "1", na.rm = TRUE))))
fwrite(z, file.path(out, "UKB_recruitment_flow.csv"))

draw_recruitment <- function(counts, destination) {
  n <- setNames(counts$N, counts$Step)
  format_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  main <- c("Recruitment", "Never and current", "Remaining after TWFC and pack-years",
            "Remaining after FLI eligibility", "Prospective cohort")
  labels <- c("UK Biobank recruitment", "Never or current smokers",
              "Eligible smoking status and TWFC", "Cross-sectional analysis",
              "Prospective analysis")
  right <- list(c("Former excluded", "Declined excluded", "Missing smoking excluded"),
                "Current invalid TWFC or pack-years", "Missing or invalid FLI", "Screen positive in baseline")
  n["Missing or invalid FLI"] <- n[main[3]] - n[main[4]]
  stopifnot(all(n[main[-length(main)]] - n[main[-1]] == vapply(right, function(x) sum(n[x]), 0)))
  grDevices::cairo_pdf(destination, width = 9, height = 5.2, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = rep(.6, 4), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, 10), c(0, 10))
  y <- seq(9.2, 1.2, length.out = length(labels))
  for (i in seq_along(right)) {
    mid <- mean(y[i:(i+1L)])
    arrows(2.55, y[i] - .5, 2.55, y[i+1L] + .5, length = .08)
    arrows(2.55, mid, 5.3, mid, length = .08)
    box_height <- if (i == 1L) .72 else .37
    rect(5.3, mid - box_height, 9.9, mid + box_height, col = "#FDF1F3", border = "#861322")
    text(7.6, mid, paste(sprintf("%s (n = %s)", right[[i]], format_n(n[right[[i]]])), collapse = "\n"), cex = .88)
  }
  rect(.1, y-.5, 5, y+.5, col = "#FFF7F0", border = "#8C4E28")
  text(2.55, y, sprintf("%s\n(n = %s)", labels, format_n(n[main])), cex = .93)
  text(2.55, .25, sprintf("Incident hospital-recorded MASLD (n = %s)",
                         format_n(n["Observed prospective events"])), cex = .85)
}
draw_recruitment(z, file.path(figure_out, "Figure_1.pdf"))
