# Reconstruct the 2011 county survey design from the linked freeze.
inputs <- input_paths("CHARLS")
a <- readRDS(inputs[["design"]])
imp <- readRDS(inputs[["mids"]])
base_terms <- c("Age.at.recruitment","Sex")
base_adapted <- c(base_terms,"Education","Townsend.deprivation.index","BMI","Sleep.duration","Alcohol.drinker.status")
forms <- list("Model 1"=base_terms,"Model 2-adapted"=base_adapted,
              "Model 3-adapted"=c(base_adapted,"pack.year"))
domain_data <- a[Design.valid==TRUE,
 .(eid,Weight,County.PSU,PSU,householdID,MASLD,TWFC,Age.at.recruitment,
   IPAQ.activity.group,AlcoholLiver.restricted,Sex)]
stopifnot(nrow(domain_data)==sum(a$Design.valid),!anyDuplicated(domain_data$eid),length(imp$completed)==10L)
options(survey.lonely.psu="adjust",survey.adjust.domain.lonely=TRUE)
template <- svydesign(ids=~County.PSU,weights=~Weight,data=domain_data)

eligible <- imp$completed[[1]]
new_designs <- function(orig) lapply(imp$completed,function(d) {
 stopifnot(identical(d$eid,eligible$eid),identical(d$MASLD,eligible$MASLD),identical(d$Weight,eligible$Weight))
 z <- orig
 ix <- match(z$variables$eid,d$eid)
 z$variables$In.analysis <- !is.na(ix)
 for(v in setdiff(unique(c(unlist(forms),"TWFC","MASLD","IPAQ.activity.group")),names(domain_data))) z$variables[[v]]<-d[[v]][ix]
 z$variables$Sex <- factor(z$variables$Sex,levels=1:2)
 z$variables$Education <- factor(z$variables$Education,levels=0:1)
 z$variables$Alcohol.drinker.status <- factor(z$variables$Alcohol.drinker.status,levels=1:3)
 z$variables$IPAQ.activity.group <- factor(z$variables$IPAQ.activity.group,levels=1:3)
 z
})
designs <- new_designs(template)

charls_age_domain <- function(design) {
  keep <- with(design$variables, In.analysis & !is.na(TWFC) & Age.at.recruitment >= 45)
  keep[is.na(keep)] <- FALSE
  subset(design, keep)
}

prepared <- list(designs = lapply(designs, charls_age_domain), terms = unname(forms),
                 input = inputs[["mids"]], weight = "2011 baseline blood weight, county PSU, eligible age ≥45 domain")
prepared$draws <- lapply(prepared$designs, function(design) design$variables)
