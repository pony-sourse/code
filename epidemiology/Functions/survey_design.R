positive <- function(x) !is.na(x) & is.finite(x) & x>0
base_vars <- c("Age.at.recruitment", "Sex")
extra_vars <- c("Ethnic.background", "Education", "Townsend.deprivation.index", "BMI",
                "IPAQ.activity.group", "Sleep.duration", "Alcohol.drinker.status", "Healthy.Diet.Score")
all_vars <- c("MASLD", "TWFC", base_vars, extra_vars, "pack.year")

survey_model_terms <- function(korea) {
  additional <- if (korea) setdiff(extra_vars, "Ethnic.background") else extra_vars
  model_two <- c(base_vars, additional)
  list(base_vars, model_two, c(model_two, "pack.year"))
}

survey_design_spec <- function(korea) {
  # Use the same fully adjusted analysis domain for all three models.
  list(korea = korea,
       years = if (korea) c(2016L, 2019L, 2022L) else seq.int(2005L, 2017L, 2L),
       weight = if (korea) "wt_diet" else "wt_fast")
}

design_plan <- function(spec, original, universe) {
 raw <- if(spec$korea) universe$kr else universe$us
 yrs <- spec$years
 w <- spec$weight
 stopifnot(w%in%names(raw))
 z <- raw[year%in%yrs & positive(get(w)) & !is.na(strata) & !is.na(psu) & nzchar(as.character(psu)),
    .(id=if(spec$korea) paste(year,id,sep=":") else as.character(id),
      year,
      strata=if(spec$korea)paste(year,strata,sep=":") else as.character(strata),
      psu=if(spec$korea)paste(year,psu,sep=":") else as.character(psu),
      weight_raw=get(w))]
 stopifnot(nrow(z)>0,!anyDuplicated(z$id),length(unique(z$year))==length(yrs))
 idx <- match(as.character(original$eid),z$id)
 in_domain <- !is.na(idx)
 eligible <- which(in_domain)
 zidx <- idx[eligible]
 stopifnot(length(eligible)>0,!anyNA(zidx))
 stopifnot(all(as.character(original$Survey.strata[eligible])==z$strata[zidx]),
           all(as.character(original$Survey.PSU[eligible])==z$psu[zidx]),
           all(original$Survey.year[eligible]==z$year[zidx]),
           isTRUE(all.equal(as.numeric(original[[w]][eligible]),z$weight_raw[zidx],tolerance=1e-10)))
 z[, Sample.weight:=weight_raw/length(yrs)]
 z[, In.model:=FALSE]
 z[zidx,In.model:=TRUE]
 dz <- svydesign(ids=~psu, strata=~strata, weights=~Sample.weight, nest=TRUE, data=as.data.frame(z))
 domain <- subset(dz,In.model)
 mapped <- eligible[match(domain$variables$id,z$id[zidx])]
 stopifnot(!anyNA(mapped),all(as.character(original$eid[mapped])==domain$variables$id))
 counts <- as.data.table(original[mapped,c("TWFC","MASLD"),drop=FALSE])[,.(N=.N,Cases=sum(MASLD)),by=TWFC][order(TWFC)]
 stopifnot(identical(as.integer(counts$TWFC),0:4),all(counts$Cases>0),all(counts$N-counts$Cases>0))
 list(design=domain, full=as.data.frame(z), map=mapped, n_universe=nrow(z),counts=counts, dfcom=survey::degf(domain))
}
model_columns <- function(data, idx, korea, levels=0:4) {
 z <- data[idx,all_vars,drop=FALSE]
 z$TWFC <- factor(z$TWFC,levels=levels)
 z$Sex <- factor(z$Sex,levels=1:2)
 z$Education <- factor(z$Education,levels=0:1)
 z$Ethnic.background <- factor(z$Ethnic.background,levels=0:1)
 z$IPAQ.activity.group <- factor(z$IPAQ.activity.group,levels=1:3)
 z$Alcohol.drinker.status <- factor(z$Alcohol.drinker.status,levels=1:3)
 if(korea) z$Townsend.deprivation.index <- factor(z$Townsend.deprivation.index,levels=1:4)
 z
}
prepare_survey <- function(cohort, inputs) {
  korea <- cohort == "KNHANES"
  input <- inputs[["mids"]]
  mi <- readRDS(input)
  stopifnot(mi$m == 10L, mi$iteration == 10L)
  frames <- readRDS(inputs[["design"]])
  universe <- if (korea) list(kr = frames$kr) else list(us = frames$raw)
  spec <- survey_design_spec(korea)
  plan <- design_plan(spec, mi$data, universe)
  included_years <- sort(unique(as.integer(mi$data$Survey.year[plan$map])))
  stopifnot(identical(included_years, spec$years))
  message(cohort, " verified cycle start years: ", paste(included_years, collapse = ", "))
  draws <- lapply(mice::complete(mi, "all"), model_columns, idx = plan$map, korea = korea)
  weight <- if (korea) "wt_tot/3, year-nested strata and PSU" else
    "WTSAF2YR×2 and WTSAFPRP×3.2 (common denominator), SDMVSTRA and SDMVPSU"
  list(designs = rep(list(plan$design), mi$m), draws = draws, terms = survey_model_terms(korea),
       input = input, weight = weight)
}
