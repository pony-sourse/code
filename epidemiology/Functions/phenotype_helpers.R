# FLI uses triglycerides in mg/dL, waist in cm and GGT in U/L.
ukb_fli <- function(tg_mg_dl,bmi,ggt,waist_cm) {
  ok <- is.finite(tg_mg_dl) & tg_mg_dl>0 & is.finite(bmi) & bmi>0 &
    is.finite(ggt) & ggt>0 & is.finite(waist_cm) & waist_cm>0
  fli <- rep(NA_real_,length(tg_mg_dl))
  fli[ok] <- 100*plogis(0.953*log(tg_mg_dl[ok])+0.139*bmi[ok]+0.718*log(ggt[ok])+
                         0.053*waist_cm[ok]-15.745)
  fli
}
