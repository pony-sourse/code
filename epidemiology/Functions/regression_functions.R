# UKB main-model formulas and model-fitting functions.
EARLY_EVENT_CUTOFF <- 1
model1_covariates <- c(
  "Age.at.recruitment",
  "Sex"
)

model2_covariates <- c(
  model1_covariates,
  "Sleep.duration",
  "Alcohol.drinker.status",
  "Ethnic.background",
  "BMI",
  "Townsend.deprivation.index",
  "IPAQ.activity.group",
  "Education",
  "Healthy.Diet.Score"
)

model3_covariates <- c(
  model2_covariates,
  "pack.year"
)

complete_case_covariates <- c(
  "TWFC",
  model3_covariates
)

as_numeric_safe <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

as_integer_safe <- function(x) {
  suppressWarnings(as.integer(as.character(x)))
}

check_allowed_codes <- function(x, allowed, variable_name, data_label) {
  observed <- sort(unique(x[!is.na(x)]))
  invalid <- setdiff(observed, allowed)

  if (length(invalid) > 0) {
    stop(
      paste0(
        data_label,
        " variable ",
        variable_name,
        " has unexpected codes: ",
        paste(invalid, collapse = ", ")
      )
    )
  }
}

prepare_analysis_data <- function(data, data_label) {

  required_variables <- c(
    "Sex",
    "Sleep.duration",
    "Alcohol.drinker.status",
    "Ethnic.background",
    "BMI",
    "Age.at.recruitment",
    "IPAQ.activity.group",
    "Townsend.deprivation.index",
    "Education",
    "pack.year",
    "Healthy.Diet.Score",
    "TWFC",
    "MASLD"
  )

  missing_variables <- setdiff(required_variables, names(data))

  if (length(missing_variables) > 0) {
    stop(
      paste0(
        data_label,
        " is missing required fields: ",
        paste(missing_variables, collapse = ", ")
      )
    )
  }

  result <- data

  result$MASLD <- as_integer_safe(result$MASLD)
  check_allowed_codes(result$MASLD, c(0L, 1L), "MASLD", data_label)

  twfc_code <- as_integer_safe(result$TWFC)
  check_allowed_codes(twfc_code, 0:3, "TWFC", data_label)

  result$TWFC <- factor(
    twfc_code,
    levels = 0:3,
    labels = c(
      "Non-smokers",
      ">15 min",
      "5-15 min",
      "<5 min"
    )
  )

  result$TWFC.score <- twfc_code

  sex_code <- as_integer_safe(result$Sex)
  check_allowed_codes(sex_code, c(1L, 2L), "Sex", data_label)

  result$Sex <- factor(
    sex_code,
    levels = c(1, 2),
    labels = c("Male", "Female")
  )

  alcohol_code <- as_integer_safe(result$Alcohol.drinker.status)
  check_allowed_codes(
    alcohol_code,
    c(1L, 2L, 3L),
    "Alcohol.drinker.status",
    data_label
  )

  result$Alcohol.drinker.status <- factor(
    alcohol_code,
    levels = c(1, 2, 3),
    labels = c("Never", "Previous", "Current")
  )

  ethnic_code <- as_integer_safe(result$Ethnic.background)
  check_allowed_codes(
    ethnic_code,
    c(0L, 1L),
    "Ethnic.background",
    data_label
  )

  result$Ethnic.background <- factor(
    ethnic_code,
    levels = c(0, 1),
    labels = c("White", "Non-white")
  )

  # IPAQ：1=Low; 2=Moderate; 3=High; 4=Not reported
  ipaq_code <- as_integer_safe(result$IPAQ.activity.group)
  check_allowed_codes(
    ipaq_code,
    c(1L, 2L, 3L, 4L),
    "IPAQ.activity.group",
    data_label
  )

  result$IPAQ.activity.group <- factor(
    ipaq_code,
    levels = c(1, 2, 3, 4),
    labels = c("Low", "Moderate", "High", "Not reported")
  )

  education_code <- as_integer_safe(result$Education)
  check_allowed_codes(
    education_code,
    c(0L, 1L),
    "Education",
    data_label
  )

  result$Education <- factor(
    education_code,
    levels = c(0, 1),
    labels = c("College or above", "Below College")
  )

  continuous_variables <- c(
    "Sleep.duration",
    "BMI",
    "Age.at.recruitment",
    "Townsend.deprivation.index",
    "pack.year",
    "Healthy.Diet.Score"
  )

  for (variable_name in continuous_variables) {
    result[[variable_name]] <- as_numeric_safe(result[[variable_name]])
  }

  result$pack.year[twfc_code == 0L] <- 0

  if ("MASLD.T" %in% names(result)) {
    result$MASLD.T <- as_numeric_safe(result$MASLD.T)
  }

  return(result)
}

#

make_complete_case_mask <- function(mids_object, data_label) {

  original_data <- prepare_analysis_data(
    mids_object$data,
    paste0(data_label, " original data")
  )

  mask <- complete.cases(
    original_data[
      ,
      complete_case_covariates,
      drop = FALSE
    ]
  )

  message(
    data_label,
    " complete covariate count: ",
    sum(mask),
    "/",
    length(mask)
  )

  return(mask)
}

make_formula <- function(outcome, covariates) {
  as.formula(
    paste(
      outcome,
      "~ TWFC +",
      paste(covariates, collapse = " + ")
    )
  )
}

logistic_formulas <- list(
  Model1 = make_formula("MASLD", model1_covariates),
  Model2 = make_formula("MASLD", model2_covariates),
  Model3 = make_formula("MASLD", model3_covariates)
)

cox_formulas <- list(
  Model1 = make_formula(
    "survival::Surv(MASLD.T, MASLD)",
    model1_covariates
  ),
  Model2 = make_formula(
    "survival::Surv(MASLD.T, MASLD)",
    model2_covariates
  ),
  Model3 = make_formula(
    "survival::Surv(MASLD.T, MASLD)",
    model3_covariates
  )
)

extract_emmeans_results <- function(fit, imputation, model_name, data) {

  emm <- emmeans::emmeans(
    fit,
    specs = ~ TWFC,
    data = data,
    type = "link"
  )

  reference_contrasts <- emmeans::contrast(
    emm,
    method = "trt.vs.ctrl",
    ref = 1,
    adjust = "none"
  )

  contrast_summary <- as.data.frame(
    summary(
      reference_contrasts,
      infer = FALSE,
      type = "link"
    )
  )

  if (nrow(contrast_summary) != 3) {
    stop(
      paste0(
        model_name,
        " must return three TWFC contrasts."
      )
    )
  }

  contrast_result <- data.frame(
    Imputation = imputation,
    Model = model_name,
    Category = c(">15 min", "5-15 min", "<5 min"),
    Estimate = contrast_summary$estimate,
    SE = contrast_summary$SE,
    stringsAsFactors = FALSE
  )

  trend_contrast <- emmeans::contrast(
    emm,
    method = list(
      "Linear trend" = c(-3, -1, 1, 3)
    ),
    adjust = "none"
  )

  trend_summary <- as.data.frame(
    summary(
      trend_contrast,
      infer = FALSE,
      type = "link"
    )
  )

  trend_result <- data.frame(
    Imputation = imputation,
    Model = model_name,
    Estimate = trend_summary$estimate[1],
    SE = trend_summary$SE[1],
    stringsAsFactors = FALSE
  )

  return(
    list(
      contrasts = contrast_result,
      trend = trend_result
    )
  )
}

extract_ph_test <- function(fit, imputation, model_name, analysis_name) {

  zph <- survival::cox.zph(
    fit,
    transform = "km",
    terms = TRUE,
    singledf = FALSE
  )

  zph_table <- as.data.frame(zph$table)
  zph_table$Term <- rownames(zph$table)
  rownames(zph_table) <- NULL

  names(zph_table) <- sub(
    pattern = "^p$",
    replacement = "P_value",
    x = names(zph_table),
    ignore.case = TRUE
  )

  zph_table$Analysis <- analysis_name
  zph_table$Model <- model_name
  zph_table$Imputation <- imputation

  first_columns <- c(
    "Analysis",
    "Model",
    "Imputation",
    "Term"
  )

  zph_table <- zph_table[
    ,
    c(
      first_columns,
      setdiff(names(zph_table), first_columns)
    ),
    drop = FALSE
  ]

  return(zph_table)
}

run_mi_analysis <- function(
    mids_object,
    model_type,
    formulas,
    analysis_name,
    complete_case_mask = NULL,
    exclude_early_events = FALSE,
    run_ph_test = FALSE
) {

  if (!model_type %in% c("logistic", "cox")) {
    stop("model_type must be logistic or cox.")
  }

  all_contrasts <- list()
  all_trends <- list()
  all_samples <- list()
  all_ph_tests <- list()

  contrast_counter <- 0
  trend_counter <- 0
  sample_counter <- 0
  ph_counter <- 0

  for (imputation_number in seq_len(mids_object$m)) {

    message(
      analysis_name,
      " imputation ",
      imputation_number,
      "/",
      mids_object$m,
      ""
    )

    completed_data <- mice::complete(
      mids_object,
      action = imputation_number
    )

    analysis_data <- prepare_analysis_data(
      completed_data,
      paste0(analysis_name, "-imp", imputation_number)
    )

    if (!is.null(complete_case_mask)) {
      if (length(complete_case_mask) != nrow(analysis_data)) {
        stop(
          paste0(
            analysis_name,
            " complete-case mask does not match cohort rows."
          )
        )
      }

      analysis_data <- analysis_data[
        complete_case_mask,
        ,
        drop = FALSE
      ]
    }

    if (exclude_early_events) {
      if (!"MASLD.T" %in% names(analysis_data)) {
        stop("MASLD.T is required for the first-year exclusion.")
      }

      early_event <- (
        analysis_data$MASLD == 1L &
          !is.na(analysis_data$MASLD.T) &
          analysis_data$MASLD.T <= EARLY_EVENT_CUTOFF
      )

      analysis_data <- analysis_data[
        !early_event,
        ,
        drop = FALSE
      ]
    }

    analysis_data <- analysis_data[
      !is.na(analysis_data$MASLD),
      ,
      drop = FALSE
    ]

    if (model_type == "cox") {
      if (!"MASLD.T" %in% names(analysis_data)) {
        stop("MASLD.T is required for Cox regression.")
      }

      analysis_data <- analysis_data[
        !is.na(analysis_data$MASLD.T) &
          analysis_data$MASLD.T > 0,
        ,
        drop = FALSE
      ]
    }

    for (model_name in names(formulas)) {

      current_formula <- formulas[[model_name]]

      fit <- if (model_type == "logistic") {
        glm(
          formula = current_formula,
          data = analysis_data,
          family = binomial(link = "logit"),
          na.action = na.omit,
          model = TRUE,
          x = TRUE,
          y = TRUE
        )
      } else {
        survival::coxph(
          formula = current_formula,
          data = analysis_data,
          ties = "efron",
          na.action = na.omit,
          model = TRUE,
          x = TRUE,
          y = TRUE
        )
      }

      emmeans_result <- extract_emmeans_results(
        fit = fit,
        imputation = imputation_number,
        data = analysis_data,
        model_name = model_name
      )

      contrast_counter <- contrast_counter + 1
      all_contrasts[[contrast_counter]] <- emmeans_result$contrasts

      trend_counter <- trend_counter + 1
      all_trends[[trend_counter]] <- emmeans_result$trend

      sample_counter <- sample_counter + 1

      n_used <- nrow(stats::model.frame(fit))

      outcome_number <- if (model_type == "logistic") {
        sum(model.response(model.frame(fit)) == 1L, na.rm = TRUE)
      } else {
        fit$nevent
      }

      all_samples[[sample_counter]] <- data.frame(
        Analysis = analysis_name,
        Model = model_name,
        Imputation = imputation_number,
        N = n_used,
        Cases_or_events = outcome_number,
        stringsAsFactors = FALSE
      )

      if (model_type == "cox" && run_ph_test) {
        ph_counter <- ph_counter + 1
        all_ph_tests[[ph_counter]] <- extract_ph_test(
          fit = fit,
          imputation = imputation_number,
          model_name = model_name,
          analysis_name = analysis_name
        )
      }

      rm(fit)
      gc(verbose = FALSE)
    }

    rm(completed_data, analysis_data)
    gc(verbose = FALSE)
  }

  contrast_data <- do.call(rbind, all_contrasts)
  trend_data <- do.call(rbind, all_trends)
  sample_data <- do.call(rbind, all_samples)

  ph_data <- if (length(all_ph_tests) > 0) {
    do.call(rbind, all_ph_tests)
  } else {
    NULL
  }

  pooled_contrasts <- list()
  pool_counter <- 0

  for (model_name in names(formulas)) {
    for (category_name in c(">15 min", "5-15 min", "<5 min")) {

      current <- contrast_data[
        contrast_data$Model == model_name &
          contrast_data$Category == category_name,
        ,
        drop = FALSE
      ]

      pooled <- pool_scalar_rubin(
        estimates = current$Estimate,
        standard_errors = current$SE
      )

      pool_counter <- pool_counter + 1

      pooled_contrasts[[pool_counter]] <- data.frame(
        Model = model_name,
        Category = category_name,
        pooled,
        stringsAsFactors = FALSE
      )
    }
  }

  pooled_contrasts <- do.call(rbind, pooled_contrasts)

  pooled_trends <- list()
  trend_pool_counter <- 0

  for (model_name in names(formulas)) {

    current <- trend_data[
      trend_data$Model == model_name,
      ,
      drop = FALSE
    ]

    pooled <- pool_scalar_rubin(
      estimates = current$Estimate,
      standard_errors = current$SE
    )

    trend_pool_counter <- trend_pool_counter + 1

    pooled_trends[[trend_pool_counter]] <- data.frame(
      Model = model_name,
      pooled,
      stringsAsFactors = FALSE
    )
  }

  pooled_trends <- do.call(rbind, pooled_trends)

  return(
    list(
      analysis_name = analysis_name,
      model_type = model_type,
      pooled_contrasts = pooled_contrasts,
      pooled_trends = pooled_trends,
      imputation_contrasts = contrast_data,
      imputation_trends = trend_data,
      sample_information = sample_data,
      ph_tests = ph_data
    )
  )
}

format_p_value <- function(p) {
  if (length(p) == 0 || is.na(p) || !is.finite(p)) {
    return("")
  }

  if (p < 0.001) {
    return("<0.001")
  }

  sprintf("%.3f", p)
}

format_effect_ci <- function(effect, lower, upper) {
  if (any(is.na(c(effect, lower, upper)))) {
    return("")
  }

  sprintf("%.2f (%.2f-%.2f)", effect, lower, upper)
}

summarize_sample_information <- function(sample_data) {

  output <- list()
  counter <- 0

  for (model_name in unique(sample_data$Model)) {

    current <- sample_data[
      sample_data$Model == model_name,
      ,
      drop = FALSE
    ]

    counter <- counter + 1

    output[[counter]] <- data.frame(
      Model = model_name,
      N_min = min(current$N),
      N_max = max(current$N),
      Outcome_min = min(current$Cases_or_events),
      Outcome_max = max(current$Cases_or_events),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, output)
}

build_forest_table <- function(result_object, effect_measure) {

  pooled_contrasts <- result_object$pooled_contrasts
  pooled_trends <- result_object$pooled_trends
  sample_summary <- summarize_sample_information(
    result_object$sample_information
  )

  model_order <- c("Model1", "Model2", "Model3")

  display_order <- c(
    "Non-smokers",
    ">15 min",
    "<5 min",
    "5-15 min"
  )

  rows <- list()
  counter <- 0

  for (model_name in model_order) {

    trend_row <- pooled_trends[
      pooled_trends$Model == model_name,
      ,
      drop = FALSE
    ]

    sample_row <- sample_summary[
      sample_summary$Model == model_name,
      ,
      drop = FALSE
    ]

    for (category_name in display_order) {

      counter <- counter + 1

      if (category_name == "Non-smokers") {
        effect <- 1
        lower <- 1
        upper <- 1
        p_value <- NA_real_
      } else {
        current <- pooled_contrasts[
          pooled_contrasts$Model == model_name &
            pooled_contrasts$Category == category_name,
          ,
          drop = FALSE
        ]

        effect <- exp(current$Estimate)
        lower <- exp(current$Lower)
        upper <- exp(current$Upper)
        p_value <- current$P_value
      }

      p_trend <- if (category_name == "Non-smokers") {
        trend_row$P_value
      } else {
        NA_real_
      }

      n_text <- if (sample_row$N_min == sample_row$N_max) {
        as.character(sample_row$N_min)
      } else {
        paste0(sample_row$N_min, "-", sample_row$N_max)
      }

      outcome_text <- if (
        sample_row$Outcome_min == sample_row$Outcome_max
      ) {
        as.character(sample_row$Outcome_min)
      } else {
        paste0(
          sample_row$Outcome_min,
          "-",
          sample_row$Outcome_max
        )
      }

      rows[[counter]] <- data.frame(
        Analysis = result_object$analysis_name,
        Model = model_name,
        TWFC_category = category_name,
        Effect_measure = effect_measure,
        Effect = effect,
        Lower_95CI = lower,
        Upper_95CI = upper,
        `Effect (95% CI)` = format_effect_ci(effect, lower, upper),
        P_value_numeric = p_value,
        `P value` = if (
          category_name == "Non-smokers"
        ) {
          "Reference"
        } else {
          format_p_value(p_value)
        },
        P_trend_numeric = p_trend,
        `P for trend` = format_p_value(p_trend),
        N = n_text,
        Cases_or_events = outcome_text,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    }
  }

  result <- do.call(rbind, rows)
  rownames(result) <- NULL

  return(result)
}

ukb_model3_covariates <- c("Age.at.recruitment","Sex","Ethnic.background","Education","Townsend.deprivation.index","BMI",
            "IPAQ.activity.group","Sleep.duration","Alcohol.drinker.status","Healthy.Diet.Score","pack.year")
prepare_ukb_model_data <- function(d, outcome, current) {
  levels0 <- c("Never",">15 min","5–15 min","<5 min")
  standard <- data.frame(y=as_numeric_safe(d$MASLD), TWFC=factor(as_numeric_safe(d$TWFC),levels=0:3,labels=levels0))
  for(v in ukb_model3_covariates) standard[[v]] <- as_numeric_safe(d[[v]])
  for(v in names(codes <- list(Sex=1:2,Ethnic.background=0:1,Education=0:1,IPAQ.activity.group=1:4,Alcohol.drinker.status=1:3))) {
    standard[[v]] <- factor(standard[[v]],levels=codes[[v]])
  }
  standard$pack.year[standard$TWFC=="Never"] <- 0
  if(outcome=="Prospective") {
    standard$years <- as_numeric_safe(d$MASLD.T)
    stopifnot(all(is.finite(standard$years) & standard$years>0))
  }
  if(current) standard <- droplevels(standard[standard$TWFC!="Never",,drop=FALSE])
  stopifnot(all(complete.cases(standard)),all(standard$y%in%0:1),all(is.finite(standard$pack.year)),
            identical(levels(standard$TWFC)[1L],if(current)">15 min" else "Never"))
  standard
}
