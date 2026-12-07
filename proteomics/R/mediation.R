mediation_data <- function(inputs) {
  C <- inputs$covariates[, -1, drop = FALSE]
  colnames(C) <- paste0("C_", make.names(colnames(C)))
  list(data = data.frame(A = inputs$clinical$TWFC, Y = inputs$clinical$MASLD,
                         M = 0, C, check.names = FALSE),
       cvar = colnames(C), c_cond = colMeans(C))
}

fit_one_mediator <- function(values, label, med_data, cfg) {
  data <- med_data$data
  data$M <- values
  warnings <- character()
  fit <- withCallingHandlers(
    regmedint::regmedint(data = data, yvar = "Y", avar = "A", mvar = "M",
                         cvar = med_data$cvar, a0 = cfg$a0, a1 = cfg$a1,
                         m_cde = cfg$m_cde, c_cond = med_data$c_cond,
                         mreg = "linear", yreg = "logistic", interaction = FALSE,
                         casecontrol = FALSE, na_omit = FALSE),
    warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
  tab <- as.data.frame(coef(summary(fit, exponentiate = FALSE)))
  stopifnot(all(c("est", "se", "Z", "p", "lower", "upper") %in% names(tab)))
  tab$p_package_printed <- tab$p
  tab$log_p <- stable_normal_logp(tab$est / tab$se)
  tab$p <- exp(tab$log_p)
  tab$effect <- rownames(tab)
  rownames(tab) <- NULL
  tab$mediator <- label
  tab$scale <- ifelse(tab$effect == "pm", "proportion", "approximate_log_OR")
  tab$OR <- ifelse(tab$effect == "pm", NA_real_, exp(tab$est))
  tab$OR_lower <- ifelse(tab$effect == "pm", NA_real_, exp(tab$lower))
  tab$OR_upper <- ifelse(tab$effect == "pm", NA_real_, exp(tab$upper))
  m <- fit$mreg_fit; y <- fit$yreg_fit
  if (!isTRUE(y$converged)) stop("Mediator outcome model did not converge: ", label)
  a <- unname(coef(m)["A"]); b <- unname(coef(y)["M"])
  value <- function(e, field) tab[match(e, tab$effect), field]
  delta_se <- sqrt(b^2 * vcov(m)["A", "A"] + a^2 * vcov(y)["M", "M"])
  stopifnot(abs(value("pnie", "est") - (cfg$a1 - cfg$a0) * a * b) < 1e-8,
            abs(value("pnie", "se") - abs(cfg$a1 - cfg$a0) * delta_se) < 1e-8)
  # Software PM uses the OR-scale decomposition, NOT log-OR PNIE / TE.
  pm <- exp(value("pnde", "est")) * expm1(value("tnie", "est")) / expm1(value("te", "est"))
  stopifnot(abs(value("pm", "est") - pm) < 1e-8)
  list(effects = tab, a = a, b = b, cprime = unname(coef(y)["A"]),
       mediator_coef = coef(m), outcome_coef = coef(y),
       mediator_vcov = vcov(m), outcome_vcov = vcov(y),
       warnings = unique(warnings), converged = TRUE)
}

single_mediator_record <- function(name, inputs, md, cfg) {
  tryCatch({
    fit <- fit_one_mediator(read_protein_columns(inputs, name)[, 1], name, md, cfg)
    pnie <- fit$effects[match("pnie", fit$effects$effect), ]
    list(fit = fit, row = data.frame(protein = name, a = fit$a, b = fit$b, PNIE = pnie$est,
         PNIE_se = pnie$se, PNIE_lower = pnie$lower, PNIE_upper = pnie$upper,
         p = pnie$p, log_p = pnie$log_p, converged = TRUE,
         warning = paste(fit$warnings, collapse = " | "), error = ""))
  }, error = function(e) list(fit = NULL, row = data.frame(protein = name,
      a = NA_real_, b = NA_real_, PNIE = NA_real_, PNIE_se = NA_real_, PNIE_lower = NA_real_,
      PNIE_upper = NA_real_, p = NA_real_, log_p = NA_real_, converged = FALSE,
      warning = "", error = conditionMessage(e))))
}

fit_mediation <- function(inputs, lasso, cfg) {
  md <- mediation_data(inputs)
  checkpoint <- if (!is.null(cfg$checkpoint_dir)) file.path(cfg$checkpoint_dir, "mediation.rds") else NULL
  key <- checkpoint_key(inputs, cfg, list(stage = "mediation",
                      coefficients = lapply(lasso$branches, `[[`, "coefficients")))
  saved <- if (!is.null(checkpoint)) read_checkpoint(checkpoint, key, cfg) else NULL
  overall <- if (!is.null(saved)) saved$overall else lapply(names(lasso$branches), function(rule) {
    fit <- fit_one_mediator(lasso$branches[[rule]]$score, paste0("signature_", rule), md, cfg)
    fit$effects$branch <- rule
    fit
  })
  names(overall) <- names(lasso$branches)
  names_union <- unique(unlist(lapply(lasso$branches, `[[`, "selected")))
  single <- vector("list", length(names_union)); fits <- vector("list", length(names_union))
  names(fits) <- names_union
  if (!is.null(saved)) {single <- saved$single; fits <- saved$fits}
  cl <- NULL
  if (!is.null(cfg$workers) && cfg$workers > 1L) {
    cl <- parallel::makePSOCKcluster(as.integer(cfg$workers))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("single_mediator_record", "fit_one_mediator",
                                 "read_protein_columns", "stable_normal_logp"),
                            envir = environment(fit_mediation))
    parallel::clusterCall(cl, function(input, med, config) {
      assign(".worker_inputs", input, envir = .GlobalEnv)
      assign(".worker_md", med, envir = .GlobalEnv)
      assign(".worker_cfg", config, envir = .GlobalEnv)
      NULL
    }, inputs, md, cfg)
  }
  worker <- function(name) single_mediator_record(name, .worker_inputs, .worker_md, .worker_cfg)
  environment(worker) <- globalenv()
  for (first in seq.int(1L, length(names_union), by = 20L)) {
    idx <- first:min(first + 19L, length(names_union))
    pending <- idx[vapply(single[idx], is.null, logical(1))]
    if (length(pending)) {
      records <- if (is.null(cl)) lapply(names_union[pending], function(name) single_mediator_record(name, inputs, md, cfg)) else
        parallel::parLapply(cl, names_union[pending], worker)
      for (j in seq_along(pending)) {
        single[[pending[j]]] <- records[[j]]$row
        fits[pending[j]] <- list(records[[j]]$fit)
      }
    }
    if (!is.null(checkpoint)) saveRDS(list(key = key, overall = overall, single = single, fits = fits), checkpoint)
    cat("Individual mediation ", max(idx), "/", length(names_union), "\n", sep = ""); flush.console()
  }
  list(overall = do.call(rbind, lapply(overall, `[[`, "effects")),
       overall_models = overall, single = do.call(rbind, single), single_models = fits,
       evaluation_covariates = md$c_cond)
}

assemble_principal_table <- function(associations, lasso, mediation) {
  out <- associations
  for (rule in names(lasso$branches)) {
    branch <- lasso$branches[[rule]]
    prefix <- if (rule == "lambda.1se") "primary_" else "sensitivity_"
    selected <- out$protein %in% branch$selected
    out[[paste0(prefix, "LASSO_selected")]] <- selected
    beta <- branch$coefficients[match(out$protein, names(branch$coefficients))]
    # NA = not entered into LASSO; 0 = candidate entered but shrunk to zero.
    out[[paste0(prefix, "LASSO_beta")]] <- beta
    index <- match(out$protein, mediation$single$protein)
    for (field in setdiff(names(mediation$single), "protein")) {
      value <- mediation$single[[field]][index]
      value[!selected] <- NA
      out[[paste0(prefix, field)]] <- value
    }
    rawp <- out[[paste0(prefix, "p")]]
    out[[paste0(prefix, "PNIE_p_bonferroni_selected")]] <- pmin(1, rawp * length(branch$selected))
    out[[paste0(prefix, "PNIE_p_bonferroni_candidates")]] <- pmin(1, rawp * sum(out$candidate))
  }
  out
}
