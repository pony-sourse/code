# HC3 is used ONLY in these association screens, not in regmedint mediation.
association_design <- function(inputs) {
  C <- inputs$covariates
  q <- qr(C)
  rx <- qr.resid(q, inputs$clinical$TWFC)
  ssx <- sum(rx^2)
  if (ssx <= 0) stop("TWFC has no residual variation after covariate adjustment.")
  list(q = q, rx = rx, ssx = ssx,
       h = rowSums(qr.Q(q)^2) + rx^2 / ssx,
       df = nrow(C) - ncol(C) - 1L)
}

fit_twfc_block <- function(z, design) {
  rz <- qr.resid(design$q, z)
  beta <- as.vector(crossprod(design$rx, rz)) / design$ssx
  residual <- rz - tcrossprod(design$rx, beta)
  se <- sqrt(colSums((residual * (design$rx / design$ssx /
                                  pmax(1 - design$h, 1e-10)))^2))
  statistic <- beta / se
  logp <- log(2) + pt(-abs(statistic), df = design$df, log.p = TRUE)
  data.frame(TWFC_beta = beta, TWFC_se_HC3 = se, TWFC_statistic = statistic,
             TWFC_p = exp(logp), TWFC_log_p = logp)
}

fit_masld_one <- function(z, inputs) {
  warnings <- character()
  tryCatch({
    # The primary protein–MASLD model excludes TWFC from its adjustments.
    X <- cbind(inputs$covariates, protein = z)
    fit <- withCallingHandlers(
      glm.fit(X, inputs$clinical$MASLD, family = binomial(),
              control = glm.control(maxit = 100)),
      warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
    if (fit$rank != ncol(X)) stop("Rank-deficient logistic model")
    inv <- solve(crossprod(X, X * fit$weights))
    h <- rowSums((X %*% inv) * X) * fit$weights
    influence <- as.vector(X %*% inv[, ncol(X)])
    score_residual <- fit$residuals * fit$weights
    se <- sqrt(sum((score_residual / pmax(1 - h, 1e-10) * influence)^2))
    beta <- unname(fit$coefficients[ncol(X)])
    stat <- beta / se
    lp <- stable_normal_logp(stat)
    data.frame(MASLD_beta_logOR = beta, MASLD_se_HC3 = se,
               MASLD_statistic = stat, MASLD_p = exp(lp), MASLD_log_p = lp,
               MASLD_OR = exp(beta), MASLD_OR_lower = exp(beta - qnorm(.975) * se),
               MASLD_OR_upper = exp(beta + qnorm(.975) * se),
               MASLD_converged = isTRUE(fit$converged),
               MASLD_warning = paste(unique(warnings), collapse = " | "), MASLD_error = "")
  }, error = function(e) data.frame(
    MASLD_beta_logOR = NA_real_, MASLD_se_HC3 = NA_real_, MASLD_statistic = NA_real_,
    MASLD_p = NA_real_, MASLD_log_p = NA_real_, MASLD_OR = NA_real_,
    MASLD_OR_lower = NA_real_, MASLD_OR_upper = NA_real_, MASLD_converged = FALSE,
    MASLD_warning = paste(unique(warnings), collapse = " | "), MASLD_error = conditionMessage(e)))
}

fit_associations <- function(inputs, cfg, proteins = inputs$proteins) {
  design <- association_design(inputs)
  result <- vector("list", length(proteins))
  checkpoint <- if (!is.null(cfg$checkpoint_dir)) file.path(cfg$checkpoint_dir, "associations.rds") else NULL
  key <- checkpoint_key(inputs, cfg, list(stage = "associations", proteins = proteins))
  if (!is.null(checkpoint)) {
    saved <- read_checkpoint(checkpoint, key, cfg)
    if (!is.null(saved)) result <- saved$result
  }
  cl <- NULL
  if (!is.null(cfg$workers) && cfg$workers > 1L) {
    cl <- parallel::makePSOCKcluster(as.integer(cfg$workers))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("fit_masld_one", "stable_normal_logp"),
                            envir = environment(fit_associations))
    parallel::clusterCall(cl, function(x) {assign(".worker_inputs", x, envir = .GlobalEnv); NULL}, inputs)
  }
  worker <- function(z) fit_masld_one(z, .worker_inputs)
  environment(worker) <- globalenv()
  for (first in seq.int(1L, length(proteins), by = cfg$association_block_size)) {
    idx <- first:min(first + cfg$association_block_size - 1L, length(proteins))
    if (all(!vapply(result[idx], is.null, logical(1)))) next
    z <- read_protein_columns(inputs, proteins[idx])
    tw <- fit_twfc_block(z, design)
    jobs <- lapply(seq_along(idx), function(j) z[, j])
    ma <- do.call(rbind, if (is.null(cl)) lapply(jobs, function(v) fit_masld_one(v, inputs)) else
                     parallel::parLapply(cl, jobs, worker))
    block <- cbind(data.frame(protein = proteins[idx]), tw, ma)
    for (j in seq_along(idx)) result[[idx[j]]] <- block[j, , drop = FALSE]
    if (!is.null(checkpoint)) saveRDS(list(key = key, result = result), checkpoint)
    cat("Association screen ", max(idx), "/", length(proteins), "\n", sep = ""); flush.console()
  }
  out <- do.call(rbind, result)
  rownames(out) <- NULL
  # Use the full assay count for multiplicity adjustment.
  p <- length(inputs$proteins)
  out$TWFC_p_bonferroni <- pmin(1, out$TWFC_p * p)
  out$MASLD_p_bonferroni <- pmin(1, out$MASLD_p * p)
  out$candidate <- !is.na(out$TWFC_p_bonferroni) & !is.na(out$MASLD_p_bonferroni) &
    out$TWFC_p_bonferroni < cfg$alpha & out$MASLD_p_bonferroni < cfg$alpha & out$MASLD_converged
  out
}
