validate_against_archive <- function(inputs, cfg) {
  checks <- list()
  add <- function(name, passed, detail = NULL) {
    checks[[name]] <<- list(passed = isTRUE(passed), detail = detail)
    if (!isTRUE(passed)) stop("Validation failed: ", name)
  }
  add("cohort", nrow(inputs$clinical) == 25206L && length(inputs$proteins) == 2911L &&
        sum(inputs$clinical$MASLD) == 8551L)
  add("TWFC_groups", identical(as.integer(table(factor(inputs$clinical$TWFC, levels = 0:3))),
                                c(22260L, 1437L, 1083L, 426L)))
  archive <- file.path(cfg$study_root, "results/R01")
  tw <- read.csv(file.path(archive, "twfc_associations.csv"))
  ma <- read.csv(file.path(archive, "masld_associations.csv"))
  overlap <- inputs$proteins[inputs$proteins %in% intersect(
    tw$protein[tw$p_bonferroni < cfg$alpha],
    ma$protein[ma$p_bonferroni < cfg$alpha & ma$converged])]
  add("archived_screen_counts", nrow(tw) == 2911L && nrow(ma) == 2911L &&
        sum(tw$p_bonferroni < cfg$alpha) == 684L &&
        sum(ma$p_bonferroni < cfg$alpha & ma$converged) == 1727L && length(overlap) == 448L,
      "Archive used only to identify validation candidates; NOT a new all-protein screen")
  add("archived_Bonferroni", max(abs(pmin(tw$p * 2911, 1) - tw$p_bonferroni)) < 1e-12 &&
        max(abs(pmin(ma$p * 2911, 1) - ma$p_bonferroni)) < 1e-12)
  proteins <- unique(c(head(inputs$proteins, 3), intersect(c("il6", "cxcl17", "scgb3a2"), inputs$proteins)))
  sampled <- fit_associations(inputs, cfg, proteins)
  i <- match(proteins, tw$protein); j <- match(proteins, ma$protein)
  add("sample_associations_against_archive",
      max(abs(sampled$TWFC_beta - tw$beta[i])) < 1e-9 &&
      max(abs(sampled$TWFC_se_HC3 - tw$se[i])) < 1e-9 &&
      max(abs(sampled$MASLD_beta_logOR - ma$beta[j])) < 1e-8 &&
      max(abs(sampled$MASLD_se_HC3 - ma$se[j])) < 1e-8,
      list(n_proteins_refitted = length(proteins)))
  # Independent formula-based fits and sandwich, rather than the optimized HC3.
  z <- read_protein_columns(inputs, proteins)
  rhs <- paste(deparse(cfg$covariate_formula[[2]]), collapse = " ")
  for (j in seq_along(proteins)) {
    local <- inputs$clinical; local$Z <- z[, j]
    m <- lm(as.formula(paste("Z ~ TWFC +", rhs)), data = local)
    y <- glm(as.formula(paste("MASLD ~ Z +", rhs)), data = local,
             family = binomial(), control = glm.control(maxit = 100))
    add(paste0("independent_HC3_", proteins[j]),
        abs(sqrt(sandwich::vcovHC(m, type = "HC3")["TWFC", "TWFC"]) - sampled$TWFC_se_HC3[j]) < 1e-9 &&
        abs(sqrt(sandwich::vcovHC(y, type = "HC3")["Z", "Z"]) - sampled$MASLD_se_HC3[j]) < 1e-8)
  }
  cat("Validate LASSO using ", if (cfg$reuse_archived_cv) "archived CV" else "a new CV fit", "\n", sep = "")
  lasso <- fit_lasso(inputs, overlap, cfg)
  add("selected_counts", length(lasso$branches$lambda.1se$selected) == 231L &&
        length(lasso$branches$lambda.min$selected) == 352L, lasso$action)
  md <- mediation_data(inputs)
  if (!nzchar(cfg$reference_root)) stop("Validation requires TWFC_REFERENCE_ROOT (the current regmedint result directory).")
  ref <- read.csv(file.path(cfg$reference_root, "overall_signature_effects.csv"))
  for (rule in names(lasso$branches)) {
    branch <- lasso$branches[[rule]]
    tag <- if (rule == "lambda.1se") "lambda_1se" else "lambda_min"
    refbranch <- if (rule == "lambda.1se") "primary_lambda1se" else "sensitivity_lambdamin"
    oldbeta <- read.csv(file.path(archive, "lasso", paste0("coefficients_standard_", cfg$seed, "_", tag, ".csv")))
    error <- max(abs(branch$coefficients - oldbeta$coefficient[match(overlap, oldbeta$protein)]))
    add(paste0("coefficients_", rule), error < 1e-7, list(max_abs_difference = error))
    oldscore <- read.csv(file.path(archive, "lasso", paste0("score_standard_", cfg$seed, "_", tag, ".csv")))
    stopifnot(identical(as.character(oldscore$eid), as.character(inputs$clinical$eid)))
    score_error <- max(abs(branch$score - oldscore$protein_score))
    add(paste0("score_", rule), score_error < 1e-7, list(max_abs_difference = score_error))
    now <- fit_one_mediator(branch$score, rule, md, cfg)$effects
    old <- ref[ref$branch == refbranch, ]; old <- old[match(now$effect, old$effect), ]
    error <- max(abs(as.matrix(now[, c("est", "se", "lower", "upper")]) -
                     as.matrix(old[, c("est", "se", "lower", "upper")])))
    add(paste0("overall_mediation_", rule), error < 1e-7, list(max_abs_difference = error))
  }
  oldsingle <- read.csv(file.path(cfg$reference_root, "sensitivity_lambdamin_single_mediation.csv"))
  selected <- lasso$branches$lambda.min$selected
  singles <- intersect(c("il6", "cxcl17", "scgb3a2"), selected)
  for (protein in singles) {
    fit <- fit_one_mediator(read_protein_columns(inputs, protein)[, 1], protein, md, cfg)
    row <- fit$effects[fit$effects$effect == "pnie", ]
    old <- oldsingle[match(protein, oldsingle$protein), ]
    add(paste0("individual_mediation_", protein),
        abs(row$est - old$PNIE) < 1e-8 && abs(row$se - old$PNIE_se) < 1e-8)
  }
  synthetic <- validate_synthetic_export_path(cfg)
  list(passed = all(vapply(checks, function(x) x$passed, logical(1))) && synthetic$passed,
       checks = checks, synthetic_export_path = synthetic,
       scope = list(all_2911_associations_refitted = FALSE, all_352_individual_mediators_refitted = FALSE,
                    association_proteins_refitted = length(proteins), signature_models_refitted = 2L,
                    individual_mediators_refitted = length(singles), lasso_action = lasso$action,
                    raw_QC_KNN_rerun = FALSE),
       input_sha256 = inputs$manifest,
       packages = lapply(c("glmnet", "regmedint", "sandwich"), function(p) list(package = p, version = as.character(utils::packageVersion(p)))))
}

validate_synthetic_export_path <- function(cfg) {
  # Test stage orchestration and result assembly without saving any synthetic
  # participant data. Real binary IO and numerical agreement are tested above.
  root <- getOption("twfc.code_root", NULL)
  if (is.null(root) || !dir.exists(file.path(root, "R"))) stop("Set option twfc.code_root to the code directory.")
  env <- new.env(parent = globalenv())
  for (name in c("inputs", "associations", "lasso", "mediation")) {
    sys.source(file.path(root, "R", paste0(name, ".R")), envir = env)
  }
  set.seed(104729)
  n <- 600L
  d <- data.frame(eid = seq_len(n), TWFC = rep(0:3, length.out = n),
                  Age = rnorm(n, 55, 7), Sleep = rnorm(n, 7, 1), BMI = rnorm(n, 27, 4),
                  Townsend = rnorm(n), pack = runif(n, 0, 20), diet.Score = sample(0:4, n, TRUE),
                  Sex = factor(sample(1:2, n, TRUE)), Alcohol = factor(sample(1:3, n, TRUE)),
                  Ethnic = factor(sample(0:1, n, TRUE)), IPAQ = factor(sample(1:3, n, TRUE)),
                  Education = factor(sample(0:2, n, TRUE)))
  X <- matrix(rnorm(n * 6L), n, 6L)
  X[, 1] <- X[, 1] + .7 * d$TWFC
  X[, 2] <- X[, 2] - .5 * d$TWFC
  X <- scale(X)
  colnames(X) <- paste0("synthetic_", seq_len(ncol(X)))
  d$MASLD <- rbinom(n, 1, plogis(-.4 + 1.5 * X[, 1] + 1.4 * X[, 2] + .15 * d$TWFC))
  input <- list(clinical = d, proteins = colnames(X), covariates = model.matrix(cfg$covariate_formula, d), test_matrix = X)
  env$read_protein_columns <- function(inputs, proteins) inputs$test_matrix[, proteins, drop = FALSE]
  test_cfg <- cfg
  test_cfg$study_root <- file.path(tempdir(), "nonexistent_archived_study")
  test_cfg$checkpoint_dir <- NULL
  test_cfg$reuse_archived_cv <- FALSE
  test_cfg$fold_mode <- "seed"
  test_cfg$association_block_size <- 6L
  a <- env$fit_associations(input, test_cfg)
  selected <- a$protein[a$candidate]
  stopifnot(length(selected) >= 2L)
  l <- env$fit_lasso(input, selected, test_cfg)
  m <- env$fit_mediation(input, l, test_cfg)
  result <- env$assemble_principal_table(a, l, m)
  stopifnot(nrow(result) == 6L, all(m$single$converged),
            all(is.na(result$primary_LASSO_beta[!result$candidate])),
            all(is.na(result$primary_PNIE[!result$primary_LASSO_selected])),
            max(abs(result$primary_PNIE_p_bonferroni_selected -
                      pmin(1, result$primary_p * sum(result$primary_LASSO_selected))), na.rm = TRUE) < 1e-12)
  list(passed = TRUE, fixture = "synthetic; not research estimates", n = n,
       proteins = 6L, no_synthetic_files_written = TRUE,
       tested = "association -> candidate selection -> CV -> both score branches -> mediation -> principal-table NA/correction rules")
}
