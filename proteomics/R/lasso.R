make_folds <- function(y, seed, nfolds) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  fold <- integer(length(y))
  for (v in sort(unique(y))) {
    ii <- which(y == v)
    fold[ii] <- sample(rep(seq_len(nfolds), length.out = length(ii)))
  }
  fold
}

fit_lasso <- function(inputs, candidates, cfg) {
  x <- read_protein_columns(inputs, candidates)
  y <- inputs$clinical$MASLD
  fold <- make_folds(y, cfg$seed, cfg$folds)
  stem <- paste0("standard_", cfg$seed)
  oldfold_path <- file.path(cfg$study_root, "results/R01/lasso", paste0("folds_", stem, ".csv"))
  if (file.exists(oldfold_path)) {
    old <- read.csv(oldfold_path)
    stopifnot(identical(as.character(old$eid), as.character(inputs$clinical$eid)))
    if (cfg$fold_mode == "archived") fold <- old$fold else
      if (!identical(as.integer(fold), as.integer(old$fold))) stop("Generated folds differ from archived folds.")
  } else if (cfg$fold_mode == "archived") stop("Archived fold file unavailable.")
  if (!cfg$fold_mode %in% c("seed", "archived")) stop("Unknown fold_mode.")
  stopifnot(length(fold) == nrow(x), setequal(fold, seq_len(cfg$folds)))
  checkpoint <- if (!is.null(cfg$checkpoint_dir)) file.path(cfg$checkpoint_dir, "lasso.rds") else NULL
  key <- checkpoint_key(inputs, cfg, list(stage = "lasso", proteins = candidates,
                                         foldid = fold, reuse_cv = cfg$reuse_archived_cv))
  saved <- if (!is.null(checkpoint)) read_checkpoint(checkpoint, key, cfg) else NULL
  if (!is.null(saved)) {
    cv <- saved$cv
    action <- paste("Resumed a previously completed CV checkpoint;", saved$original_action)
  } else if (isTRUE(cfg$reuse_archived_cv)) {
    path <- file.path(cfg$study_root, "results/R01/lasso", paste0("cv_", stem, ".rds"))
    cv <- readRDS(path)
    action <- "Reused archived CV; coefficients and scores recalculated; NOT a new CV fit"
  } else {
    cv <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 1,
                            foldid = fold, type.measure = "deviance", standardize = TRUE,
                            penalty.factor = rep(1, ncol(x)), keep = FALSE, parallel = FALSE)
    action <- "Refitted cv.glmnet using fixed stratified folds"
  }
  if (!is.null(checkpoint) && is.null(saved)) saveRDS(list(key = key, cv = cv, original_action = action), checkpoint)
  stopifnot(identical(rownames(coef(cv, s = "lambda.1se"))[-1], candidates))
  branches <- lapply(c("lambda.1se", "lambda.min"), function(rule) {
    cc <- as.matrix(coef(cv, s = rule))
    beta <- cc[candidates, 1]
    raw_score <- as.vector(x %*% beta) # No intercept and no clinical covariates.
    if (!is.finite(sd(raw_score)) || sd(raw_score) <= 0) stop("Constant protein score at ", rule)
    list(rule = rule, lambda = cv[[rule]], intercept = unname(cc[1, 1]),
         coefficients = beta, selected = names(beta)[beta != 0],
         raw_score_mean = mean(raw_score), raw_score_sd = sd(raw_score),
         score = as.vector(scale(raw_score)))
  })
  names(branches) <- c("lambda.1se", "lambda.min")
  list(cv = cv, foldid = fold, branches = branches, action = action)
}
