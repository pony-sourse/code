# External Metascape/Cytoscape analyses are NOT reimplemented or relabelled as R.
# These functions consume their archived exports. They do not contact a server.
summarize_metascape_export <- function(path, q_threshold = .05) {
  x <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  needed <- c("Category", "GO", "Description", "LogP", "Log(q-value)", "#GeneInGOAndHitList")
  if (!all(needed %in% names(x))) stop("Use the archived Metascape term export, not a cluster summary.")
  keep <- x$Category %in% c("KEGG Pathway", "GO Biological Processes", "Reactome Gene Sets")
  x <- x[keep, , drop = FALSE]
  if (anyDuplicated(paste(x$Category, x$GO))) stop("Duplicate terms; resolve Summary/Member rows before counting.")
  # Preserve Metascape's P and q values and original background. Do not apply
  # a new BH correction to a preselected Top3 subset.
  x$pvalue <- 10^x$LogP
  x$padj <- 10^x[["Log(q-value)"]]
  x$significant <- is.finite(x$padj) & x$padj < q_threshold
  x
}

summarize_cytohubba_top10 <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  if (!all(c("method", "protein", "rank", "score") %in% names(x))) {
    stop("Expected harmonized cytoHubba Top10 export: method, protein, rank, score.")
  }
  if (anyNA(x[, c("method", "protein", "rank")]) || anyDuplicated(x[c("method", "protein")])) {
    stop("Missing or duplicate algorithm/protein rows.")
  }
  methods <- unique(x$method)
  if (length(methods) != 9L || any(table(x$method) != 10L)) {
    stop("Supply exactly ten exported rows from each of the nine algorithms; retain the exported tie ordering.")
  }
  membership <- outer(sort(unique(x$protein)), methods,
                      Vectorize(function(protein, method) any(x$protein == protein & x$method == method)))
  dimnames(membership) <- list(sort(unique(x$protein)), methods)
  support <- rowSums(membership)
  list(membership = membership,
       support = data.frame(protein = rownames(membership), algorithms = support),
       all_nine = names(support)[support == 9L],
       at_least_seven = names(support)[support >= 7L])
}

fit_current_smoker_trend <- function(inputs, cfg, proteins = inputs$proteins) {
  # Optional effect values for the final chord colour rings. This is a separate
  # current-smoker model (TWFC 1-3), not the primary 0-3 screening model.
  index <- which(inputs$clinical$TWFC %in% 1:3)
  d <- droplevels(inputs$clinical[index, , drop = FALSE])
  X <- cbind(inputs$covariates[index, , drop = FALSE], TWFC = d$TWFC)
  if (qr(X)$rank != ncol(X)) stop("Rank-deficient current-smoker model")
  q <- qr(X); inv <- solve(crossprod(X)); h <- rowSums(qr.Q(q)^2)
  jA <- match("TWFC", colnames(X)); influence <- as.vector(X %*% inv[, jA])
  out <- vector("list", length(proteins))
  for (j in seq_along(proteins)) {
    k <- match(proteins[j], inputs$proteins)
    z <- read_protein_columns(inputs, proteins[j])[, 1]
    y <- z[index] * inputs$normalization$sd[k] + inputs$normalization$mean[k]
    beta <- unname(qr.coef(q, y)[jA]); e <- qr.resid(q, y)
    se <- sqrt(sum((e * influence / pmax(1 - h, 1e-10))^2))
    logp <- log(2) + pt(-abs(beta / se), df = nrow(X) - ncol(X), log.p = TRUE)
    out[[j]] <- data.frame(protein = proteins[j], log2NPX_per_TWFC_score = beta,
                            se_HC3 = se, pvalue = exp(logp), log_p = logp, n = nrow(X))
  }
  do.call(rbind, out)
}
