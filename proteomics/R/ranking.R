# Expected values are a verification contract, NEVER targets for tuning models.
rank_primary_mediators <- function(principal) {
  x <- principal[principal$primary_LASSO_selected &
                   !is.na(principal$primary_PNIE_p_bonferroni_selected) &
                   principal$primary_PNIE_p_bonferroni_selected < .05,
                 c("protein", "primary_PNIE", "primary_PNIE_lower", "primary_PNIE_upper",
                   "primary_p", "primary_PNIE_p_bonferroni_selected")]
  pos <- x[x$primary_PNIE > 0, , drop = FALSE]
  neg <- x[x$primary_PNIE < 0, , drop = FALSE]
  pos <- head(pos[order(-pos$primary_PNIE, pos$protein), , drop = FALSE], 10)
  neg <- head(neg[order(neg$primary_PNIE, neg$protein), , drop = FALSE], 10)
  pos$direction <- rep("positive", nrow(pos)); neg$direction <- rep("negative", nrow(neg))
  pos$rank <- seq_len(nrow(pos)); neg$rank <- seq_len(nrow(neg))
  rbind(pos, neg)
}
