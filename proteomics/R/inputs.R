sha256_file <- function(path) digest::digest(file = path, algo = "sha256")

read_analysis_inputs <- function(cfg) {
  relative <- c(clinical = "data/processed/analysis_epidemiology.csv",
                proteins = "data/processed/proteins.csv",
                z = "data/processed/analysis_z_columns.bin",
                normalization = "results/shared_preprocessing/normalization.csv")
  paths <- file.path(cfg$study_root, relative)
  names(paths) <- names(relative)
  if (!all(file.exists(paths))) stop("Missing inputs: ", paste(relative[!file.exists(paths)], collapse = ", "))
  d <- read.csv(paths["clinical"], check.names = FALSE)
  proteins <- read.csv(paths["proteins"], stringsAsFactors = FALSE)$protein
  normalization <- read.csv(paths["normalization"], stringsAsFactors = FALSE)
  required <- c("eid", "TWFC", "MASLD", all.vars(cfg$covariate_formula))
  stopifnot(all(required %in% names(d)), !anyNA(d[, required]),
            !anyDuplicated(d$eid), !anyDuplicated(proteins),
            is.numeric(d$TWFC), setequal(unique(d$TWFC), 0:3),
            setequal(unique(d$MASLD), 0:1),
            identical(normalization$protein, proteins),
            all(is.finite(normalization$mean)), all(normalization$sd > 0),
            file.info(paths["z"])$size == nrow(d) * length(proteins) * 8)
  for (name in cfg$factor_columns) d[[name]] <- factor(d[[name]])
  C <- model.matrix(cfg$covariate_formula, d)
  if (qr(C)$rank != ncol(C)) stop("Covariate design is rank deficient.")
  if ("qc_row" %in% names(d)) stopifnot(!is.unsorted(d$qc_row), !anyDuplicated(d$qc_row))
  manifest <- lapply(seq_along(paths), function(i) {
    list(role = names(paths)[i], relative_path = unname(relative[i]),
         bytes = unname(file.info(paths[i])$size), sha256 = sha256_file(paths[i]))
  })
  list(clinical = d, proteins = proteins, normalization = normalization,
       covariates = C, z_path = unname(paths["z"]), manifest = manifest)
}

read_protein_columns <- function(inputs, proteins) {
  index <- match(proteins, inputs$proteins)
  if (anyNA(index)) stop("Unknown protein label.")
  n <- nrow(inputs$clinical)
  con <- file(inputs$z_path, "rb")
  on.exit(close(con))
  x <- matrix(NA_real_, n, length(index), dimnames = list(NULL, proteins))
  for (j in seq_along(index)) {
    seek(con, (index[j] - 1) * n * 8, origin = "start")
    value <- readBin(con, what = "double", n = n, size = 8, endian = "little")
    if (length(value) != n || any(!is.finite(value))) stop("Invalid protein column: ", proteins[j])
    x[, j] <- value
  }
  x
}

stable_normal_logp <- function(z) log(2) + pnorm(-abs(z), log.p = TRUE)

checkpoint_key <- function(inputs, cfg, extra = NULL) {
  digest::digest(list(input_manifest = inputs$manifest,
                      implementation = cfg$implementation_sha256,
                      covariates = deparse(cfg$covariate_formula),
                      factors = cfg$factor_columns, alpha = cfg$alpha,
                      a0 = cfg$a0, a1 = cfg$a1, m_cde = cfg$m_cde,
                      R = as.character(getRversion()),
                      glmnet = as.character(utils::packageVersion("glmnet")),
                      regmedint = as.character(utils::packageVersion("regmedint")),
                      extra = extra), algo = "sha256")
}

read_checkpoint <- function(path, key, cfg) {
  if (!file.exists(path)) return(NULL)
  if (!isTRUE(cfg$resume)) stop("Checkpoint exists; use --resume after inspecting the run.")
  value <- readRDS(path)
  if (!identical(value$key, key)) stop("Checkpoint inputs/code/settings differ: ", path)
  value
}
