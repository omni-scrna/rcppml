#!/usr/bin/env Rscript
# PCA module (RcppML-backed) for omnibenchmark.
#
# RcppML::svd() takes the gene-by-cell matrix as-is: `center = TRUE` subtracts
# *row* means, i.e. per-gene means, which is the standard scRNA PCA convention
# the sibling modules (scanpy / scrapper / irlba) also use. No transpose, so
# sparsity survives.
#
# With A (genes x cells) = u d v', u is genes x k and v is cells x k:
#   scores   = v %*% diag(d)   (cells x k)
#   loadings = u               (genes x k)
# That is the mirror of the cells-as-rows modules, where u and v swap roles.
#
# --solver is RcppML's `method`. The two of interest here:
#   lanczos  unconstrained Lanczos bidiagonalisation
#   krylov   Krylov-Seeded Projected Refinement, block: all k factors at once

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(obkit)
})

source("src/rcppml.R")

args <- cli_schema("src/common/schema/PCA.json") |>
  cli_params(
    solver = cli_param("character",
                       choices = c("lanczos", "krylov", "irlba", "randomized", "deflation")),
    n_components = "integer",
    random_seed = "integer",
    backend = cli_param("character", choices = BACKENDS)
  ) |>
  cli_outputs("embedding_tsv", "loadings_tsv") |>
  cli_parse()

run_pca <- function(X, args) {
  fit <- RcppML::svd(X, k = args$n_components, center = TRUE,
                     method = args$solver, seed = args$random_seed,
                     resource = args$backend,
                     threads = omp_threads(), verbose = TRUE)
  list(embedding = fit@v %*% diag(fit@d, nrow = length(fit@d)),
       loadings  = fit@u)
}

main <- function() {
  print_cmdline()
  print_args(args)
  load_rcppml()
  args$backend <- resolve_backend(args$backend)   # before the matrix read, not after
  m <- read_tenx(args$normalized_selected_h5)

  res <- run_pca(m, args)
  rownames(res$embedding) <- colnames(m)
  rownames(res$loadings)  <- rownames(m)
  write_factors(res$embedding, res$loadings, args)
}

if (sys.nframe() == 0L) main()
