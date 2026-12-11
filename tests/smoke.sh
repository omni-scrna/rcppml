#!/bin/sh
# One runnable check: both entrypoints against a real normalized_selected.h5.
#
#   tests/smoke.sh path/to/<dataset>_normalized_selected.h5
#
# Run from the module root, in the rcppml env.
set -eu
cd "$(dirname "$0")/.."
H5=${1:?usage: tests/smoke.sh <normalized_selected.h5>}
OUT=$(mktemp -d)
trap 'rm -rf "$OUT"' EXIT

for e in pca nmf; do
  case $e in pca) knob="--solver lanczos" ;; nmf) knob="--loss mse" ;; esac
  Rscript $e.R --normalized_selected_h5 "$H5" $knob \
    --n_components 10 --random_seed 42 --backend cpu \
    --output embedding_tsv="$OUT/${e}_embedding.tsv" \
    --output loadings_tsv="$OUT/${e}_loadings.tsv"
done

# The stage contract: two TSVs, cell_id/gene_id key plus PC1..PC10, no NaNs.
Rscript -e '
  for (f in c("pca_embedding", "pca_loadings", "nmf_embedding", "nmf_loadings")) {
    d <- read.delim(file.path("'"$OUT"'", paste0(f, ".tsv")), check.names = FALSE)
    stopifnot(nrow(d) > 0, ncol(d) == 11, colnames(d)[11] == "PC10",
              !anyNA(d), is.character(d[[1]]))
    cat("OK", f, nrow(d), "x", ncol(d), "\n")
  }'
echo "smoke OK"
