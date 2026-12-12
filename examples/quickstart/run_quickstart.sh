#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR=""
force=false
for arg in "$@"; do
  if [[ "$arg" == --force ]]; then
    force=true
  elif [[ -z "$OUT_DIR" && -n "$arg" && "$arg" != -* ]]; then
    OUT_DIR="$arg"
  else
    echo "Usage: $0 [--force] [output-directory]" >&2
    exit 2
  fi
done

if [[ -z "$OUT_DIR" ]]; then
  OUT_DIR="$SCRIPT_DIR/output"
  rm -rf -- "$OUT_DIR"
elif [[ -d "$OUT_DIR" && "$force" == false ]]; then
  contents=$(ls -A -- "$OUT_DIR")
  if [[ -n "$contents" ]]; then
    echo "Refusing to overwrite nonempty directory: $OUT_DIR (use --force to reuse it)" >&2
    exit 1
  fi
fi

echo "[1/2] Running end-to-end CentAtom pipeline on 3-accession Quickstart panel..."
python -m centatom run \
  --manifest "$SCRIPT_DIR/panel.tsv" \
  --outdir "$OUT_DIR" \
  --window-bp 20000 \
  --refine-mode auto \
  --annotate-lib "$SCRIPT_DIR/known_repeats.fa" \
  --reference-samples accA \
  --truth-bed "$SCRIPT_DIR/truth_centromeres.bed" \
  --threads 2

echo "[2/2] Verifying expected outputs..."
for required in \
  "$OUT_DIR/refine/refined_centromeres.bed" \
  "$OUT_DIR/refine/refine_summary.tsv" \
  "$OUT_DIR/build-lib/centatom_lib.fa" \
  "$OUT_DIR/build-lib/centatom_lib_meta.tsv" \
  "$OUT_DIR/atomize/atomize_summary.tsv" \
  "$OUT_DIR/compare/pairwise_distances.tsv" \
  "$OUT_DIR/compare/turnover_by_sample.tsv" \
  "$OUT_DIR/compare/turnover_by_cluster.tsv" \
  "$OUT_DIR/plot/fig1_age_landscape.png" \
  "$OUT_DIR/plot/fig4_spatial_refinement.pdf" \
  "$OUT_DIR/plot/FIGURE_GUIDE.md"; do
  if [[ ! -s "$required" ]]; then
    echo "ERROR: Missing expected output file: $required" >&2
    exit 1
  fi
done

echo "Quickstart completed successfully. Results written to: $OUT_DIR"
