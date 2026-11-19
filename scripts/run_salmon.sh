#!/usr/bin/env bash
# Step 5: Salmon quantification against the shared decoy-aware index, library type inferred (-l A).
# usage: run_salmon.sh INDEX TRIMDIR OUTDIR THREADS
set -euo pipefail
idx=$1; trim=$2; out=$3; t=$4
tx2gene="$(dirname "$idx")/tx2gene.tsv"
if [ -f "$trim/R2.trim.fq.gz" ]; then
  reads=(-1 "$trim/R1.trim.fq.gz" -2 "$trim/R2.trim.fq.gz")
  bias=(--seqBias --gcBias)
else
  reads=(-r "$trim/R1.trim.fq.gz")
  bias=(--seqBias)   # --gcBias is beta for single-end in Salmon 1.10; not used
fi
salmon quant -i "$idx" -l A "${reads[@]}" -g "$tx2gene" --validateMappings "${bias[@]}" \
  -p "$t" -o "$out" --quiet
test -s "$out/quant.genes.sf"
