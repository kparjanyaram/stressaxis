#!/usr/bin/env bash
# Step 4: fastp trimming + read QC. Handles single- and paired-end runs, .fastq or .fastq.gz input.
# usage: run_fastp.sh INDIR OUTDIR JSON THREADS
set -euo pipefail
in=$1; out=$2; json=$3; t=$4
run=$(basename "$json" .json)
mkdir -p "$out" "$(dirname "$json")"
html="${json%.json}.html"
r1=$(ls "$in"/*_1.fastq* 2>/dev/null | head -1 || true)
r2=$(ls "$in"/*_2.fastq* 2>/dev/null | head -1 || true)
if [ -n "$r1" ] && [ -n "$r2" ]; then
  fastp -i "$r1" -I "$r2" -o "$out/R1.trim.fq.gz" -O "$out/R2.trim.fq.gz" \
        --detect_adapter_for_pe -j "$json" -h "$html" -w "$t" -R "$run" -z 1
else
  se=$(ls "$in"/*.fastq* | grep -v '_2\.fastq' | head -1)
  fastp -i "$se" -o "$out/R1.trim.fq.gz" -j "$json" -h "$html" -w "$t" -R "$run" -z 1
fi
