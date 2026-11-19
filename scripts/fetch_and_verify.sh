#!/usr/bin/env bash
# Step 3: download one run and verify it.
# Primary source: NCBI SRA Open Data (S3 HTTPS) -> vdb-validate -> fasterq-dump, then the
#   spot count is checked against ENA's read_count. (ENA HTTPS measured ~40 KB/s from this
#   machine on 2026-11-19 vs ~0.7-4 MB/s for SRA S3; this is the SRA Toolkit fallback in the protocol.)
# Fallback: ENA HTTPS FASTQ with wget -c and MD5 check against ENA.
# usage: fetch_and_verify.sh RUN "url1;url2" "md5_1;md5_2" OUTDIR [ENA_READ_COUNT] [THREADS]
set -euo pipefail
run=$1; urls=$2; md5s=$3; out=$4; expected=${5:-}; t=${6:-4}
mkdir -p "$out"
src_log="$out/source.txt"

sra_route() {
  local sra="$out/$run.sra"
  curl -sSf -C - --retry 5 --retry-delay 10 -o "$sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" || return 1
  vdb-validate "$sra" 2>&1 | tail -2 || return 1
  fasterq-dump --split-3 --skip-technical -e "$t" -O "$out" -t "$out/tmp" "$sra" || return 1
  rm -rf "$sra" "$out/tmp"
  if [ -n "$expected" ]; then
    local f1 n
    f1=$(ls "$out"/*_1.fastq 2>/dev/null | head -1 || true); [ -n "$f1" ] || f1=$(ls "$out"/*.fastq | head -1)
    n=$(( $(wc -l < "$f1") / 4 ))
    if [ "$n" -ne "$expected" ]; then echo "spot count $n != ENA read_count $expected" >&2; return 1; fi
    echo "spots=$n matches ENA read_count" >> "$src_log"
  fi
  echo "source=SRA_S3 vdb-validate=ok" >> "$src_log"
}

ena_route() {
  IFS=';' read -ra U <<< "$urls"; IFS=';' read -ra M <<< "$md5s"
  : > "$out/md5.txt"
  for i in "${!U[@]}"; do
    f=$(basename "${U[$i]}")
    echo "${M[$i]}  $f" >> "$out/md5.txt"
    wget -c -q --tries=10 --timeout=60 -O "$out/$f" "${U[$i]}"
  done
  ( cd "$out" && md5sum -c md5.txt ) && echo "source=ENA_HTTPS md5=ok" >> "$src_log"
}

if ! sra_route; then
  echo "SRA route failed for $run; falling back to ENA" >&2
  rm -f "$out"/*.fastq "$out"/*.sra; rm -rf "$out/tmp"
  ena_route
fi
cat "$src_log"
