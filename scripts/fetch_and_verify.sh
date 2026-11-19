#!/usr/bin/env bash
# Step 3: download one run's FASTQ from ENA over HTTPS and verify MD5.
# usage: fetch_and_verify.sh RUN "url1;url2" "md5_1;md5_2" OUTDIR
set -euo pipefail
run=$1; urls=$2; md5s=$3; out=$4
mkdir -p "$out"
IFS=';' read -ra U <<< "$urls"
IFS=';' read -ra M <<< "$md5s"
[ "${#U[@]}" -eq "${#M[@]}" ] || { echo "url/md5 count mismatch for $run" >&2; exit 1; }
: > "$out/md5.txt"
for i in "${!U[@]}"; do
  f=$(basename "${U[$i]}")
  echo "${M[$i]}  $f" >> "$out/md5.txt"
  for attempt in 1 2 3; do
    wget -c -q --tries=5 --timeout=60 -O "$out/$f" "${U[$i]}" && \
      ( cd "$out" && echo "${M[$i]}  $f" | md5sum -c --quiet - ) && break
    echo "attempt $attempt failed for $f; retrying from scratch" >&2
    rm -f "$out/$f"
    [ "$attempt" -eq 3 ] && { echo "MD5/download failure: $run $f" >&2; exit 1; }
  done
done
( cd "$out" && md5sum -c md5.txt )
