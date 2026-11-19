#!/usr/bin/env bash
# Driver: process studies one at a time in frozen priority order until the 2026-12-06 cut-off.
# usage: scripts/run_pipeline.sh [JOBS]      (run inside tmux/nohup; resumable — finished runs are skipped)
set -uo pipefail
cd "$(dirname "$0")/.."
JOBS=${1:-10}
CUTOFF=$(scripts/sx python -c "import yaml;print(yaml.safe_load(open('config/config.yaml'))['cutoff_date'])")
STUDIES=$(scripts/sx python -c "
import yaml;c=yaml.safe_load(open('config/config.yaml'))
print(' '.join(s['id'] for s in sorted(c['studies'],key=lambda s:s['tier']) if s.get('include',True)))")
mkdir -p logs
P=logs/progress.tsv
[ -f "$P" ] || echo -e "timestamp\tstudy\tstatus\tdetail" > "$P"
for s in $STUDIES; do
  if [[ "$(date +%F)" > "$CUTOFF" ]]; then
    echo -e "$(date -Is)\t$s\tCUTOFF\tnot quantified by $CUTOFF; deposited counts will be used (flagged)" >> "$P"; continue
  fi
  echo -e "$(date -Is)\t$s\tSTART\t" >> "$P"
  scripts/sx snakemake -s workflow/Snakefile -j "$JOBS" --resources dl=3 --config study="$s" \
     --keep-going --rerun-incomplete --latency-wait 30 > "logs/snakemake_$s.log" 2>&1
  rc=$?
  agg=$(scripts/sx python workflow/scripts/aggregate_counts.py "$s" 2>&1 | tail -1)
  scripts/sx multiqc qc/fastp quant -o qc/multiqc -f -q -n multiqc_report.html > /dev/null 2>&1
  echo -e "$(date -Is)\t$s\t$([ $rc -eq 0 ] && echo DONE || echo PARTIAL_rc$rc)\t$agg" >> "$P"
done
echo -e "$(date -Is)\tALL\tFINISHED\t" >> "$P"
