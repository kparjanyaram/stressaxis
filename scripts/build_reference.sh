#!/usr/bin/env bash
# Step 1: Ensembl release 115 R64-1-1 reference and decoy-aware Salmon index (run once).
set -euo pipefail
cd "$(dirname "$0")/.."
THREADS=${1:-8}
B=https://ftp.ensembl.org/pub/release-115
mkdir -p ref && cd ref
for u in \
  $B/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz \
  $B/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz \
  $B/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.115.gtf.gz ; do
  wget -c -q "$u"
done
sha256sum Saccharomyces_cerevisiae.R64-1-1.*.gz > SHA256SUMS
zcat Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz | grep '^>' | cut -d ' ' -f1 | sed 's/>//' > decoys.txt
cat Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz > gentrome.fa.gz
zcat Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz | grep '^>' | sed -E 's/^>([^ ]+).* gene:([^ ]+).*/\1\t\2/' > tx2gene.tsv
salmon index -t gentrome.fa.gz -d decoys.txt -k 23 -i salmon_idx -p "$THREADS"
echo "transcripts: $(wc -l < tx2gene.tsv)  genes: $(cut -f2 tx2gene.tsv | sort -u | wc -l)"
rm -f gentrome.fa.gz
echo REFERENCE_DONE
