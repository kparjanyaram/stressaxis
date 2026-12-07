# Protocol Amendment 04 — Read-count rule counts protein-coding reads outside rRNA genes

- **Date filed:** 2026-12-07. The commit hash of this file is cited in the OSF registration alongside Amendments 01 (`641b721`), 02 (`5fcc751`) and 03 (`961121d`).
- **Project:** StressAxis
- **Decided by:** project lead (7 Dec 2026); partner confirmation to be recorded.

## Status at time of filing (stated in full)

- Same as Amendment 03, filed earlier the same day. All studies are quantified and their sample-level QC metrics have been seen. Concordance with deposited counts has been computed.
- **No fold change, differential-expression result, GRI/OSI score or hypothesis result (H1–H5) has been computed or viewed.** `data/metadata/contrasts.tsv` does not exist, and `data/processed/de/` is empty.
- The OSF preregistration has not been filed.

## What changes

`config/qc_rules.yaml`, rule 1 (reads assigned to genes):

| | Before (Amendments 01–03) | After (this amendment) |
|---|---|---|
| Quantity compared with the 2,000,000 threshold | Sum of Salmon NumReads over **all** genes | Sum over **protein-coding genes that do not overlap an rRNA gene** (Ensembl 115 `gene_biotype`; overlap on the same chromosome) |
| Threshold | 2,000,000 | Unchanged |
| All other rules | — | Unchanged |

The genes removed from the count are the 7 ORFs inside the rDNA repeat on chromosome XII:

- YLR154W-A, YLR154W-B, YLR154W-C (*TAR1*), YLR154W-E, YLR154W-F, YLR154C-G and YLR154C-H.

Every other protein-coding gene is counted. The gene counts themselves (`counts_<study>.tsv`) are unchanged, because this rule only decides which samples pass QC.

## Why

The rule is meant to ensure enough **mRNA** signal per sample. The ORFs embedded in the rDNA repeat (e.g. *TAR1*, antisense to the 25S rRNA) collect rRNA reads, so in rRNA-contaminated libraries they inflate the count without adding mRNA signal.

This was found while investigating GSE331206 after Amendment 03:

- about 96 % of its reads assigned to genes fall on rDNA-repeat ORFs;
- each sample has only 62,000–113,000 protein-coding reads, 18–32× below the threshold;
- consistent with that, its median replicate correlation is 0.77 (other studies ~0.99), and its concordance with the authors' own counts is 0.29, while the authors' replicates agree at 0.95.

The rule as written was satisfied by rRNA, which defeats its purpose. This amendment closes that gap. No threshold value changes, and the gene set is defined from annotation (biotype and rRNA overlap), not from any sample's values.

## Effect

The share of counts on rDNA-repeat ORFs is at most 0.5 % in every study except GSE226082 (median 4 %, maximum 25 %) and GSE331206 (96 %). It is also high in 3 GSE115556 samples, which were already excluded.

| Study | Excluded under Amendment 03 | Excluded under this amendment |
|---|---|---|
| GSE331206 | 5 / 45 | 45 / 45: no sample reaches 2 M protein-coding reads; the study contributes no samples |
| GSE226082 | 0 / 8 | 0 / 8 (13.5–17 M+ protein-coding reads) |
| All other studies | unchanged | unchanged |

GSE331206 therefore leaves the analysis through the frozen read-count rule, not through a study-level judgement. Amendment 03's handling of it (option A: *S. cerevisiae*-subgenome counts) is kept on record but has no samples left to apply to. The planned sensitivity analysis without GSE331206 becomes unnecessary and is dropped.

## Transparency

`qc_<study>.tsv` keeps:

- `reads_assigned_all_genes` (old definition) and `reads_assigned_to_genes` (new definition);
- the decisions `excluded_amendment01`, `excluded_amendment02`, `excluded_amendment03` and `excluded` (current), each with its reason where applicable.
