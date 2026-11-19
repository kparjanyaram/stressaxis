# Methods — draft (written during quantification, 2026-11-19 →)

> Numbers in ⟨angle brackets⟩ are filled from `logs/progress.tsv`, `data/processed/counts/qc_*.tsv`, `qc/exclusions.tsv` and `qc/concordance_summary.csv` after the 6 December cut-off.

## Protocol amendment

The study was preregistered as a computational benchmark with a bench-validation arm (H4: catalase activity after H2O2 versus NaCl at matched IC20/IC50). Before any hypothesis result was computed and before the OSF preregistration was filed, H4 was withdrawn through a dated protocol amendment (`preregistration/amendment_01.md`, commit `641b721`, 19 November 2026) because of time constraints. H1, H2, H3 and H5 were kept verbatim. H4 was not tested; no in-silico substitute is reported as H4. Any analysis of catalase genes (CTT1, CTA1) is labelled exploratory.

## Study selection and run manifest

For each GEO series we retrieved the linked SRA BioProject and queried the ENA Portal API (`filereport`, `result=read_run`) for run accession, sample, library layout, strategy and selection, instrument, read count, FASTQ URLs and MD5 checksums (`data/metadata/runs.tsv`). Multi-lane samples were summed per GEO sample (GSM) after quantification and never treated as replicates. Inclusion decisions were made per study from this metadata only, before any fold change was examined. Runs whose library strategy was not RNA-seq (ribosome-footprint libraries deposited in the same series: GSE226082, 24 runs; PRJNA435567, 4 runs) and 3′-tag libraries were excluded. GSE276309 was excluded because cells were in stationary phase. In total ⟨656⟩ runs from ⟨8⟩ studies were scheduled, in a fixed priority order: H2O2 studies with reads only (GSE42983, GSE226082, PRJNA435567), previously excluded candidates (GSE339192, GSE331206, GSE94495) and remaining studies (GSE312455, GSE115556).

## Read retrieval

Reads were retrieved from the NCBI SRA Open Data Program (AWS S3) as SRA files, checked with `vdb-validate` (SRA Toolkit ⟨3.4.1⟩), converted with `fasterq-dump --split-3 --skip-technical`, and the spot count was checked against the ENA read count. ENA HTTPS FASTQ download with MD5 verification was used as fallback. (ENA HTTPS throughput from the processing host was ~40 kB/s at the time, which made the planned primary route infeasible before the cut-off; the source of each run is recorded in `qc/source/`.) FASTQ files were deleted once a run was quantified.

## Read processing and quantification

Reads were trimmed and quality-filtered with fastp ⟨1.4.0⟩ (default quality and length filters; automatic adapter detection, plus `--detect_adapter_for_pe` for paired-end runs). Transcript abundance was estimated with Salmon 1.10.3 in selective-alignment mode against a decoy-aware index built from Ensembl release 115 R64-1-1 cDNA with the full genome as decoy (k = 23, to accommodate reads as short as 40 nt), with automatic library-type detection (`-l A`) and sequence-bias correction (`--seqBias`; `--gcBias` additionally for paired-end runs). Gene-level counts were obtained by summing transcript `NumReads` per gene (tx2gene from the cDNA headers; ⟨6,612⟩ transcripts, one per gene) and per GSM, and rounded to integers. The Salmon-inferred library type was compared with the GEO description; mismatches were flagged as possible mislabelling. All software versions are pinned in `envs/ngs.lock.yml`; the workflow is implemented in Snakemake ⟨9.27.2⟩.

## Sample quality control (thresholds frozen before quantification)

A sample was excluded if it had fewer than 2 million reads assigned to genes, a Salmon mapping rate below 50 %, or a replicate correlation more than 3 median absolute deviations below its study's median (replicate correlation = mean Spearman correlation of log counts with the other samples of the same condition). Every exclusion is logged with its reason (`qc/exclusions.tsv`). Library size, genes detected and PCA of log CPM were inspected per study; fastp and Salmon reports were aggregated with MultiQC ⟨version⟩. ⟨N⟩ samples were excluded.

## Concordance with deposited data

For each study with deposited gene-level values on GEO, we computed per-sample Spearman correlations between reprocessed counts and the deposited values (raw counts, normalised counts, CPM or FPKM; rank-based so the scale does not matter), matching deposited columns to samples by explicit label rules. Deposited gene names were mapped to systematic IDs with the Ensembl 115 GTF. Studies whose GEO deposit holds only coverage tracks (GSE42983, GSE226082) or that have no GEO series (PRJNA435567) have no count-level comparison. Low concordance was investigated and reported but did not cause exclusion unless a mislabelled sample was identified. Median per-sample ρ: ⟨table⟩.

## Cut-off and fallback

Reprocessing stopped on 6 December 2026. Studies not quantified by then use their deposited counts and are flagged in every table and figure: ⟨list or "none"⟩.

## Differential expression

Differential expression was estimated per study with PyDESeq2 ⟨0.5.4⟩ on the Phase 2 contrast table, with design `~ condition` (or `~ batch + condition` where a study declares batches, e.g. GSE312455), saving log2 fold change, its standard error and the Wald p-value for every gene and contrast. Fold changes were compared with those from deposited counts (Spearman, per contrast).

## Downstream analyses

Unchanged from the preregistered protocol: the frozen GRI (trained on GSE8825 microarray data) is applied to the new fold changes; OSI gene sets are built and frozen; the preregistration is filed (14 December 2026, tag `prereg-v1.0`) before the random-split versus leave-one-study-out (lab-level hold-out) benchmark is run.
