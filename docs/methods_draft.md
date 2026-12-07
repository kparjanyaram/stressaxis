# Methods — draft (numbers filled 2026-12-07, after quantification of all studies)

> Numbers come from `logs/progress.tsv`, `data/processed/counts/qc_*.tsv`, `qc/exclusions.tsv` and `qc/concordance_summary.csv` (commit `927748b`). Remaining ⟨angle brackets⟩ depend on differential expression, which has not been run.

## Protocol amendments

The study was preregistered as a computational benchmark with a bench-validation arm (H4: catalase activity after H2O2 versus NaCl at matched IC20/IC50). Six dated amendments were filed before any fold change, differential-expression result, GRI/OSI score or hypothesis result was computed, and before the OSF preregistration was filed. Each is cited by commit hash.

| Amendment | Date | Commit | Change | Filed after seeing |
|---|---|---|---|---|
| 01 | 19 Nov 2026 | `641b721` | H4 withdrawn (time constraints); uniform reprocessing of all studies; QC thresholds, library rules and study list frozen | nothing (before any quantification) |
| 02 | 19 Nov 2026 | `5fcc751` | Replicate-correlation rule fires only if the correlation is also < 0.90 | QC metrics of GSE42983 |
| 03 | 7 Dec 2026 | `961121d` | Mapping rate < 50 % becomes a reported flag, not an exclusion; GSE331206 (*S. pastorianus* hybrid) analysed through its *S. cerevisiae* subgenome | QC metrics of all studies |
| 04 | 7 Dec 2026 | `8663d80` | The 2-million read rule counts protein-coding genes outside rRNA genes only | QC metrics of all studies |
| 05 | 7 Dec 2026 | `1dd1b16` | GRI re-specified (original weights and specification lost): growth-rate model on GSE8825 | GSE8825 format only |
| 06 | 7 Dec 2026 | `4e210a9` | H1, H2, H3, H5 re-stated (original wording lost); Phase 2 contrast table rebuilt from GEO/ENA labels | QC metrics; no fold change |

The original wording of H1, H2, H3 and H5, the Phase 2 contrast table and the GRI specification could not be recovered; they were re-stated (Amendments 05 and 06) before any fold change was computed, and are described as re-stated, not original. H4 was not tested; no in-silico substitute is reported as H4. Any analysis of catalase genes (CTT1, CTA1) is labelled exploratory. Amendments 03 and 04 were filed after sample-level QC metrics of every study had been seen. This is stated here so readers can weigh it. Every QC table keeps the decision under each rule set side by side.

## Study selection and run manifest

For each GEO series we retrieved the linked SRA BioProject and queried the ENA Portal API (`filereport`, `result=read_run`) for run accession, sample, library layout, strategy and selection, instrument, read count, FASTQ URLs and MD5 checksums (`data/metadata/runs.tsv`). Multi-lane samples were summed per GEO sample (GSM) after quantification and never treated as replicates. Inclusion decisions were made per study from this metadata only, before any fold change was examined. Runs whose library strategy was not RNA-seq (ribosome-footprint libraries deposited in the same series: GSE226082, 24 runs; PRJNA435567, 4 runs) and 3′-tag libraries were excluded. GSE276309 was excluded because cells were in stationary phase. In total 656 runs (632 GEO samples) from 8 studies were scheduled, in a fixed priority order: H2O2 studies with reads only (GSE42983, GSE226082, PRJNA435567), previously excluded candidates (GSE339192, GSE331206, GSE94495) and remaining studies (GSE312455, GSE115556).

## Read retrieval

Reads were retrieved from the NCBI SRA Open Data Program (AWS S3) as SRA files, checked with `vdb-validate` (SRA Toolkit 3.4.1), converted with `fasterq-dump --split-3 --skip-technical`, and the spot count was checked against the ENA read count. ENA HTTPS FASTQ download with MD5 verification was the fallback. ENA HTTPS throughput from the processing host was ~40 kB/s at the time, which made the planned primary route infeasible before the cut-off. All 656 runs came from SRA S3, passed `vdb-validate` and matched the ENA read count; the fallback was never needed. The source of each run is recorded in `qc/source/`. FASTQ files were deleted once a run was quantified.

Runs were processed on a laptop (WSL2 Ubuntu), except GSE115556 (391 runs), which was processed on Google Colab (free tier) because of the cut-off. Colab used the same pinned tool versions and the same scripts. Its Salmon index was rebuilt from the same reference files and checked against the laptop index's `info.json`. On Colab, Salmon's bundled jemalloc allocator crashed under the host's glibc 2.39, so it was replaced with Ubuntu's build of the same jemalloc version (5.3.0). This does not affect Salmon's output. The Colab per-run outputs were aggregated on the laptop with the same script, and the counts matched the Colab aggregation exactly.

## Read processing and quantification

Reads were trimmed and quality-filtered with fastp 1.1.0 (default quality and length filters; automatic adapter detection, plus `--detect_adapter_for_pe` for paired-end runs). Transcript abundance was estimated with Salmon 1.10.3 in selective-alignment mode against a decoy-aware index built from Ensembl release 115 R64-1-1 cDNA with the full genome as decoy (k = 23, to accommodate reads as short as 40 nt), with automatic library-type detection (`-l A`) and sequence-bias correction (`--seqBias`; `--gcBias` additionally for paired-end runs). Gene-level counts were obtained by summing transcript `NumReads` per gene (tx2gene from the cDNA headers; 6,612 transcripts, one per gene) and per GSM, and rounded to integers. Salmon collapses sequence-identical transcripts when building the index (41 duplicates, listed in `ref/salmon_idx/duplicate_clusters.tsv`), so count tables have 6,571 genes. The Salmon-inferred library type was compared with the library protocol in each study's GEO sample records, downloaded 7 December 2026 (`data/external/geo_soft/`). Each protocol was classified from its text alone as 3′-tag, stranded, unstranded or not stated (`workflow/scripts/geo_library.py`, `data/metadata/geo_library.tsv`). A sample is flagged (`libtype_flag`) if Salmon finds it unstranded while GEO says stranded (or the reverse), or if its type differs from its study's majority. Flags do not exclude.

Results:

- Inferred types agree with GEO for GSE42983 (unstranded) and for GSE94495, GSE312455 and GSE339192 (stranded). GSE115556 ("Illumina tru-seq") and PRJNA435567 (no GEO series) do not state strandedness.
- **GSE226082:** GEO describes TruSeq Stranded libraries. Five samples are stranded, but three (rad6Δ rep 2 and both rad6Δ + H2O2 samples) are effectively unstranded (about 60:40 sense:antisense), and they are flagged. GEO notes that rRNA was removed with custom oligos in some samples and Ribo-Zero in others. The flagged samples may reflect such a preparation batch, which coincides with the rad6Δ genotype.
- **GSE115556:** one sample differs from its study's majority (SF against SR); it was already excluded.
- **GSE331206:** GEO describes QuantSeq 3′ mRNA-seq FWD libraries, a 3′-tag protocol that the frozen library rule excludes. The ENA metadata used for the run manifest did not show this. The study is therefore excluded on two independent grounds: the library rule, and too few protein-coding reads (Amendment 04). All software versions are pinned in `envs/ngs.lock.yml` (Python 3.11.16, Salmon 1.10.3, fastp 1.1.0, SRA Toolkit 3.4.1, MultiQC 1.35, PyDESeq2 0.5.4). The workflow is implemented in Snakemake 9.27.2.

## Sample quality control (thresholds frozen before quantification)

Under the final rules (Amendments 02–04), a sample was excluded if either:

- it had fewer than 2 million reads assigned to protein-coding genes outside rRNA genes (the 7 ORFs inside the rDNA repeat, e.g. YLR154W-C/*TAR1*, collect rRNA reads and are not counted); or
- its replicate correlation was both more than 3 median absolute deviations below its study's median and below 0.90. Replicate correlation is the mean Spearman correlation of log counts with the other samples of the same condition.

A Salmon mapping rate below 50 % is reported as a flag (`low_mapping_rate`) but does not exclude a sample (Amendment 03). Every exclusion is logged with its reason (`qc/exclusions.tsv`). Library size, genes detected and PCA of log CPM were inspected per study. fastp and Salmon reports were aggregated with MultiQC 1.35.

Of 632 samples, 57 were excluded and **575 samples from 7 studies** were kept:

| Study | Samples | Kept | Excluded (reason) | Low mapping flagged | Median mapping | Median protein-coding reads |
|---|---|---|---|---|---|---|
| GSE42983 | 18 | 18 | 0 | 0 | 0.877 | 15.3 M |
| GSE226082 | 8 | 8 | 0 | 8 | 0.177 | 16.8 M |
| PRJNA435567 | 4 | 4 | 0 | 0 | 0.853 | 29.4 M |
| GSE339192 | 54 | 54 | 0 | 28 | 0.497 | 9.8 M |
| GSE331206 | 45 | 0 | 45 (3′-tag library: frozen library rule; and too few protein-coding reads) | 45 | 0.279 | 0.11 M |
| GSE94495 | 24 | 24 | 0 | 0 | 0.787 | 10.4 M |
| GSE312455 | 88 | 87 | 1 (replicate correlation) | 0 | 0.808 | 12.2 M |
| GSE115556 | 391 | 380 | 11 (8 replicate correlation; 2 too few reads; 1 both) | 7 | 0.740 | 6.0 M |

For comparison, the number of samples excluded under each earlier rule set: 123 under Amendment 01, 98 under Amendment 02 (including every sample of GSE226082 and GSE331206, and 28 of 54 in GSE339192), and 17 under Amendment 03. The low mapping rates in GSE226082 (rRNA-rich libraries) and GSE339192 track library composition and treatment, not library failure. Replicate correlation in these two studies is 0.96–0.996. In GSE331206, about 96 % of gene-assigned reads fall on rDNA-repeat ORFs, leaving 62,000–113,000 protein-coding reads per sample. Its replicate correlation (median 0.77) and concordance with the authors' counts (median ρ 0.29) are consistent with that.

## Concordance with deposited data

For each study with deposited gene-level values on GEO, we computed per-sample Spearman correlations between reprocessed counts and the deposited values (raw counts, normalised counts, CPM or FPKM; rank-based so the scale does not matter), matching deposited columns to samples by explicit label rules. Deposited gene names were mapped to systematic IDs with the Ensembl 115 GTF. Studies whose GEO deposit holds only coverage tracks (GSE42983, GSE226082) or that have no GEO series (PRJNA435567) have no count-level comparison. Low concordance was investigated and reported but did not cause exclusion unless a mislabelled sample was identified. No mislabelled sample was identified.

| Study | Deposited quantity | Samples matched | Median ρ | Minimum ρ | Note |
|---|---|---|---|---|---|
| GSE312455 | RSEM expected counts | 88 / 88 | 0.998 | 0.997 | |
| GSE115556 | raw counts | 295 / 391 | 0.978 | 0.969 | 96 samples absent from the deposited matrix |
| GSE94495 | FPKM | 24 / 24 | 0.665 (0.856 against our TPM) | 0.649 (0.841) | FPKM is corrected for gene length and counts are not; like-for-like (TPM vs FPKM) ρ is 0.856. The remainder is consistent with the authors' pipeline (TopHat2/Cufflinks, sacCer3). Every sample's label-assigned column is from its own condition; no mislabelling. |
| GSE331206 | normalised counts | 36 / 45 | 0.288 | 0.204 | strain W34-70 absent from the deposit; study excluded by QC (rRNA) |
| GSE339192 | counts | 30 / 54 | 0.974 | 0.958 | deposited columns are sequencing-library IDs, linked to samples through each GEO record's description (e.g. `36RZ7R_4_H_1`); 24 samples are absent from the deposit |
| GSE42983, GSE226082 | coverage tracks only | — | — | — | no count-level comparison |
| PRJNA435567 | no GEO series | — | — | — | no count-level comparison |

## Cut-off and fallback

All 8 scheduled studies were quantified by 5 December 2026, before the 6 December cut-off. No study used deposited counts as a fallback.

## Differential expression

Contrasts were defined from GEO/ENA sample labels only (`workflow/scripts/build_contrasts.py`; Amendment 06): 63 treatment-versus-control contrasts in 7 studies, using samples kept by QC. Of these, 26 are primary (wild type, no co-treatment, latest time point): 6 H2O2 and 20 other stresses. The other 37 are secondary (mutant backgrounds, cycloheximide or anchor-away co-treatment, kinase-inhibitor arm, earlier time points). Differential expression was estimated per contrast with PyDESeq2 0.5.4, with design `~ condition` (or `~ batch + condition` where a study declares batches, e.g. GSE312455), saving log2 fold change, its standard error and the Wald p-value for every gene and contrast. Fold changes were compared with the same contrasts computed from the deposited data (`workflow/scripts/fc_concordance.py`, `qc/fc_concordance.csv`), as a pipeline check that never changes a decision:

- **Method:** PyDESeq2 with the same design on deposited counts (GSE115556, GSE312455, GSE339192), or log2 FPKM ratios (GSE94495). Spearman correlation of log2 fold changes over genes with reprocessed baseMean ≥ 10.
- **Results:** 42 contrasts could be compared (≥ 2 matched samples per arm). The median ρ per study was 0.986 (GSE115556, 8 contrasts), 0.998 (GSE312455, 18), 0.980 (GSE339192, 8; minimum 0.863 for wild-type AZC) and 0.971 (GSE94495, 8). Among genes significant in both analyses, 99.8–100 % changed in the same direction.
- **Not compared (21 contrasts):** their samples are absent from the deposits: GSE115556 without inhibitor, GSE339192 Sis1 anchor-away, and wild-type DZA and NaCl.

## Downstream analyses

**Growth Rate Index (GRI), re-specified (Amendment 05).** The original frozen GRI weights and specification could not be recovered. The GRI was therefore re-specified on 7 December 2026, before any fold change was computed, using the standard growth-rate model for its training data, GSE8825 (Brauer et al. 2008; 36 chemostat cultures, six limiting nutrients × six growth rates, 0.05–0.34 h⁻¹).

- **Data handling:** probe log2 ratios (GPL884) are averaged per ORF; exact zeros and saturated values (|log2| ≥ 6.644) are treated as missing.
- **Model:** per gene, log2 ratio = α(nutrient) + β·μ, fitted by ordinary least squares (≥ 30 of 36 values present); β is tested by t-test with Benjamini–Hochberg correction.
- **Genes and weights:** the 3,199 genes with q < 0.01 that are present in the count tables form the GRI, weighted by β: 1,577 rise and 1,622 fall with growth rate. Ribosomal-protein genes have a median β of +3.1. Stress genes fall, e.g. HSP26 −17.6, HSP12 −12.7, CTT1 −9.4, CTA1 −5.5.
- **Score:** a contrast's GRI is Σβ·LFC / Σβ², the least-squares change in growth rate implied by its fold changes (h⁻¹). The number of genes used is reported with each score.
- **Validation:** leave-one-nutrient-out prediction of within-nutrient growth-rate differences gave Pearson r = 0.947 overall (0.91–0.998 per nutrient). It was reported, not used for tuning.
- **Seed:** none is needed; the procedure is deterministic (`workflow/scripts/gri.py`, `data/processed/gri/`).

Because catalase genes (CTT1, CTA1) are themselves strongly growth-rate-linked, any exploratory catalase analysis must be read against the GRI.

**Oxidative Stress Index (OSI), frozen as code (Amendment 06).** The OSI procedure was fixed in tested code (`workflow/scripts/osi.py`) before the preregistration. It is built on primary contrasts only:

1. Each contrast's fold changes are growth-adjusted by removing the GRI-predicted component (LFC − GRI·β).
2. Using training contrasts only, the 50 genes most induced and the 50 most repressed in H2O2 relative to other stresses (Welch t) form the OSI.
3. A contrast's OSI is the mean growth-adjusted LFC of the up genes minus that of the down genes.

The benchmark and all four hypothesis tests were also fixed in tested code before filing (`workflow/scripts/benchmark.py`, locked the same way):

- **Leave-one-study-out (LOSO):** every study is held out in turn; one AUROC is computed on the pooled out-of-sample OSI scores.
- **Random split:** 100 stratified 80/20 splits, seed 1214.
- **H1:** mean random AUROC minus LOSO AUROC, with a 2,000-resample bootstrap CI.
- **H2:** exact sign test on study-stressor mean GRI.
- **H3:** 1,000 label permutations, with the whole LOSO pipeline rerun each time.
- **H5:** one-sided Wilcoxon on the percentile of each H2O2 contrast against same-study, or else other-study, stress contrasts.
- **Sensitivity analyses:** arsenite and menadione counted as oxidative; OSI sizes 25 and 100 per side.
- **Exploratory:** CTT1/CTA1 fold changes against the GRI.

Building the OSI requires every contrast's GRI score, which is the H2 statistic. The code therefore refuses to run on real data until the repository carries the preregistration tag `prereg-v1.0`, so no GRI or OSI score of any contrast was computed before filing.

The GRI is applied to the new fold changes; OSI gene sets are built and frozen; the preregistration is filed (14 December 2026, tag `prereg-v1.0`) before the random-split versus leave-one-study-out (lab-level hold-out) benchmark is run.
