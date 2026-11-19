# Protocol Amendment 01 — Withdrawal of the bench experiment (H4) and uniform NGS reprocessing

- **Date filed:** 2026-11-19
- **Project:** StressAxis
- **Status at time of filing:** No benchmark has been run. No hypothesis result (H1–H5) has been computed or viewed on reprocessed data. No bench (wet-lab) data exist for H4. The OSF preregistration has not yet been filed.
- **Sign-off:** Partners' sign-off of this amendment, the QC thresholds (`config/qc_rules.yaml`) and the study list (`config/config.yaml`) is recorded as given (confirmed by the project lead, 2026-11-19; formal sign-off date 2026-11-25).

## 1. What changes

| Item | Before | After this amendment |
|---|---|---|
| H1, H2, H3, H5 | Computational | Unchanged; wording kept verbatim |
| H4 (H2O2 vs NaCl catalase at matched IC20/IC50) | Bench test | **Withdrawn, not tested.** Reported as withdrawn in the paper |
| Phases 6–7 (dose response, catalase, mixed models) | Planned | Removed; protocol Step 9 struck through |
| Gate 1 condition 5 (240 nm spectrophotometer) | Open | No longer applies |
| Working title | "… with Iso-Inhibition Bench Validation" | "… Benchmark of Uniformly Reprocessed *S. cerevisiae* Stress RNA-seq" |
| Positioning | Benchmark with an experimental anchor | Computational benchmark and resource; no causal claims about catalase |
| Count source | Deposited counts per study | All studies reprocessed from raw reads through one pipeline (FASTQ → fastp → Salmon, Ensembl R64-1-1 release 115 → gene counts → PyDESeq2 per study) |

## 2. Why

Time constraints: the bench experiment cannot be completed before the 31 December 2026 preprint deadline. Uniform reprocessing replaces the experimental anchor with a stronger computational one (identical processing for every study).

## 3. What is lost, stated plainly

The bench test was the only direct falsification step outside public data. Without it, OSI is validated only by how it ranks public contrasts (H5). This is stated in the abstract and the limitations.

## 4. Prohibited substitution

No in-silico "catalase" readout will be presented as H4. Any analysis of catalase genes (e.g. CTT1/CTA1 fold change against GRI across contrasts) is labelled **exploratory** and is not a test of H4.

## 5. Reprocessing cut-off and fallback (fixed now)

- Reprocessing stops on **2026-12-06**. Any study not quantified by that date uses its **deposited counts**, flagged as such in every results table and figure.
- Samples (GSMs) without public reads use deposited counts for those samples only, flagged.
- Studies are processed in the priority order fixed in `config/config.yaml`: (1) H2O2 reads-only studies, (2) previously excluded candidates, (3) remaining studies for uniformity.

## 6. Frozen decisions (before the first study is quantified)

See `config/qc_rules.yaml` (thresholds) and `data/metadata/runs.tsv` (per-run inclusion decisions, made from metadata only). In summary:

1. **Exclusion thresholds:** a sample is excluded if it has < 2,000,000 reads assigned to genes, a Salmon mapping rate < 50 %, or a replicate correlation more than 3 MAD below its study's median. Every exclusion is logged with its reason.
2. **Library types:** 3′-tag libraries (e.g. QuantSeq) and non-RNA-seq libraries (e.g. ribosome-footprint/Ribo-seq runs deposited in the same series) are excluded. PolyA, rRNA-depleted and total-RNA libraries are kept and recorded as a covariate.
3. **Study re-inclusion:** decided per study from `runs.tsv` and its metadata only, before any fold change is seen. GSE276309 stays excluded (stationary-phase cells).
4. **Concordance:** low concordance with deposited counts is reported but does not cause exclusion unless a mislabelled sample is found.
5. **Session 3 artefacts:** the frozen GRI weights and the Phase 2 contrast table are to be recovered; if they cannot be, the GRI is refit from the frozen specification with the same seed and the refit is recorded.

## 7. Timeline

| Date | Milestone |
|---|---|
| 2026-11-25 | Partners sign off this amendment, QC thresholds and study list |
| 2026-12-06 | Reprocessing cut-off |
| 2026-12-14 | OSF preregistration filed; repository tagged `prereg-v1.0`; no benchmark run before this |
| 2026-12-31 | Preprint submitted with code, Docker image and Zenodo deposit |

The commit hash of this file is cited in the OSF registration.
