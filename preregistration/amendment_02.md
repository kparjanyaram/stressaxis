# Protocol Amendment 02 — Absolute floor for the replicate-correlation exclusion rule

- **Date filed:** 2026-11-19
- **Project:** StressAxis
- **Decided by:** project lead (19 Nov 2026); partner confirmation to be recorded with the 25 Nov sign-off.

## Status at time of filing (stated in full)

- One study (GSE42983) has been quantified and its **sample-level QC metrics** (reads assigned, mapping rate, library type, replicate correlation) have been seen.
- **No fold change, differential-expression result, GRI/OSI score or hypothesis result (H1–H5) has been computed or viewed** for any study. The Phase 2 contrast table is not yet available, so differential expression cannot have been run.
- The OSF preregistration has not been filed.

## What changes

`config/qc_rules.yaml`, rule 3 (replicate correlation):

| | Before (Amendment 01) | After (this amendment) |
|---|---|---|
| Replicate-correlation exclusion | Exclude if replicate correlation < study median − 3 × MAD | Exclude only if replicate correlation < study median − 3 × MAD **and** < 0.90 (absolute floor) |

The read-count (< 2,000,000 reads assigned to genes) and mapping-rate (< 50 %) rules are unchanged.

## Why

The relative rule alone fails when a study's replicates are uniformly excellent. In GSE42983 every sample's mean Spearman correlation with its replicates is between 0.955 and 0.996. The MAD is therefore about 0.002, and "3 MAD below the median" is a margin of about 0.005. The rule flagged 4 of 18 samples, including all three wild-type H2O2 samples (0.955, 0.978, 0.970). These are high-quality replicates by any conventional standard. The rule was meant to remove outlying, degraded or mislabelled samples, not good samples in a very tight study. An absolute floor of 0.90 keeps the robust relative rule for noisy studies and stops it from firing on excellent ones.

The floor value (0.90) was chosen from conventional RNA-seq replicate-quality practice, not from the GSE42983 values or any downstream result. It applies identically to every study, including those not yet processed.

## Effect on GSE42983

The 4 samples flagged only by the relative rule (GSM1054396, GSM1054397, GSM1054398, GSM1054400) are no longer excluded. Both the original and the amended decisions are kept in `data/processed/counts/qc_<study>.tsv` (columns `excluded_amendment01` and `excluded`), so readers can see the effect.

The commit hash of this file is cited in the OSF registration alongside Amendment 01 (`641b721`).
