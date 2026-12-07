# Protocol Amendment 03 — Mapping rate becomes a reported flag, not an exclusion rule

- **Date filed:** 2026-12-07. The commit hash of this file is cited in the OSF registration alongside Amendments 01 (`641b721`) and 02 (`5fcc751`).
- **Project:** StressAxis
- **Decided by:** project lead (7 Dec 2026, option A for GSE331206); partner confirmation to be recorded.

## Status at time of filing (stated in full)

- **All nine studies have been quantified.** Their sample-level QC metrics (reads assigned to genes, mapping rate, library type, replicate correlation) have been seen. These are GSE42983, PRJNA435567, GSE226082, GSE339192, GSE331206, GSE94495, GSE312455 and GSE115556. GSE276309 was excluded at manifest stage (stationary phase) and was not quantified.
- **Concordance** with deposited counts has been computed for GSE115556, GSE312455 and GSE94495. Concordance never causes exclusion (frozen rule).
- **No fold change, differential-expression result, GRI/OSI score or hypothesis result (H1–H5) has been computed or viewed** for any study. The Phase 2 contrast table (`data/metadata/contrasts.tsv`) does not exist yet, so differential expression cannot have been run, and `data/processed/de/` is empty.
- The OSF preregistration has not been filed.

Unlike Amendment 02, this amendment is filed **after** QC metrics for every study were seen. That is stated here so readers can weigh it. The original decisions are kept next to the amended ones (see "Transparency" below).

## What changes

`config/qc_rules.yaml`, rule 2 (mapping rate):

| | Before (Amendments 01–02) | After (this amendment) |
|---|---|---|
| Mapping rate < 50 % | Sample excluded | Sample **flagged** (`low_mapping_rate = True`) and kept. The rate is reported per sample and per study |
| Reads assigned to genes < 2,000,000 | Excluded | Unchanged |
| Replicate correlation (median − 3 MAD and < 0.90) | Excluded | Unchanged |
| Library-type rule, multi-run summing, concordance rule | — | Unchanged |

## Why

The mapping-rate rule was meant to catch failed libraries, meaning libraries with too little usable gene-level signal. The reads-assigned rule (≥ 2 M reads assigned to genes) measures that signal directly. Mapping rate is only a proxy for it. The proxy fails when a library's composition differs from the reference transcriptome, even though the library is intact:

1. **Non-coding / rRNA-rich libraries.** GSE226082 (Tier 1, H2O2) has 90–200 M reads per sample. Only 15–20 % map to the transcriptome, yet every sample has 16.7–36.6 M reads assigned to genes, 8–18× the minimum. Excluding it removes a whole H2O2 study for having too *much* other RNA, not too little mRNA.
2. **Condition-dependent composition.** In GSE339192 every excluded sample still has 8.3–10.0 M reads assigned (4–5× the minimum). The low rates (0.44–0.50) are grouped by condition, not scattered across samples:
   - wild-type arsenite, heat shock and AZC, and every cycloheximide (+CHX) treatment, fall below 0.50;
   - unstressed, NaCl and DZA samples sit at 0.57–0.63.

   An exclusion rule that tracks the treatment removes the treatment, not bad samples. It would bias every contrast it touches.
3. **Hybrid genome.** GSE331206 profiles *S. pastorianus* (an *S. cerevisiae* × *S. eubayanus* hybrid). Only the *S. cerevisiae* subgenome maps to the R64-1-1 reference, so the rate (0.20–0.39) reflects genome content, not library failure. The authors' own deposited matrix is *S. cerevisiae* counts only (`GSE331206_norm_counts_Scerevisiae.csv.gz`).

The read-count floor (2 M) and the replicate-correlation rule still remove genuinely thin or outlying samples.

No new threshold value is introduced. The change removes a proxy rule and keeps the direct one. So no number was chosen from the observed data.

## GSE331206: how the hybrid is handled

GSE331206 is kept, using *S. cerevisiae*-subgenome counts, the same quantity the authors deposited.

- Its organism is recorded as a study-level covariate in `config/config.yaml`: `organism: "S. pastorianus (S. cerevisiae subgenome)"`.
- Every primary result is also reported with GSE331206 left out.
- No separate hybrid reference is built, so the single-reference design is kept.

The alternative considered was excluding the whole study on metadata alone (organism not *S. cerevisiae*). It was rejected because the subgenome counts are the quantity the original authors analysed, and dropping the study would discard 44 samples that pass the read-count rule.

## Effect

Counts of excluded samples, before and after. Replicate correlation for GSE226082 and GSE331206 is computed when the studies are re-aggregated; before this amendment their aggregation stopped early because no sample passed.

| Study | Samples | Excluded before | Excluded only by mapping rate | Excluded after (expected) |
|---|---|---|---|---|
| GSE42983 | 18 | 0 | 0 | 0 |
| PRJNA435567 | 4 | 0 | 0 | 0 |
| GSE94495 | 24 | 0 | 0 | 0 |
| GSE312455 | 88 | 1 | 0 | 1 |
| GSE115556 | 391 | 16 | 5 | 11 |
| GSE339192 | 54 | 28 | 28 | 0 + any replicate-correlation exclusions |
| GSE226082 | 8 | 8 | 8 | 0 + any replicate-correlation exclusions |
| GSE331206 | 45 | 45 | 44 | 1 (GSM9741954, 1.93 M reads assigned) + any replicate-correlation exclusions |

Final numbers are taken from the re-aggregated `qc_<study>.tsv` files and reported in the Methods.

## Transparency

- `data/processed/counts/qc_<study>.tsv` keeps all three decisions side by side:
  - `excluded_amendment01`: original rules;
  - `excluded_amendment02`: after Amendment 02, i.e. the decision before this amendment;
  - `excluded`: after this amendment.

  The `low_mapping_rate` flag is a separate column.
- A sensitivity analysis is pre-specified. Every primary result (H1–H3, H5) is also reported with the Amendment 02 exclusions. Any conclusion that changes between the two is reported as such.
