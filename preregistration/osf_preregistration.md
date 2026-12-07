# OSF preregistration — final text (to be filed 14 Dec 2026, then tag `prereg-v1.0`)

**Title:** StressAxis: a preregistered benchmark of uniformly reprocessed *Saccharomyces cerevisiae* stress RNA-seq.

**Status:**
- Prepared 7 Dec 2026 from the committed amendments.
- Section 6 was approved by the project lead on 7 Dec 2026.
- The partner approved Amendments 03–06 on 7 Dec 2026 (`preregistration/signoffs.md`).
- Next: file on OSF, then tag the repository `prereg-v1.0` at the filed commit.

## 1. What has and has not been done at filing

| Done (committed, cited by hash) | Not done (nothing computed or viewed) |
|---|---|
| Uniform reprocessing of 8 studies, QC (575 samples, 7 studies kept) | GRI score of any contrast |
| Read- and fold-change concordance with deposited data | OSI gene set from real data; OSI score of any contrast |
| PyDESeq2 for 63 contrasts (`data/processed/de/`) | Any AUROC, rank, split or permutation result |
| GRI re-specified and fitted on GSE8825 (training data only) | Any H1, H2, H3 or H5 statistic |

The OSI code (`workflow/scripts/osi.py`) refuses to run before the `prereg-v1.0` tag exists.

## 2. Amendments (all filed before any hypothesis result)

| # | Commit | Summary |
|---|---|---|
| 01 | `641b721` | H4 (bench catalase test) withdrawn; uniform reprocessing; QC rules, library rules and study list frozen |
| 02 | `5fcc751` | Replicate-correlation rule needs correlation < 0.90 as well |
| 03 | `961121d` | Mapping rate < 50 % becomes a flag, not an exclusion |
| 04 | `8663d80` | 2 M read rule counts protein-coding genes outside rRNA genes |
| 05 | `1dd1b16` | GRI re-specified after loss (growth-rate model on GSE8825) |
| 06 | `4e210a9` | H1, H2, H3, H5 re-stated after loss; contrast table rebuilt from GEO/ENA labels |

Amendments 05 and 06 replace lost originals and are described as re-stated, not original.

## 3. Data

| | Count | Source |
|---|---|---|
| Runs reprocessed | 656 | 8 studies; `data/metadata/runs.tsv` |
| Samples kept by QC | 575 | 7 studies; `data/processed/counts/qc_*.tsv` |
| Contrasts | 63 | `data/metadata/contrasts.tsv` |
| Primary contrasts | 26 | 6 H2O2 (GSE42983, GSE226082, PRJNA435567, and GSE312455 ×3 backgrounds); 20 other stresses |

GSE331206 is excluded (3′-tag library; too few protein-coding reads).

## 4. Indices

- **GRI:** Amendment 05; `workflow/scripts/gri.py`; weights `data/processed/gri/gri_weights.tsv` (3,199 genes).
- **OSI:** Amendment 06 and `workflow/scripts/osi.py`:
  - built on primary contrasts only;
  - growth-adjusted LFC − GRI·β;
  - 50 up and 50 down genes by Welch t (oxidative vs other stress), using training contrasts only;
  - score = mean(up) − mean(down).

## 5. Hypotheses

As filed in Amendment 06; the full text is in `preregistration/amendment_06.md`.

- **H1:** random-split AUROC exceeds leave-one-study-out AUROC by ≥ 0.05 (95 % CI excludes 0).
- **H2:** more than half of study-stressor units have GRI < 0 (one-sided exact sign test, p < 0.05).
- **H3:** leave-one-study-out AUROC of the growth-adjusted OSI > 0.5 (permutation p < 0.05).
- **H5:** H2O2 contrasts rank above other stresses within held-out H2O2 studies (median percentile > 0.5, one-sided Wilcoxon, p < 0.05).
- **H4:** withdrawn (Amendment 01); not tested and not substituted.

## 6. Clarifications fixed at filing (no data seen; approved by the project lead, 7 Dec 2026)

Amendment 06 leaves three details that cannot be computed as written, because only GSE312455 contains both H2O2 and other stresses. The following is fixed before any score exists:

1. **Leave-one-study-out covers every study.** All 7 studies are held out in turn, not only H2O2 studies. The out-of-sample OSI scores of all folds are pooled, and **one** AUROC is computed on the pooled scores. A per-fold AUROC is undefined for studies with a single class.
2. **Random split:** each of the 100 repeats (seed 1214) puts 20 % of primary contrasts in the test set, stratified by class, so each test set holds at least 1 oxidative and 1 other-stress contrast. The OSI is rebuilt on the 80 %, and the AUROC is computed on the 20 %. The H1 statistic is the mean over repeats minus the pooled leave-one-study-out AUROC. Its 95 % CI comes from 2,000 bootstrap resamples of the pooled out-of-sample contrasts (seed 1214).
3. **H3 permutation:** the null permutes `stressor_class` labels across all primary contrasts (keeping 6 oxidative), not within studies, because within-study permutation changes nothing in single-class studies. For each of the 1,000 permutations (seed 1214), the whole leave-one-study-out pipeline is rerun, OSI rebuilding included. p = (1 + #{permuted AUROC ≥ observed}) / 1,001.

## 7. Sensitivity and exploratory analyses (not decisive)

- **Sensitivity:** arsenite and menadione counted as oxidative; OSI sizes 25 + 25 and 100 + 100; without the 3 flagged GSE226082 rad6Δ samples.
- **Exploratory only:** CTT1/CTA1 fold changes against GRI; never presented as H4.

## 8. Deviations to report in the paper

- Reads came from SRA S3 instead of ENA (throughput).
- GSE115556 was quantified on Google Colab with the same versions; its counts are identical to the laptop aggregation.
- The library-type comparison with GEO was added after quantification. It is a frozen rule that had not been implemented; it changed no decision.
- The GRI, the hypotheses and the contrast table were re-stated after loss (Amendments 05–06).
