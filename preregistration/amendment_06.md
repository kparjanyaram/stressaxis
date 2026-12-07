# Protocol Amendment 06 — Re-stated hypotheses H1, H2, H3, H5 and the Phase 2 contrast table

- **Date filed:** 2026-12-07. The commit hash of this file is cited in the OSF registration alongside Amendments 01 (`641b721`), 02 (`5fcc751`), 03 (`961121d`), 04 (`8663d80`) and 05 (`1dd1b16`).
- **Project:** StressAxis
- **Decided by:** project lead (approved 7 Dec 2026); partner confirmation to be recorded.

## Status at time of filing (stated in full)

- **No fold change, differential-expression result, GRI/OSI score of any contrast, or hypothesis result has been computed or viewed.** The GRI weights exist (Amendment 05), but they have not been applied to any contrast.
- The OSF preregistration has not been filed.

## Why this amendment exists

- **The hypotheses:** the original wording of H1, H2, H3 and H5 ("kept verbatim" in Amendment 01) could not be recovered. They are therefore **re-stated after loss, not copied**, before any fold change, GRI score or OSI score exists.
- **The contrast table:** the original Phase 2 contrast table was also lost. It is rebuilt from GEO/ENA sample labels only (`workflow/scripts/build_contrasts.py` produces `data/metadata/contrasts.tsv` and `contrasts_summary.tsv`):
  - 63 contrasts, 26 of them primary (6 oxidative, 20 other stress);
  - the PRJNA435567 stress agent is recorded as H2O2 from the frozen Tier 1 list (the BioProject says only "oxidative stress");
  - GSE115556 is used for wild type only (its kinase-allele strains are genotype experiments, not stress experiments).
- **No benchmark or hypothesis result is computed before the preregistration is filed (14 Dec).** In particular, GRI scores of contrasts (the H2 statistic) are not computed before then.

## What the surviving documents fix (kept as is)

- **H4** (catalase activity after H2O2 vs NaCl at matched IC20/IC50) is withdrawn (Amendment 01) and is not re-stated.
- **The benchmark** compares a random split with leave-one-study-out (lab-level hold-out), as decided at Gate 1.
- **The OSI** is validated only by how it ranks public contrasts. That is H5, and it depends on the H2O2 studies.
- **The GRI** is the growth-rate index of Amendment 05. Catalase genes are analysed only as exploratory work.

Everything below beyond these points is **new wording**, drafted by Claude and approved by the project lead. Each item has one primary test and a fixed decision rule.

## Common definitions

- **Contrast:** one treatment-vs-control comparison from `data/metadata/contrasts.tsv`, analysed with PyDESeq2 (unshrunk Wald log2 fold changes, LFC). The contrast table needs one extra column, `stressor_class`, fixed before any fold change:
  - `oxidative` = H2O2 only (primary analysis);
  - `other_stress` = every other stressor, e.g. heat, NaCl, sorbitol, ethanol, drugs, nutrient shifts.

  Contrasts that compare genotypes without a stressor are not used in H3 or H5.
- **GRI(c):** Amendment 05 score of contrast c, in h⁻¹ (negative = expression resembling slower growth).
- **Growth-adjusted fold change:** LFC_adj(g, c) = LFC(g, c) − GRI(c) · β_g for GRI genes, and LFC otherwise. It removes the part of each gene's change that the growth-rate signature predicts.
- **OSI (Oxidative Stress Index):** built inside each training set only.
  - For each gene, compute Welch's t of LFC_adj between training `oxidative` and `other_stress` contrasts.
  - The OSI genes are the 50 genes with the highest t and the 50 with the lowest t.
  - OSI(c) = mean LFC_adj of the 50 up genes − mean LFC_adj of the 50 down genes.
  - The gene-set size of 50 + 50 is fixed here and not tuned.
  - The final frozen OSI (for the preregistration) is built from **all** studies; the benchmark rebuilds it within each training split.
- **Splits:**
  - **Random:** 100 repeats of an 80/20 split of contrasts, stratified by `stressor_class`, with seed 1214.
  - **Leave-one-study-out (LOSO):** each study with at least one `oxidative` contrast is held out in turn. Training sets have all other studies.
- **AUROC:** the probability that a held-out `oxidative` contrast has a higher OSI than a held-out `other_stress` contrast.

## H1 — Random splits overestimate cross-lab performance

- **Statement:** Evaluating the OSI with random splits gives higher apparent performance than holding out whole labs (studies).
- **Test:** mean AUROC over the random splits minus mean AUROC over LOSO folds, with a 95 % bootstrap CI (resampling LOSO folds; 2,000 resamples, seed 1214).
- **Supported if:** the difference is ≥ 0.05 and its CI excludes 0.

## H2 — Stress responses carry a slow-growth signature

- **Statement:** Most stress contrasts show the transcriptional signature of reduced growth rate.
- **Test:** over all study-stressor units, the fraction with GRI < 0. One-sided exact sign test.
  - A unit's GRI is the mean over its `primary` contrasts in `contrasts.tsv`: wild type, no co-treatment, the latest time point.
  - GSE312455 has three wild-type backgrounds per stressor, so they are averaged into one unit.
- **Supported if:** more than half have GRI < 0 with p < 0.05.

## H3 — Oxidative stress has a specific response beyond growth

- **Statement:** After removing the growth-rate component, the OSI still separates H2O2 contrasts from other stresses in labs it was not built on.
- **Test:** LOSO AUROC of the OSI. Significance comes from permuting `stressor_class` labels within studies (1,000 permutations, seed 1214; OSI rebuilt in each).
- **Supported if:** AUROC > 0.5 with permutation p < 0.05.

## H5 — The OSI ranks H2O2 contrasts first within each H2O2 study

- **Statement:** Within every held-out study that contains an H2O2 contrast, the OSI (built without that study) ranks the H2O2 contrast above that study's other stress contrasts.
- **Test:** for each H2O2 study, the percentile rank of its H2O2 contrast(s) among all its scored contrasts. Pooled across studies with a one-sided Wilcoxon signed-rank test of (percentile − 0.5).
- **Supported if:** the median percentile is > 0.5 and p < 0.05.
- **Studies:** H2O2 studies without other stresses in the same lab are ranked against the pooled held-out `other_stress` contrasts of all other studies. This is stated separately.

## Common rules

- **Multiplicity:** H1, H2, H3 and H5 are separate primary hypotheses, each at α = 0.05. No family-wise correction across them; each is reported with its own estimate and interval.
- **Sensitivities (pre-specified, not decisive):**
  - adding arsenite and other ROS-generating agents to `oxidative`;
  - OSI sizes 25 + 25 and 100 + 100;
  - excluding GSE226082's three flagged rad6Δ samples.
- **Exploratory only:** CTT1/CTA1 fold changes against GRI. This is never presented as H4.
