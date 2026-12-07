# Protocol Amendment 05 — Re-specification of the GRI (original weights and specification lost)

- **Date filed:** 2026-12-07. The commit hash of this file is cited in the OSF registration alongside Amendments 01 (`641b721`), 02 (`5fcc751`), 03 (`961121d`) and 04 (`8663d80`).
- **Project:** StressAxis
- **Decided by:** project lead (7 Dec 2026: "refit the weights according to the standards"); partner confirmation to be recorded.

## Status at time of filing (stated in full)

- **No fold change, differential-expression result, GRI/OSI score or hypothesis result (H1–H5) has been computed or viewed** for any study. `data/metadata/contrasts.tsv` does not exist, and `data/processed/de/` is empty.
- The OSF preregistration has not been filed.
- Only GSE8825 itself (the training data) has been looked at, and only to check its format: value scale, missing-value coding and growth rates. No GRI has been applied to any stress contrast.

## What was lost

The protocol says the GRI is "trained on the GSE8825 microarray data" and is applied, frozen, to the fold changes of every contrast. Neither the frozen weights nor the written specification (gene selection, model, settings, seed) could be recovered. The project lead searched, and so did Claude, across:

- the PC (all user folders, OneDrive, WSL, the 19 Nov backup);
- Google Drive and GitHub;
- every project document and earlier Claude session on this PC.

The GRI below is therefore **re-specified, not refit**. It follows the standard published method for this dataset. Results based on it must be described as using a GRI re-specified on 7 Dec 2026, not the original Session 3 GRI.

## The GRI (Growth Rate Index), as re-specified

GSE8825 (Brauer et al. 2008, *Mol Biol Cell* 19:352, PMID 17959824) profiles 36 steady-state chemostat cultures. Each is limited by one of six nutrients (glucose, ammonium, sulfate, phosphate, uracil, leucine) and run at one of six growth rates μ (dilution rate, 0.05–0.34 h⁻¹). The GRI measures how much of a contrast's expression change matches the transcriptional signature of slower or faster growth, following that paper's linear growth-rate model.

1. **Input.** Use the GEO series matrix (`GSE8825_series_matrix.txt.gz`; values are log2 ratios of each sample to a glucose-limited D = 0.25 reference) and the GPL884 platform table.
   - Keep non-control probes that have an ORF.
   - Values exactly 0 and values at the scanner cap (|value| ≥ 6.644, i.e. log2 100) are treated as missing.
   - Average the probes per ORF. ORF names equal Ensembl R64 gene IDs.
2. **Growth rate.** μ for each sample is the dilution rate D given in GEO (`source_name_ch2`), in h⁻¹.
3. **Model.** Per gene, fit by ordinary least squares: log2 ratio = α(nutrient) + β · μ + ε. The six α values (one per nutrient) absorb nutrient-specific expression, so β is the growth-rate effect shared across nutrients.
   - A gene is fitted only if at least 30 of its 36 values are present.
   - β is tested with a two-sided t-test, and p-values are adjusted with Benjamini–Hochberg across all fitted genes.
4. **Gene set and weights.** GRI genes are those with BH q < 0.01 that are also present in the reprocessed count tables. Each gene's weight is its β (log2 change per 1 h⁻¹ of growth rate).
5. **Score.** For a contrast with log2 fold changes L (unshrunk PyDESeq2 Wald estimates, treatment vs control):

   GRI = Σ β_g · L_g / Σ β_g²

   The sums run over GRI genes with a non-missing L. This is the least-squares growth-rate change implied by the expression change, in h⁻¹. A negative GRI means the treatment's expression resembles slower growth. The number of genes used is reported with every score.
6. **Seed.** The procedure has no random component, so no seed is needed. This replaces the original "same seed" requirement, which cannot be honoured.
7. **Validation, reported but never used to tune.** Leave-one-nutrient-out:
   - fit β on 5 nutrients;
   - for each held-out sample, take L = its log2 values minus its nutrient's mean;
   - predict Δμ with step 5's formula, and compare it with the true μ minus that nutrient's mean μ.

   Report the Pearson r for each held-out nutrient and overall.

Nothing in 1–7 was chosen from any stress contrast. The thresholds (q < 0.01; at least 30 of 36 values) are conventional, fixed here, and not varied.

## Not covered by this amendment

- **The OSI** is built and frozen later, as the protocol planned, before the 14 Dec preregistration.
- **The wording of H1, H2, H3 and H5** is not on this PC either. It must be recovered or re-stated before the preregistration is filed.

## Files

- `workflow/scripts/gri.py`: the procedure above.
- `data/external/gri/`: GSE8825 series matrix and the GPL884 table, downloaded from GEO on 7 Dec 2026.
- `data/processed/gri/gri_weights.tsv` and `gri_fit_summary.json`: the fitted weights and validation. These are committed after this amendment.
