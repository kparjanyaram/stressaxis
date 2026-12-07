# StressAxis: a preregistered benchmark of uniformly reprocessed *Saccharomyces cerevisiae* stress RNA-seq

**Authors:** [project lead], [partner]
**Status:** skeleton, 7 Dec 2026.

- Sections marked ⟨RESULT⟩ are filled only after the benchmark runs (after `prereg-v1.0`).
- Text in [brackets] needs the authors' input or a citation check.
- Methods are maintained in `docs/methods_draft.md` and copied here at submission.

---

## Abstract (≤ 250 words; finalise after results)

**Background.** Public yeast stress RNA-seq is processed differently by every lab. That makes cross-study comparison partly a comparison of pipelines, and lets random train/test splits overstate how well transcriptional signatures generalise. Stress responses also overlap with the transcriptional signature of slower growth.

**Methods.**

- We reprocessed 656 runs from 8 public studies through one pipeline (fastp, Salmon 1.10.3, Ensembl R64-1-1 release 115, PyDESeq2), under QC rules frozen before quantification.
- We defined 63 contrasts (26 primary; 6 H2O2).
- We scored each contrast with a growth-rate index (GRI) trained on chemostat data (GSE8825), and with a growth-adjusted oxidative stress index (OSI).
- Four hypotheses were preregistered on OSF [link] before any score was computed.

**Results.** ⟨RESULT: H1–H3, H5 estimates and verdicts, one sentence each⟩. Reprocessed fold changes agreed closely with deposited data (median ρ 0.97–0.998 per study).

**Conclusions.** ⟨RESULT⟩

## 1. Introduction [draft]

1. **Yeast stress transcriptomics.** *S. cerevisiae* is the reference eukaryote for transcriptional stress responses. A common environmental stress response (ESR) is shared across stresses (Gasch et al. 2000, *Mol Biol Cell* 11:4241), alongside stress-specific programmes.
2. **The growth confound.** Many ESR genes track growth rate itself (Brauer et al. 2008, *Mol Biol Cell* 19:352). A stress "signature" may therefore partly read out slower growth. We quantify this with a growth-rate index (GRI) and test it (H2).
3. **The reprocessing problem.** Deposited count matrices differ in aligner, annotation, normalisation and gene universe. We reprocess raw reads uniformly, and report how closely the reprocessed data agree with the deposits.
4. **The evaluation problem.** Signatures validated on random splits of contrasts can borrow lab-specific structure. We compare random splits with leave-one-study-out (lab-level hold-out) evaluation (H1).
5. **Oxidative specificity.** We ask whether H2O2 has a growth-independent transcriptional signature that generalises across labs (H3), and whether it ranks H2O2 above other stresses within H2O2 studies (H5).
6. **Design.** The project is a preregistered, purely computational benchmark. A planned bench test (H4, catalase activity) was withdrawn before any result (Amendment 01), and is reported as such.

## 2. Methods

Copied from `docs/methods_draft.md` at submission. Its sections:

- protocol amendments (table of 01–06)
- study selection and run manifest
- read retrieval
- read processing and quantification
- sample QC
- concordance
- cut-off
- contrasts and differential expression
- GRI
- OSI
- benchmark and hypothesis tests

## 3. Results

### 3.1 Uniform reprocessing and QC

- 656 runs (632 samples) from 8 studies; 575 samples in 7 studies passed QC (Fig. 1, Table 1).
- GSE331206 was excluded on two independent grounds: it is a 3′-tag library, and about 96 % of its gene-assigned reads came from rRNA.
- The QC rules changed four times, each by a dated amendment filed before any hypothesis result. Each table reports the decisions under every rule set.

### 3.2 Agreement with deposited data

- **Per-sample counts:** median ρ 0.974–0.998 against deposited counts.
- **Fold changes:** median ρ 0.971–0.998 per study across 42 comparable contrasts (Fig. 2). Genes significant in both analyses changed in the same direction 99.8–100 % of the time.
- **GSE94495:** lower count-level agreement (0.665) reflects FPKM's gene-length normalisation. Agreement is 0.856 when compared like for like.

### 3.3 Stress responses and the growth-rate signature (H2)

⟨RESULT: Fig. 3, Table 2 row H2⟩

### 3.4 Random splits versus lab hold-out (H1)

⟨RESULT: Fig. 4a, Table 2 row H1⟩

### 3.5 A growth-independent oxidative signature (H3)

⟨RESULT: Fig. 4b, Table 2 row H3, final OSI gene list (Supplementary Table)⟩

### 3.6 Ranking H2O2 within H2O2 studies (H5)

⟨RESULT: Fig. 5, Table 2 row H5⟩

### 3.7 Sensitivity and exploratory analyses

⟨RESULT⟩ Covers: arsenite and menadione counted as oxidative; OSI sizes 25 and 100. The CTT1/CTA1 catalase analysis is exploratory and is not H4 (Fig. 6).

## 4. Discussion [outline]

- What generalises across labs and what does not (H1, H3).
- How much of "stress response" is growth (H2), and what this means for signature-based studies.
- Value of uniform reprocessing; what concordance does and does not show.

## 5. Limitations (to keep, whatever the results)

- **No bench validation:** H4 was withdrawn (Amendment 01), so the OSI is validated only on public contrasts.
- **Re-specified components:** the original GRI specification, hypothesis wording and contrast table were lost. They were re-specified before any score was computed (Amendments 05–06), not recovered.
- **Few H2O2 contrasts:** there are 6 primary H2O2 contrasts, and only one study (GSE312455) contains H2O2 alongside other stresses within one lab.
- **QC rules changed after seeing QC metrics:** Amendments 03–04 were filed after QC metrics of all studies were seen, though before any hypothesis result.
- **Small replicate counts:** three studies have 2 samples per arm (PRJNA435567, GSE226082, GSE94495).
- **Possible library batch:** the stranded-library flag in GSE226082 coincides with the rad6Δ genotype (secondary contrast only).

## 6. Data and code availability

- **Code and processed data:** github.com/kparjanyaram/stressaxis, release `v1.0` (Zenodo DOI [to add]).
- **Preregistration:** OSF [link], repository tag `prereg-v1.0`.
- **Raw reads:** NCBI SRA (accessions in `data/metadata/runs.tsv`).
- **Container:** Docker image [to add].

## Figures and tables (generated by `workflow/scripts/make_figures.py`)

| Item | Content | Status |
|---|---|---|
| Fig. 1 | Samples kept by QC per study | ready |
| Fig. 2 | Fold-change concordance with deposited data | ready |
| Table 1 | Studies, samples, contrasts, stressors | ready |
| Fig. 3 | GRI per primary contrast (H2) | after benchmark |
| Fig. 4 | Random vs LOSO AUROC (H1); permutation null (H3) | after benchmark |
| Fig. 5 | H5 percentiles | after benchmark |
| Fig. 6 | CTT1/CTA1 vs GRI (exploratory) | after benchmark |
| Table 2 | Hypothesis results | after benchmark |
