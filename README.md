# StressAxis

A preregistered benchmark of uniformly reprocessed *Saccharomyces cerevisiae* stress RNA-seq.

Raw reads from 8 public studies (656 runs) are reprocessed through one pipeline:

- fastp
- Salmon 1.10.3 against Ensembl R64-1-1, release 115 (decoy-aware index, k = 23)
- gene counts
- PyDESeq2

QC rules were frozen before quantification. A growth-rate index (GRI) and a growth-adjusted oxidative stress index (OSI) are then evaluated with random splits and with leave-one-study-out (lab-level hold-out) splits, testing four preregistered hypotheses (H1, H2, H3, H5). H4, a bench catalase test, was withdrawn before any result; see Amendment 01.

## Preregistration and amendments

- `preregistration/osf_preregistration.md`: the text filed on OSF [link]. The repository is tagged `prereg-v1.0` at the filed commit.
- `preregistration/amendment_01.md` … `amendment_06.md`: dated changes, each filed before any hypothesis result.
- `preregistration/signoffs.md`: who approved what, and when.
- `workflow/scripts/osi.py` and `benchmark.py` refuse to run before the `prereg-v1.0` tag exists.

## Layout

| Path | Content |
|---|---|
| `config/` | frozen study list (`config.yaml`) and QC rules (`qc_rules.yaml`) |
| `data/metadata/` | run manifest (`runs.tsv`), contrasts (`contrasts.tsv`), GEO library classes |
| `data/processed/counts/` | gene counts, per-sample QC and PCA per study |
| `data/processed/de/` | PyDESeq2 results per contrast |
| `data/processed/gri/` | GRI weights and fit summary |
| `qc/` | exclusions, concordance with deposited data, fastp reports |
| `results/benchmark/` | hypothesis results (after `prereg-v1.0`) |
| `figures/` | paper figures and tables |
| `workflow/` | Snakefile and analysis scripts |
| `tests/` | unit tests (`pytest -q tests`) |

## Reproduce

Environment: `envs/ngs.lock.yml` (micromamba or conda), or the Docker image:

```bash
docker build -t stressaxis .
docker run --rm -v "$PWD":/work -w /work stressaxis pytest -q tests
```

Steps, from the repository root (prefix each with `scripts/sx` when using the local micromamba environment):

```bash
scripts/run_pipeline.sh 12                          # download -> fastp -> Salmon -> aggregate, all studies (resumable)
python workflow/scripts/geo_library.py              # library protocol per study from GEO
python workflow/scripts/aggregate_counts.py STUDY   # counts, QC and exclusions for one study
python workflow/scripts/concordance.py              # per-sample agreement with deposited data
python workflow/scripts/build_contrasts.py          # contrast table from sample labels
python workflow/scripts/run_deseq2.py               # PyDESeq2 for every contrast
python workflow/scripts/fc_concordance.py           # fold-change agreement with deposited data
python workflow/scripts/gri.py                      # fit the GRI on GSE8825
python workflow/scripts/osi.py                      # final OSI gene set (after prereg-v1.0)
python workflow/scripts/benchmark.py                # H1, H2, H3, H5 (after prereg-v1.0)
python workflow/scripts/make_figures.py             # figures and tables
```

Reprocessing all 656 runs took about 3 days, on a laptop (WSL2, 4 GB RAM) plus Google Colab for GSE115556. Everything after that takes minutes.

## Citation

See `CITATION.cff`. [Preprint and Zenodo DOI to add.]

## License

[To be chosen by the authors before the public release.]
