"""OSI (Oxidative Stress Index), frozen as code before the preregistration (Amendment 06).

usage: python workflow/scripts/osi.py      # builds the final OSI from all studies; refuses to run before the
                                           # repository carries the tag prereg-v1.0 (filed 14 Dec 2026)
       from osi import growth_adjust, build_osi, score_osi, auroc       # used by the benchmark

Definitions (Amendment 06, with the details fixed here before filing):
  * Contrasts: PRIMARY contrasts in data/metadata/contrasts.tsv (wild type, no co-treatment, latest time point) with
    stressor_class oxidative (H2O2) or other_stress. Secondary contrasts are not used to build or score the OSI.
  * LFC: unshrunk PyDESeq2 log2 fold changes (data/processed/de/<study>__<contrast>.tsv); genes with NaN are skipped.
  * Growth adjustment: LFC_adj(g) = LFC(g) - GRI(c) * beta_g for GRI genes (Amendment 05), LFC(g) otherwise.
  * Gene selection on TRAINING contrasts only: Welch t of LFC_adj, oxidative vs other_stress, per gene (genes with
    >= 2 non-missing values in each class); OSI_UP = 50 highest t, OSI_DOWN = 50 lowest t (ties broken by gene_id).
  * Score: OSI(c) = mean LFC_adj over OSI_UP - mean LFC_adj over OSI_DOWN (non-missing genes only).
  * AUROC: P(OSI of an oxidative contrast > OSI of an other_stress contrast), ties count 1/2.
Nothing here is random; splits and permutations (seed 1214) live in the benchmark.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
N_PER_SIDE = 50
PREREG_TAG = "prereg-v1.0"


def growth_adjust(lfc: pd.Series, gri_score: float, beta: pd.Series) -> pd.Series:
    """Remove the growth-rate component predicted by the GRI from one contrast's LFC vector."""
    adj = lfc.copy()
    g = beta.index.intersection(lfc.index)
    adj.loc[g] = lfc.loc[g] - gri_score * beta.loc[g]
    return adj


def build_osi(lfc_adj: pd.DataFrame, classes: pd.Series, n: int = N_PER_SIDE):
    """lfc_adj: genes x training contrasts; classes: contrast -> 'oxidative' | 'other_stress'. Returns (up, down)."""
    ox = lfc_adj.loc[:, classes.reindex(lfc_adj.columns) == "oxidative"]
    ot = lfc_adj.loc[:, classes.reindex(lfc_adj.columns) == "other_stress"]
    if ox.shape[1] < 2 or ot.shape[1] < 2:
        raise ValueError("need >= 2 oxidative and >= 2 other_stress training contrasts")
    ok = (ox.notna().sum(1) >= 2) & (ot.notna().sum(1) >= 2)
    t = pd.Series(stats.ttest_ind(ox[ok], ot[ok], axis=1, equal_var=False, nan_policy="omit").statistic,
                  index=ox.index[ok]).dropna()
    order = pd.DataFrame({"t": t, "g": t.index}).sort_values(["t", "g"], ascending=[False, True])
    up = list(order.g[:n])
    down = list(order.sort_values(["t", "g"], ascending=[True, True]).g[:n])
    return up, down


def score_osi(lfc_adj: pd.Series, up, down) -> float:
    return float(lfc_adj.reindex(up).mean() - lfc_adj.reindex(down).mean())


def auroc(scores: pd.Series, classes: pd.Series) -> float:
    s_ox = scores[classes.reindex(scores.index) == "oxidative"].values
    s_ot = scores[classes.reindex(scores.index) == "other_stress"].values
    if len(s_ox) == 0 or len(s_ot) == 0:
        return np.nan
    d = s_ox[:, None] - s_ot[None, :]
    return float(((d > 0) + 0.5 * (d == 0)).mean())


def preregistered() -> bool:
    r = subprocess.run(["git", "-C", str(ROOT), "tag", "--list", PREREG_TAG], capture_output=True, text=True)
    return PREREG_TAG in r.stdout.split()


def main():
    if not preregistered():
        sys.exit(f"Refusing to run: tag {PREREG_TAG} not found. The OSI is built only after the preregistration "
                 "is filed (Amendment 06), because it needs the GRI score of every contrast (the H2 statistic).")
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from gri import load_weights, score as gri_score_fn
    beta = load_weights()
    S = pd.read_csv(ROOT / "data/metadata/contrasts_summary.tsv", sep="\t")
    S = S[S.primary.astype(str) == "True"]
    lfc, gri = {}, {}
    for _, r in S.iterrows():
        d = pd.read_csv(ROOT / f"data/processed/de/{r.study}__{r.contrast_id}.tsv", sep="\t", index_col=0)
        L = d.log2FoldChange.dropna()
        gri[r.contrast_id] = gri_score_fn(L, beta)[0]
        lfc[r.contrast_id] = growth_adjust(L, gri[r.contrast_id], beta)
    A = pd.DataFrame(lfc)
    classes = S.set_index("contrast_id").stressor_class
    up, down = build_osi(A, classes)
    out = ROOT / "data/processed/osi"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene_id": up + down, "direction": ["up"] * len(up) + ["down"] * len(down)}).to_csv(
        out / "osi_genes_final.tsv", sep="\t", index=False)
    print(f"final OSI: {len(up)} up, {len(down)} down genes -> {out / 'osi_genes_final.tsv'}")


if __name__ == "__main__":
    main()
