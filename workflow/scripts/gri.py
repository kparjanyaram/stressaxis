"""GRI (Growth Rate Index), re-specified in preregistration/amendment_05.md (7 Dec 2026).

usage: python workflow/scripts/gri.py            # fit on GSE8825, write weights + validation
       from gri import load_weights, score        # apply to a contrast's log2 fold changes

Model per gene (Brauer et al. 2008, GSE8825): log2 ratio = alpha(nutrient) + beta * mu + error (OLS).
GRI genes: BH q < 0.01, >= 30/36 values present, present in the reprocessed count tables. Weight = beta.
Score of a contrast: sum(beta * L) / sum(beta^2) over GRI genes with non-missing L (implied change in mu, 1/h).
No random component, so no seed.
"""
import gzip
import json
import re
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/external/gri"
OUT = ROOT / "data/processed/gri"
SATURATION = 6.644   # scanner cap, log2(100)
MIN_PRESENT = 30
Q_MAX = 0.01


def load_gse8825():
    """(genes x samples log2 ratios with missing values as NaN, sample table with nutrient and mu)."""
    lines = gzip.open(SRC / "GSE8825_series_matrix.txt.gz", "rt").read().splitlines()
    src = [s.strip('"') for s in next(l for l in lines if l.startswith("!Sample_source_name_ch2")).split("\t")[1:]]
    b, e = lines.index("!series_matrix_table_begin"), lines.index("!series_matrix_table_end")
    M = pd.read_csv(StringIO("\n".join(lines[b + 1:e])), sep="\t", index_col=0)
    txt = open(SRC / "GPL884.txt").read().split("!platform_table_begin\n")[1].split("!platform_table_end")[0]
    plat = pd.read_csv(StringIO(txt), sep="\t", index_col=0, dtype=str)
    probes = plat[(plat.CONTROL_TYPE == "FALSE") & plat.ORF.notna()]
    M = M.loc[M.index.intersection(probes.index)].astype(float)
    M = M.mask((M == 0) | (M.abs() >= SATURATION))
    G = M.groupby(probes.loc[M.index, "ORF"]).mean()
    G.index.name = "gene_id"
    samples = pd.DataFrame({"gsm": M.columns, "source": src,
                            "nutrient": [s.split()[0] for s in src],
                            "mu": [float(re.search(r"D=([0-9.]+)", s).group(1)) for s in src]}).set_index("gsm")
    return G, samples


def fit(G, samples):
    """Per-gene OLS y ~ nutrient + mu; returns beta, se, p, n for genes with >= MIN_PRESENT values."""
    X_full = pd.get_dummies(samples.nutrient).astype(float)
    X_full["mu"] = samples.mu
    rows = []
    for g, y in G.iterrows():
        ok = y.notna().values
        if ok.sum() < MIN_PRESENT:
            continue
        X = X_full.values[ok]
        X = X[:, X.any(0)]                       # drop a nutrient column with no data for this gene
        coef, res, rank, _ = np.linalg.lstsq(X, y.values[ok], rcond=None)
        dof = ok.sum() - rank
        resid = y.values[ok] - X @ coef
        s2 = resid @ resid / dof
        cov = s2 * np.linalg.pinv(X.T @ X)
        beta, se = coef[-1], np.sqrt(cov[-1, -1])
        rows.append({"gene_id": g, "beta": beta, "se": se, "p": 2 * stats.t.sf(abs(beta / se), dof), "n": int(ok.sum())})
    F = pd.DataFrame(rows).set_index("gene_id")
    F["q"] = stats.false_discovery_control(F.p, method="bh")
    return F


def score(lfc: pd.Series, weights: pd.Series):
    """GRI of one contrast: (implied change in growth rate in 1/h, number of genes used)."""
    w = weights.reindex(lfc.index).dropna()
    L = lfc.reindex(w.index)
    ok = L.notna()
    w, L = w[ok], L[ok]
    return (float((w * L).sum() / (w * w).sum()) if len(w) else np.nan), int(len(w))


def load_weights():
    W = pd.read_csv(OUT / "gri_weights.tsv", sep="\t", index_col=0)
    return W.loc[W.selected, "beta"]


def validate(G, samples, universe):
    """Leave-one-nutrient-out: fit on 5 nutrients, predict within-nutrient growth-rate differences of the 6th."""
    per, allp, allt = {}, [], []
    for nut in sorted(samples.nutrient.unique()):
        tr = samples.index[samples.nutrient != nut]
        te = samples.index[samples.nutrient == nut]
        F = fit(G[tr], samples.loc[tr])
        w = F.loc[(F.q < Q_MAX) & F.index.isin(universe), "beta"]
        Y = G.loc[:, te]
        L = Y.sub(Y.mean(1), axis=0)
        pred = [score(L[s], w)[0] for s in te]
        true = (samples.loc[te, "mu"] - samples.loc[te, "mu"].mean()).tolist()
        per[nut] = round(float(np.corrcoef(pred, true)[0, 1]), 3)
        allp += pred
        allt += true
    return per, round(float(np.corrcoef(allp, allt)[0, 1]), 3)


def main():
    G, samples = load_gse8825()
    universe = set(pd.read_csv(ROOT / "data/processed/counts/counts_GSE42983.tsv", sep="\t", index_col=0,
                               usecols=[0]).index)
    F = fit(G, samples)
    F["selected"] = (F.q < Q_MAX) & F.index.isin(universe)
    OUT.mkdir(parents=True, exist_ok=True)
    F.sort_values("q").to_csv(OUT / "gri_weights.tsv", sep="\t")
    per, overall = validate(G, samples, universe)
    summary = {"spec": "preregistration/amendment_05.md", "training": "GSE8825 (GPL884)",
               "samples": int(len(samples)), "nutrients": sorted(samples.nutrient.unique()),
               "mu_range_per_h": [float(samples.mu.min()), float(samples.mu.max())],
               "orfs_measured": int(len(G)), "genes_fitted": int(len(F)),
               "genes_q_lt_0.01": int((F.q < Q_MAX).sum()), "gri_genes": int(F.selected.sum()),
               "gri_genes_positive_beta": int((F.selected & (F.beta > 0)).sum()),
               "gri_genes_negative_beta": int((F.selected & (F.beta < 0)).sum()),
               "validation_leave_one_nutrient_out_r": per, "validation_overall_r": overall,
               "seed": "not applicable (no random component)"}
    json.dump(summary, open(OUT / "gri_fit_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    sys.exit(main())
