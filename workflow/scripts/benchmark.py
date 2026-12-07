"""Benchmark and hypothesis tests H1, H2, H3, H5 exactly as preregistered (Amendment 06 + osf_preregistration.md s.6).

usage: python workflow/scripts/benchmark.py     # refuses to run before the tag prereg-v1.0 exists
Outputs: results/benchmark/{hypotheses.json, contrast_scores.tsv, random_splits.tsv, permutations.tsv,
         sensitivity.json, exploratory_catalase.tsv}

Units: PRIMARY contrasts of data/metadata/contrasts.tsv with stressor_class oxidative (H2O2) or other_stress.
  GRI(c)      Amendment 05 score of the contrast's unshrunk LFC.
  LFC_adj     LFC - GRI(c) * beta (osi.growth_adjust).
  OSI         osi.build_osi on training contrasts only (50 up + 50 down); osi.score_osi on held-out contrasts.
  LOSO        every study held out in turn (all 7); out-of-sample scores pooled; ONE AUROC on the pooled scores.
              A fold whose training set has < 2 contrasts of either class contributes no scores.
  Random      100 repeats (seed 1214): per class, max(1, round(0.2 n)) contrasts to test; OSI rebuilt on the rest;
              AUROC on the test set.
H1  diff = mean random AUROC - pooled LOSO AUROC; 95 % CI from 2,000 bootstrap resamples (seed 1214) of the pooled
    out-of-sample contrasts (LOSO AUROC recomputed on each resample). Supported if diff >= 0.05 and CI lower > 0.
H2  study-stressor units (mean GRI over their primary contrasts); one-sided exact sign test of GRI < 0.
    Supported if share > 0.5 and p < 0.05.
H3  pooled LOSO AUROC; null = 1,000 permutations (seed 1214) of stressor_class across primary contrasts (number of
    oxidative kept), whole LOSO pipeline rerun; p = (1 + #{perm >= obs}) / 1001. Supported if AUROC > 0.5, p < 0.05.
H5  per H2O2 contrast, percentile = share of comparison other_stress contrasts with a lower LOSO OSI (ties 1/2);
    comparison set = other_stress contrasts of the same study if it has any, else the pooled LOSO-scored
    other_stress contrasts of all other studies. One-sided Wilcoxon signed-rank of (percentile - 0.5) over the
    H2O2 contrasts. Supported if median percentile > 0.5 and p < 0.05.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gri import load_weights, score as gri_score  # noqa: E402
from osi import auroc, build_osi, growth_adjust, preregistered, score_osi  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SEED, N_RANDOM, N_BOOT, N_PERM, TEST_FRAC = 1214, 100, 2000, 1000, 0.2


def loso_scores(A, classes, study, n_side=50):
    """Pooled out-of-sample OSI scores, each study held out in turn."""
    out = {}
    for s in sorted(study.unique()):
        test = study.index[study == s]
        train = study.index[study != s]
        try:
            up, down = build_osi(A[train], classes[train], n_side)
        except ValueError:
            continue
        for c in test:
            out[c] = score_osi(A[c], up, down)
    return pd.Series(out)


def random_aurocs(A, classes, rng, n_rep=N_RANDOM, n_side=50):
    vals = []
    for _ in range(n_rep):
        test = []
        for cls in ("oxidative", "other_stress"):
            idx = classes.index[classes == cls]
            k = max(1, int(round(TEST_FRAC * len(idx))))
            test += list(rng.choice(idx, size=k, replace=False))
        train = classes.index.difference(test)
        up, down = build_osi(A[train], classes[train], n_side)
        sc = pd.Series({c: score_osi(A[c], up, down) for c in test})
        vals.append(auroc(sc, classes[test]))
    return np.array(vals)


def h5_percentiles(scores, classes, study):
    rows = []
    for c in classes.index[(classes == "oxidative") & classes.index.isin(scores.index)]:
        s = study[c]
        same = scores.index[(study.reindex(scores.index) == s) & (classes.reindex(scores.index) == "other_stress")]
        comp = same if len(same) else scores.index[(study.reindex(scores.index) != s)
                                                   & (classes.reindex(scores.index) == "other_stress")]
        d = scores[c] - scores[comp].values
        rows.append({"contrast_id": c, "study": s, "comparison": "same study" if len(same) else "other studies",
                     "n_comparison": len(comp), "percentile": float(((d > 0) + 0.5 * (d == 0)).mean())})
    return pd.DataFrame(rows)


def run(A, classes, study, gri, unit, n_side=50, n_random=N_RANDOM, n_boot=N_BOOT, n_perm=N_PERM):
    """All four hypotheses on growth-adjusted LFCs A (genes x primary contrasts). unit: contrast -> study-stressor."""
    rng = np.random.default_rng(SEED)
    res = {}
    # H2
    u = gri.groupby(unit).mean()
    k, n = int((u < 0).sum()), int(u.notna().sum())
    res["H2"] = {"units": n, "units_gri_negative": k, "share_negative": k / n,
                 "p_sign_test": float(stats.binomtest(k, n, 0.5, alternative="greater").pvalue),
                 "median_gri": float(u.median())}
    res["H2"]["supported"] = bool(k / n > 0.5 and res["H2"]["p_sign_test"] < 0.05)
    # LOSO (H3 observed, H1, H5)
    sc = loso_scores(A, classes, study, n_side)
    obs = auroc(sc, classes)
    # H1
    rnd = random_aurocs(A, classes, rng, n_random, n_side)
    boot = []
    idx = sc.index.values
    for _ in range(n_boot):
        b = rng.choice(idx, size=len(idx), replace=True)
        boot.append(np.nanmean(rnd) - auroc(pd.Series(sc[b].values, index=range(len(b))),
                                           pd.Series(classes[b].values, index=range(len(b)))))
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    diff = float(np.nanmean(rnd) - obs)
    res["H1"] = {"random_auroc_mean": float(np.nanmean(rnd)), "loso_auroc": obs, "difference": diff,
                 "ci95": [float(lo), float(hi)], "supported": bool(diff >= 0.05 and lo > 0)}
    # H3
    perm = []
    for _ in range(n_perm):
        pc = pd.Series(rng.permutation(classes.values), index=classes.index)
        perm.append(auroc(loso_scores(A, pc, study, n_side), pc))
    perm = np.array(perm)
    p3 = float((1 + np.sum(perm >= obs)) / (1 + len(perm)))
    res["H3"] = {"loso_auroc": obs, "n_scored": int(len(sc)), "p_permutation": p3,
                 "supported": bool(obs > 0.5 and p3 < 0.05)}
    # H5
    h5 = h5_percentiles(sc, classes, study)
    if len(h5):
        w = stats.wilcoxon(h5.percentile - 0.5, alternative="greater", zero_method="zsplit")
        res["H5"] = {"h2o2_contrasts": int(len(h5)), "median_percentile": float(h5.percentile.median()),
                     "p_wilcoxon": float(w.pvalue),
                     "supported": bool(h5.percentile.median() > 0.5 and w.pvalue < 0.05)}
    return res, sc, rnd, perm, h5


def load_primary(sens_oxidative=False):
    S = pd.read_csv(ROOT / "data/metadata/contrasts_summary.tsv", sep="\t")
    S = S[S.primary.astype(str) == "True"].set_index("contrast_id")
    cls = S.stressor_class.copy()
    if sens_oxidative:
        cls[S.oxidative_sensitivity.astype(str) == "True"] = "oxidative"
    beta = load_weights()
    lfc, gri = {}, {}
    for c, r in S.iterrows():
        L = pd.read_csv(ROOT / f"data/processed/de/{r.study}__{c}.tsv", sep="\t", index_col=0).log2FoldChange.dropna()
        gri[c] = gri_score(L, beta)[0]
        lfc[c] = growth_adjust(L, gri[c], beta)
    unit = S.study + "|" + S.stressor
    return pd.DataFrame(lfc), cls, S.study, pd.Series(gri), unit, S


def main():
    if not preregistered():
        sys.exit("Refusing to run: tag prereg-v1.0 not found. The benchmark runs only after the preregistration is filed.")
    out = ROOT / "results/benchmark"
    out.mkdir(parents=True, exist_ok=True)
    A, cls, study, gri, unit, S = load_primary()
    res, sc, rnd, perm, h5 = run(A, cls, study, gri, unit)
    json.dump(res, open(out / "hypotheses.json", "w"), indent=2)
    pd.DataFrame({"study": study, "stressor": S.stressor, "class": cls, "gri": gri, "osi_loso": sc}).to_csv(
        out / "contrast_scores.tsv", sep="\t")
    pd.Series(rnd, name="auroc").to_csv(out / "random_splits.tsv", sep="\t")
    pd.Series(perm, name="auroc").to_csv(out / "permutations.tsv", sep="\t")
    h5.to_csv(out / "h5_percentiles.tsv", sep="\t", index=False)
    sens = {}
    A2, cls2, study2, gri2, unit2, _ = load_primary(sens_oxidative=True)
    sens["oxidative_incl_arsenite_menadione"] = run(A2, cls2, study2, gri2, unit2)[0]
    for n in (25, 100):
        sens[f"osi_{n}_per_side"] = run(A, cls, study, gri, unit, n_side=n)[0]
    sens["without_flagged_rad6"] = "identical to primary: the flagged samples are only in the secondary rad6 contrast"
    json.dump(sens, open(out / "sensitivity.json", "w"), indent=2)
    from concordance import gene_name_map
    nm = gene_name_map()
    cat = {}
    for gname in ("CTT1", "CTA1"):
        gid = nm.get(gname)
        lf = {c: pd.read_csv(ROOT / f"data/processed/de/{S.loc[c, 'study']}__{c}.tsv", sep="\t",
                             index_col=0).log2FoldChange.get(gid, np.nan) for c in S.index}
        cat[gname] = pd.Series(lf)
    E = pd.DataFrame(cat).assign(gri=gri, stressor=S.stressor)
    E.to_csv(out / "exploratory_catalase.tsv", sep="\t")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
