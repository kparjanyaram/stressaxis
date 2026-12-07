"""Figures and tables for the preprint.

usage: python workflow/scripts/make_figures.py [--results DIR] [--out DIR]
  QC/concordance figures and Table 1 use committed pre-registration outputs and can be made any time.
  Result figures and Table 2 read results/benchmark/ (written by benchmark.py after prereg-v1.0); if that folder
  does not exist they are skipped. Tests point --results at synthetic files.
Outputs (default figures/): fig1_qc.(png|pdf), fig2_concordance, fig3_gri, fig4_auroc, fig5_h5, fig6_catalase,
  table1_studies.md, table2_hypotheses.md
Colours: reference categorical palette; oxidative = slot 2 (orange), other stress = slot 1 (blue); neutral grey for
  excluded samples and null distributions. Identity is never colour-alone (legends, shapes or labels).
"""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BLUE, ORANGE, GREY, TEXT, TEXT2 = "#257de0", "#f47230", "#b4b4b4", "#191919", "#666666"
CLASS_STYLE = {"oxidative": (ORANGE, "o", "H2O2 (oxidative)"), "other_stress": (BLUE, "s", "Other stress")}
STUDIES = ["GSE42983", "GSE226082", "PRJNA435567", "GSE339192", "GSE331206", "GSE94495", "GSE312455", "GSE115556"]

plt.rcParams.update({"font.size": 9, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
                     "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "savefig.dpi": 300, "savefig.bbox": "tight"})


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}")
    plt.close(fig)


def fig1_qc(out):
    rows = []
    for s in STUDIES:
        Q = pd.read_csv(ROOT / f"data/processed/counts/qc_{s}.tsv", sep="\t", index_col=0)
        rows.append((s, int((~Q.excluded.astype(bool)).sum()), int(Q.excluded.astype(bool).sum())))
    D = pd.DataFrame(rows, columns=["study", "kept", "excluded"]).set_index("study")
    fig, ax = plt.subplots(figsize=(6.5, 3))
    y = np.arange(len(D))
    ax.barh(y, D.kept, color=BLUE, height=0.6, label="Kept")
    ax.barh(y, D.excluded, left=D.kept + D.kept.max() * 0.004, color=GREY, height=0.6, label="Excluded")
    for i, (k, e) in enumerate(zip(D.kept, D.excluded)):
        ax.text(k + e + D.kept.max() * 0.01, i, f"{k}/{k + e}", va="center", color=TEXT, fontsize=8)
    ax.set_yticks(y, D.index)
    ax.invert_yaxis()
    ax.set_xlabel("Samples")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper right")
    ax.set_title("Samples kept by QC (Amendments 02–04)", loc="left", color=TEXT)
    save(fig, out, "fig1_qc")
    return D


def fig2_concordance(out):
    F = pd.read_csv(ROOT / "qc/fc_concordance.csv").dropna(subset=["spearman_lfc"])
    order = F.groupby("study").spearman_lfc.median().sort_values().index
    fig, ax = plt.subplots(figsize=(6.5, 2.6))
    for i, s in enumerate(order):
        v = F[F.study == s].spearman_lfc.values
        ax.scatter(v, np.full(len(v), i) + np.linspace(-0.15, 0.15, len(v)), s=18, color=BLUE,
                   edgecolor="white", linewidth=0.6, zorder=3)
        ax.plot([np.median(v)] * 2, [i - 0.3, i + 0.3], color=TEXT, linewidth=2)
    ax.set_yticks(range(len(order)), [f"{s} (n={int((F.study == s).sum())})" for s in order])
    ax.set_xlabel("Spearman ρ, reprocessed vs deposited log2 fold change (bar = median)")
    ax.grid(axis="y", visible=False)
    ax.set_title("Fold-change concordance with deposited data", loc="left", color=TEXT)
    save(fig, out, "fig2_concordance")


def table1(out, D):
    S = pd.read_csv(ROOT / "data/metadata/contrasts_summary.tsv", sep="\t")
    P = S[S.primary.astype(str) == "True"]
    lines = ["| Study | Samples kept | Contrasts (primary) | Primary stressors |", "|---|---|---|---|"]
    for s in STUDIES:
        c = S[S.study == s]
        p = P[P.study == s]
        lines.append(f"| {s} | {D.loc[s, 'kept']}/{D.loc[s, 'kept'] + D.loc[s, 'excluded']} | "
                     f"{len(c)} ({len(p)}) | {', '.join(sorted(set(p.stressor))) or '—'} |")
    (out / "table1_studies.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def legend_classes(ax):
    for cls, (col, mk, lab) in CLASS_STYLE.items():
        ax.scatter([], [], color=col, marker=mk, s=30, label=lab)
    ax.legend(loc="best")


def result_figures(res_dir, out):
    H = json.load(open(res_dir / "hypotheses.json"))
    C = pd.read_csv(res_dir / "contrast_scores.tsv", sep="\t", index_col=0)
    # fig3: GRI per primary contrast
    C3 = C.sort_values("gri")
    fig, ax = plt.subplots(figsize=(6.5, max(3, 0.18 * len(C3))))
    for i, (cid, r) in enumerate(C3.iterrows()):
        col, mk, _ = CLASS_STYLE[r["class"]]
        ax.scatter(r.gri, i, color=col, marker=mk, s=30, edgecolor="white", linewidth=0.6, zorder=3)
    ax.axvline(0, color=TEXT2, linewidth=1)
    ax.set_yticks(range(len(C3)), [f"{r.study} {r.stressor}" for _, r in C3.iterrows()], fontsize=7)
    ax.set_xlabel("GRI (implied change in growth rate, h⁻¹; < 0 = slower-growth signature)")
    ax.grid(axis="y", visible=False)
    legend_classes(ax)
    h2 = H["H2"]
    ax.set_title(f"H2: {h2['units_gri_negative']}/{h2['units']} study-stressor units have GRI < 0 "
                 f"(sign test p = {h2['p_sign_test']:.3g})", loc="left", color=TEXT)
    save(fig, out, "fig3_gri")
    # fig4: random-split AUROCs vs LOSO, with permutation null
    rnd = pd.read_csv(res_dir / "random_splits.tsv", sep="\t", index_col=0).auroc.dropna()
    perm = pd.read_csv(res_dir / "permutations.tsv", sep="\t", index_col=0).auroc.dropna()
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.6), sharey=False)
    bins = np.linspace(0, 1, 21)
    axes[0].hist(rnd, bins=bins, color=BLUE, edgecolor="white", linewidth=1)
    axes[0].axvline(H["H1"]["loso_auroc"], color=ORANGE, linewidth=2, label="Leave-one-study-out")
    axes[0].axvline(H["H1"]["random_auroc_mean"], color=TEXT, linewidth=1, linestyle="--", label="Random-split mean")
    axes[0].set_xlabel("AUROC")
    axes[0].set_ylabel("Random splits")
    axes[0].legend(loc="upper left", fontsize=7)
    axes[0].set_title(f"H1: difference {H['H1']['difference']:+.3f}", loc="left", color=TEXT)
    axes[1].hist(perm, bins=bins, color=GREY, edgecolor="white", linewidth=1)
    axes[1].axvline(H["H3"]["loso_auroc"], color=ORANGE, linewidth=2, label="Observed")
    axes[1].set_xlabel("Leave-one-study-out AUROC")
    axes[1].set_ylabel("Permutations")
    axes[1].legend(loc="upper left", fontsize=7)
    axes[1].set_title(f"H3: p = {H['H3']['p_permutation']:.3g}", loc="left", color=TEXT)
    save(fig, out, "fig4_auroc")
    # fig5: H5 percentiles
    if (res_dir / "h5_percentiles.tsv").exists():
        P = pd.read_csv(res_dir / "h5_percentiles.tsv", sep="\t")
        fig, ax = plt.subplots(figsize=(6.5, 0.4 * len(P) + 1))
        ax.scatter(P.percentile, range(len(P)), color=ORANGE, s=30, zorder=3)
        ax.axvline(0.5, color=TEXT2, linewidth=1, linestyle="--")
        ax.set_xlim(-0.02, 1.02)
        ax.set_yticks(range(len(P)), [f"{r.contrast_id} (vs {r.comparison})" for r in P.itertuples()], fontsize=7)
        ax.set_xlabel("Percentile of the H2O2 contrast among other-stress contrasts (OSI, held out)")
        ax.grid(axis="y", visible=False)
        ax.set_title(f"H5: median {H['H5']['median_percentile']:.2f}, Wilcoxon p = {H['H5']['p_wilcoxon']:.3g}",
                     loc="left", color=TEXT)
        save(fig, out, "fig5_h5")
    # fig6: exploratory catalase
    if (res_dir / "exploratory_catalase.tsv").exists():
        E = pd.read_csv(res_dir / "exploratory_catalase.tsv", sep="\t", index_col=0).join(C["class"])
        fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.8), sharex=True)
        for ax, g in zip(axes, ["CTT1", "CTA1"]):
            for cls, (col, mk, lab) in CLASS_STYLE.items():
                d = E[E["class"] == cls]
                ax.scatter(d.gri, d[g], color=col, marker=mk, s=26, edgecolor="white", linewidth=0.6, label=lab)
            ax.axhline(0, color=TEXT2, linewidth=0.8)
            ax.axvline(0, color=TEXT2, linewidth=0.8)
            ax.set_xlabel("GRI (h⁻¹)")
            ax.set_ylabel(f"{g} log2 fold change")
            ax.set_title(f"{g} (exploratory)", loc="left", color=TEXT)
        axes[0].legend(loc="best", fontsize=7)
        save(fig, out, "fig6_catalase")
    # table 2
    rows = ["| Hypothesis | Estimate | Test | Supported |", "|---|---|---|---|",
            f"| H1 | random {H['H1']['random_auroc_mean']:.3f} vs LOSO {H['H1']['loso_auroc']:.3f}; "
            f"difference {H['H1']['difference']:+.3f} (95 % CI {H['H1']['ci95'][0]:.3f} to {H['H1']['ci95'][1]:.3f}) | "
            f"bootstrap | {'yes' if H['H1']['supported'] else 'no'} |",
            f"| H2 | {H['H2']['units_gri_negative']}/{H['H2']['units']} units GRI < 0 | sign test p = "
            f"{H['H2']['p_sign_test']:.3g} | {'yes' if H['H2']['supported'] else 'no'} |",
            f"| H3 | LOSO AUROC {H['H3']['loso_auroc']:.3f} | permutation p = {H['H3']['p_permutation']:.3g} | "
            f"{'yes' if H['H3']['supported'] else 'no'} |"]
    if "H5" in H:
        rows.append(f"| H5 | median percentile {H['H5']['median_percentile']:.2f} ({H['H5']['h2o2_contrasts']} H2O2 "
                    f"contrasts) | Wilcoxon p = {H['H5']['p_wilcoxon']:.3g} | {'yes' if H['H5']['supported'] else 'no'} |")
    rows.append("| H4 | withdrawn (Amendment 01) | — | not tested |")
    (out / "table2_hypotheses.md").write_text("\n".join(rows) + "\n", encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=str(ROOT / "results/benchmark"))
    ap.add_argument("--out", default=str(ROOT / "figures"))
    ap.add_argument("--results-only", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if not a.results_only:
        D = fig1_qc(out)
        fig2_concordance(out)
        table1(out, D)
    res = Path(a.results)
    if (res / "hypotheses.json").exists():
        result_figures(res, out)
        print("result figures written")
    else:
        print(f"no benchmark results in {res}: result figures skipped (expected before prereg-v1.0)")


if __name__ == "__main__":
    main()
