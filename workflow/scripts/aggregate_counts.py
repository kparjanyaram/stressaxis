"""Step 6: per-study gene counts, QC metrics and frozen exclusion rules.

usage: python workflow/scripts/aggregate_counts.py STUDY

Outputs
  data/processed/counts/counts_<study>.tsv      genes x samples, integer (NumReads summed over runs of a GSM)
  data/processed/counts/qc_<study>.tsv          per-sample QC metrics + exclusion decision
  data/processed/counts/pca_<study>.tsv         PC1/PC2 of log1p CPM
  qc/exclusions.tsv                             appended log of every exclusion with its reason
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]


def condition_group(label: str) -> str:
    g = re.sub(r"(?i)[,_ ]*(replicate|rep|biorep|r)[ _-]*\d+\b", "", label)
    g = re.sub(r"\[.*?\]", "", g)
    return re.sub(r"[\s,_]+$", "", g).strip() or label


def run_metrics(run: str) -> dict:
    q = ROOT / "quant" / run
    meta = json.load(open(q / "aux_info" / "meta_info.json"))
    lib = json.load(open(q / "lib_format_counts.json"))
    fp = ROOT / "qc" / "fastp" / f"{run}.json"
    fpj = json.load(open(fp)) if fp.exists() else {}
    return {
        "num_processed": meta.get("num_processed", np.nan),
        "num_mapped": meta.get("num_mapped", np.nan),
        "salmon_libtype": lib.get("expected_format", ""),
        "libtype_compatible_frac": lib.get("compatible_fragment_ratio", np.nan),
        "fastp_reads_before": fpj.get("summary", {}).get("before_filtering", {}).get("total_reads", np.nan),
        "fastp_reads_passed": fpj.get("filtering_result", {}).get("passed_filter_reads", np.nan),
        "adapter_trimmed_reads": fpj.get("adapter_cutting", {}).get("adapter_trimmed_reads", np.nan),
    }


def mad(x):
    x = np.asarray(x, float)
    return np.median(np.abs(x - np.median(x)))


def exclusion_reasons(row, rules: dict) -> dict:
    """Exclusion reasons for one sample under each rule set ("" = kept).

    a01: Amendment 01 (frozen 19 Nov): reads, mapping rate, relative replicate correlation.
    a02: Amendment 02: the relative replicate rule fires only below the absolute floor.
    current: Amendment 03 if rules["mapping_rate_rule"] == "flag": mapping rate no longer excludes.
    """
    floor = rules.get("replicate_correlation_abs_floor")
    reads = []
    if row.reads_assigned_to_genes < rules["min_reads_assigned_to_genes"]:
        reads.append(f"reads_assigned {int(row.reads_assigned_to_genes)} < {rules['min_reads_assigned_to_genes']}")
    maprate = []
    if row.mapping_rate < rules["min_salmon_mapping_rate"]:
        maprate.append(f"mapping_rate {row.mapping_rate:.3f} < {rules['min_salmon_mapping_rate']}")
    rel = row.replicate_corr < row.replicate_corr_threshold
    rep01 = [f"replicate_corr {row.replicate_corr:.3f} < median-3MAD {row.replicate_corr_threshold:.3f}"] if rel else []
    rep02 = ([f"replicate_corr {row.replicate_corr:.3f} < median-3MAD {row.replicate_corr_threshold:.3f} and < {floor}"]
             if rel and (floor is None or row.replicate_corr < floor) else [])
    a02 = reads + maprate + rep02
    current = reads + rep02 if rules.get("mapping_rate_rule") == "flag" else a02
    return {"a01": "; ".join(reads + maprate + rep01), "a02": "; ".join(a02), "current": "; ".join(current)}


def main(study: str):
    rules = yaml.safe_load(open(ROOT / "config/qc_rules.yaml"))["sample_exclusion"]
    runs = pd.read_csv(ROOT / "data/metadata/runs.tsv", sep="\t", dtype=str).fillna("")
    runs = runs[(runs.study == study) & (runs.include == "True")]
    done = [r for r in runs.run if (ROOT / "quant" / r / "quant.genes.sf").exists()]
    missing = sorted(set(runs.run) - set(done))
    runs = runs[runs.run.isin(done)]
    if runs.empty:
        sys.exit(f"{study}: no quantified runs")

    counts, metrics = {}, []
    for sid, grp in runs.groupby("sample_id"):
        tot = None
        m = {"sample_id": sid, "sample_label": grp.sample_label.iloc[0], "runs": ";".join(grp.run),
             "library_layout": grp.library_layout.iloc[0]}
        agg = {}
        for r in grp.run:
            g = pd.read_csv(ROOT / "quant" / r / "quant.genes.sf", sep="\t", index_col=0)["NumReads"]
            tot = g if tot is None else tot.add(g, fill_value=0)
            for k, v in run_metrics(r).items():
                agg.setdefault(k, []).append(v)
        counts[sid] = tot
        for k, v in agg.items():
            m[k] = ";".join(sorted(set(v))) if isinstance(v[0], str) else float(np.nansum(v))
        m["mapping_rate"] = m["num_mapped"] / m["num_processed"] if m["num_processed"] else np.nan
        metrics.append(m)

    C = pd.DataFrame(counts).fillna(0).round().astype(int).sort_index()
    C.index.name = "gene_id"
    Q = pd.DataFrame(metrics).set_index("sample_id").loc[C.columns]
    Q.index.name = "sample_id"
    Q["reads_assigned_to_genes"] = C.sum(0)
    Q["genes_detected"] = (C > 0).sum(0)
    Q["condition_group"] = Q.sample_label.map(condition_group)

    # replicate correlation: mean Spearman to other samples in the same condition group (fallback: whole study)
    logc = np.log1p(C)
    R = logc.rank().corr(method="pearson")  # Spearman via ranks
    rep = {}
    for s in C.columns:
        peers = [p for p in Q.index[Q.condition_group == Q.loc[s, "condition_group"]] if p != s]
        if not peers:
            peers = [p for p in C.columns if p != s]
        rep[s] = R.loc[s, peers].mean() if peers else np.nan
    Q["replicate_corr"] = pd.Series(rep)
    med, md = np.nanmedian(Q.replicate_corr), mad(Q.replicate_corr.dropna())
    Q["replicate_corr_threshold"] = med - rules["replicate_correlation_mad_k"] * md

    decisions = [exclusion_reasons(row, rules) for _, row in Q.iterrows()]
    Q["low_mapping_rate"] = Q.mapping_rate < rules["min_salmon_mapping_rate"]  # Amendment 03: reported flag
    Q["excluded_amendment01"] = [bool(d["a01"]) for d in decisions]
    Q["excluded_amendment02"] = [bool(d["a02"]) for d in decisions]
    Q["exclusion_reason_amendment02"] = [d["a02"] for d in decisions]
    Q["excluded"] = [bool(d["current"]) for d in decisions]
    Q["exclusion_reason"] = [d["current"] for d in decisions]

    # PCA on log1p CPM of kept samples
    keep = Q.index[~Q.excluded]
    cpm = C[keep] / C[keep].sum(0) * 1e6
    X = np.log1p(cpm).T
    X = X.loc[:, X.var() > 0]
    Xc = X - X.mean()
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    var = S**2 / (S**2).sum()
    pca = pd.DataFrame({"PC1": U[:, 0] * S[0], "PC2": U[:, 1] * S[1] if len(S) > 1 else 0}, index=keep)
    pca["condition_group"] = Q.loc[keep, "condition_group"]
    pca.attrs["var"] = var[:2]

    out = ROOT / "data/processed/counts"
    out.mkdir(parents=True, exist_ok=True)
    C.to_csv(out / f"counts_{study}.tsv", sep="\t")
    Q.to_csv(out / f"qc_{study}.tsv", sep="\t")
    pca.to_csv(out / f"pca_{study}.tsv", sep="\t")
    ex_path = ROOT / "qc/exclusions.tsv"
    ex = Q[Q.excluded][["exclusion_reason"]].assign(study=study).reset_index()
    old = pd.read_csv(ex_path, sep="\t") if ex_path.exists() else pd.DataFrame(columns=["sample_id", "exclusion_reason", "study"])
    old = old[old.study != study]
    pd.concat([old, ex[["sample_id", "exclusion_reason", "study"]]]).to_csv(ex_path, sep="\t", index=False)

    print(f"{study}: {C.shape[1]} samples, {C.shape[0]} genes, {int(Q.excluded.sum())} excluded "
          f"({int(Q.excluded_amendment02.sum())} before Amendment 03), {int(Q.low_mapping_rate.sum())} low-mapping flagged, "
          f"median mapping {Q.mapping_rate.median():.3f}, median assigned {int(Q.reads_assigned_to_genes.median())}, "
          f"libtypes {sorted(set(Q.salmon_libtype))}, PC1/PC2 var {var[0]:.2f}/{var[1] if len(var) > 1 else 0:.2f}, "
          f"runs not quantified: {len(missing)}")


if __name__ == "__main__":
    main(sys.argv[1])
