"""Fold-change concordance: reprocessed contrasts vs the same contrasts computed from deposited data.

usage: python workflow/scripts/fc_concordance.py
A pipeline check (workflow Step 7), not a hypothesis test; it never changes a sample or contrast decision.

For every contrast in contrasts.tsv whose study has a deposited matrix (see concordance.py):
  * deposited raw / expected counts (GSE115556, GSE312455, GSE339192): PyDESeq2 with the same design on the
    deposited counts of the same samples (rounded), giving the deposited-count LFC;
  * deposited FPKM (GSE94495): log2((mean FPKM treatment + 1) / (mean FPKM control + 1)).
Samples are matched with concordance.py's explicit label rules; a contrast is compared only if every arm keeps
>= 2 matched samples. Metrics over genes with reprocessed baseMean >= 10:
  spearman_lfc         Spearman correlation of the two LFC vectors
  sign_agreement_sig   share of genes significant in both (padj < 0.05; count deposits only) with the same sign
Output: qc/fc_concordance.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from concordance import gene_name_map, geo_descriptions, key_dep, key_sample, load  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
COUNT_LIKE = {"raw counts", "RSEM expected counts", "counts"}


def deposited(study, names, runs):
    D, qty = load(study)
    if D is None:
        return None, None, {}
    D.index = D.index.map(lambda g: names.get(str(g), names.get(str(g).upper())))
    D = D[D.index.notna()].groupby(level=0).sum()
    labels = runs[runs.study == study].drop_duplicates("sample_id").set_index("sample_id").sample_label
    if study == "GSE339192":
        labels = pd.Series(geo_descriptions(study))
    dkey = {key_dep(study, c): c for c in D.columns}
    smap = {s: dkey.get(key_sample(study, labels.get(s, ""))) for s in labels.index}
    return D, qty, {s: c for s, c in smap.items() if c is not None}


def deseq_lfc(X, roles, inference):
    meta = pd.DataFrame({"condition": roles}, index=X.index)
    X = X.loc[:, X.sum(0) > 0]
    dds = DeseqDataSet(counts=X, metadata=meta, design="~condition", inference=inference, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "treatment", "control"], inference=inference, quiet=True)
    st.summary()
    return st.results_df


def main():
    runs = pd.read_csv(ROOT / "data/metadata/runs.tsv", sep="\t", dtype=str).fillna("")
    ct = pd.read_csv(ROOT / "data/metadata/contrasts.tsv", sep="\t", dtype=str)
    names, inference, out = gene_name_map(), DefaultInference(n_cpus=4), []
    for study, cs in ct.groupby("study"):
        D, qty, smap = deposited(study, names, runs)
        if D is None:
            continue
        for cid, c in cs.groupby("contrast_id"):
            c = c[c.sample_id.isin(smap)]
            n = c.groupby("role").size()
            row = {"study": study, "contrast_id": cid, "primary": c.primary.iloc[0] if len(c) else "",
                   "deposited_quantity": qty, "matched_treatment": int(n.get("treatment", 0)),
                   "matched_control": int(n.get("control", 0))}
            if n.get("treatment", 0) < 2 or n.get("control", 0) < 2:
                out.append({**row, "note": "fewer than 2 matched samples per arm"})
                continue
            ours = pd.read_csv(ROOT / f"data/processed/de/{study}__{cid}.tsv", sep="\t", index_col=0)
            cols = [smap[s] for s in c.sample_id]
            if qty in COUNT_LIKE:
                X = D[cols].T.round().astype(int)
                X.index = c.sample_id.values
                dep = deseq_lfc(X, c.role.values, inference)
            else:
                t = D[[smap[s] for s in c.sample_id[c.role == "treatment"]]].mean(1)
                k = D[[smap[s] for s in c.sample_id[c.role == "control"]]].mean(1)
                dep = pd.DataFrame({"log2FoldChange": np.log2((t + 1) / (k + 1)), "padj": np.nan})
            g = ours.index[ours.baseMean >= 10].intersection(dep.index)
            a, b = ours.loc[g, "log2FoldChange"], dep.loc[g, "log2FoldChange"]
            ok = a.notna() & b.notna()
            row.update({"genes_compared": int(ok.sum()), "spearman_lfc": round(a[ok].rank().corr(b[ok].rank()), 4)})
            sig = ok & (ours.loc[g, "padj"] < 0.05) & (dep.loc[g, "padj"] < 0.05)
            if sig.any():
                row.update({"genes_sig_both": int(sig.sum()),
                            "sign_agreement_sig": round(float((np.sign(a[sig]) == np.sign(b[sig])).mean()), 4)})
            out.append(row)
            print(f"{cid}: rho={row['spearman_lfc']} n={row['genes_compared']}")
    R = pd.DataFrame(out)
    R.to_csv(ROOT / "qc/fc_concordance.csv", index=False)
    done = R.dropna(subset=["spearman_lfc"]) if "spearman_lfc" in R else R
    print(done.groupby("study").spearman_lfc.agg(["count", "median", "min"]).round(3).to_string())


if __name__ == "__main__":
    main()
