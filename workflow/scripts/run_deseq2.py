"""Step 8: PyDESeq2 per study on the Phase 2 contrast table.

usage: python workflow/scripts/run_deseq2.py [STUDY ...]

Input  data/metadata/contrasts.tsv  (the frozen Phase 2 contrast table, re-keyed to sample_id)
       columns: contrast_id, study, sample_id, role (treatment|control), batch (optional)
Output data/processed/de/<study>__<contrast_id>.tsv   gene_id, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
Design: ~ condition, plus + batch when the study declares batches (e.g. GSE312455).
Samples excluded by the frozen QC rules (qc_<study>.tsv: excluded == True) are dropped first.
"""
import sys
from pathlib import Path

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

ROOT = Path(__file__).resolve().parents[2]


def run_contrast(counts, qc, ct, cid, study, inference):
    ct = ct[ct.sample_id.isin(counts.columns)]
    if "excluded" in qc:
        ct = ct[~ct.sample_id.map(qc["excluded"]).fillna(False).astype(bool)]
    if ct.role.nunique() < 2 or ct.groupby("role").size().min() < 2:
        print(f"  {cid}: skipped (fewer than 2 samples per arm after QC)")
        return
    meta = ct.set_index("sample_id")[["role"]].rename(columns={"role": "condition"})
    design = "~condition"
    if "batch" in ct and ct.batch.fillna("").astype(str).str.len().gt(0).all() and ct.batch.nunique() > 1:
        meta["batch"] = ct.set_index("sample_id")["batch"].astype(str)
        design = "~batch + condition"
    X = counts[meta.index].T
    X = X.loc[:, X.sum(0) > 0]
    dds = DeseqDataSet(counts=X, metadata=meta, design=design, refit_cooks=True, inference=inference, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "treatment", "control"], inference=inference, quiet=True)
    st.summary()
    res = st.results_df
    res.index.name = "gene_id"
    out = ROOT / "data/processed/de" / f"{study}__{cid}.tsv"
    res.to_csv(out, sep="\t")
    print(f"  {cid}: n={len(meta)} design={design} -> {out.name}")


def main(studies):
    ct_all = pd.read_csv(ROOT / "data/metadata/contrasts.tsv", sep="\t", dtype=str)
    (ROOT / "data/processed/de").mkdir(parents=True, exist_ok=True)
    inference = DefaultInference(n_cpus=4)
    for study in studies or sorted(ct_all.study.unique()):
        cpath = ROOT / f"data/processed/counts/counts_{study}.tsv"
        if not cpath.exists():
            print(f"{study}: no reprocessed counts (deposited-count fallback applies)")
            continue
        counts = pd.read_csv(cpath, sep="\t", index_col=0)
        qc = pd.read_csv(ROOT / f"data/processed/counts/qc_{study}.tsv", sep="\t", index_col=0)
        print(study)
        for cid, ct in ct_all[ct_all.study == study].groupby("contrast_id"):
            run_contrast(counts, qc, ct, cid, study, inference)


if __name__ == "__main__":
    main(sys.argv[1:])
