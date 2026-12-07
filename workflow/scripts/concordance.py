"""Step 7: concordance of reprocessed vs deposited counts, per study.

usage: python workflow/scripts/concordance.py [STUDY ...]

Per sample: Spearman correlation between reprocessed gene counts and the deposited values
(raw counts, CPM, normalised counts or FPKM; rank-based so scale does not matter, but the
deposited quantity is recorded). Low concordance is reported, never tuned away, and does not
cause exclusion unless it reveals a mislabelled sample (frozen rule).

Deposited columns are matched to samples with explicit, per-study label rules (no
expression-based matching). Unmatched columns/samples are listed, not guessed.
Output: qc/concordance.csv (one row per matched sample) and qc/concordance_summary.csv.
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEP = ROOT / "data/external/deposited"


def gene_name_map():
    """gene_name -> gene_id (systematic) from the Ensembl 115 GTF."""
    m = {}
    with gzip.open(ROOT / "ref/Saccharomyces_cerevisiae.R64-1-1.115.gtf.gz", "rt") as fh:
        for line in fh:
            if "\tgene\t" not in line:
                continue
            gid = re.search(r'gene_id "([^"]+)"', line).group(1)
            nm = re.search(r'gene_name "([^"]+)"', line)
            m[gid] = gid
            if nm:
                m[nm.group(1)] = gid
    return m


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower().replace("δ", "d").replace("Δ", "d"))


# ---- deposited loaders: return (DataFrame genes x columns, quantity) --------------------------------
def load(study):
    if study == "GSE115556":
        d = pd.read_csv(DEP / "GSE115556_raw_counts_matrix.csv.gz", index_col=0)
        return d, "raw counts"
    if study == "GSE312455":
        return pd.read_csv(DEP / "GSE312455_HOG1_RSEM_raw_gene_counts.tsv.gz", sep="\t", index_col=0), "RSEM expected counts"
    if study == "GSE331206":
        d = pd.read_csv(DEP / "GSE331206_norm_counts_Scerevisiae.csv.gz", index_col=0)
        return d.select_dtypes("number"), "normalised counts"
    if study == "GSE94495":
        return pd.read_csv(DEP / "GSE94495_fpkm_allsamples.txt.gz", sep="\t", index_col=0), "FPKM"
    if study == "GSE339192":  # columns are sequencing-library IDs (36RZ7R_4, H9B6XN_10 ...); mapped to GSMs via GEO !Sample_description
        parts = []
        for f in sorted(DEP.glob("GSE339192_*_expression_counts_cpm.tsv.gz")):
            d = pd.read_csv(f, sep="\t", index_col=0)
            parts.append(d[[c for c in d.columns if c.endswith("_count")]].rename(columns=lambda c: c[:-6]))
        return pd.concat(parts, axis=1), "counts"
    return None, None


# ---- explicit label rules: deposited column -> normalised key; sample_label -> same key --------------
def key_dep(study, col):
    c = str(col)
    if study == "GSE115556":
        return norm(c)                                  # "17d"
    if study == "GSE94495":                             # WT_t10_1 -> wt|t10|rep2  (0-based replicate)
        s, t, r = c.split("_")
        s = {"WT": "wt", "Str1": "mut1", "Str2": "mut2", "Str3": "mut3"}[s]
        return f"{s}|{t.lower()}|rep{int(r) + 1}"
    if study == "GSE331206":                            # NCYC4285_42_3 -> ncyc4285|42c|3
        s, cond, r = c.split("_")
        cond = cond.lower() + ("c" if cond.isdigit() else "")
        return f"{s.lower()}|{cond}|{r}"
    if study == "GSE312455":                            # DBY8268_WT_H2O2_rep1
        return norm(c)
    return norm(c)


def geo_descriptions(study):
    """GSM -> !Sample_description from the GEO record (data/external/geo_soft/<study>.soft), or {} if absent."""
    f = ROOT / "data/external/geo_soft" / f"{study}.soft"
    out, gsm = {}, None
    if f.exists():
        for ln in open(f, encoding="utf-8", errors="replace"):
            if ln.startswith("^SAMPLE"):
                gsm = ln.split("=", 1)[1].strip()
            elif ln.startswith("!Sample_description") and gsm:  # a GSM can have several description lines
                out[gsm] = " | ".join(filter(None, [out.get(gsm), ln.split("=", 1)[1].strip()]))
    return out


def key_sample(study, label):
    L = str(label)
    if study == "GSE339192":                            # GEO description "36RZ7R_4_H_1" -> deposited column "36RZ7R_4"
        m = re.search(r"(?<![A-Za-z0-9])([A-Z0-9]{6}_[0-9]+)_", L)
        return norm(m.group(1)) if m else None
    if study == "GSE115556":
        return norm(L.split(":")[0])
    if study == "GSE94495":
        m = re.match(r"(wild type|mutated) strain(?: (\d))?, (t\d+), replicate (\d)", L, re.I)
        if not m:
            return None
        s = "wt" if m.group(1).lower() == "wild type" else f"mut{m.group(2)}"
        return f"{s}|{m.group(3).lower()}|rep{m.group(4)}"
    if study == "GSE331206":
        m = re.match(r"(\w+?)_(\w+?)_rep(\d+)", L)
        return f"{m.group(1).lower()}|{m.group(2).lower()}|{m.group(3)}" if m else None
    if study == "GSE312455":                            # "M22 hog1Δ, 0.4 mM H2O2 (30 min), replicate 3" -> deposited "M22_hog1del_H2O2_rep3"
        L = L.replace("Δ", "del")
        m = re.match(r"(\S+) (\S+), (.+?), replicate (\d+)", L)
        if not m:
            return None
        cond = m.group(3).lower()
        cond = ("h2o2" if "h2o2" in cond else "nacl" if "nacl" in cond else "etoh" if "ethanol" in cond
                else "ctrl" if ("control" in cond or "untreated" in cond or "ypd" in cond) else norm(cond))
        geno = "wt" if m.group(2).lower() in ("wt", "wild-type", "wildtype") else norm(m.group(2))
        return norm(f"{m.group(1)}{geno}{cond}rep{m.group(4)}")
    return None


LENGTH_NORMALISED = {"FPKM"}  # deposited quantities corrected for gene length: also compared with our TPM


def sample_tpm(runs, sample_id):
    """Salmon gene TPM for one GSM (mean over its runs), for comparison with length-normalised deposits."""
    rr = runs[(runs.sample_id == sample_id) & (runs.include == "True")].run
    tp = [pd.read_csv(ROOT / "quant" / r / "quant.genes.sf", sep="\t", index_col=0)["TPM"] for r in rr]
    return sum(tp) / len(tp)


def main(studies):
    runs = pd.read_csv(ROOT / "data/metadata/runs.tsv", sep="\t", dtype=str).fillna("")
    names = gene_name_map()
    rows, summ = [], []
    for study in studies or sorted(runs.study.unique()):
        cpath = ROOT / f"data/processed/counts/counts_{study}.tsv"
        if not cpath.exists():
            continue
        C = pd.read_csv(cpath, sep="\t", index_col=0)
        D, qty = load(study)
        if D is None:
            summ.append({"study": study, "deposited": "none (only coverage tracks or no GEO series)", "matched": 0})
            continue
        D.index = D.index.map(lambda g: names.get(str(g), names.get(str(g).upper())))
        D = D[D.index.notna()].groupby(level=0).sum()
        labels = runs[runs.study == study].drop_duplicates("sample_id").set_index("sample_id").sample_label
        if study == "GSE339192":                        # labels carry no library ID; GEO descriptions do
            labels = pd.Series(geo_descriptions(study))
        skey = {s: key_sample(study, labels.get(s, "")) for s in C.columns}
        dkey = {key_dep(study, c): c for c in D.columns}
        genes = C.index.intersection(D.index)
        matched = 0
        for s, k in skey.items():
            if k is None or k not in dkey:
                continue
            a, b = C.loc[genes, s], D.loc[genes, dkey[k]]
            ok = (a + b) > 0
            rho = a[ok].rank().corr(b[ok].rank())
            row = {"study": study, "sample_id": s, "deposited_column": dkey[k], "deposited_quantity": qty,
                   "genes_compared": int(ok.sum()), "spearman": round(rho, 4)}
            if qty in LENGTH_NORMALISED:                # also compare like with like: our TPM vs deposited FPKM
                tp = sample_tpm(runs, s).reindex(genes).fillna(0)
                ok2 = (tp + b) > 0
                row["spearman_tpm"] = round(tp[ok2].rank().corr(b[ok2].rank()), 4)
            rows.append(row)
            matched += 1
        rho = [r["spearman"] for r in rows if r["study"] == study]
        summ.append({"study": study, "deposited": qty, "matched": matched, "samples": C.shape[1],
                     "deposited_columns": D.shape[1], "median_spearman": np.median(rho) if rho else np.nan,
                     "min_spearman": min(rho) if rho else np.nan})
        rt = [r["spearman_tpm"] for r in rows if r["study"] == study and "spearman_tpm" in r]
        if rt:
            summ[-1].update({"median_spearman_tpm": np.median(rt), "min_spearman_tpm": min(rt)})
        print(summ[-1])
    pd.DataFrame(rows).to_csv(ROOT / "qc/concordance.csv", index=False)
    pd.DataFrame(summ).to_csv(ROOT / "qc/concordance_summary.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1:])
