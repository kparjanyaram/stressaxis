"""Step 2: build data/metadata/runs.tsv from the ENA file reports and config/config.yaml.

One row per sequencing run. Library-type exclusions are decided from metadata only,
before any expression data is looked at (frozen rule in config/qc_rules.yaml).
"""
import glob
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
TAG_PAT = re.compile(r"quant-?seq|3'?\s*-?tag|3prime|lexogen|tag-?seq", re.I)
RIBO_PAT = re.compile(r"ribo[-_ ]?seq|footprint|\bribo_", re.I)


def sample_id(row):
    m = re.search(r"(GSM\d+)", str(row["experiment_title"]))
    if m:
        return m.group(1)
    title = str(row["experiment_title"]).split(":")[-1].strip()
    return re.sub(r"\W+", "_", title).strip("_") or row["run_accession"]


def sample_label(row):
    t = str(row["experiment_title"])
    m = re.search(r"GSM\d+:\s*(.*?)(?:\s+Saccharomyces cerevisiae.*)?$", t)
    return (m.group(1) if m else t.split(":")[-1]).strip()


def library_decision(row):
    text = " ".join(str(row[c]) for c in ("experiment_title", "sample_title", "library_selection"))
    if TAG_PAT.search(text):
        return False, "3prime-tag library"
    if RIBO_PAT.search(text):
        return False, "ribosome-footprint library (not RNA-seq)"
    if row["library_strategy"] != "RNA-Seq":
        return False, f"non-RNA-seq library (library_strategy={row['library_strategy']}; ribosome footprint runs in this series)"
    return True, ""


def main():
    cfg = yaml.safe_load(open(ROOT / "config/config.yaml"))
    frames = []
    for s in cfg["studies"]:
        files = glob.glob(str(ROOT / f"data/metadata/ena/{s['id']}.{s['project']}.tsv"))
        if not files:
            sys.exit(f"missing ENA report for {s['id']}")
        df = pd.read_csv(files[0], sep="\t", dtype=str).fillna("")
        df["study"] = s["id"]
        df["tier"] = s["tier"]
        df["sample_id"] = df.apply(sample_id, axis=1)
        df["sample_label"] = df.apply(sample_label, axis=1)
        dec = df.apply(library_decision, axis=1)
        df["include"] = [d[0] for d in dec]
        df["exclusion_reason"] = [d[1] for d in dec]
        if not s.get("include", True):
            df["include"] = False
            df["exclusion_reason"] = "study excluded: " + s.get("reason", "")
        frames.append(df)
    runs = pd.concat(frames, ignore_index=True)
    runs["fastq_https"] = runs["fastq_ftp"].str.split(";").apply(lambda xs: ";".join("https://" + x for x in xs if x))
    runs = runs.rename(columns={"run_accession": "run"})
    cols = ["study", "tier", "run", "sample_id", "sample_label", "library_layout", "library_strategy",
            "library_selection", "instrument_model", "read_count", "base_count", "fastq_bytes",
            "fastq_md5", "fastq_https", "include", "exclusion_reason"]
    runs = runs[cols].sort_values(["tier", "study", "sample_id", "run"])
    out = ROOT / "data/metadata/runs.tsv"
    runs.to_csv(out, sep="\t", index=False)
    # QC gate for stage 1: every included sample maps to >= 1 run with FASTQ + MD5
    inc = runs[runs.include]
    bad = inc[(inc.fastq_https == "") | (inc.fastq_md5 == "")]
    summary = runs.groupby(["tier", "study", "include"]).agg(runs=("run", "count"), samples=("sample_id", "nunique"),
                                                             gb=("fastq_bytes", lambda b: round(sum(sum(int(x) for x in v.split(";") if x) for v in b) / 1e9, 1)))
    print(summary.to_string())
    print(f"\nwrote {out}: {len(runs)} runs, {len(inc)} included; included runs lacking FASTQ/MD5: {len(bad)}")
    if len(bad):
        print(bad[["study", "run", "sample_id"]].to_string())


if __name__ == "__main__":
    main()
