"""Library protocol per study from GEO sample records (frozen rules: library-type exclusion and strandedness flag).

usage: python workflow/scripts/geo_library.py
Input:  data/external/geo_soft/<GSE>.soft  (GEO acc.cgi?targ=gsm&form=text&view=full, downloaded 2026-12-07)
Output: data/metadata/geo_library.tsv  (study, protocol_class, evidence)

protocol_class, decided from the text only (no expression data), first match wins:
  3prime_tag  QuantSeq / 3' mRNA-seq  -> excluded by the frozen library rule (config/qc_rules.yaml)
  stranded    stranded, dUTP, directional, strand-specific, KAPA mRNA HyperPrep (dUTP-based)
  unstranded  TruSeq RNA Sample Preparation (v1/v2, non-stranded), unstranded, non-stranded
  not_stated  anything else, or no GEO series
"""
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RULES = [
    ("3prime_tag", r"quantseq|3['′] ?mrna"),
    ("stranded", r"(?<!non-)(?<!un)stranded|dutp|directional|strand-specific|kapa mrna hyperprep"),
    ("unstranded", r"truseq rna sample prep|non-stranded|unstranded"),
]
FIELDS = ("!Sample_extract_protocol", "!Sample_data_processing", "!Sample_library_strategy", "!Sample_description")


def classify(text: str):
    t = text.lower()
    for cls, pat in RULES:
        m = re.search(pat, t)
        if m:
            s = max(0, m.start() - 60)
            return cls, text[s:m.end() + 60].strip()
    return "not_stated", ""


def main():
    rows = []
    for f in sorted((ROOT / "data/external/geo_soft").glob("*.soft")):
        lines = {ln.split("=", 1)[1].strip() for ln in open(f, encoding="utf-8", errors="replace")
                 if ln.startswith(FIELDS) and "=" in ln}
        cls, ev = classify(" | ".join(sorted(lines)))
        rows.append({"study": f.stem, "protocol_class": cls, "evidence": ev})
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "data/metadata/geo_library.tsv", sep="\t", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
