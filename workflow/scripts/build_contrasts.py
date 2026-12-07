"""Phase 2 contrast table (approved 7 Dec 2026, Amendment 06), built from GEO/ENA sample labels only (no expression data).

usage: python workflow/scripts/build_contrasts.py
Output: data/metadata/contrasts.tsv  (long format: one row per sample per contrast)
        data/metadata/contrasts_summary.tsv  (one row per contrast)
Columns: contrast_id, study, sample_id, role (treatment/control), batch, stressor, stressor_class,
         oxidative_sensitivity, genotype, primary, note
Only samples kept by QC (qc_<study>.tsv excluded == False) are used.

stressor_class (primary analysis): oxidative = H2O2 only; other_stress = every other stressor.
oxidative_sensitivity = True for H2O2, arsenite, menadione (pre-specified sensitivity analysis).
primary = the wild-type, no-cofactor contrast(s) of each study-stressor (GRI/H2 unit); others are secondary.
"""
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OXIDATIVE_SENS = {"H2O2", "arsenite", "menadione"}


def kept(study):
    Q = pd.read_csv(ROOT / f"data/processed/counts/qc_{study}.tsv", sep="\t", index_col=0)
    return Q[~Q.excluded.astype(bool)]


def add(rows, cid, study, Q, treat, ctrl, stressor, genotype, primary, note="", batch=""):
    t, c = Q.index[treat], Q.index[ctrl]
    if len(t) < 2 or len(c) < 2:
        print(f"skip {cid}: {len(t)} treatment / {len(c)} control samples kept")
        return
    cls = "oxidative" if stressor == "H2O2" else "other_stress"
    for role, ids in (("treatment", t), ("control", c)):
        for s in ids:
            rows.append({"contrast_id": cid, "study": study, "sample_id": s, "role": role, "batch": batch,
                         "stressor": stressor, "stressor_class": cls,
                         "oxidative_sensitivity": stressor in OXIDATIVE_SENS, "genotype": genotype,
                         "primary": primary, "note": note})


def main():
    rows = []
    # GSE42983: 0.4 mM H2O2, 0.5 h vs 0 h, per strain (BY4741 WT, ecm5D, snt2D)
    Q = kept("GSE42983"); g = Q.condition_group
    for geno in ["WT", "ecm5D", "snt2D"]:
        add(rows, f"GSE42983_{geno}_H2O2_0.5h", "GSE42983", Q, g == f"{geno}_0.5hrs", g == f"{geno}_0hrs",
            "H2O2", geno, geno == "WT", "0.4 mM H2O2, 30 min")
    # GSE226082: 0.6 mM H2O2, 30 min
    Q = kept("GSE226082"); g = Q.condition_group
    add(rows, "GSE226082_WT_H2O2", "GSE226082", Q, g == "SUB280 WT+peroxide", g == "SUB280 WT", "H2O2", "WT", True,
        "0.6 mM H2O2, 30 min")
    add(rows, "GSE226082_rad6_H2O2", "GSE226082", Q, g == "SUB280 rad6Δ+peroxide", g == "SUB280 rad6Δ", "H2O2",
        "rad6Δ", False, "0.6 mM H2O2, 30 min; 3 of 4 samples flagged unstranded (libtype_flag): library batch confounded with rad6Δ")
    # PRJNA435567: "normal and oxidative stress conditions" (BioProject); agent not stated
    Q = kept("PRJNA435567"); g = Q.condition_group
    add(rows, "PRJNA435567_WT_oxidative", "PRJNA435567", Q, g == "RNA_stress", g == "RNA_normal", "H2O2", "WT", True,
        "CONFIRM: BioProject says only 'oxidative stress'; agent recorded as H2O2 from the frozen Tier 1 list")
    # GSE339192: wild-type stress vs unstressed (primary); +CHX and Sis1 anchor-away (secondary)
    Q = kept("GSE339192"); g = Q.condition_group
    names = {"AZC": "AZC", "DZA": "DZA", "NaCl": "NaCl", "arsenite": "arsenite", "heat shock": "heat shock"}
    for k, st in names.items():
        add(rows, f"GSE339192_WT_{k.replace(' ', '')}", "GSE339192", Q, g == f"wild-type, {k}", g == "wild-type, unstressed",
            st, "WT", True)
        add(rows, f"GSE339192_WT_CHX_{k.replace(' ', '')}", "GSE339192", Q, g == f"wild-type, {k} + CHX",
            g == "wild-type, unstressed + CHX", st, "WT", False, "cycloheximide in both arms")
        add(rows, f"GSE339192_Sis1AA_{k.replace(' ', '')}", "GSE339192", Q, g == f"Sis1-AA (+rapamycin), {k}",
            g == "Sis1-AA (+rapamycin), unstressed", st, "Sis1-AA", False, "Sis1 anchor-away (+rapamycin) in both arms")
    # GSE94495: 0.4 M NaCl, 10 and 20 min vs 0 min, per strain
    Q = kept("GSE94495"); g = Q.condition_group
    for strain, tag in [("wild type strain", "WT"), ("Mutated strain 1", "Mut1"), ("Mutated strain 2", "Mut2"),
                        ("Mutated strain 3", "Mut3")]:
        for t in ["t10", "t20"]:
            add(rows, f"GSE94495_{tag}_NaCl_{t}", "GSE94495", Q, g == f"{strain}, {t}", g == f"{strain}, t0", "NaCl",
                tag, tag == "WT" and t == "t20", f"0.4 M NaCl, {t[1:]} min")
    # GSE312455: three backgrounds x (WT, hog1Δ) x (H2O2, NaCl, ethanol) vs unstressed
    Q = kept("GSE312455"); g = Q.condition_group
    stress = {"H2O2": "0.4 mM H2O2 (30 min)", "NaCl": "0.4 M NaCl (45 min)", "ethanol": "5% (v/v) ethanol (30 min)"}
    for bg in ["DBY8268", "M22", "YPS606"]:
        for geno in ["wild-type", "hog1Δ"]:
            for st, lab in stress.items():
                add(rows, f"GSE312455_{bg}_{'WT' if geno == 'wild-type' else 'hog1'}_{st}", "GSE312455", Q,
                    g == f"{bg} {geno}, {lab}", g == f"{bg} {geno}, unstressed control (0 min)", st,
                    f"{bg} {geno}", geno == "wild-type", lab)
    # GSE115556: 20 min stress after 5 min kinase-inhibitor step; WT only (kinase-allele strains out of scope)
    Q = kept("GSE115556")
    f = Q.sample_label.str.split(":", expand=True)       # id:stress:genotype+rep:media:inhibitor
    geno = f[2].str.replace(r"\d+$", "", regex=True)
    stressors = {"Azetidine": "azetidine", "Fluconazole": "fluconazole", "Glucose_Dropout": "glucose dropout",
                 "Heatshock": "heat shock", "Menadione": "menadione", "Rapamycin": "rapamycin", "Salt": "NaCl",
                 "Tunicamycin": "tunicamycin"}
    for inh in ["None", "Cocktail"]:
        ctrl = (geno == "WT") & (f[1] == "YPD") & (f[3] == "YPD") & (f[4] == inh)
        for k, st in stressors.items():
            treat = (geno == "WT") & (f[1] == k) & (f[3] == "YPD") & (f[4] == inh)
            add(rows, f"GSE115556_WT_{inh}_{k}", "GSE115556", Q, treat.values, ctrl.values, st, "WT", inh == "None",
                f"20 min; kinase inhibitor: {inh} in both arms")
    C = pd.DataFrame(rows)
    out = ROOT / "data/metadata"
    C.to_csv(out / "contrasts.tsv", sep="\t", index=False)
    S = (C.groupby(["contrast_id", "study", "stressor", "stressor_class", "oxidative_sensitivity", "genotype", "primary", "note"])
         .role.value_counts().unstack(fill_value=0).reset_index())
    S.to_csv(out / "contrasts_summary.tsv", sep="\t", index=False)
    print(f"{C.contrast_id.nunique()} contrasts, {int(S.primary.sum())} primary; by class:")
    print(S.groupby(["stressor_class", "primary"]).size().to_string())


if __name__ == "__main__":
    main()
