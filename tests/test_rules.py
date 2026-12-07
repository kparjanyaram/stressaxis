"""Unit tests for manifest, QC-grouping and concordance label rules. Run: scripts/sx python -m pytest -q tests"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

from types import SimpleNamespace  # noqa: E402

from aggregate_counts import condition_group, exclusion_reasons, mad, qc_gene_set  # noqa: E402
from gri import score as gri_score  # noqa: E402
from osi import auroc, build_osi, growth_adjust, score_osi  # noqa: E402
from benchmark import h5_percentiles, loso_scores, run as run_benchmark  # noqa: E402
import make_figures  # noqa: E402
from build_manifest import library_decision, sample_id, sample_label  # noqa: E402
from concordance import key_dep, key_sample  # noqa: E402


def row(**kw):
    base = {"experiment_title": "", "sample_title": "", "library_selection": "cDNA", "library_strategy": "RNA-Seq",
            "run_accession": "SRR1"}
    base.update(kw)
    return base


def test_ribo_and_other_excluded():
    assert library_decision(row(experiment_title="Illumina MiSeq sequencing: Ribo_stress_rep1", library_strategy="OTHER"))[0] is False
    assert library_decision(row(library_strategy="OTHER"))[0] is False
    assert library_decision(row(experiment_title="QuantSeq 3' mRNA"))[1] == "3prime-tag library"
    assert library_decision(row())[0] is True


def test_sample_id_and_label():
    r = row(experiment_title="Illumina HiSeq 2000 sequencing: GSM1054400: snt2D_0hrs_rep2 Saccharomyces cerevisiae RNA-Seq")
    assert sample_id(r) == "GSM1054400"
    assert sample_label(r) == "snt2D_0hrs_rep2"
    r = row(experiment_title="NextSeq 500 sequencing: RNA_stress_rep1")
    assert sample_id(r) == "RNA_stress_rep1"


def test_condition_group_strips_replicate():
    assert condition_group("snt2D_0hrs_rep2") == condition_group("snt2D_0hrs_rep3") == "snt2D_0hrs"
    assert condition_group("wild type strain, t10, replicate 2") == "wild type strain, t10"
    assert condition_group("SUB280 WT+peroxide_rep1 [SM062M]") == "SUB280 WT+peroxide"


def test_mad():
    assert mad([1, 2, 3, 4, 100]) == 1


def test_concordance_keys_match():
    assert key_dep("GSE94495", "WT_t10_1") == key_sample("GSE94495", "wild type strain, t10, replicate 2")
    assert key_dep("GSE94495", "Str2_t0_0") == key_sample("GSE94495", "Mutated strain 2, t0, replicate 1")
    assert key_dep("GSE331206", "NCYC4285_42_3") == key_sample("GSE331206", "NCYC4285_42C_rep3")
    assert key_dep("GSE115556", "21k") == key_sample("GSE115556", "21k:Fluconazole:WT3:YPD:None")


RULES = {"min_reads_assigned_to_genes": 2_000_000, "min_salmon_mapping_rate": 0.50,
         "replicate_correlation_abs_floor": 0.90, "mapping_rate_rule": "flag"}


def sample(reads=10_000_000, maprate=0.8, corr=0.98, thr=0.95):
    return SimpleNamespace(reads_assigned_to_genes=reads, mapping_rate=maprate, replicate_corr=corr,
                           replicate_corr_threshold=thr)


def test_amendment03_low_mapping_is_flag_only():
    d = exclusion_reasons(sample(maprate=0.45), RULES)
    assert d["a01"] and d["a02"] and not d["current"]
    d = exclusion_reasons(sample(maprate=0.45), {**RULES, "mapping_rate_rule": "exclude"})
    assert d["current"] == d["a02"] != ""


def test_amendment03_keeps_reads_and_replicate_rules():
    assert "reads_assigned" in exclusion_reasons(sample(reads=1_900_000, maprate=0.3), RULES)["current"]
    assert "replicate_corr" in exclusion_reasons(sample(corr=0.85, thr=0.88), RULES)["current"]
    d = exclusion_reasons(sample(corr=0.93, thr=0.95), RULES)  # relative rule only: Amendment 02 floor keeps it
    assert d["a01"] and not d["a02"] and not d["current"]
    assert exclusion_reasons(sample(), RULES) == {"a01": "", "a02": "", "a03": "", "current": ""}


def test_concordance_gse312455_deletion_symbol():
    assert key_dep("GSE312455", "M22_hog1del_H2O2_rep3") == key_sample("GSE312455", "M22 hog1Δ, 0.4 mM H2O2 (30 min), replicate 3")
    assert key_dep("GSE312455", "YPS606_WT_CTRL_rep1") == key_sample("GSE312455", "YPS606 wild-type, unstressed control (0 min), replicate 1")


def test_amendment04_counts_protein_coding_outside_rrna():
    s = sample(reads=100_000)
    s.reads_assigned_all_genes = 3_000_000  # mostly rRNA-locus reads (TAR1)
    d = exclusion_reasons(s, RULES)
    assert not d["a03"] and "reads_assigned_protein_coding" in d["current"]
    genes = qc_gene_set()
    assert "YLR154W-C" not in genes and "YAL001C" in genes and len(genes) > 6000


def test_concordance_gse339192_library_id():
    assert key_dep("GSE339192", "36RZ7R_4") == key_sample("GSE339192", "36RZ7R_4_H_1")
    assert key_dep("GSE339192", "H9B6XN_10") == key_sample("GSE339192", "H9B6XN_10_CHX_1")
    assert key_sample("GSE339192", "wild-type, heat shock, rep1") is None


def test_library_rule_excludes_3prime_tag_under_every_rule_set():
    s = sample()
    s.library_rule = "library_type 3prime_tag (GEO protocol; frozen library rule)"
    d = exclusion_reasons(s, RULES)
    assert all("3prime_tag" in d[k] for k in ("a01", "a02", "a03", "current"))


def test_gri_score_is_least_squares_projection():
    import pandas as pd
    w = pd.Series({"A": 2.0, "B": -1.0, "C": 1.0})
    s, n = gri_score(pd.Series({"A": 0.2, "B": -0.1, "C": 0.1}), w)   # L = 0.1 * w exactly
    assert n == 3 and abs(s - 0.1) < 1e-12
    s, n = gri_score(pd.Series({"A": 2.0, "B": float("nan"), "D": 5.0}), w)      # NaN and non-GRI genes ignored
    assert n == 1 and s == 1.0


def test_osi_on_synthetic_data():
    import numpy as np
    import pandas as pd
    rng = np.random.default_rng(1214)
    genes = [f"G{i:03d}" for i in range(300)]
    cols = [f"ox{i}" for i in range(4)] + [f"ot{i}" for i in range(6)]
    A = pd.DataFrame(rng.normal(0, 0.3, (300, 10)), index=genes, columns=cols)
    A.loc[genes[:60], cols[:4]] += 2.0      # oxidative-specific up genes
    A.loc[genes[60:120], cols[:4]] -= 2.0   # oxidative-specific down genes
    classes = pd.Series(["oxidative"] * 4 + ["other_stress"] * 6, index=cols)
    up, down = build_osi(A, classes)
    assert len(up) == len(down) == 50 and set(up) <= set(genes[:60]) and set(down) <= set(genes[60:120])
    scores = pd.Series({c: score_osi(A[c], up, down) for c in cols})
    assert auroc(scores, classes) == 1.0
    assert auroc(pd.Series(0.0, index=cols), classes) == 0.5


def test_growth_adjust_removes_gri_component():
    import pandas as pd
    beta = pd.Series({"A": 2.0, "B": -1.0})
    lfc = pd.Series({"A": 1.0, "B": -0.5, "C": 3.0})
    adj = growth_adjust(lfc, 0.5, beta)
    assert adj.tolist() == [0.0, 0.0, 3.0]


def _synthetic_benchmark(signal):
    import numpy as np
    import pandas as pd
    rng = np.random.default_rng(7)
    genes = [f"G{i:03d}" for i in range(400)]
    # 7 studies like the real design: 3 oxidative-only, 1 mixed, 3 other-only
    design = [("s1", "oxidative")] + [("s2", "oxidative")] + [("s3", "oxidative")] + \
             [("s4", "oxidative")] * 3 + [("s4", "other_stress")] * 6 + \
             [("s5", "other_stress")] * 5 + [("s6", "other_stress")] * 8 + [("s7", "other_stress")]
    cols = [f"c{i}" for i in range(len(design))]
    study = pd.Series([d[0] for d in design], index=cols)
    classes = pd.Series([d[1] for d in design], index=cols)
    A = pd.DataFrame(rng.normal(0, 0.5, (400, len(cols))), index=genes, columns=cols)
    ox = classes.index[classes == "oxidative"]
    A.loc[genes[:80], ox] += signal
    A.loc[genes[80:160], ox] -= signal
    gri = pd.Series(-0.05, index=cols)
    unit = study + "|" + classes
    return A, classes, study, gri, unit


def test_benchmark_detects_signal_and_respects_null():
    A, classes, study, gri, unit = _synthetic_benchmark(signal=2.0)
    res, sc, rnd, perm, h5 = run_benchmark(A, classes, study, gri, unit, n_random=10, n_boot=50, n_perm=30)
    assert len(sc) == len(classes)                      # every contrast scored out of sample
    assert res["H3"]["loso_auroc"] == 1.0 and res["H3"]["supported"]
    assert res["H5"]["h2o2_contrasts"] == 6 and res["H5"]["median_percentile"] == 1.0
    assert res["H2"]["units_gri_negative"] == res["H2"]["units"]
    A0, classes0, study0, gri0, unit0 = _synthetic_benchmark(signal=0.0)
    res0 = run_benchmark(A0, classes0, study0, gri0, unit0, n_random=10, n_boot=50, n_perm=30)[0]
    assert not res0["H3"]["supported"]


def test_result_figures_from_synthetic_benchmark(tmp_path):
    import json
    import pandas as pd
    A, classes, study, gri, unit = _synthetic_benchmark(signal=1.0)
    res, sc, rnd, perm, h5 = run_benchmark(A, classes, study, gri, unit, n_random=10, n_boot=30, n_perm=20)
    r = tmp_path / "res"
    r.mkdir()
    json.dump(res, open(r / "hypotheses.json", "w"))
    pd.DataFrame({"study": study, "stressor": classes, "class": classes, "gri": gri, "osi_loso": sc}).to_csv(
        r / "contrast_scores.tsv", sep="\t")
    pd.Series(rnd, name="auroc").to_csv(r / "random_splits.tsv", sep="\t")
    pd.Series(perm, name="auroc").to_csv(r / "permutations.tsv", sep="\t")
    h5.to_csv(r / "h5_percentiles.tsv", sep="\t", index=False)
    pd.DataFrame({"CTT1": -gri * 10, "CTA1": -gri * 5, "gri": gri}).to_csv(r / "exploratory_catalase.tsv", sep="\t")
    make_figures.main(["--results", str(r), "--out", str(tmp_path / "fig"), "--results-only"])
    for f in ["fig3_gri.png", "fig4_auroc.png", "fig5_h5.png", "fig6_catalase.png", "table2_hypotheses.md"]:
        assert (tmp_path / "fig" / f).exists()
    assert "H4 | withdrawn" in (tmp_path / "fig" / "table2_hypotheses.md").read_text()
