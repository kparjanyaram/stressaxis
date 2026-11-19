"""Unit tests for manifest, QC-grouping and concordance label rules. Run: scripts/sx python -m pytest -q tests"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

from aggregate_counts import condition_group, mad  # noqa: E402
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
