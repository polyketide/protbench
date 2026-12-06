"""Pytest suite for protbench (zero third-party runtime dependencies enforced)."""
from __future__ import annotations

import ast
from pathlib import Path

from protbench import ab1_linker_check, ab1_qc_batch, ab1_read, aliquot_plan, conc_from_reading, preflight_sequence, seq_props
from protbench.cli import selftest
from protbench.sanger import q20_window, revcomp, write_ab1_synthetic

PKG_DIR = Path(__file__).resolve().parents[1] / "protbench"
STDLIB = {
    "__future__", "argparse", "glob", "json", "math", "os", "pathlib",
    "re", "statistics", "struct", "sys", "tempfile", "typing",
}


def test_selftest_passes():
    assert selftest(quiet=True) == 0


def test_stdlib_only_imports():
    for py in PKG_DIR.glob("*.py"):
        tree = ast.parse(py.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    assert top in STDLIB or top == "protbench", f"non-stdlib import {top} in {py.name}"
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                top = node.module.split(".")[0]
                assert top in STDLIB or top == "protbench", f"non-stdlib import {top} in {py.name}"


def test_chromophore_bias_warning_and_bsa_correction():
    res = conc_from_reading("MKWVYAAAKK", 1.0, mode="bsa", chromophore="plp")
    assert res["ok"] is True
    assert any("BIASED HIGH" in w for w in res["warnings"])


def test_preflight_liabilities_and_cys_flag():
    res = preflight_sequence("MNGDSCNITWYA" * 3)
    assert res["ok"] is True
    assert len(res["liabilities"]["deamidation_NG_NS"]) == 3
    assert len(res["liabilities"]["isomerization_DG_DS"]) == 3
    assert len(res["liabilities"]["N_glyc_sequon_NxST"]) == 3
    assert any("Cys" in f for f in res["buffer_recommendation"]["flags"])


def test_sanger_reverse_complement_linker_and_corrupt_file(tmp_path: Path):
    lf = "ATGCGTAACGTTCCGGAATTCCGG"
    rf = "GCTAGCTAGGCTTAACCGGTTAAC"
    unit = "GGTGGCGGTGGCTCT"
    construct = "ATG" + lf + unit * 3 + rf + "TAA"
    rc_seq = revcomp("AA" + lf + unit * 3 + rf + "TT")
    p_rc = write_ab1_synthetic(tmp_path / "rev.ab1", rc_seq, [40] * len(rc_seq))
    p_bad = tmp_path / "corrupt.ab1"
    p_bad.write_bytes(b"NOT_ABIF_DATA")

    res = ab1_linker_check([p_rc, p_bad], construct)
    assert res["ok"] is True
    by_name = {r["file"]: r for r in res["results"]}
    assert by_name["rev.ab1"]["orient"] == "rc"
    assert by_name["rev.ab1"]["verdict"] == "INTACT (3x)"
    assert by_name["corrupt.ab1"]["verdict"] == "parse-fail"

    bt = ab1_qc_batch(tmp_path, flag_q20=40, flag_meanq=25)
    assert bt["n_read_ok"] == 1 and bt["n_parse_fail"] == 1


def test_q20_window_short_read():
    assert q20_window([40] * 10, window=20) == (0, 0)
    assert aliquot_plan(5.0, 2.5, 4, 20.0, mw_Da=50000.0)["final_uM"] == 50.0
    assert seq_props("MKWVY")["ok"] is True
    assert ab1_read(Path("/nonexistent/file.ab1"))["ok"] is False
