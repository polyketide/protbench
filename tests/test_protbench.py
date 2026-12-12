"""Pytest suite for protbench (zero third-party runtime dependencies enforced)."""
from __future__ import annotations

import ast
from pathlib import Path

from protbench import (
    ab1_assess,
    ab1_companion_parity,
    ab1_linker_check,
    ab1_qc_batch,
    ab1_read,
    ab1_zip_folder_parity,
    aliquot_plan,
    conc_from_reading,
    preflight_sequence,
    seq_props,
)
from protbench.cli import main as cli_main, selftest
from protbench.sanger import q20_window, read_ab1_traces, revcomp, write_ab1_synthetic, write_ab1_with_traces

PKG_DIR = Path(__file__).resolve().parents[1] / "protbench"
STDLIB = {
    "__future__", "argparse", "collections", "glob", "hashlib", "json", "math", "os", "pathlib",
    "re", "statistics", "struct", "sys", "tempfile", "typing", "xml", "zipfile",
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


def test_ab1_traces_zip_parity_and_assess(tmp_path: Path):
    import random
    import zipfile

    rng = random.Random(42)
    ref = "".join(rng.choice("ACGT") for _ in range(1200))
    p_ok = write_ab1_with_traces(tmp_path / "good.ab1", ref[100:850], [45] * 750)
    tr = read_ab1_traces(p_ok)
    assert tr["ok"] is True
    assert tr["st_span"] >= 650 and tr["trace_class"] == "PASS_FULL"

    # Mixed peak check with sec_is_neighbor flag
    p_mix = write_ab1_with_traces(tmp_path / "mix.ab1", "ATCGATCG" * 20, [40] * 160, mixed_sites={40: ("G", 0.5)})
    tr_mix = read_ab1_traces(p_mix)
    assert any(m["pos_1based"] == 41 and "sec_is_neighbor" in m for m in tr_mix["mixed_peaks"])

    # Zip batch QC and parity
    zpath = tmp_path / "run.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.write(p_ok, "good.ab1")
        zf.write(p_mix, "mix.ab1")
    unpacked = tmp_path / "unpacked"
    unpacked.mkdir()
    (unpacked / "good.ab1").write_bytes(p_ok.read_bytes())

    par = ab1_zip_folder_parity(zpath, unpacked)
    assert par["ok"] is True and par["parity_ok"] is False and par["missing_in_dir"] == ["mix.ab1"]

    zqc = ab1_qc_batch(zpath, flag_q20=200, flag_meanq=25)
    assert zqc["ok"] is True and zqc["n_total"] == 2 and zqc["n_read_ok"] == 2

    ass = ab1_assess(zpath, {"ref": ref})
    assert ass["ok"] is True
    by_f = {r["file"]: r for r in ass["results"]}
    assert by_f["good.ab1"]["verdict"] == "PASS"
    assert by_f["mix.ab1"]["verdict"] == "LOW-QUALITY"


def test_v020_genbank_zeropcon_companion_cli_and_webapp(tmp_path: Path, capsys):
    import importlib.util
    import json
    import zipfile

    lf = "ATGCGTAACGTTCCGGAATTCCGG"
    rf = "GCTAGCTAGGCTTAACCGGTTAAC"
    unit = "GGTGGCGGTGGCTCT"
    cds_wt = "ATGGCTAAAGCT" + "CTGATCGATGCT" * 26 + "TAA"
    cds_mut = "ATGGAGAAAGCT" + "CTGATCGATGCT" * 26 + "TAA"
    gb_dna = "AATTCCGG" + cds_wt + "CCGGAATT" + lf + unit * 3 + rf + "CCGG"
    gb_path = tmp_path / "syn.gb"
    gb_path.write_text(
        f"LOCUS       SYN_CONSTRUCT  {len(gb_dna)} bp    DNA     circular\n"
        f"FEATURES             Location/Qualifiers\n"
        f"     CDS             9..{8 + len(cds_wt)}\n"
        f'                     /gene="syn_test_cds"\n'
        f"ORIGIN\n        1 {gb_dna.lower()}\n//\n",
        encoding="utf-8",
    )

    mut_seq = "AATTCCGG" + cds_mut + "CCGGAATT" + lf + unit * 3 + rf + "CCGG"
    p_mut = write_ab1_with_traces(tmp_path / "mut.ab1", mut_seq, [50] * len(mut_seq), raw_early_late=(1200, 900))
    p_zp = write_ab1_with_traces(tmp_path / "zp.ab1", gb_dna, [0] * len(gb_dna), peak_amp=700)

    # GenBank CDS codon_diffs + zero_pcon_strong_trace preserved into REVIEW (not silently dropped as LOW-QUALITY)
    ass = ab1_assess([p_mut, p_zp], gb_path)
    assert ass["ok"] is True
    by_name = {r["file"]: r for r in ass["results"]}
    assert by_name["mut.ab1"]["verdict"] == "REVIEW"
    assert by_name["mut.ab1"]["codon_diffs"] == ["A2E"]
    assert by_name["zp.ab1"]["zero_pcon_strong_trace"] is True
    assert by_name["zp.ab1"]["verdict"] == "REVIEW"

    # Linker check over zip + GenBank construct + >2KB raw DNA Errno-63 guard
    zpath = tmp_path / "run.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.write(p_mut, "mut.ab1")
        zf.write(p_zp, "zp.ab1")
        zf.writestr("mut.fasta", f">mut\n{mut_seq}\n")
        zf.writestr("zp.seq", gb_dna + "A")  # intentional 1-bp mismatch
    lk_zip = ab1_linker_check(zpath, gb_path)
    assert lk_zip["ok"] is True and all(r["verdict"] == "INTACT (3x)" for r in lk_zip["results"])
    lk_long = ab1_linker_check(zpath, "A" * 2400 + lf + unit * 3 + rf + "T" * 400)
    assert lk_long["ok"] is True and lk_long["n_reads"] == 2

    # Companion parity + CLI end-to-end (ab1, assess, linker, parity, --html)
    comp = ab1_companion_parity(zpath)
    assert comp["ok"] is True and comp["checked"] == 2 and comp["exact_match"] == 1 and comp["mismatch"] == 1

    html_out = tmp_path / "report.html"
    assert cli_main(["ab1", str(p_mut), "--html", str(html_out)]) == 0
    ab1_cli = json.loads(capsys.readouterr().out)
    assert ab1_cli["zero_pcon_strong_trace"] is False and "ZERO-PCON STRONG" in html_out.read_text(encoding="utf-8")

    assert cli_main(["assess", str(zpath), "--refs", str(gb_path)]) == 0
    ass_cli = json.loads(capsys.readouterr().out)
    assert ass_cli["tally"]["REVIEW"] == 2

    assert cli_main(["linker", str(zpath), "--construct", str(gb_path)]) == 0
    assert json.loads(capsys.readouterr().out)["n_repeats"] == 3

    assert cli_main(["parity", str(zpath)]) == 0
    assert json.loads(capsys.readouterr().out)["exact_match"] == 1

    # Mode A webapp build smoke check
    spec = importlib.util.spec_from_file_location(
        "build_webapp", Path(__file__).resolve().parents[1] / "tools" / "build_webapp.py"
    )
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    site_dir = tmp_path / "site"
    mod.build(site_dir)
    idx_html = (site_dir / "index.html").read_text(encoding="utf-8")
    assert "runAb1Verify" in idx_html and "ZERO-PCON STRONG" in idx_html
