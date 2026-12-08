"""CLI and built-in self-test for protbench."""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

from .conc import aliquot_plan, conc_from_reading, seq_props
from .preflight import preflight_sequence
from .html_report import render_ab1_html, render_preflight_html, write_html
from .sanger import ab1_linker_check, ab1_qc_batch, ab1_read, q20_window, read_ab1_traces, write_ab1_synthetic


def selftest(quiet: bool = False) -> int:
    """Run deterministic self-tests across conc, preflight, and sanger modules."""
    ok = bad = 0
    log = (lambda *_: None) if quiet else print

    def gate(name: str, cond: bool) -> None:
        nonlocal ok, bad
        if cond:
            ok += 1
            log(f"  PASS  {name}")
        else:
            bad += 1
            log(f"  FAIL  {name}")

    log("== protbench selftest ==")
    # 1. conc: FASTA header stripping, eps280=0 refusal, BSA correction, upward dilution refusal
    sp_hdr = seq_props(">sp|P00001|TEST Wonky\nMKWVY")
    sp_raw = seq_props("MKWVY")
    gate("conc: FASTA header stripped (no inflated Trp)", sp_hdr["ok"] and sp_hdr["eps280_reduced"] == sp_raw["eps280_reduced"] == 6990.0)
    gate("conc: multi-FASTA refused", not seq_props(">a\nMKW\n>b\nMKW")["ok"])
    gate("conc: zero eps280 refused", not conc_from_reading("AAAAAA", 1.0)["ok"])
    gate("conc: negative A280 refused", not conc_from_reading("MKWVY", -0.1)["ok"])
    c_a280 = conc_from_reading("MKWVY", 1.0, mode="a280")
    c_denat = seq_props("MKWVY", denatured=True)
    gate("conc: denatured GdnHCl coeffs differ from aqueous", c_denat["eps280_reduced"] == 6970.0 and c_a280["ok"])
    gate("conc: upward dilution refused", not aliquot_plan(2.0, 5.0, 4, 50.0)["ok"])
    gate("conc: negative dead volume refused", not aliquot_plan(5.0, 2.0, 4, 50.0, dead_volume_uL=-10.0)["ok"])
    ap = aliquot_plan(10.0, 2.0, 5, 100.0, dead_volume_uL=50.0)
    gate("conc: aliquot plan arithmetic exact", ap["ok"] and ap["take_stock_uL"] == 110.0 and ap["add_diluent_uL"] == 440.0)

    # 2. preflight: acidic vs basic pI buffer guidance & charge monotonicity
    pf_acid = preflight_sequence("MDDDDEEEAAAKW" * 4)
    pf_base = preflight_sequence("MKKKKRRRAAAWY" * 4)
    gate("preflight: acidic protein recommends pH 8.0", pf_acid["ok"] and pf_acid["pI"] < 5.5 and pf_acid["buffer_recommendation"]["recommended_pH"] == 8.0)
    gate("preflight: basic protein recommends pH 6.5", pf_base["ok"] and pf_base["pI"] > 9.5 and pf_base["buffer_recommendation"]["recommended_pH"] == 6.5)

    # 3. sanger: internal low-Q break + pure-stdlib binary ABIF roundtrip + linker collapse detection
    lo, hi = q20_window([40] * 300 + [3] * 200 + [40] * 300)
    gate("sanger: Q40/Q3/Q40 internal drop splits Q20 window", 300 <= (hi - lo) < 350)
    gate("sanger: all-Q5 trace returns (0, 0)", q20_window([5] * 400) == (0, 0))

    lf = "ATGCGTAACGTTCCGGAATTCCGG"
    rf = "GCTAGCTAGGCTTAACCGGTTAAC"
    unit = "GGTGGCGGTGGCTCT"  # GGGGS (15 bp)
    construct = "ATG" + lf + unit * 4 + rf + "TAA"
    with tempfile.TemporaryDirectory() as td:
        p_ok = write_ab1_synthetic(Path(td) / "intact.ab1", "CC" + lf + unit * 4 + rf + "GG", [45] * (4 + len(lf) + 60 + len(rf)))
        p_col = write_ab1_synthetic(Path(td) / "collapsed.ab1", "CC" + lf + unit * 2 + rf + "GG", [45] * (4 + len(lf) + 30 + len(rf)))
        p_slip = write_ab1_synthetic(Path(td) / "slip.ab1", "CC" + lf + unit * 4 + "A" + rf + "GG", [45] * (5 + len(lf) + 60 + len(rf)))
        r1 = ab1_read(p_ok)
        gate("sanger: binary ABIF read roundtrip", r1["ok"] and r1["meanQ"] == 45.0)
        bt = ab1_qc_batch(td, flag_q20=50, flag_meanq=30)
        gate("sanger: batch triage reads 3 files", bt["ok"] and bt["n_read_ok"] == 3 and bt["n_parse_fail"] == 0)
        lk = ab1_linker_check(td, construct)
        verdicts = {r["file"]: r["verdict"] for r in lk["results"]}
        gate("sanger: intact / collapsed / slip verdicts exact",
             verdicts["intact.ab1"].startswith("INTACT")
             and verdicts["collapsed.ab1"].startswith("COLLAPSED (-30 bp; 2x lost)")
             and verdicts["slip.ab1"].startswith("AMBIGUOUS"))

    log(f"selftest: {ok}/{ok + bad} passed")
    return 0 if bad == 0 else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="protbench", description="Zero-dependency protein bench & Sanger .ab1 QC toolkit.")
    ap.add_argument("--selftest", action="store_true", help="Run built-in self-tests across all modules.")
    sub = ap.add_subparsers(dest="cmd")

    p_pre = sub.add_parser("preflight", help="Sequence-layer biophysical preflight.")
    p_pre.add_argument("--seq", required=True, help="Amino-acid sequence or FASTA file.")
    p_pre.add_argument("--html", help="Optional path to write a standalone interactive HTML report.")

    p_conc = sub.add_parser("conc", help="Convert A280 or NanoDrop BSA reading to mg/mL and uM.")
    p_conc.add_argument("--seq", required=True)
    p_conc.add_argument("--reading", type=float, required=True)
    p_conc.add_argument("--mode", choices=("a280", "bsa"), default="a280")
    p_conc.add_argument("--dilution", type=float, default=1.0)
    p_conc.add_argument("--cys-state", default="reduced")
    p_conc.add_argument("--chromophore", default=None)
    p_conc.add_argument("--path-cm", type=float, default=1.0)
    p_conc.add_argument("--denatured", action="store_true")

    p_ali = sub.add_parser("aliquot", help="Plan stock and diluent volumes for aliquots.")
    p_ali.add_argument("--current", type=float, required=True)
    p_ali.add_argument("--target", type=float, required=True)
    p_ali.add_argument("--n", type=int, required=True)
    p_ali.add_argument("--vol", type=float, required=True)
    p_ali.add_argument("--dead", type=float, default=0.0)

    p_ab1 = sub.add_parser("ab1", help="QC one .ab1 file or a folder of .ab1 chromatograms.")
    p_ab1.add_argument("target", help="Path to a .ab1 file or folder.")
    p_ab1.add_argument("--html", help="Optional path to write a standalone 4-color chromatogram HTML report.")

    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()

    if args.cmd == "preflight":
        src = Path(args.seq).read_text(encoding="utf-8") if Path(args.seq).is_file() else args.seq
        res = preflight_sequence(src)
        if args.html:
            write_html(render_preflight_html(res), args.html)
        print(json.dumps(res, indent=2))
        return 0
    if args.cmd == "conc":
        src = Path(args.seq).read_text(encoding="utf-8") if Path(args.seq).is_file() else args.seq
        print(json.dumps(conc_from_reading(
            src, args.reading, mode=args.mode, dilution=args.dilution,
            cys_state=args.cys_state, chromophore=args.chromophore,
            path_cm=args.path_cm, denatured=args.denatured,
        ), indent=2))
        return 0
    if args.cmd == "aliquot":
        print(json.dumps(aliquot_plan(args.current, args.target, args.n, args.vol, dead_volume_uL=args.dead), indent=2))
        return 0
    if args.cmd == "ab1":
        p = Path(args.target)
        res = ab1_qc_batch(p) if p.is_dir() else ab1_read(p)
        if args.html and p.is_file():
            write_html(render_ab1_html(read_ab1_traces(p)), args.html)
        print(json.dumps(res, indent=2))
        return 0

    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
