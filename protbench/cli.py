"""CLI and built-in self-test for protbench."""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import zipfile
from pathlib import Path

from .conc import aliquot_plan, conc_from_reading, seq_props
from .html_report import render_ab1_html, render_preflight_html, write_html
from .preflight import preflight_sequence
from .sanger import (
    ab1_assess,
    ab1_companion_parity,
    ab1_linker_check,
    ab1_qc_batch,
    ab1_read,
    ab1_zip_folder_parity,
    q20_window,
    read_ab1_traces,
    write_ab1_synthetic,
    write_ab1_with_traces,
)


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

        # 4. sanger v0.2.0 gates: 4-channel loading, neighbor-bleed filter, zero-PCON trace, zip/companion parity, GenBank CDS assess
        st_seq = []
        lcg = 1234567
        for _ in range(950):
            lcg = (lcg * 1664525 + 1013904223) & 0xFFFFFFFF
            st_seq.append("ACGT"[(lcg >> 16) & 3])
        ref_dna = "".join(st_seq)
        p_tr = write_ab1_with_traces(Path(td) / "full.ab1", ref_dna[100:850], [45] * 750, raw_early_late=(1200, 900))
        r_tr = read_ab1_traces(p_tr)
        gate(
            "sanger: 4-channel trace ST_span, PASS_FULL & SWEET_SPOT loading",
            r_tr["ok"] and r_tr["st_span"] >= 650 and r_tr["trace_class"] == "PASS_FULL"
            and r_tr["amp_early"] == 1200.0 and r_tr["loading_diagnosis"] == "SWEET_SPOT",
        )

        # Adjacent bleed ("ACGTACGT...", pos 40 = 'A', pos 41 = 'C' with secondary 'A' = prev base)
        p_bleed = write_ab1_with_traces(Path(td) / "bleed.ab1", "ACGTACGT" * 20, [40] * 160, mixed_sites={41: ("A", 0.45)})
        r_bleed = read_ab1_traces(p_bleed)
        gate(
            "sanger: sec_is_neighbor separates adjacent bleed from true mixed peak",
            any(m["pos_1based"] == 42 and m["sec_is_neighbor"] is True for m in r_bleed["mixed_peaks"]),
        )

        p_zp = write_ab1_with_traces(Path(td) / "zerop.ab1", ref_dna[100:500], [0] * 400, peak_amp=700)
        r_zp = read_ab1_traces(p_zp)
        gate(
            "sanger: zero_pcon_strong_trace detects phredless high-RFU chromatogram",
            r_zp["ok"] and r_zp["meanQ"] == 0.0 and r_zp["h1_body_med"] >= 600.0 and r_zp["zero_pcon_strong_trace"] is True,
        )

        zpath = Path(td) / "batch.zip"
        with zipfile.ZipFile(zpath, "w") as zf:
            zf.write(p_tr, "full.ab1")
            zf.write(p_zp, "zerop.ab1")
            zf.write(p_zp, "sub/zerop_copy.ab1")
            zf.writestr("full.fasta", f">full\n{ref_dna[100:850]}\n")
            zf.writestr("zerop.seq", ref_dna[100:500])
        zqc = ab1_qc_batch(zpath, flag_q20=200, flag_meanq=25)
        unpacked = Path(td) / "unpacked"
        unpacked.mkdir()
        (unpacked / "full.ab1").write_bytes(p_tr.read_bytes())
        par_zf = ab1_zip_folder_parity(zpath, unpacked)
        gate(
            "sanger: .zip direct batch triage & zip-vs-folder SHA-256 parity",
            zqc["ok"] and zqc["n_total"] == 3 and zqc["summary"]["n_zero_pcon_strong_trace"] == 2
            and par_zf["ok"] and not par_zf["parity_ok"] and "zerop.ab1" in par_zf["missing_in_dir"],
        )

        comp = ab1_companion_parity(zpath)
        gate(
            "sanger: companion .fasta/.seq basecall parity",
            comp["ok"] and comp["checked"] == 2 and comp["exact_match"] == 2 and comp["mismatch"] == 0 and comp["missing_companion"] == 1,
        )

        cds_wt = "ATGGCTAAAGCT" + "CTGATCGATGCT" * 26 + "TAA"
        cds_mut = "ATGGAGAAAGCT" + "CTGATCGATGCT" * 26 + "TAA"
        gb_path = Path(td) / "construct.gb"
        gb_dna = "AATTCCGG" + cds_wt + "CCGGAATT"
        gb_path.write_text(
            f"LOCUS       SYN_CONSTRUCT  {len(gb_dna)} bp    DNA     circular\n"
            f"FEATURES             Location/Qualifiers\n"
            f"     CDS             9..{8 + len(cds_wt)}\n"
            f"                     /gene=\"test_orf\"\n"
            f"ORIGIN\n        1 {gb_dna.lower()}\n//\n",
            encoding="utf-8",
        )
        p_mut = write_ab1_with_traces(Path(td) / "mut.ab1", "AATTCCGG" + cds_mut + "CCGGAATT", [50] * len(gb_dna))
        ass = ab1_assess(p_mut, gb_path)
        long_raw = "A" * 2500 + lf + unit * 4 + rf + "T" * 500
        lk_long = ab1_linker_check([p_ok], long_raw)
        gate(
            "sanger: ab1_assess GenBank CDS whole-codon diff & long-DNA Errno-63 guard",
            ass["ok"] and ass["results"][0]["verdict"] == "REVIEW" and ass["results"][0]["codon_diffs"] == ["A2E"]
            and lk_long["ok"] and lk_long["results"][0]["verdict"] == "INTACT (4x)",
        )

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

    p_ab1 = sub.add_parser("ab1", help="QC one .ab1 file, folder, or .zip archive of chromatograms.")
    p_ab1.add_argument("target", help="Path to a .ab1 file, directory, or .zip archive.")
    p_ab1.add_argument("--html", help="Optional path to write a standalone 4-color chromatogram HTML report.")

    p_ass = sub.add_parser("assess", help="Align .ab1 / folder / .zip reads to reference constructs & call CDS codon diffs.")
    p_ass.add_argument("reads", help="Path to a .ab1 file, folder, or .zip archive.")
    p_ass.add_argument("--refs", nargs="*", default=[], help="Reference construct files/folders (.fasta, .gb, .dna).")
    p_ass.add_argument("--min-q", type=int, default=30)
    p_ass.add_argument("--min-q20", type=int, default=300)
    p_ass.add_argument("--min-identity", type=float, default=0.90)
    p_ass.add_argument("--min-coverage", type=float, default=0.90)

    p_lnk = sub.add_parser("linker", help="Flank-anchored repeat-linker verification (e.g. (GGGGS)n).")
    p_lnk.add_argument("reads", help="Path to a .ab1 file, folder, or .zip archive.")
    p_lnk.add_argument("--construct", default=None, help="Construct DNA/FASTA/.gb/.dna path or sequence.")
    p_lnk.add_argument("--lflank", default=None)
    p_lnk.add_argument("--rflank", default=None)
    p_lnk.add_argument("--expected-len", type=int, default=None)
    p_lnk.add_argument("--unit-bp", type=int, default=15)
    p_lnk.add_argument("--flank", type=int, default=24)

    p_par = sub.add_parser("parity", help="Verify .zip-vs-folder SHA-256 parity or .ab1 vs paired .fasta/.seq basecalls.")
    p_par.add_argument("target", help="Path to a .zip archive, directory, or .ab1 file.")
    p_par.add_argument("other", nargs="?", default=None, help="Optional unpacked folder (for zip-vs-folder parity) or companion .fasta/.seq.")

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
        is_batch = p.is_dir() or (p.is_file() and p.suffix.lower() == ".zip")
        res = ab1_qc_batch(p) if is_batch else ab1_read(p)
        if args.html and p.is_file() and not is_batch:
            write_html(render_ab1_html(read_ab1_traces(p)), args.html)
        print(json.dumps(res, indent=2))
        return 0
    if args.cmd == "assess":
        refs_arg: str | list[str] = args.refs[0] if len(args.refs) == 1 else args.refs
        print(json.dumps(ab1_assess(
            args.reads, refs_arg, min_q=args.min_q, min_q20=args.min_q20,
            min_identity=args.min_identity, min_coverage=args.min_coverage,
        ), indent=2))
        return 0
    if args.cmd == "linker":
        print(json.dumps(ab1_linker_check(
            args.reads, args.construct, flank=args.flank,
            lflank=args.lflank, rflank=args.rflank,
            expected_len=args.expected_len, unit_bp=args.unit_bp,
        ), indent=2))
        return 0
    if args.cmd == "parity":
        tp = Path(args.target)
        op = Path(args.other) if args.other else None
        if op is not None and tp.is_file() and tp.suffix.lower() == ".zip" and op.is_dir():
            res = ab1_zip_folder_parity(tp, op)
        else:
            res = ab1_companion_parity(tp, args.other)
        print(json.dumps(res, indent=2))
        return 0

    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
