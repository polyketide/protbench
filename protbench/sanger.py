"""Pure-stdlib Sanger `.ab1` (ABIF binary format) trace reader, batch QC, and repeat-linker verifier.

No Biopython required: reads Applied Biosystems ABIF binary directories directly via ``struct``
(``PBAS`` basecalls and ``PCON`` per-base Phred scores). Flag-not-fabricate throughout:
corrupt traces are flagged, internal low-quality collapses break the Q20 trust window, and
repeat linkers are checked by anchoring the two unique flanking sequences rather than aligning
the phase-slipping repeat itself.
"""
from __future__ import annotations

import glob
import hashlib
import os
import re
import statistics
import struct
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any

_CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


# --------------------------------------------------------------------------- Pure-stdlib ABIF parser
def read_ab1(path: str | Path) -> tuple[str, list[int]]:
    """Read basecalls and Phred quality scores from a binary ABIF ``.ab1`` file."""
    raw = Path(path).read_bytes()
    if len(raw) < 34 or raw[:4] != b"ABIF":
        raise ValueError("not an ABIF (.ab1) file: missing 'ABIF' magic header")
    # Directory entry at bytes 6..34 describes the directory table itself (tag 'tdir').
    _tag, _num, _etype, esize, nelems, _dsize, doff, _dh = struct.unpack(">4sihhiiii", raw[6:34])
    if esize != 28 or nelems <= 0 or doff < 0 or doff + nelems * 28 > len(raw):
        raise ValueError("corrupt ABIF directory header")

    tags: dict[tuple[str, int], bytes] = {}
    for i in range(nelems):
        off = doff + i * 28
        tag_b, num, _et, _es, _ne, dsize, data_off, _dh = struct.unpack(">4sihhiiii", raw[off:off + 28])
        tag = tag_b.decode("latin1")
        if tag not in ("PBAS", "PCON"):
            continue
        if dsize <= 4:
            payload = raw[off + 20:off + 20 + dsize]
        else:
            if data_off < 0 or data_off + dsize > len(raw):
                raise ValueError(f"ABIF tag {tag}{num} points outside file bounds")
            payload = raw[data_off:data_off + dsize]
        tags[(tag, num)] = payload

    # Tag number 2 is the user-edited call when present; fall back to tag 1 (machine call).
    seq_b = tags.get(("PBAS", 2)) or tags.get(("PBAS", 1))
    qual_b = tags.get(("PCON", 2)) or tags.get(("PCON", 1))
    if seq_b is None:
        raise ValueError("ABIF file lacks PBAS basecall tag")
    seq = seq_b.decode("ascii", errors="replace").strip()
    if qual_b is None:
        raise ValueError("ABIF file lacks PCON Phred quality tag")
    quals = list(qual_b[:len(seq)])
    if len(quals) != len(seq):
        raise ValueError(f"PBAS length ({len(seq)}) != PCON length ({len(quals)})")
    return seq, quals


def write_ab1_synthetic(path: str | Path, seq: str, quals: list[int]) -> Path:
    """Write a minimal valid ABIF binary ``.ab1`` file (for deterministic offline tests)."""
    seq_b = seq.encode("ascii")
    qual_b = bytes(max(0, min(93, int(q))) for q in quals)
    if len(seq_b) != len(qual_b):
        raise ValueError("seq and quals must have equal length")

    header_len = 128
    pbas_off = header_len
    pcon_off = pbas_off + len(seq_b)
    dir_off = pcon_off + len(qual_b)

    def _entry(tag: bytes, num: int, etype: int, payload: bytes, offset: int) -> bytes:
        dsize = len(payload)
        if dsize <= 4:
            inline = payload.ljust(4, b"\x00")
            return struct.pack(">4sihhii", tag, num, etype, 1, dsize, dsize) + inline + struct.pack(">i", 0)
        return struct.pack(">4sihhiiii", tag, num, etype, 1, dsize, dsize, offset, 0)

    tdir_entry = struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, 2, 56, dir_off, 0)
    header = (b"ABIF" + struct.pack(">h", 101) + tdir_entry).ljust(header_len, b"\x00")
    entries = _entry(b"PBAS", 2, 2, seq_b, pbas_off) + _entry(b"PCON", 2, 2, qual_b, pcon_off)
    out = Path(path)
    out.write_bytes(header + seq_b + qual_b + entries)
    return out


# --------------------------------------------------------------------------- QC & linker sensors
def q20_window(quals: list[int], threshold: int = 20, window: int = 20) -> tuple[int, int]:
    """Longest contiguous run of ``window``-bp sliding windows with mean Phred >= ``threshold``.

    Unlike naive end-trimming, an internal collapse (e.g., Q40 / Q3 / Q40) splits the run so
    a low-quality middle stretch is never reported inside the trusted window.
    """
    n = len(quals)
    if n < window:
        return 0, 0
    run_start = best_lo = best_hi = None
    running = sum(quals[:window])
    for i in range(n - window + 1):
        if i:
            running += quals[i + window - 1] - quals[i - 1]
        if running >= threshold * window:
            if run_start is None:
                run_start = i
            if best_lo is None or (i + window) - run_start > best_hi - best_lo:
                best_lo, best_hi = run_start, i + window
        else:
            run_start = None
    return (best_lo, best_hi) if best_lo is not None else (0, 0)


def _mean_q(quals: list[int]) -> float:
    return round(sum(quals) / len(quals), 1) if quals else 0.0


def revcomp(dna: str) -> str:
    return dna.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _translate(dna: str) -> str:
    return "".join(_CODON_TABLE.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def _fuzzy_find(read: str, sub: str, max_frac: float = 0.15) -> tuple[int, int]:
    """Best ungapped match of ``sub`` inside ``read`` within ``max_frac`` mismatches."""
    length = len(sub)
    if length == 0 or len(read) < length:
        return -1, length
    budget = int(length * max_frac)
    best = (budget + 1, -1)
    for i in range(len(read) - length + 1):
        mm = 0
        for a, b in zip(read[i:i + length], sub):
            if a != b:
                mm += 1
                if mm > best[0]:
                    break
        if mm < best[0]:
            best = (mm, i)
            if mm == 0:
                break
    return (best[1], best[0]) if best[1] >= 0 else (-1, length)


def _iter_ab1_sources(reads: str | Path | list[str | Path], *, recursive: bool = True) -> list[tuple[str, bytes | Path]]:
    """Collect ``(relative_name, bytes_or_Path)`` pairs from a ``.ab1``, folder, ``.zip``, or list."""
    sources: list[tuple[str, bytes | Path]] = []
    if isinstance(reads, (str, Path)):
        rp = Path(reads)
        if rp.is_file() and rp.suffix.lower() == ".zip":
            with zipfile.ZipFile(rp, "r") as zf:
                for n in sorted(zf.namelist()):
                    if n.lower().endswith(".ab1") and not os.path.basename(n).startswith("._") and not n.startswith("__MACOSX"):
                        sources.append((n, zf.read(n)))
        elif rp.is_dir():
            pat = os.path.join(str(rp), "**", "*.ab1") if recursive else os.path.join(str(rp), "*.ab1")
            for f in sorted(glob.glob(pat, recursive=recursive)):
                if not os.path.basename(f).startswith("._"):
                    sources.append((os.path.relpath(f, str(rp)), Path(f)))
        elif rp.is_file():
            sources.append((rp.name, rp))
    else:
        for r in reads:
            rp = Path(r)
            if rp.is_file() and rp.suffix.lower() == ".zip":
                sources.extend(_iter_ab1_sources(rp, recursive=recursive))
            elif rp.is_dir():
                sources.extend(_iter_ab1_sources(rp, recursive=recursive))
            else:
                sources.append((rp.name, rp))
    return sources


def ab1_read(path: str | Path, bin_size: int = 100) -> dict[str, Any]:
    """QC summary for one ``.ab1`` chromatogram, including 4-channel trace metrics when present."""
    p = Path(path)
    if not p.is_file():
        return {"ok": False, "error": f"missing file: {path}"}
    tr = read_ab1_traces(p)
    if not tr.get("ok"):
        return {"ok": False, "error": tr.get("error", "parse fail")}
    seq = tr["seq"]
    quals = tr["quals"]
    lo, hi = tr["q20_window"]
    ns = [i for i, c in enumerate(seq) if c in "Nn"]
    mp = tr["mixed_peaks"]
    profile = [
        {"start": b, "end": b + len(quals[b:b + bin_size]), "meanQ": _mean_q(quals[b:b + bin_size])}
        for b in range(0, len(quals), bin_size)
    ]
    return {
        "ok": True,
        "file": p.name,
        "length": len(seq),
        "meanQ": _mean_q(quals),
        "q20_window": [lo, hi],
        "q20_window_len": hi - lo,
        "st_span": tr["st_span"],
        "st_window": tr["st_window"],
        "st_meanQ": tr["st_meanQ"],
        "trace_class": tr["trace_class"],
        "amp_early": tr["amp_early"],
        "amp_late": tr["amp_late"],
        "r_decay": tr["r_decay"],
        "loading_diagnosis": tr["loading_diagnosis"],
        "h1_body_med": tr["h1_body_med"],
        "med_f2_body": tr["med_f2_body"],
        "zero_pcon_strong_trace": tr["zero_pcon_strong_trace"],
        "n_mixed_peaks": len(mp),
        "n_mixed_non_neighbor": sum(1 for m in mp if not m.get("sec_is_neighbor")),
        "n_count": len(ns),
        "n_positions": ns[:40],
        "profile": profile,
    }


def ab1_zip_folder_parity(zip_path: str | Path, folder_path: str | Path) -> dict[str, Any]:
    """Check ``.ab1`` completeness and SHA-256 parity between a ``.zip`` archive and an unpacked folder."""
    zp, fp = Path(zip_path), Path(folder_path)
    if not zp.is_file():
        return {"ok": False, "error": f"missing zip: {zip_path}"}
    if not fp.is_dir():
        return {"ok": False, "error": f"not a folder: {folder_path}"}
    zip_map: dict[str, str] = {}
    with zipfile.ZipFile(zp, "r") as zf:
        for n in zf.namelist():
            if n.lower().endswith(".ab1") and not os.path.basename(n).startswith("._") and not n.startswith("__MACOSX"):
                zip_map[os.path.basename(n)] = hashlib.sha256(zf.read(n)).hexdigest()
    dir_map: dict[str, str] = {}
    for f in glob.glob(os.path.join(str(fp), "**", "*.ab1"), recursive=True):
        bn = os.path.basename(f)
        if not bn.startswith("._"):
            dir_map[bn] = hashlib.sha256(Path(f).read_bytes()).hexdigest()
    missing = sorted(set(zip_map) - set(dir_map))
    extra = sorted(set(dir_map) - set(zip_map))
    mismatch = sorted(k for k in set(zip_map) & set(dir_map) if zip_map[k] != dir_map[k])
    return {
        "ok": True,
        "zip": zp.name,
        "folder": fp.name,
        "n_zip_ab1": len(zip_map),
        "n_dir_ab1": len(dir_map),
        "missing_in_dir": missing,
        "extra_in_dir": extra,
        "sha_mismatch": mismatch,
        "parity_ok": not missing and not mismatch,
    }


def ab1_companion_parity(target: str | Path, companion: str | Path | None = None) -> dict[str, Any]:
    """Verify exact ``PBAS`` basecall parity between ``.ab1`` files and paired ``.fasta`` / ``.seq`` files."""
    def _parse_comp_seq(text: str) -> str:
        lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
        if lines and lines[0].startswith(">"):
            return "".join(ln for ln in lines if not ln.startswith(">")).upper()
        return "".join(lines).upper()

    def _diff_bp(a: str, b: str) -> int:
        m = min(len(a), len(b))
        return sum(1 for x, y in zip(a[:m], b[:m]) if x != y) + abs(len(a) - len(b))

    tp = Path(target)
    if companion is not None:
        if not tp.is_file():
            return {"ok": False, "error": f"missing .ab1 target: {target}"}
        tr = read_ab1_traces(tp)
        if not tr.get("ok"):
            return {"ok": False, "error": tr.get("error", "parse fail")}
        is_cfile = False
        try:
            cp = Path(companion)
            if len(str(companion)) < 1024 and "\n" not in str(companion):
                is_cfile = cp.is_file()
        except OSError:
            is_cfile = False
        if not is_cfile and isinstance(companion, Path):
            return {"ok": False, "error": f"missing companion file: {companion}"}
        comp_txt = Path(companion).read_text(encoding="utf-8", errors="replace") if is_cfile else str(companion)
        ab1_seq = tr["seq"].upper()
        comp_seq = _parse_comp_seq(comp_txt)
        exact = ab1_seq == comp_seq
        mm = [] if exact else [{"file": tp.name, "ab1_len": len(ab1_seq), "companion_len": len(comp_seq), "diff_bp": _diff_bp(ab1_seq, comp_seq)}]
        return {"ok": True, "checked": 1, "exact_match": 1 if exact else 0, "mismatch": 0 if exact else 1, "missing_companion": 0, "mismatches": mm}

    pairs: list[tuple[str, bytes, str | None]] = []
    if tp.is_file() and tp.suffix.lower() == ".zip":
        with zipfile.ZipFile(tp, "r") as zf:
            names = [n for n in zf.namelist() if not os.path.basename(n).startswith("._") and not n.startswith("__MACOSX")]
            by_stem: dict[str, str] = {}
            for n in names:
                nl = n.lower()
                if nl.endswith((".fasta", ".fa", ".seq")):
                    stem = re.sub(r"\.(?:fasta|fa|seq)$", "", nl)
                    by_stem.setdefault(stem, n)
            for n in sorted(names):
                if n.lower().endswith(".ab1"):
                    stem = re.sub(r"\.ab1$", "", n.lower())
                    cname = by_stem.get(stem)
                    ctext = zf.read(cname).decode("utf-8", errors="replace") if cname else None
                    pairs.append((n, zf.read(n), ctext))
    elif tp.is_dir():
        for f in sorted(glob.glob(os.path.join(str(tp), "**", "*.ab1"), recursive=True)):
            if os.path.basename(f).startswith("._"):
                continue
            fp = Path(f)
            ctext = None
            for ext in (".fasta", ".fa", ".seq"):
                cand = fp.with_suffix(ext)
                if cand.is_file():
                    ctext = cand.read_text(encoding="utf-8", errors="replace")
                    break
            pairs.append((os.path.relpath(f, str(tp)), fp.read_bytes(), ctext))
    elif tp.is_file():
        ctext = None
        for ext in (".fasta", ".fa", ".seq"):
            cand = tp.with_suffix(ext)
            if cand.is_file():
                ctext = cand.read_text(encoding="utf-8", errors="replace")
                break
        pairs.append((tp.name, tp.read_bytes(), ctext))
    else:
        return {"ok": False, "error": f"missing target: {target}"}

    checked = exact_n = mm_n = missing_n = 0
    mismatches: list[dict[str, Any]] = []
    for rel, raw_b, ctext in pairs:
        if ctext is None:
            missing_n += 1
            continue
        tr = read_ab1_traces(raw_b, name=os.path.basename(rel))
        if not tr.get("ok"):
            mismatches.append({"file": rel, "ab1_len": 0, "companion_len": len(_parse_comp_seq(ctext)), "diff_bp": -1})
            mm_n += 1
            checked += 1
            continue
        checked += 1
        ab1_seq = tr["seq"].upper()
        comp_seq = _parse_comp_seq(ctext)
        if ab1_seq == comp_seq:
            exact_n += 1
        else:
            mm_n += 1
            mismatches.append({"file": rel, "ab1_len": len(ab1_seq), "companion_len": len(comp_seq), "diff_bp": _diff_bp(ab1_seq, comp_seq)})
    return {"ok": True, "checked": checked, "exact_match": exact_n, "mismatch": mm_n, "missing_companion": missing_n, "mismatches": mismatches}


def ab1_qc_batch(
    folder_or_zip: str | Path,
    *,
    recursive: bool = True,
    flag_q20: int = 500,
    flag_meanq: float = 28.0,
) -> dict[str, Any]:
    """Triage a directory or ``.zip`` archive of ``.ab1`` chromatograms in one pass."""
    root = Path(folder_or_zip)
    if not (root.is_dir() or (root.is_file() and root.suffix.lower() in (".zip", ".ab1"))):
        return {"ok": False, "error": f"not a folder, .zip, or .ab1: {folder_or_zip}"}
    entries = _iter_ab1_sources(root, recursive=recursive)
    if not entries:
        return {"ok": False, "error": f"no .ab1 files under {folder_or_zip}"}
    rows: list[dict[str, Any]] = []
    flagged: list[dict[str, Any]] = []
    failed: list[dict[str, Any]] = []
    class_counts: dict[str, int] = defaultdict(int)
    sha_lines: list[str] = []
    n_zero_pcon_strong = 0
    for rel, src in entries:
        raw_b = src if isinstance(src, (bytes, bytearray)) else Path(src).read_bytes()
        sha_lines.append(f"{hashlib.sha256(raw_b).hexdigest()}  {rel}\n")
        tr = read_ab1_traces(raw_b, name=os.path.basename(rel))
        if not tr.get("ok"):
            failed.append({"file": rel, "error": tr.get("error", "parse fail")})
            continue
        q20_len = tr["q20_window_len"]
        mq = tr["meanQ"]
        zp = tr["zero_pcon_strong_trace"]
        if zp:
            n_zero_pcon_strong += 1
        class_counts[tr["trace_class"]] += 1
        row = {
            "file": rel,
            "length": tr["length"],
            "meanQ": mq,
            "q20_window_len": q20_len,
            "st_span": tr["st_span"],
            "trace_class": tr["trace_class"],
            "loading_diagnosis": tr["loading_diagnosis"],
            "zero_pcon_strong_trace": zp,
        }
        rows.append(row)
        if q20_len < flag_q20 or mq < flag_meanq:
            flagged_row = dict(row)
            if zp:
                flagged_row["flag_reason"] = "zero_pcon_strong_trace"
            flagged.append(flagged_row)
    summary: dict[str, Any] = {}
    if rows:
        summary = {
            "median_length": int(statistics.median(r["length"] for r in rows)),
            "median_q20_window": int(statistics.median(r["q20_window_len"] for r in rows)),
            "median_st_span": int(statistics.median(r["st_span"] for r in rows)),
            "median_meanQ": round(statistics.median(r["meanQ"] for r in rows), 1),
            "n_zero_pcon_strong_trace": n_zero_pcon_strong,
            "class_counts": dict(sorted(class_counts.items())),
        }
    batch_sha256 = hashlib.sha256("".join(sorted(sha_lines)).encode("utf-8")).hexdigest()
    return {
        "ok": True,
        "batch_sha256": batch_sha256,
        "n_total": len(entries),
        "n_read_ok": len(rows),
        "n_flagged": len(flagged),
        "n_parse_fail": len(failed),
        "summary": summary,
        "flagged": flagged,
        "parse_fail": failed,
    }


def _auto_linker(cdna: str, motif_aa: str = "GGGGS", min_rep: int = 2) -> tuple[int, int, int] | None:
    best = None
    for frame in range(3):
        prot = _translate(cdna[frame:])
        for m in re.finditer(rf"(?:{motif_aa}){{{min_rep},}}", prot):
            span = m.end() - m.start()
            if best is None or span > best[0]:
                n_rep = prot[m.start():m.end()].count(motif_aa)
                best = (span, frame + m.start() * 3, frame + m.end() * 3, n_rep)
    return (best[1], best[2], best[3]) if best else None


def ab1_linker_check(
    reads: str | Path | list[str | Path],
    construct: str | Path | None = None,
    *,
    flank: int = 24,
    max_frac: float = 0.18,
    lflank: str | None = None,
    rflank: str | None = None,
    expected_len: int | None = None,
    unit_bp: int = 15,
) -> dict[str, Any]:
    """Verify repeat-linker length by anchoring its two unique flanks (immune to repeat phase-slip)."""
    if lflank and rflank and expected_len is not None:
        lf, rf, exp = lflank.upper(), rflank.upper(), int(expected_len)
        n_rep = exp // unit_bp
    else:
        if construct is None:
            return {"ok": False, "error": "provide construct DNA/FASTA/.gb/.dna or explicit lflank/rflank/expected_len"}
        cdna, _circ, _cds = _load_single_construct(construct)
        lk = _auto_linker(cdna)
        if lk is None:
            return {"ok": False, "error": "no (GGGGS)+ linker found in construct; pass lflank/rflank/expected_len"}
        ls, le, n_rep = lk
        if ls < flank or le + flank > len(cdna):
            return {
                "ok": False,
                "error": f"linker ({ls}-{le}) lies within {flank} bp of construct end ({len(cdna)} bp)",
            }
        lf, rf, exp = cdna[ls - flank:ls], cdna[le:le + flank], le - ls

    sources = _iter_ab1_sources(reads)
    results: list[dict[str, Any]] = []
    for rel, src in sources:
        fname = os.path.basename(rel)
        tr = read_ab1_traces(src, name=fname)
        if not tr.get("ok"):
            results.append({"file": fname, "verdict": "parse-fail", "error": tr.get("error", "parse fail")})
            continue
        seq, quals = tr["seq"], tr["quals"]
        chosen = None
        for orient, s, q in (("fwd", seq, quals), ("rc", revcomp(seq), quals[::-1])):
            li, lmm = _fuzzy_find(s, lf, max_frac)
            ri, rmm = _fuzzy_find(s, rf, max_frac)
            if li >= 0 and ri >= 0 and ri >= li + len(lf):
                obs = ri - (li + len(lf))
                gap_q = q[li + len(lf):ri]
                chosen = {
                    "orient": orient,
                    "observed_len": obs,
                    "lflank_mm": lmm,
                    "rflank_mm": rmm,
                    "linker_meanQ": _mean_q(gap_q) if gap_q else None,
                }
                break
        if not chosen:
            results.append({"file": fname, "verdict": "no-span"})
            continue
        delta = chosen["observed_len"] - exp
        if delta == 0:
            verdict = f"INTACT ({n_rep}x)"
        elif delta % unit_bp:
            verdict = f"AMBIGUOUS ({delta:+d} bp; not a whole {unit_bp}-bp unit)"
        elif delta < 0:
            verdict = f"COLLAPSED ({delta} bp; {-delta // unit_bp}x lost)"
        else:
            verdict = f"LONGER (+{delta} bp)"
        chosen.update({"file": fname, "expected_len": exp, "delta_bp": delta, "verdict": verdict})
        results.append(chosen)

    return {
        "ok": True,
        "expected_linker_len": exp,
        "n_repeats": n_rep,
        "n_reads": len(sources),
        "results": results,
    }


def read_ab1_traces(source: str | Path | bytes, name: str = "trace.ab1") -> dict[str, Any]:
    """Parse basecalls, Phred qualities, and 4-channel chromatogram traces (DATA9..12, FWO_1, PLOC) from ABIF bytes or path."""
    if isinstance(source, (bytes, bytearray)):
        raw = bytes(source)
        fname = name
    else:
        p = Path(source)
        if not p.is_file():
            return {"ok": False, "error": f"missing file: {source}"}
        raw = p.read_bytes()
        fname = p.name

    if len(raw) < 34 or raw[:4] != b"ABIF":
        return {"ok": False, "error": "not an ABIF (.ab1) file: missing 'ABIF' magic header"}
    _tag, _num, _etype, esize, nelems, _dsize, doff, _dh = struct.unpack(">4sihhiiii", raw[6:34])
    if esize != 28 or nelems <= 0 or doff < 0 or doff + nelems * 28 > len(raw):
        return {"ok": False, "error": "corrupt ABIF directory header"}

    wanted = {"PBAS", "PCON", "FWO_", "PLOC", "DATA"}
    tags: dict[tuple[str, int], tuple[int, int, bytes]] = {}
    for i in range(nelems):
        off = doff + i * 28
        tag_b, num, etype, es, ne, dsize, data_off, _dh = struct.unpack(">4sihhiiii", raw[off:off + 28])
        tag = tag_b.decode("latin1", errors="replace")
        if tag not in wanted:
            continue
        if dsize <= 4:
            payload = raw[off + 20:off + 20 + dsize]
        else:
            if data_off < 0 or data_off + dsize > len(raw):
                return {"ok": False, "error": f"ABIF tag {tag}{num} points outside file bounds"}
            payload = raw[data_off:data_off + dsize]
        tags[(tag, num)] = (etype, ne, payload)

    pbas = tags.get(("PBAS", 2)) or tags.get(("PBAS", 1))
    pcon = tags.get(("PCON", 2)) or tags.get(("PCON", 1))
    if pbas is None or pcon is None:
        return {"ok": False, "error": "ABIF file lacks PBAS or PCON tag"}
    seq = pbas[2].decode("ascii", errors="replace").strip()
    quals = list(pcon[2][:len(seq)])
    if len(quals) != len(seq):
        return {"ok": False, "error": f"PBAS length ({len(seq)}) != PCON length ({len(quals)})"}

    fwo_entry = tags.get(("FWO_", 1))
    fwo = fwo_entry[2].decode("ascii", errors="replace")[:4].upper() if fwo_entry else "GATC"
    if sorted(fwo) != ["A", "C", "G", "T"]:
        fwo = "GATC"

    ploc_entry = tags.get(("PLOC", 2)) or tags.get(("PLOC", 1))
    ploc: list[int] = []
    if ploc_entry and len(ploc_entry[2]) >= 2 * len(seq):
        n_loc = len(ploc_entry[2]) // 2
        ploc = list(struct.unpack(f">{n_loc}H", ploc_entry[2][:2 * n_loc]))[:len(seq)]

    channels: dict[str, list[int]] = {}
    have_raw_traces = all(("DATA", ch_num) in tags for ch_num in (9, 10, 11, 12))
    trace_source = "abif_data9_12" if have_raw_traces else "synthesized_from_pbas"
    if have_raw_traces and ploc:
        for idx, ch_num in enumerate((9, 10, 11, 12)):
            _et, _ne, pay = tags[("DATA", ch_num)]
            n_pts = len(pay) // 2
            vals = list(struct.unpack(f">{n_pts}h", pay[:2 * n_pts]))
            channels[fwo[idx]] = [max(0, int(v)) for v in vals]
    else:
        # Fallback display waveform synthesized honestly from PBAS + PCON when DATA9..12 are absent
        step = 10
        n_pts = max(20, len(seq) * step + 20)
        ploc = [10 + i * step for i in range(len(seq))]
        channels = {b: [0] * n_pts for b in "GATC"}
        for pos_idx, (base, q) in enumerate(zip(seq, quals)):
            b = base.upper()
            center = ploc[pos_idx]
            amp = 220 + int(q) * 18
            target_bases = [b] if b in channels else ["G", "A", "T", "C"]
            scale = 1.0 if b in channels else 0.35
            for tb in target_bases:
                arr = channels[tb]
                for dx in range(-9, 10):
                    xi = center + dx
                    if 0 <= xi < n_pts:
                        # Rational bell approximation (zero math/exp import needed, though math is available)
                        g = int(amp * scale / (1.0 + 0.14 * dx * dx))
                        if g > arr[xi]:
                            arr[xi] = g

    # Secondary-peak (mixed clone / heterozygous base), ST_span, DATA1..4 loading, & 5-tier class
    mixed_peaks: list[dict[str, Any]] = []
    rat2: list[float] = []
    rat3: list[float] = []
    h1_vals: list[int] = []
    n_trace = min((len(v) for v in channels.values()), default=0)
    for i, pk in enumerate(ploc):
        if 0 <= pk < n_trace:
            by_base = sorted(((channels[b][pk], b) for b in "GATC"), reverse=True)
            top_v, top_b = by_base[0]
            sec_v, sec_b = by_base[1]
            tri_v = by_base[2][0]
            h1_vals.append(top_v)
            rat2.append(sec_v / max(1, top_v))
            rat3.append(tri_v / max(1, top_v))
            if top_v >= 150 and sec_v / max(1, top_v) >= 0.25:
                prev_b = seq[i - 1].upper() if i > 0 else ""
                next_b = seq[i + 1].upper() if i + 1 < len(seq) else ""
                mixed_peaks.append({
                    "pos_1based": i + 1,
                    "called": seq[i],
                    "primary_base": top_b,
                    "secondary_base": sec_b,
                    "ratio": round(sec_v / top_v, 2),
                    "sample_x": pk,
                    "sec_is_neighbor": (sec_b == prev_b or sec_b == next_b),
                })

    raw_ch: dict[str, list[int]] = {}
    if all(("DATA", ch_num) in tags for ch_num in (1, 2, 3, 4)):
        for idx, ch_num in enumerate((1, 2, 3, 4)):
            _et, _ne, pay = tags[("DATA", ch_num)]
            n_pts = len(pay) // 2
            raw_ch[fwo[idx]] = list(struct.unpack(f">{n_pts}h", pay[:2 * n_pts]))

    def _env90(s0: int, s1: int) -> float:
        if len(raw_ch) < 4:
            return 0.0
        n_raw = min(len(v) for v in raw_ch.values())
        a, b = max(0, s0), min(n_raw, s1)
        if b <= a:
            return 0.0
        vs = sorted(max(raw_ch[c][sc] for c in "GATC") for sc in range(a, b, 5))
        return float(vs[min(len(vs) - 1, int(0.90 * (len(vs) - 1)))]) if vs else 0.0

    amp_early = round(_env90(1500, 3000), 1)
    amp_late = round(_env90(5000, 7000), 1)
    r_decay = round(amp_early / amp_late, 2) if amp_late > 0 else (999.0 if amp_early > 0 else 0.0)

    # Single-template continuous span (20-bp sliding window: <=10% mixed & meanQ>=30)
    ok_pos = [False] * len(rat2)
    win_w = 20
    if len(rat2) >= win_w and len(quals) >= len(rat2):
        for i in range(len(rat2) - win_w + 1):
            if sum(1 for r in rat2[i:i + win_w] if r > 0.30) <= 2 and sum(quals[i:i + win_w]) >= 30 * win_w:
                for k in range(i, i + win_w):
                    ok_pos[k] = True
    best_st = (0, 0, 0)
    cur = None
    for i, flg in enumerate(ok_pos):
        if flg:
            if cur is None:
                cur = i
            if i - cur + 1 > best_st[0]:
                best_st = (i - cur + 1, cur, i + 1)
        else:
            cur = None
    st_span, st_lo, st_hi = best_st
    st_mean_q = round(sum(quals[st_lo:st_hi]) / st_span, 1) if st_span > 0 else 0.0

    b_lo = 50 if len(rat2) > 80 else min(10, max(0, len(rat2) - 1))
    b_hi = min(450, len(rat2))
    rat2_body = rat2[b_lo:b_hi] if b_hi > b_lo else rat2
    rat3_body = rat3[b_lo:b_hi] if b_hi > b_lo else rat3
    h1_body_med = round(statistics.median(h1_vals[b_lo:b_hi]), 1) if (b_hi > b_lo and h1_vals) else (round(statistics.median(h1_vals), 1) if h1_vals else 0.0)
    med_f2_body = round(statistics.median(rat2_body), 4) if rat2_body else 0.0
    f2_body_frac = round(sum(1 for r in rat2_body if r > 0.30) / max(1, len(rat2_body)), 4)
    f3_body_frac = round(sum(1 for r in rat3_body if r > 0.30) / max(1, len(rat3_body)), 4)

    if amp_early >= 4500 or (amp_early >= 3500 and r_decay >= 10.0):
        loading_diag = "SEVERE_OVERLOAD"
    elif amp_early >= 2500 and r_decay >= 3.0:
        loading_diag = "MILD_OVERLOAD"
    elif amp_early >= 500 and r_decay >= 7.0:
        loading_diag = "SKI_SLOPE_ETHANOL_OR_SALT"
    elif 600 <= amp_early <= 2500 and r_decay < 3.0 and med_f2_body < 0.05:
        loading_diag = "SWEET_SPOT"
    elif 0 < amp_early < 450:
        loading_diag = "UNDERLOAD_OR_PRIMER_COLLAPSE"
    elif amp_early == 0 and not raw_ch:
        loading_diag = "NO_RAW_DATA1_4"
    elif amp_early == 0:
        loading_diag = "DEAD_OR_EMPTY"
    else:
        loading_diag = "OK_NORMAL"

    lo, hi = q20_window(quals)
    q20_len = hi - lo
    if len(seq) < 80 or (st_span < 50 and q20_len < 60 and (h1_body_med < 150 or seq.upper().count("N") > 0.5 * len(seq))):
        trace_class = "DEAD_NO_SIGNAL"
    elif st_span >= 650 and st_mean_q >= 40 and med_f2_body < 0.05:
        trace_class = "PASS_FULL"
    elif st_span >= 350 and st_mean_q >= 35 and med_f2_body < 0.08:
        trace_class = "PASS_MID"
    elif st_span >= 50:
        trace_class = "SHORT_OVERLOAD" if loading_diag == "SEVERE_OVERLOAD" else ("SHORT_SKI_SLOPE" if loading_diag == "SKI_SLOPE_ETHANOL_OR_SALT" else "SHORT_CLEAN")
    else:
        if f3_body_frac >= 0.30 and h1_body_med >= 150:
            trace_class = "MIX_3+"
        elif (f2_body_frac >= 0.25 or med_f2_body >= 0.20) and h1_body_med >= 120:
            trace_class = "MIX_2"
        elif q20_len >= 80:
            trace_class = "SHORT_CLEAN"
        else:
            trace_class = "DEAD_NO_SIGNAL"

    return {
        "ok": True,
        "file": fname,
        "length": len(seq),
        "meanQ": _mean_q(quals),
        "q20_window": [lo, hi],
        "q20_window_len": q20_len,
        "st_span": st_span,
        "st_window": [st_lo, st_hi],
        "st_meanQ": st_mean_q,
        "trace_class": trace_class,
        "amp_early": amp_early,
        "amp_late": amp_late,
        "r_decay": r_decay,
        "loading_diagnosis": loading_diag,
        "h1_body_med": h1_body_med,
        "med_f2_body": med_f2_body,
        "n_count": sum(1 for c in seq if c in "Nn"),
        "zero_pcon_strong_trace": bool(
            _mean_q(quals) == 0.0
            and len(seq) >= 200
            and h1_body_med >= 200.0
            and med_f2_body < 0.10
            and sum(1 for c in seq if c in "Nn") < 0.15 * len(seq)
        ),
        "trace_source": trace_source,
        "seq": seq,
        "quals": quals,
        "ploc": ploc,
        "channels": channels,
        "mixed_peaks": mixed_peaks,
    }


def write_ab1_with_traces(
    path: str | Path,
    seq: str,
    quals: list[int],
    *,
    mixed_sites: dict[int, tuple[str, float]] | None = None,
    peak_amp: int | None = None,
    raw_early_late: tuple[int, int] | None = None,
) -> Path:
    """Write a complete valid ABIF ``.ab1`` file including FWO_1, PLOC2, DATA9..12, and optional DATA1..4."""
    seq_b = seq.encode("ascii")
    qual_b = bytes(max(0, min(93, int(q))) for q in quals)
    if len(seq_b) != len(qual_b):
        raise ValueError("seq and quals must have equal length")

    step = 10
    n_pts = len(seq) * step + 24
    ploc = [12 + i * step for i in range(len(seq))]
    ch: dict[str, list[int]] = {b: [8 + ((j * 7) % 9) for j in range(n_pts)] for b in "GATC"}
    mixed_sites = mixed_sites or {}

    for i, (base, q) in enumerate(zip(seq.upper(), quals)):
        cx = ploc[i]
        amp = int(peak_amp) if peak_amp is not None else (260 + int(q) * 20)
        b_main = base if base in ch else "A"
        for dx in range(-9, 10):
            xi = cx + dx
            if 0 <= xi < n_pts:
                ch[b_main][xi] += int(amp / (1.0 + 0.16 * dx * dx))
        if i in mixed_sites:
            sec_b, frac = mixed_sites[i]
            for dx in range(-9, 10):
                xi = cx + dx
                if 0 <= xi < n_pts:
                    ch[sec_b][xi] += int(amp * frac / (1.0 + 0.16 * dx * dx))

    payloads: list[tuple[bytes, int, int, int, int, bytes]] = [
        (b"FWO_", 1, 2, 1, 4, b"GATC"),
        (b"PBAS", 2, 2, 1, len(seq_b), seq_b),
        (b"PCON", 2, 2, 1, len(qual_b), qual_b),
        (b"PLOC", 2, 4, 2, len(ploc), struct.pack(f">{len(ploc)}H", *ploc)),
        (b"DATA", 9, 4, 2, n_pts, struct.pack(f">{n_pts}h", *ch["G"])),
        (b"DATA", 10, 4, 2, n_pts, struct.pack(f">{n_pts}h", *ch["A"])),
        (b"DATA", 11, 4, 2, n_pts, struct.pack(f">{n_pts}h", *ch["T"])),
        (b"DATA", 12, 4, 2, n_pts, struct.pack(f">{n_pts}h", *ch["C"])),
    ]
    if raw_early_late is not None:
        e_amp, l_amp = int(raw_early_late[0]), int(raw_early_late[1])
        r_pts = 7200
        raw_g = [e_amp if 1500 <= j < 3000 else (l_amp if 5000 <= j < 7000 else 20) for j in range(r_pts)]
        raw_zero = [10] * r_pts
        payloads.append((b"DATA", 1, 4, 2, r_pts, struct.pack(f">{r_pts}h", *raw_g)))
        for ch_n in (2, 3, 4):
            payloads.append((b"DATA", ch_n, 4, 2, r_pts, struct.pack(f">{r_pts}h", *raw_zero)))

    cur_off = 128
    blob_parts: list[bytes] = []
    dir_parts: list[bytes] = []
    for tag, num, etype, esize, nelems, pay in payloads:
        dsize = len(pay)
        if dsize <= 4:
            inline = pay.ljust(4, b"\x00")
            dir_parts.append(struct.pack(">4sihhii", tag, num, etype, esize, nelems, dsize) + inline + struct.pack(">i", 0))
        else:
            dir_parts.append(struct.pack(">4sihhiiii", tag, num, etype, esize, nelems, dsize, cur_off, 0))
            blob_parts.append(pay)
            cur_off += dsize

    dir_bytes = b"".join(dir_parts)
    tdir_entry = struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, len(payloads), len(dir_bytes), cur_off, 0)
    header = (b"ABIF" + struct.pack(">h", 101) + tdir_entry).ljust(128, b"\x00")
    out = Path(path)
    out.write_bytes(header + b"".join(blob_parts) + dir_bytes)
    return out


# --------------------------------------------------------------------------- Pure-stdlib Construct Loader & ab1_assess
_DNA_LIKE = re.compile(r"[ACGTUNacgtun]+")


def _load_single_construct(src: str | Path) -> tuple[str, bool, list[dict[str, Any]]]:
    """Load DNA, circular flag, and CDS features from .dna, .gb/.gbk, .fa/.fasta, or raw DNA string."""
    is_f = False
    p = None
    if isinstance(src, Path) or (isinstance(src, str) and len(src) < 1024 and "\n" not in src):
        try:
            p = Path(src)
            is_f = p.is_file()
        except OSError:
            is_f = False
    if not is_f or p is None:
        return "".join(str(src).split()).upper(), False, []
    ext = p.suffix.lower()
    if ext == ".dna":
        raw = p.read_bytes()
        pos, dna, circular, cds_list = 0, "", False, []
        while pos + 5 <= len(raw):
            ptype = raw[pos]
            plen = struct.unpack(">I", raw[pos + 1:pos + 5])[0]
            payload = raw[pos + 5:pos + 5 + plen]
            if ptype == 0 and len(payload) >= 1:
                circular = bool(payload[0] & 0x01)
                dna = payload[1:].decode("ascii", errors="ignore").upper()
            elif ptype == 10:
                try:
                    root = ET.fromstring(payload.decode("utf-8", errors="replace"))
                    for feat in root.findall(".//Feature"):
                        if feat.attrib.get("type") != "CDS":
                            continue
                        strand = -1 if feat.attrib.get("directionality", "1") in ("2", "3") else 1
                        segs = [s.attrib.get("range", "") for s in feat.findall("Segment") if "-" in s.attrib.get("range", "")]
                        if not segs:
                            continue
                        s0 = int(segs[0].split("-")[0]) - 1
                        e0 = int(segs[-1].split("-")[1])
                        cds_list.append({"label": feat.attrib.get("name", "CDS"), "start": s0, "end": e0, "strand": strand})
                except ET.ParseError:
                    pass
            pos += 5 + plen
        if not dna:
            raise ValueError(f"SnapGene .dna lacks DNA packet: {p}")
        return dna, circular, cds_list
    txt = p.read_text(encoding="utf-8", errors="replace")
    if ext in (".gb", ".gbk", ".genbank") and "ORIGIN" in txt:
        head, _, tail = txt.partition("ORIGIN")
        dna = "".join(c for c in tail if c.isalpha()).upper()
        circular = "circular" in head.splitlines()[0].lower()
        cds_list: list[dict[str, Any]] = []
        feat_lines = head.splitlines()
        i = 0
        while i < len(feat_lines):
            ln = feat_lines[i]
            m = re.match(r"^\s{5}CDS\s+(complement\()?(\d+)\.\.(\d+)\)?\s*$", ln)
            if m:
                is_comp = bool(m.group(1))
                s0, e0 = int(m.group(2)) - 1, int(m.group(3))
                label = "CDS"
                j = i + 1
                while j < len(feat_lines) and feat_lines[j].startswith(" " * 21):
                    qm = re.search(r'/(?:label|gene|product)="([^"]+)"', feat_lines[j])
                    if qm:
                        label = qm.group(1)
                        break
                    j += 1
                cds_list.append({"label": label, "start": s0, "end": e0, "strand": -1 if is_comp else 1})
                i = j
            else:
                i += 1
        return dna, circular, cds_list
    dna = "".join(ln.strip() for ln in txt.splitlines() if not ln.lstrip().startswith(">")).upper()
    return dna, False, []


def _load_refs_map(refs: str | Path | list[str | Path] | dict[str, str], skipped: list[dict[str, str]]) -> dict[str, tuple[str, bool, list[dict[str, Any]]]]:
    if isinstance(refs, dict):
        return {k: ("".join(v.split()).upper(), False, []) for k, v in refs.items()}
    raw_list: list[str] = []
    if isinstance(refs, (list, tuple)):
        for r in refs:
            rs = str(r)
            if os.path.isdir(rs):
                for ext in ("*.dna", "*.gb", "*.gbk", "*.fasta", "*.fa", "*.fna", "*.seq"):
                    raw_list += glob.glob(os.path.join(rs, "**", ext), recursive=True)
            elif rs:
                raw_list.append(rs)
    elif isinstance(refs, (str, Path)) and str(refs):
        rs = str(refs)
        if os.path.isdir(rs):
            for ext in ("*.dna", "*.gb", "*.gbk", "*.fasta", "*.fa", "*.fna", "*.seq"):
                raw_list += glob.glob(os.path.join(rs, "**", ext), recursive=True)
        else:
            raw_list = [rs]
    out: dict[str, tuple[str, bool, list[dict[str, Any]]]] = {}
    for p in sorted(set(raw_list)):
        if not os.path.isfile(p) and not _DNA_LIKE.fullmatch("".join(p.split())):
            skipped.append({"ref": os.path.basename(p), "error": "no such file"})
            continue
        try:
            dna, circ, cds = _load_single_construct(p)
            if dna:
                out[os.path.basename(p)] = (dna, circ, cds)
        except Exception as exc:  # noqa: BLE001
            skipped.append({"ref": os.path.basename(p), "error": f"{type(exc).__name__}: {exc}"[:160]})
    return out


def _banded_sw(ref_win: str, read: str, ref_offset: int, band: int = 120, expected_delta: int | None = None) -> tuple[int, int, int, int, dict[int, int]]:
    n_r, n_q = len(ref_win), len(read)
    if n_r == 0 or n_q == 0:
        return 0, 0, 0, 0, {}
    if n_r * n_q <= 120_000:
        lo_d, hi_d = -n_q, n_r
    elif expected_delta is not None:
        lo_d, hi_d = expected_delta - band, expected_delta + band
    else:
        lo_d, hi_d = -n_q, n_r
    prev: dict[int, int] = {}
    tb: list[dict[int, int]] = [{} for _ in range(n_q + 1)]
    best = (0, 0, 0)
    for i in range(1, n_q + 1):
        qc = read[i - 1]
        j_lo, j_hi = max(1, i + lo_d), min(n_r, i + hi_d)
        if j_lo > j_hi:
            prev = {}
            continue
        cur: dict[int, int] = {}
        ctb = tb[i]
        left = 0
        for j in range(j_lo, j_hi + 1):
            diag = prev.get(j - 1, 0) + (2 if qc == ref_win[j - 1] else -3)
            up = prev.get(j, 0) - 4
            ls = left - 4
            sc, d = 0, 0
            if diag > sc:
                sc, d = diag, 1
            if up > sc:
                sc, d = up, 2
            if ls > sc:
                sc, d = ls, 3
            left = sc
            if sc > 0:
                cur[j] = sc
                ctb[j] = d
                if sc > best[0]:
                    best = (sc, i, j)
        prev = cur
    score, ci, cj = best
    if score <= 0:
        return 0, 0, 0, 0, {}
    q_end = ci - 1
    q_start = ci - 1
    cols = gap = 0
    t_to_q: dict[int, int] = {}
    while ci > 0 and cj > 0:
        d = tb[ci].get(cj, 0)
        if d == 0:
            break
        if d == 1:
            t_to_q[ref_offset + cj - 1] = ci - 1
            cols += 1
            q_start = ci - 1
            ci -= 1
            cj -= 1
        elif d == 2:
            gap += 1
            q_start = ci - 1
            ci -= 1
        else:
            gap += 1
            cj -= 1
    return cols, gap, (q_end - q_start + 1) if cols else 0, score, t_to_q


def ab1_assess(
    reads: str | Path | list[str | Path],
    refs: str | Path | list[str | Path] | dict[str, str] = "",
    *,
    min_q: int = 30,
    min_q20: int = 300,
    min_meanq: float = 25.0,
    min_identity: float = 0.90,
    min_coverage: float = 0.90,
) -> dict[str, Any]:
    """Pure-stdlib one-call Sanger sequencing assessment: QC -> best construct -> identity + hi-Q diffs -> verdict."""
    sources = _iter_ab1_sources(reads)
    if not sources:
        return {"ok": False, "error": "no .ab1 reads"}

    skipped_refs: list[dict[str, str]] = []
    refmap = _load_refs_map(refs, skipped_refs) if refs else {}
    ref_km = {
        n: {d[i:i + 14] for i in range(0, max(0, len(d) - 13))}
        for n, (d, _c, _cds) in refmap.items()
    }
    tally = {"PASS": 0, "REVIEW": 0, "LOW-QUALITY": 0, "NO-MATCH": 0, "NO-REF": 0, "parse-fail": 0}
    out: list[dict[str, Any]] = []

    for rel, src in sources:
        tr = read_ab1_traces(src, name=os.path.basename(rel))
        if not tr.get("ok"):
            out.append({"file": rel, "verdict": "parse-fail", "error": tr.get("error", "parse fail")})
            tally["parse-fail"] += 1
            continue
        seq, quals = tr["seq"].upper(), tr["quals"]
        lo, hi = tr["q20_window"]
        q20_len = tr["q20_window_len"]
        mq = tr["meanQ"]
        zp = tr["zero_pcon_strong_trace"]
        rec: dict[str, Any] = {
            "file": rel, "length": len(seq), "meanQ": mq, "q20_window_len": q20_len,
            "st_span": tr["st_span"], "trace_class": tr["trace_class"],
            "loading_diagnosis": tr["loading_diagnosis"], "zero_pcon_strong_trace": zp,
        }
        if (q20_len < min_q20 or mq < min_meanq) and not (zp and refmap):
            rec["verdict"] = "LOW-QUALITY"
            rec["why"] = (
                f"zero-PCON strong trace (h1={tr['h1_body_med']} RFU); supply refs for alignment"
                if zp else ("empty trace" if not quals else f"q20_window {q20_len}bp / meanQ {mq}")
            )
            out.append(rec)
            tally["LOW-QUALITY"] += 1
            continue
        if not refmap:
            rec["verdict"] = "NO-REF"
            rec["why"] = "quality OK; supply refs for identity check"
            out.append(rec)
            tally["NO-REF"] += 1
            continue

        if zp and (q20_len < min_q20 or mq < min_meanq):
            lo, hi = (20, max(20, len(seq) - 30)) if len(seq) > 80 else (0, len(seq))
        eff_min_q = 0 if zp else min_q

        rtrim, qtrim = seq[lo:hi], quals[lo:hi]
        f_km = {rtrim[i:i + 14] for i in range(0, max(0, len(rtrim) - 13), 7)}
        rc = revcomp(rtrim)
        r_km = {rc[i:i + 14] for i in range(0, max(0, len(rc) - 13), 7)}
        best = (None, "fwd", -1)
        for n, ks in ref_km.items():
            sf, sr = len(f_km & ks), len(r_km & ks)
            if sf >= best[2]:
                best = (n, "fwd", sf)
            if sr > best[2]:
                best = (n, "rc", sr)
        refname, orient, kmscore = best
        if not refname or kmscore < 3:
            rec["verdict"] = "NO-MATCH"
            rec["why"] = "no construct shares enough 14-mers"
            out.append(rec)
            tally["NO-MATCH"] += 1
            continue

        rd = rtrim if orient == "fwd" else rc
        qd = qtrim if orient == "fwd" else qtrim[::-1]
        ref_dna, circ, cds_list = refmap[refname]
        ext_ref = (ref_dna + ref_dna[:min(len(ref_dna), len(rd) + 150)]) if circ else ref_dna
        r_idx: dict[str, int] = {}
        for i in range(0, max(0, len(ext_ref) - 13)):
            r_idx.setdefault(ext_ref[i:i + 14], i)
        votes: dict[int, int] = defaultdict(int)
        for j in range(0, max(0, len(rd) - 13), 5):
            rp = r_idx.get(rd[j:j + 14])
            if rp is not None:
                votes[((rp - j) % len(ref_dna) if circ else (rp - j)) // 4 * 4] += 1
        off = max(votes, key=lambda k: votes[k]) if votes else 0
        ws, we = max(0, off - 140), min(len(ext_ref), off + len(rd) + 140)
        cols, gap, span, _sc, t_to_q = _banded_sw(ext_ref[ws:we], rd, ws, band=120, expected_delta=off - ws)
        norm_map = {(ti % len(ref_dna) if circ else ti): qi for ti, qi in t_to_q.items()}
        matches = sum(1 for ti, qi in norm_map.items() if ref_dna[ti] == rd[qi])
        hiq_mm = [ti for ti, qi in norm_map.items() if ref_dna[ti] != rd[qi] and qd[qi] >= eff_min_q]
        idy = matches / cols if cols else 0.0
        cov = span / len(rd) if rd else 0.0

        # Whole-codon diff summary for annotated CDS
        codon_diffs: list[str] = []
        for cds in cds_list:
            cs, ce, st = cds["start"], cds["end"], cds.get("strand", 1)
            if ce <= cs or (ce - cs) < 60:
                continue
            cdna = ref_dna[cs:ce] if st == 1 else revcomp(ref_dna[cs:ce])
            for aa_i in range(len(cdna) // 3):
                c0 = aa_i * 3
                wt_c = cdna[c0:c0 + 3]
                gis = [cs + c0, cs + c0 + 1, cs + c0 + 2] if st == 1 else [ce - 1 - c0, ce - 2 - c0, ce - 3 - c0]
                if not all(g in norm_map for g in gis):
                    continue
                qis = [norm_map[g] for g in gis]
                obs_c = "".join(rd[qi] if st == 1 else revcomp(rd[qi]) for qi in qis)
                if obs_c != wt_c and min(qd[qi] for qi in qis) >= eff_min_q:
                    wt_a = _CODON_TABLE.get(wt_c, "X")
                    ob_a = _CODON_TABLE.get(obs_c, "X")
                    if wt_a != ob_a:
                        codon_diffs.append(f"{wt_a}{aa_i + 1}{ob_a}")

        rec.update({
            "best_ref": refname, "orient": orient, "identity": round(idy, 4),
            "aligned_bp": cols, "read_coverage": round(cov, 3),
            "hiQ_mismatches": len(hiq_mm), "indel_bp": gap,
            "codon_diffs": codon_diffs,
        })
        if idy < min_identity:
            rec["verdict"] = "NO-MATCH"
            rec["why"] = f"best ref {refname} only {idy:.1%} identity"
            tally["NO-MATCH"] += 1
        elif zp:
            rec["verdict"] = "REVIEW"
            rec["why"] = f"zero-PCON strong trace (h1={tr['h1_body_med']} RFU); {idy:.1%} identity — verify companion .seq/peaks"
            tally["REVIEW"] += 1
        elif cov < min_coverage:
            rec["verdict"] = "REVIEW"
            rec["why"] = f"only {cov:.0%} of trusted read aligns ({span}/{len(rd)} bp)"
            tally["REVIEW"] += 1
        elif hiq_mm or gap:
            rec["verdict"] = "REVIEW"
            rec["why"] = f"{len(hiq_mm)} high-Q mismatch(es)" + (f" + {gap}bp indel" if gap else "")
            tally["REVIEW"] += 1
        else:
            rec["verdict"] = "PASS"
            rec["why"] = f"{idy:.1%} identity, no high-Q diff"
            tally["PASS"] += 1
        out.append(rec)

    return {"ok": True, "n_reads": len(sources), "refs_loaded": len(refmap),
            "refs_skipped": skipped_refs, "tally": tally, "results": out}
