"""Pure-stdlib Sanger `.ab1` (ABIF binary format) trace reader, batch QC, and repeat-linker verifier.

No Biopython required: reads Applied Biosystems ABIF binary directories directly via ``struct``
(``PBAS`` basecalls and ``PCON`` per-base Phred scores). Flag-not-fabricate throughout:
corrupt traces are flagged, internal low-quality collapses break the Q20 trust window, and
repeat linkers are checked by anchoring the two unique flanking sequences rather than aligning
the phase-slipping repeat itself.
"""
from __future__ import annotations

import glob
import os
import re
import statistics
import struct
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


def ab1_read(path: str | Path, bin_size: int = 100) -> dict[str, Any]:
    """QC summary for one ``.ab1`` chromatogram."""
    p = Path(path)
    if not p.is_file():
        return {"ok": False, "error": f"missing file: {path}"}
    try:
        seq, quals = read_ab1(p)
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"parse fail: {exc}"}
    lo, hi = q20_window(quals)
    ns = [i for i, c in enumerate(seq) if c in "Nn"]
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
        "n_count": len(ns),
        "n_positions": ns[:40],
        "profile": profile,
    }


def ab1_qc_batch(
    folder: str | Path,
    *,
    recursive: bool = True,
    flag_q20: int = 500,
    flag_meanq: float = 28.0,
) -> dict[str, Any]:
    """Triage a directory of ``.ab1`` chromatograms in one pass."""
    root = Path(folder)
    if not root.is_dir():
        return {"ok": False, "error": f"not a folder: {folder}"}
    pat = os.path.join(str(root), "**", "*.ab1") if recursive else os.path.join(str(root), "*.ab1")
    files = sorted(glob.glob(pat, recursive=recursive))
    if not files:
        return {"ok": False, "error": f"no .ab1 files under {folder}"}
    rows: list[dict[str, Any]] = []
    flagged: list[dict[str, Any]] = []
    failed: list[dict[str, Any]] = []
    for f in files:
        rel = os.path.relpath(f, str(root))
        try:
            _seq, quals = read_ab1(f)
        except Exception as exc:  # noqa: BLE001
            failed.append({"file": rel, "error": str(exc)})
            continue
        lo, hi = q20_window(quals)
        mq = _mean_q(quals)
        row = {"file": rel, "length": len(quals), "meanQ": mq, "q20_window_len": hi - lo}
        rows.append(row)
        if (hi - lo) < flag_q20 or mq < flag_meanq:
            flagged.append(row)
    summary = {}
    if rows:
        summary = {
            "median_length": int(statistics.median(r["length"] for r in rows)),
            "median_q20_window": int(statistics.median(r["q20_window_len"] for r in rows)),
            "median_meanQ": round(statistics.median(r["meanQ"] for r in rows), 1),
        }
    return {
        "ok": True,
        "n_total": len(files),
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
            return {"ok": False, "error": "provide construct DNA/FASTA or explicit lflank/rflank/expected_len"}
        cpath = Path(construct)
        if cpath.is_file():
            raw = cpath.read_text(encoding="utf-8", errors="replace")
            cdna = "".join(ln.strip() for ln in raw.splitlines() if not ln.lstrip().startswith(">")).upper()
        else:
            cdna = "".join(str(construct).split()).upper()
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

    if isinstance(reads, (str, Path)) and Path(reads).is_dir():
        paths = [Path(p) for p in sorted(glob.glob(os.path.join(str(reads), "**", "*.ab1"), recursive=True))]
    elif isinstance(reads, (str, Path)):
        paths = [Path(reads)]
    else:
        paths = [Path(p) for p in reads]

    results: list[dict[str, Any]] = []
    for p in paths:
        try:
            seq, quals = read_ab1(p)
        except Exception as exc:  # noqa: BLE001
            results.append({"file": p.name, "verdict": "parse-fail", "error": str(exc)})
            continue
        chosen = None
        for orient, s, q in (("fwd", seq, quals), ("rc", revcomp(seq), quals[::-1])):
            li, lmm = _fuzzy_find(s, lf, max_frac)
            ri, rmm = _fuzzy_find(s, rf, max_frac)
            if li >= 0 and ri >= 0 and ri > li:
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
            results.append({"file": p.name, "verdict": "no-span"})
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
        chosen.update({"file": p.name, "expected_len": exp, "delta_bp": delta, "verdict": verdict})
        results.append(chosen)

    return {
        "ok": True,
        "expected_linker_len": exp,
        "n_repeats": n_rep,
        "n_reads": len(paths),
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

    # Secondary-peak (mixed clone / heterozygous base) audit at called peak positions
    mixed_peaks: list[dict[str, Any]] = []
    n_trace = min((len(v) for v in channels.values()), default=0)
    for i, pk in enumerate(ploc):
        if 0 <= pk < n_trace:
            by_base = sorted(((channels[b][pk], b) for b in "GATC"), reverse=True)
            top_v, top_b = by_base[0]
            sec_v, sec_b = by_base[1]
            if top_v >= 150 and sec_v / max(1, top_v) >= 0.25:
                mixed_peaks.append({
                    "pos_1based": i + 1,
                    "called": seq[i],
                    "primary_base": top_b,
                    "secondary_base": sec_b,
                    "ratio": round(sec_v / top_v, 2),
                    "sample_x": pk,
                })

    lo, hi = q20_window(quals)
    return {
        "ok": True,
        "file": fname,
        "length": len(seq),
        "meanQ": _mean_q(quals),
        "q20_window": [lo, hi],
        "q20_window_len": hi - lo,
        "n_count": sum(1 for c in seq if c in "Nn"),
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
) -> Path:
    """Write a complete valid ABIF `.ab1` file including FWO_1, PLOC2, and 4-channel DATA9..12 waveforms."""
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
        amp = 260 + int(q) * 20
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
