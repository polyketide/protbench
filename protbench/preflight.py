"""Sequence-layer pre-purification biophysics preflight (standard library only).

Computes MW, Pace eps280, pI (Bjellqvist/EMBOSS pKa set via bisection), net-charge vs. pH grid,
Kyte-Doolittle GRAVY, Ikai aliphatic index, aromaticity, 11-residue charge patches, sequence
liability motifs, and a starting buffer pH / redox recommendation — before buying resin or mixing buffer.
"""
from __future__ import annotations

import re
from typing import Any

from .conc import clean_protein_seq, seq_props

# Kyte & Doolittle (1982) hydropathy scale
_KD: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Standard EMBOSS/Bjellqvist side-chain and terminal pKa values
_PKA_POS = {"K": 10.0, "R": 12.0, "H": 5.98, "N_TERM": 7.5}
_PKA_NEG = {"D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0, "C_TERM": 3.55}


def net_charge_at_ph(seq: str, ph: float) -> float:
    """Henderson-Hasselbalch net charge of a polypeptide at ``ph``."""
    pos = 1.0 / (1.0 + 10.0 ** (ph - _PKA_POS["N_TERM"]))
    for aa in ("K", "R", "H"):
        n = seq.count(aa)
        if n:
            pos += n / (1.0 + 10.0 ** (ph - _PKA_POS[aa]))
    neg = 1.0 / (1.0 + 10.0 ** (_PKA_NEG["C_TERM"] - ph))
    for aa in ("D", "E", "C", "Y"):
        n = seq.count(aa)
        if n:
            neg += n / (1.0 + 10.0 ** (_PKA_NEG[aa] - ph))
    return pos - neg


def isoelectric_point(seq: str) -> float:
    """Unique pI via bisection on the strictly decreasing net-charge curve."""
    lo, hi = 0.0, 14.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if net_charge_at_ph(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 2)


def gravy(seq: str) -> float:
    return round(sum(_KD[a] for a in seq) / len(seq), 3)


def aliphatic_index(seq: str) -> float:
    """Ikai (1980) aliphatic index: X_A + 2.9*X_V + 3.9*(X_I + X_L) in mol%."""
    n = len(seq)
    xa = 100.0 * seq.count("A") / n
    xv = 100.0 * seq.count("V") / n
    xi = 100.0 * seq.count("I") / n
    xl = 100.0 * seq.count("L") / n
    return round(xa + 2.9 * xv + 3.9 * (xi + xl), 2)


def charge_patches(seq: str, window: int = 11) -> dict[str, Any]:
    """Scan fixed-width windows for strongest local positive and negative charge patches."""
    val = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}
    if len(seq) < window:
        q = round(sum(val.get(a, 0.0) for a in seq), 1)
        return {"window": len(seq), "max_pos": {"q": q, "start": 1}, "max_neg": {"q": q, "start": 1}}
    best_p = (-999.0, 0)
    best_n = (999.0, 0)
    for i in range(len(seq) - window + 1):
        q = sum(val.get(a, 0.0) for a in seq[i:i + window])
        if q > best_p[0]:
            best_p = (q, i + 1)
        if q < best_n[0]:
            best_n = (q, i + 1)
    return {
        "window": window,
        "max_pos": {"q": round(best_p[0], 1), "start": best_p[1]},
        "max_neg": {"q": round(best_n[0], 1), "start": best_n[1]},
    }


def sequence_liabilities(seq: str) -> dict[str, list[int]]:
    """Locate 1-based positions of common chemical/expression liability motifs."""
    return {
        "deamidation_NG_NS": [m.start() + 1 for m in re.finditer(r"N[GS]", seq)],
        "isomerization_DG_DS": [m.start() + 1 for m in re.finditer(r"D[GS]", seq)],
        "N_glyc_sequon_NxST": [m.start() + 1 for m in re.finditer(r"N[^P][ST]", seq)],
    }


def recommend_buffer(pi: float, n_cys: int, gravy_val: float) -> dict[str, Any]:
    """Starting buffer pH and additive guidance from sequence properties."""
    if pi <= 6.0:
        rec_ph = 8.0
        rationale = f"acidic pI ({pi:.2f}); work above pI at pH 8.0 (>=1.5 units away) to keep net negative charge"
    elif pi >= 8.5:
        rec_ph = 6.5
        rationale = f"basic pI ({pi:.2f}); work below pI at pH 6.5 (>=1.5 units away) to keep net positive charge"
    else:
        hi = round(pi + 1.5, 1)
        lo = round(pi - 1.5, 1)
        rec_ph = hi if hi <= 8.5 else lo
        rationale = (
            f"near-neutral pI ({pi:.2f}) sits near working pH; push buffer to pH {rec_ph} "
            f"(>=1.5 units from pI) for colloidal repulsion"
        )
    flags: list[str] = []
    if n_cys > 0:
        flags.append(f"{n_cys} Cys residue(s): include 0.5-1 mM TCEP (or 1-2 mM DTT) unless disulfides are native.")
    if gravy_val > 0.0:
        flags.append(f"positive GRAVY ({gravy_val:+.3f}): hydrophobic surface/aggregation risk; test glycerol or mild detergent.")
    if 6.0 < pi < 8.5:
        flags.append("near-neutral pI danger zone: avoid pH near pI during concentration and dialysis.")
    return {"recommended_pH": rec_ph, "rationale": rationale, "flags": flags}


def preflight_sequence(sequence: str, ph_grid: tuple[float, ...] = (5.0, 6.0, 6.5, 7.0, 7.4, 8.0, 8.5, 9.0)) -> dict[str, Any]:
    """Full sequence-layer biophysical preflight report."""
    base = seq_props(sequence, denatured=False)
    if not base.get("ok"):
        return base
    s = clean_protein_seq(sequence)
    if any(c not in _KD for c in s):
        s = "".join(c for c in s if c in _KD)
    pi = isoelectric_point(s)
    gr = gravy(s)
    ai = aliphatic_index(s)
    arom = round((s.count("F") + s.count("W") + s.count("Y")) / len(s), 4)
    q_grid = {f"{ph:.1f}": round(net_charge_at_ph(s, ph), 2) for ph in ph_grid}
    buf = recommend_buffer(pi, base["cys"], gr)
    return {
        "ok": True,
        "length": base["length"],
        "mw_Da": base["mw_Da"],
        "eps280_reduced": base["eps280_reduced"],
        "eps280_cystine": base["eps280_cystine"],
        "a280_0.1pct_reduced": base["a280_0.1pct_reduced"],
        "pI": pi,
        "gravy": gr,
        "aliphatic_index": ai,
        "aromaticity": arom,
        "counts": {"C": s.count("C"), "M": s.count("M"), "W": s.count("W"), "Y": s.count("Y"), "H": s.count("H")},
        "net_charge_grid": q_grid,
        "charge_patches": charge_patches(s),
        "liabilities": sequence_liabilities(s),
        "buffer_recommendation": buf,
        "note": "sequence-layer dry starting point; thermal Tm and 3D aggregation hotspots still require measurement/structure",
    }
