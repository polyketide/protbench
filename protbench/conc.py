"""Bench-side protein concentration and aliquot arithmetic (standard library only).

Refuses three failure modes rather than fabricating a number:
  1. eps280 == 0 (no Trp, Tyr, or cystine): A280 cannot measure concentration -> points to Bradford/BCA.
  2. target > current in an aliquot plan: cannot dilute upward -> instructs to concentrate and re-measure.
  3. Negative, NaN, or infinite readings / negative dead volumes / multi-record FASTA inputs.
"""
from __future__ import annotations

import math
from typing import Any

# Average residue masses (Da); MW = sum(residue masses) + H2O.
_RES: dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}
_WATER = 18.01524

# Pace et al. (1995) Protein Sci. 4:2411 — aqueous vs 6 M GdnHCl denatured coefficients.
_E_TRP, _E_TYR, _E_CYSTINE = 5500.0, 1490.0, 125.0
_E_TRP_D, _E_TYR_D, _E_CYSTINE_D = 5690.0, 1280.0, 120.0
_BSA_A01 = 0.667

_CYS_STATES = {
    "reduced": "reduced", "free": "reduced", "thiol": "reduced",
    "cystine": "cystine", "oxidised": "cystine", "oxidized": "cystine",
    "disulfide": "cystine", "disulphide": "cystine",
}

_CHROMOPHORES: dict[str, dict[str, str]] = {
    "plp": {"label": "PLP (pyridoxal 5'-phosphate)", "band": "388-425 nm (or 388 nm in 0.1 M NaOH, eps=6600)",
            "why": "PLP absorbs significantly at 280 nm, inflating apparent protein A280 with cofactor occupancy."},
    "flavin": {"label": "FAD / FMN flavin", "band": "450 nm (free FAD eps=11300, FMN eps=12500)",
               "why": "Isoalloxazine rings absorb strongly in the UV, biasing A280 high."},
    "heme": {"label": "Heme / P450", "band": "Soret ~415-420 nm (or CO-difference 450 nm for P450, eps=91000)",
             "why": "Heme contributes strong UV absorbance at 280 nm."},
    "p450": {"label": "Cytochrome P450", "band": "CO-difference 450 vs 490 nm (Omura-Sato eps=91000)",
             "why": "Heme absorbs at 280 nm and total protein does not equal functional P450 holoenzyme."},
}

_VOL_UL = {"uL": 1.0, "µL": 1.0, "mL": 1000.0, "L": 1e6}


def _fasta_records(seq: str) -> int:
    return sum(1 for ln in (seq or "").splitlines() if ln.lstrip().startswith(">"))


def clean_protein_seq(seq: str) -> str:
    """Strip FASTA headers (>) and comments (;) before extracting letters."""
    body = "\n".join(ln for ln in (seq or "").splitlines() if not ln.lstrip().startswith((">", ";")))
    return "".join(c for c in body.upper() if c.isalpha())


def seq_props(sequence: str, denatured: bool = False) -> dict[str, Any]:
    """Compute MW, Pace et al. (1995) eps280 (reduced and all-cystine), and A(0.1%)."""
    if _fasta_records(sequence) > 1:
        return {
            "ok": False,
            "error": "more than one FASTA record",
            "note": "pass a single protein sequence; concatenated records would sum eps and MW",
        }
    s = clean_protein_seq(sequence)
    if not s:
        return {"ok": False, "error": "empty sequence", "note": "provide an amino-acid sequence"}
    unknown = [c for c in s if c not in _RES]
    cnt = {a: s.count(a) for a in set(s) if a in _RES}
    n = sum(cnt.values())
    if not n:
        return {"ok": False, "error": "no recognised standard amino acids"}
    mw = _WATER + sum(_RES[a] * k for a, k in cnt.items())
    nw, ny, nc = cnt.get("W", 0), cnt.get("Y", 0), cnt.get("C", 0)
    et, ey, ec = (_E_TRP_D, _E_TYR_D, _E_CYSTINE_D) if denatured else (_E_TRP, _E_TYR, _E_CYSTINE)
    eps_red = nw * et + ny * ey
    eps_ox = eps_red + (nc // 2) * ec
    return {
        "ok": True,
        "length": n,
        "mw_Da": round(mw, 2),
        "eps280_reduced": round(eps_red, 1),
        "eps280_cystine": round(eps_ox, 1),
        "a280_0.1pct_reduced": round(eps_red / mw, 4) if eps_red else 0.0,
        "a280_0.1pct_cystine": round(eps_ox / mw, 4) if eps_ox else 0.0,
        "trp": nw,
        "tyr": ny,
        "cys": nc,
        "denatured": bool(denatured),
        "unknown_residues": len(unknown),
    }


def conc_from_reading(
    sequence: str,
    reading: float,
    *,
    mode: str = "a280",
    dilution: float = 1.0,
    cys_state: str = "reduced",
    chromophore: str | None = None,
    path_cm: float = 1.0,
    denatured: bool = False,
) -> dict[str, Any]:
    """Convert an A280 or NanoDrop BSA-mode reading into mg/mL and uM."""
    cs = _CYS_STATES.get(str(cys_state or "").strip().lower())
    if cs is None:
        return {"ok": False, "error": f"unknown cys_state {cys_state!r}"}
    props = seq_props(sequence, denatured=denatured)
    if not props.get("ok"):
        return props
    a01 = props["a280_0.1pct_cystine"] if cs == "cystine" else props["a280_0.1pct_reduced"]
    eps = props["eps280_cystine"] if cs == "cystine" else props["eps280_reduced"]
    if not a01:
        return {
            "ok": False,
            "error": "eps280 is zero",
            "mw_Da": props["mw_Da"],
            "note": "sequence has no Trp/Tyr (or cystine); use Bradford, BCA, or A205 instead of A280",
        }
    try:
        reading_f, dilution_f, path_f = float(reading), float(dilution), float(path_cm)
    except (TypeError, ValueError):
        return {"ok": False, "error": "reading, dilution, and path_cm must be numeric"}
    if not all(math.isfinite(v) for v in (reading_f, dilution_f, path_f)):
        return {"ok": False, "error": "reading, dilution, and path_cm must be finite"}
    if dilution_f <= 0 or path_f <= 0:
        return {"ok": False, "error": "dilution and path_cm must be > 0"}
    if reading_f < 0:
        return {"ok": False, "error": f"negative reading {reading_f}; re-blank with exact buffer"}

    if mode == "bsa":
        mgml = reading_f * _BSA_A01 / a01 * dilution_f
        calc = f"{reading_f} * {_BSA_A01} / {a01:.4f} * {dilution_f}"
    elif mode == "a280":
        mgml = reading_f / (a01 * path_f) * dilution_f
        calc = f"{reading_f} / ({a01:.4f} * {path_f} cm) * {dilution_f}"
    else:
        return {"ok": False, "error": f"unknown mode {mode!r}; use 'a280' or 'bsa'"}

    um = mgml / props["mw_Da"] * 1e6
    warnings: list[str] = []
    if mode == "a280" and reading_f > 1.5:
        warnings.append(f"A280={reading_f} exceeds typical linear range (~1.5); dilute and re-read.")
    if mode == "a280" and 0 < reading_f < 0.05:
        warnings.append(f"A280={reading_f} is near the noise floor; relative error is large.")
    if mode == "bsa" and path_f != 1.0:
        warnings.append("path_cm is ignored in BSA mode (already 1 cm-normalised).")
    if chromophore:
        ckey = chromophore.strip().lower()
        if ckey not in _CHROMOPHORES:
            return {"ok": False, "error": f"unknown chromophore {chromophore!r}; use {sorted(_CHROMOPHORES)}"}
        info = _CHROMOPHORES[ckey]
        warnings.append(f"BIASED HIGH ({info['label']}): {info['why']} Quantify separately at {info['band']}.")
    return {
        "ok": True,
        "mode": mode,
        "cys_state": cs,
        "denatured": bool(denatured),
        "path_cm": path_f,
        "mg_per_mL": round(mgml, 4),
        "uM": round(um, 3),
        "mw_Da": props["mw_Da"],
        "eps280_used": eps,
        "a280_0.1pct_used": round(a01, 4),
        "calculation": calc,
        "warnings": warnings,
    }


def aliquot_plan(
    current: float,
    target: float,
    n_aliquots: int,
    volume_each: float,
    *,
    volume_unit: str = "uL",
    mw_Da: float | None = None,
    unit: str = "mg/mL",
    dead_volume_uL: float = 0.0,
) -> dict[str, Any]:
    """Plan stock + diluent volumes for n aliquots at a target concentration."""
    try:
        cur_f, tgt_f = float(current), float(target)
        n_i, vol_f, dead_f = int(n_aliquots), float(volume_each), float(dead_volume_uL)
    except (TypeError, ValueError):
        return {"ok": False, "error": "numeric parameters required"}
    if volume_unit not in _VOL_UL:
        return {"ok": False, "error": f"unknown volume_unit {volume_unit!r}; use {sorted(_VOL_UL)}"}
    if not all(math.isfinite(v) for v in (cur_f, tgt_f, vol_f, dead_f)):
        return {"ok": False, "error": "all numeric parameters must be finite"}
    if cur_f <= 0 or tgt_f <= 0 or n_i < 1 or vol_f <= 0:
        return {"ok": False, "error": "concentrations, n_aliquots, and volume_each must be positive"}
    if dead_f < 0:
        return {"ok": False, "error": f"dead_volume_uL must be >= 0 (got {dead_f})"}
    if tgt_f > cur_f:
        return {
            "ok": False,
            "error": "target above stock",
            "note": f"target {tgt_f} {unit} > stock {cur_f} {unit}; concentrate first and re-measure",
        }

    total_ul = n_i * vol_f * _VOL_UL[volume_unit] + dead_f
    stock_ul = total_ul * tgt_f / cur_f
    diluent_ul = total_ul - stock_ul
    warnings: list[str] = []
    if stock_ul < 2.0:
        warnings.append(f"stock volume {stock_ul:.2f} uL is below 2 uL; prepare an intermediate dilution.")
    if diluent_ul < 0.5:
        warnings.append("negligible diluent volume; verify whether neat stock is intended.")

    out: dict[str, Any] = {
        "ok": True,
        "unit": unit,
        "fold_dilution": round(cur_f / tgt_f, 3),
        "n_aliquots": n_i,
        "total_volume_uL": round(total_ul, 2),
        "take_stock_uL": round(stock_ul, 3),
        "add_diluent_uL": round(diluent_ul, 3),
        "final_conc": tgt_f,
        "warnings": warnings,
    }
    if mw_Da:
        if unit == "mg/mL":
            out["final_uM"] = round(tgt_f / mw_Da * 1e6, 3)
        elif unit in ("uM", "µM"):
            out["final_mg_per_mL"] = round(tgt_f * mw_Da / 1e6, 4)
    return out
