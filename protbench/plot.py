"""Pure-stdlib SVG figure generators for protbench preflight charge curves and Sanger QC traces."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from .preflight import net_charge_at_ph, preflight_sequence
from .sanger import q20_window


def render_overview_svg(sequence: str, quals: list[int], *, name: str = "Synthetic enzyme") -> str:
    """Render a dual-panel SVG: left = net charge vs. pH with pI safety window; right = Sanger Q20 collapse."""
    pf = preflight_sequence(sequence)
    if not pf.get("ok"):
        raise ValueError(pf.get("error", "invalid sequence"))
    pi = pf["pI"]
    rec_ph = pf["buffer_recommendation"]["recommended_pH"]

    w, h = 820, 340
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
        f'font-family="Helvetica, Arial, sans-serif" font-size="11.5">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="22" y="26" font-size="14.5" font-weight="bold" fill="#1f2937">protbench: Biophysical Preflight &amp; Contiguous Sanger Q20 Window</text>',
    ]

    # --- Left panel: net charge vs pH (x: 58..385, y: 66..278)
    lx0, lx1, ly0, ly1 = 58.0, 385.0, 66.0, 278.0
    phs = [3.0 + i * 0.25 for i in range(37)]  # 3.0 .. 12.0
    qs = [net_charge_at_ph(sequence, p) for p in phs]
    qmin, qmax = min(qs) - 2.0, max(qs) + 2.0

    def sx_l(p: float) -> float:
        return lx0 + (p - 3.0) / 9.0 * (lx1 - lx0)

    def sy_l(q: float) -> float:
        return ly1 - (q - qmin) / max(1e-9, qmax - qmin) * (ly1 - ly0)

    parts.append(f'<text x="{lx0:.1f}" y="52" font-size="12" font-weight="bold" fill="#374151">A. Sequence charge vs. pH ({name})</text>')
    # Danger zone pI +/- 1.5
    dz0 = sx_l(max(3.0, pi - 1.5))
    dz1 = sx_l(min(12.0, pi + 1.5))
    parts.append(f'<rect x="{dz0:.1f}" y="{ly0:.1f}" width="{dz1 - dz0:.1f}" height="{ly1 - ly0:.1f}" fill="#fee2e2" opacity="0.65"/>')
    parts.append(f'<text x="{(dz0 + dz1) / 2:.1f}" y="{ly0 + 14:.1f}" text-anchor="middle" font-size="10" fill="#991b1b">pI ± 1.5 zone</text>')

    # Zero charge line
    y0 = sy_l(0.0)
    parts.append(f'<line x1="{lx0:.1f}" y1="{y0:.1f}" x2="{lx1:.1f}" y2="{y0:.1f}" stroke="#9ca3af" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{lx0 - 6:.1f}" y="{y0 + 4:.1f}" text-anchor="end" fill="#6b7280">0</text>')

    for tick in (4, 6, 8, 10, 12):
        xx = sx_l(float(tick))
        parts.append(f'<line x1="{xx:.1f}" y1="{ly0:.1f}" x2="{xx:.1f}" y2="{ly1:.1f}" stroke="#f3f4f6"/>')
        parts.append(f'<text x="{xx:.1f}" y="{ly1 + 16:.1f}" text-anchor="middle" fill="#6b7280">{tick}</text>')

    parts.append(f'<line x1="{lx0:.1f}" y1="{ly1:.1f}" x2="{lx1:.1f}" y2="{ly1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<line x1="{lx0:.1f}" y1="{ly0:.1f}" x2="{lx0:.1f}" y2="{ly1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<text x="{(lx0 + lx1) / 2:.1f}" y="{ly1 + 34:.1f}" text-anchor="middle" fill="#374151">pH</text>')
    parts.append(f'<text x="18" y="{(ly0 + ly1) / 2:.1f}" text-anchor="middle" fill="#374151" transform="rotate(-90 18 {(ly0 + ly1) / 2:.1f})">Net charge Z</text>')

    pts_l = " ".join(f"{sx_l(p):.1f},{sy_l(q):.1f}" for p, q in zip(phs, qs))
    parts.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.4" points="{pts_l}"/>')
    # pI dot + recommended pH marker
    parts.append(f'<circle cx="{sx_l(pi):.1f}" cy="{y0:.1f}" r="4.5" fill="#dc2626" stroke="#ffffff" stroke-width="1.2"/>')
    parts.append(f'<text x="{sx_l(pi) + 6:.1f}" y="{y0 - 7:.1f}" font-size="10.5" font-weight="bold" fill="#b91c1c">pI {pi:.2f}</text>')
    rx_ph = sx_l(rec_ph)
    ry_ph = sy_l(net_charge_at_ph(sequence, rec_ph))
    parts.append(f'<line x1="{rx_ph:.1f}" y1="{ly0:.1f}" x2="{rx_ph:.1f}" y2="{ly1:.1f}" stroke="#0f766e" stroke-dasharray="4,3"/>')
    parts.append(f'<circle cx="{rx_ph:.1f}" cy="{ry_ph:.1f}" r="4.5" fill="#0f766e" stroke="#ffffff" stroke-width="1.2"/>')
    parts.append(f'<text x="{rx_ph + 6:.1f}" y="{ly1 - 8:.1f}" font-size="10.5" font-weight="bold" fill="#0f766e">rec pH {rec_ph:.1f}</text>')

    # --- Right panel: Sanger Q20 contiguous window on Q40/Q3/Q40 trace (x: 455..794, y: 66..278)
    rx0, rx1, ry0, ry1 = 455.0, 794.0, 66.0, 278.0
    n = len(quals)
    lo, hi = q20_window(quals)

    def sx_r(idx: float) -> float:
        return rx0 + idx / max(1, n - 1) * (rx1 - rx0)

    def sy_r(q: float) -> float:
        return ry1 - min(50.0, max(0.0, q)) / 50.0 * (ry1 - ry0)

    parts.append(f'<text x="{rx0:.1f}" y="52" font-size="12" font-weight="bold" fill="#374151">B. Sanger Q20 window detects internal collapse</text>')
    # Trusted Q20 span highlight
    parts.append(f'<rect x="{sx_r(lo):.1f}" y="{ry0:.1f}" width="{sx_r(hi) - sx_r(lo):.1f}" height="{ry1 - ry0:.1f}" fill="#d1fae5" opacity="0.7"/>')
    parts.append(f'<text x="{(sx_r(lo) + sx_r(hi)) / 2:.1f}" y="{ry0 + 15:.1f}" text-anchor="middle" font-size="10" font-weight="bold" fill="#065f46">Q20 window ({hi - lo} bp)</text>')
    # Q20 threshold line
    yq20 = sy_r(20.0)
    parts.append(f'<line x1="{rx0:.1f}" y1="{yq20:.1f}" x2="{rx1:.1f}" y2="{yq20:.1f}" stroke="#d97706" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{rx1 - 4:.1f}" y="{yq20 - 5:.1f}" text-anchor="end" font-size="10" fill="#b45309">Q20 threshold</text>')

    for qtick in (0, 20, 40):
        yy = sy_r(float(qtick))
        parts.append(f'<text x="{rx0 - 6:.1f}" y="{yy + 4:.1f}" text-anchor="end" fill="#6b7280">{qtick}</text>')
    for bp in (0, 200, 400, 600, 800):
        if bp <= n:
            xx = sx_r(float(bp))
            parts.append(f'<text x="{xx:.1f}" y="{ry1 + 16:.1f}" text-anchor="middle" fill="#6b7280">{bp}</text>')

    parts.append(f'<line x1="{rx0:.1f}" y1="{ry1:.1f}" x2="{rx1:.1f}" y2="{ry1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<line x1="{rx0:.1f}" y1="{ry0:.1f}" x2="{rx0:.1f}" y2="{ry1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<text x="{(rx0 + rx1) / 2:.1f}" y="{ry1 + 34:.1f}" text-anchor="middle" fill="#374151">Read position (bp)</text>')
    parts.append(f'<text x="419" y="{(ry0 + ry1) / 2:.1f}" text-anchor="middle" fill="#374151" transform="rotate(-90 419 {(ry0 + ry1) / 2:.1f})">Phred Q</text>')

    # Downsample step 4 for clean polyline
    step = max(1, n // 200)
    pts_r = " ".join(f"{sx_r(i):.1f},{sy_r(quals[i]):.1f}" for i in range(0, n, step))
    parts.append(f'<polyline fill="none" stroke="#0f766e" stroke-width="2.0" points="{pts_r}"/>')
    parts.append(f'<text x="{sx_r(400):.1f}" y="{sy_r(6):.1f}" text-anchor="middle" font-size="10" fill="#dc2626">internal collapse split</text>')

    parts.append(
        f'<text x="22" y="{h - 12}" font-size="10.5" fill="#6b7280">'
        f'Generated offline by protbench (standard library only, zero external plotting dependencies)</text>'
    )
    parts.append("</svg>\n")
    return "\n".join(parts)


def write_overview_svg(out_path: str | Path, sequence: str, quals: list[int], **kwargs: Any) -> Path:
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(render_overview_svg(sequence, quals, **kwargs), encoding="utf-8")
    return p
