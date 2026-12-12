"""Zero-CDN offline interactive HTML reports (Mode B) for protbench (EN / 日本語 switchable)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def _esc(s: Any) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def render_ab1_html(trace_data: dict[str, Any]) -> str:
    """Render a self-contained single-file interactive 4-color Sanger .ab1 chromatogram viewer."""
    payload_json = json.dumps(trace_data, separators=(",", ":")).replace("</", r"<\/")
    fname = _esc(trace_data.get("file", "trace.ab1"))
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>protbench Sanger QC — {fname}</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:1120px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:18px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .hdr-r{{display:flex;gap:8px;align-items:center}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(175px,1fr));gap:12px;margin-bottom:16px}}
  .card{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px 16px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:20px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:16px;margin-bottom:16px}}
  .toolbar{{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:10px}}
  .legend{{display:flex;gap:12px;font-size:12.5px;font-weight:700;font-family:monospace}}
  .scroll-box{{overflow-x:auto;border:1px solid #cbd5e1;border-radius:8px;background:#ffffff}}
  canvas{{display:block}}
  .badge{{display:inline-block;padding:3px 9px;border-radius:999px;font-size:12px;font-weight:600;margin:3px 4px 3px 0;cursor:pointer}}
  .b-warn{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d}}
  .b-bleed{{background:#f1f5f9;color:#475569;border:1px solid #cbd5e1}}
  .b-ok{{background:#dcfce7;color:#166534;border:1px solid #86efac}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="protbench — Offline Sanger .ab1 4-Color Chromatogram &amp; Q20 Report" data-ja="protbench — オフライン Sanger .ab1 四色波形・Q20 品質レポート">protbench — Offline Sanger .ab1 4-Color Chromatogram &amp; Q20 Report</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px">{fname} · <span data-en="100% Standalone HTML (Zero Network)" data-ja="完全スタンドアロンHTML（通信ゼロ）">100% Standalone HTML (Zero Network)</span></div>
    </div>
    <div class="hdr-r">
      <a class="btn" href="https://polyketide.github.io/protbench/" target="_blank" rel="noopener" data-en="🌐 Open Live Web App" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Web App</a>
      <button class="btn" onclick="dlJson()" data-en="⬇ JSON" data-ja="⬇ JSON保存">⬇ JSON</button>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>
  <div class="grid" id="metrics"></div>
  <div class="panel">
    <div class="toolbar">
      <div class="legend">
        <span style="color:#1e293b">■ G</span>
        <span style="color:#16a34a">■ A</span>
        <span style="color:#dc2626">■ T</span>
        <span style="color:#2563eb">■ C</span>
        <span style="color:#0284c7;font-weight:500" data-en="▓ Shaded = Contiguous Q20 Trust Window" data-ja="▓ 青帯 = 連続 Q20 信頼区間">▓ Shaded = Contiguous Q20 Trust Window</span>
      </div>
      <div style="font-size:12.5px">
        <label data-en="Horizontal Zoom:" data-ja="横軸ズーム:">Horizontal Zoom:</label>
        <input type="range" id="zoom" min="1" max="4" step="0.5" value="1.5" oninput="drawTrace()">
      </div>
    </div>
    <div id="mixed-bar" style="margin-bottom:10px"></div>
    <div class="scroll-box" id="sbox"><canvas id="cv" height="270"></canvas></div>
  </div>
</div>
<script>
const DATA = {payload_json};
let LANG = 'en';
function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  renderMeta();
}}
function renderMeta(){{
  if(!DATA.ok){{ document.getElementById('metrics').innerHTML = '<div class="card">'+DATA.error+'</div>'; return; }}
  const clsLabel = (DATA.trace_class || '—') + (DATA.zero_pcon_strong_trace ? ' · ZERO-PCON STRONG' : '');
  const stLabel = (DATA.st_span !== undefined ? DATA.st_span + ' bp' : '—');
  const cards = [
    [LANG==='en'?'Read Length':'読取塩基長', DATA.length+' bp'],
    [LANG==='en'?'Mean Phred Q':'平均 Phred 品質', DATA.meanQ],
    [LANG==='en'?'Contiguous Q20 Window':'連続 Q20 信頼区間', DATA.q20_window[0]+'–'+DATA.q20_window[1]+' ('+DATA.q20_window_len+' bp)'],
    [LANG==='en'?'Single-Template Span (ST)':'単一鋳型連続長 (ST)', stLabel],
    [LANG==='en'?'5-Tier Trace Class':'5段階波形判定', clsLabel],
    [LANG==='en'?'Loading / Decay':'鋳型量・減衰診断', DATA.loading_diagnosis || '—']
  ];
  document.getElementById('metrics').innerHTML = cards.map(c=>'<div class="card"><div class="lbl">'+c[0]+'</div><div class="val" style="font-size:16px">'+c[1]+'</div></div>').join('');
  const mb = document.getElementById('mixed-bar');
  const mp = DATA.mixed_peaks||[];
  const zpBadge = DATA.zero_pcon_strong_trace
    ? '<span class="badge b-warn">'+(LANG==='en'?'⚠ Zero-PCON strong trace (h1='+DATA.h1_body_med+' RFU) — inspect waveforms/.seq parity':'⚠ PCON=0 強蛍光波形 (h1='+DATA.h1_body_med+' RFU) — 波形・.seq 一致性を要確認')+'</span>'
    : '';
  if(!mp.length){{
    mb.innerHTML = zpBadge + '<span class="badge b-ok">'+(LANG==='en'?'✓ 0 secondary peaks >= 25% detected':'✓ 25%以上の副ピークなし（単一クローン）')+'</span>';
  }} else {{
    const badges = mp.map(m=>{{
      if(m.sec_is_neighbor){{
        return '<span class="badge b-bleed" onclick="jumpTo('+m.sample_x+')">↷ '+(LANG==='en'?'Neighbor bleed pos ':'隣接漏れ pos ')+m.pos_1based+': '+m.primary_base+'/'+m.secondary_base+' ('+Math.round(m.ratio*100)+'%)</span>';
      }}
      return '<span class="badge b-warn" onclick="jumpTo('+m.sample_x+')">⚠ '+(LANG==='en'?'Mixed pos ':'混入疑い pos ')+m.pos_1based+': '+m.primary_base+'/'+m.secondary_base+' ('+Math.round(m.ratio*100)+'%) — '+(LANG==='en'?'click to inspect':'クリックで移動')+'</span>';
    }}).join('');
    mb.innerHTML = zpBadge + badges;
  }}
}}
function jumpTo(sampleX){{
  const z = parseFloat(document.getElementById('zoom').value);
  const box = document.getElementById('sbox');
  box.scrollLeft = Math.max(0, sampleX * z * 1.6 - box.clientWidth / 2);
}}
function drawTrace(){{
  if(!DATA.ok) return;
  const z = parseFloat(document.getElementById('zoom').value);
  const ch = DATA.channels;
  const nPts = ch.G.length;
  const pxPerSample = 1.6 * z;
  const W = Math.max(820, Math.ceil(nPts * pxPerSample) + 40);
  const H = 270;
  const cv = document.getElementById('cv');
  cv.width = W; cv.height = H;
  const ctx = cv.getContext('2d');
  ctx.fillStyle = '#ffffff'; ctx.fillRect(0,0,W,H);

  // Q20 window shading
  const ploc = DATA.ploc;
  const [qLo, qHi] = DATA.q20_window;
  if(qHi > qLo && ploc.length >= qHi){{
    const x0 = 20 + (qLo > 0 ? (ploc[qLo-1]+ploc[qLo])/2 : 0) * pxPerSample;
    const x1 = 20 + ploc[qHi-1] * pxPerSample + 8;
    ctx.fillStyle = 'rgba(14,165,233,0.08)';
    ctx.fillRect(x0, 8, x1-x0, H-16);
  }}

  // Mixed-peak highlight bands
  (DATA.mixed_peaks||[]).forEach(m=>{{
    const mx = 20 + m.sample_x * pxPerSample;
    ctx.fillStyle = 'rgba(245,158,11,0.18)';
    ctx.fillRect(mx - 10*z, 8, 20*z, H-16);
  }});

  // Phred quality bars + base calls along top
  ctx.font = 'bold 11px Menlo, Consolas, monospace';
  ctx.textAlign = 'center';
  const bCols = {{G:'#1e293b', A:'#16a34a', T:'#dc2626', C:'#2563eb', N:'#94a3b8'}};
  for(let i=0; i<DATA.seq.length; i++){{
    const x = 20 + ploc[i] * pxPerSample;
    const q = DATA.quals[i];
    const bh = Math.min(38, q * 0.72);
    ctx.fillStyle = q >= 20 ? '#bae6fd' : '#fecaca';
    ctx.fillRect(x - 3, 58 - bh, 6, bh);
    ctx.fillStyle = bCols[DATA.seq[i].toUpperCase()] || '#475569';
    ctx.fillText(DATA.seq[i], x, 16);
    if((i+1) % 10 === 0){{
      ctx.fillStyle = '#64748b';
      ctx.font = '10px sans-serif';
      ctx.fillText(String(i+1), x, 72);
      ctx.font = 'bold 11px Menlo, Consolas, monospace';
    }}
  }}

  // 4-color fluorescence waveforms
  let maxY = 100;
  ['G','A','T','C'].forEach(b=>{{ for(let v of ch[b]) if(v>maxY) maxY=v; }});
  const baseLine = H - 18;
  const traceH = H - 102;
  [['G','#1e293b'],['A','#16a34a'],['T','#dc2626'],['C','#2563eb']].forEach(([b, col])=>{{
    const arr = ch[b];
    ctx.strokeStyle = col;
    ctx.lineWidth = 1.45;
    ctx.beginPath();
    for(let j=0; j<arr.length; j++){{
      const x = 20 + j * pxPerSample;
      const y = baseLine - (arr[j] / maxY) * traceH;
      if(j===0) ctx.moveTo(x,y); else ctx.lineTo(x,y);
    }}
    ctx.stroke();
  }});
}}
function dlJson(){{
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([JSON.stringify(DATA,null,2)], {{type:'application/json'}}));
  a.download = (DATA.file||'sanger') + '.qc.json';
  a.click();
}}
renderMeta();
drawTrace();
</script>
</body>
</html>"""


def render_preflight_html(pf: dict[str, Any]) -> str:
    """Render a self-contained single-file interactive biophysical preflight HTML report."""
    payload_json = json.dumps(pf, separators=(",", ":")).replace("</", r"<\/")
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>protbench — Sequence Biophysical Preflight</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:1040px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:18px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin-bottom:16px}}
  .card{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px 16px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:20px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:16px}}
  .flag{{padding:8px 12px;border-radius:8px;background:#fef3c7;color:#92400e;border:1px solid #fcd34d;font-size:13px;margin-top:6px}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="protbench — Protein Biophysical Preflight Report" data-ja="protbench — タンパク質物理化学プレフライトレポート">protbench — Protein Biophysical Preflight Report</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="100% Standalone HTML (Zero Network)" data-ja="完全スタンドアロンHTML（通信ゼロ）">100% Standalone HTML (Zero Network)</div>
    </div>
    <div style="display:flex;gap:8px">
      <a class="btn" href="https://polyketide.github.io/protbench/" target="_blank" rel="noopener" data-en="🌐 Open Live Web App" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Web App</a>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>
  <div class="grid" id="cards"></div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:10px" data-en="Net Charge Z vs. pH &amp; Buffer Guidance" data-ja="正味電荷 Z vs. pH 曲線および推奨バッファー">Net Charge Z vs. pH &amp; Buffer Guidance</div>
    <div id="svg-box"></div>
    <div id="flags"></div>
  </div>
</div>
<script>
const PF = {payload_json};
let LANG = 'en';
function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  render();
}}
function render(){{
  if(!PF.ok){{ document.getElementById('cards').innerHTML = '<div class="card">'+PF.error+'</div>'; return; }}
  const br = PF.buffer_recommendation || {{}};
  const items = [
    [LANG==='en'?'Length':'アミノ酸長', (PF.length_aa||PF.n_aa)+' aa'],
    [LANG==='en'?'Molecular Weight':'分子量 (MW)', (PF.mw_Da/1000).toFixed(2)+' kDa'],
    [LANG==='en'?'Isoelectric Point (pI)':'等電点 (pI)', PF.pI],
    [LANG==='en'?'Extinction ε280 (red)':'モル吸光係数 ε280', PF.eps280_reduced+' M⁻¹cm⁻¹'],
    [LANG==='en'?'GRAVY Hydropathy':'GRAVY 疎水性度', PF.gravy],
    [LANG==='en'?'Recommended Buffer pH':'推奨初期バッファー pH', 'pH '+(br.recommended_pH||'—')]
  ];
  document.getElementById('cards').innerHTML = items.map(x=>'<div class="card"><div class="lbl">'+x[0]+'</div><div class="val">'+x[1]+'</div></div>').join('');
  const grid = PF.charge_vs_pH || [];
  if(grid.length){{
    const W=760, H=230, x0=55, x1=730, y0=20, y1=195;
    const zs = grid.map(g=>g.Z ?? g.charge ?? 0);
    const zMax = Math.max(5, ...zs.map(Math.abs));
    const sx = p => x0 + ((p - grid[0].pH)/(grid[grid.length-1].pH - grid[0].pH))*(x1-x0);
    const sy = z => (y0+y1)/2 - (z / zMax)*((y1-y0)/2 - 10);
    const pts = grid.map(g=>sx(g.pH).toFixed(1)+','+sy(g.Z ?? g.charge ?? 0).toFixed(1)).join(' ');
    const yZero = sy(0).toFixed(1);
    document.getElementById('svg-box').innerHTML = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;max-width:780px;height:auto">
      <rect x="${{x0}}" y="${{y0}}" width="${{x1-x0}}" height="${{y1-y0}}" fill="#f8fafc" stroke="#cbd5e1"/>
      <line x1="${{x0}}" y1="${{yZero}}" x2="${{x1}}" y2="${{yZero}}" stroke="#94a3b8" stroke-dasharray="4,3"/>
      <polyline fill="none" stroke="#2563eb" stroke-width="2.4" points="${{pts}}"/>
      <circle cx="${{sx(PF.pI).toFixed(1)}}" cy="${{yZero}}" r="5" fill="#dc2626"/>
      <text x="${{sx(PF.pI)+8}}" y="${{Number(yZero)-6}}" font-size="12" fill="#dc2626" font-weight="bold">pI ${{PF.pI}}</text>
      <text x="${{(x0+x1)/2}}" y="${{H-6}}" font-size="12" text-anchor="middle" fill="#334155">pH (${{grid[0].pH}} – ${{grid[grid.length-1].pH}})</text>
    </svg>`;
  }}
  const fl = (br.flags||[]);
  document.getElementById('flags').innerHTML = fl.map(f=>'<div class="flag">• '+f+'</div>').join('');
}}
render();
</script>
</body>
</html>"""


def write_html(content: str, path: str | Path) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(content, encoding="utf-8")
    return p
