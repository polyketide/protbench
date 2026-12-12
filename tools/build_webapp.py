#!/usr/bin/env python3
"""Build the zero-backend Pyodide WASM browser app (Mode A) + standalone HTML samples (Mode B) for protbench."""
from __future__ import annotations

import argparse
import base64
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from protbench.preflight import preflight_sequence
from protbench.sanger import read_ab1_traces


def build(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    pkg_files = {p.name: p.read_text(encoding="utf-8") for p in sorted((REPO / "protbench").glob("*.py"))}
    demo_fasta = (REPO / "examples/demo/ecfabg_his6.fasta").read_text(encoding="utf-8")
    demo_ab1_bytes = (REPO / "examples/demo/clone_A01.ab1").read_bytes()
    demo_ab1_b64 = base64.b64encode(demo_ab1_bytes).decode("ascii")

    init_trace = read_ab1_traces(demo_ab1_bytes, name="clone_A01.ab1")
    init_pf = preflight_sequence(demo_fasta)

    for fn in ("sanger_qc_report.html", "preflight_report.html"):
        src = REPO / "examples/demo" / fn
        if src.is_file():
            shutil.copy2(src, out_dir / fn)

    vfs_json = json.dumps(pkg_files).replace("</", r"<\/")
    trace_json = json.dumps(init_trace, separators=(",", ":")).replace("</", r"<\/")
    pf_json = json.dumps(init_pf, separators=(",", ":")).replace("</", r"<\/")
    fasta_json = json.dumps(demo_fasta)

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>protbench — Zero-Install Browser Workbench (Sanger .ab1 &amp; Biophysical Preflight)</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:20px}}
  .wrap{{max-width:1160px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:18px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:18px;font-weight:700}}
  .sub{{font-size:12.5px;color:#94a3b8;margin-top:4px}}
  .pill{{font-size:11.5px;padding:4px 10px;border-radius:999px;background:#1e293b;border:1px solid #334155;color:#38bdf8;font-family:monospace}}
  .pill.ready{{color:#4ade80;border-color:#166534;background:rgba(22,101,52,0.25)}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:7px 13px;border-radius:7px;font-size:12.5px;cursor:pointer;font-weight:600;text-decoration:none}}
  .btn.pri{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .tabs{{display:flex;gap:8px;margin-bottom:14px}}
  .tab{{padding:9px 16px;border-radius:9px;background:#e2e8f0;color:#334155;font-weight:700;font-size:13.5px;cursor:pointer;border:none}}
  .tab.act{{background:#0f172a;color:#fff}}
  .panel{{background:#fff;border:1px solid #cbd5e1;border-radius:12px;padding:18px;margin-bottom:16px}}
  .drop{{border:2px dashed #94a3b8;border-radius:10px;padding:16px;text-align:center;background:#f8fafc;margin-bottom:14px;cursor:pointer}}
  .drop:hover{{border-color:#2563eb;background:#eff6ff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(175px,1fr));gap:12px;margin-bottom:14px}}
  .card{{background:#f8fafc;border:1px solid #e2e8f0;border-radius:9px;padding:12px 14px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:19px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .scroll-box{{overflow-x:auto;border:1px solid #cbd5e1;border-radius:8px;background:#fff}}
  textarea{{width:100%;height:110px;padding:10px;border:1px solid #cbd5e1;border-radius:8px;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;margin-bottom:10px}}
  .badge{{display:inline-block;padding:3px 10px;border-radius:999px;font-size:12px;font-weight:600;margin:3px 5px 3px 0;cursor:pointer}}
  .b-warn{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d}}
  .b-bleed{{background:#f1f5f9;color:#475569;border:1px solid #cbd5e1}}
  .b-ok{{background:#dcfce7;color:#166534;border:1px solid #86efac}}
  .v-box{{margin-top:16px;padding-top:14px;border-top:1px solid #e2e8f0}}
  .v-out{{margin-top:10px;padding:10px 12px;border-radius:8px;background:#f8fafc;border:1px solid #cbd5e1;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px;white-space:pre-wrap;display:none}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="protbench — Browser Workbench (Mode A: Live WASM · Mode B: Offline HTML)" data-ja="protbench — ブラウザ解析ワークベンチ（モードA: ローカルWASM実行 · モードB: 単一HTML出力）">protbench — Browser Workbench (Mode A: Live WASM · Mode B: Offline HTML)</h1>
      <div class="sub" data-en="Runs unmodified protbench Python stdlib locally via WebAssembly. Sequences &amp; .ab1 files never leave your browser." data-ja="WebAssemblyにより純正protbench標準ライブラリコードをブラウザ内で直接実行。配列や.ab1波形は外部送信されません。">Runs unmodified protbench Python stdlib locally via WebAssembly. Sequences &amp; .ab1 files never leave your browser.</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <span class="pill" id="wasm-pill" data-en="⚡ Instant Demo Active (Loading WASM...)" data-ja="⚡ 即時デモ表示中（WASM読込中...）">⚡ Instant Demo Active (Loading WASM...)</span>
      <button class="btn pri" onclick="exportHtml()" data-en="⬇ Export Offline HTML (Mode B)" data-ja="⬇ 単一HTMLレポート保存（モードB）">⬇ Export Offline HTML (Mode B)</button>
      <a class="btn" href="https://github.com/polyketide/protbench" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>

  <div class="tabs">
    <button class="tab act" id="t-ab1" onclick="switchTab('ab1')" data-en="1. Sanger .ab1 4-Color Chromatogram &amp; Mixed-Peak QC" data-ja="1. Sanger .ab1 四色波形クロマトグラム・副ピーク検査">1. Sanger .ab1 4-Color Chromatogram &amp; Mixed-Peak QC</button>
    <button class="tab" id="t-pf" onclick="switchTab('pf')" data-en="2. Protein Sequence Biophysical Preflight" data-ja="2. タンパク質配列・物理化学プレフライト">2. Protein Sequence Biophysical Preflight</button>
  </div>

  <div id="pane-ab1" class="panel">
    <div class="drop" onclick="document.getElementById('ab1-in').click()" ondragover="event.preventDefault()" ondrop="handleDrop(event)">
      <input type="file" id="ab1-in" accept=".ab1" style="display:none" onchange="if(this.files[0])loadAb1File(this.files[0])">
      <div style="font-weight:700;font-size:14px" data-en="📂 Drag &amp; drop any local .ab1 file here (or click to browse) — 100% client-side" data-ja="📂 手元の .ab1 波形ファイルをここにドラッグ＆ドロップ（またはクリックして選択）— 外部送信ゼロ">📂 Drag &amp; drop any local .ab1 file here (or click to browse) — 100% client-side</div>
      <div style="font-size:12px;color:#64748b;margin-top:4px" data-en="Currently showing bundled demo clone_A01.ab1 (with an intentional 34% C/A secondary peak at pos 43)" data-ja="現在デモ波形 clone_A01.ab1 を表示中（43塩基目に34%のC/A副ピーク混入例を含む）">Currently showing bundled demo clone_A01.ab1 (with an intentional 34% C/A secondary peak at pos 43)</div>
    </div>
    <div class="grid" id="ab1-cards"></div>
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:8px">
      <div style="font-family:monospace;font-size:12.5px;font-weight:700">
        <span style="color:#1e293b">■ G</span> &nbsp;<span style="color:#16a34a">■ A</span> &nbsp;<span style="color:#dc2626">■ T</span> &nbsp;<span style="color:#2563eb">■ C</span>
        &nbsp;<span style="color:#0284c7" data-en="▓ Contiguous Q20 Window" data-ja="▓ 連続 Q20 信頼区間">▓ Contiguous Q20 Window</span>
      </div>
      <div style="font-size:12.5px">
        <span data-en="Zoom:" data-ja="ズーム:">Zoom:</span>
        <input type="range" id="zoom" min="1" max="4" step="0.5" value="1.5" oninput="drawTrace()">
      </div>
    </div>
    <div id="mixed-bar" style="margin-bottom:10px"></div>
    <div class="scroll-box" id="sbox"><canvas id="cv" height="265"></canvas></div>
    <div class="v-box">
      <div style="font-weight:700;font-size:13.5px;margin-bottom:6px" data-en="3. Reference Construct &amp; Repeat-Linker Check (100% Client-Side WASM)" data-ja="3. 参照コンストラクト整列・リピートリンカー検証（完全ローカルWASM実行）">3. Reference Construct &amp; Repeat-Linker Check (100% Client-Side WASM)</div>
      <textarea id="ref-in" style="height:82px" placeholder="Paste reference DNA, FASTA (&gt;construct...), or GenBank (LOCUS ... ORIGIN) to run ab1_assess + ab1_linker_check locally in WASM..."></textarea>
      <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
        <button class="btn pri" onclick="runAb1Verify()" data-en="▶ Verify Construct &amp; Linker (WASM)" data-ja="▶ コンストラクト・リンカー検証">▶ Verify Construct &amp; Linker (WASM)</button>
      </div>
      <div class="v-out" id="verify-out"></div>
    </div>
  </div>

  <div id="pane-pf" class="panel" style="display:none">
    <textarea id="seq-in">{demo_fasta}</textarea>
    <div style="display:flex;gap:8px;margin-bottom:14px">
      <button class="btn pri" onclick="runPreflight()" data-en="▶ Run Biophysical Preflight" data-ja="▶ 物理化学プレフライト実行">▶ Run Biophysical Preflight</button>
      <button class="btn" onclick="document.getElementById('seq-in').value=DEMO_FASTA;runPreflight()" data-en="Reset EcFabG-His6 Sample" data-ja="サンプル配列に戻す">Reset EcFabG-His6 Sample</button>
    </div>
    <div class="grid" id="pf-cards"></div>
    <div id="pf-svg" style="margin-top:10px"></div>
    <div id="pf-flags" style="margin-top:10px"></div>
  </div>
</div>

<script>
const VFS = {vfs_json};
const DEMO_FASTA = {fasta_json};
const DEMO_AB1_B64 = "{demo_ab1_b64}";
let TRACE = {trace_json};
let PF = {pf_json};
let TAB = 'ab1';
let LANG = 'en';
let pyodideReady = null;
let CURRENT_AB1_BYTES = null;

function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  renderAb1Meta(); renderPf();
}}
function switchTab(t){{
  TAB = t;
  document.getElementById('t-ab1').classList.toggle('act', t==='ab1');
  document.getElementById('t-pf').classList.toggle('act', t==='pf');
  document.getElementById('pane-ab1').style.display = t==='ab1'?'block':'none';
  document.getElementById('pane-pf').style.display = t==='pf'?'block':'none';
}}
function jumpTo(sampleX){{
  const z = parseFloat(document.getElementById('zoom').value);
  const box = document.getElementById('sbox');
  box.scrollLeft = Math.max(0, sampleX * z * 1.6 - box.clientWidth / 2);
}}
function renderAb1Meta(){{
  if(!TRACE.ok){{ document.getElementById('ab1-cards').innerHTML='<div class="card">'+TRACE.error+'</div>'; return; }}
  const clsVal = (TRACE.trace_class||'—') + (TRACE.zero_pcon_strong_trace ? ' · ZERO-PCON STRONG' : '');
  const items = [
    [LANG==='en'?'File':'ファイル', TRACE.file],
    [LANG==='en'?'Read Length':'読取塩基長', TRACE.length+' bp'],
    [LANG==='en'?'Mean Phred Q':'平均 Phred Q', TRACE.meanQ],
    [LANG==='en'?'Q20 Trust Window':'連続 Q20 区間', TRACE.q20_window[0]+'–'+TRACE.q20_window[1]+' ('+TRACE.q20_window_len+' bp)'],
    [LANG==='en'?'Single-Template Span (ST)':'単一鋳型連続長 (ST)', (TRACE.st_span!==undefined?TRACE.st_span+' bp':'—')],
    [LANG==='en'?'5-Tier Trace Class':'5段階波形判定', clsVal],
    [LANG==='en'?'Loading Diagnosis':'鋳型量・減衰診断', TRACE.loading_diagnosis||'—']
  ];
  document.getElementById('ab1-cards').innerHTML = items.map(x=>'<div class="card"><div class="lbl">'+x[0]+'</div><div class="val" style="font-size:15.5px">'+x[1]+'</div></div>').join('');
  const mp = TRACE.mixed_peaks||[];
  const zpBadge = TRACE.zero_pcon_strong_trace
    ? '<span class="badge b-warn">'+(LANG==='en'?'⚠ Zero-PCON strong trace (h1='+TRACE.h1_body_med+' RFU)':'⚠ PCON=0 強蛍光波形 (h1='+TRACE.h1_body_med+' RFU)')+'</span>'
    : '';
  document.getElementById('mixed-bar').innerHTML = zpBadge + (mp.length
    ? mp.map(m=> m.sec_is_neighbor
        ? '<span class="badge b-bleed" onclick="jumpTo('+m.sample_x+')">↷ '+(LANG==='en'?'Neighbor bleed pos ':'隣接漏れ pos ')+m.pos_1based+': '+m.primary_base+'/'+m.secondary_base+' ('+Math.round(m.ratio*100)+'%)</span>'
        : '<span class="badge b-warn" onclick="jumpTo('+m.sample_x+')">⚠ '+(LANG==='en'?'Mixed pos ':'混入疑い pos ')+m.pos_1based+': '+m.primary_base+'/'+m.secondary_base+' ('+Math.round(m.ratio*100)+'%) — '+(LANG==='en'?'click to jump':'クリックで移動')+'</span>').join('')
    : '<span class="badge b-ok">'+(LANG==='en'?'✓ 0 secondary peaks >= 25%':'✓ 25%以上の副ピークなし')+'</span>');
}}
function drawTrace(){{
  if(!TRACE.ok) return;
  const z = parseFloat(document.getElementById('zoom').value);
  const ch = TRACE.channels, ploc = TRACE.ploc;
  const px = 1.6 * z;
  const W = Math.max(820, Math.ceil(ch.G.length * px) + 40), H = 265;
  const cv = document.getElementById('cv'); cv.width = W; cv.height = H;
  const ctx = cv.getContext('2d');
  ctx.fillStyle = '#fff'; ctx.fillRect(0,0,W,H);
  const [qLo, qHi] = TRACE.q20_window;
  if(qHi > qLo && ploc.length >= qHi){{
    const x0 = 20 + (qLo>0?(ploc[qLo-1]+ploc[qLo])/2:0)*px;
    const x1 = 20 + ploc[qHi-1]*px + 8;
    ctx.fillStyle = 'rgba(14,165,233,0.08)'; ctx.fillRect(x0,8,x1-x0,H-16);
  }}
  (TRACE.mixed_peaks||[]).forEach(m=>{{
    ctx.fillStyle = 'rgba(245,158,11,0.18)';
    ctx.fillRect(20 + m.sample_x*px - 10*z, 8, 20*z, H-16);
  }});
  const bCols = {{G:'#1e293b',A:'#16a34a',T:'#dc2626',C:'#2563eb',N:'#94a3b8'}};
  ctx.font = 'bold 11px Menlo,Consolas,monospace'; ctx.textAlign = 'center';
  for(let i=0;i<TRACE.seq.length;i++){{
    const x = 20 + ploc[i]*px, q = TRACE.quals[i], bh = Math.min(36, q*0.7);
    ctx.fillStyle = q>=20?'#bae6fd':'#fecaca'; ctx.fillRect(x-3, 56-bh, 6, bh);
    ctx.fillStyle = bCols[TRACE.seq[i].toUpperCase()]||'#475569'; ctx.fillText(TRACE.seq[i], x, 16);
    if((i+1)%10===0){{ ctx.fillStyle='#64748b'; ctx.font='10px sans-serif'; ctx.fillText(String(i+1),x,70); ctx.font='bold 11px Menlo,Consolas,monospace'; }}
  }}
  let maxY = 100;
  ['G','A','T','C'].forEach(b=>{{ for(let v of ch[b]) if(v>maxY) maxY=v; }});
  [['G','#1e293b'],['A','#16a34a'],['T','#dc2626'],['C','#2563eb']].forEach(([b,col])=>{{
    const arr = ch[b]; ctx.strokeStyle = col; ctx.lineWidth = 1.45; ctx.beginPath();
    for(let j=0;j<arr.length;j++){{
      const x = 20+j*px, y = (H-18) - (arr[j]/maxY)*(H-100);
      if(j===0) ctx.moveTo(x,y); else ctx.lineTo(x,y);
    }}
    ctx.stroke();
  }});
}}
function renderPf(){{
  if(!PF.ok){{ document.getElementById('pf-cards').innerHTML='<div class="card">'+PF.error+'</div>'; return; }}
  const br = PF.buffer_recommendation||{{}};
  const items = [
    [LANG==='en'?'Length':'アミノ酸長', (PF.length_aa||PF.n_aa)+' aa'],
    [LANG==='en'?'MW':'分子量', (PF.mw_Da/1000).toFixed(2)+' kDa'],
    ['pI', PF.pI],
    ['ε280 (red)', PF.eps280_reduced+' M⁻¹cm⁻¹'],
    ['GRAVY', PF.gravy],
    [LANG==='en'?'Recommended pH':'推奨バッファー pH', 'pH '+(br.recommended_pH||'—')]
  ];
  document.getElementById('pf-cards').innerHTML = items.map(x=>'<div class="card"><div class="lbl">'+x[0]+'</div><div class="val">'+x[1]+'</div></div>').join('');
  const grid = PF.charge_vs_pH||[];
  if(grid.length){{
    const W=760,H=220,x0=55,x1=730,y0=18,y1=188;
    const zs = grid.map(g=>g.Z ?? g.charge ?? 0), zMax = Math.max(5,...zs.map(Math.abs));
    const sx = p=>x0+((p-grid[0].pH)/(grid[grid.length-1].pH-grid[0].pH))*(x1-x0);
    const sy = z=>(y0+y1)/2-(z/zMax)*((y1-y0)/2-10);
    const pts = grid.map(g=>sx(g.pH).toFixed(1)+','+sy(g.Z ?? g.charge ?? 0).toFixed(1)).join(' ');
    const yz = sy(0).toFixed(1);
    document.getElementById('pf-svg').innerHTML = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;max-width:780px"><rect x="${{x0}}" y="${{y0}}" width="${{x1-x0}}" height="${{y1-y0}}" fill="#f8fafc" stroke="#cbd5e1"/><line x1="${{x0}}" y1="${{yz}}" x2="${{x1}}" y2="${{yz}}" stroke="#94a3b8" stroke-dasharray="4,3"/><polyline fill="none" stroke="#2563eb" stroke-width="2.4" points="${{pts}}"/><circle cx="${{sx(PF.pI).toFixed(1)}}" cy="${{yz}}" r="5" fill="#dc2626"/><text x="${{sx(PF.pI)+8}}" y="${{Number(yz)-6}}" font-size="12" fill="#dc2626" font-weight="bold">pI ${{PF.pI}}</text></svg>`;
  }}
  document.getElementById('pf-flags').innerHTML = (br.flags||[]).map(f=>'<div class="badge b-warn">• '+f+'</div>').join('');
}}

async function ensurePy(){{
  if(pyodideReady) return pyodideReady;
  pyodideReady = (async()=>{{
    const s = document.createElement('script');
    s.src = 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js';
    document.head.appendChild(s);
    await new Promise((res,rej)=>{{ s.onload=res; s.onerror=rej; }});
    const py = await loadPyodide();
    py.FS.mkdirTree('/app/protbench');
    for(const [k,v] of Object.entries(VFS)) py.FS.writeFile('/app/protbench/'+k, v);
    await py.runPythonAsync("import sys; sys.path.insert(0, '/app'); import protbench");
    const pill = document.getElementById('wasm-pill');
    pill.classList.add('ready');
    pill.setAttribute('data-en','🟢 Local Python 3.12 WASM Ready (0 bytes uploaded)');
    pill.setAttribute('data-ja','🟢 ローカル Python WASM 稼働中（外部送信ゼロ）');
    pill.textContent = pill.getAttribute('data-'+LANG);
    return py;
  }})();
  return pyodideReady;
}}
function handleDrop(ev){{
  ev.preventDefault();
  if(ev.dataTransfer.files && ev.dataTransfer.files[0]) loadAb1File(ev.dataTransfer.files[0]);
}}
async function loadAb1File(file){{
  const buf = new Uint8Array(await file.arrayBuffer());
  CURRENT_AB1_BYTES = buf;
  const py = await ensurePy();
  py.globals.set('_ab1_bytes', buf);
  py.globals.set('_ab1_name', file.name);
  const out = await py.runPythonAsync("import json; from protbench.sanger import read_ab1_traces; json.dumps(read_ab1_traces(_ab1_bytes.to_py(), name=_ab1_name))");
  TRACE = JSON.parse(out);
  renderAb1Meta(); drawTrace();
}}
async function runAb1Verify(){{
  const refTxt = document.getElementById('ref-in').value.trim();
  const box = document.getElementById('verify-out');
  if(!refTxt){{ box.style.display='block'; box.textContent = LANG==='en'?'Paste a reference construct first.':'先に参照コンストラクト配列を入力してください。'; return; }}
  const py = await ensurePy();
  let bytes = CURRENT_AB1_BYTES;
  if(!bytes){{
    const bin = atob(DEMO_AB1_B64);
    bytes = new Uint8Array(bin.length);
    for(let i=0;i<bin.length;i++) bytes[i] = bin.charCodeAt(i);
  }}
  const ab1Name = (TRACE.file || 'trace.ab1').replace(/[\\\\/]/g, '_');
  const ext = refTxt.startsWith('LOCUS') ? '.gb' : '.fasta';
  py.FS.mkdirTree('/tmp');
  py.FS.writeFile('/tmp/' + ab1Name, bytes);
  py.FS.writeFile('/tmp/ref' + ext, (refTxt.startsWith('>') || refTxt.startsWith('LOCUS')) ? refTxt : '>ref\\n' + refTxt);
  py.globals.set('_ap_path', '/tmp/' + ab1Name);
  py.globals.set('_rp_path', '/tmp/ref' + ext);
  const out = await py.runPythonAsync("import json\\nfrom protbench.sanger import ab1_assess, ab1_linker_check\\nres = {{'assess': ab1_assess(_ap_path, _rp_path), 'linker': ab1_linker_check(_ap_path, _rp_path)}}\\njson.dumps(res, indent=2)");
  box.style.display = 'block';
  box.textContent = out;
}}
async function runPreflight(){{
  const py = await ensurePy();
  py.globals.set('_seq_txt', document.getElementById('seq-in').value);
  const out = await py.runPythonAsync("import json; from protbench.preflight import preflight_sequence; json.dumps(preflight_sequence(_seq_txt))");
  PF = JSON.parse(out);
  renderPf();
}}
async function exportHtml(){{
  const py = await ensurePy();
  let htmlStr, fn;
  if(TAB==='ab1'){{
    py.globals.set('_tr_json', JSON.stringify(TRACE));
    htmlStr = await py.runPythonAsync("import json; from protbench.html_report import render_ab1_html; render_ab1_html(json.loads(_tr_json))");
    fn = (TRACE.file||'trace') + '.report.html';
  }} else {{
    py.globals.set('_pf_json', JSON.stringify(PF));
    htmlStr = await py.runPythonAsync("import json; from protbench.html_report import render_preflight_html; render_preflight_html(json.loads(_pf_json))");
    fn = 'preflight_report.html';
  }}
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([htmlStr], {{type:'text/html'}}));
  a.download = fn; a.click();
}}

renderAb1Meta(); drawTrace(); renderPf();
setTimeout(()=>{{ ensurePy().catch(()=>{{}}); }}, 150);
</script>
</body>
</html>"""
    (out_dir / "index.html").write_text(html, encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("./site"))
    args = ap.parse_args()
    build(args.out)
    print(f"Built protbench webapp at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
