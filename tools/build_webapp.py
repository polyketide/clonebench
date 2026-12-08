#!/usr/bin/env python3
"""Build the zero-backend Pyodide WASM browser app (Mode A) + standalone HTML samples (Mode B) for clonebench."""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from clonebench import assembly, primers, seq


def build(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    pkg_files = {p.name: p.read_text(encoding="utf-8") for p in sorted((REPO / "clonebench").glob("*.py"))}
    cds_raw = seq.clean(primers.read_fasta_arg("@" + str(REPO / "examples/demo/target_cds.fasta")))
    vec_raw = assembly.clean(primers.read_fasta_arg("@" + str(REPO / "examples/demo/linear_vector.fasta")))
    ins_raw = assembly.clean(primers.read_fasta_arg("@" + str(REPO / "examples/demo/insert_amplicon.fasta")))

    d0 = primers.site_directed(cds_raw, 36, "A", "partial_overlap")
    txt0 = primers.format_design(d0)
    a0 = assembly.assemble(vec_raw, [ins_raw])

    for fn in ("sdm_D36A_report.html", "assembly_report.html"):
        src = REPO / "examples/demo" / fn
        if src.is_file():
            shutil.copy2(src, out_dir / fn)

    vfs_json = json.dumps(pkg_files).replace("</", r"<\/")
    init_json = json.dumps({"sdm": d0, "sdm_txt": txt0, "asm": a0}).replace("</", r"<\/")

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>clonebench — Zero-Install Browser Cloning &amp; Primer Workbench</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:20px}}
  .wrap{{max-width:1120px;margin:0 auto}}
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
  textarea,input,select{{padding:8px 10px;border:1px solid #cbd5e1;border-radius:7px;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px}}
  textarea{{width:100%;height:96px;margin-bottom:10px}}
  pre{{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;overflow-x:auto;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;line-height:1.5;margin-top:12px}}
  .ok{{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:9px 14px;border-radius:8px;font-weight:700;margin-top:12px}}
  .warn{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:9px 14px;border-radius:8px;font-weight:700;margin-top:12px}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="clonebench — Browser Cloning Workbench (Mode A: Live WASM · Mode B: Offline HTML)" data-ja="clonebench — 分子クローニング設計台（モードA: ローカルWASM実行 · モードB: 単一HTML出力）">clonebench — Browser Cloning Workbench (Mode A: Live WASM · Mode B: Offline HTML)</h1>
      <div class="sub" data-en="SantaLucia nearest-neighbour Tm, partial-overlap SDM primers &amp; seamless assembly check (0 bytes uploaded)." data-ja="SantaLucia最近接塩基対Tm・部分重複SDMプライマー設計・シームレスアセンブリ検証（外部送信ゼロ）。">SantaLucia nearest-neighbour Tm, partial-overlap SDM primers &amp; seamless assembly check (0 bytes uploaded).</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <span class="pill" id="wasm-pill" data-en="⚡ Instant Demo Active (Loading WASM...)" data-ja="⚡ 即時デモ表示中（WASM読込中...）">⚡ Instant Demo Active (Loading WASM...)</span>
      <button class="btn pri" onclick="exportHtml()" data-en="⬇ Export Offline HTML (Mode B)" data-ja="⬇ 単一HTMLレポート保存（モードB）">⬇ Export Offline HTML (Mode B)</button>
      <a class="btn" href="https://github.com/polyketide/clonebench" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>

  <div class="tabs">
    <button class="tab act" id="t-sdm" onclick="sw('sdm')" data-en="1. Site-Directed Mutagenesis (SDM) Primer Designer" data-ja="1. 部位特異的変異導入 (SDM) プライマー設計">1. Site-Directed Mutagenesis (SDM) Primer Designer</button>
    <button class="tab" id="t-asm" onclick="sw('asm')" data-en="2. Gibson / In-Fusion Overlap Assembly Verifier" data-ja="2. Gibson / In-Fusion 重複アセンブリ産物検証">2. Gibson / In-Fusion Overlap Assembly Verifier</button>
  </div>

  <div id="p-sdm" class="panel">
    <div style="font-size:12.5px;font-weight:700;margin-bottom:6px" data-en="In-frame Coding Sequence (CDS, 5' → 3'):" data-ja="インフレーム CDS 配列 (5' → 3'):">In-frame Coding Sequence (CDS, 5' → 3'):</div>
    <textarea id="cds-in">{cds_raw}</textarea>
    <div style="display:flex;gap:10px;align-items:center;flex-wrap:wrap">
      <label style="font-size:13px"><span data-en="Residue #:" data-ja="残基番号:">Residue #:</span> <input type="number" id="res-in" value="36" style="width:78px"></label>
      <label style="font-size:13px"><span data-en="Target AA:" data-ja="置換後AA:">Target AA:</span> <input type="text" id="aa-in" value="A" maxlength="1" style="width:52px"></label>
      <label style="font-size:13px"><span data-en="Method:" data-ja="設計法:">Method:</span>
        <select id="meth-in">
          <option value="partial_overlap">partial_overlap (Zheng/Liu)</option>
          <option value="quikchange">quikchange</option>
          <option value="aroundhorn">aroundhorn (inverse PCR)</option>
        </select>
      </label>
      <button class="btn pri" onclick="runSdm()" data-en="▶ Design SDM Primers" data-ja="▶ プライマー設計実行">▶ Design SDM Primers</button>
    </div>
    <div id="sdm-gate"></div>
    <pre id="sdm-out"></pre>
  </div>

  <div id="p-asm" class="panel" style="display:none">
    <div style="font-size:12.5px;font-weight:700;margin-bottom:4px" data-en="Linearised Vector Sequence:" data-ja="直鎖化ベクター配列:">Linearised Vector Sequence:</div>
    <textarea id="vec-in">{vec_raw}</textarea>
    <div style="font-size:12.5px;font-weight:700;margin-bottom:4px" data-en="Insert Amplicon (with flanking homology arms):" data-ja="インサート配列（両端相同アーム付）:">Insert Amplicon (with flanking homology arms):</div>
    <textarea id="ins-in">{ins_raw}</textarea>
    <button class="btn pri" onclick="runAsm()" data-en="▶ Predict Overlap Assembly Product" data-ja="▶ アセンブリ産物を検証">▶ Predict Overlap Assembly Product</button>
    <div id="asm-gate"></div>
    <pre id="asm-out"></pre>
  </div>
</div>

<script>
const VFS = {vfs_json};
let STATE = {init_json};
let TAB = 'sdm', LANG = 'en', pyReady = null;

function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  render();
}}
function sw(t){{
  TAB = t;
  document.getElementById('t-sdm').classList.toggle('act', t==='sdm');
  document.getElementById('t-asm').classList.toggle('act', t==='asm');
  document.getElementById('p-sdm').style.display = t==='sdm'?'block':'none';
  document.getElementById('p-asm').style.display = t==='asm'?'block':'none';
}}
function render(){{
  document.getElementById('sdm-out').textContent = STATE.sdm_txt;
  const ok = STATE.sdm && STATE.sdm.checks ? STATE.sdm.checks.passed : true;
  document.getElementById('sdm-gate').innerHTML = ok
    ? '<div class="ok">✓ '+(LANG==='en'?'All 7 primer thermodynamic & specificity checks passed':'全7項目の熱力学・特異性ゲートを通過しました')+'</div>'
    : '<div class="warn">⚠ '+(LANG==='en'?'Design notes / gate flags raised — check output below':'設計上の注意フラグがあります — 下の出力を確認してください')+'</div>';
  const a = STATE.asm;
  if(a && a.product){{
    document.getElementById('asm-gate').innerHTML = '<div class="ok">✓ '+(LANG==='en'?`Circular product verified: ${{a.length}} bp (${{a.gc_percent}}% GC), junction overlaps ${{JSON.stringify(a.joins)}} bp`:`環状アセンブリ産物を確認: ${{a.length}} bp (GC ${{a.gc_percent}}%)・接合部重複 ${{JSON.stringify(a.joins)}} bp`)+'</div>';
    document.getElementById('asm-out').textContent = a.product;
  }} else if(a && a.error){{
    document.getElementById('asm-gate').innerHTML = '<div class="warn">⚠ '+a.error+'</div>';
    document.getElementById('asm-out').textContent = '';
  }}
}}
async function ensurePy(){{
  if(pyReady) return pyReady;
  pyReady = (async()=>{{
    const s = document.createElement('script');
    s.src = 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js';
    document.head.appendChild(s);
    await new Promise((r,j)=>{{ s.onload=r; s.onerror=j; }});
    const py = await loadPyodide();
    py.FS.mkdirTree('/app/clonebench');
    for(const [k,v] of Object.entries(VFS)) py.FS.writeFile('/app/clonebench/'+k, v);
    await py.runPythonAsync("import sys; sys.path.insert(0,'/app'); import clonebench");
    const pill = document.getElementById('wasm-pill');
    pill.classList.add('ready');
    pill.setAttribute('data-en','🟢 Local Python 3.12 WASM Ready (0 bytes uploaded)');
    pill.setAttribute('data-ja','🟢 ローカル Python WASM 稼働中（外部送信ゼロ）');
    pill.textContent = pill.getAttribute('data-'+LANG);
    return py;
  }})();
  return pyReady;
}}
async function runSdm(){{
  const py = await ensurePy();
  py.globals.set('_cds', document.getElementById('cds-in').value);
  py.globals.set('_res', parseInt(document.getElementById('res-in').value,10));
  py.globals.set('_aa', document.getElementById('aa-in').value.trim().toUpperCase());
  py.globals.set('_meth', document.getElementById('meth-in').value);
  const out = await py.runPythonAsync(`
import json
from clonebench import primers
try:
    d = primers.site_directed(primers.read_fasta_arg(_cds), int(_res), _aa, _meth)
    out = json.dumps({{"ok": True, "d": d, "txt": primers.format_design(d)}})
except Exception as e:
    out = json.dumps({{"ok": False, "txt": "cannot design: " + str(e)}})
out
`);
  const r = JSON.parse(out);
  STATE.sdm = r.d || {{checks:{{passed:false}}}};
  STATE.sdm_txt = r.txt;
  render();
}}
async function runAsm(){{
  const py = await ensurePy();
  py.globals.set('_vec', document.getElementById('vec-in').value);
  py.globals.set('_ins', document.getElementById('ins-in').value);
  const out = await py.runPythonAsync(`
import json
from clonebench import assembly, primers
try:
    v = assembly.clean(primers.read_fasta_arg(_vec))
    i = assembly.clean(primers.read_fasta_arg(_ins))
    r = assembly.assemble(v, [i])
    out = json.dumps(r)
except Exception as e:
    out = json.dumps({{"error": str(e)}})
out
`);
  STATE.asm = JSON.parse(out);
  render();
}}
async function exportHtml(){{
  const py = await ensurePy();
  let htmlStr, fn;
  if(TAB==='sdm'){{
    py.globals.set('_d_json', JSON.stringify(STATE.sdm));
    htmlStr = await py.runPythonAsync("import json; from clonebench.primers import render_design_html; render_design_html(json.loads(_d_json))");
    fn = 'clonebench_primers_report.html';
  }} else {{
    py.globals.set('_a_json', JSON.stringify(STATE.asm));
    htmlStr = await py.runPythonAsync("import json; from clonebench.assembly import render_assembly_html; render_assembly_html(json.loads(_a_json))");
    fn = 'clonebench_assembly_report.html';
  }}
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([htmlStr], {{type:'text/html'}}));
  a.download = fn; a.click();
}}
render();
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
    print(f"Built clonebench webapp at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
