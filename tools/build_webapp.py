#!/usr/bin/env python3
"""Build the zero-backend Pyodide WASM browser app (Mode A) + standalone HTML samples (Mode B) for clonebench."""
from __future__ import annotations

import argparse
import json
import random
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from clonebench import assembly, cloning, pcr, primers, seq

_FALLBACK_RE_SITES: dict[str, tuple[str, str]] = {
    "EcoRI": ("GAATTC", "CCG"),
    "BamHI": ("GGATCC", "CGC"),
    "HindIII": ("AAGCTT", "CCC"),
    "NdeI": ("CATATG", "GGAATTCC"),
    "XhoI": ("CTCGAG", "CCG"),
    "NcoI": ("CCATGG", "CATG"),
    "NotI": ("GCGGCCGC", "ATAAGAAT"),
    "KpnI": ("GGTACC", "CGG"),
    "SacI": ("GAGCTC", "CGA"),
    "SalI": ("GTCGAC", "ACGC"),
    "XbaI": ("TCTAGA", "GC"),
    "SpeI": ("ACTAGT", "GG"),
    "PstI": ("CTGCAG", "AAA"),
    "SmaI": ("CCCGGG", "TCC"),
    "BglII": ("AGATCT", "GAA"),
    "EcoRV": ("GATATC", "GAT"),
    "AgeI": ("ACCGGT", "CGC"),
    "NheI": ("GCTAGC", "CTA"),
    "BsaI": ("GGTCTC", "TTT"),
    "BsmBI": ("CGTCTC", "TTT"),
}


def _make_three_frag_demo() -> dict:
    """Build a deterministic 3-fragment circular plasmid demo with ORFs, unique sites & repeats."""
    rng = random.Random(42)

    def rand_seq(n: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(n))

    codons = [c for c in sorted(seq.CODON) if seq.CODON[c] != "*"]
    orf_vec = "ATG" + "".join(rng.choice(codons) for _ in range(210)) + "TAA"
    rep_16 = "GACTGGCTAGCATCGA"
    vec = (
        "GAATTC" + rand_seq(380)
        + orf_vec
        + rand_seq(220) + rep_16 + rand_seq(360)
        + "GGATCC" + rand_seq(420) + "AAGCTT" + rand_seq(300)
    )
    orf_ins1 = "ATG" + "".join(rng.choice(codons) for _ in range(180)) + "TGA"
    ins1_core = "CATATG" + orf_ins1 + rand_seq(80) + rep_16 + rand_seq(30)
    inv_16 = seq.revcomp(rep_16)
    ins2_core = rand_seq(150) + inv_16 + rand_seq(140) + "CTCGAG" + rand_seq(140)

    arm = 20
    junc_12 = ins2_core[:arm]
    frag1 = vec[-arm:] + ins1_core + junc_12
    frag2 = ins2_core + vec[:arm]
    return {"vector": vec, "inserts": [frag1, frag2], "labels": ["Vector (2.4 kb)", "Insert 1 (ORF)", "Insert 2 (Tag)"]}


def _norm_presets(mapping: dict | None, defaults: list[dict]) -> list[dict]:
    if not mapping:
        return defaults
    out: list[dict] = []
    for k, v in mapping.items():
        if isinstance(v, dict):
            lbl = v.get("label") or v.get("name") or str(k)
            aa = v.get("aa") or v.get("seq") or ""
            out.append({"key": str(k), "label": str(lbl), "aa": str(aa)})
        elif isinstance(v, (tuple, list)):
            lbl = v[0] if len(v) > 0 else str(k)
            aa = v[1] if len(v) > 1 else ""
            out.append({"key": str(k), "label": str(lbl), "aa": str(aa)})
        else:
            lbl = f"{k} ({v})" if v else str(k)
            out.append({"key": str(k), "label": lbl, "aa": str(v or "")})
    return out


def _collect_meta() -> dict:
    re_raw = getattr(primers, "RE_SITES", None) or _FALLBACK_RE_SITES
    re_sites = [
        {"name": k, "site": v[0], "clamp": v[1]}
        for k, v in re_raw.items()
    ]
    enzymes = [
        {
            "key": k,
            "label": e.get("label", k),
            "ext_c": e.get("ext_c", 68),
            "sec_per_kb": e.get("sec_per_kb", 30),
            "format": e.get("format", ""),
            "fidelity": e.get("fidelity", ""),
            "verified": bool(e.get("verified", False)),
            "source": e.get("source", ""),
        }
        for k, e in pcr.ENZYMES.items()
    ]
    tag_presets = _norm_presets(
        getattr(primers, "TAG_PRESETS", None),
        [
            {"key": "his6", "label": "6xHis (HHHHHH)", "aa": "HHHHHH"},
            {"key": "pqtev_his7", "label": "pQTev 7xHis-TEV", "aa": "MKHHHHHHHSDYDIPTTENLYFQGS"},
            {"key": "flag", "label": "FLAG (DYKDDDDK)", "aa": "DYKDDDDK"},
            {"key": "strep2", "label": "Strep-tag II (WSHPQFEK)", "aa": "WSHPQFEK"},
            {"key": "ha", "label": "HA (YPYDVPDYA)", "aa": "YPYDVPDYA"},
            {"key": "myc", "label": "c-Myc (EQKLISEEDL)", "aa": "EQKLISEEDL"},
        ],
    )
    if not any(t["key"] == "custom" for t in tag_presets):
        tag_presets.append({"key": "custom", "label": "Custom AA...", "aa": ""})
    cleavage_presets = _norm_presets(
        getattr(primers, "CLEAVAGE_PRESETS", None),
        [
            {"key": "none", "label": "None", "aa": ""},
            {"key": "tev", "label": "TEV (ENLYFQ/G)", "aa": "ENLYFQG"},
            {"key": "hrv3c", "label": "HRV 3C / PreScission (LEVLFQ/GP)", "aa": "LEVLFQGP"},
            {"key": "thrombin", "label": "Thrombin (LVPR/GS)", "aa": "LVPRGS"},
        ],
    )
    linker_presets = _norm_presets(
        getattr(primers, "LINKER_PRESETS", None),
        [
            {"key": "none", "label": "None (Direct)", "aa": ""},
            {"key": "gs", "label": "GS", "aa": "GS"},
            {"key": "gsg", "label": "GSG", "aa": "GSG"},
            {"key": "ggggs", "label": "GGGGS", "aa": "GGGGS"},
        ],
    )
    return {
        "re_sites": re_sites,
        "enzymes": enzymes,
        "tag_presets": tag_presets,
        "cleavage_presets": cleavage_presets,
        "linker_presets": linker_presets,
        "has_pcr": hasattr(primers, "amplify_pcr"),
        "has_tag": hasattr(primers, "add_tag_primers"),
        "has_seqplan": hasattr(primers, "sequencing_plan"),
    }


def _sdm_pcr_plan(d_sdm: dict, enzyme: str = "kod_one", plasmid_bp: int = 5000, vol_ul: float = 25.0) -> dict:
    chk = d_sdm.get("checks") or {}
    tm_f = float(chk.get("forward_arm_tm") or chk.get("forward_tm") or 60.0)
    tm_r = float(chk.get("reverse_arm_tm") or chk.get("reverse_tm") or 60.0)
    e = pcr.ENZYMES[enzyme]
    hifi = str(e.get("fidelity", "")).startswith(("high", "very"))
    ta, two = pcr.ta_suggest(tm_f, tm_r, hifi=hifi)
    ext_sec = pcr.extension_time(enzyme, max(500, int(plasmid_bp)))
    prog_text = pcr.program(enzyme, max(500, int(plasmid_bp)), ta=None if two else ta, twostep=two, whole_plasmid=True)
    fmt = e.get("format", "")
    mix_text = pcr.reaction_mix(float(vol_ul), premix="2x" if "premix" in fmt else "unit")
    return {
        "enzyme": enzyme,
        "enzyme_label": e["label"],
        "plasmid_bp": int(plasmid_bp),
        "ta": ta,
        "twostep": two,
        "ext_sec": ext_sec,
        "program_text": prog_text,
        "mix_text": mix_text,
    }


def build(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    pkg_files = {p.name: p.read_text(encoding="utf-8") for p in sorted((REPO / "clonebench").glob("*.py"))}
    cds_raw = seq.clean(primers.read_fasta_arg("@" + str(REPO / "examples/demo/target_cds.fasta")))
    vec_raw = assembly.clean(primers.read_fasta_arg("@" + str(REPO / "examples/demo/linear_vector.fasta")))
    ins_raw = assembly.clean(primers.read_fasta_arg("@" + str(REPO / "examples/demo/insert_amplicon.fasta")))

    # Default SDM demo: D34A (GAC -> GCC), passes all 7 checks and is Tm-balanced
    d0 = primers.site_directed(cds_raw, 34, "A", "partial_overlap")
    txt0 = primers.format_design(d0)
    sdm_pcr0 = _sdm_pcr_plan(d0, "kod_one", 5000, 25.0)
    a0 = assembly.assemble(vec_raw, [ins_raw])
    stoich0 = cloning.ratio_at_fixed_total(len(vec_raw), [len(ins_raw)], combined_ng=150.0, ratio=2.0)

    demo3 = _make_three_frag_demo()
    a3 = assembly.assemble(demo3["vector"], demo3["inserts"], minimum=15, circular=True, labels=demo3["labels"])
    stoich3 = cloning.ratio_at_fixed_total(
        len(demo3["vector"]), [len(x) for x in demo3["inserts"]], combined_ng=150.0, ratio=2.0
    )

    plasmid0 = assembly.analyze_plasmid(a3["product"], circular=True)
    plasmid0["name"] = "pDemo_3Frag_Assembled"
    plasmid0["sequence"] = a3["product"]
    plasmid0["features"] = [
        {"name": f["label"], "type": "fragment", "direction": "-", "start": f["start"], "end": f["end"], "color": "#0f766e"}
        if f.get("flipped") else
        {"name": f["label"], "type": "fragment", "direction": "+", "start": f["start"], "end": f["end"], "color": ["#0f766e", "#2563eb", "#7c3aed"][idx % 3]}
        for idx, f in enumerate(a3["viz"]["fragments"])
    ]
    plasmid0["primers"] = [
        {"name": j["id"] + " overlap", "seq": j["seq"], "tm": str(j["tm"]), "start": j["start"], "end": j["end"], "strand": "+"}
        for j in a3["viz"]["junctions"]
    ]

    meta = _collect_meta()

    pcr0 = None
    if hasattr(primers, "amplify_pcr"):
        pcr0 = primers.amplify_pcr(
            cds_raw, start=1, end=None, mode="restriction",
            re_fwd="NdeI", re_rev="XhoI", enzyme="kod_one", vol_ul=25.0,
        )

    tag0 = None
    if hasattr(primers, "add_tag_primers"):
        tag_keys = [t["key"] for t in meta["tag_presets"]]
        cleave_keys = [c["key"] for c in meta["cleavage_presets"]]
        link_keys = [l["key"] for l in meta["linker_presets"]]
        tag_k = "his6" if "his6" in tag_keys else (tag_keys[0] if tag_keys else "his6")
        cleave_k = "tev" if "tev" in cleave_keys else ("none" if "none" in cleave_keys else cleave_keys[0])
        link_k = "gs" if "gs" in link_keys else ("none" if "none" in link_keys else link_keys[0])
        tag0 = primers.add_tag_primers(
            cds_raw, position="C", tag=tag_k, linker=link_k, cleavage=cleave_k,
            strategy="pcr_overhang", vector_up=vec_raw[-30:], vector_down=vec_raw[:30], arm=15,
        )

    seqplan0 = None
    if hasattr(primers, "sequencing_plan"):
        seqplan0 = primers.sequencing_plan(
            a3["product"], circular=True, bidirectional=True, plasmid_conc_ng_ul=100.0,
        )

    for fn in ("sdm_D36A_report.html", "sdm_D34A_report.html", "assembly_report.html"):
        src = REPO / "examples/demo" / fn
        if src.is_file():
            shutil.copy2(src, out_dir / fn)

    vfs_json = json.dumps(pkg_files).replace("</", r"<\/")
    init_json = json.dumps({
        "meta": meta,
        "pcr": pcr0,
        "tag": tag0,
        "seqplan": seqplan0,
        "sdm": d0,
        "sdm_txt": txt0,
        "sdm_pcr": sdm_pcr0,
        "asm": a0,
        "stoich": stoich0,
        "demo2": {"vector": vec_raw, "inserts": [ins_raw]},
        "demo3": {"vector": demo3["vector"], "inserts": demo3["inserts"], "asm": a3, "stoich": stoich3},
        "plasmid": plasmid0,
    }).replace("</", r"<\/")

    html = _HTML_TEMPLATE.replace("__CDS_RAW__", cds_raw)
    html = html.replace("__VEC_RAW__", vec_raw)
    html = html.replace("__INS_RAW__", ins_raw)
    html = html.replace("__VFS_JSON__", vfs_json)
    html = html.replace("__INIT_JSON__", init_json)
    (out_dir / "index.html").write_text(html, encoding="utf-8")


_HTML_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<link rel="icon" href="data:,">
<title>clonebench — Primer Design Workbench, Sanger Planner &amp; Plasmid Map</title>
<style>
  *{box-sizing:border-box;margin:0;padding:0}
  body{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:18px 20px 44px;line-height:1.45}
  .wrap{max-width:1220px;margin:0 auto}
  .hdr{background:linear-gradient(135deg,#0f172a 0%,#1e293b 100%);color:#f8fafc;padding:18px 22px;border-radius:14px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px;box-shadow:0 4px 14px rgba(15,23,42,0.12)}
  .hdr h1{font-size:18px;font-weight:700;letter-spacing:-0.01em}
  .sub{font-size:12.5px;color:#94a3b8;margin-top:4px}
  .pill{font-size:11.5px;padding:5px 11px;border-radius:999px;background:#1e293b;border:1px solid #334155;color:#38bdf8;font-family:"SF Mono",Menlo,Consolas,monospace}
  .pill.ready{color:#4ade80;border-color:#166534;background:rgba(22,101,52,0.28)}
  .btn{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:7px 13px;border-radius:8px;font-size:12.5px;cursor:pointer;font-weight:600;text-decoration:none;display:inline-flex;align-items:center;gap:5px;transition:all .15s}
  .btn:hover{filter:brightness(1.08)}
  .btn.pri{background:#2563eb;border-color:#3b82f6;color:#fff}
  .btn.act{background:#2563eb;border-color:#3b82f6;color:#fff}
  .btn.cart{background:#0f766e;border-color:#14b8a6;color:#fff}
  .btn.lt{background:#f8fafc;border-color:#cbd5e1;color:#334155}
  .btn.lt:hover{background:#e2e8f0}
  .btn.sm{padding:4px 9px;font-size:11.5px;border-radius:6px}
  .btn.add{background:#eff6ff;border-color:#93c5fd;color:#1d4ed8}
  .btn.add:hover{background:#dbeafe}
  .tabs{display:flex;gap:7px;margin-bottom:14px;flex-wrap:wrap}
  .tab{padding:9px 14px;border-radius:10px;background:#e2e8f0;color:#334155;font-weight:700;font-size:12.5px;cursor:pointer;border:1px solid transparent;transition:all .15s}
  .tab:hover{background:#cbd5e1}
  .tab.act{background:#0f172a;color:#fff;box-shadow:0 2px 8px rgba(15,23,42,0.16)}
  .panel{background:#fff;border:1px solid #cbd5e1;border-radius:12px;padding:18px;margin-bottom:14px;box-shadow:0 1px 3px rgba(15,23,42,0.04)}
  .sec-hdr{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:10px}
  .sec-title{font-size:13.5px;font-weight:700;color:#0f172a}
  textarea,input,select{padding:7px 10px;border:1px solid #cbd5e1;border-radius:7px;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;background:#fff;color:#0f172a}
  textarea{width:100%;height:78px;margin-bottom:8px;resize:vertical}
  .row{display:flex;gap:10px;align-items:center;flex-wrap:wrap}
  .ok{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13px;margin-top:12px}
  .warn{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13px;margin-top:12px}
  .err{background:#fee2e2;color:#991b1b;border:1px solid #fca5a5;padding:10px 14px;border-radius:8px;font-weight:700;font-size:13px;margin-top:12px}
  .grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(145px,1fr));gap:10px;margin-top:12px}
  .card{background:#f8fafc;border:1px solid #e2e8f0;border-radius:9px;padding:10px 12px}
  .lbl{font-size:11px;color:#64748b;font-weight:600;margin-bottom:2px}
  .val{font-size:15.5px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace;color:#0f172a;overflow-wrap:anywhere;word-break:break-word}
  .chip-bar{display:flex;gap:6px;flex-wrap:wrap;align-items:center}
  .chip{padding:4px 10px;border-radius:999px;font-size:11.5px;font-weight:600;cursor:pointer;border:1px solid #cbd5e1;background:#f8fafc;color:#475569;user-select:none}
  .chip.on{background:#eff6ff;border-color:#3b82f6;color:#1d4ed8}
  .svg-box{background:#ffffff;border:1px solid #e2e8f0;border-radius:10px;padding:6px;overflow-x:auto;position:relative}
  .primer-card{border:1px solid #e2e8f0;border-radius:10px;padding:12px 14px;background:#f8fafc;margin-bottom:10px}
  .p-seq{font-family:"SF Mono",Menlo,Consolas,monospace;font-size:13px;background:#0f172a;color:#e2e8f0;padding:9px 12px;border-radius:7px;word-break:break-all;margin-top:6px;line-height:1.5}
  .seg-ov{background:rgba(245,158,11,0.28);color:#fcd34d;border-bottom:2px solid #f59e0b;padding:1px 0}
  .seg-mut{background:#dc2626;color:#fff;font-weight:700;padding:1px 3px;border-radius:3px}
  .seg-arm-f{color:#5eead4}
  .seg-arm-r{color:#a5b4fc}
  .seg-clamp{border:1px solid #4ade80;border-radius:999px;padding:0 3px;color:#4ade80;font-weight:700}
  .seg-tail{background:rgba(245,158,11,0.26);color:#fde68a;border-bottom:2px solid #f59e0b;padding:1px 2px;border-radius:2px}
  .seg-vec{background:rgba(56,189,248,0.24);color:#7dd3fc;border-bottom:2px solid #38bdf8;padding:1px 2px;border-radius:2px}
  .seg-link{background:rgba(168,85,247,0.28);color:#e9d5ff;border-bottom:2px solid #a855f7;padding:1px 2px;border-radius:2px}
  .seg-cleave{background:rgba(244,63,94,0.3);color:#fecdd3;border-bottom:2px solid #f43f5e;padding:1px 2px;border-radius:2px}
  .seg-tag{background:rgba(245,158,11,0.34);color:#fef08a;border-bottom:2px solid #f59e0b;padding:1px 2px;border-radius:2px;font-weight:700}
  .seg-stop{background:#dc2626;color:#fff;padding:1px 3px;border-radius:3px;font-weight:700}
  .seg-pill{display:inline-flex;align-items:center;gap:4px;font-size:11px;font-weight:600;padding:2px 8px;border-radius:999px;border:1px solid #cbd5e1;background:#fff;color:#334155}
  .gates-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:8px;margin-top:8px}
  .gate-item{display:flex;align-items:center;justify-content:space-between;padding:7px 10px;border-radius:7px;font-size:12px;font-weight:600;border:1px solid #e2e8f0}
  .gate-pass{background:#f0fdf4;border-color:#bbf7d0;color:#166534}
  .gate-flag{background:#fffbeb;border-color:#fde68a;color:#92400e}
  .tm-row{display:flex;align-items:center;gap:10px;margin:6px 0;font-size:12px}
  .tm-track{flex:1;height:10px;background:#e2e8f0;border-radius:999px;overflow:hidden;position:relative}
  .tm-fill{height:100%;border-radius:999px}
  .junc-card{border:1px solid #e2e8f0;border-radius:10px;padding:12px;margin-bottom:10px;background:#f8fafc;transition:box-shadow .2s,border-color .2s}
  .junc-card.hl{border-color:#f59e0b;box-shadow:0 0 0 3px rgba(245,158,11,0.25)}
  .junc-aln{background:#0f172a;color:#e2e8f0;padding:10px 12px;border-radius:7px;overflow-x:auto;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px;line-height:1.45;white-space:pre;margin-top:6px}
  pre{background:#0f172a;color:#e2e8f0;padding:13px;border-radius:8px;white-space:pre-wrap;word-break:break-word;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px;line-height:1.5;margin-top:8px;max-height:360px;overflow-y:auto}
  table{width:100%;border-collapse:collapse;font-size:12.5px;margin-top:8px}
  th,td{padding:7px 10px;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:middle}
  th{background:#f8fafc;color:#475569;font-weight:700;font-size:11.5px}
  details summary{cursor:pointer;font-weight:700;font-size:13px;color:#334155;padding:4px 0}
  .dropzone{border:2px dashed #cbd5e1;border-radius:10px;padding:14px;text-align:center;background:#f8fafc;margin-bottom:10px;cursor:pointer;font-size:12.5px;color:#475569}
  .dropzone.drag{border-color:#2563eb;background:#eff6ff;color:#1d4ed8}
  .ins-box{border:1px solid #e2e8f0;border-radius:9px;padding:10px;margin-bottom:8px;background:#f8fafc}
  .two-col{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:12px}
  .badge{display:inline-block;padding:2px 7px;border-radius:999px;font-size:11px;font-weight:700}
  .badge.uni{background:#ede9fe;color:#5b21b6}
  .badge.cust{background:#e0f2fe;color:#0369a1}
  .badge.desalt{background:#dcfce7;color:#166534}
  .badge.page{background:#fef3c7;color:#92400e}
  .seg-btn-grp{display:inline-flex;border:1px solid #cbd5e1;border-radius:8px;overflow:hidden;background:#f8fafc}
  .seg-btn-grp button{border:none;background:transparent;padding:6px 12px;font-size:12px;font-weight:700;cursor:pointer;color:#475569}
  .seg-btn-grp button.act{background:#0f172a;color:#fff}
  #tip{position:fixed;pointer-events:none;background:#0f172a;color:#f8fafc;padding:6px 10px;border-radius:6px;font-size:11.5px;font-family:"SF Mono",Menlo,Consolas,monospace;z-index:9999;display:none;max-width:360px;box-shadow:0 4px 12px rgba(0,0,0,0.25);border:1px solid #334155}
  .modal-bg{position:fixed;inset:0;background:rgba(15,23,42,0.52);z-index:9000;display:none;justify-content:flex-end}
  .modal-bg.open{display:flex}
  .drawer{width:min(820px,100vw);height:100%;background:#fff;box-shadow:-6px 0 24px rgba(15,23,42,0.2);display:flex;flex-direction:column;padding:20px;overflow-y:auto}
</style>
</head>
<body>
<div id="tip"></div>

<!-- PERSISTENT OLIGO ORDER CART DRAWER -->
<div class="modal-bg" id="cart-modal" onclick="if(event.target===this)closeCart()">
  <div class="drawer">
    <div class="sec-hdr" style="border-bottom:1px solid #e2e8f0;padding-bottom:12px;margin-bottom:12px">
      <div>
        <h2 style="font-size:17px;font-weight:800" data-en="🛒 Unified Oligo Order Cart" data-ja="🛒 オリゴプライマー一括発注カート">🛒 Unified Oligo Order Cart</h2>
        <div style="font-size:12px;color:#64748b" data-en="Collect primers from any tab, check purification scale (>60 nt → PAGE), and export for Eurofins / IDT." data-ja="各タブで設計したプライマーを集約し、精製グレード（60 nt超はPAGE推奨）を確認して一括出力します。">Collect primers from any tab, check purification scale (&gt;60 nt → PAGE), and export for Eurofins / IDT.</div>
      </div>
      <button class="btn lt sm" onclick="closeCart()">✕</button>
    </div>
    <div class="row" style="margin-bottom:12px">
      <button class="btn pri sm" onclick="downloadCartCsv()" data-en="⬇ Download CSV" data-ja="⬇ CSV保存">⬇ Download CSV</button>
      <button class="btn pri sm" onclick="downloadCartTsv()" data-en="⬇ Download TSV (Eurofins/IDT)" data-ja="⬇ TSV保存 (Eurofins/IDT)">⬇ Download TSV (Eurofins/IDT)</button>
      <button class="btn lt sm" onclick="copyCartBulk(this)" data-en="📋 Copy Bulk Table" data-ja="📋 一括入力用コピー">📋 Copy Bulk Table</button>
      <button class="btn lt sm" onclick="clearCart()" data-en="🗑 Clear Cart" data-ja="🗑 カートを空にする">🗑 Clear Cart</button>
    </div>
    <div id="cart-body" style="flex:1"></div>
  </div>
</div>

<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="clonebench — Multi-Functional Primer Design &amp; Plasmid Workbench" data-ja="clonebench — 統合プライマー設計・シーケンス計画・プラスミド可視化台">clonebench — Multi-Functional Primer Design &amp; Plasmid Workbench</h1>
      <div class="sub" data-en="PCR, Tag/Fusion, Sanger Sequencing Planner, SDM, Gibson/In-Fusion &amp; SnapGene (.dna) Maps — 100% local WASM (0 bytes uploaded)." data-ja="PCR・タグ融合・Sangerシーケンス計画・SDM変異導入・Gibson/In-Fusion構築・SnapGene (.dna) 解析（完全ブラウザ完結・外部送信ゼロ）。">PCR, Tag/Fusion, Sanger Sequencing Planner, SDM, Gibson/In-Fusion &amp; SnapGene (.dna) Maps — 100% local WASM (0 bytes uploaded).</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <span class="pill" id="wasm-pill" data-en="⚡ Instant Demo Active (Loading WASM...)" data-ja="⚡ 即時デモ表示中（WASM読込中...）">⚡ Instant Demo Active (Loading WASM...)</span>
      <button class="btn cart" id="cart-btn" onclick="openCart()">🛒 <span data-en="Oligo Cart" data-ja="発注カート">Oligo Cart</span> (<span id="cart-cnt">0</span>)</button>
      <button class="btn pri" onclick="exportHtml()" data-en="⬇ Export Offline HTML (Mode B)" data-ja="⬇ 単一HTMLレポート保存（モードB）">⬇ Export Offline HTML (Mode B)</button>
      <a class="btn" href="https://github.com/polyketide/clonebench" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>

  <div class="tabs">
    <button class="tab act" id="t-pcr" onclick="sw('pcr')" data-en="1. PCR &amp; Cloning Primers" data-ja="1. PCR・クローニング設計">1. PCR &amp; Cloning Primers</button>
    <button class="tab" id="t-tag" onclick="sw('tag')" data-en="2. Tag &amp; Fusion Primers" data-ja="2. タグ・融合設計">2. Tag &amp; Fusion Primers</button>
    <button class="tab" id="t-seqplan" onclick="sw('seqplan')" data-en="3. Sanger Sequencing Planner" data-ja="3. Sangerシーケンス計画">3. Sanger Sequencing Planner</button>
    <button class="tab" id="t-sdm" onclick="sw('sdm')" data-en="4. SDM Mutagenesis" data-ja="4. SDM 変異導入">4. SDM Mutagenesis</button>
    <button class="tab" id="t-asm" onclick="sw('asm')" data-en="5. Gibson / In-Fusion Assembly" data-ja="5. Gibson / In-Fusion 構築">5. Gibson / In-Fusion Assembly</button>
    <button class="tab" id="t-plasmid" onclick="sw('plasmid')" data-en="6. Plasmid / SnapGene (.dna) Map" data-ja="6. プラスミド / .dna マップ">6. Plasmid / SnapGene (.dna) Map</button>
  </div>

  <!-- ==================== TAB 1: PCR & CLONING PRIMERS ==================== -->
  <div id="p-pcr">
    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Template DNA Sequence (5' → 3')" data-ja="鋳型 DNA 配列 (5' → 3')">Template DNA Sequence (5' → 3')</div>
        <label class="btn lt sm"><span data-en="📂 Load FASTA / .dna" data-ja="📂 FASTA / .dna 読込">📂 Load FASTA / .dna</span><input type="file" accept=".fa,.fasta,.fna,.txt,.dna" style="display:none" onchange="loadSeqInto(this,'pcr-tpl-in')"></label>
      </div>
      <textarea id="pcr-tpl-in">__CDS_RAW__</textarea>
      <div class="row" style="margin-bottom:8px">
        <label style="font-size:12.5px"><span data-en="Tail Mode:" data-ja="末端モード:">Tail Mode:</span>
          <select id="pcr-mode" onchange="togglePcrMode()">
            <option value="plain">plain (Standard PCR)</option>
            <option value="restriction" selected>restriction (RE Sites + Clamp)</option>
            <option value="infusion">infusion (Vector Homology Arms)</option>
          </select>
        </label>
        <label style="font-size:12.5px"><span data-en="Start (bp):" data-ja="開始 (bp):">Start (bp):</span> <input type="number" id="pcr-start" value="1" min="1" style="width:74px"></label>
        <label style="font-size:12.5px"><span data-en="End (bp, opt):" data-ja="終了 (空=末尾):">End (bp, opt):</span> <input type="number" id="pcr-end" placeholder="end" min="1" style="width:82px"></label>
        <label style="font-size:12.5px"><span data-en="Target Tm (°C):" data-ja="目標 Tm (°C):">Target Tm (°C):</span> <input type="number" id="pcr-tm" value="60" min="48" max="75" step="0.5" style="width:68px"></label>
        <label style="font-size:12.5px"><span data-en="Min/Max nt:" data-ja="長範囲 nt:">Min/Max nt:</span> <input type="number" id="pcr-minlen" value="18" min="12" max="30" style="width:54px"> – <input type="number" id="pcr-maxlen" value="32" min="20" max="45" style="width:54px"></label>
      </div>

      <div id="pcr-re-opts" class="row" style="margin-bottom:8px;padding:10px;background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px">
        <label style="font-size:12.5px"><span data-en="5' Fwd Enzyme:" data-ja="5' Fwd 制限酵素:">5' Fwd Enzyme:</span>
          <select id="pcr-re-fwd"></select>
        </label>
        <label style="font-size:12.5px"><span data-en="3' Rev Enzyme:" data-ja="3' Rev 制限酵素:">3' Rev Enzyme:</span>
          <select id="pcr-re-rev"></select>
        </label>
        <label style="font-size:12.5px"><span data-en="Custom 5' Clamp (opt):" data-ja="5' 付加塩基 (任意):">Custom 5' Clamp (opt):</span>
          <input type="text" id="pcr-clamp" placeholder="auto" style="width:96px">
        </label>
      </div>

      <div id="pcr-inf-opts" style="display:none;margin-bottom:8px;padding:10px;background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px">
        <div class="two-col">
          <div>
            <div class="lbl" data-en="Linearised Vector Upstream End (5' flanking arm)" data-ja="直鎖ベクター上流末端 (5' アーム)">Linearised Vector Upstream End (5' flanking arm)</div>
            <input type="text" id="pcr-vup" value="__VEC_RAW__" style="width:100%">
          </div>
          <div>
            <div class="lbl" data-en="Linearised Vector Downstream End (3' flanking arm)" data-ja="直鎖ベクター下流末端 (3' アーム)">Linearised Vector Downstream End (3' flanking arm)</div>
            <input type="text" id="pcr-vdn" value="__VEC_RAW__" style="width:100%">
          </div>
        </div>
        <div class="row" style="margin-top:8px">
          <label style="font-size:12.5px"><span data-en="Homology Arm (bp):" data-ja="相同アーム長 (bp):">Homology Arm (bp):</span> <input type="number" id="pcr-arm" value="18" min="10" max="40" style="width:68px"></label>
        </div>
      </div>

      <div class="row">
        <label style="font-size:12.5px"><span data-en="Polymerase:" data-ja="ポリメラーゼ:">Polymerase:</span>
          <select id="pcr-enz"></select>
        </label>
        <label style="font-size:12.5px"><span data-en="Vol (µL):" data-ja="液量 (µL):">Vol (µL):</span> <input type="number" id="pcr-vol" value="25" min="10" max="100" style="width:66px"></label>
        <label style="font-size:12.5px;display:inline-flex;align-items:center;gap:4px"><input type="checkbox" id="pcr-crude"> <span data-en="Colony / Crude Template" data-ja="コロニーPCR / 粗抽出液">Colony / Crude Template</span></label>
        <button class="btn pri" onclick="runPcr()" data-en="▶ Design PCR Primers" data-ja="▶ PCRプライマー設計">▶ Design PCR Primers</button>
        <button class="btn lt" onclick="sendAmpliconToAsm()" data-en="Send Amplicon to Assembly →" data-ja="増幅産物をアセンブリへ送る →">Send Amplicon to Assembly →</button>
      </div>
      <div id="pcr-gate"></div>
      <div id="pcr-re-alert"></div>
      <div id="pcr-stats" class="grid"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Template, Amplicon &amp; Primer Binding Map (GC%, Repeats &amp; Internal RE Cuts)" data-ja="鋳型・アンプリコン・プライマー結合マップ（GC%・反復配列・内部制限酵素サイト）">Template, Amplicon &amp; Primer Binding Map (GC%, Repeats &amp; Internal RE Cuts)</div>
        <div class="chip-bar">
          <span class="chip on" onclick="toggleLayer('pcr','gc',this)" data-en="GC%" data-ja="GC%">GC%</span>
          <span class="chip on" onclick="toggleLayer('pcr','rep',this)" data-en="Repeats" data-ja="反復配列">Repeats</span>
          <span class="chip on" onclick="toggleLayer('pcr','pri',this)" data-en="Primers &amp; Tails" data-ja="プライマー・付加配列">Primers &amp; Tails</span>
          <span class="chip on" onclick="toggleLayer('pcr','cuts',this)" data-en="Internal RE Cuts" data-ja="内部切断サイト">Internal RE Cuts</span>
          <button class="btn lt sm" onclick="downloadSvg('pcr-map-svg','clonebench_pcr_map.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
        </div>
      </div>
      <div class="svg-box" id="pcr-map-svg"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Orderable PCR Primers (Color-Segmented) &amp; Verification Gates" data-ja="発注用PCRプライマー（部位別色分け）＆ 品質ゲート">Orderable PCR Primers (Color-Segmented) &amp; Verification Gates</div>
        <button class="btn add sm" onclick="addTabPairToCart('pcr')" data-en="+ Add Pair to Cart" data-ja="+ ペアをカートに追加">+ Add Pair to Cart</button>
      </div>
      <div id="pcr-cards"></div>
      <div id="pcr-gates" class="gates-grid"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="PCR Cycling Program &amp; Reaction Mix (clonebench.pcr)" data-ja="PCR サーマルサイクラープログラム ＆ 反応液組成">PCR Cycling Program &amp; Reaction Mix (clonebench.pcr)</div>
      </div>
      <div id="pcr-plan-box" class="two-col"></div>
      <div id="pcr-notes" style="margin-top:10px;font-size:12.5px;color:#475569"></div>
    </div>
  </div>

  <!-- ==================== TAB 2: TAG & FUSION PRIMERS ==================== -->
  <div id="p-tag" style="display:none">
    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Coding Sequence (CDS, 5' → 3') for Tag / Fusion Design" data-ja="タグ・融合付加対象 CDS 配列 (5' → 3')">Coding Sequence (CDS, 5' → 3') for Tag / Fusion Design</div>
        <label class="btn lt sm"><span data-en="📂 Load FASTA / .dna" data-ja="📂 FASTA / .dna 読込">📂 Load FASTA / .dna</span><input type="file" accept=".fa,.fasta,.fna,.txt,.dna" style="display:none" onchange="loadSeqInto(this,'tag-cds-in')"></label>
      </div>
      <textarea id="tag-cds-in">__CDS_RAW__</textarea>
      <div class="row" style="margin-bottom:8px">
        <div class="seg-btn-grp" id="tag-pos-grp">
          <button type="button" id="tag-pos-N" onclick="setTagPos('N')" data-en="N-Terminus" data-ja="N末端付加">N-Terminus</button>
          <button type="button" id="tag-pos-C" class="act" onclick="setTagPos('C')" data-en="C-Terminus" data-ja="C末端付加">C-Terminus</button>
        </div>
        <label style="font-size:12.5px"><span data-en="Tag Preset:" data-ja="タグ選択:">Tag Preset:</span>
          <select id="tag-preset" onchange="toggleTagCustom()"></select>
        </label>
        <label id="tag-custom-wrap" style="font-size:12.5px;display:none"><span data-en="Custom AA:" data-ja="カスタムAA:">Custom AA:</span>
          <input type="text" id="tag-custom-aa" placeholder="e.g. HHHHHH" style="width:140px">
        </label>
        <label style="font-size:12.5px"><span data-en="Linker:" data-ja="リンカー:">Linker:</span>
          <select id="tag-linker"></select>
        </label>
        <label style="font-size:12.5px"><span data-en="Protease Cleavage:" data-ja="プロテアーゼ切断部位:">Protease Cleavage:</span>
          <select id="tag-cleave"></select>
        </label>
      </div>

      <div class="row" style="margin-bottom:8px">
        <label style="font-size:12.5px"><span data-en="Strategy:" data-ja="導入法:">Strategy:</span>
          <select id="tag-strat" onchange="toggleTagStrategy()">
            <option value="pcr_overhang">pcr_overhang (PCR Tail + Vector Arms)</option>
            <option value="aroundhorn_plasmid">aroundhorn_plasmid (Whole-Plasmid Split-Tail)</option>
          </select>
        </label>
        <label style="font-size:12.5px"><span data-en="Stop Codon:" data-ja="終止コドン:">Stop Codon:</span>
          <select id="tag-stop">
            <option value="TAA">TAA</option>
            <option value="TAG">TAG</option>
            <option value="TGA">TGA</option>
          </select>
        </label>
        <label style="font-size:12.5px"><span data-en="Target Tm (°C):" data-ja="目標 Tm (°C):">Target Tm (°C):</span> <input type="number" id="tag-tm" value="60" min="48" max="75" step="0.5" style="width:68px"></label>
        <button class="btn pri" onclick="runTag()" data-en="▶ Design Tag &amp; Fusion Primers" data-ja="▶ タグ・融合プライマー設計">▶ Design Tag &amp; Fusion Primers</button>
      </div>

      <div id="tag-arm-opts" style="padding:10px;background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;margin-bottom:8px">
        <div class="two-col">
          <div>
            <div class="lbl" data-en="Optional Vector Upstream End (for Gibson/In-Fusion arm)" data-ja="任意: ベクター上流配列 (相同アーム用)">Optional Vector Upstream End (for Gibson/In-Fusion arm)</div>
            <input type="text" id="tag-vup" value="__VEC_RAW__" style="width:100%">
          </div>
          <div>
            <div class="lbl" data-en="Optional Vector Downstream End (for Gibson/In-Fusion arm)" data-ja="任意: ベクター下流配列 (相同アーム用)">Optional Vector Downstream End (for Gibson/In-Fusion arm)</div>
            <input type="text" id="tag-vdn" value="__VEC_RAW__" style="width:100%">
          </div>
        </div>
        <div class="row" style="margin-top:8px">
          <label style="font-size:12.5px"><span data-en="Vector Arm (bp):" data-ja="ベクターアーム (bp):">Vector Arm (bp):</span> <input type="number" id="tag-arm" value="15" min="1" max="40" style="width:64px"></label>
        </div>
      </div>

      <div id="tag-gate"></div>
      <div id="tag-mw-cards" class="grid"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Fusion Construct Schematic (ORF, Linker, Protease Cleavage &amp; Tag)" data-ja="融合コンストラクト構造図（ORF・リンカー・切断部位・タグ）">Fusion Construct Schematic (ORF, Linker, Protease Cleavage &amp; Tag)</div>
        <button class="btn lt sm" onclick="downloadSvg('tag-svg','clonebench_tag_construct.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
      </div>
      <div class="svg-box" id="tag-svg"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Color-Segmented Tag Primers &amp; 6-Gate Verification" data-ja="領域別色分けタグプライマー ＆ 6項目検証ゲート">Color-Segmented Tag Primers &amp; 6-Gate Verification</div>
        <button class="btn add sm" onclick="addTabPairToCart('tag')" data-en="+ Add Pair to Cart" data-ja="+ ペアをカートに追加">+ Add Pair to Cart</button>
      </div>
      <div id="tag-cards"></div>
      <div id="tag-gates" class="gates-grid"></div>
      <details style="margin-top:10px">
        <summary data-en="Fusion CDS &amp; Translated Protein Sequence" data-ja="融合 CDS 配列 ＆ 翻訳アミノ酸配列">Fusion CDS &amp; Translated Protein Sequence</summary>
        <pre id="tag-seq-out"></pre>
      </details>
    </div>
  </div>

  <!-- ==================== TAB 3: SANGER SEQUENCING PLANNER ==================== -->
  <div id="p-seqplan" style="display:none">
    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Target Plasmid or Construct Sequence for Sanger Sequencing" data-ja="Sanger シーケンス計画対象プラスミド・コンストラクト配列">Target Plasmid or Construct Sequence for Sanger Sequencing</div>
        <div class="row">
          <button class="btn lt sm" onclick="loadSeqPlanDemo()" data-en="Load Demo 3-Frag Plasmid" data-ja="3断片デモプラスミド読込">Load Demo 3-Frag Plasmid</button>
          <label class="btn lt sm"><span data-en="📂 Load FASTA / .dna" data-ja="📂 FASTA / .dna 読込">📂 Load FASTA / .dna</span><input type="file" accept=".fa,.fasta,.fna,.txt,.dna" style="display:none" onchange="loadSeqInto(this,'seqplan-in')"></label>
        </div>
      </div>
      <textarea id="seqplan-in"></textarea>
      <div class="row" style="margin-bottom:8px">
        <label style="font-size:12.5px"><span data-en="Topology:" data-ja="形状:">Topology:</span>
          <select id="seqplan-topo">
            <option value="circular">circular</option>
            <option value="linear">linear</option>
          </select>
        </label>
        <label style="font-size:12.5px"><span data-en="Coverage Mode:" data-ja="計画モード:">Coverage Mode:</span>
          <select id="seqplan-mode" onchange="toggleSeqPlanMode()">
            <option value="full">Full-Length Bidirectional</option>
            <option value="target">Target-Site Golden Window</option>
          </select>
        </label>
        <label id="seqplan-tpos-wrap" style="font-size:12.5px;display:none"><span data-en="Target Pos (bp):" data-ja="標的塩基位置 (bp):">Target Pos (bp):</span>
          <input type="number" id="seqplan-tpos" value="500" min="1" style="width:82px">
        </label>
        <label style="font-size:12.5px"><span data-en="Region (bp):" data-ja="対象範囲 (bp):">Region (bp):</span>
          <input type="number" id="seqplan-rstart" value="1" min="1" style="width:72px"> – <input type="number" id="seqplan-rend" placeholder="end" min="1" style="width:78px">
        </label>
        <label style="font-size:12.5px;display:inline-flex;align-items:center;gap:4px"><input type="checkbox" id="seqplan-bidir" checked> <span data-en="Bidirectional" data-ja="両鎖カバー">Bidirectional</span></label>
      </div>
      <div class="row">
        <label style="font-size:12.5px"><span data-en="Read Len (bp):" data-ja="リード長:">Read Len (bp):</span> <input type="number" id="seqplan-readlen" value="750" min="300" max="1100" style="width:68px"></label>
        <label style="font-size:12.5px"><span data-en="Blind Zone (bp):" data-ja="ブラインド領域:">Blind Zone (bp):</span> <input type="number" id="seqplan-blind" value="50" min="15" max="150" style="width:62px"></label>
        <label style="font-size:12.5px"><span data-en="Walking Step (bp):" data-ja="ステップ長:">Walking Step (bp):</span> <input type="number" id="seqplan-step" value="600" min="200" max="900" style="width:68px"></label>
        <label style="font-size:12.5px"><span data-en="Plasmid Conc (ng/µL):" data-ja="プラスミド濃度 (ng/µL):">Plasmid Conc (ng/µL):</span> <input type="number" id="seqplan-conc" value="100" min="1" max="5000" step="5" style="width:78px"></label>
        <button class="btn pri" onclick="runSeqPlan()" data-en="▶ Plan Sanger Sequencing" data-ja="▶ シーケンス計画作成">▶ Plan Sanger Sequencing</button>
      </div>
      <div id="seqplan-gate"></div>
      <div id="seqplan-stats" class="grid"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Sanger Coverage Map (50 bp Dye-Blob Blind Zone vs Q40 Reliable Read Window)" data-ja="Sanger カバレッジマップ（50 bp 読取不可領域 vs Q40 高信頼リード領域）">Sanger Coverage Map (50 bp Dye-Blob Blind Zone vs Q40 Reliable Read Window)</div>
        <button class="btn lt sm" onclick="downloadSvg('seqplan-svg','clonebench_sanger_coverage.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
      </div>
      <div class="svg-box" id="seqplan-svg"></div>
    </div>

    <div class="two-col">
      <div class="panel" style="margin-bottom:0">
        <div class="sec-hdr">
          <div class="sec-title" data-en="Eurofins Japan 21 µL Value Read Premix Tube Prep" data-ja="Eurofins Japan Value Read プレミックス (21 µL) 調製レシピ">Eurofins Japan 21 µL Value Read Premix Tube Prep</div>
        </div>
        <div id="seqplan-eurofins"></div>
      </div>
      <div class="panel" style="margin-bottom:0">
        <div class="sec-hdr">
          <div class="sec-title" data-en="Universal Primer Hits &amp; Coverage Notes" data-ja="ユニバーサルプライマー検出・計画ノート">Universal Primer Hits &amp; Coverage Notes</div>
        </div>
        <div id="seqplan-notes"></div>
      </div>
    </div>

    <div class="panel" style="margin-top:14px">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Selected Sequencing Primers (Universal + Custom Walking)" data-ja="選定シーケンスプライマー一覧（ユニバーサル ＋ カスタムウォーキング）">Selected Sequencing Primers (Universal + Custom Walking)</div>
        <div class="row">
          <button class="btn add sm" onclick="addSeqPlanToCart(true)" data-en="+ Add Custom Primers Only" data-ja="+ カスタムのみカート追加">+ Add Custom Primers Only</button>
          <button class="btn add sm" onclick="addSeqPlanToCart(false)" data-en="+ Add All Selected to Cart" data-ja="+ 全てカート追加">+ Add All Selected to Cart</button>
        </div>
      </div>
      <div id="seqplan-table"></div>
    </div>
  </div>

  <!-- ==================== TAB 4: SDM MUTAGENESIS ==================== -->
  <div id="p-sdm" style="display:none">
    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="In-frame Coding Sequence (CDS, 5' → 3')" data-ja="インフレーム CDS 配列 (5' → 3')">In-frame Coding Sequence (CDS, 5' → 3')</div>
        <label class="btn lt sm"><span data-en="📂 Load FASTA / .dna" data-ja="📂 FASTA / .dna 読込">📂 Load FASTA / .dna</span><input type="file" accept=".fa,.fasta,.fna,.txt,.dna" style="display:none" onchange="loadSeqInto(this,'cds-in')"></label>
      </div>
      <textarea id="cds-in">__CDS_RAW__</textarea>
      <div class="row">
        <label style="font-size:12.5px"><span data-en="Residue #:" data-ja="残基番号:">Residue #:</span> <input type="number" id="res-in" value="34" style="width:74px"></label>
        <label style="font-size:12.5px"><span data-en="Target AA:" data-ja="置換後AA:">Target AA:</span> <input type="text" id="aa-in" value="A" maxlength="1" style="width:50px"></label>
        <label style="font-size:12.5px"><span data-en="Method:" data-ja="設計法:">Method:</span>
          <select id="meth-in">
            <option value="partial_overlap">partial_overlap (Zheng/Liu)</option>
            <option value="quikchange">quikchange</option>
            <option value="aroundhorn">aroundhorn (inverse PCR)</option>
          </select>
        </label>
        <label style="font-size:12.5px"><span data-en="Codon (opt):" data-ja="コドン指定:">Codon (opt):</span> <input type="text" id="codon-in" placeholder="auto" maxlength="3" style="width:66px"></label>
        <button class="btn pri" onclick="runSdm()" data-en="▶ Design SDM Primers" data-ja="▶ プライマー設計・可視化">▶ Design SDM Primers</button>
      </div>
      <details style="margin-top:8px">
        <summary data-en="Optional: Whole-Plasmid Off-Target Context (FASTA / DNA)" data-ja="任意: オフターゲット検索用プラスミド全長配列">Optional: Whole-Plasmid Off-Target Context (FASTA / DNA)</summary>
        <textarea id="ctx-in" placeholder="Paste full plasmid sequence here to scan primer 3' arms across the whole plasmid..." style="margin-top:6px;height:62px"></textarea>
      </details>
      <div id="sdm-gate"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Full-Length CDS Map, GC% Profile, Repeats &amp; Primer Binding" data-ja="CDS全体マップ・GC%分布・反復配列・プライマー結合位置">Full-Length CDS Map, GC% Profile, Repeats &amp; Primer Binding</div>
        <div class="chip-bar">
          <span class="chip on" onclick="toggleSdmLayer('gc',this)" data-en="GC%" data-ja="GC%">GC%</span>
          <span class="chip on" onclick="toggleSdmLayer('rep',this)" data-en="Repeats" data-ja="反復配列">Repeats</span>
          <span class="chip on" onclick="toggleSdmLayer('pri',this)" data-en="Primers &amp; Overlap" data-ja="プライマー・重複">Primers &amp; Overlap</span>
          <button class="btn lt sm" onclick="downloadSvg('sdm-cds-svg','clonebench_cds_map.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
        </div>
      </div>
      <div class="svg-box" id="sdm-cds-svg"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Base-Level dsDNA Overlap &amp; Primer Alignment" data-ja="塩基レベル重複領域（オーバーラップ）・プライマー整列図">Base-Level dsDNA Overlap &amp; Primer Alignment</div>
        <button class="btn lt sm" onclick="downloadSvg('sdm-aln-svg','clonebench_sdm_alignment.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
      </div>
      <div class="svg-box" id="sdm-aln-svg"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Orderable Primers, 7-Gate Verification &amp; Tm Balance" data-ja="発注用プライマー・7項目品質ゲート・Tmバランス">Orderable Primers, 7-Gate Verification &amp; Tm Balance</div>
        <button class="btn add sm" onclick="addTabPairToCart('sdm')" data-en="+ Add Pair to Cart" data-ja="+ ペアをカートに追加">+ Add Pair to Cart</button>
      </div>
      <div id="sdm-cards"></div>
      <div id="sdm-tm-bars" style="margin-top:10px"></div>
      <div id="sdm-gates" class="gates-grid"></div>
      <div style="margin-top:14px;border-top:1px solid #e2e8f0;padding-top:12px">
        <div class="sec-hdr">
          <div class="sec-title" data-en="Whole-Plasmid DpnI Cycling Program (clonebench.pcr)" data-ja="全プラスミド増幅・DpnI処理 PCR プログラム (clonebench.pcr)">Whole-Plasmid DpnI Cycling Program (clonebench.pcr)</div>
          <div class="row">
            <label style="font-size:12px"><span data-en="Polymerase:" data-ja="酵素:">Polymerase:</span> <select id="sdm-enz" onchange="updateSdmPcrProgram()"></select></label>
            <label style="font-size:12px"><span data-en="Plasmid (bp):" data-ja="全長 (bp):">Plasmid (bp):</span> <input type="number" id="sdm-bp" value="5000" min="500" max="25000" style="width:76px" onchange="updateSdmPcrProgram()"></label>
            <label style="font-size:12px"><span data-en="Vol (µL):" data-ja="液量:">Vol (µL):</span> <input type="number" id="sdm-vol" value="25" min="10" max="100" style="width:60px" onchange="updateSdmPcrProgram()"></label>
          </div>
        </div>
        <div id="sdm-pcr-plan" class="two-col"></div>
      </div>
      <details style="margin-top:10px">
        <summary data-en="Raw CLI Audit Output" data-ja="CLI 詳細テキスト出力">Raw CLI Audit Output</summary>
        <pre id="sdm-out"></pre>
      </details>
    </div>
  </div>

  <!-- ==================== TAB 5: GIBSON / IN-FUSION ASSEMBLY ==================== -->
  <div id="p-asm" style="display:none">
    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Linearised Vector &amp; Multi-Fragment Inserts" data-ja="直鎖化ベクター＆複数インサート断片">Linearised Vector &amp; Multi-Fragment Inserts</div>
        <div class="row">
          <button class="btn lt sm" onclick="loadAsmDemo(2)" data-en="Load 2-Frag Demo" data-ja="2断片デモ読込">Load 2-Frag Demo</button>
          <button class="btn lt sm" onclick="loadAsmDemo(3)" data-en="Load 3-Frag Demo (with Repeats &amp; ORFs)" data-ja="3断片デモ読込（反復・ORF付）">Load 3-Frag Demo (with Repeats &amp; ORFs)</button>
        </div>
      </div>
      <div class="sec-hdr" style="margin-bottom:4px">
        <span style="font-size:12px;font-weight:700;color:#475569" data-en="Vector Sequence (Reference 0 bp):" data-ja="ベクター配列 (基準 0 bp):">Vector Sequence (Reference 0 bp):</span>
        <label class="btn lt sm"><span data-en="📂 Load File" data-ja="📂 ファイル読込">📂 Load File</span><input type="file" accept=".fa,.fasta,.fna,.txt,.dna" style="display:none" onchange="loadSeqInto(this,'vec-in')"></label>
      </div>
      <textarea id="vec-in">__VEC_RAW__</textarea>
      <div id="inserts-wrap"></div>
      <div class="row" style="margin-top:6px">
        <button class="btn lt sm" onclick="addInsertBox('')" data-en="+ Add Insert" data-ja="+ インサート追加">+ Add Insert</button>
        <label style="font-size:12.5px"><span data-en="Topology:" data-ja="形状:">Topology:</span>
          <select id="asm-topo">
            <option value="circular">circular</option>
            <option value="linear">linear</option>
          </select>
        </label>
        <label style="font-size:12.5px"><span data-en="Min Overlap (bp):" data-ja="最小重複 (bp):">Min Overlap (bp):</span> <input type="number" id="asm-min" value="15" min="5" max="60" style="width:66px"></label>
        <button class="btn pri" onclick="runAsm()" data-en="▶ Predict Assembly &amp; Build Map" data-ja="▶ アセンブリ検証・全体図作成">▶ Predict Assembly &amp; Build Map</button>
        <button class="btn lt" onclick="downloadAsmFasta()" data-en="⬇ FASTA" data-ja="⬇ FASTA">⬇ FASTA</button>
        <button class="btn lt" onclick="sendAsmToSeqPlan()" data-en="Plan Sanger Sequencing →" data-ja="シーケンス計画へ送る →">Plan Sanger Sequencing →</button>
      </div>
      <div id="asm-gate"></div>
      <div id="asm-stats" class="grid"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Overall Plasmid / Construct Map (Click Any Overlap Junction to Inspect)" data-ja="プラスミド全体マップ（接合部クリックで詳細へ移動）">Overall Plasmid / Construct Map (Click Any Overlap Junction to Inspect)</div>
        <div class="chip-bar" id="asm-layers">
          <span class="chip on" onclick="toggleLayer('asm','ov',this)" data-en="Overlaps" data-ja="重複接合部">Overlaps</span>
          <span class="chip on" onclick="toggleLayer('asm','rep',this)" data-en="Repeats" data-ja="反復配列">Repeats</span>
          <span class="chip on" onclick="toggleLayer('asm','orf',this)" data-en="ORFs" data-ja="ORF">ORFs</span>
          <span class="chip on" onclick="toggleLayer('asm','res',this)" data-en="Restriction Sites" data-ja="制限酵素">Restriction Sites</span>
          <span class="chip on" onclick="toggleLayer('asm','gc',this)" data-en="GC%" data-ja="GC%">GC%</span>
          <button class="btn lt sm" onclick="downloadSvg('asm-map-svg','clonebench_assembly_map.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
        </div>
      </div>
      <div class="svg-box" id="asm-map-svg"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Junction-by-Junction Overlap Alignment (Double-Stranded Zoom)" data-ja="接合部ごとの重複領域（オーバーラップ）塩基配列ズーム">Junction-by-Junction Overlap Alignment (Double-Stranded Zoom)</div>
      </div>
      <div id="asm-juncs"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Internal Repeat Audit (≥ 12 bp) &amp; Tube Molar Stoichiometry" data-ja="内部反復配列チェック (12 bp以上) ＆ モル比混合計算">Internal Repeat Audit (≥ 12 bp) &amp; Tube Molar Stoichiometry</div>
      </div>
      <div id="asm-repeats"></div>
      <div style="margin-top:14px;border-top:1px solid #e2e8f0;padding-top:12px">
        <div class="row" style="margin-bottom:8px">
          <strong style="font-size:12.5px" data-en="Tube DNA Stoichiometry Mix:" data-ja="アセンブリ反応液 DNA 混合量:">Tube DNA Stoichiometry Mix:</strong>
          <label style="font-size:12px"><span data-en="Combined DNA (ng):" data-ja="合計DNA (ng):">Combined DNA (ng):</span> <input type="number" id="mix-ng" value="150" min="10" max="2000" style="width:74px" onchange="updateStoich()"></label>
          <label style="font-size:12px"><span data-en="Insert:Vector Ratio:" data-ja="インサート比:">Insert:Vector Ratio:</span> <input type="number" id="mix-rat" value="2" min="0.5" max="10" step="0.5" style="width:62px" onchange="updateStoich()"></label>
        </div>
        <div id="asm-stoich"></div>
      </div>
      <details style="margin-top:12px">
        <summary data-en="Predicted Assembled Sequence (5' → 3')" data-ja="予測アセンブリ完了配列 (5' → 3')">Predicted Assembled Sequence (5' → 3')</summary>
        <pre id="asm-out"></pre>
      </details>
    </div>
  </div>

  <!-- ==================== TAB 6: PLASMID / SNAPGENE (.dna) MAP ==================== -->
  <div id="p-plasmid" style="display:none">
    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Plasmid / SnapGene (.dna) &amp; Sequence Repeat Mapper" data-ja="プラスミド / SnapGene (.dna) マップ・反復配列アナライザー">Plasmid / SnapGene (.dna) &amp; Sequence Repeat Mapper</div>
        <button class="btn lt sm" onclick="loadPlasmidDemo()" data-en="Load Demo Assembled Plasmid" data-ja="デモプラスミド読込">Load Demo Assembled Plasmid</button>
      </div>
      <div class="dropzone" id="dna-drop" onclick="document.getElementById('dna-file').click()" data-en="Drop a SnapGene .dna or .fasta file here, or click to select (parsed 100% locally in WASM)" data-ja="SnapGene .dna または .fasta ファイルをここにドロップ／クリックして読込（ブラウザ内WASM処理）">Drop a SnapGene .dna or .fasta file here, or click to select (parsed 100% locally in WASM)</div>
      <input type="file" id="dna-file" accept=".dna,.fa,.fasta,.fna,.txt" style="display:none" onchange="handlePlasmidFile(this.files[0])">
      <textarea id="map-seq-in" placeholder="Or paste raw DNA / FASTA sequence here..."></textarea>
      <div class="row">
        <label style="font-size:12.5px"><span data-en="Topology:" data-ja="形状:">Topology:</span>
          <select id="map-topo">
            <option value="circular">circular</option>
            <option value="linear">linear</option>
          </select>
        </label>
        <button class="btn pri" onclick="runPlasmidMap()" data-en="▶ Analyze &amp; Render Plasmid Map" data-ja="▶ プラスミド解析・マップ描画">▶ Analyze &amp; Render Plasmid Map</button>
        <button class="btn lt" onclick="sendPlasmidToSeqPlan()" data-en="Plan Sanger Sequencing on This Plasmid →" data-ja="このプラスミドでSanger計画を作成 →">Plan Sanger Sequencing on This Plasmid →</button>
      </div>
      <div id="map-stats" class="grid"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Overall Plasmid Map (Features, Primers, Repeats, ORFs &amp; Unique Sites)" data-ja="プラスミド全体マップ（特徴領域・プライマー・反復配列・ORF・制限酵素サイト）">Overall Plasmid Map (Features, Primers, Repeats, ORFs &amp; Unique Sites)</div>
        <div class="chip-bar" id="map-layers">
          <span class="chip on" onclick="toggleLayer('map','feat',this)" data-en="Features" data-ja="特徴領域">Features</span>
          <span class="chip on" onclick="toggleLayer('map','pri',this)" data-en="Primers" data-ja="プライマー">Primers</span>
          <span class="chip on" onclick="toggleLayer('map','rep',this)" data-en="Repeats" data-ja="反復配列">Repeats</span>
          <span class="chip on" onclick="toggleLayer('map','orf',this)" data-en="ORFs" data-ja="ORF">ORFs</span>
          <span class="chip on" onclick="toggleLayer('map','res',this)" data-en="Restriction Sites" data-ja="制限酵素">Restriction Sites</span>
          <span class="chip on" onclick="toggleLayer('map','gc',this)" data-en="GC%" data-ja="GC%">GC%</span>
          <button class="btn lt sm" onclick="downloadSvg('map-main-svg','clonebench_plasmid_map.svg')" data-en="⬇ SVG" data-ja="⬇ SVG">⬇ SVG</button>
        </div>
      </div>
      <div class="svg-box" id="map-main-svg"></div>
    </div>

    <div class="panel">
      <div class="sec-hdr">
        <div class="sec-title" data-en="Detailed Inspector (Repeats, ORFs, Restriction Sites, Features &amp; Primers)" data-ja="詳細インスペクタ（反復配列・ORF・制限酵素サイト・特徴領域・プライマー）">Detailed Inspector (Repeats, ORFs, Restriction Sites, Features &amp; Primers)</div>
      </div>
      <div id="map-tables"></div>
    </div>
  </div>
</div>

<script>
const VFS = __VFS_JSON__;
let STATE = __INIT_JSON__;
let TAB = 'pcr', LANG = 'en', pyReady = null, TAG_POS = 'C';
const ALL_TABS = ['pcr','tag','seqplan','sdm','asm','plasmid'];
const LAYERS = {
  pcr: {gc: true, rep: true, pri: true, cuts: true},
  sdm: {gc: true, rep: true, pri: true},
  asm: {ov: true, rep: true, orf: true, res: true, gc: true},
  map: {feat: true, pri: true, rep: true, orf: true, res: true, gc: true}
};

function esc(s){ return String(s==null?'':s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;'); }
function escJs(s){ return String(s==null?'':s).replace(/\\/g,'\\\\').replace(/'/g,"\\'").replace(/\r?\n/g,' '); }
function tr(en, ja){ return LANG==='ja' ? ja : en; }
function svgTextWidth(t){
  return Array.from(String(t||'')).reduce((a,c)=>a+(/[^\x00-\x7f]/.test(c)?10.5:6.5), 0);
}
function renderSvgLegend(items, startX, y, gap=16){
  let lx = startX, out = '';
  items.forEach(([c,t])=>{
    out += `<rect x="${lx.toFixed(1)}" y="${y-8}" width="10" height="10" rx="2" fill="${c}"/><text x="${(lx+14).toFixed(1)}" y="${y}" font-size="9.5" fill="#334155">${esc(t)}</text>`;
    lx += 14 + svgTextWidth(t) + gap;
  });
  return out;
}
function tipShow(e, txt){ const t=document.getElementById('tip'); t.textContent=txt; t.style.display='block'; t.style.left=Math.min(window.innerWidth-370,e.clientX+12)+'px'; t.style.top=(e.clientY+14)+'px'; }
function tipHide(){ document.getElementById('tip').style.display='none'; }

function setLang(l){
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{ el.textContent = el.getAttribute('data-'+l); });
  renderAll();
  renderCart();
}
function sw(t){
  if(t==='map') t = 'plasmid';
  TAB = t;
  ALL_TABS.forEach(k=>{
    document.getElementById('t-'+k).classList.toggle('act', t===k);
    document.getElementById('p-'+k).style.display = t===k ? 'block' : 'none';
  });
}
function toggleSdmLayer(k, el){ LAYERS.sdm[k] = !LAYERS.sdm[k]; el.classList.toggle('on', LAYERS.sdm[k]); renderSdm(); }
function toggleLayer(scope, k, el){
  LAYERS[scope][k] = !LAYERS[scope][k];
  el.classList.toggle('on', LAYERS[scope][k]);
  if(scope==='pcr') renderPcr();
  else if(scope==='asm') renderAsm();
  else renderPlasmidMap();
}

function downloadSvg(boxId, filename){
  const svg = document.querySelector('#'+boxId+' svg');
  if(!svg) return;
  const blob = new Blob([svg.outerHTML], {type:'image/svg+xml;charset=utf-8'});
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = filename; a.click();
}
function copyText(txt, btn){
  navigator.clipboard.writeText(txt).then(()=>{
    if(btn){ const old = btn.textContent; btn.textContent = tr('✓ Copied','✓ コピー済'); setTimeout(()=>{ btn.textContent = old; }, 1200); }
  }).catch(()=>{});
}

function parseFastaText(txt){
  const lines = txt.split(/\r?\n/).filter(l=>!l.trim().startsWith('>'));
  return lines.join('').replace(/[^ACGTUacgtu]/g,'').toUpperCase().replace(/U/g,'T');
}
async function loadSeqInto(input, targetId){
  const f = input.files && input.files[0]; if(!f) return;
  if(f.name.toLowerCase().endsWith('.dna')){
    const py = await ensurePy();
    py.globals.set('_dna_bytes', new Uint8Array(await f.arrayBuffer()));
    const s = await py.runPythonAsync("import tempfile, os; from clonebench import snapgene\np=tempfile.mktemp('.dna')\nopen(p,'wb').write(bytes(_dna_bytes))\nr=snapgene.parse(p); os.remove(p); r.get('sequence') or ''");
    document.getElementById(targetId).value = s;
  } else {
    document.getElementById(targetId).value = parseFastaText(await f.text());
  }
}
async function loadSeqIntoEl(input, el){
  const f = input.files && input.files[0]; if(!f) return;
  el.value = parseFastaText(await f.text());
}

/* ==================== UNIFIED OLIGO ORDER CART ==================== */
let CART = [];
function loadCart(){
  try{
    const raw = localStorage.getItem('clonebench_oligo_cart_v1');
    if(raw) CART = JSON.parse(raw) || [];
  }catch(e){ CART = []; }
  updateCartBadge();
}
function saveCart(){
  try{ localStorage.setItem('clonebench_oligo_cart_v1', JSON.stringify(CART)); }catch(e){}
  updateCartBadge();
}
function updateCartBadge(){
  const el = document.getElementById('cart-cnt');
  if(el) el.textContent = String(CART.length);
}
function calcGc(s){
  const c = String(s||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(!c.length) return 0;
  let gc = 0; for(const ch of c) if(ch==='G'||ch==='C') gc++;
  return Math.round((gc / c.length) * 1000) / 10;
}
function defaultScale(len){
  return len > 60 ? 'PAGE >60 nt' : 'Desalt 25 nmol';
}
function addToCart(name, seq, tm, source, btn){
  const cleanSeq = String(seq||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(!cleanSeq) return;
  const item = {
    id: Date.now() + '_' + Math.random().toString(36).slice(2,7),
    name: String(name||'primer').slice(0,48),
    seq: cleanSeq,
    len: cleanSeq.length,
    tm: tm != null && tm !== '' ? String(tm) : '—',
    gc: calcGc(cleanSeq),
    scale: defaultScale(cleanSeq.length),
    source: String(source||'clonebench')
  };
  CART.push(item);
  saveCart();
  renderCart();
  if(btn){
    const old = btn.textContent;
    btn.textContent = tr('✓ Added','✓ 追加済');
    setTimeout(()=>{ btn.textContent = old; }, 1100);
  }
}
function removeFromCart(idx){
  CART.splice(idx, 1);
  saveCart();
  renderCart();
}
function clearCart(){
  CART = [];
  saveCart();
  renderCart();
}
function toggleCartScale(idx){
  if(!CART[idx]) return;
  CART[idx].scale = CART[idx].scale.startsWith('PAGE') ? 'Desalt 25 nmol' : 'PAGE >60 nt';
  saveCart();
  renderCart();
}
function openCart(){ renderCart(); document.getElementById('cart-modal').classList.add('open'); }
function closeCart(){ document.getElementById('cart-modal').classList.remove('open'); }

function renderCart(){
  const box = document.getElementById('cart-body');
  if(!box) return;
  if(!CART.length){
    box.innerHTML = `<div class="panel" style="text-align:center;color:#64748b;padding:32px">${tr('Your oligo cart is empty. Click "+ Add to Cart" on any primer card or table row.','発注カートは空です。各タブの「+ カートに追加」ボタンから追加してください。')}</div>`;
    return;
  }
  const pageCount = CART.filter(x=>x.scale.startsWith('PAGE')).length;
  box.innerHTML = `
    <div style="font-size:12px;color:#475569;margin-bottom:8px">${tr(`${CART.length} oligo(s) queued · ${pageCount} PAGE (>60 nt) · ${CART.length-pageCount} Desalt 25 nmol`,`合計 ${CART.length} 本 · PAGE精製 (>60 nt): ${pageCount} 本 · Desalt: ${CART.length-pageCount} 本`)}</div>
    <table>
      <thead><tr><th>${tr('Name','名称')}</th><th>${tr("Sequence (5'→3')",'配列 (5\'→3\')')}</th><th>nt</th><th>Tm</th><th>GC%</th><th>${tr('Scale / Purif','精製・スケール')}</th><th>${tr('Source','設計元')}</th><th></th></tr></thead>
      <tbody>
        ${CART.map((o,i)=>`<tr>
          <td><input type="text" value="${esc(o.name)}" onchange="CART[${i}].name=this.value;saveCart()" style="width:185px;padding:4px 6px;font-size:11.5px"></td>
          <td style="font-family:monospace;font-size:11.5px;word-break:break-all;max-width:220px">${esc(o.seq)}</td>
          <td style="font-family:monospace">${o.len}</td>
          <td style="font-family:monospace">${esc(o.tm)}°C</td>
          <td style="font-family:monospace">${o.gc}%</td>
          <td><button class="btn lt sm" onclick="toggleCartScale(${i})" title="Click to toggle"><span class="badge ${o.scale.startsWith('PAGE')?'page':'desalt'}">${esc(o.scale)}</span></button></td>
          <td style="font-size:11px;color:#64748b">${esc(o.source)}</td>
          <td><button class="btn lt sm" onclick="removeFromCart(${i})">✕</button></td>
        </tr>`).join('')}
      </tbody>
    </table>`;
}

function downloadCartCsv(){
  if(!CART.length) return;
  const hdr = 'Name,Sequence_5to3,Length_nt,Tm_C,GC_pct,Scale_Purification,Source\n';
  const rows = CART.map(o=>`"${String(o.name).replace(/"/g,'""')}",${o.seq},${o.len},${o.tm},${o.gc},"${o.scale}","${String(o.source).replace(/"/g,'""')}"`).join('\n');
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([hdr + rows + '\n'], {type:'text/csv;charset=utf-8'}));
  a.download = 'clonebench_oligo_order.csv'; a.click();
}
function cartTsvText(){
  const hdr = 'Name\tSequence\tLength_nt\tTm_C\tGC_pct\tScale\tPurification\tSource\n';
  const rows = CART.map(o=>{
    const pur = o.scale.startsWith('PAGE') ? 'PAGE' : 'Desalt';
    const scl = o.scale.startsWith('PAGE') ? '50 nmol' : '25 nmol';
    return `${o.name}\t${o.seq}\t${o.len}\t${o.tm}\t${o.gc}\t${scl}\t${pur}\t${o.source}`;
  }).join('\n');
  return hdr + rows + '\n';
}
function downloadCartTsv(){
  if(!CART.length) return;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([cartTsvText()], {type:'text/tab-separated-values;charset=utf-8'}));
  a.download = 'clonebench_eurofins_idt_bulk.tsv'; a.click();
}
function copyCartBulk(btn){
  if(!CART.length) return;
  const bulk = CART.map(o=>`${o.name}\t${o.seq}`).join('\n');
  copyText(bulk, btn);
}

function addTabPairToCart(tabName){
  if(tabName==='pcr' && STATE.pcr && STATE.pcr.details){
    const f = STATE.pcr.details.fwd, r = STATE.pcr.details.rev;
    if(f) addToCart(f.name || 'PCR_Fwd', f.seq, f.anneal_tm, `PCR (${STATE.pcr.mode})`);
    if(r) addToCart(r.name || 'PCR_Rev', r.seq, r.anneal_tm, `PCR (${STATE.pcr.mode})`);
  } else if(tabName==='tag' && STATE.tag && STATE.tag.primers){
    STATE.tag.primers.forEach(p=>addToCart(p[0], p[1], p[2], `Tag (${STATE.tag.tag_label||STATE.tag.position})`));
  } else if(tabName==='sdm' && STATE.sdm && STATE.sdm.primers){
    STATE.sdm.primers.forEach(p=>addToCart(p[0], p[1], p[2], `SDM (${STATE.sdm.method||'sdm'})`));
  }
}

/* ==================== METADATA SELECTS ==================== */
function refreshMetaSelects(){
  const m = STATE.meta || {};
  const reSites = m.re_sites || [];
  const reOpts = [`<option value="">${tr('(None)','(なし)')}</option>`].concat(
    reSites.map(r=>`<option value="${esc(r.name)}">${esc(r.name)} (${esc(r.site)})</option>`)
  ).join('');
  ['pcr-re-fwd','pcr-re-rev'].forEach((id, idx)=>{
    const sel = document.getElementById(id);
    if(!sel) return;
    const prev = sel.value || (idx===0 ? 'NdeI' : 'XhoI');
    sel.innerHTML = reOpts;
    if(Array.from(sel.options).some(o=>o.value===prev)) sel.value = prev;
  });

  const enzOpts = (m.enzymes || []).map(e=>`<option value="${esc(e.key)}">${esc(e.label)} (${e.ext_c}°C)</option>`).join('');
  ['pcr-enz','sdm-enz'].forEach(id=>{
    const sel = document.getElementById(id);
    if(!sel || !enzOpts) return;
    const prev = sel.value || 'kod_one';
    sel.innerHTML = enzOpts;
    if(Array.from(sel.options).some(o=>o.value===prev)) sel.value = prev;
  });

  const tagSel = document.getElementById('tag-preset');
  if(tagSel && (m.tag_presets||[]).length){
    const prev = tagSel.value;
    tagSel.innerHTML = m.tag_presets.map(t=>`<option value="${esc(t.key)}">${esc(t.label)}</option>`).join('');
    if(prev && Array.from(tagSel.options).some(o=>o.value===prev)) tagSel.value = prev;
    else if(Array.from(tagSel.options).some(o=>o.value==='his6')) tagSel.value = 'his6';
  }
  const lnkSel = document.getElementById('tag-linker');
  if(lnkSel && (m.linker_presets||[]).length){
    const prev = lnkSel.value;
    lnkSel.innerHTML = m.linker_presets.map(t=>`<option value="${esc(t.key)}">${esc(t.label)}</option>`).join('');
    if(prev && Array.from(lnkSel.options).some(o=>o.value===prev)) lnkSel.value = prev;
    else if(Array.from(lnkSel.options).some(o=>o.value==='gs')) lnkSel.value = 'gs';
  }
  const clvSel = document.getElementById('tag-cleave');
  if(clvSel && (m.cleavage_presets||[]).length){
    const prev = clvSel.value;
    clvSel.innerHTML = m.cleavage_presets.map(t=>`<option value="${esc(t.key)}">${esc(t.label)}</option>`).join('');
    if(prev && Array.from(clvSel.options).some(o=>o.value===prev)) clvSel.value = prev;
    else if(Array.from(clvSel.options).some(o=>o.value==='tev')) clvSel.value = 'tev';
  }
  toggleTagCustom();
}

/* ==================== TAB 1: PCR & CLONING RENDERING ==================== */
function togglePcrMode(){
  const m = document.getElementById('pcr-mode').value;
  document.getElementById('pcr-re-opts').style.display = m==='restriction' ? 'flex' : 'none';
  document.getElementById('pcr-inf-opts').style.display = m==='infusion' ? 'block' : 'none';
}

function renderPcrSvg(d){
  const v = d && d.viz;
  if(!v) return `<div style="padding:14px;color:#64748b;font-size:12.5px">${tr('Click "Design PCR Primers" to render template & amplicon map.','「PCRプライマー設計」をクリックするとマップが表示されます。')}</div>`;
  const n = Math.max(1, v.template_len || d.template_len || 1);
  const w = 960, h = 276, padL = 52, padR = 48, pw = w - padL - padR;
  const sx = bp => padL + (bp / n) * pw;
  const L = LAYERS.pcr;
  let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">`;
  svg += `<rect width="${w}" height="${h}" rx="10" fill="#ffffff"/>`;
  svg += `<text x="${padL}" y="24" font-size="12" font-weight="700" fill="#0f172a">${tr('Template &amp; Amplicon Map','鋳型・アンプリコンマップ')} · ${n} bp (${tr('Target','標的')} ${v.target_start}..${v.target_end} = ${d.target_len} bp · ${tr('Product','産物')} ${d.amplicon_len} bp)</text>`;

  if(L.gc && v.gc_profile && v.gc_profile.length >= 2){
    const gt = 40, gb = 76;
    svg += `<rect x="${padL}" y="${gt}" width="${pw}" height="${gb-gt}" fill="#f8fafc" stroke="#e2e8f0" rx="3"/>`;
    [60, 40].forEach(pct=>{
      const gy = gb - (pct/100)*(gb-gt);
      svg += `<line x1="${padL}" y1="${gy.toFixed(1)}" x2="${padL+pw}" y2="${gy.toFixed(1)}" stroke="#cbd5e1" stroke-dasharray="3,3" stroke-width="0.9"/>`;
      svg += `<text x="${padL-6}" y="${(gy+3).toFixed(1)}" text-anchor="end" font-size="8.5" fill="#64748b">${pct}%</text>`;
    });
    const pathD = v.gc_profile.map((p,i)=>(i===0?'M':'L')+sx(Math.min(n,Math.max(0,p[0]))).toFixed(1)+','+(gb-(p[1]/100)*(gb-gt)).toFixed(1)).join(' ');
    svg += `<path d="${pathD}" fill="none" stroke="#0284c7" stroke-width="1.6"/>`;
    svg += `<text x="${padL}" y="${gt-5}" font-size="8.5" font-weight="700" fill="#0284c7">GC%</text>`;
  }

  const by = 132, bh = 18;
  svg += `<rect x="${padL}" y="${by}" width="${pw}" height="${bh}" rx="4" fill="#e2e8f0" stroke="#94a3b8"/>`;
  const ts = Math.max(0, (v.target_start||1) - 1), te = Math.min(n, v.target_end||n);
  const tx1 = sx(ts), tx2 = sx(te);
  svg += `<rect x="${tx1.toFixed(1)}" y="${by}" width="${Math.max(4,tx2-tx1).toFixed(1)}" height="${bh}" rx="4" fill="#dbeafe" stroke="#2563eb" stroke-width="1.4" onmousemove="tipShow(evt,'Target Amplicon: ${v.target_start}..${v.target_end} (${d.target_len} bp, ${d.amplicon_gc}% GC)')" onmouseout="tipHide()"/>`;
  if(tx2 - tx1 > 90) svg += `<text x="${((tx1+tx2)/2).toFixed(1)}" y="${by+12.5}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#1d4ed8">${tr('Amplicon','標的領域')} (${d.target_len} bp)</text>`;

  const step = n <= 300 ? 30 : n <= 900 ? 100 : Math.ceil(n/8/100)*100;
  for(let bp=0; bp<=n; bp+=step){
    const tx = sx(bp);
    svg += `<line x1="${tx.toFixed(1)}" y1="${by+bh}" x2="${tx.toFixed(1)}" y2="${by+bh+5}" stroke="#64748b"/>`;
    svg += `<text x="${tx.toFixed(1)}" y="${by+bh+15}" text-anchor="middle" font-size="8.5" fill="#475569">${bp}</text>`;
  }

  if(L.pri){
    const fs = Math.max(0, v.fwd_start||0), fe = Math.min(n, v.fwd_end||0);
    const fx1 = sx(fs), fx2 = sx(fe), fy = by - 16;
    if(v.fwd_tail){
      const tW = Math.max(18, Math.min(44, v.fwd_tail.length * 1.4));
      svg += `<line x1="${Math.max(padL-18, fx1-tW).toFixed(1)}" y1="${fy}" x2="${fx1.toFixed(1)}" y2="${fy}" stroke="#f59e0b" stroke-width="4.5" stroke-linecap="round" onmousemove="tipShow(evt,'Fwd 5\\' tail: ${escJs(v.fwd_tail)} (${v.fwd_tail.length} nt)')" onmouseout="tipHide()"/>`;
    }
    svg += `<line x1="${fx1.toFixed(1)}" y1="${fy}" x2="${Math.max(fx1+6,fx2-5).toFixed(1)}" y2="${fy}" stroke="#0d9488" stroke-width="4.5" stroke-linecap="round" onmousemove="tipShow(evt,'Fwd anneal: ${fs+1}..${fe} (${(v.fwd_anneal||'').length} nt)')" onmouseout="tipHide()"/>`;
    svg += `<polygon points="${fx2.toFixed(1)},${fy} ${(fx2-6).toFixed(1)},${fy-4.5} ${(fx2-6).toFixed(1)},${fy+4.5}" fill="#0d9488"/>`;
    svg += `<text x="${fx1.toFixed(1)}" y="${fy-8}" font-size="9.5" font-weight="700" fill="#0f766e">Fwd ${v.fwd_tail?`(+${v.fwd_tail.length}nt tail)`:''}</text>`;

    const rs = Math.max(0, v.rev_start||0), re = Math.min(n, v.rev_end||0);
    const rx1 = sx(rs), rx2 = sx(re), ry = by + bh + 28;
    if(v.rev_tail){
      const tW = Math.max(18, Math.min(44, v.rev_tail.length * 1.4));
      svg += `<line x1="${rx2.toFixed(1)}" y1="${ry}" x2="${Math.min(w-12, rx2+tW).toFixed(1)}" y2="${ry}" stroke="#f59e0b" stroke-width="4.5" stroke-linecap="round" onmousemove="tipShow(evt,'Rev 5\\' tail: ${escJs(v.rev_tail)} (${v.rev_tail.length} nt)')" onmouseout="tipHide()"/>`;
    }
    svg += `<line x1="${Math.min(rx2-6,rx1+5).toFixed(1)}" y1="${ry}" x2="${rx2.toFixed(1)}" y2="${ry}" stroke="#4f46e5" stroke-width="4.5" stroke-linecap="round" onmousemove="tipShow(evt,'Rev anneal: ${rs+1}..${re} (${(v.rev_anneal||'').length} nt)')" onmouseout="tipHide()"/>`;
    svg += `<polygon points="${rx1.toFixed(1)},${ry} ${(rx1+6).toFixed(1)},${ry-4.5} ${(rx1+6).toFixed(1)},${ry+4.5}" fill="#4f46e5"/>`;
    svg += `<text x="${rx2.toFixed(1)}" y="${ry+14}" text-anchor="end" font-size="9.5" font-weight="700" fill="#4338ca">Rev ${v.rev_tail?`(+${v.rev_tail.length}nt tail)`:''}</text>`;
  }

  if(L.cuts && Array.isArray(v.internal_re_cuts)){
    v.internal_re_cuts.forEach((c, idx)=>{
      const pos = typeof c === 'number' ? c : (c.pos ?? c.start ?? 0);
      const cname = typeof c === 'object' ? (c.enzyme || c.name || 'RE cut') : 'RE cut';
      const cxp = sx(pos);
      svg += `<line x1="${cxp.toFixed(1)}" y1="${by-22}" x2="${cxp.toFixed(1)}" y2="${by+bh+4}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="3,2"/>`;
      svg += `<rect x="${(cxp-24).toFixed(1)}" y="${by-36}" width="48" height="14" rx="3" fill="#dc2626" onmousemove="tipShow(evt,'Internal RE cut: ${escJs(cname)} @ ${pos} bp')" onmouseout="tipHide()"/><text x="${cxp.toFixed(1)}" y="${by-26}" text-anchor="middle" font-size="8.5" font-weight="700" fill="#fff">✂ ${esc(cname)}</text>`;
    });
  }

  if(L.rep && Array.isArray(v.repeats)){
    v.repeats.slice(0,10).forEach((rp,i)=>{
      const c1 = sx((rp.start1+rp.end1)/2), c2 = sx((rp.start2+rp.end2)/2);
      const ay = Math.min(h-32, by+bh+48 + (i%3)*10 + Math.min(20, Math.abs(c2-c1)*0.1));
      const col = rp.kind==='direct' ? '#2563eb' : '#dc2626';
      const dash = rp.kind==='direct' ? '' : 'stroke-dasharray="4,3"';
      svg += `<path d="M${c1.toFixed(1)},${by+bh} Q${((c1+c2)/2).toFixed(1)},${ay.toFixed(1)} ${c2.toFixed(1)},${by+bh}" fill="none" stroke="${col}" stroke-width="1.3" ${dash} opacity="0.78" onmousemove="tipShow(evt,'${rp.kind} repeat (${rp.length} bp): ${rp.start1}..${rp.end1} ↔ ${rp.start2}..${rp.end2}')" onmouseout="tipHide()"/>`;
    });
  }

  svg += renderSvgLegend([
    ['#0d9488', tr('Fwd anneal','Fwd結合部')],
    ['#4f46e5', tr('Rev anneal','Rev結合部')],
    ['#f59e0b', tr("5' tail (RE/arm)","5' 付加配列")],
    ['#dc2626', tr('Internal RE cut','内部切断サイト')],
    ['#2563eb', tr('Direct repeat','順方向反復')]
  ], padL, h - 12, 16);
  svg += '</svg>';
  return svg;
}

function formatPcrPrimerSeq(det, isFwd){
  const full = String(det.seq || '');
  const tail = String(det.tail || '');
  const ann = String(det.anneal || '');
  const tailType = String(det.tail_type || '');
  if(!tail || !full.startsWith(tail)){
    return `<span class="${isFwd?'seg-arm-f':'seg-arm-r'}">${esc(full)}</span>`;
  }
  let tailHtml = '';
  if(tailType === 'restriction' && tail.length > 6){
    // Heuristic visual highlight: leading clamp bases vs RE site (if clamp present)
    const clampGuess = tail.length > 8 ? tail.slice(0, tail.length - 6) : '';
    const siteGuess = clampGuess ? tail.slice(clampGuess.length) : tail;
    if(clampGuess){
      tailHtml = `<span class="seg-clamp" title="5' protective clamp">${esc(clampGuess)}</span><span class="seg-tail" title="Restriction site">${esc(siteGuess)}</span>`;
    } else {
      tailHtml = `<span class="seg-tail">${esc(tail)}</span>`;
    }
  } else {
    tailHtml = `<span class="${tailType==='infusion'?'seg-vec':'seg-tail'}">${esc(tail)}</span>`;
  }
  const rest = full.slice(tail.length);
  const annEnd = rest.slice(-1);
  const annBody = rest.slice(0, -1);
  const endSpan = (annEnd==='G'||annEnd==='C') ? `<span class="seg-clamp">${esc(annEnd)}</span>` : esc(annEnd);
  return tailHtml + `<span class="${isFwd?'seg-arm-f':'seg-arm-r'}">${esc(annBody)}${endSpan}</span>`;
}

function renderPcr(){
  const d = STATE.pcr;
  if(!d){
    document.getElementById('pcr-gate').innerHTML = `<div class="warn">⏳ ${tr('Waiting for WASM backend to design initial PCR demo...','WASM読込後に初期デモを設計します...')}</div>`;
    document.getElementById('pcr-map-svg').innerHTML = renderPcrSvg(null);
    return;
  }
  if(d.error){
    document.getElementById('pcr-gate').innerHTML = `<div class="err">⚠ ${esc(d.error)}</div>`;
    document.getElementById('pcr-re-alert').innerHTML = '';
    document.getElementById('pcr-stats').innerHTML = '';
    document.getElementById('pcr-map-svg').innerHTML = '';
    document.getElementById('pcr-cards').innerHTML = '';
    document.getElementById('pcr-gates').innerHTML = '';
    document.getElementById('pcr-plan-box').innerHTML = '';
    return;
  }
  const chk = d.checks || {};
  const rawCuts = (d.viz && d.viz.internal_re_cuts) || (Array.isArray(chk.internal_re_cuts) ? chk.internal_re_cuts : []);
  const hasCuts = Array.isArray(rawCuts) ? rawCuts.length > 0 : Boolean(chk.internal_re_cuts);
  document.getElementById('pcr-gate').innerHTML = chk.passed
    ? `<div class="ok">✓ ${tr('All PCR primer design &amp; specificity gates passed','PCRプライマー設計・特異性ゲートをすべて通過しました')}</div>`
    : `<div class="warn">⚠ ${tr('Design flags raised — inspect internal RE cuts, Tm balance, or 3\' end checks below','注意フラグがあります — 内部制限酵素サイト・Tm・3\'末端を確認してください')}</div>`;

  if(hasCuts){
    const cutList = Array.isArray(rawCuts) && rawCuts.length
      ? rawCuts.map(c=> typeof c==='object' ? `${c.enzyme||c.name||'RE'} (${c.site||''} @ ${c.pos??c.start??'?'} bp)` : String(c)).join(', ')
      : tr('Detected inside amplicon','アンプリコン内部に切断部位を検出');
    document.getElementById('pcr-re-alert').innerHTML = `<div class="err">✂ ${tr('INTERNAL RESTRICTION CUT ALERT: ','内部制限酵素サイト警告: ')}${esc(cutList)}</div>`;
  } else {
    document.getElementById('pcr-re-alert').innerHTML = '';
  }

  const plan = d.pcr_plan || {};
  document.getElementById('pcr-stats').innerHTML = [
    [tr('Mode','モード'), d.mode || 'plain'],
    [tr('Amplicon Length','増幅産物長'), `${d.amplicon_len} bp`],
    [tr('Target Span','標的範囲'), `${d.target_start}..${d.target_end} (${d.target_len} bp)`],
    [tr('Amplicon GC%','産物 GC%'), `${d.amplicon_gc}%`],
    [tr('Suggested Ta','推奨 Ta'), plan.twostep ? `${tr('Two-step','2ステップ')}` : `${plan.ta ?? '—'} °C`],
    [tr('Extension','伸長時間'), `${plan.ext_sec ?? '—'} s`],
  ].map(([l,v])=>`<div class="card"><div class="lbl">${esc(l)}</div><div class="val" style="font-size:14.5px">${esc(v)}</div></div>`).join('');

  document.getElementById('pcr-map-svg').innerHTML = renderPcrSvg(d);

  const det = d.details || {};
  const pair = [det.fwd, det.rev].filter(Boolean);
  document.getElementById('pcr-cards').innerHTML = pair.map((pr, idx)=>{
    const isFwd = idx === 0;
    const pname = pr.name || (isFwd ? 'PCR_Fwd' : 'PCR_Rev');
    const tailBadge = pr.tail ? `<span class="seg-pill">${esc(pr.tail_type||'tail')}: ${pr.tail.length} nt</span>` : '';
    return `<div class="primer-card">
      <div class="sec-hdr" style="margin-bottom:4px">
        <div class="row">
          <strong style="font-size:13px">${esc(pname)}</strong>
          ${tailBadge}
          <span class="badge ${pr.length>60?'page':'desalt'}">${pr.length>60?'PAGE >60 nt':'Desalt'}</span>
        </div>
        <div class="row">
          <span style="font-family:monospace;font-size:12px;color:#475569">${pr.length} nt · ${tr('Anneal Tm','結合Tm')} ${pr.anneal_tm}°C · ${tr('Full Tm','全長Tm')} ${pr.full_tm}°C · GC ${pr.gc}%</span>
          <button class="btn lt sm" onclick="copyText('${escJs(pr.seq)}',this)">${tr("Copy 5'→3'",'配列コピー')}</button>
          <button class="btn add sm" onclick="addToCart('${escJs(pname)}','${escJs(pr.seq)}','${escJs(pr.anneal_tm)}','PCR (${escJs(d.mode)})',this)">${tr('+ Add to Cart','+ カート追加')}</button>
        </div>
      </div>
      <div class="p-seq">5'-${formatPcrPrimerSeq(pr, isFwd)}-3'</div>
    </div>`;
  }).join('');

  const noInternalCuts = Array.isArray(chk.internal_re_cuts) ? chk.internal_re_cuts.length === 0 : (typeof chk.internal_re_cuts === 'number' ? chk.internal_re_cuts === 0 : !chk.internal_re_cuts);
  const gRows = [
    [tr(`Pair Tm balanced (Δ${chk.tm_gap ?? '?'}°C)`,`Tmバランス (差 ${chk.tm_gap ?? '?'}°C)`), !!chk.tm_balanced],
    [tr('Unique template binding site','鋳型へ1箇所のみ結合'), !!chk.single_site],
    [tr("Both 3' GC clamp","両プライマー3' GCクランプ"), !!chk.both_end_gc],
    [tr("No 3' self-dimer","3'自己ダイマーなし"), !!chk.no_self_dimer],
    [tr('No internal RE cuts','内部制限酵素切断なし'), noInternalCuts],
  ];
  document.getElementById('pcr-gates').innerHTML = gRows.map(([lbl, pass])=>`
    <div class="gate-item ${pass?'gate-pass':'gate-flag'}"><span>${esc(lbl)}</span><span>${pass?'PASS':'FLAG'}</span></div>`).join('');

  document.getElementById('pcr-plan-box').innerHTML = `
    <div>
      <div class="lbl">${tr('Thermal Cycler Program','サーマルサイクラー・プログラム')} — ${esc(plan.enzyme_label||'')}</div>
      <pre style="margin-top:4px">${esc(plan.program_text||'')}</pre>
    </div>
    <div>
      <div class="lbl">${tr('Reaction Master Mix','反応液組成')}</div>
      <pre style="margin-top:4px">${esc(plan.mix_text||'')}</pre>
    </div>`;
  const notes = [].concat(d.notes||[], d.note?[d.note]:[]);
  document.getElementById('pcr-notes').innerHTML = notes.map(n=>`<div>• ${esc(n)}</div>`).join('');
}

async function runPcr(){
  const py = await ensurePy();
  py.globals.set('_tpl', document.getElementById('pcr-tpl-in').value);
  py.globals.set('_st', parseInt(document.getElementById('pcr-start').value, 10) || 1);
  const ev = document.getElementById('pcr-end').value.trim();
  py.globals.set('_en', ev ? parseInt(ev, 10) : null);
  py.globals.set('_mode', document.getElementById('pcr-mode').value);
  py.globals.set('_tm', parseFloat(document.getElementById('pcr-tm').value) || 60.0);
  py.globals.set('_minl', parseInt(document.getElementById('pcr-minlen').value, 10) || 18);
  py.globals.set('_maxl', parseInt(document.getElementById('pcr-maxlen').value, 10) || 32);
  py.globals.set('_ref', document.getElementById('pcr-re-fwd').value || '');
  py.globals.set('_rer', document.getElementById('pcr-re-rev').value || '');
  py.globals.set('_clamp', document.getElementById('pcr-clamp').value.trim().toUpperCase());
  py.globals.set('_vup', document.getElementById('pcr-vup').value);
  py.globals.set('_vdn', document.getElementById('pcr-vdn').value);
  py.globals.set('_arm', parseInt(document.getElementById('pcr-arm').value, 10) || 18);
  py.globals.set('_enz', document.getElementById('pcr-enz').value || 'kod_one');
  py.globals.set('_vol', parseFloat(document.getElementById('pcr-vol').value) || 25.0);
  py.globals.set('_crude', document.getElementById('pcr-crude').checked);
  const out = await py.runPythonAsync(`
import json
from clonebench import assembly, primers
try:
    tpl = assembly.clean(primers.read_fasta_arg(_tpl))
    res_d = primers.amplify_pcr(
        tpl, start=int(_st), end=(int(_en) if _en is not None else None),
        mode=_mode, target_tm=float(_tm), min_len=int(_minl), max_len=int(_maxl),
        re_fwd=_ref, re_rev=_rer, re_clamp=_clamp,
        vector_up=assembly.clean(_vup), vector_down=assembly.clean(_vdn),
        arm=int(_arm), enzyme=_enz, vol_ul=float(_vol), crude=bool(_crude)
    )
    out_j = json.dumps({"ok": True, "d": res_d})
except Exception as e:
    out_j = json.dumps({"ok": False, "err": str(e)})
out_j
`);
  const r = JSON.parse(out);
  STATE.pcr = r.ok ? r.d : {error: r.err};
  renderPcr();
}

function sendAmpliconToAsm(){
  if(!STATE.pcr || !STATE.pcr.amplicon_seq){
    alert(tr('Design PCR primers first to generate an amplicon.','先にPCRプライマーを設計してください。'));
    return;
  }
  const vup = document.getElementById('pcr-vup').value.trim();
  if(vup) document.getElementById('vec-in').value = vup;
  setInsertBoxes([STATE.pcr.amplicon_seq]);
  sw('asm');
  runAsm();
}

/* ==================== TAB 2: TAG & FUSION RENDERING ==================== */
function setTagPos(p){
  TAG_POS = p;
  document.getElementById('tag-pos-N').classList.toggle('act', p==='N');
  document.getElementById('tag-pos-C').classList.toggle('act', p==='C');
}
function toggleTagCustom(){
  const v = document.getElementById('tag-preset').value;
  document.getElementById('tag-custom-wrap').style.display = (v==='custom') ? 'inline-block' : 'none';
}
function toggleTagStrategy(){
  const s = document.getElementById('tag-strat').value;
  document.getElementById('tag-arm-opts').style.display = (s==='pcr_overhang') ? 'block' : 'none';
}

function roleClass(role, isFwd){
  const r = String(role||'').toLowerCase();
  if(r.includes('vec') || r.includes('arm')) return 'seg-vec';
  if(r.includes('link')) return 'seg-link';
  if(r.includes('cleav') || r.includes('protease')) return 'seg-cleave';
  if(r.includes('stop')) return 'seg-stop';
  if(r.includes('tag')) return 'seg-tag';
  return isFwd === false ? 'seg-arm-r' : 'seg-arm-f';
}

function renderTagSvg(d){
  if(!d || d.error) return '';
  const w = 960, h = 232, padL = 48, padR = 48, pw = w - padL - padR;
  const isN = String(d.position||'C').toUpperCase() === 'N';
  const hasArms = d.strategy === 'pcr_overhang' && (d.segments && ((d.segments.fwd||[]).some(s=>roleClass(s.role)==='seg-vec') || (d.segments.rev||[]).some(s=>roleClass(s.role)==='seg-vec')));
  const blocks = [];
  if(hasArms) blocks.push({label: tr('Vector Up','ベクター上流'), sub:'5\' arm', col:'#0284c7', flex:1.1});
  if(isN){
    blocks.push({label: d.tag_label || 'N-Tag', sub: d.added_aa || '', col:'#d97706', flex:1.6});
    blocks.push({label: tr('Target CDS','標的 CDS'), sub:`${d.wt_aa_len} aa · ${d.wt_mw_kda} kDa`, col:'#0f766e', flex:3.2});
  } else {
    blocks.push({label: tr('Target CDS','標的 CDS'), sub:`${d.wt_aa_len} aa · ${d.wt_mw_kda} kDa`, col:'#0f766e', flex:3.2});
    blocks.push({label: d.tag_label || 'C-Tag', sub: (d.added_aa||'') + ' *', col:'#d97706', flex:1.6});
  }
  if(hasArms) blocks.push({label: tr('Vector Down','ベクター下流'), sub:'3\' arm', col:'#4f46e5', flex:1.1});

  const totFlex = blocks.reduce((a,b)=>a+b.flex, 0);
  let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">`;
  svg += `<rect width="${w}" height="${h}" rx="10" fill="#ffffff"/>`;
  svg += `<text x="${padL}" y="26" font-size="12" font-weight="700" fill="#0f172a">${esc(d.position)}-Terminal Fusion (${esc(d.strategy)}) · ${esc(d.tag_label)} · ${d.fusion_aa_len} aa (${d.fusion_mw_kda} kDa, Δ+${d.delta_mw_kda} kDa)</text>`;

  const by = 82, bh = 44;
  let cx = padL;
  blocks.forEach((b, idx)=>{
    const bw = (b.flex / totFlex) * pw;
    svg += `<rect x="${cx.toFixed(1)}" y="${by}" width="${(bw-3).toFixed(1)}" height="${bh}" rx="7" fill="${b.col}" opacity="0.92" onmousemove="tipShow(evt,'${escJs(b.label)}: ${escJs(b.sub)}')" onmouseout="tipHide()"/>`;
    svg += `<text x="${(cx+bw/2).toFixed(1)}" y="${by+18}" text-anchor="middle" font-size="11" font-weight="700" fill="#ffffff">${esc(b.label)}</text>`;
    svg += `<text x="${(cx+bw/2).toFixed(1)}" y="${by+34}" text-anchor="middle" font-size="9.5" fill="#f8fafc" font-family="SF Mono,Menlo,Consolas,monospace">${esc(String(b.sub).slice(0,22))}</text>`;
    cx += bw;
  });

  // Primer schematic arrows above and below
  const fy = by - 18, ry = by + bh + 22;
  svg += `<line x1="${padL}" y1="${fy}" x2="${padL + pw*0.42}" y2="${fy}" stroke="#0d9488" stroke-width="4" stroke-linecap="round"/>`;
  svg += `<polygon points="${padL+pw*0.42+6},${fy} ${padL+pw*0.42-2},${fy-4.5} ${padL+pw*0.42-2},${fy+4.5}" fill="#0d9488"/>`;
  svg += `<text x="${padL}" y="${fy-8}" font-size="9.5" font-weight="700" fill="#0f766e">${tr('Fwd Primer (5\'→3\')','Fwd プライマー (5\'→3\')')}${isN?' — carries N-tag':''}</text>`;

  svg += `<line x1="${padL + pw*0.58}" y1="${ry}" x2="${padL+pw}" y2="${ry}" stroke="#4f46e5" stroke-width="4" stroke-linecap="round"/>`;
  svg += `<polygon points="${padL+pw*0.58-6},${ry} ${padL+pw*0.58+2},${ry-4.5} ${padL+pw*0.58+2},${ry+4.5}" fill="#4f46e5"/>`;
  svg += `<text x="${padL+pw}" y="${ry+15}" text-anchor="end" font-size="9.5" font-weight="700" fill="#4338ca">${tr('Rev Primer (3\'←5\')','Rev プライマー (3\'←5\')')}${!isN?' — carries C-tag':''}</text>`;

  svg += `<text x="${padL}" y="${h-16}" font-size="10" fill="#475569">${tr('Added AA:','付加アミノ酸:')} ${esc(d.added_aa||'—')} · ${tr('Cleaved MW:','切断後 MW:')} ${d.cleaved_mw_kda} kDa${d.stop_stripped ? ' · ' + tr('Native stop codon stripped','元の終止コドン除去済') : ''}</text>`;
  svg += '</svg>';
  return svg;
}

function renderTag(){
  const d = STATE.tag;
  if(!d){
    document.getElementById('tag-gate').innerHTML = `<div class="warn">⏳ ${tr('Waiting for WASM backend to compute initial tag fusion demo...','WASM読込後に初期タグ融合デモを計算します...')}</div>`;
    return;
  }
  if(d.error){
    document.getElementById('tag-gate').innerHTML = `<div class="err">⚠ ${esc(d.error)}</div>`;
    document.getElementById('tag-mw-cards').innerHTML = '';
    document.getElementById('tag-svg').innerHTML = '';
    document.getElementById('tag-cards').innerHTML = '';
    document.getElementById('tag-gates').innerHTML = '';
    return;
  }
  const chk = d.checks || {};
  document.getElementById('tag-gate').innerHTML = chk.passed
    ? `<div class="ok">✓ ${tr('In-frame fusion &amp; all 6 tag primer checks passed','インフレーム融合および6項目のタグプライマー検証を通過しました')}</div>`
    : `<div class="warn">⚠ ${tr('One or more tag fusion flags triggered — inspect 6-gate panel below','品質フラグがあります — 下の6項目ゲートを確認してください')}</div>`;

  document.getElementById('tag-mw-cards').innerHTML = [
    [tr('WT Protein','WT タンパク質'), `${d.wt_aa_len} aa · ${d.wt_mw_kda} kDa`],
    [tr('Fusion Protein','融合タンパク質'), `${d.fusion_aa_len} aa · ${d.fusion_mw_kda} kDa`],
    [tr('Tag ΔMW','付加 ΔMW'), `+${d.delta_mw_kda} kDa`],
    [tr('Cleaved MW','プロテアーゼ切断後'), `${d.cleaved_mw_kda} kDa`],
    [tr('Added Tag AA','付加アミノ酸'), d.added_aa || '—'],
    [tr('Native Stop','元終止コドン'), d.stop_stripped ? tr('Stripped','除去済') : tr('Kept / N/A','保持')],
  ].map(([l,v])=>`<div class="card"><div class="lbl">${esc(l)}</div><div class="val" style="font-size:14px">${esc(v)}</div></div>`).join('');

  document.getElementById('tag-svg').innerHTML = renderTagSvg(d);

  const plist = d.primers || [];
  const segs = d.segments || {};
  document.getElementById('tag-cards').innerHTML = plist.map((p, idx)=>{
    const key = idx === 0 ? 'fwd' : 'rev';
    const segArr = segs[key] || [];
    const seqHtml = segArr.length
      ? segArr.map(s=>`<span class="${roleClass(s.role, idx===0)}" title="${esc(s.role)}">${esc(s.seq)}</span>`).join('')
      : esc(p[1]);
    const pills = segArr.map(s=>`<span class="seg-pill">${esc(s.role)}: ${String(s.seq||'').length} nt</span>`).join(' ');
    return `<div class="primer-card">
      <div class="sec-hdr" style="margin-bottom:4px">
        <div class="row">
          <strong style="font-size:13px">${esc(p[0])}</strong>
          <span class="badge ${p[1].length>60?'page':'desalt'}">${p[1].length>60?'PAGE >60 nt':'Desalt'}</span>
        </div>
        <div class="row">
          <span style="font-family:monospace;font-size:12px;color:#475569">${p[1].length} nt · ${tr('Anneal Tm','結合Tm')} ${p[2]}°C</span>
          <button class="btn lt sm" onclick="copyText('${escJs(p[1])}',this)">${tr("Copy 5'→3'",'配列コピー')}</button>
          <button class="btn add sm" onclick="addToCart('${escJs(p[0])}','${escJs(p[1])}','${escJs(p[2])}','Tag (${escJs(d.tag_label||d.position)})',this)">${tr('+ Add to Cart','+ カート追加')}</button>
        </div>
      </div>
      <div style="margin-bottom:6px">${pills}</div>
      <div class="p-seq">5'-${seqHtml}-3'</div>
    </div>`;
  }).join('');

  const gRows = [
    ['in_frame', tr('In-frame fusion','インフレーム融合'), !!chk.in_frame],
    ['no_internal_stop', tr('No internal stop codon','内部終止コドンなし'), !!chk.no_internal_stop],
    ['length_ok_60nt', tr('Length ≤ 60 nt (Desalt OK)','全長 60 nt以内 (Desalt可)'), !!chk.length_ok_60nt],
    ['both_end_gc', tr("Both 3' GC clamp","両プライマー3' GCクランプ"), !!chk.both_end_gc],
    ['no_self_dimer', tr("No 3' self-dimer","自己ダイマーなし"), !!chk.no_self_dimer],
    ['no_homopolymer_in_tag', tr('No homopolymer in tag','タグ内連続塩基なし'), !!chk.no_homopolymer_in_tag],
  ];
  document.getElementById('tag-gates').innerHTML = gRows.map(([k,lbl,pass])=>`
    <div class="gate-item ${pass?'gate-pass':'gate-flag'}"><span>${esc(lbl)}</span><span>${pass?'PASS':'FLAG'}</span></div>`).join('');

  document.getElementById('tag-seq-out').textContent =
    `>Fusion_CDS (${(d.fusion_cds||'').length} bp)\n${d.fusion_cds||''}\n\n>Fusion_Protein (${d.fusion_aa_len} aa, ${d.fusion_mw_kda} kDa)\n${d.fusion_protein||''}\n`
    + ((d.notes||[]).length ? `\nNotes:\n- ${(d.notes||[]).join('\n- ')}` : '')
    + (d.note ? `\n\n${d.note}` : '');
}

async function runTag(){
  const py = await ensurePy();
  py.globals.set('_cds', document.getElementById('tag-cds-in').value);
  py.globals.set('_pos', TAG_POS);
  py.globals.set('_tag', document.getElementById('tag-preset').value);
  py.globals.set('_caa', document.getElementById('tag-custom-aa').value.trim().toUpperCase());
  py.globals.set('_lnk', document.getElementById('tag-linker').value);
  py.globals.set('_clv', document.getElementById('tag-cleave').value);
  py.globals.set('_str', document.getElementById('tag-strat').value);
  py.globals.set('_vup', document.getElementById('tag-vup').value);
  py.globals.set('_vdn', document.getElementById('tag-vdn').value);
  py.globals.set('_arm', parseInt(document.getElementById('tag-arm').value, 10) || 15);
  py.globals.set('_stp', document.getElementById('tag-stop').value);
  py.globals.set('_tm', parseFloat(document.getElementById('tag-tm').value) || 60.0);
  const out = await py.runPythonAsync(`
import json
from clonebench import assembly, primers
try:
    res_d = primers.add_tag_primers(
        primers.read_fasta_arg(_cds), position=_pos, tag=_tag, custom_aa=_caa,
        linker=_lnk, cleavage=_clv, strategy=_str,
        vector_up=assembly.clean(_vup), vector_down=assembly.clean(_vdn),
        arm=int(_arm), stop_codon=_stp, target_tm=float(_tm)
    )
    out_j = json.dumps({"ok": True, "d": res_d})
except Exception as e:
    out_j = json.dumps({"ok": False, "err": str(e)})
out_j
`);
  const r = JSON.parse(out);
  STATE.tag = r.ok ? r.d : {error: r.err};
  renderTag();
}

/* ==================== TAB 3: SANGER SEQUENCING PLANNER RENDERING ==================== */
function toggleSeqPlanMode(){
  const m = document.getElementById('seqplan-mode').value;
  document.getElementById('seqplan-tpos-wrap').style.display = m==='target' ? 'inline-block' : 'none';
}

function drawSegBar(svgArr, sx, n, s1, e1, y, h, fill, opacity, tipTxt){
  if(s1 == null || e1 == null) return;
  const a = ((s1 - 1) % n + n) % n;
  const b = ((e1 - 1) % n + n) % n;
  const spans = a <= b ? [[a, b + 1]] : [[a, n], [0, b + 1]];
  spans.forEach(([u, v])=>{
    const x1 = sx(u), x2 = sx(v);
    svgArr.push(`<rect x="${x1.toFixed(1)}" y="${y}" width="${Math.max(3, x2-x1).toFixed(1)}" height="${h}" rx="3" fill="${fill}" opacity="${opacity}" onmousemove="tipShow(evt,'${escJs(tipTxt)}')" onmouseout="tipHide()"/>`);
  });
}

function renderSeqPlanSvg(d){
  if(!d || d.error) return '';
  const n = Math.max(1, d.seq_len || 1);
  const prs = d.selected_primers || [];
  const w = 960, rowH = 26, topH = 82, botH = 54;
  const h = Math.max(220, topH + prs.length * rowH + botH);
  const padL = 138, padR = 44, pw = w - padL - padR;
  const sx = bp => padL + (bp / n) * pw;
  const out = [];
  out.push(`<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">`);
  out.push(`<rect width="${w}" height="${h}" rx="10" fill="#ffffff"/>`);
  out.push(`<text x="48" y="24" font-size="12" font-weight="700" fill="#0f172a">${tr('Sanger Coverage Map','Sanger カバレッジマップ')} · ${n} bp (${d.circular?'circular':'linear'}) · ${tr('Region','対象')} ${d.region_start}..${d.region_end} · ${tr('Blind Zone','ブラインド')} ${d.blind_zone} bp</text>`);

  const by = 52;
  out.push(`<rect x="${padL}" y="${by}" width="${pw}" height="14" rx="4" fill="#e2e8f0" stroke="#94a3b8"/>`);
  if(d.region_start != null && d.region_end != null){
    const rx1 = sx(Math.max(0, d.region_start-1)), rx2 = sx(Math.min(n, d.region_end));
    out.push(`<rect x="${rx1.toFixed(1)}" y="${by}" width="${Math.max(4,rx2-rx1).toFixed(1)}" height="14" rx="4" fill="#dbeafe" stroke="#3b82f6"/>`);
  }
  const step = n <= 600 ? 100 : Math.ceil(n/8/100)*100;
  for(let bp=0; bp<=n; bp+=step){
    const tx = sx(bp);
    out.push(`<line x1="${tx.toFixed(1)}" y1="${by}" x2="${tx.toFixed(1)}" y2="${by-5}" stroke="#64748b"/>`);
    out.push(`<text x="${tx.toFixed(1)}" y="${by-8}" text-anchor="middle" font-size="8.5" fill="#475569">${bp}</text>`);
  }

  prs.forEach((p, idx)=>{
    const ry = topH + idx * rowH;
    const isUni = String(p.source||'').toLowerCase().includes('uni');
    const pCol = isUni ? '#7c3aed' : '#0284c7';
    out.push(`<text x="${padL-10}" y="${ry+12}" text-anchor="end" font-size="10" font-weight="700" fill="${pCol}">${esc(String(p.name).slice(0,18))} (${esc(p.strand)})</text>`);
    out.push(`<line x1="${padL}" y1="${ry+9}" x2="${padL+pw}" y2="${ry+9}" stroke="#f1f5f9" stroke-width="1"/>`);

    // 50 bp dye-blob blind zone bar (full read span in light coral/gray, reliable Q40 green on top)
    drawSegBar(out, sx, n, p.read_start, p.read_end, ry+3, 12, '#fca5a5', 0.8, `${p.name} blind/raw read: ${p.read_start}..${p.read_end}`);
    drawSegBar(out, sx, n, p.reliable_start, p.reliable_end, ry+3, 12, '#10b981', 0.92, `${p.name} Q40 reliable: ${p.reliable_start}..${p.reliable_end} (Tm ${p.tm}°C)`);

    // Primer binding site marker
    const bx = sx(Math.max(0, (p.bind_start||1) - 1));
    out.push(`<rect x="${(bx-2).toFixed(1)}" y="${ry+1}" width="5" height="16" rx="1.5" fill="${pCol}" onmousemove="tipShow(evt,'Primer ${escJs(p.name)} (${escJs(p.source)}): binds ${p.bind_start}..${p.bind_end} (${p.strand}) · Tm ${p.tm}°C')" onmouseout="tipHide()"/>`);
  });

  if(d.target_pos != null){
    const tx = sx(Math.max(0, d.target_pos - 1));
    out.push(`<line x1="${tx.toFixed(1)}" y1="${by-12}" x2="${tx.toFixed(1)}" y2="${h-botH+8}" stroke="#dc2626" stroke-width="2" stroke-dasharray="4,2"/>`);
    out.push(`<rect x="${(tx-30).toFixed(1)}" y="${by-28}" width="60" height="15" rx="4" fill="#dc2626"/><text x="${tx.toFixed(1)}" y="${by-17}" text-anchor="middle" font-size="9" font-weight="700" fill="#fff">★ ${d.target_pos} bp</text>`);
  }

  // Uncovered gaps strip at bottom
  const cov = d.coverage || {};
  const gy = h - 38;
  out.push(`<rect x="${padL}" y="${gy}" width="${pw}" height="8" rx="3" fill="#dcfce7" stroke="#86efac"/>`);
  (cov.uncovered_gaps||[]).forEach(g=>{
    const gs = Array.isArray(g) ? g[0] : (g.start ?? 1);
    const ge = Array.isArray(g) ? g[1] : (g.end ?? gs);
    const gx1 = sx(Math.max(0, gs-1)), gx2 = sx(Math.min(n, ge));
    out.push(`<rect x="${gx1.toFixed(1)}" y="${gy}" width="${Math.max(4,gx2-gx1).toFixed(1)}" height="8" rx="2" fill="#dc2626" onmousemove="tipShow(evt,'Uncovered gap: ${gs}..${ge} bp')" onmouseout="tipHide()"/>`);
  });

  out.push(renderSvgLegend([
    ['#10b981', tr('Q40 Reliable Window','Q40 高信頼リード')],
    ['#fca5a5', tr(`50 bp Dye-Blob Blind Zone`,`${d.blind_zone||50} bp ブラインド領域`)],
    ['#7c3aed', tr('Universal Primer','ユニバーサル')],
    ['#0284c7', tr('Custom Walking Primer','カスタムプライマー')],
    ['#dc2626', tr('Target / Gap','標的 / 未カバー')]
  ], 48, h - 12, 16));
  out.push('</svg>');
  return out.join('');
}

function renderSeqPlan(){
  const d = STATE.seqplan;
  if(!d){
    document.getElementById('seqplan-gate').innerHTML = `<div class="warn">⏳ ${tr('Waiting for WASM backend to compute Sanger sequencing plan...','WASM読込後にシーケンス計画を作成します...')}</div>`;
    return;
  }
  if(d.error){
    document.getElementById('seqplan-gate').innerHTML = `<div class="err">⚠ ${esc(d.error)}</div>`;
    document.getElementById('seqplan-stats').innerHTML = '';
    document.getElementById('seqplan-svg').innerHTML = '';
    document.getElementById('seqplan-eurofins').innerHTML = '';
    document.getElementById('seqplan-notes').innerHTML = '';
    document.getElementById('seqplan-table').innerHTML = '';
    return;
  }
  const cov = d.coverage || {};
  const gaps = cov.uncovered_gaps || [];
  const prs = d.selected_primers || [];
  const uniN = prs.filter(p=>String(p.source||'').toLowerCase().includes('uni')).length;
  const custN = prs.length - uniN;

  document.getElementById('seqplan-gate').innerHTML = gaps.length === 0
    ? `<div class="ok">✓ ${tr(`100% region covered (${cov.both_pct}% both strands) using ${prs.length} primer(s) (${uniN} universal, ${custN} custom)`,`対象領域をカバー完了（両鎖 ${cov.both_pct}%）· 合計 ${prs.length} 反応（ユニバーサル ${uniN}, カスタム ${custN}）`)}</div>`
    : `<div class="warn">⚠ ${tr(`${gaps.length} uncovered gap(s) remain — inspect coverage map and gap list below`,`未カバー区間が ${gaps.length} 箇所あります — マップを確認してください`)}</div>`;

  const tCov = cov.target_covered_by;
  const tCovStr = Array.isArray(tCov) ? (tCov.join(', ') || 'None') : (tCov ?? '—');
  document.getElementById('seqplan-stats').innerHTML = [
    [tr('Length','全長'), `${d.seq_len} bp`],
    [tr('Any-Strand Cov','片鎖カバー率'), `${cov.any_pct}%`],
    [tr('Both-Strand Cov','両鎖カバー率'), `${cov.both_pct}%`],
    [tr('Fwd / Rev Cov','Fwd / Rev'), `${cov.fwd_pct}% / ${cov.rev_pct}%`],
    [tr('Reactions','反応数'), `${prs.length} (${uniN}U + ${custN}C)`],
    ...(d.target_pos!=null ? [[tr(`Target @ ${d.target_pos}`,`標的 ${d.target_pos} bp`), tCovStr]] : []),
  ].map(([l,v])=>`<div class="card"><div class="lbl">${esc(l)}</div><div class="val" style="font-size:14px">${esc(v)}</div></div>`).join('');

  document.getElementById('seqplan-svg').innerHTML = renderSeqPlanSvg(d);

  const ej = d.eurofins_jp || {};
  const ejWarn = (ej.warnings||[]).map(w=>`<div class="warn" style="margin-top:8px;padding:7px 10px;font-size:12px">⚠ ${esc(w)}</div>`).join('');
  document.getElementById('seqplan-eurofins').innerHTML = `
    <div style="font-size:12px;color:#475569;margin-bottom:6px">${tr('Per-tube premix recipe for Eurofins Genomics Japan Value Read (21 µL total):','Eurofins Genomics Japan Value Read プレミックス推奨調製量（計 21 µL）:')} ${ej.predilute ? `<span class="badge page">${tr('Pre-dilute plasmid','要希釈')}</span>`:''}</div>
    <table>
      <tbody>
        <tr><td>${tr('Plasmid DNA','プラスミド DNA')} (${ej.conc_ng_ul ?? '?'} ng/µL)</td><td style="font-family:monospace;font-weight:700">${ej.plasmid_ul ?? '?'} µL</td><td style="color:#64748b">${ej.total_ng ?? '?'} ng total</td></tr>
        <tr><td>${tr('Seq Primer (10 µM)','シーケンスプライマー (10 µM)')}</td><td style="font-family:monospace;font-weight:700">${ej.primer_10um_ul ?? '?'} µL</td><td style="color:#64748b">10 pmol / tube</td></tr>
        <tr><td>${tr('Nuclease-free Water','滅菌精製水')}</td><td style="font-family:monospace;font-weight:700">${ej.water_ul ?? '?'} µL</td><td style="color:#64748b">—</td></tr>
        <tr style="background:#f0fdf4"><td><strong>${tr('Total Premix Volume','合計液量')}</strong></td><td style="font-family:monospace;font-weight:800;color:#166534">${ej.total_ul ?? 21} µL</td><td style="color:#166534">1.5 mL / 8-strip</td></tr>
      </tbody>
    </table>${ejWarn}`;

  const uHits = d.universal_hits || [];
  const gapStr = gaps.length ? gaps.map(g=>Array.isArray(g)?`${g[0]}..${g[1]}`:`${g.start}..${g.end}`).join(', ') : tr('None','なし');
  document.getElementById('seqplan-notes').innerHTML = `
    <div style="font-size:12.5px;margin-bottom:8px"><strong>${tr('Universal Primer Sites Found:','検出されたユニバーサルプライマー:')}</strong> ${uHits.length ? uHits.map(u=>`<span class="badge uni" style="margin:2px">${esc(u.name||u)}</span>`).join(' ') : tr('None','なし')}</div>
    <div style="font-size:12.5px;margin-bottom:8px"><strong>${tr('Uncovered Gaps:','未カバー区間:')}</strong> <span style="font-family:monospace">${esc(gapStr)}</span></div>
    <div style="font-size:12px;color:#475569">${(d.notes||[]).map(n=>`<div>• ${esc(n)}</div>`).join('')}</div>`;

  document.getElementById('seqplan-table').innerHTML = prs.length ? `<table>
    <thead><tr><th>${tr('Name','名称')}</th><th>${tr('Source','種別')}</th><th>${tr('Strand','鎖')}</th><th>${tr('Bind Pos','結合位置')}</th><th>${tr('Reliable Q40','Q40信頼域')}</th><th>Tm / GC</th><th>${tr("Sequence (5'→3')",'配列')}</th><th>${tr('Traps','注意')}</th><th></th></tr></thead>
    <tbody>
      ${prs.map(p=>{
        const isUni = String(p.source||'').toLowerCase().includes('uni');
        const traps = Array.isArray(p.traps) ? p.traps.join('; ') : (p.traps||'');
        return `<tr>
          <td><strong>${esc(p.name)}</strong></td>
          <td><span class="badge ${isUni?'uni':'cust'}">${esc(p.source)}</span></td>
          <td style="font-family:monospace">${esc(p.strand)}</td>
          <td style="font-family:monospace">${p.bind_start}..${p.bind_end}</td>
          <td style="font-family:monospace;color:#166534;font-weight:700">${p.reliable_start}..${p.reliable_end}</td>
          <td style="font-family:monospace">${p.tm}°C · ${p.gc}%</td>
          <td style="font-family:monospace;font-size:11.5px;word-break:break-all;max-width:210px">${esc(p.seq)}</td>
          <td style="font-size:11px;color:#b45309">${esc(traps||'—')}</td>
          <td style="white-space:nowrap">
            <button class="btn lt sm" onclick="copyText('${escJs(p.seq)}',this)">${tr('Copy','コピー')}</button>
            <button class="btn add sm" onclick="addToCart('${escJs(p.name)}','${escJs(p.seq)}','${escJs(p.tm)}','SeqPlan (${escJs(p.source)})',this)">+</button>
          </td>
        </tr>`;
      }).join('')}
    </tbody>
  </table>` : `<div style="color:#64748b;font-size:12.5px">${tr('No primers selected.','プライマーが選定されませんでした。')}</div>`;
}

function addSeqPlanToCart(customOnly){
  const prs = (STATE.seqplan && STATE.seqplan.selected_primers) || [];
  prs.forEach(p=>{
    const isUni = String(p.source||'').toLowerCase().includes('uni');
    if(customOnly && isUni) return;
    addToCart(p.name, p.seq, p.tm, `SeqPlan (${p.source})`);
  });
}

function loadSeqPlanDemo(){
  const a3 = STATE.demo3 && STATE.demo3.asm;
  if(a3 && a3.product){
    document.getElementById('seqplan-in').value = a3.product;
    document.getElementById('seqplan-topo').value = a3.circular ? 'circular' : 'linear';
    runSeqPlan();
  }
}

async function runSeqPlan(){
  const py = await ensurePy();
  py.globals.set('_seq', document.getElementById('seqplan-in').value);
  py.globals.set('_circ', document.getElementById('seqplan-topo').value === 'circular');
  py.globals.set('_rs', parseInt(document.getElementById('seqplan-rstart').value, 10) || 1);
  const reVal = document.getElementById('seqplan-rend').value.trim();
  py.globals.set('_re', reVal ? parseInt(reVal, 10) : null);
  const isTgt = document.getElementById('seqplan-mode').value === 'target';
  py.globals.set('_tp', isTgt ? (parseInt(document.getElementById('seqplan-tpos').value, 10) || 1) : null);
  py.globals.set('_bidir', document.getElementById('seqplan-bidir').checked);
  py.globals.set('_rlen', parseInt(document.getElementById('seqplan-readlen').value, 10) || 750);
  py.globals.set('_blind', parseInt(document.getElementById('seqplan-blind').value, 10) || 50);
  py.globals.set('_step', parseInt(document.getElementById('seqplan-step').value, 10) || 600);
  py.globals.set('_conc', parseFloat(document.getElementById('seqplan-conc').value) || 100.0);
  const out = await py.runPythonAsync(`
import json
from clonebench import assembly, primers
try:
    s = assembly.clean(primers.read_fasta_arg(_seq))
    res_d = primers.sequencing_plan(
        s, circular=bool(_circ), region_start=int(_rs),
        region_end=(int(_re) if _re is not None else None),
        target_pos=(int(_tp) if _tp is not None else None),
        bidirectional=bool(_bidir), read_len=int(_rlen),
        blind_zone=int(_blind), step_bp=int(_step),
        plasmid_conc_ng_ul=float(_conc)
    )
    out_j = json.dumps({"ok": True, "d": res_d})
except Exception as e:
    out_j = json.dumps({"ok": False, "err": str(e)})
out_j
`);
  const r = JSON.parse(out);
  STATE.seqplan = r.ok ? r.d : {error: r.err};
  renderSeqPlan();
}

/* ==================== TAB 4: SDM RENDERING ==================== */
function renderCdsMapSvg(v){
  if(!v) return '<div style="padding:12px;color:#64748b;font-size:12.5px">'+tr('Visual map available for site-directed mutagenesis designs.','地図表示はSDM設計時に生成されます。')+'</div>';
  const n = Math.max(1, v.cds_len), w = 960, h = 264, padL = 48, padR = 48, pw = w - padL - padR;
  const sx = bp => padL + (bp / n) * pw;
  let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">`;
  svg += `<rect width="${w}" height="${h}" rx="10" fill="#ffffff"/>`;
  svg += `<text x="${padL}" y="22" font-size="11.5" font-weight="700" fill="#0f172a">${tr('Coding Sequence','CDS配列')} (0 – ${n} bp · ${Math.floor(n/3)} aa)</text>`;

  if(LAYERS.sdm.gc && v.gc_profile && v.gc_profile.length >= 2){
    const gt = 36, gb = 72;
    svg += `<rect x="${padL}" y="${gt}" width="${pw}" height="${gb-gt}" fill="#f8fafc" stroke="#e2e8f0" rx="3"/>`;
    [60, 40].forEach(pct=>{
      const gy = gb - (pct/100)*(gb-gt);
      svg += `<line x1="${padL}" y1="${gy.toFixed(1)}" x2="${padL+pw}" y2="${gy.toFixed(1)}" stroke="#cbd5e1" stroke-dasharray="3,3" stroke-width="0.9"/>`;
      svg += `<text x="${padL-6}" y="${(gy+3).toFixed(1)}" text-anchor="end" font-size="8.5" fill="#64748b">${pct}%</text>`;
    });
    const d = v.gc_profile.map((p,i)=>(i===0?'M':'L')+sx(p[0]).toFixed(1)+','+(gb-(p[1]/100)*(gb-gt)).toFixed(1)).join(' ');
    svg += `<path d="${d}" fill="none" stroke="#0284c7" stroke-width="1.6"/>`;
    svg += `<text x="${padL}" y="${gt-5}" font-size="8.5" font-weight="700" fill="#0284c7">GC%</text>`;
  }

  const by = 124, bh = 16;
  svg += `<rect x="${padL}" y="${by}" width="${pw}" height="${bh}" rx="4" fill="#e2e8f0" stroke="#94a3b8"/>`;
  const step = n <= 300 ? 30 : n <= 900 ? 100 : Math.ceil(n/8/100)*100;
  for(let bp=0; bp<=n; bp+=step){
    const tx = sx(bp);
    svg += `<line x1="${tx.toFixed(1)}" y1="${by+bh}" x2="${tx.toFixed(1)}" y2="${by+bh+5}" stroke="#64748b"/>`;
    svg += `<text x="${tx.toFixed(1)}" y="${by+bh+15}" text-anchor="middle" font-size="8.5" fill="#475569">${bp}</text>`;
  }

  if(LAYERS.sdm.pri){
    if(v.overlap_end > v.overlap_start){
      const ox1 = sx(v.overlap_start), ox2 = sx(v.overlap_end);
      svg += `<rect x="${ox1.toFixed(1)}" y="${by-3}" width="${Math.max(5,ox2-ox1).toFixed(1)}" height="${bh+6}" rx="3" fill="#fef08a" stroke="#d97706" stroke-width="1.5" onmousemove="tipShow(evt,'${tr('Shared Overlap','共有オーバーラップ')}: ${v.overlap_start}..${v.overlap_end} bp (${v.overlap_end-v.overlap_start} bp, Tm ${v.overlap_tm}°C)')" onmouseout="tipHide()"/>`;
    }
    const mx = sx((v.codon_start + v.codon_end)/2);
    const mlbl = `${v.wt_aa}${v.residue}${v.mut_aa}`;
    svg += `<line x1="${mx.toFixed(1)}" y1="${by-28}" x2="${mx.toFixed(1)}" y2="${by+bh}" stroke="#dc2626" stroke-width="1.8"/>`;
    svg += `<rect x="${(mx-28).toFixed(1)}" y="${by-44}" width="56" height="16" rx="4" fill="#dc2626"/><text x="${mx.toFixed(1)}" y="${by-33}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#fff">${esc(mlbl)}</text>`;

    const fx1 = sx(v.fwd_start), fx2 = sx(v.fwd_end), fy = by - 12;
    svg += `<line x1="${fx1.toFixed(1)}" y1="${fy}" x2="${Math.max(fx1+4,fx2-5).toFixed(1)}" y2="${fy}" stroke="#0d9488" stroke-width="4.5" stroke-linecap="round" onmousemove="tipShow(evt,'Fwd: ${v.fwd_start+1}..${v.fwd_end} (${v.fwd_seq.length} nt, Tm ${v.fwd_tm}°C)')" onmouseout="tipHide()"/>`;
    svg += `<polygon points="${fx2.toFixed(1)},${fy} ${(fx2-6).toFixed(1)},${fy-4.5} ${(fx2-6).toFixed(1)},${fy+4.5}" fill="#0d9488"/>`;

    const rx1 = sx(v.rev_start), rx2 = sx(v.rev_end), ry = by + bh + 25;
    svg += `<line x1="${Math.min(rx2-4,rx1+5).toFixed(1)}" y1="${ry}" x2="${rx2.toFixed(1)}" y2="${ry}" stroke="#4f46e5" stroke-width="4.5" stroke-linecap="round" onmousemove="tipShow(evt,'Rev: ${v.rev_start+1}..${v.rev_end} (${v.rev_seq.length} nt, Tm ${v.rev_tm}°C)')" onmouseout="tipHide()"/>`;
    svg += `<polygon points="${rx1.toFixed(1)},${ry} ${(rx1+6).toFixed(1)},${ry-4.5} ${(rx1+6).toFixed(1)},${ry+4.5}" fill="#4f46e5"/>`;
  }

  if(LAYERS.sdm.rep){
    (v.homopolymers||[]).forEach(hp=>{
      const hx1 = sx(hp.start), hx2 = sx(hp.end);
      svg += `<rect x="${hx1.toFixed(1)}" y="${by+2}" width="${Math.max(3,hx2-hx1).toFixed(1)}" height="${bh-4}" fill="#f97316" onmousemove="tipShow(evt,'${hp.base}x${hp.length} @ ${hp.start}..${hp.end}')" onmouseout="tipHide()"/>`;
    });
    (v.repeats||[]).slice(0,12).forEach((rp,i)=>{
      const c1 = sx((rp.start1+rp.end1)/2), c2 = sx((rp.start2+rp.end2)/2);
      const ay = Math.min(h-36, by+bh+44 + (i%3)*11 + Math.min(24, Math.abs(c2-c1)*0.12));
      const col = rp.kind==='direct' ? '#2563eb' : '#dc2626';
      const dash = rp.kind==='direct' ? '' : 'stroke-dasharray="4,3"';
      svg += `<path d="M${c1.toFixed(1)},${by+bh} Q${((c1+c2)/2).toFixed(1)},${ay.toFixed(1)} ${c2.toFixed(1)},${by+bh}" fill="none" stroke="${col}" stroke-width="1.4" ${dash} opacity="0.8" onmousemove="tipShow(evt,'${rp.kind} repeat (${rp.length} bp): ${rp.start1}..${rp.end1} ↔ ${rp.start2}..${rp.end2}')" onmouseout="tipHide()"/>`;
    });
  }

  svg += renderSvgLegend([
    ['#0d9488', tr('Fwd primer','Fwdプライマー')],
    ['#4f46e5', tr('Rev primer','Revプライマー')],
    ['#d97706', tr('Shared overlap','重複領域')],
    ['#dc2626', tr('Mutation / Inv repeat','変異 / 逆位反復')],
    ['#2563eb', tr('Direct repeat','順方向反復')],
    ['#f97316', tr('GC/AT run','連続塩基')]
  ], padL, h - 14, 16);
  svg += '</svg>';
  return svg;
}

function renderSdmAlignmentSvg(v){
  if(!v) return '';
  const cds = v.wt_cds, n = cds.length;
  const winS = Math.max(0, Math.min(v.fwd_start, v.rev_start) - 8);
  const winE = Math.min(n, Math.max(v.fwd_end, v.rev_end) + 8);
  const span = Math.max(1, winE - winS), cw = 13.5, padL = 134, padR = 38;
  const w = Math.max(760, Math.ceil(padL + span * cw + padR)), h = 222;
  const comp = {A:'T',T:'A',C:'G',G:'C'};
  const mutSet = new Set((v.mutated_offsets||[]).map(o=>v.codon_start+o));
  const revRc = v.rev_seq.split('').reverse().map(b=>comp[b]||b).join('');

  let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" style="display:block" xmlns="http://www.w3.org/2000/svg">`;
  svg += `<rect width="${w}" height="${h}" rx="10" fill="#0f172a"/>`;
  if(v.overlap_end > v.overlap_start){
    const ox = padL + (v.overlap_start - winS)*cw, ow = (v.overlap_end - v.overlap_start)*cw;
    svg += `<rect x="${ox.toFixed(1)}" y="24" width="${ow.toFixed(1)}" height="156" rx="5" fill="#f59e0b" fill-opacity="0.14" stroke="#f59e0b" stroke-opacity="0.6" stroke-dasharray="4,3"/>`;
    svg += `<text x="${(ox+ow/2).toFixed(1)}" y="17" text-anchor="middle" font-size="10" font-weight="700" fill="#fbbf24">${tr('Shared Overlap','共有重複領域')} (${v.overlap_end-v.overlap_start} bp · Tm ${v.overlap_tm}°C)</text>`;
  }
  [[44,'Codon / AA','#94a3b8'],[68,"Fwd (5'→3')",'#2dd4bf'],[96,"Sense (5'→3')",'#e2e8f0'],[112,'Pairing','#64748b'],[128,"Anti (3'←5')",'#94a3b8'],[156,"Rev (3'←5')",'#818cf8']].forEach(([yy,t,c])=>{
    svg += `<text x="${padL-12}" y="${yy}" text-anchor="end" font-size="10.5" font-weight="700" fill="${c}" font-family="SF Mono,Menlo,Consolas,monospace">${t}</text>`;
  });
  const CODON = {TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',ATT:'I',ATC:'I',ATA:'I',ATG:'M',GTT:'V',GTC:'V',GTA:'V',GTG:'V',TCT:'S',TCC:'S',TCA:'S',TCG:'S',CCT:'P',CCC:'P',CCA:'P',CCG:'P',ACT:'T',ACC:'T',ACA:'T',ACG:'T',GCT:'A',GCC:'A',GCA:'A',GCG:'A',TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',AAT:'N',AAC:'N',AAA:'K',AAG:'K',GAT:'D',GAC:'D',GAA:'E',GAG:'E',TGT:'C',TGC:'C',TGA:'*',TGG:'W',CGT:'R',CGC:'R',CGA:'R',CGG:'R',AGT:'S',AGC:'S',AGA:'R',AGG:'R',GGT:'G',GGC:'G',GGA:'G',GGG:'G'};
  for(let ci=Math.floor(winS/3)*3; ci+3<=n && ci<winE; ci+=3){
    const xl = padL + Math.max(0, ci-winS)*cw, xr = padL + Math.min(span, ci+3-winS)*cw;
    if(xr-xl < cw*1.5) continue;
    const isMut = ci === v.codon_start;
    const aa = CODON[cds.slice(ci,ci+3)]||'?';
    const txt = isMut ? `${aa}${ci/3+1}→${v.mut_aa}` : aa;
    svg += `<rect x="${(xl+1).toFixed(1)}" y="31" width="${Math.max(16,xr-xl-2).toFixed(1)}" height="17" rx="3" fill="${isMut?'#dc2626':'#1e293b'}"/>`;
    svg += `<text x="${((xl+xr)/2).toFixed(1)}" y="43" text-anchor="middle" font-size="9.5" font-weight="700" fill="${isMut?'#fff':'#94a3b8'}" font-family="SF Mono,Menlo,Consolas,monospace">${txt}</text>`;
  }
  for(let i=winS; i<winE; i++){
    const x = padL + (i - winS + 0.5)*cw, wb = cds[i], ab = comp[wb]||'N';
    svg += `<text x="${x.toFixed(1)}" y="96" text-anchor="middle" font-size="12" font-weight="700" fill="${mutSet.has(i)?'#f87171':'#e2e8f0'}" font-family="SF Mono,Menlo,Consolas,monospace">${wb}</text>`;
    svg += `<text x="${x.toFixed(1)}" y="112" text-anchor="middle" font-size="10" fill="#475569" font-family="SF Mono,Menlo,Consolas,monospace">|</text>`;
    svg += `<text x="${x.toFixed(1)}" y="128" text-anchor="middle" font-size="12" fill="#94a3b8" font-family="SF Mono,Menlo,Consolas,monospace">${ab}</text>`;
    if(i >= v.fwd_start && i < v.fwd_end){
      const fb = v.fwd_seq[i - v.fwd_start], inOv = i >= v.overlap_start && i < v.overlap_end;
      const bg = mutSet.has(i) ? '#dc2626' : (inOv ? '#d97706' : '#0f766e');
      const fg = mutSet.has(i) || inOv ? '#ffffff' : '#ccfbf1';
      svg += `<rect x="${(x-cw/2+0.8).toFixed(1)}" y="55" width="${(cw-1.6).toFixed(1)}" height="17" rx="3" fill="${bg}"/><text x="${x.toFixed(1)}" y="68" text-anchor="middle" font-size="11.5" font-weight="700" fill="${fg}" font-family="SF Mono,Menlo,Consolas,monospace">${fb}</text>`;
      if(i === v.fwd_end-1 && (fb==='G'||fb==='C')) svg += `<circle cx="${x.toFixed(1)}" cy="63.5" r="7.5" fill="none" stroke="#4ade80" stroke-width="1.5"/>`;
    }
    if(i >= v.rev_start && i < v.rev_end){
      const rbTop = revRc[i - v.rev_start], rbBot = comp[rbTop]||'N', inOv = i >= v.overlap_start && i < v.overlap_end;
      const bg = mutSet.has(i) ? '#dc2626' : (inOv ? '#d97706' : '#4338ca');
      const fg = mutSet.has(i) || inOv ? '#ffffff' : '#e0e7ff';
      svg += `<rect x="${(x-cw/2+0.8).toFixed(1)}" y="143" width="${(cw-1.6).toFixed(1)}" height="17" rx="3" fill="${bg}"/><text x="${x.toFixed(1)}" y="156" text-anchor="middle" font-size="11.5" font-weight="700" fill="${fg}" font-family="SF Mono,Menlo,Consolas,monospace">${rbBot}</text>`;
      if(i === v.rev_start && (rbBot==='G'||rbBot==='C')) svg += `<circle cx="${x.toFixed(1)}" cy="151.5" r="7.5" fill="none" stroke="#4ade80" stroke-width="1.5"/>`;
    }
    if(i % 10 === 0) svg += `<text x="${x.toFixed(1)}" y="196" text-anchor="middle" font-size="9" fill="#64748b" font-family="SF Mono,Menlo,Consolas,monospace">${i+1}</text>`;
  }
  svg += `<text x="${padL}" y="213" font-size="9.5" fill="#94a3b8">${tr("Legend: Amber = Shared overlap · Red = Mutated codon · Teal/Indigo = Unique 3' arms · Green ring = 3' GC clamp","凡例: 橙 = 共有重複領域 · 赤 = 変異コドン · 青緑/藍 = 固有3'アーム · 緑丸 = 3' GCクランプ")}</text>`;
  svg += '</svg>';
  return svg;
}

function colorPrimerHtml(seq, isFwd, v){
  if(!v) return esc(seq);
  let out = '';
  for(let i=0; i<seq.length; i++){
    const ch = seq[i];
    const absPos = isFwd ? (v.fwd_start + i) : (v.rev_end - 1 - i);
    const isMut = absPos >= v.codon_start && absPos < v.codon_end && (v.mutated_offsets||[]).includes(absPos - v.codon_start);
    const inOv = absPos >= v.overlap_start && absPos < v.overlap_end;
    const isClamp = (i === seq.length - 1) && (ch==='G'||ch==='C');
    let cls = isFwd ? 'seg-arm-f' : 'seg-arm-r';
    if(inOv) cls = 'seg-ov';
    if(isMut) cls = 'seg-mut';
    if(isClamp && !isMut) cls += ' seg-clamp';
    out += `<span class="${cls}">${ch}</span>`;
  }
  return out;
}

function renderSdmPcrProgram(){
  const p = STATE.sdm_pcr;
  const box = document.getElementById('sdm-pcr-plan');
  if(!box || !p) return;
  box.innerHTML = `
    <div>
      <div class="lbl">${tr('Whole-Plasmid Cycling + DpnI','全プラスミドPCR + DpnI消化')} — ${esc(p.enzyme_label||'')} (${p.plasmid_bp} bp)</div>
      <pre style="margin-top:4px">${esc(p.program_text||'')}</pre>
    </div>
    <div>
      <div class="lbl">${tr('Reaction Mix','反応液組成')}</div>
      <pre style="margin-top:4px">${esc(p.mix_text||'')}</pre>
    </div>`;
}

async function updateSdmPcrProgram(){
  const d = STATE.sdm || {};
  const chk = d.checks || {};
  const tmF = chk.forward_arm_tm || chk.forward_tm || (d.primers && d.primers[0] && d.primers[0][2]) || 60.0;
  const tmR = chk.reverse_arm_tm || chk.reverse_tm || (d.primers && d.primers[1] && d.primers[1][2]) || 60.0;
  const py = await ensurePy();
  py.globals.set('_enz', document.getElementById('sdm-enz').value || 'kod_one');
  py.globals.set('_bp', parseInt(document.getElementById('sdm-bp').value, 10) || 5000);
  py.globals.set('_vol', parseFloat(document.getElementById('sdm-vol').value) || 25.0);
  py.globals.set('_tmf', Number(tmF));
  py.globals.set('_tmr', Number(tmR));
  const out = await py.runPythonAsync(`
import json
from clonebench import pcr
e = pcr.ENZYMES[_enz]
hifi = str(e.get("fidelity","")).startswith(("high","very"))
ta, two = pcr.ta_suggest(float(_tmf), float(_tmr), hifi=hifi)
ext = pcr.extension_time(_enz, max(500, int(_bp)))
prog = pcr.program(_enz, max(500, int(_bp)), ta=None if two else ta, twostep=two, whole_plasmid=True)
mix = pcr.reaction_mix(float(_vol), premix="2x" if "premix" in e.get("format","") else "unit")
json.dumps({"enzyme": _enz, "enzyme_label": e["label"], "plasmid_bp": int(_bp), "ta": ta, "twostep": two, "ext_sec": ext, "program_text": prog, "mix_text": mix})
`);
  STATE.sdm_pcr = JSON.parse(out);
  renderSdmPcrProgram();
}

function renderSdm(){
  const d = STATE.sdm || {};
  document.getElementById('sdm-out').textContent = STATE.sdm_txt || '';
  const chk = d.checks;
  const ok = chk ? chk.passed : !d.error;
  document.getElementById('sdm-gate').innerHTML = d.error
    ? `<div class="warn">⚠ ${esc(d.error)}</div>`
    : (ok
      ? `<div class="ok">✓ ${tr('All 7 primer thermodynamic &amp; specificity checks passed','全7項目の熱力学・特異性ゲートを通過しました')}</div>`
      : `<div class="warn">⚠ ${tr('Design notes / gate flags raised — inspect checks &amp; sequence below','設計上の注意フラグがあります — 下のゲートと配列を確認してください')}</div>`);

  document.getElementById('sdm-cds-svg').innerHTML = renderCdsMapSvg(d.viz);
  document.getElementById('sdm-aln-svg').innerHTML = renderSdmAlignmentSvg(d.viz);

  const plist = d.primers || [];
  document.getElementById('sdm-cards').innerHTML = plist.map((p,idx)=>`
    <div class="primer-card">
      <div class="sec-hdr" style="margin-bottom:4px">
        <strong style="font-size:12.5px">${esc(p[0])}</strong>
        <div class="row">
          <span style="font-family:monospace;font-size:12px;color:#475569">${p[1].length} nt · Tm ${p[2]} °C</span>
          <button class="btn lt sm" onclick="copyText('${escJs(p[1])}',this)">${tr("Copy 5'→3'",'配列コピー')}</button>
          <button class="btn add sm" onclick="addToCart('${escJs(p[0])}','${escJs(p[1])}','${escJs(p[2])}','SDM (${escJs(d.method||'sdm')})',this)">${tr('+ Add to Cart','+ カート追加')}</button>
        </div>
      </div>
      <div class="p-seq">5'-${colorPrimerHtml(p[1], idx===0, d.viz)}-3'</div>
    </div>`).join('');

  if(chk){
    const bars = [
      [tr('Forward full','Fwd 全長'), chk.forward_tm, '#0d9488'],
      [tr('Reverse full','Rev 全長'), chk.reverse_tm, '#4f46e5'],
      [tr("Fwd 3' arm","Fwd 3'アーム"), chk.forward_arm_tm, '#14b8a6'],
      [tr("Rev 3' arm","Rev 3'アーム"), chk.reverse_arm_tm, '#6366f1'],
      [tr('15 bp overlap','15 bp 重複'), chk.overlap_tm, '#d97706'],
    ];
    document.getElementById('sdm-tm-bars').innerHTML = bars.map(([lbl,val,col])=>`
      <div class="tm-row">
        <span style="width:120px;font-weight:600;color:#334155">${esc(lbl)}</span>
        <div class="tm-track"><div class="tm-fill" style="width:${Math.min(100,Math.max(5,(val/85)*100)).toFixed(1)}%;background:${col}"></div></div>
        <span style="width:64px;text-align:right;font-family:monospace;font-weight:700">${val} °C</span>
      </div>`).join('');

    const gList = [
      ['only_target_change', tr('Only target AA changed','標的アミノ酸のみ変異'), chk.only_target_change],
      ['single_site', tr("Unique 3' arm sites (1/1)","固有3'アーム (1/1箇所)"), chk.single_site],
      ['both_end_gc', tr("Both 3' GC clamp","両プライマー3' GCクランプ"), chk.both_end_gc],
      ['no_three_prime_self_dimer', tr("No 3' self-dimer","3'自己ダイマーなし"), chk.no_three_prime_self_dimer],
      ['tm_balanced', tr('Pair Tm balanced','プライマー間Tmバランス'), chk.tm_balanced],
      ['within_length_cap', tr('Length < 36 nt','長さ 36 nt 未満'), chk.within_length_cap],
      ['arms_match_wild_type', tr("3' arms match WT","3'アームWT一致"), chk.arms_match_wild_type],
    ];
    document.getElementById('sdm-gates').innerHTML = gList.map(([k,lbl,pass])=>`
      <div class="gate-item ${pass?'gate-pass':'gate-flag'}"><span>${esc(lbl)}</span><span>${pass?'PASS':'FLAG'}</span></div>`).join('');
  } else {
    document.getElementById('sdm-tm-bars').innerHTML = '';
    document.getElementById('sdm-gates').innerHTML = '';
  }
  renderSdmPcrProgram();
}

/* ==================== SHARED PLASMID / ASSEMBLY MAP ENGINE ==================== */
function renderPlasmidSvg(data, scope){
  const n = Math.max(1, data.length || 1);
  const circular = !!data.circular;
  const L = LAYERS[scope];
  const palette = ['#0f766e','#2563eb','#7c3aed','#0891b2','#059669','#4f46e5'];
  const frags = data.fragments || [];
  const juncs = data.junctions || [];
  const feats = data.features || [];
  const primers = data.primers || [];
  const orfs = data.orfs || [];
  const sites = (data.restriction_sites||[]).filter(s=>s.unique);
  const repeats = (data.repeats||[]).slice(0,18);
  const gcBins = data.gc_bins || [];

  if(!circular){
    const w = 960, h = 320, padL = 52, padR = 52, pw = w - padL - padR;
    const sx = bp => padL + (bp / n) * pw;
    let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">`;
    svg += `<rect width="${w}" height="${h}" rx="10" fill="#ffffff"/>`;
    svg += `<text x="${padL}" y="22" font-size="12" font-weight="700" fill="#0f172a">${esc(data.name||'Linear Construct')} · ${n} bp · ${data.gc_percent}% GC</text>`;
    if(L.gc && gcBins.length >= 2){
      const gt = 38, gb = 72;
      svg += `<rect x="${padL}" y="${gt}" width="${pw}" height="${gb-gt}" fill="#f8fafc" stroke="#e2e8f0" rx="3"/>`;
      const d = gcBins.map((g,i)=>(i===0?'M':'L')+(padL+(i+0.5)/gcBins.length*pw).toFixed(1)+','+(gb-(g/100)*(gb-gt)).toFixed(1)).join(' ');
      svg += `<path d="${d}" fill="none" stroke="#0284c7" stroke-width="1.6"/>`;
    }
    const by = 128;
    svg += `<rect x="${padL}" y="${by}" width="${pw}" height="18" rx="4" fill="#e2e8f0"/>`;
    frags.forEach((f,i)=>{
      const col = palette[i%palette.length], x1 = sx(f.start), x2 = sx(Math.min(n, f.start+f.length));
      svg += `<rect x="${x1.toFixed(1)}" y="${by}" width="${Math.max(4,x2-x1).toFixed(1)}" height="18" rx="3" fill="${col}" opacity="0.9" onmousemove="tipShow(evt,'${escJs(f.label)}: ${f.length} bp (${f.gc_percent}% GC)${f.flipped?' [flipped]':''}')" onmouseout="tipHide()"/>`;
      if(x2-x1 > 50) svg += `<text x="${((x1+x2)/2).toFixed(1)}" y="${by+12.5}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#fff">${esc(f.label+(f.flipped?' ↻':''))}</text>`;
    });
    if(L.feat){
      feats.forEach((ft,i)=>{
        const x1 = sx(ft.start), x2 = sx(Math.min(n, ft.end));
        svg += `<rect x="${x1.toFixed(1)}" y="${by+2}" width="${Math.max(4,x2-x1).toFixed(1)}" height="14" rx="3" fill="${ft.color||palette[i%palette.length]}" opacity="0.85" onmousemove="tipShow(evt,'${escJs(ft.name)} (${ft.start}..${ft.end})')" onmouseout="tipHide()"/>`;
      });
    }
    if(L.ov){
      juncs.forEach(j=>{
        const x1 = sx(j.start), x2 = sx(j.end);
        svg += `<rect x="${x1.toFixed(1)}" y="${by-4}" width="${Math.max(6,x2-x1).toFixed(1)}" height="26" rx="3" fill="#f59e0b" stroke="#fff" stroke-width="1.2" style="cursor:pointer" onclick="focusJunc('${escJs(j.id)}')" onmousemove="tipShow(evt,'${escJs(j.id)}: ${j.length} bp overlap · Tm ${j.tm}°C')" onmouseout="tipHide()"/>`;
        svg += `<text x="${((x1+x2)/2).toFixed(1)}" y="${by-10}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#b45309">${esc(j.id)} (${j.length}bp)</text>`;
      });
    }
    if(L.orf){
      orfs.slice(0,8).forEach(o=>{
        const x1 = sx(o.start), x2 = sx(Math.min(n,o.start+o.length));
        svg += `<rect x="${x1.toFixed(1)}" y="${by+23}" width="${Math.max(4,x2-x1).toFixed(1)}" height="6" rx="3" fill="#10b981" onmousemove="tipShow(evt,'ORF (${o.strand}): ${o.length} bp (${o.aa_len} aa)')" onmouseout="tipHide()"/>`;
      });
    }
    if(L.rep){
      repeats.forEach((rp,i)=>{
        const c1 = sx((rp.start1+rp.end1)/2), c2 = sx((rp.start2+rp.end2)/2);
        const col = rp.kind==='direct' ? '#2563eb' : '#dc2626', dash = rp.kind==='direct' ? '' : 'stroke-dasharray="4,3"';
        const ay = Math.min(h-36, by+42 + (i%3)*12 + Math.min(30, Math.abs(c2-c1)*0.14));
        svg += `<path d="M${c1.toFixed(1)},${by+18} Q${((c1+c2)/2).toFixed(1)},${ay.toFixed(1)} ${c2.toFixed(1)},${by+18}" fill="none" stroke="${col}" stroke-width="1.4" ${dash} opacity="0.8" onmousemove="tipShow(evt,'${rp.kind} repeat (${rp.length} bp): ${rp.start1}..${rp.end1} ↔ ${rp.start2}..${rp.end2}')" onmouseout="tipHide()"/>`;
      });
    }
    if(L.res){
      sites.slice(0,14).forEach((s,i)=>{
        const rx = sx(s.pos);
        svg += `<line x1="${rx.toFixed(1)}" y1="${by-15}" x2="${rx.toFixed(1)}" y2="${by}" stroke="#475569"/>`;
        svg += `<text x="${rx.toFixed(1)}" y="${by-19-(i%2)*10}" text-anchor="middle" font-size="8.5" fill="#334155">${esc(s.name)}</text>`;
      });
    }
    svg += '</svg>';
    return svg;
  }

  // Circular Plasmid Map (960 x 510)
  const w = 960, h = 510, cx = 315, cy = 255, R = 148;
  const ang = bp => (bp / n) * 2 * Math.PI - Math.PI / 2;
  const arc = (r, a0, da) => {
    const s = Math.min(da, 2*Math.PI - 1e-4), a1 = a0 + s;
    const x0 = cx + r*Math.cos(a0), y0 = cy + r*Math.sin(a0);
    const x1 = cx + r*Math.cos(a1), y1 = cy + r*Math.sin(a1);
    return `M ${x0.toFixed(2)} ${y0.toFixed(2)} A ${r} ${r} 0 ${s > Math.PI ? 1 : 0} 1 ${x1.toFixed(2)} ${y1.toFixed(2)}`;
  };
  let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">`;
  svg += `<rect width="${w}" height="${h}" rx="10" fill="#ffffff"/>`;
  svg += `<circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="#e2e8f0" stroke-width="16"/>`;

  if(L.gc && gcBins.length >= 12){
    const rGc = R - 46;
    const pts = gcBins.map((g,i)=>{
      const a = ((i+0.5)/gcBins.length)*2*Math.PI - Math.PI/2, rr = rGc + (g-50)*0.28;
      return `${(cx+rr*Math.cos(a)).toFixed(1)},${(cy+rr*Math.sin(a)).toFixed(1)}`;
    }).join(' ');
    svg += `<circle cx="${cx}" cy="${cy}" r="${rGc}" fill="none" stroke="#cbd5e1" stroke-dasharray="2,3" stroke-width="0.9"/>`;
    svg += `<polygon points="${pts}" fill="#0284c7" fill-opacity="0.13" stroke="#0284c7" stroke-width="1.2"/>`;
  }

  if(L.rep){
    const rRep = R - 20;
    repeats.forEach(rp=>{
      const a1 = ang((rp.start1+rp.end1)/2), a2 = ang((rp.start2+rp.end2)/2);
      const x1 = cx + rRep*Math.cos(a1), y1 = cy + rRep*Math.sin(a1), x2 = cx + rRep*Math.cos(a2), y2 = cy + rRep*Math.sin(a2);
      const col = rp.kind==='direct' ? '#2563eb' : '#dc2626', dash = rp.kind==='direct' ? '' : 'stroke-dasharray="4,3"';
      svg += `<path d="M${x1.toFixed(1)},${y1.toFixed(1)} Q${cx},${cy} ${x2.toFixed(1)},${y2.toFixed(1)}" fill="none" stroke="${col}" stroke-width="1.5" ${dash} opacity="0.76" onmousemove="tipShow(evt,'${rp.kind} repeat (${rp.length} bp): ${rp.start1}..${rp.end1} ↔ ${rp.start2}..${rp.end2}')" onmouseout="tipHide()"/>`;
    });
  }

  if(L.orf){
    orfs.slice(0,8).forEach(o=>{
      const a0 = ang(o.start), da = (o.length/n)*2*Math.PI;
      if(da > 0.04) svg += `<path d="${arc(R-24,a0,da)}" fill="none" stroke="#10b981" stroke-width="6" stroke-linecap="round" opacity="0.82" onmousemove="tipShow(evt,'ORF (${o.strand}, frame ${o.frame}): ${o.start}..${o.end} (${o.length} bp, ${o.aa_len} aa)')" onmouseout="tipHide()"/>`;
    });
  }

  frags.forEach((f,i)=>{
    const col = palette[i%palette.length], a0 = ang(f.start), da = Math.max(0.06,(f.length/n)*2*Math.PI);
    svg += `<path d="${arc(R,a0,da)}" fill="none" stroke="${col}" stroke-width="15" opacity="0.9" onmousemove="tipShow(evt,'${escJs(f.label)}: ${f.length} bp (${f.gc_percent}% GC)${f.flipped?' ↻ flipped':''}')" onmouseout="tipHide()"/>`;
  });

  if(L.feat){
    feats.forEach((ft,i)=>{
      const span = ft.end >= ft.start ? (ft.end - ft.start) : (n - ft.start + ft.end);
      const a0 = ang(ft.start), da = Math.max(0.05,(span/n)*2*Math.PI);
      const col = ft.color && ft.color.startsWith('#') ? ft.color : palette[i%palette.length];
      svg += `<path d="${arc(R,a0,da)}" fill="none" stroke="${col}" stroke-width="14" opacity="0.88" onmousemove="tipShow(evt,'${escJs(ft.name)} (${ft.direction}): ${ft.start}..${ft.end} (${span} bp)')" onmouseout="tipHide()"/>`;
    });
  }

  if(L.pri){
    primers.forEach(pr=>{
      if(pr.start==null) return;
      const a0 = ang(pr.start), da = Math.max(0.05,((pr.end-pr.start)/n)*2*Math.PI);
      svg += `<path d="${arc(R+12,a0,da)}" fill="none" stroke="#db2777" stroke-width="4" stroke-linecap="round" onmousemove="tipShow(evt,'Primer ${escJs(pr.name)}: ${pr.start}..${pr.end} (Tm ${pr.tm||'?'}°C)')" onmouseout="tipHide()"/>`;
    });
  }

  const jPlaced = [];
  if(L.ov){
    juncs.forEach(j=>{
      const a0 = ang(j.start), da = Math.max(0.08,(j.length/n)*2*Math.PI);
      svg += `<path d="${arc(R,a0,da)}" fill="none" stroke="#f59e0b" stroke-width="19" style="cursor:pointer" onclick="focusJunc('${escJs(j.id)}')" onmousemove="tipShow(evt,'${escJs(j.id)}: ${escJs(j.left_label)} → ${escJs(j.right_label)} (${j.length} bp, Tm ${j.tm}°C)')" onmouseout="tipHide()"/>`;
      svg += `<path d="${arc(R,a0,da)}" fill="none" stroke="#ffffff" stroke-width="2" style="pointer-events:none"/>`;
      let am = a0 + da/2;
      for(const pa of jPlaced){ if(Math.abs(((am-pa+Math.PI)%(2*Math.PI))-Math.PI) < 0.34) am += 0.25; }
      jPlaced.push(am);
      const x1 = cx+(R+10)*Math.cos(a0+da/2), y1 = cy+(R+10)*Math.sin(a0+da/2);
      const x2 = cx+(R+31)*Math.cos(am), y2 = cy+(R+31)*Math.sin(am);
      const anc = Math.cos(am)>=0.15 ? 'start' : (Math.cos(am)<=-0.15 ? 'end' : 'middle');
      svg += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#d97706" stroke-width="1.3"/>`;
      svg += `<text x="${(x2+(anc==='start'?4:anc==='end'?-4:0)).toFixed(1)}" y="${(y2+3).toFixed(1)}" text-anchor="${anc}" font-size="9.5" font-weight="700" fill="#b45309" style="cursor:pointer" onclick="focusJunc('${escJs(j.id)}')">${esc(j.id)}: ${j.length}bp (${j.tm}°C)</text>`;
    });
  }

  if(L.res){
    const sPlaced = [];
    sites.forEach(s=>{
      const a = ang(s.pos);
      if(sPlaced.some(pa=>Math.abs(((a-pa+Math.PI)%(2*Math.PI))-Math.PI) < 0.26)) return;
      if(jPlaced.some(ja=>Math.abs(((a-ja+Math.PI)%(2*Math.PI))-Math.PI) < 0.24)) return;
      if(sPlaced.length >= 14) return;
      sPlaced.push(a);
      const x1 = cx+(R+8)*Math.cos(a), y1 = cy+(R+8)*Math.sin(a), x2 = cx+(R+23)*Math.cos(a), y2 = cy+(R+23)*Math.sin(a);
      const anc = Math.cos(a)>=0.15 ? 'start' : (Math.cos(a)<=-0.15 ? 'end' : 'middle');
      svg += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#475569"/>`;
      svg += `<text x="${(x2+(anc==='start'?4:anc==='end'?-4:0)).toFixed(1)}" y="${(y2+3).toFixed(1)}" text-anchor="${anc}" font-size="8.8" fill="#334155" onmousemove="tipShow(evt,'${escJs(s.name)} (${escJs(s.site)}) @ ${s.pos+1} bp')" onmouseout="tipHide()">${esc(s.name)}</text>`;
    });
  }

  svg += `<circle cx="${cx}" cy="${cy}" r="46" fill="#ffffff" fill-opacity="0.92"/>`;
  svg += `<text x="${cx}" y="${cy-8}" text-anchor="middle" font-size="17.5" font-weight="800" fill="#0f172a">${n} bp</text>`;
  svg += `<text x="${cx}" y="${cy+11}" text-anchor="middle" font-size="11" fill="#475569">circular · ${data.gc_percent}% GC</text>`;

  const lx = 626; let ly = 56;
  svg += `<rect x="${lx-16}" y="34" width="302" height="442" rx="9" fill="#f8fafc" stroke="#e2e8f0"/>`;
  svg += `<text x="${lx}" y="${ly}" font-size="12" font-weight="700" fill="#0f172a">${tr('Map Elements &amp; Layers','マップ要素・レイヤー')}</text>`;
  ly += 24;
  const items = frags.length ? frags.map((f,i)=>[palette[i%palette.length], `${f.label}${f.flipped?' ↻':''} (${f.length} bp)`]) : feats.slice(0,6).map((f,i)=>[f.color||palette[i%palette.length], `${f.name} (${f.start}..${f.end})`]);
  items.slice(0,6).forEach(([c,t])=>{
    svg += `<rect x="${lx}" y="${ly-9}" width="11" height="11" rx="2" fill="${c}"/><text x="${lx+18}" y="${ly}" font-size="10.5" font-weight="600" fill="#1e293b">${esc(t)}</text>`;
    ly += 20;
  });
  ly += 8;
  const legRows = [
    ...(juncs.length ? [['#f59e0b', tr(`Overlap Junctions (${juncs.length})`, `重複接合部 (${juncs.length})`)]] : []),
    ...(primers.length ? [['#db2777', tr(`Mapped Primers (${primers.length})`, `プライマー (${primers.length})`)]] : []),
    ['#10b981', tr(`Predicted ORFs ≥150bp (${orfs.length})`, `予測ORF ≥150bp (${orfs.length})`)],
    ['#2563eb', tr(`Direct Repeats ≥12bp (${repeats.filter(x=>x.kind==='direct').length})`, `順方向反復 (${repeats.filter(x=>x.kind==='direct').length})`)],
    ['#dc2626', tr(`Inverted Repeats ≥12bp (${repeats.filter(x=>x.kind==='inverted').length})`, `逆位反復 (${repeats.filter(x=>x.kind==='inverted').length})`)],
    ['#0284c7', tr('Inner GC% Ring', '内側 GC% リング')],
    ['#475569', tr(`Unique Restriction Sites (${sites.length})`, `ユニーク制限酵素 (${sites.length})`)],
  ];
  legRows.forEach(([c,t])=>{
    svg += `<rect x="${lx}" y="${ly-9}" width="11" height="11" rx="2" fill="${c}"/><text x="${lx+18}" y="${ly}" font-size="10.5" fill="#334155">${esc(t)}</text>`;
    ly += 21;
  });
  svg += '</svg>';
  return svg;
}

function focusJunc(id){
  const el = document.getElementById('junc-'+id);
  if(!el) return;
  document.querySelectorAll('.junc-card').forEach(c=>c.classList.remove('hl'));
  el.classList.add('hl');
  el.scrollIntoView({behavior:'smooth', block:'center'});
}

function renderRepeatTable(repeats){
  if(!repeats || !repeats.length) return `<div style="color:#166534;font-weight:600;font-size:13px">✓ ${tr('No exact internal repeats ≥ 12 bp detected.','12 bp以上の内部反復配列は検出されませんでした。')}</div>`;
  return `<table><thead><tr><th>${tr('Kind','種類')}</th><th>${tr('Length','長さ')}</th><th>${tr('Site 1','位置1')}</th><th>${tr('Site 2','位置2')}</th><th>${tr('Sequence','配列')}</th></tr></thead><tbody>` +
    repeats.map(rp=>`<tr><td><span style="color:${rp.kind==='direct'?'#2563eb':'#dc2626'};font-weight:700">${esc(rp.kind)}</span></td><td>${rp.length} bp</td><td>${rp.start1}..${rp.end1}</td><td>${rp.start2}..${rp.end2}</td><td style="font-family:monospace;word-break:break-all">${esc(rp.seq.slice(0,40))}</td></tr>`).join('') +
    '</tbody></table>';
}

/* ==================== TAB 5: ASSEMBLY RENDERING ==================== */
function addInsertBox(val, label){
  const wrap = document.getElementById('inserts-wrap');
  const idx = wrap.children.length + 1;
  const div = document.createElement('div');
  div.className = 'ins-box';
  div.innerHTML = `<div class="sec-hdr" style="margin-bottom:4px">
    <span style="font-size:12px;font-weight:700;color:#475569">${esc(label || ('Insert '+idx))}</span>
    <div class="row">
      <label class="btn lt sm">${tr('📂 Load File','📂 読込')}<input type="file" accept=".fa,.fasta,.fna,.txt" style="display:none" onchange="loadSeqIntoEl(this,this.closest('.ins-box').querySelector('textarea'))"></label>
      <button class="btn lt sm" onclick="removeInsertBox(this)">✕</button>
    </div>
  </div>
  <textarea class="ins-seq" style="height:68px;margin-bottom:0">${esc(val||'')}</textarea>`;
  wrap.appendChild(div);
}
function removeInsertBox(btn){
  const wrap = document.getElementById('inserts-wrap');
  if(wrap.children.length <= 1) return;
  btn.closest('.ins-box').remove();
}
function setInsertBoxes(list){
  const wrap = document.getElementById('inserts-wrap');
  wrap.innerHTML = '';
  (list||['']).forEach((v,i)=>addInsertBox(v, tr(`Insert ${i+1}`,`インサート ${i+1}`)));
}

function renderAsm(){
  const a = STATE.asm || {};
  if(a.error){
    document.getElementById('asm-gate').innerHTML = `<div class="warn">⚠ ${esc(a.error)}</div>`;
    document.getElementById('asm-stats').innerHTML = '';
    document.getElementById('asm-map-svg').innerHTML = '';
    document.getElementById('asm-juncs').innerHTML = '';
    document.getElementById('asm-repeats').innerHTML = '';
    document.getElementById('asm-out').textContent = '';
    return;
  }
  const viz = a.viz || {};
  const juncs = viz.junctions || [];
  const reps = viz.repeats || [];
  document.getElementById('asm-gate').innerHTML = `<div class="ok">✓ ${tr(`Assembly verified: ${a.length} bp (${a.gc_percent}% GC), ${a.fragments} fragments, overlaps ${JSON.stringify(a.joins)} bp`,`アセンブリ検証完了: ${a.length} bp (GC ${a.gc_percent}%)・${a.fragments}断片・重複長 ${JSON.stringify(a.joins)} bp`)}</div>`;
  document.getElementById('asm-stats').innerHTML = [
    [tr('Topology','形状'), a.circular?'circular':'linear'],
    [tr('Product Length','産物長'), `${a.length} bp`],
    [tr('GC Content','GC含量'), `${a.gc_percent}%`],
    [tr('Fragments','断片数'), `${a.fragments}`],
    [tr('Overlaps','接合部'), `${(a.joins||[]).join(', ')} bp`],
    [tr('Internal Repeats','内部反復'), `${reps.length}`],
  ].map(([l,v])=>`<div class="card"><div class="lbl">${esc(l)}</div><div class="val">${esc(v)}</div></div>`).join('');

  document.getElementById('asm-map-svg').innerHTML = renderPlasmidSvg({
    name: tr('Assembled Construct','アセンブリ産物'),
    length: a.length, circular: a.circular, gc_percent: a.gc_percent,
    fragments: viz.fragments, junctions: juncs, orfs: viz.orfs,
    restriction_sites: viz.restriction_sites, repeats: reps, gc_bins: viz.gc_bins,
  }, 'asm');

  const comp = {A:'T',T:'A',C:'G',G:'C'};
  document.getElementById('asm-juncs').innerHTML = juncs.map(j=>{
    const lf = j.left_flank||'', sj = j.seq||'', rf = j.right_flank||'';
    const top = `<span style="color:#64748b">${esc(lf)}</span><span style="background:#fef08a;color:#92400e;font-weight:700;padding:1px 3px;border-radius:3px">${esc(sj)}</span><span style="color:#64748b">${esc(rf)}</span>`;
    const botAll = (lf+sj+rf).split('').map(b=>comp[b]||'N').join('');
    const bot = `<span style="color:#64748b">${esc(botAll.slice(0,lf.length))}</span><span style="background:#fde68a;color:#78350f;font-weight:700;padding:1px 3px;border-radius:3px">${esc(botAll.slice(lf.length,lf.length+sj.length))}</span><span style="color:#64748b">${esc(botAll.slice(lf.length+sj.length))}</span>`;
    const pipes = '|'.repeat(lf.length+sj.length+rf.length);
    return `<div class="junc-card" id="junc-${esc(j.id)}">
      <div class="sec-hdr" style="margin-bottom:4px">
        <strong style="font-size:12.5px">${esc(j.id)}: ${esc(j.left_label)} → ${esc(j.right_label)}</strong>
        <span style="font-family:monospace;font-size:12px;color:#475569">pos ${j.start}..${j.end} · ${j.length} bp · Tm ${j.tm} °C · ${j.gc_percent}% GC${j.homopolymer?' · ⚠ poly-run':''}${j.self_dimer?' · ⚠ self-dimer':''}</span>
      </div>
      <div class="junc-aln">5' ${top} 3'\n   <span style="color:#475569">${pipes}</span>\n3' ${bot} 5'</div>
    </div>`;
  }).join('');

  document.getElementById('asm-repeats').innerHTML = renderRepeatTable(reps);
  renderStoichTable();
  document.getElementById('asm-out').textContent = a.product || '';
}

function renderStoichTable(){
  const s = STATE.stoich;
  if(!s) return;
  const rows = [
    [tr('Linear Vector (1x)','直鎖ベクター (1x)'), `${s.vector.bp} bp`, `${(s.vector.pmol*1000).toFixed(1)} fmol`, `${s.vector.ng.toFixed(1)} ng`],
    ...s.inserts.map((ins,i)=>[tr(`Insert ${i+1}`,`インサート ${i+1}`), `${ins.bp} bp`, `${(ins.pmol*1000).toFixed(1)} fmol`, `${ins.ng.toFixed(1)} ng`]),
    [tr('Total DNA','合計 DNA'), `${(STATE.asm&&STATE.asm.length)?STATE.asm.length:s.vector.bp + s.inserts.reduce((a,b)=>a+b.bp,0)} bp`, '—', `${s.total_ng.toFixed(1)} ng`]
  ];
  document.getElementById('asm-stoich').innerHTML = `<table><thead><tr><th>${tr('Fragment','断片')}</th><th>${tr('Length','塩基長')}</th><th>${tr('Moles','モル数')}</th><th>${tr('Mass','質量')}</th></tr></thead><tbody>` +
    rows.map(r=>`<tr><td>${esc(r[0])}</td><td style="font-family:monospace">${esc(r[1])}</td><td style="font-family:monospace">${esc(r[2])}</td><td style="font-family:monospace;font-weight:700">${esc(r[3])}</td></tr>`).join('') +
    '</tbody></table>';
}

function sendAsmToSeqPlan(){
  if(!STATE.asm || !STATE.asm.product) return;
  document.getElementById('seqplan-in').value = STATE.asm.product;
  document.getElementById('seqplan-topo').value = STATE.asm.circular ? 'circular' : 'linear';
  sw('seqplan');
  runSeqPlan();
}

/* ==================== TAB 6: PLASMID MAP RENDERING ==================== */
function renderPlasmidMap(){
  const p = STATE.plasmid || {};
  if(p.error){
    document.getElementById('map-stats').innerHTML = `<div class="warn">⚠ ${esc(p.error)}</div>`;
    document.getElementById('map-main-svg').innerHTML = '';
    document.getElementById('map-tables').innerHTML = '';
    return;
  }
  const reps = p.repeats || [];
  const sites = (p.restriction_sites||[]).filter(s=>s.unique);
  document.getElementById('map-stats').innerHTML = [
    [tr('Construct','配列名'), p.name||'Plasmid'],
    [tr('Length','塩基長'), `${p.length} bp`],
    [tr('Topology','形状'), p.circular?'circular':'linear'],
    [tr('GC Content','GC含量'), `${p.gc_percent}%`],
    [tr('Repeats ≥12bp','反復配列'), `${reps.length}`],
    [tr('Unique Sites','ユニーク部位'), `${sites.length}`],
  ].map(([l,v])=>`<div class="card"><div class="lbl">${esc(l)}</div><div class="val" style="font-size:14.5px">${esc(v)}</div></div>`).join('');

  document.getElementById('map-main-svg').innerHTML = renderPlasmidSvg(p, 'map');

  const orfTbl = (p.orfs||[]).length ? `<table><thead><tr><th>Strand</th><th>Range</th><th>Length</th><th>Protein</th></tr></thead><tbody>` +
    p.orfs.map(o=>`<tr><td>${esc(o.strand)} (F${o.frame})</td><td>${o.start}..${o.end}</td><td>${o.length} bp</td><td>${o.aa_len} aa</td></tr>`).join('') + '</tbody></table>' : `<div style="font-size:12.5px;color:#64748b">${tr('No ORFs ≥ 150 bp.','150 bp以上のORFなし。')}</div>`;
  const siteTbl = (p.restriction_sites||[]).length ? `<table><thead><tr><th>Enzyme</th><th>Site</th><th>Count</th><th>Positions (0-based)</th></tr></thead><tbody>` +
    p.restriction_sites.map(s=>`<tr><td><strong>${esc(s.name)}</strong></td><td style="font-family:monospace">${esc(s.site)}</td><td>${s.unique?'<span style="color:#166534;font-weight:700">1 (unique)</span>':s.count}</td><td style="font-family:monospace">${s.positions.join(', ')}</td></tr>`).join('') + '</tbody></table>' : '';
  const featTbl = (p.features||[]).length ? `<table><thead><tr><th>Feature</th><th>Dir</th><th>Range</th></tr></thead><tbody>` +
    p.features.map(f=>`<tr><td>${esc(f.name)}</td><td>${esc(f.direction)}</td><td>${f.start}..${f.end}</td></tr>`).join('') + '</tbody></table>' : '';
  const priTbl = (p.primers||[]).length ? `<table><thead><tr><th>Primer</th><th>Range</th><th>Tm</th><th>Sequence</th><th></th></tr></thead><tbody>` +
    p.primers.map(pr=>`<tr><td><strong>${esc(pr.name)}</strong></td><td style="font-family:monospace">${pr.start}..${pr.end} (${esc(pr.strand||'+')})</td><td style="font-family:monospace">${esc(pr.tm||'—')}°C</td><td style="font-family:monospace;font-size:11.5px;word-break:break-all">${esc(pr.seq)}</td><td><button class="btn add sm" onclick="addToCart('${escJs(pr.name)}','${escJs(pr.seq)}','${escJs(pr.tm||'')}','Plasmid Map',this)">+</button></td></tr>`).join('') + '</tbody></table>' : '';

  document.getElementById('map-tables').innerHTML = `
    <div style="margin-bottom:12px"><strong>${tr('Internal Repeats (≥ 12 bp)','内部反復配列 (12 bp以上)')}</strong>${renderRepeatTable(reps)}</div>
    <div style="margin-bottom:12px"><strong>${tr('Predicted ORFs (≥ 150 bp)','予測 ORF (150 bp以上)')}</strong>${orfTbl}</div>
    ${priTbl ? `<div style="margin-bottom:12px"><strong>${tr('Mapped Primers','マップされたプライマー')}</strong>${priTbl}</div>`:''}
    ${featTbl ? `<div style="margin-bottom:12px"><strong>${tr('Annotated Features','アノテーション特徴領域')}</strong>${featTbl}</div>`:''}
    ${siteTbl ? `<div><strong>${tr('Restriction Sites','制限酵素サイト')}</strong>${siteTbl}</div>`:''}
  `;
}

function sendPlasmidToSeqPlan(){
  const p = STATE.plasmid || {};
  const seqVal = p.sequence || document.getElementById('map-seq-in').value.trim();
  if(!seqVal){
    alert(tr('Load or analyze a plasmid sequence first.','先にプラスミド配列を読み込んでください。'));
    return;
  }
  document.getElementById('seqplan-in').value = seqVal;
  document.getElementById('seqplan-topo').value = p.circular === false ? 'linear' : 'circular';
  sw('seqplan');
  runSeqPlan();
}

function renderAll(){ renderPcr(); renderTag(); renderSeqPlan(); renderSdm(); renderAsm(); renderPlasmidMap(); }

/* ==================== PYODIDE WASM ENGINE ==================== */
async function ensurePy(){
  if(pyReady) return pyReady;
  pyReady = (async()=>{
    const s = document.createElement('script');
    s.src = 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js';
    document.head.appendChild(s);
    await new Promise((r,j)=>{ s.onload=r; s.onerror=j; });
    const py = await loadPyodide();
    py.FS.mkdirTree('/app/clonebench');
    for(const [k,v] of Object.entries(VFS)) py.FS.writeFile('/app/clonebench/'+k, v);
    const metaJson = await py.runPythonAsync(`
import json, sys
sys.path.insert(0,'/app')
import clonebench
from clonebench import pcr, primers
def _np(m):
    out = []
    for k, v in (m or {}).items():
        if isinstance(v, dict):
            out.append({"key": str(k), "label": str(v.get("label") or v.get("name") or k), "aa": str(v.get("aa") or v.get("seq") or "")})
        elif isinstance(v, (tuple, list)):
            out.append({"key": str(k), "label": str(v[0] if v else k), "aa": str(v[1] if len(v)>1 else "")})
        else:
            lbl = f"{k} ({v})" if v else str(k)
            out.append({"key": str(k), "label": lbl, "aa": str(v or "")})
    return out
re_raw = getattr(primers, "RE_SITES", None) or {}
meta = {
    "re_sites": [{"name": k, "site": v[0], "clamp": v[1]} for k, v in re_raw.items()],
    "enzymes": [{"key": k, "label": e.get("label", k), "ext_c": e.get("ext_c", 68)} for k, e in pcr.ENZYMES.items()],
    "tag_presets": _np(getattr(primers, "TAG_PRESETS", None)),
    "cleavage_presets": _np(getattr(primers, "CLEAVAGE_PRESETS", None)),
    "linker_presets": _np(getattr(primers, "LINKER_PRESETS", None)),
    "has_pcr": hasattr(primers, "amplify_pcr"),
    "has_tag": hasattr(primers, "add_tag_primers"),
    "has_seqplan": hasattr(primers, "sequencing_plan"),
}
json.dumps(meta)
`);
    try{
      const pm = JSON.parse(metaJson);
      if(pm.re_sites && pm.re_sites.length) STATE.meta.re_sites = pm.re_sites;
      if(pm.enzymes && pm.enzymes.length) STATE.meta.enzymes = pm.enzymes;
      if(pm.tag_presets && pm.tag_presets.length){
        if(!pm.tag_presets.some(t=>t.key==='custom')) pm.tag_presets.push({key:'custom', label:'Custom AA...', aa:''});
        STATE.meta.tag_presets = pm.tag_presets;
      }
      if(pm.cleavage_presets && pm.cleavage_presets.length) STATE.meta.cleavage_presets = pm.cleavage_presets;
      if(pm.linker_presets && pm.linker_presets.length) STATE.meta.linker_presets = pm.linker_presets;
      STATE.meta.has_pcr = pm.has_pcr;
      STATE.meta.has_tag = pm.has_tag;
      STATE.meta.has_seqplan = pm.has_seqplan;
      refreshMetaSelects();
    }catch(e){}

    const pill = document.getElementById('wasm-pill');
    pill.classList.add('ready');
    pill.setAttribute('data-en','🟢 Local Python 3.12 WASM Ready (0 bytes uploaded)');
    pill.setAttribute('data-ja','🟢 ローカル Python WASM 稼働中（外部送信ゼロ）');
    pill.textContent = pill.getAttribute('data-'+LANG);
    return py;
  })();
  return pyReady;
}

async function runSdm(){
  const py = await ensurePy();
  py.globals.set('_cds', document.getElementById('cds-in').value);
  py.globals.set('_res', parseInt(document.getElementById('res-in').value,10));
  py.globals.set('_aa', document.getElementById('aa-in').value.trim().toUpperCase());
  py.globals.set('_meth', document.getElementById('meth-in').value);
  py.globals.set('_cod', document.getElementById('codon-in').value.trim().toUpperCase());
  py.globals.set('_ctx', document.getElementById('ctx-in').value);
  const out = await py.runPythonAsync(`
import json
from clonebench import primers
try:
    d = primers.site_directed(
        primers.read_fasta_arg(_cds), int(_res), _aa, _meth,
        codon=(_cod or None), full_context=(_ctx.strip() or None)
    )
    res = json.dumps({"ok": True, "d": d, "txt": primers.format_design(d)})
except Exception as e:
    res = json.dumps({"ok": False, "err": str(e), "txt": "cannot design: " + str(e)})
res
`);
  const r = JSON.parse(out);
  STATE.sdm = r.ok ? r.d : {error: r.err, checks:{passed:false}};
  STATE.sdm_txt = r.txt;
  if(r.ok && r.d.viz && r.d.viz.context_len > 500){
    document.getElementById('sdm-bp').value = r.d.viz.context_len;
  }
  await updateSdmPcrProgram();
  renderSdm();
}

async function runAsm(){
  const py = await ensurePy();
  const insArr = Array.from(document.querySelectorAll('#inserts-wrap .ins-seq')).map(t=>t.value);
  py.globals.set('_vec', document.getElementById('vec-in').value);
  py.globals.set('_ins_json', JSON.stringify(insArr));
  py.globals.set('_circ', document.getElementById('asm-topo').value === 'circular');
  py.globals.set('_min_ov', parseInt(document.getElementById('asm-min').value, 10) || 15);
  py.globals.set('_mix_ng', parseFloat(document.getElementById('mix-ng').value) || 150.0);
  py.globals.set('_mix_rat', parseFloat(document.getElementById('mix-rat').value) || 2.0);
  const out = await py.runPythonAsync(`
import json
from clonebench import assembly, cloning, primers
try:
    v = assembly.clean(primers.read_fasta_arg(_vec))
    ins_list = [assembly.clean(primers.read_fasta_arg(x)) for x in json.loads(_ins_json) if x.strip()]
    r = assembly.assemble(v, ins_list, minimum=int(_min_ov), circular=bool(_circ))
    st = cloning.ratio_at_fixed_total(len(v), [len(x) for x in ins_list], float(_mix_ng), float(_mix_rat))
    res = json.dumps({"asm": r, "stoich": st})
except Exception as e:
    res = json.dumps({"asm": {"error": str(e)}})
res
`);
  const parsed = JSON.parse(out);
  STATE.asm = parsed.asm;
  if(parsed.stoich) STATE.stoich = parsed.stoich;
  renderAsm();
}

async function updateStoich(){
  if(!STATE.asm || STATE.asm.error || !STATE.asm.viz) return;
  const frags = STATE.asm.viz.fragments || [];
  if(frags.length < 2) return;
  const py = await ensurePy();
  py.globals.set('_vbp', frags[0].length);
  py.globals.set('_ibps', JSON.stringify(frags.slice(1).map(f=>f.length)));
  py.globals.set('_ng', parseFloat(document.getElementById('mix-ng').value) || 150.0);
  py.globals.set('_rat', parseFloat(document.getElementById('mix-rat').value) || 2.0);
  const out = await py.runPythonAsync("import json; from clonebench import cloning; json.dumps(cloning.ratio_at_fixed_total(int(_vbp), json.loads(_ibps), float(_ng), float(_rat)))");
  STATE.stoich = JSON.parse(out);
  renderStoichTable();
}

function loadAsmDemo(which){
  if(which === 3){
    document.getElementById('vec-in').value = STATE.demo3.vector;
    setInsertBoxes(STATE.demo3.inserts);
    document.getElementById('asm-topo').value = 'circular';
    STATE.asm = STATE.demo3.asm;
    STATE.stoich = STATE.demo3.stoich;
    renderAsm();
  } else {
    document.getElementById('vec-in').value = STATE.demo2.vector;
    setInsertBoxes(STATE.demo2.inserts);
    document.getElementById('asm-topo').value = 'circular';
    runAsm();
  }
}

function downloadAsmFasta(){
  if(!STATE.asm || !STATE.asm.product) return;
  const fa = `>clonebench_assembled_${STATE.asm.length}bp_${STATE.asm.circular?'circular':'linear'}\n${STATE.asm.product}\n`;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([fa], {type:'text/plain'}));
  a.download = 'clonebench_assembled.fasta'; a.click();
}

async function runPlasmidMap(){
  const raw = document.getElementById('map-seq-in').value;
  const circ = document.getElementById('map-topo').value === 'circular';
  const py = await ensurePy();
  py.globals.set('_raw_seq', raw);
  py.globals.set('_circ', circ);
  const out = await py.runPythonAsync(`
import json
from clonebench import assembly, primers
s = assembly.clean(primers.read_fasta_arg(_raw_seq))
if not s:
    res = json.dumps({"error": "No valid DNA bases found"})
else:
    an = assembly.analyze_plasmid(s, circular=bool(_circ))
    an["name"] = "Custom Sequence"
    an["sequence"] = s
    res = json.dumps(an)
res
`);
  STATE.plasmid = JSON.parse(out);
  renderPlasmidMap();
}

async function handlePlasmidFile(file){
  if(!file) return;
  if(file.name.toLowerCase().endsWith('.dna')){
    const py = await ensurePy();
    py.globals.set('_dna_bytes', new Uint8Array(await file.arrayBuffer()));
    py.globals.set('_fname', file.name);
    const out = await py.runPythonAsync(`
import json, os, tempfile
from clonebench import assembly, snapgene
p = tempfile.mktemp('.dna')
open(p,'wb').write(bytes(_dna_bytes))
sg = snapgene.parse(p); os.remove(p)
if not sg.get("sequence"):
    res = json.dumps({"error": "; ".join(sg.get("parse_errors") or ["Not a valid .dna file"])})
else:
    seq_s = sg["sequence"]
    circ = sg.get("topology") == "circular"
    an = assembly.analyze_plasmid(seq_s, circular=circ)
    an["name"] = _fname
    an["sequence"] = seq_s
    an["features"] = sg.get("feature_list", [])
    primers_mapped = []
    dbl = (seq_s + seq_s) if circ else seq_s
    n = len(seq_s)
    for nm, pseq, tm in sg.get("primers", []):
        clean_p = assembly.clean(pseq)
        idx = dbl.find(clean_p) if clean_p else -1
        if idx >= 0 and idx < n:
            primers_mapped.append({"name": nm, "seq": pseq, "tm": tm, "start": idx, "end": (idx+len(clean_p))%n or n, "strand": "+"})
        else:
            rc = assembly.revcomp(clean_p) if clean_p else ""
            idx2 = dbl.find(rc) if rc else -1
            if idx2 >= 0 and idx2 < n:
                primers_mapped.append({"name": nm, "seq": pseq, "tm": tm, "start": idx2, "end": (idx2+len(rc))%n or n, "strand": "-"})
    an["primers"] = primers_mapped
    res = json.dumps(an)
res
`);
    STATE.plasmid = JSON.parse(out);
    if(STATE.plasmid.sequence) document.getElementById('map-seq-in').value = STATE.plasmid.sequence;
    document.getElementById('map-topo').value = STATE.plasmid.circular ? 'circular' : 'linear';
    renderPlasmidMap();
  } else {
    document.getElementById('map-seq-in').value = parseFastaText(await file.text());
    runPlasmidMap();
  }
}

function loadPlasmidDemo(){
  const a3 = STATE.demo3.asm;
  document.getElementById('map-seq-in').value = a3.product;
  document.getElementById('map-topo').value = 'circular';
  STATE.plasmid = {
    ...a3.viz, length: a3.length, circular: a3.circular, gc_percent: a3.gc_percent,
    name: 'pDemo_3Frag_Assembled', sequence: a3.product,
    features: a3.viz.fragments.map((f,i)=>({name:f.label, type:'fragment', direction:f.flipped?'-':'+', start:f.start, end:f.end, color:['#0f766e','#2563eb','#7c3aed'][i%3]})),
    primers: a3.viz.junctions.map(j=>({name:j.id+' overlap', seq:j.seq, tm:String(j.tm), start:j.start, end:j.end, strand:'+'}))
  };
  renderPlasmidMap();
}

async function exportHtml(){
  let htmlStr = '', fn = 'clonebench_report.html';
  if(TAB==='pcr'){
    const py = await ensurePy();
    py.globals.set('_d_json', JSON.stringify(STATE.pcr||{}));
    htmlStr = await py.runPythonAsync("import json; from clonebench import primers\nd = json.loads(_d_json)\nprimers.render_pcr_html(d) if hasattr(primers,'render_pcr_html') and d and not d.get('error') else '<html><body><pre>'+json.dumps(d,indent=2)+'</pre></body></html>'");
    fn = 'clonebench_pcr_report.html';
  } else if(TAB==='tag'){
    const py = await ensurePy();
    py.globals.set('_d_json', JSON.stringify(STATE.tag||{}));
    htmlStr = await py.runPythonAsync("import json; from clonebench import primers\nd = json.loads(_d_json)\nprimers.render_tag_html(d) if hasattr(primers,'render_tag_html') and d and not d.get('error') else '<html><body><pre>'+json.dumps(d,indent=2)+'</pre></body></html>'");
    fn = 'clonebench_tag_report.html';
  } else if(TAB==='seqplan'){
    const py = await ensurePy();
    py.globals.set('_d_json', JSON.stringify(STATE.seqplan||{}));
    htmlStr = await py.runPythonAsync("import json; from clonebench import primers\nd = json.loads(_d_json)\nprimers.render_seqplan_html(d) if hasattr(primers,'render_seqplan_html') and d and not d.get('error') else '<html><body><pre>'+json.dumps(d,indent=2)+'</pre></body></html>'");
    fn = 'clonebench_seqplan_report.html';
  } else if(TAB==='sdm'){
    const py = await ensurePy();
    py.globals.set('_d_json', JSON.stringify(STATE.sdm));
    htmlStr = await py.runPythonAsync("import json; from clonebench.primers import render_design_html; render_design_html(json.loads(_d_json))");
    fn = 'clonebench_primers_report.html';
  } else if(TAB==='asm'){
    const py = await ensurePy();
    py.globals.set('_a_json', JSON.stringify(STATE.asm));
    htmlStr = await py.runPythonAsync("import json; from clonebench.assembly import render_assembly_html; render_assembly_html(json.loads(_a_json))");
    fn = 'clonebench_assembly_report.html';
  } else {
    const svg = document.querySelector('#map-main-svg svg');
    const tbl = document.getElementById('map-tables').innerHTML;
    const p = STATE.plasmid || {};
    htmlStr = `<!doctype html><html><head><meta charset="utf-8"><title>${esc(p.name||'Plasmid Map')}</title><style>body{font-family:sans-serif;background:#f8fafc;padding:24px;color:#0f172a}.wrap{max-width:1020px;margin:0 auto;background:#fff;padding:20px;border-radius:12px;border:1px solid #cbd5e1}table{width:100%;border-collapse:collapse;font-size:12.5px;margin:8px 0}th,td{padding:6px 10px;border-bottom:1px solid #e2e8f0;text-align:left}</style></head><body><div class="wrap"><h2>${esc(p.name||'Plasmid Map')} (${p.length||0} bp, ${p.circular?'circular':'linear'})</h2><div style="margin:14px 0">${svg?svg.outerHTML:''}</div>${tbl}</div></body></html>`;
    fn = 'clonebench_plasmid_map.html';
  }
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([htmlStr], {type:'text/html'}));
  a.download = fn; a.click();
}

const dz = document.getElementById('dna-drop');
dz.addEventListener('dragover', e=>{ e.preventDefault(); dz.classList.add('drag'); });
dz.addEventListener('dragleave', ()=>dz.classList.remove('drag'));
dz.addEventListener('drop', e=>{ e.preventDefault(); dz.classList.remove('drag'); if(e.dataTransfer.files[0]) handlePlasmidFile(e.dataTransfer.files[0]); });

loadCart();
refreshMetaSelects();
togglePcrMode();
toggleTagStrategy();
toggleSeqPlanMode();
setInsertBoxes(STATE.demo2.inserts);
document.getElementById('map-seq-in').value = (STATE.plasmid && STATE.plasmid.sequence) || '';
document.getElementById('seqplan-in').value = (STATE.plasmid && STATE.plasmid.sequence) || '';
renderAll();
setTimeout(()=>{
  ensurePy().then(()=>{
    if(!STATE.pcr && STATE.meta.has_pcr) runPcr();
    if(!STATE.tag && STATE.meta.has_tag) runTag();
    if(!STATE.seqplan && STATE.meta.has_seqplan) runSeqPlan();
  }).catch(()=>{});
}, 150);
</script>
</body>
</html>"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("./site"))
    args = ap.parse_args()
    build(args.out)
    print(f"Built clonebench webapp at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
