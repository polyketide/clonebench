"""Standalone verification script for CloneBench primer, tagging, and sequencing extensions."""
from __future__ import annotations

import pathlib
import random
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from clonebench import pcr, primers, seq  # noqa: E402


def _check_svg_margins(html_text: str, label: str) -> None:
    svgs = re.findall(r"<svg\b[^>]*>.*?</svg>", html_text, flags=re.DOTALL)
    assert svgs, f"{label}: no inline SVG found"
    for idx, svg_str in enumerate(svgs):
        root = ET.fromstring(svg_str)
        vb = root.attrib.get("viewBox", "")
        parts = [float(x) for x in vb.split()]
        assert len(parts) == 4, f"{label} svg#{idx}: invalid viewBox {vb!r}"
        vx, vy, vw, vh = parts
        for child in list(root)[1:]:  # skip background rect at index 0
            tag = child.tag.split("}")[-1]
            if tag == "rect":
                x = float(child.attrib["x"])
                y = float(child.attrib["y"])
                w = float(child.attrib["width"])
                h = float(child.attrib["height"])
                assert x >= vx + 32 - 1e-6, f"{label} rect x={x} violates >=32px left margin"
                assert x + w <= vx + vw - 32 + 1e-6, f"{label} rect right={x+w} violates >=32px right margin"
                assert y >= vy + 32 - 1e-6, f"{label} rect y={y} violates >=32px top margin"
                assert y + h <= vy + vh - 32 + 1e-6, f"{label} rect bot={y+h} violates >=32px bottom margin"
            elif tag == "line":
                for xk, yk in (("x1", "y1"), ("x2", "y2")):
                    x = float(child.attrib[xk])
                    y = float(child.attrib[yk])
                    assert vx + 32 - 1e-6 <= x <= vx + vw - 32 + 1e-6, f"{label} line {xk}={x} margin < 32"
                    assert vy + 32 - 1e-6 <= y <= vy + vh - 32 + 1e-6, f"{label} line {yk}={y} margin < 32"
            elif tag == "text":
                x = float(child.attrib["x"])
                y = float(child.attrib["y"])
                assert vx + 32 - 1e-6 <= x <= vx + vw - 32 + 1e-6, f"{label} text x={x} margin < 32"
                assert vy + 32 - 1e-6 <= y <= vy + vh - 32 + 1e-6, f"{label} text y={y} margin < 32"


def _check_mode_b_html(html_text: str, label: str) -> None:
    assert "<!doctype html>" in html_text.lower()
    assert "data-en=" in html_text and "data-ja=" in html_text and "function setL(" in html_text
    assert "<script src=" not in html_text and "<link rel=\"stylesheet\"" not in html_text
    _check_svg_margins(html_text, label)


def verify_amplify_pcr() -> None:
    expected_re = {
        "EcoRI", "BamHI", "HindIII", "NdeI", "XhoI", "NcoI", "NotI", "KpnI", "SacI", "SalI",
        "XbaI", "SpeI", "PstI", "SmaI", "BglII", "EcoRV", "AgeI", "NheI", "BsaI", "BsmBI",
    }
    assert set(primers.RE_SITES) == expected_re
    assert primers.RE_SITES["EcoRI"] == ("GAATTC", "GCG")
    assert primers.RE_SITES["NdeI"] == ("CATATG", "GGAATT")
    assert primers.RE_SITES["BamHI"] == ("GGATCC", "CGC")
    assert primers.RE_SITES["XhoI"] == ("CTCGAG", "CCG")

    rng = random.Random(42)
    tpl = "".join(rng.choice("ACGT") for _ in range(1200))
    # Remove any accidental NdeI/XhoI/EcoRI/BsaI sites from random template
    for pat in ("CATATG", "CTCGAG", "GAATTC", "GGTCTC", "GAGACC"):
        tpl = tpl.replace(pat, "ACGTAC")

    # 1. Plain PCR
    res_plain = primers.amplify_pcr(tpl, start=101, end=900, mode="plain", enzyme="kod_one")
    req_keys = {
        "mode", "amplicon_len", "target_len", "target_start", "target_end", "template_len",
        "amplicon_gc", "amplicon_seq", "primers", "details", "checks", "pcr_plan", "notes", "note", "viz",
    }
    assert req_keys.issubset(res_plain.keys())
    assert res_plain["mode"] == "plain"
    assert res_plain["target_len"] == 800
    assert res_plain["amplicon_len"] == 800
    assert res_plain["details"]["fwd"]["tail"] == ""
    assert res_plain["details"]["rev"]["tail"] == ""
    assert res_plain["checks"]["tm_gap"] <= 5.0
    assert res_plain["checks"]["passed"] is True
    assert res_plain["pcr_plan"]["enzyme"] == "kod_one"
    _check_mode_b_html(primers.render_pcr_html(res_plain), "amplify_plain")

    # 2. Restriction PCR (NdeI / XhoI)
    res_re = primers.amplify_pcr(tpl, start=101, end=900, mode="restriction", re_fwd="NdeI", re_rev="XhoI")
    assert res_re["details"]["fwd"]["tail"] == "GGAATTCATATG"
    assert res_re["details"]["rev"]["tail"] == "CCGCTCGAG"
    assert res_re["amplicon_seq"].startswith("GGAATTCATATG")
    assert res_re["amplicon_seq"].endswith(seq.revcomp("CCGCTCGAG"))
    assert res_re["checks"]["internal_re_cuts"] == []
    assert res_re["checks"]["passed"] is True
    assert all(0 <= pt[0] <= res_re["template_len"] for pt in res_re["viz"]["gc_profile"])
    _check_mode_b_html(primers.render_pcr_html(res_re), "amplify_re")

    # 3. Internal RE cut detection (both EcoRI and reverse-strand BsaI)
    tpl_cut = tpl[:300] + "GAATTC" + tpl[306:500] + "GAGACC" + tpl[506:]
    res_cut = primers.amplify_pcr(tpl_cut, mode="restriction", re_fwd="EcoRI", re_rev="BsaI")
    cuts = res_cut["checks"]["internal_re_cuts"]
    assert any(c["enzyme"] == "EcoRI" and c["pos"] == 301 for c in cuts)
    assert any(c["enzyme"] == "BsaI" and c["pos"] == 501 and c["site"] == "GAGACC" for c in cuts)
    assert res_cut["checks"]["passed"] is False
    _check_mode_b_html(primers.render_pcr_html(res_cut), "amplify_cut")

    # 4. In-Fusion mode
    up = "".join(rng.choice("ACGT") for _ in range(40))
    down = "".join(rng.choice("ACGT") for _ in range(40))
    res_inf = primers.amplify_pcr(tpl, start=100, end=700, mode="infusion", vector_up=up, vector_down=down, arm=18)
    assert res_inf["details"]["fwd"]["tail"] == up[-18:]
    assert res_inf["details"]["rev"]["tail"] == seq.revcomp(down[:18])
    assert res_inf["amplicon_seq"] == up[-18:] + tpl[99:700] + down[:18]
    _check_mode_b_html(primers.render_pcr_html(res_inf), "amplify_infusion")


def verify_add_tag_primers() -> None:
    assert set(primers.TAG_PRESETS) == {
        "his6", "his8", "his10", "pqtev_his7", "strep2", "flag", "ha", "myc", "avitag",
    }
    assert set(primers.CLEAVAGE_PRESETS) == {"none", "tev", "hrv3c", "thrombin", "factor_xa"}
    assert set(primers.LINKER_PRESETS) == {"none", "gs", "gsg", "ggggs", "ggggs2"}

    rng = random.Random(7)
    codons = [c for c in seq.CODON if seq.CODON[c] != "*"]
    cds = "ATG" + "".join(rng.choice(codons) for _ in range(150)) + "TGA"

    # 1. C-His6 anti-homopolymer + stop stripping
    d_his = primers.add_tag_primers(cds, position="C", tag="his6", linker="gs", cleavage="none")
    assert d_his["stop_stripped"] is True
    assert "CACCATCACCATCACCAT" in d_his["added_dna"]
    assert "CACCACCACCACCACCAC" not in d_his["added_dna"]
    assert d_his["checks"]["no_homopolymer_in_tag"] is True
    assert d_his["checks"]["in_frame"] is True
    assert d_his["checks"]["no_internal_stop"] is True
    assert d_his["fusion_cds"] == cds[:-3] + d_his["added_dna"]
    assert d_his["delta_mw_kda"] > 0.8
    assert "".join(s["seq"] for s in d_his["segments"]["fwd"]) == d_his["primers"][0][1]
    assert "".join(s["seq"] for s in d_his["segments"]["rev"]) == d_his["primers"][1][1]
    _check_mode_b_html(primers.render_tag_html(d_his), "tag_chis6")

    # 2. N-pQTev (no double-M!)
    d_pq = primers.add_tag_primers(cds, position="N", tag="pqtev_his7", linker="none", cleavage="none")
    assert d_pq["added_aa"].startswith("MKHHHHHHH")
    assert not d_pq["added_aa"].startswith("MM")
    assert d_pq["cleaved_mw_kda"] < d_pq["fusion_mw_kda"]
    _check_mode_b_html(primers.render_tag_html(d_pq), "tag_npqtev")

    # 3. Around-the-horn split tail drastically shortens primers vs pcr_overhang
    vec_up = "".join(rng.choice("ACGT") for _ in range(60))
    d_ah = primers.add_tag_primers(
        cds, position="N", tag="pqtev_his7", linker="none", cleavage="none",
        strategy="aroundhorn_plasmid", vector_up=vec_up,
    )
    assert max(len(p[1]) for p in d_ah["primers"]) < max(len(p[1]) for p in d_pq["primers"]) - 25
    assert d_ah["segments"]["rev"][0]["role"] == "tag_half_1_rc"
    assert d_ah["segments"]["fwd"][0]["role"] == "tag_half_2"
    _check_mode_b_html(primers.render_tag_html(d_ah), "tag_aroundhorn")

    # Around-the-horn on his10+ggggs keeps both primers <= 60 nt while pcr_overhang exceeds 60 nt
    d_h10_oh = primers.add_tag_primers(cds, position="N", tag="his10", linker="ggggs", cleavage="none", strategy="pcr_overhang")
    d_h10_ah = primers.add_tag_primers(cds, position="N", tag="his10", linker="ggggs", cleavage="none", strategy="aroundhorn_plasmid", vector_up="GCGTGCATGCGATGCGTGCATGCGTAGC")
    assert d_h10_oh["checks"]["length_ok_60nt"] is False
    assert d_h10_ah["checks"]["length_ok_60nt"] is True


def verify_sequencing_plan() -> None:
    assert len(primers.UNIVERSAL_SEQ_PRIMERS) == 12
    rng = random.Random(101)
    # Build 3000 bp circular plasmid with T7 promoter + MCS palindrome + T7 terminator
    body = "".join(rng.choice("ACGT") for _ in range(2800))
    # Plant a palindrome trap (EcoRI+BamHI+HindIII MCS cluster) inside body
    mcs = "GAATTCGGATCCAAGCTTGAATTC"
    body = body[:700] + mcs + body[700 + len(mcs):]
    plasmid = (
        "CCCTTTCGTCTTCAAGAATT"
        + primers.UNIVERSAL_SEQ_PRIMERS["T7 promoter"]
        + "AATTGGCC"
        + body
        + "GGCCAATT"
        + seq.revcomp(primers.UNIVERSAL_SEQ_PRIMERS["T7 terminator"])
        + "".join(rng.choice("ACGT") for _ in range(120))
    )

    plan = primers.sequencing_plan(
        plasmid, circular=True, region_start=1, region_end=len(plasmid),
        target_pos=1500, bidirectional=True, plasmid_conc_ng_ul=800.0,
    )
    hit_names = {h["name"] for h in plan["universal_hits"]}
    assert "T7 promoter" in hit_names and "T7 terminator" in hit_names
    assert plan["coverage"]["any_pct"] == 100.0
    assert plan["coverage"]["both_pct"] >= 95.0
    assert len(plan["coverage"]["target_covered_by"]) >= 1
    # Verify designed walking primers have no palindrome/hairpin traps
    for dp in plan["designed_primers"]:
        assert dp["traps"] == [], f"walking primer {dp['name']} has traps: {dp['traps']}"
    # Eurofins JP 21 uL check (>400 -> predilute=True)
    ef = plan["eurofins_jp"]
    assert ef["predilute"] is True
    assert round(ef["plasmid_ul"] + ef["primer_10um_ul"] + ef["water_ul"], 2) == 21.0
    assert 450.0 <= ef["total_ng"] <= 900.0
    assert any("1:10" in w for w in ef["warnings"])
    _check_mode_b_html(primers.render_seqplan_html(plan), "seqplan_800")

    # Low-concentration warning check (<25 ng/uL)
    plan_low = primers.sequencing_plan(plasmid, plasmid_conc_ng_ul=15.0)
    assert plan_low["eurofins_jp"]["predilute"] is False
    assert any("Low plasmid concentration" in w for w in plan_low["eurofins_jp"]["warnings"])

    # Extreme-GC (80% GC) non-repetitive sequence graceful fallback check
    gc_rich = "".join(rng.choice("GGGGCCCCAT") for _ in range(1400))
    plan_gc = primers.sequencing_plan(gc_rich, circular=True, bidirectional=False)
    assert plan_gc["coverage"]["any_pct"] > 90.0
    assert any("relaxed" in n for n in plan_gc["notes"])


def verify_cli_smoke() -> None:
    rng = random.Random(3)
    codons = [c for c in seq.CODON if seq.CODON[c] != "*"]
    cds = "ATG" + "".join(rng.choice(codons) for _ in range(80)) + "TAA"
    with tempfile.TemporaryDirectory() as td:
        tdp = pathlib.Path(td)
        for cmd, html_name in (
            (["amplify", "--template", cds, "--mode", "restriction", "--re-fwd", "NdeI", "--re-rev", "XhoI"], "amp.html"),
            (["tag", "--cds", cds, "--pos", "C", "--tag", "his6"], "tag.html"),
            (["seqplan", "--seq", cds * 3, "--conc", "500"], "seq.html"),
        ):
            hp = tdp / html_name
            r = subprocess.run(
                [sys.executable, "-m", "clonebench.primers", *cmd, "--html", str(hp)],
                cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=60,
            )
            assert r.returncode == 0, r.stdout + r.stderr
            assert hp.is_file() and hp.stat().st_size > 2000


def main() -> int:
    verify_amplify_pcr()
    print("verify_amplify_pcr: PASS")
    verify_add_tag_primers()
    print("verify_add_tag_primers: PASS")
    verify_sequencing_plan()
    print("verify_sequencing_plan: PASS")
    verify_cli_smoke()
    print("verify_cli_smoke: PASS")
    print("ALL PLATFORM VERIFICATION CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
