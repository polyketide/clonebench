"""Generate examples/primer_and_assembly.svg offline from live clonebench calculations."""
from __future__ import annotations

import pathlib
import random

from clonebench import assembly, cloning, primers, seq


def build_svg() -> str:
    random.seed(42)
    codons = [c for c in sorted(seq.CODON) if seq.CODON[c] != "*"]
    cds = "ATG" + "".join(random.choice(codons) for _ in range(90))
    prot = seq.translate(cds)
    res_idx = 46  # wild-type residue E46 -> R
    wt_aa = prot[res_idx - 1]
    sdm = primers.site_directed(cds, residue=res_idx, to_aa="R")
    fwd_seq, fwd_tm = sdm["primers"][0][1], sdm["primers"][0][2]
    rev_seq, rev_tm = sdm["primers"][1][1], sdm["primers"][1][2]
    chk = sdm["checks"]

    # Multi-fragment overlap assembly + 150 ng fixed-total molar ratio
    vec = "".join(random.choice("ACGT") for _ in range(2400))
    ins_a = "".join(random.choice("ACGT") for _ in range(720))
    ins_b = "".join(random.choice("ACGT") for _ in range(540))
    arm = 20
    # Build two inserts sharing a 20-bp internal junction and 20-bp vector junctions
    junc_ab = ins_b[:arm]
    frag_a = vec[-arm:] + ins_a + junc_ab
    frag_b = ins_b + vec[:arm]
    asm = assembly.assemble(vec, [frag_a, frag_b], minimum=arm, circular=True)
    rat = cloning.ratio_at_fixed_total(len(vec), [len(ins_a), len(ins_b)], combined_ng=150.0, ratio=2.0)

    w, h = 860, 345
    p = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
        f'font-family="Helvetica, Arial, sans-serif" font-size="11.5">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="22" y="26" font-size="14.5" font-weight="bold" fill="#1f2937">'
        "clonebench: Zero-Dependency Cloning Arithmetic, Mutagenesis Primers &amp; Overlap Assembly</text>",
    ]

    # --- Panel A: Partial-overlap SDM geometry (x: 22..438, y: 44..308)
    p.append('<rect x="22" y="42" width="420" height="266" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    p.append(
        f'<text x="36" y="63" font-size="12" font-weight="bold" fill="#0f172a">'
        f"A. Partial-overlap SDM ({wt_aa}{res_idx}R, Zheng/Xia 15-bp overlap)</text>"
    )

    # Forward primer schematic (5' -> 3')
    p.append('<text x="36" y="92" font-size="10.5" fill="#475569">Forward primer (5&apos; → 3&apos;)</text>')
    # 15 bp overlap box + mutated codon highlight + 3' arm arrow
    p.append('<rect x="165" y="78" width="105" height="20" rx="3" fill="#dbeafe" stroke="#2563eb" stroke-width="1.3"/>')
    p.append('<rect x="206" y="78" width="24" height="20" fill="#ef4444" opacity="0.88"/>')
    p.append('<text x="218" y="92" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#ffffff">CGT</text>')
    p.append('<path d="M270,88 L398,88 L390,82 M398,88 L390,94" fill="none" stroke="#0f766e" stroke-width="2.4" stroke-linecap="round"/>')
    p.append('<circle cx="404" cy="88" r="7" fill="#0f766e"/>')
    p.append(f'<text x="404" y="91.5" text-anchor="middle" font-size="9" font-weight="bold" fill="#ffffff">{fwd_seq[-1]}</text>')

    # Template dsDNA rails
    p.append('<line x1="56" y1="114" x2="420" y2="114" stroke="#94a3b8" stroke-width="2"/>')
    p.append('<line x1="56" y1="122" x2="420" y2="122" stroke="#94a3b8" stroke-width="2"/>')
    p.append('<text x="218" y="110" text-anchor="middle" font-size="9.5" fill="#1d4ed8">15 bp shared overlap</text>')

    # Reverse primer schematic (3' <- 5')
    p.append('<circle cx="64" cy="148" r="7" fill="#0f766e"/>')
    p.append(f'<text x="64" y="151.5" text-anchor="middle" font-size="9" font-weight="bold" fill="#ffffff">{rev_seq[-1]}</text>')
    p.append('<path d="M165,148 L70,148 L78,142 M70,148 L78,154" fill="none" stroke="#0f766e" stroke-width="2.4" stroke-linecap="round"/>')
    p.append('<rect x="165" y="138" width="105" height="20" rx="3" fill="#dbeafe" stroke="#2563eb" stroke-width="1.3"/>')
    p.append('<rect x="206" y="138" width="24" height="20" fill="#ef4444" opacity="0.88"/>')
    p.append('<text x="218" y="152" text-anchor="middle" font-size="9.5" font-weight="bold" fill="#ffffff">GCA</text>')
    p.append('<text x="280" y="152" font-size="10.5" fill="#475569">(3&apos; ← 5&apos; reverse)</text>')

    # Computed thermodynamic & verification readout
    metrics = [
        ("Forward full / 3'-arm Tm", f"{fwd_tm:.1f} C / {chk['forward_arm_tm']:.1f} C ({len(fwd_seq)} nt)"),
        ("Reverse full / 3'-arm Tm", f"{rev_tm:.1f} C / {chk['reverse_arm_tm']:.1f} C ({len(rev_seq)} nt)"),
        ("15-bp overlap Tm", f"{chk['overlap_tm']:.1f} C  (DpnI -> anneal circularisation)"),
    ]
    yy = 184
    for k, v in metrics:
        p.append(f'<text x="36" y="{yy}" font-size="10.5" fill="#475569">{k}:</text>')
        p.append(f'<text x="192" y="{yy}" font-size="10.5" font-weight="bold" fill="#0f172a" font-family="Menlo, Consolas, monospace">{v}</text>')
        yy += 19

    # Gate pills
    gates = [
        ("only_target", chk["only_target_change"]),
        ("single_site", chk["single_site"]),
        ("3'_GC_clamp", chk["both_end_gc"]),
        ("no_3'_dimer", chk["no_three_prime_self_dimer"]),
        ("Tm_balanced", chk["tm_balanced"]),
    ]
    gx = 36
    p.append('<text x="36" y="254" font-size="10.5" font-weight="bold" fill="#334155">Design checks:</text>')
    for label, ok in gates:
        bg = "#dcfce7" if ok else "#fef3c7"
        fg = "#166534" if ok else "#92400e"
        bd = "#86efac" if ok else "#fcd34d"
        bw = len(label) * 6.4 + 14
        p.append(f'<rect x="{gx:.1f}" y="264" width="{bw:.1f}" height="22" rx="4" fill="{bg}" stroke="{bd}"/>')
        p.append(f'<text x="{gx + bw / 2:.1f}" y="279" text-anchor="middle" font-size="9.5" font-weight="bold" fill="{fg}">{label}</text>')
        gx += bw + 6

    # --- Panel B: Overlap assembly & tube stoichiometry (x: 458..838, y: 42..308)
    p.append('<rect x="458" y="42" width="380" height="266" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>')
    p.append(
        f'<text x="472" y="63" font-size="12" font-weight="bold" fill="#0f172a">'
        f"B. 3-fragment assembly ({asm['length']} bp) &amp; 150 ng tube mix</text>"
    )

    # Plasmid circle schematic on left of Panel B (cx=548, cy=148, r=54)
    cx, cy, r = 548, 148, 52
    p.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#64748b" stroke-width="9"/>')
    # Highlight Insert A & Insert B arcs
    p.append(f'<path d="M {cx} {cy - r} A {r} {r} 0 0 1 {cx + r} {cy}" fill="none" stroke="#0f766e" stroke-width="9"/>')
    p.append(f'<path d="M {cx + r} {cy} A {r} {r} 0 0 1 {cx + 18} {cy + 48.8}" fill="none" stroke="#2563eb" stroke-width="9"/>')
    # Overlap ticks
    for ox, oy in ((cx, cy - r), (cx + r, cy), (cx + 18, cy + 49)):
        p.append(f'<circle cx="{ox}" cy="{oy}" r="4.5" fill="#f59e0b" stroke="#ffffff" stroke-width="1.2"/>')
    p.append(f'<text x="{cx}" y="{cy - 4}" text-anchor="middle" font-size="11" font-weight="bold" fill="#0f172a">{asm["length"]} bp</text>')
    p.append(f'<text x="{cx}" y="{cy + 11}" text-anchor="middle" font-size="9.5" fill="#475569">circular · {arm} bp joins</text>')

    # Legend next to circle
    p.append('<rect x="624" y="96" width="10" height="10" rx="2" fill="#64748b"/><text x="640" y="105" font-size="10.5" fill="#334155">Vector (2,400 bp, 1x)</text>')
    p.append('<rect x="624" y="118" width="10" height="10" rx="2" fill="#0f766e"/><text x="640" y="127" font-size="10.5" fill="#334155">Insert A (720 bp, 2x)</text>')
    p.append('<rect x="624" y="140" width="10" height="10" rx="2" fill="#2563eb"/><text x="640" y="149" font-size="10.5" fill="#334155">Insert B (540 bp, 2x)</text>')
    p.append('<circle cx="629" cy="167" r="4.5" fill="#f59e0b"/><text x="640" y="171" font-size="10.5" fill="#334155">3 verified 20-bp junctions</text>')

    # Stoichiometry table computed by cloning.ratio_at_fixed_total
    p.append('<line x1="474" y1="214" x2="822" y2="214" stroke="#cbd5e1"/>')
    p.append('<text x="476" y="208" font-size="10" font-weight="bold" fill="#475569">Component</text>')
    p.append('<text x="615" y="208" font-size="10" font-weight="bold" fill="#475569">Length</text>')
    p.append('<text x="705" y="208" font-size="10" font-weight="bold" fill="#475569">Moles</text>')
    p.append('<text x="782" y="208" font-size="10" font-weight="bold" fill="#475569">Mass</text>')

    v_row = rat["vector"]
    ia_row, ib_row = rat["inserts"][0], rat["inserts"][1]
    trows = [
        ("Linear vector", f"{v_row['bp']} bp", f"{v_row['pmol']*1000:.1f} fmol", f"{v_row['ng']:.1f} ng"),
        ("Insert A (2:1)", f"{ia_row['bp']} bp", f"{ia_row['pmol']*1000:.1f} fmol", f"{ia_row['ng']:.1f} ng"),
        ("Insert B (2:1)", f"{ib_row['bp']} bp", f"{ib_row['pmol']*1000:.1f} fmol", f"{ib_row['ng']:.1f} ng"),
        ("Total DNA", f"{asm['length']} bp", "1 : 2 : 2", f"{rat['total_ng']:.1f} ng"),
    ]
    ty = 231
    for idx, (c1, c2, c3, c4) in enumerate(trows):
        wt = ' font-weight="bold"' if idx == 3 else ""
        if idx == 3:
            p.append(f'<line x1="474" y1="{ty - 12}" x2="822" y2="{ty - 12}" stroke="#cbd5e1"/>')
        p.append(f'<text x="476" y="{ty}" font-size="10.5" fill="#1e293b"{wt}>{c1}</text>')
        p.append(f'<text x="615" y="{ty}" font-size="10.5" fill="#334155" font-family="Menlo, Consolas, monospace"{wt}>{c2}</text>')
        p.append(f'<text x="705" y="{ty}" font-size="10.5" fill="#334155" font-family="Menlo, Consolas, monospace"{wt}>{c3}</text>')
        p.append(f'<text x="782" y="{ty}" font-size="10.5" fill="#0f766e" font-family="Menlo, Consolas, monospace"{wt}>{c4}</text>')
        ty += 19

    p.append(
        '<text x="22" y="331" font-size="10.5" fill="#6b7280">'
        "Generated offline by examples/generate_figure.py using clonebench.primers, clonebench.assembly &amp; clonebench.cloning (stdlib only)</text>"
    )
    p.append("</svg>\n")
    return "\n".join(p)


if __name__ == "__main__":
    out = pathlib.Path(__file__).resolve().parent / "primer_and_assembly.svg"
    out.write_text(build_svg(), encoding="utf-8")
    print(f"Wrote {out} ({out.stat().st_size} bytes)")
