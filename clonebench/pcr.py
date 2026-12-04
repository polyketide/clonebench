"""pcr -- primer melting temperature, annealing temperature, and a cycling program you can read out.

Melting temperature is nearest-neighbour (SantaLucia 1998 unified parameters) with the Owczarzy salt
corrections (2004 monovalent, 2008 divalent) -- the same published model the common web calculators use.
It is used at every length from 8 nt up. Below 8 nt `tm_nn` returns None and the command line says the
sequence is too short, rather than printing a number: the Wallace rule, which is what a short oligo
would otherwise fall back to, is an empirical fit calibrated for longer oligos and applied to a trimer
it gives something that looks like a temperature and is not one.

`tm_gc` is the separate cross-check, and it does use the Wallace form below 14 nt. It exists to disagree
with `tm_nn`, not to be acted on.

From a primer pair it suggests an annealing temperature, picks the extension time from a polymerase and
an amplicon length, and prints the whole cycling program plus a reaction layout.

What this is not: a measurement. A nearest-neighbour Tm is a model with assumed conditions (by default
[Na+] 50 mM and 0.25 uM primer), and two calculators that both implement it correctly still differ by a
degree or two because their defaults differ. Before ordering or running, cross-check one primer against
whichever calculator your lab treats as authoritative, and read the annealing temperature as a centre to
run a gradient around, not as a number to trust to the degree.

The polymerase table carries the vendor's own figures for extension rate and temperatures. Entries
marked `verified` were taken from the named datasheet; the rest are the usual defaults for that enzyme
and are flagged so you check them. Treat the table as a convenience, never as a substitute for the
datasheet that came with your tube.

CLI:
  python -m clonebench.pcr tm ACGTACGTACGTACGTACGT [--na 0.05] [--mg 0.0015] [--dntp 0.0008]
  python -m clonebench.pcr plan --enzyme expremier --len 1500 --tmf 62 --tmr 61
  python -m clonebench.pcr enzymes
  python -m clonebench.pcr --selftest
"""
from __future__ import annotations

import argparse
import math
import sys

# SantaLucia 1998 unified nearest-neighbour parameters: enthalpy (kcal/mol) and entropy (cal/mol/K)
# per stacked pair.
NN_H = {"AA": -7.9, "TT": -7.9, "AT": -7.2, "TA": -7.2, "CA": -8.5, "TG": -8.5, "GT": -8.4, "AC": -8.4,
        "CT": -7.8, "AG": -7.8, "GA": -8.2, "TC": -8.2, "CG": -10.6, "GC": -9.8, "GG": -8.0, "CC": -8.0}
NN_S = {"AA": -22.2, "TT": -22.2, "AT": -20.4, "TA": -21.3, "CA": -22.7, "TG": -22.7, "GT": -22.4,
        "AC": -22.4, "CT": -21.0, "AG": -21.0, "GA": -22.2, "TC": -22.2, "CG": -27.2, "GC": -24.4,
        "GG": -19.9, "CC": -19.9}

R_GAS = 1.987           # cal/mol/K
DEFAULT_PRIMER_M = 0.25e-6
MIN_MODELLED_NT = 8     # below this, neither the nearest-neighbour model nor Wallace means anything


def clean(seq: str) -> str:
    """Upper-case ACGT only, with U read as T. Anything else is dropped."""
    return "".join(c for c in (seq or "").upper().replace("U", "T") if c in "ACGT")


def _inv_tm_1m(seq: str, conc_m: float = DEFAULT_PRIMER_M) -> tuple[float, int, float]:
    """1/Tm (1/K) at 1 M Na+, plus the length and GC fraction. SantaLucia 1998 with initiation terms."""
    s = clean(seq)
    d_h = d_s = 0.0
    for end in (s[0], s[-1]):
        if end in "GC":
            d_h += 0.1
            d_s += -2.8
        else:
            d_h += 2.3
            d_s += 4.1
    for i in range(len(s) - 1):
        d_h += NN_H[s[i:i + 2]]
        d_s += NN_S[s[i:i + 2]]
    f_gc = sum(s.count(b) for b in "GC") / len(s)
    return (d_s + R_GAS * math.log(conc_m / 4.0)) / (d_h * 1000.0), len(s), f_gc


def tm_nn(seq: str, na: float = 0.05, mg: float = 0.0, dntp: float = 0.0,
          conc_m: float = DEFAULT_PRIMER_M) -> float | None:
    """Nearest-neighbour Tm in degrees C, or None under 8 nt. `na`/`mg`/`dntp` molar, `conc_m` strand.

    Magnesium is taken as free after 1:1 chelation by dNTPs. Which salt correction applies follows
    Owczarzy: monovalent-only below a divalent-to-monovalent ratio of 0.22, otherwise the divalent form,
    with its a/d/g terms themselves corrected for monovalent between 0.22 and 6.
    """
    s = clean(seq)
    if len(s) < MIN_MODELLED_NT:
        return None          # too short to model; see the module docstring
    inv_tm, n, f_gc = _inv_tm_1m(s, conc_m)
    free_mg = max(0.0, mg - dntp)
    mon = max(na, 1e-6)
    if free_mg < 1e-9 or math.sqrt(free_mg) / mon < 0.22:
        ln_na = math.log(mon)
        inv_tm += (4.29 * f_gc - 3.95) * 1e-5 * ln_na + 9.40e-6 * ln_na * ln_na
    else:
        ratio = math.sqrt(free_mg) / mon
        ln_mg = math.log(free_mg)
        a, b, c, d, e, f, g = 3.92e-5, -9.11e-6, 6.26e-5, 1.42e-5, -4.82e-4, 5.25e-4, 8.31e-5
        if ratio < 6.0:
            ln_mon = math.log(mon)
            a *= (0.843 - 0.352 * math.sqrt(mon) * ln_mon)
            d *= (1.279 - 4.03e-3 * ln_mon - 8.03e-3 * ln_mon * ln_mon)
            g *= (0.486 - 0.258 * ln_mon + 5.25e-3 * ln_mon ** 3)
        inv_tm += a + b * ln_mg + f_gc * (c + d * ln_mg) + (e + f * ln_mg + g * ln_mg * ln_mg) / (2.0 * (n - 1))
    return round(1.0 / inv_tm - 273.15, 1)


def tm_gc(seq: str) -> float | None:
    """A second opinion: the Wallace approximation below 14 nt, else 64.9 + 41*(GC-16.4)/n.

    Both are empirical fits, kept as a sanity check against `tm_nn` rather than as an answer. Unlike
    `tm_nn` this one will happily rate a trimer, because it is only ever a cross-check."""
    s = clean(seq)
    if not s:
        return None
    gc = sum(s.count(b) for b in "GC")
    return float(2 * (len(s) - gc) + 4 * gc) if len(s) < 14 else round(64.9 + 41 * (gc - 16.4) / len(s), 1)


def gc_percent(seq: str) -> float:
    s = clean(seq)
    return round(100 * sum(s.count(b) for b in "GC") / len(s), 1) if s else 0.0


# Polymerase table. `sec_per_kb` is the extension rate the vendor states for a clean template;
# `sec_per_kb_crude` the slower rate for colony or crude template where one is given. `verified` means
# the numbers came from the named datasheet; otherwise they are the common defaults and need checking.
ENZYMES: dict[str, dict] = {
    "expremier": {
        "label": "Ex Premier (Takara)", "sec_per_kb": 30, "sec_per_kb_crude": 60, "ext_c": 68,
        "init_c": 94, "init_s": 60, "denat_c": 98, "denat_s": 10,
        "anneal_note": "from primer Tm (55-60 C typical)",
        "fidelity": "high, proofreading", "ends": "blunt", "format": "2x premix",
        "primer_um": "0.2-0.3", "use": "cloning, GC- or AT-rich, long, crude template",
        "caveats": "no inosine-containing primers; not for uracil or bisulfite-treated template; "
                   "blunt ends, so a T-vector needs dA tailing first",
        "verified": True, "source": "RR370A datasheet, v202110",
    },
    "primestar_max": {
        "label": "PrimeSTAR Max (Takara)", "sec_per_kb": 5, "sec_per_kb_crude": 60, "ext_c": 72,
        "init_c": None, "init_s": 0, "denat_c": 98, "denat_s": 10,
        "anneal_note": "55 C; keep annealing SHORT, 5 s at Tm>=55 C, 15 s below", "anneal_s": 5,
        "fidelity": "very high, proofreading", "ends": "blunt",
        "format": "2x premix, 2 mM Mg2+, 0.4 mM each dNTP", "primer_um": "0.2-0.3",
        "use": "fastest high-fidelity cloning",
        "caveats": "plasmid template 10 pg to 1 ng; slow the extension right down for long products; "
                   "a long annealing step smears, so try two-step if it does",
        "verified": True, "source": "R045A datasheet, v202011",
    },
    "kod_one": {
        "label": "KOD One (Toyobo)", "sec_per_kb": 5, "sec_per_kb_crude": 10, "ext_c": 68,
        "init_c": None, "init_s": 0, "denat_c": 98, "denat_s": 10,
        "anneal_note": "three-step default (Tm-5) C for 5 s, capped at 68 C; on a smear go two-step, "
                       "then step down; 25-45 cycles", "anneal_s": 5,
        "fidelity": "high, proofreading", "ends": "blunt", "format": "2x premix",
        "primer_um": "0.3; try 0.15 above 10 kb, 0.5-1.0 when sensitivity is the problem",
        "use": "fast high-fidelity, low GC/AT bias, crude template, tolerates inosine and uracil",
        "caveats": "1 s per kb below 1 kb, 10 s per kb above 10 kb; the premix has its dNTPs blended in, "
                   "so a nucleotide analogue cannot be substituted -- use the split-component version; "
                   "the optional pre-denaturation is 94 C, not 98 C",
        "verified": True, "source": "KMM-101/201 manual (revision not recorded here)",
    },
    "primestar_gxl": {
        "label": "PrimeSTAR GXL (Takara)", "sec_per_kb": 10, "ext_c": 68, "init_c": 98, "init_s": 60,
        "denat_c": 98, "denat_s": 10, "anneal_note": "about 60 C, or two-step",
        "fidelity": "high", "ends": "blunt", "format": "enzyme + 5x buffer",
        "use": "long or awkward high-fidelity products", "caveats": "",
        "verified": False, "source": "confirm against the datasheet",
    },
    "q5": {
        "label": "Q5 (NEB)", "sec_per_kb": 30, "ext_c": 72, "init_c": 98, "init_s": 30,
        "denat_c": 98, "denat_s": 10, "anneal_note": "use the vendor's own Tm calculator",
        "fidelity": "very high", "ends": "blunt", "format": "enzyme or 2x master mix",
        "use": "high-fidelity cloning and site-directed mutagenesis", "caveats": "",
        "verified": False, "source": "confirm against the datasheet",
    },
    "taq_hs": {
        "label": "Taq hot-start", "sec_per_kb": 60, "ext_c": 72, "init_c": 94, "init_s": 60,
        "denat_c": 94, "denat_s": 30, "anneal_note": "about 55 C",
        "fidelity": "standard, no proofreading", "ends": "3' A overhang", "format": "enzyme",
        "use": "colony PCR, screening, T/A cloning", "caveats": "",
        "verified": False, "source": "confirm against the datasheet",
    },
}


def extension_time(enzyme: str, bp: int, crude: bool = False) -> int | None:
    """Seconds of extension for this amplicon, with a 15 s floor. None when the enzyme states no rate."""
    if bp <= 0:
        raise ValueError(f"an amplicon of {bp} bp is not a length")
    e = ENZYMES[enzyme]
    rate = e.get("sec_per_kb_crude" if crude else "sec_per_kb")
    return None if rate is None else max(15, round(rate * bp / 1000.0))


def fmt_time(sec: int | None) -> str:
    if sec is None:
        return "?"
    if sec < 60:
        return f"{sec}s"
    m, s = divmod(round(sec), 60)
    return f"{m}min" + (f"{s}s" if s else "")


def ta_suggest(tm_f: float, tm_r: float, hifi: bool = True) -> tuple[int, bool]:
    """(annealing temperature, whether to consider two-step) from the pair's limiting Tm.

    The limiting primer sets the temperature: 3 C below it for a proofreading enzyme, 5 C below for Taq.
    When both primers melt at 68 C or above there is nothing between annealing and extension worth
    separating, so two-step is suggested instead.
    """
    low = min(tm_f, tm_r)
    return round(low - 3 if hifi else low - 5), (low >= 68 and hifi)


def program(enzyme: str, bp: int, ta: float | None = None, twostep: bool = False,
            whole_plasmid: bool = False, cycles: int | None = None, crude: bool = False) -> str:
    """The cycling program as text. `whole_plasmid` adds the parental-template digest reminder."""
    e = ENZYMES[enzyme]
    ext = extension_time(enzyme, bp, crude)
    cyc = cycles or (25 if whole_plasmid else 30)
    if cyc <= 0:
        raise ValueError(f"{cyc} cycles is not a program")
    init = f"{e['init_c']} C {e['init_s']}s" if e.get("init_c") else "(none needed)"
    lines = [f"# {e['label']} | amplicon {bp} bp | extension {fmt_time(ext)} at {e['ext_c']} C | "
             f"{cyc} cycles" + (" | whole-plasmid" if whole_plasmid else ""),
             f"  initial denaturation: {init}"]
    if twostep:
        lines.append(f"  [{e['denat_c']} C {e['denat_s']}s -> {e['ext_c']} C {fmt_time(ext)}] x {cyc}"
                     f"   (two-step)")
    else:
        shown = f"{round(ta)} C" if ta is not None else e["anneal_note"]
        # The annealing time comes from the enzyme, not a constant: the fast premixes smear if the
        # step is long, and printing 15 s under an enzyme whose own note says 5 s contradicted itself.
        hold = e.get("anneal_s", 15)
        lines.append(f"  [{e['denat_c']} C {e['denat_s']}s -> anneal {shown} {hold}s -> "
                     f"{e['ext_c']} C {fmt_time(ext)}] x {cyc}")
    lines.append(f"  final extension: {e['ext_c']} C {'5min' if bp > 3000 else '2min'}")
    if whole_plasmid:
        lines.append("  then digest the parental plasmid (DpnI) before transforming")
    return "\n".join(lines)


def reaction_mix(vol_ul: float = 25, premix: str = "2x", n: int = 1,
                 primer_stock_um: float = 10, primer_final_um: float = 0.3) -> str:
    """A reaction layout, and the master mix for n reactions with 10 per cent overage."""
    rows = []
    if premix == "2x":
        rows.append(f"2x premix         {vol_ul / 2:.1f} uL")
    rows.append(f"each primer       {primer_final_um * vol_ul / primer_stock_um:.2f} uL  "
                f"({primer_stock_um} uM stock -> {primer_final_um} uM)")
    rows.append("template          0.5-5 ng plasmid, or whatever the datasheet says")
    rows.append(f"water             to {vol_ul:g} uL")
    text = "\n".join("  " + r for r in rows)
    if n > 1:
        text += (f"\n  master mix for n={n} (+10%): {(vol_ul / 2) * n * 1.1:.1f} uL of premix, "
                 f"{vol_ul / 2:.1f} uL per tube")
    return text


def _selftest() -> int:
    ok = n = 0

    def case(name, cond):
        nonlocal ok, n
        n += 1
        if cond:
            ok += 1
        else:
            print(f"  FAIL {name}")
        return cond

    # Under 8 nt there is no answer to give, so None rather than a plausible number.
    case("a 7-mer has no nearest-neighbour Tm", tm_nn("AAATTTG") is None)
    case("nor a 3-mer", tm_nn("AAA") is None)
    case("8 nt is the shortest that is modelled", tm_nn("AAATTTGC") is not None)
    case("the threshold is the documented one", MIN_MODELLED_NT == 8)
    # tm_gc is the cross-check and does use the Wallace form; that arithmetic is pinned exactly.
    case("tm_gc uses Wallace below 14 nt", tm_gc("AAATTTG") == 2 * 6 + 4 * 1)
    case("and counts G and C alike", tm_gc("AAATTTC") == tm_gc("AAATTTG"))
    # The GC formula is plain arithmetic: pin it exactly.
    s20 = "ACGTACGTACGTACGTACGT"
    case("GC formula at 20 nt", tm_gc(s20) == round(64.9 + 41 * (10 - 16.4) / 20, 1))
    # AAATTTCCCGG is 11 nt: six A/T and five G/C, so Wallace gives 2*6 + 4*5.
    case("GC formula falls back to Wallace under 14 nt", tm_gc("AAATTTCCCGG") == 2 * 6 + 4 * 5)
    case("gc_percent", gc_percent("GGCCAATT") == 50.0)
    case("clean reads U as T and drops the rest", clean("acg-u N") == "ACGT")

    # Directions a correct implementation cannot get wrong.
    gc_rich, at_rich = "GCGCGCGCGCGCGCGCGCGC", "ATATATATATATATATATAT"
    case("GC-rich melts above AT-rich", tm_nn(gc_rich) > tm_nn(at_rich))
    case("longer melts higher", tm_nn("ACGTACGTACGTACGTACGTACGTACGT") > tm_nn(s20))
    case("more monovalent salt raises Tm", tm_nn(s20, na=0.2) > tm_nn(s20, na=0.02))
    case("more primer raises Tm", tm_nn(s20, conc_m=1e-6) > tm_nn(s20, conc_m=1e-7))
    case("dNTP chelation of Mg lowers Tm",
         tm_nn(s20, na=0.05, mg=0.002, dntp=0.0018) < tm_nn(s20, na=0.05, mg=0.002, dntp=0.0))
    case("under 2 nt there is no Tm", tm_nn("A") is None and tm_nn("") is None)

    # Regression pins: this implementation's own values, to catch an accidental edit. They are NOT
    # independent ground truth -- cross-check a primer against your own calculator before ordering.
    case("regression, 20-mer at 50 mM Na+", tm_nn(s20) == 54.3)
    case("regression, same with 1.5 mM Mg and 0.8 mM dNTP", tm_nn(s20, 0.05, 0.0015, 0.0008) == 59.3)

    case("extension time has a 15 s floor", extension_time("expremier", 100) == 15)
    case("extension time scales with length", extension_time("expremier", 2000) == 60)
    case("crude template uses the slower rate",
         extension_time("expremier", 2000, crude=True) == 120)
    case("fmt_time", (fmt_time(45), fmt_time(60), fmt_time(90)) == ("45s", "1min", "1min30s"))
    ta, two = ta_suggest(62.0, 61.0)
    case("Ta is 3 C under the limiting primer for a proofreader", ta == 58 and not two)
    case("Taq drops 5 C", ta_suggest(62.0, 61.0, hifi=False)[0] == 56)
    case("both primers hot suggests two-step", ta_suggest(70.0, 69.0)[1] is True)

    prog = program("expremier", 1500, ta=58)
    case("program names the enzyme, the cycles and the annealing temperature",
         "Ex Premier" in prog and "x 30" in prog and "58 C" in prog)
    case("two-step program has no annealing line",
         "anneal" not in program("expremier", 1500, twostep=True))
    case("whole-plasmid program says to digest the parental plasmid",
         "DpnI" in program("expremier", 5000, ta=60, whole_plasmid=True))
    case("a long amplicon gets the longer final extension",
         "5min" in program("expremier", 4000, ta=60))
    case("every unverified enzyme says so",
         all(e["verified"] or "confirm" in e["source"] for e in ENZYMES.values()))
    case("master mix adds the overage", "n=8" in reaction_mix(25, n=8))

    print(f"pcr selftest {ok}/{n} passed")
    return 0 if ok == n else 1


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if "--selftest" in argv:
        return _selftest()
    ap = argparse.ArgumentParser(prog="python -m clonebench.pcr",
                                 description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tm", help="melting temperature of one primer")
    t.add_argument("seq")
    t.add_argument("--na", type=float, default=0.05, help="monovalent salt, M (default 0.05)")
    t.add_argument("--mg", type=float, default=0.0, help="Mg2+, M")
    t.add_argument("--dntp", type=float, default=0.0, help="total dNTP, M")
    t.add_argument("--conc", type=float, default=0.25, help="primer, uM (default 0.25)")
    p = sub.add_parser("plan", help="annealing temperature, program and reaction layout")
    p.add_argument("--enzyme", default="expremier", choices=sorted(ENZYMES))
    p.add_argument("--len", type=int, required=True, dest="length")
    p.add_argument("--tmf", type=float, help="forward primer Tm")
    p.add_argument("--tmr", type=float, help="reverse primer Tm")
    p.add_argument("--ta", type=float, help="set the annealing temperature instead of suggesting one")
    p.add_argument("--twostep", action="store_true")
    p.add_argument("--whole-plasmid", action="store_true",
                   help="whole-plasmid amplification, e.g. site-directed mutagenesis")
    p.add_argument("--cycles", type=int)
    p.add_argument("--crude", action="store_true", help="colony or crude template")
    p.add_argument("--vol", type=float, default=25)
    sub.add_parser("enzymes", help="the polymerase table")
    a = ap.parse_args(argv)

    if a.cmd == "tm":
        nn = tm_nn(a.seq, a.na, a.mg, a.dntp, a.conc * 1e-6)
        if nn is None:
            print("  too short for a melting temperature")
            return 2
        print(f"  nearest-neighbour  {nn} C   (Na {a.na} M, Mg {a.mg} M, dNTP {a.dntp} M, "
              f"primer {a.conc} uM)")
        print(f"  GC estimate        {tm_gc(a.seq)} C   (second opinion)")
        print(f"  {len(clean(a.seq))} nt, {gc_percent(a.seq)}% GC")
        print("  a model, not a measurement: cross-check one primer against your own calculator")
        return 0
    if a.cmd == "plan":
        ta, twostep = a.ta, a.twostep
        if a.tmf is not None and a.tmr is not None and ta is None:
            hifi = ENZYMES[a.enzyme]["fidelity"].startswith(("high", "very"))
            ta, suggested = ta_suggest(a.tmf, a.tmr, hifi)
            twostep = twostep or suggested
            print(f"# primer Tm {a.tmf}/{a.tmr} -> anneal near {ta} C"
                  + (" (or go two-step)" if suggested else ""))
            print(f"# gradient worth trying: {max(50, ta - 3)}-{min(72, ta + 3)} C")
        print(program(a.enzyme, a.length, ta=None if twostep else ta, twostep=twostep,
                      whole_plasmid=a.whole_plasmid, cycles=a.cycles, crude=a.crude))
        print("reaction mix:")
        fmt = ENZYMES[a.enzyme].get("format", "")
        print(reaction_mix(a.vol, premix="2x" if "premix" in fmt else "unit"))
        return 0
    for key, e in ENZYMES.items():
        mark = "verified" if e["verified"] else "CONFIRM datasheet"
        rate = f"{e.get('sec_per_kb')}s/kb"
        print(f"  {key:15s} {e['label']:24s} {rate:>8} at {e['ext_c']} C  "
              f"ends={e['ends']:14s} {mark:17s} {e['use']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
