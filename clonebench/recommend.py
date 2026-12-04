"""recommend -- a first set of PCR conditions from the primers, the length and what the reaction is for.

Give it a primer pair, an amplicon length and a purpose, and it picks a polymerase, an annealing
temperature with a gradient to bracket it, an extension time, a cycling program and a reaction layout.
It reads a mixed-case primer the way `clonebench.snapgene` does, so a tailed cloning primer is scored on
the part that actually anneals in the first cycles rather than on its full length.

This is a starting point derived from rules, not an optimisation. Nothing here has seen your template.
Real optimisation is a gradient and a gel: run the bracket this prints, look at which lane worked, and
set the temperature from that. Where the rules are uncertain they say so rather than picking for you,
and the whole recommendation prints the reason for each choice so you can disagree with it.

How it chooses a polymerase:

  colony or screening  a standard hot-start Taq. Fidelity does not matter when the product is a yes or
                       no answer, and the 3' A overhang is useful for T/A cloning.
  GC-rich, repetitive, over 5 kb, or crude template   the proofreading enzyme whose table entry is aimed
                       at exactly those, at the lower extension temperature.
  anything else        the fastest proofreading enzyme in the table.

Then: the annealing temperature comes from the limiting primer, two degrees below its melting
temperature and clamped to a sane band. When both primers melt at 68 C or above and the enzyme extends
near there, two-step is suggested instead, because there is nothing left to separate.

CLI:
  python -m clonebench.recommend --fwd ACGT... --rev ACGT... --len 1500
  python -m clonebench.recommend --fwd gcgcATGAGC... --rev ... --len 900 --purpose cloning
  python -m clonebench.recommend --fwd ... --rev ... --len 6000 --template crude --repetitive
  python -m clonebench.recommend --selftest
"""
from __future__ import annotations

import argparse
import sys

from . import pcr
from .snapgene import split_primer

PURPOSES = ("cloning", "sdm", "colony", "screen")
TEMPLATES = ("plasmid", "genomic", "crude")

TA_FLOOR, TA_CEILING = 50, 68
GC_RICH_PERCENT = 65
LONG_AMPLICON_BP = 5000


def annealing_part(primer: str) -> tuple[str, bool]:
    """(the part that anneals, whether the primer carries a tail). Mixed case marks the tail."""
    anneal, up5, up3 = split_primer(primer)
    return anneal, bool(up5 or up3)


def choose_enzyme(purpose: str, gc: float, length: int, template: str, repetitive: bool) -> tuple[str, str]:
    """(key into pcr.ENZYMES, why). The order of the tests is the policy, so it is written out here."""
    if purpose in ("colony", "screen"):
        return "taq_hs", ("screening, so fidelity does not matter and the 3' A overhang is useful "
                          "for T/A cloning")
    if gc >= GC_RICH_PERCENT or repetitive or length >= LONG_AMPLICON_BP or template == "crude":
        reasons = []
        if gc >= GC_RICH_PERCENT:
            reasons.append(f"GC {gc}%")
        if repetitive:
            reasons.append("repetitive")
        if length >= LONG_AMPLICON_BP:
            reasons.append(f"{length} bp")
        if template == "crude":
            reasons.append("crude template")
        return "expremier", ("proofreading, and its table entry is aimed at this case ("
                             + ", ".join(reasons) + ")")
    return "primestar_max", "proofreading and the fastest in the table; nothing here is awkward"


def recommend(forward: str, reverse: str, length: int, purpose: str = "cloning",
              template: str = "plasmid", repetitive: bool = False, gc: float | None = None,
              na: float = 0.05, mg: float = 0.0015, dntp: float = 0.0008) -> dict:
    """The whole recommendation as a dict. `gc` overrides the value taken from the primers."""
    if purpose not in PURPOSES:
        raise ValueError(f"purpose must be one of {PURPOSES}")
    if template not in TEMPLATES:
        raise ValueError(f"template must be one of {TEMPLATES}")
    if length <= 0:
        raise ValueError(f"an amplicon of {length} bp is not a length")

    f_anneal, f_tailed = annealing_part(forward)
    r_anneal, r_tailed = annealing_part(reverse)
    tm_f = pcr.tm_nn(f_anneal, na, mg, dntp)
    tm_r = pcr.tm_nn(r_anneal, na, mg, dntp)
    if tm_f is None or tm_r is None:
        short = [n for n, part in (("forward", f_anneal), ("reverse", r_anneal))
                 if pcr.tm_nn(part, na, mg, dntp) is None]
        raise ValueError(
            f"the {' and '.join(short)} primer's annealing part is under {pcr.MIN_MODELLED_NT} nt, "
            f"which is too short to model; nothing useful can be recommended from it")
    limiting = min(tm_f, tm_r)
    gc_value = gc if gc is not None else round((pcr.gc_percent(f_anneal)
                                                + pcr.gc_percent(r_anneal)) / 2, 1)

    enzyme, why = choose_enzyme(purpose, gc_value, length, template, repetitive)
    e = pcr.ENZYMES[enzyme]
    ta = max(TA_FLOOR, min(TA_CEILING, round(limiting - 2)))
    twostep = limiting >= 68 and e["ext_c"] >= 68
    crude = template == "crude"

    notes = []
    if f_tailed or r_tailed:
        notes.append("a primer carries a tail, so the first cycles anneal only the template-matching "
                     "part; the temperature above comes from that part")
    if gc_value >= GC_RICH_PERCENT or repetitive:
        notes.append("GC-rich or repetitive: if a clean reaction fails, 3 to 5 per cent DMSO, or about "
                     "1 M betaine, and two to three degrees off the annealing temperature. Try it clean "
                     "first, and change one thing at a time")
    if not e["verified"]:
        notes.append(f"the table entry for {e['label']} is the usual default, not datasheet-checked: "
                     f"confirm it")
    if enzyme == "primestar_max":
        notes.append("keep the annealing step short with this enzyme: 5 s at Tm 55 C and above, 15 s "
                     "below. A long annealing step smears")

    return {
        "forward_tm": tm_f, "reverse_tm": tm_r, "limiting_tm": limiting,
        "forward_anneals": f_anneal, "reverse_anneals": r_anneal,
        "tailed": f_tailed or r_tailed, "gc_percent": gc_value,
        "enzyme": enzyme, "enzyme_label": e["label"], "why_enzyme": why,
        "annealing_temp": ta, "gradient": (max(TA_FLOOR, ta - 3), min(72, ta + 3)),
        "twostep": twostep, "extension_s": pcr.extension_time(enzyme, length, crude),
        "program": pcr.program(enzyme, length, ta=None if twostep else ta, twostep=twostep,
                               whole_plasmid=(purpose == "sdm"), crude=crude),
        "mix": pcr.reaction_mix(25, premix="2x" if "premix" in e.get("format", "") else "unit"),
        "notes": notes,
    }


def format_recommendation(r: dict, purpose: str, template: str, length: int) -> str:
    lines = [f"# first conditions to try  (purpose {purpose}, template {template}, "
             f"amplicon {length} bp, GC about {r['gc_percent']}%)",
             f"primer melting temperature: forward {r['forward_tm']} C, reverse {r['reverse_tm']} C; "
             f"limiting {r['limiting_tm']} C",
             f"enzyme: {r['enzyme_label']} -- {r['why_enzyme']}",
             f"annealing: {r['annealing_temp']} C, bracket it from {r['gradient'][0]} to "
             f"{r['gradient'][1]} C" + ("; or go two-step" if r["twostep"] else ""),
             r["program"], "reaction mix:", r["mix"]]
    lines += ["  - " + n for n in r["notes"]]
    lines.append("  this is a rule-based starting point. Run the bracket, read the gel, and set the "
                 "temperature from the lane that worked. Ordering and the bench are yours.")
    return "\n".join(lines)


def _selftest() -> int:
    ok = n = 0

    def case(name, cond):
        nonlocal ok, n
        n += 1
        if cond:
            ok += 1
        else:
            print(f"  FAIL {name}")

    balanced_f = "ACGTACGTACGTACGTACGTAC"
    balanced_r = "GTACGTACGTACGTACGTACGT"
    gc_f = "GCGCGGCCGGCCGCGGCCGGCC"
    gc_r = "GGCCGGCCGCGGCCGGCCGCGC"

    r = recommend(balanced_f, balanced_r, 1500)
    case("a plain reaction gets the fast proofreading enzyme", r["enzyme"] == "primestar_max")
    case("the annealing temperature is two degrees under the limiting primer",
         r["annealing_temp"] == max(TA_FLOOR, min(TA_CEILING, round(r["limiting_tm"] - 2))))
    case("the gradient brackets it", r["gradient"][0] <= r["annealing_temp"] <= r["gradient"][1])
    case("the limiting primer is the cooler one",
         r["limiting_tm"] == min(r["forward_tm"], r["reverse_tm"]))
    case("no tail is reported when there is none", r["tailed"] is False)

    case("screening gets a standard Taq",
         recommend(balanced_f, balanced_r, 600, purpose="colony")["enzyme"] == "taq_hs")
    case("so does the screen purpose",
         recommend(balanced_f, balanced_r, 600, purpose="screen")["enzyme"] == "taq_hs")
    case("a long amplicon moves off the fast enzyme",
         recommend(balanced_f, balanced_r, 8000)["enzyme"] == "expremier")
    case("so does a crude template",
         recommend(balanced_f, balanced_r, 1500, template="crude")["enzyme"] == "expremier")
    case("so does a repetitive template",
         recommend(balanced_f, balanced_r, 1500, repetitive=True)["enzyme"] == "expremier")
    case("and so does a GC-rich pair", recommend(gc_f, gc_r, 1500)["enzyme"] == "expremier")
    case("the reason names the GC content", "GC" in recommend(gc_f, gc_r, 1500)["why_enzyme"])
    case("an explicit GC value overrides the primers",
         recommend(balanced_f, balanced_r, 1500, gc=80)["enzyme"] == "expremier")
    case("screening wins over GC-rich, because the test comes first",
         recommend(gc_f, gc_r, 600, purpose="colony")["enzyme"] == "taq_hs")

    case("a GC-rich reaction mentions the additives",
         any("DMSO" in x for x in recommend(gc_f, gc_r, 1500)["notes"]))
    case("the fast enzyme comes with its short-annealing warning",
         any("short" in x for x in r["notes"]))
    case("a crude template uses the slower extension rate",
         recommend(balanced_f, balanced_r, 2000, template="crude")["extension_s"]
         > recommend(balanced_f, balanced_r, 2000)["extension_s"])

    # Lower case anneals, upper case is the added tail -- the convention split_primer reads.
    tailed = recommend("GCGCGGATCC" + balanced_f.lower(), balanced_r, 1500)
    case("a tailed primer is noticed", tailed["tailed"] is True)
    case("and the temperature comes from the annealing part only",
         tailed["forward_anneals"] == balanced_f.lower())
    case("the tail is mentioned", any("tail" in x for x in tailed["notes"]))

    case("site-directed mutagenesis gets the whole-plasmid program",
         "DpnI" in recommend(balanced_f, balanced_r, 5000, purpose="sdm")["program"])
    hot = recommend(gc_f + "GCGC", gc_r + "CGCG", 1500)
    case("two hot primers on a 68 C enzyme suggest two-step", hot["twostep"] is True)
    case("and the program then has no annealing step", "anneal" not in hot["program"])

    case("the annealing temperature never goes below the floor",
         recommend("AAAATTTTAAAATTTTAAAA", "TTTTAAAATTTTAAAATTTT", 500)["annealing_temp"] >= TA_FLOOR)
    case("nor above the ceiling", hot["annealing_temp"] <= TA_CEILING)

    for bad, why in ((dict(purpose="nonsense"), "an unknown purpose"),
                     (dict(template="nonsense"), "an unknown template")):
        try:
            recommend(balanced_f, balanced_r, 1500, **bad)
            case(f"{why} raises", False)
        except ValueError:
            case(f"{why} raises", True)
    try:
        recommend("A", balanced_r, 1500)
        case("a primer too short to have a temperature raises", False)
    except ValueError:
        case("a primer too short to have a temperature raises", True)

    text = format_recommendation(r, "cloning", "plasmid", 1500)
    case("the formatted output names the enzyme and the bracket",
         r["enzyme_label"] in text and "bracket" in text)
    case("and says it is a starting point", "starting point" in text)

    for bad, why in ((("AC", balanced_r, 1500), "a 2 nt primer"),
                     ((balanced_f, "ACGTAC", 1500), "a 6 nt primer"),
                     ((balanced_f, balanced_r, 0), "a zero-length amplicon"),
                     ((balanced_f, balanced_r, -500), "a negative amplicon")):
        try:
            recommend(*bad)
            case(f"{why} raises", False)
        except ValueError:
            case(f"{why} raises", True)
    case("an 8 nt primer is the shortest that is modelled",
         recommend("ACGTACGT", balanced_r, 1500)["forward_tm"] is not None)
    case("the fast enzyme's own annealing time reaches the program",
         "anneal 57 C 5s" in recommend(balanced_f, balanced_r, 1200)["program"]
         or "5s" in recommend(balanced_f, balanced_r, 1200)["program"])

    print(f"recommend selftest {ok}/{n} passed")
    return 0 if ok == n else 1


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if "--selftest" in argv:
        return _selftest()
    ap = argparse.ArgumentParser(prog="python -m clonebench.recommend",
                                 description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--fwd", required=True, help="forward primer; mixed case marks a tail")
    ap.add_argument("--rev", required=True)
    ap.add_argument("--len", type=int, required=True, dest="length")
    ap.add_argument("--purpose", choices=list(PURPOSES), default="cloning")
    ap.add_argument("--template", choices=list(TEMPLATES), default="plasmid")
    ap.add_argument("--repetitive", action="store_true")
    ap.add_argument("--gc", type=float, help="amplicon GC per cent, if you know it")
    ap.add_argument("--na", type=float, default=0.05)
    ap.add_argument("--mg", type=float, default=0.0015)
    ap.add_argument("--dntp", type=float, default=0.0008)
    a = ap.parse_args(argv)
    try:
        r = recommend(a.fwd, a.rev, a.length, a.purpose, a.template, a.repetitive, a.gc,
                      a.na, a.mg, a.dntp)
    except ValueError as exc:
        print(f"  cannot recommend: {exc}")
        return 2
    print(format_recommendation(r, a.purpose, a.template, a.length))
    return 0


if __name__ == "__main__":
    sys.exit(main())
