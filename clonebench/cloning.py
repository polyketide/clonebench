"""cloning -- the arithmetic between nanograms, picomoles and copies, and insert-to-vector ratios.

Two things you otherwise do on a scrap of paper at the bench:

  dna    nanograms of double-stranded DNA to picomoles and molecules, or back, for a given length
  ratio  how much insert to add for a target molar ratio to the vector, for one insert or several

The formulas are the published ones, not anybody's code:

  pmol    = ng * 1000 / (bp * MW_per_bp)
  copies  = pmol * 6.02214076e11                 (Avogadro, scaled from moles to picomoles)

MW_per_bp defaults to 650 g/mol, the convention most calculators use. Pass `--seq` instead and the
weight is summed from the sequence itself: the nucleotide monophosphate residues of both strands, with
the standard end correction for 5'-hydroxyl ends (-61.96 per strand).

Worth knowing before you mix the two, because it surprised us when we measured it. Base composition
barely matters: an A-T pair weighs 617.4 g/mol and a G-C pair 618.4, so going from an all-AT to an
all-GC fragment moves the answer by 0.2 per cent. What does matter is the convention. Summing residues
gives about 618 g/mol per base pair, and the 650 default sits about 5 per cent above it, so the same
50 ng is 1.05 times as many picomoles under `--seq` as under `--bp`. Neither is wrong; 650 is a round
number in long use. Pick one and stay with it, and do not read a 5 per cent step as having learnt
something about your fragment.

For context, a 5 per cent error in molarity is smaller than the spread between two readings of the same
tube on most spectrophotometers, so this decides nothing on its own. It is worth stating only because
the two numbers look like the same quantity and are not.

A molar ratio is a starting point that assumes both fragments are what the gel says and are present at
the concentration the spectrophotometer says. When an assembly fails, the ratio is rarely the reason;
the DNA not being what you think it is, is.

CLI:
  python -m clonebench.cloning dna --bp 1000 --ng 50
  python -m clonebench.cloning dna --seq ACGT... --pmol 0.1
  python -m clonebench.cloning ratio --vector-bp 5000 --insert-bp 900 --vector-ng 50
  python -m clonebench.cloning ratio --vector-bp 5000 --insert-bp 900,1200 --combined 200
  python -m clonebench.cloning --selftest
"""
from __future__ import annotations

import argparse
import sys

from .seq import SequenceError, clean, read_fasta_arg

AVOGADRO = 6.02214076e23
MW_PER_BP = 650.0

# Average residue weight of each deoxynucleotide monophosphate within a chain.
_MW_NUCLEOTIDE = {"A": 313.21, "T": 304.20, "C": 289.18, "G": 329.21}
_END_CORRECTION = -61.96        # per strand, for a 5'-hydroxyl end
_PAIR = {"A": "T", "T": "A", "C": "G", "G": "C"}


def mw_from_sequence(seq: str) -> float | None:
    """Molecular weight of the duplex of this sequence, g/mol. None when there is no usable sequence."""
    s = clean(seq)
    if not s:
        return None
    top = sum(_MW_NUCLEOTIDE[c] for c in s) + _END_CORRECTION
    bottom = sum(_MW_NUCLEOTIDE[_PAIR[c]] for c in s) + _END_CORRECTION
    return top + bottom


def _check_length(bp: int) -> None:
    if bp <= 0:
        raise ValueError(f"{bp} bp is not a length")


def ng_to_pmol(ng: float, bp: int, mw_per_bp: float = MW_PER_BP) -> float:
    _check_length(bp)
    return ng * 1000.0 / (bp * mw_per_bp)


def pmol_to_ng(pmol: float, bp: int, mw_per_bp: float = MW_PER_BP) -> float:
    _check_length(bp)
    return pmol * bp * mw_per_bp / 1000.0


def pmol_to_copies(pmol: float) -> float:
    return pmol * AVOGADRO * 1e-12


def _check_plan(vector_bp: int, insert_bps: list[int], ratio: float) -> None:
    _check_length(vector_bp)
    if not insert_bps:
        raise ValueError("give at least one insert length")
    for bp in insert_bps:
        _check_length(bp)
    if ratio <= 0:
        raise ValueError(f"a molar ratio of {ratio} is not a ratio")


def ratio_at_fixed_vector(vector_bp: int, insert_bps: list[int], vector_ng: float,
                          ratio: float) -> dict:
    """Insert masses for a fixed amount of vector. Each insert is `ratio` times the vector in moles."""
    _check_plan(vector_bp, insert_bps, ratio)
    if vector_ng <= 0:
        raise ValueError(f"{vector_ng} ng of vector is not an amount")
    v_pmol = ng_to_pmol(vector_ng, vector_bp)
    inserts = [{"bp": bp, "pmol": ratio * v_pmol, "ng": pmol_to_ng(ratio * v_pmol, bp)}
               for bp in insert_bps]
    return {"vector": {"bp": vector_bp, "ng": vector_ng, "pmol": v_pmol},
            "inserts": inserts, "total_ng": vector_ng + sum(i["ng"] for i in inserts)}


def ratio_at_fixed_total(vector_bp: int, insert_bps: list[int], combined_ng: float,
                         ratio: float) -> dict:
    """The same ratio, but scaled so vector and inserts together come to `combined_ng`.

    combined = (MW/1000) * v_pmol * (vector_bp + ratio * sum(insert_bp)), solved for the vector.
    """
    _check_plan(vector_bp, insert_bps, ratio)
    if combined_ng <= 0:
        raise ValueError(f"a combined {combined_ng} ng is not an amount")
    denom = (MW_PER_BP / 1000.0) * (vector_bp + ratio * sum(insert_bps))
    v_pmol = combined_ng / denom
    inserts = [{"bp": bp, "pmol": ratio * v_pmol, "ng": pmol_to_ng(ratio * v_pmol, bp)}
               for bp in insert_bps]
    return {"vector": {"bp": vector_bp, "ng": pmol_to_ng(v_pmol, vector_bp), "pmol": v_pmol},
            "inserts": inserts, "total_ng": combined_ng}


def _selftest() -> int:
    ok = n = 0

    def case(name, cond):
        nonlocal ok, n
        n += 1
        if cond:
            ok += 1
        else:
            print(f"  FAIL {name}")

    def close(a, b, rel=1e-9):
        return abs(a - b) <= rel * max(abs(a), abs(b), 1.0)

    # 1 kb at 650 g/mol/bp weighs 650,000 g/mol, so 650 ng is exactly 1 pmol. Arithmetic, not a pin.
    case("650 ng of 1 kb is 1 pmol", close(ng_to_pmol(650.0, 1000), 1.0))
    case("and back again", close(pmol_to_ng(1.0, 1000), 650.0))
    case("ng to pmol and back is the identity", close(pmol_to_ng(ng_to_pmol(37.5, 1234), 1234), 37.5))
    case("half the length is twice the moles",
         close(ng_to_pmol(100, 500), 2 * ng_to_pmol(100, 1000)))
    case("1 pmol is 6.022e11 molecules", close(pmol_to_copies(1.0), 6.02214076e11))
    case("copies scale with moles", close(pmol_to_copies(2.5), 2.5 * pmol_to_copies(1.0)))

    # Summing residues is exact arithmetic, so this is ground truth rather than a regression pin.
    balanced = "ACGT" * 250                                   # 1000 bp, 50 per cent GC
    mw = mw_from_sequence(balanced)
    case("the duplex weight is the sum of both strands plus one end correction each",
         close(mw, 250 * 2 * sum(_MW_NUCLEOTIDE[c] for c in "ACGT") + 2 * _END_CORRECTION))
    # The documented facts: a base pair weighs about 618 g/mol whatever it is, and the 650 convention
    # sits about 5 per cent above that. If either claim stops holding, the docstring is now wrong.
    case("a base pair weighs about 618 g/mol", 617.0 < mw / len(balanced) < 619.0)
    case("composition moves it by well under 1 per cent",
         abs(mw_from_sequence("GC" * 500) - mw_from_sequence("AT" * 500))
         / mw_from_sequence("AT" * 500) < 0.01)
    case("the 650 convention is 4 to 6 per cent above the summed weight",
         0.04 < (MW_PER_BP - mw / len(balanced)) / MW_PER_BP < 0.06)
    case("a GC-rich duplex weighs very slightly more than an AT-rich one",
         mw_from_sequence("GC" * 100) > mw_from_sequence("AT" * 100))
    case("the duplex weight is symmetric under reverse complement",
         close(mw_from_sequence("AAACGGGT"), mw_from_sequence("ACCCGTTT")))
    case("no sequence, no weight", mw_from_sequence("") is None and mw_from_sequence("...") is None)
    case("the exact weight is about twice one strand's",
         close(mw_from_sequence("ACGT"), sum(_MW_NUCLEOTIDE[c] for c in "ACGT") * 2
               + 2 * _END_CORRECTION))

    r = ratio_at_fixed_vector(5000, [1000], vector_ng=50.0, ratio=2.0)
    case("at a fixed vector, the insert is twice the vector in moles",
         close(r["inserts"][0]["pmol"], 2 * r["vector"]["pmol"]))
    case("a fifth of the length at twice the moles is two fifths of the mass",
         close(r["inserts"][0]["ng"], 50.0 * 2 * 1000 / 5000))
    case("the total is the vector plus the inserts",
         close(r["total_ng"], 50.0 + r["inserts"][0]["ng"]))
    r3 = ratio_at_fixed_vector(5000, [1000, 1000, 1000], vector_ng=50.0, ratio=1.0)
    case("three equal inserts get equal masses",
         len({round(i["ng"], 9) for i in r3["inserts"]}) == 1)

    t = ratio_at_fixed_total(5000, [900, 1200], combined_ng=200.0, ratio=2.0)
    case("at a fixed total, the masses add up to it", close(t["total_ng"], 200.0))
    case("and really add up when recomputed",
         close(t["vector"]["ng"] + sum(i["ng"] for i in t["inserts"]), 200.0, 1e-9))
    case("each insert is still twice the vector in moles",
         all(close(i["pmol"], 2 * t["vector"]["pmol"]) for i in t["inserts"]))
    case("a bigger ratio leaves the vector a smaller share",
         ratio_at_fixed_total(5000, [900], 200.0, 4.0)["vector"]["ng"]
         < ratio_at_fixed_total(5000, [900], 200.0, 1.0)["vector"]["ng"])
    case("a 1:1 ratio on an equal-length insert splits the mass evenly",
         close(ratio_at_fixed_total(1000, [1000], 200.0, 1.0)["vector"]["ng"], 100.0))

    # Refusals, because the arithmetic divides by the length and multiplies by the ratio.
    for call, why in (
        (lambda: ng_to_pmol(50, 0), "zero length"),
        (lambda: ng_to_pmol(50, -1000), "negative length"),
        (lambda: pmol_to_ng(1, 0), "zero length the other way"),
        (lambda: ratio_at_fixed_vector(0, [900], 50, 2.0), "zero vector length"),
        (lambda: ratio_at_fixed_vector(5000, [], 50, 2.0), "no inserts"),
        (lambda: ratio_at_fixed_vector(5000, [0], 50, 2.0), "a zero-length insert"),
        (lambda: ratio_at_fixed_vector(5000, [900], 0, 2.0), "no vector"),
        (lambda: ratio_at_fixed_vector(5000, [900], 50, 0), "a zero ratio"),
        (lambda: ratio_at_fixed_total(5000, [900], 0, 2.0), "a zero total"),
        (lambda: ratio_at_fixed_total(5000, [900], 200, -1), "a negative ratio"),
    ):
        try:
            call()
            case(f"{why} raises", False)
        except ValueError:
            case(f"{why} raises", True)

    print(f"cloning selftest {ok}/{n} passed")
    return 0 if ok == n else 1


def _print_plan(plan: dict, ratio: float) -> None:
    v = plan["vector"]
    print(f"  vector  {v['bp']:>6} bp   {v['ng']:8.2f} ng   {v['pmol']:.4g} pmol")
    for i, ins in enumerate(plan["inserts"], 1):
        print(f"  insert{i} {ins['bp']:>6} bp   {ins['ng']:8.2f} ng   {ins['pmol']:.4g} pmol")
    parts = ":".join([f"{ratio:g}"] * len(plan["inserts"]) + ["1"])
    print(f"  total   {plan['total_ng']:>13.1f} ng   (molar ratio insert...:vector = {parts})")


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if "--selftest" in argv:
        return _selftest()
    ap = argparse.ArgumentParser(prog="python -m clonebench.cloning",
                                 description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dna", help="nanograms, picomoles and copies")
    d.add_argument("--bp", type=int, default=1000)
    d.add_argument("--seq", help="use this sequence's own weight; '@file' reads a FASTA")
    d.add_argument("--ng", type=float)
    d.add_argument("--pmol", type=float)
    r = sub.add_parser("ratio", help="insert-to-vector masses for a molar ratio")
    r.add_argument("--vector-bp", type=int, required=True)
    r.add_argument("--insert-bp", required=True, help="one length, or several separated by commas")
    r.add_argument("--vector-ng", type=float, help="fix the vector amount")
    r.add_argument("--combined", type=float, help="instead, fix the total of vector plus inserts")
    r.add_argument("--ratio", type=float, default=2.0, help="moles of each insert per mole of vector")
    a = ap.parse_args(argv)

    if a.cmd == "dna":
        bp, mw_per_bp, how = a.bp, MW_PER_BP, "650 g/mol/bp average"
        if a.seq:
            try:
                s = clean(read_fasta_arg(a.seq))
            except SequenceError as exc:
                print(f"  {exc}")
                return 2
            mw = mw_from_sequence(s)
            if mw is None:
                print("  that sequence has no A, C, G or T in it")
                return 2
            bp, mw_per_bp, how = len(s), mw / len(s), "computed from the sequence"
        if a.ng is None and a.pmol is None:
            print("  give --ng or --pmol")
            return 2
        if bp <= 0:
            print(f"  {bp} bp is not a length")
            return 2
        if a.ng is not None:
            pmol = ng_to_pmol(a.ng, bp, mw_per_bp)
            print(f"  {a.ng:g} ng of {bp} bp double-stranded DNA  ({how})")
            print(f"    = {pmol:.4g} pmol = {pmol * 1000:.4g} fmol = {pmol_to_copies(pmol):.3e} molecules")
        else:
            print(f"  {a.pmol:g} pmol of {bp} bp double-stranded DNA  ({how})")
            print(f"    = {pmol_to_ng(a.pmol, bp, mw_per_bp):.4g} ng = "
                  f"{pmol_to_copies(a.pmol):.3e} molecules")
        return 0

    try:
        inserts = [int(x) for x in a.insert_bp.split(",")]
    except ValueError:
        print(f"  --insert-bp wants lengths in base pairs, separated by commas; got {a.insert_bp!r}")
        return 2
    try:
        if a.vector_ng is not None:
            plan = ratio_at_fixed_vector(a.vector_bp, inserts, a.vector_ng, a.ratio)
        else:
            plan = ratio_at_fixed_total(a.vector_bp, inserts, a.combined or 200.0, a.ratio)
            print(f"  scaled to a combined {plan['total_ng']:g} ng")
    except ValueError as exc:
        print(f"  {exc}")
        return 2
    _print_plan(plan, a.ratio)
    return 0


if __name__ == "__main__":
    sys.exit(main())
