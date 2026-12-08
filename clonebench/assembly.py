"""assembly -- predict the product of an overlap-based assembly before you set the reaction up.

Overlap assembly (the Gibson family, and the In-Fusion style of it) joins fragments that share identical
sequence at their ends: the 3' end of one fragment is the same as the 5' start of the next, over some
homology arm. This module finds those shared ends, works out the order, and builds the sequence the
reaction should produce. Fragments are reverse complemented when that is the orientation that fits, and
the result says which ones were flipped.

What it is: the ideal product. Perfect arms, every junction behaving, nothing recombining anywhere it
should not. That makes it good for catching a planning mistake -- an arm that is too short, a fragment
pointing the wrong way, a set that cannot close into a circle -- and useless for predicting whether the
reaction will work. A design that assembles cleanly here can still fail at the bench, and the sequence
printed here is a prediction to check your clones against, not a result.

Two limits worth stating. The search is greedy: it takes the first fragment that extends the chain, so a
set where several fragments share the same arm may assemble in an order you did not intend, and the
`alternatives` count tells you when that was possible. And an overlap is only recognised between the
*ends* of fragments, which is what the chemistry does; internal repeats are not considered.

CLI:
  python -m clonebench.assembly --vector @vec.fa --insert @ins.fa
  python -m clonebench.assembly --vector ACGT... --insert ACGT... --insert ACGT... --min-overlap 20
  python -m clonebench.assembly --vector @vec.fa --insert @ins.fa --linear --print-sequence
  python -m clonebench.assembly --selftest
"""
from __future__ import annotations

import argparse
import sys

from .seq import SequenceError, clean, read_fasta_arg, revcomp

DEFAULT_MIN_OVERLAP = 15
DEFAULT_MAX_OVERLAP = 60


class AssemblyError(Exception):
    """The fragments as given cannot be assembled. The message says what was missing."""


def overlap_length(a: str, b: str, minimum: int = DEFAULT_MIN_OVERLAP,
                   maximum: int = DEFAULT_MAX_OVERLAP) -> int:
    """The longest shared end, between `minimum` and `maximum`, where a's 3' end equals b's 5' start.

    Longest rather than shortest: a longer identity is the real arm, and a shorter one inside it is the
    same junction counted short. 0 when there is none in range.
    """
    for k in range(min(maximum, len(a), len(b)), minimum - 1, -1):
        if a[-k:] == b[:k]:
            return k
    return 0


def order_fragments(fragments: list[str], minimum: int = DEFAULT_MIN_OVERLAP) -> dict:
    """Chain the fragments, keeping the first one where it is and flipping others as needed.

    The first fragment is the reference -- the vector, normally -- so the product comes back in its
    orientation instead of an arbitrary one.
    """
    chain = [fragments[0]]
    joins: list[int] = []
    flipped: list[int] = []
    alternatives = 0
    remaining = list(enumerate(fragments[1:], start=1))

    while remaining:
        current = chain[-1]
        fits = [(idx, cand, flip) for idx, frag in remaining
                for cand, flip in ((frag, False), (revcomp(frag), True))
                if overlap_length(current, cand, minimum)]
        if not fits:
            raise AssemblyError(
                f"no shared end of at least {minimum} bp extends the chain after "
                f"{len(chain)} fragment(s); check the arms and the orientations")
        if len(fits) > 1:
            alternatives += len(fits) - 1
        idx, cand, flip = fits[0]
        joins.append(overlap_length(current, cand, minimum))
        chain.append(cand)
        if flip:
            flipped.append(idx)
        remaining = [(i, f) for i, f in remaining if i != idx]

    closing = overlap_length(chain[-1], chain[0], minimum)
    return {"chain": chain, "joins": joins, "flipped": flipped,
            "alternatives": alternatives, "closing": closing}


def assemble(vector: str, inserts: list[str], minimum: int = DEFAULT_MIN_OVERLAP,
             circular: bool = True) -> dict:
    """Build the predicted product. Raises AssemblyError when the set cannot be chained, or cannot
    close into a circle while `circular` is asked for."""
    if minimum < 1:
        raise AssemblyError(f"a minimum overlap of {minimum} bp is not an overlap")
    if not inserts:
        # One fragment has no junction to read. It used to close on its own repeated end and return a
        # product shorter than the input, which looks like an answer: 128 bp of a 16 bp repeat came
        # back as a confident 80 bp circle.
        raise AssemblyError("give at least one fragment besides the vector: a single fragment has no "
                            "junction to assemble, and self-circularising on a repeat would silently "
                            "shorten it")
    for i, frag in enumerate([vector] + inserts):
        if len(frag) < minimum:
            raise AssemblyError(f"fragment {i} is {len(frag)} bp, shorter than the {minimum} bp "
                                f"overlap asked for")
    ordered = order_fragments([vector] + inserts, minimum)
    chain, joins = ordered["chain"], list(ordered["joins"])
    if circular:
        if not ordered["closing"]:
            raise AssemblyError(
                f"the chain does not close: the last fragment's 3' end does not match the first "
                f"fragment's 5' start over at least {minimum} bp")
        joins.append(ordered["closing"])

    product = chain[0]
    for i in range(1, len(chain)):
        product += chain[i][joins[i - 1]:]
    if circular:
        product = product[:-joins[-1]]

    gc = sum(product.count(b) for b in "GC")
    return {"length": len(product), "gc_percent": round(100 * gc / len(product), 1) if product else 0.0,
            "fragments": len(chain), "joins": joins, "flipped": ordered["flipped"],
            "alternatives": ordered["alternatives"], "circular": circular, "product": product}


def _cut_circle(circle: str, cuts: list[int], arm: int) -> list[str]:
    """Split a circular sequence into fragments that share `arm` bp at every junction.

    The inverse of what `assemble` does, so a round trip through both is a real test rather than a
    restatement of the same code.
    """
    out = []
    n = len(circle)
    doubled = circle + circle
    for i, start in enumerate(cuts):
        end = cuts[(i + 1) % len(cuts)]
        span = (end - start) % n or n
        out.append(doubled[start:start + span + arm])
    return out


def _selftest() -> int:
    import random
    ok = n = 0

    def case(name, cond):
        nonlocal ok, n
        n += 1
        if cond:
            ok += 1
        else:
            print(f"  FAIL {name}")

    case("a shared end is found", overlap_length("AAAACCCGGGTTT", "GGGTTTAAAACC", 6) == 6)
    case("the longest shared end wins, not the shortest",
         overlap_length("AAACCCGGGTTTT", "GGGTTTTAAACCC", 4) == 7)
    case("no shared end is 0", overlap_length("AAAAAAAA", "CCCCCCCC", 4) == 0)
    case("an overlap shorter than the minimum does not count",
         overlap_length("AAAACCCGGGTTT", "GGGTTTAAAACC", 10) == 0)
    case("the maximum caps what is reported",
         overlap_length("AC" * 50, "AC" * 50, 4, maximum=10) == 10)
    # a's 3' end is GGGGGG and b starts with it, but b ends in CCCCCC and a does not start with that.
    case("the overlap is directional: a's 3' end against b's 5' start",
         overlap_length("AAAAAAGGGGGG", "GGGGGGCCCCCC", 6) == 6
         and overlap_length("GGGGGGCCCCCC", "AAAAAAGGGGGG", 6) == 0)

    random.seed(11)
    circle = "".join(random.choice("ACGT") for _ in range(3000))

    # One insert into a vector, both cut from a known circle: the product must be that circle back.
    frags = _cut_circle(circle, [0, 1200], arm=20)
    r = assemble(frags[0], frags[1:], minimum=15)
    case("a two-fragment circle reassembles to the original length", r["length"] == len(circle))
    case("and to the original sequence", r["product"] == circle)
    case("both junctions are reported at the arm length", r["joins"] == [20, 20])
    case("nothing needed flipping", r["flipped"] == [])

    # Four fragments, same test.
    frags4 = _cut_circle(circle, [0, 700, 1500, 2300], arm=25)
    r4 = assemble(frags4[0], frags4[1:], minimum=15)
    case("a four-fragment circle reassembles to the original sequence", r4["product"] == circle)
    case("every junction is reported", len(r4["joins"]) == 4)
    case("the fragment count includes the vector", r4["fragments"] == 4)

    # The same fragments with one handed in backwards must still assemble, and say that it was flipped.
    flipped_in = [revcomp(frags4[1])] + frags4[2:]
    rf = assemble(frags4[0], flipped_in, minimum=15)
    case("a fragment given in the wrong orientation is flipped", rf["flipped"] == [1])
    case("and the product is unchanged", rf["product"] == circle)

    # Linear assembly keeps the closing arm instead of trimming it.
    rl = assemble(frags[0], frags[1:], minimum=15, circular=False)
    case("a linear product keeps the trailing arm", rl["length"] == len(circle) + 20)
    case("a linear product is the circular one plus that arm",
         rl["product"] == circle + circle[:20])

    # Failure modes must raise rather than return something plausible.
    try:
        assemble(frags[0], ["ACGT" * 30], minimum=15)
        case("an unrelated fragment raises", False)
    except AssemblyError as exc:
        case("an unrelated fragment raises", "no shared end" in str(exc))
    try:
        assemble(frags[0], frags[1:], minimum=30)
        case("an arm shorter than the minimum raises", False)
    except AssemblyError:
        case("an arm shorter than the minimum raises", True)

    # A chain that joins but cannot close: only a circular assembly should complain.
    # Trim the arm that closes the last fragment back onto the vector, leaving the first junction
    # intact: the chain still builds, so only a circular product should complain.
    open_set = _cut_circle(circle, [0, 1200], arm=20)
    open_set[1] = open_set[1][:-20]
    try:
        assemble(open_set[0], open_set[1:], minimum=15)
        case("a set that cannot close raises for a circular product", False)
    except AssemblyError as exc:
        case("a set that cannot close raises for a circular product", "does not close" in str(exc))
    case("the same set is fine as a linear product",
         assemble(open_set[0], open_set[1:], minimum=15, circular=False)["length"] == len(circle))

    case("GC per cent is reported", 0 <= r["gc_percent"] <= 100)
    case("a shared arm appears once in the product, not twice",
         r["product"].count(circle[:20]) == 1)

    # Refusals that used to be plausible-looking answers.
    repeat = "AGTCCTGAATTCGGAC" * 8
    try:
        assemble(repeat, [], minimum=15)
        case("a single fragment raises instead of circularising on its own repeat", False)
    except AssemblyError as exc:
        case("a single fragment raises instead of circularising on its own repeat",
             "single fragment" in str(exc))
    for bad in (0, -5):
        try:
            assemble(frags[0], frags[1:], minimum=bad)
            case(f"a minimum overlap of {bad} raises", False)
        except AssemblyError:
            case(f"a minimum overlap of {bad} raises", True)
    try:
        assemble(frags[0], ["ACGT"], minimum=15)
        case("a fragment shorter than the overlap raises", False)
    except AssemblyError as exc:
        case("a fragment shorter than the overlap raises", "shorter than" in str(exc))

    print(f"assembly selftest {ok}/{n} passed")
    return 0 if ok == n else 1



def _asm_esc(s: object) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def render_assembly_html(r: dict) -> str:
    """Render a standalone zero-CDN offline HTML report (Mode B, EN / 日本語 switchable) for overlap assembly."""
    joins = _asm_esc(r.get("joins", []))
    prod = _asm_esc(r.get("product", ""))
    topo = "circular" if r.get("circular") else "linear"
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>clonebench — Overlap Assembly Verification Report</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:960px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:12px;margin-bottom:16px}}
  .card{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px 16px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:19px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px}}
  pre{{background:#0f172a;color:#e2e8f0;padding:12px;border-radius:8px;white-space:pre-wrap;word-break:break-all;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="clonebench — Overlap Assembly Product Verification" data-ja="clonebench — シームレス重複アセンブリ産物検証レポート">clonebench — Overlap Assembly Product Verification</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="100% Standalone HTML (Zero Network)" data-ja="完全スタンドアロンHTML（通信ゼロ）">100% Standalone HTML (Zero Network)</div>
    </div>
    <div style="display:flex;gap:8px">
      <a class="btn" href="https://polyketide.github.io/clonebench/" target="_blank" rel="noopener" data-en="🌐 Open Live Web App" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Web App</a>
      <button class="btn act" id="b-en" onclick="setL('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setL('ja')">日本語</button>
    </div>
  </div>
  <div class="grid">
    <div class="card"><div class="lbl" data-en="Topology" data-ja="トポロジー">Topology</div><div class="val">{topo}</div></div>
    <div class="card"><div class="lbl" data-en="Product Length" data-ja="産物塩基長">Product Length</div><div class="val">{r['length']} bp</div></div>
    <div class="card"><div class="lbl" data-en="GC Content" data-ja="GC 含量">GC Content</div><div class="val">{r['gc_percent']}%</div></div>
    <div class="card"><div class="lbl" data-en="Junction Overlaps" data-ja="接合部重複長">Junction Overlaps</div><div class="val">{joins} bp</div></div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Predicted Assembled Sequence (5' → 3')" data-ja="予測アセンブリ完了配列 (5' → 3')">Predicted Assembled Sequence (5' → 3')</div>
    <pre>{prod}</pre>
  </div>
</div>
<script>
function setL(l){{
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
}}
</script>
</body>
</html>"""


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if "--selftest" in argv:
        return _selftest()
    ap = argparse.ArgumentParser(prog="python -m clonebench.assembly",
                                 description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--vector", required=True, help="the linearised vector, or '@file' for a FASTA")
    ap.add_argument("--insert", action="append", default=[], help="an insert; repeat for several")
    ap.add_argument("--min-overlap", type=int, default=DEFAULT_MIN_OVERLAP)
    ap.add_argument("--linear", action="store_true", help="do not close the product into a circle")
    ap.add_argument("--print-sequence", action="store_true")
    ap.add_argument("--html", help="write a standalone interactive HTML assembly report")
    a = ap.parse_args(argv)

    try:
        vector = clean(read_fasta_arg(a.vector))
        inserts = [clean(read_fasta_arg(x)) for x in a.insert]
    except SequenceError as exc:
        print(f"  {exc}")
        return 2
    if not inserts:
        ap.error("give at least one --insert")
    if a.min_overlap < 1:
        print(f"  --min-overlap {a.min_overlap} is not an overlap")
        return 2
    try:
        r = assemble(vector, inserts, a.min_overlap, circular=not a.linear)
    except AssemblyError as exc:
        print(f"  cannot assemble: {exc}")
        return 1

    print(f"  {r['fragments']} fragments (vector + {len(inserts)} insert(s)); "
          f"junction arms {r['joins']} bp")
    print(f"  predicted {'circular' if r['circular'] else 'linear'} product: "
          f"{r['length']} bp, {r['gc_percent']}% GC")
    if r["flipped"]:
        print(f"  reverse complemented to fit: insert(s) {r['flipped']}")
    if r["alternatives"]:
        print(f"  {r['alternatives']} point(s) where another fragment also fitted; the order shown is "
              f"one of several, so check it is the one you meant")
    if a.print_sequence:
        print(r["product"])
    if a.html:
        import pathlib as _pl
        _p = _pl.Path(a.html)
        _p.parent.mkdir(parents=True, exist_ok=True)
        _p.write_text(render_assembly_html(r), encoding="utf-8")
    print("  the ideal product: good for catching a design mistake, not for predicting the reaction")
    return 0


if __name__ == "__main__":
    sys.exit(main())
