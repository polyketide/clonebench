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
import math
import re
import sys

from . import pcr
from .seq import CODON, SequenceError, clean, gc_percent, read_fasta_arg, revcomp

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
    order = [0]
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
        order.append(idx)
        if flip:
            flipped.append(idx)
        remaining = [(i, f) for i, f in remaining if i != idx]

    closing = overlap_length(chain[-1], chain[0], minimum)
    return {"chain": chain, "order": order, "joins": joins, "flipped": flipped,
            "alternatives": alternatives, "closing": closing}


_RESTRICTION_ENZYMES = (
    ("EcoRI", "GAATTC"), ("BamHI", "GGATCC"), ("HindIII", "AAGCTT"),
    ("NdeI", "CATATG"), ("XhoI", "CTCGAG"), ("NcoI", "CCATGG"),
    ("NotI", "GCGGCCGC"), ("KpnI", "GGTACC"), ("SacI", "GAGCTC"),
    ("SalI", "GTCGAC"), ("XbaI", "TCTAGA"), ("SpeI", "ACTAGT"),
    ("PstI", "CTGCAG"), ("SmaI", "CCCGGG"), ("BglII", "AGATCT"),
    ("EcoRV", "GATATC"), ("AgeI", "ACCGGT"), ("NheI", "GCTAGC"),
    ("BsaI", "GGTCTC"), ("BsmBI", "CGTCTC"),
)


def _find_orfs(sequence: str, circular: bool = True, min_bp: int = 150) -> list[dict]:
    """Find ATG->stop ORFs >= `min_bp` on both strands (handling origin wrap if circular)."""
    n = len(sequence)
    if n < min_bp:
        return []
    orfs: list[dict] = []
    seen: set[tuple[int, int, str]] = set()
    scan_len = 2 * n if circular else n
    for strand, seq_str in (("+", sequence), ("-", revcomp(sequence))):
        doubled = (seq_str + seq_str) if circular else seq_str
        for frame in (0, 1, 2):
            atg_pos: int | None = None
            for i in range(frame, scan_len - 2, 3):
                cod = doubled[i:i + 3]
                if cod == "ATG" and atg_pos is None:
                    if i < n:
                        atg_pos = i
                elif cod in ("TAA", "TAG", "TGA") and atg_pos is not None:
                    orf_len = i + 3 - atg_pos
                    if min_bp <= orf_len <= n:
                        if strand == "+":
                            p_start = atg_pos
                        else:
                            p_start = (n - (atg_pos + orf_len)) % n
                        key = (p_start, orf_len, strand)
                        if key not in seen:
                            seen.add(key)
                            orfs.append({
                                "start": p_start,
                                "end": (p_start + orf_len) % n or n,
                                "length": orf_len,
                                "aa_len": orf_len // 3 - 1,
                                "strand": strand,
                                "frame": frame + 1,
                                "wraps": (p_start + orf_len) > n,
                            })
                    atg_pos = None
                if atg_pos is None and i >= n:
                    break
    orfs.sort(key=lambda o: (-o["length"], o["start"]))
    return orfs[:12]


def _find_restriction_sites(sequence: str, circular: bool = True) -> list[dict]:
    """Locate common cloning restriction enzyme recognition sites."""
    n = len(sequence)
    if n < 6:
        return []
    doubled = (sequence + sequence) if circular else sequence
    sites: list[dict] = []
    for name, motif in _RESTRICTION_ENZYMES:
        mlen = len(motif)
        if n < mlen:
            continue
        limit = n if circular else (n - mlen + 1)
        rc_motif = revcomp(motif)
        positions: list[int] = []
        for i in range(limit):
            sub = doubled[i:i + mlen]
            if sub == motif or (rc_motif != motif and sub == rc_motif):
                positions.append(i)
        if positions:
            sites.append({
                "name": name,
                "site": motif,
                "positions": positions,
                "pos": positions[0],
                "count": len(positions),
                "unique": len(positions) == 1,
            })
    sites.sort(key=lambda x: (not x["unique"], x["pos"], x["name"]))
    return sites


def _find_repeats(sequence: str, min_len: int = 12, max_hits: int = 24) -> list[dict]:
    """Find maximal exact internal direct and inverted repeats of length >= `min_len`."""
    n = len(sequence)
    if n < 2 * min_len:
        return []
    kmer_pos: dict[str, list[int]] = {}
    for i in range(n - min_len + 1):
        kmer_pos.setdefault(sequence[i:i + min_len], []).append(i)
    hits: list[dict] = []
    for i in range(n - min_len + 1):
        k = sequence[i:i + min_len]
        pos_list = kmer_pos[k]
        if len(pos_list) > 1 and not (len(set(k)) <= 2 and len(pos_list) > 20):
            for j in pos_list[:24]:
                if j <= i:
                    continue
                if i > 0 and sequence[i - 1] == sequence[j - 1]:
                    continue
                L = min_len
                while j + L < n and i + L < j and sequence[i + L] == sequence[j + L]:
                    L += 1
                hits.append({
                    "kind": "direct", "start1": i, "end1": i + L,
                    "start2": j, "end2": j + L, "length": L, "seq": sequence[i:i + L],
                })
        rc_k = revcomp(k)
        rc_list = kmer_pos.get(rc_k)
        if rc_list and not (len(set(k)) <= 2 and len(rc_list) > 20):
            for p in rc_list[:24]:
                if p < i + min_len:
                    continue
                if i > 0 and p + min_len < n and sequence[i - 1] == revcomp(sequence[p + min_len]):
                    continue
                L = min_len
                while i + L < p - (L - min_len) and p + min_len - 1 - L >= 0:
                    if sequence[i + L] == revcomp(sequence[p + min_len - 1 - L]):
                        L += 1
                    else:
                        break
                a = p + min_len - L
                b = p + min_len
                if a >= i + L:
                    hits.append({
                        "kind": "inverted", "start1": i, "end1": i + L,
                        "start2": a, "end2": b, "length": L, "seq": sequence[i:i + L],
                    })
    hits.sort(key=lambda h: (-h["length"], h["start1"], h["start2"]))
    return hits[:max_hits]


def _find_homopolymers(sequence: str) -> list[dict]:
    """Find G>=5, C>=5, A>=7, T>=7 homopolymer tracts."""
    out: list[dict] = []
    for m in re.finditer(r"G{5,}|C{5,}|A{7,}|T{7,}", sequence):
        s_m = m.group(0)
        out.append({"start": m.start(), "end": m.end(), "length": len(s_m),
                    "base": s_m[0], "seq": s_m})
    return out


def _gc_bins(sequence: str, n_bins: int = 72) -> list[float]:
    """Binned GC% across `sequence` for radial/linear GC track."""
    n = len(sequence)
    if n == 0:
        return []
    bins = min(n_bins, max(12, n))
    out: list[float] = []
    for b in range(bins):
        s0 = int(b * n / bins)
        s1 = max(s0 + 1, int((b + 1) * n / bins))
        sub = sequence[s0:s1]
        out.append(round(100.0 * (sub.count("G") + sub.count("C")) / len(sub), 1))
    return out


def _safe_tm(s: str) -> float:
    if len(s) < 2:
        return 0.0
    v = pcr.tm_nn(s)
    return round(v, 1) if v is not None else 0.0


def analyze_plasmid(sequence: str, circular: bool = True) -> dict:
    """Compute plasmid-wide GC%, ORFs, restriction sites, repeats and homopolymers."""
    seq_clean = clean(sequence)
    n = len(seq_clean)
    return {
        "length": n,
        "circular": circular,
        "gc_percent": round(100.0 * (seq_clean.count("G") + seq_clean.count("C")) / n, 1) if n else 0.0,
        "orfs": _find_orfs(seq_clean, circular=circular),
        "restriction_sites": _find_restriction_sites(seq_clean, circular=circular),
        "repeats": _find_repeats(seq_clean),
        "homopolymers": _find_homopolymers(seq_clean),
        "gc_bins": _gc_bins(seq_clean),
    }


def assemble(vector: str, inserts: list[str], minimum: int = DEFAULT_MIN_OVERLAP,
             circular: bool = True, labels: list[str] | None = None) -> dict:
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
    order = ordered["order"]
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

    n_prod = len(product)
    raw_labels = labels or (["Vector"] + [f"Insert {idx}" for idx in range(1, len(inserts) + 1)])
    frag_viz: list[dict] = []
    junction_viz: list[dict] = []
    pos = 0
    for i, frag_seq in enumerate(chain):
        orig_idx = order[i]
        lbl = raw_labels[orig_idx] if orig_idx < len(raw_labels) else f"Frag {orig_idx}"
        f_start = pos
        f_end_raw = f_start + len(frag_seq)
        left_ov = joins[-1] if (circular and i == 0) else (joins[i - 1] if i > 0 else 0)
        right_ov = joins[i] if i < len(joins) else 0
        frag_viz.append({
            "index": i,
            "orig_index": orig_idx,
            "label": lbl,
            "start": f_start % n_prod if circular and n_prod else f_start,
            "end": (f_end_raw % n_prod or n_prod) if circular and n_prod else f_end_raw,
            "length": len(frag_seq),
            "core_length": max(0, len(frag_seq) - left_ov - right_ov),
            "flipped": orig_idx in ordered["flipped"],
            "gc_percent": gc_percent(frag_seq),
            "wraps": circular and f_end_raw > n_prod,
        })
        if i < len(chain) - 1:
            j_len = joins[i]
            j_start = f_end_raw - j_len
            j_end = f_end_raw
            j_seq = product[j_start:j_end]
            flank_l = min(14, max(0, (n_prod - j_len) // 2))
            if circular and n_prod:
                doubled = product + product
                lf = doubled[n_prod + j_start - flank_l:n_prod + j_start] if flank_l else ""
                rf = doubled[j_end:j_end + flank_l] if flank_l else ""
            else:
                lf = product[max(0, j_start - flank_l):j_start]
                rf = product[j_end:min(n_prod, j_end + flank_l)]
            next_idx = order[i + 1]
            next_lbl = raw_labels[next_idx] if next_idx < len(raw_labels) else f"Frag {next_idx}"
            junction_viz.append({
                "id": f"J{i + 1}",
                "left_label": lbl,
                "right_label": next_lbl,
                "start": j_start,
                "end": j_end,
                "length": j_len,
                "seq": j_seq,
                "tm": _safe_tm(j_seq),
                "gc_percent": gc_percent(j_seq),
                "left_flank": lf,
                "right_flank": rf,
                "homopolymer": bool(re.search(r"G{4,}|C{4,}|A{5,}|T{5,}", j_seq)),
                "self_dimer": len(j_seq) > 6 and revcomp(j_seq[-6:]) in j_seq[:-6],
            })
            pos = j_start

    if circular and joins:
        j_len = joins[-1]
        j_seq = product[0:j_len]
        flank_l = min(14, max(0, (n_prod - j_len) // 2))
        doubled = product + product if n_prod else ""
        lf = doubled[n_prod - flank_l:n_prod] if flank_l else ""
        rf = doubled[j_len:j_len + flank_l] if flank_l else ""
        last_idx = order[-1]
        last_lbl = raw_labels[last_idx] if last_idx < len(raw_labels) else f"Frag {last_idx}"
        first_lbl = raw_labels[order[0]] if order[0] < len(raw_labels) else "Vector"
        junction_viz.append({
            "id": f"J{len(joins)}",
            "left_label": last_lbl,
            "right_label": first_lbl,
            "start": 0,
            "end": j_len,
            "length": j_len,
            "seq": j_seq,
            "tm": _safe_tm(j_seq),
            "gc_percent": gc_percent(j_seq),
            "left_flank": lf,
            "right_flank": rf,
            "homopolymer": bool(re.search(r"G{4,}|C{4,}|A{5,}|T{5,}", j_seq)),
            "self_dimer": len(j_seq) > 6 and revcomp(j_seq[-6:]) in j_seq[:-6],
        })

    analysis = analyze_plasmid(product, circular=circular)
    gc = sum(product.count(b) for b in "GC")
    return {"length": n_prod, "gc_percent": round(100 * gc / n_prod, 1) if product else 0.0,
            "fragments": len(chain), "joins": joins, "flipped": ordered["flipped"],
            "alternatives": ordered["alternatives"], "circular": circular, "product": product,
            "viz": {
                "fragments": frag_viz,
                "junctions": junction_viz,
                "orfs": analysis["orfs"],
                "restriction_sites": analysis["restriction_sites"],
                "repeats": analysis["repeats"],
                "homopolymers": analysis["homopolymers"],
                "gc_bins": analysis["gc_bins"],
            }}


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


def _arc_path(cx: float, cy: float, r: float, a0: float, a1: float) -> str:
    if a1 - a0 >= 2 * math.pi - 1e-4:
        a1 = a0 + 2 * math.pi - 1e-4
    x0, y0 = cx + r * math.cos(a0), cy + r * math.sin(a0)
    x1, y1 = cx + r * math.cos(a1), cy + r * math.sin(a1)
    large = 1 if (a1 - a0) > math.pi else 0
    return f"M {x0:.2f} {y0:.2f} A {r:.2f} {r:.2f} 0 {large} 1 {x1:.2f} {y1:.2f}"


def _render_assembly_map_svg(r: dict) -> str:
    """Render an inline SVG plasmid/construct map showing fragments, overlaps, repeats, ORFs & sites."""
    viz = r.get("viz") or {}
    n = max(1, int(r.get("length", 1)))
    circular = bool(r.get("circular", True))
    frags = viz.get("fragments") or []
    juncs = viz.get("junctions") or []
    orfs = viz.get("orfs") or []
    sites = [s for s in (viz.get("restriction_sites") or []) if s.get("unique")]
    repeats = (viz.get("repeats") or [])[:16]
    gc_bins = viz.get("gc_bins") or []
    palette = ["#0f766e", "#2563eb", "#7c3aed", "#0891b2", "#059669", "#4f46e5"]

    if not circular:
        w, h = 900, 300
        pad_l, pad_r = 48, 48
        pw = w - pad_l - pad_r
        def sx(bp: float) -> float:
            return pad_l + (bp / n) * pw
        parts = [
            f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">',
            f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
            f'<text x="{pad_l}" y="24" font-size="12" font-weight="700" fill="#0f172a">Linear Assembly Map ({n} bp · {r.get("gc_percent", 0)}% GC)</text>',
        ]
        # GC% track
        if len(gc_bins) >= 2:
            gc_top, gc_bot = 38, 72
            parts.append(f'<rect x="{pad_l}" y="{gc_top}" width="{pw}" height="{gc_bot - gc_top}" fill="#f8fafc" stroke="#e2e8f0" rx="3"/>')
            d_gc = " ".join(
                f"{'M' if i == 0 else 'L'}{pad_l + (i + 0.5) / len(gc_bins) * pw:.1f},{gc_bot - (g / 100.0) * (gc_bot - gc_top):.1f}"
                for i, g in enumerate(gc_bins)
            )
            parts.append(f'<path d="{d_gc}" fill="none" stroke="#0284c7" stroke-width="1.5"/>')
            parts.append(f'<text x="{pad_l - 6}" y="{gc_top + 10}" text-anchor="end" font-size="8.5" font-weight="700" fill="#0284c7">GC%</text>')

        by = 122
        parts.append(f'<rect x="{pad_l}" y="{by}" width="{pw}" height="18" rx="4" fill="#e2e8f0"/>')
        for idx, f in enumerate(frags):
            col = palette[idx % len(palette)]
            x1, x2 = sx(f["start"]), sx(min(n, f["start"] + f["length"]))
            fy = by + (0 if idx % 2 == 0 else 2)
            parts.append(f'<rect x="{x1:.1f}" y="{fy}" width="{max(4.0, x2 - x1):.1f}" height="16" rx="3" fill="{col}" opacity="0.88"/>')
            if x2 - x1 > 46:
                lbl = f["label"] + (" ↻" if f.get("flipped") else "")
                parts.append(f'<text x="{(x1 + x2) / 2:.1f}" y="{fy + 11.5}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#ffffff">{_asm_esc(lbl)}</text>')
        for j in juncs:
            jx1, jx2 = sx(j["start"]), sx(j["end"])
            parts.append(f'<rect x="{jx1:.1f}" y="{by - 4}" width="{max(5.0, jx2 - jx1):.1f}" height="26" rx="3" fill="#f59e0b" stroke="#ffffff" stroke-width="1.2"/>')
            parts.append(f'<text x="{(jx1 + jx2) / 2:.1f}" y="{by - 10}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#b45309">{_asm_esc(j["id"])} ({j["length"]}bp)</text>')
        for idx, rp in enumerate(repeats):
            c1, c2 = sx((rp["start1"] + rp["end1"]) / 2.0), sx((rp["start2"] + rp["end2"]) / 2.0)
            col = "#2563eb" if rp["kind"] == "direct" else "#dc2626"
            dash = "" if rp["kind"] == "direct" else ' stroke-dasharray="4,3"'
            ay = min(h - 36, by + 34 + (idx % 3) * 14 + min(30.0, abs(c2 - c1) * 0.14))
            parts.append(f'<path d="M{c1:.1f},{by + 20} Q{(c1 + c2) / 2:.1f},{ay:.1f} {c2:.1f},{by + 20}" fill="none" stroke="{col}" stroke-width="1.4"{dash} opacity="0.78"/>')
        for idx, s in enumerate(sites[:14]):
            sx0 = sx(s["pos"])
            parts.append(f'<line x1="{sx0:.1f}" y1="{by - 16}" x2="{sx0:.1f}" y2="{by}" stroke="#475569" stroke-width="1"/>')
            parts.append(f'<text x="{sx0:.1f}" y="{by - 20 - (idx % 2) * 10}" text-anchor="middle" font-size="8.5" fill="#334155">{_asm_esc(s["name"])}</text>')
        parts.append("</svg>")
        return "\n".join(parts)

    # Circular Plasmid Map (900 x 500)
    w, h = 900, 500
    cx, cy, R = 305.0, 250.0, 146.0
    def ang(bp: float) -> float:
        return (bp / n) * 2.0 * math.pi - math.pi / 2.0

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="#e2e8f0" stroke-width="16"/>',
    ]

    # Inner GC% ring (R - 46)
    if len(gc_bins) >= 12:
        r_gc = R - 46
        pts = []
        for idx, g in enumerate(gc_bins):
            a = ((idx + 0.5) / len(gc_bins)) * 2.0 * math.pi - math.pi / 2.0
            rr = r_gc + (g - 50.0) * 0.28
            pts.append(f"{cx + rr * math.cos(a):.1f},{cy + rr * math.sin(a):.1f}")
        parts.append(f'<circle cx="{cx}" cy="{cy}" r="{r_gc}" fill="none" stroke="#cbd5e1" stroke-dasharray="2,3" stroke-width="0.9"/>')
        parts.append(f'<polygon points="{" ".join(pts)}" fill="#0284c7" fill-opacity="0.12" stroke="#0284c7" stroke-width="1.2"/>')

    # Internal Repeat Chords (passing gently toward center)
    r_rep = R - 20
    for rp in repeats:
        a1 = ang((rp["start1"] + rp["end1"]) / 2.0)
        a2 = ang((rp["start2"] + rp["end2"]) / 2.0)
        x1, y1 = cx + r_rep * math.cos(a1), cy + r_rep * math.sin(a1)
        x2, y2 = cx + r_rep * math.cos(a2), cy + r_rep * math.sin(a2)
        col = "#2563eb" if rp["kind"] == "direct" else "#dc2626"
        dash = "" if rp["kind"] == "direct" else ' stroke-dasharray="4,3"'
        parts.append(f'<path d="M{x1:.1f},{y1:.1f} Q{cx:.1f},{cy:.1f} {x2:.1f},{y2:.1f}" fill="none" stroke="{col}" stroke-width="1.4"{dash} opacity="0.72"/>')

    # Inner ORFs (R - 24)
    for orf in orfs[:8]:
        a0 = ang(orf["start"])
        da = (orf["length"] / n) * 2.0 * math.pi
        if da > 0.04:
            parts.append(f'<path d="{_arc_path(cx, cy, R - 24, a0, a0 + da)}" fill="none" stroke="#10b981" stroke-width="6" stroke-linecap="round" opacity="0.8"/>')

    # Fragment arcs (R)
    for idx, f in enumerate(frags):
        col = palette[idx % len(palette)]
        a0 = ang(f["start"])
        da = max(0.06, (f["length"] / n) * 2.0 * math.pi)
        parts.append(f'<path d="{_arc_path(cx, cy, R, a0, a0 + da)}" fill="none" stroke="{col}" stroke-width="15" opacity="0.9"/>')

    # Overlap Junction wedges (R) + anti-collision callout labels
    j_placed: list[float] = []
    for j in juncs:
        a0 = ang(j["start"])
        da = max(0.08, (j["length"] / n) * 2.0 * math.pi)
        parts.append(f'<path d="{_arc_path(cx, cy, R, a0, a0 + da)}" fill="none" stroke="#f59e0b" stroke-width="19"/>')
        parts.append(f'<path d="{_arc_path(cx, cy, R, a0, a0 + da)}" fill="none" stroke="#ffffff" stroke-width="2"/>')
        am = a0 + da / 2.0
        for prev_a in j_placed:
            if abs(((am - prev_a + math.pi) % (2 * math.pi)) - math.pi) < 0.34:
                am += 0.24
        j_placed.append(am)
        rx1, ry1 = cx + (R + 10) * math.cos(a0 + da / 2.0), cy + (R + 10) * math.sin(a0 + da / 2.0)
        rx2, ry2 = cx + (R + 30) * math.cos(am), cy + (R + 30) * math.sin(am)
        anchor = "start" if math.cos(am) >= 0.15 else ("end" if math.cos(am) <= -0.15 else "middle")
        parts.append(f'<line x1="{rx1:.1f}" y1="{ry1:.1f}" x2="{rx2:.1f}" y2="{ry2:.1f}" stroke="#d97706" stroke-width="1.3"/>')
        lbl = f"{j['id']}: {j['length']}bp ({j['tm']}°C)"
        parts.append(f'<text x="{rx2 + (4 if anchor == "start" else (-4 if anchor == "end" else 0)):.1f}" y="{ry2 + 3:.1f}" text-anchor="{anchor}" font-size="9.5" font-weight="700" fill="#b45309">{_asm_esc(lbl)}</text>')

    # Unique restriction sites (outer ticks, anti-collision filtered)
    s_placed: list[float] = []
    for s in sites:
        a = ang(s["pos"])
        if any(abs(((a - pa + math.pi) % (2 * math.pi)) - math.pi) < 0.26 for pa in s_placed):
            continue
        if any(abs(((a - ja + math.pi) % (2 * math.pi)) - math.pi) < 0.24 for ja in j_placed):
            continue
        s_placed.append(a)
        if len(s_placed) > 14:
            break
        tx1, ty1 = cx + (R + 8) * math.cos(a), cy + (R + 8) * math.sin(a)
        tx2, ty2 = cx + (R + 22) * math.cos(a), cy + (R + 22) * math.sin(a)
        anchor = "start" if math.cos(a) >= 0.15 else ("end" if math.cos(a) <= -0.15 else "middle")
        parts.append(f'<line x1="{tx1:.1f}" y1="{ty1:.1f}" x2="{tx2:.1f}" y2="{ty2:.1f}" stroke="#475569" stroke-width="1"/>')
        parts.append(f'<text x="{tx2 + (4 if anchor == "start" else (-4 if anchor == "end" else 0)):.1f}" y="{ty2 + 3:.1f}" text-anchor="{anchor}" font-size="8.8" fill="#334155">{_asm_esc(s["name"])}</text>')

    # Center plasmid stats with soft white halo so repeat chords never obscure text
    parts.append(f'<circle cx="{cx}" cy="{cy}" r="46" fill="#ffffff" fill-opacity="0.92"/>')
    parts.append(f'<text x="{cx}" y="{cy - 8}" text-anchor="middle" font-size="17" font-weight="800" fill="#0f172a">{n} bp</text>')
    parts.append(f'<text x="{cx}" y="{cy + 10}" text-anchor="middle" font-size="11" fill="#475569">circular · {r.get("gc_percent", 0)}% GC</text>')

    # Right-side Legend panel (x: 590..868)
    lx = 590
    ly = 56
    parts.append(f'<rect x="{lx - 14}" y="34" width="286" height="432" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    parts.append(f'<text x="{lx}" y="{ly}" font-size="12" font-weight="700" fill="#0f172a">Construct Fragments &amp; Layers</text>')
    ly += 24
    for idx, f in enumerate(frags[:8]):
        col = palette[idx % len(palette)]
        flip_tag = " ↻" if f.get("flipped") else ""
        parts.append(f'<rect x="{lx}" y="{ly - 9}" width="11" height="11" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{lx + 18}" y="{ly}" font-size="10.5" font-weight="600" fill="#1e293b">{_asm_esc(f["label"])}{flip_tag} ({f["length"]} bp, {f["gc_percent"]}% GC)</text>')
        ly += 20
    ly += 10
    legend_rows = [
        ("#f59e0b", f"Overlap Junctions ({len(juncs)})"),
        ("#10b981", f"Predicted ORFs >=150 bp ({len(orfs)})"),
        ("#2563eb", f"Direct Repeats >=12 bp ({sum(1 for x in repeats if x['kind'] == 'direct')})"),
        ("#dc2626", f"Inverted Repeats >=12 bp ({sum(1 for x in repeats if x['kind'] == 'inverted')})"),
        ("#0284c7", "Inner GC% Ring"),
        ("#475569", f"Unique Restriction Sites ({len(sites)})"),
    ]
    for col, txt in legend_rows:
        parts.append(f'<rect x="{lx}" y="{ly - 9}" width="11" height="11" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{lx + 18}" y="{ly}" font-size="10.5" fill="#334155">{_asm_esc(txt)}</text>')
        ly += 21
    parts.append("</svg>")
    return "\n".join(parts)


def render_assembly_html(r: dict) -> str:
    """Render a standalone zero-CDN offline HTML report (Mode B, EN / 日本語 switchable) for overlap assembly."""
    joins = _asm_esc(r.get("joins", []))
    prod = _asm_esc(r.get("product", ""))
    topo = "circular" if r.get("circular") else "linear"
    viz = r.get("viz") or {}
    juncs = viz.get("junctions") or []
    repeats = viz.get("repeats") or []
    map_svg = _render_assembly_map_svg(r)

    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    junc_cards = []
    for j in juncs:
        lf = j.get("left_flank", "")
        seq_j = j.get("seq", "")
        rf = j.get("right_flank", "")
        top_html = (
            f'<span style="color:#64748b">{_asm_esc(lf)}</span>'
            f'<span style="background:#fef08a;color:#92400e;font-weight:700;padding:1px 3px;border-radius:3px">{_asm_esc(seq_j)}</span>'
            f'<span style="color:#64748b">{_asm_esc(rf)}</span>'
        )
        bot_seq = "".join(comp.get(b, "N") for b in (lf + seq_j + rf))
        bot_l, bot_j, bot_r = bot_seq[:len(lf)], bot_seq[len(lf):len(lf) + len(seq_j)], bot_seq[len(lf) + len(seq_j):]
        bot_html = (
            f'<span style="color:#64748b">{_asm_esc(bot_l)}</span>'
            f'<span style="background:#fde68a;color:#78350f;font-weight:700;padding:1px 3px;border-radius:3px">{_asm_esc(bot_j)}</span>'
            f'<span style="color:#64748b">{_asm_esc(bot_r)}</span>'
        )
        pipes = "|" * (len(lf) + len(seq_j) + len(rf))
        junc_cards.append(
            f'<div style="border:1px solid #e2e8f0;border-radius:8px;padding:12px;margin-bottom:10px;background:#f8fafc">'
            f'<div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:6px;font-size:12.5px">'
            f'<strong>{_asm_esc(j["id"])}: {_asm_esc(j["left_label"])} → {_asm_esc(j["right_label"])}</strong>'
            f'<span style="font-family:monospace;color:#475569">pos {j["start"]}..{j["end"]} · {j["length"]} bp · Tm {j["tm"]} °C · {j["gc_percent"]}% GC</span>'
            f'</div>'
            f'<div style="background:#0f172a;color:#e2e8f0;padding:10px;border-radius:6px;overflow-x:auto;font-family:SF Mono,Menlo,Consolas,monospace;font-size:12px;line-height:1.45;white-space:pre">'
            f"5' {top_html} 3'\n   <span style='color:#475569'>{pipes}</span>\n3' {bot_html} 5'"
            f'</div></div>'
        )

    rep_rows = "".join(
        f"<tr><td>{_asm_esc(rp['kind'])}</td><td>{rp['length']} bp</td>"
        f"<td>{rp['start1']}..{rp['end1']}</td><td>{rp['start2']}..{rp['end2']}</td>"
        f"<td style='font-family:monospace;word-break:break-all'>{_asm_esc(rp['seq'][:36])}</td></tr>"
        for rp in repeats
    )
    rep_block = (
        f"<table><thead><tr><th>Kind</th><th>Len</th><th>Site 1</th><th>Site 2</th><th>Sequence</th></tr></thead>"
        f"<tbody>{rep_rows}</tbody></table>"
        if rep_rows
        else "<div style='color:#166534;font-weight:600;font-size:13px' data-en='✓ No exact internal repeats ≥ 12 bp detected.' data-ja='✓ 12 bp以上の内部反復配列は検出されませんでした。'>✓ No exact internal repeats ≥ 12 bp detected.</div>"
    )

    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>clonebench — Overlap Assembly Verification Report</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:1020px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-bottom:16px}}
  .card{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px 16px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:600;margin-bottom:4px}}
  .val{{font-size:18px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:14px}}
  pre{{background:#0f172a;color:#e2e8f0;padding:12px;border-radius:8px;white-space:pre-wrap;word-break:break-all;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px}}
  table{{width:100%;border-collapse:collapse;font-size:12.5px;margin-top:8px}}
  td,th{{padding:6px 10px;border-bottom:1px solid #e2e8f0;text-align:left}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="clonebench — Overlap Assembly Product &amp; Plasmid Map" data-ja="clonebench — シームレス重複アセンブリ・プラスミド全体図">clonebench — Overlap Assembly Product &amp; Plasmid Map</h1>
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
    <div class="card"><div class="lbl" data-en="Internal Repeats" data-ja="内部反復配列">Internal Repeats</div><div class="val">{len(repeats)}</div></div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Overall Construct Map (Fragments, Overlaps, Repeats, ORFs &amp; Unique Sites)" data-ja="全体マップ（断片・重複接合部・反復配列・ORF・ユニーク制限酵素サイト）">Overall Construct Map (Fragments, Overlaps, Repeats, ORFs &amp; Unique Sites)</div>
    {map_svg}
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Junction-by-Junction Overlap Alignment" data-ja="接合部ごとの重複領域（オーバーラップ）詳細">Junction-by-Junction Overlap Alignment</div>
    {"".join(junc_cards)}
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Internal Repeat Audit (≥ 12 bp)" data-ja="内部反復配列チェック（12 bp 以上）">Internal Repeat Audit (≥ 12 bp)</div>
    {rep_block}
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
