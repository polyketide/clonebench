"""snapgene -- read a SnapGene `.dna` file with nothing but the standard library.

Gives you the sequence, whether the construct is circular, how many features it carries, and the primers
stored in the file with the melting temperature the program recorded for each. Useful when you want to
ask a question about a folder of plasmid files without opening them one at a time.

The file is a flat stream of segments: one type byte, a four-byte big-endian length, then that many
bytes of payload. The segment types this module reads:

  0   the DNA sequence; the first payload byte is a flag field whose low bit marks a circular molecule
  5   primers, as UTF-8 XML
  10  features, as UTF-8 XML

That layout is public knowledge from reverse engineering, and other open parsers rely on the same
description. Nothing here is derived from the vendor's own code, and nothing is written back: files are
opened read-only. A segment type this module does not know is skipped by its own length, so an
unfamiliar file still parses as far as it can rather than failing outright.

It also splits a primer written in mixed case into its annealing and overhang parts, which is the usual
convention when a cloning primer is recorded by hand: lower case for the part that anneals to the
template, upper case for the tail that is being added.

CLI:
  python -m clonebench.snapgene plasmid.dna
  python -m clonebench.snapgene plasmid.dna --primers
  python -m clonebench.snapgene plasmid.dna --sequence
  python -m clonebench.snapgene some/folder [name-filter ...]
  python -m clonebench.snapgene --primer gcgcGGATCCatgagc [--name P1]
  python -m clonebench.snapgene --selftest
"""
from __future__ import annotations

import argparse
import glob
import os
import struct
import sys
import xml.etree.ElementTree as ET

from .seq import revcomp, translate

SEGMENT_SEQUENCE = 0
SEGMENT_PRIMERS = 5
SEGMENT_FEATURES = 10


def tm_approx(seq: str) -> float | None:
    """A rough melting temperature: Wallace below 14 nt, the GC formula above.

    Deliberately the cheap estimate, so this module stays standalone. For a number you are going to act
    on, use `clonebench.pcr.tm_nn`, which is the nearest-neighbour model.
    """
    s = (seq or "").upper()
    if not s:
        return None
    gc = sum(s.count(b) for b in "GC")
    at = sum(s.count(b) for b in "AT")
    if len(s) < 14:
        return float(2 * at + 4 * gc)
    return round(64.9 + 41 * (gc - 16.4) / len(s), 1)


def split_primer(seq: str) -> tuple[str, str, str]:
    """(annealing part, 5' overhang, 3' overhang) from a mixed-case primer.

    The longest run of lower case is taken as the part that anneals. A primer written entirely in one
    case carries no such annotation, so the whole thing is returned as the annealing part and both
    overhangs come back empty -- absence of a convention, not a claim that there is no tail.
    """
    runs: list[tuple[int, str]] = []
    current = ""
    start = 0
    for i, c in enumerate(seq):
        if c.islower():
            if not current:
                start = i
            current += c
        elif current:
            runs.append((start, current))
            current = ""
    if current:
        runs.append((start, current))
    if not runs:
        return seq, "", ""
    at, anneal = max(runs, key=lambda r: len(r[1]))
    return anneal, seq[:at], seq[at + len(anneal):]


def decode_primer(seq: str, name: str = "") -> dict:
    """Everything this module can say about one primer, without consulting the template."""
    anneal, up5, up3 = split_primer(seq)
    out = {
        "name": name, "length": len(seq), "seq": seq, "anneal": anneal,
        "overhang5": up5, "overhang3": up3,
        "tm_anneal": tm_approx(anneal), "tm_full": tm_approx(seq.replace(" ", "")),
        "anneal_revcomp": revcomp(anneal),
    }
    # Each overhang is translated on its own. Concatenating them and translating the join would read
    # across the annealing region that sits between them, which is not a sequence that exists.
    for key, tail in (("overhang5", up5), ("overhang3", up3)):
        if tail:
            out[f"{key}_aa"] = translate(tail)
            out[f"{key}_aa_revcomp"] = translate(revcomp(tail))
    return out


def parse(path: str) -> dict:
    """Read one `.dna` file. Keys: length, topology, sequence, features, primers, unknown_segments.

    `primers` is a list of (name, sequence, recorded Tm as a string). A primer block that does not parse
    is reported in place rather than dropped, so a count is never quietly short.
    """
    with open(path, "rb") as fh:
        data = fh.read()
    out = {"length": None, "topology": "unknown", "sequence": None, "features": 0,
           "feature_list": [], "primers": [], "unknown_segments": [], "parse_errors": [],
           "looks_like_snapgene": False}
    i, n = 0, len(data)
    while i < n:
        seg_type = data[i]
        i += 1
        if i + 4 > n:
            out["parse_errors"].append("truncated segment header")
            break
        (length,) = struct.unpack(">I", data[i:i + 4])
        i += 4
        payload = data[i:i + length]
        if len(payload) < length:
            out["parse_errors"].append(f"segment {seg_type} is truncated")
        i += length
        if seg_type == SEGMENT_SEQUENCE and payload:
            out["topology"] = "circular" if (payload[0] & 1) else "linear"
            out["length"] = len(payload) - 1
            out["sequence"] = payload[1:].decode("ascii", "replace")
        elif seg_type == SEGMENT_PRIMERS:
            try:
                root = ET.fromstring(payload.decode("utf-8", "replace"))
                for p in root.iter("Primer"):
                    tm = ""
                    for site in p.iter("BindingSite"):
                        if site.get("meltingTemperature"):
                            tm = site.get("meltingTemperature")
                            break
                    out["primers"].append((p.get("name", ""), p.get("sequence", ""), tm))
            except ET.ParseError as exc:
                out["parse_errors"].append(f"primer block did not parse: {exc}")
        elif seg_type == SEGMENT_FEATURES:
            try:
                root = ET.fromstring(payload.decode("utf-8", "replace"))
                feats = list(root.iter("Feature"))
                out["features"] = len(feats)
                for feat in feats:
                    fname = feat.get("name", "")
                    ftype = feat.get("type", "")
                    fdir = feat.get("directionality", "1")
                    for seg_el in feat.iter("Segment"):
                        rng = seg_el.get("range", "")
                        if "-" not in rng:
                            continue
                        p0, p1 = rng.split("-", 1)
                        try:
                            s0 = int(p0) - 1
                            e0 = int(p1)
                        except ValueError:
                            continue
                        out["feature_list"].append({
                            "name": fname or ftype or "Feature",
                            "type": ftype,
                            "direction": "-" if fdir in ("2", "-", "reverse") else "+",
                            "start": max(0, s0),
                            "end": max(0, e0),
                            "color": seg_el.get("color", "#0f766e"),
                        })
            except ET.ParseError as exc:
                out["parse_errors"].append(f"feature block did not parse: {exc}")
        elif seg_type not in (SEGMENT_SEQUENCE, SEGMENT_PRIMERS, SEGMENT_FEATURES):
            out["unknown_segments"].append(seg_type)

    # The segment stream carries no magic number, so any file at all "parses": a stretch of arbitrary
    # bytes yields a type byte, a length and a payload, and the result looks like a plasmid. Judge it
    # by the one thing a real file must have -- a sequence segment that is actually a sequence.
    seq_text = (out["sequence"] or "").upper()
    bases = sum(seq_text.count(b) for b in "ACGTN")
    out["looks_like_snapgene"] = bool(seq_text) and bases / len(seq_text) >= 0.9
    if not out["looks_like_snapgene"]:
        out["parse_errors"].append(
            "this does not look like a SnapGene file: no sequence segment, or its payload is not "
            "mostly A, C, G, T or N" if seq_text else
            "this does not look like a SnapGene file: it has no sequence segment")
    return out


def _build_file(sequence: str, circular: bool = True, primers: list[tuple[str, str, str]] | None = None,
                features: int = 0, unknown_segment: bool = False) -> bytes:
    """Assemble a `.dna` file in the layout described above. Used by the selftest; handy for your own."""
    def seg(t: int, payload: bytes) -> bytes:
        return bytes([t]) + struct.pack(">I", len(payload)) + payload

    out = seg(SEGMENT_SEQUENCE, bytes([1 if circular else 0]) + sequence.encode("ascii"))
    if unknown_segment:
        out += seg(99, b"something this parser has never seen")
    if primers:
        xml = "<Primers>" + "".join(
            f'<Primer name="{nm}" sequence="{sq}">'
            f'<BindingSite meltingTemperature="{tm}"/></Primer>' for nm, sq, tm in primers
        ) + "</Primers>"
        out += seg(SEGMENT_PRIMERS, xml.encode("utf-8"))
    if features:
        xml = "<Features>" + "<Feature/>" * features + "</Features>"
        out += seg(SEGMENT_FEATURES, xml.encode("utf-8"))
    return out


def _selftest() -> int:
    import tempfile
    ok = n = 0

    def case(name, cond):
        nonlocal ok, n
        n += 1
        if cond:
            ok += 1
        else:
            print(f"  FAIL {name}")

    case("Wallace below 14 nt", tm_approx("AAATTTCCCGG") == 2 * 6 + 4 * 5)
    case("GC formula above 14 nt",
         tm_approx("ACGTACGTACGTACGTACGT") == round(64.9 + 41 * (10 - 16.4) / 20, 1))
    case("no sequence, no temperature", tm_approx("") is None)

    anneal, up5, up3 = split_primer("GCGCggatccATGAGC")
    case("the longest lower-case run is the annealing part", anneal == "ggatcc")
    case("the 5' overhang is what precedes it", up5 == "GCGC")
    case("the 3' overhang is what follows it", up3 == "ATGAGC")
    case("an all-upper-case primer is all annealing part",
         split_primer("ACGTACGT") == ("ACGTACGT", "", ""))
    case("an all-lower-case primer is too",
         split_primer("acgtacgt") == ("acgtacgt", "", ""))
    case("the longest run wins, not the first",
         split_primer("acGGGGGGtttttttt")[0] == "tttttttt")
    d = decode_primer("GCGCggatccATGAGC", "test")
    case("each overhang is translated on its own, not across the join",
         d["overhang5_aa"] == translate("GCGC") and d["overhang3_aa"] == translate("ATGAGC"))
    case("the two overhangs are not concatenated before translating",
         "overhang_aa" not in d)
    case("decode gives the annealing part's reverse complement",
         d["anneal_revcomp"] == revcomp("ggatcc"))
    case("a primer with no tail reports no translation",
         not any(k.endswith("_aa") for k in decode_primer("acgtacgt")))

    with tempfile.TemporaryDirectory() as d_tmp:
        seq = "ATGGCCTGA" * 20
        path = os.path.join(d_tmp, "p.dna")
        with open(path, "wb") as fh:
            fh.write(_build_file(seq, circular=True, features=3, unknown_segment=True,
                                 primers=[("fwd", "ACGTACGTACGTACGT", "61.2"),
                                          ("rev", "TTTTGGGGCCCCAAAA", "")]))
        r = parse(path)
        case("the sequence round-trips", r["sequence"] == seq)
        case("the length is the sequence length, not the payload length", r["length"] == len(seq))
        case("the low flag bit means circular", r["topology"] == "circular")
        case("features are counted", r["features"] == 3)
        case("primers come back with their recorded temperature",
             r["primers"] == [("fwd", "ACGTACGTACGTACGTACGT"[:16], "61.2"),
                              ("rev", "TTTTGGGGCCCCAAAA", "")])
        case("a primer with no recorded temperature is empty, not invented",
             r["primers"][1][2] == "")
        case("an unknown segment is skipped by its length and reported",
             r["unknown_segments"] == [99] and not r["parse_errors"])

        linear = os.path.join(d_tmp, "l.dna")
        with open(linear, "wb") as fh:
            fh.write(_build_file("ACGTACGT", circular=False))
        case("a clear flag bit means linear", parse(linear)["topology"] == "linear")

        broken = os.path.join(d_tmp, "b.dna")
        with open(broken, "wb") as fh:
            fh.write(bytes([SEGMENT_PRIMERS]) + struct.pack(">I", 11) + b"<Primers><")
        rb = parse(broken)
        case("a primer block that does not parse is reported, not silently dropped",
             rb["parse_errors"] and not rb["primers"])

        empty = os.path.join(d_tmp, "e.dna")
        with open(empty, "wb") as fh:
            fh.write(b"")
        case("an empty file parses to nothing without raising", parse(empty)["length"] is None)

        # Arbitrary bytes used to come back looking like a plasmid.
        junk = os.path.join(d_tmp, "junk.dna")
        with open(junk, "wb") as fh:
            fh.write(bytes(range(256)) * 4)
        rj = parse(junk)
        case("arbitrary bytes are not reported as a plasmid", rj["looks_like_snapgene"] is False)
        case("and the reason is given", "does not look like" in rj["parse_errors"][-1])
        case("a real file is recognised as one", parse(path)["looks_like_snapgene"] is True)
        case("an empty file is not a plasmid either", parse(empty)["looks_like_snapgene"] is False)

    print(f"snapgene selftest {ok}/{n} passed")
    return 0 if ok == n else 1


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    ap = argparse.ArgumentParser(prog="python -m clonebench.snapgene",
                                 description=__doc__.split("\n")[0])
    ap.add_argument("target", nargs="?", help="a .dna file, or a folder of them")
    ap.add_argument("filters", nargs="*", help="when target is a folder: keep names containing these")
    ap.add_argument("--primers", action="store_true", help="list the primers stored in the file")
    ap.add_argument("--sequence", action="store_true", help="print the sequence")
    ap.add_argument("--primer", help="decode one primer given on the command line")
    ap.add_argument("--name", default="")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)

    if a.selftest:
        return _selftest()
    if a.primer:
        d = decode_primer(a.primer.strip(), a.name)
        print(f"primer {d['name'] or '(unnamed)'}  {d['length']} nt")
        print(f"  anneals     : {d['anneal']}   Tm about {d['tm_anneal']} C (rough)")
        if d["overhang5"]:
            print(f"  5' overhang : {d['overhang5']}")
        if d["overhang3"]:
            print(f"  3' overhang : {d['overhang3']}")
        for key, label in (("overhang5", "5' overhang"), ("overhang3", "3' overhang")):
            if d.get(f"{key}_aa"):
                print(f"  {label} as protein: {d[f'{key}_aa']}   "
                      f"(reverse complement: {d[f'{key}_aa_revcomp']})")
        print(f"  annealing part, reverse complement: {d['anneal_revcomp']}")
        return 0
    if not a.target:
        ap.error("give a .dna file, a folder, or --primer")
    if os.path.isdir(a.target):
        files = sorted(glob.glob(os.path.join(a.target, "*.dna")))
        shown = 0
        for path in files:
            base = os.path.basename(path)
            if a.filters and not any(f.lower() in base.lower() for f in a.filters):
                continue
            try:
                r = parse(path)
            except OSError as exc:
                print(f"{'unreadable':9s} {'':>7}    {base}  ({exc.strerror or exc})")
                shown += 1
                continue
            shown += 1
            if not r["looks_like_snapgene"]:
                print(f"{'not a .dna':9s} {'':>7}    {base}")
                continue
            print(f"{r['topology']:9s} {str(r['length']):>7} bp  features={r['features']:<4} "
                  f"primers={len(r['primers']):<4} {base}")
        print(f"  {shown} of {len(files)} .dna file(s) shown")
        return 0
    try:
        r = parse(a.target)
    except OSError as exc:
        print(f"  cannot read {a.target}: {exc.strerror or exc}")
        return 2
    if not r["looks_like_snapgene"]:
        print(f"  {os.path.basename(a.target)}: {r['parse_errors'][-1]}")
        return 1
    print(f"{os.path.basename(a.target)} | {r['topology']} | {r['length']} bp | "
          f"features={r['features']} | primers={len(r['primers'])}")
    for err in r["parse_errors"]:
        print(f"  ! {err}")
    if r["unknown_segments"]:
        print(f"  segment types this parser skipped: {sorted(set(r['unknown_segments']))}")
    if a.primers:
        for nm, sq, tm in r["primers"]:
            print(f"  [{nm}] Tm={tm or 'not recorded'}  {sq}")
    if a.sequence and r["sequence"]:
        print(r["sequence"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
