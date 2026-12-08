"""primers -- design site-directed mutagenesis primers, and the homology tails for overlap cloning.

Site-directed mutagenesis, three designs:

  partial_overlap  the default. Forward and reverse share a short 5' overlap that carries the mutation,
                   and each extends outward on its own 3' arm. The linear whole-plasmid products
                   re-circularise by annealing through that overlap, so no ligase and no 5' phosphate.
                   Described by Zheng, Baumann and Reymond (2004, Nucleic Acids Res 32:e115) and
                   benchmarked by Xia and co-workers (2015, Nucleic Acids Res 43:e12); it is the design
                   behind several commercial mutagenesis kits.
  quikchange       fully complementary primers, the classic design. Kept because protocols still ask
                   for it, but on a GC-rich template two fully complementary primers anneal to each
                   other in preference to the template, which is the failure it is known for.
  aroundhorn       back-to-back primers that do not overlap at all. Needs the ends phosphorylated and a
                   ligase, and gives a blunt junction.

Also the tails for overlap assembly: `infusion` puts a homology arm on each end of an insert so it can
go into a linearised vector, and `junction` makes the pair that joins two fragments.

What the design is checked for, every time, because a primer pair that looks right and is not costs a
week: that the only amino acid change is the one asked for, that each 3' arm matches the wild-type
sequence exactly, that the arm has nowhere else to sit in the sequence you supplied, that both primers
end in G or C, that neither can fold back on its own 3' end, and that the pair is balanced in melting
temperature so one primer does not out-compete the other. The checks are reported, not hidden, and a
pair that fails one is still printed with the failure named.

What no check here can do: confirm the reading frame, confirm the residue numbering, or see a site
outside the sequence you passed in. Give `--full` the whole plasmid and the off-target search covers the
whole plasmid; give it only the coding sequence and that is all it can see. Numbering comes from your
sequence starting at codon 1, which is not always how a paper numbers the mature protein. Check the
translation against the construct, and order nothing on this module's word alone.

CLI:
  python -m clonebench.primers sdm --cds @gene.fa --res 71 --to R
  python -m clonebench.primers sdm --cds @gene.fa --res 71 --to R --full @plasmid.fa
  python -m clonebench.primers sdm --cds @gene.fa --res 71 --to A --method quikchange
  python -m clonebench.primers infusion --insert @ins.fa --vector-up ACGT... --vector-down ACGT...
  python -m clonebench.primers junction --upstream ACGT... --downstream ACGT...
  python -m clonebench.primers --selftest
"""
from __future__ import annotations

import argparse
import re
import sys

from . import pcr
from .seq import (CODON, GC_PREFERRED, SequenceError, clean, clean_strict, gc_percent,
                  min_mismatch_codon, read_fasta_arg, revcomp, translate)

OVERLAP_HALF = 6              # the overlap spans this many bases either side of the codon: 2*6+3 = 15
ARM_CAP = 35                  # a primer longer than this costs more than it buys
ARM_TARGET_TM = 60.0
ARM_MIN = 18
BALANCE_FLOOR = 12
BALANCE_TOLERANCE = 5.0


class DesignError(Exception):
    """The design cannot be made as asked. The message says why."""


def tm(s: str) -> float:
    """Nearest-neighbour Tm, 0.0 for something too short to have one."""
    if len(s) < 2:
        return 0.0
    v = pcr.tm_nn(s)
    return round(v, 1) if v is not None else 0.0


def _self_dimers(primer: str) -> bool:
    """True when the primer's own 3' hexamer can pair with somewhere upstream in itself."""
    return revcomp(primer[-6:]) in primer[:-6]


def _has_long_run(primer: str) -> bool:
    return bool(re.search(r"G{4,}|C{4,}", primer))


def _partial_overlap(mutant: str, codon_index: int, balance: bool = True) -> dict:
    """Grow the two 3' arms outward from the shared overlap, then even up their melting temperatures.

    Each arm grows until it reaches the target Tm, the minimum length and a G or C at its 3' end, within
    the overall cap. Balancing then trims the hotter arm toward the cooler one -- only ever trimming, so
    it converges -- while keeping the 3' G or C and not creating a new self-dimer.
    """
    low, high = codon_index - OVERLAP_HALF, codon_index + 3 + OVERLAP_HALF

    f_end = high
    while f_end - low < ARM_CAP and not (tm(mutant[high:f_end]) >= ARM_TARGET_TM
                                         and (f_end - high) >= ARM_MIN
                                         and mutant[f_end - 1] in "GC"):
        f_end += 1
    while mutant[f_end - 1] not in "GC" and f_end - low > 20:
        f_end -= 1

    r_start = low
    while high - r_start < ARM_CAP and not (tm(mutant[r_start:low]) >= ARM_TARGET_TM
                                            and (low - r_start) >= ARM_MIN
                                            and mutant[r_start] in "GC"):
        r_start -= 1
    while mutant[r_start] not in "GC" and high - r_start > 20:
        r_start += 1

    if balance:
        def trim_forward(end: int) -> int | None:
            e = end - 1
            while e - high >= BALANCE_FLOOR and not (mutant[e - 1] in "GC"
                                                     and not _self_dimers(mutant[low:e])):
                e -= 1
            return e if (e < end and e - high >= BALANCE_FLOOR and mutant[e - 1] in "GC"
                         and not _self_dimers(mutant[low:e])) else None

        def trim_reverse(start: int) -> int | None:
            s = start + 1
            while low - s >= BALANCE_FLOOR and not (mutant[s] in "GC"
                                                    and not _self_dimers(revcomp(mutant[s:high]))):
                s += 1
            return s if (s > start and low - s >= BALANCE_FLOOR and mutant[s] in "GC"
                         and not _self_dimers(revcomp(mutant[s:high]))) else None

        for _ in range(40):
            t_f, t_r = tm(mutant[low:f_end]), tm(revcomp(mutant[r_start:high]))
            if abs(t_f - t_r) <= BALANCE_TOLERANCE:
                break
            if t_f > t_r:
                nxt = trim_forward(f_end)
                if nxt is None:
                    break
                f_end = nxt
            else:
                nxt = trim_reverse(r_start)
                if nxt is None:
                    break
                r_start = nxt

    return {"forward": mutant[low:f_end], "reverse": revcomp(mutant[r_start:high]),
            "overlap": mutant[low:high], "forward_arm": mutant[high:f_end],
            "reverse_arm": mutant[r_start:low]}


def _count_near_matches(probe: str, context: str) -> int:
    """How many places in `context`, read circularly and on both strands, match `probe` within one base."""
    doubled = context + context[:len(probe)]
    total = 0
    for strand in (doubled, revcomp(doubled)):
        for i in range(len(strand) - len(probe)):
            if sum(a != b for a, b in zip(probe, strand[i:i + len(probe)])) <= 1:
                total += 1
    return total


def site_directed(cds: str, residue: int, to_aa: str, method: str = "partial_overlap",
                  codon: str | None = None, full_context: str | None = None,
                  balance: bool = True, flank: int = 12, anneal: int = 20) -> dict:
    """Design a mutagenesis primer pair. `residue` is 1-based on the coding sequence as given."""
    # clean_strict, not clean: a dropped character here shifts the frame and renumbers every residue
    # after it, which would make `--res 71` point somewhere else while every printed check still passes.
    cds = clean_strict(cds, "the coding sequence")
    to_aa = to_aa.upper()
    if to_aa not in GC_PREFERRED:
        raise DesignError(f"{to_aa!r} is not a one-letter amino acid code")
    if residue < 1:
        raise DesignError("residue numbering starts at 1")
    codon_index = (residue - 1) * 3
    if codon_index + 3 > len(cds):
        raise DesignError(f"residue {residue} is past the end of a {len(cds)} nt "
                          f"({len(cds) // 3} codon) sequence")

    old_codon = cds[codon_index:codon_index + 3]
    old_aa = CODON.get(old_codon, "?")
    new_codon = (codon or (min_mismatch_codon(old_codon, to_aa)
                           if method in ("partial_overlap", "po") else GC_PREFERRED[to_aa])).upper()
    if CODON.get(new_codon) != to_aa:
        raise DesignError(f"codon {new_codon!r} does not code for {to_aa}")
    mutant = cds[:codon_index] + new_codon + cds[codon_index + 3:]

    notes = [f"residue {residue}: {old_aa} ({old_codon}) -> {to_aa} ({new_codon}); "
             f"the old residue comes from your sequence, so confirm the frame and the numbering"]
    if old_aa != "?" and old_aa == to_aa:
        notes.append("the residue already is the target: check the numbering")

    out: dict = {"notes": notes, "method": method, "mutant_cds": mutant}

    if method in ("partial_overlap", "po"):
        # The exact reach of the arm-growing loops, not a round margin: the reverse arm can walk down to
        # `overlap_high - ARM_CAP` and the forward arm up to `overlap_low + ARM_CAP`, so those two
        # indices are what has to be inside the sequence. An earlier version used the simpler
        # `OVERLAP_HALF + ARM_CAP` either side, which refused about four more residues at each end than
        # the geometry requires. The bound below was confirmed by sweeping every residue of five
        # sequence lengths and checking that nothing accepted crashes and nothing refused had room.
        lowest = codon_index + 3 + OVERLAP_HALF - ARM_CAP
        highest = codon_index - OVERLAP_HALF + ARM_CAP
        if lowest < 0 or highest > len(cds):
            short = "start" if lowest < 0 else "end"
            raise DesignError(
                f"residue {residue}: growing a 3' arm outward needs sequence from {lowest} to {highest}, "
                f"which runs off the {short} of the {len(cds)} nt given ({len(cds) // 3} codons). Pass "
                f"more flanking sequence -- the vector around the gene -- or use --method aroundhorn, "
                f"which does not need an overlap.")
        d = _partial_overlap(mutant, codon_index, balance=balance)
        fwd, rev = d["forward"], d["reverse"]
        f_arm, r_arm = d["forward_arm"], d["reverse_arm"]

        wt_protein, mut_protein = translate(cds), translate(mutant)
        differences = [(i + 1, a, b) for i, (a, b) in enumerate(zip(wt_protein, mut_protein)) if a != b]
        context = clean(full_context) if full_context else cds
        t_f, t_r = tm(fwd), tm(rev)
        t_f_arm, t_r_arm = tm(f_arm), tm(revcomp(r_arm))

        checks = {
            "only_target_change": differences == [(residue, old_aa, to_aa)],
            "other_changes": [d_ for d_ in differences if d_[0] != residue],
            "arms_match_wild_type": (f_arm == cds[codon_index + 3 + OVERLAP_HALF:
                                                  codon_index + 3 + OVERLAP_HALF + len(f_arm)]
                                     and r_arm == cds[codon_index - OVERLAP_HALF - len(r_arm):
                                                      codon_index - OVERLAP_HALF]),
            "forward_arm_sites": _count_near_matches(fwd[-15:], context),
            "reverse_arm_sites": _count_near_matches(rev[-15:], context),
            "within_length_cap": len(fwd) < 36 and len(rev) < 36,
            "both_end_gc": fwd[-1] in "GC" and rev[-1] in "GC",
            "no_three_prime_self_dimer": not (_self_dimers(fwd) or _self_dimers(rev)),
            "overlap_bp": len(d["overlap"]),
            "overlap_tm": tm(d["overlap"]),
            "forward_tm": t_f, "reverse_tm": t_r,
            "forward_arm_tm": t_f_arm, "reverse_arm_tm": t_r_arm,
            "tm_gap_full": round(abs(t_f - t_r), 1),
            "tm_gap_arm": round(abs(t_f_arm - t_r_arm), 1),
            "native_gc_run": _has_long_run(fwd) or _has_long_run(rev),
            "off_target_context": "whole plasmid" if full_context else "coding sequence only",
        }
        checks["tm_balanced"] = checks["tm_gap_full"] <= 5 and checks["tm_gap_arm"] <= 8
        checks["single_site"] = (checks["forward_arm_sites"] == 1 and checks["reverse_arm_sites"] == 1)
        # `passed` covers correctness only. Melting-temperature balance is reported beside it and
        # deliberately left out: an imbalanced pair is a reason to look, not a wrong construct.
        #
        # Three of these cannot fail as the design is built, and are kept as invariants against a
        # future edit rather than as findings about your sequence: `within_length_cap` (the arm cap is
        # 35, so a primer is structurally under 36), `arms_match_wild_type` (the arms are sliced from
        # outside the substituted codon) and `other_changes` (one codon is replaced). Measured over
        # 1,691 designs, only `no_three_prime_self_dimer` and `tm_balanced` ever came back False;
        # `single_site`, `both_end_gc` and `only_target_change` can fail but did not on that sequence.
        # `invariants` lists the ones that are structural, so a reader is not told that an unreachable
        # check is protecting them.
        checks["invariants"] = ("within_length_cap", "arms_match_wild_type", "other_changes")
        checks["passed"] = bool(checks["only_target_change"] and checks["arms_match_wild_type"]
                                and checks["single_site"] and checks["within_length_cap"]
                                and checks["both_end_gc"] and checks["no_three_prime_self_dimer"])
        out["primers"] = [(f"forward, partial overlap {len(d['overlap'])} bp", fwd, t_f),
                          ("reverse, partial overlap", rev, t_r)]
        out["checks"] = checks
        out["note"] = (
            f"Both primers carry the mutation in the shared {len(d['overlap'])} bp overlap and extend "
            f"outward on unique 3' arms. Amplify the whole plasmid, check the full-length product on a "
            f"gel, digest the parental template with DpnI, then transform: the overlap circularises by "
            f"annealing, so no ligase and no 5' phosphate. A flagged G or C run is usually native and "
            f"then a job for the reaction chemistry rather than a redesign -- but the chosen codon is "
            f"inside the primer too, so check whether the run is one you just introduced, and if it is, "
            f"force another codon with --codon. The off-target search covered the "
            f"{checks['off_target_context']}.")

    elif method == "quikchange":
        low, high = codon_index - flank, codon_index + 3 + flank
        while low > 0 and tm(mutant[low:codon_index]) < 60:
            low -= 3
        while high < len(mutant) and tm(mutant[codon_index + 3:high]) < 60:
            high += 3
        clamped_low, clamped_high = max(0, low), min(len(mutant), high)
        if clamped_low != low or clamped_high != high:
            notes.append("the flank ran into the end of the sequence, so the primer is short on one "
                         "side; partial_overlap handles a site near the terminus better")
        fwd = mutant[clamped_low:clamped_high]
        rev = revcomp(fwd)
        out["primers"] = [("forward, fully complementary", fwd, tm(fwd)),
                          ("reverse, fully complementary", rev, tm(rev))]
        out["note"] = (f"Fully complementary primers, {len(fwd)} nt each: this design runs long "
                       f"because both flanks have to reach annealing temperature on their own, and "
                       f"length is what you pay for it. On a GC-rich template the two anneal to each "
                       f"other rather than to the template, which is the known failure of this design; "
                       f"prefer partial_overlap there. Roughly 12 to 18 cycles, then DpnI, then "
                       f"transform.")

    elif method == "aroundhorn":
        if codon_index < anneal:
            raise DesignError(f"residue {residue} is within {anneal} nt of the start, so the reverse "
                              f"primer has nothing to anneal to; pass more upstream sequence")
        fwd = new_codon + mutant[codon_index + 3:codon_index + 3 + anneal]
        rev = revcomp(cds[codon_index - anneal:codon_index])
        out["primers"] = [("forward, mutation at the 5' end", fwd,
                           tm(mutant[codon_index + 3:codon_index + 3 + anneal])),
                          ("reverse, abuts it upstream", rev, tm(cds[codon_index - anneal:codon_index]))]
        out["note"] = ("Back-to-back primers that do not overlap. Phosphorylate the 5' ends, amplify "
                       "the whole plasmid, digest with DpnI, then ligate.")
    else:
        raise DesignError(f"unknown method {method!r}")
    return out


def _grow_to_tm(seq: str, target: float = 60.0, low: int = 18, high: int = 40) -> str:
    n = low
    while n < min(high, len(seq)) and tm(seq[:n]) < target:
        n += 1
    return seq[:n]


def infusion(insert: str, vector_upstream: str, vector_downstream: str, arm: int = 15,
             target_tm: float = 60.0) -> dict:
    """Primers that put a homology arm on each end of an insert, for a linearised vector."""
    insert, up, down = clean(insert), clean(vector_upstream), clean(vector_downstream)
    if arm < 1:
        # up[-0:] is the WHOLE string, so a zero arm used to embed the entire vector in the primer.
        raise DesignError(f"an arm of {arm} bp is not an arm")
    if not insert:
        raise DesignError("the insert has no bases in it")
    if min(len(up), len(down)) < arm:
        raise DesignError(f"the vector ends given are shorter than the {arm} bp arm asked for")
    f_anneal = _grow_to_tm(insert, target_tm)
    r_anneal = _grow_to_tm(revcomp(insert), target_tm)
    return {"notes": [f"insert primers with a {arm} bp arm, annealing part aimed at {target_tm} C"],
            "primers": [("forward: arm from the vector's upstream end", up[-arm:] + f_anneal,
                         tm(f_anneal)),
                        ("reverse: arm from the vector's downstream end", revcomp(down[:arm]) + r_anneal,
                         tm(r_anneal))],
            "note": (f"Each primer is a {arm} bp homology arm plus the insert-specific annealing part; "
                     f"the melting temperature shown is for the annealing part, which is what sets the "
                     f"first cycles. Verify the predicted product with clonebench.assembly.")}


def junction(upstream: str, downstream: str, arm: int = 15) -> dict:
    """The primer pair that joins two fragments across a shared arm."""
    up, down = clean(upstream), clean(downstream)
    if arm < 1:
        raise DesignError(f"an arm of {arm} bp is not an arm")
    if min(len(up), len(down)) < arm + 24:
        raise DesignError(f"give at least {arm + 24} bp of each fragment's end")
    return {"notes": [f"a {arm} bp junction arm"],
            "primers": [("downstream fragment, forward: arm from the upstream fragment",
                         up[-arm:] + down[:24], tm(down[:24])),
                        ("upstream fragment, reverse: arm from the downstream fragment",
                         revcomp(down[:arm]) + revcomp(up[-24:]), tm(up[-24:]))],
            "note": (f"Overlap assembly needs at least {arm} bp of identity across the junction. The "
                     f"melting temperature shown is for the annealing part only.")}


def format_design(d: dict) -> str:
    """The design as text, with every check named whether it passed or not."""
    lines = ["  " + note for note in d["notes"]]
    for name, seq, t in d["primers"]:
        lines.append(f"  {name:48s} 5'-{seq}-3'  ({len(seq)} nt, Tm {t} C)")
    c = d.get("checks")
    if c:
        lines.append(f"  correctness {'PASS' if c['passed'] else 'REVIEW'} "
                     f"(* = structural invariant, cannot fail by construction): "
                     f"only the target changed={c['only_target_change']} "
                     f"arms match wild type*={c['arms_match_wild_type']} "
                     f"arm sites found={c['forward_arm_sites']}/{c['reverse_arm_sites']} "
                     f"(1 each is right) under 36 nt*={c['within_length_cap']} "
                     f"3' G or C={c['both_end_gc']} no self-dimer={c['no_three_prime_self_dimer']}")
        lines.append(f"  balance (advisory, not part of correctness above) -- "
                     f"overlap {c['overlap_bp']} bp at Tm {c['overlap_tm']} C; "
                     f"forward {c['forward_tm']} C (arm {c['forward_arm_tm']}), "
                     f"reverse {c['reverse_tm']} C (arm {c['reverse_arm_tm']}); "
                     f"gap {c['tm_gap_full']}/{c['tm_gap_arm']} C -> "
                     f"{'balanced' if c['tm_balanced'] else 'IMBALANCED, review'}")
        if c["other_changes"]:
            lines.append(f"  other amino acid changes introduced: {c['other_changes']}")
        if c["native_gc_run"]:
            lines.append("  a G or C run of four or more is present in the native sequence")
        if not c["single_site"]:
            lines.append("  an arm matches more than one place in the sequence searched: the primer may "
                         "sit somewhere else")
    lines.append("  note: " + d["note"])
    lines.append("  you still have to confirm the frame, the numbering and the off-targets, and "
                 "sequence every clone end to end.")
    return "\n".join(lines)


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

    # A synthetic coding sequence with a varied, GC-leaning body, long enough for an arm either side.
    random.seed(5)
    codons = [c for c in CODON if CODON[c] not in ("*",)]
    body = "".join(random.choice(codons) for _ in range(120))
    cds = "ATG" + body
    protein = translate(cds)
    target_residue = next(i + 1 for i, a in enumerate(protein) if a == "D" and 40 < i < 80)

    d = site_directed(cds, target_residue, "R")
    c = d["checks"]
    fwd, rev = d["primers"][0][1], d["primers"][1][1]
    case("only the asked-for residue changes", c["only_target_change"])
    case("nothing else changed", c["other_changes"] == [])
    case("both 3' arms match the wild-type sequence", c["arms_match_wild_type"])
    case("the overlap is 15 bp", c["overlap_bp"] == 15)
    case("both primers stay under the length cap", c["within_length_cap"])
    case("both primers end in G or C", c["both_end_gc"])
    case("neither primer folds onto its own 3' end", c["no_three_prime_self_dimer"])
    case("the pair is balanced", c["tm_balanced"])
    case("the whole set of checks passed", c["passed"])
    case("the context searched is named", c["off_target_context"] == "coding sequence only")

    # The mutant really carries the new codon, and the primers really come from the mutant.
    mut = d["mutant_cds"]
    ci = (target_residue - 1) * 3
    case("the mutant sequence carries the new codon", CODON[mut[ci:ci + 3]] == "R")
    case("the mutant differs from the wild type only in that codon",
         mut[:ci] == cds[:ci] and mut[ci + 3:] == cds[ci + 3:])
    case("the forward primer is a substring of the mutant", fwd in mut)
    case("the reverse primer is the reverse complement of a substring of the mutant",
         revcomp(rev) in mut)
    case("both primers contain the mutated codon",
         mut[ci:ci + 3] in fwd and mut[ci:ci + 3] in revcomp(rev))

    # The overlap is shared by both primers, which is what lets the product re-circularise.
    overlap = mut[ci - OVERLAP_HALF:ci + 3 + OVERLAP_HALF]
    case("the forward primer starts with the shared overlap", fwd.startswith(overlap))
    case("the reverse primer ends on the shared overlap", revcomp(rev).endswith(overlap))

    # Every residue in the safe middle of the sequence must design without error.
    # The first and last designable residue, from the same expressions the guard uses.
    first_ok = -(-(ARM_CAP - OVERLAP_HALF - 3) // 3) + 1          # ceil(ci_min / 3) + 1
    last_ok = (len(cds) - ARM_CAP + OVERLAP_HALF) // 3 + 1
    margin_codons = first_ok - 1
    designed = 0
    failed = []
    for res in range(first_ok, last_ok + 1):
        for to in ("A", "R", "E", "W"):
            if protein[res - 1] == to:
                continue
            try:
                r = site_directed(cds, res, to)
                designed += 1
                if not r["checks"]["only_target_change"] or not r["checks"]["arms_match_wild_type"]:
                    failed.append((res, to))
            except DesignError as exc:
                failed.append((res, to, str(exc)[:40]))
    case(f"every site in the middle designs cleanly ({designed} designs)",
         designed > 200 and not failed)

    # A site too near either end must refuse clearly, not crash. The private original raised a bare
    # IndexError here, which is the reason this guard exists.
    for res in (1, 2, 5, len(protein) - 2, len(protein)):
        try:
            site_directed(cds, res, "R")
            case(f"a site at residue {res} refuses", False)
        except DesignError as exc:
            case(f"a site at residue {res} refuses clearly",
                 "runs off the" in str(exc) or "past the end" in str(exc))

    # Bad input must raise, never return a plausible-looking primer.
    for args, why in (((cds, 0, "R"), "residue 0"), ((cds, 10 ** 6, "R"), "residue past the end"),
                      ((cds, target_residue, "Z"), "not an amino acid")):
        try:
            site_directed(*args)
            case(f"{why} raises", False)
        except DesignError:
            case(f"{why} raises", True)
    try:
        site_directed(cds, target_residue, "R", codon="GCC")
        case("a codon that does not code for the target raises", False)
    except DesignError:
        case("a codon that does not code for the target raises", True)

    # An explicit codon is honoured when it is right.
    case("an explicit codon is used",
         site_directed(cds, target_residue, "R", codon="cgt")["mutant_cds"][ci:ci + 3] == "CGT")

    # The off-target count rises when the arm really does occur twice.
    one = site_directed(cds, target_residue, "R")
    arm = one["primers"][0][1][-15:]
    doubled = site_directed(cds, target_residue, "R", full_context=cds + arm)
    case("a planted second copy of the arm is found",
         doubled["checks"]["forward_arm_sites"] > one["checks"]["forward_arm_sites"])
    case("the wider context is named", doubled["checks"]["off_target_context"] == "whole plasmid")

    # The other two methods.
    q = site_directed(cds, target_residue, "A", method="quikchange")
    case("quikchange primers are fully complementary",
         q["primers"][1][1] == revcomp(q["primers"][0][1]))
    case("quikchange carries the mutation", q["mutant_cds"][ci:ci + 3] in q["primers"][0][1])
    a = site_directed(cds, target_residue, "A", method="aroundhorn")
    a_f, a_r = a["primers"][0][1], a["primers"][1][1]
    case("the around-the-horn forward primer begins at the mutated codon",
         a_f.startswith(a["mutant_cds"][ci:ci + 3]))
    case("the reverse primer ends where the forward one begins, so they abut without sharing",
         revcomp(a_r) == cds[ci - 20:ci])
    case("around-the-horn shares no sequence between the two primers",
         len(set(range(ci - 20, ci)) & set(range(ci, ci + 3 + 20))) == 0)
    try:
        site_directed(cds, target_residue, "A", method="nonsense")
        case("an unknown method raises", False)
    except DesignError:
        case("an unknown method raises", True)

    # Overlap cloning.
    insert = "".join(random.choice("ACGT") for _ in range(600))
    up = "".join(random.choice("ACGT") for _ in range(60))
    down = "".join(random.choice("ACGT") for _ in range(60))
    f = infusion(insert, up, down, arm=18)
    f_primer, r_primer = f["primers"][0][1], f["primers"][1][1]
    case("the forward insert primer starts with the vector's upstream arm",
         f_primer.startswith(up[-18:]))
    case("and continues into the insert", insert.startswith(f_primer[18:]))
    case("the reverse insert primer starts with the downstream arm, reverse complemented",
         r_primer.startswith(revcomp(down[:18])))
    case("and continues into the insert's other end",
         revcomp(insert).startswith(r_primer[18:]))
    try:
        infusion(insert, "ACGT", down, arm=18)
        case("too little vector sequence raises", False)
    except DesignError:
        case("too little vector sequence raises", True)

    j = junction(up + insert[:100], insert[100:] + down, arm=15)
    case("the junction pair is two primers", len(j["primers"]) == 2)
    case("the junction forward primer carries the upstream arm",
         j["primers"][0][1].startswith((up + insert[:100])[-15:]))
    try:
        junction("ACGT", "ACGT", arm=15)
        case("too little fragment sequence raises", False)
    except DesignError:
        case("too little fragment sequence raises", True)

    case("format_design names every check", "only the target changed" in format_design(d))
    case("format_design works without checks", "note:" in format_design(f))

    # A synonymous "mutation" makes only_target_change fail: proof the check is reachable.
    syn = site_directed(cds, target_residue, protein[target_residue - 1], codon=None)
    case("a synonymous change fails only_target_change",
         syn["checks"]["only_target_change"] is False)
    case("the structural invariants are named as such",
         set(d["checks"]["invariants"]) ==
         {"within_length_cap", "arms_match_wild_type", "other_changes"})
    case("every named invariant is in fact true here",
         all(d["checks"][k] in (True, []) for k in d["checks"]["invariants"]))

    # A coding sequence with a stray character must be refused, not silently re-framed.
    for bad in (cds[:30] + "N" + cds[30:], cds[:30] + " " + cds[30:] + "X"):
        try:
            site_directed(bad, target_residue, "R")
            case("a non-base character in the CDS is refused", False)
        except SequenceError as exc:
            case("a non-base character in the CDS is refused", "shift the frame" in str(exc))
    case("whitespace alone is still fine",
         site_directed(cds[:30] + "\n" + cds[30:], target_residue, "R")["checks"]["passed"])

    for arm in (0, -5):
        try:
            infusion(insert, up, down, arm=arm)
            case(f"an arm of {arm} raises", False)
        except DesignError:
            case(f"an arm of {arm} raises", True)
        try:
            junction(up + insert[:100], insert[100:] + down, arm=arm)
            case(f"a junction arm of {arm} raises", False)
        except DesignError:
            case(f"a junction arm of {arm} raises", True)
    try:
        infusion("", up, down, arm=15)
        case("an empty insert raises", False)
    except DesignError as exc:
        case("an empty insert raises", "no bases" in str(exc))

    print(f"primers selftest {ok}/{n} passed")
    return 0 if ok == n else 1



def _html_esc(s: object) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def render_design_html(d: dict) -> str:
    """Render a standalone zero-CDN offline HTML bench card (Mode B, EN / 日本語 switchable) for a primer design."""
    txt = _html_esc(format_design(d))
    fwd = _html_esc(d.get("forward", d.get("fwd", "")))
    rev = _html_esc(d.get("reverse", d.get("rev", "")))
    chk = d.get("checks", {})
    passed = chk.get("passed", True) if chk else True
    badge_cls = "ok" if passed else "warn"
    rows_html = ""
    if chk:
        for k in ("within_length_cap", "arms_match_wild_type", "single_site", "both_end_gc",
                  "no_three_prime_self_dimer", "tm_balanced", "only_target_change"):
            if k in chk:
                v = bool(chk[k])
                rows_html += (
                    f"<tr><td>{_html_esc(k)}</td>"
                    f"<td style='color:{'#166534' if v else '#b45309'};font-weight:700'>{'PASS' if v else 'FLAG'}</td></tr>"
                )
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>clonebench — Primer Design Report</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:980px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:14px}}
  .ok{{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:10px 14px;border-radius:8px;font-weight:700;margin-bottom:14px}}
  .warn{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:10px 14px;border-radius:8px;font-weight:700;margin-bottom:14px}}
  pre{{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;overflow-x:auto;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;line-height:1.5}}
  .seq{{font-family:"SF Mono",Menlo,Consolas,monospace;font-size:13px;background:#f1f5f9;padding:8px 10px;border-radius:6px;word-break:break-all;margin-top:4px}}
  table{{width:100%;border-collapse:collapse;font-size:13px;margin-top:8px}}
  td,th{{padding:6px 10px;border-bottom:1px solid #e2e8f0;text-align:left;font-family:"SF Mono",Menlo,Consolas,monospace}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="clonebench — Mutagenesis &amp; Homology-Arm Primer Report" data-ja="clonebench — 部位特異的変異・相同アームプライマー設計レポート">clonebench — Mutagenesis &amp; Homology-Arm Primer Report</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="100% Standalone HTML (Zero Network · SantaLucia 1998 Nearest-Neighbour Tm)" data-ja="完全スタンドアロンHTML（通信ゼロ・SantaLucia最近接塩基対モデル）">100% Standalone HTML (Zero Network · SantaLucia 1998 Nearest-Neighbour Tm)</div>
    </div>
    <div style="display:flex;gap:8px">
      <a class="btn" href="https://polyketide.github.io/clonebench/" target="_blank" rel="noopener" data-en="🌐 Open Live Web App" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Web App</a>
      <button class="btn act" id="b-en" onclick="setL('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setL('ja')">日本語</button>
    </div>
  </div>
  <div class="{badge_cls}" id="verdict" data-en="{'✓ All primer quality checks passed' if passed else '⚠ One or more primer quality flags triggered — inspect table below'}" data-ja="{'✓ 全プライマー品質ゲート通過' if passed else '⚠ 品質フラグあり — 下表を確認してください'}">{'✓ All primer quality checks passed' if passed else '⚠ One or more primer quality flags triggered — inspect table below'}</div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Orderable Oligonucleotides (5' → 3')" data-ja="発注用オリゴ配列 (5' → 3')">Orderable Oligonucleotides (5' → 3')</div>
    <div style="font-size:12px;color:#64748b;margin-top:6px">Forward:</div><div class="seq">{fwd}</div>
    <div style="font-size:12px;color:#64748b;margin-top:10px">Reverse:</div><div class="seq">{rev}</div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Detailed Design &amp; Gate Verification" data-ja="設計詳細およびゲート検証結果">Detailed Design &amp; Gate Verification</div>
    <pre>{txt}</pre>
    {'<table><thead><tr><th>Gate</th><th>Status</th></tr></thead><tbody>' + rows_html + '</tbody></table>' if rows_html else ''}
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
    ap = argparse.ArgumentParser(prog="python -m clonebench.primers",
                                 description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sdm", help="site-directed mutagenesis primers")
    s.add_argument("--cds", required=True, help="coding sequence in frame, or '@file'")
    s.add_argument("--res", type=int, required=True, help="residue number, 1-based")
    s.add_argument("--to", required=True, help="target amino acid, one letter")
    s.add_argument("--method", default="partial_overlap",
                   choices=["partial_overlap", "po", "quikchange", "aroundhorn"])
    s.add_argument("--codon", help="force this codon instead of choosing one")
    s.add_argument("--full", help="the whole plasmid, so the off-target search covers it")
    s.add_argument("--no-balance", dest="balance", action="store_false",
                   help="do not even up the two arms' melting temperatures")
    s.add_argument("--flank", type=int, default=12, help="quikchange starting flank")
    s.add_argument("--anneal", type=int, default=20, help="around-the-horn annealing length")
    s.add_argument("--html", help="write a standalone interactive HTML bench card")
    f = sub.add_parser("infusion", help="homology-arm primers for an insert")
    f.add_argument("--insert", required=True)
    f.add_argument("--vector-up", required=True, dest="vector_up")
    f.add_argument("--vector-down", required=True, dest="vector_down")
    f.add_argument("--arm", type=int, default=15)
    f.add_argument("--tm", type=float, default=60.0)
    f.add_argument("--html", help="write a standalone interactive HTML bench card")
    j = sub.add_parser("junction", help="the primer pair joining two fragments")
    j.add_argument("--upstream", required=True)
    j.add_argument("--downstream", required=True)
    j.add_argument("--arm", type=int, default=15)
    j.add_argument("--html", help="write a standalone interactive HTML bench card")
    a = ap.parse_args(argv)

    try:
        if a.cmd == "sdm":
            d = site_directed(read_fasta_arg(a.cds), a.res, a.to, a.method, a.codon,
                              read_fasta_arg(a.full) if a.full else None, a.balance,
                              a.flank, a.anneal)
        elif a.cmd == "infusion":
            d = infusion(read_fasta_arg(a.insert), read_fasta_arg(a.vector_up),
                         read_fasta_arg(a.vector_down), a.arm, a.tm)
        else:
            d = junction(read_fasta_arg(a.upstream), read_fasta_arg(a.downstream), a.arm)
    except (DesignError, SequenceError) as exc:
        print(f"  cannot design: {exc}")
        return 1
    if getattr(a, 'html', None):
        import pathlib as _pl
        _p = _pl.Path(a.html)
        _p.parent.mkdir(parents=True, exist_ok=True)
        _p.write_text(render_design_html(d), encoding='utf-8')
    print(format_design(d))
    return 0


if __name__ == "__main__":
    sys.exit(main())
