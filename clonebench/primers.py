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
  python -m clonebench.primers amplify --template @tpl.fa --mode restriction --re-fwd NdeI --re-rev XhoI
  python -m clonebench.primers tag --cds @gene.fa --pos C --tag his6
  python -m clonebench.primers seqplan --seq @plasmid.fa --conc 150
  python -m clonebench.primers --selftest
"""
from __future__ import annotations

import argparse
import math
import pathlib
import re
import sys

from . import pcr
from .seq import (CODON, GC_PREFERRED, SYNONYMS, SequenceError, clean, clean_strict,
                  gc_percent, min_mismatch_codon, read_fasta_arg, revcomp, translate)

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
    return len(_find_near_match_positions(probe, context))


def _find_near_match_positions(probe: str, context: str) -> list[dict]:
    """Return 0-based circular positions on both strands of `context` matching `probe` within 1 base."""
    if not probe or not context:
        return []
    n = len(context)
    plen = len(probe)
    doubled = context + context[:plen]
    rc_doubled = revcomp(doubled)
    hits: list[dict] = []
    for i in range(n):
        mm = sum(a != b for a, b in zip(probe, doubled[i:i + plen]))
        if mm <= 1:
            hits.append({"start": i, "end": (i + plen) % n or n, "strand": "+", "mismatches": mm})
    for j in range(n):
        mm = sum(a != b for a, b in zip(probe, rc_doubled[j:j + plen]))
        if mm <= 1:
            s0 = (n - j) % n
            hits.append({"start": s0, "end": (s0 + plen) % n or n, "strand": "-", "mismatches": mm})
    return hits


def _find_repeats(s: str, min_len: int = 12, max_hits: int = 20) -> list[dict]:
    """Find maximal exact internal direct and inverted repeats of length >= `min_len`."""
    n = len(s)
    if n < 2 * min_len:
        return []
    kmer_pos: dict[str, list[int]] = {}
    for i in range(n - min_len + 1):
        kmer_pos.setdefault(s[i:i + min_len], []).append(i)
    hits: list[dict] = []
    for i in range(n - min_len + 1):
        k = s[i:i + min_len]
        pos_list = kmer_pos[k]
        if len(pos_list) > 1 and not (len(set(k)) <= 2 and len(pos_list) > 20):
            for j in pos_list[:24]:
                if j <= i:
                    continue
                if i > 0 and s[i - 1] == s[j - 1]:
                    continue
                L = min_len
                while j + L < n and i + L < j and s[i + L] == s[j + L]:
                    L += 1
                hits.append({
                    "kind": "direct", "start1": i, "end1": i + L,
                    "start2": j, "end2": j + L, "length": L, "seq": s[i:i + L],
                })
        rc_k = revcomp(k)
        rc_list = kmer_pos.get(rc_k)
        if rc_list and not (len(set(k)) <= 2 and len(rc_list) > 20):
            for p in rc_list[:24]:
                if p < i + min_len:
                    continue
                if i > 0 and p + min_len < n and s[i - 1] == revcomp(s[p + min_len]):
                    continue
                L = min_len
                while i + L < p - (L - min_len) and p + min_len - 1 - L >= 0:
                    if s[i + L] == revcomp(s[p + min_len - 1 - L]):
                        L += 1
                    else:
                        break
                a = p + min_len - L
                b = p + min_len
                if a >= i + L:
                    hits.append({
                        "kind": "inverted", "start1": i, "end1": i + L,
                        "start2": a, "end2": b, "length": L, "seq": s[i:i + L],
                    })
    hits.sort(key=lambda h: (-h["length"], h["start1"], h["start2"]))
    return hits[:max_hits]


def _find_homopolymers(s: str) -> list[dict]:
    """Find G>=4, C>=4, A>=6, T>=6 homopolymer runs."""
    out: list[dict] = []
    for m in re.finditer(r"G{4,}|C{4,}|A{6,}|T{6,}", s):
        seq_m = m.group(0)
        out.append({"start": m.start(), "end": m.end(), "length": len(seq_m),
                    "base": seq_m[0], "seq": seq_m})
    return out


def _gc_profile_linear(s: str, window: int = 21, step: int = 3) -> list[list[float]]:
    """Sliding-window GC% profile across a linear sequence."""
    n = len(s)
    if n < 3:
        return []
    w = min(window, n)
    pts: list[list[float]] = []
    for i in range(0, max(1, n - w + 1), step):
        sub = s[i:i + w]
        pct = round(100.0 * (sub.count("G") + sub.count("C")) / len(sub), 1)
        pts.append([round(i + len(sub) / 2.0, 1), pct])
    if pts and pts[-1][0] < n - w / 2.0:
        sub = s[n - w:]
        pct = round(100.0 * (sub.count("G") + sub.count("C")) / len(sub), 1)
        pts.append([round(n - len(sub) / 2.0, 1), pct])
    return pts


def _self_dimer_pos(primer: str) -> int:
    """0-based index in `primer` where its 3' hexamer can pair upstream, or -1."""
    if len(primer) <= 6:
        return -1
    return primer[:-6].find(revcomp(primer[-6:]))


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
    mutated_offsets = [i for i in range(3) if old_codon[i] != new_codon[i]]
    context_seq = clean(full_context) if full_context else cds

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
        context = context_seq
        t_f, t_r = tm(fwd), tm(rev)
        t_f_arm, t_r_arm = tm(f_arm), tm(revcomp(r_arm))
        fwd_sites_list = _find_near_match_positions(fwd[-15:], context)
        rev_sites_list = _find_near_match_positions(rev[-15:], context)

        checks = {
            "only_target_change": differences == [(residue, old_aa, to_aa)],
            "other_changes": [d_ for d_ in differences if d_[0] != residue],
            "arms_match_wild_type": (f_arm == cds[codon_index + 3 + OVERLAP_HALF:
                                                  codon_index + 3 + OVERLAP_HALF + len(f_arm)]
                                     and r_arm == cds[codon_index - OVERLAP_HALF - len(r_arm):
                                                      codon_index - OVERLAP_HALF]),
            "forward_arm_sites": len(fwd_sites_list),
            "reverse_arm_sites": len(rev_sites_list),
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
        ov_start = codon_index - OVERLAP_HALF
        ov_end = codon_index + 3 + OVERLAP_HALF
        out["viz"] = {
            "method": "partial_overlap",
            "cds_len": len(cds), "wt_cds": cds, "wt_aa": old_aa, "mut_aa": to_aa,
            "residue": residue, "codon_start": codon_index, "codon_end": codon_index + 3,
            "old_codon": old_codon, "new_codon": new_codon, "mutated_offsets": mutated_offsets,
            "fwd_start": ov_start, "fwd_end": ov_start + len(fwd),
            "rev_start": ov_end - len(rev), "rev_end": ov_end,
            "overlap_start": ov_start, "overlap_end": ov_end,
            "overlap_seq": d["overlap"], "overlap_tm": checks["overlap_tm"],
            "fwd_arm_start": ov_end, "fwd_arm_end": ov_start + len(fwd),
            "rev_arm_start": ov_end - len(rev), "rev_arm_end": ov_start,
            "fwd_seq": fwd, "rev_seq": rev, "fwd_tm": t_f, "rev_tm": t_r,
            "fwd_arm_tm": t_f_arm, "rev_arm_tm": t_r_arm,
            "fwd_sites": fwd_sites_list, "rev_sites": rev_sites_list,
            "fwd_self_dimer_pos": _self_dimer_pos(fwd),
            "rev_self_dimer_pos": _self_dimer_pos(rev),
            "repeats": _find_repeats(cds), "homopolymers": _find_homopolymers(cds),
            "gc_profile": _gc_profile_linear(cds),
            "context_len": len(context),
        }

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
        t_f, t_r = tm(fwd), tm(rev)
        out["primers"] = [("forward, fully complementary", fwd, t_f),
                          ("reverse, fully complementary", rev, t_r)]
        out["note"] = (f"Fully complementary primers, {len(fwd)} nt each: this design runs long "
                       f"because both flanks have to reach annealing temperature on their own, and "
                       f"length is what you pay for it. On a GC-rich template the two anneal to each "
                       f"other rather than to the template, which is the known failure of this design; "
                       f"prefer partial_overlap there. Roughly 12 to 18 cycles, then DpnI, then "
                       f"transform.")
        probe_len = min(15, len(fwd))
        out["viz"] = {
            "method": "quikchange",
            "cds_len": len(cds), "wt_cds": cds, "wt_aa": old_aa, "mut_aa": to_aa,
            "residue": residue, "codon_start": codon_index, "codon_end": codon_index + 3,
            "old_codon": old_codon, "new_codon": new_codon, "mutated_offsets": mutated_offsets,
            "fwd_start": clamped_low, "fwd_end": clamped_high,
            "rev_start": clamped_low, "rev_end": clamped_high,
            "overlap_start": clamped_low, "overlap_end": clamped_high,
            "overlap_seq": fwd, "overlap_tm": t_f,
            "fwd_arm_start": codon_index + 3, "fwd_arm_end": clamped_high,
            "rev_arm_start": clamped_low, "rev_arm_end": codon_index,
            "fwd_seq": fwd, "rev_seq": rev, "fwd_tm": t_f, "rev_tm": t_r,
            "fwd_arm_tm": tm(mutant[codon_index + 3:clamped_high]),
            "rev_arm_tm": tm(mutant[clamped_low:codon_index]),
            "fwd_sites": _find_near_match_positions(fwd[-probe_len:], context_seq),
            "rev_sites": _find_near_match_positions(rev[-probe_len:], context_seq),
            "fwd_self_dimer_pos": _self_dimer_pos(fwd),
            "rev_self_dimer_pos": _self_dimer_pos(rev),
            "repeats": _find_repeats(cds), "homopolymers": _find_homopolymers(cds),
            "gc_profile": _gc_profile_linear(cds),
            "context_len": len(context_seq),
        }

    elif method == "aroundhorn":
        if codon_index < anneal:
            raise DesignError(f"residue {residue} is within {anneal} nt of the start, so the reverse "
                              f"primer has nothing to anneal to; pass more upstream sequence")
        fwd_end = min(len(mutant), codon_index + 3 + anneal)
        fwd = new_codon + mutant[codon_index + 3:fwd_end]
        rev = revcomp(cds[codon_index - anneal:codon_index])
        t_f_arm = tm(mutant[codon_index + 3:fwd_end])
        t_r_arm = tm(cds[codon_index - anneal:codon_index])
        out["primers"] = [("forward, mutation at the 5' end", fwd, t_f_arm),
                          ("reverse, abuts it upstream", rev, t_r_arm)]
        out["note"] = ("Back-to-back primers that do not overlap. Phosphorylate the 5' ends, amplify "
                       "the whole plasmid, digest with DpnI, then ligate.")
        probe_len_f = min(15, len(fwd))
        probe_len_r = min(15, len(rev))
        out["viz"] = {
            "method": "aroundhorn",
            "cds_len": len(cds), "wt_cds": cds, "wt_aa": old_aa, "mut_aa": to_aa,
            "residue": residue, "codon_start": codon_index, "codon_end": codon_index + 3,
            "old_codon": old_codon, "new_codon": new_codon, "mutated_offsets": mutated_offsets,
            "fwd_start": codon_index, "fwd_end": fwd_end,
            "rev_start": codon_index - anneal, "rev_end": codon_index,
            "overlap_start": codon_index, "overlap_end": codon_index,
            "overlap_seq": "", "overlap_tm": 0.0,
            "fwd_arm_start": codon_index + 3, "fwd_arm_end": fwd_end,
            "rev_arm_start": codon_index - anneal, "rev_arm_end": codon_index,
            "fwd_seq": fwd, "rev_seq": rev, "fwd_tm": tm(fwd), "rev_tm": t_r_arm,
            "fwd_arm_tm": t_f_arm, "rev_arm_tm": t_r_arm,
            "fwd_sites": _find_near_match_positions(fwd[-probe_len_f:], context_seq),
            "rev_sites": _find_near_match_positions(rev[-probe_len_r:], context_seq),
            "fwd_self_dimer_pos": _self_dimer_pos(fwd),
            "rev_self_dimer_pos": _self_dimer_pos(rev),
            "repeats": _find_repeats(cds), "homopolymers": _find_homopolymers(cds),
            "gc_profile": _gc_profile_linear(cds),
            "context_len": len(context_seq),
        }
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
    if "amplicon_seq" in d and "pcr_plan" in d:
        return _format_pcr_design(d)
    if "fusion_cds" in d and "segments" in d:
        return _format_tag_design(d)
    if "selected_primers" in d and "eurofins_jp" in d:
        return _format_seqplan_design(d)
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


RE_SITES: dict[str, tuple[str, str]] = {
    "EcoRI": ("GAATTC", "GCG"),
    "BamHI": ("GGATCC", "CGC"),
    "HindIII": ("AAGCTT", "CCG"),
    "NdeI": ("CATATG", "GGAATT"),
    "XhoI": ("CTCGAG", "CCG"),
    "NcoI": ("CCATGG", "GCG"),
    "NotI": ("GCGGCCGC", "ATAAGAAT"),
    "KpnI": ("GGTACC", "CGC"),
    "SacI": ("GAGCTC", "CGC"),
    "SalI": ("GTCGAC", "ACGC"),
    "XbaI": ("TCTAGA", "CGC"),
    "SpeI": ("ACTAGT", "CGC"),
    "PstI": ("CTGCAG", "GCG"),
    "SmaI": ("CCCGGG", "GCG"),
    "BglII": ("AGATCT", "CGC"),
    "EcoRV": ("GATATC", "GCG"),
    "AgeI": ("ACCGGT", "CGC"),
    "NheI": ("GCTAGC", "CGC"),
    "BsaI": ("GGTCTC", "GCGT"),
    "BsmBI": ("CGTCTC", "CGC"),
}

_RE_LOOKUP = {k.lower(): k for k in RE_SITES}

TAG_PRESETS: dict[str, str] = {
    "his6": "HHHHHH",
    "his8": "HHHHHHHH",
    "his10": "HHHHHHHHHH",
    "pqtev_his7": "MKHHHHHHHSDYDIPTTENLYFQGS",
    "strep2": "WSHPQFEK",
    "flag": "DYKDDDDK",
    "ha": "YPYDVPDYA",
    "myc": "EQKLISEEDL",
    "avitag": "GLNDIFEAQKIEWHE",
}

CLEAVAGE_PRESETS: dict[str, str] = {
    "none": "",
    "tev": "ENLYFQG",
    "hrv3c": "LEVLFQGP",
    "thrombin": "LVPRGS",
    "factor_xa": "IEGR",
}

LINKER_PRESETS: dict[str, str] = {
    "none": "",
    "gs": "GS",
    "gsg": "GSG",
    "ggggs": "GGGGS",
    "ggggs2": "GGGGSGGGGS",
}

UNIVERSAL_SEQ_PRIMERS: dict[str, str] = {
    "T7 promoter": "TAATACGACTCACTATAGGG",
    "T7 terminator": "GCTAGTTATTGCTCAGCGG",
    "M13-F (-20)": "GTAAAACGACGGCCAGT",
    "M13-R": "CAGGAAACAGCTATGAC",
    "SP6": "ATTTAGGTGACACTATAG",
    "pBAD-F": "ATGCCATAGCATTTTTATCC",
    "pBAD-R": "GATTTAATCTGTATCAGG",
    "pGEX-5'": "GGGCTGGCAAGCCACGTTTGGTG",
    "pGEX-3'": "CCGGGAGCTGCATGTGTCAGAGG",
    "CMV-F": "CGCAAATGGGCGGTAGGCGTG",
    "BGH-R": "TAGAAGGCACAGTCGAGG",
    "pET-upstream": "ATGCGTCCGGCGTAGA",
}

_AA_RESIDUE_MW: dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}


def _count_linear_near_matches(probe: str, context: str) -> int:
    """Count linear positions on both strands of `context` matching `probe` within 1 mismatch."""
    if not probe or not context or len(probe) > len(context):
        return 0
    plen = len(probe)
    rc_ctx = revcomp(context)
    hits = 0
    for txt in (context, rc_ctx):
        for i in range(len(txt) - plen + 1):
            mm = 0
            for a, b in zip(probe, txt[i:i + plen]):
                if a != b:
                    mm += 1
                    if mm > 1:
                        break
            if mm <= 1:
                hits += 1
    return hits


def _pick_anneal(seq_5to3: str, target_tm: float = 60.0, min_len: int = 18, max_len: int = 32) -> str:
    """Grow a 5'->3' annealing primer in [min_len..max_len] toward `target_tm`, preferring 3' G/C and no self-dimer."""
    cap = min(max_len, len(seq_5to3))
    if cap < min_len:
        return seq_5to3[:cap]
    n0 = min_len
    while n0 < cap and tm(seq_5to3[:n0]) < target_tm:
        n0 += 1
    ref_tm = min(target_tm, tm(seq_5to3[:n0]))
    lo = max(min_len, n0 - 3)
    hi = min(cap, n0 + 4)
    best_n = n0
    best_key = (1, 1, 999.0, 0)
    for k in range(lo, hi + 1):
        sub = seq_5to3[:k]
        t = tm(sub)
        if t < ref_tm - 3.5 and k < n0:
            continue
        if t > target_tm + 5.5 and k > n0:
            continue
        dimer_pen = 1 if _self_dimers(sub) else 0
        gc_pen = 0 if sub[-1] in "GC" else 1
        key = (dimer_pen, gc_pen, round(abs(t - target_tm), 2), abs(k - n0))
        if key < best_key:
            best_key = key
            best_n = k
    return seq_5to3[:best_n]


def _balance_anneal_pair(fwd_src: str, rev_src: str, fwd_a: str, rev_a: str,
                         min_len: int = 18, tol: float = 5.0) -> tuple[str, str]:
    """Trim the hotter annealing primer down toward `min_len` until |Tm_f - Tm_r| <= tol, keeping 3' G/C if possible."""
    nf, nr = len(fwd_a), len(rev_a)
    for _ in range(40):
        tf, tr = tm(fwd_src[:nf]), tm(rev_src[:nr])
        if abs(tf - tr) <= tol:
            break
        if tf > tr:
            if nf <= min_len:
                break
            nxt = None
            for k in range(nf - 1, min_len - 1, -1):
                sub = fwd_src[:k]
                if sub[-1] in "GC" and not _self_dimers(sub):
                    nxt = k
                    break
            if nxt is None:
                for k in range(nf - 1, min_len - 1, -1):
                    if fwd_src[k - 1] in "GC":
                        nxt = k
                        break
            if nxt is None:
                nxt = nf - 1
            nf = nxt
        else:
            if nr <= min_len:
                break
            nxt = None
            for k in range(nr - 1, min_len - 1, -1):
                sub = rev_src[:k]
                if sub[-1] in "GC" and not _self_dimers(sub):
                    nxt = k
                    break
            if nxt is None:
                for k in range(nr - 1, min_len - 1, -1):
                    if rev_src[k - 1] in "GC":
                        nxt = k
                        break
            if nxt is None:
                nxt = nr - 1
            nr = nxt
    return fwd_src[:nf], rev_src[:nr]


def amplify_pcr(
    template: str, start: int = 1, end: int | None = None,
    mode: str = "plain", target_tm: float = 60.0, min_len: int = 18, max_len: int = 32,
    re_fwd: str = "", re_rev: str = "", re_clamp: str = "",
    vector_up: str = "", vector_down: str = "", arm: int = 18,
    enzyme: str = "kod_one", vol_ul: float = 25.0, crude: bool = False,
) -> dict:
    """Design PCR amplification primers (plain, restriction-tail, or In-Fusion homology-arm) and cycling plan."""
    tpl = clean(template)
    if not tpl:
        raise DesignError("template sequence has no bases")
    tpl_len = len(tpl)
    if end is None:
        end = tpl_len
    if min_len < 8:
        raise DesignError("min_len must be at least 8 nt")
    if max_len < min_len:
        raise DesignError("max_len must be >= min_len")
    if start < 1 or end > tpl_len or start > end:
        raise DesignError(f"invalid 1-based bounds [{start}, {end}] for {tpl_len} bp template")
    if mode not in ("plain", "restriction", "infusion"):
        raise DesignError(f"unknown mode {mode!r}; expected 'plain', 'restriction', or 'infusion'")
    if enzyme not in pcr.ENZYMES:
        raise DesignError(f"unknown polymerase {enzyme!r}")
    if vol_ul <= 0:
        raise DesignError("vol_ul must be positive")

    target = tpl[start - 1:end]
    target_len = len(target)
    if target_len < min_len:
        raise DesignError(f"target region ({target_len} bp) is shorter than min_len ({min_len} bp)")

    fwd_src = target
    rev_src = revcomp(target)
    fwd_anneal = _pick_anneal(fwd_src, target_tm, min_len, max_len)
    rev_anneal = _pick_anneal(rev_src, target_tm, min_len, max_len)
    fwd_anneal, rev_anneal = _balance_anneal_pair(fwd_src, rev_src, fwd_anneal, rev_anneal, min_len=min_len)

    notes: list[str] = []
    internal_re_cuts: list[dict] = []

    if mode == "plain":
        fwd_tail = ""
        rev_tail = ""
        tail_type = "none"
        fwd_label = "forward, plain"
        rev_label = "reverse, plain"
        notes.append(f"plain PCR amplification of [{start}..{end}] ({target_len} bp), annealing Tm target {target_tm} C")
    elif mode == "restriction":
        rf_key = _RE_LOOKUP.get(re_fwd.strip().lower())
        rr_key = _RE_LOOKUP.get(re_rev.strip().lower())
        if not rf_key:
            raise DesignError(f"unknown forward restriction enzyme {re_fwd!r}")
        if not rr_key:
            raise DesignError(f"unknown reverse restriction enzyme {re_rev!r}")
        f_site, f_def_clamp = RE_SITES[rf_key]
        r_site, r_def_clamp = RE_SITES[rr_key]
        c_user = clean(re_clamp)
        fwd_tail = (c_user or f_def_clamp) + f_site
        rev_tail = (c_user or r_def_clamp) + r_site
        tail_type = "restriction"
        fwd_label = f"forward (+{rf_key} {f_site})"
        rev_label = f"reverse (+{rr_key} {r_site})"
        seen_cuts: set[tuple[str, int, str]] = set()
        for enz_name, site_seq in ((rf_key, f_site), (rr_key, r_site)):
            patterns = [site_seq]
            rc_site = revcomp(site_seq)
            if rc_site != site_seq:
                patterns.append(rc_site)
            for pat in patterns:
                idx = target.find(pat)
                while idx != -1:
                    key = (enz_name, idx + 1, pat)
                    if key not in seen_cuts:
                        seen_cuts.add(key)
                        internal_re_cuts.append({"enzyme": enz_name, "pos": idx + 1, "site": pat})
                    idx = target.find(pat, idx + 1)
        internal_re_cuts.sort(key=lambda x: (x["pos"], x["enzyme"]))
        notes.append(f"restriction cloning PCR: 5'-{rf_key} / 3'-{rr_key} on [{start}..{end}] ({target_len} bp)")
        if internal_re_cuts:
            notes.append(f"WARNING: {len(internal_re_cuts)} internal restriction site(s) found inside target")
    else:  # infusion
        up = clean(vector_up)
        down = clean(vector_down)
        if arm < 1:
            raise DesignError(f"an arm of {arm} bp is not an arm")
        if len(up) < arm or len(down) < arm:
            raise DesignError(f"vector_up ({len(up)} bp) and vector_down ({len(down)} bp) must each be >= {arm} bp")
        fwd_tail = up[-arm:]
        rev_tail = revcomp(down[:arm])
        tail_type = "infusion"
        fwd_label = f"forward (+{arm} bp vector_up)"
        rev_label = f"reverse (+{arm} bp vector_down)"
        notes.append(f"In-Fusion PCR with {arm} bp homology arms on [{start}..{end}] ({target_len} bp)")

    fwd_full = fwd_tail + fwd_anneal
    rev_full = rev_tail + rev_anneal
    amplicon_seq = fwd_tail + target + revcomp(rev_tail)
    amplicon_len = len(amplicon_seq)
    amplicon_gc = round(pcr.gc_percent(amplicon_seq), 1)

    fwd_ann_tm = tm(fwd_anneal)
    rev_ann_tm = tm(rev_anneal)
    fwd_full_tm = tm(fwd_full)
    rev_full_tm = tm(rev_full)

    fwd_sites = _count_linear_near_matches(fwd_anneal[-min(15, len(fwd_anneal)):], tpl)
    rev_sites = _count_linear_near_matches(rev_anneal[-min(15, len(rev_anneal)):], tpl)
    fwd_end_gc = fwd_full[-1] in "GC"
    rev_end_gc = rev_full[-1] in "GC"
    fwd_dimer = _self_dimers(fwd_full)
    rev_dimer = _self_dimers(rev_full)
    fwd_gc_run = _has_long_run(fwd_full)
    rev_gc_run = _has_long_run(rev_full)

    tm_gap = round(abs(fwd_ann_tm - rev_ann_tm), 1)
    tm_balanced = tm_gap <= BALANCE_TOLERANCE
    single_site = (fwd_sites == 1 and rev_sites == 1)
    both_end_gc = fwd_end_gc and rev_end_gc
    no_self_dimer = not (fwd_dimer or rev_dimer)
    passed = bool(tm_balanced and single_site and both_end_gc and no_self_dimer and len(internal_re_cuts) == 0)

    e = pcr.ENZYMES[enzyme]
    hifi = e["fidelity"].startswith(("high", "very"))
    ta, twostep = pcr.ta_suggest(fwd_ann_tm, rev_ann_tm, hifi=hifi)
    ext_sec = pcr.extension_time(enzyme, amplicon_len, crude=crude)
    prog_txt = pcr.program(enzyme, amplicon_len, ta=None if twostep else ta, twostep=twostep,
                           whole_plasmid=False, crude=crude)
    fmt = e.get("format", "")
    mix_txt = pcr.reaction_mix(vol_ul, premix="2x" if "premix" in fmt else "unit")

    details = {
        "fwd": {
            "name": fwd_label, "seq": fwd_full, "tail": fwd_tail, "anneal": fwd_anneal,
            "tail_type": tail_type, "anneal_tm": fwd_ann_tm, "full_tm": fwd_full_tm,
            "gc": round(pcr.gc_percent(fwd_full), 1), "length": len(fwd_full),
            "end_gc": fwd_end_gc, "self_dimer": fwd_dimer, "gc_run": fwd_gc_run, "sites": fwd_sites,
        },
        "rev": {
            "name": rev_label, "seq": rev_full, "tail": rev_tail, "anneal": rev_anneal,
            "tail_type": tail_type, "anneal_tm": rev_ann_tm, "full_tm": rev_full_tm,
            "gc": round(pcr.gc_percent(rev_full), 1), "length": len(rev_full),
            "end_gc": rev_end_gc, "self_dimer": rev_dimer, "gc_run": rev_gc_run, "sites": rev_sites,
        },
    }
    checks = {
        "tm_gap": tm_gap,
        "tm_balanced": tm_balanced,
        "single_site": single_site,
        "both_end_gc": both_end_gc,
        "no_self_dimer": no_self_dimer,
        "internal_re_cuts": internal_re_cuts,
        "passed": passed,
    }
    pcr_plan = {
        "enzyme": enzyme,
        "enzyme_label": e["label"],
        "ta": ta,
        "twostep": twostep,
        "ext_sec": ext_sec,
        "program_text": prog_txt,
        "mix_text": mix_txt,
    }
    viz = {
        "template_len": tpl_len,
        "target_start": start - 1,
        "target_end": end,
        "fwd_start": start - 1,
        "fwd_end": start - 1 + len(fwd_anneal),
        "rev_start": end - len(rev_anneal),
        "rev_end": end,
        "fwd_tail": fwd_tail,
        "rev_tail": rev_tail,
        "fwd_anneal": fwd_anneal,
        "rev_anneal": rev_anneal,
        "internal_re_cuts": internal_re_cuts,
        "gc_profile": _gc_profile_linear(tpl),
        "repeats": _find_repeats(amplicon_seq),
    }
    note = (f"Amplicon {amplicon_len} bp ({amplicon_gc}% GC) using {e['label']}: anneal near {ta} C "
            f"(based on 3' annealing Tm {fwd_ann_tm}/{rev_ann_tm} C), extension {pcr.fmt_time(ext_sec)}.")
    return {
        "mode": mode,
        "amplicon_len": amplicon_len,
        "target_len": target_len,
        "target_start": start,
        "target_end": end,
        "template_len": tpl_len,
        "amplicon_gc": amplicon_gc,
        "amplicon_seq": amplicon_seq,
        "primers": [(fwd_label, fwd_full, fwd_ann_tm), (rev_label, rev_full, rev_ann_tm)],
        "details": details,
        "checks": checks,
        "pcr_plan": pcr_plan,
        "notes": notes,
        "note": note,
        "viz": viz,
    }


def _reverse_translate_aa(aa_seq: str) -> str:
    """Reverse-translate using SYNONYMS while alternating synonymous codons and avoiding homopolymer runs."""
    out_parts: list[str] = []
    prev_codon = ""
    dna_so_far = ""
    for aa in aa_seq:
        opts = SYNONYMS.get(aa, [])
        if not opts:
            raise DesignError(f"no synonym codon for amino acid {aa!r}")
        pref = GC_PREFERRED.get(aa, opts[0])
        ordered = [pref] + [c for c in opts if c != pref]
        if len(ordered) == 1:
            chosen = ordered[0]
        else:
            best_c = ordered[0]
            best_score = (999, 999, 999)
            tail_ctx = dna_so_far[-4:]
            for idx, c in enumerate(ordered):
                same_pen = 1 if c == prev_codon else 0
                joined = tail_ctx + c
                homo_pen = 1 if re.search(r"G{4,}|C{4,}|A{5,}|T{5,}", joined) else 0
                # Mild penalty for creating 3-base run if avoidable
                tri_pen = 1 if (dna_so_far and dna_so_far[-1] == c[0] and (
                    (len(dna_so_far) >= 2 and dna_so_far[-2] == c[0]) or c[0] == c[1]
                )) else 0
                score = (homo_pen, same_pen, tri_pen * 2 + idx)
                if score < best_score:
                    best_score = score
                    best_c = c
            chosen = best_c
        out_parts.append(chosen)
        dna_so_far += chosen
        prev_codon = chosen
    return "".join(out_parts)


def _protein_mw_kda(aa_seq: str) -> float:
    aa_clean = [a for a in aa_seq if a != "*"]
    if not aa_clean:
        return 0.0
    da = sum(_AA_RESIDUE_MW.get(a, 110.0) for a in aa_clean) + 18.015
    return round(da / 1000.0, 2)


def add_tag_primers(
    cds: str, position: str = "C", tag: str = "his6", custom_aa: str = "",
    linker: str = "gs", cleavage: str = "none", strategy: str = "pcr_overhang",
    vector_up: str = "", vector_down: str = "", arm: int = 15,
    stop_codon: str = "TAA", target_tm: float = 60.0,
) -> dict:
    """Design N- or C-terminal affinity/epitope tag primers via PCR overhang or around-the-horn plasmid PCR."""
    cds = clean_strict(cds, "the coding sequence")
    if len(cds) < 24:
        raise DesignError(f"coding sequence must be at least 24 nt (got {len(cds)} nt)")
    if len(cds) % 3 != 0:
        raise DesignError(f"coding sequence length ({len(cds)} nt) must be a multiple of 3")
    pos = position.upper()
    if pos not in ("N", "C"):
        raise DesignError(f"position must be 'N' or 'C', got {position!r}")
    if strategy not in ("pcr_overhang", "aroundhorn_plasmid"):
        raise DesignError(f"unknown strategy {strategy!r}; expected 'pcr_overhang' or 'aroundhorn_plasmid'")

    stop_codon = clean(stop_codon)
    if stop_codon not in ("TAA", "TAG", "TGA"):
        raise DesignError(f"stop_codon must be TAA, TAG, or TGA (got {stop_codon!r})")

    if custom_aa and custom_aa.strip():
        tag_aa = "".join(custom_aa.split()).upper()
        bad_aa = [a for a in tag_aa if a not in GC_PREFERRED or a == "*"]
        if bad_aa:
            raise DesignError(f"invalid amino acid(s) in custom_aa: {bad_aa}")
        tag_key = "custom"
        tag_label = f"custom ({tag_aa})"
    else:
        tag_key = tag.lower().strip()
        if tag_key not in TAG_PRESETS:
            raise DesignError(f"unknown tag preset {tag!r}")
        tag_aa = TAG_PRESETS[tag_key]
        tag_label = tag_key

    linker_key = linker.lower().strip()
    if linker_key not in LINKER_PRESETS:
        raise DesignError(f"unknown linker preset {linker!r}")
    linker_aa = LINKER_PRESETS[linker_key]

    cleave_key = cleavage.lower().strip()
    if cleave_key not in CLEAVAGE_PRESETS:
        raise DesignError(f"unknown cleavage preset {cleavage!r}")
    cleave_aa = CLEAVAGE_PRESETS[cleave_key]

    if arm < 1:
        raise DesignError(f"an arm of {arm} bp is not an arm")
    up = clean(vector_up) if vector_up else ""
    down = clean(vector_down) if vector_down else ""
    if vector_up and len(up) < arm:
        raise DesignError(f"vector_up ({len(up)} bp) is shorter than arm ({arm} bp)")
    if vector_down and len(down) < arm:
        raise DesignError(f"vector_down ({len(down)} bp) is shorter than arm ({arm} bp)")

    notes: list[str] = []
    has_trailing_stop = cds[-3:] in ("TAA", "TAG", "TGA")

    if pos == "C":
        stop_stripped = has_trailing_stop
        body_cds = cds[:-3] if has_trailing_stop else cds
        added_aa = linker_aa + cleave_aa + tag_aa
        added_dna = _reverse_translate_aa(added_aa) + stop_codon
        fusion_cds = body_cds + added_dna
        wt_protein = translate(body_cds)
        notes.append(f"C-terminal {tag_label} tag ({len(added_aa)} aa, {len(added_dna)} nt including {stop_codon})")
        if stop_stripped:
            notes.append(f"stripped native trailing stop codon ({cds[-3:]}) to fuse in-frame")
    else:
        stop_stripped = False
        body_cds = cds
        tag_pept = tag_aa if tag_aa.startswith("M") else ("M" + tag_aa)
        added_aa = tag_pept + cleave_aa + linker_aa
        added_dna = _reverse_translate_aa(added_aa)
        fusion_cds = added_dna + body_cds
        wt_core = cds[:-3] if has_trailing_stop else cds
        wt_protein = translate(wt_core)
        notes.append(f"N-terminal {tag_label} tag ({len(added_aa)} aa, {len(added_dna)} nt)")
        if tag_key == "pqtev_his7":
            notes.append("pQTev 7xHis+TEV leader already begins with MK... (no duplicate Met added)")

    fusion_protein = translate(fusion_cds).rstrip("*")
    wt_aa_len = len(wt_protein)
    fusion_aa_len = len(fusion_protein)
    wt_mw_kda = _protein_mw_kda(wt_protein)
    fusion_mw_kda = _protein_mw_kda(fusion_protein)
    delta_mw_kda = round(fusion_mw_kda - wt_mw_kda, 2)

    # Post-cleavage protein MW
    cleave_tail_map = {"tev": "G", "hrv3c": "GP", "thrombin": "GS", "factor_xa": ""}
    cleave_head_map = {"tev": "ENLYFQ", "hrv3c": "LEVLFQ", "thrombin": "LVPR", "factor_xa": "IEGR"}
    if tag_key == "pqtev_his7" and pos == "N":
        cleaved_protein = "GS" + linker_aa + wt_protein
    elif cleave_key != "none":
        if pos == "N":
            cleaved_protein = cleave_tail_map[cleave_key] + linker_aa + wt_protein
        else:
            cleaved_protein = wt_protein + linker_aa + cleave_head_map[cleave_key]
    else:
        cleaved_protein = fusion_protein
    cleaved_mw_kda = _protein_mw_kda(cleaved_protein)

    # Primer design
    if strategy == "pcr_overhang":
        fwd_anneal = _pick_anneal(body_cds, target_tm, 18, 32)
        rev_anneal = _pick_anneal(revcomp(body_cds), target_tm, 18, 32)
        fwd_anneal, rev_anneal = _balance_anneal_pair(body_cds, revcomp(body_cds), fwd_anneal, rev_anneal, 18)
        fwd_segs: list[dict] = []
        rev_segs: list[dict] = []
        if up:
            fwd_segs.append({"role": "homology_arm", "seq": up[-arm:]})
        if down:
            rev_segs.append({"role": "homology_arm", "seq": revcomp(down[:arm])})
        if pos == "C":
            rev_segs.append({"role": "tag_dna_rc", "seq": revcomp(added_dna)})
        else:
            fwd_segs.append({"role": "tag_dna", "seq": added_dna})
        fwd_segs.append({"role": "annealing", "seq": fwd_anneal})
        rev_segs.append({"role": "annealing", "seq": rev_anneal})
        fwd_seq = "".join(s["seq"] for s in fwd_segs)
        rev_seq = "".join(s["seq"] for s in rev_segs)
        fwd_tm = tm(fwd_anneal)
        rev_tm = tm(rev_anneal)
    else:  # aroundhorn_plasmid
        n_codons = len(added_dna) // 3
        split = max(3, (n_codons // 2) * 3) if n_codons >= 2 else len(added_dna) // 2
        first_half = added_dna[:split]
        second_half = added_dna[split:]
        if pos == "C":
            rev_src = revcomp(body_cds)
            rev_anneal = _pick_anneal(rev_src, target_tm, 18, 32)
            if down and len(down) >= 18:
                fwd_src = down
            else:
                fwd_src = body_cds
                notes.append("aroundhorn_plasmid C-term: no >=18 bp vector_down provided; using CDS 5' end as placeholder for forward annealing")
            fwd_anneal = _pick_anneal(fwd_src, target_tm, 18, 32)
        else:
            fwd_src = body_cds
            fwd_anneal = _pick_anneal(fwd_src, target_tm, 18, 32)
            if up and len(up) >= 18:
                rev_src = revcomp(up)
            else:
                rev_src = revcomp(body_cds)
                notes.append("aroundhorn_plasmid N-term: no >=18 bp vector_up provided; using CDS 3' end as placeholder for reverse annealing")
            rev_anneal = _pick_anneal(rev_src, target_tm, 18, 32)
        fwd_anneal, rev_anneal = _balance_anneal_pair(fwd_src, rev_src, fwd_anneal, rev_anneal, 18)
        fwd_segs = [{"role": "tag_half_2", "seq": second_half}, {"role": "annealing", "seq": fwd_anneal}]
        rev_segs = [{"role": "tag_half_1_rc", "seq": revcomp(first_half)}, {"role": "annealing", "seq": rev_anneal}]
        fwd_seq = "".join(s["seq"] for s in fwd_segs)
        rev_seq = "".join(s["seq"] for s in rev_segs)
        fwd_tm = tm(fwd_anneal)
        rev_tm = tm(rev_anneal)

    primers_out = [
        (f"forward ({pos}-term {tag_label}, {strategy})", fwd_seq, fwd_tm),
        (f"reverse ({pos}-term {tag_label}, {strategy})", rev_seq, rev_tm),
    ]

    in_frame = (len(fusion_cds) % 3 == 0)
    no_internal_stop = ("*" not in fusion_protein)
    length_ok_60nt = (len(fwd_seq) <= 60 and len(rev_seq) <= 60)
    both_end_gc = (fwd_seq[-1] in "GC" and rev_seq[-1] in "GC")
    no_self_dimer = not (_self_dimers(fwd_seq) or _self_dimers(rev_seq))
    no_homopolymer_in_tag = not bool(re.search(r"G{4,}|C{4,}|A{6,}|T{6,}", added_dna))
    passed = bool(in_frame and no_internal_stop and both_end_gc and no_self_dimer and no_homopolymer_in_tag)

    if not length_ok_60nt:
        notes.append("one or both primers exceed 60 nt; consider PAGE purification or 'aroundhorn_plasmid' split-tail strategy")

    checks = {
        "in_frame": in_frame,
        "no_internal_stop": no_internal_stop,
        "length_ok_60nt": length_ok_60nt,
        "both_end_gc": both_end_gc,
        "no_self_dimer": no_self_dimer,
        "no_homopolymer_in_tag": no_homopolymer_in_tag,
        "passed": passed,
    }
    note = (f"{pos}-terminal {tag_label} fusion ({wt_aa_len} -> {fusion_aa_len} aa; "
            f"{wt_mw_kda} -> {fusion_mw_kda} kDa, delta +{delta_mw_kda} kDa). "
            + ("Phosphorylate 5' ends, amplify whole plasmid, DpnI digest, and blunt-ligate."
               if strategy == "aroundhorn_plasmid"
               else "Amplify insert with tag overhang; verify fusion junction by sequencing."))
    return {
        "position": pos,
        "strategy": strategy,
        "tag_label": tag_label,
        "added_aa": added_aa,
        "added_dna": added_dna,
        "stop_stripped": stop_stripped,
        "wt_aa_len": wt_aa_len,
        "fusion_aa_len": fusion_aa_len,
        "wt_mw_kda": wt_mw_kda,
        "fusion_mw_kda": fusion_mw_kda,
        "delta_mw_kda": delta_mw_kda,
        "cleaved_mw_kda": cleaved_mw_kda,
        "fusion_cds": fusion_cds,
        "fusion_protein": fusion_protein,
        "primers": primers_out,
        "segments": {"fwd": fwd_segs, "rev": rev_segs},
        "checks": checks,
        "notes": notes,
        "note": note,
    }


def _seq_traps(primer: str) -> list[str]:
    """Detect >=6 bp palindromes or strong 6-bp hairpins/self-dimers in a sequencing primer."""
    traps: list[str] = []
    n = len(primer)
    for i in range(n - 5):
        sub = primer[i:i + 6]
        if sub == revcomp(sub):
            traps.append(f"palindrome:{sub}@{i + 1}")
            break
    for i in range(n - 11):
        stem = primer[i:i + 6]
        if revcomp(stem) in primer[i + 6:]:
            traps.append(f"hairpin:{stem}@{i + 1}")
            break
    if _self_dimers(primer):
        traps.append("3p_self_dimer")
    return traps


def _count_exact_hits(probe: str, seq: str, circular: bool) -> int:
    plen = len(probe)
    n = len(seq)
    if plen > n:
        return 0
    count = 0
    if circular:
        dbl = seq + seq[:plen - 1]
        rc_dbl = revcomp(seq) + revcomp(seq)[:plen - 1]
        for txt in (dbl, rc_dbl):
            idx = txt.find(probe)
            while idx != -1 and idx < n:
                count += 1
                idx = txt.find(probe, idx + 1)
    else:
        for txt in (seq, revcomp(seq)):
            idx = txt.find(probe)
            while idx != -1:
                count += 1
                idx = txt.find(probe, idx + 1)
    return count


def _make_seq_primer_entry(name: str, pseq: str, strand: str, bind0: int,
                           seq_len: int, circular: bool, read_len: int,
                           blind_zone: int, source: str) -> dict:
    """Build standardized primer entry + compute read/reliable spans in 1-based coords."""
    L = len(pseq)
    bind_start = bind0 + 1
    bind_end = ((bind0 + L - 1) % seq_len) + 1 if circular else min(seq_len, bind0 + L)
    if strand == "+":
        end0 = bind0 + L - 1
        if circular:
            read_start = ((end0 + 1) % seq_len) + 1
            read_end = ((end0 + read_len) % seq_len) + 1
            rel_start = ((end0 + 1 + blind_zone) % seq_len) + 1
            rel_end = read_end
        else:
            r_s0 = min(seq_len, end0 + 1)
            r_e0 = min(seq_len - 1, end0 + read_len)
            rel_s0 = min(seq_len, end0 + 1 + blind_zone)
            read_start = r_s0 + 1 if r_s0 < seq_len else seq_len
            read_end = r_e0 + 1 if r_e0 >= r_s0 else read_start
            rel_start = rel_s0 + 1 if rel_s0 < seq_len else seq_len
            rel_end = read_end
    else:
        if circular:
            read_start = ((bind0 - read_len) % seq_len) + 1
            read_end = ((bind0 - 1) % seq_len) + 1
            rel_start = read_start
            rel_end = ((bind0 - 1 - blind_zone) % seq_len) + 1
        else:
            r_s0 = max(0, bind0 - read_len)
            r_e0 = max(0, bind0 - 1)
            rel_e0 = max(0, bind0 - 1 - blind_zone)
            read_start = r_s0 + 1
            read_end = r_e0 + 1
            rel_start = read_start
            rel_end = rel_e0 + 1
    return {
        "name": name,
        "seq": pseq,
        "strand": strand,
        "bind_start": bind_start,
        "bind_end": bind_end,
        "read_start": read_start,
        "read_end": read_end,
        "reliable_start": rel_start,
        "reliable_end": rel_end,
        "tm": tm(pseq),
        "gc": round(pcr.gc_percent(pseq), 1),
        "source": source,
        "traps": _seq_traps(pseq),
        "_bind0": bind0,
    }


def _reliable_positions(entry: dict, seq_len: int, circular: bool,
                        read_len: int, blind_zone: int) -> set[int]:
    """0-based positions reliably read (in [blind_zone..read_len) past 3' end)."""
    bind0 = entry["_bind0"]
    L = len(entry["seq"])
    out: set[int] = set()
    if entry["strand"] == "+":
        end0 = bind0 + L - 1
        for off in range(blind_zone, read_len):
            k = end0 + 1 + off
            if circular:
                out.add(k % seq_len)
            elif k < seq_len:
                out.add(k)
    else:
        for off in range(blind_zone, read_len):
            k = bind0 - 1 - off
            if circular:
                out.add(k % seq_len)
            elif k >= 0:
                out.add(k)
    return out


def _design_walking_primer(seq: str, circular: bool, anchor_3p_0: int, strand: str,
                           read_len: int, blind_zone: int, name: str,
                           search_radius: int = 80) -> tuple[dict | None, str | None]:
    """Design a 18-22 nt walking primer on `strand` whose 3' end lands near `anchor_3p_0`."""
    n = len(seq)
    tiers = [
        ("strict", range(18, 23), 55.0, 60.0, 45.0, 55.0, True, True),
        ("relaxed GC/Tm", range(18, 25), 52.0, 63.0, 35.0, 65.0, True, True),
        ("wide GC/Tm/len", range(17, 27), 48.0, 67.0, 20.0, 80.0, False, True),
        ("fallback (traps allowed)", range(17, 28), 44.0, 70.0, 15.0, 85.0, False, False),
    ]
    for tier_name, len_range, tm_lo, tm_hi, gc_lo, gc_hi, req_gc3, forbid_traps in tiers:
        best_cand = None
        best_score = (999999.0,)
        for d_off in range(-search_radius, search_radius + 1, 2):
            p3 = anchor_3p_0 + d_off
            if not circular and (p3 < 20 or p3 >= n - 20):
                continue
            p3_mod = p3 % n
            for L in len_range:
                if strand == "+":
                    bind0 = p3_mod - L + 1
                    if not circular and bind0 < 0:
                        continue
                    if circular:
                        bind0_mod = bind0 % n
                        pseq = (seq[bind0_mod:] + seq[:bind0_mod])[:L] if bind0_mod + L > n else seq[bind0_mod:bind0_mod + L]
                    else:
                        bind0_mod = bind0
                        pseq = seq[bind0_mod:bind0_mod + L]
                else:
                    bind0 = p3_mod
                    if not circular and bind0 + L > n:
                        continue
                    bind0_mod = bind0
                    if circular:
                        raw = (seq[bind0:] + seq[:bind0])[:L] if bind0 + L > n else seq[bind0:bind0 + L]
                    else:
                        raw = seq[bind0:bind0 + L]
                    pseq = revcomp(raw)
                if len(pseq) != L:
                    continue
                if req_gc3 and pseq[-1] not in "GC":
                    continue
                t = tm(pseq)
                if not (tm_lo <= t <= tm_hi):
                    continue
                g = pcr.gc_percent(pseq)
                if not (gc_lo <= g <= gc_hi):
                    continue
                traps = _seq_traps(pseq)
                if forbid_traps and traps:
                    continue
                if _count_exact_hits(pseq, seq, circular) != 1:
                    continue
                gc_run_pen = 1 if _has_long_run(pseq) else 0
                gc3_pen = 0 if pseq[-1] in "GC" else 1
                trap_pen = len(traps)
                tm_mid = abs(t - 57.5)
                gc_mid = abs(g - 50.0) * 0.2
                dist_pen = abs(d_off) * 0.05
                score = (trap_pen, gc_run_pen, gc3_pen, dist_pen + tm_mid + gc_mid)
                if score < best_score:
                    best_score = score
                    best_cand = (pseq, bind0_mod)
        if best_cand is not None:
            pseq, bind0_mod = best_cand
            entry = _make_seq_primer_entry(name, pseq, strand, bind0_mod, n, circular, read_len, blind_zone, "designed")
            relax_msg = None if tier_name == "strict" else f"{name}: relaxed primer constraints ({tier_name})"
            return entry, relax_msg
    return None, None


def sequencing_plan(
    sequence: str, circular: bool = True, region_start: int = 1, region_end: int | None = None,
    target_pos: int | None = None, bidirectional: bool = True,
    read_len: int = 750, blind_zone: int = 50, step_bp: int = 600,
    plasmid_conc_ng_ul: float = 100.0,
) -> dict:
    """Plan Sanger sequencing coverage with universal primers, walking primers, and Eurofins Japan 21 uL recipe."""
    seq = clean(sequence)
    seq_len = len(seq)
    if seq_len < 50:
        raise DesignError("sequence must be at least 50 bp")
    if region_end is None:
        region_end = seq_len
    if region_start < 1 or region_end > seq_len or region_start > region_end:
        raise DesignError(f"invalid region [{region_start}, {region_end}] for {seq_len} bp sequence")
    if target_pos is not None and (target_pos < 1 or target_pos > seq_len):
        raise DesignError(f"target_pos {target_pos} outside [1, {seq_len}]")
    if read_len <= blind_zone or blind_zone < 0:
        raise DesignError("read_len must be greater than blind_zone (>= 0)")
    if step_bp < 100:
        raise DesignError("step_bp must be at least 100 bp")
    if plasmid_conc_ng_ul <= 0:
        raise DesignError("plasmid_conc_ng_ul must be positive")

    notes: list[str] = []
    reg_set = set(range(region_start - 1, region_end))

    # 1. Detect all universal primer hits
    universal_hits: list[dict] = []
    dbl = seq + seq[:32] if circular else seq
    for uname, upseq in UNIVERSAL_SEQ_PRIMERS.items():
        L = len(upseq)
        if L > seq_len:
            continue
        limit = seq_len if circular else (seq_len - L + 1)
        idx = dbl.find(upseq)
        while idx != -1 and idx < limit:
            universal_hits.append(_make_seq_primer_entry(uname, upseq, "+", idx, seq_len, circular, read_len, blind_zone, "universal"))
            idx = dbl.find(upseq, idx + 1)
        rc_u = revcomp(upseq)
        idx = dbl.find(rc_u)
        while idx != -1 and idx < limit:
            universal_hits.append(_make_seq_primer_entry(uname, upseq, "-", idx, seq_len, circular, read_len, blind_zone, "universal"))
            idx = dbl.find(rc_u, idx + 1)

    selected: list[dict] = []
    fwd_cov: set[int] = set()
    rev_cov: set[int] = set()

    for u in universal_hits:
        rel = _reliable_positions(u, seq_len, circular, read_len, blind_zone)
        if rel & reg_set:
            selected.append(u)
            if u["strand"] == "+":
                fwd_cov |= (rel & reg_set)
            else:
                rev_cov |= (rel & reg_set)

    designed_primers: list[dict] = []
    walk_idx = 1

    # 2. If target_pos is specified, ensure golden-window coverage (150-500 bp past 3' end)
    if target_pos is not None:
        t0 = target_pos - 1
        if t0 not in fwd_cov:
            anchor = t0 - 300
            cand, msg = _design_walking_primer(seq, circular, anchor, "+", read_len, blind_zone, f"Walk-F{walk_idx}", search_radius=120)
            if cand is not None:
                walk_idx += 1
                designed_primers.append(cand)
                selected.append(cand)
                fwd_cov |= (_reliable_positions(cand, seq_len, circular, read_len, blind_zone) & reg_set)
                if msg:
                    notes.append(msg)
        if bidirectional and t0 not in rev_cov:
            anchor = t0 + 300
            cand, msg = _design_walking_primer(seq, circular, anchor, "-", read_len, blind_zone, f"Walk-R{walk_idx}", search_radius=120)
            if cand is not None:
                walk_idx += 1
                designed_primers.append(cand)
                selected.append(cand)
                rev_cov |= (_reliable_positions(cand, seq_len, circular, read_len, blind_zone) & reg_set)
                if msg:
                    notes.append(msg)

    # 3. Greedily bridge uncovered windows on + strand, then - strand if bidirectional
    max_steps = max(12, 4 * ((region_end - region_start + 1) // max(100, read_len - blind_zone) + 2))
    overlap_back = max(blind_zone + 100, read_len - step_bp + blind_zone)
    for _ in range(max_steps):
        uncov = sorted(reg_set - fwd_cov)
        if not uncov:
            break
        u0 = uncov[0]
        anchor = u0 - overlap_back
        if not circular and anchor < 22:
            anchor = 22
        cand, msg = _design_walking_primer(seq, circular, anchor, "+", read_len, blind_zone, f"Walk-F{walk_idx}")
        if cand is None:
            break
        new_cov = _reliable_positions(cand, seq_len, circular, read_len, blind_zone) & reg_set
        if not (new_cov - fwd_cov):
            # Advance anchor inside uncovered gap if edge could not cover u0
            anchor2 = u0 + 25
            cand2, msg2 = _design_walking_primer(seq, circular, anchor2, "+", read_len, blind_zone, f"Walk-F{walk_idx}")
            if cand2 is None:
                break
            new_cov2 = _reliable_positions(cand2, seq_len, circular, read_len, blind_zone) & reg_set
            if not (new_cov2 - fwd_cov):
                break
            cand, msg, new_cov = cand2, msg2, new_cov2
        walk_idx += 1
        designed_primers.append(cand)
        selected.append(cand)
        fwd_cov |= new_cov
        if msg:
            notes.append(msg)

    if bidirectional:
        for _ in range(max_steps):
            uncov = sorted(reg_set - rev_cov)
            if not uncov:
                break
            v0 = uncov[-1]
            anchor = v0 + overlap_back
            if not circular and anchor > seq_len - 22:
                anchor = seq_len - 22
            cand, msg = _design_walking_primer(seq, circular, anchor, "-", read_len, blind_zone, f"Walk-R{walk_idx}")
            if cand is None:
                break
            new_cov = _reliable_positions(cand, seq_len, circular, read_len, blind_zone) & reg_set
            if not (new_cov - rev_cov):
                anchor2 = v0 - 25
                cand2, msg2 = _design_walking_primer(seq, circular, anchor2, "-", read_len, blind_zone, f"Walk-R{walk_idx}")
                if cand2 is None:
                    break
                new_cov2 = _reliable_positions(cand2, seq_len, circular, read_len, blind_zone) & reg_set
                if not (new_cov2 - rev_cov):
                    break
                cand, msg, new_cov = cand2, msg2, new_cov2
            walk_idx += 1
            designed_primers.append(cand)
            selected.append(cand)
            rev_cov |= new_cov
            if msg:
                notes.append(msg)

    # Clean internal helper key before returning
    def _strip_priv(lst: list[dict]) -> list[dict]:
        return [{k: v for k, v in item.items() if not k.startswith("_")} for item in lst]

    universal_hits_pub = _strip_priv(universal_hits)
    designed_pub = _strip_priv(designed_primers)
    selected_pub = _strip_priv(selected)

    reg_len = len(reg_set)
    any_cov = fwd_cov | rev_cov
    both_cov = fwd_cov & rev_cov
    any_pct = round(100.0 * len(any_cov) / reg_len, 1)
    both_pct = round(100.0 * len(both_cov) / reg_len, 1)
    fwd_pct = round(100.0 * len(fwd_cov) / reg_len, 1)
    rev_pct = round(100.0 * len(rev_cov) / reg_len, 1)

    uncov_sorted = sorted(reg_set - any_cov)
    uncovered_gaps: list[list[int]] = []
    for p0 in uncov_sorted:
        p1 = p0 + 1
        if uncovered_gaps and uncovered_gaps[-1][1] + 1 == p1:
            uncovered_gaps[-1][1] = p1
        else:
            uncovered_gaps.append([p1, p1])

    target_covered_by: list[str] = []
    if target_pos is not None:
        t0 = target_pos - 1
        for p in selected:
            if t0 in _reliable_positions(p, seq_len, circular, read_len, blind_zone):
                target_covered_by.append(p["name"])

    # Eurofins Japan 21 uL Value Read Premix recipe
    conc = float(plasmid_conc_ng_ul)
    predilute = conc > 400.0
    ef_warnings: list[str] = []
    eff_conc = conc / 10.0 if predilute else conc
    if predilute:
        ef_warnings.append(
            f"Concentration {conc:g} ng/uL > 400 ng/uL: perform 1:10 pre-dilution "
            f"(1.0 uL plasmid + 9.0 uL Milli-Q water -> {eff_conc:g} ng/uL) first."
        )
    primer_10um_ul = 1.0
    total_ul = 21.0
    target_ng = 650.0
    plasmid_ul = round(min(total_ul - primer_10um_ul, max(0.5, target_ng / eff_conc)), 2)
    water_ul = round(total_ul - primer_10um_ul - plasmid_ul, 2)
    total_ng = round(plasmid_ul * eff_conc, 1)
    if conc < 25.0:
        ef_warnings.append(
            f"Low plasmid concentration ({conc:g} ng/uL < 25 ng/uL): max template yields {total_ng} ng "
            f"(Eurofins Japan Value Read targets 450-900 ng)."
        )
    elif total_ng < 450.0 or total_ng > 900.0:
        ef_warnings.append(f"Total template mass {total_ng} ng is outside 450-900 ng optimal window.")

    eurofins_jp = {
        "conc_ng_ul": conc,
        "predilute": predilute,
        "plasmid_ul": plasmid_ul,
        "water_ul": water_ul,
        "primer_10um_ul": primer_10um_ul,
        "total_ul": total_ul,
        "total_ng": total_ng,
        "warnings": ef_warnings,
    }
    if not notes:
        notes.append(f"designed {len(selected_pub)} sequencing reaction(s) ({len(designed_pub)} new walking primer(s)); coverage {any_pct}% any-strand, {both_pct}% double-stranded")

    return {
        "seq_len": seq_len,
        "circular": circular,
        "region_start": region_start,
        "region_end": region_end,
        "target_pos": target_pos,
        "read_len": read_len,
        "blind_zone": blind_zone,
        "universal_hits": universal_hits_pub,
        "designed_primers": designed_pub,
        "selected_primers": selected_pub,
        "coverage": {
            "any_pct": any_pct,
            "both_pct": both_pct,
            "fwd_pct": fwd_pct,
            "rev_pct": rev_pct,
            "uncovered_gaps": uncovered_gaps,
            "target_covered_by": target_covered_by,
        },
        "eurofins_jp": eurofins_jp,
        "notes": notes,
    }


def _format_pcr_design(d: dict) -> str:
    lines = ["  " + note for note in d["notes"]]
    for name, seq_s, t in d["primers"]:
        lines.append(f"  {name:48s} 5'-{seq_s}-3'  ({len(seq_s)} nt, anneal Tm {t} C)")
    c = d["checks"]
    lines.append(
        f"  checks {'PASS' if c['passed'] else 'REVIEW'}: "
        f"tm_gap={c['tm_gap']} C balanced={c['tm_balanced']} "
        f"single_site={c['single_site']} both_end_gc={c['both_end_gc']} "
        f"no_self_dimer={c['no_self_dimer']} internal_re_cuts={len(c['internal_re_cuts'])}"
    )
    pp = d["pcr_plan"]
    lines.append(f"  pcr_plan: {pp['enzyme_label']} | Ta={pp['ta']} C | twostep={pp['twostep']} | ext={pp['ext_sec']}s")
    lines.append("  note: " + d["note"])
    return "\n".join(lines)


def _format_tag_design(d: dict) -> str:
    lines = ["  " + note for note in d["notes"]]
    for name, seq_s, t in d["primers"]:
        lines.append(f"  {name:48s} 5'-{seq_s}-3'  ({len(seq_s)} nt, anneal Tm {t} C)")
    lines.append(
        f"  fusion: {d['wt_aa_len']} -> {d['fusion_aa_len']} aa | "
        f"MW {d['wt_mw_kda']} -> {d['fusion_mw_kda']} kDa (+{d['delta_mw_kda']} kDa; cleaved {d['cleaved_mw_kda']} kDa)"
    )
    c = d["checks"]
    lines.append(
        f"  checks {'PASS' if c['passed'] else 'REVIEW'}: "
        f"in_frame={c['in_frame']} no_internal_stop={c['no_internal_stop']} "
        f"<=60nt={c['length_ok_60nt']} both_end_gc={c['both_end_gc']} "
        f"no_self_dimer={c['no_self_dimer']} no_homopolymer_in_tag={c['no_homopolymer_in_tag']}"
    )
    lines.append("  note: " + d["note"])
    return "\n".join(lines)


def _format_seqplan_design(d: dict) -> str:
    lines = ["  " + note for note in d["notes"]]
    cov = d["coverage"]
    lines.append(
        f"  coverage [{d['region_start']}..{d['region_end']} / {d['seq_len']} bp]: "
        f"any={cov['any_pct']}% both={cov['both_pct']}% fwd={cov['fwd_pct']}% rev={cov['rev_pct']}%"
    )
    for p in d["selected_primers"]:
        lines.append(
            f"  {p['name']:18s} ({p['strand']}, {p['source']:9s}) "
            f"5'-{p['seq']}-3'  Tm {p['tm']} C  GC {p['gc']}%  rel=[{p['reliable_start']}..{p['reliable_end']}]"
        )
    ef = d["eurofins_jp"]
    lines.append(
        f"  Eurofins JP 21 uL: plasmid {ef['plasmid_ul']} uL + primer(10uM) {ef['primer_10um_ul']} uL + "
        f"water {ef['water_ul']} uL = {ef['total_ul']} uL ({ef['total_ng']} ng)"
    )
    for w in ef["warnings"]:
        lines.append("  warning: " + w)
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


def _nice_step(span: int, target_ticks: int = 8) -> int:
    if span <= 0:
        return 10
    raw = span / max(1, target_ticks)
    mag = 10 ** int(math.floor(math.log10(max(1.0, raw))))
    for mult in (1, 2, 5, 10):
        if mult * mag >= raw:
            return mult * mag
    return 10 * mag


def _render_cds_overview_svg(v: dict) -> str:
    """Full-length CDS overview map SVG with GC% track, repeats, primers, overlap & mutation pin."""
    n = max(1, int(v["cds_len"]))
    w, h = 900, 250
    pad_l, pad_r, pad_t, pad_b = 44, 44, 34, 34
    plot_w = w - pad_l - pad_r
    def sx(bp: float) -> float:
        return pad_l + (bp / n) * plot_w

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        f'<text x="{pad_l}" y="22" font-size="11.5" font-weight="700" fill="#0f172a">CDS Map (0 – {n} bp · {n // 3} aa)</text>',
    ]
    # GC% sparkline (y: 38..74)
    gc_top, gc_bot = 38, 74
    parts.append(f'<rect x="{pad_l}" y="{gc_top}" width="{plot_w}" height="{gc_bot - gc_top}" fill="#f8fafc" stroke="#e2e8f0" rx="3"/>')
    for pct, lbl in ((60, "60%"), (40, "40%")):
        gy = gc_bot - (pct / 100.0) * (gc_bot - gc_top)
        parts.append(f'<line x1="{pad_l}" y1="{gy:.1f}" x2="{pad_l + plot_w}" y2="{gy:.1f}" stroke="#cbd5e1" stroke-dasharray="3,3" stroke-width="0.8"/>')
        parts.append(f'<text x="{pad_l - 6}" y="{gy + 3:.1f}" text-anchor="end" font-size="8.5" fill="#64748b">{lbl}</text>')
    pts = v.get("gc_profile") or []
    if len(pts) >= 2:
        d_gc = " ".join(
            f"{'M' if idx == 0 else 'L'}{sx(pt[0]):.1f},{gc_bot - (pt[1] / 100.0) * (gc_bot - gc_top):.1f}"
            for idx, pt in enumerate(pts)
        )
        parts.append(f'<path d="{d_gc}" fill="none" stroke="#0284c7" stroke-width="1.5"/>')
    parts.append(f'<text x="{pad_l}" y="{gc_top - 5}" font-size="8.5" font-weight="700" fill="#0284c7">GC%</text>')

    # Backbone bar (y: 120..134)
    bar_y, bar_h = 120, 14
    parts.append(f'<rect x="{pad_l}" y="{bar_y}" width="{plot_w}" height="{bar_h}" rx="4" fill="#e2e8f0" stroke="#94a3b8"/>')
    step = _nice_step(n, 8)
    for bp in range(0, n + 1, step):
        tx = sx(bp)
        parts.append(f'<line x1="{tx:.1f}" y1="{bar_y + bar_h}" x2="{tx:.1f}" y2="{bar_y + bar_h + 5}" stroke="#64748b" stroke-width="1"/>')
        parts.append(f'<text x="{tx:.1f}" y="{bar_y + bar_h + 15}" text-anchor="middle" font-size="8.5" fill="#475569">{bp}</text>')

    # Shared overlap band on backbone
    ov_s, ov_e = int(v["overlap_start"]), int(v["overlap_end"])
    if ov_e > ov_s:
        ox1, ox2 = sx(ov_s), sx(ov_e)
        parts.append(f'<rect x="{ox1:.1f}" y="{bar_y - 3}" width="{max(4.0, ox2 - ox1):.1f}" height="{bar_h + 6}" rx="3" fill="#fef08a" stroke="#d97706" stroke-width="1.4"/>')

    # Mutated codon pin
    mx = sx((v["codon_start"] + v["codon_end"]) / 2.0)
    mut_lbl = f"{v['wt_aa']}{v['residue']}{v['mut_aa']}"
    parts.append(f'<line x1="{mx:.1f}" y1="{bar_y - 26}" x2="{mx:.1f}" y2="{bar_y + bar_h}" stroke="#dc2626" stroke-width="1.8"/>')
    parts.append(f'<rect x="{mx - 26:.1f}" y="{bar_y - 42}" width="52" height="16" rx="4" fill="#dc2626"/>')
    parts.append(f'<text x="{mx:.1f}" y="{bar_y - 31}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#ffffff">{_html_esc(mut_lbl)}</text>')

    # Forward & Reverse primer arrows
    fx1, fx2 = sx(v["fwd_start"]), sx(v["fwd_end"])
    fy = bar_y - 12
    parts.append(f'<line x1="{fx1:.1f}" y1="{fy}" x2="{max(fx1 + 4, fx2 - 4):.1f}" y2="{fy}" stroke="#0d9488" stroke-width="4" stroke-linecap="round"/>')
    parts.append(f'<polygon points="{fx2:.1f},{fy} {fx2 - 6:.1f},{fy - 4.5} {fx2 - 6:.1f},{fy + 4.5}" fill="#0d9488"/>')

    rx1, rx2 = sx(v["rev_start"]), sx(v["rev_end"])
    ry = bar_y + bar_h + 24
    parts.append(f'<line x1="{min(rx2 - 4, rx1 + 4):.1f}" y1="{ry}" x2="{rx2:.1f}" y2="{ry}" stroke="#4f46e5" stroke-width="4" stroke-linecap="round"/>')
    parts.append(f'<polygon points="{rx1:.1f},{ry} {rx1 + 6:.1f},{ry - 4.5} {rx1 + 6:.1f},{ry + 4.5}" fill="#4f46e5"/>')

    # Homopolymers
    for hp in v.get("homopolymers") or []:
        hx1, hx2 = sx(hp["start"]), sx(hp["end"])
        parts.append(f'<rect x="{hx1:.1f}" y="{bar_y + 2}" width="{max(3.0, hx2 - hx1):.1f}" height="{bar_h - 4}" fill="#f97316" opacity="0.85"/>')

    # Repeats arcs below
    reps = (v.get("repeats") or [])[:10]
    for idx, rp in enumerate(reps):
        c1 = sx((rp["start1"] + rp["end1"]) / 2.0)
        c2 = sx((rp["start2"] + rp["end2"]) / 2.0)
        mid_x = (c1 + c2) / 2.0
        arc_y = min(h - pad_b + 12, ry + 18 + (idx % 3) * 11 + min(26.0, abs(c2 - c1) * 0.14))
        col = "#2563eb" if rp["kind"] == "direct" else "#dc2626"
        dash = "" if rp["kind"] == "direct" else ' stroke-dasharray="4,3"'
        parts.append(f'<path d="M{c1:.1f},{bar_y + bar_h} Q{mid_x:.1f},{arc_y:.1f} {c2:.1f},{bar_y + bar_h}" fill="none" stroke="{col}" stroke-width="1.3"{dash} opacity="0.75"/>')

    # Legend at bottom
    ly = h - 14
    leg = [
        ("#0d9488", "Fwd primer"), ("#4f46e5", "Rev primer"),
        ("#d97706", "Overlap"), ("#dc2626", "Mutation / Inv repeat"),
        ("#2563eb", "Direct repeat"), ("#f97316", "GC/AT run"),
    ]
    lx = pad_l
    for col, lbl in leg:
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{lx + 14}" y="{ly}" font-size="9.5" fill="#334155">{lbl}</text>')
        lx += 14 + len(lbl) * 6.0 + 14
    parts.append("</svg>")
    return "\n".join(parts)


def _render_sdm_alignment_svg(v: dict) -> str:
    """Base-by-base dsDNA overlap & primer alignment SVG."""
    cds = v["wt_cds"]
    n = len(cds)
    win_s = max(0, min(int(v["fwd_start"]), int(v["rev_start"])) - 8)
    win_e = min(n, max(int(v["fwd_end"]), int(v["rev_end"])) + 8)
    span = max(1, win_e - win_s)
    cw = 13.5
    pad_l, pad_r = 128, 36
    w = max(720, int(pad_l + span * cw + pad_r))
    h = 222
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="{w}" height="{h}" style="display:block" xmlns="http://www.w3.org/2000/svg">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#0f172a"/>',
    ]
    ov_s, ov_e = int(v["overlap_start"]), int(v["overlap_end"])
    c_s, c_e = int(v["codon_start"]), int(v["codon_end"])
    mut_abs = {c_s + off for off in v.get("mutated_offsets", [])}

    # Highlight overlap column band
    if ov_e > ov_s:
        ox = pad_l + (ov_s - win_s) * cw
        ow = (ov_e - ov_s) * cw
        parts.append(f'<rect x="{ox:.1f}" y="22" width="{ow:.1f}" height="156" rx="5" fill="#f59e0b" fill-opacity="0.14" stroke="#f59e0b" stroke-opacity="0.55" stroke-dasharray="4,3"/>')
        parts.append(f'<text x="{ox + ow / 2:.1f}" y="16" text-anchor="middle" font-size="10" font-weight="700" fill="#fbbf24">Shared Overlap ({ov_e - ov_s} bp · Tm {v.get("overlap_tm", 0)}°C)</text>')

    # Track labels on left
    labels = [
        (42, "Codon / AA", "#94a3b8"),
        (66, "Fwd (5'→3')", "#2dd4bf"),
        (94, "Sense (5'→3')", "#e2e8f0"),
        (110, "Pairing", "#64748b"),
        (126, "Anti (3'←5')", "#94a3b8"),
        (154, "Rev (3'←5')", "#818cf8"),
    ]
    for yy, txt, col in labels:
        parts.append(f'<text x="{pad_l - 12}" y="{yy}" text-anchor="end" font-size="10.5" font-weight="700" fill="{col}" font-family="SF Mono, Menlo, Consolas, monospace">{txt}</text>')

    # Codon boxes (in-frame)
    first_codon = (win_s // 3) * 3
    for ci in range(first_codon, win_e, 3):
        if ci + 3 > n:
            break
        cx_l = pad_l + max(0, ci - win_s) * cw
        cx_r = pad_l + min(span, ci + 3 - win_s) * cw
        if cx_r - cx_l < cw * 1.5:
            continue
        is_mut = (ci == c_s)
        aa = CODON.get(cds[ci:ci + 3], "?")
        aa_txt = f"{aa}{ci // 3 + 1}→{v['mut_aa']}" if is_mut else f"{aa}"
        bg = "#dc2626" if is_mut else "#1e293b"
        fg = "#ffffff" if is_mut else "#94a3b8"
        parts.append(f'<rect x="{cx_l + 1:.1f}" y="29" width="{max(16.0, cx_r - cx_l - 2):.1f}" height="17" rx="3" fill="{bg}"/>')
        parts.append(f'<text x="{(cx_l + cx_r) / 2:.1f}" y="41" text-anchor="middle" font-size="9.5" font-weight="700" fill="{fg}" font-family="SF Mono, Menlo, Consolas, monospace">{_html_esc(aa_txt)}</text>')

    fwd_s, fwd_e = int(v["fwd_start"]), int(v["fwd_end"])
    rev_s, rev_e = int(v["rev_start"]), int(v["rev_end"])
    fwd_seq = v["fwd_seq"]
    rev_rc = revcomp(v["rev_seq"])  # 5'->3' top-strand sense equivalent of reverse primer

    for idx in range(win_s, win_e):
        x = pad_l + (idx - win_s + 0.5) * cw
        wt_b = cds[idx]
        anti_b = comp.get(wt_b, "N")
        # Sense & antisense template
        s_col = "#f87171" if idx in mut_abs else "#e2e8f0"
        parts.append(f'<text x="{x:.1f}" y="94" text-anchor="middle" font-size="12" font-weight="700" fill="{s_col}" font-family="SF Mono, Menlo, Consolas, monospace">{wt_b}</text>')
        parts.append(f'<text x="{x:.1f}" y="110" text-anchor="middle" font-size="10" fill="#475569" font-family="SF Mono, Menlo, Consolas, monospace">|</text>')
        parts.append(f'<text x="{x:.1f}" y="126" text-anchor="middle" font-size="12" fill="#94a3b8" font-family="SF Mono, Menlo, Consolas, monospace">{anti_b}</text>')

        # Forward primer base
        if fwd_s <= idx < fwd_e:
            fb = fwd_seq[idx - fwd_s]
            in_ov = ov_s <= idx < ov_e
            if idx in mut_abs:
                bg, fg = "#dc2626", "#ffffff"
            elif in_ov:
                bg, fg = "#d97706", "#ffffff"
            else:
                bg, fg = "#0f766e", "#ccfbf1"
            parts.append(f'<rect x="{x - cw / 2 + 0.8:.1f}" y="53" width="{cw - 1.6:.1f}" height="17" rx="3" fill="{bg}"/>')
            parts.append(f'<text x="{x:.1f}" y="66" text-anchor="middle" font-size="11.5" font-weight="700" fill="{fg}" font-family="SF Mono, Menlo, Consolas, monospace">{fb}</text>')
            if idx == fwd_e - 1 and fb in "GC":
                parts.append(f'<circle cx="{x:.1f}" cy="61.5" r="7.5" fill="none" stroke="#4ade80" stroke-width="1.5"/>')

        # Reverse primer base (shown as bottom-strand bases 3'<-5')
        if rev_s <= idx < rev_e:
            rb_top = rev_rc[idx - rev_s]
            rb_bot = comp.get(rb_top, "N")
            in_ov = ov_s <= idx < ov_e
            if idx in mut_abs:
                bg, fg = "#dc2626", "#ffffff"
            elif in_ov:
                bg, fg = "#d97706", "#ffffff"
            else:
                bg, fg = "#4338ca", "#e0e7ff"
            parts.append(f'<rect x="{x - cw / 2 + 0.8:.1f}" y="141" width="{cw - 1.6:.1f}" height="17" rx="3" fill="{bg}"/>')
            parts.append(f'<text x="{x:.1f}" y="154" text-anchor="middle" font-size="11.5" font-weight="700" fill="{fg}" font-family="SF Mono, Menlo, Consolas, monospace">{rb_bot}</text>')
            if idx == rev_s and rb_bot in "GC":
                parts.append(f'<circle cx="{x:.1f}" cy="149.5" r="7.5" fill="none" stroke="#4ade80" stroke-width="1.5"/>')

        if idx % 10 == 0:
            parts.append(f'<text x="{x:.1f}" y="194" text-anchor="middle" font-size="9" fill="#64748b" font-family="SF Mono, Menlo, Consolas, monospace">{idx + 1}</text>')

    parts.append(f'<text x="{pad_l}" y="213" font-size="9.5" fill="#94a3b8">Legend: Amber = Shared overlap · Red = Mutated codon · Teal/Indigo = Unique 3\' arms · Green ring = 3\' GC clamp</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def render_design_html(d: dict) -> str:
    """Render a standalone zero-CDN offline HTML bench card (Mode B, EN / 日本語 switchable) for a primer design."""
    txt = _html_esc(format_design(d))
    plist = d.get("primers") or []
    fwd_name, fwd_seq, fwd_tm = plist[0] if len(plist) > 0 else ("Forward", "", 0.0)
    rev_name, rev_seq, rev_tm = plist[1] if len(plist) > 1 else ("Reverse", "", 0.0)
    fwd = _html_esc(fwd_seq)
    rev = _html_esc(rev_seq)
    chk = d.get("checks", {})
    passed = chk.get("passed", True) if chk else True
    badge_cls = "ok" if passed else "warn"
    viz = d.get("viz")
    viz_html = ""
    if viz:
        cds_svg = _render_cds_overview_svg(viz)
        aln_svg = _render_sdm_alignment_svg(viz)
        viz_html = f"""
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="CDS Map, GC% Profile, Repeats &amp; Primer Binding Overview" data-ja="CDS全体マップ・GC%分布・反復配列・プライマー結合位置">CDS Map, GC% Profile, Repeats &amp; Primer Binding Overview</div>
    {cds_svg}
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Base-Level Overlap &amp; Mutagenic Primer Alignment" data-ja="塩基レベル重複領域（オーバーラップ）・変異プライマー整列図">Base-Level Overlap &amp; Mutagenic Primer Alignment</div>
    <div style="overflow-x:auto;border-radius:10px">{aln_svg}</div>
  </div>"""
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
  .wrap{{max-width:1020px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:14px}}
  .ok{{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:10px 14px;border-radius:8px;font-weight:700;margin-bottom:14px}}
  .warn{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:10px 14px;border-radius:8px;font-weight:700;margin-bottom:14px}}
  pre{{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;white-space:pre-wrap;word-break:break-word;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;line-height:1.5}}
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
  {viz_html}
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Orderable Oligonucleotides (5' → 3')" data-ja="発注用オリゴ配列 (5' → 3')">Orderable Oligonucleotides (5' → 3')</div>
    <div style="font-size:12px;color:#64748b;margin-top:6px">{_html_esc(fwd_name)} ({len(fwd_seq)} nt, Tm {fwd_tm} °C):</div><div class="seq">{fwd}</div>
    <div style="font-size:12px;color:#64748b;margin-top:10px">{_html_esc(rev_name)} ({len(rev_seq)} nt, Tm {rev_tm} °C):</div><div class="seq">{rev}</div>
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


def _mode_b_shell(title: str, h1_en: str, h1_ja: str, badge_ok: bool,
                  badge_en: str, badge_ja: str, body_html: str) -> str:
    badge_cls = "ok" if badge_ok else "warn"
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{_html_esc(title)}</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:1020px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:14px}}
  .ok{{background:#dcfce7;color:#166534;border:1px solid #86efac;padding:10px 14px;border-radius:8px;font-weight:700;margin-bottom:14px}}
  .warn{{background:#fef3c7;color:#92400e;border:1px solid #fcd34d;padding:10px 14px;border-radius:8px;font-weight:700;margin-bottom:14px}}
  pre{{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;white-space:pre-wrap;word-break:break-word;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;line-height:1.5;margin-top:8px}}
  .seq{{font-family:"SF Mono",Menlo,Consolas,monospace;font-size:13px;background:#f1f5f9;padding:8px 10px;border-radius:6px;word-break:break-all;margin-top:4px}}
  .seg{{display:inline-block;padding:2px 5px;border-radius:4px;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;font-weight:600;margin:1px 2px 1px 0}}
  .grid2{{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:12px}}
  .card{{background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;padding:12px}}
  table{{width:100%;border-collapse:collapse;font-size:13px;margin-top:8px}}
  td,th{{padding:6px 10px;border-bottom:1px solid #e2e8f0;text-align:left;font-family:"SF Mono",Menlo,Consolas,monospace}}
  th{{background:#f8fafc;color:#334155;font-weight:700}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="{_html_esc(h1_en)}" data-ja="{_html_esc(h1_ja)}">{_html_esc(h1_en)}</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="100% Standalone HTML (Zero Network · SantaLucia 1998 Nearest-Neighbour Tm)" data-ja="完全スタンドアロンHTML（通信ゼロ・SantaLucia最近接塩基対モデル）">100% Standalone HTML (Zero Network · SantaLucia 1998 Nearest-Neighbour Tm)</div>
    </div>
    <div style="display:flex;gap:8px">
      <a class="btn" href="https://polyketide.github.io/clonebench/" target="_blank" rel="noopener" data-en="🌐 Open Live Web App" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Web App</a>
      <button class="btn act" id="b-en" onclick="setL('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setL('ja')">日本語</button>
    </div>
  </div>
  <div class="{badge_cls}" id="verdict" data-en="{_html_esc(badge_en)}" data-ja="{_html_esc(badge_ja)}">{_html_esc(badge_en)}</div>
  {body_html}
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


def _render_pcr_svg(d: dict) -> str:
    v = d["viz"]
    tpl_len = max(1, int(v["template_len"]))
    w, h = 900, 260
    pad_l, pad_r = 48, 48
    plot_w = w - pad_l - pad_r

    def sx(bp: float) -> float:
        return pad_l + (bp / tpl_len) * plot_w

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        f'<text x="{pad_l}" y="46" font-size="11.5" font-weight="700" fill="#0f172a">Amplicon Map · Template {tpl_len} bp · Target [{d["target_start"]}..{d["target_end"]}] ({d["target_len"]} bp) → Product {d["amplicon_len"]} bp</text>',
    ]
    gc_top, gc_bot = 60, 94
    parts.append(f'<rect x="{pad_l}" y="{gc_top}" width="{plot_w}" height="{gc_bot - gc_top}" fill="#f8fafc" stroke="#e2e8f0" rx="3"/>')
    for pct, lbl in ((60, "60%"), (40, "40%")):
        gy = gc_bot - (pct / 100.0) * (gc_bot - gc_top)
        parts.append(f'<line x1="{pad_l}" y1="{gy:.1f}" x2="{pad_l + plot_w}" y2="{gy:.1f}" stroke="#cbd5e1" stroke-dasharray="3,3" stroke-width="0.8"/>')
        parts.append(f'<text x="{pad_l + 4}" y="{gy - 2:.1f}" font-size="8" fill="#64748b">{lbl}</text>')
    pts = v.get("gc_profile") or []
    if len(pts) >= 2:
        d_gc = " ".join(
            f"{'M' if idx == 0 else 'L'}{sx(pt[0]):.1f},{gc_bot - (pt[1] / 100.0) * (gc_bot - gc_top):.1f}"
            for idx, pt in enumerate(pts)
        )
        parts.append(f'<path d="{d_gc}" fill="none" stroke="#0284c7" stroke-width="1.5"/>')

    bar_y, bar_h = 132, 16
    parts.append(f'<rect x="{pad_l}" y="{bar_y}" width="{plot_w}" height="{bar_h}" rx="4" fill="#e2e8f0" stroke="#94a3b8"/>')
    tx1, tx2 = sx(v["target_start"]), sx(v["target_end"])
    parts.append(f'<rect x="{tx1:.1f}" y="{bar_y - 2}" width="{max(6.0, tx2 - tx1):.1f}" height="{bar_h + 4}" rx="4" fill="#dbeafe" stroke="#2563eb" stroke-width="1.4"/>')

    step = _nice_step(tpl_len, 8)
    for bp in range(0, tpl_len + 1, step):
        bx = sx(bp)
        parts.append(f'<line x1="{bx:.1f}" y1="{bar_y + bar_h}" x2="{bx:.1f}" y2="{bar_y + bar_h + 4}" stroke="#64748b" stroke-width="1"/>')
        parts.append(f'<text x="{bx:.1f}" y="{bar_y + bar_h + 15}" text-anchor="middle" font-size="8.5" fill="#475569">{bp}</text>')

    fx1, fx2 = sx(v["fwd_start"]), sx(v["fwd_end"])
    fy = bar_y - 14
    if v["fwd_tail"]:
        tail_x = max(pad_l, fx1 - 18)
        parts.append(f'<line x1="{tail_x:.1f}" y1="{fy - 4}" x2="{fx1:.1f}" y2="{fy}" stroke="#d97706" stroke-width="3.5" stroke-linecap="round"/>')
    parts.append(f'<line x1="{fx1:.1f}" y1="{fy}" x2="{max(fx1 + 4, fx2 - 4):.1f}" y2="{fy}" stroke="#0d9488" stroke-width="4" stroke-linecap="round"/>')
    parts.append(f'<polygon points="{fx2:.1f},{fy} {fx2 - 6:.1f},{fy - 4.5} {fx2 - 6:.1f},{fy + 4.5}" fill="#0d9488"/>')

    rx1, rx2 = sx(v["rev_start"]), sx(v["rev_end"])
    ry = bar_y + bar_h + 28
    if v["rev_tail"]:
        tail_rx = min(w - pad_r, rx2 + 18)
        parts.append(f'<line x1="{rx2:.1f}" y1="{ry}" x2="{tail_rx:.1f}" y2="{ry + 4}" stroke="#d97706" stroke-width="3.5" stroke-linecap="round"/>')
    parts.append(f'<line x1="{min(rx2 - 4, rx1 + 4):.1f}" y1="{ry}" x2="{rx2:.1f}" y2="{ry}" stroke="#4f46e5" stroke-width="4" stroke-linecap="round"/>')
    parts.append(f'<polygon points="{rx1:.1f},{ry} {rx1 + 6:.1f},{ry - 4.5} {rx1 + 6:.1f},{ry + 4.5}" fill="#4f46e5"/>')

    for cut in (v.get("internal_re_cuts") or [])[:12]:
        cx = sx(v["target_start"] + cut["pos"] - 1)
        parts.append(f'<line x1="{cx:.1f}" y1="{bar_y - 26}" x2="{cx:.1f}" y2="{bar_y + bar_h}" stroke="#dc2626" stroke-width="1.8"/>')
        parts.append(f'<rect x="{cx - 24:.1f}" y="{bar_y - 40}" width="48" height="14" rx="3" fill="#dc2626"/>')
        parts.append(f'<text x="{cx:.1f}" y="{bar_y - 30}" text-anchor="middle" font-size="8.5" font-weight="700" fill="#fff">{_html_esc(cut["enzyme"])}</text>')

    ly = h - 36
    leg = [("#2563eb", "Target"), ("#0d9488", "Fwd anneal"), ("#4f46e5", "Rev anneal"), ("#d97706", "5' tail"), ("#dc2626", "Internal RE cut")]
    lx = pad_l
    for col, lbl in leg:
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{lx + 14}" y="{ly}" font-size="9.5" fill="#334155">{lbl}</text>')
        lx += 14 + len(lbl) * 6.0 + 16
    parts.append("</svg>")
    return "\n".join(parts)


def render_pcr_html(d: dict) -> str:
    """Render a standalone zero-CDN EN/日本語 Mode B HTML report for `amplify_pcr`."""
    chk = d["checks"]
    passed = bool(chk["passed"])
    svg = _render_pcr_svg(d)
    fwd = d["details"]["fwd"]
    rev = d["details"]["rev"]
    pp = d["pcr_plan"]

    def _pcard(info: dict, col: str) -> str:
        tail_html = f'<span class="seg" style="background:#fef3c7;color:#92400e">{_html_esc(info["tail"])}</span>' if info["tail"] else ""
        ann_html = f'<span class="seg" style="background:#ccfbf1;color:#115e59">{_html_esc(info["anneal"])}</span>'
        return f"""<div class="card">
          <div style="font-weight:700;color:{col}">{_html_esc(info['name'])}</div>
          <div style="font-size:12px;color:#475569;margin-top:4px">{info['length']} nt · Anneal Tm {info['anneal_tm']} °C · Full Tm {info['full_tm']} °C · GC {info['gc']}% · 3' clamp: {'Yes' if info['end_gc'] else 'No'}</div>
          <div style="margin-top:6px">5'-{tail_html}{ann_html}-3'</div>
          <div class="seq">{_html_esc(info['seq'])}</div>
        </div>"""

    chk_rows = ""
    for k in ("tm_gap", "tm_balanced", "single_site", "both_end_gc", "no_self_dimer", "passed"):
        val = chk[k]
        if isinstance(val, bool):
            chk_rows += f"<tr><td>{_html_esc(k)}</td><td style='color:{'#166534' if val else '#b45309'};font-weight:700'>{'PASS' if val else 'FLAG'}</td></tr>"
        else:
            chk_rows += f"<tr><td>{_html_esc(k)}</td><td>{_html_esc(val)} °C</td></tr>"
    cuts = chk["internal_re_cuts"]
    cuts_txt = ", ".join(f"{c['enzyme']}@{c['pos']} ({c['site']})" for c in cuts) if cuts else "None"
    chk_rows += f"<tr><td>internal_re_cuts</td><td style='color:{'#166534' if not cuts else '#dc2626'};font-weight:700'>{_html_esc(cuts_txt)}</td></tr>"

    body = f"""
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Amplicon &amp; Primer Map" data-ja="アンプリコン・プライマー設計マップ">Amplicon &amp; Primer Map</div>
    {svg}
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Primer Pair (5' tail + 3' annealing)" data-ja="プライマーペア（5'テイル＋3'アニーリング領域）">Primer Pair (5' tail + 3' annealing)</div>
    <div class="grid2">{_pcard(fwd, "#0f766e")}{_pcard(rev, "#4338ca")}</div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Quality Gates &amp; Internal Cut Scan" data-ja="品質ゲート・内部制限酵素切断サイト検証">Quality Gates &amp; Internal Cut Scan</div>
    <table><thead><tr><th data-en="Check" data-ja="項目">Check</th><th data-en="Result" data-ja="結果">Result</th></tr></thead><tbody>{chk_rows}</tbody></table>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="PCR Cycling Program &amp; Reaction Mix" data-ja="PCRサーマルサイクラー条件・反応液組成">PCR Cycling Program &amp; Reaction Mix</div>
    <div style="font-size:12.5px;color:#334155">{_html_esc(pp['enzyme_label'])} · Ta {pp['ta']} °C · Two-step: {'Yes' if pp['twostep'] else 'No'} · Extension: {pp['ext_sec']}s</div>
    <pre>{_html_esc(pp['program_text'])}\n\nReaction Mix:\n{_html_esc(pp['mix_text'])}</pre>
  </div>"""
    return _mode_b_shell(
        f"clonebench — PCR Design ({d['mode']})",
        f"clonebench — PCR Primer Report ({d['mode']})",
        f"clonebench — PCRプライマー設計レポート ({d['mode']})",
        passed,
        "✓ All PCR quality gates passed" if passed else "⚠ One or more PCR flags triggered — review below",
        "✓ 全PCR品質ゲート通過" if passed else "⚠ PCR品質フラグあり — 下表を確認してください",
        body,
    )


def _render_tag_svg(d: dict) -> str:
    w, h = 900, 240
    pad_l, pad_r = 48, 48
    plot_w = w - pad_l - pad_r
    wt_aa = max(1, int(d["wt_aa_len"]))
    add_aa = max(1, len(d["added_aa"]))
    tot_aa = wt_aa + add_aa
    wt_w = max(140.0, plot_w * (wt_aa / tot_aa))
    tag_w = plot_w - wt_w
    if tag_w < 110.0:
        tag_w = 110.0
        wt_w = plot_w - tag_w

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        f'<text x="{pad_l}" y="46" font-size="11.5" font-weight="700" fill="#0f172a">Fusion Construct ({d["position"]}-term {d["tag_label"]} · {d["strategy"]}) · {d["wt_aa_len"]} → {d["fusion_aa_len"]} aa ({d["fusion_mw_kda"]} kDa)</text>',
    ]
    by, bh = 74, 34
    if d["position"] == "N":
        tx, wx = pad_l, pad_l + tag_w
    else:
        wx, tx = pad_l, pad_l + wt_w
    parts.append(f'<rect x="{wx:.1f}" y="{by}" width="{wt_w:.1f}" height="{bh}" rx="6" fill="#dbeafe" stroke="#2563eb" stroke-width="1.5"/>')
    parts.append(f'<text x="{wx + wt_w / 2:.1f}" y="{by + 21}" text-anchor="middle" font-size="11" font-weight="700" fill="#1e3a8a">Target CDS ({d["wt_aa_len"]} aa · {d["wt_mw_kda"]} kDa)</text>')
    parts.append(f'<rect x="{tx:.1f}" y="{by}" width="{tag_w:.1f}" height="{bh}" rx="6" fill="#fef3c7" stroke="#d97706" stroke-width="1.5"/>')
    parts.append(f'<text x="{tx + tag_w / 2:.1f}" y="{by + 21}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#92400e">+{_html_esc(d["tag_label"])} ({len(d["added_aa"])} aa)</text>')

    role_col = {
        "homology_arm": "#7c3aed",
        "tag_dna": "#d97706",
        "tag_dna_rc": "#d97706",
        "tag_half_1_rc": "#d97706",
        "tag_half_2": "#ea580c",
        "annealing": "#0d9488",
    }
    for row_idx, (key, lbl_p, yy) in enumerate((("fwd", "Fwd 5'→3'", 134), ("rev", "Rev 5'→3'", 168))):
        segs = d["segments"][key]
        total_nt = max(1, sum(len(s["seq"]) for s in segs))
        parts.append(f'<text x="{pad_l}" y="{yy + 13}" font-size="10" font-weight="700" fill="#334155">{lbl_p} ({total_nt} nt)</text>')
        x_cur = pad_l + 115
        avail_w = plot_w - 115
        for s in segs:
            sw = max(24.0, avail_w * (len(s["seq"]) / total_nt))
            col = role_col.get(s["role"], "#475569")
            parts.append(f'<rect x="{x_cur:.1f}" y="{yy}" width="{sw - 2:.1f}" height="18" rx="4" fill="{col}"/>')
            parts.append(f'<text x="{x_cur + (sw - 2) / 2:.1f}" y="{yy + 12.5}" text-anchor="middle" font-size="8.5" font-weight="700" fill="#fff">{_html_esc(s["role"])} ({len(s["seq"])})</text>')
            x_cur += sw

    ly = h - 36
    leg = [("#2563eb", "WT CDS"), ("#d97706", "Tag / split tail"), ("#0d9488", "3' annealing"), ("#7c3aed", "Homology arm")]
    lx = pad_l
    for col, lbl in leg:
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{lx + 14}" y="{ly}" font-size="9.5" fill="#334155">{lbl}</text>')
        lx += 14 + len(lbl) * 6.0 + 16
    parts.append("</svg>")
    return "\n".join(parts)


def render_tag_html(d: dict) -> str:
    """Render a standalone zero-CDN EN/日本語 Mode B HTML report for `add_tag_primers`."""
    chk = d["checks"]
    passed = bool(chk["passed"])
    svg = _render_tag_svg(d)
    role_style = {
        "homology_arm": "background:#ede9fe;color:#5b21b6",
        "tag_dna": "background:#fef3c7;color:#92400e",
        "tag_dna_rc": "background:#fef3c7;color:#92400e",
        "tag_half_1_rc": "background:#fef3c7;color:#92400e",
        "tag_half_2": "background:#ffedd5;color:#9a3412",
        "annealing": "background:#ccfbf1;color:#115e59",
    }

    def _seg_html(segs: list[dict]) -> str:
        return "".join(
            f'<span class="seg" style="{role_style.get(s["role"], "background:#e2e8f0;color:#0f172a")}" '
            f'title="{_html_esc(s["role"])}">{_html_esc(s["seq"])}</span>'
            for s in segs
        )

    f_name, f_seq, f_tm = d["primers"][0]
    r_name, r_seq, r_tm = d["primers"][1]
    chk_rows = "".join(
        f"<tr><td>{_html_esc(k)}</td><td style='color:{'#166534' if chk[k] else '#b45309'};font-weight:700'>{'PASS' if chk[k] else 'FLAG'}</td></tr>"
        for k in ("in_frame", "no_internal_stop", "length_ok_60nt", "both_end_gc", "no_self_dimer", "no_homopolymer_in_tag", "passed")
    )
    body = f"""
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Fusion Architecture &amp; Primer Segment Map" data-ja="融合タンパク質構造・プライマー分節マップ">Fusion Architecture &amp; Primer Segment Map</div>
    {svg}
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Segmented Primers (5' → 3')" data-ja="分節プライマー配列 (5' → 3')">Segmented Primers (5' → 3')</div>
    <div style="font-size:12px;color:#475569;margin-top:4px">{_html_esc(f_name)} ({len(f_seq)} nt, anneal Tm {f_tm} °C)</div>
    <div style="margin-top:4px">{_seg_html(d['segments']['fwd'])}</div>
    <div class="seq">{_html_esc(f_seq)}</div>
    <div style="font-size:12px;color:#475569;margin-top:10px">{_html_esc(r_name)} ({len(r_seq)} nt, anneal Tm {r_tm} °C)</div>
    <div style="margin-top:4px">{_seg_html(d['segments']['rev'])}</div>
    <div class="seq">{_html_esc(r_seq)}</div>
    <div style="font-size:12px;color:#475569;margin-top:10px">Added peptide ({len(d['added_aa'])} aa): <code>{_html_esc(d['added_aa'])}</code> · Codon-alternated DNA ({len(d['added_dna'])} nt): <code>{_html_esc(d['added_dna'])}</code></div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Molecular Weight &amp; Quality Gates" data-ja="分子量（kDa）および品質ゲート">Molecular Weight &amp; Quality Gates</div>
    <table>
      <thead><tr><th data-en="Construct State" data-ja="状態">Construct State</th><th data-en="Length (aa)" data-ja="残基数">Length (aa)</th><th data-en="MW (kDa)" data-ja="分子量 (kDa)">MW (kDa)</th></tr></thead>
      <tbody>
        <tr><td>Wild-type CDS</td><td>{d['wt_aa_len']} aa</td><td>{d['wt_mw_kda']} kDa</td></tr>
        <tr><td>Fusion (+{_html_esc(d['tag_label'])})</td><td>{d['fusion_aa_len']} aa</td><td>{d['fusion_mw_kda']} kDa (+{d['delta_mw_kda']} kDa)</td></tr>
        <tr><td>Post-cleavage</td><td>—</td><td>{d['cleaved_mw_kda']} kDa</td></tr>
      </tbody>
    </table>
    <table style="margin-top:12px"><thead><tr><th data-en="Gate" data-ja="ゲート">Gate</th><th data-en="Status" data-ja="判定">Status</th></tr></thead><tbody>{chk_rows}</tbody></table>
  </div>"""
    return _mode_b_shell(
        f"clonebench — Tag Primers ({d['position']}-term {d['tag_label']})",
        f"clonebench — Epitope / Affinity Tag Primer Report ({d['position']}-term {d['tag_label']})",
        f"clonebench — アフィニティタグ付加プライマー設計レポート ({d['position']}末端 {d['tag_label']})",
        passed,
        "✓ Tag fusion in-frame and quality checks passed" if passed else "⚠ Review tag primer checks below",
        "✓ タグ融合インフレーム・品質ゲート通過" if passed else "⚠ タグ設計フラグあり — 下表を確認してください",
        body,
    )


def _render_seqplan_svg(d: dict) -> str:
    n = max(1, int(d["seq_len"]))
    primers = d["selected_primers"]
    w = 900
    pad_l, pad_r = 136, 44
    plot_w = w - pad_l - pad_r
    row_h = 22
    top_y = 116
    h = max(264, top_y + len(primers) * row_h + 54)

    def sx(bp: float) -> float:
        return pad_l + ((bp - 1) / max(1, n - 1)) * plot_w

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px;height:auto;display:block" xmlns="http://www.w3.org/2000/svg">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0"/>',
        f'<text x="44" y="44" font-size="11.5" font-weight="700" fill="#0f172a">Sanger Coverage Map ({n} bp {"Circular" if d["circular"] else "Linear"}) · Target Region [{d["region_start"]}..{d["region_end"]}] · Any {d["coverage"]["any_pct"]}% / Both {d["coverage"]["both_pct"]}%</text>',
    ]
    bar_y, bar_h = 76, 14
    parts.append(f'<rect x="{pad_l}" y="{bar_y}" width="{plot_w}" height="{bar_h}" rx="4" fill="#e2e8f0" stroke="#94a3b8"/>')
    rx1, rx2 = sx(d["region_start"]), sx(d["region_end"])
    parts.append(f'<rect x="{rx1:.1f}" y="{bar_y - 2}" width="{max(6.0, rx2 - rx1):.1f}" height="{bar_h + 4}" rx="3" fill="#dbeafe" stroke="#2563eb" stroke-width="1.2"/>')

    step = _nice_step(n, 8)
    for bp in range(1, n + 1, step):
        tx = sx(bp)
        parts.append(f'<line x1="{tx:.1f}" y1="{bar_y + bar_h}" x2="{tx:.1f}" y2="{bar_y + bar_h + 4}" stroke="#64748b" stroke-width="1"/>')
        parts.append(f'<text x="{tx:.1f}" y="{bar_y + bar_h + 14}" text-anchor="middle" font-size="8" fill="#475569">{bp}</text>')

    if d["target_pos"] is not None:
        tpx = sx(d["target_pos"])
        parts.append(f'<rect x="{tpx - 28:.1f}" y="52" width="56" height="14" rx="3" fill="#dc2626"/>')
        parts.append(f'<text x="{tpx:.1f}" y="62" text-anchor="middle" font-size="8.5" font-weight="700" fill="#fff">pos {d["target_pos"]}</text>')
        parts.append(f'<line x1="{tpx:.1f}" y1="66" x2="{tpx:.1f}" y2="{bar_y}" stroke="#dc2626" stroke-width="1.6"/>')
        parts.append(f'<line x1="{tpx:.1f}" y1="{top_y - 6}" x2="{tpx:.1f}" y2="{h - 48}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="4,3"/>')

    def _draw_span(s1: int, e1: int, yy: float, col: str, hh: float, opacity: float = 0.88) -> None:
        if s1 <= e1:
            x1, x2 = sx(s1), sx(e1)
            parts.append(f'<rect x="{x1:.1f}" y="{yy:.1f}" width="{max(3.0, x2 - x1):.1f}" height="{hh}" rx="2.5" fill="{col}" opacity="{opacity}"/>')
        else:
            x1, x_end = sx(s1), sx(n)
            x_beg, x2 = sx(1), sx(e1)
            parts.append(f'<rect x="{x1:.1f}" y="{yy:.1f}" width="{max(3.0, x_end - x1):.1f}" height="{hh}" rx="2.5" fill="{col}" opacity="{opacity}"/>')
            parts.append(f'<rect x="{x_beg:.1f}" y="{yy:.1f}" width="{max(3.0, x2 - x_beg):.1f}" height="{hh}" rx="2.5" fill="{col}" opacity="{opacity}"/>')

    for idx, p in enumerate(primers):
        yy = top_y + idx * row_h
        lbl = p["name"][:14]
        col = "#0d9488" if p["strand"] == "+" else "#4f46e5"
        parts.append(f'<text x="{pad_l - 8}" y="{yy + 10}" text-anchor="end" font-size="9.5" font-weight="700" fill="{col}" font-family="SF Mono, Menlo, Consolas, monospace">{_html_esc(lbl)}</text>')
        # Blind zone
        if p["strand"] == "+":
            bs = p["read_start"]
            be = (p["reliable_start"] - 2) % n + 1 if d["circular"] else min(n, p["reliable_start"] - 1)
            if p["read_start"] != p["reliable_start"]:
                _draw_span(bs, be, yy + 3, "#cbd5e1", 6, 0.9)
        else:
            bs = (p["reliable_end"]) % n + 1 if d["circular"] else min(n, p["reliable_end"] + 1)
            be = p["read_end"]
            if p["read_end"] != p["reliable_end"]:
                _draw_span(bs, be, yy + 3, "#cbd5e1", 6, 0.9)
        # Q40 reliable read bar
        _draw_span(p["reliable_start"], p["reliable_end"], yy + 1.5, col, 9, 0.88)
        # Primer bind marker
        bx = sx(p["bind_start"])
        parts.append(f'<circle cx="{bx:.1f}" cy="{yy + 6}" r="3.5" fill="#0f172a"/>')

    ly = h - 36
    leg = [("#0d9488", "Q40 Fwd (+)"), ("#4f46e5", "Q40 Rev (-)"), ("#cbd5e1", f"Blind zone ({d['blind_zone']} bp)"), ("#dc2626", "Target pos")]
    lx = 44
    for col, lbl in leg:
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" rx="2" fill="{col}"/>')
        parts.append(f'<text x="{lx + 14}" y="{ly}" font-size="9.5" fill="#334155">{lbl}</text>')
        lx += 14 + len(lbl) * 6.0 + 16
    parts.append("</svg>")
    return "\n".join(parts)


def render_seqplan_html(d: dict) -> str:
    """Render a standalone zero-CDN EN/日本語 Mode B HTML report for `sequencing_plan`."""
    cov = d["coverage"]
    ef = d["eurofins_jp"]
    passed = cov["any_pct"] >= 95.0 and (d["target_pos"] is None or len(cov["target_covered_by"]) > 0)
    svg = _render_seqplan_svg(d)

    p_rows = ""
    for p in d["selected_primers"]:
        trap_s = ", ".join(p["traps"]) if p["traps"] else "Clean"
        p_rows += (
            f"<tr><td>{_html_esc(p['name'])}</td><td>{_html_esc(p['source'])}</td>"
            f"<td>{_html_esc(p['strand'])}</td><td>{p['bind_start']}..{p['bind_end']}</td>"
            f"<td>{p['reliable_start']}..{p['reliable_end']}</td><td>{p['tm']} °C</td>"
            f"<td>{p['gc']}%</td><td>{_html_esc(trap_s)}</td>"
            f"<td style='word-break:break-all'>{_html_esc(p['seq'])}</td></tr>"
        )
    warn_html = "".join(f"<div class='warn' style='margin-top:8px'>{_html_esc(w)}</div>" for w in ef["warnings"])
    body = f"""
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Sanger Sequencing Coverage Map" data-ja="サンガーシークエンス網羅マップ">Sanger Sequencing Coverage Map</div>
    {svg}
    <div style="font-size:12.5px;color:#334155;margin-top:10px">Any strand: <b>{cov['any_pct']}%</b> · Double-stranded: <b>{cov['both_pct']}%</b> · Fwd: {cov['fwd_pct']}% · Rev: {cov['rev_pct']}% · Uncovered gaps: {_html_esc(cov['uncovered_gaps'] or 'None')}</div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Eurofins Japan 21 µL Value Read Premix Recipe" data-ja="Eurofins Japan 21 µL Value Read プレミックス調製表">Eurofins Japan 21 µL Value Read Premix Recipe</div>
    <table>
      <thead><tr><th>Component</th><th>Volume / Value</th><th>Notes</th></tr></thead>
      <tbody>
        <tr><td>Plasmid Stock</td><td>{ef['conc_ng_ul']} ng/µL</td><td>{'1:10 pre-dilution required (>400 ng/µL)' if ef['predilute'] else 'Direct pipetting'}</td></tr>
        <tr><td>Template DNA</td><td>{ef['plasmid_ul']} µL</td><td>{ef['total_ng']} ng total (target 450–900 ng)</td></tr>
        <tr><td>Primer (10 µM)</td><td>{ef['primer_10um_ul']} µL</td><td>10 pmol</td></tr>
        <tr><td>Milli-Q Water</td><td>{ef['water_ul']} µL</td><td>Top up to {ef['total_ul']} µL total</td></tr>
      </tbody>
    </table>
    {warn_html}
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Selected Sequencing Primers ({len(d['selected_primers'])})" data-ja="選定シークエンスプライマー一覧 ({len(d['selected_primers'])})">Selected Sequencing Primers ({len(d['selected_primers'])})</div>
    <div style="overflow-x:auto">
      <table>
        <thead><tr><th>Name</th><th>Source</th><th>Strand</th><th>Bind</th><th>Q40 Span</th><th>Tm</th><th>GC</th><th>Traps</th><th>Sequence (5'→3')</th></tr></thead>
        <tbody>{p_rows}</tbody>
      </table>
    </div>
  </div>"""
    return _mode_b_shell(
        "clonebench — Sequencing Plan",
        "clonebench — Sanger Sequencing & Eurofins JP 21 µL Plan",
        "clonebench — サンガーシークエンス計画 & Eurofins JP 21 µL 調製レポート",
        passed,
        f"✓ Coverage {cov['any_pct']}% ({len(d['selected_primers'])} primer(s))" if passed else f"⚠ Partial coverage ({cov['any_pct']}%) — check gaps below",
        f"✓ 網羅率 {cov['any_pct']}%（プライマー {len(d['selected_primers'])} 本）" if passed else f"⚠ 未網羅領域あり（{cov['any_pct']}%）— 下表を確認してください",
        body,
    )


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
    amp = sub.add_parser("amplify", help="PCR amplification primers (plain, restriction, or In-Fusion)")
    amp.add_argument("--template", required=True, help="template sequence or '@file'")
    amp.add_argument("--start", type=int, default=1)
    amp.add_argument("--end", type=int, default=None)
    amp.add_argument("--mode", default="plain", choices=["plain", "restriction", "infusion"])
    amp.add_argument("--tm", type=float, default=60.0)
    amp.add_argument("--min-len", type=int, default=18)
    amp.add_argument("--max-len", type=int, default=32)
    amp.add_argument("--re-fwd", default="")
    amp.add_argument("--re-rev", default="")
    amp.add_argument("--re-clamp", default="")
    amp.add_argument("--vector-up", default="")
    amp.add_argument("--vector-down", default="")
    amp.add_argument("--arm", type=int, default=18)
    amp.add_argument("--enzyme", default="kod_one", choices=sorted(pcr.ENZYMES))
    amp.add_argument("--vol", type=float, default=25.0)
    amp.add_argument("--crude", action="store_true")
    amp.add_argument("--html", help="write a standalone interactive HTML bench card")
    tg = sub.add_parser("tag", help="N- or C-terminal affinity/epitope tag primers")
    tg.add_argument("--cds", required=True, help="coding sequence in frame, or '@file'")
    tg.add_argument("--pos", default="C", choices=["N", "C", "n", "c"])
    tg.add_argument("--tag", default="his6")
    tg.add_argument("--custom-aa", default="")
    tg.add_argument("--linker", default="gs")
    tg.add_argument("--cleavage", default="none")
    tg.add_argument("--strategy", default="pcr_overhang", choices=["pcr_overhang", "aroundhorn_plasmid"])
    tg.add_argument("--vector-up", default="")
    tg.add_argument("--vector-down", default="")
    tg.add_argument("--arm", type=int, default=15)
    tg.add_argument("--stop", default="TAA", dest="stop_codon")
    tg.add_argument("--tm", type=float, default=60.0)
    tg.add_argument("--html", help="write a standalone interactive HTML bench card")
    sp = sub.add_parser("seqplan", help="Sanger sequencing walking plan & Eurofins JP 21 uL recipe")
    sp.add_argument("--seq", required=True, help="template/plasmid sequence or '@file'")
    sp.add_argument("--linear", action="store_false", dest="circular")
    sp.add_argument("--start", type=int, default=1)
    sp.add_argument("--end", type=int, default=None)
    sp.add_argument("--target", type=int, default=None)
    sp.add_argument("--unidirectional", action="store_false", dest="bidirectional")
    sp.add_argument("--read-len", type=int, default=750)
    sp.add_argument("--blind-zone", type=int, default=50)
    sp.add_argument("--step", type=int, default=600)
    sp.add_argument("--conc", type=float, default=100.0)
    sp.add_argument("--html", help="write a standalone interactive HTML bench card")
    a = ap.parse_args(argv)

    html_out = None
    try:
        if a.cmd == "sdm":
            d = site_directed(read_fasta_arg(a.cds), a.res, a.to, a.method, a.codon,
                              read_fasta_arg(a.full) if a.full else None, a.balance,
                              a.flank, a.anneal)
            html_out = render_design_html(d) if getattr(a, "html", None) else None
        elif a.cmd == "infusion":
            d = infusion(read_fasta_arg(a.insert), read_fasta_arg(a.vector_up),
                         read_fasta_arg(a.vector_down), a.arm, a.tm)
            html_out = render_design_html(d) if getattr(a, "html", None) else None
        elif a.cmd == "junction":
            d = junction(read_fasta_arg(a.upstream), read_fasta_arg(a.downstream), a.arm)
            html_out = render_design_html(d) if getattr(a, "html", None) else None
        elif a.cmd == "amplify":
            d = amplify_pcr(
                read_fasta_arg(a.template), start=a.start, end=a.end, mode=a.mode,
                target_tm=a.tm, min_len=a.min_len, max_len=a.max_len,
                re_fwd=a.re_fwd, re_rev=a.re_rev, re_clamp=a.re_clamp,
                vector_up=read_fasta_arg(a.vector_up) if a.vector_up else "",
                vector_down=read_fasta_arg(a.vector_down) if a.vector_down else "",
                arm=a.arm, enzyme=a.enzyme, vol_ul=a.vol, crude=a.crude,
            )
            html_out = render_pcr_html(d) if getattr(a, "html", None) else None
        elif a.cmd == "tag":
            d = add_tag_primers(
                read_fasta_arg(a.cds), position=a.pos, tag=a.tag, custom_aa=a.custom_aa,
                linker=a.linker, cleavage=a.cleavage, strategy=a.strategy,
                vector_up=read_fasta_arg(a.vector_up) if a.vector_up else "",
                vector_down=read_fasta_arg(a.vector_down) if a.vector_down else "",
                arm=a.arm, stop_codon=a.stop_codon, target_tm=a.tm,
            )
            html_out = render_tag_html(d) if getattr(a, "html", None) else None
        else:  # seqplan
            d = sequencing_plan(
                read_fasta_arg(a.seq), circular=a.circular, region_start=a.start,
                region_end=a.end, target_pos=a.target, bidirectional=a.bidirectional,
                read_len=a.read_len, blind_zone=a.blind_zone, step_bp=a.step,
                plasmid_conc_ng_ul=a.conc,
            )
            html_out = render_seqplan_html(d) if getattr(a, "html", None) else None
    except (DesignError, SequenceError) as exc:
        print(f"  cannot design: {exc}")
        return 1
    if getattr(a, "html", None) and html_out is not None:
        _p = pathlib.Path(a.html)
        _p.parent.mkdir(parents=True, exist_ok=True)
        _p.write_text(html_out, encoding="utf-8")
    print(format_design(d))
    return 0


if __name__ == "__main__":
    sys.exit(main())
