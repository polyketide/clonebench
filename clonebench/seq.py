"""seq -- the sequence helpers the rest of the package shares: reverse complement, translation, codons.

Kept in one module so the codon table exists once, because a second copy is a second thing to get
wrong. Nothing here touches the network or the disk.

Two choices in here are policy rather than arithmetic, so they are stated. Translation marks an
incomplete or non-ACGT codon as `x` and never guesses a residue, which means a frame-shifted or
ambiguous sequence shows up as a run of `x` instead of quietly reading as protein. And when a mutation
needs a codon for some amino acid, `min_mismatch_codon` takes the one closest to the codon already
there, counting changed bases first and GC content only to break a tie, out of the codons that are not
rare in E. coli. Fewest changed bases, because a mutagenic primer's overlap has to re-anneal to itself
and every extra mismatch costs stability exactly where it is needed; the rare codons are left out so a
convenient single-base change cannot land on one that expresses badly.
"""
from __future__ import annotations

_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Codons that are rare enough in E. coli to avoid when a synonymous one will do.
RARE_IN_E_COLI = ("AGA", "AGG", "ATA", "CTA", "CGA")

# Synonymous codons per amino acid, with the rare ones left out.
SYNONYMS: dict[str, list[str]] = {}
for _codon, _aa in CODON.items():
    if _codon not in RARE_IN_E_COLI:
        SYNONYMS.setdefault(_aa, []).append(_codon)

# A GC-leaning choice per amino acid, for a high-GC host.
GC_PREFERRED = {
    "A": "GCC", "R": "CGC", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAG", "E": "GAG", "G": "GGC",
    "H": "CAC", "I": "ATC", "L": "CTG", "K": "AAG", "M": "ATG", "F": "TTC", "P": "CCG", "S": "AGC",
    "T": "ACC", "W": "TGG", "Y": "TAC", "V": "GTG", "*": "TGA",
}


def revcomp(s: str) -> str:
    """Reverse complement. N is kept as N; any other character passes through unchanged."""
    return s.translate(_COMP)[::-1]


def clean(s: str) -> str:
    """Upper-case ACGT only, U read as T."""
    return "".join(c for c in (s or "").upper().replace("U", "T") if c in "ACGT")


def translate(s: str) -> str:
    """Translate in frame 1. An incomplete or non-ACGT codon becomes 'x', never a guessed residue."""
    s = (s or "").upper().replace("U", "T")
    return "".join(CODON.get(s[i:i + 3], "x") for i in range(0, len(s) - 2, 3))


def gc_percent(s: str) -> int:
    s = clean(s)
    return round(100 * sum(c in "GC" for c in s) / len(s)) if s else 0


class SequenceError(Exception):
    """A sequence could not be read, or is not what it claims to be."""


def read_fasta_arg(arg: str) -> str:
    """A sequence given directly, or '@path' to read one from a FASTA or plain-text file.

    A missing or unreadable file raises `SequenceError`, so the command line can say one line about it
    instead of printing a traceback at somebody who mistyped a path.
    """
    if not arg.startswith("@"):
        return arg
    path = arg[1:]
    try:
        with open(path, encoding="utf-8") as fh:
            return "".join(line.strip() for line in fh if not line.startswith(">"))
    except OSError as exc:
        raise SequenceError(f"cannot read {path}: {exc.strerror or exc}") from exc
    except UnicodeDecodeError as exc:
        raise SequenceError(f"{path} is not text: {exc}") from exc


def clean_strict(s: str, what: str = "sequence") -> str:
    """Like `clean`, but refuses rather than dropping anything that is not a base.

    Use this wherever the POSITION of a base matters -- a coding sequence, above all. `clean` deleting a
    stray character silently shifts the frame and renumbers every residue after it, which turns a typo
    into a wrong construct while every printed check still passes.
    """
    raw = "".join((s or "").split())
    out = clean(raw)
    if len(out) != len(raw):
        dropped = sorted({c for c in raw.upper().replace("U", "T") if c not in "ACGT"})
        raise SequenceError(
            f"{what} has {len(raw) - len(out)} character(s) that are not A, C, G, T or U "
            f"({', '.join(repr(c) for c in dropped[:6])}): refusing, because dropping them would shift "
            f"the frame and renumber every residue after it. Clean the sequence first.")
    return out


def min_mismatch_codon(wild_type: str, to_aa: str) -> str | None:
    """The synonymous codon for `to_aa` closest to `wild_type`, ties broken by GC content.

    Fewest changed bases first, because on a GC-rich template the mutagenic overlap has to re-anneal to
    itself: every extra mismatch costs stability exactly where it is needed.
    """
    wild_type = wild_type.upper()
    candidates = SYNONYMS.get(to_aa, [])
    if not candidates:
        return GC_PREFERRED.get(to_aa)
    return min(candidates, key=lambda c: (sum(a != b for a, b in zip(wild_type, c)),
                                          abs(gc_percent(c) - gc_percent(wild_type))))


def _selftest() -> int:
    ok = n = 0

    def case(name, cond):
        nonlocal ok, n
        n += 1
        if cond:
            ok += 1
        else:
            print(f"  FAIL {name}")

    case("revcomp", revcomp("ACGTTT") == "AAACGT")
    case("revcomp is its own inverse", revcomp(revcomp("ACGGTCA")) == "ACGGTCA")
    case("revcomp keeps N", revcomp("ACGN") == "NCGT")
    case("clean reads U as T", clean("acgu") == "ACGT")
    case("clean drops anything else", clean("AC-GT 1N") == "ACGT")
    case("translate", translate("ATGGCCTGA") == "MA*")
    case("an incomplete codon never becomes a guess", translate("ATGGCCTG") == "MA")
    case("a non-ACGT codon is marked x", translate("ATGNNNTGA") == "Mx*")
    case("gc_percent", gc_percent("GGCCAATT") == 50)
    case("the codon table is complete", len(CODON) == 64)
    case("every amino acid has a synonym left after dropping the rare codons",
         set(SYNONYMS) == set(CODON.values()))
    case("no rare codon survives in the synonym table",
         not any(c in RARE_IN_E_COLI for cs in SYNONYMS.values() for c in cs))
    case("every synonym really codes for its amino acid",
         all(CODON[c] == aa for aa, cs in SYNONYMS.items() for c in cs))
    case("the GC-preferred table agrees with the codon table",
         all(CODON[c] == aa for aa, c in GC_PREFERRED.items()))
    # Asp GAT to Glu needs one base (GAA); to Arg the closest usable codon is two (CGT).
    case("min_mismatch_codon takes the single-base route", min_mismatch_codon("GAT", "E") == "GAA")
    case("min_mismatch_codon takes the closest codon when none is one base away",
         min_mismatch_codon("GAT", "R") == "CGT")
    case("min_mismatch_codon leaves a codon alone when it already codes for the target",
         min_mismatch_codon("GAT", "D") == "GAT" and min_mismatch_codon("GCC", "A") == "GCC")
    case("min_mismatch_codon never returns a rare codon",
         all(min_mismatch_codon(c, aa) not in RARE_IN_E_COLI
             for c, aa in CODON.items() if aa in SYNONYMS))
    case("min_mismatch_codon returns a codon for the asked-for residue",
         all(CODON[min_mismatch_codon("GCC", aa)] == aa for aa in SYNONYMS))

    case("clean_strict passes a clean sequence", clean_strict("acgtACGT") == "ACGTACGT")
    case("clean_strict ignores whitespace and line breaks", clean_strict("ACG\n T") == "ACGT")
    for bad in ("ACGTN", "ACGT ACGX", "ACG-T", "ACGT1"):
        try:
            clean_strict(bad)
            case(f"clean_strict refuses {bad!r}", False)
        except SequenceError as exc:
            case(f"clean_strict refuses {bad!r}", "shift the frame" in str(exc))
    case("clean would have dropped them silently", len(clean("ACGTN")) == 4)
    try:
        read_fasta_arg("@/nonexistent-path-for-the-selftest.fa")
        case("a missing file raises SequenceError", False)
    except SequenceError as exc:
        case("a missing file raises SequenceError", "cannot read" in str(exc))
    case("a sequence given directly is returned as is", read_fasta_arg("ACGT") == "ACGT")

    print(f"seq selftest {ok}/{n} passed")
    return 0 if ok == n else 1


if __name__ == "__main__":
    import sys
    sys.exit(_selftest())
