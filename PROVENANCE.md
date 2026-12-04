# Provenance

## Where this came from

`clonebench` was extracted from a larger private research codebase. The private repository is not
public and will not be. What came across is the part that is general molecular-biology arithmetic:
melting temperatures, primer geometry, molar conversions, overlap assembly, a file-format reader. What
did not come across is everything that made those tools specific to one laboratory's work — the
projects, the constructs, the sequences, the internal conventions and the framework the tools were
plugged into.

This package is not a mirror of that repository and cannot be recombined into it.

## How the extraction works

The modules here are hand-reviewed **ports**, not copies. The port is the canonical version: it is what
gets released, and the private originals are not a fallback. A build script in the private repository
copies the ports into place and refuses to finish unless every gate passes — a whitelist of named files
rather than a blacklist of exclusions, because for a public repository one missed exclusion is permanent.

The gates, each of which aborts the build:

1. **Whitelist copy.** Only the named files are staged. A named file that is missing aborts.
2. **Token scan** over a private list of terms that must never appear, with a positive control so a scan
   that silently matches nothing cannot pass.
3. **Shape sweep** for the patterns that leak without containing any particular word: internal dates,
   initials, journal names, manuscript status, references to private work, and command-line flags that
   do not exist in this package.
4. **Selftests and tests.** Every module's selftest and the whole pytest suite run against the staged
   tree, from the staged tree, so a port that does not work cannot be published.

## What was changed on the way out, and why

Rewriting rather than copying was the point, so the list is long. The substantive items:

- **Restructured into a package.** The originals were standalone scripts that loaded each other by file
  path at runtime. They are now ordinary modules with ordinary imports, which is why `pip install` and
  `import clonebench` work at all.
- **One codon table.** It had been written out in three separate files. It now lives in `clonebench.seq`,
  and a test greps the other modules for the table's first entry, so a copy-paste duplicate fails the
  suite. A duplicate that was re-ordered or re-spaced would get past that grep; the test catches the
  likely mistake, not every possible one.
- **A boundary that used to crash.** Designing a mutagenesis primer for a residue near either end of the
  supplied sequence raised a bare `IndexError` from inside the arm-growing loop. It now refuses with a
  message saying to pass more flanking sequence or use another method. Every residue in the safe middle
  of a test sequence is exercised in the selftest, and so is a refusal at each end.
- **Failures are typed.** `DesignError` and `AssemblyError` replace a mixture of `SystemExit` calls and
  bare exceptions, so the modules can be used as a library without a failure taking the process down.
- **A contradiction in the output.** A mutagenesis design printed `PASS` on one line and `IMBALANCED` on
  the next, because the pass flag covered correctness and not melting-temperature balance. Both are still
  reported and still separate, but each line now says what it covers.
- **The molecular-weight conventions are documented.** Summing nucleotide residues and using the
  conventional 650 g/mol per base pair differ by about 5 per cent. Both are available, the difference is
  explained in the README, and two tests assert it so the explanation cannot quietly go stale.
- **Vendor caveats condensed.** The polymerase table had long passages close to the wording of the
  datasheets they came from. They are now short operational notes in our own words, and each entry says
  whether its numbers were checked against a named datasheet or are the common defaults.
- **Selftests added.** Four of the six originals had none. There are now 190 cases, plus 45 tests that
  span modules.
- **An example that named real work removed.** One selftest built its fixture to reproduce a mutation in
  a real construct, and named it. The fixture is now a synthetic coding sequence, and the test checks the
  design's properties rather than reproducing one particular answer.

A second review, by someone who had not seen the first, went through every claim in this file and the
README against the code. It found nine inaccurate or overstated statements and several real defects, all
of which were confirmed against the code and fixed before release:

- **Answers that should have been refusals.** A single fragment handed to `assembly.assemble` closed on
  its own repeated end and returned a product shorter than the input: 128 bp of a 16 bp repeat came back
  as a confident 80 bp circle. An arm of 0 bp in `primers.infusion` embedded the entire vector in the
  primer, because `up[-0:]` is the whole string. A primer under 8 nt was rated by the Wallace rule, so a
  trimer got a melting temperature; `recommend` then built a whole set of conditions around a "6 C"
  primer. A length or ratio of zero divided by zero. All now refuse.
- **Tracebacks where a refusal was promised.** An unreadable sequence file, and `--insert-bp` that was
  not a number, raised at the user. The README claimed otherwise. Both now print one line.
- **A silent frame shift.** A coding sequence was cleaned of anything that was not a base, so one stray
  character renumbered every residue after it while the output still said "confirm the frame". `--cds`
  now refuses such a sequence outright.
- **Three checks that could not fail.** The README advertised seven checks on a mutagenesis design. Over
  a sweep of 1,691 designs, five never varied, and three of those cannot vary by construction. They are
  now marked as structural invariants in the code, in the printed output and in the README table, and a
  test asserts both that the structural ones cannot vary and that the fallible ones do.
- **A file format with no sanity check.** `snapgene.parse` reported arbitrary bytes as a circular
  plasmid, because the segment stream has no magic number. It now judges the file by whether its
  sequence segment is actually a sequence, and says when it is not.
- **Vacuous assertions.** Several selftest cases restated the implementation or asserted tautologies
  about disjoint integer ranges. They were replaced with cases that can fail.
- **Wrong numbers in the documentation.** "190 cases in about two seconds" (239 cases in under a
  second), the Wallace rule described as "exact by definition" (it is an empirical fit), a 0.2 per cent
  figure that is 0.16, three wrong rows in the exit-code table, and a claim that the README's own
  numbers were tested when nothing read the README. A test now reads this README, pulls its figures out
  and checks them.

## What was verified, and how

The arithmetic had to come across unchanged, so it was checked rather than assumed:

- **Melting temperature.** 4,000 random sequences of 2 to 45 nt, each at one randomly drawn combination
  of salt, magnesium, dNTP and primer concentration (4 x 4 x 3 x 3 possibilities, sampled rather than
  enumerated), compared between the original and the port. Of those, 3,434 were 8 nt or longer and are
  comparable: nearest-neighbour and GC values both matched on every one, zero differences. The remaining
  566 are shorter than 8 nt, where the port refuses and the original returned a Wallace number.
  Re-running this comparison is also what caught the one regression this rewrite introduced: an early
  version of the port moved the Wallace fallback up to 14 nt, which changed 523 of those 3,434 values.
- **Extension time and annealing temperature.** Identical across every enzyme in the table, five amplicon
  lengths, clean and crude template, and a grid of primer melting temperatures.
- **Mutagenesis primers.** 112 random designs on synthetic coding sequences produced primer pairs
  identical to the original's, to the base. (120 were attempted; 8 drew a target residue that was
  already there and were skipped.)
- **Assembly.** Checked by round trip instead of by comparison: a random 3,000 bp circle is cut into
  fragments that share homology arms, reassembled, and the product must equal the original circle. Two
  fragments and four, including one handed in backwards.
- **Overlap primers against assembly.** Primers designed by one module are used to build the product they
  would give, and that product is assembled by the other module; the construct has to come back right.
  This is the end-to-end claim the two modules make together.

Where a selftest pins a number this implementation produced, rather than an independent reference, the
code says so. Those catch an accidental edit and are not evidence that the model is correct.

The comparison harness is not shipped: it imports the private originals. The figures above are therefore
claims about work done before release that this repository cannot re-run. What it can re-run is in
`tests/` and in each module's `--selftest`, and the README says which of those are ground truth and which
are regression pins.

## What is not covered

- The `.dna` reader is written from the public description of the format. It reads the sequence, primer
  and feature segments and skips the rest, reporting what it skipped. It is not a complete reader and the
  vendor's own software is authoritative for the file's full content.
- No module has been checked against a wet-lab outcome. They compute and they refuse; whether a primer
  works is not something any of this can tell you.
