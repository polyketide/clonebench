# clonebench

[![ci](https://github.com/polyketide/clonebench/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/clonebench/actions/workflows/ci.yml) [![webapp](https://img.shields.io/badge/Web_App-Live_(Zero--Install_·_EN%2F日本語)-2563eb)](https://polyketide.github.io/clonebench/)

A zero-dependency molecular cloning workbench and **6-tab browser primer design & plasmid map platform** (running locally in WebAssembly with `0` bytes uploaded, plus offline single-file HTML reports and a Python stdlib CLI): PCR & restriction/In-Fusion cloning primers, N/C-terminal tag & protease-site fusion primers, Sanger sequencing walking planner with Eurofins `21 µL` tube prep, site-directed mutagenesis (SDM), multi-fragment Gibson/In-Fusion plasmid maps with internal repeat detection, SnapGene `.dna` inspection, and a unified Oligo Order Cart (CSV/TSV).

**No dependencies.** The whole package is standard library, and a test fails if that stops being true.
It runs on a bare Python 3.10 or newer, which means it also runs on a cluster node, inside CI, or in an
offline sandbox with nothing installed. Nothing here opens a network connection.

**Every module checks itself.** `python -m clonebench --selftest` runs 239 cases in under a second.
They are not decoration: a good few are there because the thing they check was once wrong, and the
counts in this file are themselves checked by a test that reads it.

```bash
pip install git+https://github.com/polyketide/clonebench
python -m clonebench --selftest
```

![Partial-overlap mutagenesis primer design and overlap assembly stoichiometry](examples/primer_and_assembly.svg)

*Generated offline by `examples/generate_figure.py` directly from `clonebench.primers`, `clonebench.assembly`, and `clonebench.cloning`.*

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input** | [`examples/demo/target_cds.fasta`](examples/demo/target_cds.fasta) · [`linear_vector.fasta`](examples/demo/linear_vector.fasta) · [`insert_amplicon.fasta`](examples/demo/insert_amplicon.fasta) | In-frame 240-bp enzyme coding sequence and linearised vector + 18-bp homology-arm insert FASTAs |
| **Runner** | [`examples/demo/run_demo.sh`](examples/demo/run_demo.sh) | Reproducible primer design & overlap assembly check script |
| **CLI Output** | [`examples/demo/sdm_D36A_output.txt`](examples/demo/sdm_D36A_output.txt) · [`examples/demo/assembly_output.txt`](examples/demo/assembly_output.txt) | Partially overlapping SDM primer pair (`Tm` & self-dimer audit) and predicted circular assembly product |
| **Mode B HTML** | [`pcr_NdeI_XhoI_report.html`](examples/demo/pcr_NdeI_XhoI_report.html) · [`tag_Chis6_report.html`](examples/demo/tag_Chis6_report.html) · [`seqplan_demo_report.html`](examples/demo/seqplan_demo_report.html) · [`sdm_D34A_report.html`](examples/demo/sdm_D34A_report.html) · [`assembly_report.html`](examples/demo/assembly_report.html) | Standalone zero-CDN interactive HTML reports with SVG maps, coverage plots, and EN / 日本語 toggle |

```bash
python3 -m clonebench primers amplify --template @examples/demo/target_cds.fasta --mode restriction --re-fwd NdeI --re-rev XhoI --html examples/demo/pcr_NdeI_XhoI_report.html
python3 -m clonebench primers tag --cds @examples/demo/target_cds.fasta --pos C --tag his6 --linker gs --html examples/demo/tag_Chis6_report.html
python3 -m clonebench primers seqplan --seq @examples/demo/target_cds.fasta --linear --target 102 --html examples/demo/seqplan_demo_report.html
python3 -m clonebench primers sdm --cds @examples/demo/target_cds.fasta --res 34 --to A --html examples/demo/sdm_D34A_report.html
python3 -m clonebench assembly --vector @examples/demo/linear_vector.fasta --insert @examples/demo/insert_amplicon.fasta --html examples/demo/assembly_report.html
```

![clonebench CLI terminal run screenshot](examples/demo/terminal_demo.png)


### Interactive Web App (Mode A) & Offline HTML Reports (Mode B)

- **Mode A (Zero-Install 6-Tab Browser Workbench)**: **[▶ Open Live Web App (`https://polyketide.github.io/clonebench/`)](https://polyketide.github.io/clonebench/)** — runs the unmodified Python stdlib package locally in your browser via WebAssembly (`EN / 日本語` toggle, `0` bytes uploaded to any server):
  1. **PCR & Cloning Primers**: plain amplification, 20 restriction enzymes + 5' clamps + internal cut detection, or In-Fusion homology arms + integrated polymerase cycling program & reaction mix.
  2. **Tag & Fusion Primers**: N/C-terminus tags (`6×His`/`8×His`/`10×His`/`pQTev 7×His-TEV`/`Strep-II`/`FLAG`/`HA`/`Myc`/`AviTag`), protease sites (`TEV`/`HRV 3C`/`Thrombin`/`Factor Xa`), codon-alternating anti-homopolymer reverse translation, `pcr_overhang` vs `aroundhorn_plasmid` split-tail, and ΔMW (kDa).
  3. **Sanger Sequencing Planner**: auto-detects 12 universal vector primers (`T7 promoter`/`T7 terminator`/`M13`/`pBAD`/`pGEX`), designs bidirectional walking primers avoiding ≥ 6 bp MCS palindromes and 50 bp dye-blob blind zones, plots the interactive Coverage Map, and computes **Eurofins Genomics Japan `21 µL` Value Read Premix** tube prep.
  4. **SDM Mutagenesis**: `partial_overlap` / `quikchange` / `aroundhorn`, full-length CDS map (GC%, repeats, primers), base-level dsDNA overlap alignment, and 7-gate checks.
  5. **Gibson / In-Fusion Assembly & Plasmid Map**: circular & linear multi-fragment plasmid maps with clickable overlap junctions, internal direct/inverted repeat chords, ORFs, unique restriction sites, and tube molar stoichiometry.
  6. **Plasmid / SnapGene (`.dna`) Map**: local binary `.dna` / FASTA parser rendering native features, mapped primers, ORFs, unique sites, and internal repeats, plus one-click handoff to Sanger sequencing planning.
  - **Unified Oligo Order Cart (`🛒 Oligo Cart`)**: one-click add from any tab with automatic `Desalt` / `PAGE (>60 nt)` purification tagging and CSV / Eurofins-IDT TSV export.
- **Mode B (Offline Single-File HTML from CLI)**: append `--html <out.html>` to `primers` (`amplify`, `tag`, `seqplan`, `sdm`, `infusion`, `junction`) or `assembly` to generate a zero-CDN standalone report.

![clonebench 6-tab PCR and cloning primer workbench](examples/demo/webapp_preview.png)

![clonebench Sanger sequencing coverage map and Eurofins 21 uL calculator](examples/demo/sanger_planner_preview.png)

![clonebench 3-fragment circular plasmid map with repeat chords and junction zoom](examples/demo/plasmid_map_preview.png)

## Contents

- [What it does](#what-it-does)
- [Install](#install)
- [The modules](#the-modules): [pcr](#pcr), [primers](#primers), [cloning](#cloning), [assembly](#assembly), [snapgene](#snapgene), [recommend](#recommend)
- [Two numbers that look like one](#two-numbers-that-look-like-one)
- [Exit codes](#exit-codes)
- [Using it as a library](#using-it-as-a-library)
- [Tests](#tests)
- [What it will not do](#what-it-will-not-do)
- [Provenance](#provenance) and [License](#license)

## What it does

| module | question it answers | network |
|---|---|---|
| `pcr` | what temperature, how long, what goes in the tube | none |
| `primers` | PCR amplification, restriction/In-Fusion tails, N/C-term fusion tags, Sanger sequencing planner & SDM primers | none |
| `cloning` | how many picomoles is that, and how much insert do I add | none |
| `assembly` | what will this assembly actually produce | none |
| `snapgene` | what is in this `.dna` file, and in this folder of them | none |
| `recommend` | given the primers and the purpose, what should I try first | none |

Each is usable on its own: `python -m clonebench.pcr tm ACGT...`, or `from clonebench import pcr`.

## Install

Python 3.10 or newer. Nothing else is required.

```bash
pip install git+https://github.com/polyketide/clonebench        # use it

git clone https://github.com/polyketide/clonebench && cd clonebench
pip install -e ".[dev]"        # develop it; dev brings pytest, the package itself needs nothing
python -m pytest -q
```

Or skip installing altogether: clone it and run `python -m clonebench` from the directory.

Installing also puts a `clonebench` command on the path, so `clonebench pcr tm ACGT...` works the same
as `python -m clonebench.pcr tm ACGT...`.

## The modules

### pcr

Melting temperature by the nearest-neighbour model: SantaLucia's 1998 unified parameters with the
Owczarzy salt corrections, which is what the familiar web calculators implement, at every length from
8 nt up. Below 8 nt it returns nothing and says so, rather than falling back to the Wallace rule: that
rule is an empirical fit for longer oligos, and on a trimer it produces something that looks like a
temperature and is not one. `pcr.tm_gc` is a separate cross-check and does use the Wallace form below
14 nt; it is there to disagree with the model, not to be acted on.

```bash
python -m clonebench.pcr tm ACGTACGTACGTACGTACGT --mg 0.0015 --dntp 0.0008
#   nearest-neighbour  59.3 C   (Na 0.05 M, Mg 0.0015 M, dNTP 0.0008 M, primer 0.25 uM)
#   GC estimate        51.8 C   (second opinion)
#   20 nt, 50.0% GC
#   a model, not a measurement: cross-check one primer against your own calculator

python -m clonebench.pcr plan --enzyme kod_one --len 1500 --tmf 62 --tmr 61
python -m clonebench.pcr enzymes
```

Magnesium is taken as free after 1:1 chelation by dNTPs, and which salt correction applies follows
Owczarzy's own rule about the divalent-to-monovalent ratio. Defaults are 50 mM monovalent salt, no
magnesium, 0.25 uM primer; pass your real buffer and you will get a different and more relevant number.

`plan` turns a primer pair into an annealing temperature, a cycling program and a reaction layout.
`--whole-plasmid` is for amplifying a whole plasmid, as in mutagenesis, and adds the reminder to digest
the parental template before transforming.

The polymerase table holds extension rates and temperatures for a handful of common enzymes. Entries
marked `verified` were read off the named datasheet; the rest are the ordinary defaults for that enzyme
and print `CONFIRM datasheet`. A test fails if an entry is neither verified nor flagged. It is a
convenience and not a substitute for the sheet that came with your tube.

### primers

Site-directed mutagenesis, with the partial-overlap design as the default: forward and reverse share a
15 bp overlap that carries the mutation, and each extends outward on its own 3' arm, so the whole-plasmid
products re-circularise by annealing and need no ligase and no 5' phosphate. The design is from Zheng,
Baumann and Reymond (2004, *Nucleic Acids Res* 32:e115) and was benchmarked by Xia and co-workers (2015,
*Nucleic Acids Res* 43:e12). `--method quikchange` gives the classic fully complementary pair, and
`--method aroundhorn` the back-to-back pair that needs phosphorylated ends and a ligase.

```bash
python -m clonebench.primers amplify --template @gene.fa --mode restriction --re-fwd NdeI --re-rev XhoI --html pcr.html
python -m clonebench.primers tag --cds @gene.fa --pos C --tag his6 --linker gs --html tag.html
python -m clonebench.primers seqplan --seq @plasmid.fa --circular --conc 100 --html seqplan.html
python -m clonebench.primers sdm --cds @gene.fa --res 71 --to R
python -m clonebench.primers sdm --cds @gene.fa --res 71 --to R --full @plasmid.fa
python -m clonebench.primers infusion --insert @ins.fa --vector-up @vec.fa --vector-down @vec.fa
python -m clonebench.primers junction --upstream ACGT... --downstream ACGT...
```

Every partial-overlap design is checked and the checks are printed whether they pass or not:

| check | why it is there | can it fail? |
|---|---|---|
| only the target residue changed | asking for the residue that is already there is a numbering mistake, and it shows up here | yes |
| each arm matches one place only | an arm that fits twice can amplify from the wrong one | yes |
| both primers end in G or C | a 3' end that breathes extends badly | yes |
| no 3' self-dimer | a primer folded onto its own 3' end cannot prime | **yes, and it does** |
| the pair is balanced in melting temperature | the hotter primer otherwise out-competes the cooler | **yes, and it does.** Advisory: reported beside the others and not counted in `passed`, because an imbalanced pair is a reason to look rather than a wrong construct |
| both 3' arms match the wild type exactly | an arm with a mismatch anneals worse than you think | no: structural |
| under 36 nt | longer costs more and buys little | no: structural |
| no other residue changed | a stray second substitution would change the construct | no: structural |

The last three cannot fail as the design is built -- the arms are sliced from outside the substituted
codon, the arm cap is 35 so a primer is under 36 by construction, and exactly one codon is replaced.
They are kept as invariants that would catch a future edit breaking the slicing, they are listed in
`checks["invariants"]`, and the printed line marks them with `*`. They are not evidence about your
sequence, and this table says so rather than letting seven checks look like seven findings. Over 1,691
designs on one test sequence, only the self-dimer and balance checks ever came back false.

Balancing works by trimming the hotter arm toward the cooler one, never extending, so it converges; the
floor is 12 nt and the tolerance 5 C on the full primer. It does not always get there, and when it does
not the output says `IMBALANCED` next to a correctness `PASS` -- the two lines are about different
things, and both are printed rather than merged into one verdict.

A reported G or C run of four or more is usually native, and then a job for the reaction chemistry
rather than a redesign. Not always, though: the codon the tool chose sits inside the primer too, and a
GC-leaning choice can create the run itself. Check which it is, and force another codon with `--codon`
if the run is one you just introduced.

The off-target search only sees the sequence you hand it. With `--cds` alone it searches the coding
sequence; with `--full` it searches the whole plasmid, and the output says which it did. A site that
would be found only outside what you passed in cannot be found at all.

A residue with no room for an arm is **refused** rather than designed. The arms grow outward from the
overlap, and the reverse one can walk back `ARM_CAP` bases from the overlap's far edge, so the first and
last **9 residues** of whatever sequence you pass have nowhere to put one. The message names the range
the design needed, the range you gave, and the two ways out: pass more flanking sequence -- the vector
around the gene, not just the coding sequence -- or use `--method aroundhorn`, which needs no overlap.
The bound is the loops' own reach rather than a round number, and it is the same bound the private
original uses; both were confirmed by sweeping every residue of five sequence lengths and comparing.

### cloning

```bash
python -m clonebench.cloning dna --bp 1000 --ng 650
#   650 ng of 1000 bp double-stranded DNA  (650 g/mol/bp average)
#     = 1 pmol = 1000 fmol = 6.022e+11 molecules

python -m clonebench.cloning dna --seq @frag.fa --pmol 0.1
python -m clonebench.cloning ratio --vector-bp 5000 --insert-bp 900 --vector-ng 50
python -m clonebench.cloning ratio --vector-bp 5000 --insert-bp 900,1200 --combined 200
```

`ratio` either fixes the vector amount and tells you the insert masses, or scales everything so vector
and inserts together come to a total you name. Several inserts are handled at once, each at the given
molar ratio to the vector.

### assembly

Find the shared ends between fragments, work out the order, and build the sequence the reaction should
produce. Fragments are reverse complemented when that is the orientation that fits, and the result says
which were flipped.

```bash
python -m clonebench.assembly --vector @vec.fa --insert @ins.fa
python -m clonebench.assembly --vector @vec.fa --insert @a.fa --insert @b.fa --min-overlap 20
python -m clonebench.assembly --vector @vec.fa --insert @ins.fa --linear --print-sequence
```

This is the **ideal** product: perfect arms, nothing recombining anywhere it should not. That makes it
good for catching a design mistake before you order anything — an arm that is too short, a fragment
pointing the wrong way, a set that cannot close — and no use at all for predicting whether the reaction
will work. The sequence it prints is something to check your clones against.

The search is greedy, so a set where several fragments share the same arm may come out in an order you
did not intend; the output says how many times another fragment also fitted. A set that cannot be
chained, or that cannot close when you asked for a circle, is reported as an error rather than returned
as a shorter product.

### snapgene

Reads a SnapGene `.dna` file with no third-party parser: sequence, whether the construct is circular,
how many features, and the stored primers with the melting temperature the program recorded for each.
Files are opened read-only and never written.

```bash
python -m clonebench.snapgene plasmid.dna
python -m clonebench.snapgene plasmid.dna --primers
python -m clonebench.snapgene my-plasmids/ pET            # a folder, keeping names containing "pET"
python -m clonebench.snapgene --primer GCGCggatccATGAGC   # split one primer into tail and anneal
```

The file is a flat stream of segments — a type byte, a four-byte big-endian length, then the payload —
and this module reads the sequence, primer and feature segments. That layout is public knowledge from
reverse engineering, and other open parsers describe it the same way; nothing here derives from the
vendor's own code. A segment type it does not know is skipped by its own length and reported, so an
unfamiliar file still parses as far as it can. A primer block that does not parse is reported rather
than dropped, because a count that is quietly short is worse than an error.

Mixed-case primers are split on the usual convention: lower case is the part that anneals to the
template, upper case the tail being added. A primer written in one case carries no such annotation, so
the whole thing comes back as the annealing part — the absence of a convention, not a claim that there
is no tail.

`snapgene.tm_approx` is deliberately the cheap estimate, so the module stands alone. For a number you
will act on, use `pcr.tm_nn`.

### recommend

```bash
python -m clonebench.recommend --fwd GCGCGGATCCatgagcaccggtaacgtg --rev ggcacgttaccggtgctcat --len 1200
python -m clonebench.recommend --fwd ACGT... --rev ACGT... --len 6000 --template crude --repetitive
python -m clonebench.recommend --fwd ACGT... --rev ACGT... --len 900 --purpose colony
```

Picks a polymerase, an annealing temperature with a bracket to run around it, an extension time, a
program and a mix, and prints the reason for each choice. Tailed primers are scored on the part that
anneals, which is what sets the first cycles.

It is a rule-based starting point and it says so. Nothing here has seen your template. The way to
optimise a PCR is to run the bracket it prints and look at which lane worked.

## Two numbers that look like one

Worth knowing before you mix them.

Converting nanograms to picomoles needs a weight per base pair, and there are two answers in common use.
Summing the actual nucleotide residues gives about **618 g/mol** per base pair. The conventional figure,
and this package's default, is **650**. They differ by about 5 per cent, so the same 50 ng is 1.05 times
as many picomoles under `--seq` as under `--bp`.

Base composition, which is the thing you would expect to matter, almost does not: an A-T pair weighs
617.4 g/mol and a G-C pair 618.4, so going from an all-AT to an all-GC fragment moves the answer by
0.16 per cent. The 5 per cent is a choice of convention, not a property of your DNA.

Neither figure is wrong and 5 per cent is smaller than the spread between two readings of the same tube
on most spectrophotometers, so this decides nothing on its own. Pick one, stay with it, and do not read
the step as having learnt something about your fragment. Both claims are asserted in the test suite, so
if either stops holding, this section is wrong and CI will say so.

## Exit codes

| command | 0 | 1 | 2 |
|---|---|---|---|
| any `--selftest` | every case passed | a case failed | |
| `pcr tm` | printed | | under 8 nt, so there is no melting temperature to give |
| `pcr plan` | printed | | a missing or non-numeric `--len`, or an unknown `--enzyme` |
| `pcr enzymes` | printed | | |
| `primers` (any) | designed | refused with the reason: a site too near an end, an unreadable sequence file, a sequence carrying a character that is not a base, an arm of zero | bad usage |
| `cloning dna` | printed | | no `--ng` or `--pmol`, a length of zero or less, an unreadable file, or a sequence with no bases |
| `cloning ratio` | printed | | a length or ratio of zero or less, no insert, or `--insert-bp` that is not numbers |
| `assembly` | assembled | the fragments cannot be assembled or cannot close, with the reason | an unreadable file, or `--min-overlap` under 1 |
| `snapgene` | read | the file does not look like a SnapGene file | no file, folder or `--primer` given, or the file cannot be read |
| `recommend` | printed | | an unknown purpose or template, an amplicon of zero or less, or a primer whose annealing part is under 8 nt |
| `python -m clonebench <module>` | as above | as above | no such module |

A refusal is a one-line message, not a traceback. An unreadable file, a length of zero, a sequence with
a stray character and an arm of zero are all refusals; every one of them used to be a traceback or,
worse, an answer.

## Using it as a library

Every module is an ordinary importable module; the command line is a wrapper over the same functions.

```python
from clonebench import pcr, primers, cloning, assembly

pcr.tm_nn("ACGTACGTACGTACGTACGT", na=0.05, mg=0.0015, dntp=0.0008)   # 59.3
pcr.ta_suggest(62.0, 61.0)                                            # (58, False)

cloning.ng_to_pmol(650, 1000)                                         # 1.0
plan = cloning.ratio_at_fixed_total(5000, [900, 1200], combined_ng=200, ratio=2.0)

design = primers.site_directed(cds, residue=71, to_aa="R", full_context=plasmid)
if not design["checks"]["passed"]:
    print(design["checks"])            # every check, named, whether it passed or not

product = assembly.assemble(vector, [insert], minimum=20)["product"]
```

Failures are explicit: `primers.DesignError`, `assembly.AssemblyError`, `seq.SequenceError`, and
`ValueError` from `pcr` and `cloning` for a length or ratio that is not one. Each carries a message
saying what was missing. The library raises rather than returning a plausible-looking answer -- a
property that had to be put in, not one that was there: a single fragment used to self-circularise on
its own repeat and return a product shorter than the input, and an arm of zero used to embed the whole
vector in a primer.

## Tests

```bash
python -m clonebench --selftest      # 239 cases, no pytest needed, well under a second
python -m pytest -q                  # 53 further tests, needs pytest
```

The selftests live in the modules, so they run anywhere the package runs — including from an installed
copy, with nothing else present. The pytest suite does not repeat them; it checks the things that span
modules:

- that every module really does import only the standard library,
- that the two melting-temperature estimates stay in the same neighbourhood,
- that the codon table is written out in exactly one file,
- that primers designed by `primers.infusion` assemble into the intended construct when fed to
  `assembly.assemble`, which is the end-to-end claim the two modules make together,
- that the three mutagenesis checks called structural really cannot vary, and the two called fallible
  really do fail, over a sweep of every site in a test sequence,
- that the first and last 9 residues really are the ones refused, at three sequence lengths,
- and that the counts and the figures quoted in this README are still true: one test reads this file,
  pulls the numbers out of it and checks them, so the paragraph you are reading cannot quietly go stale.

CI runs the selftests on 3.10 and 3.12 **with nothing installed at all**, which is what makes the
dependency-free claim mean something, and the pytest suite separately.

Where a number in a selftest is this implementation's own output rather than an independent reference,
it is labelled a regression pin in the code. Those catch an accidental edit; they are not evidence that
the model is right. The ones that are ground truth — the GC and Wallace arithmetic, the
picomole conversions, the summed molecular weight, a circle cut into fragments and reassembled — say so
too. Three of the mutagenesis checks are structural invariants rather than findings, and both the code
and the table above mark them.

## What it will not do

- **It will not tell you a melting temperature is correct.** It is a model under assumed conditions.
  Two correct implementations differ by a degree or two because their defaults differ. Cross-check one
  primer against whatever your lab treats as authoritative, and treat the annealing temperature as the
  centre of a gradient.
- **It will not check your reading frame or your residue numbering.** `--res 71` means the 71st codon of
  the sequence you passed, which is not always how a paper numbers a mature protein. Check the
  translation against the construct.
- **It will not see outside the sequence you give it.** The off-target search covers exactly what you
  passed in, and says which that was.
- **It will not predict whether a reaction works.** `assembly` builds the ideal product; `recommend`
  prints rules applied to numbers. Neither has seen your template, your enzyme lot or your thermocycler.
- **It will not order anything, and it will not touch your files.** It reads what you point it at,
  writes nothing except to standard output, and makes no network connection.
- **It does not replace the vendor's own calculator or simulator** for a critical reaction. It replaces
  the scrap of paper.

Passing every check in here means the design is self-consistent. It does not mean the experiment is a
good idea.

## Provenance

The modules were extracted from a larger private research codebase and rewritten for release: the parts
that are general molecular-biology arithmetic, with nothing specific to any project. See
[PROVENANCE.md](PROVENANCE.md) for what was changed and how the extraction is checked.

## License

MIT. See `LICENSE`.
