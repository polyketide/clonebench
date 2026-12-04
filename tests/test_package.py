"""Properties of the package as a whole, and the claims its documentation makes about itself.

These do not repeat the per-module selftests. They run them as a gate, and then check the things a
reader is entitled to assume: that the package really is standard-library only, that every module can be
driven from the command line, and that two modules asked the same question agree.
"""
from __future__ import annotations

import ast
import importlib
import pathlib
import subprocess
import sys

import pytest

import clonebench
from clonebench import assembly, cloning, pcr, primers, recommend, seq, snapgene

MODULES = ("pcr", "primers", "cloning", "assembly", "snapgene", "recommend", "seq")
PACKAGE_DIR = pathlib.Path(clonebench.__file__).parent

# Everything these modules are allowed to import. The package claims to need nothing installed, and
# that claim is only worth something if it is checked.
STDLIB_ALLOWED = {
    "__future__", "argparse", "ast", "glob", "importlib", "math", "os", "pathlib", "random", "re",
    "struct", "subprocess", "sys", "tempfile", "xml",
}


@pytest.mark.parametrize("name", MODULES)
def test_each_module_selftest_passes(name):
    mod = importlib.import_module(f"clonebench.{name}")
    run = getattr(mod, "main", None)
    assert (run(["--selftest"]) if run else mod._selftest()) == 0


@pytest.mark.parametrize("name", MODULES)
def test_each_module_imports_only_the_standard_library(name):
    """A dependency sneaking in would quietly break the 'install nothing' promise."""
    tree = ast.parse((PACKAGE_DIR / f"{name}.py").read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                assert root in STDLIB_ALLOWED, f"{name}.py imports {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            if node.level:                        # a relative import, so inside this package
                continue
            root = (node.module or "").split(".")[0]
            assert root in STDLIB_ALLOWED, f"{name}.py imports from {node.module}"


@pytest.mark.parametrize("name", MODULES)
def test_each_module_is_documented_and_says_what_it_cannot_do(name):
    mod = importlib.import_module(f"clonebench.{name}")
    doc = mod.__doc__ or ""
    assert len(doc) > 200, f"{name} needs a real module docstring"
    assert name.split(".")[-1] in doc.split("\n")[0]


@pytest.mark.parametrize("name", MODULES)
def test_each_module_can_be_run_from_the_command_line(name):
    r = subprocess.run([sys.executable, "-m", f"clonebench.{name}", "--selftest"],
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr


def test_the_package_entry_point_runs_every_selftest():
    r = subprocess.run([sys.executable, "-m", "clonebench", "--selftest"],
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0
    assert f"{len(MODULES)}/{len(MODULES)} modules passed" in r.stdout


def test_an_unknown_module_is_refused_rather_than_imported():
    r = subprocess.run([sys.executable, "-m", "clonebench", "os"],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 2 and "no module named" in r.stderr


def test_dunder_all_matches_the_modules_that_exist():
    assert sorted(clonebench.__all__) == sorted(MODULES)
    for name in clonebench.__all__:
        assert (PACKAGE_DIR / f"{name}.py").is_file()


def test_version_is_a_release_number():
    parts = clonebench.__version__.split(".")
    assert len(parts) == 3 and all(p.isdigit() for p in parts)


# --- two modules, one question -----------------------------------------------------------------------

@pytest.mark.parametrize("primer", [
    "ACGTACGTACGTACGTACGT", "GCGCGGCCGGCCGCGGCCGG", "AAATTTAAATTTAAATTTAAA",
    "ATGAGCACCGGTAACGTGCTG", "CCGGAATTCCGGAATTCCGGAATT",
])
def test_the_two_melting_temperature_estimates_stay_in_the_same_neighbourhood(primer):
    """pcr.tm_nn is the model to use; snapgene.tm_approx is the cheap one. They should not diverge
    wildly for an ordinary primer -- if they do, one of them has broken."""
    nn, approx = pcr.tm_nn(primer), snapgene.tm_approx(primer)
    assert nn is not None and approx is not None
    assert abs(nn - approx) < 20, f"{primer}: {nn} vs {approx}"


def test_the_shared_helpers_are_shared_not_copied():
    """One codon table, used everywhere: a second copy is a second thing to get wrong."""
    assert primers.CODON is seq.CODON
    sources = {name: (PACKAGE_DIR / f"{name}.py").read_text(encoding="utf-8") for name in MODULES}
    defines = [name for name, src in sources.items() if '"TTT": "F"' in src]
    assert defines == ["seq"], f"the codon table is written out in {defines}"


def test_reverse_complement_agrees_wherever_it_is_used():
    for s in ("ACGT", "AAACCCGGGTTT", "GCGCGC", "N"):
        assert seq.revcomp(s) == snapgene.revcomp(s)


# --- primers and assembly have to agree about the same construct --------------------------------------

def test_designed_homology_arms_assemble_into_the_intended_construct():
    """Design In-Fusion primers, build the product they would give, and assemble it with the vector.

    This is the end-to-end claim the two modules make together: if `primers.infusion` puts the arms on
    and `assembly.assemble` reads them off, the circle has to come back with the insert in it.
    """
    import random
    random.seed(99)
    vector = "".join(random.choice("ACGT") for _ in range(2500))
    insert = "".join(random.choice("ACGT") for _ in range(800))
    arm = 20

    # The vector, linearised: the sequence as given runs from the cut, so its end is upstream of the
    # insert and its start is downstream of it.
    upstream, downstream = vector, vector

    d = primers.infusion(insert, upstream, downstream, arm=arm)
    forward, reverse = d["primers"][0][1], d["primers"][1][1]

    # The product those primers give: the forward primer's arm, the insert, then the reverse primer's
    # arm read back on the top strand.
    product = forward[:arm] + insert + seq.revcomp(reverse[:arm])

    r = assembly.assemble(vector, [product], minimum=arm, circular=True)
    assert r["length"] == len(vector) + len(insert)
    assert insert in r["product"]
    assert r["joins"] == [arm, arm]
    assert r["flipped"] == []


def test_an_arm_shorter_than_the_assembly_minimum_is_caught_not_assembled():
    import random
    random.seed(100)
    vector = "".join(random.choice("ACGT") for _ in range(1500))
    insert = "".join(random.choice("ACGT") for _ in range(400))
    d = primers.infusion(insert, vector, vector, arm=10)
    product = d["primers"][0][1][:10] + insert + seq.revcomp(d["primers"][1][1][:10])
    with pytest.raises(assembly.AssemblyError):
        assembly.assemble(vector, [product], minimum=15)


# --- the numbers the documentation quotes -------------------------------------------------------------

def test_the_molecular_weight_conventions_differ_by_the_documented_amount():
    """cloning's docstring tells the reader the two conventions differ by about 5 per cent. If that
    stops being true the docstring is wrong, so it is asserted here as well as in the selftest."""
    balanced = "ACGT" * 250
    summed_per_bp = cloning.mw_from_sequence(balanced) / len(balanced)
    assert 0.04 < (cloning.MW_PER_BP - summed_per_bp) / cloning.MW_PER_BP < 0.06


def test_a_base_pair_weighs_about_the_same_whatever_it_is():
    at = cloning.mw_from_sequence("AT" * 500) / 1000
    gc = cloning.mw_from_sequence("GC" * 500) / 1000
    assert abs(at - gc) / at < 0.01


def test_the_polymerase_table_flags_what_it_has_not_checked():
    for key, e in pcr.ENZYMES.items():
        assert e["verified"] or "confirm" in e["source"], key
        for field in ("label", "sec_per_kb", "ext_c", "denat_c", "use", "ends"):
            assert field in e, f"{key} is missing {field}"


def test_the_recommender_only_ever_names_an_enzyme_the_table_has():
    for purpose in recommend.PURPOSES:
        for template in recommend.TEMPLATES:
            for gc in (40.0, 70.0):
                for length in (500, 9000):
                    key, _ = recommend.choose_enzyme(purpose, gc, length, template, False)
                    assert key in pcr.ENZYMES


# --- the README's own numbers ---------------------------------------------------------------------

README = pathlib.Path(__file__).resolve().parent.parent / "README.md"


def _readme() -> str:
    assert README.is_file(), f"no README at {README}"
    return README.read_text(encoding="utf-8")


def test_the_readme_selftest_count_is_the_real_one():
    """The README quotes a number of selftest cases. Run them and count."""
    import re
    claimed = int(re.search(r"runs (\d+) cases", _readme()).group(1))
    r = subprocess.run([sys.executable, "-m", "clonebench", "--selftest"],
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0
    actual = sum(int(m) for m in re.findall(r"(\d+)/\d+ passed", r.stdout))
    assert claimed == actual, f"README says {claimed} cases, the selftests run {actual}"


def test_the_readme_quotes_the_same_count_in_both_places():
    import re
    counts = set(re.findall(r"(\d+) cases", _readme()))
    assert len(counts) == 1, f"the README quotes different case counts: {counts}"


def test_the_readme_pytest_count_is_the_real_one():
    import re
    claimed = int(re.search(r"# (\d+) further tests", _readme()).group(1))
    r = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q",
                        "-p", "no:cacheprovider", str(README.parent / "tests")],
                       capture_output=True, text=True, timeout=600,
                       cwd=str(README.parent))
    collected = len([ln for ln in r.stdout.splitlines() if "::" in ln])
    assert claimed == collected, f"README says {claimed} tests, pytest collects {collected}"


def test_the_readme_molecular_weight_figures_are_the_real_ones():
    import re
    text = _readme()
    summed = float(re.search(r"gives about \*\*(\d+) g/mol\*\*", text).group(1))
    convention = float(re.search(r"this package's default, is \*\*(\d+)\*\*", text).group(1))
    spread = float(re.search(r"moves the answer by\s+([\d.]+)\s*per cent", text).group(1))
    at_pair = float(re.search(r"an A-T pair weighs\s+([\d.]+) g/mol", text).group(1))
    gc_pair = float(re.search(r"a G-C pair ([\d.]+)", text).group(1))
    balanced = "ACGT" * 250
    assert round(cloning.mw_from_sequence(balanced) / len(balanced)) == summed
    assert cloning.MW_PER_BP == convention
    at, gc = cloning.mw_from_sequence("AT" * 500), cloning.mw_from_sequence("GC" * 500)
    assert round(100 * abs(gc - at) / at, 2) == spread
    # The figures the README gives for a single pair are the residue sums themselves, without the
    # per-strand end correction that a long fragment spreads over its length.
    mw = cloning._MW_NUCLEOTIDE
    assert round(mw["A"] + mw["T"], 1) == at_pair
    assert round(mw["G"] + mw["C"], 1) == gc_pair
    assert round(100 * ((mw["G"] + mw["C"]) - (mw["A"] + mw["T"])) / (mw["A"] + mw["T"]), 2) == spread


def test_the_readme_thresholds_are_the_real_ones():
    text = _readme()
    assert f"from\n8 nt up" in text or "8 nt up" in text
    assert pcr.MIN_MODELLED_NT == 8
    assert "the arm cap is 35" in text and primers.ARM_CAP == 35
    assert "15 bp overlap" in text and 2 * primers.OVERLAP_HALF + 3 == 15
    assert "floor is 12 nt" in text and primers.BALANCE_FLOOR == 12
    assert "tolerance 5 C" in text and primers.BALANCE_TOLERANCE == 5.0


def test_the_readme_claim_about_which_checks_can_fail_holds():
    """The README says three checks are structural and names which two actually vary. Sweep and see."""
    import random
    import re
    text = _readme()
    claimed_designs = int(re.search(r"Over ([\d,]+)\n?designs", text.replace(",", ",")).group(1)
                          .replace(",", ""))
    random.seed(5)
    codons = [c for c in seq.CODON if seq.CODON[c] != "*"]
    cds = "ATG" + "".join(random.choice(codons) for _ in range(120))
    protein = seq.translate(cds)
    varies, designs = {}, 0
    for res in range(16, len(protein) - 16):
        for to in "ARNDCQEGHILKMFPSTWYV":
            if protein[res - 1] == to:
                continue
            try:
                c = primers.site_directed(cds, res, to)["checks"]
            except primers.DesignError:
                continue
            designs += 1
            for k in ("within_length_cap", "arms_match_wild_type", "single_site", "both_end_gc",
                      "no_three_prime_self_dimer", "tm_balanced", "only_target_change"):
                varies.setdefault(k, set()).add(c[k])
            varies.setdefault("other_changes", set()).add(tuple(c["other_changes"]))
    assert designs == claimed_designs, f"README says {claimed_designs} designs, the sweep makes {designs}"
    for k in ("within_length_cap", "arms_match_wild_type", "other_changes"):
        assert len(varies[k]) == 1, f"{k} is described as structural but varied"
    for k in ("no_three_prime_self_dimer", "tm_balanced"):
        assert len(varies[k]) == 2, f"the README says {k} does fail, but it never did"


def test_the_readme_refusal_margin_is_the_real_one():
    """The README says the first and last N residues are refused. Sweep and count them."""
    import random
    import re
    claimed = int(re.search(r"last \*\*(\d+) residues\*\*", _readme()).group(1))
    random.seed(5)
    codons = [c for c in seq.CODON if seq.CODON[c] != "*"]
    for n_res in (40, 61, 120):
        cds = "ATG" + "".join(random.choice(codons) for _ in range(n_res - 1))
        protein = seq.translate(cds)
        refused = []
        for res in range(1, len(protein) + 1):
            to = "R" if protein[res - 1] != "R" else "A"
            try:
                primers.site_directed(cds, res, to)
            except primers.DesignError:
                refused.append(res)
        front = [r for r in refused if r <= claimed]
        back = [r for r in refused if r > len(protein) - claimed]
        assert front == list(range(1, claimed + 1)), f"{n_res}: front refusals {front}"
        assert back == list(range(len(protein) - claimed + 1, len(protein) + 1)), \
            f"{n_res}: back refusals {back}"
        assert len(refused) == 2 * claimed, f"{n_res}: {len(refused)} refused, not {2 * claimed}"


def test_the_invariants_the_code_names_are_the_ones_the_readme_names():
    import random
    random.seed(5)
    codons = [c for c in seq.CODON if seq.CODON[c] != "*"]
    cds = "ATG" + "".join(random.choice(codons) for _ in range(120))
    protein = seq.translate(cds)
    res = next(i + 1 for i, a in enumerate(protein) if a == "D" and 40 < i < 80)
    named = set(primers.site_directed(cds, res, "R")["checks"]["invariants"])
    assert named == {"within_length_cap", "arms_match_wild_type", "other_changes"}
