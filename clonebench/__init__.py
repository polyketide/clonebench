"""clonebench -- bench calculators for PCR, primer design and cloning, in the standard library only.

Six modules, each usable on its own and each with a `--selftest`:

    clonebench.pcr          melting temperature, annealing temperature, cycling program, reaction mix
    clonebench.primers      site-directed mutagenesis primers, homology arms for overlap cloning
    clonebench.cloning      nanograms to picomoles to copies, insert-to-vector molar ratios
    clonebench.assembly     the predicted product of an overlap assembly
    clonebench.snapgene     read a SnapGene `.dna` file: sequence, topology, features, primers
    clonebench.recommend    a first set of PCR conditions from the primers and the purpose
    clonebench.seq          the shared sequence helpers

Nothing here opens a network connection, and nothing writes to a file you did not name. The models are
models: every melting temperature is a calculation under assumed conditions, every recommendation is a
starting point for a gradient, and every designed primer still needs its reading frame checked by a
person. Each module's docstring says what it cannot do.
"""
__version__ = "0.1.0"

__all__ = ["assembly", "cloning", "pcr", "primers", "recommend", "seq", "snapgene"]
