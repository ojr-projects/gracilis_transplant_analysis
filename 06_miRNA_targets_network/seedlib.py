"""Shared helpers for canonical miRNA seed-site logic (stage 06).

Site definitions (Bartel 2009; TargetScan), mRNA written 5'->3', miRNA nt 1 = 5' end:

    miRNA   3'-...[8][7][6][5][4][3][2][1]-5'
    mRNA    5'-...[c8][c7][c6][c5][c4][c3][c2][A]-3'

    core    = revcomp(miRNA nt 2-7)          (6 nt; "6mer" site)
    m8      = complement of miRNA nt 8        (mRNA base just 5' of the core)
    A1      = 'A' just 3' of the core         (opposite miRNA nt 1, identity not paired)

    8mer     = m8 + core + 'A'
    7mer-m8  = m8 + core      (next base is not A)
    7mer-A1  = core + 'A'     (previous base is not m8)
    6mer     = core only      (recorded optionally, never a network edge)

Every occurrence of the core yields exactly one site, classified by its two flanks,
so an 8mer is never also counted as a 7mer.

Pure standard library so it runs anywhere.
"""
import gzip
import re

_COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
CANONICAL = ("8mer", "7mer-m8", "7mer-A1")


def to_dna(seq):
    return seq.strip().upper().replace("U", "T")


def revcomp(seq):
    return to_dna(seq).translate(_COMP)[::-1]


def seed(mirna_seq):
    """miRNA nt 2-8 (DNA alphabet)."""
    return to_dna(mirna_seq)[1:8]


_NON_ACGT = re.compile(r"[^ACGT]")


def site_keys(mirna_seq):
    """Return (core, m8) for a mature miRNA sequence (nt 2-8 must be A/C/G/T)."""
    m = to_dna(mirna_seq)
    if len(m) < 8:
        raise ValueError(f"miRNA shorter than 8 nt: {mirna_seq}")
    if _NON_ACGT.search(m[1:8]):
        raise ValueError(f"miRNA seed (nt 2-8) has a non-ACGT base: {mirna_seq}")
    return revcomp(m[1:7]), revcomp(m[7])


def site_strings(mirna_seq):
    """The literal mRNA site sequences, for documentation and tests."""
    core, m8 = site_keys(mirna_seq)
    return {"8mer": m8 + core + "A", "7mer-m8": m8 + core, "7mer-A1": core + "A", "6mer": core}


def classify(seq, i, core_len, m8):
    """Classify a core occurrence at 0-based i in seq. Returns (start0, end0_excl, type)."""
    has8 = i > 0 and seq[i - 1] == m8
    hasA = i + core_len < len(seq) and seq[i + core_len] == "A"
    if has8 and hasA:
        return i - 1, i + core_len + 1, "8mer"
    if has8:
        return i - 1, i + core_len, "7mer-m8"
    if hasA:
        return i, i + core_len + 1, "7mer-A1"
    return i, i + core_len, "6mer"


def scan(seq, core, m8, include_6mer=False):
    """Yield (start0, end0_excl, site_type) for every core occurrence in seq (DNA, upper)."""
    i = seq.find(core)
    while i != -1:
        s, e, t = classify(seq, i, len(core), m8)
        if include_6mer or t != "6mer":
            yield s, e, t
        i = seq.find(core, i + 1)


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path):
    """Yield (id, description, sequence). id = first word of the header."""
    name, desc, chunks = None, "", []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    yield name, desc, "".join(chunks)
                parts = line[1:].split(None, 1)
                name = parts[0] if parts else ""
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            elif line:
                chunks.append(line.strip())
    if name is not None:
        yield name, desc, "".join(chunks)


_TX_SUFFIX = re.compile(r"^(.+)\.t\d+$")


def gene_from_header(name, strip_tx_suffix=True):
    if strip_tx_suffix:
        m = _TX_SUFFIX.match(name)
        if m:
            return m.group(1)
    return name


def utr_source(desc):
    m = re.search(r"utr3_source=(\S+)", desc)
    return m.group(1) if m else "NA"


def target_dna(seq):
    """Target sequence for scanning: upper-case DNA, every non-ACGT base (IUPAC codes) -> N, so
    the scanner and the null index treat ambiguity codes identically (never a site base)."""
    return _NON_ACGT.sub("N", to_dna(seq))


def load_targets(path, strip_tx_suffix=True):
    """Return list of (gene_id, source, seq_dna); non-ACGT bases become N."""
    out = []
    for name, desc, seq in read_fasta(path):
        out.append((gene_from_header(name, strip_tx_suffix), utr_source(desc), target_dna(seq)))
    return out


def load_mirnas(path):
    """Return list of (mirna_id, seq_dna); duplicates of id are an error."""
    seen, out = set(), []
    for name, _, seq in read_fasta(path):
        if name in seen:
            raise ValueError(f"duplicate miRNA id {name}")
        seen.add(name)
        out.append((name, to_dna(seq)))
    return out
