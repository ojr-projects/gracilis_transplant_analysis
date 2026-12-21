"""Shared helpers for stage 02: GTF parsing, interval maths, genome access, translation.

Pure standard library so the unit tests run with plain `python3`.

Conventions used everywhere in this module:
- Genomic intervals are (start, end), 1-based inclusive (GTF style), sorted by start.
- Transcript ("tx") coordinates are 0-based half-open offsets along the spliced
  transcript read 5'->3' in the transcript's own orientation.
- Strand '.' is treated as '+' for orientation and replaced by the CDS strand
  wherever a CDS is known (libraries are unstranded).
"""

import bisect
import gzip
import os
import sys
from collections import OrderedDict, defaultdict

STOPS = {"TAA", "TAG", "TGA"}
_COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")

_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k]
         for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def revcomp(s):
    return s.translate(_COMP)[::-1]


def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def flip(strand):
    return {"+": "-", "-": "+"}.get(strand, strand)


# --------------------------------------------------------------------------- intervals

def merge_intervals(ivs, adjacent=True):
    """Merge overlapping (and, if adjacent=True, touching) 1-based inclusive intervals."""
    out = []
    gap = 1 if adjacent else 0
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + gap:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def introns_of(exons):
    return [(exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1)]


def total_len(ivs):
    return sum(e - s + 1 for s, e in ivs)


def clip_intervals(ivs, lo, hi):
    out = []
    for s, e in ivs:
        s2, e2 = max(s, lo), min(e, hi)
        if s2 <= e2:
            out.append((s2, e2))
    return out


def subtract_intervals(ivs, cut):
    """ivs minus cut (both lists of 1-based inclusive intervals)."""
    cut = merge_intervals(cut, adjacent=False)
    out = []
    for s, e in ivs:
        cur = s
        for cs, ce in cut:
            if ce < cur or cs > e:
                continue
            if cs > cur:
                out.append((cur, cs - 1))
            cur = max(cur, ce + 1)
            if cur > e:
                break
        if cur <= e:
            out.append((cur, e))
    return out


def overlaps_any(ivs_a, ivs_b):
    """True if any interval of a overlaps any of b (both sorted)."""
    i = j = 0
    while i < len(ivs_a) and j < len(ivs_b):
        a, b = ivs_a[i], ivs_b[j]
        if a[1] < b[0]:
            i += 1
        elif b[1] < a[0]:
            j += 1
        else:
            return True
    return False


def in_tx_order(segs, strand):
    return list(segs) if strand != "-" else list(reversed(segs))


# --------------------------------------------------------------------------- tx <-> genome

def tx_range_to_genome(exons, strand, a, b):
    """Map tx offsets [a, b) (0-based, 5'->3' in tx orientation) to sorted genomic segments."""
    out = []
    pos = 0
    for s, e in in_tx_order(exons, strand):
        L = e - s + 1
        lo, hi = max(a, pos), min(b, pos + L)
        if lo < hi:
            if strand != "-":
                out.append((s + (lo - pos), s + (hi - pos) - 1))
            else:
                out.append((e - (hi - pos) + 1, e - (lo - pos)))
        pos += L
    return sorted(out)


def genome_to_tx_range(exons, strand, segs):
    """Inverse of tx_range_to_genome for segments lying inside the exons: return (a, b)."""
    lo_g, hi_g = segs[0][0], segs[-1][1]
    off = 0
    a = b = None
    for s, e in in_tx_order(exons, strand):
        if strand != "-":
            if s <= lo_g <= e:
                a = off + (lo_g - s)
            if s <= hi_g <= e:
                b = off + (hi_g - s) + 1
        else:
            if s <= hi_g <= e:
                a = off + (e - hi_g)
            if s <= lo_g <= e:
                b = off + (e - lo_g) + 1
        off += e - s + 1
    if a is None or b is None:
        raise ValueError("segments not inside exons")
    return a, b


def cds_fits(exons, cds):
    """True if the CDS segment chain lies in consecutive exons with identical internal splice sites."""
    if not cds or not exons:
        return False
    c0s = cds[0][0]
    idx = None
    for i, (a, b) in enumerate(exons):
        if a <= c0s <= b:
            idx = i
            break
    if idx is None or idx + len(cds) > len(exons):
        return False
    n = len(cds)
    for k, (cs, ce) in enumerate(cds):
        a, b = exons[idx + k]
        if not (a <= cs and ce <= b):
            return False
        if k > 0 and a != cs:
            return False
        if k < n - 1 and b != ce:
            return False
    return True


# --------------------------------------------------------------------------- transcripts

class Tx:
    __slots__ = ("tid", "gid", "chrom", "strand", "exons", "cds", "attrs", "phase5")

    def __init__(self, tid, gid, chrom, strand, exons, cds=None, attrs=None, phase5=0):
        self.tid, self.gid, self.chrom, self.strand = tid, gid, chrom, strand
        self.exons = list(exons)
        self.cds = list(cds or [])
        self.attrs = dict(attrs or {})
        self.phase5 = phase5  # GTF phase of the 5'-most CDS piece (non-zero: 5'-partial CDS)

    @property
    def start(self):
        return self.exons[0][0]

    @property
    def end(self):
        return self.exons[-1][1]

    @property
    def coding(self):
        return bool(self.cds)

    def tx_len(self):
        return total_len(self.exons)

    def cds_len(self):
        return total_len(self.cds)

    def utr5(self):
        """5'UTR pieces in genomic order."""
        if not self.cds:
            return []
        if self.strand != "-":
            return clip_intervals(self.exons, self.exons[0][0], self.cds[0][0] - 1)
        return clip_intervals(self.exons, self.cds[-1][1] + 1, self.exons[-1][1])

    def utr3(self):
        if not self.cds:
            return []
        if self.strand != "-":
            return clip_intervals(self.exons, self.cds[-1][1] + 1, self.exons[-1][1])
        return clip_intervals(self.exons, self.exons[0][0], self.cds[0][0] - 1)

    def tss(self):
        return self.start if self.strand != "-" else self.end

    def tes(self):
        return self.end if self.strand != "-" else self.start

    def cds_tx_range(self):
        return genome_to_tx_range(self.exons, self.strand, self.cds)

    def copy(self):
        return Tx(self.tid, self.gid, self.chrom, self.strand, self.exons, self.cds, self.attrs,
                  self.phase5)


def parse_attrs(field):
    d = {}
    for part in field.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        eq, sp = part.find("="), part.find(" ")
        if eq > 0 and (sp < 0 or eq < sp):  # GFF3 key=value
            k, v = part.split("=", 1)
            d[k] = v.strip('"')
        elif sp > 0:  # GTF key "value"
            k, v = part.split(" ", 1)
            d[k] = v.strip().strip('"')
    return d


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


EXONIC = {"exon"}
CDS_LIKE = {"CDS", "stop_codon"}
UTR_LIKE = {"five_prime_utr", "three_prime_utr", "5'-UTR", "3'-UTR", "UTR",
            "five_prime_UTR", "three_prime_UTR"}


def read_gtf(path, keep_attrs=("transcript",)):
    """Read a GTF into {tid: Tx}. CDS includes stop_codon features (merged).

    Exons are the merged exon features; when a transcript has no exon features
    the exons are the merged CDS + stop + UTR features. Transcript-level attributes
    (from 'transcript' lines, else the first feature line) are kept in Tx.attrs.
    The phase column of the 5'-most CDS feature is kept in Tx.phase5 (0 if '.').
    """
    rec = OrderedDict()
    with open_text(path) as fh:
        lines = fh.readlines()
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        a = parse_attrs(f[8])
        tid = a.get("transcript_id")
        if not tid:
            continue
        r = rec.get(tid)
        if r is None:
            r = rec[tid] = {"gid": a.get("gene_id", tid), "chrom": f[0], "strands": set(),
                            "exon": [], "cds": [], "utr": [], "attrs": {}, "tline": False,
                            "cdsph": []}
        s, e, ft = int(f[3]), int(f[4]), f[2]
        r["strands"].add(f[6])
        if ft in EXONIC:
            r["exon"].append((s, e))
        elif ft in CDS_LIKE:
            r["cds"].append((s, e))
            if ft == "CDS":
                r["cdsph"].append((s, e, int(f[7]) if f[7] in ("0", "1", "2") else 0))
        elif ft in UTR_LIKE:
            r["utr"].append((s, e))
        if ft in keep_attrs or (ft == "mRNA"):
            r["attrs"] = {k: v for k, v in a.items() if k not in ("gene_id", "transcript_id")}
            r["tline"] = True
        elif not r["tline"] and not r["attrs"]:
            r["attrs"] = {k: v for k, v in a.items()
                          if k not in ("gene_id", "transcript_id", "exon_number", "exon_id")}
    out = OrderedDict()
    for tid, r in rec.items():
        strands = r["strands"] - {"."}
        strand = strands.pop() if len(strands) == 1 else "."
        cds = merge_intervals(r["cds"])
        exons = merge_intervals(r["exon"]) if r["exon"] else merge_intervals(r["cds"] + r["utr"])
        # make sure exons cover the CDS (e.g. stop codon outside exon features)
        if cds and not all(any(a <= s and e <= b for a, b in exons) for s, e in cds):
            exons = merge_intervals(exons + cds)
        if not exons:
            continue
        phase5 = 0
        if r["cdsph"]:
            first = max(r["cdsph"], key=lambda x: x[1]) if strand == "-" else min(r["cdsph"])
            phase5 = first[2]
        out[tid] = Tx(tid, r["gid"], r["chrom"], strand, exons, cds, r["attrs"], phase5)
    return out


def fmt_attrs(pairs):
    return " ".join('%s "%s";' % (k, v) for k, v in pairs if v is not None and v != "")


def write_tx_gtf(fh, tx, source="stage02", extra=None):
    """Minimal GTF for an intermediate file: transcript, exon and CDS (CDS includes stop).

    CDS phases are written from tx.phase5 (phase of the 5'-most piece) onward."""
    base = [("gene_id", tx.gid), ("transcript_id", tx.tid)]
    tattrs = base + sorted((extra or {}).items()) + sorted(tx.attrs.items())
    fh.write("\t".join([tx.chrom, source, "transcript", str(tx.start), str(tx.end), ".", tx.strand,
                        ".", fmt_attrs(tattrs)]) + "\n")
    for s, e in tx.exons:
        fh.write("\t".join([tx.chrom, source, "exon", str(s), str(e), ".", tx.strand, ".",
                            fmt_attrs(base)]) + "\n")
    ph = {}
    cum = 0
    for seg in in_tx_order(tx.cds, tx.strand):
        ph[seg] = tx.phase5 if cum == 0 else (3 - (cum - tx.phase5) % 3) % 3
        cum += seg[1] - seg[0] + 1
    for s, e in tx.cds:
        fh.write("\t".join([tx.chrom, source, "CDS", str(s), str(e), ".", tx.strand, str(ph[(s, e)]),
                            fmt_attrs(base)]) + "\n")


# --------------------------------------------------------------------------- genome

class Genome:
    """FASTA access through a .fai index (built if missing). Caches one scaffold at a time."""

    def __init__(self, path):
        self.path = path
        self.index = OrderedDict()
        fai = path + ".fai"
        if os.path.exists(fai):
            with open(fai) as fh:
                text = fh.read()
        else:
            text = self._build_fai(fai)
        for line in text.splitlines():
            f = line.split("\t")
            self.index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        self.order = {c: i for i, c in enumerate(self.index)}
        self._cache = (None, None)
        self._fh = open(path, "rb")

    def _build_fai(self, fai):
        rows = []
        with open(self.path, "rb") as fh:
            name = None
            offset = 0
            while True:
                line = fh.readline()
                if not line:
                    break
                if line.startswith(b">"):
                    if name is not None:
                        rows.append((name, length, seqoff, lb, lw))
                    name = line[1:].split()[0].decode()
                    length, seqoff, lb, lw = 0, offset + len(line), None, None
                else:
                    if lb is None:
                        lb, lw = len(line.rstrip(b"\r\n")), len(line)
                    length += len(line.rstrip(b"\r\n"))
                offset += len(line)
            if name is not None:
                rows.append((name, length, seqoff, lb or 0, lw or 0))
        text = "".join("%s\t%d\t%d\t%d\t%d\n" % r for r in rows)
        try:
            with open(fai, "w") as out:
                out.write(text)
        except OSError:  # read-only location: keep the index in memory
            pass
        return text

    def length(self, chrom):
        return self.index[chrom][0]

    def chroms(self):
        return list(self.index)

    def _chrom_seq(self, chrom):
        if self._cache[0] != chrom:
            L, off, lb, lw = self.index[chrom]
            nlines = (L // lb + 1) if lb else 0
            self._fh.seek(off)
            raw = self._fh.read(nlines * lw if lb else 0)
            seq = raw.replace(b"\n", b"").replace(b"\r", b"")[:L].decode().upper()
            self._cache = (chrom, seq)
        return self._cache[1]

    def fetch(self, chrom, start1, end1):
        """1-based inclusive."""
        if end1 < start1:
            return ""
        return self._chrom_seq(chrom)[start1 - 1:end1]

    def spliced(self, chrom, segs, strand):
        s = "".join(self.fetch(chrom, a, b) for a, b in segs)
        return revcomp(s) if strand == "-" else s


def chrom_sort_key(order):
    def key(c):
        return (order.get(c, len(order)), c)
    return key


# --------------------------------------------------------------------------- neighbour index

class ObstacleIndex:
    """Other genes' exonic intervals, for clipping a UTR that grows outward from a gene.

    Built from (chrom, start, end, key) intervals, 1-based inclusive: the exons (or, at
    the attach_utrs stage, the CDS pieces) of every gene, either strand. A query asks
    for the first base covered by an interval of any OTHER key (key != exclude) when
    walking outward from `pos` along the genome:

    - first_hit_after(chrom, pos): smallest x > pos with x inside another key's interval
      (pos + 1 if such an interval already overlaps pos + 1, i.e. the neighbour already
      overlaps the end being extended);
    - last_hit_before(chrom, pos): largest x < pos inside another key's interval.

    Only exonic bases are obstacles: a gene nested in a host gene's intron is clipped at
    the host's exons, not at the host's span, and the host is never clipped by a gene
    lying inside its own (CDS) span because only bases beyond `pos` are searched.
    """

    def __init__(self, ivs):
        by = defaultdict(list)
        for c, s, e, k in ivs:
            by[c].append((s, e, k))
        self.by_start = {}
        self.by_end = {}
        for c, lst in by.items():
            a = sorted(lst)
            b = sorted(lst, key=lambda x: (x[1], x[0]))
            maxlen = max(e - s + 1 for s, e, _ in lst)
            self.by_start[c] = ([x[0] for x in a], a, maxlen)
            self.by_end[c] = ([x[1] for x in b], b, maxlen)

    def first_hit_after(self, chrom, pos, exclude=None):
        if chrom not in self.by_start:
            return None
        starts, lst, maxlen = self.by_start[chrom]
        i = bisect.bisect_left(starts, pos + 1 - maxlen)
        while i < len(lst):
            s, e, k = lst[i]
            i += 1
            if k == exclude:
                continue
            if s <= pos:
                if e >= pos + 1:
                    return pos + 1
                continue
            return s
        return None

    def last_hit_before(self, chrom, pos, exclude=None):
        if chrom not in self.by_end:
            return None
        ends, lst, maxlen = self.by_end[chrom]
        i = bisect.bisect_right(ends, pos - 1 + maxlen) - 1
        while i >= 0:
            s, e, k = lst[i]
            i -= 1
            if k == exclude:
                continue
            if e >= pos:
                if s <= pos - 1:
                    return pos - 1
                continue
            return e
        return None
