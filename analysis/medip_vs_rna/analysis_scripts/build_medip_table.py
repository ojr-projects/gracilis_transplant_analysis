"""MeDIP side only: per gene and element, counts, length, CpG, GC, Input, flags -> outputs_raw/medip_table.tsv.gz.

Reads stage 10 counts, the element intervals and the genome. No expression data are read here.
"""
import os
import numpy as np
import pandas as pd

TOPIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(os.path.dirname(TOPIC))
RAW = os.path.join(TOPIC, "outputs_raw")
ELEMENTS = ("promoter", "exon", "intron", "genebody")

sheet = pd.read_csv(f"{REPO}/00_setup/sample_sheet.tsv", sep="\t")
med = sheet[sheet.assay == "MeDIP"].set_index("library")["group"]

saf = pd.read_csv(f"{REPO}/handoff/genome/run_details/features/elements.saf", sep="\t")
by_chrom = dict(tuple(saf.sort_values(["Chr", "GeneID", "Start"], kind="stable").groupby("Chr")))
acc = {}


def scaffold(name, seq):
    """Per element of one scaffold: C, G, CpG, called bases and length over merged intervals."""
    if name not in by_chrom: return
    a = np.frombuffer(seq, "S1")
    C, G = a == b"C", a == b"G"
    cg = np.zeros(len(a), bool); cg[:-1] = C[:-1] & G[1:]
    cum = [np.concatenate([[0], np.cumsum(x, dtype=np.int32)]) for x in (C, G, cg, a != b"N")]
    d = by_chrom[name]
    ids, S, E = d.GeneID.to_numpy(), d.Start.to_numpy() - 1, d.End.to_numpy()
    cut = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1], True])
    for i, j in zip(cut[:-1], cut[1:]):
        iv = []
        for x, y in zip(S[i:j], E[i:j]):                       # merge overlapping pieces
            if iv and x <= iv[-1][1]: iv[-1][1] = max(iv[-1][1], y)
            else: iv.append([x, y])
        iv = np.array(iv)
        acc[ids[i]] = [int((k[iv[:, 1]] - k[iv[:, 0]]).sum()) for k in cum] + [int((iv[:, 1] - iv[:, 0]).sum())]


name, buf = None, []
with open(f"{REPO}/handoff/genome/genome.fa", "rb") as fh:
    for line in fh:
        if line[:1] == b">":
            if name: scaffold(name, b"".join(buf).upper())
            name, buf = line[1:].split()[0].decode(), []
        else:
            buf.append(line.rstrip())
scaffold(name, b"".join(buf).upper())
seq = pd.DataFrame.from_dict(acc, orient="index", columns=["nC", "nG", "nCpG", "called", "length"])
seq[["gene_id", "element"]] = [k.split("|") for k in seq.index]

out = []
flags = pd.read_csv(f"{REPO}/10_MeDIP_counts/results/input_region_flags.tsv", sep="\t")
for el in ELEMENTS:
    t = pd.read_csv(f"{REPO}/10_MeDIP_counts/results/medip_counts_{el}.tsv", sep="\t")
    d = pd.read_csv(f"{REPO}/10_MeDIP_counts/results/dupkept/medip_counts_{el}.tsv", sep="\t")
    t = t.rename(columns=med.to_dict())
    d = d.rename(columns={k: v + "_dup" for k, v in med.items()})
    t = t.merge(d, on="gene_id", validate="1:1")
    t["element"] = el
    out.append(t)
t = pd.concat(out).merge(seq, on=["gene_id", "element"], how="left", validate="1:1")
t = t.merge(flags[["gene_id", "element", "length_bp", "flagged"]], on=["gene_id", "element"], how="left")
assert (t.length == t.length_bp).all(), "element lengths differ from stage 10"
gi = pd.read_csv(f"{REPO}/handoff/genome/gene_info.tsv", sep="\t")
t = t.merge(gi[["gene_id", "chrom", "start", "end", "strand", "cds_len", "n_transcripts"]], on="gene_id", validate="m:1")
t.drop(columns="length_bp").to_csv(f"{RAW}/medip_table.tsv.gz", sep="\t", index=False)
print(t.groupby("element")[["VV", "VM", "MV", "MM", "Input", "length", "nCpG"]].describe(percentiles=[.1, .5, .9]).T.to_string())
