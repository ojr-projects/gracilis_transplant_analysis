"""Data for figure 8: per-gene MeDIP, Input and CpG content on the stage 09 template.

Imported by fig8_expression_deciles_cpg_normalised.py; run alone it builds the cache and does the
checks. Rebuilds the per-gene ("bygene") decile model of stage 09 from the per-gene
profiles, and CpG counts per gene and bin from the genome with stage 09's own binning
functions, because the stage 09 per-gene CpG table holds observed/expected ratios only.
Every rebuilt quantity is checked against the stage 09 tables; a mismatch stops the run.
CpG counts are cached in outputs_raw/cpg_counts.npz (not committed).
"""
import hashlib
import os
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)

STAGE09 = os.path.join(s.REPO, "09_methylome_models")
RESULTS = os.path.join(STAGE09, "results")
PROFILES = os.path.join(s.REPO, "handoff", "methylome", "run_details", "per_gene_profiles")
GENOME = os.path.join(s.REPO, "handoff", "genome", "genome.fa")
FEATURE_BEDS = os.path.join(s.REPO, "handoff", "genome", "run_details", "features")
CACHE = os.path.join(RAW, "cpg_counts.npz")
IP = ("MeDIP_MV_6M", "MeDIP_VV_6F", "MeDIP_MM_10M", "MeDIP_VM_10F")
INPUT = "MeDIP_Input"
HALF_WINDOW = 100                   # bp each side: 201 bp, about one extended read (200 bp)

sys.path.insert(0, STAGE09)
import renoo2                       # noqa: E402  (stage 09 binning, imported read-only)


def check(name, got, want, rtol=0, atol=0):
    got, want = np.asarray(got, float), np.asarray(want, float)
    d = np.nanmax(np.abs(got - want))
    ok = np.allclose(got, want, rtol=rtol, atol=atol, equal_nan=True)
    print(f"check {name}: largest difference {d:.2g} ->", "ok" if ok else "MISMATCH")
    if not ok:
        raise SystemExit(1)


def fasta_index(path):
    t = pd.read_csv(path + ".fai", sep="\t", header=None,
                    names=["chrom", "length", "offset", "bases", "width"])
    return t.set_index("chrom")


def fetch(fh, rec, lo, hi):
    a = rec.offset + lo // rec.bases * rec.width + lo % rec.bases
    b = rec.offset + hi // rec.bases * rec.width + hi % rec.bases
    fh.seek(int(a))
    seq = np.frombuffer(fh.read(int(b - a)).upper(), dtype="S1")
    return seq[(seq != b"\n") & (seq != b"\r")]


def count_cpg(genes_order):
    """gene x 180: CpGs in the bin, bin length, and CpG per bp in the 201 bp window around
    each base averaged over the bin, the per-gene o/e (for checking), and C and G counts."""
    md5 = hashlib.md5()
    for f in sorted(os.listdir(FEATURE_BEDS)):
        if f.endswith(".bed"):
            md5.update(open(os.path.join(FEATURE_BEDS, f), "rb").read())
    want = dict(l.split("\t")[:2] for l in open(os.path.join(RESULTS, "cpg_inputs.txt")).read().splitlines())
    if md5.hexdigest() != want["features_md5"] or os.path.getsize(GENOME) != int(want["genome"].split()[0]):
        raise SystemExit("feature BEDs or genome differ from those stage 09 used")
    genes = renoo2.read_features(FEATURE_BEDS)
    row = {g: i for i, g in enumerate(genes_order)}
    feats = ["promoter1k"] + renoo2.TEMPLATE[1:]
    out = np.full((6, len(row), s.NBINS), np.nan)     # n_cpg, length, window density, o/e, n_c, n_g
    fai, h = fasta_index(GENOME), HALF_WINDOW
    with open(GENOME, "rb") as fh:
        for chrom, glist in renoo2.chrom_tasks(genes):
            rec = fai.loc[chrom]
            seq = fetch(fh, rec, 0, rec.length)
            c, g = seq == b"C", seq == b"G"
            cg = np.append(c[:-1] & g[1:], False)
            cs = np.concatenate([[0], np.cumsum(cg)])
            x = np.arange(len(seq))
            a, b = np.maximum(x - h, 0), np.minimum(x + h + 1, len(seq))
            tracks = np.vstack([c, g, cg, (cs[b] - cs[a]) / (b - a)]).astype(float)
            for name, r in glist:
                for j, f in enumerate(feats):
                    pieces = [(p, min(q, len(seq))) for p, q in r.get(f, []) if p < len(seq)]
                    if not pieces:
                        continue
                    v = renoo2.extract(tracks, 0, pieces, r["strand"])
                    if v.shape[1] < renoo2.MIN_LEN[f]:
                        continue
                    n, w = renoo2.bin_integrals(v)
                    k = slice(j * s.NB, (j + 1) * s.NB)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        oe = np.where(n[0] * n[1] > 0, n[2] * w / (n[0] * n[1]), np.nan)
                    out[:, row[name], k] = n[2], np.full(s.NB, w), n[3] / w, oe, n[0], n[1]
    return out


def load():
    """dict: ip, input (gene x 180 CPM depth), n_cpg, length, window (CpG per bp), decile
    (gene x 9; 0 = not in a decile), and the pseudocount terms."""
    settings = {}
    for l in open(os.path.join(s.MODELS, "over_input_settings.txt")):
        k, *v = l.rstrip("\n").split("\t")
        settings[(k, v[0]) if k == "global_mean_depth" else k] = float(v[-1]) if k != "input_libraries" else v[-1]
    f = settings["pseudocount_fraction_of_global_mean"]

    dep = {l: pd.read_csv(os.path.join(PROFILES, f"{l}.depth.tsv.gz"), sep="\t", index_col=0)
           for l in (*IP, INPUT)}
    genes = dep[IP[0]].index
    cols = [f"{k}_{b:02d}" for k in s.KEYS for b in range(1, s.NB + 1)]
    for l, t in dep.items():
        if list(t.columns) != cols or set(t.index) != set(genes):
            raise SystemExit(f"{l}: unexpected columns or genes")
        dep[l] = t.reindex(genes).to_numpy()
    d = dict(genes=genes, ip=np.mean([dep[l] for l in IP], axis=0), input=dep[INPUT],
             ip_pc=f * np.mean([settings["global_mean_depth", l] for l in IP]),
             input_pc=f * settings["global_mean_depth", INPUT],
             min_support=settings["min_input_support_nonzero_genebins"])

    # expression: mean median-of-ratios count over the 12 RNA libraries (stage 09 function)
    sheet = renoo2.read_sheet(os.path.join(s.REPO, "00_setup", "sample_sheet.tsv"))
    expr = renoo2.expression_means(os.path.join(s.REPO, "04_RNAseq_counts_isoforms", "results",
                                                "rna_counts.tsv"), sheet, "mor").reindex(genes)
    d["decile"] = np.zeros((len(genes), len(s.KEYS)), int)
    for j in range(len(s.KEYS)):        # genes that have the feature, ties by gene ID
        t = pd.DataFrame({"g": genes, "e": expr.to_numpy()})
        t = t[~np.isnan(dep[IP[0]][:, j * s.NB]) & t["e"].notna()]
        t = t.sort_values("g", kind="stable").sort_values("e", kind="stable")
        wid = len(t) // 10              # the remainder, at the top, is left out as in stage 09
        d["decile"][t.index[:10 * wid], j] = np.repeat(np.arange(1, 11), wid)

    if os.path.exists(CACHE):
        z = np.load(CACHE)["x"]
    else:
        z = count_cpg(genes)
        np.savez_compressed(CACHE, x=z)
    d["n_cpg"], d["length"], d["window"], oe, d["n_c"], d["n_g"] = z

    # ---- checks against stage 09
    n = s.load("expr_decile_n_bygene.tsv")[s.KEYS].to_numpy()
    check("genes per decile", [[(d["decile"][:, j] == i).sum() for j in range(9)] for i in s.DECILES], n)
    want = s.load("expr_decile_over_input_bygene.tsv")
    got = [cell_means(d, i) for i in s.DECILES]
    check("decile over Input, log2", np.concatenate([log2_ratio(d, *g) for g in got]),
          want["log2_ip_over_input"], atol=2e-5)
    b = pd.read_csv(os.path.join(RESULTS, "cpg_bin_sums.tsv"), sep="\t")
    b = b[b["set"] == "main"]
    check("CpGs per bin, all genes", np.nansum(d["n_cpg"], 0), b["sum_CpG"], rtol=1e-8)
    check("bp per bin, all genes", np.nansum(d["length"], 0), b["sum_len"], rtol=1e-8)
    t = pd.read_csv(os.path.join(RESULTS, "cpg_oe.tsv.gz"), sep="\t", index_col=0).reindex(genes)
    t = t.to_numpy()                    # relative: written with 4 significant digits
    check("CpG o/e per gene and bin (relative)", np.where(t > 0, oe / np.where(t > 0, t, 1), oe + 1),
          np.where(np.isnan(t), np.nan, 1), atol=6e-4)
    return d


def rows_of(d, decile):
    """gene x 180 mask: gene belongs to the decile for that bin's feature."""
    return np.repeat(d["decile"] == decile, s.NB, axis=1)


def cell_means(d, decile):
    m = rows_of(d, decile)
    return [np.nanmean(np.where(m, d[k], np.nan), axis=0) for k in ("ip", "input")]


def log2_ratio(d, ip, inp):
    """Stage 09 rule: each mean depth gets 5% of its own global mean before the ratio."""
    return np.log2((ip + d["ip_pc"]) / (inp + d["input_pc"]))


if __name__ == "__main__":
    load()
