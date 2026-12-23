"""Occurrence at a common library depth (data for figures 3b, S10 and S12).

Adjustment: the fitted-slope version of depth_adjusted_differences.py. y = ln(-ln(1 - p)) minus
slope x (ln depth - mean ln depth), turned back into a fraction, so every library is shown at the
geometric mean depth. The slope is fitted on the 180 template bins; the intron table uses the same one.
Odds ratios follow stage 09 ((nonzero + 0.5) / (zero + 0.5), counts summed over a group's libraries)
and the unadjusted ones are checked against its table.

Read thinning: if n reads of a library hit a gene, a random fraction q of its reads leaves at least one
with probability 1 - (1 - q)^n. Averaged over genes this is the expected result of down-sampling, taken
from the stage 10 counts. It has no fitted parameter; no reads were actually down-sampled.
Writes four tables to outputs_raw/ and prints the summaries.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import depth_adjusted_differences as d
import style as s

RAW, OUT = s.topic_dirs(__file__)
G = list(s.GROUPS)
LIBS = [d.LIBRARY[g] for g in G]
ELEMENTS = ("promoter", "exon", "intron", "genebody")
COUNTS = os.path.join(s.REPO, "10_MeDIP_counts", "results", "medip_counts_{}.tsv")
CONTRASTS = [c for c, _, _ in d.CONTRASTS]


def reads():
    return pd.read_csv(d.MAPPING, sep="\t").set_index("library")[d.DEPTH_COLUMN][LIBS].to_numpy(float)


def adjust(p, slope, x):
    return 1 - np.exp(-np.exp(np.log(-np.log(1 - p)) - slope * x))


def odds_ratios(p, n):
    """bin x contrast log2 odds ratios from occurrence p (bin x library) and genes per bin n."""
    nz = p * n[:, None]
    z = n[:, None] - nz
    lo = lambda *k: np.log2((nz[:, k].sum(1) + .5) / (z[:, k].sum(1) + .5))
    VV, VM, MV, MM = range(4)
    return np.column_stack([lo(VV, VM) - lo(MV, MM), lo(VV, MV) - lo(VM, MM), lo(VM, MV) - lo(VV, MM),
                            lo(VV) - lo(VM) - lo(MV) + lo(MM)])


def template():
    """(profile table, odds-ratio table, slope, x)."""
    _, y, x, slope, W = d.compute()
    t = s.load_profile("odds_ratios_ncbi.tsv")
    n = np.column_stack([t[f"nonzero_{g}"] + t[f"zero_{g}"] for g in G])
    if (n != n[:, :1]).any():
        raise SystemExit("libraries differ in represented genes")
    p = np.column_stack([t[f"nonzero_{g}"] for g in G]) / n
    a = adjust(p, slope, x)
    prof, ors = t[["bin", "feature", "bin_in_feature"]].copy(), t[["bin", "feature", "bin_in_feature"]].copy()
    for k, g in enumerate(G):
        prof[f"{g}_observed"], prof[f"{g}_common_depth"] = p[:, k], a[:, k]
    u, v = odds_ratios(p, n[:, 0]), odds_ratios(a, n[:, 0])
    want = t[["log2OR_OvO", "log2OR_DvD", "log2OR_SvC", "log2ROR_interaction"]].to_numpy()
    if np.abs(u - want).max() > 2e-5:
        raise SystemExit(f"unadjusted odds ratios differ from stage 09 by {np.abs(u - want).max():.2g}")
    inp = s.load_profile("mean_depth_profile_ncbi_over_input.tsv")[G].to_numpy() @ W
    for k, c in enumerate(CONTRASTS):
        ors[f"{c}_unadjusted"], ors[f"{c}_common_depth"], ors[f"{c}_over_input"] = u[:, k], v[:, k], inp[:, k]
    return prof, ors, slope, x


def intron(slope, x):
    t = s.load("intron3p_occurrence_ncbi.tsv")
    if list(t["dist_to_3ss"]) != list(range(200, 0, -1)):
        raise SystemExit("intron3p table: expected 200 positions, 5' to 3'")
    p = t[G].to_numpy()
    a = adjust(p, slope, x)
    y = np.log(-np.log(1 - p))
    out = t[["pos", "dist_to_3ss"]].copy()
    for k, g in enumerate(G):
        out[f"{g}_observed"], out[f"{g}_common_depth"] = p[:, k], a[:, k]
    out["Input_observed"] = t["Input"]
    for g in (*G, "Input"):                     # log2 rise of -ln(1 - p), the read rate, from 200 bp
        r = -np.log(1 - t[g])
        out[f"{g}_log2_rise"] = np.log2(r / r.iloc[0])
    print("slope fitted on the intron positions alone:", round((y @ x).sum() / (len(y) * (x @ x)), 3))
    return out


def thinning():
    """Fraction of genes with at least one read: observed, and expected if MM (or any library) is thinned."""
    N, rows, curve = reads(), [], []
    for e in ELEMENTS:
        c = pd.read_csv(COUNTS.format(e), sep="\t")[LIBS].to_numpy()
        f = lambda k, m: (1 - (1 - m / N[k]) ** c[:, k]).mean()         # library k at depth m
        low = np.array([f(k, N.min()) for k in range(4)])
        for k, g in enumerate(G):
            rows.append(dict(element=e, group=g, reads=N[k], genes=len(c), observed=(c[:, k] > 0).mean(),
                             MM_thinned_to_this_depth=f(3, N[k]), this_thinned_to_VV_depth=low[k]))
        curve += [dict(element=e, reads=m, expected=f(3, m)) for m in np.linspace(1e6, N[3], 60)]
    return pd.DataFrame(rows), pd.DataFrame(curve)


def main():
    prof, ors, slope, x = template()
    intr = intron(slope, x)
    pts, curve = thinning()
    for n, t in (("occurrence_common_depth", prof), ("occurrence_odds_ratios_common_depth", ors),
                 ("intron_3prime_common_depth", intr), ("occurrence_vs_reads", pts), ("occurrence_vs_reads_curve", curve)):
        t.to_csv(os.path.join(RAW, n + ".tsv"), sep="\t", index=False, float_format="%.6g")
    print(f"slope {slope:.3f}; common depth {np.exp(np.log(reads()).mean()) / 1e6:.3f} M reads")
    for n, t in (("template", prof), ("intron 3'", intr)):
        for v in ("observed", "common_depth"):
            p = t[[f"{g}_{v}" for g in G]].to_numpy()
            print(f"{n} {v}: mean {p.mean(0).round(4)}, spread max-min: mean {np.ptp(p, 1).mean():.4f}, max {np.ptp(p, 1).max():.4f}"
                  f"; first {p[0].round(3)}, last {p[-1].round(3)}, max {p.max(0).round(3)}")
    print("template feature means, observed\n", prof.groupby("feature", sort=False)[[f"{g}_observed" for g in G]].mean().round(3))
    r = ors.drop(columns=["bin", "feature", "bin_in_feature"])
    print("odds ratios, log2\n", r.agg(["mean", "std", "min", "max"]).T.round(3).to_string())
    print("feature means, log2\n", ors.groupby("feature", sort=False)[list(r.filter(like="common"))].mean().round(3).to_string())
    print("intron rise, log2, 200 bp to maximum:", intr.filter(like="rise").max().round(3).to_dict())
    print(pts.round(4).to_string())


if __name__ == "__main__":
    main()
