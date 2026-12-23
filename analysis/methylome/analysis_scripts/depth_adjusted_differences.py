"""Group differences in occurrence after adjusting for library depth (data for figure 7).

Occurrence p is put on the complementary log-log scale, y = ln(-ln(1 - p)). If reads fall
in a bin as a Poisson process, y = ln(rate) + ln(depth), so depth is an additive offset.
  fixed offset   y - ln(depth)
  fitted slope   y - b ln(depth), one b for all 180 bins, one intercept per bin, least squares
Contrasts are differences of group means of y, divided by ln 2 (log2 units). Both
adjustments subtract one constant per library, so they move each contrast up or down as a
whole and cannot change its shape along the template.
Writes outputs_raw/depth_adjusted_differences.tsv and prints the summaries.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)

MAPPING = os.path.join(s.REPO, "08_MeDIP_mapping", "results", "mapping_summary.tsv")
DEPTH_COLUMN = "nondup_reads"       # MAPQ >= 10 reads, duplicates excluded
LIBRARY = {"VV": "MeDIP_VV_6F", "VM": "MeDIP_VM_10F", "MV": "MeDIP_MV_6M", "MM": "MeDIP_MM_10M"}

# weights on VV, VM, MV, MM; orientation A over B as in figure 3
CONTRASTS = (("OvO", "Origin: (VV, VM) over (MV, MM)", (.5, .5, -.5, -.5)),
             ("DvD", "Destination: (VV, MV) over (VM, MM)", (.5, -.5, .5, -.5)),
             ("SvC", "Change vs Static: (VM, MV) over (VV, MM)", (-.5, .5, .5, -.5)),
             ("interaction", "Interaction: (VV / VM) over (MV / MM)", (1, -1, -1, 1)))
VERSIONS = ("unadjusted", "fixed_offset", "fitted_slope")


def compute():
    occ = s.load_profile("occurrence_profile_by_library.tsv")
    reads = pd.read_csv(MAPPING, sep="\t").set_index("library")[DEPTH_COLUMN]
    p = occ[[LIBRARY[g] for g in s.GROUPS]].to_numpy()
    if not ((p > 0) & (p < 1)).all():
        raise SystemExit("occurrence of 0 or 1: complementary log-log is undefined")
    y = np.log(-np.log(1 - p))
    x = np.log(reads[[LIBRARY[g] for g in s.GROUPS]].to_numpy(float))
    x = x - x.mean()
    slope = (y @ x).sum() / (len(y) * (x @ x))          # per-bin intercepts drop out
    W = np.array([w for _, _, w in CONTRASTS]).T
    adj = {"unadjusted": y, "fixed_offset": y - x, "fitted_slope": y - slope * x}
    out = occ[["bin", "feature", "bin_in_feature"]].copy()
    for v in VERSIONS:
        d = adj[v] @ W / np.log(2)
        for k, (c, _, _) in enumerate(CONTRASTS):
            out[f"{c}_{v}"] = d[:, k]
    return out, y, x, slope, W


def report(t, y, x, slope, W):
    print(f"fitted slope b = {slope:.3f}; per-library mean residual (ln units):",
          dict(zip(s.GROUPS, (y - y.mean(1, keepdims=True) - slope * x).mean(0).round(3))))
    per_bin = (y @ x) / (x @ x)
    print(f"slope fitted bin by bin: min {per_bin.min():.3f}, max {per_bin.max():.3f}")
    f = pd.Categorical(t["feature"], s.KEYS, ordered=True)
    inp = s.load_profile("mean_depth_profile_ncbi_over_input.tsv")[list(s.GROUPS)].to_numpy() @ W
    rows, dev = [], []
    for k, (c, _, _) in enumerate(CONTRASTS):
        cols = [(v, t[f"{c}_{v}"]) for v in VERSIONS] + [("over_input", pd.Series(inp[:, k]))]
        for v, d in cols:
            g = d.groupby(f, observed=False)
            within = np.sqrt(g.var().mean())            # bin-to-bin scatter inside features
            rows.append((c, v, d.mean(), d.std(), d.min(), d.max(), within))
            if v in ("fitted_slope", "over_input"):
                dev.append(((g.mean() - d.mean()) / within).rename(f"{c}_{v}"))
                dev.append((g.mean() - d.mean()).rename(f"{c}_{v}_log2"))
    print(pd.DataFrame(rows, columns=["contrast", "version", "mean", "sd", "min", "max",
                                      "within_feature_sd"]).round(3).to_string(index=False))
    print("feature mean minus template mean (_log2), and the same over within-feature SD")
    print(pd.concat(dev, axis=1).T.round(2).to_string())
    print("correlation over bins of each contrast with mean occurrence (cloglog):",
          {c: round(np.corrcoef(t[f"{c}_unadjusted"], y.mean(1))[0, 1], 2) for c, _, _ in CONTRASTS})


if __name__ == "__main__":
    t, y, x, slope, W = compute()
    report(t, y, x, slope, W)
    t.to_csv(os.path.join(RAW, "depth_adjusted_differences.tsv"), sep="\t", index=False,
             float_format="%.5f")
