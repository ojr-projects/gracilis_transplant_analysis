"""Figure 7: the group differences of figure 3 after adjusting for library depth.

Occurrence p is put on the complementary log-log scale, y = ln(-ln(1 - p)). If reads fall
in a bin as a Poisson process, y = ln(rate) + ln(depth), so depth is an additive offset.
  fixed offset   y - ln(depth)
  fitted slope   y - b ln(depth), one b for all 180 bins, one intercept per bin, least squares
Contrasts are differences of group means of y, divided by ln 2 (log2 units). Both
adjustments subtract one constant per library, so they move each contrast up or down as a
whole and cannot change its shape along the template.
Writes the figure and depth_adjusted_differences.tsv, and prints the summaries.
"""
import sys

sys.dont_write_bytecode = True      # keep this directory flat
import os

import numpy as np
import pandas as pd

import style as s

MAPPING = os.path.join(s.REPO, "08_MeDIP_mapping", "results", "mapping_summary.tsv")
DEPTH_COLUMN = "nondup_reads"       # MAPQ >= 10 reads, duplicates excluded
LIBRARY = {"VV": "MeDIP_VV_6F", "VM": "MeDIP_VM_10F", "MV": "MeDIP_MV_6M", "MM": "MeDIP_MM_10M"}

# weights on VV, VM, MV, MM; orientation A over B as in figure 3
CONTRASTS = (("OvO", "Origin: (VV, VM) over (MV, MM)", (.5, .5, -.5, -.5)),
             ("DvD", "Destination: (VV, MV) over (VM, MM)", (.5, -.5, .5, -.5)),
             ("SvC", "Change vs Static: (VM, MV) over (VV, MM)", (-.5, .5, .5, -.5)),
             ("interaction", "Interaction: (VV / VM) over (MV / MM)", (1, -1, -1, 1)))
VERSIONS = (("unadjusted", "Unadjusted", dict(color="#9A9A9A", lw=0.8)),
            ("fixed_offset", "Fixed offset (slope 1)", dict(color="#B5468B", lw=s.LW)),
            ("fitted_slope", "Fitted slope", dict(color=s.INK, lw=s.LW)))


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
    for v, _, _ in VERSIONS:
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
        cols = [(v, t[f"{c}_{v}"]) for v, _, _ in VERSIONS] + [("over_input", pd.Series(inp[:, k]))]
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
    t.to_csv(os.path.join(s.HERE, "depth_adjusted_differences.tsv"), sep="\t", index=False,
             float_format="%.5f")

    fig = s.plt.figure(figsize=(s.FULL, 126 * s.MM))
    for k, (c, note, _) in enumerate(CONTRASTS):
        ax = s.axes_mm(fig, 20, 14 + 27 * k, 154, 21)
        ax.axhline(0, color=s.INK2, lw=0.6, zorder=1)
        for v, _, st in VERSIONS:
            s.template_line(ax, t[f"{c}_{v}"], **st)
        ax.set_ylim(-0.6, 0.6)                          # as figure 3
        ax.set_yticks([-0.5, 0, 0.5])
        lo, hi = t.filter(regex=f"^{c}_").min().min(), t.filter(regex=f"^{c}_").max().max()
        if lo < -0.6 or hi > 0.6:
            raise SystemExit(f"{c}: values {lo:.2f} to {hi:.2f} leave the axis")
        ax.set_ylabel("log$_2$ difference\n(cloglog scale)")
        ax.yaxis.set_label_coords(-0.052, 0.5)
        last = k == len(CONTRASTS) - 1
        s.template_axis(ax, names=last)
        if not last:
            ax.spines["bottom"].set_visible(False)
        s.panel_note(ax, note)
        s.panel_letter(ax, "abcd"[k], dx_mm=-18)
    fig.legend(handles=[s.Line2D([], [], label=l, **st) for _, l, st in VERSIONS], ncol=3,
               loc="upper left", bbox_to_anchor=(20 / 180, 1 - 2 / 126), borderaxespad=0,
               borderpad=0, handlelength=2.6, columnspacing=2)
    s.save(fig, "fig7_group_differences_depth_adjusted")
