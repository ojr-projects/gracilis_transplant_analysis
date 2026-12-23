"""Supplementary figure: miRNA discovery (stage 05 records, stage 07 counts)."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from nstyle import *

np, pd = s.np, s.pd
S05 = "05_miRNA_prediction"
cur = stage(S05, "curation_summary.tsv", index_col="step")["value"]
n = {k: int(cur[k]) for k in ("candidates_total", "after_rfam_check", "score_ge_4", "conserved_rescue_score_ge_1",
                              "selected_loci", "unique_mature_groups", "conserved_groups", "novel_groups",
                              "emitted_star_arms", "final_mirnas")}
assert n["score_ge_4"] + n["conserved_rescue_score_ge_1"] == n["selected_loci"]
cls = stage("06_miRNA_targets_network", "mirna_classes.tsv", index_col="mirna")
info = stage(S05, "mirna_info.tsv", index_col="id").loc[cls.index]
cnt = stage("07_miRNA_counts", "mirna_counts.tsv", index_col="mirna").loc[cls.index]
mature, cons = cls["arm_type"] == "mature", cls["conservation"] == "conserved"
KIND = (("conserved", mature & cons), ("novel", mature & ~cons), ("star", ~mature))
FILL = {"conserved": dict(facecolor=CONSERVED), "novel": dict(facecolor=NOVEL),
        "star": dict(facecolor="white", edgecolor=s.INK2, linewidth=0.6)}
LABEL = {"conserved": "Mature, conserved", "novel": "Mature, novel", "star": "Star"}
handles = [s.Rectangle((0, 0), 1, 1, label=LABEL[k], **FILL[k]) for k in FILL]

fig = s.plt.figure(figsize=(s.FULL, 172 * s.MM))
W, H = 48, 38

# a: the funnel. Loci first (neutral), then distinct sequences
ax = s.axes_mm(fig, 42, 8, 48, 46)
steps = [("miRDeep2 candidate loci\n(score ≥ 0)", n["candidates_total"]),
         ("No rRNA or tRNA match", n["after_rfam_check"]),
         ("Score ≥ 4, or ≥ 1 with a\nconserved family match", n["selected_loci"]),
         ("Distinct mature arms", n["unique_mature_groups"]),
         ("Mature and star arms", n["final_mirnas"])]
for i, (lab, v) in enumerate(steps):
    if i < 3:
        ax.barh(i, v, 0.62, color="#B9B9B9")
    else:
        left = 0
        for k, w in (("conserved", n["conserved_groups"]), ("novel", n["novel_groups"]), ("star", n["emitted_star_arms"]))[:2 + (i == 4)]:
            ax.barh(i, w, 0.62, left=left, **FILL[k])
            ax.text(left + w / 2, i, w, ha="center", va="center", fontsize=6.5, color="white" if k == "conserved" else s.INK)
            left += w
        assert left == v
    ax.text(v + 20, i, count(v), va="center", fontsize=7)
ax.axhline(2.5, color=s.RULE, lw=0.6, clip_on=False)
ax.text(1370, 2.42, "loci", ha="right", va="bottom", fontsize=6.5, color=s.INK2)
ax.text(1370, 2.58, "sequences", ha="right", va="top", fontsize=6.5, color=s.INK2)
ax.set(xlim=(0, 1370), ylim=(4.6, -0.6), xlabel="Number")
ax.set_yticks(range(5), [x for x, _ in steps])
ax.tick_params(axis="y", length=0)
s.panel_letter(ax, "a", dx_mm=-40)

# b: miRDeep2's own estimate behind the score cut-off
t = stage(S05, "score_table.tsv")
t = t[t["miRDeep2 score"].between(0, 10)].sort_values("miRDeep2 score")
x = t["miRDeep2 score"].to_numpy()
tot = t["novel miRNAs reported by miRDeep2"].to_numpy()
fp = t["novel miRNAs, estimated false positives"].str.split().str[0].astype(int).to_numpy()
ax = s.axes_mm(fig, 116, 8, 60, 46)
ax.bar(x, tot - fp, 0.72, color=REAL)
ax.bar(x, fp, 0.72, bottom=tot - fp, color=CONTROL_LIGHT)
ax.annotate("cut-off", (4, tot[x == 4][0] + 12), (4, 1010), ha="center", fontsize=7,
            arrowprops=dict(arrowstyle="-", lw=0.6, color=s.INK2))
ax.set(xlabel="Minimum miRDeep2 score", ylabel="Hairpin loci reported", ylim=(0, 1200), xticks=range(0, 11))
ax.legend(handles=[s.Rectangle((0, 0), 1, 1, color=CONTROL_LIGHT, label="Estimated false"),
                   s.Rectangle((0, 0), 1, 1, color=REAL, label="Estimated true")], loc="upper right", handlelength=1, handleheight=1)
s.panel_letter(ax, "b")

# c: arm length
ax = s.axes_mm(fig, 16, 70, 70, H)
L = info["sequence"].str.len()
lens = np.arange(18, 30)
for j, (k, m) in enumerate(KIND):
    share = 100 * L[m].value_counts().reindex(lens, fill_value=0) / m.sum()
    assert abs(share.sum() - 100) < 1e-9
    ax.bar(lens + (j - 1) * 0.28, share, 0.26, **FILL[k])
ax.set(xlabel="Arm length (nt)", ylabel="Share of arms (%)", xticks=lens)
ax.legend(handles=handles, loc="upper right", handlelength=1, handleheight=1)
s.panel_letter(ax, "c")

# d: 5' nucleotide
ax = s.axes_mm(fig, 124, 70, 46, H)
SHADE = {"U": "#3A3A3A", "A": "#8A8A8A", "C": "#BFBFBF", "G": "#E4E4E4"}
print("5' nucleotide")
for i, (k, m) in enumerate(KIND):
    share = 100 * info["sequence"][m].str[0].replace("T", "U").value_counts().reindex(list(SHADE)) / m.sum()
    print(" ", k, share.round(1).to_dict())
    left = 0
    for b, v in share.items():
        ax.barh(i, v, 0.62, left=left, color=SHADE[b], edgecolor="white", linewidth=0.8)
        ax.text(left + v / 2, i, f"{v:.0f}", ha="center", va="center", fontsize=6.5,
                color="white" if b == "U" else s.INK)
        if i == 0:
            ax.text(left + v / 2, -0.42, b, ha="center", va="bottom", fontsize=7)
        left += v
ax.set(xlim=(0, 100), ylim=(2.6, -0.75), xlabel="Share of arms by 5′ nucleotide (%)")
ax.set_yticks(range(3), [f"{LABEL[k]}\n(n = {m.sum()})" for k, m in KIND])
ax.tick_params(axis="y", length=0)
s.panel_letter(ax, "d", dx_mm=-27)

# e: abundance
cpm = cnt / cnt.sum() * 1e6
mean = cpm.mean(axis=1)
assert np.allclose(mean, cls["mean_cpm"], atol=1e-3)
ax = s.axes_mm(fig, 16, 124, 70, H)
edges = np.arange(-2.5, 6.01, 0.5)
lx = np.log10(mean.clip(lower=10 ** -2.4))
base = np.zeros(len(edges) - 1)
for k, m in KIND:
    h = np.histogram(lx[m], edges)[0]
    ax.bar(edges[:-1] + 0.25, h, 0.44, bottom=base, **FILL[k])
    base += h
assert base.sum() == len(cls)
ax.axvline(1, color=s.INK2, lw=0.6, ls=(0, (3, 2)))
ax.set(xlabel="Mean abundance (CPM of miRNA reads, 12 libraries)", ylabel="Arms", xlim=(-2.6, 6))
ax.set_xticks(range(-2, 7, 2), ["0.01", "1", "100", "10$^4$", "10$^6$"])
ax.legend(handles=handles, loc="upper right", handlelength=1, handleheight=1)
s.panel_letter(ax, "e")

# f: concentration of the signal
ax = s.axes_mm(fig, 116, 124, 60, H)
top = []
for lib in cpm:
    c = 100 * np.sort(cpm[lib].to_numpy())[::-1].cumsum() / 1e6
    ax.plot(np.arange(1, len(c) + 1), c, color=REAL, lw=0.7, alpha=0.6)
    top.append(c[[0, 9, 49, 99]])
top = np.array(top)
ax.set_xscale("log")
ax.set(xlim=(1, 970), ylim=(0, 101), xlabel="miRNA arms, ranked by abundance", ylabel="Cumulative share of\nmiRNA reads (%)")
ax.set_xticks([1, 10, 100, 970], ["1", "10", "100", "970"])
ax.grid(axis="y", color=s.GRID, lw=0.5)
m10 = top[:, 1].mean()
ax.plot([10], [m10], "o", color=REAL, ms=4, mec="white", mew=0.6)
ax.annotate(f"top 10: {m10:.0f}%", (10, m10), (14, m10 - 22), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.5, color=s.INK2))
s.panel_letter(ax, "f")
s.save(fig, OUT, "supp_mirna_discovery")

a = stage("07_miRNA_counts", "assignment_summary.tsv")
print("top 1/10/50/100 share, mean over libraries:", top.mean(axis=0).round(1), "range top 10", top[:, 1].min().round(1), top[:, 1].max().round(1))
print("most abundant:", (mean / 1e4).nlargest(5).round(1).to_dict())
print("share of miRNA reads:", {k: round(mean[m].sum() / 1e4, 2) for k, m in KIND})
print("median CPM:", {k: round(mean[m].median(), 1) for k, m in KIND}, "CPM>=10:", {k: int((mean[m] >= 10).sum()) for k, m in KIND},
      "zero:", int((mean == 0).sum()))
print("reads assigned:", (100 * a["assigned"].sum() / a["reads_in"].sum()).round(1), a["fraction_assigned"].min(), a["fraction_assigned"].max())
print("length 21-23 nt:", {k: round(100 * L[m].between(21, 23).mean(), 1) for k, m in KIND}, "median", L[mature].median())
f = info["family_source"].fillna("none")
print("family source, mature:", f[mature].value_counts().to_dict(), " families:", info.loc[mature & cons, "family"].nunique())
