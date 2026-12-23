"""Library-level check of the main messages: one score per module and RNA library, tested on the 12 libraries.

Score = mean over the module's genes (baseMean >= 10) of the gene's z-scored log2(normalised count + 1).
Tests: ordinary least squares on the four group means, the same contrast weights as stage 11, 8 residual df.
This treats the library as the unit of replication, so it needs no assumption about inter-gene correlation. It asks a
different question from CAMERA (does the module shift at all, not does it shift more than other genes) and the modules
were chosen after seeing the enrichments, so its p-values are descriptive.
"""
from scipy import stats

from common import *

d = genes()
n = tsv(f"{S11}/rna_normalised_counts.tsv", index_col="id")
libs = list(n.columns)
grp = [x.split("_")[1] for x in libs]
z = np.log2(n[d.baseMean.reindex(n.index) >= 10] + 1)
z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0).dropna()
gs = gene_sets().set_index(["source", "set_id"])
S = lambda src, sid: list(gs.loc[(src, sid)].members)
has = lambda rx, col="pfam": list(d.index[d[col].fillna("").str.contains(rx, regex=True, case=False)])

M = {
    "protein folding (GO:0006457)": S("GO", "GO:0006457"),
    "HSP70 family (Pfam)": S("Pfam", "HSP70"), "HSP90 family (Pfam)": S("Pfam", "HSP90"),
    "small HSPs (Pfam HSP20)": S("Pfam", "HSP20"), "BAG co-chaperones (Pfam)": S("Pfam", "BAG"),
    "EGR transcription factors (Pfam DUF3446)": S("Pfam", "DUF3446"),
    "cytosolic ribosome (GO:0022626)": S("GO", "GO:0022626"),
    "mitochondrial ribosome (GO:0005761)": S("GO", "GO:0005761"),
    "respiratory chain complex (GO:0098803)": S("GO", "GO:0098803"),
    "glutathione metabolism (GO:0006749)": S("GO", "GO:0006749"),
    "aldo/keto reductases (Pfam)": S("Pfam", "Aldo_ket_red"),
    "SOX / HMG-box_2 (Pfam)": S("Pfam", "HMG_box_2"), "PARP-domain (Pfam)": S("Pfam", "PARP"),
    "Toll-like receptor pathway (map04620)": S("KEGG", "map04620"),
    "RIG-I-like receptor pathway (map04622)": S("KEGG", "map04622"),
    "collagens (Pfam Collagen)": S("Pfam", "Collagen"),
    "cytochrome P450 (Pfam p450)": S("Pfam", "p450"),
    "steroid hormone biosynthesis (map00140)": S("KEGG", "map00140"),
    "ketone bodies (retired map00072)": S("KEGG", "map00072"),
    "axoneme assembly (GO:0035082)": S("GO", "GO:0035082"),
    "intraciliary transport (GO:0042073)": S("GO", "GO:0042073"),
    "meiosis I (GO:0007127)": S("GO", "GO:0007127"),
    "spermatid development (GO:0007286)": S("GO", "GO:0007286"),
    "piRNA processing (GO:0034587)": S("GO", "GO:0034587"),
    "proteasome (map03050)": S("KEGG", "map03050"),
    "chromosome segregation (GO:0098813)": S("GO", "GO:0098813"),
    "nuclear pore (GO:0005643)": S("GO", "GO:0005643"),
    "DNA replication (map03030)": S("KEGG", "map03030"),
    "circulatory system development (GO:0072359)": S("GO", "GO:0072359"),
    "epithelium development (GO:0060429)": S("GO", "GO:0060429"),
    "neuron development (GO:0048666)": S("GO", "GO:0048666"),
    "response to heat (GO:0009408)": S("GO", "GO:0009408"),
    "monoatomic ion transport (GO:0006811)": S("GO", "GO:0006811"),
    "extracellular globins, highly expressed": ["AgraG028475", "AgraG020954", "AgraG028213"],
}
W = {"SvC": dict(VM=.5, MV=.5, VV=-.5, MM=-.5), "OvO": dict(VV=.5, VM=.5, MV=-.5, MM=-.5),
     "DvD": dict(VV=.5, MV=.5, VM=-.5, MM=-.5), "VMvVV": dict(VM=1, VV=-1), "MVvMM": dict(MV=1, MM=-1)}
sc, rows = {}, []
for k, g in M.items():
    g = [x for x in g if x in z.index]
    s = z.loc[g].mean()
    sc[k] = s
    mu = s.groupby(grp).mean()
    s2 = ((s.to_numpy() - mu.reindex(grp).to_numpy()) ** 2).sum() / 8
    r = {"module": k, "genes": len(g), "genes_median_baseMean": d.baseMean[g].median()}
    for c, w in W.items():
        e = sum(mu[a] * b for a, b in w.items())
        t = e / np.sqrt(s2 * sum(b * b for b in w.values()) / 3)
        l = d.loc[g, f"lfc_{c}"]
        r |= {f"{c}_median_lfc": l.median(), f"{c}_frac_up": (l > 0).mean(), f"{c}_t": t, f"{c}_p": 2 * stats.t.sf(abs(t), 8)}
        r[f"{c}_n_sig"] = int((d.loc[g, f"padj_{c}"] < .05).sum())
    rows.append(r)
sc = pd.DataFrame(sc).T
sc.index.name = "module"
save(sc.reset_index(), "module_scores_by_library.tsv")
t = pd.DataFrame(rows)
save(t, "module_library_tests.tsv", table=True)
co = sc.T.corr()
save(co.reset_index(), "module_score_correlation.tsv")
# Does the origin difference stand once the libraries' germline (meiosis) score is held constant?
germ = sc.loc["meiosis I (GO:0007127)"].astype(float)
o = np.array([.5 if x[0] == "V" else -.5 for x in grp]); de = np.array([.5 if x[1] == "V" else -.5 for x in grp])
rows = []
for k in sc.index:
    y = sc.loc[k].astype(float).to_numpy()
    for lab, X in [("origin + destination", [o, de]), ("origin + destination + germline score", [o, de, germ.to_numpy()])]:
        if k.startswith("meiosis") and len(X) == 3:
            continue
        A = np.column_stack([np.ones(12)] + X)
        b, *_ = np.linalg.lstsq(A, y, rcond=None)
        df = 12 - A.shape[1]
        v = ((y - A @ b) ** 2).sum() / df * np.linalg.inv(A.T @ A)
        for i, nm in [(1, "origin"), (2, "destination")]:
            tt = b[i] / np.sqrt(v[i, i])
            rows.append((k, lab, nm, b[i], tt, 2 * stats.t.sf(abs(tt), df)))
ga = pd.DataFrame(rows, columns=["module", "model", "effect", "estimate", "t", "p"])
save(ga, "module_tests_germline_adjusted.tsv", table=True)
pd.set_option("display.width", 250, "display.max_columns", 50, "display.max_colwidth", 45)
print(t[["module", "genes"] + [f"{c}_{x}" for c in ["SvC", "OvO", "DvD"] for x in ["median_lfc", "p", "n_sig"]]].round(4).to_string())
print(sc.round(2).to_string())
print(co.loc["meiosis I (GO:0007127)"].round(2).to_string())

print(ga[ga.effect == "origin"].pivot(index="module", columns="model", values="p").round(4).to_string())
