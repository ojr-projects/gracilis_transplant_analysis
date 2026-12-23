"""Gene-level highlights: ranked lists per contrast, response classes, and three checks used in the briefing.

swissprot_old = best Swiss-Prot hit of the overlapping MAKER gene (repair attempt's table), a second opinion on the eggNOG name.
"""
from common import *

d = genes()
nn = tsv(f"{S11}/rna_normalised_counts.tsv", index_col="id")
a = tsv(f"{OLD_ANALYSIS}/2_output_raw/enrichment/gene_annotation.tsv").dropna(subset=["best_hit_entry"]).set_index("gene")
lo = liftover().dropna()
lo["e"] = lo.maker_gene_id.map(a.best_hit_entry + " (" + a.pct_identity.round(0).astype(int).astype(str) + "%)")
d["swissprot_old"] = lo.dropna().groupby("AgraG_gene_id").e.agg(lambda x: "; ".join(list(x)[:2])).reindex(d.index)
keep = ["name", "description", "swissprot_old", "pfam", "baseMean", "expr_pct"] + [f"{k}_{c}" for c in CONTRASTS for k in ("lfc", "padj")] + \
       [f"mean_{g}" for g in GROUPS] + ["min_lib", "libs_ge10", "single_class", "origin_fixed", "rescued", "old_ids"]
L = []
for c in CONTRASTS:
    s = d[d[f"padj_{c}"] < .05]
    for sg, nm in [(1, "up"), (-1, "down")]:
        t = s[np.sign(s[f"lfc_{c}"]) == sg].sort_values(f"p_{c}")
        L.append(t[keep].assign(contrast=c, direction=nm, rank_by_p=range(1, len(t) + 1)).reset_index())
L = pd.concat(L)
save(L[["contrast", "direction", "rank_by_p", "gene"] + keep], "significant_genes_all_contrasts.tsv.gz")
save(L[(L.rank_by_p <= 40)][["contrast", "direction", "rank_by_p", "gene"] + keep], "top_genes_by_contrast.tsv", table=True)
save(d[d.origin_fixed][keep].sort_values("padj_OvO").reset_index(), "origin_only_genes.tsv", table=True)
save(d[d.single_class.eq("destination_both")][keep].sort_values("padj_DvD").reset_index(), "destination_tracking_genes.tsv", table=True)

out = []
# 1. the three interaction (SvC) genes and the largest origin genes, library by library
g = list(d.index[d.padj_SvC < .05]) + ["AgraG018234", "AgraG003087", "AgraG007616", "AgraG010478", "AgraG030209", "AgraG009607", "AgraG002731", "AgraG002962"]
save(nn.loc[g].assign(name=d.name[g]).reset_index(), "interaction_and_origin_genes_by_library.tsv", table=True)
print(nn.loc[g].round(0).astype(int).assign(name=d.name[g]).to_string())
# 2. is the chaperone response larger in Furnas-origin worms?
ch = tsv(os.path.join(OUT, "repair_chaperones_genes_new_data.tsv"))
gs = gene_sets().set_index(["source", "set_id"])
pf = [x for x in gs.loc[("GO", "GO:0006457")].members if x in d.index and d.padj_DvD[x] < .05 and d.lfc_DvD[x] > 0]
v, m = -d.lfc_VMvVV[pf], d.lfc_MVvMM[pf]
out += [("protein-folding genes up at Furnas (DvD)", len(pf)), ("  larger response in Furnas-origin worms", int((v > m).sum())),
        ("  median log2FC, Furnas-origin worms", v.median()), ("  median log2FC, Macela-origin worms", m.median()),
        ("  of these with SvC (interaction) padj < 0.05", int((d.padj_SvC[pf] < .05).sum())), ("  smallest interaction padj", d.padj_SvC[pf].min()),
        ("  with nominal interaction p < 0.05", int((d.p_SvC[pf] < .05).sum()))]
big = ["AgraG002338", "AgraG024944", "AgraG003368", "AgraG003369", "AgraG003279", "AgraG018933", "AgraG018919", "AgraG021196", "AgraG013891", "AgraG017763",
       "AgraG012575", "AgraG026289", "AgraG001960", "AgraG019712", "AgraG026211", "AgraG025167", "AgraG027991", "AgraG025711", "AgraG020438", "AgraG021980"]
save(nn.loc[big].assign(name=d.name[big]).reset_index(), "destination_genes_by_library.tsv", table=True)
print(nn.loc[big].round(0).astype(int).assign(name=d.name[big]).to_string())
# 3. do origin genes sit next to each other (local haplotypes / copy number) more than destination genes?
t = d[d.p_OvO.notna()].sort_values(["chrom", "start"])
mid = (t.start + t.end) / 2
def near(sel, w=50000):
    x = t.loc[sel]; mm = mid.loc[sel]
    n = 0
    for ch_, i in x.groupby("chrom").groups.items():
        p = np.sort(mm.loc[i].to_numpy())
        if len(p) > 1:
            gap = np.diff(p); n += int(((np.r_[np.inf, gap] <= w) | (np.r_[gap, np.inf] <= w)).sum())
    return n / len(x)
rng = np.random.default_rng(1)
for c in ["OvO", "DvD"]:
    s = t.index[t[f"padj_{c}"] < .05]
    r = [near(t.index[rng.choice(len(t), len(s), replace=False)]) for _ in range(500)]
    out += [(f"{c}: fraction of significant genes within 50 kb of another", near(s)), ("  random genes, mean", np.mean(r)), ("  random genes, max of 500", np.max(r))]
o = d[d.padj_OvO < .05]
lowV, lowM = o[["mean_VV", "mean_VM"]].max(axis=1), o[["mean_MV", "mean_MM"]].max(axis=1)
out += [("OvO genes: near-absent (<10% of the other origin's lower group mean) in one origin",
         int(((lowV < .1 * o[["mean_MV", "mean_MM"]].min(axis=1)) | (lowM < .1 * o[["mean_VV", "mean_VM"]].min(axis=1))).sum()))]
gl = set(gs.loc[("GO", "GO:0007283")].members) if ("GO", "GO:0007283") in gs.index else set()
print("spermatogenesis genes among OvO up:", len(gl & set(o.index[o.lfc_OvO > 0])), "of", int((o.lfc_OvO > 0).sum()))
out += [("OvO up genes without any eggNOG description", int((o.lfc_OvO.gt(0) & o.description.isna()).sum())), ("OvO down genes without any eggNOG description", int((o.lfc_OvO.lt(0) & o.description.isna()).sum()))]
# 4. how much larger are destination than origin effects among well expressed genes
w = d[d.baseMean >= 50]
out += [("median |log2FC| all genes baseMean>=50, OvO", w.lfc_OvO.abs().median()), ("median |log2FC| all genes baseMean>=50, DvD", w.lfc_DvD.abs().median())]
q = pd.DataFrame(out, columns=["quantity", "value"])
save(q, "gene_checks.tsv", table=True)
pd.set_option("display.max_colwidth", 100)
print(q.to_string())
