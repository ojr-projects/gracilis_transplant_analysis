"""Do earlier claims hold? (a) repair figure 4: chaperones, polyamine/SAM; (b) repair SRh: Rh genes; (c) manuscript themes.

Old MAKER ids go to new ids through the lift-over. Rh genes are also found from scratch by Pfam Ammonium_transp.
"""
from common import *

d = genes()
lo = liftover().set_index("maker_gene_id").AgraG_gene_id
F = f"{OLD_ANALYSIS}/4_new_figures"
cols = ["name", "description", "baseMean"] + [f"{a}_{c}" for c in CONTRASTS for a in ("lfc", "padj")] + [f"mean_{g}" for g in GROUPS]
summ = []
for tag, f, fam in [("chaperones", "fig4_chaperone_genes.csv", "family"), ("polyamine_SAM", "fig4d_polyamine_SAM_genes.csv", "enzyme")]:
    o = pd.read_csv(f"{F}/{f}")[["gene", fam, "swissprot_entry", "log2FC_Furnas_vs_Macela", "padj"]]
    o.columns = ["old_id", "family", "swissprot", "old_lfc_DvD", "old_padj_DvD"]
    o["new_id"] = o.old_id.map(lo)
    t = o.merge(d[cols], left_on="new_id", right_index=True, how="left")
    save(t, f"repair_{tag}_genes_new_data.tsv", table=True)
    u = t.dropna(subset=["new_id", "lfc_DvD"]).drop_duplicates("new_id")
    osig, nsig = u.old_padj_DvD < .05, u.padj_DvD < .05
    summ.append(dict(claim=tag, old_genes=len(o), mapped_and_tested=len(u), old_sig=int(osig.sum()), new_sig=int(nsig.sum()),
                     sig_in_both=int((osig & nsig).sum()), sig_both_same_direction=int((osig & nsig & (np.sign(u.old_lfc_DvD) == np.sign(u.lfc_DvD))).sum()),
                     new_sig_up=int((nsig & (u.lfc_DvD > 0)).sum()), new_sig_down=int((nsig & (u.lfc_DvD < 0)).sum()),
                     lfc_pearson=u.old_lfc_DvD.corr(u.lfc_DvD)))
    print(t[["family", "old_id", "new_id", "name", "swissprot", "baseMean", "old_lfc_DvD", "lfc_DvD", "padj_DvD", "lfc_OvO", "padj_OvO", "lfc_VMvVV", "padj_VMvVV", "lfc_MVvMM", "padj_MVvMM"]].round(4).to_string())
summ = pd.DataFrame(summ)
save(summ, "repair_claims_summary.tsv", table=True)
print(summ.to_string())

# KEGG-orthologue view of the same enzymes in the new annotation (catches genes the lift-over cannot)
KO = {"K01581": "ODC", "K01611": "AMD1", "K00797": "spermidine synthase", "K00802": "spermine synthase", "K00789": "MAT",
      "K01251": "AHCY", "K00297": "MTHFR", "K01697": "CBS", "K00772": "MTAP", "K00548": "MTR", "K00544": "BHMT", "K00552": "GNMT",
      "K16548": "OAZ1", "K16614": "OAZ2/3", "K00657": "SSAT", "K13366": "PAOX", "K12259": "SMOX", "K00809": "DHPS", "K06072": "DOHH", "K01476": "arginase"}
k = d.KO.fillna("").str.extractall(r"ko:(K\d+)")[0].reset_index(level=1, drop=True)
k = k[k.isin(KO)].groupby(level=0).agg(",".join)
t = d.loc[k.index, cols].assign(enzyme=[",".join(sorted({KO[x] for x in v.split(",")})) for v in k]).sort_values(["enzyme", "p_DvD" if "p_DvD" in cols else "padj_DvD"])
save(t.reset_index(), "polyamine_SAM_by_KO.tsv", table=True)
print(t[["enzyme", "name", "baseMean", "lfc_DvD", "padj_DvD", "lfc_OvO", "padj_OvO", "lfc_MVvMM", "padj_MVvMM", "lfc_VMvVV", "padj_VMvVV"]].round(4).to_string())

r = d[d.pfam.fillna("").str.contains("Ammonium_transp") | d.name.fillna("").str.match(r"^RH(AG|BG|CG|D|CE)$")]
r = r[cols + ["pfam", "KO", "chrom", "start", "end", "strand", "cds_len", "old_ids", "rescued", "seed_ortholog"]].sort_values(["chrom", "start"])
r["guanylate_cyclase_not_Rh"] = r.pfam.fillna("").str.contains("Guanylate_cyc")
save(r.reset_index(), "rh_genes.tsv", table=True)
nn = tsv(f"{S11}/rna_normalised_counts.tsv", index_col="id")
save(nn.loc[r.index].reset_index(), "rh_genes_by_library.tsv", table=True)
print(r[["baseMean", "chrom", "start", "end", "cds_len", "old_ids", "pfam"]].to_string())
print(nn.loc[r.index].round(0).to_string())
