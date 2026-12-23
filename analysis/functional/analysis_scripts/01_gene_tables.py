"""Gene-level tables behind Figure 4a, c, d, the body-surface figure and the polyamine/SAM figure."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from common import *

d, n = genes(), counts()
# the gene master must still be stage 11's
for c in CONTRASTS:
    t = tsv(os.path.join(S11, f"rna_{c}.tsv"), index_col="id").reindex(d.index)
    assert np.allclose(t.log2FC, d[f"lfc_{c}"], rtol=1e-3, atol=1e-4, equal_nan=True), c
    assert ((t.padj < ALPHA) == (d[f"padj_{c}"] < ALPHA)).all(), c
d["family"] = chaperone_family(d)

# a: response to Furnas soil, by origin. VMvVV is Macela over Furnas soil, so its sign is flipped.
t = d[d.p_VMvVV.notna() & d.p_MVvMM.notna()]
a = pd.DataFrame({"name": t.name, "family": t.family, "lfc_furnas_origin": -t.lfc_VMvVV, "lfc_macela_origin": t.lfc_MVvMM,
                  "sig_furnas_origin": t.padj_VMvVV < ALPHA, "sig_macela_origin": t.padj_MVvMM < ALPHA})
# shrunken fold changes (stage 11, log2FC_shrunk) for display: noisy low-count genes are pulled towards zero
a["shrunk_furnas_origin"] = -tsv(os.path.join(S11, "rna_VMvVV.tsv"), index_col="id").log2FC_shrunk.reindex(a.index)
a["shrunk_macela_origin"] = tsv(os.path.join(S11, "rna_MVvMM.tsv"), index_col="id").log2FC_shrunk.reindex(a.index)
a["sig_both"] = a.sig_furnas_origin & a.sig_macela_origin
a["same_direction"] = np.sign(a.lfc_furnas_origin) == np.sign(a.lfc_macela_origin)
save(a.reset_index(), "two_transplants.tsv.gz")
b = a[a.sig_both]
k = a[a.family.notna()]
save(pd.DataFrame([
    ("genes tested in both", len(a)), ("significant in both", len(b)),
    ("significant in both, same response to soil", int(b.same_direction.sum())),
    ("  higher in Furnas soil", int((b.lfc_macela_origin > 0).sum())),
    ("  lower in Furnas soil", int((b.lfc_macela_origin < 0).sum())),
    ("  median ratio, Furnas-origin over Macela-origin response", round((b.lfc_furnas_origin / b.lfc_macela_origin).median(), 3)),
    ("chaperone genes tested in both", len(k)), ("chaperone genes significant in both", int(k.sig_both.sum())),
    ("  of which higher in Furnas soil", int((k.sig_both & (k.lfc_macela_origin > 0)).sum())),
    ("Pearson r, significant in both", round(b.lfc_furnas_origin.corr(b.lfc_macela_origin), 3)),
    ("significant in one transplant only", int((a.sig_furnas_origin ^ a.sig_macela_origin).sum())),
    ("Pearson r, shrunken fold changes, all genes tested in both", round(a.shrunk_furnas_origin.corr(a.shrunk_macela_origin), 3)),
    ("share with the same sign, all genes tested in both", round(a.same_direction.mean(), 3)),
    ("genes not significant in both with shrunken change above 1 in both", int((~a.sig_both & (a.shrunk_furnas_origin.abs() > 1) & (a.shrunk_macela_origin.abs() > 1)).sum()))],
    columns=["quantity", "value"]), "two_transplants_counts.tsv")

# c: chaperones, destination
c = d[d.family.notna() & d.p_DvD.notna()]
c = c[["family", "name", "pfam", "baseMean", "lfc_DvD", "se_DvD", "p_DvD", "padj_DvD"]].copy()
c["ci_low"], c["ci_high"] = c.lfc_DvD - 1.96 * c.se_DvD, c.lfc_DvD + 1.96 * c.se_DvD
c["significant"] = c.padj_DvD < ALPHA
c["family"] = pd.Categorical(c.family, FAMILIES, ordered=True)
c = c.sort_values(["family", "lfc_DvD"], ascending=[True, False])
save(c.reset_index(), "chaperones_destination.tsv")
f = c.groupby("family", observed=True).agg(tested=("significant", "size"), significant=("significant", "sum"),
                                         up=("lfc_DvD", lambda x: int(((x > 0) & c.significant[x.index]).sum())))
save(f.reset_index(), "chaperone_family_counts.tsv")
print(f)

# body-surface candidates: every tested member of each family, and the ones picked for display
g = tsv(os.path.join(MESSAGES, "plots_and_tables", "candidate_groups.tsv"), index_col="gene").group
PICK = {"AgraG013891": "Rh channel", "AgraG006364": "Aquaporin", "AgraG008889": "Aquaporin",
        "AgraG012329": "Na⁺/K⁺ pump, α subunit", "AgraG021196": "Collagen prolyl hydroxylase (P4HA2-like)",
        "AgraG005375": "Metallothionein-like", "AgraG019712": "Ferritin", "AgraG028475": "Globin",
        "AgraG020954": "Globin", "AgraG028213": "Globin", "AgraG026289": "Zinc importer (SLC39A12-like)",
        "AgraG001960": "Zinc importer (SLC39A12-like)"}
FAM = {"Rh / ammonium transporter": "Rh family", "aquaporin (Pfam MIP)": "Aquaporins",
       "Na+/K+-ATPase alpha": "Na⁺/K⁺ pump, α", "collagen prolyl 4-hydroxylase": "Collagen prolyl hydroxylases",
       "metallothionein-like (sequence scan)": "Metallothionein-like", "ferritin": "Ferritins",
       "globin": "Globins", "ZIP zinc transporters": "Zinc importers (ZIP)"}
g = g[g.isin(FAM)]
g = g.drop("AgraG012929")                  # receptor guanylyl cyclase that carries an ammonium-transporter hit
b = d.loc[g.index, ["name", "baseMean", "lfc_DvD", "se_DvD", "p_DvD", "padj_DvD"]]
b.insert(0, "family", g.map(FAM))
b.insert(1, "shown_as", pd.Series(PICK).reindex(b.index))
b = b[b.p_DvD.notna()]
b["significant"] = b.padj_DvD < ALPHA
assert b.shown_as.notna().sum() == len(PICK)
save(b.reset_index(), "body_surface_families.tsv")
print(b.groupby("family").significant.agg(["size", "sum"]))

# polyamine synthesis and the methionine / SAM cycle, by KEGG orthologue
P = {"Methionine / SAM cycle": ["MAT", "GNMT", "AHCY", "MTR", "BHMT", "MTHFR", "CBS"],
     "Polyamine synthesis": ["ODC", "OAZ1", "AMD1", "spermidine synthase", "spermine synthase", "MTAP", "DHPS", "DOHH"]}
k = tsv(os.path.join(MESSAGES, "plots_and_tables", "polyamine_SAM_by_KO.tsv"), index_col="gene").enzyme
p = d.loc[k.index, ["name", "baseMean", "lfc_DvD", "se_DvD", "p_DvD", "padj_DvD"]]
p.insert(0, "enzyme", k)
p.insert(0, "pathway", k.map({e: w for w, es in P.items() for e in es}))
dropped = p[p.pathway.isna()]
print("orthologues in neither pathway list:", dropped.enzyme.tolist())
p = p[p.pathway.notna() & p.p_DvD.notna()]
p["significant"] = p.padj_DvD < ALPHA
save(p.reset_index(), "polyamine_SAM_destination.tsv")
print(p.significant.sum(), "of", len(p), "significant;", (p.significant & (p.lfc_DvD > 0)).sum(), "up")

show = ["AgraG018919", "AgraG018933", "AgraG021196", "AgraG013891", "AgraG012575", "AgraG023131"] + list(PICK)
save(n.loc[list(dict.fromkeys(show))].reset_index(), "shown_genes_by_library.tsv")
