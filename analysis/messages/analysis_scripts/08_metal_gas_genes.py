"""Named candidate groups a reader will ask about: metal handling, gas/ion/water exchange, oxygen binding, hypoxia pathway.

Genes are found by eggNOG name / Pfam / KO patterns, all members listed whether or not they change. Metallothioneins are
short and Cys-rich and eggNOG may miss them, so the proteome is also scanned: length <= 120 aa, Cys >= 20%, and at least
five C-X-C motifs.
"""
import re

from common import *

d = genes()
t = d.name.fillna("") + "|" + d.pfam.fillna("") + "|" + d.description.fillna("")
G = {"ZIP zinc transporters": r"\|(?:.*,)?Zip(?:,|\|)", "ZnT / cation efflux": r"Cation_efflux", "copper transporter": r"\|(?:.*,)?Ctr(?:,|\|)",
     "ferritin": r"Ferritin", "Cu/Zn superoxide dismutase": r"Sod_Cu", "phytochelatin synthase": r"[Pp]hytochelatin synthase|\|Phytochelatin",
     "Rh / ammonium transporter": r"Ammonium_transp", "carbonic anhydrase": r"Carb_anhydrase", "aquaporin (Pfam MIP)": r"\|(?:.*,)?MIP(?:,|\|)",
     "Na+/K+-ATPase alpha": r"^ATP1A", "inositol-3-phosphate synthase": r"Inos-1-P_synth", "globin": r"\|(?:.*,)?Globin(?:,|\|)|\|Globin$",
     "HIF1A / EPAS1": r"^HIF1A\|", "HIF prolyl hydroxylase": r"^EGLN", "VHL": r"^[Vv][Hh][Ll]\|", "collagen prolyl 4-hydroxylase": r"P4Ha_N|^P4HA",
     "lactate dehydrogenase": r"^LDH[ABC]"}
R = []
for k, rx in G.items():
    x = d[t.str.contains(rx, regex=True)]
    R.append(x.assign(group=k))
seq, cur = {}, None
for ln in open(f"{REPO}/handoff/genome/proteins.faa"):
    if ln[0] == ">":
        cur = ln[1:].split()[0]; seq[cur] = []
    else:
        seq[cur].append(ln.strip().rstrip("*"))
mt = [g for g, s in ((g, "".join(s)) for g, s in seq.items()) if len(s) <= 120 and s.count("C") / max(len(s), 1) >= .2 and len(re.findall(r"(?=C.C)", s)) >= 5]
print("metallothionein-like by sequence:", {g: "".join(seq[g]) for g in mt})
R.append(d.loc[[g for g in mt if g in d.index]].assign(group="metallothionein-like (sequence scan)"))
R = pd.concat(R)
cols = ["group", "name", "description", "pfam", "baseMean"] + [f"{a}_{c}" for c in CONTRASTS for a in ("lfc", "padj")] + [f"mean_{g}" for g in GROUPS]
save(R[cols].reset_index().sort_values(["group", "padj_DvD"]), "candidate_groups.tsv", table=True)
s = R.groupby("group").apply(lambda g: pd.Series({"genes": len(g), **{f"{c}_{n}": int(((g[f"padj_{c}"] < .05) & (g[f"lfc_{c}"] * v > 0)).sum()) for c in CONTRASTS for n, v in (("up", 1), ("down", -1))}}))
save(s.reset_index(), "candidate_groups_summary.tsv", table=True)
print(s.to_string())
print(R[(R[[f"padj_{c}" for c in CONTRASTS]] < .05).any(axis=1) | R.group.str.startswith("metallo")][["group", "name", "baseMean", "lfc_DvD", "padj_DvD", "lfc_OvO", "padj_OvO", "lfc_VMvVV", "padj_VMvVV", "lfc_MVvMM", "padj_MVvMM"]].to_string(float_format=lambda v: f"{v:.2g}"))
