#!/usr/bin/env python3
"""Per-transcript TPM / isoform fractions and per-gene isoform summary from salmon quant.

Outputs (in --outdir):
  isoform_fractions.tsv  transcript_id, gene_id, {lib}_TPM ..., {lib}_frac ..., mean_TPM, mean_frac
  isoform_summary.tsv    gene_id, n_transcripts, n_expressed_transcripts, gene_mean_TPM,
                         dominant_transcript, dominant_fraction, dominant_{VV,VM,MV,MM},
                         dominant_differs_between_groups, rep_transcript, dominant_is_rep
  salmon_mapping_rates.tsv  library, num_processed, percent_mapped, library_type

Definitions:
  isoform fraction = transcript TPM / sum of the gene's transcript TPMs in that library (NaN if 0).
  expressed transcript: mean TPM >= --min-tpm (default 1) and mean fraction >= --min-frac (0.1).
  dominant (overall): highest mean isoform fraction over libraries where the gene has TPM > 0.
  dominant per group: highest summed TPM over the group's libraries (TPM-weighted, unlike the
    overall call, which weighs every expressing library equally; dominant_differs_between_groups
    compares only the per-group calls with each other, so it uses one rule throughout).
All tables are written to a temporary name and renamed, so an interrupted run leaves no partial table.
  Dominant-isoform fields are only filled for genes with mean gene TPM >= --min-tpm.
"""
import argparse, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sheet", required=True)
ap.add_argument("--quant-dir", required=True)
ap.add_argument("--tx2gene", required=True)
ap.add_argument("--gene-info", default=None)
ap.add_argument("--outdir", required=True)
ap.add_argument("--min-tpm", type=float, default=1.0)
ap.add_argument("--min-frac", type=float, default=0.1)
a = ap.parse_args()


def write_tsv(df, name, **kw):
    p = os.path.join(a.outdir, name)
    df.to_csv(p + ".tmp", sep="\t", **kw)
    os.replace(p + ".tmp", p)


sheet = pd.read_csv(a.sheet, sep="\t", dtype=str)
sheet = sheet[sheet.assay == "RNA"]
libs = list(sheet.library)
group = dict(zip(sheet.library, sheet.group))
groups = ["VV", "VM", "MV", "MM"]

t2g = pd.read_csv(a.tx2gene, sep="\t", header=None, dtype=str).iloc[:, :2]
t2g.columns = ["transcript_id", "gene_id"]
t2g = t2g[t2g.transcript_id != "transcript_id"].set_index("transcript_id").gene_id

tpm, rates = {}, []
for l in libs:
    q = pd.read_csv(os.path.join(a.quant_dir, l, "quant.sf"), sep="\t", index_col=0)
    tpm[l] = q.TPM
    mi = os.path.join(a.quant_dir, l, "aux_info", "meta_info.json")
    if os.path.exists(mi):
        m = json.load(open(mi))
        lt = os.path.join(a.quant_dir, l, "lib_format_counts.json")
        lt = json.load(open(lt)).get("expected_format", "") if os.path.exists(lt) else ""
        rates.append([l, m.get("num_processed"), round(m.get("percent_mapped", np.nan), 2), lt])
tpm = pd.DataFrame(tpm)
missing = tpm.index.difference(t2g.index)
assert len(missing) == 0, f"{len(missing)} salmon transcripts not in tx2gene, e.g. {list(missing[:3])}"
genes = t2g.reindex(tpm.index)

gsum = tpm.groupby(genes).transform("sum")
frac = tpm / gsum.replace(0, np.nan)
out = pd.concat([genes.rename("gene_id"), tpm.add_suffix("_TPM").round(4), frac.add_suffix("_frac").round(4)], axis=1)
out["mean_TPM"] = tpm.mean(axis=1).round(4)
out["mean_frac"] = frac.mean(axis=1).round(4)
out.index.name = "transcript_id"
os.makedirs(a.outdir, exist_ok=True)
write_tsv(out.sort_values(["gene_id", "transcript_id"]), "isoform_fractions.tsv")

# ---- per-gene summary
gene_tpm = tpm.groupby(genes).sum().mean(axis=1)
mean_frac = frac.mean(axis=1)  # NaN-skipping: libraries where the gene is silent are ignored
expressed = (tpm.mean(axis=1) >= a.min_tpm) & (mean_frac >= a.min_frac)
df = pd.DataFrame({"gene_id": genes, "mean_frac": mean_frac.fillna(-1), "expr": expressed})
for g in groups:
    df["tpm_" + g] = tpm[[l for l in libs if group[l] == g]].sum(axis=1)
summ = df.groupby("gene_id").agg(n_transcripts=("expr", "size"), n_expressed_transcripts=("expr", "sum"))
summ["gene_mean_TPM"] = gene_tpm.reindex(summ.index).round(4)
summ["dominant_transcript"] = df.mean_frac.groupby(df.gene_id).idxmax()
summ["dominant_fraction"] = df.mean_frac.groupby(df.gene_id).max().round(4)
for g in groups:
    gs = df["tpm_" + g].groupby(df.gene_id)
    summ["dominant_" + g] = gs.idxmax().where(gs.sum() > 0)  # silent in this group -> NaN
on = summ.gene_mean_TPM >= a.min_tpm
dom_cols = ["dominant_transcript", "dominant_fraction"] + ["dominant_" + g for g in groups]
summ.loc[~on, dom_cols] = np.nan
summ["dominant_differs_between_groups"] = (summ[["dominant_" + g for g in groups]].nunique(axis=1) > 1).astype(object).where(on)
if a.gene_info and os.path.exists(a.gene_info):
    gi = pd.read_csv(a.gene_info, sep="\t", dtype=str).set_index("gene_id")
    summ["rep_transcript"] = gi.rep_transcript.reindex(summ.index)
    summ["dominant_is_rep"] = (summ.dominant_transcript == summ.rep_transcript).astype(object).where(on)
write_tsv(summ, "isoform_summary.tsv")
assert len(rates) == len(libs), f"aux_info/meta_info.json missing for {len(libs) - len(rates)} libraries"
write_tsv(pd.DataFrame(rates, columns=["library", "num_processed", "percent_mapped", "library_type"]),
          "salmon_mapping_rates.tsv", index=False)

multi = summ[on & (summ.n_transcripts > 1)]
print(f"genes {len(summ)}, expressed (mean TPM>={a.min_tpm}) {on.sum()}, multi-isoform expressed {len(multi)}, "
      f"dominant differs between groups {int(multi.dominant_differs_between_groups.sum())}"
      + (f", dominant != representative {int((multi.dominant_is_rep == False).sum())}" if "dominant_is_rep" in summ else ""))
