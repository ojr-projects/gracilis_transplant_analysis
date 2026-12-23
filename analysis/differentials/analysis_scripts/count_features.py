"""Count differential features per contrast from the stage 11 tables.

Writes outputs_raw/de_counts.tsv (RNA, miRNA) and outputs_raw/medip_counts.tsv, and stops
if a count differs from stage 11's own summary_counts.tsv."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
import contrasts as c
import pandas as pd

RAW, _ = c.s.topic_dirs(__file__)


def main():
    summary = pd.read_csv(os.path.join(c.STAGE11, "summary_counts.tsv"), sep="\t")
    de = []
    for assay in ("rna", "mirna"):
        for key, (n, name, a, b) in c.CONTRASTS.items():
            d = c.load_de(assay, key)
            big = d["log2FC"].abs() >= c.FOLD
            row = dict(assay=assay, number=n, contrast=key, name=name, group_A=a, group_B=b,
                       features=len(d), with_pvalue=int(d["pvalue"].notna().sum()),
                       with_adjusted_p=int(d["padj"].notna().sum()))
            for direction in ("up", "down"):
                hit = d["direction"] == direction
                row[direction] = int(hit.sum())
                row[f"{direction}_2fold"] = int((hit & big).sum())
            row["total"] = row["up"] + row["down"]
            ref = summary[(summary.assay == assay) & (summary.contrast == key)
                          & (summary.fit != "group_6lib_subset")]
            if len(ref) != 1 or tuple(ref.iloc[0][["hits_up", "hits_down"]]) != (row["up"], row["down"]):
                raise SystemExit(f"{assay} {key}: counts differ from stage 11 summary_counts.tsv")
            de.append(row)
    me = []
    for element in c.ELEMENTS:
        for key in c.MEDIP_CONTRASTS:
            d = c.load_medip(key, element)
            up = d["log2FC_consistent"] >= c.FOLD
            row = dict(element=element, number=c.CONTRASTS[key][0], contrast=key,
                       pair1=d.attrs["pairs"][0], pair2=d.attrs["pairs"][1], tested=len(d),
                       consistent=int(d["listed"].sum()), consistent_up=int((d["listed"] & up).sum()),
                       consistent_down=int((d["listed"] & ~up).sum()),
                       discordant=int((d["call"] == "discordant").sum()),
                       pair_spearman=round(d["pair1"].corr(d["pair2"], method="spearman"), 4))
            ref = summary[(summary.assay == "medip") & (summary.contrast == key)
                          & (summary.element == element) & (summary.variant == "primary")].iloc[0]
            got = (row["consistent_up"], row["consistent_down"], row["discordant"])
            if (got != tuple(ref[["hits_up", "hits_down", "discordant"]])
                    or abs(row["pair_spearman"] - ref["pair_spearman"]) > 1.01e-4):
                raise SystemExit(f"medip {key} {element}: differs from stage 11 summary_counts.tsv")
            me.append(row)
    for rows, name in ((de, "de_counts.tsv"), (me, "medip_counts.tsv")):
        t = pd.DataFrame(rows)
        t.to_csv(os.path.join(RAW, name), sep="\t", index=False)
        print(t.to_string(index=False))


if __name__ == "__main__":
    main()
