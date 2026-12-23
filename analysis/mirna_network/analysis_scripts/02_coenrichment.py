"""Co-enrichment of RNA-seq differential genes and predicted targets of differential miRNAs (exploratory).

The design is in this topic's README.md and was written before this script was run. Needs 01_stream_networks.py.

outputs_raw/
  coenrichment.tsv                    one row per definition x contrast x source
  coenrichment_controls.tsv           count and number of targets per control network
  coenrichment_sets.tsv               sets enriched on both sides in the real network (primary definition), with the
                                      number of control networks in which the set is also enriched on the target side
  coenrichment_sets_by_direction.tsv  the same for the two direction-matched definitions
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories

from netlib import *
from scipy import stats

P_TARGET, MIN_TARGETS, NEAREST = 0.01, 3, 25
CON = ["OvO", "DvD", "VMvVV", "MVvMM"]                 # SvC has no significant miRNA
G = genes()
gs = gene_sets(G)
scanned = pd.Index(G).isin(utr_lengths().index)
masks = np.load(os.path.join(RAW, "target_masks.npz"))
ora_tab = tsv(S12, "rna_ora.tsv.gz", keep_default_na=False, na_values=["NA"])
cam_tab = tsv(S12, "rna_camera.tsv.gz", keep_default_na=False, na_values=["NA"])


def sig_sets(t, contrast, src, direction):
    q = t[(t["contrast"] == contrast) & (t["source"] == src) & (t["tested_direction"] == direction)]
    if q.empty:
        raise SystemExit(f"no RNA rows for {contrast} {src} {direction}")
    return set(q["set_id"]), set(q.loc[q["padj"] < 0.05, "set_id"])


def upper_tail(k, N, m, n):
    """Hypergeometric P(X >= k), computed once per distinct (set size, overlap)."""
    u, back = np.unique(np.stack([m, k]), axis=1, return_inverse=True)
    return np.minimum(stats.hypergeom.sf(u[1] - 1, N, u[0], n), 1.0)[back.ravel()]


rows, ctl, sets, dirs = [], [], [], []
for c in CON:
    universe = read_deseq(os.path.join(S11, f"rna_{c}.tsv")).reindex(G)["tested"].eq(True).to_numpy() & scanned
    up, down = masks[f"{c}_up"], masks[f"{c}_down"]
    for src in SOURCES:
        meta, member, bg = gs.restrict(src, universe)
        ids = meta["set_id"]
        m = meta["set_size"].to_numpy()

        def target_side(mask):
            """(sets x networks enriched at p, the same at BH, overlaps, p, targets per network)."""
            t = mask[bg].astype(np.int64)
            n = t.sum(axis=0)
            k = np.asarray(member @ t)
            p = np.stack([upper_tail(k[:, j], len(bg), m, n[j]) for j in range(k.shape[1])], axis=1)
            q = np.stack([bh(p[:, j]) for j in range(p.shape[1])], axis=1)
            big = k >= MIN_TARGETS
            return (p < P_TARGET) & big, (q < 0.05) & big, k, p, n

        both = target_side(up | down)
        tu, td = target_side(up), target_side(down)
        tested, hit = sig_sets(ora_tab, c, src, "both")
        _, hit_cam = sig_sets(cam_tab, c, src, "two_sided")
        _, rna_up = sig_sets(ora_tab, c, src, "up")
        _, rna_down = sig_sets(ora_tab, c, src, "down")
        tested &= set(ids)
        ok = ids.isin(tested).to_numpy()
        r, rc, ru, rd = (ok & ids.isin(x).to_numpy() for x in (hit, hit_cam, rna_up, rna_down))
        defs = {"primary": (r, r[:, None] & both[0]),
                "target_side_bh": (r, r[:, None] & both[1]),
                "rna_side_camera": (rc, rc[:, None] & both[0]),
                "opposite_directions": (ru | rd, (rd[:, None] & tu[0]) | (ru[:, None] & td[0])),
                # not in the design: added after the opposite-direction counts were seen, as their control
                "same_directions_posthoc": (ru | rd, (ru[:, None] & tu[0]) | (rd[:, None] & td[0]))}
        for name, (side, co) in defs.items():
            v, n = co.sum(axis=0), both[4]
            side2 = {"target_side_bh": both[1], "opposite_directions": tu[0] | td[0],
                     "same_directions_posthoc": tu[0] | td[0]}.get(name, both[0])[ok].sum(axis=0)
            near = np.argsort(np.abs(n[1:] - n[0]), kind="stable")[:NEAREST] + 1
            rho = stats.spearmanr(n[1:], v[1:]).statistic if v[1:].std() > 0 else np.nan
            rows.append(dict(definition=name, contrast=c, source=src, sets_tested=int(ok.sum()), rna_sets=int(side.sum()),
                             target_sets=int(side2[0]), control_mean_target_sets=side2[1:].mean(),
                             targets=int(n[0]), control_mean_targets=n[1:].mean(), co_enriched=int(v[0]),
                             control_mean=v[1:].mean(), control_median=np.median(v[1:]),
                             control_p95=np.quantile(v[1:], 0.95), control_max=int(v[1:].max()),
                             p_empirical=empirical_p(v[0], v[1:], "upper"),
                             spearman_targets_vs_count=rho, nearest_mean=v[near].mean(),
                             p_nearest=empirical_p(v[0], v[near], "upper")))
            ctl += [(name, c, src, k, int(n[k]), int(v[k])) for k in range(1, 101)]
        for name in ("opposite_directions", "same_directions_posthoc"):
            co = defs[name][1]
            for i in np.flatnonzero(co[:, 0]):
                dirs.append((name, c, src, ids[i], meta["set_name"][i], int(m[i]), int(co[i, 1:].sum())))
        w = np.flatnonzero(defs["primary"][1][:, 0])
        x = meta.iloc[w].copy()
        x.insert(0, "contrast", c)
        rna = ora_tab[(ora_tab["contrast"] == c) & (ora_tab["source"] == src) & (ora_tab["tested_direction"] == "both")
                      ].set_index("set_id").loc[x["set_id"]]
        x["rna_overlap"], x["rna_padj"] = rna["overlap"].to_numpy(), rna["padj"].to_numpy()
        x["target_overlap"], x["target_p"] = both[2][w, 0], both[3][w, 0]
        x["controls_enriched"] = both[0][w, 1:].sum(axis=1)
        sets.append(x)

t = pd.DataFrame(rows)
t["family"], t["p_adjusted"] = "sensitivity", np.nan
prim = t["definition"] == "primary"
go = prim & (t["source"] == "GO")
t.loc[go, "family"], t.loc[go, "p_adjusted"] = "primary (Holm, 4)", holm(t.loc[go, "p_empirical"])
oth = prim & (t["source"] != "GO")
t.loc[oth, "family"], t.loc[oth, "p_adjusted"] = "secondary (BH, 12)", bh(t.loc[oth, "p_empirical"])
write_tsv(t.sort_values("definition", key=lambda s: s.map({d: i for i, d in enumerate(defs)}), kind="stable"),
          os.path.join(RAW, "coenrichment.tsv"))
write_tsv(pd.DataFrame(ctl, columns=["definition", "contrast", "source", "network", "targets", "co_enriched"]),
          os.path.join(RAW, "coenrichment_controls.tsv"))
write_tsv(pd.concat(sets), os.path.join(RAW, "coenrichment_sets.tsv"))
write_tsv(pd.DataFrame(dirs, columns=["definition", "contrast", "source", "set_id", "set_name", "set_size", "controls_with_it"]),
          os.path.join(RAW, "coenrichment_sets_by_direction.tsv"))
pd.set_option("display.width", 250, "display.max_columns", 40)
for d in defs:
    print("\n" + d)
    print(t[t["definition"] == d].drop(columns=["definition", "family"]).round(3).to_string(index=False))
