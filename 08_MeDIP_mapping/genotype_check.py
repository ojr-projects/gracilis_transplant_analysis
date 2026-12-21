#!/usr/bin/env python3
"""Pooled allele-frequency check of the MeDIP library labels against the RNA-seq libraries.

    genotype_check.py select RNA_QUERY.tsv SHEET OUT_DIR
    genotype_check.py score  OUT_DIR MEDIP_QUERY.tsv SHEET RESULTS_DIR

RNA_QUERY.tsv: CHROM POS REF ALT then one AD column ("r,a") per RNA library, in sheet
order (bcftools query of the biallelic SNP calls). MEDIP_QUERY.tsv: CHROM POS REF ALT then
one AD column per MeDIP library in sheet order (bcftools mpileup -a AD at the selected
sites; ALT may list several alleles and <*>).

select: keeps well-covered SNPs (every RNA library depth >= MIN_LIB_DP, default 8) that are
  polymorphic (pooled alt frequency 0.05-0.95) and variable among libraries (max - min library
  alt frequency >= MIN_RANGE, default 0.25). They are exonic (RNA-called), so intragenic,
  where MeDIP reads pile up. Duplicate (CHROM, POS) rows are an error (overlapping chunks).
  Writes sites.tsv (CHROM POS, for bcftools -T), rna_counts.npz and, last, sites_alleles.tsv
  (each to a temp name, then renamed: a present sites_alleles.tsv means all three are whole).
score: everything is reported per stratum of sites, chosen on MeDIP depth SUMMED over the 4
  IP libraries (unbiased as to which library matches which group): all sites; summed depth
  >= MIN_SUM_DP (default 8); top TOP_N (default 20000) sites by summed depth (raw depths).
  Depth cap: every QUERY's reads at a site are capped at DP_CAP (default 30) by a seeded
  draw without replacement (ref/alt kept in proportion, hypergeometric), so a few very deep,
  non-independent loci (repeats, CNV, hypermethylated hot spots) cannot dominate the score
  or the F-allele fraction. Targets (RNA pools, used as allele frequencies) are not capped.
  (a) for every query (each MeDIP library; each RNA library as calibration, against pools
  that leave it out, at full depth and binomially thinned to the median MeDIP IP depth) and
  every target (each RNA library, each group pool VV/VM/MV/MM, each origin pool F/M):
  binomial log-likelihood of the query's reads given the target's allele frequencies
  (pseudocount 0.5, clipped to [0.01, 0.99]): total, per read and per site (mean over sites
  with reads); mean agreement; Pearson r of allele fractions on sites with query depth >= 4.
  (b) origin-discriminating sites (|AF_F - AF_M| >= ORIGIN_DIFF, default 0.5, both pools
  depth >= 20): fraction of query reads carrying the F-origin-typical allele.
  (c) scaffold-level block bootstrap (N_BOOT resamples, default 1000; scaffolds resampled
  with replacement, each carrying all its sites): 95% interval of the margin between the
  best group (or origin) on the full data and the best of the others, per MeDIP library
  (and per RNA calibration query), and of the F-allele fraction. A label call is 'clear'
  only if the margin interval excludes zero, otherwise 'not separable'.
  (d) RESULTS_DIR/genotype_check.tsv, genotype_check_origin.tsv, genotype_check_bootstrap.tsv,
  genotype_check_verdict.txt (each written to a temp name, then renamed).
Sample order: OUT_DIR/{rna,medip}_libs.txt (written by origin_genotype_check.sh after checking
`bcftools query -l`) must equal the sheet order used here, else exit.
Seeded (cap, thinning, bootstrap): SEED, default 1.
"""
import csv
import os
import sys

import numpy as np

MIN_LIB_DP = int(os.environ.get("MIN_LIB_DP", "8"))
MIN_RANGE = float(os.environ.get("MIN_RANGE", "0.25"))
ORIGIN_DIFF = float(os.environ.get("ORIGIN_DIFF", "0.5"))
MIN_SUM_DP = int(os.environ.get("MIN_SUM_DP", "8"))
TOP_N = int(os.environ.get("TOP_N", "20000"))
SEED = int(os.environ.get("SEED", "1"))
DP_CAP = int(os.environ.get("DP_CAP", "30"))
N_BOOT = int(os.environ.get("N_BOOT", "1000"))
GROUPS = ["VV", "VM", "MV", "MM"]


def read_sheet(path, assay):
    with open(path) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["assay"] == assay]


def parse_ad(s, nal):
    if s in (".", ""):
        return [0] * nal
    v = [0 if x == "." else int(x) for x in s.split(",")]
    return (v + [0] * nal)[:nal]


def fmt(x):
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def check_order(out, tag, libs):
    """libs must match the bcftools-verified column order in OUT_DIR/<tag>_libs.txt."""
    f = os.path.join(out, f"{tag}_libs.txt")
    if not os.path.exists(f):
        sys.exit(f"genotype_check: {f} missing (written by origin_genotype_check.sh after the "
                 "bcftools sample-order check)")
    got = [x.strip() for x in open(f) if x.strip()]
    if got != libs:
        sys.exit(f"genotype_check: {tag} column order {got} differs from the sample sheet {libs}")


def write_atomic(path, write):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        write(fh)
    os.replace(tmp, path)


# ---------------------------------------------------------------------- select
def select(rna_q, sheet, out):
    libs = [r["library"] for r in read_sheet(sheet, "RNA")]
    check_order(out, "rna", libs)
    keys, ref, alt, seen = [], [], [], set()
    with open(rna_q) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 4 + len(libs) or "," in f[3] or len(f[2]) != 1 or len(f[3]) != 1:
                continue
            k = (f[0], int(f[1]))
            if k in seen:
                sys.exit(f"genotype_check select: duplicate site {k[0]}:{k[1]} in {rna_q} (overlapping chunks?)")
            seen.add(k)
            ad = [parse_ad(x, 2) for x in f[4:]]
            keys.append((f[0], int(f[1]), f[2], f[3]))
            ref.append([a[0] for a in ad])
            alt.append([a[1] for a in ad])
    ref = np.array(ref, dtype=np.int64).reshape(-1, len(libs))
    alt = np.array(alt, dtype=np.int64).reshape(-1, len(libs))
    dp = ref + alt
    with np.errstate(invalid="ignore", divide="ignore"):
        af = alt / dp
        paf = alt.sum(1) / dp.sum(1)
        rng_ = np.nanmax(af, 1) - np.nanmin(af, 1) if len(af) else np.zeros(0)
    keep = (dp.min(1) >= MIN_LIB_DP) & (paf >= 0.05) & (paf <= 0.95) & (rng_ >= MIN_RANGE) if len(af) else np.zeros(0, bool)
    idx = np.flatnonzero(keep)
    print(f"select: {len(keys)} biallelic SNPs called, {len(idx)} kept "
          f"(all libraries depth >= {MIN_LIB_DP}, pooled AF 0.05-0.95, library AF range >= {MIN_RANGE})")
    write_atomic(os.path.join(out, "sites.tsv"),
                 lambda fh: fh.writelines(f"{keys[i][0]}\t{keys[i][1]}\n" for i in idx))
    npz = os.path.join(out, "rna_counts.npz")
    with open(npz + ".tmp", "wb") as fh:
        np.savez_compressed(fh, ref=ref[idx], alt=alt[idx], libs=np.array(libs))
    os.replace(npz + ".tmp", npz)
    write_atomic(os.path.join(out, "sites_alleles.tsv"),   # last: its presence means select finished
                 lambda fh: fh.writelines("\t".join(map(str, keys[i])) + "\n" for i in idx))


# ----------------------------------------------------------------------- score
def freq(ref, alt):
    return np.clip((alt + 0.5) / (ref + alt + 1.0), 0.01, 0.99)


def compare(qr, qa, tr, ta):
    p = freq(tr, ta)
    n = qr + qa
    reads = int(n.sum())
    ll = float((qa * np.log(p) + qr * np.log(1 - p)).sum())
    agree = float((qa * p + qr * (1 - p)).sum() / reads) if reads else float("nan")
    m = n >= 4
    r = float("nan")
    if m.sum() >= 10:
        x, y = qa[m] / n[m], ta[m] / np.maximum(tr[m] + ta[m], 1)
        if x.std() > 0 and y.std() > 0:
            r = float(np.corrcoef(x, y)[0, 1])
    ns = int((n > 0).sum())
    return dict(n_sites=ns, n_reads=reads, loglik=ll,
                loglik_per_read=ll / reads if reads else float("nan"),
                loglik_per_site=ll / ns if ns else float("nan"),
                mean_agree=agree, corr_sites=int(m.sum()), corr=r)


def site_ll(qr, qa, tr, ta):
    p = freq(tr, ta)
    return qa * np.log(p) + qr * np.log(1 - p)


def cap_depth(ref, alt, cap, rng):
    """Per site (and column), keep at most `cap` reads: hypergeometric draw of ref/alt."""
    ref, alt = ref.copy(), alt.copy()
    n = ref + alt
    over = n > cap
    if over.any():
        a = rng.hypergeometric(alt[over], ref[over], cap)
        alt[over], ref[over] = a, cap - a
    return ref, alt


def boot_ci(W, S, best):
    """W: (B, n_blocks) resample counts; S: (n_blocks, k) per-block log-likelihood sums.
    Margin of column `best` over the best other column, per resample -> 2.5/97.5 percentiles."""
    tot = W @ S
    others = np.delete(tot, best, axis=1)
    mar = tot[:, best] - others.max(1)
    return float(np.percentile(mar, 2.5)), float(np.percentile(mar, 97.5))


def score(out, medip_q, sheet, res):
    d = np.load(os.path.join(out, "rna_counts.npz"))
    rref, ralt, rlibs = d["ref"], d["alt"], [str(x) for x in d["libs"]]
    rna_rows = {r["library"]: r for r in read_sheet(sheet, "RNA")}
    if rlibs != list(rna_rows):
        sys.exit(f"genotype_check score: rna_counts.npz libraries {rlibs} differ from the sheet {list(rna_rows)}")
    med_rows = read_sheet(sheet, "MeDIP")
    mlibs = [r["library"] for r in med_rows]
    check_order(out, "medip", mlibs)
    sites, chrom = {}, []
    with open(os.path.join(out, "sites_alleles.tsv")) as fh:
        for i, line in enumerate(fh):
            c, p, r, a = line.split()
            if (c, int(p)) in sites:
                sys.exit(f"genotype_check score: duplicate site {c}:{p} in sites_alleles.tsv")
            sites[(c, int(p))] = (i, r, a)
            chrom.append(c)
    n = len(sites)
    if rref.shape[0] != n or ralt.shape[0] != n:
        sys.exit(f"genotype_check score: {n} sites in sites_alleles.tsv but {rref.shape[0]} rows in "
                 "rna_counts.npz (stale or partial select output: delete both and re-run)")
    seen = set()
    mref, malt = np.zeros((n, len(mlibs)), np.int64), np.zeros((n, len(mlibs)), np.int64)
    with open(medip_q) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 4 + len(mlibs):
                continue
            k = (f[0], int(f[1]))
            if k not in sites:
                continue
            if k in seen:
                sys.exit(f"genotype_check score: site {k[0]}:{k[1]} twice in {medip_q} (stale chunk outputs?)")
            seen.add(k)
            i, r, a = sites[k]
            if f[2] != r:
                continue
            alts = f[3].split(",")
            for j, x in enumerate(f[4:]):
                ad = parse_ad(x, 1 + len(alts))
                mref[i, j] += ad[0]
                if a in alts:
                    malt[i, j] += ad[1 + alts.index(a)]

    group_of = {l: rna_rows[l]["group"] for l in rlibs}
    origin_of = {l: rna_rows[l]["origin"] for l in rlibs}   # V = Furnas (F), M = Macela
    print(f"score: {n} sites, {len(seen)} with a MeDIP pileup row")
    ip = [j for j, r in enumerate(med_rows) if r["group"] != "Input"]
    sum_dp = (mref[:, ip] + malt[:, ip]).sum(1)   # raw depth, for the strata
    crng = np.random.default_rng(SEED)
    mref_c, malt_c = cap_depth(mref, malt, DP_CAP, crng)   # queries: depth-capped
    rref_c, ralt_c = cap_depth(rref, ralt, DP_CAP, crng)
    _, scaf = np.unique(np.array(chrom), return_inverse=True)
    order = np.argsort(-sum_dp, kind="stable")
    top = np.zeros(n, bool)
    top[order[:min(TOP_N, n)]] = True
    strata = [("all", np.ones(n, bool)), (f"sumdp>={MIN_SUM_DP}", sum_dp >= MIN_SUM_DP), (f"top{TOP_N}", top)]

    def targets(exclude, m):
        t = []
        for j, l in enumerate(rlibs):
            if l != exclude:
                t.append(("library", l, rref[m, j], ralt[m, j]))
        for g in GROUPS:
            js = [j for j, l in enumerate(rlibs) if group_of[l] == g and l != exclude]
            t.append(("group", g, rref[m][:, js].sum(1), ralt[m][:, js].sum(1)))
        for o, name in (("V", "F_origin"), ("M", "M_origin")):
            js = [j for j, l in enumerate(rlibs) if origin_of[l] == o and l != exclude]
            t.append(("origin", name, rref[m][:, js].sum(1), ralt[m][:, js].sum(1)))
        return t

    def origin_sites(exclude, m):
        jf = [j for j, l in enumerate(rlibs) if origin_of[l] == "V" and l != exclude]
        jm = [j for j, l in enumerate(rlibs) if origin_of[l] == "M" and l != exclude]
        fr_, fa_ = rref[m][:, jf].sum(1), ralt[m][:, jf].sum(1)
        mr_, ma_ = rref[m][:, jm].sum(1), ralt[m][:, jm].sum(1)
        aff, afm = fa_ / np.maximum(fr_ + fa_, 1), ma_ / np.maximum(mr_ + ma_, 1)
        sel = (np.abs(aff - afm) >= ORIGIN_DIFF) & (fr_ + fa_ >= 20) & (mr_ + ma_ >= 20)
        return sel, aff > afm   # True: alt allele is the F-typical one

    rows, orow, brow, thin = [], [], [], {}
    for sname, m in strata:
        ipr = [int((mref_c[m, j] + malt_c[m, j]).sum()) for j in ip]
        thin_to = int(np.median(ipr)) if ipr else 0
        thin[sname] = (int(m.sum()), thin_to)
        rng = np.random.default_rng(SEED)
        # bootstrap weights: resample the scaffolds that have sites in this stratum
        _, blk = np.unique(scaf[m], return_inverse=True)
        nb = int(blk.max()) + 1 if blk.size else 0
        W = (np.random.default_rng(SEED).multinomial(nb, np.full(nb, 1.0 / nb), size=N_BOOT).astype(float)
             if nb else np.zeros((N_BOOT, 0)))

        def block_sum(v):
            return np.bincount(blk, weights=v.astype(float), minlength=nb)

        queries = [(l, "MeDIP", mref_c[m, j], malt_c[m, j], None) for j, l in enumerate(mlibs)]
        for j, l in enumerate(rlibs):
            qr, qa = rref_c[m, j], ralt_c[m, j]
            queries.append((l, "RNA_full", qr, qa, l))
            tot = (qr + qa).sum()
            fr = min(1.0, thin_to / tot) if tot else 0.0
            queries.append((l, "RNA_thinned", rng.binomial(qr, fr), rng.binomial(qa, fr), l))
        for q, qt, qr, qa, excl in queries:
            tg = targets(excl, m)
            res_q = []
            for tt, t, tr, ta in tg:
                r_ = dict(stratum=sname, query=q, query_type=qt, target=t, target_type=tt,
                          **compare(qr, qa, tr, ta))
                rows.append(r_)
                res_q.append((tt, t, r_["loglik"], site_ll(qr, qa, tr, ta)))
            sel, alt_is_f = origin_sites(excl, m)
            fa_s = np.where(sel, np.where(alt_is_f, qa, qr), 0)
            tot_s = np.where(sel, qr + qa, 0)
            fa, tot = int(fa_s.sum()), int(tot_s.sum())
            orow.append(dict(stratum=sname, query=q, query_type=qt, n_origin_sites=int(sel.sum()),
                             sites_with_reads=int(((qr + qa)[sel] > 0).sum()), reads=tot, reads_F_allele=fa,
                             frac_F_allele=fa / tot if tot else float("nan")))
            if qt == "RNA_full" or nb == 0:
                continue
            b = dict(stratum=sname, query=q, query_type=qt, n_blocks=nb, n_boot=N_BOOT)
            for tt in ("group", "origin"):
                cand = [x for x in res_q if x[0] == tt]
                S = np.column_stack([block_sum(x[3]) for x in cand])
                ll = np.array([x[2] for x in cand])
                best = int(np.argmax(ll))
                lo, hi = boot_ci(W, S, best)
                b.update({f"best_{tt}": cand[best][1], f"{tt}_margin": float(ll[best] - np.delete(ll, best).max()),
                          f"{tt}_margin_lo95": lo, f"{tt}_margin_hi95": hi,
                          f"{tt}_call": "clear" if lo > 0 else "not separable"})
            fb, tb = W @ block_sum(fa_s), W @ block_sum(tot_s)
            with np.errstate(invalid="ignore", divide="ignore"):
                fr = fb / tb
            fr = fr[np.isfinite(fr)]
            b.update(frac_F_allele=fa / tot if tot else float("nan"),
                     frac_F_lo95=float(np.percentile(fr, 2.5)) if fr.size else float("nan"),
                     frac_F_hi95=float(np.percentile(fr, 97.5)) if fr.size else float("nan"))
            brow.append(b)

    os.makedirs(res, exist_ok=True)
    for name, rs in (("genotype_check.tsv", rows), ("genotype_check_origin.tsv", orow),
                     ("genotype_check_bootstrap.tsv", brow)):
        if not rs:
            continue
        cols = list(rs[0].keys())
        write_atomic(os.path.join(res, name), lambda fh: fh.writelines(
            ["\t".join(cols) + "\n"] + ["\t".join(fmt(r[c]) for c in cols) + "\n" for r in rs]))

    def boot(s, q, qt):
        return next((x for x in brow if x["stratum"] == s and x["query"] == q and x["query_type"] == qt), None)

    def ranked(s, q, qt, tt):
        return sorted((r for r in rows if r["stratum"] == s and r["query"] == q and r["query_type"] == qt
                       and r["target_type"] == tt), key=lambda r: -r["loglik"])

    L = [f"Genotype check: {n} exonic SNP sites called from the {len(rlibs)} RNA-seq libraries. Score = log-likelihood "
         f"(natural log) of a query's reads (capped at {DP_CAP} per site, seeded draw) under each RNA pool's allele "
         "frequencies; margin = best minus the best other; 95% interval from a scaffold-level block bootstrap "
         f"({N_BOOT} resamples). A call is 'clear' only if that interval excludes zero, else 'not separable'. "
         f"Strata chosen on raw MeDIP depth summed over the {len(ip)} IP libraries.",
         "VV and MM MeDIP libraries are positive controls; the VM/MV labels are the open item.", ""]
    for sname, _ in strata:
        ns, tt_ = thin[sname]
        L.append(f"== stratum {sname}: {ns} sites; median MeDIP IP reads on them {tt_}")
        for qt in ("RNA_full", "RNA_thinned"):
            g_ok = o_ok = g_clear = o_clear = 0
            margins = []
            for l in rlibs:
                bg, bo = ranked(sname, l, qt, "group"), ranked(sname, l, qt, "origin")
                own_o = "F_origin" if origin_of[l] == "V" else "M_origin"
                g_ok += bg[0]["target"] == group_of[l]
                o_ok += bo[0]["target"] == own_o
                margins.append(bg[0]["loglik"] - bg[1]["loglik"])
                bb = boot(sname, l, qt)
                if bb:
                    g_clear += bb["best_group"] == group_of[l] and bb["group_call"] == "clear"
                    o_clear += bb["best_origin"] == own_o and bb["origin_call"] == "clear"
            extra = (f"; own group best AND clear in {g_clear}/{len(rlibs)}, own origin best AND clear in "
                     f"{o_clear}/{len(rlibs)}" if qt == "RNA_thinned" else "")
            L.append(f"  calibration {qt}: own group best in {g_ok}/{len(rlibs)}, own origin best in "
                     f"{o_ok}/{len(rlibs)}, median group margin {np.median(margins):.1f}{extra}")
        for r in med_rows:
            l = r["library"]
            bg, bo, bl = ranked(sname, l, "MeDIP", "group"), ranked(sname, l, "MeDIP", "origin"), ranked(sname, l, "MeDIP", "library")
            o = next(x for x in orow if x["stratum"] == sname and x["query"] == l and x["query_type"] == "MeDIP")
            gap = ", ".join(f"{x['target']} {x['loglik'] - bg[0]['loglik']:.1f}" for x in bg)
            bb = boot(sname, l, "MeDIP")
            if bb:
                gtxt = (f"{bb['group_call']}: margin {bb['group_margin']:.1f} "
                        f"[95% {bb['group_margin_lo95']:.1f}, {bb['group_margin_hi95']:.1f}]")
                otxt = (f"{bb['origin_call']}: margin {bb['origin_margin']:.1f} "
                        f"[95% {bb['origin_margin_lo95']:.1f}, {bb['origin_margin_hi95']:.1f}]")
                ftxt = f" [95% {bb['frac_F_lo95']:.3f}, {bb['frac_F_hi95']:.3f}]"
            else:
                gtxt = otxt = "not separable: no sites"
                ftxt = ""
            L.append(f"  {l} (NCBI {r['group'] or '-'}, thesis {r['medip_group_per_thesis'] or '-'}): best group "
                     f"{bg[0]['target']} ({gtxt}) [{gap}]; per-site mean loglik {bg[0]['loglik_per_site']:.3f}, "
                     f"per-site r with {bg[0]['target']} {bg[0]['corr']:.3f} ({bg[0]['corr_sites']} sites); "
                     f"best origin {bo[0]['target']} ({otxt}); best RNA library {bl[0]['target']}; "
                     f"{bg[0]['n_sites']} sites with reads, {bg[0]['n_reads']} reads after cap; "
                     f"F-allele fraction {o['frac_F_allele']:.3f}{ftxt} ({o['reads']} reads, "
                     f"{o['sites_with_reads']} origin sites)")
        fv = {x["query"]: x["frac_F_allele"] for x in orow if x["stratum"] == sname and x["query_type"] == "RNA_full"}
        L.append(f"  RNA F-allele fractions (leave-one-out site choice): F-origin "
                 f"{[round(fv[l], 3) for l in rlibs if origin_of[l] == 'V']}, M-origin "
                 f"{[round(fv[l], 3) for l in rlibs if origin_of[l] == 'M']}")
        L.append("")
    L.append("Reading: the VM/MV labels are resolved only if VV and MM MeDIP match their own pools with a "
             "'clear' call (bootstrap margin interval excluding zero) and the thinned calibration separates "
             "groups/origins; otherwise the honest answer is 'not separable'.")
    txt = "\n".join(L) + "\n"
    write_atomic(os.path.join(res, "genotype_check_verdict.txt"), lambda fh: fh.write(txt))
    print(txt)


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "select":
        select(*sys.argv[2:5])
    elif len(sys.argv) >= 6 and sys.argv[1] == "score":
        score(*sys.argv[2:6])
    else:
        sys.exit(__doc__)
