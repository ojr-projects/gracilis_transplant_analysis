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
  where MeDIP reads pile up. Writes sites.tsv (CHROM POS, for bcftools -T),
  sites_alleles.tsv and rna_counts.npz.
score: everything is reported per stratum of sites, chosen on MeDIP depth SUMMED over the 4
  IP libraries (unbiased as to which library matches which group): all sites; summed depth
  >= MIN_SUM_DP (default 8); top TOP_N (default 20000) sites by summed depth.
  (a) for every query (each MeDIP library; each RNA library as calibration, against pools
  that leave it out, at full depth and binomially thinned to the median MeDIP IP depth) and
  every target (each RNA library, each group pool VV/VM/MV/MM, each origin pool F/M):
  binomial log-likelihood of the query's reads given the target's allele frequencies
  (pseudocount 0.5, clipped to [0.01, 0.99]), per read, mean agreement, and Pearson r on
  sites with query depth >= 4.
  (b) origin-discriminating sites (|AF_F - AF_M| >= ORIGIN_DIFF, default 0.5, both pools
  depth >= 20): fraction of query reads carrying the F-origin-typical allele.
  (c) RESULTS_DIR/genotype_check.tsv, genotype_check_origin.tsv, genotype_check_verdict.txt.
Seeded (thinning): SEED, default 1.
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


# ---------------------------------------------------------------------- select
def select(rna_q, sheet, out):
    libs = [r["library"] for r in read_sheet(sheet, "RNA")]
    keys, ref, alt = [], [], []
    with open(rna_q) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 4 + len(libs) or "," in f[3] or len(f[2]) != 1 or len(f[3]) != 1:
                continue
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
    with open(os.path.join(out, "sites.tsv"), "w") as s1, open(os.path.join(out, "sites_alleles.tsv"), "w") as s2:
        for i in idx:
            c, p, r, a = keys[i]
            s1.write(f"{c}\t{p}\n")
            s2.write(f"{c}\t{p}\t{r}\t{a}\n")
    np.savez_compressed(os.path.join(out, "rna_counts.npz"), ref=ref[idx], alt=alt[idx], libs=np.array(libs))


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
    return dict(n_sites=int((n > 0).sum()), n_reads=reads, loglik=ll,
                loglik_per_read=ll / reads if reads else float("nan"),
                mean_agree=agree, corr_sites=int(m.sum()), corr=r)


def score(out, medip_q, sheet, res):
    d = np.load(os.path.join(out, "rna_counts.npz"))
    rref, ralt, rlibs = d["ref"], d["alt"], [str(x) for x in d["libs"]]
    rna_rows = {r["library"]: r for r in read_sheet(sheet, "RNA")}
    med_rows = read_sheet(sheet, "MeDIP")
    mlibs = [r["library"] for r in med_rows]
    sites = {}
    with open(os.path.join(out, "sites_alleles.tsv")) as fh:
        for i, line in enumerate(fh):
            c, p, r, a = line.split()
            sites[(c, int(p))] = (i, r, a)
    n = len(sites)
    mref, malt = np.zeros((n, len(mlibs)), np.int64), np.zeros((n, len(mlibs)), np.int64)
    with open(medip_q) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 4 + len(mlibs):
                continue
            k = (f[0], int(f[1]))
            if k not in sites:
                continue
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
    ip = [j for j, l in enumerate(mlibs) if l != "MeDIP_Input"]
    sum_dp = (mref[:, ip] + malt[:, ip]).sum(1)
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

    rows, orow, thin = [], [], {}
    for sname, m in strata:
        ipr = [int((mref[m, j] + malt[m, j]).sum()) for j in ip]
        thin_to = int(np.median(ipr)) if ipr else 0
        thin[sname] = (int(m.sum()), thin_to)
        rng = np.random.default_rng(SEED)
        queries = [(l, "MeDIP", mref[m, j], malt[m, j], None) for j, l in enumerate(mlibs)]
        for j, l in enumerate(rlibs):
            qr, qa = rref[m, j], ralt[m, j]
            queries.append((l, "RNA_full", qr, qa, l))
            tot = (qr + qa).sum()
            fr = min(1.0, thin_to / tot) if tot else 0.0
            queries.append((l, "RNA_thinned", rng.binomial(qr, fr), rng.binomial(qa, fr), l))
        for q, qt, qr, qa, excl in queries:
            for tt, t, tr, ta in targets(excl, m):
                rows.append(dict(stratum=sname, query=q, query_type=qt, target=t, target_type=tt,
                                 **compare(qr, qa, tr, ta)))
            sel, alt_is_f = origin_sites(excl, m)
            fa = int(np.where(alt_is_f, qa, qr)[sel].sum())
            tot = int((qr + qa)[sel].sum())
            orow.append(dict(stratum=sname, query=q, query_type=qt, n_origin_sites=int(sel.sum()),
                             sites_with_reads=int(((qr + qa)[sel] > 0).sum()), reads=tot, reads_F_allele=fa,
                             frac_F_allele=fa / tot if tot else float("nan")))

    os.makedirs(res, exist_ok=True)
    for name, rs in (("genotype_check.tsv", rows), ("genotype_check_origin.tsv", orow)):
        cols = list(rs[0].keys())
        with open(os.path.join(res, name), "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rs:
                fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")

    def ranked(s, q, qt, tt):
        return sorted((r for r in rows if r["stratum"] == s and r["query"] == q and r["query_type"] == qt
                       and r["target_type"] == tt), key=lambda r: -r["loglik"])

    L = [f"Genotype check: {n} exonic SNP sites called from the 12 RNA-seq libraries. Score = log-likelihood "
         "(natural log) of a query's reads under each RNA pool's allele frequencies; margin = best minus "
         "second best (roughly: < 2 weak, > 10 clear). Strata chosen on MeDIP depth summed over the 4 IP libraries.",
         "VV and MM MeDIP libraries are positive controls; the VM/MV labels are the open item.", ""]
    for sname, _ in strata:
        ns, tt_ = thin[sname]
        L.append(f"== stratum {sname}: {ns} sites; median MeDIP IP reads on them {tt_}")
        for qt in ("RNA_full", "RNA_thinned"):
            g_ok = o_ok = 0
            margins = []
            for l in rlibs:
                bg, bo = ranked(sname, l, qt, "group"), ranked(sname, l, qt, "origin")
                g_ok += bg[0]["target"] == group_of[l]
                o_ok += bo[0]["target"] == ("F_origin" if origin_of[l] == "V" else "M_origin")
                margins.append(bg[0]["loglik"] - bg[1]["loglik"])
            L.append(f"  calibration {qt}: own group best in {g_ok}/{len(rlibs)}, own origin best in "
                     f"{o_ok}/{len(rlibs)}, median group margin {np.median(margins):.1f}")
        for r in med_rows:
            l = r["library"]
            bg, bo, bl = ranked(sname, l, "MeDIP", "group"), ranked(sname, l, "MeDIP", "origin"), ranked(sname, l, "MeDIP", "library")
            o = next(x for x in orow if x["stratum"] == sname and x["query"] == l and x["query_type"] == "MeDIP")
            gap = ", ".join(f"{x['target']} {x['loglik'] - bg[0]['loglik']:.1f}" for x in bg)
            L.append(f"  {l} (NCBI {r['group'] or '-'}, thesis {r['medip_group_per_thesis'] or '-'}): best group "
                     f"{bg[0]['target']} by {bg[0]['loglik'] - bg[1]['loglik']:.1f} [{gap}]; best origin "
                     f"{bo[0]['target']} by {bo[0]['loglik'] - bo[1]['loglik']:.1f}; best RNA library "
                     f"{bl[0]['target']}; {bg[0]['n_sites']} sites with reads, {bg[0]['n_reads']} reads; "
                     f"F-allele fraction {o['frac_F_allele']:.3f} ({o['reads']} reads, {o['sites_with_reads']} origin sites)")
        fv = {x["query"]: x["frac_F_allele"] for x in orow if x["stratum"] == sname and x["query_type"] == "RNA_full"}
        L.append(f"  RNA F-allele fractions (leave-one-out site choice): F-origin "
                 f"{[round(fv[l], 3) for l in rlibs if origin_of[l] == 'V']}, M-origin "
                 f"{[round(fv[l], 3) for l in rlibs if origin_of[l] == 'M']}")
        L.append("")
    L.append("Reading: the VM/MV labels are resolved only if VV and MM MeDIP match their own pools with a clear "
             "margin and the calibration separates groups/origins; otherwise the honest answer is 'not separable'.")
    txt = "\n".join(L) + "\n"
    with open(os.path.join(res, "genotype_check_verdict.txt"), "w") as fh:
        fh.write(txt)
    print(txt)


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "select":
        select(*sys.argv[2:5])
    elif len(sys.argv) >= 6 and sys.argv[1] == "score":
        score(*sys.argv[2:6])
    else:
        sys.exit(__doc__)
