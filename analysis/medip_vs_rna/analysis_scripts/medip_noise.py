"""Step 1: MeDIP on its own. How much between-library variance exceeds counting noise?

No expression data are read. Terms:
  efficiency trend  library-specific smooth dependence of the count ratio on CpG density, GC, length,
                    Input density and mean level (IP efficiency and size selection, i.e. technical)
  excess dispersion phi in Var = mu + phi mu^2, over the 4 libraries, after size factors
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
from patsy import dmatrix

TOPIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(TOPIC, "outputs_raw")
G = ["VV", "VM", "MV", "MM"]
rng = np.random.default_rng(1)

t = pd.read_csv(f"{RAW}/medip_table.tsv.gz", sep="\t")
t = t[t.flagged == "no"]


def mor(c):
    c = c[(c > 0).all(1)]
    l = np.log(c)
    s = np.exp(np.median(l - l.mean(1, keepdims=True), 0))
    return s / np.exp(np.log(s).mean())


def covs(d):
    X = pd.DataFrame({
        "cpg": np.log((d.nCpG + 1) / d.length), "gc": (d.nC + d.nG) / d.called.clip(lower=1),
        "len": np.log(d.length), "inp": np.log((d.Input + 1) / d.length)}, index=d.index)
    X["lev"] = np.log((d[G].sum(axis=1) + 1) / d.length)
    return X.fillna(X.median())


def basis(X):
    parts = []
    for c in X:
        x = X[c].clip(*X[c].quantile([.005, .995]))
        parts.append(np.asarray(dmatrix("cr(x, df=4) - 1", {"x": x}))[:, 1:])
    return np.column_stack([np.ones(len(X))] + parts)


def fit_mu(c, B):
    """Expected counts given the gene total: multinomial with library-specific smooth shares.

    Fitted as 3 binomial GLMs against MM; returns mu (genes x 4) that sums to the gene total."""
    eta = np.zeros(c.shape)
    for j in range(3):
        y = np.column_stack([c[:, j], c[:, 3]])
        k = y.sum(1) > 0
        eta[k, j] = B[k] @ sm.GLM(y[k], B[k], family=sm.families.Binomial()).fit().params
    p = np.exp(eta); p /= p.sum(1, keepdims=True)
    return p * c.sum(1, keepdims=True), p


def phi_mom(c, p):
    """Common phi by moments, conditional on gene totals: E[sum (y-Np)^2/(Np)] = 3 + phi*N*(...)."""
    N = c.sum(1)
    mu = N[:, None] * p
    x2 = ((c - mu) ** 2 / mu).sum(1)
    # for y ~ NB(mu,phi) and total fixed approximately: E x2 = 3 + phi*N*(1 - sum p^2) approx
    w = N * (1 - (p ** 2).sum(1))
    return (x2 - 3).sum() / w.sum(), x2


rows, trends, rel = [], [], []
for el in ("promoter", "exon", "intron", "genebody"):
    for var in ("", "_dup"):
        d = t[t.element == el]
        c0 = d[[g + var for g in G]].to_numpy(float)
        keep = c0.sum(1) >= 8
        d, c = d[keep], c0[keep]
        s = mor(c); s_tot = c.sum(0) / np.exp(np.log(c.sum(0)).mean())
        p_flat = np.tile(c.sum(0) / c.sum(), (len(c), 1))
        B = basis(covs(d))
        _, p_tr = fit_mu(c, B)
        if var == "":
            X = covs(d)
            for k in X:
                q = pd.qcut(X[k], 5, labels=False, duplicates="drop")
                for b in range(q.max() + 1):
                    m = (q == b).to_numpy()
                    r = np.log2(c[m].sum(0) / c.sum(0)); r -= r.mean()
                    trends.append(dict(element=el, covariate=k, quintile=b + 1, **dict(zip(G, r.round(3)))))
        for lab, p in (("size factor only", p_flat), ("size factor + efficiency trends", p_tr)):
            for lo, hi in ((8, 20), (20, 40), (40, 80), (80, 160), (160, 400), (400, 1e9), (8, 1e9)):
                m = (c.sum(1) >= lo) & (c.sum(1) < hi)
                if m.sum() < 50: continue
                phi, x2 = phi_mom(c[m], p[m])
                bs = [phi_mom(c[m][i], p[m][i])[0] for i in (rng.integers(0, m.sum(), m.sum()) for _ in range(200))]
                N = np.median(c[m].sum(1))
                sim = np.array([rng.multinomial(int(n), q) for n, q in zip(c[m].sum(1), p[m])], float)
                rows.append(dict(element=el, variant=var or "primary", model=lab, total_lo=lo, total_hi=hi, genes=m.sum(),
                                 pearson_per_df=x2.sum() / (3 * m.sum()), poisson_sim_per_df=phi_mom(sim, p[m])[1].sum() / (3 * m.sum()),
                                 phi=phi, phi_lo=np.quantile(bs, .025), phi_hi=np.quantile(bs, .975),
                                 excess_cv=np.sqrt(max(phi, 0)), poisson_cv=1 / np.sqrt(N / 4),
                                 frac_p05=(stats.chi2.sf(x2, 3) < .05).mean()))
        # reliability by binomial thinning: split every read at random into halves A and B
        A = rng.binomial(c.astype(int), .5).astype(float); Bh = c - A
        for lo, hi in ((8, 40), (40, 160), (160, 1e9), (40, 1e9)):
            m = (c.sum(1) >= lo) & (c.sum(1) < hi) & (A.sum(1) >= 4) & (Bh.sum(1) >= 4)
            if m.sum() < 100: continue
            def dev(y):
                mu = y.sum(1, keepdims=True) * p_tr[m]
                z = (y - mu) / np.sqrt(mu)
                return z, (z ** 2).sum(1)
            zA, xA = dev(A[m]); zB, xB = dev(Bh[m])
            rs = np.mean([stats.pearsonr(zA[:, j], zB[:, j])[0] for j in range(4)])
            rv = stats.spearmanr(xA, xB)[0]
            rel.append(dict(element=el, variant=var or "primary", total_lo=lo, total_hi=hi, genes=m.sum(),
                            signed_half=rs, signed_full=2 * rs / (1 + rs), variance_half=rv, variance_full=2 * rv / (1 + rv)))
        if var == "" : print(el, "median-of-ratios", s.round(3), "totals", s_tot.round(3))

pd.set_option("display.width", 250)
r = pd.DataFrame(rows); r.to_csv(f"{RAW}/medip_noise.tsv", sep="\t", index=False, float_format="%.4g")
print(r.round(3).to_string())
tr = pd.DataFrame(trends); tr.to_csv(f"{RAW}/medip_trends.tsv", sep="\t", index=False); print(tr.to_string())
rl = pd.DataFrame(rel); rl.to_csv(f"{RAW}/medip_reliability.tsv", sep="\t", index=False, float_format="%.4g"); print(rl.round(3).to_string())
