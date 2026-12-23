"""Shared loading, covariate adjustment, nulls and MeDIP noise model for the methylation-expression tests."""
import os
import numpy as np, pandas as pd
import statsmodels.api as sm
from patsy import dmatrix
from scipy import stats

TOPIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(os.path.dirname(TOPIC)); RAW = os.path.join(TOPIC, "outputs_raw")
G = ["VV", "VM", "MV", "MM"]


def medip(el):
    t = pd.read_csv(f"{RAW}/medip_table.tsv.gz", sep="\t")
    d = t[(t.element == el) & (t.flagged == "no") & (t.Input >= 10)].copy()
    d["ip"] = d[G].sum(axis=1)
    d["level"] = np.log2((d.ip + 1) / d.ip.sum()) - np.log2((d.Input + 1) / d.Input.sum())
    d["l_len"] = np.log(d.length); d["l_inp"] = np.log((d.Input + 1) / d.length); d["l_ip"] = np.log(d.ip + 1)
    d["cpgd"] = d.nCpG / d.length; d["gc"] = (d.nC + d.nG) / d.called.clip(lower=1)
    d["cpg_oe"] = d.nCpG * d.called / (d.nC * d.nG).clip(lower=1)
    ex = t[t.element == "exon"].set_index("gene_id").length
    d["l_exon"] = np.log(d.gene_id.map(ex)); d["l_cds"] = np.log(d.cds_len.clip(lower=30))
    return d


def spl(x, df=5):
    x = pd.Series(np.asarray(x, float)); x = x.clip(*x.quantile([.002, .998]))
    return np.asarray(dmatrix(f"cr(x, df={df}) - 1", {"x": x}))[:, 1:]


def design(d, cols):
    return np.column_stack([np.ones(len(d))] + [spl(d[c]) for c in cols])


def resid(y, X):
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def rk(x):
    r = stats.rankdata(x); return (r - r.mean()) / r.std()


def partial(d, x, y, cov, rng, n_shift=2000, n_boot=1000, block=50):
    """Partial Spearman rho of x and y given splines of cov.

    d must be in genome order. p: circular shifts of the x residual along the genome (keeps the
    autocorrelation of both). Interval: bootstrap of blocks of 50 consecutive genes."""
    X = design(d, cov)
    a, b = resid(rk(d[x]), X), resid(rk(d[y]), X)
    a, b = a / a.std(), b / b.std(); n = len(a); r = (a * b).mean()
    F = np.fft.irfft(np.fft.rfft(b) * np.conj(np.fft.rfft(a)), n) / n         # rho at every circular shift
    null = F[rng.integers(block, n - block, n_shift)]
    nb = n // block; k = np.arange(nb * block).reshape(nb, block)
    ab, aa, bb = ((u[k]).sum(1) for u in (a * b, a * a, b * b))
    i = rng.integers(0, nb, (n_boot, nb)); bs = ab[i].sum(1) / np.sqrt(aa[i].sum(1) * bb[i].sum(1))
    return dict(n=n, rho=r, lo=np.quantile(bs, .025), hi=np.quantile(bs, .975), null_sd=null.std(),
                p=(1 + (np.abs(null) >= abs(r)).sum()) / (1 + n_shift), rho_raw=stats.spearmanr(d[x], d[y])[0]), a, b


def share_model(d):
    """Expected share of each gene's MeDIP reads per library: size factor plus smooth library-specific
    trends on CpG density, GC, length, Input density and total."""
    c = d[G].to_numpy(float); B = np.column_stack([np.ones(len(d))] + [spl(d[k], 4) for k in ("cpgd", "gc", "l_len", "l_inp", "l_ip")])
    eta = np.zeros(c.shape)
    for j in range(3):
        y = c[:, [j, 3]]; k = y.sum(1) > 0
        eta[k, j] = B[k] @ sm.GLM(y[k], B[k], family=sm.families.Binomial()).fit().params
    p = np.exp(eta); return p / p.sum(1, keepdims=True)


def excess(c, p):
    """Pearson residuals (genes x 4) and their sum of squares: 3 on average under pure counting noise."""
    mu = c.sum(1, keepdims=True) * p; z = (c - mu) / np.sqrt(mu)
    return z, (z ** 2).sum(1)


def genome_order(d):
    return d.sort_values(["chrom", "start"], kind="stable").reset_index(drop=True)
