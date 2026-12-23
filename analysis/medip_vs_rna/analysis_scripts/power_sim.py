"""Step 1c: what could each test detect? Real MeDIP totals, SIMULATED expression. No joint real data."""
import sys; sys.dont_write_bytecode = True      # no __pycache__ directories
from common import *
rng = np.random.default_rng(3)
d = genome_order(medip("genebody")); d = d[d.ip >= 40].reset_index(drop=True)
p = share_model(d); N = d.ip.to_numpy(); n = len(d)
# excess dispersion falls with coverage; use the estimated phi per coverage class (medip_noise.tsv)
nz = pd.read_csv(f"{RAW}/medip_noise.tsv", sep="\t")
nz = nz[(nz.element == "genebody") & (nz.variant == "primary") & nz.model.str.contains("trends") & (nz.total_hi - nz.total_lo < 1e8) | ((nz.element == "genebody") & (nz.variant == "primary") & nz.model.str.contains("trends") & (nz.total_lo == 400))]
phi = np.interp(np.log(N), np.log(nz.total_lo * 1.5), nz.phi)
rows = []
for het in (0.5, 1.0, 1.5):                      # SD of ln(phi) between genes: unknown, so a range
    for r in (0, .05, .1, .2, .3, .5):
        out = []
        for _ in range(20):
            u = rng.normal(size=n); f = r * u + np.sqrt(1 - r * r) * rng.normal(size=n)       # latent flux
            ph = phi * np.exp(het * u - het ** 2 / 2)
            q = p * rng.gamma(1 / ph[:, None], ph[:, None], (n, 4)); q /= q.sum(1, keepdims=True)
            c = rng.multinomial(N, q).astype(float)
            _, x2 = excess(c, p)
            X = design(d, ["l_ip", "l_len"]); a, b = resid(rk(x2), X), resid(rk(f), X); out.append(np.corrcoef(a, b)[0, 1])
        rows.append(dict(sd_ln_phi=het, latent_r=r, observed_rho=np.mean(out), sd=np.std(out), power=np.mean(np.array(out) > 1.96 / np.sqrt(n))))
v = pd.DataFrame(rows); v["n"] = n; print(v.round(3).to_string()); v.to_csv(f"{RAW}/power_variance_test.tsv", sep="\t", index=False, float_format="%.4g")
# signed test: methylation share moves by exp(b * expression z); how large is the pooled correlation and does 1/24 result?
import itertools
rows = []
for b in (0, .005, .01, .02, .04):
    S = []; rank = []
    for _ in range(10):
        e = rng.normal(size=(n, 4)); e -= e.mean(1, keepdims=True)
        q = p * np.exp(b * e) * rng.gamma(1 / phi[:, None], phi[:, None], (n, 4)); q /= q.sum(1, keepdims=True)
        z, _ = excess(rng.multinomial(N, q).astype(float), p)
        s = np.array([(z * e[:, list(o)]).sum() / np.sqrt((z ** 2).sum() * (e ** 2).sum()) for o in itertools.permutations(range(4))])
        S.append(s[0]); rank.append((np.abs(s) >= abs(s[0])).sum())
    rows.append(dict(methylation_change_per_sd=np.exp(b) - 1, pooled_r=np.mean(S), frac_rank1=np.mean(np.array(rank) == 1)))
print(pd.DataFrame(rows).round(4).to_string())
