"""Rh-family gene models: expression, protein overlap, and whether two scaffolds carry the same locus.

Needs blastp and blastn (NCBI BLAST+ 2.12.0) on the PATH, and handoff/genome."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
import subprocess
import tempfile

from common import *

d, n = genes(), counts()
r = d[d.pfam.fillna("").str.split(",").map(lambda x: "Ammonium_transp" in x)].drop("AgraG012929")
assert len(r) == 8                     # AgraG012929 is a receptor guanylyl cyclase, not an Rh protein
keep = ["name", "baseMean", "chrom", "start", "end", "strand", "cds_len"] + [f"{a}_{c}" for c in CONTRASTS for a in ("lfc", "p", "padj")]
save(r[keep].reset_index(), "rh_genes.tsv")
save(n.loc[r.index].reset_index(), "rh_by_library.tsv")

prot, k = {}, None
with open(os.path.join(GENOME, "proteins.faa")) as fh:
    for line in fh:
        if line[0] == ">":
            k = line[1:].split()[0]
        elif k in r.index:
            prot[k] = prot.get(k, "") + line.strip().rstrip("*")
fai = {x.split()[0]: [int(v) for v in x.split()[1:]] for x in open(os.path.join(GENOME, "genome.fa.fai"))}


def scaffold(c):
    size, off, bases, width = fai[c]
    with open(os.path.join(GENOME, "genome.fa"), "rb") as fh:
        fh.seek(off)
        x = fh.read(size // bases * width + size % bases).replace(b"\n", b"").decode()
    assert len(x) == size
    return x


A, B = "JBTVQG010000245.1", "JBTVQG010000752.1"
REF = "AgraG007575"                    # full-length model on scaffold 245
sa, sb = scaffold(A)[:30000], scaffold(B)[:45000]
with tempfile.TemporaryDirectory() as tmp:
    f = lambda name, items: open(os.path.join(tmp, name), "w").write("".join(f">{i}\n{x}\n" for i, x in items))
    f("p.fa", prot.items()), f("ref.fa", [(REF, prot[REF])]), f("a.fa", [(A, sa)]), f("b.fa", [(B, sb)])
    out = lambda *a: [x.split("\t") for x in subprocess.run(a, cwd=tmp, check=True, text=True, capture_output=True).stdout.splitlines()]
    bp = out("blastp", "-query", "p.fa", "-subject", "ref.fa", "-evalue", "1e-10", "-outfmt",
             "6 qseqid pident length qstart qend sstart send bitscore qlen slen")
    bn = out("blastn", "-task", "blastn", "-query", "a.fa", "-subject", "b.fa", "-evalue", "1e-50", "-outfmt",
             "6 qstart qend sstart send pident length bitscore")
p = pd.DataFrame(bp, columns="gene identity aligned q_start q_end ref_start ref_end bitscore length ref_length".split())
p[p.columns[1:]] = p[p.columns[1:]].astype(float)
p = p.sort_values("bitscore", ascending=False).drop_duplicates("gene").sort_values("ref_start")
save(p, "rh_protein_alignment.tsv")
print(p.to_string())
b = pd.DataFrame(bn, columns="a_start a_end b_start b_end identity length bitscore".split()).astype(float)
b = b[b.bitscore >= 400].sort_values("a_start")
save(b, "rh_scaffold_alignment.tsv")
print(b.to_string())
print("weighted identity", round(np.average(b.identity, weights=b.length), 2), "over", int(b.length.sum()), "bp")

cds = []
want = {f'gene_id "{g}"': g for g in r.index}
with open(os.path.join(GENOME, "genes.gtf")) as fh:
    for line in fh:
        x = line.rstrip("\n").split("\t")
        if len(x) > 8 and x[2] == "CDS":
            g = want.get(x[8].split(";")[0])
            if g and f'transcript_id "{g}.t1"' in x[8]:
                cds.append((g, x[0], int(x[3]), int(x[4]), x[6]))
save(pd.DataFrame(cds, columns=["gene", "chrom", "start", "end", "strand"]), "rh_cds.tsv")
N = [(c, m.start() + 1, m.end()) for c, x in ((A, sa), (B, sb)) for m in re.finditer("[Nn]{20,}", x)]
save(pd.DataFrame(N, columns=["chrom", "start", "end"]), "rh_assembly_gaps.tsv")

# the three origin-associated models separately and added up
pair = ["AgraG013604", "AgraG028749"]
S = pd.DataFrame({REF: n.loc[REF], **{g: n.loc[g] for g in pair}})
S["sum"] = S.sum(axis=1)
save(S.T.rename_axis("model").reset_index(), "rh_near_identical_sum.tsv")
from scipy import stats
org = np.array([group(x)[0] == "V" for x in S.index])
rows = []
for c in S:
    y = np.log2(S[c] + 1)
    rows.append((c, S[c][org].mean(), S[c][~org].mean(), np.log2(S[c][org].mean() / S[c][~org].mean()),
                 stats.ttest_ind(y[org], y[~org]).pvalue))
w = pd.DataFrame(rows, columns=["model", "mean_furnas_origin", "mean_macela_origin", "log2_ratio", "t_test_p_log2"])
save(w, "rh_near_identical_origin.tsv")
print(w.round(3).to_string())
