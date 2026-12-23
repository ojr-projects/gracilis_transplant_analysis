"""DNA read depth over the two near-identical Rh copies: one locus assembled twice, or two loci?

Two versions of one locus would each sit near half the depth of their flanks and add up to one flank's worth.
Reads the BAMs made by 05_rh_depth_map.sh (directory in RH_DEPTH_DIR); needs samtools on the PATH.
Reads are counted by their leftmost aligned base, any mapping quality, primary alignments only."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
import subprocess

from common import *

D = os.environ["RH_DEPTH_DIR"]
A, B = "JBTVQG010000245.1", "JBTVQG010000752.1"
gaps = tsv(os.path.join(RAW, "rh_assembly_gaps.tsv"))
SAMPLES = {"wgs": "Genome-sequencing reads, Furnas isolate (SRR36865213, read 1, first 13 M)", "input": "MeDIP input, four groups mixed (SRR8450109)"}
REGIONS = [("copy_245", A, 2846, 17637, "copy on …0245.1 (AgraG007575)"), ("copy_752_main", B, 1, 10645, "copy on …0752.1, main block (AgraG013604)"),
           ("copy_752_first_exons", B, 35654, 37554, "copy on …0752.1, first-exons block (AgraG028749)"),
           ("between_752", B, 16046, 35653, "…0752.1 between the two blocks"),
           ("flank_245", A, 25000, 255000, "flank of …0245.1"), ("flank_752", B, 45000, 113000, "flank of …0752.1")]


def starts(bam, chrom, a, b):
    o = subprocess.run(["samtools", "view", "-F", "0x904", bam, f"{chrom}:{a}-{b}"], capture_output=True, text=True, check=True).stdout
    x = np.array([int(l.split("\t", 4)[3]) for l in o.splitlines()], dtype=int)
    return x[(x >= a) & (x <= b)]


def ungapped(chrom, a, b):
    g = gaps[gaps.chrom == chrom]
    return b - a + 1 - sum(max(0, min(b, e) - max(a, s) + 1) for s, e in zip(g.start, g.end))


rows, win = [], []
for k, label in SAMPLES.items():
    bam = os.path.join(D, k + ".bam")
    flank = {}
    for name, chrom, a, b, what in REGIONS:
        x = starts(bam, chrom, a, b)
        if name.startswith("flank"):                      # median of 2 kb windows, robust to repeats
            h = np.histogram(x, bins=np.arange(a, b + 1, 2000))[0] / 2
            flank[chrom] = np.median(h)
            rows.append(dict(sample=k, region=name, description=what, chrom=chrom, start=a, end=b, reads=len(x), bp=b - a + 1,
                             reads_per_kb=flank[chrom], q25=np.percentile(h, 25), q75=np.percentile(h, 75)))
        else:
            bp = ungapped(chrom, a, b)
            rows.append(dict(sample=k, region=name, description=what, chrom=chrom, start=a, end=b, reads=len(x), bp=bp, reads_per_kb=1000 * len(x) / bp))
    for r in rows:
        if r["sample"] == k:
            r["relative_to_flank"] = r["reads_per_kb"] / flank[r["chrom"]]
            r["sample_description"] = label
    for chrom, end in ((A, 20000), (B, 39000)):          # the stretch drawn in the figure
        x = starts(bam, chrom, 1, end)
        for a in range(1, end, 1000):
            bp = ungapped(chrom, a, a + 999)
            n = int(((x >= a) & (x < a + 1000)).sum())
            win.append(dict(sample=k, chrom=chrom, start=a, end=a + 999, ungapped_bp=bp, reads=n,
                            relative_to_flank=(1000 * n / bp) / flank[chrom] if bp >= 300 else np.nan))
s_ = pd.DataFrame(rows)
save(s_, "rh_depth_summary.tsv")
save(pd.DataFrame(win), "rh_depth_windows.tsv")
w = s_[s_["sample"] == "wgs"].set_index("region").relative_to_flank
print(f"wgs: copy on 245 {w['copy_245']:.2f}, copy on 752 {w['copy_752_main']:.2f}; sum {w['copy_245'] + w['copy_752_main']:.2f} (one locus in two versions would give 1)")
