#!/usr/bin/env bash
# Synthetic test of the MeDIP input-region filter in medip_fold_change.py.
# Needs python3 with pandas+scipy (PY, default python3). Usage: tests/test_medip_filter.sh [workdir]
# Optional: OLD_SCRIPT=<earlier medip_fold_change.py> also diffs the unfiltered outputs against it.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
SCRIPT=$HERE/../medip_fold_change.py
PY=${PY:-python3}   # may be a command, e.g. "micromamba run -n annot python3"
W=${1:-${TMPDIR:-/tmp}/medip_filter_test}
rm -rf "$W"; mkdir -p "$W/counts" "$W/counts_dropped"
printf 'library\tassay\tgroup\tmedip_group_per_thesis\n' > "$W/sheet.tsv"  # the thesis column stays in the sheet (a record) but is ignored
printf 'MeDIP_VV_6F\tMeDIP\tVV\tVV\nMeDIP_VM_10F\tMeDIP\tVM\tMV\nMeDIP_MV_6M\tMeDIP\tMV\tVM\nMeDIP_MM_10M\tMeDIP\tMM\tMM\nMeDIP_Input\tMeDIP\tInput\t\n' >> "$W/sheet.tsv"
# counts: 800 genes x 4 elements; flags: every 10th gene flagged for exon, every 7th for promoter,
# gene 3 flagged for intron only; a flagged gene absent from the counts and an unknown element row
# must be harmless. counts_dropped/ = the same tables with the flagged rows removed by hand.
$PY - "$W" <<'PY'
import sys, numpy as np, pandas as pd
w = sys.argv[1]; rng = np.random.default_rng(1)
libs = ["MeDIP_VV_6F", "MeDIP_VM_10F", "MeDIP_MV_6M", "MeDIP_MM_10M", "MeDIP_Input"]
fl = []
for el, step in [("promoter", 7), ("exon", 10), ("intron", 0), ("genebody", 0)]:
    g = [f"g{i:04d}" for i in range(800)]
    mu = rng.gamma(2, 15, size=800)
    c = pd.DataFrame({l: rng.poisson(mu * f) for l, f in zip(libs, [1, 1.3, 0.8, 1.1, 0.5])}, index=g)
    c.index.name = "gene_id"
    c.loc["g0005", "MeDIP_VM_10F"] *= 20          # a planted outlier, inside a flagged exon below
    c.to_csv(f"{w}/counts/medip_counts_{el}.tsv", sep="\t")
    flag = [i % step == 0 if step else (el == "intron" and i == 3) for i in range(800)]
    if el == "exon": flag[5] = True
    fl += [dict(gene_id=x, element=el, length_bp=1000, frac_high=0.9 if f else 0, frac_low=0,
                flagged="yes" if f else "no", annotation_tag="t1") for x, f in zip(g, flag)]
    c[[not f for f in flag]].to_csv(f"{w}/counts_dropped/medip_counts_{el}.tsv", sep="\t")
fl.append(dict(gene_id="gNotCounted", element="exon", length_bp=10, frac_high=1, frac_low=0, flagged="yes", annotation_tag="t1"))
fl.append(dict(gene_id="g0001", element="utr", length_bp=10, frac_high=1, frac_low=0, flagged="yes", annotation_tag="t1"))
pd.DataFrame(fl).to_csv(f"{w}/counts/input_region_flags.tsv", sep="\t", index=False)
PY
FC() { $PY "$SCRIPT" --sheet "$W/sheet.tsv" --variant primary "$@"; }
fail=0
FC --counts-dir "$W/counts" --outdir "$W/plain" > "$W/plain.log"
# stale outputs of the retired thesis labelling are deleted from both output dirs
mkdir -p "$W/flt/input_filtered"; touch "$W/flt/medip_fc_OvO_exon_thesis.tsv" "$W/flt/input_filtered/medip_fc_SvC_intron_thesis.tsv"
FC --counts-dir "$W/counts" --outdir "$W/flt" --flags "$W/counts/input_region_flags.tsv" --expect-tag t1 \
   --filtered-outdir "$W/flt/input_filtered" > "$W/flt.log"
FC --counts-dir "$W/counts_dropped" --outdir "$W/byhand" > "$W/byhand.log"
# 1. unfiltered outputs do not depend on the filter options
diff -r --exclude=input_filtered --exclude=medip_input_filter_comparison.tsv "$W/plain" "$W/flt" \
  || { echo "FAIL: unfiltered outputs change with --flags"; fail=1; }
# 2. the filtered set equals the analysis of the counts with exactly the flagged rows removed
diff -r "$W/byhand" "$W/flt/input_filtered" || { echo "FAIL: filtered set != flagged rows dropped"; fail=1; }
# 3. no flagged gene in a filtered table; the planted exon outlier g0005 is in the unfiltered one
for el in promoter exon intron; do
  n=$(awk -F'\t' -v e=$el '$2==e && $6=="yes"{print $1}' "$W/counts/input_region_flags.tsv" \
      | grep -cxFf - <(cut -f1 "$W/flt/input_filtered/medip_fc_OvO_${el}_ncbi.tsv") || true)
  [[ $n == 0 ]] || { echo "FAIL: $n flagged $el genes in the filtered table"; fail=1; }
done
grep -q '^g0005' "$W/flt/medip_fc_OvO_exon_ncbi.tsv" || { echo "FAIL: g0005 missing unfiltered"; fail=1; }
grep -q '^g0003' "$W/flt/input_filtered/medip_fc_OvO_exon_ncbi.tsv" || { echo "FAIL: g0003 (intron-only flag) dropped from exon"; fail=1; }
# 3b. NCBI labelling only: no thesis output, the sheet column medip_group_per_thesis is not read
[[ -z $(find "$W" -name '*thesis*') ]] || { echo "FAIL: thesis-labelled outputs present"; fail=1; }
# 4. comparison table: 12 rows (3 contrasts x 4 elements, labelling ncbi), dropped counts per element
$PY - "$W" <<'PY' || fail=1
import sys, pandas as pd
w = sys.argv[1]
c = pd.read_csv(f"{w}/flt/medip_input_filter_comparison.tsv", sep="\t")
d = c.groupby("element").features_dropped.first().to_dict()
assert len(c) == 12, len(c)
assert (c.labelling == "ncbi").all()
for f in ["flt/summary_medip.tsv", "flt/medip_pair_correlation.tsv"]:
    assert set(pd.read_csv(f"{w}/{f}", sep="\t").labelling) == {"ncbi"}, f
assert d == {"promoter": 115, "exon": 81, "intron": 1, "genebody": 0}, d
assert (c.rows_after_prefilter_unfiltered - c.rows_after_prefilter_filtered == c.element.map(d)).all()
for col in ["tested", "hits", "discordant", "pair_spearman"]:
    assert {f"{col}_unfiltered", f"{col}_filtered"} <= set(c.columns), col
g = c[c.element == "genebody"]
assert (g.tested_unfiltered == g.tested_filtered).all() and (g.pair_spearman_unfiltered == g.pair_spearman_filtered).all()
assert (c.flag_tag == "t1").all()
PY
# 5. wrong tag or missing table: filtered set skipped with a note, unfiltered outputs unchanged
FC --counts-dir "$W/counts" --outdir "$W/badtag" --flags "$W/counts/input_region_flags.tsv" --expect-tag t2 \
   --filtered-outdir "$W/badtag/input_filtered" > /dev/null 2> "$W/badtag.err"
grep -q 'NOTE: .*tags are never mixed' "$W/badtag.err" || { echo "FAIL: no tag note"; fail=1; }
[[ ! -e $W/badtag/input_filtered && ! -e $W/badtag/medip_input_filter_comparison.tsv ]] || { echo "FAIL: filtered set written with wrong tag"; fail=1; }
diff -r "$W/plain" "$W/badtag" || { echo "FAIL: unfiltered outputs differ (bad tag)"; fail=1; }
FC --counts-dir "$W/counts" --outdir "$W/noflags" --flags "$W/none.tsv" --expect-tag t1 \
   --filtered-outdir "$W/noflags/input_filtered" > /dev/null 2> "$W/noflags.err"
grep -q 'NOTE: no input flag table' "$W/noflags.err" || { echo "FAIL: no missing-table note"; fail=1; }
diff -r "$W/plain" "$W/noflags" || { echo "FAIL: unfiltered outputs differ (no flags)"; fail=1; }
# 6. optional: outputs (unfiltered and input-filtered) identical to an earlier version of the script
#    once that version's thesis-labelled files and rows are removed (OLD_SCRIPT may predate both the
#    thesis removal and the input filter; without the filter only the unfiltered set is compared)
if [[ -n ${OLD_SCRIPT:-} ]]; then
  $PY "$OLD_SCRIPT" --sheet "$W/sheet.tsv" --variant primary --counts-dir "$W/counts" --outdir "$W/old" \
      --flags "$W/counts/input_region_flags.tsv" --expect-tag t1 --filtered-outdir "$W/old/input_filtered" > /dev/null 2>&1 \
    || $PY "$OLD_SCRIPT" --sheet "$W/sheet.tsv" --variant primary --counts-dir "$W/counts" --outdir "$W/old" > /dev/null
  $PY - "$W/old" <<'PY'
import os, sys, pandas as pd
for r, _, fs in os.walk(sys.argv[1]):
    for f in fs:
        p = os.path.join(r, f)
        if f.endswith("_thesis.tsv"):
            os.remove(p); continue
        with open(p) as fh:
            lines = fh.read().split("\n")
        h = lines[0].split("\t")
        if "labelling" in h:
            i = h.index("labelling")
            with open(p, "w") as fh:
                fh.write("\n".join(l for l in lines if not (l and l.split("\t")[i] == "thesis")))
PY
  ex=(); [[ -d $W/old/input_filtered ]] || ex=(--exclude=input_filtered --exclude=medip_input_filter_comparison.tsv)
  diff -r "${ex[@]}" "$W/old" "$W/flt" \
    && echo "NCBI outputs byte-identical to $OLD_SCRIPT (thesis files/rows removed)" || { echo "FAIL: differs from $OLD_SCRIPT"; fail=1; }
fi
[[ $fail == 0 ]] && echo "stage 11 MeDIP input-filter test: PASS" || { echo "stage 11 MeDIP input-filter test: FAIL"; exit 1; }
