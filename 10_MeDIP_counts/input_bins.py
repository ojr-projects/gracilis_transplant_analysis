#!/usr/bin/env python3
"""Flag artefact regions from the MeDIP input (gDNA) library, in fixed genomic bins.

usage: input_bins.py --bins-fc FC_TXT --saf ELEMENTS_SAF --outdir DIR --tag ANNOT_TAG [options]

FC_TXT is featureCounts output for the input BAM over fixed bins (one SAF row per bin, reads
counted at their 5' base, MAPQ >= 10, primary, duplicates as for the variant). Writes
  DIR/input_bins.tsv.gz        chr start end length count expected ratio flag
  DIR/input_bins_summary.tsv   bins and Mb per flag class, plus the parameters and rates used
  DIR/input_region_flags.tsv   gene_id element length_bp frac_high frac_low flagged annotation_tag

Rules (all thresholds are options, defaults below):
  rate      = median(count / length) over full-length bins with count > 0 (zero bins are mostly
              unmappable sequence and would drag the rate down); expected = rate x bin length,
              so scaffold-end partial bins get a proportionally smaller expectation.
  unjudged  = expected < --min-expected (20 reads): bin too short to call either way; never flagged.
  low       = count <= --low-frac (0.1) x expected AND Poisson P(X <= count | expected) < --p (1e-6)
              (unmappable / absent sequence: at ~60 reads per 10 kb, zero is not chance).
  high      = ratio = count / expected > max(--high-min-fold (2), median + --high-k (5) x MAD_scaled)
              AND Poisson P(X >= count | expected) < --p; median and MAD (x 1.4826) of the ratio
              over judged, non-low bins (collapsed repeats / copy-number artefacts).
  feature   = a meta-feature (gene_id|element; its SAF intervals merged) is flagged when
              frac_high + frac_low >= --feature-min-frac (0.5) of its length.
The input is used only to flag artefact regions, never to normalise per-gene counts.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from math import lgamma, log


def pois_cdf(c, lam):
    """P(X <= c), X ~ Poisson(lam); exact sum in log space (no scipy in the map env)."""
    k = np.arange(int(c) + 1)
    lt = -lam + k * log(lam) - np.array([lgamma(i + 1) for i in k])
    m = lt.max()
    return float(min(1.0, np.exp(m) * np.exp(lt - m).sum()))


def low_tail(count, lam):
    return np.array([pois_cdf(c, l) for c, l in zip(count, lam)])


def high_tail(count, lam):
    """P(X >= c) = 1 - P(X <= c - 1)."""
    return np.array([1.0 - pois_cdf(c - 1, l) if c > 0 else 1.0 for c, l in zip(count, lam)])


def merge_intervals(saf):
    """Merge overlapping/adjacent intervals within each (GeneID, Chr)."""
    s = saf.sort_values(['GeneID', 'Chr', 'Start', 'End'], kind='mergesort').reset_index(drop=True)
    key = s['GeneID'] + '\t' + s['Chr']
    prev_end = s.groupby(key, sort=False)['End'].cummax().groupby(key, sort=False).shift()
    new = prev_end.isna() | (s['Start'] > prev_end + 1)
    s['cl'] = new.cumsum()
    return s.groupby('cl', sort=False).agg(GeneID=('GeneID', 'first'), Chr=('Chr', 'first'),
                                           Start=('Start', 'min'), End=('End', 'max'))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bins-fc', required=True)
    ap.add_argument('--saf', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--tag', required=True, help='annotation tag of the SAF')
    ap.add_argument('--bin', type=int, required=True, help='nominal bin size (bp)')
    ap.add_argument('--min-expected', type=float, default=20)
    ap.add_argument('--low-frac', type=float, default=0.1)
    ap.add_argument('--high-k', type=float, default=5)
    ap.add_argument('--high-min-fold', type=float, default=2)
    ap.add_argument('--p', type=float, default=1e-6)
    ap.add_argument('--feature-min-frac', type=float, default=0.5)
    a = ap.parse_args()

    fc = pd.read_csv(a.bins_fc, sep='\t', comment='#', dtype={'Chr': str})
    fc = fc.rename(columns={fc.columns[-1]: 'count'})
    b = pd.DataFrame({'chr': fc['Chr'].astype(str), 'start': fc['Start'].astype('int64'),
                      'end': fc['End'].astype('int64'), 'length': fc['Length'].astype('int64'),
                      'count': fc['count'].astype('int64')})
    pos = b.groupby('chr', sort=False).cumcount()
    runs = int(b['chr'].ne(b['chr'].shift()).sum())
    if runs != b['chr'].nunique() or not (b['start'] == pos * a.bin + 1).all():
        sys.exit(f'ERROR: {a.bins_fc}: bins are not a contiguous {a.bin} bp grid per scaffold')
    full = (b['length'] == a.bin) & (b['count'] > 0)
    if full.sum() < 10:  # cannot happen on the real genome (~59k bins); written for tiny test genomes
        print(f'WARNING: only {full.sum()} full-length bins with reads: input rate not estimable, '
              'no input region flags written', file=sys.stderr)
        return
    rate = float(np.median(b.loc[full, 'count'] / b.loc[full, 'length']))
    b['expected'] = rate * b['length']
    b['ratio'] = b['count'] / b['expected']
    judged = b['expected'] >= a.min_expected
    low = judged & (b['count'] <= a.low_frac * b['expected'])
    low[low] = low_tail(b.loc[low, 'count'], b.loc[low, 'expected']) < a.p
    ref = b.loc[judged & ~low, 'ratio']
    med = float(ref.median())
    mad = float(1.4826 * (ref - med).abs().median())
    high_thr = max(a.high_min_fold, med + a.high_k * mad)
    high = judged & ~low & (b['ratio'] > high_thr)
    high[high] = high_tail(b.loc[high, 'count'], b.loc[high, 'expected']) < a.p
    b['flag'] = np.select([~judged, low, high], ['unjudged', 'low', 'high'], 'ok')
    os.makedirs(a.outdir, exist_ok=True)
    out = b.copy()
    out['expected'] = out['expected'].round(2)
    out['ratio'] = out['ratio'].round(4)
    tmp = os.path.join(a.outdir, '.input_bins.tsv.gz.tmp')
    out.to_csv(tmp, sep='\t', index=False, compression='gzip')
    os.replace(tmp, os.path.join(a.outdir, 'input_bins.tsv.gz'))

    rows = []
    for f in ['ok', 'high', 'low', 'unjudged']:
        m = b['flag'] == f
        rows.append(dict(item=f'bins_{f}', value=int(m.sum())))
        rows.append(dict(item=f'Mb_{f}', value=round(b.loc[m, 'length'].sum() / 1e6, 3)))
    rows += [dict(item=k, value=v) for k, v in [
        ('bin_size', a.bin), ('total_reads_in_bins', int(b['count'].sum())),
        ('rate_reads_per_kb', round(rate * 1000, 4)), ('expected_full_bin', round(rate * a.bin, 2)),
        ('ratio_median', round(med, 4)), ('ratio_mad_scaled', round(mad, 4)),
        ('high_ratio_threshold', round(high_thr, 4)), ('min_expected', a.min_expected),
        ('low_frac', a.low_frac), ('high_k', a.high_k), ('high_min_fold', a.high_min_fold),
        ('poisson_p', a.p), ('feature_min_frac', a.feature_min_frac), ('annotation_tag', a.tag)]]

    # per-feature overlap with flagged bins (bins are a fixed grid from position 1 per scaffold)
    saf = pd.read_csv(a.saf, sep='\t', dtype={'GeneID': str, 'Chr': str})
    iv = merge_intervals(saf[['GeneID', 'Chr', 'Start', 'End']])
    off = b.reset_index().groupby('chr')['index'].min()
    nb = b.groupby('chr').size()
    miss = sorted(set(iv['Chr']) - set(off.index))
    if miss:
        sys.exit(f'ERROR: SAF scaffolds absent from the bins (BAM header): {miss[:5]}')
    st, en = iv['Start'].to_numpy(), iv['End'].to_numpy()
    first = (st - 1) // a.bin
    last = np.minimum((en - 1) // a.bin, nb.loc[iv['Chr']].to_numpy() - 1)
    n = np.maximum(last - first + 1, 0)
    rep = np.repeat(np.arange(len(iv)), n)
    k = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
    bi = first[rep] + k
    gidx = off.loc[iv['Chr']].to_numpy()[rep] + bi
    bs, be = b['start'].to_numpy()[gidx], b['end'].to_numpy()[gidx]
    ov = np.minimum(en[rep], be) - np.maximum(st[rep], bs) + 1
    fl = b['flag'].to_numpy()[gidx]
    iv['len'] = en - st + 1
    iv['hi'] = np.bincount(rep, weights=ov * (fl == 'high'), minlength=len(iv))
    iv['lo'] = np.bincount(rep, weights=ov * (fl == 'low'), minlength=len(iv))
    g = iv.groupby('GeneID', sort=True)[['len', 'hi', 'lo']].sum()
    sp = g.index.to_series().str.rsplit('|', n=1, expand=True)
    r = pd.DataFrame({'gene_id': sp[0].values, 'element': sp[1].values,
                      'length_bp': g['len'].astype('int64').values,
                      'frac_high': (g['hi'] / g['len']).round(4).values,
                      'frac_low': (g['lo'] / g['len']).round(4).values})
    r['flagged'] = np.where(r['frac_high'] + r['frac_low'] >= a.feature_min_frac, 'yes', 'no')
    r['annotation_tag'] = a.tag
    r = r.sort_values(['element', 'gene_id'], kind='mergesort')
    tmp = os.path.join(a.outdir, '.input_region_flags.tsv.tmp')
    r.to_csv(tmp, sep='\t', index=False)
    os.replace(tmp, os.path.join(a.outdir, 'input_region_flags.tsv'))
    for el, d in r.groupby('element'):
        rows.append(dict(item=f'features_flagged_{el}', value=int((d['flagged'] == 'yes').sum())))
        rows.append(dict(item=f'features_total_{el}', value=len(d)))
    tmp = os.path.join(a.outdir, '.input_bins_summary.tsv.tmp')
    pd.DataFrame(rows).to_csv(tmp, sep='\t', index=False)
    os.replace(tmp, os.path.join(a.outdir, 'input_bins_summary.tsv'))
    print(pd.DataFrame(rows).to_string(index=False), file=sys.stderr)


if __name__ == '__main__':
    main()
