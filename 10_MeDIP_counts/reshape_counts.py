#!/usr/bin/env python3
"""Reshape per-library featureCounts output (GeneID = gene_id|element) into one integer table
per element type, and merge the assignment summaries.

usage: reshape_counts.py OUTDIR LIB=FC_TXT [LIB=FC_TXT ...]
writes OUTDIR/medip_counts_{promoter,exon,intron,genebody}.tsv and
       OUTDIR/medip_counts_assignment_summary.tsv
Rows: every gene that has the element in the SAF (genes without introns are absent from the
intron table). Columns: gene_id + one integer column per library, in the order given.
"""
import os
import sys

import pandas as pd

ELEMENTS = ['promoter', 'exon', 'intron', 'genebody']


def main(outdir, specs):
    counts, summ = {}, {}
    for spec in specs:
        lib, path = spec.split('=', 1)
        fc = pd.read_csv(path, sep='\t', comment='#', usecols=[0, 6])
        bam = os.path.basename(fc.columns[1])
        if bam != f'{lib}.bam':
            sys.exit(f'ERROR: {path} counts {bam}, expected {lib}.bam')
        fc.columns = ['GeneID', lib]
        counts[lib] = fc.set_index('GeneID')[lib]
        s = pd.read_csv(path + '.summary', sep='\t', index_col=0)
        summ[lib] = s.iloc[:, 0]
    m = pd.DataFrame(counts)
    bad = [g for g in m.index if '|' not in g]
    if bad:
        sys.exit(f'ERROR: {len(bad)} SAF GeneIDs without gene_id|element, e.g. {bad[:3]}')
    sp = m.index.to_series().str.rsplit('|', n=1, expand=True)
    m['gene_id'], m['element'] = sp[0].values, sp[1].values
    unknown = set(m['element']) - set(ELEMENTS)
    if unknown:
        print(f'WARNING: unexpected element types {sorted(unknown)}', file=sys.stderr)
    os.makedirs(outdir, exist_ok=True)
    libs = list(counts)
    for el in ELEMENTS:
        t = m[m['element'] == el].set_index('gene_id')[libs].astype('int64').sort_index()
        tmp = os.path.join(outdir, f'.medip_counts_{el}.tsv.tmp')
        t.to_csv(tmp, sep='\t')
        os.replace(tmp, os.path.join(outdir, f'medip_counts_{el}.tsv'))
        print(f'{el}: {len(t)} genes, column sums ' +
              ', '.join(f'{l}={t[l].sum()}' for l in libs), file=sys.stderr)
    s = pd.DataFrame(summ)
    s = s.loc[(s != 0).any(axis=1)].astype(float)
    tot = s.sum()
    s.loc['Assigned_fraction'] = (s.loc['Assigned'] / tot).round(4) if 'Assigned' in s.index else 0
    s.index.name = 'Status'
    tmp = os.path.join(outdir, '.medip_counts_assignment_summary.tsv.tmp')
    s.to_csv(tmp, sep='\t', float_format='%.6g')
    os.replace(tmp, os.path.join(outdir, 'medip_counts_assignment_summary.tsv'))


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
