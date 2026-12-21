#!/usr/bin/env python3
"""Synthetic tests for renoo2.py. Run: python tests/test_renoo2.py [workdir]

Part 1 (exact bin placement) - tiny genome, hand-made feature BEDs, plus- and minus-strand genes,
a bigWig with signal placed
  (i)   upstream of a plus-strand gene only (must land in promoter bins; the original tool only
        saw reads touching the gene body),
  (ii)  in the 3' flank of a minus-strand gene,
  (iii) at the 3' end of a minus-strand intron,
  plus a spliced minus-strand 3'UTR, a minus-strand promoter, fractional 1.7 bp bins of the
  34 bp promoter, a <20 bp feature (NaN), missing features (NaN, gene kept) and a scaffold
  absent from the bigWig.
Part 4 (IP over Input) - IP = k x Input everywhere gives a flat log2 k enrichment in every
  table, including where the Input (and so the raw IP profile) dips; no Input in the sheet skips
  the variant cleanly.
Part 2 (smoke + invariants) - 400 random genes, 4 IP + input libraries, full
  profile -> cpg -> models -> plot; checks that the rank-aligned and by-gene decile models
  coincide when every library is identical, and recomputes the odds ratios from the counts.
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pyBigWig

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE = os.path.dirname(HERE)
REPO = os.path.dirname(STAGE)
SCRIPT = os.path.join(STAGE, 'renoo2.py')
TEMPLATE_F = ['promoter', 'utr5', 'cds1', 'intron1', 'cds2', 'intron2', 'cds3', 'utr3', 'flank3']
FEATS = ['promoter1k', 'promoter34', 'utr5', 'cds1', 'intron1', 'cds2', 'intron2', 'cds3',
         'utr3', 'flank3']


def run(*args):
    subprocess.run([sys.executable, SCRIPT, *args], check=True)


def write_genome(path, chroms, rng):
    with open(path, 'w') as fh, open(path + '.fai', 'w') as fai:
        off = 0
        for c, n in chroms.items():
            seq = ''.join(rng.choice(list('ACGT'), size=n))
            fh.write(f'>{c}\n')
            off += len(c) + 2
            for i in range(0, n, 60):
                fh.write(seq[i:i + 60] + '\n')
            fai.write(f'{c}\t{n}\t{off}\t60\t61\n')
            off += n + (n + 59) // 60


def write_beds(fdir, genes):
    """genes: list of (gene, chrom, strand, {feat: [(s, e), ...]})"""
    os.makedirs(fdir, exist_ok=True)
    for f in FEATS:
        rows = []
        for g, c, st, fe in genes:
            for s, e in fe.get(f, []):
                rows.append((c, s, e, g, 0, st))
        rows.sort(key=lambda r: (r[0], r[1]))
        with open(os.path.join(fdir, f'{f}.bed'), 'w') as fh:
            for r in rows:
                fh.write('\t'.join(map(str, r)) + '\n')


def write_bw(path, chroms, intervals):
    """intervals: {chrom: [(s, e, val), ...]} non-overlapping"""
    bw = pyBigWig.open(path, 'w')
    bw.addHeader(list(chroms.items()))
    for c in chroms:
        iv = sorted(intervals.get(c, []))
        if iv:
            bw.addEntries([c] * len(iv), [s for s, _, _ in iv], ends=[e for _, e, _ in iv],
                          values=[float(v) for _, _, v in iv])
    bw.close()


def part1(w):
    os.makedirs(w, exist_ok=True)
    rng = np.random.default_rng(1)
    chroms = {'chr1': 12000, 'chr2': 5000, 'chr3': 3000}
    write_genome(f'{w}/genome.fa', chroms, rng)
    G1 = {'promoter1k': [(1000, 2000)], 'promoter34': [(1966, 2000)], 'utr5': [(2000, 2100)],
          'cds1': [(2100, 2300)], 'intron1': [(2300, 2700)], 'cds2': [(2700, 2900)],
          'intron2': [(2900, 3300)], 'cds3': [(3300, 3500)],
          'utr3': [(3500, 3600), (3700, 3800)], 'flank3': [(3800, 4100)]}
    G2 = {'promoter1k': [(8000, 9000)], 'promoter34': [(8000, 8034)], 'utr5': [(7900, 8000)],
          'cds1': [(7700, 7900)], 'intron1': [(7300, 7700)], 'cds2': [(7100, 7300)],
          'intron2': [(6700, 7100)], 'cds3': [(6500, 6700)],
          'utr3': [(6200, 6300), (6400, 6500)], 'flank3': [(5900, 6200)]}
    G3 = {'promoter1k': [(0, 500)], 'promoter34': [(466, 500)], 'cds1': [(500, 510)],
          'intron1': [(510, 1000)], 'cds2': [(1000, 1200)], 'utr3': [(1200, 1300)],
          'flank3': [(1300, 1600)]}
    G4 = {'promoter1k': [(0, 1000)], 'promoter34': [(966, 1000)], 'cds1': [(1000, 1500)],
          'flank3': [(1500, 1800)]}
    write_beds(f'{w}/features', [('G1', 'chr1', '+', G1), ('G2', 'chr1', '-', G2),
                                 ('G3', 'chr2', '+', G3), ('G4', 'chr3', '+', G4)])
    sig = {'chr1': [(1100, 1150, 5),      # (i) upstream of G1 only, nothing on the gene body
                    (1990, 1991, 1.7),    # G1 promoter34 base 24 -> fractional bin 15
                    (5900, 5915, 3),      # (ii) 3' flank of minus-strand G2 (far 3' end)
                    (6450, 6475, 4),      # G2 spliced 3'UTR
                    (6700, 6720, 2),      # (iii) 3' end of minus-strand intron2 of G2
                    (8900, 8950, 1)],     # G2 promoter, 50-100 bp from its 5' (upstream) end
           'chr2': [(700, 800, 1)]}
    bwch = {'chr1': 12000, 'chr2': 5000}  # chr3 deliberately absent from the bigWig
    write_bw(f'{w}/A.bw', bwch, sig)
    write_bw(f'{w}/B.bw', bwch, {c: [(s, e, v * 0.5) for s, e, v in iv] for c, iv in sig.items()})
    out = f'{w}/res'
    run('profile', '--features', f'{w}/features', '--bigwig', f'LA={w}/A.bw', f'LB={w}/B.bw',
        '--outdir', out, '--threads', '2')
    d = pd.read_csv(f'{out}/profile_LA.depth.tsv.gz', sep='\t', index_col=0)
    o = pd.read_csv(f'{out}/profile_LA.occurrence.tsv.gz', sep='\t', index_col=0)
    dB = pd.read_csv(f'{out}/profile_LB.depth.tsv.gz', sep='\t', index_col=0)
    d34 = pd.read_csv(f'{out}/profile_LA.promoter34.depth.tsv.gz', sep='\t', index_col=0)
    o34 = pd.read_csv(f'{out}/profile_LA.promoter34.occurrence.tsv.gz', sep='\t', index_col=0)
    assert list(d.index) == ['G1', 'G2', 'G3', 'G4'], d.index
    assert d.shape[1] == 180 and d.columns[0] == 'promoter_01' and d.columns[-1] == 'flank3_20'

    def nonzero(row):
        return {k: round(v, 6) for k, v in row.items() if pd.notna(v) and v != 0}

    # G1 (+): (i) promoter1k 1000-2000, 50 bp bins: 1100-1150 -> bin 3, depth 5;
    # 1990 (1.7) -> bin 20, depth 1.7/50. Nothing else.
    assert nonzero(d.loc['G1']) == {'promoter_03': 5.0, 'promoter_20': 0.034}, nonzero(d.loc['G1'])
    assert nonzero(o.loc['G1']) == {'promoter_03': 1, 'promoter_20': 1}
    # promoter34: 1.7 bp bins; base 24 lies inside [23.8, 25.5) = bin 15 -> depth 1.7/1.7
    assert nonzero(d34.loc['G1']) == {'promoter_15': 1.0}, nonzero(d34.loc['G1'])
    assert nonzero(o34.loc['G1']) == {'promoter_15': 1}
    # G2 (-): promoter read 9000->8000, 8900-8950 = positions 50..99 -> bin 2
    # utr3 pieces in transcription order: 6499..6400 then 6299..6200 (10 bp bins);
    #   6450-6474 -> positions 25..49 -> bin 3 half (2.0), bins 4 and 5 full (4.0)
    # (iii) intron2 6700-7100 read 7099->6700: 6700-6719 = last 20 bp -> bin 20 depth 2
    # (ii) flank3 5900-6200 read 6199->5900: 5900-5914 = last 15 bp = bin 20 (15 bp) depth 3
    exp = {'promoter_02': 1.0, 'utr3_03': 2.0, 'utr3_04': 4.0, 'utr3_05': 4.0,
           'intron2_20': 2.0, 'flank3_20': 3.0}
    assert nonzero(d.loc['G2']) == exp, nonzero(d.loc['G2'])
    assert nonzero(o.loc['G2']) == {k: 1 for k in exp}
    # library B carries half the signal
    assert np.allclose(dB.fillna(-1).values, np.where(d.isna(), -1, d.values * 0.5), atol=1e-4)
    # G3: utr5 absent, cds1 10 bp (<20), intron2/cds3 absent -> NaN; gene kept
    for f in ('utr5', 'cds1', 'intron2', 'cds3'):
        assert d.loc['G3', [c for c in d.columns if c.startswith(f + '_')]].isna().all(), f
    for f in ('promoter', 'intron1', 'cds2', 'utr3', 'flank3'):
        assert d.loc['G3', [c for c in d.columns if c.startswith(f + '_')]].notna().all(), f
    assert abs(d.loc['G3'].sum() * 490 / 20 - 100) < 1e-3      # all 100 bp of signal in intron1
    # G4 on a scaffold missing from the bigWig: zeros, not NaN, for present features
    assert (d.loc['G4', 'promoter_01':'promoter_20'] == 0).all()
    # intron 3'-terminal 200 bp: G2 intron2 last 20 bases occupied -> pos 181..200
    t = pd.read_csv(f'{out}/profile_LA.intron3p.tsv', sep='\t')
    assert t['intron2_n_introns'].iloc[0] == 2 and t['intron1_n_introns'].iloc[0] == 3
    assert list(t.loc[t['intron2_n_signal'] > 0, 'pos']) == list(range(181, 201))
    assert t['intron1_n_signal'].sum() == 0  # G3 intron1 signal is >200 bp from its 3' end
    # CpG o/e runs and is finite where defined
    run('cpg', '--features', f'{w}/features', '--genome', f'{w}/genome.fa', '--outdir', out,
        '--threads', '2')
    c = pd.read_csv(f'{out}/cpg_oe.tsv.gz', sep='\t', index_col=0)
    assert c.shape == (4, 180) and 0.6 < np.nanmean(c.values) < 1.6 and c.loc['G3', 'cds1_01':'cds1_20'].isna().all()
    print('part 1 (exact bin placement): PASS')


def part2(w, n_genes=400):
    os.makedirs(w, exist_ok=True)
    rng = np.random.default_rng(7)
    nsc = max(4, n_genes // 100)
    chroms = {f'scf{i}': 800000 for i in range(1, nsc + 1)}
    write_genome(f'{w}/genome.fa', chroms, rng)
    genes = []
    per = n_genes // len(chroms)
    for c in chroms:
        pos = 2000
        for k in range(per):
            st = '+' if rng.random() < 0.5 else '-'
            L = {f: int(rng.integers(50, 600)) for f in FEATS}
            L['promoter1k'], L['promoter34'], L['flank3'] = 1000, 34, 300
            order = ['utr5', 'cds1', 'intron1', 'cds2', 'intron2', 'cds3', 'utr3']
            if rng.random() < 0.2:
                order = ['utr5', 'cds1', 'utr3']           # intronless gene
            span = sum(L[f] for f in order)
            s0 = pos + 1000
            fe, x = {}, s0
            seq = order if st == '+' else order[::-1]
            for f in seq:
                fe[f] = [(x, x + L[f])]
                x += L[f]
            e0 = x
            if st == '+':
                fe['promoter1k'] = [(s0 - 1000, s0)]; fe['promoter34'] = [(s0 - 34, s0)]
                fe['flank3'] = [(e0, e0 + 300)]
            else:
                fe['promoter1k'] = [(e0, e0 + 1000)]; fe['promoter34'] = [(e0, e0 + 34)]
                fe['flank3'] = [(s0 - 300, s0)]
            genes.append((f'AgraP{len(genes) + 1:06d}', c, st, fe))
            pos = e0 + 1500
            assert pos + 3000 < chroms[c]
    write_beds(f'{w}/features', genes)
    # libraries: a shared base signal plus library-specific noise
    base = {c: rng.gamma(0.3, 1.0, size=n // 50) * (rng.random(n // 50) < 0.3) for c, n in chroms.items()}

    def lib_iv(noise):
        out = {}
        for c, b in base.items():
            v = b * (1 + noise * rng.standard_normal(len(b))).clip(0)
            out[c] = [(i * 50, i * 50 + 50, x) for i, x in enumerate(v) if x > 0]
        return out
    sheet = pd.read_csv(os.path.join(REPO, '00_setup', 'sample_sheet.tsv'), sep='\t', dtype=str)
    med = sheet[sheet['assay'] == 'MeDIP']['library'].tolist()
    rna = sheet[sheet['assay'] == 'RNA']['library'].tolist()
    for mode in ('diff', 'same'):
        bws = []
        same = lib_iv(0.0)
        for lib in med:
            write_bw(f'{w}/{lib}.{mode}.bw', chroms, same if mode == 'same' else lib_iv(0.8))
            bws.append(f'{lib}={w}/{lib}.{mode}.bw')
        run('profile', '--features', f'{w}/features', '--bigwig', *bws, '--outdir',
            f'{w}/prof_{mode}', '--threads', '4')
    gids = [g for g, *_ in genes]
    cnt = pd.DataFrame(rng.negative_binomial(2, 0.01, size=(len(gids), len(rna))), index=gids,
                       columns=rna)
    cnt.index.name = 'gene_id'
    cnt.to_csv(f'{w}/rna_counts.tsv', sep='\t')
    run('cpg', '--features', f'{w}/features', '--genome', f'{w}/genome.fa', '--outdir',
        f'{w}/prof_diff', '--threads', '4')
    sh = os.path.join(REPO, '00_setup', 'sample_sheet.tsv')
    for mode in ('diff', 'same'):
        run('models', '--profiles', f'{w}/prof_{mode}', '--sample-sheet', sh, '--rna-counts',
            f'{w}/rna_counts.tsv', '--outdir', f'{w}/models_{mode}')
    run('models', '--profiles', f'{w}/prof_diff', '--sample-sheet', sh, '--rna-counts',
        f'{w}/rna_counts.tsv', '--outdir', f'{w}/models_diff_p34', '--promoter', 'promoter34')
    run('plot', '--models', f'{w}/models_diff', '--figdir', f'{w}/figs')
    m = f'{w}/models_same'
    for k in ('depth', 'prob'):
        ra = pd.read_csv(f'{m}/expr_decile_{k}_rankaligned.tsv', sep='\t')
        bg = pd.read_csv(f'{m}/expr_decile_{k}_bygene.tsv', sep='\t')
        assert np.allclose(ra.values, bg.values, equal_nan=True), k
    md = f'{w}/models_diff'
    ra = pd.read_csv(f'{md}/expr_decile_depth_rankaligned.tsv', sep='\t')
    bg = pd.read_csv(f'{md}/expr_decile_depth_bygene.tsv', sep='\t')
    assert not np.allclose(ra.values, bg.values, equal_nan=True)
    # odds ratios recomputed from the stored counts
    for lab in ('ncbi',):
        orf = pd.read_csv(f'{md}/odds_ratios_{lab}.tsv', sep='\t')
        od = lambda g: (orf[f'nonzero_{g}'] + 0.5) / (orf[f'zero_{g}'] + 0.5)
        oa = lambda gs: (sum(orf[f'nonzero_{g}'] for g in gs) + 0.5) / (sum(orf[f'zero_{g}'] for g in gs) + 0.5)
        assert np.allclose(orf['log2OR_OvO'], np.log2(oa(['VV', 'VM']) / oa(['MV', 'MM'])), equal_nan=True)
        assert np.allclose(orf['log2ROR_interaction'],
                           np.log2(od('VV') / od('VM')) - np.log2(od('MV') / od('MM')), equal_nan=True)
    # NCBI labels only (label item closed 2026-12-21): no thesis-labelled table or figure
    assert not [x for x in os.listdir(md) if 'thesis' in x]
    figs = sorted(os.listdir(f'{w}/figs'))
    assert len(figs) == 9 and not [x for x in figs if 'thesis' in x], figs   # 6 raw + 3 IP-over-Input
    # CpG o/e pooled as a ratio of sums: the genome is uniform random ACGT (true o/e = 1).
    # The mean of per-gene ratios was ~1.5 on the 1.7 bp promoter34 bins (undefined zero-CpG
    # bins dropped); the pooled value must stay near 1 there and everywhere else.
    for d, tol in ((f'{w}/models_diff', 0.12), (f'{w}/models_diff_p34', 0.12)):
        c = pd.read_csv(f'{d}/cpg_oe_profile.tsv', sep='\t')
        assert abs(c['cpg_oe'].mean() - 1) < 0.05, c['cpg_oe'].mean()
        p20 = c['cpg_oe'].values[:20]
        assert abs(p20.mean() - 1) < tol, (d, p20)
        assert np.allclose(c['cpg_oe'], c['sum_CpG'] * c['sum_len'] / (c['sum_C'] * c['sum_G']))
    t = pd.read_csv(f'{w}/prof_diff/cpg_bin_sums.tsv', sep='\t')
    p1k = t[(t['set'] == 'main') & (t['feature'] == 'promoter')]
    assert np.allclose(p1k['sum_len'], p1k['n_genes'] * 50)           # 1000 bp / 20 bins
    p34 = t[t['set'] == 'promoter34']
    assert np.allclose(p34['sum_len'], p34['n_genes'] * 1.7)
    per = pd.read_csv(f'{w}/prof_diff/cpg_oe.promoter34.tsv.gz', sep='\t', index_col=0)
    old = np.nanmean(per.values, axis=0).mean()
    print(f'  CpG o/e promoter34: pooled {p20.mean():.3f}, old mean of per-gene ratios {old:.3f}')
    # expression from another annotation (no shared gene IDs) is refused, not silently NaN
    cnt.index = [g.replace('AgraP', 'AgraG') for g in cnt.index]
    cnt.to_csv(f'{w}/rna_counts_other.tsv', sep='\t')
    r = subprocess.run([sys.executable, SCRIPT, 'models', '--profiles', f'{w}/prof_diff',
                        '--sample-sheet', sh, '--rna-counts', f'{w}/rna_counts_other.tsv',
                        '--outdir', f'{w}/models_other'], capture_output=True, text=True)
    assert r.returncode != 0 and 'different annotations' in r.stderr, r.stderr[-500:]
    # depth QC table
    q = pd.read_csv(f'{md}/library_depth_summary.tsv', sep='\t')
    assert len(q) == 5 and (q['variant'] == 'primary').all()
    assert q['frac_genes_any_signal_genebody'].between(0, 1).all()
    print('part 2 (smoke + invariants): PASS;', len(figs), 'figures')


def part3(w, p2):
    """run.sh end to end on the part-2 data: both variants, comparison table, stale-input
    detection and refusal of RNA counts from another annotation tag."""
    import shutil
    shutil.rmtree(w, ignore_errors=True)
    repo, work, data = f'{w}/repo', f'{w}/work', f'{w}/data'
    os.makedirs(f'{repo}/00_setup'); os.makedirs(f'{repo}/04_RNAseq_counts_isoforms/results')
    os.makedirs(f'{data}/genome'); os.makedirs(f'{work}/02/annotation')
    for f in ('lib.sh', 'sample_sheet.tsv'):
        shutil.copy(os.path.join(REPO, '00_setup', f), f'{repo}/00_setup/')
    shutil.copytree(STAGE, f'{repo}/09_methylome_models',
                    ignore=shutil.ignore_patterns('results', '__pycache__'))
    for x in ('genome.fa', 'genome.fa.fai'):
        os.symlink(f'{p2}/{x}', f'{data}/genome/{x}')
    os.makedirs(f'{work}/02/annotation/provisional')
    os.symlink(f'{p2}/features', f'{work}/02/annotation/provisional/features')
    os.symlink('provisional', f'{work}/02/annotation/current')
    shutil.copy(f'{p2}/rna_counts.tsv', f'{repo}/04_RNAseq_counts_isoforms/results/')
    with open(f'{repo}/04_RNAseq_counts_isoforms/results/annotation_tag.txt', 'w') as fh:
        fh.write('provisional\n')
    sheet = pd.read_csv(os.path.join(REPO, '00_setup', 'sample_sheet.tsv'), sep='\t', dtype=str)
    for v, mode in (('bw', 'diff'), ('bw_dupkept', 'same')):
        os.makedirs(f'{work}/08/{v}')
        for lib in sheet[sheet['assay'] == 'MeDIP']['library']:
            shutil.copy(f'{p2}/{lib}.{mode}.bw', f'{work}/08/{v}/{lib}.cpm.bw')
            with open(f'{work}/08/{v}/{lib}.cpm.bw.ext', 'w') as fh:
                fh.write('200 1\n')
    env = dict(os.environ, GRAC_REPO=repo, GRAC_WORK=work, GRAC_DATA=data, THREADS='4',
               PY=sys.executable, ANNOT=f'{work}/02/annotation/current')
    run_sh = lambda: subprocess.run(['bash', f'{repo}/09_methylome_models/run.sh'], env=env,
                                    capture_output=True, text=True)
    r = run_sh()
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-3000:]
    R = f'{repo}/09_methylome_models/results'
    for sub in ('', 'dupkept/'):
        for x in ('models/occurrence_profile_ncbi.tsv', 'models/expr_decile_depth_rankaligned.tsv',
                  'models_promoter34/odds_ratios_ncbi.tsv', 'figures/occurrence_profile_ncbi.pdf',
                  'figures/promoter34/odds_ratios_ncbi.pdf', 'profile_inputs.txt',
                  'annotation_tag.txt', 'models/cpg_oe_profile.tsv',
                  'models/mean_depth_profile_ncbi_over_input.tsv',
                  'models_promoter34/expr_decile_over_input_bygene.tsv',
                  'figures/mean_depth_over_input_ncbi.pdf',
                  'figures/promoter34/expr_deciles_rankaligned_over_input.pdf'):
            assert os.path.getsize(f'{R}/{sub}{x}') > 0, sub + x
    assert not os.path.exists(f'{R}/dupkept/cpg_oe.tsv.gz')       # CpG computed once
    vc = pd.read_csv(f'{R}/models/variant_comparison.tsv', sep='\t')
    assert len(vc) == 5 * 10 and set(vc['feature']) == set(TEMPLATE_F + ['all'])
    assert vc['pearson_mean_depth'].between(-1, 1).all()
    q = pd.read_csv(f'{R}/models/library_depth_summary.tsv', sep='\t')
    assert sorted(q['variant'].unique()) == ['dupkept', 'primary'] and len(q) == 10
    # dupkept results differ from primary (different bigWigs) and match a direct models run
    a = pd.read_csv(f'{R}/models/mean_depth_profile_by_library.tsv', sep='\t')
    b = pd.read_csv(f'{R}/dupkept/models/mean_depth_profile_by_library.tsv', sep='\t')
    c = pd.read_csv(f'{p2}/models_same/mean_depth_profile_by_library.tsv', sep='\t')
    assert not np.allclose(a.iloc[:, 3:], b.iloc[:, 3:], equal_nan=True)
    assert np.allclose(b.iloc[:, 3:], c.iloc[:, 3:], equal_nan=True)
    assert not [os.path.join(d, x) for d, _, fs in os.walk(R) for x in fs if 'thesis' in x]
    # stale thesis-labelled outputs of an earlier run are deleted in both variants, even when only
    # one variant is re-run
    stale = [f'{R}/models/odds_ratios_thesis.tsv', f'{R}/models/mean_depth_profile_thesis_over_input.tsv',
             f'{R}/figures/promoter34/intron3p_thesis.pdf', f'{R}/dupkept/models_promoter34/occurrence_profile_thesis.tsv',
             f'{R}/dupkept/figures/mean_depth_over_input_thesis.pdf']
    for f in stale:
        open(f, 'w').write('stale\n')
    r = subprocess.run(['bash', f'{repo}/09_methylome_models/run.sh'], env=dict(env, VARIANTS='primary'),
                       capture_output=True, text=True)
    assert r.returncode == 0 and r.stderr.count('removed stale thesis-labelled output') == len(stale), r.stderr[-2000:]
    assert not [f for f in stale if os.path.exists(f)]
    # unchanged inputs: profiles reused; bigWig remade with another extension: recomputed
    r = run_sh(); assert r.returncode == 0 and r.stderr.count('skipping') == 2, r.stderr[-2000:]
    lib0 = sheet[sheet['assay'] == 'MeDIP']['library'].iloc[0]
    with open(f'{work}/08/bw_dupkept/{lib0}.cpm.bw.ext', 'w') as fh:
        fh.write('180 1\n')
    r = run_sh(); assert r.returncode == 0 and r.stderr.count('skipping') == 1, r.stderr[-2000:]
    assert '180 1' in open(f'{R}/dupkept/profile_inputs.txt').read()
    # RNA counts from another annotation tag: refused
    with open(f'{repo}/04_RNAseq_counts_isoforms/results/annotation_tag.txt', 'w') as fh:
        fh.write('final\n')
    r = run_sh()
    assert r.returncode != 0 and "annotation 'final'" in r.stderr, r.stderr[-2000:]
    print('part 3 (run.sh, variants, stale inputs, tag check): PASS')


def part4(w, p2):
    """IP-over-Input: IP = k x Input everywhere; Input depleted 10-fold over every intron 1."""
    import shutil
    shutil.rmtree(w, ignore_errors=True)
    os.makedirs(w)
    rng = np.random.default_rng(11)
    fai = pd.read_csv(f'{p2}/genome.fa.fai', sep='\t', header=None)
    chroms = dict(zip(fai[0], fai[1]))
    iv = {c: [] for c in chroms}
    for f in [x for x in FEATS if x != 'promoter34']:
        bed = pd.read_csv(f'{p2}/features/{f}.bed', sep='\t', header=None)
        for c, s0, e0 in zip(bed[0], bed[1], bed[2]):
            v = rng.gamma(2.0, 1.0) + 0.1
            iv[c].append((s0, e0, v * (0.1 if f == 'intron1' else 1.0)))
    sh = os.path.join(REPO, '00_setup', 'sample_sheet.tsv')
    sheet = pd.read_csv(sh, sep='\t', dtype=str)
    med = sheet[sheet['assay'] == 'MeDIP']
    kk = {'VV': 2.0, 'VM': 3.0, 'MV': 4.0, 'MM': 6.0, 'Input': 1.0}
    bws = []
    for lib, g in zip(med['library'], med['group']):
        write_bw(f'{w}/{lib}.bw', chroms, {c: [(a, b, v * kk[g]) for a, b, v in x]
                                           for c, x in iv.items()})
        bws.append(f'{lib}={w}/{lib}.bw')
    run('profile', '--features', f'{p2}/features', '--bigwig', *bws, '--outdir', f'{w}/prof',
        '--threads', '4')
    run('models', '--profiles', f'{w}/prof', '--sample-sheet', sh, '--rna-counts',
        f'{p2}/rna_counts.tsv', '--outdir', f'{w}/m', '--cpg-dir', f'{p2}/prof_diff')
    run('plot', '--models', f'{w}/m', '--figdir', f'{w}/figs')
    i1 = slice(3 * 20, 4 * 20)                          # intron1 bins in template order
    # raw profile dips 10-fold over intron 1 ...
    raw = pd.read_csv(f'{w}/m/mean_depth_profile_ncbi.tsv', sep='\t')
    for g in ('VV', 'MM', 'Input'):
        r = raw[g].values
        assert r[i1].mean() < 0.3 * np.delete(r, np.arange(60, 80)).mean(), g
    # ... while the enrichment is flat at log2 k everywhere
    bl = pd.read_csv(f'{w}/m/mean_depth_profile_by_library_over_input.tsv', sep='\t')
    for lib, g in zip(med['library'], med['group']):
        if g != 'Input':
            assert np.allclose(bl[lib], np.log2(kk[g]), atol=1e-4), (lib, bl[lib].describe())
    assert bl['input_thin'].sum() == 0 and (bl['input_nonzero_genebins'] > 0).all()
    t = pd.read_csv(f'{w}/m/mean_depth_profile_ncbi_over_input.tsv', sep='\t')
    for lib, g in zip(med['library'], med['group']):
        if g != 'Input':
            assert np.allclose(t[g], np.log2(kk[g]), atol=1e-4), g
    assert not os.path.exists(f'{w}/m/mean_depth_profile_thesis_over_input.tsv')
    kbar = np.mean([kk[g] for g in GROUPS_IP])
    for mode in ('rankaligned', 'bygene'):
        t = pd.read_csv(f'{w}/m/expr_decile_over_input_{mode}.tsv', sep='\t')
        assert len(t) == 1800 and t['log2_ip_over_input'].notna().all(), mode
        assert np.allclose(t['log2_ip_over_input'], np.log2(kbar), atol=1e-4), mode
        assert (t.groupby('decile')['n_genes'].first() > 0).all()
    figs = sorted(os.listdir(f'{w}/figs'))
    assert {'mean_depth_over_input_ncbi.pdf',
            'expr_deciles_rankaligned_over_input.pdf',
            'expr_deciles_bygene_over_input.pdf'} <= set(figs), figs
    # thin flag follows the stated threshold
    run('models', '--profiles', f'{w}/prof', '--sample-sheet', sh, '--outdir', f'{w}/m_thin',
        '--cpg-dir', f'{p2}/prof_diff', '--min-input-support', str(10 ** 9))
    t = pd.read_csv(f'{w}/m_thin/mean_depth_profile_ncbi_over_input.tsv', sep='\t')
    assert (t['input_thin'] == 1).all()
    # no Input library in the sheet: skipped cleanly, raw outputs still written
    sheet[sheet['group'] != 'Input'].to_csv(f'{w}/sheet_noinput.tsv', sep='\t', index=False)
    r = subprocess.run([sys.executable, SCRIPT, 'models', '--profiles', f'{w}/prof',
                        '--sample-sheet', f'{w}/sheet_noinput.tsv', '--outdir', f'{w}/m_noin',
                        '--cpg-dir', f'{p2}/prof_diff'], capture_output=True, text=True)
    assert r.returncode == 0 and 'IP-over-Input outputs skipped' in r.stderr, r.stderr[-1000:]
    assert not [x for x in os.listdir(f'{w}/m_noin') if 'over_input' in x]
    assert os.path.exists(f'{w}/m_noin/mean_depth_profile_ncbi.tsv')
    print('part 4 (IP over Input: flat log2 k, input-depleted region, thin flag, no input): PASS')


GROUPS_IP = ['VV', 'VM', 'MV', 'MM']


if __name__ == '__main__':
    w = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('TMPDIR', '/tmp'), 'renoo2_test')
    part1(os.path.join(w, 'p1'))
    part2(os.path.join(w, 'p2'), int(os.environ.get('RENOO2_TEST_GENES', 400)))
    part4(os.path.join(w, 'p4'), os.path.join(w, 'p2'))
    part3(os.path.join(w, 'p3'), os.path.join(w, 'p2'))
    print('ALL PASS')
