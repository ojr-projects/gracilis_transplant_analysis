#!/usr/bin/env python3
"""renoo2.py - minimal rebuild of RENOO: spatial methylome models over gene models.

Subcommands
  profile  per library, per gene: 9 template features x 20 proportional bins, read 5'->3'
           (minus-strand genes reversed). Two layers: depth (mean CPM coverage in the bin)
           and occurrence (1 if any base in the bin has signal). Also per-feature whole-element
           stats (mean depth, breadth) and per-base intron 3'-terminal 200 bp occurrence.
  cpg      CpG observed/expected per gene x bin from genome.fa (covariate only).
  models   aggregate: occurrence / mean-depth profiles (Fig 3b), expression-decile depth model
           (Fig 3a, rank-aligned as in the original, plus a by-gene-ID comparison), per-bin
           odds ratios for the contrasts (Supp S12), intron 3'-terminal occurrence (Supp S10),
           CpG o/e profile (pooled ratio of sums per bin), per-library depth QC.
  plot     matplotlib PDFs of every model.
  compare  primary (duplicates excluded) vs duplicates-kept profiles: per library and feature,
           Pearson r of mean-depth and occurrence profiles and occurrence rates.

Signal is read straight from the per-library CPM bigWig of fragment-extended reads, so a read
counts wherever it falls (the original only saw reads overlapping the gene body, which emptied
promoters and flanks). Features come from the stage-02 BED6 files: name = gene_id, strand = gene
strand, multi-piece UTRs one line per piece. Pieces are concatenated in transcription order
before binning. Proportional bin edges are np.linspace(0, L, 21) at base resolution; bins that
cut through a base take the fractional share of it (needed for the 34 bp legacy promoter, where
bins are 1.7 bp). Features shorter than 20 bp give NaN (promoter34: shorter than 1 bp), genes
lacking a feature give NaN for it, and the gene is kept.
"""
import argparse
import gzip
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

NB = 20
TEMPLATE = ['promoter', 'utr5', 'cds1', 'intron1', 'cds2', 'intron2', 'cds3', 'utr3', 'flank3']
# internal feature set: both promoter definitions are profiled in one pass
ALLFEAT = ['promoter1k', 'promoter34', 'utr5', 'cds1', 'intron1', 'cds2', 'intron2', 'cds3',
           'utr3', 'flank3']
MIN_LEN = {f: 20 for f in ALLFEAT}
MIN_LEN['promoter34'] = 1
INTRON_TAIL = 200
COLS = [f'{f}_{i:02d}' for f in TEMPLATE for i in range(1, NB + 1)]
P34COLS = [f'promoter_{i:02d}' for i in range(1, NB + 1)]
LABELS = {'promoter': 'Promoter', 'utr5': "5'UTR", 'cds1': 'CDS 1', 'intron1': 'Intron 1',
          'cds2': 'CDS 2', 'intron2': 'Intron 2', 'cds3': 'CDS 3', 'utr3': "3'UTR",
          'flank3': "3' flank"}
# Table 1 orientation: value = group A over group B
CONTRASTS = {'SvC': (['VM', 'MV'], ['VV', 'MM']),
             'OvO': (['VV', 'VM'], ['MV', 'MM']),
             'DvD': (['VV', 'MV'], ['VM', 'MM'])}
GROUPS = ['VV', 'VM', 'MV', 'MM']
# group outputs carry the suffix _ncbi: libraries are labelled by the sheet's `group` column (NCBI
# labels) only. The VM/MV label item was closed 2026-12-21 (genotype check); the earlier second
# labelling (column medip_group_per_thesis) is no longer read or written.
LABELLINGS = {'ncbi': 'group'}


def log(*a):
    print('[renoo2]', *a, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------- features
def read_features(feature_dir):
    """Return {gene: {'chrom', 'strand', feat: [(start, end), ...] genomic order}}."""
    genes = {}
    for f in ALLFEAT:
        path = os.path.join(feature_dir, f'{f}.bed')
        if not os.path.exists(path):
            log(f'WARNING: {path} missing; feature {f} will be NaN for all genes')
            continue
        bed = pd.read_csv(path, sep='\t', header=None, comment='#', usecols=[0, 1, 2, 3, 5],
                          names=['chrom', 'start', 'end', 'name', 'strand'],
                          dtype={'chrom': str, 'name': str, 'strand': str})
        for chrom, s, e, g, st in bed.itertuples(index=False):
            if e <= s:
                continue
            rec = genes.setdefault(g, {'chrom': chrom, 'strand': st})
            if rec['chrom'] != chrom or rec['strand'] != st:
                log(f'WARNING: gene {g} feature {f} on {chrom}{st}, gene on '
                    f'{rec["chrom"]}{rec["strand"]}; skipped')
                continue
            rec.setdefault(f, []).append((int(s), int(e)))
    for rec in genes.values():
        for f in ALLFEAT:
            if f in rec:
                rec[f].sort()
    return genes


def chrom_tasks(genes):
    """Group gene ids by scaffold, biggest groups first (for load balance)."""
    by = {}
    for g in sorted(genes):
        by.setdefault(genes[g]['chrom'], []).append(g)
    tasks = [(c, [(g, genes[g]) for g in gl]) for c, gl in by.items()]
    tasks.sort(key=lambda t: -len(t[1]))
    return tasks


def region_of(glist):
    lo = min(s for _, r in glist for f in ALLFEAT if f in r for s, _ in r[f])
    hi = max(e for _, r in glist for f in ALLFEAT if f in r for _, e in r[f])
    return lo, hi


def extract(arr, off, pieces, strand):
    """Concatenate pieces (genomic order) and orient 5'->3'. arr: (k, region_len)."""
    parts = [arr[:, s - off:e - off] for s, e in pieces]
    v = parts[0] if len(parts) == 1 else np.concatenate(parts, axis=1)
    return v[:, ::-1] if strand == '-' else v


def bin_integrals(tracks, nb=NB):
    """Integral of each piecewise-constant per-base track over nb proportional bins.

    tracks (k, L). Bin edges np.linspace(0, L, nb+1); a bin cutting through a base gets the
    fractional share of that base. Returns (k, nb) integrals and the bin width L/nb.
    """
    k, L = tracks.shape
    edges = np.linspace(0.0, L, nb + 1)
    cs = np.zeros((k, L + 1))
    np.cumsum(tracks, axis=1, out=cs[:, 1:])
    i = np.minimum(np.floor(edges).astype(np.int64), L - 1)
    c = cs[:, i] + (edges - i) * tracks[:, i]
    return np.diff(c, axis=1), L / nb


# --------------------------------------------------------------------------- profile
_BW = {}


def _bw(path):
    import pyBigWig
    if path not in _BW:
        _BW[path] = pyBigWig.open(path)
    return _BW[path]


def profile_worker(task):
    chrom, glist, bw_paths = task
    nl, ng, nf = len(bw_paths), len(glist), len(ALLFEAT)
    depth = np.full((nl, ng, nf, NB), np.nan, dtype=np.float32)
    occ = np.full((nl, ng, nf, NB), np.nan, dtype=np.float32)
    stats = np.full((nl, ng, nf, 2), np.nan, dtype=np.float32)   # mean depth, breadth
    tail_sum = {f: np.zeros((nl, INTRON_TAIL)) for f in ('intron1', 'intron2')}
    tail_n = {'intron1': 0, 'intron2': 0}
    lo, hi = region_of(glist)
    sig = np.zeros((nl, hi - lo))
    for li, p in enumerate(bw_paths):
        bw = _bw(p)
        clen = bw.chroms(chrom)
        if not clen:            # scaffold absent from the bigWig: no signal
            continue
        a, b = lo, min(hi, clen)
        if b > a:
            v = np.asarray(bw.values(chrom, a, b, numpy=True), dtype=np.float64)
            sig[li, :b - a] = np.nan_to_num(v, nan=0.0)
    np.maximum(sig, 0, out=sig)
    pos = (sig > 0).astype(np.float64)
    both = np.concatenate([sig, pos], axis=0)   # rows 0..nl-1 depth, nl..2nl-1 occupancy
    for gi, (g, rec) in enumerate(glist):
        st = rec['strand']
        for fi, f in enumerate(ALLFEAT):
            if f not in rec:
                continue
            v = extract(both, lo, rec[f], st)
            L = v.shape[1]
            if L < MIN_LEN[f]:
                continue
            integ, w = bin_integrals(v)
            depth[:, gi, fi] = integ[:nl] / w
            occ[:, gi, fi] = integ[nl:] > 1e-6          # any (fraction of a) signal base in bin
            stats[:, gi, fi, 0] = v[:nl].sum(axis=1) / L
            stats[:, gi, fi, 1] = v[nl:].sum(axis=1) / L
            if f in tail_sum and L > INTRON_TAIL:
                tail_sum[f] += v[nl:, -INTRON_TAIL:]    # 3'-terminal 200 bp, 5'->3'
                tail_n[f] += 1
    return chrom, [g for g, _ in glist], depth, occ, stats, tail_sum, tail_n


def write_table(df, path, fmt):
    tmp = path + '.tmp'
    df.to_csv(tmp, sep='\t', na_rep='NA', float_format=fmt,
              compression={'method': 'gzip', 'compresslevel': 3} if path.endswith('.gz') else None)
    os.replace(tmp, path)


def split_layer(arr, genes):
    """arr (ng, nf, NB) -> (180-col main table with promoter1k, 20-col promoter34 table)."""
    main_idx = [ALLFEAT.index('promoter1k')] + [ALLFEAT.index(f) for f in TEMPLATE[1:]]
    main = pd.DataFrame(arr[:, main_idx, :].reshape(len(genes), -1), index=genes, columns=COLS)
    p34 = pd.DataFrame(arr[:, ALLFEAT.index('promoter34'), :], index=genes, columns=P34COLS)
    main.index.name = p34.index.name = 'gene_id'
    return main, p34


def cmd_profile(a):
    os.makedirs(a.outdir, exist_ok=True)
    libs, paths = [], []
    for spec in a.bigwig:
        lib, p = spec.split('=', 1)
        libs.append(lib)
        paths.append(p)
    genes = read_features(a.features)
    log(f'{len(genes)} genes, {len(libs)} libraries, {a.threads} processes')
    tasks = [(c, gl, paths) for c, gl in chrom_tasks(genes)]
    gorder, D, O, S = [], [], [], []
    tsum = {f: np.zeros((len(libs), INTRON_TAIL)) for f in ('intron1', 'intron2')}
    tn = {'intron1': 0, 'intron2': 0}
    with Pool(a.threads) as pool:
        for chrom, gl, d, o, s, ts, tnn in pool.imap_unordered(profile_worker, tasks, chunksize=4):
            gorder += gl
            D.append(d); O.append(o); S.append(s)
            for f in tsum:
                tsum[f] += ts[f]
                tn[f] += tnn[f]
    D = np.concatenate(D, axis=1); O = np.concatenate(O, axis=1); S = np.concatenate(S, axis=1)
    srt = np.argsort(np.array(gorder))
    gorder = list(np.array(gorder)[srt])
    D, O, S = D[:, srt], O[:, srt], S[:, srt]
    log('writing tables')
    for li, lib in enumerate(libs):
        base = os.path.join(a.outdir, f'profile_{lib}')
        for layer, arr, fmt in (('depth', D[li], '%.6g'), ('occurrence', O[li], '%.0f')):
            m, p = split_layer(arr, gorder)
            write_table(m, f'{base}.{layer}.tsv.gz', fmt)
            write_table(p, f'{base}.promoter34.{layer}.tsv.gz', fmt)
        st = pd.DataFrame(S[li].reshape(len(gorder), -1), index=gorder,
                          columns=[f'{f}_{m}' for f in ALLFEAT for m in ('mean_depth', 'breadth')])
        st.index.name = 'gene_id'
        write_table(st, f'{base}.feature_stats.tsv.gz', '%.5g')
        t = pd.DataFrame({'pos': np.arange(1, INTRON_TAIL + 1),
                          'dist_to_3ss': np.arange(INTRON_TAIL, 0, -1)})
        for f in tsum:
            t[f'{f}_n_signal'] = tsum[f][li].astype(np.int64)
            t[f'{f}_n_introns'] = tn[f]
        write_table(t.set_index('pos'), f'{base}.intron3p.tsv', '%.6g')
    log('done')


# --------------------------------------------------------------------------- cpg
_FA = {}


def cpg_worker(task):
    chrom, glist, fasta = task
    import pysam
    if fasta not in _FA:
        _FA[fasta] = pysam.FastaFile(fasta)
    fa = _FA[fasta]
    ng, nf = len(glist), len(ALLFEAT)
    oe = np.full((ng, nf, NB), np.nan, dtype=np.float32)
    # per feature x bin sums over genes of N_C, N_G, N_CpG, bin length, n genes (pooled o/e)
    sums = np.zeros((nf, NB, 5))
    lo, hi = region_of(glist)
    clen = fa.get_reference_length(chrom)
    hi = min(hi, clen)
    seq = np.frombuffer(fa.fetch(chrom, lo, min(hi + 1, clen)).upper().encode(), dtype='S1')
    n = hi - lo
    c = (seq[:n] == b'C'); gg = (seq[:n] == b'G')
    cg = np.zeros(n, bool)
    cg[:len(seq) - 1] = (seq[:-1] == b'C') & (seq[1:] == b'G')
    cg = cg[:n]
    tr = np.vstack([c, gg, cg]).astype(np.float64)
    for gi, (g, rec) in enumerate(glist):
        for fi, f in enumerate(ALLFEAT):
            if f not in rec:
                continue
            pieces = [(s, min(e, hi)) for s, e in rec[f] if s < hi]
            if not pieces:
                continue
            v = extract(tr, lo, pieces, rec['strand'])
            if v.shape[1] < MIN_LEN[f]:
                continue
            integ, w = bin_integrals(v)
            with np.errstate(divide='ignore', invalid='ignore'):
                r = integ[2] * w / (integ[0] * integ[1])
            r[(integ[0] * integ[1]) <= 0] = np.nan      # per-gene o/e undefined in this bin
            oe[gi, fi] = r
            sums[fi, :, :3] += integ.T
            sums[fi, :, 3] += w
            sums[fi, :, 4] += 1
    return [g for g, _ in glist], oe, sums


CPG_SUM_COLS = ['n_genes', 'sum_C', 'sum_G', 'sum_CpG', 'sum_len']


def pooled_cpg_oe(t):
    """Ratio of sums over genes: sum(N_CpG) * sum(len) / (sum(N_C) * sum(N_G)).

    The mean of per-gene ratios is biased upwards on short bins (1.7 bp promoter34 bins,
    short UTRs): most bins without a CpG have N_C * N_G = 0, are undefined and drop out of
    the mean, while every bin with a CpG is defined."""
    den = t['sum_C'].values * t['sum_G'].values
    with np.errstate(divide='ignore', invalid='ignore'):
        r = t['sum_CpG'].values * t['sum_len'].values / den
    r[den <= 0] = np.nan
    return r


def cmd_cpg(a):
    os.makedirs(a.outdir, exist_ok=True)
    genes = read_features(a.features)
    tasks = [(c, gl, a.genome) for c, gl in chrom_tasks(genes)]
    gorder, R = [], []
    sums = np.zeros((len(ALLFEAT), NB, 5))
    with Pool(a.threads) as pool:
        for gl, oe, sm in pool.imap_unordered(cpg_worker, tasks, chunksize=4):
            gorder += gl
            R.append(oe)
            sums += sm
    R = np.concatenate(R, axis=0)
    srt = np.argsort(np.array(gorder))
    gorder = list(np.array(gorder)[srt])
    m, p = split_layer(R[srt], gorder)
    write_table(m, os.path.join(a.outdir, 'cpg_oe.tsv.gz'), '%.4g')
    write_table(p, os.path.join(a.outdir, 'cpg_oe.promoter34.tsv.gz'), '%.4g')
    # pooled per-bin sums: the 180 template bins (1 kb promoter) then the 20 promoter34 bins
    main_idx = [ALLFEAT.index('promoter1k')] + [ALLFEAT.index(f) for f in TEMPLATE[1:]]
    rows = []
    for setname, idx in (('main', main_idx), ('promoter34', [ALLFEAT.index('promoter34')])):
        bf = bin_frame() if setname == 'main' else bin_frame().iloc[:NB].copy()
        bf.insert(0, 'set', setname)
        s = sums[idx].reshape(-1, 5)
        for k, col in enumerate(['sum_C', 'sum_G', 'sum_CpG', 'sum_len', 'n_genes']):
            bf[col] = s[:, k]
        rows.append(bf)
    t = pd.concat(rows, ignore_index=True)[['set', 'bin', 'feature', 'bin_in_feature'] + CPG_SUM_COLS]
    t['n_genes'] = t['n_genes'].astype(np.int64)
    write_table(t.set_index('set'), os.path.join(a.outdir, 'cpg_bin_sums.tsv'), '%.10g')
    log('cpg done')


# --------------------------------------------------------------------------- models
def read_sheet(path):
    sh = pd.read_csv(path, sep='\t', dtype=str).fillna('')
    return sh


def medip_libs(sheet):
    m = sheet[sheet['assay'] == 'MeDIP']
    ip = m[m['group'] != 'Input']
    inp = m[m['group'] == 'Input']['library'].tolist()
    return ip, inp


def load_profile(resdir, lib, promoter, genes=None):
    """Depth/occurrence tables and per-feature rank metrics, all aligned to `genes` (default:
    this library's own row order). Libraries must cover the same gene set: a mismatch means
    tables from different runs or annotations were mixed, which is an error."""
    out = {}
    for layer in ('depth', 'occurrence'):
        df = pd.read_csv(os.path.join(resdir, f'profile_{lib}.{layer}.tsv.gz'), sep='\t',
                         index_col=0)
        if promoter == 'promoter34':
            p = pd.read_csv(os.path.join(resdir, f'profile_{lib}.promoter34.{layer}.tsv.gz'),
                            sep='\t', index_col=0).reindex(df.index)
            df[P34COLS] = p[P34COLS].values
        if genes is not None:
            if len(df.index) != len(genes) or set(df.index) != set(genes):
                sys.exit(f'ERROR: profile_{lib}.{layer} gene set differs from the first library '
                         f'(tables from different runs/annotations mixed in {resdir})')
            df = df.reindex(genes)
        out[layer] = df
    st = pd.read_csv(os.path.join(resdir, f'profile_{lib}.feature_stats.tsv.gz'), sep='\t',
                     index_col=0)
    if set(st.index) != set(out['depth'].index):
        sys.exit(f'ERROR: profile_{lib}.feature_stats gene set differs from its depth table')
    st = st.reindex(out['depth'].index)
    pf = promoter
    out['rank'] = {}
    for f in TEMPLATE:
        ff = pf if f == 'promoter' else f
        out['rank'][f] = (st[f'{ff}_mean_depth'].values, st[f'{ff}_breadth'].values)
    return out


def expression_means(path, sheet, norm):
    """Mean normalised expression per gene over the RNA libraries present (12 now; 14 in 2018)."""
    cnt = pd.read_csv(path, sep='\t', index_col=0)
    want = sheet.loc[sheet['assay'] == 'RNA', 'library'].tolist()
    miss = [l for l in want if l not in cnt.columns]
    if miss or not want:
        sys.exit(f'ERROR: {path} lacks RNA libraries of the sample sheet: {miss or "none in sheet"}')
    rlibs = want
    cnt = cnt[rlibs].astype(float)
    if norm == 'cpm':
        nrm = cnt / cnt.sum() * 1e6
    else:  # DESeq2 median-of-ratios
        pos = (cnt > 0).all(axis=1)
        if not pos.any():
            sys.exit(f'ERROR: {path}: no gene with counts > 0 in every RNA library (median-of-ratios)')
        lg = np.log(cnt[pos])
        sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median())
        nrm = cnt / sf
    log(f'expression: {len(rlibs)} RNA libraries, norm={norm}')
    return nrm.mean(axis=1)


def decile_model(P, libs, genes, expr, mode, rank_metric, rescale, prob_source,
                 per_lib=None, extra_libs=()):
    """Fig 3a expression-decile model, step for step after meth_exp_profile.R.

    mode 'rankaligned' = the original (intentional) behaviour; 'bygene' = per-gene sum.
    Returns depth (10 x 180), prob (10 x 180), n rows per decile per feature (10 x 9),
    mean expression per decile per feature (10 x 9).

    per_lib (optional dict): filled with {lib: (mean CPM depth, count of non-zero gene-bins)},
    each 10 x 180, for every library in libs + extra_libs, unscaled (no max/total factor).
    extra_libs (the input) are row-aligned exactly like libs (own rank in 'rankaligned', by gene
    in 'bygene') but are not part of the summed model, whose outputs are unchanged.
    """
    if per_lib is not None:
        for l in list(libs) + list(extra_libs):
            per_lib[l] = (np.full((10, 180), np.nan), np.zeros((10, 180)))
    # R l.24, l.30, l.38: per-sample total of all bin values over the 9 features,
    #   sams <- max(sams)/sams ; t2[...][,3:22] <- t2[...][,3:22] * sams[sin]
    tot = np.array([np.nansum(P[l]['depth'].values) for l in libs])
    fac = (tot.max() / tot) if rescale else np.ones(len(libs))
    fac[~np.isfinite(fac)] = 1.0
    out_d = np.full((10, 180), np.nan); out_p = np.full((10, 180), np.nan)
    out_n = np.zeros((10, 9), int); out_e = np.full((10, 9), np.nan)
    gid = np.asarray(genes)
    for j, f in enumerate(TEMPLATE):
        cols = slice(j * NB, (j + 1) * NB)
        alll = list(libs) + list(extra_libs)
        dep = {l: P[l]['depth'].values[:, cols] for l in alll}
        occ = {l: P[l]['occurrence'].values[:, cols] for l in alll}
        # Each original {sample}_{feature}_divs.txt holds only genes that have the feature
        # (row counts identical across samples), so restrict to genes with this feature.
        present = ~np.isnan(dep[libs[0]]).any(axis=1)
        idx = np.where(present)[0]
        if len(idx) < 10:
            continue
        rows = []
        for l in alll:
            if mode == 'bygene':
                rows.append(idx)
                continue
            # R l.21: read.table(".../{s}_{n}_divs.txt") - RENOO wrote each sample's file
            #   sorted ascending by that sample's whole-element score (column V23).
            # R l.22: t2 <- t2[order(rownames(t2)),] - rownames are "1".."N", so this is the
            #   same lexicographic permutation for every sample (equal nrow); it does not change
            #   which genes share a row and has no effect after the merge/re-sort below.
            md, br = P[l]['rank'][f]
            r = md[idx] if rank_metric == 'mean_depth' else (md * br)[idx]
            o = np.lexsort((gid[idx], r))      # ascending rank, ties by gene_id
            rows.append(idx[o])
        # R l.48:  tx[[j]] <- t2[[1]][[j]]    (row identity = sample 1's genes, V1)
        # R l.55:  tx[[j]][,3:22] <- tx[[j]][,3:22] + t2[[i]][[j]][,3:22]
        #          -> row-wise sum BY ROW POSITION across samples (rank-aligned), rescaled
        sd = sum(dep[l][rows[k]] * fac[k] for k, l in enumerate(libs))
        so = sum(occ[l][rows[k]] for k, l in enumerate(libs))
        anchor = gid[rows[0]]
        # R l.59: rms <- data.frame(V1=rnas[,1], vals=rowMeans(rnas[,2:15]))
        # R l.62: tx[[j]] <- merge(tx[[j]], rms, by="V1")
        #   -> expression is attached via sample 1's gene ID at each row (inner join, rows
        #      whose gene has no expression value are dropped; merge sorts by V1)
        e = expr.reindex(anchor).values
        keep = ~np.isnan(e)
        # expression must come from the same annotation: (near-)complete gene ID overlap
        if keep.mean() < 0.9:
            sys.exit(f'ERROR: expression available for only {keep.sum()}/{len(keep)} genes with '
                     f'feature {f}; RNA counts and MeDIP profiles from different annotations?')
        df = pd.DataFrame({'g': anchor[keep], 'e': e[keep], 'i': np.where(keep)[0]})
        df = df.sort_values('g', kind='stable')
        # R l.67: tx[[j]] <- tx[[j]][order(tx[[j]][,ncol(tx[[j]])]),]   (by expression, stable)
        df = df.sort_values('e', kind='stable')
        ii = df['i'].values
        sdk, sok, ek = sd[ii], so[ii], df['e'].values
        # R l.76/78: tx2 <- pmin(tx[,3:22], 1); tx2[is.na(tx2)] <- 1
        if prob_source == 'depth_cap':
            pr = np.minimum(sdk, 1.0)
        else:   # summed occurrence capped at 1 = any library has signal in the bin
            pr = np.minimum(sok, 1.0)
        pr[np.isnan(pr)] = 1.0
        # R l.92-97: wid <- floor(nrow/10); decile i = rows (1+wid*(i-1)):(wid*i);
        #   colMeans per decile (remainder rows at the top are dropped)
        wid = len(ii) // 10
        if wid == 0:
            log(f'WARNING: feature {f}: {len(ii)} genes with expression, fewer than 10; skipped')
            continue
        for i in range(10):
            sl = slice(wid * i, wid * (i + 1))
            out_d[i, cols] = sdk[sl].mean(axis=0)
            out_p[i, cols] = pr[sl].mean(axis=0)
            out_n[i, j] = wid
            out_e[i, j] = ek[sl].mean()
            if per_lib is not None:
                for k, l in enumerate(alll):
                    rk = rows[k][ii[sl]]
                    per_lib[l][0][i, cols] = dep[l][rk].mean(axis=0)
                    per_lib[l][1][i, cols] = np.nansum(occ[l][rk], axis=0)
    return out_d, out_p, out_n, out_e


def log2_odds_ratio(nzA, zA, nzB, zB):
    """log2 of pooled odds ratio, 0.5 continuity correction (occurrence_sensitivity.py)."""
    odds = lambda nz, z: (nz + 0.5) / (z + 0.5)
    return np.log2(odds(nzA, zA) / odds(nzB, zB))


def bin_frame():
    return pd.DataFrame({'bin': np.arange(1, 181), 'feature': np.repeat(TEMPLATE, NB),
                         'bin_in_feature': np.tile(np.arange(1, NB + 1), 9)})


def wtsv(df, path):
    tmp = path + '.tmp'
    df.to_csv(tmp, sep='\t', index=False, na_rep='NA', float_format='%.6g')
    os.replace(tmp, path)


def cmd_models(a):
    out = a.outdir
    os.makedirs(out, exist_ok=True)
    sheet = read_sheet(a.sample_sheet)
    ip, inp = medip_libs(sheet)
    alllibs = ip['library'].tolist() + inp
    P = {alllibs[0]: load_profile(a.profiles, alllibs[0], a.promoter)}
    genes = P[alllibs[0]]['depth'].index.tolist()
    for l in alllibs[1:]:
        P[l] = load_profile(a.profiles, l, a.promoter, genes)
    log(f'models: {len(genes)} genes, libraries {alllibs}, promoter={a.promoter}')

    # ---- occurrence and mean-depth profiles (Fig 3b; plot_meth_profile.R l.47-50)
    occ_lib, dep_lib, nrep = bin_frame(), bin_frame(), bin_frame()
    nz, z = {}, {}
    for l in alllibs:
        o = P[l]['occurrence'].values
        rep = ~np.isnan(o)
        nz[l] = np.nansum(o, axis=0)
        z[l] = rep.sum(axis=0) - nz[l]
        occ_lib[l] = nz[l] / rep.sum(axis=0)          # fraction of represented genes
        dep_lib[l] = np.nanmean(P[l]['depth'].values, axis=0)
        nrep[l] = rep.sum(axis=0)
    wtsv(occ_lib, f'{out}/occurrence_profile_by_library.tsv')
    wtsv(dep_lib, f'{out}/mean_depth_profile_by_library.tsv')
    wtsv(nrep, f'{out}/n_genes_represented_by_library.tsv')

    # ---- IP over Input (aggregate level only; see over_input_cols)
    gmean = {l: float(np.nanmean(P[l]['depth'].values)) for l in alllibs}
    if inp:
        bl = over_input_frame(inp, dep_lib, nz, nrep, gmean, a)
        for l in ip['library']:
            bl[l] = log2_enrichment(dep_lib[l].values, bl['input_mean_depth'].values,
                                    gmean[l], np.mean([gmean[x] for x in inp]), a)
        wtsv(bl, f'{out}/mean_depth_profile_by_library_over_input.tsv')
        with open(f'{out}/over_input_settings.txt', 'w') as fh:
            fh.write(f'input_libraries\t{",".join(inp)}\n'
                     f'pseudocount_fraction_of_global_mean\t{a.input_pseudo_frac}\n'
                     f'min_input_support_nonzero_genebins\t{a.min_input_support}\n'
                     + ''.join(f'global_mean_depth\t{l}\t{gmean[l]:.6g}\n' for l in alllibs))
    else:
        log('no Input library in the sample sheet: IP-over-Input outputs skipped')

    # ---- labelling-dependent outputs
    for lab, col in LABELLINGS.items():
        g2l = {}
        for _, r in ip.iterrows():
            g2l.setdefault(r[col], []).append(r['library'])
        missing = [g for g in GROUPS if g not in g2l]
        if missing:
            log(f'WARNING {lab}: groups {missing} have no library; skipped')
            continue
        og, dg = bin_frame(), bin_frame()
        for g in GROUPS:
            ls = g2l[g]
            og[g] = sum(nz[l] for l in ls) / sum(nz[l] + z[l] for l in ls)
            dg[g] = np.mean([dep_lib[l].values for l in ls], axis=0)
        for l in inp:
            og['Input'] = occ_lib[l].values
            dg['Input'] = dep_lib[l].values
        wtsv(og, f'{out}/occurrence_profile_{lab}.tsv')
        wtsv(dg, f'{out}/mean_depth_profile_{lab}.tsv')
        if inp:      # group signal = mean of the group's library mean depths, as in dg
            gl = over_input_frame(inp, dep_lib, nz, nrep, gmean, a)
            for g in GROUPS:
                gl[g] = log2_enrichment(dg[g].values, gl['input_mean_depth'].values,
                                        np.mean([gmean[l] for l in g2l[g]]),
                                        np.mean([gmean[x] for x in inp]), a)
            wtsv(gl, f'{out}/mean_depth_profile_{lab}_over_input.tsv')
        orf = bin_frame()
        gnz = {g: sum(nz[l] for l in g2l[g]) for g in GROUPS}
        gz = {g: sum(z[l] for l in g2l[g]) for g in GROUPS}
        for c, (A, B) in CONTRASTS.items():
            nA, zA = sum(gnz[g] for g in A), sum(gz[g] for g in A)
            nB, zB = sum(gnz[g] for g in B), sum(gz[g] for g in B)
            v = log2_odds_ratio(nA, zA, nB, zB)
            v[(nA + nB) == 0] = np.nan                       # bins with no signal omitted
            orf[f'log2OR_{c}'] = v
        # interaction: destination effect within V origin over that within M origin
        num = log2_odds_ratio(gnz['VV'], gz['VV'], gnz['VM'], gz['VM'])
        den = log2_odds_ratio(gnz['MV'], gz['MV'], gnz['MM'], gz['MM'])
        v = num - den
        v[sum(gnz[g] for g in GROUPS) == 0] = np.nan
        orf['log2ROR_interaction'] = v
        for g in GROUPS:
            orf[f'nonzero_{g}'] = gnz[g]
            orf[f'zero_{g}'] = gz[g]
        wtsv(orf, f'{out}/odds_ratios_{lab}.tsv')

        # intron 3'-terminal occurrence per group
        rows = None
        for g in GROUPS + (['Input'] if inp else []):
            ls = g2l.get(g, inp if g == 'Input' else [])
            s = n = 0
            for l in ls:      # pooled over the libraries of the group
                t = pd.read_csv(os.path.join(a.profiles, f'profile_{l}.intron3p.tsv'), sep='\t')
                if rows is None:
                    rows = t[['pos', 'dist_to_3ss']].copy()
                s = s + t['intron1_n_signal'] + t['intron2_n_signal']
                n = n + t['intron1_n_introns'] + t['intron2_n_introns']
            if ls:
                rows[g] = s / n.replace(0, np.nan)
        if rows is not None:
            wtsv(rows, f'{out}/intron3p_occurrence_{lab}.tsv')

    # ---- expression deciles (Fig 3a)
    if a.rna_counts and os.path.exists(a.rna_counts):
        expr = expression_means(a.rna_counts, sheet, a.expr_norm)
        stem = ip.set_index('library')['original_file_stem']
        order = [l for s in a.anchor_order.split(',') for l in stem.index if stem[l] == s]
        order += [l for l in ip['library'] if l not in order]
        log(f'decile library order (row identity from first): {order}')
        for mode in ('rankaligned', 'bygene'):
            pl = {}
            d, p, n, e = decile_model(P, order, genes, expr, mode, a.rank_metric,
                                      not a.no_rescale, a.prob_source, per_lib=pl,
                                      extra_libs=inp)
            if inp:
                wtsv(decile_over_input(pl, order, inp, n, gmean, a),
                     f'{out}/expr_decile_over_input_{mode}.tsv')
            for name, arr in (('depth', d), ('prob', p)):
                df = pd.DataFrame(arr, columns=COLS)
                df.insert(0, 'decile', np.arange(1, 11))
                wtsv(df, f'{out}/expr_decile_{name}_{mode}.tsv')
            nn = pd.DataFrame(n, columns=TEMPLATE); nn.insert(0, 'decile', np.arange(1, 11))
            ee = pd.DataFrame(e, columns=TEMPLATE); ee.insert(0, 'decile', np.arange(1, 11))
            wtsv(nn, f'{out}/expr_decile_n_{mode}.tsv')
            wtsv(ee, f'{out}/expr_decile_meanexpr_{mode}.tsv')
        with open(f'{out}/expr_decile_settings.txt', 'w') as fh:
            fh.write(f'library_order\t{",".join(order)}\nrank_metric\t{a.rank_metric}\n'
                     f'rescale\t{not a.no_rescale}\nprob_source\t{a.prob_source}\n'
                     f'expr_norm\t{a.expr_norm}\npromoter\t{a.promoter}\n')
    else:
        log('no RNA counts: expression-decile model skipped')

    # ---- per-library depth QC (low-depth libraries)
    wtsv(depth_summary(P, alllibs, a.variant), f'{out}/library_depth_summary.tsv')

    # ---- CpG o/e: pooled ratio of sums per bin (cpg_bin_sums.tsv); per-gene median alongside
    cdir = a.cpg_dir or a.profiles
    cs = os.path.join(cdir, 'cpg_bin_sums.tsv')
    if os.path.exists(cs):
        t = pd.read_csv(cs, sep='\t')
        tm = t[t['set'] == 'main'].reset_index(drop=True)
        if a.promoter == 'promoter34':
            t34 = t[t['set'] == 'promoter34'].reset_index(drop=True)
            tm.loc[:NB - 1, CPG_SUM_COLS] = t34[CPG_SUM_COLS].values
        bf = bin_frame()
        bf['cpg_oe'] = pooled_cpg_oe(tm)
        c = pd.read_csv(os.path.join(cdir, 'cpg_oe.tsv.gz'), sep='\t', index_col=0)
        if a.promoter == 'promoter34':
            p = pd.read_csv(os.path.join(cdir, 'cpg_oe.promoter34.tsv.gz'), sep='\t',
                            index_col=0).reindex(c.index)
            c[P34COLS] = p[P34COLS].values
        with warnings.catch_warnings():       # all-NaN bins -> NaN without a warning
            warnings.simplefilter('ignore', RuntimeWarning)
            bf['cpg_oe_median_pergene'] = np.nanmedian(c.values, axis=0)
        bf['n_genes_defined_pergene'] = (~np.isnan(c.values)).sum(axis=0)
        bf['n_genes'] = tm['n_genes'].values
        for k in ('sum_C', 'sum_G', 'sum_CpG', 'sum_len'):
            bf[k] = tm[k].values
        wtsv(bf, f'{out}/cpg_oe_profile.tsv')
    else:
        log(f'WARNING: {cs} missing; CpG o/e profile skipped')
    log('models done')


# --------------------------------------------------------------------------- over input
def log2_enrichment(ip_sig, in_sig, ip_gmean, in_gmean, a):
    """log2((IP + f*IP_global) / (Input + f*Input_global)) on aggregated CPM depth.

    Each track gets a pseudocount equal to the same fraction f of its own global mean depth
    (mean over all genes x 180 bins), so IP = k x Input gives exactly log2 k in every cell, and
    a cell with little signal is shrunk towards the global IP/Input ratio, not towards 0."""
    f = a.input_pseudo_frac
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.log2((np.asarray(ip_sig, float) + f * ip_gmean)
                       / (np.asarray(in_sig, float) + f * in_gmean))


def over_input_frame(inp, dep_lib, nz, nrep, gmean, a):
    """bin_frame with the Input support columns of a 180-bin profile."""
    bf = bin_frame()
    bf['input_mean_depth'] = np.mean([dep_lib[l].values for l in inp], axis=0)
    bf['input_nonzero_genebins'] = np.sum([nz[l] for l in inp], axis=0).astype(np.int64)
    bf['input_n_genes'] = np.asarray(nrep[inp[0]].values, dtype=np.int64)
    bf['input_thin'] = (bf['input_nonzero_genebins'] < a.min_input_support).astype(int)
    return bf


def decile_over_input(pl, iplibs, inp, n, gmean, a):
    """Long table decile x 180 bins: IP (mean of the IP libraries, unscaled CPM) over Input,
    both aggregated over the same decile rows as the raw model."""
    rows = []
    ipd = np.mean([pl[l][0] for l in iplibs], axis=0)
    ind = np.mean([pl[l][0] for l in inp], axis=0)
    sup = np.sum([pl[l][1] for l in inp], axis=0)
    enr = log2_enrichment(ipd, ind, np.mean([gmean[l] for l in iplibs]),
                          np.mean([gmean[l] for l in inp]), a)
    bf = bin_frame()
    for i in range(10):
        t = bf.copy()
        t.insert(0, 'decile', i + 1)
        t['n_genes'] = np.repeat(n[i], NB)
        t['ip_mean_depth'] = ipd[i]
        t['input_mean_depth'] = ind[i]
        t['input_nonzero_genebins'] = sup[i].astype(np.int64)
        t['input_thin'] = (sup[i] < a.min_input_support).astype(int)
        t['log2_ip_over_input'] = enr[i]
        rows.append(t)
    return pd.concat(rows, ignore_index=True)


GENEBODY = ['utr5', 'cds1', 'intron1', 'cds2', 'intron2', 'cds3', 'utr3']


def depth_summary(P, libs, variant):
    """Per library: how much of the gene body carries any signal (low-depth QC)."""
    gb = np.concatenate([np.arange(TEMPLATE.index(f) * NB, (TEMPLATE.index(f) + 1) * NB)
                         for f in GENEBODY])
    rows = []
    for l in libs:
        o = P[l]['occurrence'].values
        og = o[:, gb]
        has = ~np.isnan(og).all(axis=1)              # gene has >= 1 gene-body feature
        nzg = np.nansum(og, axis=1)
        rows.append({'variant': variant, 'library': l, 'n_genes': int(has.sum()),
                     'frac_genes_any_signal_genebody': float((nzg[has] > 0).mean()) if has.any() else np.nan,
                     'mean_nonzero_bins_genebody': float(nzg[has].mean()) if has.any() else np.nan,
                     'mean_genebody_bins_represented': float((~np.isnan(og[has])).sum(axis=1).mean()) if has.any() else np.nan,
                     'mean_nonzero_bins_all180': float(np.nansum(o, axis=1).mean()),
                     'occurrence_rate_all180': float(np.nansum(o) / (~np.isnan(o)).sum())})
    return pd.DataFrame(rows)


def cmd_compare(a):
    """Primary vs duplicates-kept profiles: per library and feature, Pearson r of the
    mean-depth and occurrence profiles over bins, and the occurrence rate in each."""
    sheet = read_sheet(a.sample_sheet)
    ip, inp = medip_libs(sheet)
    libs = ip['library'].tolist() + inp
    out = []
    for l in libs:
        X = {}
        for v, d in (('primary', a.primary), ('dupkept', a.dupkept)):
            X[v] = load_profile(d, l, 'promoter1k')
        genes = X['primary']['depth'].index
        if set(genes) != set(X['dupkept']['depth'].index):
            sys.exit(f'ERROR: {l}: primary and dupkept profiles cover different genes')
        for v in X:
            for k in ('depth', 'occurrence'):
                X[v][k] = X[v][k].reindex(genes)
        prof = {v: {k: np.nanmean(X[v][k].values, axis=0) for k in ('depth', 'occurrence')}
                for v in X}
        rate = {v: X[v]['occurrence'].values for v in X}
        for f in TEMPLATE + ['all']:
            cols = slice(0, 180) if f == 'all' else slice(TEMPLATE.index(f) * NB,
                                                           (TEMPLATE.index(f) + 1) * NB)
            r = {}
            for k in ('depth', 'occurrence'):
                x, y = prof['primary'][k][cols], prof['dupkept'][k][cols]
                ok = np.isfinite(x) & np.isfinite(y)
                r[k] = (np.corrcoef(x[ok], y[ok])[0, 1]
                        if ok.sum() > 2 and x[ok].std() > 0 and y[ok].std() > 0 else np.nan)
            rp, rd = rate['primary'][:, cols], rate['dupkept'][:, cols]
            out.append({'library': l, 'feature': f, 'n_bins': int(np.arange(180)[cols].size),
                        'pearson_mean_depth': r['depth'], 'pearson_occurrence': r['occurrence'],
                        'occurrence_rate_primary': np.nansum(rp) / (~np.isnan(rp)).sum(),
                        'occurrence_rate_dupkept': np.nansum(rd) / (~np.isnan(rd)).sum()})
    os.makedirs(a.outdir, exist_ok=True)
    wtsv(pd.DataFrame(out), f'{a.outdir}/variant_comparison.tsv')
    log(f'variant comparison written to {a.outdir}/variant_comparison.tsv')


# --------------------------------------------------------------------------- plot
def _axes_template(ax, ylabel):
    ax.set_xlim(0, 180)
    for i in range(10):
        ax.axvline(i * NB + 0.5, color='k', ls='--', lw=0.5)
    ax.set_xticks([NB * i + 10.5 for i in range(9)])
    ax.set_xticklabels([LABELS[f] for f in TEMPLATE], fontsize=7)
    ax.set_ylabel(ylabel)


def cmd_plot(a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    m, fd = a.models, a.figdir
    os.makedirs(fd, exist_ok=True)
    x = np.arange(1, 181)
    gcol = {'VV': '#E69F00', 'VM': '#D55E00', 'MV': '#CC79A7', 'MM': '#0072B2', 'Input': '#888888'}
    rd = lambda p: pd.read_csv(p, sep='\t')
    for lab in LABELLINGS:
        p = f'{m}/occurrence_profile_{lab}.tsv'
        if not os.path.exists(p):
            continue
        og, dg = rd(p), rd(f'{m}/mean_depth_profile_{lab}.tsv')
        fig, ax = plt.subplots(2, 1, figsize=(10, 7))
        for g in [c for c in gcol if c in og.columns]:
            ax[0].plot(x, og[g], color=gcol[g], label=g, lw=1)
            ax[1].plot(x, dg[g], color=gcol[g], label=g, lw=1)
        _axes_template(ax[0], 'Occurrence (fraction of genes)')
        _axes_template(ax[1], 'Mean MeDIP depth (CPM)')
        ax[0].legend(fontsize=7, title=f'labelling: {lab}')
        fig.tight_layout(); fig.savefig(f'{fd}/occurrence_profile_{lab}.pdf'); plt.close(fig)

        orf = rd(f'{m}/odds_ratios_{lab}.tsv')
        fig, ax = plt.subplots(figsize=(10, 4))
        for c, col in zip(['OvO', 'DvD', 'SvC', 'interaction'],
                          ['#1b9e77', '#d95f02', '#7570b3', '#444444']):
            k = f'log2OR_{c}' if c != 'interaction' else 'log2ROR_interaction'
            ax.plot(x, orf[k], color=col, label=c, lw=1)
        ax.axhline(0, color='grey', lw=0.5)
        _axes_template(ax, 'log2 odds ratio (A over B)')
        ax.legend(fontsize=7, title=f'labelling: {lab}')
        fig.tight_layout(); fig.savefig(f'{fd}/odds_ratios_{lab}.pdf'); plt.close(fig)

        p = f'{m}/intron3p_occurrence_{lab}.tsv'
        if os.path.exists(p):
            t = rd(p)
            fig, ax = plt.subplots(figsize=(7, 4))
            for g in [c for c in gcol if c in t.columns]:
                ax.plot(-t['dist_to_3ss'], t[g], color=gcol[g], label=g, lw=1)
            ax.set_xlabel("position relative to 3' splice site (bp)")
            ax.set_ylabel('Occurrence (fraction of introns > 200 bp)')
            ax.legend(fontsize=7, title=f'labelling: {lab}')
            fig.tight_layout(); fig.savefig(f'{fd}/intron3p_{lab}.pdf'); plt.close(fig)

        p = f'{m}/mean_depth_profile_{lab}_over_input.tsv'
        if os.path.exists(p):
            t = rd(p)
            thin = t['input_thin'].values == 1
            fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True,
                                   gridspec_kw={'height_ratios': [3, 1]})
            for g in GROUPS:
                ax[0].plot(x, t[g], color=gcol[g], label=g, lw=1)
                if thin.any():
                    ax[0].plot(x[thin], t[g].values[thin], 'x', color=gcol[g], ms=3)
            ax[0].axhline(0, color='grey', lw=0.5)
            _axes_template(ax[0], 'log2 MeDIP / Input (x = thin Input)')
            ax[0].legend(fontsize=7, title=f'labelling: {lab}')
            ax[1].plot(x, t['input_mean_depth'], color=gcol['Input'], lw=1)
            _axes_template(ax[1], 'Input depth (CPM)')
            fig.tight_layout(); fig.savefig(f'{fd}/mean_depth_over_input_{lab}.pdf')
            plt.close(fig)
    for mode in ('rankaligned', 'bygene'):
        p = f'{m}/expr_decile_depth_{mode}.tsv'
        if not os.path.exists(p):
            continue
        d, pr = rd(p), rd(f'{m}/expr_decile_prob_{mode}.tsv')
        fig, ax = plt.subplots(2, 1, figsize=(10, 8))
        for i in range(10):
            c = (i / 9, 0.3, 1 - i / 9)
            ax[0].plot(x, d.iloc[i][COLS].values.astype(float), color=c, lw=1,
                       label=f'decile {i + 1}')
            ax[1].plot(x, pr.iloc[i][COLS].values.astype(float), color=c, lw=1)
        _axes_template(ax[0], 'Summed MeDIP depth (rescaled CPM)')
        _axes_template(ax[1], 'Methylation probability')
        ax[0].legend(fontsize=6, ncol=2, title=f'expression decile ({mode})')
        fig.tight_layout(); fig.savefig(f'{fd}/expr_deciles_{mode}.pdf'); plt.close(fig)
        p = f'{m}/expr_decile_over_input_{mode}.tsv'
        if os.path.exists(p):
            t = rd(p)
            fig, ax = plt.subplots(figsize=(10, 4.5))
            for i in range(10):
                c = (i / 9, 0.3, 1 - i / 9)
                ti = t[t['decile'] == i + 1]
                ax.plot(x, ti['log2_ip_over_input'].values, color=c, lw=1, label=f'decile {i + 1}')
                th = ti['input_thin'].values == 1
                if th.any():
                    ax.plot(x[th], ti['log2_ip_over_input'].values[th], 'x', color=c, ms=3)
            ax.axhline(0, color='grey', lw=0.5)
            _axes_template(ax, 'log2 MeDIP / Input (x = thin Input)')
            ax.legend(fontsize=6, ncol=2, title=f'expression decile ({mode})')
            fig.tight_layout(); fig.savefig(f'{fd}/expr_deciles_{mode}_over_input.pdf')
            plt.close(fig)
    p = f'{m}/cpg_oe_profile.tsv'
    if os.path.exists(p):
        c = rd(p)
        fig, ax = plt.subplots(figsize=(10, 3.5))
        ax.plot(x, c['cpg_oe'], color='k', lw=1)
        _axes_template(ax, 'CpG o/e (pooled over genes)')
        fig.tight_layout(); fig.savefig(f'{fd}/cpg_oe.pdf'); plt.close(fig)
    log(f'figures in {fd}')


# --------------------------------------------------------------------------- cli
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('profile')
    p.add_argument('--features', required=True, help='$ANNOT/features')
    p.add_argument('--bigwig', nargs='+', required=True, metavar='LIB=PATH')
    p.add_argument('--outdir', required=True)
    p.add_argument('--threads', type=int, default=os.cpu_count())
    p = sp.add_parser('cpg')
    p.add_argument('--features', required=True)
    p.add_argument('--genome', required=True, help='genome.fa with .fai')
    p.add_argument('--outdir', required=True)
    p.add_argument('--threads', type=int, default=os.cpu_count())
    p = sp.add_parser('models')
    p.add_argument('--profiles', required=True, help='dir with profile_*.tsv.gz')
    p.add_argument('--sample-sheet', required=True)
    p.add_argument('--rna-counts', default=None)
    p.add_argument('--outdir', required=True)
    p.add_argument('--promoter', choices=['promoter1k', 'promoter34'], default='promoter1k')
    p.add_argument('--rank-metric', choices=['mean_depth', 'breadth_x_depth'],
                   default='mean_depth',
                   help='per-sample whole-feature metric that orders the rank-aligned rows '
                        '(RENOO used breadth x depth; plan decision 6 = mean depth)')
    p.add_argument('--anchor-order', default='6M,6F,10M,10F',
                   help='MeDIP original_file_stem order; the first library supplies the gene '
                        'IDs that expression is attached to (original samps order)')
    p.add_argument('--prob-source', choices=['occurrence', 'depth_cap'], default='occurrence',
                   help="Fig 3a lower panel: pmin(sum,1) of occurrence (default) or of depth "
                        "(literal, but CPM units make the cap meaningless)")
    p.add_argument('--no-rescale', action='store_true',
                   help='skip the original max(total)/total per-sample rescaling')
    p.add_argument('--expr-norm', choices=['mor', 'cpm'], default='mor')
    p.add_argument('--cpg-dir', default=None,
                   help='dir with cpg_oe*.tsv.gz and cpg_bin_sums.tsv (default: --profiles)')
    p.add_argument('--variant', default='primary', help='label written into QC tables')
    p.add_argument('--input-pseudo-frac', type=float, default=0.05,
                   help='IP-over-Input pseudocount: this fraction of each track\'s global mean depth')
    p.add_argument('--min-input-support', type=int, default=25,
                   help='IP-over-Input cells with fewer non-zero Input gene-bins are flagged thin')
    p = sp.add_parser('compare')
    p.add_argument('--primary', required=True, help='profile dir, duplicates excluded')
    p.add_argument('--dupkept', required=True, help='profile dir, duplicates kept')
    p.add_argument('--sample-sheet', required=True)
    p.add_argument('--outdir', required=True)
    p = sp.add_parser('plot')
    p.add_argument('--models', required=True)
    p.add_argument('--figdir', required=True)
    a = ap.parse_args(argv)
    {'profile': cmd_profile, 'cpg': cmd_cpg, 'models': cmd_models, 'plot': cmd_plot,
     'compare': cmd_compare}[a.cmd](a)


if __name__ == '__main__':
    main()
