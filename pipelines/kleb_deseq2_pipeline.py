#!/usr/bin/env python3
"""
BdelloBrowser - Klebsiella time course (GEO GSE112863) differential expression.

Input : GSE112863_Bdellovibrio_bacteriovorus_HD100_with_Klebsiella_pneumoniae_raw_results.xlsx
        (GEO series supplementary file, sheet "Total read count": integer counts, 3584 genes x 21 libraries)
        genes.json = [{l, rs, g, s, e, st}] dumped from the tool's DATA.genes (locus id, RefSeq tag,
        gene symbol, start, end, strand)
Method: PyDESeq2 0.5.4 (Muzellec et al., Bioinformatics 2023), one model on all 21 libraries,
        design ~condition, reference level K0, Wald test, Benjamini-Hochberg, default
        Cook's and independent filtering, no LFC shrinkage. Contrasts K15..K210 vs K0.
Output: kleb_de.json  {locus: {"fc": [6 x log2FC or null], "padj": [6 x padj or null]}}
        log2FC rounded to 4 decimals, padj kept to 4 significant digits (no fixed-decimal rounding).
Run   : python3 kleb_deseq2_pipeline.py <counts.xlsx> <genes.json> <out_dir>
"""
import sys, re, json, collections, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
import pydeseq2
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

xlsx, genes_json, outdir = sys.argv[1:4]
TPS = ['K15', 'K30', 'K60', 'K120', 'K180', 'K210']

# --- counts ---------------------------------------------------------------
raw = pd.read_excel(xlsx, sheet_name='Total read count', header=None)
hdr = raw.iloc[0].tolist(); body = raw.iloc[1:].copy(); body.columns = hdr
samples = [c for c in hdr if re.match(r'K-\d+-\d$', str(c))]
assert len(samples) == 21
body['name'] = body['Gene name'].astype(str)
body['uid'] = body['NO.'].astype(int).astype(str) + '|' + body['name']   # 'fusA' occurs twice
cts = body.set_index('uid')[samples].astype(float)
assert (cts.values == np.round(cts.values)).all()
cts = cts.astype(int)
cond = ['K' + re.match(r'K-(\d+)-', c).group(1) for c in samples]
meta = pd.DataFrame({'condition': cond}, index=samples)
keep = cts.sum(axis=1) > 0
print('pydeseq2', pydeseq2.__version__, '| genes', len(cts), '| with counts', int(keep.sum()))

# --- gene mapping: GEO name -> tool locus ------------------------------------------
genes = json.load(open(genes_json))
by_rs = {g['rs']: g['l'] for g in genes if g['rs']}
by_sym = collections.defaultdict(list)
for g in genes:
    if g['g']: by_sym[g['g']].append(g['l'])
gd = {g['l']: g for g in genes}

def coord_match(row):
    """same-strand overlap >= 0.8 of the shorter feature, unique best hit"""
    s0, e0, st0 = int(row['Start']), int(row['End']), row['Strand']
    best = []
    for g in genes:
        if g['st'] != st0 or g['c'] not in (None, 'NC_005363.1'): continue
        ov = min(e0, g['e']) - max(s0, g['s'])
        if ov <= 0: continue
        frac = ov / min(e0 - s0, g['e'] - g['s'])
        if frac >= 0.8: best.append((frac, g['l']))
    best.sort(reverse=True)
    if len(best) == 1 or (len(best) > 1 and best[0][0] - best[1][0] > 0.1): return best[0][1]
    return None

mapped, how = {}, collections.Counter()
for _, row in body.iterrows():
    n, u = row['name'], row['uid']
    if n in by_rs: mapped[u] = by_rs[n]; how['locus tag'] += 1
    elif n in by_sym and len(by_sym[n]) == 1: mapped[u] = by_sym[n][0]; how['gene symbol'] += 1
    else:
        l = coord_match(row)
        if l: mapped[u] = l; how['coordinates'] += 1
        else: how['unmapped'] += 1
print('mapping:', dict(how))
# one library row per locus: if two rows map to the same locus keep the one whose coordinates agree
loc2u = collections.defaultdict(list)
for u, l in mapped.items(): loc2u[l].append(u)
dups = {l: us for l, us in loc2u.items() if len(us) > 1}
for l, us in dups.items():
    g = gd[l]; bd = body.set_index('uid')
    ok = [u for u in us if int(bd.loc[u, 'Start']) == g['s'] or int(bd.loc[u, 'End']) == g['e']]
    keep_u = ok[0] if len(ok) == 1 else None
    for u in us:
        if u != keep_u: mapped.pop(u)
    print('duplicate locus', l, us, '->', keep_u)

# --- PyDESeq2 ---------------------------------------------------------------
dds = DeseqDataSet(counts=cts[keep].T, metadata=meta, design='~condition',
                   ref_level=('condition', 'K0'), quiet=True)
dds.deseq2()
res = {}
for tp in TPS:
    ds = DeseqStats(dds, contrast=['condition', tp, 'K0'], quiet=True)
    ds.summary()
    res[tp] = ds.results_df
    res[tp].to_csv(f'{outdir}/pydeseq2_{tp}_vs_K0.csv')

def fmt_p(p):
    if p is None or (isinstance(p, float) and np.isnan(p)): return None
    return float('%.4g' % p)
out = {}
n_undef = 0
for u, l in mapped.items():
    if u not in res[TPS[0]].index: continue
    fc, pa = [], []
    for k, t in enumerate(TPS):
        lib0 = cts.loc[u, [c for c in samples if cond[samples.index(c)] == 'K0']].sum()
        libt = cts.loc[u, [c for c in samples if cond[samples.index(c)] == t]].sum()
        if lib0 == 0 and libt == 0:
            # zero counts in all six libraries of the contrast: the GLM fit is degenerate (arbitrary
            # coefficient). Reported as log2FC 0, padj 1 (no inference possible), as in the earlier table.
            fc.append(0.0); pa.append(1.0); n_undef += 1; continue
        v = res[t].loc[u, 'log2FoldChange']
        fc.append(None if np.isnan(v) else round(float(v), 4))
        pa.append(fmt_p(float(res[t].loc[u, 'padj'])))
    out[l] = {'fc': fc, 'padj': pa}
print('contrasts with zero counts in both groups (set to log2FC 0, padj 1):', n_undef)
json.dump(out, open(f'{outdir}/kleb_de.json', 'w'), separators=(',', ':'))
# --- mapping report ---------------------------------------------------------
tested = set(cts.index[keep])
used = {u for u in mapped if u in tested}
lost = sorted(tested - used)
print('rows in file', len(cts), '| with counts (tested)', len(tested), '| tested and matched to a locus', len(used),
      '| tested but not matched', len(lost))
bd = body.set_index('uid')
for u in lost:
    print('  not matched:', u, '|', str(bd.loc[u, 'Annotation'])[:60].replace('\n', ' '), '| reads', int(cts.loc[u].sum()))

print('loci with results:', len(out))
