#!/usr/bin/env python3
"""Refresh the per-gene `go` field in DATA from the same UniProt download that
builds GO_SETS_PROP, so the gene cards, the search and the export agree with the
gene sets used for enrichment.

The stored copy was an older UniProt release: only 173 of ~2200 annotated genes
had an identical term list, 234 genes carried terms UniProt no longer has (among
them Bd3285) and 364 genes had no terms although UniProt now annotates them.
GO_SETS_PROP itself is current - a fresh download reproduces all 706 sets with
identical membership - so no GSEA table changes and nothing is recomputed here.

Gene objects round-trip through json byte-identically (verified for all 3645),
so only the objects whose `go` changes are rewritten.
"""
import json, re, collections, sys

APP = sys.argv[1] if len(sys.argv) > 1 else 'app.html'
DIRECT = 'regen/gsea_pipeline/go_direct_uniprot.json'

direct = json.load(open(DIRECT))
loc2go = collections.defaultdict(set)
for name, loci in direct.items():
    for l in loci:
        loc2go[l].add(name)

t = open(APP, encoding='utf-8').read()

def balanced(text, start, op, cl):
    d = 0; s = False; e = False; q = None
    for j in range(start, len(text)):
        ch = text[j]
        if s:
            if e: e = False
            elif ch == '\\': e = True
            elif ch == q: s = False
        elif ch in '"\'': s = True; q = ch
        elif ch == op: d += 1
        elif ch == cl:
            d -= 1
            if d == 0: return j + 1
    raise ValueError('unbalanced')

m = re.search(r'const DATA\s*=\s*', t)
d0 = m.end()
d1 = balanced(t, d0, '{', '}')
blob = t[d0:d1]

gi = blob.index('"genes":[') + len('"genes":[')
spans = []
k = gi
while True:
    while k < len(blob) and blob[k] in ', \n':
        k += 1
    if blob[k] != '{':
        break
    end = balanced(blob, k, '{', '}')
    spans.append((k, end))
    k = end
assert len(spans) == 3645, len(spans)

out = []
prev = 0
changed = added = removed = kept = 0
for a, b in spans:
    txt = blob[a:b]
    g = json.loads(txt)
    old = g.get('go')
    new = sorted(loc2go.get(g['l'], set()))
    if (old or []) == new:
        kept += 1
        continue
    if new:
        if 'go' in g:
            g['go'] = new
        else:
            # keep the usual field order: go sits right after the UniProt accession
            rebuilt = {}
            for key, val in g.items():
                rebuilt[key] = val
                if key == 'up':
                    rebuilt['go'] = new
            if 'go' not in rebuilt:
                rebuilt['go'] = new
            g = rebuilt
        if old is None:
            added += 1
        else:
            changed += 1
    else:
        g.pop('go', None)
        removed += 1
    new_txt = json.dumps(g, separators=(',', ':'), ensure_ascii=False)
    out.append(blob[prev:a]); out.append(new_txt)
    prev = b
out.append(blob[prev:])
newblob = ''.join(out)

# sanity: every gene object must still parse, and only `go` may differ
oldgenes = json.loads(blob)['genes']
newgenes = json.loads(newblob)['genes']
assert len(oldgenes) == len(newgenes) == 3645
for o, n in zip(oldgenes, newgenes):
    assert o['l'] == n['l']
    oo = {k: v for k, v in o.items() if k != 'go'}
    nn = {k: v for k, v in n.items() if k != 'go'}
    assert oo == nn, o['l']

t2 = t[:d0] + newblob + t[d1:]
open(APP, 'w', encoding='utf-8').write(t2)
print(f'genes unchanged {kept}, terms replaced {changed}, terms added {added}, terms removed {removed}')
print(f'genes with GO after refresh: {sum(1 for g in newgenes if g.get("go"))}')
print(f'file {len(t)} -> {len(t2)} chars')
