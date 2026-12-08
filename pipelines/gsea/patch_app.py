# Patch BdelloBrowser index.html: propagated GO sets (current UniProt GO + GO hierarchy),
# GSEA minimum set size 10 -> 5, and regenerated precomputed fgsea tables.
# Usage: python3 patch_app.py in.html out.html
import json, sys, re
src, dst = sys.argv[1], sys.argv[2]
d = open(src, encoding="utf-8").read()
H = lambda p: json.load(open(p))

def span(name):
    m = re.search(r"const " + name + r" = ([\[{])", d)
    st = m.start(1); dep = 0; i = st; s = False; e = False
    while True:
        c = d[i]
        if s:
            if e: e = False
            elif c == "\\": e = True
            elif c == '"': s = False
        else:
            if c == '"': s = True
            elif c in "[{": dep += 1
            elif c in "]}":
                dep -= 1
                if dep == 0: break
        i += 1
    return st, i + 1

GO = H("GO_min5.json"); COG = H("COG_min5.json")
def clean(R):
    for v in R.values():
        for e in v:
            for f in ("nes","p","padj"):
                if not isinstance(e[f],(int,float)): e[f]=None
    return R
GO = clean(GO); COG = clean(COG)
def build(ds):
    out = {"cog": {}, "go": {}}
    for kind, R in (("cog", COG), ("go", GO)):
        for key, rows in R.items():
            dsk, mode, pk, tp = key.split("|")
            if dsk != ds: continue
            if ds == "otherde":
                out[kind].setdefault(mode, {})[tp] = rows
            else:
                out[kind].setdefault(mode, {}).setdefault(pk, {})[tp] = rows
    return out

DECODE = ("(function(o){const ids=o._ids;delete o._ids;const w=x=>{for(const k in x){const v=x[k];"
          "if(Array.isArray(v))x[k]=v.map(r=>({id:ids[r[0]],n:r[1],es:r[2],nes:r[3],p:r[4],padj:r[5]}));"
          "else w(v);}};w(o);return o;})")
def encode(obj):
    ids = []; ix = {}
    def w(x):
        out = {}
        for k, v in x.items():
            if isinstance(v, list):
                rows = []
                for e in v:
                    if e["id"] not in ix: ix[e["id"]] = len(ids); ids.append(e["id"])
                    rows.append([ix[e["id"]], e["n"], e["es"], e["nes"], e["p"], e["padj"]])
                out[k] = rows
            else: out[k] = w(v)
        return out
    o = w(obj); o["_ids"] = ids; return o
def replace_const(name, obj):
    global d
    a, b = span(name)
    d = d[:a] + DECODE + "(" + json.dumps(encode(obj), separators=(",", ":")) + ")" + d[b:]


# GO sets: propagated + deduplicated, keep sets with >=5 genes genome-wide
sets = H("go_prop_dedup.json"); meta = H("go_prop_dedup_meta.json")
sets = {k: v for k, v in sets.items() if len(v) >= 5}
meta = {k: meta[k] for k in sets}
a, b = span("PROT_GSEA")
ins = (";\n// GO gene sets for GSEA: current UniProt GO annotations (UP000008080) propagated up the GO\n"
       "// hierarchy (is_a + part_of, go-basic.obo), roots dropped, sets with identical gene membership\n"
       "// collapsed to their most specific term (others listed in GO_SETS_META[...].same_as).\n"
       "const GO_SETS_PROP = " + json.dumps(sets, separators=(",", ":")) + ";\n"
       "const GO_SETS_META = " + json.dumps(meta, separators=(",", ":")) + ";")
d = d[:b] + ins + d[b:]

replace_const("PROT_GSEA", build("proteome"))
replace_const("KLEB_GSEA", build("kleb"))
replace_const("OTHERDE_GSEA", build("otherde"))

def sub1(old, new):
    global d
    assert d.count(old) == 1, (d.count(old), old[:80])
    d = d.replace(old, new)

sub1("""    const pre = precompById[id];
    if(pre){""","""    const pre = precompById[id];
    if(pre && pre.nes == null) continue; // NES undefined in the precomputed fgsea run (see Methodology)
    if(pre){""")
sub1("const GSEA_MIN = 10, GSEA_MAX = 500, GSEA_NPERM = 5000;",
     "const GSEA_MIN = 5, GSEA_MAX = 500, GSEA_NPERM = 5000;")
sub1("""    for(const g of DATA.genes){
      if(!g.go || !g.go.length) continue;
      for(const t of new Set(g.go)) (sets[t] = sets[t] || {id: t, name: t, loci: []}).loci.push(g.l);
    }""",
"""    for(const t in GO_SETS_PROP){
      const m = GO_SETS_META[t] || {};
      const alias = (m.same_as && m.same_as.length) ? ' (= ' + m.same_as.join('; ') + ')' : '';
      sets[t] = {id: t, name: t + alias, goId: m.id, ns: m.ns, loci: GO_SETS_PROP[t].slice()};
    }""")
sub1("const cov = isCog ? Object.keys(GENE_COG).length : DATA.genes.filter(g => g.go && g.go.length).length;",
     "const cov = isCog ? Object.keys(GENE_COG).length : (() => { const u = new Set(); for(const t in GO_SETS_PROP) GO_SETS_PROP[t].forEach(l => u.add(l)); return u.size; })();")
sub1("COG category or GO term with 10&ndash;500 genes in the ranked list",
     "COG category or GO term with 5&ndash;500 genes in the ranked list")
ngo = len({l for v in sets.values() for l in v})
sub1("GO terms are UniProt names (BP, MF and CC mixed), without the GO hierarchy, so overlapping terms are not independent.",
     f"GO gene sets are built from the current UniProt GO annotations of the HD100 reference proteome (UP000008080; {ngo} genes) and propagated up the GO hierarchy (is_a and part_of relations, go-basic.obo), as in clusterProfiler gseGO, so a gene annotated to a specific term (e.g. FtsZ-dependent cytokinesis) also counts towards its parent terms (e.g. cytokinesis, cell cycle process). BP, MF and CC terms are mixed. The three root terms are dropped, and terms with an identical gene membership are merged under the most specific one (the others are listed next to its name). Nested terms overlap and are not independent. The minimum set size is 5 rather than the more usual 10-15, so that small but biologically coherent pathways (e.g. cell cycle, 8 quantified proteins) are tested at all; sets of 5-9 genes have less power and can be driven by one or two genes, so check their leading-edge genes before interpreting them. A few very large, generic GO terms (e.g. cytoplasm) get no defined NES under the strongly skewed signed &minus;log10(FDR) ranking of the <i>Klebsiella</i> data, because no permutation reaches the observed sign; fgsea returns no value for them (also not with simple permutation, 100,000 permutations), and they are left out of that table rather than shown with an invented score.")
sub1("<ul class=\"bb-changelog\">\n",
     "<ul class=\"bb-changelog\">\n        <li>Pathways / COG tab, GO gene sets: rebuilt from current UniProt GO annotations and propagated up the GO hierarchy (previously: stored UniProt term names, without the hierarchy, so parent terms such as cell division were split across their child terms and often fell below the size limit). Identical sets are merged. Minimum set size lowered from 10 to 5 genes, for both COG and GO. All precomputed fgsea tables (proteome, <i>Klebsiella</i>, other transcriptomes) were regenerated accordingly. See Methodology.</li>\n")
open(dst, "w", encoding="utf-8").write(d)
print("ok", len(sets), "GO sets;", ngo, "genes")
