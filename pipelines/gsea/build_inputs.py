# Builds ranked lists exactly as BdelloBrowser's pwRankList() and GO gene sets (raw + propagated).
import json, math, collections, os, sys
S=os.path.dirname(os.path.abspath(__file__))+"/.."
L=lambda n: json.load(open(f"{S}/dump/{n}.json"))
D=L("DATA"); TP=D["timepoints"]; PS=L("PROT_STAT"); AT=L("ABUND_TS")
KD=L("KLEB_DE"); KR=L("KLEB_RPKM"); KT=L("KLEB_DE_TIMEPOINTS"); OD=L("OTHER_DE")
def sign(x): return (x>0)-(x<0)
def filt(out,abd,minPct):
    if minPct>0 and out:
        s=sorted(abd); thr=s[math.floor(len(s)*minPct/100)]
        out=[o for o,a in zip(out,abd) if a>=thr]
    return out
ranks={}
for t in TP[1:]:
    i=TP.index(t)
    for mode in ["fc","wald","sig"]:
        for mp in [0,10,25]:
            out=[];abd=[]
            for g in D["genes"]:
                if not g.get("expr"): continue
                fc=g["expr"][i]
                if fc is None: continue
                if mode=="fc": s=fc
                elif mode=="wald":
                    ps=PS.get(g["l"]); tt=ps[i-1] if ps else None
                    if tt is None: continue
                    s=tt+fc*1e-6
                else:
                    f=g["fdr"][i] if g.get("fdr") else None
                    s=sign(fc)*(f or 0)+fc*1e-6
                out.append((g["l"],s)); a=AT.get(g["l"]); abd.append(min(a[0],a[i]) if a else -1)
            ranks[f"proteome|{mode}|p{mp}|{t}"]=dict(filt(out,abd,mp))
for i,t in enumerate(KT):
    for mode,key in [("fc","fc"),("sig","fdr")]:
        for mp in [0,10,25]:
            out=[];abd=[]
            for l,rec in KD.items():
                fc=rec["fc"][i]
                if fc is None: continue
                pa=rec["padj"][i]; sg=0 if pa is None else -math.log10(max(pa,1e-300))
                out.append((l, fc if mode=="fc" else sign(fc)*sg+fc*1e-6))
                rp=KR.get(l); abd.append(min(rp[0],rp[i+1]) if rp else -1)
            ranks[f"kleb|{key}|p{mp}|{t}"]=dict(filt(out,abd,mp))
for c,rec in OD.items():
    for mode in ["fc","sig"]:
        out=[]
        for l,(fc,st) in rec.items():
            if fc is None: continue
            sg=0 if st is None else -math.log10(max(st,1e-300))
            out.append((l, fc if mode=="fc" else sign(fc)*sg+fc*1e-6))
        ranks[f"otherde|{mode}|p0|{c}"]=dict(out)
json.dump(ranks,open(f"{S}/gsea/ranks.json","w"))
print("rank lists:",len(ranks))
# ---- GO
terms={};cur=None
for line in open(f"{S}/go/go-basic.obo"):
    line=line.rstrip("\n")
    if line=="[Term]": cur={"par":[]}; continue
    if line.startswith("[") : cur=None; continue
    if cur is None: continue
    if line.startswith("id: "): cur["id"]=line[4:]; terms[cur["id"]]=cur
    elif line.startswith("name: "): cur["name"]=line[6:]
    elif line.startswith("namespace: "): cur["ns"]=line[11:]
    elif line.startswith("is_a: "): cur["par"].append(line[6:16])
    elif line.startswith("relationship: part_of "): cur["par"].append(line[22:32])
    elif line.startswith("is_obsolete: true"): cur["obs"]=True
    elif line.startswith("synonym: ") and "EXACT" in line: cur.setdefault("syn",[]).append(line.split('"')[1])
by_name={}
for t in terms.values():
    if t.get("obs"): continue
    by_name.setdefault(t["name"],t["id"])
for t in terms.values():
    if t.get("obs"): continue
    for s in t.get("syn",[]): by_name.setdefault(s,t["id"])
anc_cache={}
def anc(tid):
    if tid in anc_cache: return anc_cache[tid]
    r={tid}
    for p in terms[tid]["par"]:
        if p in terms: r|=anc(p)
    anc_cache[tid]=r; return r
ROOTS={"GO:0008150","GO:0003674","GO:0005575"}
raw=collections.defaultdict(set); prop=collections.defaultdict(set); unmatched=collections.Counter()
for g in D["genes"]:
    for nm in set(g.get("go") or []):
        raw[nm].add(g["l"])
        tid=by_name.get(nm)
        if not tid: unmatched[nm]+=1; prop[nm].add(g["l"]); continue
        for a in anc(tid):
            if a in ROOTS: continue
            prop[terms[a]["name"]].add(g["l"])
print("raw GO sets:",len(raw),"propagated:",len(prop),"unmatched names:",len(unmatched),sum(unmatched.values()))
print("unmatched:",unmatched.most_common(15))
json.dump({k:sorted(v) for k,v in raw.items()},open(f"{S}/gsea/go_raw.json","w"))
json.dump({k:sorted(v) for k,v in prop.items()},open(f"{S}/gsea/go_prop.json","w"))
# namespace + id for each propagated name
meta={terms[i]["name"]:{"id":i,"ns":terms[i]["ns"]} for i in terms if not terms[i].get("obs") and terms[i]["name"] in prop}
json.dump(meta,open(f"{S}/gsea/go_meta.json","w"))
cogs=collections.defaultdict(set)
for l,cs in L("GENE_COG").items():
    for c in cs: cogs[c].add(l)
json.dump({k:sorted(v) for k,v in cogs.items()},open(f"{S}/gsea/cog.json","w"))
