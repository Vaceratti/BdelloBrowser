import json,collections
P=json.load(open("go_prop_uniprot.json")); M=json.load(open("go_meta_uniprot.json"))
# depth proxy: number of propagated sets a term's genes... use obo ancestors count instead
import re
par=collections.defaultdict(list);cur=None
for line in open("../go/go-basic.obo"):
    if line.startswith("[Typedef]"): cur=None
    elif line.startswith("id: "): cur=line[4:14]
    elif line.startswith("is_a: ") or line.startswith("relationship: part_of "):
        m=re.search(r"GO:\d{7}",line)
        if m and cur and cur.startswith("GO:"): par[cur].append(m.group())
AC={}
def anc(t):
    if t in AC: return AC[t]
    r={t}
    for p in par[t]: r|=anc(p)
    AC[t]=r; return r
groups=collections.defaultdict(list)
for name,loci in P.items(): groups[tuple(loci)].append(name)
out={};alias={}
for loci,names in groups.items():
    names.sort(key=lambda n:(-len(anc(M[n]["id"])),n))  # most specific first
    rep=names[0]; out[rep]=list(loci)
    alias[rep]={"id":M[rep]["id"],"ns":M[rep]["ns"],"same_as":names[1:]}
json.dump(out,open("go_prop_dedup.json","w")); json.dump(alias,open("go_prop_dedup_meta.json","w"))
print("sets before",len(P),"after dedupe",len(out))
for k in ["chemotaxis","cell cycle","ribosome","translation"]:
    for r,a in alias.items():
        if k==r or k in a["same_as"]: print(k,"->",r,a["same_as"][:5])
