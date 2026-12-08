import json,csv,collections
terms={};alt={};cur=None
for line in open("../go/go-basic.obo"):
    line=line.rstrip("\n")
    if line=="[Term]": cur={"par":[],"repl":None}; continue
    if line.startswith("["): cur=None; continue
    if cur is None: continue
    if line.startswith("id: "): cur["id"]=line[4:]; terms[cur["id"]]=cur
    elif line.startswith("alt_id: "): alt[line[8:]]=cur["id"]
    elif line.startswith("name: "): cur["name"]=line[6:]
    elif line.startswith("namespace: "): cur["ns"]=line[11:]
    elif line.startswith("is_a: "): cur["par"].append(line[6:16])
    elif line.startswith("relationship: part_of "): cur["par"].append(line[22:32])
    elif line.startswith("is_obsolete: true"): cur["obs"]=True
    elif line.startswith("replaced_by: "): cur["repl"]=line[13:23]
def resolve(t):
    t=alt.get(t,t)
    if t in terms and terms[t].get("obs"): t=terms[t]["repl"]
    return t if t in terms and not terms[t].get("obs") else None
AC={}
def anc(t):
    if t in AC: return AC[t]
    r={t}
    for p in terms[t]["par"]:
        if p in terms: r|=anc(p)
    AC[t]=r; return r
ROOTS={"GO:0008150","GO:0003674","GO:0005575"}
D=json.load(open("../dump/DATA.json")); up2l={g["up"]:g["l"] for g in D["genes"] if g.get("up")}
direct=collections.defaultdict(set); prop=collections.defaultdict(set); lost=0
for r in list(csv.reader(open("../go/uniprot_go.tsv"),delimiter="\t"))[1:]:
    l=up2l.get(r[0])
    if not l or not r[2].strip(): continue
    for t in [x.strip() for x in r[2].split(";")]:
        rt=resolve(t)
        if not rt: lost+=1; continue
        direct[rt].add(l)
        for a in anc(rt):
            if a not in ROOTS: prop[a].add(l)
name=lambda t: terms[t]["name"]
json.dump({name(t):sorted(v) for t,v in direct.items()},open("go_direct_uniprot.json","w"))
json.dump({name(t):sorted(v) for t,v in prop.items()},open("go_prop_uniprot.json","w"))
json.dump({name(t):{"id":t,"ns":terms[t]["ns"]} for t in prop},open("go_meta_uniprot.json","w"))
print("direct sets",len(direct),"propagated sets",len(prop),"unresolvable annotations",lost)
cd=prop.get("GO:0051301",set()); print("GO:0051301 cell division genes:",len(cd))
