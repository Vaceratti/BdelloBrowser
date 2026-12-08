from load import *
import csv, math
from collections import Counter, defaultdict
D=extract("DATA"); G=extract("GO_SETS_PROP"); AB=extract("ABUND_TS")
SEC=extract("SECRETION_SIGNAL"); TY=extract("TYSON_SECRETOME"); K=extract("KARUNKER")
KL=extract("KLEB_DE"); KT=extract("KLEB_DE_TIMEPOINTS"); ESS=extract("TNSEQ_ESSENTIAL")
TP=D["timepoints"]
PW={'Mixing':['T0'],'Attachment':['T015'],'Invasion':['T030'],'Growth':['T045','T060','T120'],
    'Division':['T180'],'Exit':['T240','T300'],'AP-new':['T360','T420']}
t2w={t:p for p,ts in PW.items() for t in ts}
disp=lambda w:"Attack" if w in("Mixing","Attachment","Invasion") else w
def phase(g):
    e,f=g.get("expr"),g.get("fdr")
    if not e: return None
    bi,ba,bv=-1,-1,None
    for i,v in enumerate(e):
        if v is None: continue
        fi=f[i] if f and i<len(f) else None
        if fi is not None and fi>1.301 and abs(v)>=0.1 and abs(v)>ba: bi,ba,bv=i,abs(v),v
    if bi<0: return ("Flat",None,None,None)
    ts=AB.get(g["l"]); rob=True
    if ts:
        vals=[x for x in ts if x is not None]; pk=ts[bi]
        rob=False
        if pk is not None and vals:
            s=sorted(vals,reverse=bv>=0); rob=1<=s.index(pk)+1<=2
    if not rob: return ("Flat",None,None,None)
    return (disp(t2w[TP[bi]]),"up" if bv>=0 else "down",TP[bi],bv)
def gs(n): return set(G.get(n,[]))
def ecs(g,pre): return any(e.startswith(pre) for e in (g.get("ec") or []))
NUC=gs("nuclease activity"); PEP=gs("peptidase activity")
GLY=gs("hydrolase activity, acting on glycosyl bonds")|gs("peptidoglycan muralytic activity")|gs("peptidoglycan lytic transglycosylase activity")
LIP=gs("lipase activity")|gs("carboxylic ester hydrolase activity")
CN=gs("hydrolase activity, acting on carbon-nitrogen (but not peptide) bonds")
ANH=gs("hydrolase activity, acting on acid anhydrides, in phosphorus-containing anhydrides")
HYD=gs("hydrolase activity")
def cls(g):
    l=g["l"]
    if l in PEP or ecs(g,"3.4"): return "peptidase"
    if l in NUC or any(e.startswith("3.1.") and e.split(".")[2].isdigit() and 11<=int(e.split(".")[2])<=31 for e in (g.get("ec") or [])): return "nuclease"
    if l in GLY or ecs(g,"3.2"): return "glycan/PG-lytic"
    if l in LIP or ecs(g,"3.1.1."): return "lipase/esterase"
    if l in CN or ecs(g,"3.5"): return "amidase/C-N"
    if l in ANH or ecs(g,"3.6"): return "ATPase/GTPase (anhydride)"
    if l in HYD or ecs(g,"3."): return "other hydrolase"
    return None
def kleb(l):
    k=KL.get(l)
    if not k: return (None,None,None)
    up=[KT[i] for i,(fc,p) in enumerate(zip(k["fc"],k["padj"])) if p is not None and p<0.05 and fc is not None and fc>=1]
    dn=[KT[i] for i,(fc,p) in enumerate(zip(k["fc"],k["padj"])) if p is not None and p<0.05 and fc is not None and fc<=-1]
    fcs=[x for x in k["fc"] if x is not None]; mx=max(fcs,key=abs) if fcs else None
    return (up[0] if up else "", dn[0] if dn else "", round(mx,2) if mx is not None else None)
rows=[]
for g in D["genes"]:
    c=cls(g); ph=phase(g); ku,kd,km=kleb(g["l"])
    sp=SEC.get(g["l"])
    rows.append(dict(locus=g["l"],gene=g.get("g") or "",product=g.get("p") or "",cls=c or "",
        ec=";".join(g.get("ec") or []),prot_phase=ph[0] if ph else "",prot_dir=(ph[1] or "") if ph else "",
        prot_tp=(ph[2] or "") if ph else "",prot_log2fc=round(ph[3],2) if ph and ph[3] is not None else "",
        signal_peptide=("yes:"+(sp[3] or "")) if sp else "", tyson_secretome="yes" if g["l"] in TY else "",
        karunker=K[g["l"]][2] if g["l"] in K else "", kleb_first_up=ku or "", kleb_first_down=kd or "", kleb_maxabs_fc=km if km is not None else "",
        tnseq_essential="yes" if g["l"] in ESS else ""))
import json
json.dump(rows,open("rows.json","w"))
H=[r for r in rows if r["cls"]]
with open("hydrolases_BdelloBrowser.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(sorted(H,key=lambda r:(r["cls"],r["locus"])))
print("hydrolase genes:",len(H)); print(Counter(r["cls"] for r in H).most_common())
