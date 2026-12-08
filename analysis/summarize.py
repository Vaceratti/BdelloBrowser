import json, math
from collections import Counter
rows=json.load(open("rows.json"))
def fisher(a,b,c,d):
    # two-sided Fisher exact on [[a,b],[c,d]]
    n=a+b+c+d; r1=a+b; c1=a+c
    def p(x): return math.comb(c1,x)*math.comb(n-c1,r1-x)/math.comb(n,r1)
    p0=p(a); lo=max(0,r1-(n-c1)); hi=min(r1,c1)
    return min(1.0,sum(p(x) for x in range(lo,hi+1) if p(x)<=p0*(1+1e-9)))
CORE={"peptidase","nuclease","glycan/PG-lytic","lipase/esterase"}
groups={
 "ALL genes (proteome bg)":lambda r:True,
 "all hydrolases":lambda r:bool(r["cls"]),
 "lytic core (pep+nuc+gly+lip)":lambda r:r["cls"] in CORE,
 "  lytic core + signal peptide":lambda r:r["cls"] in CORE and r["signal_peptide"],
 "  lytic core in Tyson secretome":lambda r:r["cls"] in CORE and r["tyson_secretome"],
 "peptidase":lambda r:r["cls"]=="peptidase","nuclease":lambda r:r["cls"]=="nuclease",
 "glycan/PG-lytic":lambda r:r["cls"]=="glycan/PG-lytic","lipase/esterase":lambda r:r["cls"]=="lipase/esterase",
 "amidase/C-N":lambda r:r["cls"]=="amidase/C-N","ATPase/GTPase":lambda r:r["cls"].startswith("ATPase"),
 "other hydrolase":lambda r:r["cls"]=="other hydrolase",
}
PH=["Attack","Growth","Division","Exit","AP-new"]
cats=[f"{p}-{d}" for p in PH for d in ("up","down")]+["Flat"]
prot=[r for r in rows if r["prot_phase"]]
def key(r): return "Flat" if r["prot_phase"]=="Flat" else f'{r["prot_phase"]}-{r["prot_dir"]}'
bg=Counter(key(r) for r in prot); N=len(prot)
print("PROTEOME phase calls (app algorithm). % of genes with proteome data; * Fisher p<0.05 vs all-proteome background, ** p<0.001")
print(f'{"group":34}{"n":>5}{"nProt":>6} '+" ".join(f"{c:>13}" for c in cats))
for gname,f in groups.items():
    sub=[r for r in prot if f(r)]; n=len(sub); tot=sum(1 for r in rows if f(r))
    cnt=Counter(key(r) for r in sub); out=[]
    for c in cats:
        a=cnt[c]; pval=fisher(a,n-a,bg[c]-a,(N-n)-(bg[c]-a)) if gname!="ALL genes (proteome bg)" else 1
        s="**" if pval<0.001 else "*" if pval<0.05 else ""
        out.append(f"{a:>3} {100*a/n if n else 0:4.0f}%{s:2}")
    print(f"{gname:34}{tot:>5}{n:>6} "+" ".join(f"{x:>13}" for x in out))
print()
print("KARUNKER class (A attack-specific, G growth-specific, B both, S silent) - % of genes with a call")
kb=Counter(r["karunker"] for r in rows if r["karunker"]); KN=sum(kb.values())
for gname,f in groups.items():
    sub=[r for r in rows if f(r) and r["karunker"]]; n=len(sub); c=Counter(r["karunker"] for r in sub)
    out=[]
    for k in "AGBS":
        a=c[k]; pval=fisher(a,n-a,kb[k]-a,(KN-n)-(kb[k]-a)) if not gname.startswith("ALL") else 1
        out.append(f"{k}:{a:>3} {100*a/n if n else 0:3.0f}%{'**' if pval<0.001 else '*' if pval<0.05 else '  '}")
    print(f"{gname:34}{n:>5}  "+"  ".join(out))
print()
print("KLEBSIELLA RNA-seq: first timepoint significantly induced (padj<0.05, log2FC>=1) / ever repressed")
kl=[r for r in rows if r["kleb_maxabs_fc"]!=""]
for gname,f in groups.items():
    sub=[r for r in kl if f(r)]; n=len(sub); c=Counter(r["kleb_first_up"] for r in sub)
    dn=sum(1 for r in sub if r["kleb_first_down"])
    print(f"{gname:34}{n:>5}  "+" ".join(f'{t}:{100*c[t]/n if n else 0:3.0f}%' for t in ["K15","K30","K60","K120","K180","K210"])+f"  never-up:{100*c['']/n if n else 0:3.0f}%  ever-down:{100*dn/n if n else 0:3.0f}%")
