import json
from load import data
def gsea(name):
    m=f"const {name} = (function(o)"
    i=data.find(m); assert i>=0
    j=data.find("})({",i)+3
    # parse balanced JSON object from j
    d=0;k=j;ins=False;esc=False
    while True:
        c=data[k]
        if ins:
            if esc: esc=False
            elif c=='\\': esc=True
            elif c=='"': ins=False
        else:
            if c=='"': ins=True
            elif c=='{': d+=1
            elif c=='}':
                d-=1
                if d==0: break
        k+=1
    o=json.loads(data[j:k+1]); ids=o.pop("_ids")
    def w(x):
        for kk,v in list(x.items()):
            if isinstance(v,list): x[kk]=[dict(id=ids[r[0]],n=r[1],es=r[2],nes=r[3],p=r[4],padj=r[5]) for r in v]
            else: w(v)
    w(o); return o
