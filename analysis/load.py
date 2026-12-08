import json, sys
import os
APP=sys.argv[1] if len(sys.argv)>1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "index.html")
data=open(APP,encoding="utf-8",errors="replace").read()
def extract(name):
    m=f"const {name} = "
    i=data.find(m); assert i>=0,name
    s=i+len(m); oc=data[s]; cc={'{':'}','[':']'}[oc]
    d=0;j=s;ins=False;esc=False
    while True:
        c=data[j]
        if ins:
            if esc: esc=False
            elif c=='\\': esc=True
            elif c=='"': ins=False
        else:
            if c=='"': ins=True
            elif c==oc: d+=1
            elif c==cc:
                d-=1
                if d==0: break
        j+=1
    return json.loads(data[s:j+1])
