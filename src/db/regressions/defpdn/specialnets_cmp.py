# Compare the SPECIALNETS and VIAS sections of two DEFs as sets of wiring elements (order, white
# space, the direction of a wire and the connection list of a net do not count).
#   python3 specialnets_cmp.py a.def b.def      exit 0: equal
import sys,re
def load(p):
    t=open(p).read(); a=t.index("\nSPECIALNETS"); b=t.index("END SPECIALNETS")
    body=t[a:b].split("\n",2)[2]; nets={}
    for st in body.split(";"):
        tk=st.split()
        if not tk: continue
        assert tk[0]=="-"; name=tk[1]; s=" ".join(tk)
        i=s.find("+ ROUTED"); els=set(); n=0
        for e in re.split(r"\bNEW\b", s[i+len("+ ROUTED"):]) if i>=0 else []:
            e=e.split(); n+=1
            pts=re.findall(r"\( (-?\d+) (-?\d+) \)"," ".join(e))
            if len(pts)==2:
                k=" ".join(e[:e.index("(")])+" "+str(sorted(pts))
            else: k=" ".join(e)
            assert k not in els, k
            els.add(k)
        nets[name]=els
    v=t[t.index("\nVIAS"):t.index("END VIAS")].split("\n")[2:]
    return nets, sorted(" ".join(l.split()) for l in v if l.strip())
a,va=load(sys.argv[1]); b,vb=load(sys.argv[2]); ok= va==vb
print("VIAS", "equal" if va==vb else "DIFFER", len(va))
for n in sorted(set(a)|set(b)):
    x=a.get(n,set()); y=b.get(n,set())
    print(n, len(x), len(y), "equal" if x==y else "DIFFER")
    if x!=y:
        ok=False
        for e in sorted(x-y)[:6]: print("  only in 1:", e)
        for e in sorted(y-x)[:6]: print("  only in 2:", e)
sys.exit(0 if ok else 1)
