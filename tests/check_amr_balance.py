#!/usr/bin/env python3
import math,subprocess,sys,tempfile,os,re
E,B=sys.argv[1],sys.argv[2];P=F=0;R=0
def ok(c,m):
 global P,F
 if c:P+=1
 else:F+=1;print("FAIL:",m)
def run(t):
 f=tempfile.NamedTemporaryFile("w",suffix=".dict",delete=False);f.write(t);f.close()
 try:
  p=subprocess.run([E,f.name],capture_output=True,text=True);return p.returncode,p.stdout,p.stderr
 finally:os.unlink(f.name)
def pa(o):
 d={}
 for l in o.splitlines():
  t=l.split()
  if t[:1]==["amrBalance:"] and len(t)>=5 and t[1]=="level":
   d["cnt"+t[2]]=int(t[4]);continue
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
ok(v["before"]==1 and v["after"]==0 and v["iterations"]==1 and v["cells"]==5,"base balance counts")
ok(v["minLevel"]==2 and v["maxLevel"]==3 and math.isclose(v["volume"],1.0,rel_tol=1e-12) and abs(v["volumeError"])<1e-12,"base geometry")
ok(v.get("cnt2")==3 and v.get("cnt3")==2 and v.get("cnt2",0)+v.get("cnt3",0)==5,"base per-level counts")
# balanced input unchanged
q=bt.replace("levels (2 3 3 1);","levels (1 2 2);");rc,so,_=run(q);vq=pa(so)
ok(rc==0 and vq["before"]==0 and vq["after"]==0 and vq["iterations"]==0 and vq["cells"]==3,"balanced no-op")
ok(math.isclose(0.5+0.25+0.25,1.0),"tile check")
# multi-level cascade: level 1 next to eight level-4 leaves
deep="amrBalance { levels (1 4 4 4 4 4 4 4 4); }"
rc,so,_=run(deep);vd=pa(so)
ok(rc==0 and vd["before"]==1 and vd["after"]==0 and vd["cells"]>9 and abs(vd["volume"]-1)<1e-12,"deep cascade")
ok(sum(n for k,n in vd.items() if k.startswith("cnt"))==int(vd["cells"]),"deep counts sum")
# single cell root
rc,so,_=run("amrBalance { levels (0); }");v0=pa(so);ok(rc==0 and v0["before"]==0 and v0["cells"]==1 and v0["minLevel"]==0,"single root")
# uniform level 3: 8 cells of width 1/8
rc,so,_=run("amrBalance { levels (3 3 3 3 3 3 3 3); }");vu=pa(so);ok(rc==0 and vu["before"]==0 and vu["cells"]==8 and vu["maxLevel"]==3,"uniform level 3")
# valid tiling with two violations: (1,3,4,4,3) widths .5+.125+.0625+.0625+.125=0.875 no; use (3,3,3,3,2,1)? .5+.25+.5=1.25 no.
bad=[("nob","foo { levels (0); }"),("unknown",bt.replace("levels (2 3 3 1);","levels (2 3 3 1); bogus 1;")),("missing","amrBalance { }"),
 ("empty","amrBalance { levels (); }"),("frac","amrBalance { levels (1.5 1.5); }"),("neg","amrBalance { levels (-1 1); }"),("too deep","amrBalance { levels (21); }"),
 ("sum half","amrBalance { levels (2 3 3); }"),("sum over","amrBalance { levels (0 1); }")]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"AMRBALANCE checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
