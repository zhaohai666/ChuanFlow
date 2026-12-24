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
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d
def ref(h,r,n):
 return sum(h*r**i for i in range(n))
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
ok(math.isclose(v["totalThickness"],ref(1e-5,1.2,5),rel_tol=1e-11),"base total")
ok(math.isclose(v["lastHeight"],1e-5*1.2**4,rel_tol=1e-11),"base last")
ok(math.isclose(v["meanHeight"],ref(1e-5,1.2,5)/5,rel_tol=1e-11),"base mean")
# r=1 constant stack
z=bt.replace("growthRatio 1.2;","growthRatio 1;");rc,so,_=run(z);vz=pa(so)
ok(rc==0 and math.isclose(vz["totalThickness"],5e-5,rel_tol=1e-12) and math.isclose(vz["lastHeight"],1e-5,rel_tol=1e-12),"r=1 stack")
# n=1 single layer
o=bt.replace("nLayers 5;","nLayers 1;");rc,so,_=run(o);vo=pa(so)
ok(rc==0 and math.isclose(vo["totalThickness"],1e-5,rel_tol=1e-12) and math.isclose(vo["lastHeight"],1e-5,rel_tol=1e-12),"n=1")
# total formula closed form
ok(math.isclose(v["totalThickness"],1e-5*(1.2**5-1)/0.2,rel_tol=1e-11),"geometric closed form")
# total increases with n and r
n6=bt.replace("nLayers 5;","nLayers 6;");rc,so,_=run(n6);ok(rc==0 and pa(so)["totalThickness"]>v["totalThickness"],"n monotonic")
r3=bt.replace("growthRatio 1.2;","growthRatio 1.3;");rc,so,_=run(r3);ok(rc==0 and pa(so)["totalThickness"]>v["totalThickness"],"r monotonic")
bad=[("nob","foo { nLayers 5; }"),("unknown",bt.replace("nLayers 5;","nLayers 5; bogus 1;"))]
for k in ("firstHeight","growthRatio","nLayers"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("h zero",bt.replace("firstHeight 1e-5;","firstHeight 0;")),("h neg",bt.replace("firstHeight 1e-5;","firstHeight -1;")),
 ("r<1",bt.replace("growthRatio 1.2;","growthRatio 0.9;")),("n zero",bt.replace("nLayers 5;","nLayers 0;")),
 ("n frac",bt.replace("nLayers 5;","nLayers 2.5;")),("n too big",bt.replace("nLayers 5;","nLayers 5000;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"PRISM checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
