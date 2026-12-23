#!/usr/bin/env python3
import math,subprocess,sys,tempfile,os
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
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
def ref(rL,rG,mu,U,d,L,d50,s):
 tau=rL*d*d/(18*mu);St=tau*U/L;S50=rL*d50*d50*U/(18*mu*L)
 return tau,St,S50,St**s/(St**s+S50**s)
r=ref(1000,5,1.5e-5,2,3e-5,0.01,2e-5,2)
for k,x in zip(("tau","St","St50","eta"),r):ok(math.isclose(v[k],x,rel_tol=1e-11),f"base {k}")
ok(abs(v["eta"]-(2.25**2)/(1+2.25**2))<1e-9,"eta analytic 81/97")
ok(math.isclose(v["qDyn"],0.5*5*4), "qDyn")
ok(v["eta"]>0.5,"d>d50 eta>0.5")
small=bt.replace("diameter 3e-5;","diameter 1e-5;");rc,so,_=run(small);ok(rc==0 and pa(so)["eta"]<v["eta"],"smaller d lower eta")
big=bt.replace("diameter 6e-5;","diameter 6e-5;");
big=bt.replace("diameter 3e-5;","diameter 6e-5;");rc,so,_=run(big);ok(rc==0 and pa(so)["eta"]>v["eta"],"larger d higher eta")
# d50=dp -> 0.5
half=bt.replace("diameter 3e-5;","diameter 2e-5;");rc,so,_=run(half);ok(rc==0 and abs(pa(so)["eta"]-0.5)<1e-12,"d=dp eta 0.5")
# slope=1 logistic
s1=bt.replace("slope 2;","slope 1;");rc,so,_=run(s1);ok(rc==0 and math.isclose(pa(so)["eta"], 2.25/3.25,rel_tol=1e-10),"slope 1")
# U scaling St linear
u2=bt.replace("velocity 2;","velocity 4;");rc,so,_=run(u2);ok(rc==0 and math.isclose(pa(so)["St"],2*v["St"],rel_tol=1e-11),"U x2 St x2")
# mu scaling inverse
m2=bt.replace("muG 1.5e-5;","muG 3e-5;");rc,so,_=run(m2);ok(rc==0 and math.isclose(pa(so)["St"],0.5*v["St"],rel_tol=1e-11),"mu x2 St /2")
# thickness inverse
l2=bt.replace("thickness 0.01;","thickness 0.02;");rc,so,_=run(l2);ok(rc==0 and math.isclose(pa(so)["St"],0.5*v["St"],rel_tol=1e-11),"L x2 St /2")
# rhoL scaling
rl=bt.replace("rhoL 1000;","rhoL 800;");rc,so,_=run(rl);ok(rc==0 and math.isclose(pa(so)["eta"],v["eta"],rel_tol=1e-11),"rhoL scales both St equally eta invariant")
# refusals
bad=[("nob","foo { rhoL 1; }"),("unknown",bt.replace("slope 2;","slope 2; bogus 1;"))]
for key in ("rhoL","rhoG","muG","velocity","diameter","thickness","d50"):
 bad.append(("miss "+key,bt.replace(key+" ","X ").replace("X ","") if False else bt.replace(key, "zzz_"+key).replace("zzz_"+key,key) if False else bt.replace(key+" ",key+"_") ))
# better: remove token via regex
import re
bad=[("nob","foo { rhoL 1; }"),("unknown",bt.replace("slope 2;","slope 2; bogus 1;"))]
for key in ("rhoL","rhoG","muG","velocity","diameter","thickness","d50"):
 bad.append(("miss "+key,re.sub(key+r"\s+[^;]+;","",bt,count=1)))
bad += [("rhoL<=rhoG",bt.replace("rhoL 1000;","rhoL 5;")),("rhoG zero",bt.replace("rhoG 5;","rhoG 0;")),
 ("muG zero",bt.replace("muG 1.5e-5;","muG 0;")),("velocity neg",bt.replace("velocity 2;","velocity -1;")),
 ("diameter zero",bt.replace("diameter 3e-5;","diameter 0;")),("thickness neg",bt.replace("thickness 0.01;","thickness -0.01;")),
 ("d50 zero",bt.replace("d50 2e-5;","d50 0;")),("slope zero",bt.replace("slope 2;","slope 0;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),f"refute {n}");R+=1
print(f"DEMISTER checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
