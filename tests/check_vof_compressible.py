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
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
def ref(al,rl,rg,cl,cg):
 rho=al*rl+(1-al)*rg;b=al/(rl*cl*cl)+(1-al)/(rg*cg*cg);return rho,b,1/b,1/math.sqrt(rho*b)
for kk,x in zip(("rhoMix","compressibility","bulkModulus","soundSpeed"),ref(0.5,1000,1.2,1480,340)):ok(math.isclose(v[kk],x,rel_tol=1e-11),f"base {kk}")
# alpha=0 pure gas: rho=rhoG, c=cG
z=bt.replace("alpha 0.5;","alpha 0;");rc,so,_=run(z);vz=pa(so)
ok(rc==0 and math.isclose(vz["rhoMix"],1.2,rel_tol=1e-12) and math.isclose(vz["soundSpeed"],340,rel_tol=1e-11),"pure gas")
# alpha=1 pure liquid
o=bt.replace("alpha 0.5;","alpha 1;");rc,so,_=run(o);vo=pa(so)
ok(rc==0 and math.isclose(vo["rhoMix"],1000,rel_tol=1e-12) and math.isclose(vo["soundSpeed"],1480,rel_tol=1e-11),"pure liquid")
# monotonic: alpha↑ rho↑, c↓ (liquid slower than gas here), bulk↑
ok(v["rhoMix"]>vz["rhoMix"] and v["soundSpeed"]<vz["soundSpeed"] and v["bulkModulus"]>vz["bulkModulus"],"alpha monotonic")
# cG higher raises mixture c and bulk
cg=bt.replace("cG 340;","cG 680;");rc,so,_=run(cg);vc=pa(so);ok(rc==0 and vc["soundSpeed"]>v["soundSpeed"] and vc["bulkModulus"]>v["bulkModulus"],"cG monotonic")
# Wood: 1/(rho c^2) = alpha/(rhoL cL^2)+(1-alpha)/(rhoG cG^2)
ok(math.isclose(1/(v["rhoMix"]*v["soundSpeed"]**2),v["compressibility"],rel_tol=1e-11),"Wood identity")
bad=[("nob","foo { alpha 0.5; }"),("unknown",bt.replace("alpha 0.5;","alpha 0.5; bogus 1;"))]
for k in ("alpha","rhoL","rhoG","cL","cG","p"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("alpha<0",bt.replace("alpha 0.5;","alpha -0.1;")),("alpha>1",bt.replace("alpha 0.5;","alpha 1.1;")),("rhoL zero",bt.replace("rhoL 1000;","rhoL 0;")),
 ("rhoG neg",bt.replace("rhoG 1.2;","rhoG -1;")),("cL zero",bt.replace("cL 1480;","cL 0;")),("cG neg",bt.replace("cG 340;","cG -1;")),("p neg",bt.replace("p 1e5;","p -1;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"VOFComp checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
