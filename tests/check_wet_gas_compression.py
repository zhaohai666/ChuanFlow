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
p1,p2,T1,mw,qg,ql,rg,rl,eta=1e5,5e5,300,20,1.0,0.005,8.0,1000,0.75
mg=qg*rg;ml=ql*rl;mt=mg+ml;rho=mt/(qg+ql);RGAS=8314.46261815324/mw
wg=mg*RGAS*T1*math.log(p2/p1)/eta;wl=ml*(p2-p1)/rl/eta;wt=wg+wl
for k,x in (("massGas",mg),("massLiquid",ml),("rhoMix",rho),("gasQuality",mg/mt),("liquidVolumeFraction",ql/(qg+ql)),("gasPower",wg),("liquidPower",wl),("totalPower",wt)):
 ok(math.isclose(v[k],x,rel_tol=1e-10),f"base {k}")
# dry gas: ql=0 -> liquidPower 0, rhoMix=rhoGas, quality 1
z=bt.replace("qLiquid 0.005;","qLiquid 0;");rc,so,_=run(z);vz=pa(so)
ok(rc==0 and vz["liquidPower"]==0 and math.isclose(vz["rhoMix"],8.0,rel_tol=1e-12) and math.isclose(vz["gasQuality"],1.0,rel_tol=1e-12),"dry gas limit")
ok(v["totalPower"]>vz["totalPower"],"liquid adds power")
# p2 higher raises power
z2=bt.replace("p2 5e5;","p2 1e6;");rc,so,_=run(z2);ok(rc==0 and pa(so)["totalPower"]>v["totalPower"],"pressure ratio monotonic")
# eta lower raises power
z3=bt.replace("efficiency 0.75;","efficiency 0.5;");rc,so,_=run(z3);ok(rc==0 and math.isclose(pa(so)["totalPower"],wt*1.5,rel_tol=1e-10),"eta inverse")
# liquid density doubles -> liquid power halves
z4=bt.replace("rhoLiquid 1000;","rhoLiquid 2000;");rc,so,_=run(z4);ok(rc==0 and math.isclose(pa(so)["liquidPower"],wl,rel_tol=1e-10),"liquid power density-invariant")
bad=[("nob","foo { p1 1; }"),("unknown",bt.replace("p1 1e5;","p1 1e5; bogus 1;"))]
for k in ("p1","p2","T1","molecularWeight","qGas","qLiquid","rhoGas","rhoLiquid","efficiency"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("p1 zero",bt.replace("p1 1e5;","p1 0;")),("p2<=p1",bt.replace("p2 5e5;","p2 1e5;")),("T1 zero",bt.replace("T1 300;","T1 0;")),
 ("mw zero",bt.replace("molecularWeight 20;","molecularWeight 0;")),("qGas zero",bt.replace("qGas 1.0;","qGas 0;")),("qLiquid neg",bt.replace("qLiquid 0.005;","qLiquid -1;")),
 ("rhoGas neg",bt.replace("rhoGas 8.0;","rhoGas -1;")),("rhoLiquid zero",bt.replace("rhoLiquid 1000;","rhoLiquid 0;")),("eta zero",bt.replace("efficiency 0.75;","efficiency 0;")),("eta>1",bt.replace("efficiency 0.75;","efficiency 1.2;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"WETGAS checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
