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
def ref(wc,fg,rO,rW,rG,mO,mW,mG,sOW,sOG,sWG):
 rL=wc*rW+(1-wc)*rO;mL=mO**(1-wc)*mW**wc;sL=wc*sWG+(1-wc)*sOG
 rm=(1-fg)*rL+fg*rG;mm=mL**(1-fg)*mG**fg;sig=wc*sOW+(1-wc)*sOG
 return rL,mL,sL,rm,mm,sig
r=ref(0.3,0.2,850,1000,10,0.005,0.001,1.5e-5,0.025,0.02,0.07)
for k,x in zip(("rhoL","muL","sigmaL","rhoMix","muMix","sigma"),r):ok(math.isclose(v[k],x,rel_tol=1e-11),f"base {k} {v[k]} vs {x}")
# WC=0 pure oil liquid
z=bt.replace("waterCut 0.3;","waterCut 0;").replace("gasFraction 0.2;","gasFraction 0;")
rc,so,_=run(z);vz=pa(so);ok(rc==0 and math.isclose(vz["rhoL"],850,rel_tol=1e-12) and math.isclose(vz["muL"],0.005,rel_tol=1e-12),"WC=0 oil limit")
# WC=1 water limit
z1=bt.replace("waterCut 0.3;","waterCut 1;").replace("gasFraction 0.2;","gasFraction 0;")
rc,so,_=run(z1);v1=pa(so);ok(rc==0 and math.isclose(v1["rhoL"],1000,rel_tol=1e-12) and math.isclose(v1["muL"],0.001,rel_tol=1e-12),"WC=1 water limit")
# fg=1 gas limit
zg=bt.replace("gasFraction 0.2;","gasFraction 1;");rc,so,_=run(zg);vg=pa(so)
ok(rc==0 and math.isclose(vg["rhoMix"],10,rel_tol=1e-12) and math.isclose(vg["muMix"],1.5e-5,rel_tol=1e-12),"fg=1 gas limit")
# monotonic: WC up raises rhoL and lowers muL (muW<muO), IFT rises
w5=bt.replace("waterCut 0.3;","waterCut 0.5;");rc,so,_=run(w5);vw=pa(so)
ok(rc==0 and vw["rhoL"]>v["rhoL"] and vw["muL"]<v["muL"] and vw["sigma"]>v["sigma"],"WC monotonic")
# fg up lowers rhoMix and muMix
f5=bt.replace("gasFraction 0.2;","gasFraction 0.5;");rc,so,_=run(f5);vf=pa(so)
ok(rc==0 and vf["rhoMix"]<v["rhoMix"] and vf["muMix"]<v["muMix"],"fg monotonic")
# rho scaling
rs=bt.replace("rhoO 850;","rhoO 1700;").replace("rhoW 1000;","rhoW 2000;");rc,so,_=run(rs)
ok(rc==0 and math.isclose(pa(so)["rhoL"],2*v["rhoL"],rel_tol=1e-11),"rhoL x2")
# muW scaling affects muL
ms=bt.replace("muW 0.001;","muW 0.01;");rc,so,_=run(ms);ok(rc==0 and pa(so)["muL"]>v["muL"],"muW↑ muL↑")
bad=[("nob","foo { waterCut 0.1; }"),("unknown",bt.replace("waterCut 0.3;","waterCut 0.3; bogus 1;"))]
for key in ("waterCut","gasFraction","rhoO","rhoW","rhoG","muO","muW","muG","sigmaOW","sigmaOG","sigmaWG"):
 bad.append(("miss "+key,re.sub(key+r"\s+[^;]+;","",bt,count=1)))
bad += [("wc>1",bt.replace("waterCut 0.3;","waterCut 1.2;")),("wc<0",bt.replace("waterCut 0.3;","waterCut -0.1;")),
 ("fg>1",bt.replace("gasFraction 0.2;","gasFraction 1.1;")),("fg<0",bt.replace("gasFraction 0.2;","gasFraction -0.1;")),
 ("rhoO zero",bt.replace("rhoO 850;","rhoO 0;")),("rhoW neg",bt.replace("rhoW 1000;","rhoW -1;")),("rhoG zero",bt.replace("rhoG 10;","rhoG 0;")),
 ("muO zero",bt.replace("muO 0.005;","muO 0;")),("muW neg",bt.replace("muW 0.001;","muW -1;")),("muG zero",bt.replace("muG 1.5e-5;","muG 0;")),
 ("sigmaOW zero",bt.replace("sigmaOW 0.025;","sigmaOW 0;")),("sigmaOG neg",bt.replace("sigmaOG 0.02;","sigmaOG -1;")),("sigmaWG zero",bt.replace("sigmaWG 0.07;","sigmaWG 0;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),f"refute {n}");R+=1
print(f"THREEPHASE checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
