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
def ref(BM,B2,phiM,phi,T,Tref,p,pref,al=None,be=None):
 SL0=BM+B2*(phi-phiM)**2
 if al is None: al=2.18-0.8*(phi-1)
 if be is None: be=-0.16+0.22*(phi-1)
 return SL0,al,be,SL0*(T/Tref)**al*(p/pref)**be
for kk,x in zip(("SL0","alpha","beta","SL"),ref(34.22,-138.65,1.08,1.0,600,300,5e5,1e5)):
 ok(math.isclose(v[kk],x,rel_tol=1e-11),f"base {kk}")
ok(math.isclose(v["SL0"],34.22-138.65*0.08**2,rel_tol=1e-12),"SL0 closed")
# at phi=phiM SL0 = BM
q=bt.replace("phi 1.0;","phi 1.08;");rc,so,_=run(q);vq=pa(so);ok(rc==0 and math.isclose(vq["SL0"],34.22,rel_tol=1e-12),"phiM peak")
# explicit alpha/beta overrides
e=bt.replace("phi 1.0;","phi 1.0;\n    alpha 1.5;\n    beta -0.2;");rc,so,_=run(e);ve=pa(so)
ok(rc==0 and math.isclose(ve["alpha"],1.5,rel_tol=1e-12) and math.isclose(ve["beta"],-0.2,rel_tol=1e-12),"explicit alpha beta")
ok(math.isclose(ve["SL"],v["SL0"]*2**1.5*5**-0.2,rel_tol=1e-11),"explicit SL")
# T doubles -> SL ratio 2^alpha
t2=bt.replace("T 600;","T 1200;");rc,so,_=run(t2);vt=pa(so);ok(rc==0 and math.isclose(vt["SL"]/v["SL"],2**v["alpha"],rel_tol=1e-10),"T scaling")
# p doubles -> SL ratio 2^beta
p2=bt.replace("p 500000;","p 1000000;");rc,so,_=run(p2);vp=pa(so);ok(rc==0 and math.isclose(vp["SL"]/v["SL"],2**v["beta"],rel_tol=1e-10),"p scaling")
# phi 1.2 -> default alpha/beta update
r2=bt.replace("phi 1.0;","phi 1.2;");rc,so,_=run(r2);vr=pa(so);rr=ref(34.22,-138.65,1.08,1.2,600,300,5e5,1e5)
ok(rc==0 and all(math.isclose(vr[k],x,rel_tol=1e-11) for k,x in zip(("SL0","alpha","beta","SL"),rr)),"phi 1.2 recompute")
# leaner phi lowers SL0 vs peak? phi 0.8: SL0=34.22-138.65*0.0784=23.35 >0
r3=bt.replace("phi 1.0;","phi 0.8;");rc,so,_=run(r3);vr3=pa(so);ok(rc==0 and vr3["SL0"]<v["SL0"] and vr3["alpha"]>v["alpha"],"phi 0.8")
bad=[("nob","foo { BM 1; }"),("unknown",bt.replace("phiM 1.08;","phiM 1.08; bogus 1;"))]
for k in ("BM","B2","phiM","phi","T","Tref","p","pref"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("BM zero",bt.replace("BM 34.22;","BM 0;")),("phi zero",bt.replace("phi 1.0;","phi 0;")),("T neg",bt.replace("T 600;","T -1;")),
 ("pref zero",bt.replace("pref 100000;","pref 0;")),("SL0 neg",bt.replace("phiM 1.08;","phiM 20;")),("alpha nan",bt.replace("phi 1.0;","phi 1.0;\n    alpha nan;")),("beta inf",bt.replace("phi 1.0;","phi 1.0;\n    beta 1e999;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"FLAMESPD checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
