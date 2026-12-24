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
def ref(k,n,T,Tref,Kref,dH,aA,aB):
 G=8.31446261815324;K=Kref*math.exp(-dH/G*(1/T-1/Tref));I=aA*aB;om=I/K;si=math.log10(om);ra=k*(om-1)**n if om>1 else 0
 return K,I,om,si,ra
for kk,x in zip(("Ksp","IAP","omega","SI","rate"),ref(1e-10,1,298.15,298.15,1.1e-10,26000,1e-5,1e-4)):ok(math.isclose(v[kk],x,rel_tol=1e-11),f"base {kk}")
# undersaturated -> zero rate
z=bt.replace("ionA 1e-5;","ionA 1e-7;");rc,so,_=run(z);vz=pa(so);ok(rc==0 and vz["omega"]<1 and vz["rate"]==0,"undersaturated zero rate")
# equilibrium omega=1 rate 0
q=bt.replace("ionA 1e-5;","ionA 1.1e-6;");rc,so,_=run(q);vq=pa(so);ok(rc==0 and math.isclose(vq["omega"],1.0,rel_tol=1e-10) and vq["rate"]<1e-12,"equilibrium zero rate")
# higher T for positive dH lowers Ksp -> omega↑
t2=bt.replace("T 298.15;","T 323.15;");rc,so,_=run(t2);vt=pa(so);ok(rc==0 and vt["Ksp"]>v["Ksp"] and vt["omega"]<v["omega"] and vt["rate"]<v["rate"],"T monotonic endothermic Ksp↑")
# order 2 scales rate by (omega-1)
o2=bt.replace("order 1;","order 2;");rc,so,_=run(o2);vo=pa(so);ok(rc==0 and math.isclose(vo["rate"],v["rate"]*(v["omega"]-1),rel_tol=1e-10),"order 2")
# k double doubles rate
kd=bt.replace("k 1e-10;","k 2e-10;");rc,so,_=run(kd);ok(rc==0 and math.isclose(pa(so)["rate"],2*v["rate"],rel_tol=1e-11),"k linear")
bad=[("nob","foo { k 1; }"),("unknown",bt.replace("k 1e-10;","k 1e-10; bogus 1;"))]
for k in ("k","order","T","Tref","KspRef","deltaH","ionA","ionB"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("k zero",bt.replace("k 1e-10;","k 0;")),("order zero",bt.replace("order 1;","order 0;")),("T zero",bt.replace("T 298.15;","T 0;")),
 ("Tref zero",bt.replace("Tref 298.15;","Tref 0;")),("Ksp zero",bt.replace("KspRef 1.1e-10;","KspRef 0;")),("ionA neg",bt.replace("ionA 1e-5;","ionA -1;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"SULFATE checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
