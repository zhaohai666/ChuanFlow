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
def sp(yp,kap=0.41,B=5.2):
 E=math.exp(kap*B)
 F=lambda u: u+(math.exp(kap*u)-1-kap*u-0.5*(kap*u)**2-(kap*u)**3/6)/E-yp
 lo,hi=0,max(1,yp)
 for _ in range(200):
  m=0.5*(lo+hi)
  if F(m)<0:lo=m
  else:hi=m
 return 0.5*(lo+hi)
u=sp(30);ok(math.isclose(v["uPlus"],u,rel_tol=1e-10) and abs(v["residual"])<1e-10,"spalding u+ root")
dud=1/(1+(math.exp(0.41*u)-1-0.41*u-0.5*(0.41*u)**2)/(math.exp(0.41*5.2)*0.41))
ok(math.isclose(v["duPlusDyPlus"],dud,rel_tol=1e-9),"derivative")
ok(math.isclose(v["E"],math.exp(0.41*5.2),rel_tol=1e-11),"E")
ok(math.isclose(v["tauWScale"],u/30,rel_tol=1e-10),"tau scale")
# small y+ viscous limit u+~y+
s=bt.replace("yPlus 30;","yPlus 0.5;");rc,so,_=run(s);vs=pa(so);ok(rc==0 and abs(vs["uPlus"]-0.5)<0.05 and vs["uPlus"]<0.55,"viscous sublayer linear")
# large y+ approaches log law
l=bt.replace("yPlus 30;","yPlus 1e4;");rc,so,_=run(l);vl=pa(so);ok(rc==0 and abs(vl["uPlus"]-vl["logLaw"])<1.0 and vl["uPlus"]>vl["logLaw"],"log layer approach")
# u+ increases with y+, derivative decreases
u2=sp(100);ok(u2>u and vl["uPlus"]>u,"monotonic")
ok(math.isclose(pa(so)["duPlusDyPlus"],0,abs_tol=0.05),"far derivative small")
# B/kappa changes
k=bt.replace("kappa 0.41;","kappa 0.38;");rc,so,_=run(k);vk=pa(so);ok(rc==0 and math.isclose(vk["uPlus"],sp(30,0.38,5.2),rel_tol=1e-10),"kappa")
bb=bt.replace("B 5.2;","B 5.0;");rc,so,_=run(bb);vb=pa(so);ok(rc==0 and math.isclose(vb["uPlus"],sp(30,0.41,5.0),rel_tol=1e-10),"B")
# defaults
nb="wallFunction\n{\n yPlus 30;\n}\n";rc,so,_=run(nb);vn=pa(so);ok(rc==0 and math.isclose(vn["uPlus"],u,rel_tol=1e-10),"default kappa B")
bad=[("nob","foo { yPlus 1; }"),("unknown",bt.replace("yPlus 30;","yPlus 30; bogus 1;")),("miss yPlus",re.sub(r"yPlus\s+[^;]+;","",bt,count=1)),
 ("yPlus zero",bt.replace("yPlus 30;","yPlus 0;")),("yPlus neg",bt.replace("yPlus 30;","yPlus -2;")),
 ("kappa zero",bt.replace("kappa 0.41;","kappa 0;")),("kappa neg",bt.replace("kappa 0.41;","kappa -0.1;")),
 ("B neg",bt.replace("B 5.2;","B -1;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"WALLFN checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
