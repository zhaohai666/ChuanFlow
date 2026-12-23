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
   try:
    if t[i]=="iters":d[t[i]]=int(t[i+1])
    else:d[t[i]]=float(t[i+1])
   except:pass
 return d
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
def flux(Ts,Tf,h,eps):return h*(Ts-Tf)+eps*(Ts**4-Tf**4)
# fixed point solve in python
h,eps,Ts0,Tf0=0.5,1e-9,350,290
Ts=Tf=0
for _ in range(1000):
 q=flux(Ts0-0 if False else Ts0, Tf0, h, eps) # placeholder
 break
# Solve residual on Ts with Tf=Tf0+flux(Ts,Tf) inner
def Tf_of(Ts):
 Tf=Tf0
 for _ in range(100):
  Tf=Tf0+flux(Ts,Tf,h,eps)
 return Tf
def G(Ts):return Ts0-flux(Ts,Tf_of(Ts),h,eps)
lo,hi=250,360
for _ in range(200):
 mid=0.5*(lo+hi)
 if G(mid)-mid>0: lo=mid
 else: hi=mid
Tsp=0.5*(lo+hi);Tfp=Tf_of(Tsp);qp=flux(Tsp,Tfp,h,eps)
ok(math.isclose(v["Ts"],Tsp,rel_tol=1e-8),"Ts root");ok(math.isclose(v["Tf"],Tfp,rel_tol=1e-8),"Tf root");ok(math.isclose(v["q"],qp,rel_tol=1e-8),"q root")
ok(abs(v["energyBalance"])<1e-9,"energy balance Ts+Tf const");ok(v["converged"]==1 and v["residual"]<1e-10,"converged")
ok(v["iters"]<=30,"Aitken fast convergence")
# eps=0 linear analytic: q=h(Ts-Tf), Ts=Ts0-q, Tf=Tf0+q -> q=h(Ts0-Tf0)/(1+2h)
z=bt.replace("eps 1e-9;","eps 0;");rc,so,_=run(z);vz=pa(so);qex=0.5*60/(1+1.0)
ok(rc==0 and math.isclose(vz["q"],qex,rel_tol=1e-10) and math.isclose(vz["Ts"],350-qex,rel_tol=1e-10) and math.isclose(vz["Tf"],290+qex,rel_tol=1e-10),"linear analytic")
# h scaling: larger h -> larger q, lower Ts
h2=bt.replace("h 0.5;","h 0.3;");rc,so,_=run(h2);v2=pa(so);ok(rc==0 and v2["q"]<v["q"] and v2["Ts"]>v["Ts"],"h monotonic")
# eps raises flux vs eps0
ok(v["q"]>vz["q"],"radiation raises flux")
# tol tighter increases iterations
t2=bt.replace("tol 1e-10;","tol 1e-13;");rc,so,_=run(t2);vt=pa(so);ok(rc==0 and vt["iters"]>=v["iters"],"tighter tol iters")
# maxIter too low refused
m1=bt.replace("maxIter 200;","maxIter 2;");rc,so,se=run(m1);ok(rc!=0 and se.strip(),"no convergence refused");R+=1
bad=[("nob","foo { h 1; }"),("unknown",bt.replace("h 0.5;","h 0.5; bogus 1;"))]
for k in ("h","eps","Ts0","Tf0","tol","maxIter"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("h zero",bt.replace("h 0.5;","h 0;")),("h neg",bt.replace("h 0.5;","h -1;")),("eps neg",bt.replace("eps 1e-9;","eps -1;")),
 ("tol zero",bt.replace("tol 1e-10;","tol 0;")),("maxIter zero",bt.replace("maxIter 200;","maxIter 0;")),("maxIter frac",bt.replace("maxIter 200;","maxIter 2.5;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"COUPLING checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
