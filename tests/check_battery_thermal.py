#!/usr/bin/env python3
import math,os,re,subprocess,sys,tempfile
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
def ref(I,ocv,V,T0,dU,m,cp,hA,Tamb,t):
 qI=I*(ocv-V);qR=-I*T0*dU;qT=qI+qR;mcp=m*cp;a=-I*dU-hA;b=I*(ocv-V)+hA*Tamb
 if abs(a)>1e-12:
  Tinf=-b/a;tau=mcp/abs(a);k=a/mcp;Tf=Tinf+(T0-Tinf)*math.exp(k*t)
 else:
  Tinf=None;tau=-1;Tf=T0+(b/mcp)*t
 return dict(qIrrev=qI,qRev=qR,qTotal=qT,a=a,b=b,mcp=mcp,steadyState=Tinf,tau=tau,finalTemp=Tf,deltaT=Tf-T0)
def eq(d,r,keys,tol=1e-9):
 return all(math.isclose(d[k],r[k],rel_tol=tol,abs_tol=1e-12) for k in keys)
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
r=ref(10,3.7,3.6,298.15,-5e-4,1,1000,.5,298.15,3600)
ok(eq(v,r,["qIrrev"]),"qIrrev");ok(eq(v,r,["qRev"]),"qRev");ok(eq(v,r,["qTotal"]),"qTotal")
ok(eq(v,r,["a"]),"a");ok(eq(v,r,["b"]),"b");ok(eq(v,r,["mcp"]),"mcp")
ok(eq(v,r,["steadyState"]),"steadyState");ok(eq(v,r,["tau"]),"tau");ok(eq(v,r,["finalTemp"]),"finalTemp");ok(eq(v,r,["deltaT"]),"deltaT")
ok(abs(v["energyResidual"])<1e-9,"energy residual base")
ok(298.15<v["finalTemp"]<v["steadyState"],"heating below steady")
ok(math.isclose(v["qTotal"],v["qIrrev"]+v["qRev"],rel_tol=1e-11),"q sum identity")
ok(math.isclose(v["steadyState"],-(1+0.5*298.15)/(-0.495),rel_tol=1e-9),"steady boundary formula")
ok(math.isclose(v["tau"],1000/0.495,rel_tol=1e-9),"tau formula")
ok(math.isclose(v["deltaT"],v["finalTemp"]-298.15,rel_tol=1e-8),"deltaT identity")
# time 0
q=base.replace("time 3600;","time 0;");rc,so,_=run(q);v0=pa(so)
ok(rc==0 and math.isclose(v0["finalTemp"],298.15,rel_tol=1e-14) and abs(v0["energyResidual"])<1e-12,"time zero")
# zero current and hot initial -> cools to ambient
q=base.replace("current 10;","current 0;").replace("temp 298.15;","temp 320;");rc,so,_=run(q);vc=pa(so);rcf=ref(0,3.7,3.6,320,-5e-4,1,1000,.5,298.15,3600)
ok(rc==0 and eq(vc,rcf,["qIrrev","qRev","qTotal","finalTemp","tau"]),"free cooling ref")
ok(vc["finalTemp"]<320 and vc["finalTemp"]>298.15 and abs(vc["energyResidual"])<1e-9,"cooling bracket")
# adiabatic zero entropic: singular steady, linear rise
q=base.replace("hA 0.5;","hA 0;").replace("dOcvDT -5e-4;","dOcvDT 0;");rc,so,_=run(q);va=pa(so)
ok(rc==0 and "steadyState none" in so and abs(va["tau"]+1)<1e-12,"singular steady none "+so)
ok(math.isclose(va["finalTemp"],298.15+1.0/1000*3600,rel_tol=1e-12) and abs(va["energyResidual"])<1e-9,"adiabatic linear")
# adiabatic with entropic feedback exponential growth
q=base.replace("hA 0.5;","hA 0;");rc,so,_=run(q);vb=pa(so);rb=ref(10,3.7,3.6,298.15,-5e-4,1,1000,0,298.15,3600)
ok(rc==0 and eq(vb,rb,["finalTemp","steadyState","tau"]),"adiabatic entropic ref")
ok(vb["finalTemp"]>va["finalTemp"],"entropic adds heat")
# charging with V>ocv: irreversible positive, entropic sign flip
q=base.replace("current 10;","current -10;").replace("voltage 3.6;","voltage 3.8;");rc,so,_=run(q);vch=pa(so)
rch=ref(-10,3.7,3.8,298.15,-5e-4,1,1000,.5,298.15,3600)
ok(rc==0 and eq(vch,rch,["qIrrev","qRev","qTotal","a","b","finalTemp"]),"charge ref")
ok(vch["qRev"]<0 and vch["qIrrev"]>0,"charge signs")
# dOcvDT positive -> reversible cooling
q=base.replace("dOcvDT -5e-4;","dOcvDT 5e-4;");rc,so,_=run(q);vdu=pa(so)
ok(rc==0 and vdu["qRev"]<0 and math.isclose(vdu["qRev"],-10*298.15*5e-4,rel_tol=1e-9),"positive entropy coeff")
ok(math.isclose(vdu["qTotal"],vdu["qIrrev"]+vdu["qRev"],rel_tol=1e-11),"positive total")
# dOcvDT zero -> qRev zero
q=base.replace("dOcvDT -5e-4;","dOcvDT 0;");rc,so,_=run(q);vz=pa(so)
ok(rc==0 and vz["qRev"]==0 and math.isclose(vz["qTotal"],vz["qIrrev"],rel_tol=1e-11),"zero entropy")
# mass doubles: tau doubles, deltaT smaller
q=base.replace("mass 1.0;","mass 2.0;");rc,so,_=run(q);vm=pa(so)
ok(rc==0 and math.isclose(vm["tau"],2*v["tau"],rel_tol=1e-9) and vm["deltaT"]<v["deltaT"],"mass scaling")
# hA doubles: tau halves, deltaT smaller
q=base.replace("hA 0.5;","hA 1.0;");rc,so,_=run(q);vh=pa(so)
ok(rc==0 and math.isclose(vh["tau"],1000/0.995,rel_tol=1e-9) and vh["deltaT"]<v["deltaT"],"hA scaling")
# time longer approaches steady
q=base.replace("time 3600;","time 7200;");rc,so,_=run(q);vt=pa(so)
ok(rc==0 and vt["deltaT"]>v["deltaT"] and vt["finalTemp"]<vt["steadyState"],"longer time")
ok(abs(v["steadyState"]-v["finalTemp"])>abs(vt["steadyState"]-vt["finalTemp"]),"closer to steady")
# lower ambient lowers final
q=base.replace("ambient 298.15;","ambient 290;");rc,so,_=run(q);vamb=pa(so)
ok(rc==0 and vamb["steadyState"]<v["steadyState"] and vamb["finalTemp"]<v["finalTemp"],"ambient effect")
# ambient = initial and zero current: stays put
q=base.replace("current 10;","current 0;").replace("temp 298.15;","temp 298.15;").replace("ambient 298.15;","ambient 298.15;")
rc,so,_=run(q);vhold=pa(so)
ok(rc==0 and math.isclose(vhold["finalTemp"],298.15,rel_tol=1e-14) and abs(vhold["energyResidual"])<1e-12,"equilibrium hold")
# independent RK4 for base ODE
T=298.15;n=4000;dt=3600/n
def f(T):return (-0.495*T+150.075)/1000
for _ in range(n):
 k1=f(T);k2=f(T+0.5*dt*k1);k3=f(T+0.5*dt*k2);k4=f(T+dt*k3);T+=dt*(k1+2*k2+2*k3+k4)/6
ok(math.isclose(v["finalTemp"],T,rel_tol=1e-9),"independent RK4")
# cross-arm RK4 singular case
T=298.15;dt=3600/1000;gam=1.0/1000
for _ in range(1000): T+=dt*gam
ok(math.isclose(va["finalTemp"],T,rel_tol=1e-12),"singular independent")
bad=[("nob","foo { current 1; }"),("unknown key",base.replace("time 3600;","time 3600; bogus 1;")),
 ("missing current",re.sub(r"current\s+[^;]+;","",base)),("missing temp",re.sub(r"temp\s+[^;]+;","",base)),
 ("missing mass",re.sub(r"mass\s+[^;]+;","",base)),("missing cp",re.sub(r"cp\s+[^;]+;","",base)),
 ("missing hA",re.sub(r"hA\s+[^;]+;","",base)),("missing ambient",re.sub(r"ambient\s+[^;]+;","",base)),
 ("missing time",re.sub(r"time\s+[^;]+;","",base)),
 ("mass zero",base.replace("mass 1.0;","mass 0;")),("cp neg",base.replace("cp 1000;","cp -1;")),
 ("temp zero",base.replace("temp 298.15;","temp 0;")),("ambient zero",base.replace("ambient 298.15;","ambient 0;")),
 ("hA neg",base.replace("hA 0.5;","hA -1;")),("time neg",base.replace("time 3600;","time -1;")),
 ("nan dU",base.replace("dOcvDT -5e-4;","dOcvDT nan;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"BATTTHERM checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)