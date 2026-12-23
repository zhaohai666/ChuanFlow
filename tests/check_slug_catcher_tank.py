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
    if t[i] in ("steps","tripSteps"):d[t[i]]=int(t[i+1])
    else:d[t[i]]=float(t[i+1])
   except:pass
 return d
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
def ref(A,H,qIn,qOut,qMax,dt,n,lvl0,sv,sd):
 v=lvl0*A;mx=lvl0;tr=0
 for i in range(n):
  t=i*dt;inn=qIn+(sv/sd if t<sd else 0.0);out=min(qOut,qMax)
  v+=(inn-out)*dt
  if v<0:v=0
  lv=v/A
  if lv>H:lv=H;v=lv*A;tr+=1
  mx=max(mx,lv)
 return lv,v,mx,tr
r=ref(20,3,0.5,0.8,1.2,0.1,100,1.0,10,2)
for k,x in zip(("finalLevel","finalVolume","maxLevel","tripSteps"),r):ok(math.isclose(v[k],x,rel_tol=1e-11,abs_tol=1e-12),f"base {k} {v[k]} vs {x}")
ok(math.isclose(v["finalVolume"],v["finalLevel"]*20,rel_tol=1e-12),"volume-level consistency")
# no slug twin: pure balance
ns=bt.replace("slugVolume 10;","slugVolume 0;");rc,so,_=run(ns);vn=pa(so)
rn=ref(20,3,0.5,0.8,1.2,0.1,100,1.0,0,2)
ok(rc==0 and math.isclose(vn["finalLevel"],rn[0],rel_tol=1e-11),"no slug balance")
# slug raises level
ok(v["maxLevel"]>vn["maxLevel"],"slug raises max level")
# overflow trip when small height
ov=bt.replace("height 3;","height 1.4;");rc,so,_=run(ov);vo=pa(so)
ok(rc==0 and vo["tripSteps"]>0 and vo["maxLevel"]<=1.4+1e-12 and vo["finalLevel"]<=1.4+1e-12,"trip caps at height")
# qOutMax clamps outflow: qOut 2 clamped to 1.2 -> higher final level
qm=bt.replace("qOut 0.8;","qOut 2;");rc,so,_=run(qm)
rq=ref(20,3,0.5,2.0,1.2,0.1,100,1.0,10,2);vq=pa(so)
ok(rc==0 and math.isclose(vq["finalLevel"],rq[0],rel_tol=1e-11),"qOutMax clamp")
# no clamp high qOut empties to 0
qd=bt.replace("qOut 0.8;","qOut 5;").replace("qOutMax 1.2;","qOutMax 100;");rc,so,_=run(qd);vd=pa(so)
ok(rc==0 and abs(vd["finalLevel"])<1e-12 and abs(vd["finalVolume"])<1e-12,"drain to zero nonnegative")
# dt halving + steps doubling same trajectory
dh=bt.replace("dt 0.1;","dt 0.05;").replace("steps 100;","steps 200;");rc,so,_=run(dh);vhd=pa(so)
ok(rc==0 and math.isclose(vhd["finalLevel"],v["finalLevel"],rel_tol=1e-9),"dt halving invariant")
# level0 initial
l3=bt.replace("level0 1.0;","level0 2.0;");rc,so,_=run(l3);ok(rc==0 and pa(so)["maxLevel"]>=2.0,"level0 honored")
# area scaling final volume doubles for same inflows? level halves
a2=bt.replace("area 20;","area 40;");rc,so,_=run(a2);va=pa(so)
ra=ref(40,3,0.5,0.8,1.2,0.1,100,1.0,10,2)
ok(rc==0 and math.isclose(va["finalLevel"],ra[0],rel_tol=1e-11),"area scaling")
# refusals
bad=[("nob","foo { area 1; }"),("unknown",bt.replace("area 20;","area 20; bogus 1;"))]
for key in ("area","height","qIn","qOut","dt","steps"):
 bad.append(("miss "+key,re.sub(key+r"\s+[^;]+;","",bt,count=1)))
bad += [("area zero",bt.replace("area 20;","area 0;")),("height zero",bt.replace("height 3;","height 0;")),
 ("qIn neg",bt.replace("qIn 0.5;","qIn -1;")),("qOut neg",bt.replace("qOut 0.8;","qOut -1;")),
 ("dt zero",bt.replace("dt 0.1;","dt 0;")),("steps zero",bt.replace("steps 100;","steps 0;")),
 ("level0<0",bt.replace("level0 1.0;","level0 -1;")),("level0>H",bt.replace("level0 1.0;","level0 4;")),
 ("slugVol neg",bt.replace("slugVolume 10;","slugVolume -1;")),("slugDur zero",bt.replace("slugDuration 2;","slugDuration 0;")),
 ("qOutMax neg",bt.replace("qOutMax 1.2;","qOutMax -1;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),f"refute {n}");R+=1
print(f"SLUGCATCH checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
