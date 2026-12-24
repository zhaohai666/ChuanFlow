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
def ref(kf,wf,k,xf,re,rw):
 Fcd=kf*wf/(k*xf); rWe=0.5*xf; pr=math.log(re/rw)/math.log(re/rWe)
 return Fcd,rWe,pr
for kk,x in zip(("Fcd","rWe","piRatio"),ref(1e-13,0.005,1e-16,50,200,0.1)):
 ok(math.isclose(v[kk],x,rel_tol=1e-11),f"base {kk}")
# kf doubles -> Fcd x2, piRatio unchanged (Prats infinite-conductivity radius)
q=bt.replace("kf 1e-13;","kf 2e-13;");rc,so,_=run(q);vq=pa(so)
ok(rc==0 and math.isclose(vq["Fcd"],2*v["Fcd"],rel_tol=1e-11) and math.isclose(vq["piRatio"],v["piRatio"],rel_tol=1e-12),"kf scaling")
# wf doubles -> Fcd x2
q=bt.replace("wf 0.005;","wf 0.01;");rc,so,_=run(q);vw=pa(so);ok(rc==0 and math.isclose(vw["Fcd"],2*v["Fcd"],rel_tol=1e-11) and math.isclose(vw["piRatio"],v["piRatio"],rel_tol=1e-12),"wf scaling")
# k doubles -> Fcd /2
q=bt.replace("k 1e-16;","k 2e-16;");rc,so,_=run(q);vk=pa(so);ok(rc==0 and math.isclose(vk["Fcd"],0.5*v["Fcd"],rel_tol=1e-11),"k scaling")
# xf doubles -> Fcd/2, rWe x2, piRatio changes
q=bt.replace("xf 50;","xf 100;");rc,so,_=run(q);vx=pa(so);rx=ref(1e-13,0.005,1e-16,100,200,0.1)
ok(rc==0 and math.isclose(vx["Fcd"],0.5*v["Fcd"],rel_tol=1e-11) and math.isclose(vx["rWe"],50,rel_tol=1e-11) and math.isclose(vx["piRatio"],rx[2],rel_tol=1e-11),"xf scaling")
ok(vx["piRatio"]>v["piRatio"],"longer fracture larger PI ratio")
# smaller rw raises PI ratio
q=bt.replace("rw 0.1;","rw 0.05;");rc,so,_=run(q);vr=pa(so);ok(rc==0 and vr["piRatio"]>v["piRatio"] and math.isclose(vr["Fcd"],v["Fcd"],rel_tol=1e-12),"rw effect")
# re larger raises PI ratio
q=bt.replace("re 200;","re 400;");rc,so,_=run(q);vre=pa(so);ok(rc==0 and vre["piRatio"]<v["piRatio"] and vre["piRatio"]>1,"re effect approaches unity")
bad=[("nob","foo { kf 1; }"),("unknown",bt.replace("wf 0.005;","wf 0.005; bogus 1;"))]
for k in ("kf","wf","k","xf","re","rw"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("kf zero",bt.replace("kf 1e-13;","kf 0;")),("wf neg",bt.replace("wf 0.005;","wf -0.005;")),("k zero",bt.replace("k 1e-16;","k 0;")),
 ("xf zero",bt.replace("xf 50;","xf 0;")),("re zero",bt.replace("re 200;","re 0;")),("rw zero",bt.replace("rw 0.1;","rw 0;")),
 ("rWe over re",bt.replace("xf 50;","xf 400;")),("rw over re",bt.replace("rw 0.1;","rw 300;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"FRACCOND checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
