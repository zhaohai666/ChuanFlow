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
  if len(t)>2 and t[0]=="flash:" and t[1]=="comp":
   i=int(t[2])
   for j in range(3,len(t)-1,2):
    try:d[f"{t[j]}{i}"]=float(t[j+1])
    except:pass
  else:
   for i in range(1,len(t)-1,2):
    try:d[t[i]]=float(t[i+1])
    except:pass
 return d
def rr(z,K,b):
 return sum(zi*(ki-1)/(1+b*(ki-1)) for zi,ki in zip(z,K))
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so)
z=[0.5,0.3,0.2];K=[4.0,1.0,0.25]
ok(abs(rr(z,K,v["beta"]))<1e-9 and abs(v["sumX"]-1)<1e-9 and abs(v["sumY"]-1)<1e-9,"RR residual and sums")
ok(0<v["beta"]<1,"two-phase beta")
for i in range(3):ok(math.isclose(v[f"x{i}"],z[i]/(1+v["beta"]*(K[i]-1)),rel_tol=1e-10),"x"+str(i))
ok(v["x0"]+v["x1"]+v["x2"]==1 or abs(v["x0"]+v["x1"]+v["x2"]-1)<1e-12,"x sum")
# all liquid: K all < 1 -> beta=0, x=z
zl=bt.replace("K ( 4.0 1.0 0.25 );","K ( 0.5 0.4 0.2 );");rc,so,_=run(zl);vl=pa(so)
ok(rc==0 and vl["beta"]==0 and math.isclose(vl["x0"],0.5,rel_tol=1e-12) and math.isclose(vl["sumY"],sum(zi*ki for zi,ki in zip(z,[0.5,0.4,0.2])),rel_tol=1e-10),"all liquid")
# all vapor: K all > 1 -> beta=1, y=z
zv=bt.replace("K ( 4.0 1.0 0.25 );","K ( 2.0 3.0 4.0 );");rc,so,_=run(zv);vv=pa(so)
ok(rc==0 and vv["beta"]==1 and math.isclose(vv["y0"],0.5,rel_tol=1e-12) and math.isclose(vv["sumY"],1.0,rel_tol=1e-12),"all vapor")
# K=1 always: singular beta=0 all liquid with x=y=z
zk=bt.replace("K ( 4.0 1.0 0.25 );","K ( 1.0 1.0 1.0 );");rc,so,_=run(zk);vk=pa(so)
ok(rc==0 and math.isclose(vk["x0"],0.5,rel_tol=1e-12) and math.isclose(vk["y2"],0.2,rel_tol=1e-12),"K=1")
# binary analytic: z=(0.5,0.5), K=(3,1/3) -> beta=0.5 symmetric x=y=0.5
zb="flash\n{\n z ( 0.5 0.5 );\n K ( 3.0 0.3333333333333333 );\n}\n";rc,so,_=run(zb);vb=pa(so)
ok(rc==0 and math.isclose(vb["beta"],0.5,rel_tol=1e-10) and math.isclose(vb["x0"],0.25,rel_tol=1e-9) and math.isclose(vb["y0"],0.75,rel_tol=1e-9),"binary analytic")
bad=[("nob","foo { z (1); }"),("unknown",bt.replace("z ( 0.5 0.3 0.2 );","z ( 0.5 0.3 0.2 ); bogus 1;")),
 ("miss z",re.sub(r"z\s*\([^)]*\);","",bt,count=1)),("miss K",re.sub(r"K\s*\([^)]*\);","",bt,count=1)),
 ("length mismatch",bt.replace("K ( 4.0 1.0 0.25 );","K ( 4.0 1.0 );")),("z sum!=1",bt.replace("z ( 0.5 0.3 0.2 );","z ( 0.6 0.3 0.2 );")),
 ("z zero",bt.replace("z ( 0.5 0.3 0.2 );","z ( 0.5 0.5 0.0 );")),("z neg",bt.replace("z ( 0.5 0.3 0.2 );","z ( 0.6 0.5 -0.1 );")),
 ("K zero",bt.replace("K ( 4.0 1.0 0.25 );","K ( 4.0 0.0 0.25 );")),("K neg",bt.replace("K ( 4.0 1.0 0.25 );","K ( 4.0 -1.0 0.25 );"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"FLASH checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
