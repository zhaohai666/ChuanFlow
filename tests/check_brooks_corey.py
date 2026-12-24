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
Se=(0.5-0.2)/0.6
for kk,x in (("Se",Se),("krw",0.25*Se**2),("kro",0.8*(1-Se)**2),("Pc",2.0*Se**-2)):
 ok(math.isclose(v[kk],x,rel_tol=1e-11),f"base {kk}")
# swirr limit: krw=0, kro=kroMax
z=bt.replace("sw 0.5;","sw 0.2;");rc,so,_=run(z);ok(rc==0 and pa(so)["krw"]==0 and math.isclose(pa(so)["kro"],0.8,rel_tol=1e-12),"swirr limit")
# sor limit: kro=0, krw=krwMax
u=bt.replace("sw 0.5;","sw 0.8;");rc,so,_=run(u);ok(rc==0 and pa(so)["kro"]==0 and math.isclose(pa(so)["krw"],0.25,rel_tol=1e-12),"sor limit")
# monotonic sw: krw↑, kro↓, Pc↓
z2=bt.replace("sw 0.5;","sw 0.6;");rc,so,_=run(z2);v2=pa(so)
ok(rc==0 and v2["krw"]>v["krw"] and v2["kro"]<v["kro"] and v2["Pc"]<v["Pc"],"monotonic sw")
# exponents: nw 3 changes krw only
n3=bt.replace("nw 2;","nw 3;");rc,so,_=run(n3);ok(rc==0 and math.isclose(pa(so)["krw"],0.25*Se**3,rel_tol=1e-11),"nw 3")
bad=[("nob","foo { sw 0.5; }"),("unknown",bt.replace("sw 0.5;","sw 0.5; bogus 1;"))]
for k in ("sw","swirr","sor","krwMax","kroMax","nw","no","pe","lambda"): bad.append(("miss "+k,re.sub(k+r"\s+[^;]+;","",bt,count=1)))
bad += [("sw<swirr",bt.replace("sw 0.5;","sw 0.1;")),("sw>1-sor",bt.replace("sw 0.5;","sw 0.9;")),("swirr+sor>=1",bt.replace("swirr 0.2;","swirr 0.9;")),
 ("krwMax zero",bt.replace("krwMax 0.25;","krwMax 0;")),("kroMax zero",bt.replace("kroMax 0.8;","kroMax 0;")),("nw zero",bt.replace("nw 2;","nw 0;")),
 ("no neg",bt.replace("no 2;","no -1;")),("pe zero",bt.replace("pe 2.0;","pe 0;")),("lambda zero",bt.replace("lambda 0.5;","lambda 0;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"RELPerm checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
