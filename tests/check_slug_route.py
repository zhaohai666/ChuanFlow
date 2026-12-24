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
def parse(o):
 d={};out=[]
 for l in o.splitlines():
  t=l.split()
  if not t or t[0]!="slugRoute:": continue
  if t[1]=="outlet": out.append((int(t[2]),float(t[4]),float(t[6]),float(t[8]),float(t[10]),float(t[12])));continue
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d,out
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v,o=parse(so)
ok(v["branches"]==2 and v["outlets"]==2 and v["totalQL"]==3 and v["totalQG"]==7 and v["totalQ"]==10,"base totals")
ok(math.isclose(v["holdup"],0.3,rel_tol=1e-12) and math.isclose(v["totalFreq"],0.6,rel_tol=1e-12) and math.isclose(v["slugConcentration"],0.06,rel_tol=1e-12),"base mixing")
ok(len(o)==2 and o[0][0]==0 and o[1][0]==1,"outlet ids")
ok(math.isclose(o[0][1],1.2,rel_tol=1e-12) and math.isclose(o[0][2],2.8,rel_tol=1e-12) and math.isclose(o[0][3],4,rel_tol=1e-12) and math.isclose(o[0][4],0.24,rel_tol=1e-12),"outlet0")
ok(math.isclose(o[1][1],1.8,rel_tol=1e-12) and math.isclose(o[1][2],4.2,rel_tol=1e-12) and math.isclose(o[1][3],6,rel_tol=1e-12) and math.isclose(o[1][4],0.36,rel_tol=1e-12),"outlet1")
ok("slugRoute: balance qL 0 qG 0 freq 0" in so,"balance row")
# single branch single outlet identity
idn="slugRoute { qL (2.5); qG (1.5); freq (0.3); split (1); }"
rc,so,_=run(idn);vi,oi=parse(so)
ok(rc==0 and math.isclose(vi["holdup"],0.625,rel_tol=1e-12) and len(oi)==1 and math.isclose(oi[0][3],4,rel_tol=1e-12) and math.isclose(oi[0][4],0.3,rel_tol=1e-12),"identity routing")
# equal split halves every stream and slug rate
eq=bt.replace("split (0.4 0.6);","split (0.5 0.5);");rc,so,_=run(eq);ve,oe=parse(so)
ok(rc==0 and all(math.isclose(x[3],5,rel_tol=1e-12) and math.isclose(x[4],0.3,rel_tol=1e-12) for x in oe),"equal split halves slug rate")
ok(math.isclose(sum(x[4] for x in oe),ve["totalFreq"],rel_tol=1e-12),"slug rate conservation")
# zero frequency stays zero
zf=bt.replace("freq (0.5 0.1);","freq (0 0);");rc,so,_=run(zf);vz,oz=parse(so)
ok(rc==0 and vz["totalFreq"]==0 and all(x[4]==0 for x in oz),"zero freq")
# three outlets
th=bt.replace("split (0.4 0.6);","split (0.2 0.3 0.5);");rc,so,_=run(th);vt,ot=parse(so)
ok(rc==0 and len(ot)==3 and math.isclose(sum(x[3] for x in ot),10,rel_tol=1e-12) and math.isclose(sum(x[4] for x in ot),0.6,rel_tol=1e-12),"three outlets")
# liquid only
lo="slugRoute { qL (3); qG (0); freq (0.2); split (0.5 0.5); }"
rc,so,_=run(lo);vl,ol=parse(so)
ok(rc==0 and math.isclose(vl["holdup"],1,rel_tol=1e-12) and math.isclose(vl["slugConcentration"],0.2/3,rel_tol=1e-12),"liquid only")
# zero-liquid arm
zg="slugRoute { qL (0); qG (5); freq (0.4); split (1); }"
rc,so,_=run(zg);vg,og=parse(so)
ok(rc==0 and vg["holdup"]==0 and all(x[1]==0 for x in og),"gas only")
bad=[("nob","foo { qL (1); qG (1); freq (0.1); split (1); }"),("unknown",bt.replace("split (0.4 0.6);","split (0.4 0.6); bogus 1;")),
 ("missing qL",re.sub(r"qL\s*\([^)]*\);","",bt)),("missing split",re.sub(r"split\s*\([^)]*\);","",bt)),
 ("len mismatch",bt.replace("qG (4 3);","qG (4);")),("neg qL",bt.replace("qL (1 2);","qL (-1 2);")),("neg freq",bt.replace("freq (0.5 0.1);","freq (0.5 -0.1);")),
 ("split sum",bt.replace("split (0.4 0.6);","split (0.4 0.5);")),("split neg",bt.replace("split (0.4 0.6);","split (-0.4 1.4);")),
 ("split empty",bt.replace("split (0.4 0.6);","split ();")),("zero flow",bt.replace("qL (1 2);","qL (0 0);").replace("qG (4 3);","qG (0 0);").replace("freq (0.5 0.1);","freq (0 0);")),
 ("empty branch",bt.replace("qL (1 2);","qL ();").replace("qG (4 3);","qG ();").replace("freq (0.5 0.1);","freq ();"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"SLUGROUTE checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
