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
 d={};ranks=[]
 for l in o.splitlines():
  t=l.split()
  if not t or t[0]!="loadBalance:": continue
  if t[1]=="rank": ranks.append((int(t[2]),int(t[4]),int(t[6]),float(t[8]))); continue
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d,ranks
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v,rk=parse(so)
w=[1,2,3,4,5,6,7,8]
ok(v["parts"]==4 and v["cells"]==8 and math.isclose(v["totalLoad"],36,rel_tol=1e-12),"base totals")
ok(math.isclose(v["avgLoad"],9,rel_tol=1e-12) and math.isclose(v["imbalance"],13/9,rel_tol=1e-10) and v["maxLoad"]==13 and v["minLoad"]==6,"base imbalance")
ok(len(rk)==4 and [x[0] for x in rk]==[0,1,2,3],"rank ids")
ok(rk[0][1]==0 and rk[-1][2]==8 and all(rk[i][2]==rk[i+1][1] for i in range(3)),"contiguous coverage")
ok(all(math.isclose(x[3],sum(w[x[1]:x[2]]),rel_tol=1e-12) for x in rk),"rank load sums")
ok(math.isclose(sum(x[3] for x in rk),36,rel_tol=1e-12),"load conservation")
# parts=1
rc,so,_=run(bt.replace("parts 4;","parts 1;"));v1,r1=parse(so)
ok(rc==0 and len(r1)==1 and math.isclose(v1["imbalance"],1,rel_tol=1e-12) and math.isclose(v1["maxLoad"],36,rel_tol=1e-12),"single rank")
# parts=8 one cell each
rc,so,_=run(bt.replace("parts 4;","parts 8;"));v8,r8=parse(so)
ok(rc==0 and len(r8)==8 and all(math.isclose(x[3],w[x[0]],rel_tol=1e-12) for x in r8) and math.isclose(v8["imbalance"],8/4.5,rel_tol=1e-10),"eight ranks")
# equal weights balanced
eq=bt.replace("weights (1 2 3 4 5 6 7 8);","weights (1 1 1 1 1 1 1 1);")
rc,so,_=run(eq);ve,re_=parse(so)
ok(rc==0 and math.isclose(ve["imbalance"],1,rel_tol=1e-12) and all(math.isclose(x[3],2,rel_tol=1e-12) for x in re_),"equal weights")
# parts=3 conservation and coverage
rc,so,_=run(bt.replace("parts 4;","parts 3;"));v3,r3=parse(so)
ok(rc==0 and len(r3)==3 and r3[0][1]==0 and r3[-1][2]==8 and math.isclose(sum(x[3] for x in r3),36,rel_tol=1e-12),"3-rank partition")
bad=[("nob","foo { parts 1; weights (1); }"),("unknown",bt.replace("parts 4;","parts 4; bogus 1;")),("missing parts","loadBalance { weights (1 2); }"),("missing weights","loadBalance { parts 2; }"),
 ("zero parts",bt.replace("parts 4;","parts 0;")),("frac parts",bt.replace("parts 4;","parts 1.5;")),("too many parts",bt.replace("parts 4;","parts 9;")),
 ("neg weight",bt.replace("weights (1 2 3 4 5 6 7 8);","weights (1 -2 3 4 5 6 7 8);")),("zero weight",bt.replace("weights (1 2 3 4 5 6 7 8);","weights (1 0 3 4 5 6 7 8);")),
 ("empty weights",bt.replace("weights (1 2 3 4 5 6 7 8);","weights ();"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"LOADBAL checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
