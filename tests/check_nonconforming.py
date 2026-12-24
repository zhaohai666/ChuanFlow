#!/usr/bin/env python3
import os,re,subprocess,sys,tempfile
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
 d={};c2f={};f2c={}
 for l in o.splitlines():
  t=l.split()
  if ": c2f " in l and len(t)==4 and t[2] not in ("sums",):
   try:c2f[int(t[2])]=float(t[3])
   except:pass
  elif ": f2c " in l and len(t)==4 and t[2] not in ("sums",):
   try:f2c[int(t[2])]=float(t[3])
   except:pass
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d,c2f,f2c
base=open(B).read()
rc,so,se=run(base);ok(rc==0,"base rc "+se);v,c2,f2=parse(so)
def mk(coarse,fine):
 cs=" ".join(str(x) for x in coarse);fs=" ".join(str(x) for x in fine)
 return f"nonConforming {{\n coarseCount {len(coarse)};\n coarse ({cs});\n fine ({fs});\n}}\n"
def close(a,b):return abs(a-b)<1e-11*max(1,abs(a),abs(b))
# base sums: c2f sums line then f2c sums line overwrite residual in dict; parse lines directly
lines=so.splitlines()
ok(any("c2f sums" in l and "residual 0" in l for l in lines),"c2f residual zero")
ok(any("f2c sums" in l and "residual 0" in l for l in lines),"f2c residual zero")
ok(any("c2f sums 6 6" in l for l in lines),"c2f sums 6")
ok(any("f2c sums 6 6" in l for l in lines),"f2c sums 6")
ok([c2[k] for k in range(6)]==[1,1,2,2,3,3],"c2f values")
ok([f2[j] for j in range(3)]==[1,2,3],"f2c values")
ok(close(v["mismatch"],0),"base mismatch zero")
ok(v["coarseCount"]==3 and v["fineCount"]==6,"counts")
# constant
q=mk([2,2,2],[2]*6);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and all(c2[k]==2 for k in range(6)) and all(f2[j]==2 for j in range(3)) and close(v["mismatch"],0),"constant preserve")
# linear exactness on f2c
a,b=2.0,3.0;co=[a+b*(j+0.5) for j in range(3)];fi=[a+b*(0.25+0.5*k) for k in range(6)]
q=mk(co,fi);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and all(abs(f2[j]-co[j])<1e-10 for j in range(3)) and close(v["mismatch"],0),"linear exact f2c")
ok(rc==0 and all(c2[k]==co[k//2] for k in range(6)),"linear c2f per parent")
# scaling x2
q=mk([2*x for x in (1,2,3)],[2*x for x in (0.5,1.5,2.5,1.5,4,2)]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and any("c2f sums 12 12 residual 0" in l for l in so.splitlines()),"scale sums")
ok(rc==0 and [c2[k] for k in range(6)]==[2,2,4,4,6,6] and [f2[j] for j in range(3)]==[2,4,6],"scale values")
# sign reversal
q=mk([-x for x in (1,2,3)],[-x for x in (0.5,1.5,2.5,1.5,4,2)]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and any("c2f sums -6 -6 residual 0" in l for l in so.splitlines()),"sign sums")
ok(rc==0 and [f2[j] for j in range(3)]==[-1,-2,-3],"sign values")
# single patch
q=mk([4],[3,5]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and c2[0]==4 and c2[1]==4 and f2[0]==4 and close(v["mismatch"],0),"single patch")
# two patches
q=mk([2,6],[1,3,5,7]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and f2[0]==2 and f2[1]==6 and close(v["mismatch"],0),"two patches")
# inconsistent interface: f2c averages 2,3,4 vs coarse 1,2,3
q=mk([1,2,3],[1,3,4,2,5,3]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and close(v["mismatch"],3) and any("residual 0" in l for l in so.splitlines() if "f2c sums" in l),"mismatch nonzero conservative")
ok(rc==0 and [f2[j] for j in range(3)]==[2,3,4],"inconsistent avg")
# negative
q=mk([-1,2],[-2,0,1,3]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and close(v["mismatch"],0) and [f2[0],f2[1]]==[-1,2],"negative allowed")
ok(rc==0 and any("c2f sums 1 1 residual 0" in l for l in so.splitlines()),"negative sums")
# zeros
q=mk([0,0],[0,0,0,0]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and all(c2[k]==0 for k in range(4)) and close(v["mismatch"],0),"zeros")
# large magnitude
q=mk([1e6,2e6],[5e5,1.5e6,1e6,3e6]);rc,so,_=run(q);v,c2,f2=parse(so)
ok(rc==0 and close(v["mismatch"],0) and close(f2[1],2e6),"large magnitude")
# independent expectation for base
rb,sb,_=run(base);_,cb,fb=parse(sb);ok(len(cb)==6 and len(fb)==3,"base array lengths")
bad=[("nob","foo { coarseCount 1; }"),
 ("unknown key",base.replace("coarseCount 3;","coarseCount 3; bogus 1;")),
 ("missing coarseCount",re.sub(r"coarseCount\s+[^;]+;","",base)),
 ("missing coarse",re.sub(r"coarse\s*\([^)]*\);","",base)),
 ("missing fine",re.sub(r"fine\s*\([^)]*\);","",base)),
 ("zero count",base.replace("coarseCount 3;","coarseCount 0;")),
 ("fractional count",base.replace("coarseCount 3;","coarseCount 2.5;")),
 ("neg count",base.replace("coarseCount 3;","coarseCount -1;")),
 ("coarse len",base.replace("coarse (1 2 3);","coarse (1 2);")),
 ("fine odd",base.replace("fine (0.5 1.5 2.5 1.5 4 2);","fine (0.5 1.5 2.5 1.5 4);")),
 ("fine short",base.replace("fine (0.5 1.5 2.5 1.5 4 2);","fine (0.5 1.5 2.5 1.5);")),
 ("nonfinite",base.replace("coarse (1 2 3);","coarse (1 nan 3);"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"NONCONF checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)