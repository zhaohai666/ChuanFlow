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
def pl(toks):
 d={}
 for i in range(0,len(toks)-1,2):
  try:d[toks[i]]=float(toks[i+1])
  except:pass
 return d
def parse(o):
 main={};rep={}
 for l in o.splitlines():
  t=l.split()
  if not t or t[0]!="meshQuality:": continue
  if len(t)>1 and t[1]=="repaired": rep=pl(t[2:])
  else: main=pl(t[1:])
 return main,rep
def dist(a,b): return math.hypot(a[0]-b[0],a[1]-b[1])
def tri_metrics(pts,t):
 A,B_,C=[pts[i] for i in t]
 a,b,c=dist(B_,C),dist(C,A),dist(A,B_)
 s=0.5*(a+b+c); ar=abs((B_[0]-A[0])*(C[1]-A[1])-(B_[1]-A[1])*(C[0]-A[0]))/2
 vals=[]
 for o,x,y in ((a,b,c),(b,c,a),(c,a,b)):
  cs=(x*x+y*y-o*o)/(2*x*y); cs=max(-1.0,min(1.0,cs)); vals.append(math.degrees(math.acos(cs)))
 return ar,min(vals),(a*b*c*s)/(4*ar*ar)
def stats(pts,tris):
 ars=[tri_metrics(pts,t) for t in tris]
 return min(x[0] for x in ars),min(x[1] for x in ars),max(x[2] for x in ars),sum(x[0] for x in ars)
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");m,r=parse(so)
ok(m["nodes"]==4 and m["triangles"]==2 and math.isclose(m["minArea"],0.5,rel_tol=1e-11),"base counts")
ok(math.isclose(m["minAngleDeg"],45,rel_tol=1e-10) and math.isclose(m["maxRadiusRatio"],2.41421356237,rel_tol=1e-10),"base square quality")
ok(math.isclose(m["totalArea"],1,rel_tol=1e-12) and r["flips"]==0 and abs(r["areaError"])<1e-12,"base area/flip")
ok(math.isclose(r["minAngleDeg"],m["minAngleDeg"],rel_tol=1e-12),"base unchanged")
# flip-improving convex quad
fl=bt.replace("nodes (0 0 1 0 1 1 0 1);","nodes (0 0 1 1 3 2.5 0.2 -1.7);")
rc,so,_=run(fl);ok(rc==0,"flip rc");mf,rf=parse(so)
pts=[(0,0),(1,1),(3,2.5),(0.2,-1.7)]; tr0=[(0,1,2),(0,2,3)]; tr1=[(1,2,3),(1,3,0)]
am0,mn0,rr0,tot0=stats(pts,tr0); am1,mn1,rr1,tot1=stats(pts,tr1)
ok(rf["flips"]==1 and rf["passes"]==1,"flip count")
ok(math.isclose(mf["minAngleDeg"],mn0,rel_tol=1e-9) and math.isclose(rf["minAngleDeg"],mn1,rel_tol=1e-9),"flip min angle")
ok(rf["minAngleDeg"]>mf["minAngleDeg"] and math.isclose(mf["maxRadiusRatio"],rr0,rel_tol=1e-8) and math.isclose(rf["maxRadiusRatio"],rr1,rel_tol=1e-8),"flip improves quality")
ok(math.isclose(mf["totalArea"],tot0,rel_tol=1e-11) and math.isclose(rf["totalArea"],tot0,rel_tol=1e-11) and abs(rf["areaError"])<1e-12,"flip area conserved")
# three triangles: add vertex and second quad; sum area and min angle independent
tri3="meshQuality { nodes (0 0 2 0 2 2 0 2 1 1); triangles (0 1 4 1 2 4 2 3 4); }"
rc,so,_=run(tri3);mt,rt=parse(so);ok(rc==0 and mt["nodes"]==5 and mt["triangles"]==3 and math.isclose(mt["totalArea"],3.0,rel_tol=1e-11),"3-triangle fan")
# already good mesh has zero flips
rc,so,_=run("meshQuality { nodes (0 0 2 0 1 1.8); triangles (0 1 2); }");mg,rg=parse(so)
ok(rc==0 and rg["flips"]==0 and rg["passes"]==0 and mg["triangles"]==1,"single good triangle")
bad=[("nob","foo { nodes (0 0 1 0 0 1); triangles (0 1 2); }"),("unknown",bt.replace("triangles (0 1 2 0 2 3);","triangles (0 1 2 0 2 3); bogus 1;")),
 ("missing nodes","meshQuality { triangles (0 1 2); }"),("missing tris","meshQuality { nodes (0 0 1 0 0 1); }"),
 ("odd nodes","meshQuality { nodes (0 0 1 0 0); triangles (0 1 2); }"),("too few nodes","meshQuality { nodes (0 0 1 0); triangles (0 1 1); }"),
 ("bad tri len","meshQuality { nodes (0 0 1 0 0 1 1 1); triangles (0 1 2 0); }"),
 ("repeat vertex","meshQuality { nodes (0 0 1 0 0 1); triangles (0 1 1); }"),
 ("out of range","meshQuality { nodes (0 0 1 0 0 1); triangles (0 1 9); }"),
 ("degenerate","meshQuality { nodes (0 0 1 0 2 0); triangles (0 1 2); }")]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"MESHQUAL checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
