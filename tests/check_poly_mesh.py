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
 d={};t=o.split();i=1
 while i<len(t):
  if t[i]=="centroid" and i+3<len(t):
   d["centroid_x"],d["centroid_y"],d["centroid_z"]=float(t[i+1]),float(t[i+2]),float(t[i+3]);i+=4
  else:
   try:d[t[i]]=float(t[i+1]);i+=2
   except:i+=1
 return d
CUBE_V=[0,0,0,1,0,0,1,1,0,0,1,0,0,0,1,1,0,1,1,1,1,0,1,1]
CUBE_T=[0,2,1,0,3,2,4,5,6,4,6,7,0,1,5,0,5,4,3,7,6,3,6,2,0,4,7,0,7,3,1,2,6,1,6,5]
def deck(v,t):return "polyMesh\n{\n    vertices ( "+" ".join(f"{x:g}" for x in v)+" );\n    triangles ( "+" ".join(str(int(x)) for x in t)+" );\n}\n"
def ref(v,t):
 V=[(v[3*i],v[3*i+1],v[3*i+2]) for i in range(len(v)//3)]
 vol=0.0;cx=cy=cz=0.0;area=0.0
 for k in range(len(t)//3):
  a,b,c=V[t[3*k]],V[t[3*k+1]],V[t[3*k+2]]
  bx,by,bz=b[0]-a[0],b[1]-a[1],b[2]-a[2];cxv,cyv,czv=c[0]-a[0],c[1]-a[1],c[2]-a[2]
  nx,ny,nz=by*czv-bz*cyv,bz*cxv-bx*czv,bx*cyv-by*cxv
  area+=0.5*math.sqrt(nx*nx+ny*ny+nz*nz)
  det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
  vol+=det/6.0;cx+=(a[0]+b[0]+c[0])*det;cy+=(a[1]+b[1]+c[1])*det;cz+=(a[2]+b[2]+c[2])*det
 return dict(volume=vol,centroid_x=cx/(24*vol),centroid_y=cy/(24*vol),centroid_z=cz/(24*vol),area=area)
def xform(v,s=1.0,dx=0.0,dy=0.0,dz=0.0):return [c*s+o for c,o in zip(v,[dx,dy,dz]*(len(v)//3))]
def parses(o):return dict(zip(o.split()[1::2],[float(x) for x in o.split()[2::2]]))
base=deck(CUBE_V,CUBE_T);rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
for k in ["volume","centroid_x","centroid_y","centroid_z","area","triangles","vertices","closed"]:
 ok(math.isclose(v[k],{"volume":1,"centroid_x":.5,"centroid_y":.5,"centroid_z":.5,"area":6,"triangles":12,"vertices":8,"closed":1}[k],rel_tol=1e-11,abs_tol=1e-12),"base "+k)
ok(v["volume"]>0 and v["area"]>0 and v["closed"]==1,"base signs")
# tetrahedron 1/6, centroid (1/4,1/4,1/4)
tv=[0,0,0,1,0,0,0,1,0,0,0,1];tt=[0,2,1,0,1,3,0,3,2,1,2,3]
rc,so,_=run(deck(tv,tt));vt=pa(so);rt=ref(tv,tt)
ok(rc==0 and math.isclose(vt["volume"],1/6,rel_tol=1e-11,abs_tol=1e-14),"tetra volume")
ok(math.isclose(vt["centroid_x"],.25,rel_tol=1e-11) and math.isclose(vt["centroid_y"],.25,rel_tol=1e-11) and math.isclose(vt["centroid_z"],.25,rel_tol=1e-11),"tetra centroid")
ok(math.isclose(vt["area"],rt["area"],rel_tol=1e-11),"tetra area")
ok(math.isclose(vt["area"],1.5+math.sqrt(3)/2,rel_tol=1e-11),"tetra area anchor")
# translated cube
cv=xform(CUBE_V,1,2,-3,5);rc,so,_=run(deck(cv,CUBE_T));vtr=pa(so)
ok(rc==0 and math.isclose(vtr["volume"],1,rel_tol=1e-11) and math.isclose(vtr["area"],6,rel_tol=1e-11),"translate volume/area")
ok(math.isclose(vtr["centroid_x"],2.5,rel_tol=1e-11) and math.isclose(vtr["centroid_y"],-2.5,rel_tol=1e-11) and math.isclose(vtr["centroid_z"],5.5,rel_tol=1e-11),"translate centroid")
# scaled cube x2
sv=xform(CUBE_V,2);rc,so,_=run(deck(sv,CUBE_T));vs=pa(so)
ok(rc==0 and math.isclose(vs["volume"],8,rel_tol=1e-11) and math.isclose(vs["area"],24,rel_tol=1e-11),"scale volume/area")
ok(all(math.isclose(vs[k],1.0,rel_tol=1e-11) for k in ["centroid_x","centroid_y","centroid_z"]),"scale centroid")
# rectangular box 2x3x4
bv=xform(CUBE_V,1)*1;bv=[c*m for c,m in zip(CUBE_V,[2,3,4]*8)]
rc,so,_=run(deck(bv,CUBE_T));vb=pa(so);rb=ref(bv,CUBE_T)
ok(rc==0 and math.isclose(vb["volume"],24,rel_tol=1e-11),"box volume")
ok(math.isclose(vb["centroid_x"],1,rel_tol=1e-11) and math.isclose(vb["centroid_y"],1.5,rel_tol=1e-11) and math.isclose(vb["centroid_z"],2,rel_tol=1e-11),"box centroid")
ok(math.isclose(vb["area"],52,rel_tol=1e-11),"box area")
ok(all(math.isclose(vb[k],rb[k],rel_tol=1e-10,abs_tol=1e-12) for k in rb),"box ref")
# general tetra
gv=[1,1,1,2,1,1,1,3,1,1,1,5];rc,so,_=run(deck(gv,tt));vg=pa(so);rg=ref(gv,tt)
ok(rc==0 and math.isclose(vg["volume"],4/3,rel_tol=1e-11),"general tetra volume")
ok(math.isclose(vg["centroid_x"],1.25,rel_tol=1e-11) and math.isclose(vg["centroid_y"],1.5,rel_tol=1e-11) and math.isclose(vg["centroid_z"],2.0,rel_tol=1e-11),"general tetra centroid")
ok(all(math.isclose(vg[k],rg[k],rel_tol=1e-9,abs_tol=1e-11) for k in rg),"general tetra ref")
# scaling laws and identity
ok(math.isclose(vg["volume"],rg["volume"],rel_tol=1e-9) and math.isclose(vg["area"],rg["area"],rel_tol=1e-9),"general identity")
ok(vt["volume"]<vs["volume"] and vt["area"]<vs["area"],"ordering")
ok(vb["volume"]>v["volume"] and vb["area"]>v["area"],"box larger than cube")
# alternative triangulation: split cube faces with opposite diagonals and rebuild outward orientation via reference
av=CUBE_V[:];at=[]
for i in range(0,len(CUBE_T),3):
 a,b,c=[CUBE_T[i+j] for j in range(3)]
 m=len(av)//3;av+= [(av[3*a]+av[3*b]+av[3*c])/3,(av[3*a+1]+av[3*b+1]+av[3*c+1])/3,(av[3*a+2]+av[3*b+2]+av[3*c+2])/3]
 at+=[a,b,m,b,c,m,c,a,m]
rc,so,_=run(deck(av,at));va=pa(so)
ok(rc==0 and all(math.isclose(va[k],{"volume":1,"centroid_x":.5,"centroid_y":.5,"centroid_z":.5,"area":6}[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["volume","centroid_x","centroid_y","centroid_z","area"]),"subdivided triangulation")
# refusals
bad=[("nob","foo { vertices ( 0 0 0 ); }"),("unknown key",base.replace("vertices","bogus 1; vertices",1)),
 ("missing vertices",re.sub(r"vertices\s*\([^)]*\);","",base)),("missing triangles",re.sub(r"triangles\s*\([^)]*\);","",base)),
 ("vertices mod",deck(CUBE_V[:-1],CUBE_T)),
 ("triangles mod",deck(CUBE_V,CUBE_T[:-1])),
 ("too few vertices",deck([0,0,0,1,0,0],[0,1,2])),("index high",deck(CUBE_V,CUBE_T[:-1]+[8])),
 ("index neg",deck(CUBE_V,CUBE_T[:-1]+[-1])),("index frac",deck(CUBE_V,CUBE_T[:-1]+[1.5])),
 ("open mesh",deck(CUBE_V,CUBE_T[:-3])),("flip one tri",deck(CUBE_V,[0,1,2]+CUBE_T[3:])),
 ("all flipped",deck(CUBE_V,[x for i in range(0,len(CUBE_T),3) for x in (CUBE_T[i],CUBE_T[i+2],CUBE_T[i+1])])),
 ("zero volume",deck([0,0,0,1,0,0,0,1,0,.2,.2,0],[0,2,1,0,1,3,1,2,3,2,0,3])),
 ("degenerate tri",deck(CUBE_V,[0,1,1]+CUBE_T[3:])),("nan vertex",deck([float('nan')]+CUBE_V[1:],CUBE_T)),
 ("extra key",base.replace("triangles","foo 1; triangles"))]
for n,txt in bad:
 rc,so,se=run(txt)
 ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"POLYVOL checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)