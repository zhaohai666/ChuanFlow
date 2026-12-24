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
 t=o.split()
 for i in range(1,len(t)-1):
  try:d[t[i]]=float(t[i+1])
  except:pass
 return d
def serial(vals,D,dt,steps):
 u=list(vals);c=D*dt;n=len(u)
 for _ in range(steps):
  u=[u[i]+c*(u[(i-1)%n]-2*u[i]+u[(i+1)%n]) for i in range(n)]
 return u
def mk(N=8,P=2,g=1,D=.1,dt=1,steps=10,vals=(1,2,3,4,5,1,2,3)):
 return f"haloDiffusion\n{{\n    cells {N};\n    ranks {P};\n    guard {g};\n    diffusivity {D:g};\n    dt {dt:g};\n    steps {steps};\n    values ( "+" ".join(f"{x:g}" for x in vals)+" );\n}\n"
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
anchors={"cells":8,"ranks":2,"local":4,"guard":1,"steps":10,"diffusivity":.1,"dt":1,"c":.1,"maxDifference":0,"serialChecksum":21,"parallelChecksum":21,"sumInitial":21,"sumFinal":21,"conservationError":0,"haloMessages":40,"haloValues":40}
for k,x in anchors.items():ok(math.isclose(v[k],x,rel_tol=1e-11,abs_tol=1e-13),"base "+k)
ok(abs(v["maxDifference"])<1e-14,"base parity exact")
ok(abs(v["conservationError"])<1e-12,"base conservation")
ok(math.isclose(v["serialChecksum"],v["parallelChecksum"],rel_tol=1e-12),"base checksum parity")
ok(math.isclose(v["sumFinal"],v["sumInitial"],rel_tol=1e-12),"base mass identity")
ok(v["haloMessages"]==v["steps"]*2*v["ranks"],"message count identity")
ok(v["haloValues"]==v["steps"]*2*v["guard"]*v["ranks"],"value count identity")
r=serial([1,2,3,4,5,1,2,3],.1,1,10)
ok(math.isclose(v["parallelChecksum"],sum(r),rel_tol=1e-11) and math.isclose(v["serialChecksum"],sum(r),rel_tol=1e-11),"base independent serial ref")
# ranks 1/2/4 parity
for rk in [1,2,4]:
 rc,so,_=run(mk(P=rk));vr=pa(so)
 ok(rc==0 and abs(vr["maxDifference"])<1e-14 and math.isclose(vr["parallelChecksum"],v["serialChecksum"],rel_tol=1e-12),"ranks="+str(rk)+" parity")
 ok(vr["haloMessages"]==20*rk and vr["haloValues"]==20*rk,"ranks="+str(rk)+" message counts")
 ok(abs(vr["conservationError"])<1e-12 and math.isclose(vr["local"],8//rk),"ranks="+str(rk)+" local/conservation")
# ranks 8 (local 1) and guard=local
rc,so,_=run(mk(P=8));v8=pa(so)
ok(rc==0 and abs(v8["maxDifference"])<1e-14 and v8["local"]==1 and v8["haloMessages"]==160,"ranks=8 local1")
ok(math.isclose(v8["sumFinal"],21,rel_tol=1e-12),"ranks=8 sum")
# guard 2 and guard 4 (equal local)
rc,so,_=run(mk(g=2));v2=pa(so)
ok(rc==0 and abs(v2["maxDifference"])<1e-14 and v2["haloMessages"]==40 and v2["haloValues"]==80,"guard=2")
ok(math.isclose(v2["parallelChecksum"],v["serialChecksum"],rel_tol=1e-12),"guard=2 checksum")
rc,so,_=run(mk(g=4));v4=pa(so)
ok(rc==0 and v4["guard"]==4 and v4["local"]==4 and v4["haloValues"]==160 and abs(v4["maxDifference"])<1e-14,"guard=local")
ok(math.isclose(v4["sumFinal"],21,rel_tol=1e-12),"guard=local conservation")
# steps 0
rc,so,_=run(mk(steps=0));vz=pa(so)
ok(rc==0 and vz["haloMessages"]==0 and vz["haloValues"]==0 and vz["sumFinal"]==21 and vz["maxDifference"]==0,"steps=0 identity")
ok(math.isclose(vz["serialChecksum"],21,rel_tol=1e-12),"steps=0 checksum")
# D=0
rc,so,_=run(mk(D=0));vd=pa(so)
ok(rc==0 and vd["c"]==0 and vd["maxDifference"]==0 and math.isclose(vd["sumFinal"],21,rel_tol=1e-12),"diffusivity=0 identity")
# constant field
rc,so,_=run(mk(vals=(5,)*8));vc=pa(so)
ok(rc==0 and vc["maxDifference"]==0 and all(abs(x-5)<1e-13 for x in [vc["sumFinal"]/8]) and math.isclose(vc["sumFinal"],40,rel_tol=1e-12),"constant field invariant")
# peak decay with independent ref
pv=[10,0,0,0,0,0,0,0];rc,so,_=run(mk(vals=pv,steps=5,P=4));vp=pa(so);rp=serial(pv,.1,1,5)
ok(rc==0 and abs(vp["maxDifference"])<1e-14,"peak decay parity")
ok(math.isclose(vp["parallelChecksum"],sum(rp),rel_tol=1e-11) and math.isclose(vp["sumFinal"],10,rel_tol=1e-12),"peak decay sum/ref")
ok(vp["c"]>0 and vp["maxDifference"]==0 and math.isclose(vp["parallelChecksum"],10,rel_tol=1e-11),"peak decay diffusion active")
# oscillatory field
ov=[1,-1]*4;rc,so,_=run(mk(vals=ov,steps=4,P=4,D=.05,dt=1));vo=pa(so);ro=serial(ov,.05,1,4)
ok(rc==0 and abs(vo["maxDifference"])<1e-14 and math.isclose(vo["parallelChecksum"],sum(ro),rel_tol=1e-11),"oscillatory parity/ref")
ok(abs(vo["sumFinal"])<1e-12 and abs(vo["conservationError"])<1e-12,"oscillatory sum conserved")
# stability boundary c=0.5
rc,so,_=run(mk(vals=(10,0,0,0,0,0,0,0),D=.25,dt=2,steps=3,P=4));vst=pa(so);rst=serial((10,0,0,0,0,0,0,0),.25,2,3)
ok(rc==0 and math.isclose(vst["c"],.5,rel_tol=1e-12) and abs(vst["maxDifference"])<1e-13,"stability boundary accepted")
ok(math.isclose(vst["sumFinal"],10,rel_tol=1e-12) and math.isclose(vst["parallelChecksum"],sum(rst),rel_tol=1e-10),"stability boundary ref")
# small c
rc,so,_=run(mk(D=.01,dt=.5,steps=20,P=4));vsm=pa(so);rsm=serial([1,2,3,4,5,1,2,3],.01,.5,20)
ok(rc==0 and abs(vsm["maxDifference"])<1e-14 and math.isclose(vsm["parallelChecksum"],sum(rsm),rel_tol=1e-11),"small c ref")
ok(abs(vsm["sumFinal"]-vsm["sumInitial"])<1e-12,"small c conservation")
# independent alt N=12 ranks=4 guard=2
av=[1,3,2,5,4,7,6,9,8,2,1,0];rc,so,_=run(mk(N=12,P=4,g=2,D=.05,dt=2,steps=7,vals=av));va=pa(so);ra=serial(av,.05,2,7)
ok(rc==0 and va["local"]==3 and abs(va["maxDifference"])<1e-14,"alt parity")
ok(math.isclose(va["parallelChecksum"],sum(ra),rel_tol=1e-10) and math.isclose(va["sumFinal"],sum(av),rel_tol=1e-12),"alt ref/conservation")
ok(va["haloMessages"]==56 and va["haloValues"]==112,"alt halo counts")
ok(math.isclose(va["c"],.1,rel_tol=1e-12),"alt c")
ok(0<va["maxDifference"]+1e-15,"alt diff nonnegative")
# conservation/checksum identities
ok(math.isclose(v["sumFinal"],v["sumInitial"]-v["conservationError"],rel_tol=1e-15),"conservation formula")
ok(math.isclose(v["parallelChecksum"],v["sumFinal"],rel_tol=1e-14),"checksum matches sum")
ok(math.isclose(v["serialChecksum"],v["sumInitial"],rel_tol=1e-14),"serial checksum conserved")
# refusal cases
bad=[("nob","foo { cells 2; }"),("unknown key",base.replace("steps 10;","steps 10; bogus 1;")),
 ("missing cells",re.sub(r"cells\s+[^;]+;","",base)),("missing ranks",re.sub(r"ranks\s+[^;]+;","",base)),
 ("missing guard",re.sub(r"guard\s+[^;]+;","",base)),("missing diffusivity",re.sub(r"diffusivity\s+[^;]+;","",base)),
 ("missing dt",re.sub(r"dt\s+[^;]+;","",base)),("missing steps",re.sub(r"steps\s+[^;]+;","",base)),
 ("missing values",re.sub(r"values\s*\([^)]*\);","",base)),("cells one",base.replace("cells 8;","cells 1;")),
 ("cells frac",base.replace("cells 8;","cells 8.5;")),("ranks zero",base.replace("ranks 2;","ranks 0;")),
 ("not divisible",base.replace("ranks 2;","ranks 3;")),("guard zero",base.replace("guard 1;","guard 0;")),
 ("guard too large",base.replace("guard 1;","guard 5;")),("D neg",base.replace("diffusivity 0.1;","diffusivity -0.1;")),
 ("D nan",base.replace("diffusivity 0.1;","diffusivity nan;")),("dt zero",base.replace("dt 1;","dt 0;")),
 ("dt neg",base.replace("dt 1;","dt -1;")),("dt nan",base.replace("dt 1;","dt nan;")),
 ("unstable",base.replace("diffusivity 0.1;","diffusivity 0.6;")),
 ("steps neg",base.replace("steps 10;","steps -1;")),("steps frac",base.replace("steps 10;","steps 1.5;")),
 ("values short",base.replace("values ( 1 2 3 4 5 1 2 3 );","values ( 1 2 3 4 5 1 2 );")),
 ("values long",base.replace("values ( 1 2 3 4 5 1 2 3 );","values ( 1 2 3 4 5 1 2 3 4 );")),
 ("values nan",base.replace("values ( 1 2 3 4 5 1 2 3 );","values ( 1 2 3 4 nan 1 2 3 );")),
 ("ranks frac",base.replace("ranks 2;","ranks 2.5;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"HALODIFF checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)