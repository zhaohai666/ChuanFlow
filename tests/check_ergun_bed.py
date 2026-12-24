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
 for l in o.splitlines():
  t=l.split()
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d
def ref(mu,rho,U,L,eps,dp):
 e3=eps**3;om=1-eps
 vis=150*mu*U*om*om/(e3*dp*dp)
 ine=1.75*rho*U*U*om/(e3*dp)
 g=vis+ine
 return dict(viscous=vis,inertial=ine,gradient=g,pressureDrop=g*L,reynolds=rho*U*dp/mu,viscousShare=vis/g)
def sub(key,val):return lambda b:re.sub(rf"{key}\s+[^;]+;",f"{key} {val};",b)
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
r=ref(1e-3,800,.1,.5,.4,.001)
for k in ["viscous","inertial","gradient","pressureDrop","reynolds","viscousShare"]:
 ok(math.isclose(v[k],r[k],rel_tol=1e-11,abs_tol=1e-12),"base "+k)
ok(math.isclose(v["viscous"],84375,rel_tol=1e-11),"viscous exact anchor")
ok(math.isclose(v["inertial"],131250,rel_tol=1e-11),"inertial exact anchor")
ok(math.isclose(v["gradient"],215625,rel_tol=1e-11),"gradient sum")
ok(math.isclose(v["pressureDrop"],107812.5,rel_tol=1e-11),"pressureDrop anchor")
ok(math.isclose(v["reynolds"],80,rel_tol=1e-11),"reynolds anchor")
ok(math.isclose(v["viscousShare"],84375/215625,rel_tol=1e-11),"share anchor")
ok(v["gradient"]>0 and 0<v["viscousShare"]<1,"bounds")
# viscosity x2: viscous x2, inertial unchanged
q=base.replace("viscosity 1e-3;","viscosity 2e-3;");rc,so,_=run(q);v2=pa(so)
ok(rc==0 and math.isclose(v2["viscous"],2*v["viscous"],rel_tol=1e-11) and math.isclose(v2["inertial"],v["inertial"],rel_tol=1e-11),"mu scaling")
# velocity x2: viscous x2, inertial x4
q=base.replace("velocity 0.1;","velocity 0.2;");rc,so,_=run(q);v3=pa(so)
ok(rc==0 and math.isclose(v3["viscous"],2*v["viscous"],rel_tol=1e-11),"U viscous")
ok(math.isclose(v3["inertial"],4*v["inertial"],rel_tol=1e-11),"U inertial")
# length x3
q=base.replace("length 0.5;","length 1.5;");rc,so,_=run(q);v4=pa(so)
ok(rc==0 and math.isclose(v4["pressureDrop"],3*v["pressureDrop"],rel_tol=1e-11) and math.isclose(v4["gradient"],v["gradient"],rel_tol=1e-12),"L scaling")
# density x2
q=base.replace("density 800;","density 1600;");rc,so,_=run(q);v5=pa(so)
ok(rc==0 and math.isclose(v5["inertial"],2*v["inertial"],rel_tol=1e-11) and math.isclose(v5["viscous"],v["viscous"],rel_tol=1e-12),"rho scaling")
ok(math.isclose(v5["reynolds"],2*v["reynolds"],rel_tol=1e-11),"rho Re")
# particle diameter x2: viscous /4, inertial /2
q=base.replace("particleDiameter 0.001;","particleDiameter 0.002;");rc,so,_=run(q);v6=pa(so)
ok(rc==0 and math.isclose(v6["viscous"],v["viscous"]/4,rel_tol=1e-11),"dp viscous")
ok(math.isclose(v6["inertial"],v["inertial"]/2,rel_tol=1e-11),"dp inertial")
ok(math.isclose(v6["reynolds"],2*v["reynolds"],rel_tol=1e-11),"dp Re")
# porosity 0.5 independent
q=base.replace("porosity 0.4;","porosity 0.5;");rc,so,_=run(q);v7=pa(so);r7=ref(1e-3,800,.1,.5,.5,.001)
ok(rc==0 and math.isclose(v7["gradient"],r7["gradient"],rel_tol=1e-11) and v7["gradient"]<v["gradient"],"porosity 0.5")
ok(math.isclose(v7["viscousShare"],r7["viscousShare"],rel_tol=1e-11),"porosity share")
# lower porosity 0.3 increases gradient
q=base.replace("porosity 0.4;","porosity 0.3;");rc,so,_=run(q);v8=pa(so)
ok(rc==0 and v8["gradient"]>v["gradient"],"lower porosity raises dp")
ok(math.isclose(v8["gradient"],ref(1e-3,800,.1,.5,.3,.001)["gradient"],rel_tol=1e-11),"porosity 0.3 ref")
# high porosity near 1 still finite
q=base.replace("porosity 0.4;","porosity 0.99;");rc,so,_=run(q);v9=pa(so)
ok(rc==0 and math.isfinite(v9["gradient"]) and v9["gradient"]<v["gradient"],"high porosity")
# small U -> viscous dominated
q=base.replace("velocity 0.1;","velocity 1e-7;");rc,so,_=run(q);va=pa(so)
ok(rc==0 and va["viscousShare"]>0.999,"creeping viscous dominated")
# large U -> inertial dominated
q=base.replace("velocity 0.1;","velocity 100;");rc,so,_=run(q);vb=pa(so)
ok(rc==0 and vb["viscousShare"]<0.01,"high speed inertial dominated")
ok(math.isclose(vb["inertial"],ref(1e-3,800,100,.5,.4,.001)["inertial"],rel_tol=1e-11),"high speed ref")
# independent alt parameter set
q=base.replace("viscosity 1e-3;","viscosity 2e-3;").replace("density 800;","density 500;").replace("velocity 0.1;","velocity 0.3;").replace("length 0.5;","length 2;").replace("porosity 0.4;","porosity 0.6;").replace("particleDiameter 0.001;","particleDiameter 0.003;")
rc,so,_=run(q);vc=pa(so);rcf=ref(2e-3,500,.3,2,.6,.003)
ok(rc==0 and all(math.isclose(vc[k],rcf[k],rel_tol=1e-10,abs_tol=1e-12) for k in rcf),"alt independent ref")
ok(math.isclose(vc["pressureDrop"],vc["gradient"]*2,rel_tol=1e-12),"alt dp identity")
ok(vc["viscousShare"]>0 and vc["viscousShare"]<1,"alt share bounded")
# inertia share identity
ok(math.isclose(v["viscousShare"]+v["inertial"]/v["gradient"],1,rel_tol=1e-11),"share identity")
ok(math.isclose(v["gradient"],v["viscous"]+v["inertial"],rel_tol=1e-12),"gradient sum identity")
bad=[("nob","foo { density 1; }"),("unknown key",base.replace("length 0.5;","length 0.5; bogus 1;")),
 ("missing viscosity",re.sub(r"viscosity\s+[^;]+;","",base)),("missing density",re.sub(r"density\s+[^;]+;","",base)),
 ("missing velocity",re.sub(r"velocity\s+[^;]+;","",base)),("missing length",re.sub(r"length\s+[^;]+;","",base)),
 ("missing porosity",re.sub(r"porosity\s+[^;]+;","",base)),("missing dp",re.sub(r"particleDiameter\s+[^;]+;","",base)),
 ("mu zero",base.replace("viscosity 1e-3;","viscosity 0;")),("rho neg",base.replace("density 800;","density -1;")),
 ("U zero",base.replace("velocity 0.1;","velocity 0;")),("L zero",base.replace("length 0.5;","length 0;")),
 ("porosity zero",base.replace("porosity 0.4;","porosity 0;")),("porosity one",base.replace("porosity 0.4;","porosity 1;")),
 ("dp zero",base.replace("particleDiameter 0.001;","particleDiameter 0;")),("nan mu",base.replace("viscosity 1e-3;","viscosity nan;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"ERGUNBED checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)