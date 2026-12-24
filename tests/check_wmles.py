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
def ref(kappa,Cdes,Aplus,delta,y,uTau,nu,S):
 yp=uTau*y/nu;damp=1-math.exp(-yp/Aplus);lrr=kappa*y;lr=lrr*damp;ll=Cdes*delta
 length=min(lr,ll);br="rans" if lr<=ll else "les"
 return dict(yPlus=yp,lRansRaw=lrr,damping=damp,lRans=lr,lLes=ll,length=length,nuT=length*length*S,branch=br)
def eq(d,r,keys,tol=1e-9):
 return all(math.isclose(d[k],r[k],rel_tol=tol,abs_tol=1e-15) for k in keys)
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
r=ref(.41,.65,26,.05,.02,.1,1e-5,10)
ok(eq(v,r,["yPlus"]),"yPlus");ok(eq(v,r,["lRansRaw"]),"lRansRaw");ok(math.isclose(v["damping"],r["damping"],rel_tol=1e-12),"damping")
ok(eq(v,r,["lRans"]),"lRans");ok(eq(v,r,["lLes"]),"lLes");ok(eq(v,r,["length"]),"length");ok(eq(v,r,["nuT"]),"nuT")
ok("branch rans" in so,"base branch rans")
ok(math.isclose(v["yPlus"],200,rel_tol=1e-12),"yPlus 200")
ok(math.isclose(v["lRans"],0.0082*(1-math.exp(-200/26)),rel_tol=1e-12),"lRans damped")
ok(math.isclose(v["lLes"],0.65*0.05,rel_tol=1e-12),"lLes value")
ok(math.isclose(v["nuT"],v["length"]**2*10,rel_tol=1e-9),"nuT formula")
ok(v["length"]<v["lRansRaw"],"damping reduces length")
# small y+ asymptotic
q=base.replace("y 0.02;","y 1e-5;");rc,so,_=run(q);v2=pa(so)
ok(rc==0 and v2["yPlus"]<1 and v2["damping"]<0.01,"near wall low yPlus")
ok(math.isclose(v2["damping"],v2["yPlus"]/26,rel_tol=2e-3),"near wall linear damping")
ok("branch rans" in so and v2["lRans"]<r["lRans"],"near wall rans short")
# large y -> damp 1 and LES branch (raw lRans exceeds lLes)
q=base.replace("y 0.02;","y 1;");rc,so,_=run(q);v3=pa(so)
ok(rc==0 and math.isclose(v3["damping"],1.0,rel_tol=1e-10),"large y damp one")
ok("branch les" in so and math.isclose(v3["length"],0.0325,rel_tol=1e-12),"large y switches les")
# small delta -> LES branch
q=base.replace("delta 0.05;","delta 0.005;");rc,so,_=run(q);v4=pa(so)
ok(rc==0 and "branch les" in so and math.isclose(v4["length"],0.65*0.005,rel_tol=1e-12),"small delta les")
ok(math.isclose(v4["nuT"],(0.65*0.005)**2*10,rel_tol=1e-12),"les nuT")
# Cdes doubling in LES branch
q=base.replace("delta 0.05;","delta 0.005;").replace("Cdes 0.65;","Cdes 1.3;");rc,so,_=run(q);v5=pa(so)
ok(rc==0 and math.isclose(v5["length"],2*v4["length"],rel_tol=1e-9),"Cdes linear lex")
ok(math.isclose(v5["nuT"],4*v4["nuT"],rel_tol=1e-9),"Cdes squared nut")
# delta doubling in LES
q=base.replace("delta 0.05;","delta 0.01;");rc,so,_=run(q);v6=pa(so)
ok(rc==0 and math.isclose(v6["length"],2*v4["length"],rel_tol=1e-9),"delta linear les")
ok(math.isclose(v6["nuT"],4*v4["nuT"],rel_tol=1e-9),"delta squared nut")
# kappa doubling in RANS base
q=base.replace("kappa 0.41;","kappa 0.82;");rc,so,_=run(q);v7=pa(so)
ok(rc==0 and "branch rans" in so and math.isclose(v7["lRans"],2*v["lRans"],rel_tol=1e-9),"kappa linear")
ok(math.isclose(v7["nuT"],4*v["nuT"],rel_tol=1e-9),"kappa squared nut")
# strain rate zero and x3
q=base.replace("strainRate 10;","strainRate 0;");rc,so,_=run(q);v8=pa(so)
ok(rc==0 and v8["nuT"]==0 and math.isclose(v8["length"],v["length"],rel_tol=1e-12),"zero strain")
q=base.replace("strainRate 10;","strainRate 30;");rc,so,_=run(q);v9=pa(so)
ok(rc==0 and math.isclose(v9["nuT"],3*v["nuT"],rel_tol=1e-12),"strain linear")
# Aplus doubling increases damping and lRans
q=base.replace("Aplus 26;","Aplus 52;");rc,so,_=run(q);v10=pa(so)
ok(rc==0 and v10["damping"]<v["damping"] and v10["lRans"]<v["lRans"],"Aplus effect")
# nu doubling halves yPlus and reduces damping
q=base.replace("nu 1e-5;","nu 2e-5;");rc,so,_=run(q);v11=pa(so)
ok(rc==0 and math.isclose(v11["yPlus"],100,rel_tol=1e-12) and v11["damping"]<v["damping"],"nu effect")
# uTau doubling doubles yPlus and increases damping
q=base.replace("uTau 0.1;","uTau 0.2;");rc,so,_=run(q);v12=pa(so)
ok(rc==0 and math.isclose(v12["yPlus"],400,rel_tol=1e-12) and v12["damping"]>v["damping"],"uTau effect")
# equality boundary: lLes == damped lRans -> rans branch
deltaEq=v["lRans"]/0.65*1.000001
q=base.replace("delta 0.05;",f"delta {deltaEq:.16g};");rc,so,_=run(q);v13=pa(so)
ok(rc==0 and "branch rans" in so and math.isclose(v13["length"],v["lRans"],rel_tol=1e-5),"equality boundary")
# monotone in y
ls=[]
for yy in [0.001,0.005,0.02,0.05,0.2]:
 rc,so,_=run(base.replace("y 0.02;",f"y {yy};"));ls.append(pa(so)["length"])
ok(all(ls[i]<=ls[i+1]+1e-14 for i in range(len(ls)-1)),"nondecreasing in y")
ok(abs(ls[-1]-0.0325)<1e-12,"y cap at lLes")
# independent ref across mutated arm
q=base.replace("delta 0.01;","delta 0.01;") if "delta 0.01;" in base else base.replace("delta 0.05;","delta 0.01;")
rc,so,_=run(q);v14=pa(so);r14=ref(.41,.65,26,.01,.02,.1,1e-5,10)
ok(rc==0 and eq(v14,r14,["yPlus","damping","lRans","lLes","length","nuT"]),"independent ref alt delta")
bad=[("nob","foo { kappa 0.41; }"),("unknown key",base.replace("strainRate 10;","strainRate 10; bogus 1;")),
 ("missing kappa",re.sub(r"kappa\s+[^;]+;","",base)),("missing delta",re.sub(r"delta\s+[^;]+;","",base)),
 ("missing nu",re.sub(r"nu\s+[^;]+;","",base)),("missing strain",re.sub(r"strainRate\s+[^;]+;","",base)),
 ("kappa zero",base.replace("kappa 0.41;","kappa 0;")),("Cdes zero",base.replace("Cdes 0.65;","Cdes 0;")),
 ("Aplus neg",base.replace("Aplus 26;","Aplus -1;")),("delta zero",base.replace("delta 0.05;","delta 0;")),
 ("y zero",base.replace("y 0.02;","y 0;")),("uTau neg",base.replace("uTau 0.1;","uTau -1;")),
 ("nu zero",base.replace("nu 1e-5;","nu 0;")),("strain neg",base.replace("strainRate 10;","strainRate -1;")),
 ("nan y",base.replace("y 0.02;","y nan;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"WMLES checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)