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
def ref(D,delta,zSt,zm,zv):
 t=2*zSt-1;eta=math.atanh(t);s2=1-t*t;s4=s2*s2
 chiMax=D/(8*delta*delta);chiSt=chiMax*s4
 dzmax=1/(4*delta);dzst=s2/(4*delta)
 mv=zm*(1-zm);s=mv/zv-1;a=zm*s;b=(1-zm)*s
 lb=math.lgamma(a)+math.lgamma(b)-math.lgamma(a+b)
 pdf=math.exp((a-1)*math.log(zSt)+(b-1)*math.log(1-zSt)-lb)
 return dict(etaSt=eta,sech2=s2,sech4=s4,chiMax=chiMax,chiSt=chiSt,chiRatio=s4,dZdxMax=dzmax,dZdxSt=dzst,a=a,b=b,logBeta=lb,betaMean=a/(a+b),pdfAtSt=pdf)
def eq(d,r,keys,tol=1e-11):
 return all(math.isclose(d[k],r[k],rel_tol=tol,abs_tol=1e-14) for k in keys)
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
r=ref(2e-5,0.02,0.3,0.35,0.02)
ok(eq(v,r,["etaSt"]),"etaSt");ok(eq(v,r,["sech2"]),"sech2");ok(eq(v,r,["sech4","chiRatio"]),"sech4 ratio")
ok(eq(v,r,["chiMax"]),"chiMax");ok(eq(v,r,["chiSt"]),"chiSt");ok(eq(v,r,["dZdxMax"]),"dZdxMax");ok(eq(v,r,["dZdxSt"]),"dZdxSt")
ok(eq(v,r,["a","b"]),"beta a b");ok(eq(v,r,["logBeta"]),"logBeta");ok(eq(v,r,["betaMean"]),"betaMean");ok(eq(v,r,["pdfAtSt"]),"pdfAtSt")
ok(v["chiSt"]<=v["chiMax"] and 0<v["chiRatio"]<=1,"bounds")
ok(math.isclose(v["etaSt"],math.atanh(-0.4),rel_tol=1e-12),"atanh closed form")
# peak at zSt=0.5
q=base.replace("zSt 0.3;","zSt 0.5;");rc,so,_=run(q);v2=pa(so);r2=ref(2e-5,0.02,0.5,0.35,0.02)
ok(rc==0 and v2["etaSt"]==0 and math.isclose(v2["chiSt"],v2["chiMax"],rel_tol=1e-12),"peak at 0.5")
ok(math.isclose(v2["sech2"],1,rel_tol=1e-12) and math.isclose(v2["dZdxSt"],1/(0.08),rel_tol=1e-12),"peak sech2")
# symmetry 0.1 / 0.9
_,so1,_=run(base.replace("zSt 0.3;","zSt 0.1;"));a1=pa(so1)
_,so2,_=run(base.replace("zSt 0.3;","zSt 0.9;"));a2=pa(so2)
ok(math.isclose(a1["chiSt"],a2["chiSt"],rel_tol=1e-12),"sym chi")
ok(a1["etaSt"]<0<a2["etaSt"] and math.isclose(a1["etaSt"],-a2["etaSt"],rel_tol=1e-12),"sym eta")
# monotone rise toward 0.5
z=[0.05,0.15,0.25,0.35,0.45];cs=[]
for zz in z:
 rc,so,_=run(base.replace("zSt 0.3;",f"zSt {zz};"));cs.append(pa(so)["chiSt"])
ok(all(cs[i]<cs[i+1] for i in range(len(cs)-1)),"monotone to peak")
# near boundary small chi
q=base.replace("zSt 0.3;","zSt 0.01;");rc,so,_=run(q);v3=pa(so)
ok(rc==0 and v3["chiSt"]<0.05*v3["chiMax"],"near zero boundary")
q=base.replace("zSt 0.3;","zSt 0.99;");rc,so,_=run(q);v4=pa(so)
ok(rc==0 and math.isclose(v3["chiSt"],v4["chiSt"],rel_tol=1e-12),"near one symmetry")
# D scaling x3
q=base.replace("D 2e-5;","D 6e-5;");rc,so,_=run(q);v5=pa(so)
ok(rc==0 and math.isclose(v5["chiSt"],3*v["chiSt"],rel_tol=1e-12) and math.isclose(v5["dZdxSt"],v["dZdxSt"],rel_tol=1e-12),"D scaling")
# delta half -> chi x4, gradient x2
q=base.replace("delta 0.02;","delta 0.01;");rc,so,_=run(q);v6=pa(so)
ok(rc==0 and math.isclose(v6["chiSt"],4*v["chiSt"],rel_tol=1e-12) and math.isclose(v6["dZdxSt"],2*v["dZdxSt"],rel_tol=1e-12),"delta half scaling")
# delta double -> chi /4
q=base.replace("delta 0.02;","delta 0.04;");rc,so,_=run(q);v7=pa(so)
ok(rc==0 and math.isclose(v7["chiSt"],v["chiSt"]/4,rel_tol=1e-12),"delta double scaling")
# zVar effect independent
q=base.replace("zVar 0.02;","zVar 0.01;");rc,so,_=run(q);v8=pa(so);r8=ref(2e-5,0.02,0.3,0.35,0.01)
ok(rc==0 and eq(v8,r8,["a","b","pdfAtSt","logBeta"]),"zVar independent")
# zMean changed
q=base.replace("zMean 0.35;","zMean 0.5;").replace("zVar 0.02;","zVar 0.04;").replace("zSt 0.3;","zSt 0.5;")
rc,so,_=run(q);v9=pa(so);r9=ref(2e-5,0.02,0.5,0.5,0.04)
ok(rc==0 and math.isclose(v9["a"],v9["b"],rel_tol=1e-12) and eq(v9,r9,["pdfAtSt"]),"symmetric beta")
ok(math.isclose(v9["betaMean"],0.5,rel_tol=1e-12),"betaMean 0.5")
# PDF at mode for symmetric a=b >1 should be largest at 0.5 vs stale modes
ok(v9["pdfAtSt"]>pa(so1)["pdfAtSt"],"pdf comparison")
# numerical derivative of Z wrt x at stoich for base
eta=v["etaSt"];h=1e-4
Z=lambda e:0.5*(1+math.tanh(e))
numd=(Z(eta+h)-Z(eta-h))/(2*h)/(2*0.02)
ok(math.isclose(v["dZdxSt"],numd,rel_tol=1e-6),"numeric dZdxSt")
ok(math.isclose(v["dZdxSt"],v["sech2"]/(4*0.02),rel_tol=1e-12),"dZdxSt formula")
ok(math.isclose(v["dZdxMax"],1/(4*0.02),rel_tol=1e-12),"dZdxMax formula")
bad=[("nob","foo { D 1; }"),("unknown key",base.replace("zVar 0.02;","zVar 0.02; bogus 1;")),
 ("missing D",re.sub(r"D\s+[^;]+;","",base)),("missing delta",re.sub(r"delta\s+[^;]+;","",base)),
 ("missing zSt",re.sub(r"zSt\s+[^;]+;","",base)),("missing zMean",re.sub(r"zMean\s+[^;]+;","",base)),
 ("missing zVar",re.sub(r"zVar\s+[^;]+;","",base)),
 ("D zero",base.replace("D 2e-5;","D 0;")),("delta neg",base.replace("delta 0.02;","delta -1;")),
 ("zSt zero",base.replace("zSt 0.3;","zSt 0;")),("zSt one",base.replace("zSt 0.3;","zSt 1;")),
 ("zMean one",base.replace("zMean 0.35;","zMean 1;")),
 ("zVar at max",base.replace("zVar 0.02;","zVar 0.2275;")),("zVar zero",base.replace("zVar 0.02;","zVar 0;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"FLAMELETCHI checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)