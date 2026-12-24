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
def ref(mean,var):
 vm=mean*(1-mean);s=vm/var-1;a=mean*s;b=(1-mean)*s
 lb=math.lgamma(a)+math.lgamma(b)-math.lgamma(a+b)
 mc=a/(a+b);vc=a*b/((a+b)**2*(a+b+1))
 pdf=math.exp((a-1)*math.log(mean)+(b-1)*math.log(1-mean)-lb)
 return vm,a,b,lb,mc,vc,pdf
bt=open(B).read();rc,so,_=run(bt);ok(rc==0,"rc");v=pa(so);r=ref(0.5,0.04)
for kk,x in zip(("maxVariance","a","b","logBeta","meanCheck","varianceCheck","pdfAtMean"),r):
 ok(math.isclose(v[kk],x,rel_tol=1e-10),f"base {kk}")
ok(v["a"]==v["b"] and math.isclose(v["meanCheck"],0.5,rel_tol=1e-12),"symmetric mean 0.5")
ok(math.isclose(v["varianceCheck"],0.04,rel_tol=1e-12),"variance recovered")
# asymmetric mean
q=bt.replace("mean 0.5;","mean 0.3;").replace("variance 0.04;","variance 0.02;")
rc,so,_=run(q);vq=pa(so);rq=ref(0.3,0.02)
ok(rc==0 and all(math.isclose(vq[kk],x,rel_tol=1e-10) for kk,x in zip(("maxVariance","a","b","logBeta","meanCheck","varianceCheck","pdfAtMean"),rq)),"mean 0.3 variance 0.02")
ok(vq["a"]<vq["b"] and math.isclose(vq["meanCheck"],0.3,rel_tol=1e-12),"asymmetric params")
# smaller variance -> larger a,b and higher peak pdf
q2=bt.replace("variance 0.04;","variance 0.01;")
rc,so,_=run(q2);v2=pa(so);r2=ref(0.5,0.01)
ok(rc==0 and v2["a"]>v["a"] and v2["pdfAtMean"]>v["pdfAtMean"] and math.isclose(v2["a"],r2[1],rel_tol=1e-10),"smaller variance narrower")
# larger variance -> smaller a
q3=bt.replace("variance 0.04;","variance 0.1;")
rc,so,_=run(q3);v3=pa(so)
ok(rc==0 and v3["a"]<v["a"] and math.isclose(v3["varianceCheck"],0.1,rel_tol=1e-12),"larger variance wider")
# near-max variance still valid
q4=bt.replace("variance 0.04;","variance 0.249;")
rc,so,_=run(q4);v4=pa(so);ok(rc==0 and v4["varianceCheck"]>0.24 and v4["a"]<v["a"],"near uniform beta")
bad=[("nob","foo { mean 0.5; variance 0.04; }"),("unknown",bt.replace("variance 0.04;","variance 0.04; bogus 1;")),("missing mean",re.sub(r"mean\s+[^;]+;","",bt)),
 ("missing var",re.sub(r"variance\s+[^;]+;","",bt)),("mean zero",bt.replace("mean 0.5;","mean 0;")),("mean one",bt.replace("mean 0.5;","mean 1;")),
 ("mean neg",bt.replace("mean 0.5;","mean -0.2;")),("var zero",bt.replace("variance 0.04;","variance 0;")),("var neg",bt.replace("variance 0.04;","variance -0.01;")),
 ("var max",bt.replace("variance 0.04;","variance 0.25;")),("var too big",bt.replace("variance 0.04;","variance 0.3;"))]
for n,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"BETAPDF checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
