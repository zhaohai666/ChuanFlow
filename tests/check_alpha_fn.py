#!/usr/bin/env python3
import math,subprocess,sys,tempfile,os,re
E,BMC,BTWU=sys.argv[1],sys.argv[2],sys.argv[3];P=F=0;R=0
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
def mc(T,Tc,c1,c2,c3=0.0):
 Tr=T/Tc;u=1-math.sqrt(Tr);f=1+c1*u+c2*u*u+c3*u**3
 dfdT=-(c1+2*c2*u+3*c3*u*u)/(2*math.sqrt(T*Tc))
 return f*f,2*f*dfdT
def tw(T,Tc,om,L0,M0,N0,L1,M1,N1):
 Tr=T/Tc
 def arm(L,M,N):
  a=Tr**(N*(M-1))*math.exp(L*(1-Tr**(N*M)));dl=(N*(M-1)-L*N*M*Tr**(N*M))/T
  return a,a*dl
 a0,d0=arm(L0,M0,N0);a1,d1=arm(L1,M1,N1)
 return a0+om*(a1-a0),d0+om*(d1-d0)
mc_t=open(BMC).read();tw_t=open(BTWU).read()
rc,so,_=run(mc_t);ok(rc==0,"mc rc");m=pa(so)
a,da=mc(250,190.564,0.5,0.2,0.1)
ok(math.isclose(m["Tr"],250/190.564,rel_tol=1e-10) and math.isclose(m["alpha"],a,rel_tol=1e-12) and math.isclose(m["dAlphaDT"],da,rel_tol=1e-9),"mc base")
rc,so,_=run(tw_t);ok(rc==0,"twu rc");t=pa(so)
a,da=tw(250,190.564,0.011,0.5,0.9,1.0,0.7,0.9,1.0)
ok(math.isclose(t["alpha"],a,rel_tol=1e-12) and math.isclose(t["dAlphaDT"],da,rel_tol=1e-9),"twu base")
# critical point -> alpha 1 both models
rc,so,_=run(mc_t.replace("T 250;","T 190.564;"));v=pa(so);ok(rc==0 and math.isclose(v["alpha"],1,rel_tol=1e-12),"mc critical")
rc,so,_=run(tw_t.replace("T 250;","T 190.564;"));v=pa(so);ok(rc==0 and math.isclose(v["alpha"],1,rel_tol=1e-12),"twu critical")
# below Tc alpha > 1
rc,so,_=run(mc_t.replace("T 250;","T 150;"));v=pa(so);ok(rc==0 and v["alpha"]>1,"mc subcritical")
rc,so,_=run(tw_t.replace("T 250;","T 150;"));v=pa(so);ok(rc==0 and v["alpha"]>1,"twu subcritical")
# MC c3 absent == c3 0
q=mc_t.replace("    c3 0.1;\n","")
rc,so,_=run(q);v=pa(so);a,da=mc(250,190.564,0.5,0.2,0.0)
ok(rc==0 and math.isclose(v["alpha"],a,rel_tol=1e-12),"mc default c3 zero")
# MC c3 term separates from quadratic
rc,so,_=run(mc_t.replace("c3 0.1;","c3 0.2;"));v=pa(so);ok(rc==0 and abs(v["alpha"]-m["alpha"])>1e-6,"mc c3 effect")
# Twu omega 0 -> alpha0 arm
q=tw_t.replace("omega 0.011;","omega 0;")
rc,so,_=run(q);v=pa(so);a0=math.exp(0.5*(1-(250/190.564)**0.9))*(250/190.564)**(1.0*(0.9-1))
ok(rc==0 and math.isclose(v["alpha"],a0,rel_tol=1e-12),"twu omega zero")
# numerical derivative check from finite T perturb
for base,fun,args in [(mc_t,lambda T:mc(T,190.564,0.5,0.2,0.1),()),(tw_t,lambda T:tw(T,190.564,0.011,0.5,0.9,1.0,0.7,0.9,1.0),())]:
 T=250;h=1e-4;numd=(fun(T+h)[0]-fun(T-h)[0])/(2*h)
 rc,so,_=run(base);vv=pa(so);ok(math.isclose(vv["dAlphaDT"],numd,rel_tol=1e-5),"finite diff derivative")
bad=[("nob","foo { model twu; }"),("unknown model",mc_t.replace("mathiasCopeman","bogus")),("unknown key",mc_t.replace("c3 0.1;","c3 0.1; bogus 1;")),
 ("missing Tc",re.sub(r"Tc\s+[^;]+;","",mc_t)),("missing T",re.sub(r"T\s+[^;]+;","",mc_t)),("Tc zero",mc_t.replace("Tc 190.564;","Tc 0;")),("T neg",mc_t.replace("T 250;","T -5;")),
 ("mc missing c1",re.sub(r"c1\s+[^;]+;","",mc_t)),("mc missing c2",re.sub(r"c2\s+[^;]+;","",mc_t)),
 ("twu missing omega",re.sub(r"omega\s+[^;]+;","",tw_t)),("twu missing M0",re.sub(r"M0\s+[^;]+;","",tw_t)),("twu bad M0",tw_t.replace("M0 0.9;","M0 0;")),("twu bad N1",tw_t.replace("N1 1.0;","N1 0;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refute "+n);R+=1
print(f"ALPHA checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
