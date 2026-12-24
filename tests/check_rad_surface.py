#!/usr/bin/env python3
import math,os,re,subprocess,sys,tempfile
E,B=sys.argv[1],sys.argv[2];P=F=0;R=0
SIG=5.670374419e-8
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
 d={};J={};q={}
 for l in o.splitlines():
  t=l.split()
  if len(t)==4 and t[1]=="J":
   try:J[int(t[2])]=float(t[3])
   except:pass
  elif len(t)==4 and t[1]=="q":
   try:q[int(t[2])]=float(t[3])
   except:pass
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d,J,q
def solve(A,b):
 n=len(A);M=[row[:]+[b[i]] for i,row in enumerate(A)]
 for c in range(n):
  piv=max(range(c,n),key=lambda r:abs(M[r][c]));M[c],M[piv]=M[piv],M[c]
  for r in range(n):
   if r==c:continue
   fac=M[r][c]/M[c][c]
   for k in range(c,n+1):M[r][k]-=fac*M[c][k]
 return [M[i][n]/M[i][i] for i in range(n)]
def ref(A,T,e,F):
 n=len(A);Eb=[SIG*t**4 for t in T]
 M=[[(1.0 if i==j else 0.0)-(1-e[i])*F[i][j] for j in range(n)] for i in range(n)]
 J=solve(M,[e[i]*Eb[i] for i in range(n)])
 q=[A[i]*sum(F[i][j]*(J[i]-J[j]) for j in range(n)) for i in range(n)]
 return J,q
def mk(areas,temps,em,fv):
 def s(v):return " ".join(str(x) for x in v)
 def f(v):return " ".join(f"{x:.15g}" for x in v)
 return f"radSurface {{\n n {len(areas)};\n areas ({s(areas)});\n temps ({s(temps)});\n emissivities ({s(em)});\n viewFactors ({f(fv)});\n}}\n"
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v,J,q=parse(so)
Eb1=SIG*1000**4;Eb2=SIG*500**4;qref=(Eb1-Eb2)/(1/0.8+1/0.6-1)
ok(math.isclose(q[0],qref,rel_tol=1e-10),"base analytic q1")
ok(math.isclose(q[1],-qref,rel_tol=1e-10),"base analytic q2")
ok(math.isclose(q[0]+q[1],0,abs_tol=1e-8),"base sum q")
ok(abs(v["sumQ"])<1e-7,"base sumQ field")
ok(v["maxResidual"]<1e-9,"base residual")
ok(v["n"]==2,"base n")
Jref,qr=ref([1,1],[1000,500],[.8,.6],[[0,1],[1,0]])
ok(math.isclose(J[0],Jref[0],rel_tol=1e-10) and math.isclose(J[1],Jref[1],rel_tol=1e-10),"base J ref")
ok(q[0]>0 and q[1]<0,"base heat direction")
ok(J[0]<Eb1 and J[0]>J[1] and J[1]>Eb2,"base radiosity bounded")
# blackbody epsilon=1
r=base.replace("emissivities (0.8 0.6);","emissivities (1 1);");rc,so,_=run(r);vb,Jb,qb=parse(so)
ok(rc==0 and math.isclose(qb[0],Eb1-Eb2,rel_tol=1e-10) and math.isclose(qb[1],-(Eb1-Eb2),rel_tol=1e-10),"blackbody analytic")
ok(math.isclose(Jb[0],Eb1,rel_tol=1e-11) and math.isclose(Jb[1],Eb2,rel_tol=1e-11),"blackbody J=Eb")
ok(abs(vb["sumQ"])<1e-8,"blackbody sumQ")
# equal temperatures -> zero net heat regardless of eps
r=base.replace("temps (1000 500);","temps (700 700);");rc,so,_=run(r);ve,Je,qe=parse(so)
ok(rc==0 and abs(qe[0])<1e-9 and abs(qe[1])<1e-9 and abs(ve["sumQ"])<1e-9,"equal temps zero")
ok(math.isclose(Je[0],SIG*700**4,rel_tol=1e-10) and math.isclose(Je[1],SIG*700**4,rel_tol=1e-10),"equal temps J=Eb")
# low emissivity reduces heat
r=base.replace("emissivities (0.8 0.6);","emissivities (0.2 0.2);");rc,so,_=run(r);vl,_,ql=parse(so)
ok(rc==0 and 0<ql[0]<q[0],"low eps reduces q")
ok(math.isclose(ql[0],(Eb1-Eb2)/(1/0.2+1/0.2-1),rel_tol=1e-10),"low eps analytic")
# all temperatures doubled -> q x16, J x16
r=base.replace("temps (1000 500);","temps (2000 1000);");rc,so,_=run(r);vt,Jt,qt=parse(so)
ok(rc==0 and math.isclose(qt[0],16*q[0],rel_tol=1e-10) and math.isclose(Jt[0],16*J[0],rel_tol=1e-10),"temperature fourth power")
# swap temperatures -> q flips
r=base.replace("temps (1000 500);","temps (500 1000);");rc,so,_=run(r);vs,Js,qs=parse(so)
ok(rc==0 and math.isclose(qs[0],-q[0],rel_tol=1e-10) and math.isclose(qs[1],-q[1],rel_tol=1e-10),"temperature swap")
# scaling both areas x2 -> q x2, J unchanged
r=base.replace("areas (1 1);","areas (2 2);");rc,so,_=run(r);va,Ja,qa=parse(so)
ok(rc==0 and math.isclose(qa[0],2*q[0],rel_tol=1e-10) and math.isclose(Ja[0],J[0],rel_tol=1e-10),"area scaling")
ok(abs(va["sumQ"])<1e-7,"area scaling sumQ")
# 3-surface enclosure
A3=[1,2,1];T3=[1000,600,400];e3=[.8,.5,.9];F3=[[0,.3,.7],[.15,.7,.15],[.7,.3,0]]
r=mk(A3,T3,e3,[x for row in F3 for x in row]);rc,so,_=run(r);vc,Jc,qc=parse(so)
Jr,qr=ref(A3,T3,e3,F3)
ok(rc==0 and all(math.isclose(Jc[i],Jr[i],rel_tol=1e-9) for i in range(3)),"3surf J ref")
ok(all(math.isclose(qc[i],qr[i],rel_tol=1e-9,abs_tol=1e-8) for i in range(3)),"3surf q ref")
ok(abs(vc["sumQ"])<1e-7 and vc["maxResidual"]<1e-8,"3surf conservation")
ok(qc[0]>0 and qc[1]+qc[2]<0,"3surf hot to cold")
ok(abs(qc[0]+qc[1]+qc[2])<1e-6,"3surf sum q")
# 3-surf epsilon tweak independent
e4=[1,1,1];r=mk(A3,T3,e4,[x for row in F3 for x in row]);rc,so,_=run(r);vbb,Jbb,qbb=parse(so)
Jr2,qr2=ref(A3,T3,e4,F3)
ok(rc==0 and all(math.isclose(qbb[i],qr2[i],rel_tol=1e-9,abs_tol=1e-8) for i in range(3)),"3surf blackbody ref")
ok(abs(vbb["sumQ"])<1e-7,"3surf blackbody sumQ")
# 3-surf lower eps3 changes q1
e5=[.8,.5,.3];r=mk(A3,T3,e5,[x for row in F3 for x in row]);rc,so,_=run(r);v5,J5,q5=parse(so)
ok(rc==0 and abs(q5[0])<abs(qc[0]) and abs(v5["sumQ"])<1e-7,"3surf eps effect")
ok(math.isclose(q5[0],ref(A3,T3,e5,F3)[1][0],rel_tol=1e-9),"3surf eps ref")
# 3-surf equal temps zero
T0=[700,700,700];r=mk(A3,T0,e3,[x for row in F3 for x in row]);rc,so,_=run(r);v0,J0,q0=parse(so)
ok(rc==0 and abs(q0[0])+abs(q0[1])+abs(q0[2])<1e-7 and abs(v0["sumQ"])<1e-7,"3surf equal temps")
ok(math.isclose(J0[0],SIG*700**4,rel_tol=1e-9) and math.isclose(J0[2],SIG*700**4,rel_tol=1e-9),"3surf equal J")
# single reflector cavity 2-surface with F11
F11=[[.2,.8],[.8,.2]];r=mk([1,1],[1000,500],[.8,.6],[x for row in F11 for x in row]);rc,so,_=run(r);vr,Jr3,qr3=parse(so)
Jr0,qr0=ref([1,1],[1000,500],[.8,.6],F11)
ok(rc==0 and math.isclose(Jr3[0],Jr0[0],rel_tol=1e-9) and math.isclose(qr3[0],qr0[0],rel_tol=1e-9),"self-view ref")
ok(abs(vr["sumQ"])<1e-7,"self-view sumQ")
# area reciprocal scaled with self-view
F22=[[.4,.6],[.4,.6]];r=mk([2,3],[900,450],[.7,.4],[x for row in F22 for x in row]);rc,so,_=run(r);vq,Jq3,qq=parse(so)
Jq0,qq0=ref([2,3],[900,450],[.7,.4],F22)
ok(rc==0 and math.isclose(qq[0],qq0[0],rel_tol=1e-9) and math.isclose(qq[1],qq0[1],rel_tol=1e-9),"area reciprocity scales")
ok(abs(vq["sumQ"])<1e-7,"area reciprocity sumQ")
ok(abs(qq[0]+qq[1])<1e-6,"area reciprocity q sum")
bad=[("nob","foo { n 2; }"),("unknown key",base.replace("n 2;","n 2; bogus 1;")),
 ("missing n",re.sub(r"n\s+2;","",base)),("missing areas",re.sub(r"areas\s*\([^)]*\);","",base)),
 ("missing temps",re.sub(r"temps\s*\([^)]*\);","",base)),("missing emissivities",re.sub(r"emissivities\s*\([^)]*\);","",base)),
 ("missing viewFactors",re.sub(r"viewFactors\s*\([^)]*\);","",base)),("n one",base.replace("n 2;","n 1;")),
 ("n frac",base.replace("n 2;","n 2.5;")),("areas len",base.replace("areas (1 1);","areas (1 1 1);")),
 ("temps zero",base.replace("temps (1000 500);","temps (1000 0);")),("eps zero",base.replace("emissivities (0.8 0.6);","emissivities (0 0.6);")),
 ("eps high",base.replace("emissivities (0.8 0.6);","emissivities (1.1 0.6);")),
 ("row sum",base.replace("viewFactors (0 1 1 0);","viewFactors (0 0.9 1 0);")),
 ("reciprocity",base.replace("areas (1 1);","areas (1 2);")),
 ("negative F",base.replace("viewFactors (0 1 1 0);","viewFactors (-0.1 1.1 1 0);")),
 ("F length",base.replace("viewFactors (0 1 1 0);","viewFactors (0 1 1);")),
 ("nan T",base.replace("temps (1000 500);","temps (1000 nan);"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"RADSURF checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)