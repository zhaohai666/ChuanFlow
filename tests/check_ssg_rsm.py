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
def parse(o):
 d={};ph={}
 for l in o.splitlines():
  t=l.split()
  if len(t)==4 and t[1]=="phi":
   try:ph[int(t[2])]=float(t[3])
   except:pass
  for i in range(1,len(t)-1,2):
   try:d[t[i]]=float(t[i+1])
   except:pass
 return d,ph
def sym(v):
 return [[v[0],v[1],v[2]],[v[1],v[3],v[4]],[v[2],v[4],v[5]]]
def skew(v):
 return [[0,v[0],v[1]],[-v[0],0,v[2]],[-v[1],-v[2],0]]
def mm(A,B):
 return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def ref(k,eps,bv,sv,wv):
 Bm=[[bv[0],bv[1],bv[2]],[bv[1],bv[3],bv[4]],[bv[2],bv[4],bv[5]]]
 S=[[sv[0],sv[1],sv[2]],[sv[1],sv[3],sv[4]],[sv[2],sv[4],sv[5]]]
 W=[[0,wv[0],wv[1]],[-wv[0],0,wv[2]],[-wv[1],-wv[2],0]]
 B2=mm(Bm,Bm);BS=mm(Bm,S);SB=mm(S,Bm);BW=mm(Bm,W);WB=mm(W,Bm)
 b11=sum(Bm[i][j]*Bm[i][j] for i in range(3) for j in range(3))
 bS=sum(Bm[i][j]*S[i][j] for i in range(3) for j in range(3))
 C1,C2,C3,C3s,C4,C5=3.4,4.2,0.8,1.3,1.25,0.4
 P=[[0]*3 for _ in range(3)]
 for i in range(3):
  for j in range(3):
   d=1.0 if i==j else 0.0
   P[i][j]=-C1*eps*Bm[i][j]+C2*eps*(B2[i][j]-b11/3*d)+(C3-C3s*math.sqrt(b11))*k*S[i][j]+C4*k*(BS[i][j]+SB[i][j]-2/3*bS*d)+C5*k*(BW[i][j]-WB[i][j])
 comp=[P[0][0],P[0][1],P[0][2],P[1][1],P[1][2],P[2][2]]
 return comp,sum(P[i][i] for i in range(3)),b11,bS
def vals(o):
 t=[]
 for l in o.splitlines():
  if re.search(r"`b`",l):pass
 return t
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v,ph=parse(so)
bv=[.2,.05,.01,-.1,.02,-.1];sv=[1,.3,.1,-.2,.05,-.8];wv=[.2,.05,-.1]
comp,tr,b11,bS=ref(1,.5,bv,sv,wv)
for i in range(6):ok(math.isclose(ph[i],comp[i],rel_tol=1e-9,abs_tol=1e-12),f"phi {i}")
ok(math.isclose(v["trace"],tr,rel_tol=1e-9,abs_tol=1e-10),"trace match")
ok(abs(v["trace"])<1e-10,"trace zero")
ok(math.isclose(v["sqrtB"],math.sqrt(b11),rel_tol=1e-9),"sqrtB")
ok(math.isclose(v["bS"],bS,rel_tol=1e-9),"bS")
ok(math.isclose(v["prod"],-2*1*bS,rel_tol=1e-9),"production")
# isotropic b=0 -> phi=C3*k*S
q=base.replace("b (0.2 0.05 0.01 -0.1 0.02 -0.1);","b (0 0 0 0 0 0);");rc,so,_=run(q);v0,p0=parse(so)
c0,tr0,_,_=ref(1,.5,[0]*6,sv,wv)
ok(rc==0 and all(math.isclose(p0[i],c0[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"isotropic ref")
ok(rc==0 and math.isclose(p0[2],0.8*1*sv[2],rel_tol=1e-9) and abs(p0[0]-0.8*sv[0])<1e-11,"isotropic C3 S")
ok(abs(v0["trace"])<1e-10,"isotropic trace zero")
# W=0
q=base.replace("W (0.2 0.05 -0.1);","W (0 0 0);");rc,so,_=run(q);vw,pw=parse(so)
cw,_,_,_=ref(1,.5,bv,sv,[0,0,0])
ok(rc==0 and all(math.isclose(pw[i],cw[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"W zero ref")
ok(pw[0]!=ph[0] or pw[1]!=ph[1],"W contributes")
# W sign reversal changes only C5 term
q=base.replace("W (0.2 0.05 -0.1);","W (-0.2 -0.05 0.1);");rc,so,_=run(q);vn,pn=parse(so)
cn,_,_,_=ref(1,.5,bv,sv,[-.2,-.05,.1])
ok(rc==0 and all(math.isclose(pn[i],cn[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"neg W ref")
ok(all(math.isclose((pn[i]+ph[i])/2,cw[i],rel_tol=1e-8,abs_tol=1e-10) for i in range(6)),"W antisym average")
# both k and eps doubled -> phi x2
q=base.replace("k 1;","k 2;").replace("epsilon 0.5;","epsilon 1.0;");rc,so,_=run(q);v2,p2=parse(so)
ok(rc==0 and all(math.isclose(p2[i],2*ph[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"k*eps double")
# eps only doubled -> ref
q=base.replace("epsilon 0.5;","epsilon 1.0;");rc,so,_=run(q);ve,pe=parse(so)
ce,_,_,_=ref(1,1.0,bv,sv,wv)
ok(rc==0 and all(math.isclose(pe[i],ce[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"eps double ref")
ok(abs(ve["trace"])<1e-10,"eps trace zero")
# k only double -> ref
q=base.replace("k 1;","k 2;");rc,so,_=run(q);vk,pk=parse(so)
ck,_,_,_=ref(2,.5,bv,sv,wv)
ok(rc==0 and all(math.isclose(pk[i],ck[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"k double ref")
ok(math.isclose(vk["sqrtB"],math.sqrt(b11),rel_tol=1e-9),"k independent sqrtB")
# b doubled -> ref and sqrtB doubles
q=base.replace("b (0.2 0.05 0.01 -0.1 0.02 -0.1);","b (0.4 0.1 0.02 -0.2 0.04 -0.2);");rc,so,_=run(q);vb,pb=parse(so)
cb,_,_,_=ref(1,.5,[2*x for x in bv],sv,wv)
ok(rc==0 and all(math.isclose(pb[i],cb[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"b double ref")
ok(math.isclose(vb["sqrtB"],2*math.sqrt(b11),rel_tol=1e-9),"sqrtB double")
# another traceless b arm
bv2=[.1,.02,0,.05,0,-.15];q=base.replace("b (0.2 0.05 0.01 -0.1 0.02 -0.1);","b ("+" ".join(str(x) for x in bv2)+");")
rc,so,_=run(q);vx,px=parse(so);cx,trx,b11x,bSx=ref(1,.5,bv2,sv,wv)
ok(rc==0 and all(math.isclose(px[i],cx[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"alt b ref")
ok(abs(vx["trace"])<1e-10 and math.isclose(vx["sqrtB"],math.sqrt(b11x),rel_tol=1e-9),"alt invariants")
# S scaling only
q=base.replace("S (1 0.3 0.1 -0.2 0.05 -0.8);","S (2 0.6 0.2 -0.4 0.1 -1.6);");rc,so,_=run(q);vs,ps=parse(so)
ok(math.isclose(vs["bS"],2*bS,rel_tol=1e-9),"bS linear S")
ok(math.isclose(vs["prod"],2*v["prod"],rel_tol=1e-9),"prod linear S")
cS,_,_,_=ref(1,.5,bv,[2*x for x in sv],wv)
ok(rc==0 and all(math.isclose(ps[i],cS[i],rel_tol=1e-9,abs_tol=1e-12) for i in range(6)),"S double ref")
bad=[("nob","foo { k 1; }"),("unknown key",base.replace("k 1;","k 1; bogus 1;")),
 ("missing k",re.sub(r"k\s+1;","",base)),("missing eps",re.sub(r"epsilon\s+[^;]+;","",base)),
 ("missing b",re.sub(r"b\s*\([^)]*\);","",base)),("missing S",re.sub(r"S\s*\([^)]*\);","",base)),
 ("missing W",re.sub(r"W\s*\([^)]*\);","",base)),("k zero",base.replace("k 1;","k 0;")),
 ("eps negative",base.replace("epsilon 0.5;","epsilon -1;")),
 ("b trace",base.replace("b (0.2 0.05 0.01 -0.1 0.02 -0.1);","b (0.3 0.05 0.01 -0.1 0.02 -0.1);")),
 ("S trace",base.replace("S (1 0.3 0.1 -0.2 0.05 -0.8);","S (1.1 0.3 0.1 -0.2 0.05 -0.8);")),
 ("b length",base.replace("b (0.2 0.05 0.01 -0.1 0.02 -0.1);","b (0.2 0.05 0.01 -0.1 0.02);")),
 ("S length",base.replace("S (1 0.3 0.1 -0.2 0.05 -0.8);","S (1 0.3 0.1 -0.2 0.05 -0.8 0);")),
 ("W length",base.replace("W (0.2 0.05 -0.1);","W (0.2 0.05);")),
 ("nan b",base.replace("b (0.2 0.05 0.01 -0.1 0.02 -0.1);","b (0.2 nan 0.01 -0.1 0.02 -0.1);"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"SSG checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)