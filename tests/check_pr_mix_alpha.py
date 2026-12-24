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
  if l.startswith("prMixAlpha:"):
   t=l.split()[1:]
   for i in range(len(t)-1):
    try:d[t[i]]=float(t[i+1])
    except:pass
  if " phase " in l:
   t=l.split();d["phase"]=t[t.index("phase")+1];d["n"]=int(t[t.index("n")+1])
 return d
def comps(o):
 d={}
 for l in o.splitlines():
  if l.startswith("prMixAlpha component"):
   t=l.split();c={"model":t[4]}
   for i in range(5,len(t)-1):
    try:c[t[i]]=float(t[i+1])
    except:pass
   d[t[2]]=c
 return d
Rg=8.314462618
def alpha_of(T,c):
 Tc,Pc,w=c["Tc"],c["Pc"],c["omega"];Tr=T/Tc;sq=math.sqrt(Tr);m=c["model"]
 if m=="classic":
  k=0.37464+1.54226*w-0.26992*w*w;f=1+k*(1-sq);return f*f,-f*k/math.sqrt(T*Tc)
 if m=="mathiasCopeman":
  u=1-sq
  if Tr<=1: f=1+c["c1"]*u+c["c2"]*u*u+c["c3"]*u*u*u;df=-c["c1"]-2*c["c2"]*u-3*c["c3"]*u*u
  else: f=1+c["c1"]*u+c["c2"]*u*u;df=-c["c1"]-2*c["c2"]*u
  return f*f,f*df/math.sqrt(T*Tc)
 def twu(L,M,N):
  trN=Tr**N;trNM=Tr**(N*M);a=Tr**(N*(M-1))*math.exp(L*(1-trNM));return a,a*(N*(M-1)-L*N*M*trNM)/T
 a0,d0=twu(c["L0"],c["M0"],c["N0"]);a1,d1=twu(c["L1"],c["M1"],c["N1"])
 return a0+w*(a1-a0),d0+w*(d1-d0)
def roots(c2,c1,c0,B):
 f=lambda z:((z+c2)*z+c1)*z+c0
 hi=max(10.0,8*B+4);pts=[B+1e-13*max(1,B)]+[hi];roots=[]
 N=2000
 for i in range(N+1):
  z=(B+1e-13*max(1,B))+(hi-(B+1e-13*max(1,B)))*i/N;pts.append(z)
 pts=sorted(set(pts));fs=[f(z) for z in pts]
 for i in range(len(pts)-1):
  if fs[i]*fs[i+1]<0:
   a,b=pts[i],pts[i+1];fa=fs[i]
   for _ in range(100):
    m=(a+b)/2;fm=f(m)
    if fa*fm<=0:b=m
    else:a=m;fa=fm
   roots.append((a+b)/2)
 for z,fz in zip(pts,fs):
  if abs(fz)<1e-12 and all(abs(z-r)>1e-9 for r in roots):roots.append(z)
 return sorted(roots)
def ref(T,p,phase,cs,kij):
 data=[]
 for n,c in cs.items():
  al,da=alpha_of(T,c);ac=0.45724*Rg*Rg*c["Tc"]**2/c["Pc"];bi=0.07780*Rg*c["Tc"]/c["Pc"]
  data.append((n,c,ac,bi,c["x"],al,da,ac*al,ac*da))
 a=b=da=0.0;n=len(data);aij=[[0.0]*n for _ in range(n)];sij=[0.0]*n
 for i in range(n):
  for j in range(n):
   ai,aj=data[i][7],data[j][7];di,dj=data[i][8],data[j][8]
   aij[i][j]=(1-kij[i][j])*math.sqrt(ai*aj)
   a+=data[i][4]*data[j][4]*aij[i][j]
   da+=data[i][4]*data[j][4]*(1-kij[i][j])*(di*aj+ai*dj)/(2*math.sqrt(ai*aj))
  b+=data[i][4]*data[i][3]
 for i in range(n):
  for j in range(n):sij[i]+=data[j][4]*aij[i][j]
 A=a*p/(Rg*Rg*T*T);Bv=b*p/(Rg*T);c2=-(1-Bv);c1=A-3*Bv*Bv-2*Bv;c0=-(A*Bv-Bv*Bv-Bv**3)
 zr=[z for z in roots(c2,c1,c0,Bv) if z>Bv]
 Z=max(zr) if phase=="gas" else min(zr);v=Z*Rg*T/p
 pchk=Rg*T/(v-b)-a/(v*(v+b)+b*(v-b))
 return dict(a=a,b=b,dAdT=da,A=A,B=Bv,Z=Z,v=v,pCheck=pchk,relPError=(pchk-p)/p,zResidual=Z**3+c2*Z*Z+c1*Z+c0),data,sij
def mk(T=250,p=3e6,phase="gas",cs=None,kij=(0,0.002,0.002,0)):
 if cs is None:cs={"methane":dict(Tc=190.564,Pc=4.5992e6,omega=0.01142,x=.7,model="mathiasCopeman",c1=.45,c2=-.1,c3=.02),"ethane":dict(Tc=305.322,Pc=4.8722e6,omega=.0995,x=.3,model="twu",L0=.05,M0=.5,N0=.6,L1=.1,M1=.5,N1=.6)}
 s=f"prMixAlpha\n{{\n    T {T};\n    p {p};\n    phase {phase};\n    components\n    {{\n"
 for n,c in cs.items():
  s+=f"        {n} {{ Tc {c['Tc']}; Pc {c['Pc']}; omega {c['omega']}; x {c['x']}; alpha {c['model']}; "
  if c["model"]=="mathiasCopeman":s+=f"c1 {c['c1']}; c2 {c['c2']}; c3 {c['c3']};"
  elif c["model"]=="twu":s+=f"L0 {c['L0']}; M0 {c['M0']}; N0 {c['N0']}; L1 {c['L1']}; M1 {c['M1']}; N1 {c['N1']};"
  s+=" }\n"
 s+="    }\n    kij ( "+" ".join(f"{v:g}" for v in kij)+" );\n}\n"
 return s
def base_cs():
 return {"methane":dict(Tc=190.564,Pc=4.5992e6,omega=0.01142,x=.7,model="mathiasCopeman",c1=.45,c2=-.1,c3=.02),"ethane":dict(Tc=305.322,Pc=4.8722e6,omega=.0995,x=.3,model="twu",L0=.05,M0=.5,N0=.6,L1=.1,M1=.5,N1=.6)}
def classic_cs():
 return {"methane":dict(Tc=190.564,Pc=4.5992e6,omega=0.01142,x=.7,model="classic"),"ethane":dict(Tc=305.322,Pc=4.8722e6,omega=.0995,x=.3,model="classic")}
base=mk();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so);vref,data,sij=ref(250,3e6,"gas",base_cs(),[[0,.002],[.002,0]])
ok(v["n"]==2 and math.isclose(v["T"],250) and math.isclose(v["p"],3e6) and v["phase"]=="gas","base header")
for k in ["a","b","dAdT","A","B","Z","v","pCheck","relPError","zResidual"]:
 ok(math.isclose(v[k],vref[k],rel_tol=1e-9,abs_tol=1e-12),"base "+k)
ok(math.isclose(v["a"],0.321039747893,rel_tol=1e-10),"a anchor")
ok(math.isclose(v["b"],3.09225869117e-05,rel_tol=1e-10),"b anchor")
ok(math.isclose(v["Z"],0.809684726187,rel_tol=1e-10),"Z anchor")
ok(math.isclose(v["b"],sum(c["x"]*data[i][3] for i,c in enumerate(base_cs().values())),rel_tol=1e-11),"b weighted")
ok(abs(v["relPError"])<1e-12 and abs(v["zResidual"])<1e-10,"base residual bounds")
ok(v["Z"]>v["B"] and 0<v["Z"]<1 and v["v"]>0 and v["dAdT"]<0,"base physical bounds")
cc=comps(so);ok(set(cc)=={"methane","ethane"},"component names")
ok(cc["methane"]["model"]=="mathiasCopeman" and cc["ethane"]["model"]=="twu","component models")
for i,name in enumerate(["methane","ethane"]):
 for k,idx in [("alpha",5),("dAlphaDT",6),("aii",7),("bi",3),("sumXaij",None)]:
  want=data[i][5] if k=="alpha" else data[i][6] if k=="dAlphaDT" else data[i][7] if k=="aii" else data[i][3] if k=="bi" else sij[i]
  ok(math.isclose(cc[name][k],want,rel_tol=1e-9,abs_tol=1e-12),"base "+name+" "+k)
ok(math.isclose(.7*cc["methane"]["sumXaij"]+.3*cc["ethane"]["sumXaij"],v["a"],rel_tol=1e-9),"sumXaij mix identity")
ok(math.isclose(cc["methane"]["aii"],cc["methane"]["alpha"]*0.45724*Rg*Rg*190.564**2/4.5992e6,rel_tol=1e-10),"acc identity")
ok(cc["ethane"]["dAlphaDT"]<0 and cc["methane"]["dAlphaDT"]<0,"dAlpha signs")
# all classic matches PRMIX anchor
cs=classic_cs();rc,so,_=run(mk(cs=cs));vc=pa(so);rc_ref,_,_=ref(250,3e6,"gas",cs,[[0,.002],[.002,0]])
ok(rc==0 and all(math.isclose(vc[k],rc_ref[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["a","b","dAdT","A","B","Z","v"]),"all classic ref")
ok(math.isclose(vc["a"],0.329992526585,rel_tol=1e-9),"all classic a anchor")
ok(math.isclose(vc["Z"],0.800888736673,rel_tol=1e-9),"all classic Z anchor")
ok(vc["a"]!=v["a"] and vc["Z"]!=v["Z"],"alpha model changes mixture")
ok(cc["methane"]["alpha"]!=comps(run(mk(cs=cs))[1])["methane"]["alpha"],"MC differs classic methane")
# mixed one classic ethane
cs=base_cs();cs["ethane"]=dict(Tc=305.322,Pc=4.8722e6,omega=.0995,x=.3,model="classic")
rc,so,_=run(mk(cs=cs));vm=pa(so);rm,_,_=ref(250,3e6,"gas",cs,[[0,.002],[.002,0]])
ok(rc==0 and all(math.isclose(vm[k],rm[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["a","dAdT","Z","v"]),"mixed classic ref")
ok(vm["a"]!=v["a"],"mixed differs")
# liquid root at T=200 (subcritical mixture has distinct liquid/gas roots)
vr,_,_=ref(200,3e6,"liquid",base_cs(),[[0,.002],[.002,0]]);rc,so,_=run(mk(T=200,phase="liquid"));vl=pa(so)
rcg,sog,_=run(mk(T=200,phase="gas"));vg=pa(sog)
ok(rc==0 and all(math.isclose(vl[k],vr[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["Z","v","a","pCheck"]),"liquid ref")
ok(vl["Z"]<vg["Z"] and vl["v"]<vg["v"] and math.isclose(vg["Z"],vl["Z"]*0+0.438717414043,rel_tol=1e-9),"liquid denser than gas")
ok(abs(vl["relPError"])<1e-12,"liquid pCheck closure")
# temperature 300
rc,so,_=run(mk(T=300));vt=pa(so);rt,_,_=ref(300,3e6,"gas",base_cs(),[[0,.002],[.002,0]])
ok(rc==0 and all(math.isclose(vt[k],rt[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["a","dAdT","Z","v"]),"T=300 ref")
ok(vt["dAdT"]>v["dAdT"] and vt["Z"]>v["Z"],"higher T weakens attraction")
# pressure 1e6
rc,so,_=run(mk(p=1e6));vp=pa(so);rp,_,_=ref(250,1e6,"gas",base_cs(),[[0,.002],[.002,0]])
ok(rc==0 and all(math.isclose(vp[k],rp[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["a","Z","v"]),"p=1e6 ref")
ok(vp["Z"]>v["Z"] and 2.5*v["v"]<vp["v"]<4.0*v["v"] and vp["dAdT"]==v["dAdT"],"p scaling")
# kij variation
kk=[[0,.01],[.01,0]];rc,so,_=run(mk(kij=(0,.01,.01,0)));vk=pa(so);rk,_,_=ref(250,3e6,"gas",base_cs(),kk)
ok(rc==0 and all(math.isclose(vk[k],rk[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["a","dAdT","Z","v"]),"kij ref")
ok(vk["a"]<v["a"] and vk["Z"]>v["Z"],"kij lowers a raises Z")
# composition 0.5/0.5
cs=base_cs();cs["methane"]["x"]=.5;cs["ethane"]["x"]=.5
rc,so,_=run(mk(cs=cs));vx=pa(so);rx,_,_=ref(250,3e6,"gas",cs,[[0,.002],[.002,0]])
ok(rc==0 and all(math.isclose(vx[k],rx[k],rel_tol=1e-9,abs_tol=1e-12) for k in ["a","dAdT","b","Z"]),"x ref")
ok(vx["b"]>v["b"] and vx["a"]>v["a"],"more ethane raises a/b")
# pure methane at Tr=1
cs={"methane":dict(Tc=190.564,Pc=4.5992e6,omega=0.01142,x=1,model="mathiasCopeman",c1=.45,c2=-.1,c3=.02)}
rc,so,_=run(mk(T=190.564,p=1e6,cs=cs,kij=(0,)));vq=pa(so);cq=comps(so);rq,_,_=ref(190.564,1e6,"gas",cs,[[0]])
ok(rc==0 and math.isclose(cq["methane"]["alpha"],1,rel_tol=1e-10),"pure MC at Tc alpha=1")
ok(math.isclose(vq["a"],rq["a"],rel_tol=1e-9) and math.isclose(vq["Z"],rq["Z"],rel_tol=1e-9),"pure MC at Tc ref")
ok(math.isclose(cq["methane"]["sumXaij"],vq["a"],rel_tol=1e-10),"pure sumXaij==a")
ok(math.isclose(vq["b"],cq["methane"]["bi"],rel_tol=1e-9) and math.isclose(vq["b"],rq["b"],rel_tol=1e-10),"pure b==bi")
# MC low T c3 variation
cs={"methane":dict(Tc=190.564,Pc=4.5992e6,omega=0.01142,x=1,model="mathiasCopeman",c1=.45,c2=-.1,c3=0)}
rc,so,_=run(mk(T=150,p=1e6,cs=cs,kij=(0,)));v3=pa(so);r3,_,_=ref(150,1e6,"gas",cs,[[0]])
cs["methane"]["c3"]=.05;rc,so2,_=run(mk(T=150,p=1e6,cs=cs,kij=(0,)));v4=pa(so2);r4,_,_=ref(150,1e6,"gas",cs,[[0]])
ok(rc==0 and math.isclose(v3["a"],r3["a"],rel_tol=1e-9) and math.isclose(v4["a"],r4["a"],rel_tol=1e-9),"MC low branch ref")
ok(v3["a"]!=v4["a"] and comps(so)["methane"]["alpha"]!=comps(so2)["methane"]["alpha"],"MC c3 affects low T")
# Twu L0 variation
cs=base_cs();cs["ethane"]["L0"]=.1;rc,so,_=run(mk(cs=cs));vt2=pa(so);rt2,_,_=ref(250,3e6,"gas",cs,[[0,.002],[.002,0]])
ok(rc==0 and math.isclose(vt2["a"],rt2["a"],rel_tol=1e-9),"Twu L0 ref")
ok(comps(so)["ethane"]["alpha"]!=cc["ethane"]["alpha"],"Twu L0 changes alpha")
# MC continuity across Tc
cs={"methane":dict(Tc=190.564,Pc=4.5992e6,omega=0.01142,x=1,model="mathiasCopeman",c1=.45,c2=-.1,c3=.02)}
rc,soL,_=run(mk(T=190.0,cs=cs,kij=(0,)));rc,soH,_=run(mk(T=191.0,cs=cs,kij=(0,)));cL,cH=comps(soL)["methane"],comps(soH)["methane"]
ok(abs(cL["alpha"]-cH["alpha"])<0.02 and cL["dAlphaDT"]<=cH["dAlphaDT"]+0.01,"MC branch continuity")
# high pressure still finite
rc,so,_=run(mk(p=1e8));vh=pa(so);rh,_,_=ref(250,1e8,"gas",base_cs(),[[0,.002],[.002,0]])
ok(rc==0 and math.isclose(vh["Z"],rh["Z"],rel_tol=1e-9) and vh["Z"]>vh["B"],"high pressure ref")
# refusal cases
bad=[("nob","foo { T 250; p 3e6; }"),("unknown top",base.replace("T 250;","T 250; bogus 1;")),
 ("missing T",re.sub(r"T\s+[^;]+;","",base)),("missing p",re.sub(r"p\s+[^;]+;","",base,count=1)),
 ("missing components",re.sub(r"components\s*\{.*?\n    \}","",base,flags=re.S)),("T zero",base.replace("T 250;","T 0;")),
 ("p neg",re.sub(r"    p [^;]+;","    p -1;",base,count=1)),("bad phase",base.replace("phase gas;","phase solid;")),
 ("unknown comp key",base.replace("x 0.7;","x 0.7; foo 1;")),("bad alpha model",base.replace("alpha mathiasCopeman;","alpha foo;")),
 ("missing Tc",base.replace("Tc 190.564;","")),("missing Pc",re.sub(r"Pc\s+[^;]+;","",base,count=1)),
 ("missing omega",base.replace("omega 0.01142;","")),("missing x",base.replace("x 0.7;","")),
 ("classic extra c1",mk(cs=classic_cs()).replace("alpha classic;","alpha classic; c1 0.1;",1)),
 ("MC missing c3",base.replace("c3 0.02;","")),("MC extra L0",base.replace("c3 0.02;","c3 0.02; L0 0.1;")),
 ("twu missing N1",base.replace("N1 0.6;","")),("twu extra c1",base.replace("L0 0.05;","L0 0.05; c1 0.1;")),
 ("twu M0 zero",base.replace("M0 0.5;","M0 0;")),("twu N1 neg",base.replace("N1 0.6;","N1 -0.6;")),
 ("kij length",base.replace("kij ( 0 0.002 0.002 0 );","kij ( 0 0.002 0 );")),
 ("kij asym",base.replace("kij ( 0 0.002 0.002 0 );","kij ( 0 0.002 0.003 0 );")),
 ("kij diag",base.replace("kij ( 0 0.002 0.002 0 );","kij ( 0.1 0.002 0.002 0 );")),
 ("kij large",base.replace("kij ( 0 0.002 0.002 0 );","kij ( 0 1.5 1.5 0 );")),
 ("x sum",base.replace("x 0.7;","x 0.6;")),("x neg",base.replace("x 0.3;","x -0.3;").replace("x 0.7;","x 1.3;")),
 ("omega range",base.replace("omega 0.01142;","omega 2;")),("nan T",base.replace("T 250;","T nan;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"PRMIXALPHA checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)