#!/usr/bin/env python3
import math,os,re,subprocess,sys,tempfile
E,B=sys.argv[1],sys.argv[2];P=F=0;R=0
KB=1.380649e-23;QE=1.602176634e-19;EPS0=8.8541878128e-12;ME=9.1093837015e-31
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
def ref(T,n,mi):
 lD=math.sqrt(EPS0*KB*T/(n*QE*QE))
 wpe=math.sqrt(n*QE*QE/(EPS0*ME))
 wpi=math.sqrt(n*QE*QE/(EPS0*mi))
 vB=math.sqrt(KB*T/mi)
 ND=(4*math.pi/3)*n*lD**3
 return dict(debyeLength=lD,plasmaFrequency=wpe,ionPlasmaFrequency=wpi,bohmVelocity=vB,debyeNumber=ND)
base=open(B).read();T0=11604.51812;n0=1e18;mi0=6.6335209e-26
rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so);r=ref(T0,n0,mi0)
for k in ["debyeLength","plasmaFrequency","ionPlasmaFrequency","bohmVelocity","debyeNumber"]:
 ok(k in v and math.isclose(v[k],r[k],rel_tol=1e-10),"base "+k)
ok(7e-6<v["debyeLength"]<8e-6,"debye micron scale")
ok(5.5e10<v["plasmaFrequency"]<5.8e10,"plasma freq scale")
ok(1500<v["bohmVelocity"]<1600,"bohm velocity Ar")
# identity: lambdaD * omegaPE = sqrt(kT/me)
ok(math.isclose(v["debyeLength"]*v["plasmaFrequency"],math.sqrt(KB*T0/ME),rel_tol=1e-10),"lambda*wpe identity")
# ion/electron frequency ratio sqrt(me/mi)
ok(math.isclose(v["ionPlasmaFrequency"]/v["plasmaFrequency"],math.sqrt(ME/mi0),rel_tol=1e-10),"wpi/wpe ratio")
# T x4: lambda x2, vB x2, frequencies same
q=base.replace("electronTemperature 11604.51812;","electronTemperature 46418.07248;");rc,so,_=run(q);v2=pa(so)
ok(rc==0 and math.isclose(v2["debyeLength"],2*v["debyeLength"],rel_tol=1e-10) and math.isclose(v2["bohmVelocity"],2*v["bohmVelocity"],rel_tol=1e-10),"T scaling")
ok(math.isclose(v2["plasmaFrequency"],v["plasmaFrequency"],rel_tol=1e-11) and math.isclose(v2["ionPlasmaFrequency"],v["ionPlasmaFrequency"],rel_tol=1e-11),"T freq invariant")
ok(math.isclose(v2["debyeNumber"],v["debyeNumber"]*4**1.5,rel_tol=1e-9),"T debyeNumber scaling")
# n x4: lambda /2, frequencies x2, vB same, ND /2
q=base.replace("electronDensity 1e18;","electronDensity 4e18;");rc,so,_=run(q);v3=pa(so)
ok(rc==0 and math.isclose(v3["debyeLength"],v["debyeLength"]/2,rel_tol=1e-10),"n debye")
ok(math.isclose(v3["plasmaFrequency"],2*v["plasmaFrequency"],rel_tol=1e-10) and math.isclose(v3["ionPlasmaFrequency"],2*v["ionPlasmaFrequency"],rel_tol=1e-10),"n freq")
ok(math.isclose(v3["bohmVelocity"],v["bohmVelocity"],rel_tol=1e-11),"n bohm invariant")
ok(math.isclose(v3["debyeNumber"],v["debyeNumber"]/2,rel_tol=1e-9),"n debyeNumber")
# mi x4: wpi/2, vB/2, lambda & wpe same
q=base.replace("ionMass 6.6335209e-26;","ionMass 2.65340836e-25;");rc,so,_=run(q);v4=pa(so)
ok(rc==0 and math.isclose(v4["ionPlasmaFrequency"],v["ionPlasmaFrequency"]/2,rel_tol=1e-10),"mi wpi")
ok(math.isclose(v4["bohmVelocity"],v["bohmVelocity"]/2,rel_tol=1e-10),"mi vB")
ok(math.isclose(v4["debyeLength"],v["debyeLength"],rel_tol=1e-11) and math.isclose(v4["plasmaFrequency"],v["plasmaFrequency"],rel_tol=1e-11),"mi invariant")
# independent fused-silica-ish / hydrogen? use T=29000,n=1e19, mi=1.6735575e-27 (proton)
T1=29000;n1=1e19;mi1=1.6735575e-27
q=f"plasmaIon {{\n electronTemperature {T1};\n electronDensity {n1};\n ionMass {mi1};\n}}\n"
rc,so,_=run(q);v5=pa(so);r5=ref(T1,n1,mi1)
ok(rc==0 and all(math.isclose(v5[k],r5[k],rel_tol=1e-10) for k in r5),"hydrogen ref")
ok(v5["debyeLength"]<v["debyeLength"],"higher density shorter debye")
ok(v5["bohmVelocity"]>v["bohmVelocity"],"lighter ion faster")
# two-fold temperature, half density -> lambdaD x4? T x4? With T x2? Check constant: lambda ~sqrt(T/n). T x4 and n x4 -> lambda same; frequency x2 -> lambda*wpe check. Use arbitrary arm
q=base.replace("electronTemperature 11604.51812;","electronTemperature 23209.03624;").replace("electronDensity 1e18;","electronDensity 2.5e17;")
rc,so,_=run(q);v6=pa(so);r6=ref(23209.03624,2.5e17,mi0)
ok(rc==0 and math.isclose(v6["debyeLength"],r6["debyeLength"],rel_tol=1e-10),"mixed ref")
ok(math.isclose(v6["debyeLength"],v["debyeLength"]*math.sqrt(2/0.25),rel_tol=1e-9),"mixed scaling")
ok(math.isclose(v6["plasmaFrequency"],v["plasmaFrequency"]*math.sqrt(0.25),rel_tol=1e-9),"mixed freq scaling")
# debye sphere independent identity
ok(math.isclose(v["debyeNumber"],(4*math.pi/3)*n0*v["debyeLength"]**3,rel_tol=1e-10),"debye sphere identity")
ok(v["debyeNumber"]>100,"weakly coupled argon")
ok(math.isclose(v3["debyeNumber"]*2,v["debyeNumber"],rel_tol=1e-9),"ND n^-1/2")
# exact 1 eV conversion arm
q=base.replace("electronTemperature 11604.51812;","electronTemperature 11604.51812155;");rc,so,_=run(q);v7=pa(so)
ok(rc==0 and math.isclose(v7["bohmVelocity"],math.sqrt(QE/mi0),rel_tol=1e-9),"1eV bohm exact")
ok(math.isclose(v7["debyeLength"],math.sqrt(EPS0*QE/(n0*QE*QE)),rel_tol=1e-9),"1eV debye exact")
ok(math.isclose(v7["plasmaFrequency"],math.sqrt(n0*QE*QE/(EPS0*ME)),rel_tol=1e-10),"1eV wpe exact")
bad=[("nob","foo { electronDensity 1; }"),("unknown key",base.replace("ionMass 6.6335209e-26;","ionMass 6.6335209e-26; bogus 1;")),
 ("missing T",re.sub(r"electronTemperature\s+[^;]+;","",base)),("missing n",re.sub(r"electronDensity\s+[^;]+;","",base)),
 ("missing mi",re.sub(r"ionMass\s+[^;]+;","",base)),("T zero",base.replace("electronTemperature 11604.51812;","electronTemperature 0;")),
 ("n negative",base.replace("electronDensity 1e18;","electronDensity -1e18;")),("mi zero",base.replace("ionMass 6.6335209e-26;","ionMass 0;")),
 ("T neg",base.replace("electronTemperature 11604.51812;","electronTemperature -10;")),("nan n",base.replace("electronDensity 1e18;","electronDensity nan;")),
 ("missing block",re.sub(r"plasmaIon\s*\{[^}]*\}","",base)),("mi neg",base.replace("ionMass 6.6335209e-26;","ionMass -1e-26;"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"PLASMAION checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
