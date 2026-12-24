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
def getlist(txt,key):
 m=re.search(key+r"\s*\(([^)]*)\)",txt);return [float(x) for x in m.group(1).split()]
def ref(u,v,dx,delta,ratio):
 n=len(u);W=max(1,int(round(ratio*delta/dx)))
 if W%2==0:W+=1
 r=W//2
 tf=lambda a:[sum(a[(i+k)%n] for k in range(-r,r+1))/W for i in range(n)]
 der=lambda a:[(a[(i+1)%n]-a[(i-1)%n])/(2*dx) for i in range(n)]
 du,dv=der(u),der(v);S11=du;S12=[0.5*x for x in dv];S=[math.sqrt(2*(S11[i]**2+2*S12[i]**2)) for i in range(n)]
 F11=[S[i]*S11[i] for i in range(n)];F12=[S[i]*S12[i] for i in range(n)]
 tu,tv=tf(u),tf(v);tF11,tF12=tf(F11),tf(F12);tdu,tdv=der(tu),der(tv);tS11=tdu;tS12=[0.5*x for x in tdv]
 tS=[math.sqrt(2*(tS11[i]**2+2*tS12[i]**2)) for i in range(n)]
 M11=[2*delta*delta*(tF11[i]-ratio*ratio*tS[i]*tS11[i]) for i in range(n)]
 M12=[2*delta*delta*(tF12[i]-ratio*ratio*tS[i]*tS12[i]) for i in range(n)]
 L11=[tf([x*x for x in u])[i]-tu[i]*tu[i] for i in range(n)]
 L22=[tf([x*x for x in v])[i]-tv[i]*tv[i] for i in range(n)]
 L12=[tf([u[i]*v[i] for i in range(n)])[i]-tu[i]*tv[i] for i in range(n)]
 num=sum(L11[i]*M11[i]+2*L12[i]*M12[i] for i in range(n));den=sum(M11[i]**2+2*M12[i]**2 for i in range(n))
 return dict(width=W,Cs2=num/den,Cs=math.sqrt(num/den) if num>=0 else -math.sqrt(-num/den),num=num,den=den,L11mean=sum(L11)/n,L22mean=sum(L22)/n,L12mean=sum(L12)/n,M11mean=sum(M11)/n,M12mean=sum(M12)/n)
bt=open(B).read();u=getlist(bt,"u");v=getlist(bt,"v");dx=0.03125;delta=0.0625;ratio=2
rc,so,_=run(bt);ok(rc==0,"rc");a=pa(so);r=ref(u,v,dx,delta,ratio)
for k in ("width","Cs2","Cs","num","den","L11mean","L22mean","L12mean","M11mean","M12mean"):
 ok(math.isclose(a[k],r[k],rel_tol=1e-9),"base "+k)
ok(a["Cs2"]>0 and a["Cs"]>0,"positive model coefficient")
# velocity scaling: Cs2 invariant, num x16
us=[2*x for x in u];vs=[2*x for x in v]
q=re.sub(r"u \(([^)]*)\)","u ("+" ".join(str(x) for x in us)+")",bt);q=re.sub(r"v \(([^)]*)\)","v ("+" ".join(str(x) for x in vs)+")",q)
rc,so,_=run(q);v2=pa(so);ok(rc==0 and math.isclose(v2["Cs2"],a["Cs2"],rel_tol=1e-9) and math.isclose(v2["num"],16*a["num"],rel_tol=1e-9),"velocity scale")
# constant shift invariance
us=[x+1.5 for x in u];vs=[x-0.7 for x in v]
q=re.sub(r"u \(([^)]*)\)","u ("+" ".join(str(x) for x in us)+")",bt);q=re.sub(r"v \(([^)]*)\)","v ("+" ".join(str(x) for x in vs)+")",q)
rc,so,_=run(q);v3=pa(so);ok(rc==0 and math.isclose(v3["Cs2"],a["Cs2"],rel_tol=1e-9),"constant shift invariance")
# delta doubling: Cs2 /4
q=bt.replace("delta 0.0625;","delta 0.125;")
rc,so,_=run(q);v4=pa(so);r4=ref(u,v,dx,0.125,2)
ok(rc==0 and v4["width"]==9 and math.isclose(v4["Cs2"],r4["Cs2"],rel_tol=1e-9) and abs(v4["Cs2"]-a["Cs2"])>1e-6,"delta scaling")
# filter ratio 1 -> width 3 independent
q=bt.replace("testRatio 2;","testRatio 1;");rc,so,_=run(q);v5=pa(so);r5=ref(u,v,dx,delta,1)
ok(rc==0 and v5["width"]==3 and math.isclose(v5["Cs2"],r5["Cs2"],rel_tol=1e-9),"ratio 1")
# negative raw coefficient arm (Lilly backscatter), signed Cs
n=32;uu=[math.sin(2*math.pi*i/n)+0.5*math.sin(6*math.pi*i/n+0.5) for i in range(n)];vv=[0.5*math.cos(2*math.pi*i/n)+0.5*math.sin(4*math.pi*i/n) for i in range(n)]
neg="dynamicSmag { dx 0.03125; delta 0.0625; testRatio 2; u ("+" ".join(repr(x) for x in uu)+"); v ("+" ".join(repr(x) for x in vv)+"); }"
rc,so,_=run(neg);v6=pa(so);r6=ref(uu,vv,dx,delta,2)
ok(rc==0 and v6["Cs2"]<0 and v6["Cs"]<0 and math.isclose(v6["Cs"],r6["Cs"],rel_tol=1e-9),"backscatter signed Cs")
bad=[("nob","foo { dx 1; }"),("unknown",bt.replace("delta 0.0625;","delta 0.0625; bogus 1;")),("missing u",re.sub(r"u \([^)]*\);","",bt)),
 ("missing dx",re.sub(r"dx\s+[^;]+;","",bt)),("dx zero",bt.replace("dx 0.03125;","dx 0;")),("delta zero",bt.replace("delta 0.0625;","delta 0;")),
 ("ratio low",bt.replace("testRatio 2;","testRatio 0.5;")),("width too big",bt.replace("testRatio 2;","testRatio 100;")),
 ("short", "dynamicSmag { dx 1; delta 1; testRatio 1; u (1 2 3); v (1 2 3); }"),("mismatch", "dynamicSmag { dx 1; delta 1; testRatio 1; u (1 2 3 4 5 6 7 8); v (1 2 3 4 5 6 7 8 9); }")]
for nn,t in bad:
 rc,so,se=run(t);ok(rc!=0 and se.strip(),"refute "+nn);R+=1
print(f"DYNSMAG checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)
