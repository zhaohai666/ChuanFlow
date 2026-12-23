#!/usr/bin/env python3
import math, subprocess, sys, tempfile, os
EXE, BASE = sys.argv[1], sys.argv[2]
P=F=0; R=0
def ok(c,m):
    global P,F
    if c:P+=1
    else:F+=1; print("FAIL:",m)
def run(t):
    f=tempfile.NamedTemporaryFile("w",suffix=".dict",delete=False); f.write(t); f.close()
    try:
        p=subprocess.run([EXE,f.name],capture_output=True,text=True,timeout=15)
        return p.returncode,p.stdout,p.stderr
    finally: os.unlink(f.name)
def parse(o):
    d={}
    for l in o.splitlines():
        t=l.split()
        for i in range(1,len(t)-1,2):
            try:d[t[i]]=float(t[i+1])
            except:pass
    return d
def ref(kx,ky,dx,dy,dz,rw,skin):
    r0=0.28*math.sqrt(math.sqrt(ky/kx)*dx*dx+math.sqrt(kx/ky)*dy*dy)/((ky/kx)**0.25+(kx/ky)**0.25)
    den=math.log(r0/rw)+skin
    ke=math.sqrt(kx*ky)
    return r0,ke,ke*dz,den,2*math.pi*ke*dz/den
bt=open(BASE).read(); rc,so,se=run(bt); ok(rc==0,"base rc")
v=parse(so); r=ref(1e-13,4e-13,100,80,20,0.1,0.5)
for nm,x in zip(("r0","kEff","kh","denom","WI"),r):
    ok(math.isclose(v[nm],x,rel_tol=1e-11),f"base {nm} {v[nm]} vs {x}")
ok(math.isclose(v["WIperKh"],2*math.pi/r[3],rel_tol=1e-11),"WIperKh")
# isotropic square -> r0=0.28 dx/sqrt2 = 0.19799 dx (Peaceman 0.2 dx limit)
iso="wellIndex { kx 1e-13; ky 1e-13; dx 100; dy 100; dz 10; rw 0.1; }"
rc,so,se=run(iso); ok(rc==0,"iso rc"); vi=parse(so)
ok(abs(vi["r0"]-0.28*100/math.sqrt(2))<1e-9,"iso r0=0.28 dx/sqrt2")
ok(math.isclose(vi["WI"],2*math.pi*1e-13*10/math.log(vi["r0"]/0.1),rel_tol=1e-11),"iso WI")
# scaling: double k doubles WI (denom unchanged); double dz doubles WI
sc=bt.replace("kx 1e-13;","kx 2e-13;").replace("ky 4e-13;","ky 8e-13;")
rc,so,_=run(sc); ok(rc==0 and math.isclose(parse(so)["WI"],2*v["WI"],rel_tol=1e-10),"k x2 WI x2")
sc2=bt.replace("dz 20;","dz 40;"); rc,so,_=run(sc2); ok(rc==0 and math.isclose(parse(so)["WI"],2*v["WI"],rel_tol=1e-10),"dz x2 WI x2")
# skin increase lowers WI; negative skin raises WI
sk1=bt.replace("skin 0.5;","skin 1.5;"); rc,so,_=run(sk1); ok(rc==0 and parse(so)["WI"]<v["WI"],"skin raises denom")
sk0="wellIndex { kx 1e-13; ky 1e-13; dx 100; dy 100; dz 10; rw 0.1; }"
rc,so1,_=run(sk0); v0=parse(so1)
ok(math.isclose(v0["denom"],math.log(v0["r0"]/0.1),rel_tol=1e-12),"default skin 0")
skneg=sk0.replace("rw 0.1;","rw 0.1; skin -0.5;"); rc,so2,_=run(skneg); ok(rc==0 and parse(so2)["WI"]>v0["WI"],"negative skin raises WI")
# anisotropy symmetry: swapping kx<->ky and dx<->dy leaves r0 and WI unchanged
sw="wellIndex { kx 4e-13; ky 1e-13; dx 80; dy 100; dz 20; rw 0.1; skin 0.5; }"
rc,so,_=run(sw); ok(rc==0 and math.isclose(parse(so)["WI"],v["WI"],rel_tol=1e-11),"anisotropic swap invariant")
# rw larger shrinks denom and raises WI
rw2=bt.replace("rw 0.1;","rw 0.2;"); rc,so,_=run(rw2); ok(rc==0 and parse(so)["WI"]>v["WI"],"rw larger WI larger")
# refusals
bad=[("noblock","foo { rw 1; }"),
 ("unknown",bt.replace("rw 0.1;","rw 0.1; bogus 1;")),
 ("missing kx",bt.replace("kx 1e-13;","")),("missing ky",bt.replace("ky 4e-13;","")),
 ("missing dx",bt.replace("dx 100;","")),("missing dy",bt.replace("dy 80;","")),
 ("missing dz",bt.replace("dz 20;","")),("missing rw",bt.replace("rw 0.1;","")),
 ("kx zero",bt.replace("kx 1e-13;","kx 0;")),("ky neg",bt.replace("ky 4e-13;","ky -1e-13;")),
 ("dx neg",bt.replace("dx 100;","dx -1;")),("dy zero",bt.replace("dy 80;","dy 0;")),
 ("dz zero",bt.replace("dz 20;","dz 0;")),("rw zero",bt.replace("rw 0.1;","rw 0;")),
 ("rw too big",bt.replace("rw 0.1;","rw 100;")),("skin too negative",bt.replace("skin 0.5;","skin -3;")),
 ("skin kills denom",bt.replace("skin 0.5;","skin -6;"))]
for nm,t in bad:
    rc,so,se=run(t)
    ok(rc!=0 and se.strip(),f"refuse {nm}")
    R+=1
print(f"WELLINDEX checks={P} failures={F} refusals={R}")
sys.exit(1 if F else 0)
