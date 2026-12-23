#!/usr/bin/env python3
import math, subprocess, sys, tempfile, os
EXE,BASE=sys.argv[1],sys.argv[2]
P=F=0;R=0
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
            try:
                if t[i] in ("accepted","rejected","steps"):
                    d[t[i]]=int(t[i+1])
                else:d[t[i]]=float(t[i+1])
            except:pass
    return d
bt=open(BASE).read(); rc,so,se=run(bt); ok(rc==0,"base rc"); v=parse(so)
ok(v["tFinal"]==1.0 or abs(v["tFinal"]-1)<1e-12,"tFinal")
ok(v["accepted"]+v["rejected"]==v["steps"],"step accounting")
ok(v["relError"]<2e-5,"base accuracy")
ok(v["maxErrRatio"]<=1.0+1e-12,"err ratio bounded")
ok(v["rejected"]>=1,"base has rejection")
# exact solution anchor lambda=0 => u=u0 constant
z="adaptiveDt { lambda 0; tEnd 1; dtInit 0.1; dtMin 1e-4; dtMax 0.2; atol 1e-9; rtol 1e-6; u0 2.5; }"
rc,so,_=run(z); ok(rc==0,"zero lambda rc"); vz=parse(so)
ok(abs(vz["uFinal"]-2.5)<1e-14 and vz["rejected"]==0,"zero lambda exact")
# growth: lambda=+1 exact e; error bounded; accepted steps reasonable
g=bt.replace("lambda -2.0;","lambda 1.0;"); rc,so,_=run(g); ok(rc==0,"growth rc"); vg=parse(so)
ok(abs(vg["uFinal"]-math.e)/math.e<2e-5,"growth exact e")
# tiny rtol -> more steps and smaller error
t=bt.replace("rtol 1e-5;","rtol 1e-8;").replace("atol 1e-7;","atol 1e-10;")
rc,so,_=run(t); ok(rc==0,"tight rc"); vt=parse(so)
ok(vt["steps"]>v["steps"],"tight rtol more steps")
ok(vt["relError"]<v["relError"]+1e-12,"tight improves accuracy")
# loose tolerance -> fewer steps
lo=bt.replace("rtol 1e-5;","rtol 1e-3;").replace("atol 1e-7;","atol 1e-5;")
rc,so,_=run(lo); ok(rc==0 and parse(so)["steps"]<v["steps"],"loose rtol fewer steps")
# dtMax clamp: smaller dtMax -> more steps
c=bt.replace("dtMax 0.1;","dtMax 0.0005;").replace("dtInit 0.05;","dtInit 0.00025;"); rc,so,_=run(c); ok(rc==0 and parse(so)["steps"]>v["steps"],"dtMax controls steps")
# safety smaller -> more steps
s=bt.replace("rtol 1e-5;","rtol 1e-5; safety 0.5;")
rc,so,_=run(s); ok(rc==0 and parse(so)["steps"]>v["steps"],"safety changes steps")
# custom u0 linearity
u="adaptiveDt { lambda -2; tEnd 1; dtInit 0.05; dtMin 1e-5; dtMax 0.1; atol 1e-7; rtol 1e-5; u0 3; }"
rc,so,_=run(u); ok(rc==0 and abs(parse(so)["uFinal"]-3*v["uFinal"])<1e-6*abs(3*v["uFinal"]),"u0 scaling")
# u0 negative no crash
un=u.replace("u0 3;","u0 -3;"); rc,so,_=run(un); ok(rc==0 and abs(parse(so)["uFinal"]+3*v["uFinal"])<1e-6*abs(3*v["uFinal"]),"u0 negative scaling")
# refusals
bad=[("noblock","foo { lambda 1; }"),
 ("unknown",bt.replace("lambda -2.0;","lambda -2.0; bogus 1;")),
 ("no lambda",bt.replace("lambda -2.0;","")),("no tEnd",bt.replace("tEnd 1.0;","")),
 ("no dtInit",bt.replace("dtInit 0.05;","")),("no dtMin",bt.replace("dtMin 1e-5;","")),
 ("no dtMax",bt.replace("dtMax 0.1;","")),("no atol",bt.replace("atol 1e-7;","")),
 ("no rtol",bt.replace("rtol 1e-5;","")),
 ("tEnd zero",bt.replace("tEnd 1.0;","tEnd 0;")),("dtInit zero",bt.replace("dtInit 0.05;","dtInit 0;")),
 ("dtMin neg",bt.replace("dtMin 1e-5;","dtMin -1;")),("dtMax<dtMin",bt.replace("dtMax 0.1;","dtMax 1e-6;")),
 ("dtInit>dtMax",bt.replace("dtInit 0.05;","dtInit 0.2;")),("atol zero",bt.replace("atol 1e-7;","atol 0;")),
 ("rtol neg",bt.replace("rtol 1e-5;","rtol -1;")),("safety 0",bt.replace("rtol 1e-5;","rtol 1e-5; safety 0.0;")),
 ("maxSteps small",bt.replace("dtMax 0.1;","dtMax 0.1; maxSteps 2;")),
 ("dtMax zero",bt.replace("dtMax 0.1;","dtMax 0;")),("bad u0",bt.replace("dtInit 0.05;","dtInit 0.05; u0 abc;"))]
# safety 0 case needs replacement

for nm,t in bad:
    rc,so,se=run(t); ok(rc!=0 and se.strip(),f"refuse {nm}: {se.strip()[:60]}"); R+=1
print(f"ADAPDT checks={P} failures={F} refusals={R}")
sys.exit(1 if F else 0)
