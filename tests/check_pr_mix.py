#!/usr/bin/env python3
"""Independent stdlib checker for 5.608 PRMIX (PR mixture EOS + kij)."""
import math, subprocess, sys, tempfile, os

EXE = sys.argv[1]
BASE = sys.argv[2]
R = 8.314462618
passed = failed = 0
refusals = 0

def ok(cond, msg):
    global passed, failed
    if cond: passed += 1
    else:
        failed += 1
        print("FAIL:", msg)

def run_case(text):
    f = tempfile.NamedTemporaryFile("w", suffix=".dict", delete=False)
    try:
        f.write(text); f.close()
        p = subprocess.run([EXE, f.name], capture_output=True, text=True, timeout=20)
        return p.returncode, p.stdout, p.stderr
    finally:
        os.unlink(f.name)

def parse(text):
    out = {"comp": []}
    for line in text.splitlines():
        t = line.split()
        if len(t) < 2: continue
        if t[:2] == ["prMix:", "n"]:
            out["n"] = int(t[2]); out["T"] = float(t[4]); out["p"] = float(t[6]); out["phase"] = t[8]
        elif t[0] == "prMix" and len(t) > 1 and t[1] not in ("component", "n"):
            pass
        if t[0] == "prMix:" and len(t) > 1 and t[1] in ("a","Hres"):
            kv = t
            for i in range(1, len(kv)-1, 2):
                try: out[kv[i]] = float(kv[i+1])
                except ValueError: pass
        if t[:2] == ["prMix", "component"]:
            c = {"name": t[2]}
            for i in range(3, len(t)-1, 2): c[t[i]] = float(t[i+1])
            out["comp"].append(c)
        if t[0] == "prMix:" and len(t) > 4 and t[1] == "lnPhiMix":
            for i in range(1, len(t)-1, 2):
                try: out[t[i]] = float(t[i+1])
                except ValueError: pass
    return out

def pr_mix(T, p, comps, kij, phase="gas"):
    n = len(comps)
    ai=[]; bi=[]; dai=[]
    for c in comps:
        Tc, Pc, om = c["Tc"], c["Pc"], c["omega"]
        kap = 0.37464 + 1.54226*om - 0.26992*om*om
        m = 1.0 + kap*(1.0 - math.sqrt(T/Tc))
        ac = 0.45724*R*R*Tc*Tc/Pc
        b = 0.07780*R*Tc/Pc
        ai.append(ac*m*m); bi.append(b)
        dai.append(ac*(-m*kap/math.sqrt(T*Tc)))
    aij=[[0.0]*n for _ in range(n)]; aijp=[[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = math.sqrt(ai[i]*ai[j])
            aij[i][j] = (1.0-kij[i][j])*s
            aijp[i][j] = (1.0-kij[i][j])*(dai[i]*ai[j]+ai[i]*dai[j])/(2.0*s)
    am = sum(comps[i]["x"]*comps[j]["x"]*aij[i][j] for i in range(n) for j in range(n))
    bm = sum(comps[i]["x"]*bi[i] for i in range(n))
    dam = sum(comps[i]["x"]*comps[j]["x"]*aijp[i][j] for i in range(n) for j in range(n))
    A = am*p/(R*R*T*T); B = bm*p/(R*T)
    c2 = -(1.0-B); c1 = A-3.0*B*B-2.0*B; c0 = -(A*B-B*B-B*B*B)
    roots=[]; lo=B+1e-13; hi=max(10.0, 8*B+4)
    N=200000
    def f(z): return ((z+c2)*z+c1)*z+c0
    prev=lo; fp=f(prev)
    for k in range(1, N+1):
        z=lo+(hi-lo)*k/N; fz=f(z)
        if fp==0 or fp*fz<0:
            a,b=prev,z; fa=fp
            for _ in range(90):
                mid=0.5*(a+b); fm=f(mid)
                if fa*fm<=0: b=mid
                else: a=mid; fa=fm
            roots.append(0.5*(a+b))
        prev=z; fp=fz
    Z = max(roots) if phase=="gas" else min(roots)
    sq2=math.sqrt(2.0)
    logTerm=math.log((Z+(1+sq2)*B)/(Z+(1-sq2)*B))
    sij=[sum(comps[j]["x"]*aij[i][j] for j in range(n)) for i in range(n)]
    lnp=[bi[i]/bm*(Z-1)-math.log(Z-B)-A/(2*sq2*B)*(2*sij[i]/am-bi[i]/bm)*logTerm for i in range(n)]
    Hres=R*T*(Z-1)+(T*dam-am)/(2*sq2*bm)*logTerm
    Sres=R*math.log(Z-B)+dam/(2*sq2*bm)*logTerm
    lnmix=sum(comps[i]["x"]*lnp[i] for i in range(n))
    return dict(a=am,b=bm,dAdT=dam,A=A,B=B,Z=Z,Hres=Hres,Sres=Sres,lnPhiMix=lnmix,
                lnPhi=lnp,bi=bi,ai=ai,sij=sij,v=Z*R*T/p)

def mk(txt):
    return txt

base_txt = open(BASE).read()
rc, so, se = run_case(base_txt)
ok(rc==0, "base exits 0")
v = parse(so)
comps=[{"Tc":190.564,"Pc":4.5992e6,"omega":0.01142,"x":0.7},
       {"Tc":305.322,"Pc":4.8722e6,"omega":0.0995,"x":0.3}]
kij=[[0.0,0.002],[0.002,0.0]]
r = pr_mix(250,3e6,comps,kij)
for key in ("a","b","dAdT","A","B","Z","Hres","Sres","lnPhiMix"):
    ok(math.isclose(v[key], r[key], rel_tol=1e-10, abs_tol=1e-13), f"base {key}: {v[key]} vs {r[key]}")
ok(abs(v["relPError"]) < 1e-12, "pressure residual")
ok(abs(v["zResidual"]) < 1e-12, "cubic residual")
ok(math.isclose(v["v"], r["v"], rel_tol=1e-10), "molar volume")
ok(len(v["comp"])==2, "two component lines")
for i,c in enumerate(v["comp"]):
    ok(math.isclose(c["lnPhii"], r["lnPhi"][i], rel_tol=1e-10), f"lnPhi comp {i}")
    ok(math.isclose(c["sumXaij"], r["sij"][i], rel_tol=1e-10), f"sumXaij {i}")
    ok(math.isclose(c["bi"], r["bi"][i], rel_tol=1e-10), f"bi {i}")
ok(math.isclose(v["lnPhiMix"], v["lnPhiMixDirect"], rel_tol=1e-12), "Gibbs-Duhem lnPhiMix identity")
ok(abs(sum(c["x"]*c["lnPhii"] for c in v["comp"]) - v["lnPhiMix"]) < 1e-12, "weighted lnPhi")

# kij off -> am larger by mixing term, fugacity changes
t0 = base_txt.replace("kij ( 0 0.002 0.002 0 );", "")
rc,so,se = run_case(t0); ok(rc==0, "no kij runs")
v0=parse(so); r0=pr_mix(250,3e6,comps,[[0,0],[0,0]])
ok(math.isclose(v0["a"], r0["a"], rel_tol=1e-10), "no-kij a")
ok(v0["a"] > v["a"], "positive kij reduces a")
ok(math.isclose(v["a"], v0["a"] - 2*0.7*0.3*0.002*math.sqrt(r["ai"][0]*r["ai"][1]), rel_tol=1e-10), "explicit kij mixing term")

# pure component reduces to single-fluid PR
pure_txt = """prMix { T 300; p 1e5; components { methane { Tc 190.564; Pc 4.5992e6; omega 0.01142; x 1.0; } } }"""
rc,so,se = run_case(pure_txt); ok(rc==0, "pure runs")
vp=parse(so)
rp=pr_mix(300,1e5,[comps[0]|{"x":1.0}],[[0.0]])
for key in ("a","b","Z","lnPhiMix","Hres","Sres"):
    ok(math.isclose(vp[key], rp[key], rel_tol=1e-10), f"pure {key}")
ok(math.isclose(vp["comp"][0]["lnPhii"], rp["lnPhi"][0], rel_tol=1e-10), "pure lnPhi")

# liquid root below gas root when two roots exist
liq_txt = base_txt.replace("T 250;", "T 200;").replace("p 3e6;", "p 1e6;").replace("phase gas;","phase liquid;")
rc1,so1,_ = run_case(liq_txt.replace("phase liquid;","phase gas;")); rc2,so2,_ = run_case(liq_txt)
ok(rc1==0 and rc2==0, "gas/liquid both run")
vg=parse(so1); vl=parse(so2)
ok(vl["Z"] < vg["Z"], "liquid Z below gas Z")
rl=pr_mix(200,1e6,comps,kij,"liquid")
ok(math.isclose(vl["Z"], rl["Z"], rel_tol=1e-9), "liquid Z reference")

# low-pressure virial limit: Bmix = sum xi xj (bij - aij/RT), lnPhi_i -> (2 sum xj Bij - Bmix) P/RT
low_txt = base_txt.replace("p 3e6;", "p 1000;")
rc,so,_ = run_case(low_txt); ok(rc==0, "low p runs")
vlp=parse(so)
Bij=[[0.5*(r["bi"][i]+r["bi"][j])-r["ai"][i] if False else 0.5*(r["bi"][i]+r["bi"][j])-(1-kij[i][j])*math.sqrt(r["ai"][i]*r["ai"][j])/(R*250) for j in range(2)] for i in range(2)]
Bmix=sum(comps[i]["x"]*comps[j]["x"]*Bij[i][j] for i in range(2) for j in range(2))
for i in range(2):
    lnlim=(2*sum(comps[j]["x"]*Bij[i][j] for j in range(2))-Bmix)*1000/(R*250)
    ok(abs(vlp["comp"][i]["lnPhii"]-lnlim) < 2e-4, f"low-p virial lnPhi {i}")
ok(abs(vlp["Z"] - (1.0 + Bmix*1000/(R*250))) < 2e-4, "low-p Z virial")

# composition rename/order invariance
swapped = """prMix
{
    T 250; p 3e6; phase gas;
    components
    {
        ethane  { Tc 305.322; Pc 4.8722e6; omega 0.0995;  x 0.3; }
        methane { Tc 190.564; Pc 4.5992e6; omega 0.01142; x 0.7; }
    }
    kij ( 0 0.002 0.002 0 );
}"""
rc,so,_ = run_case(swapped); ok(rc==0, "swapped runs")
vs=parse(so)
ok(math.isclose(vs["a"], v["a"], rel_tol=1e-10), "order invariant a")
ok(math.isclose(vs["comp"][1]["lnPhii"], v["comp"][0]["lnPhii"], rel_tol=1e-10), "order maps methane lnPhi")

# pressure/temperature response
hot = base_txt.replace("T 250;", "T 320;")
rc,so,_ = run_case(hot); ok(rc==0 and parse(so)["a"] < v["a"], "a decreases with T")
hiP = base_txt.replace("p 3e6;", "p 6e6;")
rc,so,_ = run_case(hiP); ok(rc==0 and parse(so)["Z"] < v["Z"], "Z decreases with p")

# refusals
bad_cases = []
def add(name, txt): bad_cases.append((name, txt))
add("no block", "foo { T 250; }")
add("unknown top key", base_txt.replace("prMix", "prMix", 1).replace("    T 250;", "    T 250; bogus 1;"))
add("missing T", base_txt.replace("T 250;", ""))
add("missing p", base_txt.replace("p 3e6;", ""))
add("bad phase", base_txt.replace("phase gas;", "phase solid;"))
add("T zero", base_txt.replace("T 250;", "T 0;"))
add("p negative", base_txt.replace("p 3e6;", "p -1;"))
add("no components", "prMix { T 250; p 3e6; }")
add("empty components", "prMix { T 250; p 3e6; components { } }")
add("missing Tc", base_txt.replace("Tc 190.564; ", ""))
add("missing Pc", base_txt.replace("Pc 4.5992e6; ", ""))
add("missing omega", base_txt.replace("omega 0.01142; ", ""))
add("missing x", base_txt.replace("x 0.7; ", ""))
add("component unknown key", base_txt.replace("x 0.7;", "x 0.7; z 1;"))
add("Tc negative", base_txt.replace("Tc 190.564;", "Tc -190;"))
add("Pc zero", base_txt.replace("Pc 4.5992e6;", "Pc 0;"))
add("omega too big", base_txt.replace("omega 0.01142;", "omega 2;"))
add("x negative", base_txt.replace("x 0.7;", "x -0.1;"))
add("sum x not 1", base_txt.replace("x 0.7;", "x 0.9;"))
add("kij wrong size", base_txt.replace("kij ( 0 0.002 0.002 0 );", "kij ( 0 0.002 0 );"))
add("kij non-symmetric", base_txt.replace("kij ( 0 0.002 0.002 0 );", "kij ( 0 0.01 0.002 0 );"))
add("kij nonzero diag", base_txt.replace("kij ( 0 0.002 0.002 0 );", "kij ( 0.1 0.002 0.002 0 );"))
add("kij too large", base_txt.replace("kij ( 0 0.002 0.002 0 );", "kij ( 0 1.5 1.5 0 );"))
add("kij not numeric", base_txt.replace("kij ( 0 0.002 0.002 0 );", "kij ( a b c d );"))
add("missing Pc one", base_txt.replace("Pc 4.8722e6; ", ""))
add("nan-ish omega", base_txt.replace("omega 0.0995;", "omega -1.5;"))
for name, txt in bad_cases:
    rc,so,se = run_case(txt)
    ok(rc != 0 and len(se.strip()) > 0, f"refusal {name}: rc={rc} err={se.strip()[:80]}")
    refusals += (rc != 0)

# the base kij case also has length 4; ensure no silent acceptance in good runs
ok(refusals >= 20, "at least 20 refusals")
print(f"PRMIX checks={passed} failures={failed} refusals={refusals}")
sys.exit(1 if failed else 0)
