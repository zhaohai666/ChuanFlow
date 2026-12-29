#!/usr/bin/env python3
"""5.659 (P1-9/P1-10/P1-11/P1-14/P1-18): solver diagnostics, wall-function
families, mesh-quality gate, field PBM transport and 3D acoustic time sampling
in the main SIMPLE/PISO solvers.
usage: check_p1_diag_acoustics_659.py <simple> <piso> <poiseuille.dict> <startedChannel.dict>"""
import os, re, shutil, subprocess, sys, tempfile
SIMPLE, PISO, POISE, STARTED = map(os.path.abspath, sys.argv[1:5])
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def run(binary, text, files=None):
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "case.dict"); open(p, "w").write(text)
        r = subprocess.run([binary, "case.dict"], capture_output=True, text=True, cwd=d, timeout=120)
        got = {}
        for name in (files or []):
            fp = os.path.join(d, name)
            got[name] = open(fp).read() if os.path.exists(fp) else None
        return r.returncode, r.stdout + r.stderr, got, d
    finally:
        pass  # caller reads files before cleanup; temp dirs kept simple

def cleanup(d):
    shutil.rmtree(d, ignore_errors=True)

base_simple = open(POISE).read()
base_simple = base_simple.replace("vtk out_poiseuille.vtu;", "vtk out.vtu;")

diag_block = """
version true;
yPlus true;
errorEstimate { field U; }
forceCoeffs { patches (bottom top); rho 1; aRef 1; freestream (0.1 0 0); liftDir (0 1 0); }
adaptiveDt { maxCo 0.5; minDt 0.001; maxDt 1; maxIncrease 1.5; }
meshQuality { maxNonOrthoDeg 70; minVolume 1e-12; maxVolumeRatio 1000; abort true; }
pbmTransport { diffusivity 1e-4; d0 1e-4; alpha0 0.01; J 0; breakage 0; nFrag 2; dt 0.001; steps 2; }
turbulence { model kEpsilon; wallFunctionFamily scalable; }
"""
text = base_simple.replace("nu 0.01;", "nu 0.01;\n" + diag_block)
rc, out, got, d = run(SIMPLE, text, ["out.vtu"])
vtk = got["out.vtu"] or ""
check("simple diagnostics run succeeds", rc == 0 and "SIMPLE done" in out, f"rc={rc}")
check("version diagnostic reports ChuanFlow", "version: ChuanFlow" in out)
m = re.search(r"adaptiveDt: finalCo (" + F + r") maxCo (" + F + r") suggestedDt (" + F + ")", out)
check("adaptiveDt reports Co and next dt", m is not None and float(m.group(1)) > 0 and float(m.group(3)) > 0,
      f"m={m.groups() if m else None}")
m = re.search(r"errorEstimate field=U mean (" + F + r") p95 (" + F + r") max (" + F + ")", out)
check("errorEstimate field U is finite and non-negative", m is not None and float(m.group(3)) >= 0, str(m.groups() if m else None))
m = re.search(r"forceCoeffs patch bottom Cd (" + F + r") Cl (" + F + r") Fx (" + F + r") Fy (" + F + r")", out)
check("forceCoeffs integrates bottom wall", m is not None and float(m.group(4)) > 0, str(m.groups() if m else None))
m = re.search(r"yPlus: faces (\d+) mean (" + F + r") max (" + F + ")", out)
check("yPlus field diagnostic finite", m is not None and int(m.group(1)) > 0 and float(m.group(3)) > 0,
      str(m.groups() if m else None))
m = re.search(r"pbmTransport: steps 2 M0 integral (" + F + r") M1 initial (" + F + r") final (" + F + r") massError (" + F + ")", out)
check("spatial PBM transports M0..M3 with bounded mass error",
      m is not None and float(m.group(1)) > 0 and float(m.group(2)) > 0 and float(m.group(4)) < 1e-9,
      str(m.groups() if m else None))
for field in ["yPlus", "wallShear", "errorIndicator", "M0", "M1", "M2", "M3"]:
    check(f"simple VTK carries {field}", f'Name="{field}"' in vtk)
cleanup(d)
check("scalable wall family reported", "wallFunctionFamily=scalable" in out)

for fam in ["standard", "enhanced", "scalable", "nonEquilibrium"]:
    t = base_simple.replace("nu 0.01;", "nu 0.01;\nturbulence { model kEpsilon; wallFunctionFamily " + fam + "; }\nyPlus true;")
    rc, out, _, d = run(SIMPLE, t)
    m = re.search(r"turbulence: u_tau=(" + F + r") y\+ mean=(" + F + r") max=(" + F + ") wallFunctionFamily=([A-Za-z]+)", out)
    ok = (rc == 0 and "SIMPLE done" in out and m is not None and m.group(4) == fam
          and float(m.group(1)) > 0 and float(m.group(2)) > 0 and "nan" not in out.lower())
    check(f"wallFunctionFamily {fam} drives field wall layer", ok, f"rc={rc} m={m.groups() if m else None}")
    cleanup(d)

# bad family and mesh-quality abort refusal
bad_fam = base_simple.replace("nu 0.01;", "nu 0.01;\nturbulence { model kEpsilon; wallFunctionFamily bogus; }")
rc, out, _, d = run(SIMPLE, bad_fam)
check("refuse unknown wallFunctionFamily", rc != 0 and "wallFunctionFamily" in out, f"rc={rc}")
if rc != 0: refused += 1
cleanup(d)

bad_mq = base_simple.replace("nu 0.01;", "nu 0.01;\nmeshQuality { maxNonOrthoDeg 70; minVolume 100; maxVolumeRatio 1000; abort true; }")
rc, out, _, d = run(SIMPLE, bad_mq)
check("refuse mesh failing meshQuality minVolume", rc != 0 and "meshQuality" in out, f"rc={rc}")
if rc != 0: refused += 1
cleanup(d)

# PISO transient with diagnostics, adaptive dt, time output and acoustics sampling
piso = open(STARTED).read()
piso = re.sub(r"endTime\s+[0-9.eE+-]+;", "endTime 0.008;", piso)
piso = piso.replace("vtk out_started_channel.vtu;", "vtk out.vtu;")
piso = piso.replace("nu 0.01;", """nu 0.01;
version true;
yPlus true;
errorEstimate { field p; }
forceCoeffs { patches (bottom top); rho 1; aRef 1; freestream (0.1 0 0); liftDir (0 1 0); }
adaptiveDt { maxCo 0.5; minDt 0.0005; maxDt 0.01; maxIncrease 1.2; }
meshQuality { maxNonOrthoDeg 70; minVolume 1e-12; maxVolumeRatio 1000; abort true; }
outputTime { interval 0.004; directory post; }
acoustics { probes (0.5 0.1 0.05 0.2 0.15 0.05); observers (5 0 0); c 343; rho0 1.2; referencePressure 2e-5; output post/acoustics; sampleStride 1; fwh true; quadrupole true; broadband true; }
turbulence { model kOmegaSST; wallFunctionFamily enhanced; }
""")
rc, out, got, d = run(PISO, piso, ["post/t_000000.vtu", "post/t_000001.vtu", "post/acoustics/probe_0.csv",
                                    "post/acoustics/probe_1.csv", "post/acoustics/observer_0.csv", "post/acoustics/sources.csv", "out.vtu"])
check("piso diagnostics run succeeds", rc == 0 and "piso done" in out, f"rc={rc}")
check("piso version diagnostic", "version: ChuanFlow" in out)
m = re.search(r"acoustics: samples (\d+) fwhRms (" + F + r") quadRms (" + F + r") broadbandSPL (" + F + r") peakFreq (" + F + ")", out)
check("acoustics samples flow history and reports FWH/quad/broadband",
      m is not None and int(m.group(1)) == 4 and all(re.match(r"^[-+0-9.eE]+$", m.group(i)) for i in range(2, 6)),
      str(m.groups() if m else None))
for fn in ["post/t_000000.vtu", "post/t_000001.vtu", "post/acoustics/probe_0.csv",
           "post/acoustics/probe_1.csv", "post/acoustics/observer_0.csv", "post/acoustics/sources.csv"]:
    check(f"piso wrote {fn}", got.get(fn) is not None and len(got[fn]) > 0)
if got.get("post/acoustics/sources.csv"):
    lines = [l for l in got["post/acoustics/sources.csv"].strip().splitlines() if l]
    check("acoustic sources.csv has header + 4 samples", len(lines) == 5, f"lines={len(lines)}")
if got.get("post/acoustics/probe_0.csv"):
    lines = [l for l in got["post/acoustics/probe_0.csv"].strip().splitlines() if l]
    check("acoustic probe_0.csv has header + 4 samples", len(lines) == 5, f"lines={len(lines)}")
m = re.search(r"adaptiveDt: final dt (" + F + r") maxCo (" + F + ")", out)
check("piso adaptiveDt updated time step", m is not None and float(m.group(1)) > 0, str(m.groups() if m else None))
m = re.search(r"forceCoeffs: timeAvg samples (\d+) time (" + F + ") Cd (" + F + r") Cl (" + F + ")", out)
check("piso time-averaged forceCoeffs", m is not None and int(m.group(1)) == 4, str(m.groups() if m else None))
check("piso errorEstimate reported", "errorEstimate field=p mean" in out)
check("piso yPlus reported", re.search(r"yPlus: faces (\d+) mean (" + F + ") max (" + F + ")", out) is not None)
check("piso VTK carries wall fields", 'Name="yPlus"' in (got.get("out.vtu") or "") and 'Name="wallShear"' in (got.get("out.vtu") or ""))
cleanup(d)

bad_ac = piso.replace("observers (5 0 0)", "observers (0 0 0)")
rc, out, _, d = run(PISO, bad_ac)
check("refuse acoustic observer at origin", rc != 0 and "acoustics" in out, f"rc={rc}")
if rc != 0: refused += 1
cleanup(d)

bad_pmq = piso.replace("minVolume 1e-12", "minVolume 100")
rc, out, _, d = run(PISO, bad_pmq)
check("refuse piso mesh failing meshQuality", rc != 0 and "meshQuality" in out, f"rc={rc}")
if rc != 0: refused += 1
cleanup(d)

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
