#!/usr/bin/env python3
"""5.659 (P1-11/P1-14/P1-17): DPM continuous daughters + multi-step soft-sphere
DEM, Peng-Robinson phase arms in VOF/VOF-comp/Euler-Euler, curved-surface prism
layers and the monolithic non-conforming Schur solve.
usage: check_p1_pr_dpm_mesh_659.py <vof> <vofcomp> <ee> <dpm> <prism> <nonconf> <vofDroplet.dict> <ee.dict>"""
import math, os, re, shutil, subprocess, sys, tempfile
VOF, VOFCOMP, EE, DPM, PRISM, NONCONF, VOF_CASE, EE_CASE = map(os.path.abspath, sys.argv[1:9])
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
            got[name] = open(os.path.join(d, name)).read() if os.path.exists(os.path.join(d, name)) else None
        return r.returncode, r.stdout + r.stderr, got
    finally:
        shutil.rmtree(d, ignore_errors=True)

PR = "pr { T 300; p 1e5; Tc 304.13; Pc 7.3773e6; omega 0.22394; M 0.0440098; cpA 22.26; cpB 0.05981; }"

# ---- P1-17: vofComp authoritative Wood + Peng-Robinson arm ----
rc, out, _ = run(VOFCOMP, "vofComp { alpha 0.4; p 1e5; " + PR + " }\n")
m = re.search(r"vofComp: eos pengRobinson alpha (" + F + r") rhoL (" + F + r") rhoG (" + F + r") cL (" + F + r") cG (" + F + r") p (" + F + ")", out)
m2 = re.search(r"vofComp: rhoMix (" + F + r") compressibility (" + F + r") bulkModulus (" + F + r") soundSpeed (" + F + ")", out)
ok = rc == 0 and m is not None and m2 is not None
if ok:
    al, rl, rg, cl, cg, p = map(float, m.groups())
    rho, beta, bulk, c = map(float, m2.groups())
    check("vofComp PR arm prices positive states", all(v > 0 for v in (rl, rg, cl, cg)))
    check("vofComp Wood closure matches independent formula",
          abs(rho - (al * rl + (1 - al) * rg)) < 1e-9 * max(rho, 1)
          and abs(beta - (al / (rl * cl * cl) + (1 - al) / (rg * cg * cg))) < 1e-7 * beta
          and abs(bulk * beta - 1.0) < 1e-9 and abs(c - 1.0 / math.sqrt(rho * beta)) < 1e-8 * c)
else:
    check("vofComp PR arm runs", False, f"rc={rc}")

rc, out, _ = run(VOFCOMP, "vofComp { alpha 0.4; p 1e5; rhoL 1000; " + PR + " }\n")
check("refuse vofComp PR + explicit phase conflict", rc != 0 and "conflict" in out, f"rc={rc}")
if rc != 0: refused += 1

wood = "vofComp { alpha 0.25; p 1e5; rhoL 1000; rhoG 2; cL 1500; cG 340; }\n"
rc, out, _ = run(VOFCOMP, wood)
m = re.search(r"vofComp: eos wood alpha (" + F + r") rhoL (" + F + r") rhoG (" + F + r") cL (" + F + r") cG (" + F + r")", out)
check("vofComp Wood arm still logs explicit properties", rc == 0 and m is not None)
rc, out, _ = run(VOFCOMP, "vofComp { alpha 2; p 1e5; rhoL 1000; rhoG 2; cL 1500; cG 340; }\n")
check("refuse vofComp alpha out of range", rc != 0)

# ---- P1-17: field VOF app with compressible.pr ----
vof_text = open(VOF_CASE).read() + "\ncompressible { " + PR + " }\n"
rc, out, _ = run(VOF, vof_text)
m = re.search(r"vof compressible: rhoL (" + F + r") rhoG (" + F + r") cL (" + F + r") cG (" + F + r") eos pengRobinson", out)
m2 = re.search(r"vof compressible: betaK \[" + F + r", (" + F + r")\]", out)
check("field VOF runs on Peng-Robinson compressible arm",
      rc == 0 and m is not None and m2 is not None and all(float(x) > 0 for x in m.groups())
      and float(m2.group(1)) > 0, f"rc={rc} rho={m.groups() if m else None} betaK={m2.group(1) if m2 else None}")
rc, out, _ = run(VOF, open(VOF_CASE).read() + "\ncompressible { rhoL 1000; " + PR + " }\n")
check("refuse field VOF compressible.pr + explicit properties", rc != 0 and "conflict" in out, f"rc={rc}")
if rc != 0: refused += 1

# ---- P1-17: Euler-Euler fluid.pr arm ----
ee = open(EE_CASE).read()
ee = re.sub(r"fluid\s*\{[^}]*\}", "fluid { " + PR + " muG 1.8e-5; muL 1.0e-3; }", ee, count=1)
ee = re.sub(r"steps\s+\d+;", "steps 1;", ee)
rc, out, _ = run(EE, ee)
m = re.search(r"eulerEuler: pr phase arm T (" + F + r") p (" + F + r") rhoG (" + F + r") rhoL (" + F + r") cG (" + F + r") cL (" + F + ")", out)
check("Euler-Euler field run on PR fluid arm",
      rc == 0 and m is not None and all(float(x) > 0 for x in m.groups()) and "nan" not in out.lower(),
      f"rc={rc} m={m.groups() if m else None}")
rc, out, _ = run(EE, ee.replace("muG 1.8e-5;", "rhoG 1.2; rhoL 998; muG 1.8e-5;"))
check("refuse Euler-Euler fluid.pr + explicit phase densities", rc != 0 and ("conflict" in out or "explicit phase" in out), f"rc={rc}")
if rc != 0: refused += 1

# ---- P1-11: DPM continuous daughter trajectories + multi-step DEM ----
dpm_case = """block { min (0 0 0); max (1 0.2 0.1); cells (10 4 1);
 xmin { name inlet; type inlet; } xmax { name outlet; type outlet; }
 ymin { name bottom; type wall; } ymax { name top; type wall; }
 zmin { name front; type symmetry; } zmax { name back; type symmetry; } }
nu 1e-5;
patches { inlet { U (0.1 0 0); UType fixedValue; pType zeroGradient; }
 outlet { UType zeroGradient; p 0; pType fixedValue; }
 bottom { U (0 0 0); UType fixedValue; pType zeroGradient; }
 top { U (0 0 0); UType fixedValue; pType zeroGradient; } }
initial { U (0.1 0 0); }
schemes { ddt steady; div upwind; laplacian corrected; grad corrected; }
simple { maxIterations 1; continuityTol 1e9; pcorrTol 1e9; momentumTol 1e9; relaxU 0.5; relaxP 0.1; pRelaxStart 0.05; }
dpm { dt 1e-5; maxSteps 1; carrierRho 1000; gravity (0 0 0); drag schillerNaumann;
 reportEvery 1; traceId 0; traceSteps 0;
 population { breakupWe 0.001; surfaceTension 0.07; coalescenceKernel 0; demStiffness 1;
   demRestitution 1; continuousBreakup true; continuousSteps 3; demSteps 4; }
 stream0 { point (0.05 0.1 0.05); velocity (0 0 0); diameter 1e-3; density 2500; count 1; }
 stream1 { point (0.05 0.1 0.05); velocity (0 0 0); diameter 2e-3; density 2500; count 1; }
}
"""
rc, out, _ = run(DPM, dpm_case)
m = re.search(r"dpm population: breakup (\d+) coalescence (\d+) demContacts (\d+) demMaxOverlap (" + F + r") pbmQuadrature (\d)", out)
ma = re.search(r"dpm population advanced: continuousSplits (\d+) demSubSteps (\d+)", out)
pm = re.search(r"dpm pbm moments: M0 (" + F + r") M1 (" + F + r") M2 (" + F + r") M3 (" + F + ")", out)
check("DPM advanced population run reports summary", rc in (0, 1) and m is not None and ma is not None,
      f"rc={rc} m={m.groups() if m else None} adv={ma.groups() if ma else None}")
if ma and m:
    check("continuous breakup spawns daughter trajectories", int(ma.group(1)) > 0 and int(m.group(1)) > 2,
          f"splits={ma.group(1)} breakup={m.group(1)}")
    check("multi-step soft-sphere DEM performs substeps per contact",
          int(ma.group(2)) > 0 and int(ma.group(2)) % 4 == 0 and int(m.group(3)) > 0,
          f"substeps={ma.group(2)} contacts={m.group(3)}")
check("DPM PBM moment quadrature remains populated", pm is not None)
rc, out, _ = run(DPM, dpm_case.replace("demSteps 4;", "demSteps 0;"))
check("refuse demSteps 0", rc != 0 and "demSteps" in out, f"rc={rc}")
if rc != 0: refused += 1

# ---- P1-14: curved-surface triangular prism layers ----
surf = "prism { firstHeight 0.01; growthRatio 1.2; nLayers 3; output surf.msh;\n surface { vertices (0 0 0 1 0 0 0 1 0 0 0 1); triangles (0 1 2 0 1 3 1 2 3 0 2 3); } }\n"
rc, out, got = run(PRISM, surf, ["surf.msh"])
mesh = got.get("surf.msh") or ""
m = re.search(r"prism surface: vertices 4 triangles 4 prisms 12 thickness (" + F + ")", out)
check("curved-surface prism generator writes 12 prisms", rc == 0 and m is not None and float(m.group(1)) > 0.036, f"rc={rc}")
check("surface prism Gmsh file is v2.2 with nodes/elements",
      mesh.startswith("$MeshFormat") and "2.2 0 8" in mesh and "$Nodes" in mesh and "$Elements" in mesh
      and re.search(r"16\s*$", mesh.split("$Nodes")[1].split("$EndNodes")[0].splitlines()[1] if "$Nodes" in mesh else "") is not None,
      "")
check("surface prism Gmsh counts 12 elements", "12" in mesh.split("$Elements")[1].split("$EndElements")[0].splitlines()[1] if "$Elements" in mesh else False)
rc, out, _ = run(PRISM, "prism { firstHeight 0; growthRatio 1.2; nLayers 3; surface { vertices (0 0 0); triangles (0 0 0); } }\n")
check("refuse malformed surface prism input", rc != 0)
if rc != 0: refused += 1

# ---- P1-14: monolithic non-conforming Schur complement ----
nc = """nonConforming { coarseCount 4;
 coarse (1 0.8 0.6 0.4); fine (1 0.9 0.8 0.7 0.6 0.5 0.4 0.3);
 solve true; schur true; leftValue 1; rightValue 0; tol 1e-10; maxIter 200; }
"""
rc, out, _ = run(NONCONF, nc)
m = re.search(r"nonConforming solver: iterations (\d+) converged (\d+) jump (" + F + r") residual (" + F + r") schur 1", out)
check("non-conforming Schur solve converges monolithically",
      rc == 0 and m is not None and int(m.group(2)) == 1 and float(m.group(4)) < 1e-8,
      f"rc={rc} m={m.groups() if m else None}")
rc, out, _ = run(NONCONF, nc.replace("schur true;", "schur false;"))
m2 = re.search(r"nonConforming solver: iterations (\d+) converged (\d+) jump (" + F + r") residual (" + F + r") schur 0", out)
check("non-conforming alternating trace still converges", rc == 0 and m2 is not None and int(m2.group(2)) == 1, f"rc={rc}")
if m and m2:
    check("Schur and trace iterations agree to tolerance",
          abs(float(m.group(3)) - float(m2.group(3))) < 1e-9 and abs(float(m.group(4)) - float(m2.group(4))) < 1e-9)
rc, out, _ = run(NONCONF, nc.replace("fine (1 0.9 0.8 0.7 0.6 0.5 0.4 0.3)", "fine (1 0.9 0.8)"))
check("refuse non-conforming fine/coarse length mismatch", rc != 0 and "fine length" in out, f"rc={rc}")
if rc != 0: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
