#!/usr/bin/env python3
"""5.659 (P1-15/P1-16): general 3D structural dynamics, conforming polyhedral
AMR, distributed multiphysics (alpha/T/k/eps/p-rho) and parallel non-conforming
interface coupling over MPI.
usage: check_p1_struct_mpi_659.py <structure> <polyamr> [<mpiNonConf> <mpiPhysics> <mpiexec>]
The two-argument form runs the serial legs only (structure + polyhedral AMR);
the five-argument form additionally runs the distributed MPI legs. This keeps
the serial coverage registered on machines without an MPI toolchain (5.660)."""
import math, os, re, shutil, subprocess, sys, tempfile
_args = sys.argv[1:]
if len(_args) == 5:
    STRUCT, POLYAMR, MPINC, MPIPHYS, MPIEXEC = map(os.path.abspath, _args)
elif len(_args) == 2:
    STRUCT, POLYAMR = map(os.path.abspath, _args)
    MPINC = MPIPHYS = MPIEXEC = None
else:
    sys.exit("usage: check_p1_struct_mpi_659.py <structure> <polyamr> "
             "[<mpiNonConf> <mpiPhysics> <mpiexec>]")
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def run(cmd, text=None, files=None):
    d = tempfile.mkdtemp()
    try:
        if text is not None:
            p = os.path.join(d, "case.dict"); open(p, "w").write(text)
            if "case.dict" not in cmd:
                cmd = list(cmd) + ["case.dict"]
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=d, timeout=180)
        got = {}
        for name in (files or []):
            got[name] = open(os.path.join(d, name)).read() if os.path.exists(os.path.join(d, name)) else None
        return r.returncode, r.stdout + r.stderr, got
    finally:
        shutil.rmtree(d, ignore_errors=True)

def block(nx=3, ny=1, nz=1):
    return f"""block {{
 min (0 0 0); max (1 0.2 0.1); cells ({nx} {ny} {nz});
 xmin {{ name xmin; type wall; }} xmax {{ name xmax; type wall; }}
 ymin {{ name ymin; type wall; }} ymax {{ name ymax; type wall; }}
 zmin {{ name zmin; type symmetry; }} zmax {{ name zmax; type symmetry; }}
}}
"""

# ---- P1-16: general 3D linear structural dynamics ----
def structure_case(E=1e6, force="bodyForce (0 -100 0);", extra="", vtk=True):
    return block() + f"""structure {{
 young {E}; poisson 0.3; density 1000; alphaM 0.1; betaK 0.0001;
 dt 0.001; steps 20; tol 1e-11; maxCgIterations 500;
 {force} fixedPatches (xmin); {extra}
}}
""" + ("output { vtk out.vtu; }\n" if vtk else "")

rc, out, got = run([STRUCT], structure_case(), ["out.vtu"])
m = re.search(r"STRUCTURE nodes=(\d+) tets=(\d+) freeDofs=(\d+) fixedDofs=(\d+) mass=(" + F + r") stiffnessTrace=(" + F + r") steps=(\d+) dt=(" + F + r") maxDisplacement=(" + F + r") maxVelocity=(" + F + r") kineticEnergy=(" + F + r") strainEnergy=(" + F + r") linearResidual=(" + F + r") cgIterations=(\d+) converged=(\d)", out)
ok = rc == 0 and m is not None
if ok:
    nodes, tets, free, fixed, mass, ktr, steps, dt, dmax, vmax, ke, se, res, cg, conv = m.groups()
    check("structural dynamics transient converges", int(conv) == 1 and float(res) < 1e-8 and int(cg) > 0,
          f"res={res} cg={cg}")
    check("tetrahedral structural model fixes clamped xmin", int(fixed) == 12 and int(free) > 0 and int(tets) > 0,
          f"nodes={nodes} tets={tets} free={free} fixed={fixed}")
    check("mass and stiffness assembled positive", float(mass) > 0 and float(ktr) > 0,
          f"mass={mass} ktrace={ktr}")
    check("body force excites finite motion and energies", float(dmax) > 0 and float(vmax) > 0
          and float(ke) > 0 and float(se) > 0, f"d={dmax} v={vmax} ke={ke} se={se}")
else:
    check("structural dynamics run succeeds", False, f"rc={rc}")
check("structural VTK carries cell displacement", 'Name="disp"' in (got.get("out.vtu") or ""))

rc10, out10, _ = run([STRUCT], structure_case(E=1e7, vtk=False))
k6 = re.search(r"stiffnessTrace=(" + F + ")", out)
k10 = re.search(r"stiffnessTrace=(" + F + ")", out10)
d10 = re.search(r"maxDisplacement=(" + F + ")", out10)
check("tenfold stiffer structure scales stiffness trace tenfold",
      rc10 == 0 and k6 and k10 and d10 and abs(float(k10.group(1)) / float(k6.group(1)) - 10.0) < 1e-6
      and float(d10.group(1)) > 0,
      f"k6={k6.group(1) if k6 else None} k10={k10.group(1) if k10 else None}")

traction_case = block() + """structure {
 young 1e6; poisson 0.3; density 1000; dt 0.001; steps 10; tol 1e-11;
 bodyForce (0 -10 0); fixedPatches (xmin);
}
traction { patches (xmax); value (200 0 0); }
"""
rc, out, _ = run([STRUCT], traction_case)
m = re.search(r"maxDisplacement=(" + F + ") maxVelocity=(" + F + ")", out)
check("surface traction load drives structural transient", rc == 0 and m is not None and float(m.group(1)) > 0,
      f"rc={rc} m={m.groups() if m else None}")

for label, txt in [
    ("negative Young modulus", structure_case(E=-1, vtk=False)),
    ("unknown fixed patch", structure_case(vtk=False).replace("fixedPatches (xmin)", "fixedPatches (nosuch)")),
    ("zero dt", structure_case(vtk=False).replace("dt 0.001", "dt 0")),
]:
    rc, out, _ = run([STRUCT], txt)
    check("refuse " + label, rc != 0 and "structure" in out, f"rc={rc}")
    if rc != 0: refused += 1

# ---- P1-16: polyhedral AMR (mixed refined/unrefined conforming interface) ----
amr = """block {
 min (0 0 0); max (1 1 1); cells (2 2 2);
 xmin { name xmin; type wall; } xmax { name xmax; type wall; }
 ymin { name ymin; type wall; } ymax { name ymax; type wall; }
 zmin { name zmin; type wall; } zmax { name zmax; type wall; }
}
polyAmr { box (0.1 0.1 0.1 0.4 0.4 0.4); }
output { vtk amr.vtu; }
"""
rc, out, got = run([POLYAMR], amr, ["amr.vtu"])
m = re.search(r"POLY_AMR originalCells=(\d+) selected=(\d+) newCells=(\d+) points=(\d+) faces=(\d+) internalFaces=(\d+) boundaryFaces=(\d+) originalVolume=(" + F + r") newVolume=(" + F + r") volumeError=(" + F + r") originalBoundaryArea=(" + F + r") newBoundaryArea=(" + F + r") minVolume=(" + F + r") conforming=(\d)", out)
ok = rc == 0 and m is not None
if ok:
    oc, sel, nc, pts, faces, inf, bf, ov, nv, verr, oba, nba, vmin, conf = m.groups()
    # One selected hex replaces itself with 6 faces x 4 triangles = 24 tets.
    check("polyhedral AMR selects the marked cell and splits it to 24 tets",
          int(oc) == 8 and int(sel) == 1 and int(nc) == 31 and int(conf) == 1,
          f"orig={oc} sel={sel} new={nc}")
    check("polyhedral AMR conserves volume exactly", abs(float(verr)) < 1e-12 and abs(float(ov) - 1.0) < 1e-12,
          f"vol={nv} err={verr}")
    check("polyhedral AMR conserves boundary area and keeps positive cells",
          abs(float(oba) - float(nba)) < 1e-12 and float(vmin) > 0, f"area={oba}->{nba} min={vmin}")
else:
    check("polyhedral AMR mixed-interface run succeeds", False, f"rc={rc}")
check("polyhedral AMR writes cell volumes VTK", 'Name="cellVolume"' in (got.get("amr.vtu") or ""))

rc, out, _ = run([POLYAMR], amr.replace("polyAmr { box (0.1 0.1 0.1 0.4 0.4 0.4); }", "polyAmr { all true; }").replace("output { vtk amr.vtu; }", ""))
m = re.search(r"POLY_AMR originalCells=8 selected=8 newCells=(\d+) .*volumeError=(" + F + ") .*conforming=1", out)
check("polyhedral AMR all-cells refinement yields 192 tets and conserves volume",
      rc == 0 and m is not None and int(m.group(1)) == 192 and abs(float(m.group(2))) < 1e-12,
      f"rc={rc} m={m.groups() if m else None}")
rc, out, _ = run([POLYAMR], amr.replace("box (0.1 0.1 0.1 0.4 0.4 0.4)", "box (0.4 0.4 0.4 0.1 0.1 0.1)"))
check("refuse inverted polyAmr box", rc != 0 and "polyAmr" in out, f"rc={rc}")
if rc != 0: refused += 1

if MPIEXEC:
    # ---- P1-15: distributed multiphysics (alpha/T/k/eps/p-rho) over MPI ----
    phys = """block {
     min (0 0 0); max (1 1 1); cells (4 4 2);
     xmin { name xmin; type wall; } xmax { name xmax; type wall; }
     ymin { name ymin; type wall; } ymax { name ymax; type wall; }
     zmin { name zmin; type symmetry; } zmax { name zmax; type symmetry; }
    }
    physics { gammaAlpha 0.01; gammaT 0.02; gammaK 0.01; gammaEps 0.01; gammaP 0.02;
     alphaLeft 0.3; tLeft 320; kLeft 0.5; epsLeft 0.2; pLeft 1.0;
     sourceT 2; prodK 0.15; R 287; relax 0.6; sweeps 50; outer 3; tol 1e-8; dirichletPatch xmin; }
    """
    fields = ["alphaSum", "tMean", "kMean", "epsMean", "pMean", "rhoMean", "rhoMin", "rhoMax"]
    def phys_run(n):
        rc, out, _ = run([MPIEXEC, "-n", str(n), MPIPHYS, "case.dict"], phys)
        m = re.search(r"MPI_PHYSICS ranks=(\d+) cells=(\d+) domains=(\d+) coupledFaces=(\d+) .*alphaSum=(" + F + r") alphaMin=(" + F + r") alphaMax=(" + F + r") tMean=(" + F + r") tMin=(" + F + r") tMax=(" + F + r") kMean=(" + F + r") epsMean=(" + F + r") epsMin=(" + F + r") pMean=(" + F + r") rhoMean=(" + F + r") rhoMin=(" + F + r") rhoMax=(" + F + r")", out)
        vals = {}
        if m:
            names = ["ranks","cells","domains","coupledFaces","alphaSum","alphaMin","alphaMax","tMean","tMin","tMax","kMean","epsMean","epsMin","pMean","rhoMean","rhoMin","rhoMax"]
            vals = dict(zip(names, [float(x) for x in m.groups()]))
        return rc, out, vals
    rc1, out1, v1 = phys_run(1)
    rc2, out2, v2 = phys_run(2)
    rc3, out3, v3 = phys_run(3)
    check("distributed multiphysics runs on 1/2/3 ranks", rc1 == 0 and rc2 == 0 and rc3 == 0 and v1 and v2 and v3,
          f"rc={rc1}/{rc2}/{rc3}")
    if v1 and v2 and v3:
        check("2/3-rank coupled faces are actually exchanged", v2.get("coupledFaces", 0) > 0 and v3.get("coupledFaces", 0) > 0,
              f"couples={v2.get('coupledFaces')}/{v3.get('coupledFaces')}")
        maxdelta = 0.0
        for f in fields:
            maxdelta = max(maxdelta, abs(v2[f] - v1[f]) / max(abs(v1[f]), 1e-30), abs(v3[f] - v1[f]) / max(abs(v1[f]), 1e-30))
        check("1/2/3-rank field integrals agree (distributed == serial)", maxdelta < 1e-9, f"maxRelDelta={maxdelta:.3e}")
        check("multiphase/energy/turbulence/compressible fields are physical",
              0 < v2["alphaSum"] < 0.3 and 300 < v2["tMean"] < 500 and v2["kMean"] > 0
              and v2["epsMin"] > 0 and v2["pMean"] > 0 and v2["rhoMin"] > 0 and v2["rhoMax"] >= v2["rhoMin"],
              f"alpha={v2['alphaSum']:.5g} T={v2['tMean']:.5g} k={v2['kMean']:.5g} epsMin={v2['epsMin']:.5g} rho={v2['rhoMin']:.5g}..{v2['rhoMax']:.5g}")

    # ---- P1-16: parallel 1:2 non-conforming interface coupling ----
    nc = """nonConforming { coarseCount 4; diffusivity 1; leftValue 1; rightValue 0; tol 1e-10; maxIter 300; }
    """
    rc, out, _ = run([MPIEXEC, "-n", "2", MPINC, "case.dict"], nc)
    m = re.search(r"MPI_NONCONF ranks=2 coarseN=4 fineN=8 iterations=(\d+) fluxL=(" + F + r") fluxR=(" + F + r") fluxSum=(" + F + r") residual=(" + F + r") interfaceFacesCoarse=(\d+) converged=(\d)", out)
    check("parallel non-conforming interface converges over MPI",
          rc == 0 and m is not None and int(m.group(7)) == 1 and float(m.group(4)) < 1e-8 and int(m.group(6)) > 0,
          f"rc={rc} m={m.groups() if m else None}")
    if m:
        check("parallel non-conforming flux is conservative and physical",
              abs(float(m.group(2)) - 0.5) < 1e-8 and abs(float(m.group(3)) + 0.5) < 1e-8 and abs(float(m.group(4))) < 1e-8,
              f"fluxL={m.group(2)} fluxR={m.group(3)} sum={m.group(4)}")
    m2 = re.search(r"MPI_NONCONF fields coarse=(" + F + r") fine=(" + F + r") totalVolume=(" + F + ")", out)
    check("parallel non-conforming field total volume matches two unit domains",
          m2 is not None and abs(float(m2.group(3)) - 2.0) < 1e-12, f"m={m2.groups() if m2 else None}")
    rc, out, _ = run([MPIEXEC, "-n", "1", MPINC, "case.dict"], nc)
    check("refuse parallel non-conforming with wrong rank count", rc != 0 and "2 ranks required" in out, f"rc={rc}")
    if rc != 0: refused += 1

else:
    print("note: MPI legs skipped (no mpiexec / MPI targets in this build)")

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
