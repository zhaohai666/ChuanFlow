#!/usr/bin/env python3
"""5.656-5.657 (P1-14): prism-layer Gmsh generation consumed by the 3D solver
and non-conforming 1:2 fvMatrix diffusion solve. usage:
check_mesh_front_end.py <prism-layer> <nonconforming> <simple-foam>"""
import os, re, shutil, subprocess, sys, tempfile
PRISM, NONCONF, SIMPLE = map(os.path.abspath, sys.argv[1:4])
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def run(args, cwd, timeout=90):
    r = subprocess.run(args, capture_output=True, text=True, cwd=cwd, timeout=timeout)
    return r.returncode, r.stdout + r.stderr

d = tempfile.mkdtemp()
try:
    msh = os.path.join(d, "plate.msh")
    pcase = f"""prism {{
 firstHeight 0.01; growthRatio 1.2; nLayers 3; nx 4; ny 2;
 output "{msh}";
 base {{ min (0 0 0); max (1 0.5 0.1); }}
}}
"""
    open(os.path.join(d, "prism.dict"), "w").write(pcase)
    rc, out = run([PRISM, "prism.dict"], d)
    m = re.search(r"prism: mesh .* nodes (\d+) prisms (\d+) thickness (" + F + ")", out)
    check("prism mesh generated", rc == 0 and m is not None and os.path.exists(msh),
          f"rc={rc} m={m.groups() if m else None}")
    if m:
        check("prism node/element counts", int(m.group(1)) == 60 and int(m.group(2)) == 48,
              f"nodes={m.group(1)} prisms={m.group(2)}")
        check("geometric total thickness", abs(float(m.group(3)) - 0.0364) < 1e-12)
    txt = open(msh).read() if os.path.exists(msh) else ""
    check("Gmsh file is v2.2 prism elements", "$MeshFormat" in txt and " 6 2 0 0 " in txt)

    scase = f"""mesh {{
 file "{msh}"; format gmsh;
 xmin {{ name xmin; type wall; }} xmax {{ name xmax; type outlet; }}
}}
nu 1e-5;
patches {{
 xmin {{ U (0.01 0 0); UType fixedValue; pType zeroGradient; }}
 xmax {{ UType zeroGradient; p 0; pType fixedValue; }}
 ymin {{ U (0 0 0); UType fixedValue; pType zeroGradient; }}
 ymax {{ U (0 0 0); UType fixedValue; pType zeroGradient; }}
 zmin {{ U (0 0 0); UType fixedValue; pType zeroGradient; }}
 zmax {{ U (0 0 0); UType fixedValue; pType zeroGradient; }}
}}
initial {{ U (0.01 0 0); }}
schemes {{ ddt steady; div upwind; laplacian corrected; grad corrected; }}
simple {{ maxIterations 1; continuityTol 1e9; pcorrTol 1e9; momentumTol 1e9; relaxU 0.5; relaxP 0.1; pRelaxStart 0.05; }}
output {{ vtk "{os.path.join(d, "out.vtu")}"; }}
"""
    open(os.path.join(d, "flow.dict"), "w").write(scase)
    rc, out = run([SIMPLE, "flow.dict"], d)
    check("generated prism mesh runs in 3D SIMPLE solver", rc == 0
          and "prism 48" in out and "SIMPLE done" in out, f"rc={rc}")

    ncase = """nonConforming {
 coarseCount 4;
 coarse (1 1 1 1);
 fine (1 1 1 1 1 1 1 1);
 solve true; diffusivity 1; leftValue 1; rightValue 0;
 tol 1e-10; maxIter 200;
}
"""
    open(os.path.join(d, "nc.dict"), "w").write(ncase)
    rc, out = run([NONCONF, "nc.dict"], d)
    m = re.search(r"nonConforming solver: iterations (\d+) converged (\d+) jump (" + F + ") residual (" + F + ")", out)
    check("nonconforming fvMatrix solve converges", rc == 0 and m is not None
          and int(m.group(2)) == 1 and float(m.group(4)) < 1e-8,
          f"rc={rc} m={m.groups() if m else None}")
    cv = [float(x) for x in re.findall(r"nonConforming solver coarse \d+ (" + F + ")", out)]
    fv = [float(x) for x in re.findall(r"nonConforming solver fine \d+ (" + F + ")", out)]
    check("coarse/fine fields 4/16 cells", len(cv) == 4 and len(fv) == 16,
          f"coarse={len(cv)} fine={len(fv)}")
    if cv and fv:
        half = len(fv) // 2
        fvrow = fv[:half]
        check("nonconforming profile monotone decreasing",
              all(cv[i] > cv[i+1] for i in range(len(cv)-1))
              and all(fvrow[i] > fvrow[i+1] for i in range(len(fvrow)-1)),
              f"c={cv} f={fvrow}")
        check("interface trace continuous", abs(cv[-1] - fv[0]) < 0.25, f"last={cv[-1]} first={fv[0]}")

    for label, body in [
        ("bad prism growth", pcase.replace("growthRatio 1.2", "growthRatio 0.5")),
        ("nonconforming bad fine count", ncase.replace("coarseCount 4", "coarseCount 3")),
    ]:
        fname = "bad.dict"
        open(os.path.join(d, fname), "w").write(body)
        tool = PRISM if "prism" in label else NONCONF
        rc, out = run([tool, fname], d)
        ok = rc != 0 and ("prism:" in out or "nonConforming" in out)
        check("refuse " + label, ok, f"rc={rc}")
        if ok: refused += 1
finally:
    shutil.rmtree(d)

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
