#!/usr/bin/env python3
"""5.658 GUI 3D geometry/mesh generation: the frontend helpers emit a block-mesh
case and a prism-layer Gmsh file; both are consumed by the real 3D SIMPLE
solver. usage: check_gui_mesh_gen.py <node> <mesh3d.js> <simple-foam>"""
import os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
NODE, MESH3D, SIMPLE = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
checks = 0; fails = []

def check(name, ok, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if ok else 'FAIL:'} {name} {detail}")
    if not ok: fails.append(name)

d = tempfile.mkdtemp(prefix="chflow_gui_mesh_")
try:
    js = r'''
import fs from 'node:fs';
import { pathToFileURL } from 'node:url';
const m = await import(pathToFileURL(process.env.MESH3D).href);
const dir = process.env.UDIR;
const c = m.blockMeshCase({ min:[0,0,0], max:[4,0.2,0.1], cells:[20,4,1],
  inletU:[0.1,0,0], nu:0.01, output:'out_3d_generated.vtu' });
fs.writeFileSync(dir + '/case.dict', c);
const p = m.prismLayerGmsh({ min:[0,0,0], max:[4,0.2,0.1], nx:20, ny:4,
  nLayers:3, firstHeight:0.005, growthRatio:1.2 });
fs.writeFileSync(dir + '/prism.msh', p.text);
const sc = `mesh { file "${dir}/prism.msh"; format gmsh; xmin { name xmin; type wall; } xmax { name xmax; type outlet; } }
nu 1e-5;
patches { xmin { U (0.01 0 0); UType fixedValue; pType zeroGradient; } xmax { UType zeroGradient; p 0; pType fixedValue; } ymin { U (0 0 0); UType fixedValue; pType zeroGradient; } ymax { U (0 0 0); UType fixedValue; pType zeroGradient; } zmin { U (0 0 0); UType fixedValue; pType zeroGradient; } zmax { U (0 0 0); UType fixedValue; pType zeroGradient; } }
initial { U (0.01 0 0); }
schemes { ddt steady; div upwind; laplacian corrected; grad corrected; }
simple { maxIterations 1; continuityTol 1e9; pcorrTol 1e9; momentumTol 1e9; relaxU 0.5; relaxP 0.2; pRelaxStart 0.1; }
output { vtk "${dir}/prism_out.vtu"; }`;
fs.writeFileSync(dir + '/prism_case.dict', sc);
console.log(`JS prism ${p.nodes} ${p.prisms} ${p.thickness}`);
'''
    env = {**os.environ, "MESH3D": MESH3D, "UDIR": d}
    r = subprocess.run([NODE, "--input-type=module", "-e", js], capture_output=True, text=True, env=env, timeout=60)
    mjs = re.search(r"JS prism (\d+) (\d+) ([-+0-9.eE]+)", r.stdout)
    check("frontend generates prism mesh", r.returncode == 0 and mjs is not None, f"rc={r.returncode}")
    if mjs:
        check("prism node/element counts", int(mjs.group(1)) == 420 and int(mjs.group(2)) == 480,
              f"nodes={mjs.group(1)} prisms={mjs.group(2)}")
        check("prism thickness", abs(float(mjs.group(3)) - 0.0182) < 1e-12)
    r = subprocess.run([SIMPLE, "case.dict"], cwd=d, capture_output=True, text=True, timeout=90)
    out = r.stdout + r.stderr
    vtu = Path(d) / "out_3d_generated.vtu"
    check("generated block case runs to convergence", r.returncode == 0 and "SIMPLE done" in out
          and "converged" in out, f"rc={r.returncode}")
    check("block mesh has 80 cells and writes VTU", vtu.exists()
          and 'NumberOfCells="80"' in vtu.read_text())
    r = subprocess.run([SIMPLE, "prism_case.dict"], cwd=d, capture_output=True, text=True, timeout=90)
    out = r.stdout + r.stderr
    check("generated prism Gmsh runs in 3D solver", r.returncode == 0
          and "prism 480" in out and "SIMPLE done" in out, f"rc={r.returncode}")
finally:
    shutil.rmtree(d, ignore_errors=True)

print(f"\n{checks} checks, {len(fails)} failed")
sys.exit(1 if fails else 0)
