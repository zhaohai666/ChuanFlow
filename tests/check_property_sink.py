#!/usr/bin/env python3
"""5.675 (K1) regression: the cf_pvt-backed property provider is sunk into
cf3d (`cf3d_pvt`), not re-implemented in the application layer.

Checks:
  * source layout: src/3d/apps/fluidProperties.cpp is gone, the provider lives
    in src/3d/pvt/PvtProperties.cpp behind include/cf/fvm/PvtProperties.h, the
    app header is a forwarding include only, no app source defines a
    PvtProperties/BlockPvtProperties class, and the coupled block delegates to
    cf::loadProperties instead of carrying its own copy;
  * build artifacts: libcf3d_pvt.a exists and exports the provider symbols, and
    chflow-simple-foam / chflow-coupled-1d3d both reference the provider pulled
    from that library;
  * behaviour: chflow-simple-foam on fvm3dPvtDuct and chflow-coupled-1d3d on
    coupledPvtBlock3d both report the chflow-pvt state rho 451.85233223 /
    nu 2.05848467379e-07 / rhoL 451.85233223 / muL 9.30131100712e-05 -- the
    published anchor in the case header -- digit for digit.

usage: check_property_sink.py <simple-foam> <coupled-1d3d> <src-root> <cases>
"""
import subprocess
import sys
from pathlib import Path

failures = []


def check(cond, msg):
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond:
        failures.append(msg)


def main():
    simple, coupled, src_root, cases = (Path(a) for a in sys.argv[1:5])
    repo = src_root.parent

    # --- source layout ------------------------------------------------------
    check(not (src_root / "3d/apps/fluidProperties.cpp").exists(),
          "src/3d/apps/fluidProperties.cpp removed")
    pvt_cpp = src_root / "3d/pvt/PvtProperties.cpp"
    pvt_hdr = src_root / "3d/include/cf/fvm/PvtProperties.h"
    check(pvt_cpp.exists() and pvt_hdr.exists(),
          "provider lives in src/3d/pvt/PvtProperties.cpp + cf/fvm/PvtProperties.h")
    fwd = (src_root / "3d/apps/FluidProperties.h").read_text()
    check("cf/fvm/PvtProperties.h" in fwd and "class PvtProperties" not in fwd
          and len(fwd.splitlines()) < 10,
          "apps/FluidProperties.h is a forwarding include only")
    app_texts = list((src_root / "3d/apps").glob("*.cpp")) + \
        list((src_root / "3d/apps").glob("*.h")) + \
        list((src_root / "coupling/apps").glob("*.cpp")) + \
        list((src_root / "coupling/apps").glob("*.h"))
    owners = [p.name for p in app_texts
              if ("class PvtProperties" in p.read_text()
                  or "class BlockPvtProperties" in p.read_text())]
    check(not owners, f"no app-layer PvtProperties/BlockPvtProperties class: {owners}")
    live = (src_root / "coupling/apps/livePhases.cpp").read_text()
    check("cf::loadProperties(detailDict, nCells)" in live,
          "coupled block delegates to cf::loadProperties")
    cm3 = (src_root / "3d/apps/CMakeLists.txt").read_text()
    check("fluidProperties.cpp" not in cm3,
          "3D app executables no longer compile fluidProperties.cpp")
    check("cf3d_pvt" in cm3, "3D app link lines name cf3d_pvt")

    # --- build artifacts ----------------------------------------------------
    libs = list((repo / "build").rglob("libcf3d_pvt.a"))
    check(bool(libs), f"libcf3d_pvt.a built: {libs[:1]}")
    if libs:
        nm = subprocess.run(["nm", "-C", str(libs[0])], capture_output=True, text=True)
        check("cf::loadProperties(" in nm.stdout and "cf::PvtProperties::" in nm.stdout,
              "libcf3d_pvt.a exports cf::loadProperties / cf::PvtProperties")
    for exe, what in ((simple, "simple-foam"), (coupled, "coupled-1d3d")):
        nm = subprocess.run(["nm", "-C", str(exe)], capture_output=True, text=True)
        check("cf::loadProperties(" in nm.stdout,
              f"{what} links the cf3d_pvt provider (undefined loadProperties ref)")

    # --- behaviour: one state, same digits on both sides --------------------
    r1 = subprocess.run([str(simple), str(cases / "fvm3dPvtDuct/case.dict")],
                        capture_output=True, text=True, timeout=120)
    out1 = r1.stdout + r1.stderr
    check(r1.returncode == 0 and "properties: model liveFlash" in out1,
          "simple-foam fvm3dPvtDuct runs with liveFlash provider")
    check("rho 451.85233223 .. 451.85233223" in out1
          and "nu 2.05848467379e-07 .. 2.05848467379e-07" in out1,
          "3D provider reports rho 451.85233223 / nu 2.05848467379e-07")
    check("rhoL 451.85233223" in out1 and "muL 9.30131100712e-05" in out1,
          "3D provider reports the two-phase state rhoL/muL anchored in the case")

    r2 = subprocess.run([str(coupled), str(cases / "coupledPvtBlock3d/case.dict")],
                        capture_output=True, text=True, timeout=120)
    out2 = r2.stdout + r2.stderr
    check(r2.returncode == 0 and "rhoPa 451.85233222951115" in out2
          and "nuLo 2.0584846737922595e-07" in out2,
          "coupled block reports the same rho/nu from the shared provider")

    if failures:
        print(f"FAILED ({len(failures)}): " + "; ".join(failures))
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
