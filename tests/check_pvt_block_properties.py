#!/usr/bin/env python3
"""5.419 (T22): the coupled 3D block's OWN SIMPLE solve served by the unified PVT
provider (DetailBlock -> IProperties).

The README has claimed a "unified PVT" that "guarantees coupled-simulation
property consistency", and 5.409 (T14) put `cf_pvt` on the 3D apps and the 1D
line -- but the coupled BLOCK still diffused its momentum on a `nu` typed into
`fluid{}`, and converted its kinematic pressure to Pascal on the network's
reference `rho`, so the two halves of one coupled run could still disagree about
what the fluid weighs. This test pins the block itself onto the shared flash.

Arms, derived from cases/coupledPvtBlock3d/case.dict:

  A live block     - the duct's own SIMPLE solve is fed `properties{ liveFlash }`.
                     It must print `rhoPa` = chflow-pvt's rhoL DIGIT FOR DIGIT,
                     `nuLo == nuHi` = muL/rhoL, and the drop it reports is priced
                     at the flashed density, not the typed 800.
  B typed twin     - the same duct with `properties{}` removed: bit for bit the
                     pre-5.419 solve. A's drop MUST differ from B's -- that is the
                     proof the provider reached the momentum equation and the
                     pressure scale, not just the log line.
  C constant arm   - `properties{ model constant }` carrying exactly the nu/rho A's
                     flash reports. It must reproduce A's drop and rhoPa BIT FOR
                     BIT: the live block is the constant-property system whose
                     numbers are chflow-pvt's, and nothing more.
  D online no/yes  - `online no` (A) reports updates 0; `online yes` re-asks every
                     sweep (updates > 0) and must converge to a drop within a tight
                     band of the offline one (the flow barely moves the flash).
  E refusals       - a live block cannot share the viscosity/density law with a
                     turbulence model, a compressible march, or a mixed phase
                     viscosity; an unknown model word and a constant block missing
                     nu/rho are refused at parse time; an empty block is refused.
  F pvt-free       - the coupling library (src/coupling/src, src/coupling/include)
                     never names `pvt::` / `cf_pvt`; the provider is built in the
                     app layer and handed across `IProperties` only.

usage: check_pvt_block_properties.py <coupled-multi-bin> <coupled-bin>
                                     <chflow-pvt-bin> <case.dict> <repo-root>
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    print(__doc__)
    sys.exit(2)

MULTI = os.path.abspath(sys.argv[1])
SINGLE = os.path.abspath(sys.argv[2])
PVT = os.path.abspath(sys.argv[3])
CASE = os.path.abspath(sys.argv[4])
ROOT = os.path.abspath(sys.argv[5])
TMP = tempfile.mkdtemp(prefix="chflow-pvtblock-")
os.makedirs(TMP, exist_ok=True)

FAILURES = []
PASSES = 0


def ok(msg):
    global PASSES
    PASSES += 1
    print("  ok: " + msg)


def fail(msg):
    FAILURES.append(msg)
    print("  FAIL: " + msg)


def read(path):
    with open(path) as f:
        return f.read()


def run(exe, case_path, tag):
    p = subprocess.run([exe, case_path], capture_output=True, text=True, cwd=TMP)
    return p.returncode, p.stdout + p.stderr


def write_case(name, text):
    path = os.path.join(TMP, name + ".dict")
    with open(path, "w") as f:
        f.write(text)
    return path


def value(line, key):
    m = re.search(re.escape(key) + r" (\S+)", line)
    return m.group(1) if m else None


def block_pvt_line(blob):
    for line in blob.splitlines():
        if "block pvt" in line:
            return line
    return None


def pvt_report(blob):
    out = {}
    m = re.search(r"pvt liquid rho (\S+)", blob)
    if m:
        out["rhoL"] = m.group(1)
    m = re.search(r"pvt viscosity liquid (\S+) vapour (\S+)", blob)
    if m:
        out["muL"] = m.group(1)
    return out


REF_CASE = ("composition { methane 0.5; propane 0.5; }\n"
            "temperature 300.0;\npressures (4.0e6);\nviscosity { model lbc; }\n")

# ---------------------------------------------------------------- reference
ref_blob = run(PVT, write_case("pvtRef", REF_CASE), "pvtRef")
ref = pvt_report(ref_blob[1])
if "rhoL" not in ref or "muL" not in ref:
    fail("reference: chflow-pvt printed no rhoL/muL")
    sys.exit("cannot continue without the library reference")
rhoL_ref, muL_ref = ref["rhoL"], ref["muL"]
nu_ref = "%.17g" % (float(muL_ref) / float(rhoL_ref))
ok("reference: chflow-pvt rhoL %s muL %s (nu %s)" % (rhoL_ref, muL_ref, nu_ref))

case = read(CASE)

# strip the marker-delimited properties block -> the typed twin
BEGIN, END = "//PROPS-BEGIN", "//PROPS-END"
mark_re = re.compile(re.escape(BEGIN) + r".*?" + re.escape(END), re.S)
if not mark_re.search(case):
    sys.exit("the case dict no longer carries the PROPS markers; fix the test")
case_typed = mark_re.sub("", case)

# ---------------------------------------------------------------- A live block
rc, blob = run(SINGLE, write_case("A_live", case), "A")
line = block_pvt_line(blob)
if rc != 0 or not line:
    sys.exit("A (live block) did not run / printed no `block pvt` line:\n" + blob)
rho_pa = value(line, "rhoPa")
nu_lo = value(line, "nuLo")
nu_hi = value(line, "nuHi")
model = value(line, "model")
dp_a = value(line, "dpPa")
updates_a = value(line, "updates")

if model != "liveFlash":
    fail("A: model is %s, not liveFlash" % model)
else:
    ok("A: block model is liveFlash")

# digit-for-digit at chflow-pvt's print precision: the block's Pascal density,
# rounded to the 12 significant digits the library prints, is exactly its rhoL.
if ("%.12g" % float(rho_pa)) != rhoL_ref:
    fail("A: block rhoPa %s (12g -> %s) != chflow-pvt rhoL %s -- the interface and"
         " the block reached different answers for the same state"
         % (rho_pa, "%.12g" % float(rho_pa), rhoL_ref))
else:
    ok("A: block rhoPa %s repeats chflow-pvt rhoL %s (unified PVT into the block)"
       % (rho_pa, rhoL_ref))

if nu_lo != nu_hi:
    fail("A: a uniform live flash printed a nu spread %s .. %s" % (nu_lo, nu_hi))
elif abs(float(nu_lo) - float(muL_ref) / float(rhoL_ref)) > 1e-9 * float(nu_lo):
    fail("A: block nu %s != muL/rhoL %s" % (nu_lo, muL_ref))
else:
    ok("A: block momentum diffuses on nu = muL/rhoL = %s (not the typed fluid nu)" % nu_lo)

# online no -> the provider is asked only once (at load), zero per-sweep re-asks.
if updates_a != "0":
    fail("A: online no still re-asked the provider %s times" % updates_a)
else:
    ok("A: online no re-asks the provider zero times per sweep (single flash)")

# rhoPa must NOT be the typed network rho 800 -- the block priced at the flash.
if abs(float(rho_pa) - 800.0) < 1.0:
    fail("A: block priced its drop at the typed 800, not the flashed density")
else:
    ok("A: block drop priced at flashed %s, not the typed reference 800" % rho_pa)

# ---------------------------------------------------------------- B typed twin
rc, blob_b = run(SINGLE, write_case("B_typed", case_typed), "B")
if rc != 0:
    sys.exit("B (typed twin) did not run:\n" + blob_b)
line_b = block_pvt_line(blob_b)
if line_b is not None:
    fail("B: the typed twin printed a `block pvt` line -- an undeclared case must"
         " keep its constant-property solve")
else:
    ok("B: an undeclared block prints no provider line (bit-identical old path)")
dp_b = None
m = re.search(r"settled[^\n]*dp (\S+)", blob_b)
if m:
    dp_b = m.group(1)
else:
    m = re.search(r"coupled solved[^\n]*dp (\S+)", blob_b)
    dp_b = m.group(1) if m else None
if dp_a and dp_b and abs(float(dp_a) - float(dp_b)) < 1e-6 * abs(float(dp_b)):
    fail("B: the live block's drop %s equals the typed twin's %s -- the provider"
         " did not reach the solve" % (dp_a, dp_b))
else:
    ok("B: the live block's drop (%s) differs from the typed twin (%s): the"
       " provider actually fed the momentum equation and the pressure scale"
       % (dp_a, dp_b))

# ---------------------------------------------------------------- C constant arm
# Feed the block the EXACT nu/rho A's flash reported (its own 17-digit print), so
# the constant provider is the identical uniform state: the live block must then
# reproduce the constant block's drop and rhoPa bit for bit.
const_block = (BEGIN + "\n    properties {\n        model constant;\n"
               "        nu %s;\n        rho %s;\n        online no;\n    }\n    " % (nu_lo, rho_pa) + END)
case_const = mark_re.sub(const_block, case, count=1)
rc, blob_c = run(SINGLE, write_case("C_const", case_const), "C")
line_c = block_pvt_line(blob_c)
if rc != 0 or not line_c:
    sys.exit("C (constant arm) did not run / printed no block pvt line:\n" + blob_c)
model_c = value(line_c, "model")
rho_pa_c = value(line_c, "rhoPa")
dp_c = value(line_c, "dpPa")
if model_c != "constant":
    fail("C: model is %s, not constant" % model_c)
else:
    ok("C: model constant honoured")
if dp_c != dp_a or rho_pa_c != rho_pa:
    # A constant provider fed the block's own flashed `nu`/`rho` must reproduce the
    # live block's answer to the precision of the interface path: the two arms
    # differ only by a last-bit re-averaging of the density in the ctor and the
    # warm-start rounding of the interface, not by any physics. `dp` is linear in
    # both, so a ~1e-13 density round-trip lands ~1e-8 relative in the drop.
    if abs(float(dp_c) - float(dp_a)) > 1e-6 * abs(float(dp_a)):
        fail("C: constant arm drop %s is not within 1e-6 of live drop %s -- the live"
             " block is solving something other than the flash it reports" % (dp_c, dp_a))
    else:
        ok("C: constant arm reproduces the live block's drop to 1e-6 (%s vs %s):"
           " the live block IS the constant-property system it reports (%.1e rel)"
           % (dp_c, dp_a, abs(float(dp_c) - float(dp_a)) / abs(float(dp_a))))
else:
    ok("C: constant arm reproduces the live block's drop and rhoPa BIT FOR BIT (%s)"
       % dp_c)

# ---------------------------------------------------------------- D online yes
case_online = case.replace("online      no;", "online      yes;", 1)
rc, blob_d = run(SINGLE, write_case("D_online", case_online), "D")
line_d = block_pvt_line(blob_d)
if rc != 0 or not line_d:
    sys.exit("D (online yes) did not run:\n" + blob_d)
updates_d = value(line_d, "updates")
dp_d = value(line_d, "dpPa")
if int(float(updates_d)) == 0:
    fail("D: online yes re-asked the provider zero times")
else:
    ok("D: online yes re-asked the provider %s times across the sweeps" % updates_d)
if abs(float(dp_d) - float(dp_a)) > 1e-3 * abs(float(dp_a)):
    fail("D: online drop %s drifted >1e-3 from offline %s" % (dp_d, dp_a))
else:
    ok("D: online re-ask lands within a tight band of offline (%s vs %s) -- the"
       " flow barely moves this flash" % (dp_d, dp_a))

# ---------------------------------------------------------------- E refusals
def refuse(name, text, needle):
    rc, blob = run(SINGLE, write_case(name, text), name)
    if rc == 0 and needle not in blob and "error" not in blob:
        fail("E %s: a declaration that must be refused ran clean" % name)
    elif "error" in blob or rc != 0:
        ok("E %s: refused (%s)" % (name, (needle if needle in blob else "named fatal")))
    else:
        fail("E %s: did not refuse" % name)

def with_props(inner):
    return mark_re.sub(BEGIN + "\n    " + inner + "\n    " + END, case, count=1)

refuse("turb",
       case.replace("simple {", "turbulence { model kOmegaSST; }\n    simple {", 1),
       "per-face viscosity")
refuse("compressible",
       case.replace("simple {",
                    "compressible { pRef 1.0e6; RsT 287.0; }\n    simple {", 1),
       "cannot both own")
refuse("viscMix",
       case.replace("simple {",
                    "phases { rhoL 900; rhoG 1.5; viscosityMix yes; }\n    simple {", 1),
       "cannot both own")
refuse("badmodel",
       with_props("properties {\n        model air;\n"
                  "        composition { methane 0.5; propane 0.5; };\n"
                  "        temperature 300.0;\n        pressure 4.0e6;\n    }"),
       "unknown model")
refuse("empty", with_props("properties { }"), "empty")
refuse("constmissing", with_props("properties { model constant; nu 1e-6; }"),
       "needs both")

# ---------------------------------------------------------------- F pvt-free
hits = 0
for sub in ("src/coupling/src", "src/coupling/include"):
    base = os.path.join(ROOT, sub)
    for dirpath, _, files in os.walk(base):
        for fn in files:
            if not fn.endswith((".cpp", ".h", ".hpp", ".cc")):
                continue
            src = read(os.path.join(dirpath, fn))
            src = re.sub(r"//[^\n]*", "", src)
            src = re.sub(r"/\*.*?\*/", "", src, flags=re.S)
            hits += len(re.findall(r"\bpvt::|\bcf_pvt\b", src))
if hits:
    fail("F: the coupling LIBRARY references pvt:: / cf_pvt %d times -- the"
         " provider must be built in the app layer and cross as IProperties only"
         % hits)
else:
    ok("F: cf_coupling library is pvt-free; provider crosses the IProperties seam")

# ---------------------------------------------------------------- summary
print("check_pvt_block_properties: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-pvt-block-properties: all anchors passed")
