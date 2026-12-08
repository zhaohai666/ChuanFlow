#!/usr/bin/env python3
"""5.409 (T14, §11): cf_pvt on the 3D and coupled main paths.

The README has claimed a "unified PVT" for as long as the library existed. §10
④-d measured the claim: `pvt::` appeared 24 times under `src/1d` and 4 times under
`src/3d` + `src/coupling`, all four inside one VOF surface-tension hook. So every
3D case ran on `nu` typed into the case file, and every coupled case ran on
`phases{ rhoL; rhoG; muL; muG; }` typed by the same hand, while the 1D network on
the other side of the interface flashed that same fluid. The two halves of one
simulation were free to disagree about what the gas weighs and nothing in the
build would notice.

What is verified, in order:

  A. PROVENANCE, DIGIT FOR DIGIT. The 3D app is handed a composition, not a
     number, and must print what `chflow-pvt` prints for the same TP state:
     rhoL, muL, rhoV, muV, beta. Not "close" -- the same 12 digits, because there
     is now one implementation (`flowPhaseProperties`) behind both binaries.

  B. PLUMBING, BIT FOR BIT. A channel run through `properties{ model constant }`
     must be indistinguishable from the same channel run through the scalar `nu`:
     the same pressure endpoints, the same step report. That is the only way to
     show the provider feeds the momentum diffusion instead of being parsed,
     logged and ignored.

  C. THE DENSITY IS FOR SOMETHING. These are kinematic solvers -- p carries
     m2/s2 -- so rho's job is the unit conversion the user actually reads. The
     [Pa] line must be span x rho, recomputed here from the printed digits rather
     than trusted, and it must exist only when a provider declared a rho.

  D. PER-CELL IS A MEASUREMENT, NOT DECORATION. With `perCell yes` every cell is
     re-flashed at its own Pa state; the dynamic spread of this flow is ~1e-09
     m2/s2 against a 4 MPa reference, so the answer is that viscosity moved by
     4e-15 relative -- which is the honest, measured answer to "was a constant nu
     safe here", a question a typed `nu` does not allow anyone to ask.

  E. THE COUPLING ASKS THE SAME LIBRARY. `phases{ pvt{...} }` must reach the same
     digits as `chflow-pvt`, and must change the coupled solution compared to the
     typed phase constants -- proof the numbers are consumed on the far side of the
     1D <-> 3D interface, not just reported.

  F. THE KERNEL STAYS CLEAN. `cf3d` must not link or mention a fluid library: the
     provider reaches it through `IProperties`, the same way the porous zone and
     the energy coupling do. A kernel that grows a dependency on `cf_pvt` cannot be
     reused by a solver that models something else.

  G. THE REFUSALS. Both `nu` and `properties`, an empty block, a missing model, an
     unknown model, a constant with no rho, a non-positive constant, a live flash
     with no composition, no temperature, no pressure, a solid phase, a state where
     the requested phase does not exist, a wrong-length criticalVolumes list, a
     non-positive flash tolerance, and the same family on the coupling side.

Usage: check_pvt_properties.py <piso> <simple> <chflow-pvt> <coupled>
       <duct> <channel> <nuTwin> <perCell> <coupledPvt> <coupledTyped> <repoRoot>
"""

import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 13:
    sys.exit("usage: check_pvt_properties.py <piso> <simple> <chflow-pvt> <coupled>"
             " <duct> <channel> <nuTwin> <perCell> <coupledPvt> <coupledTyped>"
             " <simpleBase> <root>")

PISO = os.path.abspath(sys.argv[1])
SIMPLE = os.path.abspath(sys.argv[2])
PVT = os.path.abspath(sys.argv[3])
COUPLED = os.path.abspath(sys.argv[4])
CASE_DUCT = os.path.abspath(sys.argv[5])
CASE_CHANNEL = os.path.abspath(sys.argv[6])
CASE_TWIN = os.path.abspath(sys.argv[7])
CASE_PERCELL = os.path.abspath(sys.argv[8])
CASE_COUPLED_PVT = os.path.abspath(sys.argv[9])
CASE_COUPLED_TYPED = os.path.abspath(sys.argv[10])
CASE_SIMPLE_BASE = os.path.abspath(sys.argv[11])
ROOT = os.path.abspath(sys.argv[12])

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


TMP = tempfile.mkdtemp(prefix="chflow-pvtprops-")


def run(exe, text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([exe, path], capture_output=True, text=True, cwd=TMP)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-900:]))
    return blob


def refuse(exe, text, tag, needle):
    blob = run(exe, text, tag + "Refuse", expect_zero=False)
    if needle not in blob:
        fail("refusal %s: expected '%s' in the report\n%s" % (tag, needle, blob[-700:]))
    elif "fatal" not in blob and "error" not in blob.lower():
        fail("refusal %s: complained without calling it an error" % tag)
    else:
        ok("refused %s" % tag)


def prop_line(blob):
    m = re.search(r"properties: model (\S+) nu (\S+) \.\. (\S+) rho (\S+) \.\. (\S+)"
                  r" updated (\S+) maxRel (\S+) state rhoL (\S+) muL (\S+) rhoV (\S+)"
                  r" muV (\S+) beta (\S+) single (\S+)", blob)
    return m.groups() if m else None


def pvt_report(blob):
    """chflow-pvt's own three lines, as strings so the comparison is exact."""
    out = {}
    m = re.search(r"pvt flash T \S+ p \S+ beta (\S+) single (\S+)", blob)
    if m:
        out["beta"], out["single"] = m.group(1), m.group(2)
    for key, pat in (("rhoL", r"pvt liquid rho (\S+)"), ("rhoV", r"pvt vapour rho (\S+)")):
        m = re.search(pat, blob)
        if m:
            out[key] = m.group(1)
    m = re.search(r"pvt viscosity liquid (\S+) vapour (\S+)", blob)
    if m:
        out["muL"], out["muV"] = m.group(1), m.group(2)
    return out


def endpoints(blob):
    m = re.search(r"p range: (\S+) \.\. (\S+)", blob)
    return m.groups() if m else (None, None)


# ---------------------------------------------------------------- A + C + D
duct = read(CASE_DUCT)
blob_duct = run(PISO, duct, "duct")
pl = prop_line(blob_duct)
if not pl:
    fail("A: the liveFlash case printed no properties line")
    ref = {}
else:
    model, nu_lo, nu_hi, rho_lo, rho_hi, updated, maxrel, rhoL, muL, rhoV, muV, beta, single = pl
    if model != "liveFlash":
        fail("A: model came back as %s" % model)
    # the reference state, from the library's own application
    ref_case = ("composition { methane 0.5; propane 0.5; }\n"
                "temperature 300.0;\npressures (4.0e6);\nviscosity { model lbc; }\n")
    ref = pvt_report(run(PVT, ref_case, "pvtRef"))
    for got, want, name in ((rhoL, "rhoL", "liquid density"), (muL, "muL", "liquid viscosity"),
                            (rhoV, "rhoV", "vapour density"), (muV, "muV", "vapour viscosity"),
                            (beta, "beta", "vapour fraction")):
        if want not in ref:
            fail("A: chflow-pvt printed no %s" % want)
        elif got != ref[want]:
            fail("A: 3D %s is %s, chflow-pvt says %s -- the same composition must not"
                 " reach the same state through two answers" % (name, got, ref[want]))
    if all(got == ref.get(want) for got, want in
           ((rhoL, "rhoL"), (muL, "muL"), (rhoV, "rhoV"), (muV, "muV"), (beta, "beta"))):
        ok("A: 3D liveFlash repeats cf_pvt digit for digit: rhoL %s muL %s rhoV %s"
           " muV %s beta %s" % (rhoL, muL, rhoV, muV, beta))
    if nu_lo != nu_hi or rho_lo != rho_hi:
        fail("A: a uniform state printed a spread: nu %s .. %s" % (nu_lo, nu_hi))
    else:
        ok("A: the whole mesh carries one state (nu %s, rho %s)" % (nu_lo, rho_lo))
    # nu must equal mu/rho, checked against the digits both lines print
    if abs(float(muL) / float(rhoL) - float(nu_lo)) > 1e-4 * float(nu_lo):
        fail("A: nu %s is not mu/rho = %s" % (nu_lo, float(muL) / float(rhoL)))
    else:
        ok("A: nu is the quotient of the two reported numbers, not a third opinion")
    if single != ref.get("single"):
        fail("A: single-phase flag disagrees with chflow-pvt")

    # C. the Pascal reading
    m = re.search(r"p dynamic range \[Pa\]: (\S+) at rho (\S+)", blob_duct)
    if not m:
        fail("C: no [Pa] line from a case that declared a density")
    else:
        lo, hi = endpoints(blob_duct)
        want = (float(hi) - float(lo)) * float(m.group(2))
        got = float(m.group(1))
        if want == 0 or abs(got - want) > 1e-9 * abs(want):
            fail("C: [Pa] line reads %s, span x rho gives %s" % (got, want))
        else:
            ok("C: dP [Pa] = span x rho (%s) re-derived from the printed digits"
               % m.group(2))

blob_twin = run(PISO, read(CASE_TWIN), "twin")
if endpoints(blob_twin)[0] is not None and "dynamic range" in blob_twin:
    fail("C: the typed-nu case printed a Pascal line it cannot have computed")
else:
    ok("C: a case with no provider keeps its kinematic-only report")

# perCell
pc = prop_line(run(PISO, read(CASE_PERCELL), "percell"))
if not pc:
    fail("D: perCell case printed no properties line")
else:
    mr = float(pc[6])
    if not (0.0 < mr < 1e-12):
        fail("D: perCell maxRel = %s; expected a positive number far below 1e-12"
             " (the dynamic spread against a 4 MPa reference)" % mr)
    else:
        ok("D: per-cell re-flash ran on every cell and moved nu by %s -- measured,"
           " not assumed, evidence that constant nu was safe in this case" % pc[6])
    if float(pl[6]) != 0.0:
        fail("D: the uniform-state case reported maxRel %s, expected 0" % pl[6])
    else:
        ok("D: one flash for the whole mesh reports zero movement")
    if endpoints(run(PISO, read(CASE_PERCELL), "percell2")) != endpoints(blob_duct):
        fail("D: the per-cell variant changed the pressure field; at 4e-15 relative"
             " it must not move a printed digit")
    else:
        ok("D: and the flow itself is unchanged to the printed digits")

# ------------------------------------------------------------------- B
chan = run(PISO, read(CASE_CHANNEL), "channel")
tw = endpoints(blob_twin)
ch = endpoints(chan)
if ch != tw:
    fail("B: provider %s .. %s vs typed nu %s .. %s -- a constant provider must"
         " reproduce the number it replaced" % (ch[0], ch[1], tw[0], tw[1]))
else:
    ok("B: `model constant` is bit-identical to typing the same nu (%s .. %s)"
       % ch)
done_a = re.search(r"piso done: (.*)", blob_twin)
done_b = re.search(r"piso done: (.*)", chan)
if not done_a or done_a.group(1) != done_b.group(1):
    fail("B: the step reports differ between the provider run and the typed run")
else:
    ok("B: and the whole step report matches, not just the pressure")
if "properties come from the fluid model 'constant'" not in chan:
    fail("B: the provider run did not say where its viscosity came from")
else:
    ok("B: the run states which model supplied the fluid")

# ------------------------------------------------------------------- E, F
cpvt = run(COUPLED, read(CASE_COUPLED_PVT), "coupledPvt")
m = re.search(r"phases pvt: components (\d+) T (\S+) p (\S+) rhoL (\S+) rhoG (\S+)"
              r" muL (\S+) muG (\S+) beta (\S+) single (\S+) replaced rhoL (\S+)"
              r" rhoG (\S+) muL (\S+) muG (\S+)", cpvt)
if not m:
    fail("E: the coupled app printed no phases pvt line")
else:
    g = m.groups()
    for got, want, name in ((g[3], "rhoL", "liquid density"), (g[4], "rhoV", "gas density"),
                            (g[5], "muL", "liquid viscosity"), (g[6], "muV", "gas viscosity"),
                            (g[7], "beta", "vapour fraction")):
        if ref and got != ref.get(want):
            fail("E: coupled %s is %s where cf_pvt says %s" % (name, got, ref.get(want)))
    if ref and all(g[i] == ref[k] for i, k in ((3, "rhoL"), (4, "rhoV"), (5, "muL"),
                                               (6, "muV"), (7, "beta"))):
        ok("E: the 1D<->3D interface takes its phases from the same digits as the"
           " library: rhoL %s rhoG %s muL %s muG %s" % (g[3], g[4], g[5], g[6]))
    if not (float(g[9]) > 0 and float(g[10]) > 0):
        fail("E: nothing was replaced -- the typed values should have been there")
    else:
        ok("E: and it says what it replaced (rhoL %s -> %s, rhoG %s -> %s)"
           % (g[9], g[3], g[10], g[4]))

ctyped = run(COUPLED, read(CASE_COUPLED_TYPED), "coupledTyped")
qa = re.search(r"coupled solved: edge \S+ q (\S+) dp (\S+)", ctyped)
qb = re.search(r"coupled solved: edge \S+ q (\S+) dp (\S+)", cpvt)
if not qa or not qb:
    fail("E: a coupled run reported no solution line")
elif qa.group(1) == qb.group(1) and qa.group(2) == qb.group(2):
    fail("E: the live-flash coupling gave the same q and dp as the typed one; the"
         " flashed densities (451.85 / 54.75) differ from the typed (1200 / 200), so"
         " identical results would mean the flash was reported and then ignored")
else:
    ok("E: the coupled solution actually moves with the flashed phases:"
       " dp %s -> %s" % (qa.group(2), qb.group(2)))

# ------------------------------------------------------------------- F, G
def count(hay):
    return hay.count("pvt::") + hay.count("cf_pvt")


kernel = []
for dirpath, _dirs, files in os.walk(os.path.join(ROOT, "src/3d/src")):
    for fn in files:
        if fn.endswith((".cpp", ".h")):
            kernel.append(read(os.path.join(dirpath, fn)))
for dirpath, _dirs, files in os.walk(os.path.join(ROOT, "src/3d/include")):
    for fn in files:
        if fn.endswith(".h"):
            kernel.append(read(os.path.join(dirpath, fn)))
def strip_comments(text):
    out = []
    for line in text.split("\n"):
        t = line.strip()
        if t.startswith("//") or t.startswith("*") or t.startswith("/*"):
            continue
        out.append(line.split("//")[0])
    return "\n".join(out)


joined = strip_comments("\n".join(kernel))
if "pvt::" in joined or "cf_pvt" in joined:
    fail("F: the 3D kernel mentions a fluid library; the provider must reach it"
         " through IProperties only")
else:
    ok("F: cf3d contains no pvt:: and no cf_pvt -- the kernel stays library-free")

apps = []
for base in ("src/3d/apps", "src/coupling/apps", "src/coupling/src"):
    for dirpath, _dirs, files in os.walk(os.path.join(ROOT, base)):
        for fn in files:
            if fn.endswith((".cpp", ".h")):
                apps.append(read(os.path.join(dirpath, fn)))
refs = sum(a.count("pvt::") + a.count("cf_pvt") + a.count("cf/pvt/") for a in apps)
if refs < 20:
    fail("G: only %d pvt references on the 3D/coupling application paths; §10's"
         " baseline was 4 and the point of this increment was to put the fluid"
         " library on the main path" % refs)
else:
    ok("G: %d pvt references on the 3D/coupling app paths (baseline was 4, all in"
       " one VOF hook)" % refs)

# ------------------------------------------------------------------- H: refusals
both = duct.replace("properties\n{", "nu 1.0e-5;\n\nproperties\n{", 1)
refuse(PISO, both, "nu-and-properties", "declares both 'nu' and 'properties'")
empty = re.sub(r"properties\n\{.*?\n\}", "properties {\n}", duct, count=1, flags=re.S)
refuse(PISO, empty, "empty-block", "the block is empty")
nomodel = re.sub(r"model\s+liveFlash;", "", duct, count=1)
refuse(PISO, nomodel, "no-model", "no 'model' declared")
badmodel = duct.replace("model       liveFlash;", "model       air;", 1)
refuse(PISO, badmodel, "unknown-model", "unknown model 'air'")
nocomp = re.sub(r"composition \{[^}]*\}", "", duct, count=1)
refuse(PISO, nocomp, "no-composition", "needs a 'composition'")
notemp = re.sub(r"temperature 300\.0;", "", duct, count=1)
refuse(PISO, notemp, "no-temperature", "needs 'temperature'")
nopres = re.sub(r"pressure    4\.0e6;", "", duct, count=1)
refuse(PISO, nopres, "no-pressure", "needs 'temperature'")
negtemp = duct.replace("temperature 300.0;", "temperature -10.0;", 1)
refuse(PISO, negtemp, "negative-temperature", "positive in kelvin")
zeropres = duct.replace("pressure    4.0e6;", "pressure    0.0;", 1)
refuse(PISO, zeropres, "zero-pressure", "positive in Pa")
solidphase = duct.replace("phase       liquid;", "phase       solid;", 1)
refuse(PISO, solidphase, "solid-phase", "phase must be liquid or vapour")
# a state that is all liquid: 4 MPa at 190 K keeps propane liquid and methane dense
# 4 MPa at 190 K is all liquid: asking the gas model for properties there is the
# mistake this refusal exists to catch (tpFlash hands back the same density on
# both lines when one phase is absent, so a positive rho proves nothing).
cold = duct.replace("temperature 300.0;", "temperature 190.0;", 1)
cold = cold.replace("phase       liquid;", "phase       vapour;", 1)
refuse(PISO, cold, "no-such-phase", "single-phase LIQUID")
badvc = duct.replace("phase       liquid;", "phase       liquid;\n    criticalVolumes (1.0e-4);", 1)
refuse(PISO, badvc, "bad-criticalVolumes", "one value per component")
badtol = duct.replace("phase       liquid;", "phase       liquid;\n    flashTol 0;", 1)
refuse(PISO, badtol, "bad-flashTol", "flashTol must be positive")
# the steady app honours the same contract
simple_base = read(CASE_SIMPLE_BASE)          # a simple{} case that declares nu
with_props = simple_base.replace("nu 1.0e-5;", """nu 1.0e-5;

properties
{
    model constant;
    nu      0.01;
    rho     1000.0;
}""", 1)
refuse(SIMPLE, with_props, "simple-nu-and-properties", "declares both 'nu' and 'properties'")
only_props = with_props.replace("nu 1.0e-5;\n\n", "", 1)
if "nu 1.0e-5;" in only_props:
    only_props = only_props.replace("nu 1.0e-5;", "", 1)
refuse(SIMPLE, only_props.replace("    nu      0.01;", "    nu      0;"),
       "simple-zero-nu", "constant nu must be positive")
refuse(SIMPLE, only_props.replace("    rho     1000.0;\n", ""), "simple-no-rho",
       "needs both 'nu'")
# the coupling side
empty_pvt = read(CASE_COUPLED_PVT).replace(
    """            composition { methane 0.5; propane 0.5; };
            temperature 300.0;
            pressure    4.0e6;""", "")
refuse(COUPLED, empty_pvt, "coupled-empty-pvt", "the block is empty")
refuse(COUPLED, read(CASE_COUPLED_PVT).replace(
    "            composition { methane 0.5; propane 0.5; };\n", ""),
    "coupled-no-composition", "needs a 'composition'")
refuse(COUPLED, read(CASE_COUPLED_PVT).replace("            pressure    4.0e6;", ""),
       "coupled-no-pressure", "needs 'temperature'")
refuse(COUPLED, read(CASE_COUPLED_PVT).replace(
    "            temperature 300.0;", "            temperature 300.0;\n            flashMaxIter 0;"),
    "coupled-bad-maxiter", "flashMaxIter must be at least 1")

# ------------------------------------------------------------------- H
# 5.415 (W3): the ONLINE loop. Before this increment the provider was asked
# twice per run -- once at load and once after the solve -- so the flow could
# never feed back on the fluid it was carrying. The anchors below pin the
# switch, the counters, and the honest statement about this state: at 4 MPa
# with a ~1e-06 Pa dynamic spread the feedback is below the printed digits, so
# the two arms agree to the digit. That agreement is the measurement, not a
# claim that the loop is inert.
print("H  online property loop")
pc_text = read(CASE_PERCELL)


def online_line(blob):
    m = re.search(r"properties online: updates (\d+) moved (\d+) \((online|offline[^)]*)\)",
                  blob)
    return m.groups() if m else None


blob_on = run(PISO, pc_text, "online-default")
blob_off = run(PISO, pc_text.replace("perCell     yes;",
                                     "perCell     yes;\n    online no;"),
               "online-no")
on = online_line(blob_on)
off = online_line(blob_off)
if not on or not off:
    fail("H: no 'properties online' line (online %r, offline %r)" % (on, off))
else:
    if on[2] != "online" or int(on[0]) < 2:
        fail("H1: a default properties block must be online and asked more than "
             "once, got %r" % (on,))
    else:
        ok("H1: the default run is online -- %s updates inside the time loop, "
           "last one moved %s cells" % (on[0], on[1]))
    if not off[2].startswith("offline") or int(off[0]) != 0:
        fail("H2: `online no` must leave the loop unentered, got %r" % (off,))
    else:
        ok("H2: `online no` never enters the loop (0 updates) -- the pre-5.415 path")
    if endpoints(blob_on) != endpoints(blob_off):
        fail("H3: online changed the pressure endpoints (%r vs %r) at a state whose"
             " property spread is ~4e-15 relative -- that would mean the loop feeds"
             " back more than this state can produce"
             % (endpoints(blob_on), endpoints(blob_off)))
    else:
        ok("H3: online and offline agree to the printed digits here -- the feedback"
           " this state can produce is below the last digit, and that is measured")
refuse(PISO, pc_text.replace("perCell     yes;",
                             "perCell     yes;\n    online maybe;"),
       "online-bad-word", "online must be yes or no")

print("")
if FAILURES:
    print("FAILED: %d" % len(FAILURES))
    for f in FAILURES:
        print(" - %s" % f.splitlines()[0])
    sys.exit(1)
print("chflow-pvt-properties: all anchors passed")
