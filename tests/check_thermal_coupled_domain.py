#!/usr/bin/env python3
"""5.727 (SEPTH) -- the extended coupled thermal-hydraulic domain.

The coupled steady thermal solvers used to refuse three classes of networks:
a black-oil network and a live-flash fluid in the monolithic (p, T) Newton, and
a separator row in every coupled thermal sweep. This file audits what replaced
those refusals:

  A. The certified analytic monolithic domain is untouched. The 5.462 deck
     still reports the analytic ledger (15 single-pass evaluations, (p+T)^2
     entries, ppSelfDiff 0, ptProbeMax 0) and prints NO `monolithicJacobian`
     line; removing `mode monolithic` still prints no monolithic line at all.

  B. Black-oil monolithic. Accepted on the measured cross-block path: the
     ledger says `monolithicJacobian measured`, measuredColumns == p + T, the
     fixed point equals the Picard field to 1e-6 K and 0.1 Pa, `dpMoved` is no
     without a temperature-reading row and yes with `temperatureFeedback true`,
     where the measured J_pt probe is strictly nonzero.

  C. Live-flash monolithic. Accepted on the same path with a free pressure
     unknown: J_pt probe strictly nonzero, dpMoved yes, fixed point equals the
     Picard field (temperature to 1e-5 K, pressure to 0.1 Pa), still ONE dense
     augmented solve per Newton step and ZERO nested pressure Newtons.

  D. EOS Joule-Thomson row accepted, lands on the Picard field.

  E. Separator row enthalpy split (all three modes). A separator is an enthalpy
     splitter: the feed leaves at its node, the liquid and gas streams enter the
     two derived outlet nodes at the stage temperature (declared sepTemperature,
     otherwise the arriving feed node's temperature) carrying the flash's own
     mass split. The checker re-derives the mixed outlet temperature from the
     reported split masses, the mixing stream and the reported heat capacities;
     pins mass closure (liquid + gas == feed); proves the coupled feed
     temperature reaches the flash itself (rs/bo move when the stage moves);
     and pins the three modes to one fixed point plays the outer loop cheaply.

  F. Refusals that stay loud: constant-property monolithic (no march to
     couple), a separator outlet with a fixed pressure, and a separator with no
     heat capacity to mix its split.

usage: check_thermal_coupled_domain.py [exe] [thermalMonolithic case.dict]
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-steady"
CASES = os.path.join(HERE, "cases")
EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
MONO_CASE = (os.path.abspath(sys.argv[2]) if len(sys.argv) > 2
             else os.path.join(CASES, "thermalMonolithic", "case.dict"))

fails = []
accepted = 0
refused = 0


def check(name, cond, detail=""):
    global accepted
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accepted += 1
    else:
        fails.append(name)


def run(text, tag="case"):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, tag + ".dict")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, (p.stdout or "") + (p.stderr or "")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def refuse(label, text, needle):
    global refused
    rc, out = run(text, "refuse")
    ok = rc != 0 and needle in out
    print(f"{'ok:  ' if ok else 'FAIL:'} refused: {label}"
          f"{'' if ok else ' (rc=%d)' % rc}")
    if ok:
        refused += 1
    else:
        fails.append("refused: " + label)


# ------------------------------------------------------------------- parsers
def coupling(out):
    m = re.search(
        r"thermalCoupling sweeps (\d+) maxMove (\S+) tolerance (\S+) "
        r"relax (\S+) converged (\w+) dpMoved (\w+) referenceCp (\S+) "
        r"mode (\S+) outer (\d+)", out)
    if not m:
        return None
    return {"sweeps": int(m.group(1)), "maxMove": float(m.group(2)),
            "converged": m.group(5) == "yes", "dpMoved": m.group(6) == "yes",
            "mode": m.group(8), "outer": int(m.group(9))}


def mono(out):
    m = re.search(
        r"monolithic unknowns p (\d+) T (\d+) hydraulicEvaluations (\d+) "
        r"denseLinearSolves (\d+) nestedPressureNewtons (\d+) ptProbeMax (\S+) "
        r"auditEntries (\d+) auditMaxAbsDiff (\S+) auditMaxAbsFd (\S+) "
        r"ppSelfDiff (\S+) ppFdProbe (\S+) elapsedMs (\S+)", out)
    if not m:
        return None
    return {"p": int(m.group(1)), "T": int(m.group(2)),
            "evals": int(m.group(3)), "dense": int(m.group(4)),
            "nested": int(m.group(5)), "ptProbe": float(m.group(6)),
            "entries": int(m.group(7)), "auditDiff": float(m.group(8)),
            "auditFd": float(m.group(9)), "ppSelf": float(m.group(10)),
            "ppProbe": float(m.group(11))}


def mono_domain(out):
    m = re.search(
        r"monolithicJacobian (\w+) measuredColumns (\d+) ppSelfDiff (\S+) "
        r"ppFdScale (\S+)", out)
    if not m:
        return None
    return {"jacobian": m.group(1), "columns": int(m.group(2)),
            "ppSelf": float(m.group(3)), "ppFdScale": float(m.group(4))}


def nodes_t(out):
    return {m.group(1): float(m.group(2))
            for m in re.finditer(r"thermalNode (\w+) T ([0-9.eE+-]+)", out)}


def nodes_p(out):
    return {m.group(1): float(m.group(2))
            for m in re.finditer(r"\bnode (\w+) p ([0-9.eE+-]+)", out)}


def ends(out):
    r = {}
    for m in re.finditer(
            r"thermalEnd (\w+) Tin ([0-9.eE+-]+) Tout ([0-9.eE+-]+) "
            r"mdot ([0-9.eE+-]+) cp ([0-9.eE+-]+)", out):
        r[m.group(1)] = {"Tin": float(m.group(2)), "Tout": float(m.group(3)),
                         "mdot": float(m.group(4)), "cp": float(m.group(5))}
    return r


def separators(out):
    r = {}
    for m in re.finditer(
            r"separator (\w+) stageP (\S+) outletP (\S+) feed (\S+) "
            r"liquid (\S+) gas (\S+) entrained (\S+) closure (\S+) rs (\S+) "
            r"bo (\S+) bg (\S+) gasLiberated (\S+)", out):
        r[m.group(1)] = {
            "stageP": float(m.group(2)), "outletP": float(m.group(3)),
            "feed": float(m.group(4)), "liquid": float(m.group(5)),
            "gas": float(m.group(6)), "entrained": float(m.group(7)),
            "closure": float(m.group(8)), "rs": float(m.group(9)),
            "bo": float(m.group(10)), "bg": float(m.group(11))}
    return r


def max_tdiff(a, b):
    return max((abs(a[n] - b.get(n, 1e9)) for n in a), default=0.0)


def max_pdiff(a, b):
    return max((abs(a[n] - b.get(n, 1e9)) for n in a), default=0.0)


# ============================================================ A. analytic pin
MONO_TEXT = open(MONO_CASE, encoding="utf-8").read()
rc, out_m = run(MONO_TEXT, "mono_analytic")
led = mono(out_m)
check("analytic monolithic deck unchanged: 15 evaluations, 36 entries, ppSelf 0",
      led is not None and led["evals"] == 15 and led["entries"] == 36
      and led["ppSelf"] == 0.0 and led["ptProbe"] == 0.0,
      f"rc={rc}")
check("analytic monolithic deck prints no measured-domain ledger line",
      "monolithicJacobian" not in out_m, "")
rc, out_def = run(MONO_TEXT.replace("    mode monolithic;\n", ""), "mono_default")
check("undeclared default prints no monolithic ledger at all",
      "monolithic unknowns" not in out_def
      and "monolithicJacobian" not in out_def, "")

# ================================================== B. black-oil monolithic
BO = open(os.path.join(CASES, "steadyThermalCoupledBo", "case.dict"),
          encoding="utf-8").read()
BO_MONO = BO.replace("thermalCoupling\n{",
                     "thermalCoupling\n{\n    mode monolithic;\n"
                     "    newtonMaxIter 40;\n    newtonTol 1e-10;\n"
                     "    tolerance 1e-10;")
rc, out_bm = run(BO_MONO, "bo_mono")
cbm, lbm, dbm = coupling(out_bm), mono(out_bm), mono_domain(out_bm)
check("black-oil monolithic converges", cbm is not None and cbm["converged"],
      f"rc={rc} outer={cbm['outer'] if cbm else None}")
check("black-oil monolithic runs on the measured cross-block path",
      dbm is not None and dbm["jacobian"] == "measured"
      and lbm is not None and dbm["columns"] == lbm["p"] + lbm["T"],
      f"domain={dbm}")
if dbm is not None and lbm is not None:
    check("black-oil hydraulic block stays the shared single-pass law",
          dbm["ppSelf"] <= 1e-4,
          f"ppSelf={dbm['ppSelf']:.3e} scale={dbm['ppFdScale']:.3e}")
    check("black-oil monolithic keeps zero nested pressure Newtons",
          lbm["nested"] == 0 and lbm["dense"] >= 1,
          f"nested={lbm['nested']} dense={lbm['dense']}")
check("black-oil monolithic says dpMoved no (isothermal fluid class)",
      cbm is not None and not cbm["dpMoved"], "")
rc, out_bp = run(BO, "bo_picard")
cbp = coupling(out_bp)
check("black-oil monolithic matches the Picard field",
      cbp is not None and cbp["converged"]
      and max_tdiff(nodes_t(out_bm), nodes_t(out_bp)) < 1e-6
      and max_pdiff(nodes_p(out_bm), nodes_p(out_bp)) < 0.1,
      f"dT={max_tdiff(nodes_t(out_bm), nodes_t(out_bp)):.3e} "
      f"dp={max_pdiff(nodes_p(out_bm), nodes_p(out_bp)):.3e}")

# black oil that DOES read its temperature back into the hydraulics
BOFB = open(os.path.join(CASES, "blackOilTemperatureFeedback", "case.dict"),
            encoding="utf-8").read()
BOFB_MONO = BOFB.replace("thermalCoupling\n{",
                         "thermalCoupling\n{\n    mode monolithic;\n"
                         "    newtonMaxIter 40;\n    newtonTol 1e-9;")
rc, out_fm = run(BOFB_MONO, "bofb_mono")
cfm, lfm, dfm = coupling(out_fm), mono(out_fm), mono_domain(out_fm)
rc, out_fp = run(BOFB, "bofb_picard")
cfp = coupling(out_fp)
check("black-oil temperatureFeedback monolithic converges",
      cfm is not None and cfm["converged"], f"rc={rc}")
check("black-oil temperatureFeedback moves dp and prices a nonzero J_pt",
      cfm is not None and cfm["dpMoved"] and lfm is not None
      and lfm["ptProbe"] > 0.0,
      f"ptProbeMax={lfm['ptProbe'] if lfm else None}")
check("black-oil temperatureFeedback monolithic matches the Picard field",
      cfp is not None and cfp["converged"] and dfm is not None
      and dfm["jacobian"] == "measured"
      and max_tdiff(nodes_t(out_fm), nodes_t(out_fp)) < 1e-5
      and max_pdiff(nodes_p(out_fm), nodes_p(out_fp)) < 0.1,
      f"dT={max_tdiff(nodes_t(out_fm), nodes_t(out_fp)):.3e} "
      f"dp={max_pdiff(nodes_p(out_fm), nodes_p(out_fp)):.3e}")

# ================================================ C. live-flash monolithic
LIVE = """fluid
{
    pvt
    {
        pressure ( 0.5e6 1.0e6 2.0e6 3.0e6 );
        temperature 330.0;
        compositional
        {
            composition { methane 0.95; ethane 0.05; }
            temperature 330.0;
            liveFlash true;
        }
    }
}
thermalCoupling
{
    %s
    tolerance 1e-8;
    referenceHeatCapacity 2400;
    newtonMaxIter 12;
    newtonTol 1e-9;
}
nodes
{
    S { pressure 2.0e6; temperature 360.0; }
    M { }
    D { pressure 1.0e6; }
}
pipes
{
    H { from S; to M; length 400; diameter 0.05; roughness 1.0e-5; elevation 0;
        wallHeatTransfer 3; wallTemperature 270; heatCapacity 2400;
        jouleThomson 5.0e-7; temperatureFeedback true; }
    LINE { from M; to D; length 800; diameter 0.05; roughness 1.0e-5; elevation 0;
        wallHeatTransfer 3; wallTemperature 270; heatCapacity 2400;
        jouleThomson 5.0e-7; temperatureFeedback true; }
}
solve { maxIter 100; tol 1e-11; }
"""
rc, out_lm2 = run(LIVE % "mode monolithic;", "live_mono")
clm2, llm2, dlm2 = coupling(out_lm2), mono(out_lm2), mono_domain(out_lm2)
check("live-flash monolithic converges", clm2 is not None and clm2["converged"],
      f"rc={rc} outer={clm2['outer'] if clm2 else None}")
check("live-flash monolithic prices a nonzero J_pt instead of refusing",
      llm2 is not None and llm2["ptProbe"] > 0.0
      and dlm2 is not None and dlm2["jacobian"] == "measured",
      f"ptProbeMax={llm2['ptProbe'] if llm2 else None}")
check("live-flash monolithic moves dp and keeps one dense solve per step",
      clm2 is not None and clm2["dpMoved"] and llm2 is not None
      and llm2["nested"] == 0
      and llm2["dense"] == clm2["outer"]
      and dlm2 is not None and dlm2["columns"] == llm2["p"] + llm2["T"],
      f"dense={llm2['dense'] if llm2 else None} outer="
      f"{clm2['outer'] if clm2 else None}")
rc, out_lp2 = run(LIVE % "", "live_picard")
clp2 = coupling(out_lp2)
check("live-flash monolithic matches the Picard field",
      clp2 is not None and clp2["converged"] and clp2["dpMoved"]
      and max_tdiff(nodes_t(out_lm2), nodes_t(out_lp2)) < 1e-5
      and max_pdiff(nodes_p(out_lm2), nodes_p(out_lp2)) < 0.1,
      f"dT={max_tdiff(nodes_t(out_lm2), nodes_t(out_lp2)):.3e} "
      f"dp={max_pdiff(nodes_p(out_lm2), nodes_p(out_lp2)):.3e}")

# ================================================ D. EOS Joule-Thomson row
EOS = """fluid
{
    pvt
    {
        pressure ( 0.5e6 1.0e6 2.0e6 3.0e6 4.0e6 );
        temperature 330.0;
        compositional
        {
            composition { methane 0.95; ethane 0.05; }
            temperature 330.0;
            liveFlash false;
        }
    }
}
thermalCoupling
{
    %s
    referenceHeatCapacity 2100;
    newtonTol 1e-10;
}
nodes { S { pressure 2.0e6; temperature 360; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; heatCapacity 2200; jouleThomson eos; } }
solve { maxIter 100; tol 1e-11; }
"""
rc, out_em2 = run(EOS % "mode monolithic;", "eos_mono")
cem2, dem2 = coupling(out_em2), mono_domain(out_em2)
rc, out_ep2 = run(EOS % "", "eos_picard")
cep2 = coupling(out_ep2)
check("EOS Joule-Thomson row accepted by monolithic (measured path)",
      cem2 is not None and cem2["converged"]
      and dem2 is not None and dem2["jacobian"] == "measured", f"rc={rc}")
check("EOS Joule-Thomson monolithic matches the Picard field",
      cep2 is not None and cep2["converged"]
      and max_tdiff(nodes_t(out_em2), nodes_t(out_ep2)) < 1e-6,
      f"dT={max_tdiff(nodes_t(out_em2), nodes_t(out_ep2)):.3e}")

# ================================================== E. separator enthalpy split
SEP_HEAD = """fluid { blackoil {
    gasGravity 0.75;
    oilDensity 850.0;
    gor 100.0;
    waterCut 0.1;
    waterDensity 1000.0;
    temperature 320.0;
} }
nodes {
    IN { temperature 380.0; }
    COLD { pressure 2.0e6; temperature 300.0; }
    OUT {}
    GAS {}
    TANK { pressure 1.0e5; temperature 350.0; }
}
sources { s1 { node IN; rate 2.0e-3; } }
pipes {
    SEP {
        from IN; to OUT; length 0.0; diameter 0.0;
        separator {
            gasNode GAS;
            efficiency 0.9;
            dP 1.0e4;
            %s
        }
    }
    W { from COLD; to GAS; length 600.0; diameter 0.05; roughness 1.0e-5; }
    LIQ { from OUT; to TANK; length 500.0; diameter 0.05; roughness 0.0; }
    GASL { from GAS; to TANK; length 500.0; diameter 0.05; roughness 0.0; }
}
thermalCoupling
{
    %s
    maxSweeps 60;
    tolerance 1e-9;
    referenceHeatCapacity 2400;
    newtonMaxIter 20;
    newtonTol 1e-9;
}
solve { maxIter 100; tol 1e-12; }
"""

# stage follows the arriving feed node (380 K)
SEP_FEED = SEP_HEAD % ("", "")
modes = {"picard": SEP_FEED,
         "implicit": SEP_HEAD % ("", "mode implicit;\n    jacobian fd;"),
         "monolithic": SEP_HEAD % ("", "mode monolithic;")}
outs = {}
for mode, text in modes.items():
    rc, out = run(text, "sep_" + mode)
    outs[mode] = (rc, out)
    c = coupling(out)
    check(f"separator deck converges in mode {mode}",
          c is not None and c["converged"], f"rc={rc}")
    nt = nodes_t(out)
    check(f"separator outlets leave at the feed-node stage temperature ({mode})",
          nt.get("OUT") is not None and abs(nt["OUT"] - 380.0) < 1e-6
          and abs(nt.get("GAS", 0.0) - 380.0) > 1e-9,
          f"OUT={nt.get('OUT')} GAS={nt.get('GAS')}")

rc, out_p = outs["picard"]
nt_p, nt_i, nt_m = nodes_t(out_p), nodes_t(outs["implicit"][1]), \
    nodes_t(outs["monolithic"][1])
check("separator split: picard and implicit land on one field",
      max_tdiff(nt_p, nt_i) < 1e-6,
      f"dT={max_tdiff(nt_p, nt_i):.3e}")
check("separator split: monolithic lands on the same field",
      max_tdiff(nt_p, nt_m) < 1e-6,
      f"dT={max_tdiff(nt_p, nt_m):.3e}")

# re-derive the mixed gas-outlet temperature from the reported split masses,
# the mixing stream and the reported heat capacities
sep_p = separators(out_p).get("SEP")
end_p = ends(out_p)
if sep_p is None or "W" not in end_p or "GAS" not in nt_p:
    check("separator report parsed", False, "missing separator/W/GAS lines")
else:
    stage = 380.0
    mix = ((sep_p["gas"] * 2400.0 * stage
            + end_p["W"]["mdot"] * end_p["W"]["cp"] * end_p["W"]["Tout"])
           / (sep_p["gas"] * 2400.0 + end_p["W"]["mdot"] * end_p["W"]["cp"]))
    check("gas outlet mixes the separator gas split with the cold stream",
          abs(nt_p["GAS"] - mix) < 1e-6,
          f"T_GAS={nt_p['GAS']:.9f} re-derived={mix:.9f}")
    check("separator mass closes (liquid + gas == feed)",
          abs(sep_p["liquid"] + sep_p["gas"] - sep_p["feed"])
          <= 1e-12 * sep_p["feed"] and abs(sep_p["closure"]) <= 1e-12,
          f"closure={sep_p['closure']:.3e}")
    check("separator feed row reports the stage as its outlet temperature",
          abs(end_p["SEP"]["Tout"] - stage) < 1e-6,
          f"Tout={end_p['SEP']['Tout']}")
    check("separator feed row's reported mass rate equals the flash feed",
          abs(abs(end_p["SEP"]["mdot"]) - sep_p["feed"]) <= 1e-9 * sep_p["feed"],
          f"{end_p['SEP']['mdot']} vs {sep_p['feed']}")

# a declared stage temperature wins over the feed node
SEP_FIXED = SEP_HEAD % ("temperature 330.0;", "")
rc, out_fx = run(SEP_FIXED, "sep_fixed")
nt_fx = nodes_t(out_fx)
sep_fx = separators(out_fx).get("SEP")
check("declared separator temperature fixes the outlet stage (330 K)",
      nt_fx.get("OUT") is not None and abs(nt_fx["OUT"] - 330.0) < 1e-6,
      f"T_OUT={nt_fx.get('OUT')}")
if sep_fx is not None and sep_p is not None:
    check("feed temperature reaches the separator flash (rs moves with stage)",
          abs(sep_p["rs"] - sep_fx["rs"]) > 0.1,
          f"rs(380K)={sep_p['rs']:.6f} rs(330K)={sep_fx['rs']:.6f}")

# ================================================== F. refusals that stay loud
REF_CONST = """fluid { rho 850; mu 0.1; }
thermalCoupling
{
    mode monolithic;
    referenceHeatCapacity 2100;
    newtonTol 1e-10;
}
nodes { S { pressure 2.0e6; temperature 360; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; } }
solve { maxIter 100; tol 1e-11; }
"""
refuse("monolithic with no pvt fluid", REF_CONST, "monolithic with no pvt fluid")

SEP_FIXEDP = (SEP_HEAD % ("", "mode monolithic;")).replace(
    "    OUT {}\n", "    OUT { pressure 1.0e6; }\n")
refuse("separator outlet declared with a fixed pressure", SEP_FIXEDP,
       "outlet node is declared with a fixed pressure")

SEP_NOCP = (SEP_HEAD % ("", "mode monolithic;")).replace(
    "    referenceHeatCapacity 2400;\n", "")
refuse("separator split without any heat capacity", SEP_NOCP,
       "needs a heat capacity to mix the stream")

print()
print(f"accepted criteria: {accepted}; refusals pinned: {refused}")
if fails:
    print(f"{len(fails)} criterion(s) failed")
    raise SystemExit(1)
print("all criteria passed (coupled domain: black oil, live flash, EOS-JT, "
      "separator enthalpy split)")
