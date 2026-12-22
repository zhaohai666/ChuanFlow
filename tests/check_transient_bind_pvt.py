#!/usr/bin/env python3
"""Falsifiable checker for P1-17 (2): the transient coupled Python binding
must apply the case's declared detail.phases.pvt block (PR flash -> rho/mu
override), exactly as the steady coupling binding and the CLI coupled apps do.

Run with the chflow_core module importable (CTest sets PYTHONPATH) and the
transient coupled pvt case path as argv[1].  Pure stdlib; C++ stdout/stderr
is routed to /dev/null because the binding prints solver/progress lines.
"""
import os
import re
import sys
import tempfile

if len(sys.argv) != 2:
    print("usage: check_transient_bind_pvt.py <casePvt.dict>")
    sys.exit(2)

import chflow_core  # noqa: E402

BASE = open(sys.argv[1]).read()
FAILS = []
NCHECK = 0


def check(ok, what):
    global NCHECK
    NCHECK += 1
    if not ok:
        FAILS.append(what)


def close(a, b, rtol):
    d = abs(a - b)
    return d <= rtol * max(1.0, abs(a), abs(b))


def run(text):
    d = tempfile.mkdtemp()
    p = os.path.join(d, "case.dict")
    with open(p, "w") as f:
        f.write(text)
    saved_out = os.dup(1)
    saved_err = os.dup(2)
    dn = os.open(os.devnull, os.O_WRONLY)
    os.dup2(dn, 1)
    os.dup2(dn, 2)
    try:
        r = chflow_core.solve_transient_coupled_case(p, 0)
        st = r.steps[-1]
        e = st.edges[0]
        return ("ok", {
            "steps": len(r.steps),
            "q": float(e.q),
            "p": float(e.p_rise_pa),
            "dp": float(e.dp_pa),
            "flow": [float(x) for x in st.flow_rate],
            "press": [float(x) for x in st.pressure],
        })
    except Exception as ex:  # noqa: BLE001
        return ("err", type(ex).__name__ + ": " + str(ex))
    finally:
        os.dup2(saved_out, 1)
        os.dup2(saved_err, 2)
        os.close(saved_out)
        os.close(saved_err)
        os.close(dn)


# (a) the declared pvt case: PR flash 50/50 methane/propane at 300 K, 4 MPa.
st, pvt = run(BASE)
check(st == "ok", "pvt case runs: %s" % (pvt,))
check(st == "ok" and pvt["steps"] == 6, "pvt case 6 steps")

# (b) typed twin carrying exactly the flash numbers printed by the binding
# (the same 50/50 300 K 4 MPa flash as the steady coupledPvtPhases anchor).
FLASH_BLOCK = """    phases {
        rhoL 451.85233223; rhoG 54.7538731634; muL 9.30131100712e-05; muG 1.15093467851e-05;
        alpha ( 1 1 0 0 );
        gravity ( -2 0 0 );
    }
"""
twin_flash_text = re.sub(r"\n    phases \{.*?\n    \}\n", FLASH_BLOCK, BASE,
                         count=1, flags=re.S)
check(twin_flash_text != BASE, "flash twin built")
st2, fl = run(twin_flash_text)
check(st2 == "ok", "flash twin runs: %s" % (fl,))
# (c) un-overridden twin: same deck without the pvt-derived densities/viscosities.
twin_plain_text = re.sub(r"\n    phases \{.*?\n    \}\n", "\n", BASE,
                         count=1, flags=re.S)
check("    phases {" not in twin_plain_text, "plain twin has no pvt block")
st3, pl = run(twin_plain_text)
check(st3 == "ok", "plain twin runs: %s" % (pl,))

if st == "ok" and st2 == "ok" and st3 == "ok":
    for key in ("q", "p", "dp"):
        check(close(pvt[key], fl[key], 1e-5),
              "pvt == typed flash twin on %s (%.12g vs %.12g)"
              % (key, pvt[key], fl[key]))
    check(len(pvt["flow"]) == len(fl["flow"]) == 4, "4 edge flow rates")
    for i, (a, b) in enumerate(zip(pvt["flow"], fl["flow"])):
        check(close(a, b, 1e-5),
              "pvt == typed flash twin on flow[%d] (%.12g vs %.12g)" % (i, a, b))
    for i, (a, b) in enumerate(zip(pvt["press"], fl["press"])):
        check(close(a, b, 1e-5),
              "pvt == typed flash twin on pressure[%d] (%.12g vs %.12g)" % (i, a, b))
    # The whole point: pvt override must materially change the answer vs no pvt.
    dq = abs(pvt["q"] - pl["q"]) / abs(pl["q"])
    ddp = abs(pvt["dp"] - pl["dp"]) / abs(pl["dp"])
    check(dq > 1e-3, "pvt differs from un-overridden twin q (rel %.3e)" % dq)
    check(ddp > 1e-2, "pvt differs from un-overridden twin dp (rel %.3e)" % ddp)

# (d) refusals: malformed pvt must fail loudly (pre-fix: silently ignored).
REFUSALS = [
    ("missing temperature", BASE.replace("temperature 300.0;", ""),
     "needs 'temperature'"),
    ("missing pressure", BASE.replace("pressure    4.0e6;", ""),
     "needs 'temperature'"),
    ("negative pressure", BASE.replace("pressure    4.0e6;", "pressure -1;"),
     "pressure must be positive"),
    ("missing composition", re.sub(r"composition \{[^}]*\};", "", BASE, count=1),
     "needs a 'composition' block"),
    ("empty composition",
     BASE.replace("composition { methane 0.5; propane 0.5; };", "composition { };"),
     "composition is empty"),
]
for tag, txt, needle in REFUSALS:
    check(txt != BASE, "refusal %s applied" % tag)
    st_r, info = run(txt)
    check(st_r == "err" and "phases.pvt:" in info and needle in info,
          "refusal %s: %s" % (tag, info[:160]))

if FAILS:
    print("transient pvt FAILED %d of %d checks:" % (len(FAILS), NCHECK))
    for f in FAILS[:30]:
        print("  -", f)
    sys.exit(1)
print("transient pvt OK: %d checks -- binding applies PR flash pvt "
      "(pvt==typed flash twin, != un-overridden twin), 5 refusals" % NCHECK)
