#!/usr/bin/env python3
"""5.569 (CHTCONTACT): thermal contact resistance at the CHT solid-fluid
interface.

`cht { contactResistance Rc; }` (m2 K/W, finite >= 0) inserts a temperature
jump between the two sides: q = (T_s - T_f)/Rc with q the solid->fluid flux.
The 1D two-layer series resistance becomes

    R_tot = L_s/k_s + L_f/k_f + Rc,      q = (T_L - T_R)/R_tot,
    T_s   = T_L - q L_s/k_s,             T_f = T_s - q Rc = T_R + q L_f/k_f,

with every layer profile linear. The checker rebuilds all of it from the
case constants, requires flux continuity and both profiles, checks a second
resistance arm (Rc 0.5) is monotone, keeps Rc = 0/absent byte-identical to
the perfect-contact path, and pins the loud refusals.

usage: check_cht_contact.py <solver-binary> <case.dict>
"""
import os
import re
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
ncheck = 0


def check(cond, msg):
    global ncheck
    ncheck += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel, abs_=0.0):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def scalar(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", txt)
    if not m:
        raise RuntimeError("no scalar " + key)
    return float(m.group(1))


def block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m:
        raise RuntimeError("no " + name + " block")
    start = m.end() - 1
    depth = 0
    for j in range(start, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[start + 1:j]
    raise RuntimeError("unbalanced " + name + " block")


def vectors(block_text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(\s*(" + NUM + r")\s+("
                  + NUM + r")\s+(" + NUM + r")\s*\)", block_text)
    return tuple(float(m.group(i)) for i in (1, 2, 3))


if len(sys.argv) != 3:
    raise SystemExit("usage: check_cht_contact.py <solver-binary> <case.dict>")
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


TMP = tempfile.mkdtemp(prefix="cf_chtcontact_")


def geom(txt):
    cd = block(txt, "cht")
    sd = block(cd, "solid")
    fd = block(cd, "fluid")
    ks, kf = scalar(sd, "k"), scalar(fd, "k")
    TL, TR = scalar(sd, "outerT"), scalar(fd, "outerT")
    sb, fb = block(sd, "block"), block(fd, "block")
    smin, smax, snc = vectors(sb, "min"), vectors(sb, "max"), vectors(sb, "cells")
    fmin, fmax, fnc = vectors(fb, "min"), vectors(fb, "max"), vectors(fb, "cells")
    Ls, Lf = smax[0] - smin[0], fmax[0] - fmin[0]
    Ns, Nf = int(snc[0]), int(fnc[0])
    Rc = float(re.search(r"\bcontactResistance\s+(" + NUM + r")\s*;",
                         cd).group(1))
    return dict(ks=ks, kf=kf, TL=TL, TR=TR, Ls=Ls, Lf=Lf, Ns=Ns, Nf=Nf,
                smin=smin[0], fmin=fmin[0], Rc=Rc)


def arm(tag, text):
    g = geom(text)
    rc, out = run(text, tag)
    check(rc == 0, "%s: solver rc=%d (%s)" % (tag, rc, out[-300:]))
    Rtot = g["Ls"] / g["ks"] + g["Lf"] / g["kf"] + g["Rc"]
    q = (g["TL"] - g["TR"]) / Rtot
    Ts = g["TL"] - q * g["Ls"] / g["ks"]
    Tf = Ts - q * g["Rc"]
    check(close(Tf, g["TR"] + q * g["Lf"] / g["kf"], 1e-10, 1e-8),
          "%s: Tf two ways"% tag)
    mi = re.search(r"cht interface: T (" + NUM + r") fluxMismatch (" + NUM
                   + r") outerIters (\d+)", out)
    check(mi is not None, "%s: interface line" % tag)
    mc = re.search(r"cht contact: resistance (" + NUM + r") solidT (" + NUM
                   + r") fluidT (" + NUM + r") drop (" + NUM + r") flux ("
                   + NUM + r")", out)
    check(mc is not None, "%s: contact line" % tag)
    mf = re.search(r"cht flux: solid outer (" + NUM + r") solid iface ("
                   + NUM + r") fluid iface (" + NUM + r") fluid outer ("
                   + NUM + r")", out)
    check(mf is not None, "%s: flux line" % tag)
    if not (mi and mc and mf):
        return g, q, Ts, Tf, out
    Ti = float(mi.group(1))
    mis = float(mi.group(2))
    iters = int(mi.group(3))
    rcn, sTn, fTn, drop, flx = (float(mc.group(i)) for i in range(1, 6))
    so, si, fi, fo = (float(mf.group(i)) for i in range(1, 5))
    check(close(Ti, Ts, 1e-8, 1e-6), "%s: interface T %g != Ts %g" % (tag, Ti, Ts))
    check(close(sTn, Ts, 1e-8, 1e-6), "%s: solidT %g != %g" % (tag, sTn, Ts))
    check(close(fTn, Tf, 1e-8, 1e-6), "%s: fluidT %g != %g" % (tag, fTn, Tf))
    check(close(drop, Ts - Tf, 1e-8, 1e-6) and close(drop, q * g["Rc"], 1e-8, 1e-6),
          "%s: jump %g != %g" % (tag, drop, Ts - Tf))
    check(close(rcn, g["Rc"], 1e-12), "%s: echoed Rc %g" % (tag, rcn))
    check(close(flx, q, 1e-6, 1e-4), "%s: contact flux %g != q %g" % (tag, flx, q))
    check(close(si, q, 1e-6, 1e-4) and close(fi, -q, 1e-6, 1e-4),
          "%s: flux continuity si=%g fi=%g q=%g" % (tag, si, fi, q))
    check(close(so, -q, 1e-6, 1e-4) and close(fo, q, 1e-6, 1e-4),
          "%s: outer flux %g/%g q=%g" % (tag, so, fo, q))
    check(mis / abs(q) <= 1e-6, "%s: mismatch %g (q=%g)" % (tag, mis, q))
    check(iters <= 10, "%s: outerIters %d" % (tag, iters))
    solidT = {int(m.group(1)): float(m.group(2)) for m in re.finditer(
        r"cht solid cell (\d+): T (" + NUM + r")", out)}
    fluidT = {int(m.group(1)): float(m.group(2)) for m in re.finditer(
        r"cht fluid cell (\d+): T (" + NUM + r")", out)}
    check(len(solidT) == g["Ns"] and len(fluidT) == g["Nf"],
          "%s: cell records %d/%d != %d/%d" % (tag, len(solidT), len(fluidT),
                                               g["Ns"], g["Nf"]))
    dxs = g["Ls"] / g["Ns"]
    for i, T in solidT.items():
        xc = g["smin"] + (i + 0.5) * dxs
        Ta = g["TL"] - q * xc / g["ks"]
        check(abs(T - Ta) <= 1e-6, "%s: solid cell %d %g != %g" % (tag, i, T, Ta))
    dxf = g["Lf"] / g["Nf"]
    for i, T in fluidT.items():
        xc = g["fmin"] + (i + 0.5) * dxf
        Ta = Tf - q * (xc - g["fmin"]) / g["kf"]
        check(abs(T - Ta) <= 1e-6, "%s: fluid cell %d %g != %g" % (tag, i, T, Ta))
    return g, q, Ts, Tf, out


g1, q1, Ts1, Tf1, out1 = arm("Rc0225", BASE)
check(g1["Rc"] == 0.25, "deck Rc = 0.25")
check(close(q1, 400.0 / 3.0, 1e-8), "q0 = %g" % q1)
check(close(Ts1, 1400.0 / 3.0, 1e-8) and close(Tf1, 1300.0 / 3.0, 1e-8),
      "Ts/Tf = %g/%g" % (Ts1, Tf1))

# second resistance arm: Rc 0.5
arm2 = BASE.replace("contactResistance 0.25;", "contactResistance 0.5;")
g2, q2, Ts2, Tf2, out2 = arm("Rc05", arm2)
check(q2 < q1 and Ts2 > Ts1 and Tf2 < Tf1,
      "monotone with Rc: q %g<%g Ts %g>%g Tf %g<%g"
      % (q2, q1, Ts2, Ts1, Tf2, Tf1))
check(close(q2, 200.0 / 1.75, 1e-8), "q(Rc=0.5) = %g" % q2)

# default twin: Rc 0 or absent -> original path, no contact line
plain = re.sub(r"\s*contactResistance\s+" + NUM + r"\s*;\s*\n", "\n", BASE)
zero = re.sub(r"contactResistance\s+" + NUM + r"\s*;",
              "contactResistance 0;", BASE)
rc0, out_p = run(plain, "plain")
rc1, out_z = run(zero, "zero")
check(rc0 == 0 and rc1 == 0, "default twins run")
check(out_p == out_z, "absent Rc and Rc=0 byte-identical")
check("cht contact" not in out_p, "Rc=0 emits no contact line")
mi = re.search(r"cht interface: T (" + NUM + r") fluxMismatch", out_p)
Ti0 = float(mi.group(1)) if mi else 0.0
check(close(Ti0, 460.0, 1e-8, 1e-6),
      "perfect-contact T_i=460 (got %g)" % Ti0)
check(Ts1 > Ti0, "contact resistance lifts Ts above perfect-contact T_i")
# whole stdout of plain equals the original two-layer reference deck? the
# contact deck has one extra comment line only; stripped output must still
# solve the exact same perfect-contact problem.
check(close(float(re.search(r"solid iface (" + NUM + r")", out_p).group(1)),
            160.0, 1e-6, 1e-4), "perfect-contact q=160")

# refusals
for tag, val in [("neg", "-0.25"), ("inf", "1e309"), ("nan", "nan")]:
    tx = BASE.replace("contactResistance 0.25;", "contactResistance " + val + ";")
    check(tx != BASE, "refusal %s applied" % tag)
    rc_r, out_r = run(tx, "r_" + tag)
    check(rc_r != 0 and "contactResistance must be finite and nonnegative"
          in out_r, "refusal %s rc=%d: %s" % (tag, rc_r, out_r[-160:]))

if fails:
    print("cht contact FAILED %d of %d checks:" % (len(fails), ncheck))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)
print("cht contact OK: %d checks -- Rc=0.25/0.5 series-resistance Ts/Tf/jump"
      "/flux, profiles, flux continuity, Rc=0 twin byte-identical, 3 refusals"
      % ncheck)
