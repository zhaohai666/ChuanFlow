#!/usr/bin/env python3
"""5.586 (CHTSHELL): thin shell-conduction layers at the CHT interface.

`cht { shellConduction { layer0 { thickness; k; } ... } }` adds the series
resistance R_shell = sum_i thickness_i / k_i between the solid interface and
the fluid side (layers in declaration order from solid to fluid; the optional
contactResistance follows the shell):

    R_tot = L_s/k_s + R_shell + Rc + L_f/k_f
    q     = (T_L - T_R) / R_tot
    T_s   = T_L - q L_s/k_s
    T_f   = T_s - q (R_shell + Rc)
    T_node_i = T_s - q * sum_{j<=i} thickness_j / k_j

The checker rebuilds the flux, the two interface temperatures, every shell
node temperature and both linear cell profiles from the case constants;
verifies a one-layer arm, a reversed-order arm (same total R, different node
order), the no-shell twin (byte-identical to the 5.569 contact path), the
shell-only twin, and pins the refusals.

usage: check_cht_shell.py <solver-binary> <chtShell/case.dict>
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


def scalar(txt, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", txt)
    if not m:
        if default is not None:
            return default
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


def remove_block(txt, name):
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
                return txt[:m.start()] + txt[j + 1:]
    raise RuntimeError("unbalanced " + name + " block")


def vectors(block_text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(\s*(" + NUM + r")\s+("
                  + NUM + r")\s*(" + NUM + r")\s*\)", block_text)
    return tuple(float(m.group(i)) for i in (1, 2, 3))


if len(sys.argv) != 3:
    raise SystemExit("usage: check_cht_shell.py <solver-binary> <case.dict>")
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="cf_chtshell_")


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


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
    Rc = scalar(cd, "contactResistance", 0.0)
    layers = []
    if re.search(r"\bshellConduction\s*\{", cd):
        sh = block(cd, "shellConduction")
        for m in re.finditer(r"(\w+)\s*\{([^}]*)\}", sh, re.S):
            body = m.group(2)
            layers.append((m.group(1), scalar(body, "thickness"),
                           scalar(body, "k")))
    return dict(ks=ks, kf=kf, TL=TL, TR=TR, Ls=Ls, Lf=Lf, Ns=Ns, Nf=Nf,
                smin=smin[0], fmin=fmin[0], Rc=Rc, layers=layers)


def arm(tag, text, want_shell):
    g = geom(text)
    rc, out = run(text, tag)
    check(rc == 0, "%s: solver rc=%d (%s)" % (tag, rc, out[-300:]))
    Rsh = sum(t / k for _, t, k in g["layers"])
    Rtot = g["Ls"] / g["ks"] + g["Lf"] / g["kf"] + g["Rc"] + Rsh
    q = (g["TL"] - g["TR"]) / Rtot
    Ts = g["TL"] - q * g["Ls"] / g["ks"]
    Tf = Ts - q * (Rsh + g["Rc"])
    nodes = []
    cum = 0.0
    for _, t, k in g["layers"]:
        cum += t / k
        nodes.append(Ts - q * cum)
    check(close(Tf, g["TR"] + q * g["Lf"] / g["kf"], 1e-8, 1e-6),
          "%s: Tf two ways" % tag)
    mi = re.search(r"cht interface: T (" + NUM + r") fluxMismatch (" + NUM
                   + r") outerIters (\d+)", out)
    mf = re.search(r"cht flux: solid outer (" + NUM + r") solid iface ("
                   + NUM + r") fluid iface (" + NUM + r") fluid outer ("
                   + NUM + r")", out)
    check(mi is not None and mf is not None, "%s: interface/flux lines" % tag)
    if not (mi and mf):
        return g, q, Ts, Tf, nodes, out, Rsh
    Ti = float(mi.group(1))
    mis = float(mi.group(2))
    iters = int(mi.group(3))
    so, si, fi, fo = (float(mf.group(i)) for i in range(1, 5))
    check(close(Ti, Ts, 1e-8, 1e-6), "%s: interface T %g != Ts %g" % (tag, Ti, Ts))
    check(close(si, q, 1e-6, 1e-4) and close(fi, -q, 1e-6, 1e-4),
          "%s: flux continuity si=%g fi=%g q=%g" % (tag, si, fi, q))
    check(close(so, -q, 1e-6, 1e-4) and close(fo, q, 1e-6, 1e-4),
          "%s: outer flux %g/%g q=%g" % (tag, so, fo, q))
    check(mis / abs(q) <= 1e-6, "%s: mismatch %g (q=%g)" % (tag, mis, q))
    check(iters <= 10, "%s: outerIters %d" % (tag, iters))

    if want_shell:
        ms = re.search(r"cht shell: layers (\d+) resistance (" + NUM
                       + r") solidT (" + NUM + r") fluidT (" + NUM
                       + r") drop (" + NUM + r")", out)
        check(ms is not None, "%s: shell line" % tag)
        if ms:
            n, rsh, sTn, fTn, drop = (float(ms.group(i)) for i in range(1, 6))
            check(int(n) == len(g["layers"]), "%s: shell layer count" % tag)
            check(close(rsh, Rsh, 1e-10, 1e-12), "%s: shell R %g != %g"
                  % (tag, rsh, Rsh))
            check(close(sTn, Ts, 1e-8, 1e-6), "%s: shell solidT" % tag)
            check(close(fTn, Tf, 1e-8, 1e-6), "%s: shell fluidT %g != %g"
                  % (tag, fTn, Tf))
            check(close(drop, Ts - Tf, 1e-8, 1e-6), "%s: shell drop" % tag)
        logged = [float(m.group(2)) for m in re.finditer(
            r"cht shell node (\d+): T (" + NUM + r")", out)]
        check(len(logged) == len(nodes), "%s: shell node count %d != %d"
              % (tag, len(logged), len(nodes)))
        for i, (got, want) in enumerate(zip(logged, nodes)):
            check(abs(got - want) <= 1e-6, "%s: shell node %d %g != %g"
                  % (tag, i, got, want))
    else:
        check("cht shell" not in out, "%s: no shell log expected" % tag)

    if g["Rc"] > 0:
        mc = re.search(r"cht contact: resistance (" + NUM + r") solidT ("
                       + NUM + r") fluidT (" + NUM + r") drop (" + NUM
                       + r") flux (" + NUM + r")", out)
        check(mc is not None, "%s: contact line" % tag)
        if mc:
            rcn, sTn, fTn, drop, flx = (float(mc.group(i)) for i in range(1, 6))
            check(close(rcn, g["Rc"], 1e-12), "%s: echoed Rc" % tag)
            check(close(sTn, Ts, 1e-8, 1e-6), "%s: contact solidT" % tag)
            check(close(fTn, Tf, 1e-8, 1e-6), "%s: contact fluidT" % tag)
            check(close(drop, Ts - Tf, 1e-8, 1e-6) and
                  close(drop, q * (Rsh + g["Rc"]), 1e-8, 1e-6),
                  "%s: contact drop total resistance" % tag)
            check(close(flx, q, 1e-6, 1e-4), "%s: contact flux" % tag)
    else:
        check("cht contact" not in out, "%s: no contact log expected" % tag)

    solidT = {int(m.group(1)): float(m.group(2)) for m in re.finditer(
        r"cht solid cell (\d+): T (" + NUM + r")", out)}
    fluidT = {int(m.group(1)): float(m.group(2)) for m in re.finditer(
        r"cht fluid cell (\d+): T (" + NUM + r")", out)}
    check(len(solidT) == g["Ns"] and len(fluidT) == g["Nf"],
          "%s: cell records" % tag)
    dxs = g["Ls"] / g["Ns"]
    for i, T in solidT.items():
        xc = g["smin"] + (i + 0.5) * dxs
        Ta = g["TL"] - q * xc / g["ks"]
        check(abs(T - Ta) <= 1e-6, "%s: solid cell %d %g != %g"
              % (tag, i, T, Ta))
    dxf = g["Lf"] / g["Nf"]
    for i, T in fluidT.items():
        xc = g["fmin"] + (i + 0.5) * dxf
        Ta = Tf - q * (xc - g["fmin"]) / g["kf"]
        check(abs(T - Ta) <= 1e-6, "%s: fluid cell %d %g != %g"
              % (tag, i, T, Ta))
    return g, q, Ts, Tf, nodes, out, Rsh


# ---------------- base: two layers + contact resistance ----------------
g1, q1, Ts1, Tf1, nd1, out1, R1 = arm("base", BASE, True)
check(len(g1["layers"]) == 2 and g1["Rc"] == 0.25, "base deck layout")
check(close(R1, 0.015, 1e-12), "base R_shell=0.015 (got %g)" % R1)
check(close(q1, 200.0 / 1.515, 1e-8), "base q=%g" % q1)
check(close(Ts1, 500.0 - q1 * 0.25, 1e-8), "base Ts=%g" % Ts1)
check(close(Tf1, Ts1 - 0.265 * q1, 1e-8), "base Tf=%g" % Tf1)

# ---------------- one-layer arm ----------------
one = re.sub(r"\s*layer0\s*\{[^}]*\}\s*layer1\s*\{[^}]*\}",
             "\n        layer0 { thickness 0.02; k 2.0; }\n", BASE)
g2, q2, Ts2, Tf2, nd2, out2, R2 = arm("one", one, True)
check(len(g2["layers"]) == 1 and close(R2, 0.01, 1e-12), "one-layer R=0.01")
check(close(q2, 200.0 / 1.51, 1e-8), "one-layer q=%g" % q2)
check(len(nd2) == 1 and close(nd2[0], Ts2 - q2 * 0.01, 1e-8), "one-layer node")

# ---------------- reversed order: same R, different nodes ----------------
rev = re.sub(r"\s*layer0\s*\{[^}]*\}\s*layer1\s*\{[^}]*\}",
             "\n        layerA { thickness 0.005; k 0.5; }\n"
             "        layerB { thickness 0.01;  k 2.0; }\n", BASE)
g3, q3, Ts3, Tf3, nd3, out3, R3 = arm("rev", rev, True)
check(close(q3, q1, 1e-10) and close(Ts3, Ts1, 1e-10)
      and close(Tf3, Tf1, 1e-10), "reversed order keeps total R and q")
check(close(nd3[0], Ts3 - q3 * 0.01, 1e-8), "reversed node0 uses first layer")
check(close(nd3[1], Ts3 - q3 * 0.015, 1e-8), "reversed node1 cumulative")
check(abs(nd3[0] - nd1[0]) > 0.5, "order changes first node temperature")

# ---------------- no-shell twin = 5.569 contact path ----------------
plain = remove_block(BASE, "shellConduction")
g4, q4, Ts4, Tf4, nd4, out4, R4 = arm("noshell", plain, False)
check(R4 == 0.0 and len(g4["layers"]) == 0, "no-shell deck has no layers")
check(close(q4, 400.0 / 3.0, 1e-8), "no-shell q=133.3333 (got %g)" % q4)
check(close(Ts4, 1400.0 / 3.0, 1e-8)
      and close(Tf4, 1300.0 / 3.0, 1e-8), "no-shell Ts/Tf = 5.569 values")
check(q1 < q4 and Ts1 > Ts4 and Tf4 > Tf1,
      "shell adds resistance: q drops, Ts rises, Tf falls")

# ---------------- shell-only twin (no contact resistance) ----------------
noc = re.sub(r"\s*contactResistance\s+" + NUM + r"\s*;", "", BASE)
g5, q5, Ts5, Tf5, nd5, out5, R5 = arm("nocontact", noc, True)
check(close(R5, 0.015, 1e-12), "shell-only R=0.015 (got %g)" % R5)
check(close(q5, 200.0 / 1.265, 1e-8), "shell-only q=%g" % q5)
check(close(Tf5, Ts5 - q5 * 0.015, 1e-8), "shell-only fluid interface drop")
check(q5 > q1 and Ts5 < Ts1, "dropping Rc raises q and lowers Ts")

# ---------------- refusals ----------------
cases = [
    ("empty", re.sub(r"\s*layer0\s*\{[^}]*\}\s*layer1\s*\{[^}]*\}", "\n", BASE),
     "shellConduction needs at least one layer"),
    ("negT", BASE.replace("thickness 0.01;", "thickness -0.01;", 1),
     "thickness must be finite and positive"),
    ("zeroK", BASE.replace("k 2.0;", "k 0.0;", 1),
     "k must be finite and positive"),
    ("nanK", BASE.replace("k 2.0;", "k nan;", 1),
     "k must be finite and positive"),
    ("unknownKey", BASE.replace("thickness 0.01;", "thickness 0.01; foo 1;", 1),
     "declares unknown key 'foo'"),
    ("missingT", BASE.replace("thickness 0.01;  k 2.0;", "k 2.0;", 1),
     "needs thickness"),
    ("missingK", BASE.replace("thickness 0.01;  k 2.0;", "thickness 0.01;", 1),
     "needs k"),
]
for tag, tx, needle in cases:
    check(tx != BASE, "refusal %s applied" % tag)
    rc_r, out_r = run(tx, "r_" + tag)
    check(rc_r != 0 and needle in out_r,
          "refusal %s rc=%d: %s" % (tag, rc_r, out_r[-180:]))

if fails:
    print("cht shell FAILED %d of %d checks:" % (len(fails), ncheck))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)
print("cht shell OK: %d checks -- R_shell series resistance, node temperatures,"
      " one-layer/reversed/no-shell/shell-only twins, 7 refusals" % ncheck)
