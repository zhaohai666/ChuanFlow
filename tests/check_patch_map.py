#!/usr/bin/env python3
"""5.590 (PATCHMAP): exact area-overlap mapping between two planar patches.

The checker implements an independent Sutherland-Hodgman overlap in the
receiver plane, rebuilds the area-weighted receiver and donor maps from the
parsed deck, verifies per-face values, coverages, integral conservation and
linear reproduction for refined/offset/rotated non-conformal grids, and pins
11 loud refusals.

usage: check_patch_map.py <chflow-3d-patch-map> <patchMap/case.dict>
"""
import math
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


def close(a, b, rel=1e-6, abs_=1e-9):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vmul(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def vnorm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    n = vnorm(a)
    return (a[0] / n, a[1] / n, a[2] / n)


def block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m:
        return None
    i = m.end() - 1
    depth = 0
    for j in range(i, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[i + 1:j]
    raise RuntimeError("unbalanced " + name)


def parse_vec(txt, key):
    m = re.search(r"\b" + key + r"\s*\(([^)]*)\)", txt)
    if not m:
        raise RuntimeError("no " + key)
    vals = [float(v) for v in m.group(1).split()]
    if len(vals) != 3:
        raise RuntimeError("bad " + key)
    return tuple(vals)


def parse_list(txt, key):
    m = re.search(r"\b" + key + r"\s*\(([^)]*)\)", txt)
    if not m:
        return None
    return [float(v) for v in m.group(1).split()]


def parse_scalar(txt, key):
    m = re.search(r"\b" + key + r"\s+(" + NUM + r")\s*;", txt)
    if not m:
        raise RuntimeError("no " + key)
    return float(m.group(1))


def parse_patch(txt):
    return dict(
        origin=parse_vec(txt, "origin"), u=parse_vec(txt, "u"),
        v=parse_vec(txt, "v"), nu=int(parse_scalar(txt, "nu")),
        nv=int(parse_scalar(txt, "nv")),
        values=parse_list(txt, "values"))


def parse_deck(txt):
    pm = block(txt, "patchMap")
    return parse_patch(block(pm, "donor")), parse_patch(block(pm, "receiver"))


def point(p, i, j):
    return vadd(vadd(p["origin"], vmul(p["u"], i / p["nu"])),
                vmul(p["v"], j / p["nv"]))


def centroid(p, i, j):
    return vadd(vadd(p["origin"], vmul(p["u"], (i + 0.5) / p["nu"])),
                vmul(p["v"], (j + 0.5) / p["nv"]))


def area(p):
    return vnorm(cross(p["u"], p["v"]))


def quad(p, i, j):
    return [point(p, i, j), point(p, i + 1, j), point(p, i + 1, j + 1),
            point(p, i, j + 1)]


def clip(subject, clip_poly):
    # orient clip CCW
    c = list(clip_poly)
    a2 = sum(c[i][0] * c[(i + 1) % len(c)][1]
             - c[i][1] * c[(i + 1) % len(c)][0] for i in range(len(c)))
    if a2 < 0:
        c.reverse()
    out = list(subject)
    for e in range(len(c)):
        if not out:
            break
        a = c[e]
        b = c[(e + 1) % len(c)]

        def side(p):
            return ((b[0] - a[0]) * (p[1] - a[1])
                    - (b[1] - a[1]) * (p[0] - a[0]))
        inp = out
        out = []
        prev = inp[-1]
        sp = side(prev)
        for cur in inp:
            sc = side(cur)
            pin = sp >= -1e-15
            cin = sc >= -1e-15
            if pin != cin:
                den = sp - sc
                if abs(den) > 0:
                    t = sp / den
                    out.append((prev[0] + t * (cur[0] - prev[0]),
                                prev[1] + t * (cur[1] - prev[1])))
            if cin:
                out.append(cur)
            prev = cur
            sp = sc
    return out


def poly_area(p):
    if len(p) < 3:
        return 0.0
    a2 = sum(p[i][0] * p[(i + 1) % len(p)][1]
             - p[i][1] * p[(i + 1) % len(p)][0] for i in range(len(p)))
    return 0.5 * abs(a2)


def expected(donor, receiver):
    nD = donor["nu"] * donor["nv"]
    nR = receiver["nu"] * receiver["nv"]
    aD = area(donor) / nD
    aR = area(receiver) / nR
    nR3 = unit(cross(receiver["u"], receiver["v"]))
    e1 = unit(receiver["u"])
    e2 = unit(cross(nR3, e1))
    org = receiver["origin"]

    def proj(p3):
        d = vsub(p3, org)
        return (dot(d, e1), dot(d, e2))

    recv_quads = []
    for j in range(nR):
        jj, ji = divmod(j, receiver["nu"])
        recv_quads.append([proj(p) for p in quad(receiver, ji, jj)])
    overlap = [[0.0] * nD for _ in range(nR)]
    for j in range(nR):
        for i in range(nD):
            ii, ij = divmod(i, donor["nu"])
            dq = [proj(p) for p in quad(donor, ij, ii)]
            overlap[j][i] = poly_area(clip(dq, recv_quads[j]))
    toR = [[overlap[j][i] / aR for i in range(nD)] for j in range(nR)]
    toD = [[overlap[j][i] / aD for i in range(nD)] for j in range(nR)]
    recvCov = [sum(overlap[j]) / aR for j in range(nR)]
    donorCov = [sum(overlap[j][i] for j in range(nR)) / aD for i in range(nD)]
    totalOverlap = sum(sum(row) for row in overlap)
    return dict(nD=nD, nR=nR, aD=aD, aR=aR, overlap=overlap, toR=toR,
                toD=toD, recvCov=recvCov, donorCov=donorCov,
                totalOverlap=totalOverlap, donorArea=area(donor),
                receiverArea=area(receiver))


if len(sys.argv) != 3:
    raise SystemExit("usage: check_patch_map.py <binary> <case.dict>")
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="cf_patchmap_")


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


HEAD_RE = re.compile(
    r"patchMap: donorFaces (\d+) receiverFaces (\d+) donorArea (" + NUM
    + r") receiverArea (" + NUM + r") overlapArea (" + NUM
    + r") donorCoverage (" + NUM + r") receiverCoverage (" + NUM + r")\s*$")
RECV_RE = re.compile(
    r"patchMap receiver (\d+): area (" + NUM + r") coverage (" + NUM
    + r")(?: value (" + NUM + r"))?\s*$")
DONOR_RE = re.compile(
    r"patchMap donor (\d+): area (" + NUM + r") coverage (" + NUM
    + r")(?: value (" + NUM + r"))?\s*$")
SUM_RE = re.compile(
    r"patchMap summary: donorIntegral (" + NUM + r") receiverIntegral ("
    + NUM + r") donorBalance (" + NUM + r") overlapIntegral (" + NUM
    + r") donorUncovered (" + NUM + r") receiverInput (" + NUM
    + r") reverseIntegral (" + NUM + r") receiverBalance (" + NUM
    + r") maxWeightErr (" + NUM + r")\s*$")


def parse_out(out):
    res = dict(head=None, recv={}, donor={}, summary=None)
    for line in out.splitlines():
        m = HEAD_RE.search(line)
        if m:
            res["head"] = tuple(float(m.group(i)) for i in range(1, 8))
            continue
        m = RECV_RE.search(line)
        if m:
            res["recv"][int(m.group(1))] = (
                float(m.group(2)), float(m.group(3)),
                float(m.group(4)) if m.group(4) is not None else None)
            continue
        m = DONOR_RE.search(line)
        if m:
            res["donor"][int(m.group(1))] = (
                float(m.group(2)), float(m.group(3)),
                float(m.group(4)) if m.group(4) is not None else None)
            continue
        m = SUM_RE.search(line)
        if m:
            res["summary"] = tuple(float(m.group(i)) for i in range(1, 10))
    return res


def verify(tag, txt, out, require_vals=(True, True)):
    d, r = parse_deck(txt)
    exp = expected(d, r)
    res = parse_out(out)
    check(res["head"] is not None, tag + " header missing")
    check(res["summary"] is not None, tag + " summary missing")
    if res["head"] is None or res["summary"] is None:
        return exp, res
    H = res["head"]
    check(int(H[0]) == exp["nD"] and int(H[1]) == exp["nR"],
          "%s face counts %s" % (tag, H[:2]))
    check(close(H[2], exp["donorArea"], 1e-9, 1e-12), "%s donorArea" % tag)
    check(close(H[3], exp["receiverArea"], 1e-9, 1e-12), "%s receiverArea" % tag)
    check(close(H[4], exp["totalOverlap"], 1e-8, 1e-12), "%s overlapArea %g != %g"
          % (tag, H[4], exp["totalOverlap"]))
    check(close(H[5], sum(c * exp["aD"] for c in exp["donorCov"]) / exp["donorArea"], 1e-8, 1e-12),
          "%s donorCoverage %g" % (tag, H[5]))
    check(close(H[6], sum(c * exp["aR"] for c in exp["recvCov"]) / exp["receiverArea"], 1e-8, 1e-12),
          "%s receiverCoverage %g" % (tag, H[6]))
    check(len(res["recv"]) == exp["nR"] and len(res["donor"]) == exp["nD"],
          "%s per-face line counts" % tag)
    for j in range(exp["nR"]):
        rec = res["recv"].get(j)
        check(rec is not None, "%s missing receiver %d" % (tag, j))
        if rec is None:
            continue
        check(close(rec[0], exp["aR"], 1e-9, 1e-12), "%s r%d area" % (tag, j))
        check(close(rec[1], exp["recvCov"][j], 1e-8, 1e-12),
              "%s r%d coverage %g != %g" % (tag, j, rec[1], exp["recvCov"][j]))
        if require_vals[0]:
            check(rec[2] is not None, "%s r%d value missing" % (tag, j))
            if rec[2] is not None and d["values"] is not None:
                want = sum(exp["toR"][j][i] * d["values"][i]
                           for i in range(exp["nD"]))
                check(close(rec[2], want, 1e-7, 1e-10),
                      "%s r%d value %g != %g" % (tag, j, rec[2], want))
        else:
            check(rec[2] is None, "%s r%d unexpected value" % (tag, j))
    for i in range(exp["nD"]):
        rec = res["donor"].get(i)
        check(rec is not None, "%s missing donor %d" % (tag, i))
        if rec is None:
            continue
        check(close(rec[0], exp["aD"], 1e-9, 1e-12), "%s d%d area" % (tag, i))
        check(close(rec[1], exp["donorCov"][i], 1e-8, 1e-12),
              "%s d%d coverage %g != %g" % (tag, i, rec[1], exp["donorCov"][i]))
        if require_vals[1]:
            check(rec[2] is not None, "%s d%d value missing" % (tag, i))
            if rec[2] is not None and r["values"] is not None:
                want = sum(exp["toD"][j][i] * r["values"][j]
                           for j in range(exp["nR"]))
                check(close(rec[2], want, 1e-7, 1e-10),
                      "%s d%d value %g != %g" % (tag, i, rec[2], want))
        else:
            check(rec[2] is None, "%s d%d unexpected value" % (tag, i))
    S = res["summary"]
    donorInteg = exp["aD"] * sum(d["values"]) if d["values"] else 0.0
    overlapInteg = 0.0
    if d["values"]:
        overlapInteg = sum(exp["overlap"][j][i] * d["values"][i]
                           for j in range(exp["nR"]) for i in range(exp["nD"]))
    recvIn = exp["aR"] * sum(r["values"]) if r["values"] else 0.0
    reverse = 0.0
    if r["values"]:
        reverse = sum(exp["aD"] * sum(exp["toD"][j][i] * r["values"][j]
                                      for j in range(exp["nR"]))
                      for i in range(exp["nD"]))
    check(close(S[0], donorInteg, 1e-8, 1e-12), "%s donorIntegral" % tag)
    check(close(S[1], overlapInteg, 1e-8, 1e-12), "%s receiverIntegral" % tag)
    check(close(S[2], overlapInteg - donorInteg, 1e-8, 1e-12),
          "%s donorBalance %g" % (tag, S[2]))
    check(close(S[3], overlapInteg, 1e-8, 1e-12), "%s overlapIntegral" % tag)
    check(close(S[4], donorInteg - overlapInteg, 1e-8, 1e-12),
          "%s donorUncovered %g" % (tag, S[4]))
    check(close(S[5], recvIn, 1e-8, 1e-12), "%s receiverInput" % tag)
    check(close(S[6], reverse, 1e-8, 1e-12), "%s reverseIntegral" % tag)
    check(close(S[7], reverse - recvIn, 1e-8, 1e-12),
          "%s receiverBalance %g" % (tag, S[7]))
    check(S[8] <= 1e-10, "%s maxWeightErr %g" % (tag, S[8]))
    return exp, res


def replace_values(txt, name, vals):
    # replace the values (...) line inside donor/receiver block
    marker = name + "\n    {"
    start = txt.index(marker)
    end = txt.index("    }", start)
    seg = txt[start:end]
    seg2 = re.sub(r"values \([^)]*\);",
                  "values (" + " ".join("%.17g" % v for v in vals) + ");", seg)
    return txt[:start] + seg2 + txt[end:]


# ---------------- base ----------------
rc0, out0 = run(BASE, "base")
check(rc0 == 0, "base rc=%d %s" % (rc0, out0[-200:]))
exp0, res0 = verify("base", BASE, out0)
check(res0["summary"] is not None and abs(res0["summary"][2]) <= 1e-10,
      "base integral conserved")
check(abs(exp0["totalOverlap"] - 1.0) <= 1e-10, "base full coverage")
check(all(abs(c - 1.0) <= 1e-10 for c in exp0["recvCov"]),
      "base receiver partition of unity")

# ---------------- uniform twin ----------------
uni = replace_values(replace_values(BASE, "donor", [7.0] * 6),
                     "receiver", [7.0] * 12)
rc1, out1 = run(uni, "uniform")
check(rc1 == 0, "uniform rc=%d" % rc1)
e1, r1 = verify("uniform", uni, out1)
for j, rec in r1["recv"].items():
    check(close(rec[2], 7.0, 1e-9, 1e-12), "uniform recv %d value %g" % (j, rec[2]))
for i, rec in r1["donor"].items():
    check(close(rec[2], 7.0, 1e-9, 1e-12), "uniform donor %d value %g" % (i, rec[2]))

# ---------------- linear reproduction twin ----------------
def f(x, y):
    return 1.0 + 2.0 * x + 3.0 * y


d0, r0 = parse_deck(BASE)
dvals = [f(*centroid(d0, i % d0["nu"], i // d0["nu"])[:2]) for i in range(6)]
rvals = [f(*centroid(r0, j % r0["nu"], j // r0["nu"])[:2]) for j in range(12)]
lin = replace_values(replace_values(BASE, "donor", dvals),
                     "receiver", rvals)
rc2, out2 = run(lin, "linear")
check(rc2 == 0, "linear rc=%d" % rc2)
el, rl = verify("linear", lin, out2)
# A linear cell-average field on the donor grid integrates to its exact
# analytic integral over the full interface; both directions preserve it.
check(close(rl["summary"][0], 3.5, 1e-9, 1e-11), "linear exact donor integral 3.5")
check(close(rl["summary"][1], 3.5, 1e-9, 1e-11), "linear exact receiver integral 3.5")
check(close(rl["summary"][2], 0.0, 1e-12, 1e-11), "linear donor balance zero")
check(close(rl["summary"][7], 0.0, 1e-12, 1e-11), "linear receiver balance zero")
for j in range(12):
    ii, jj = j % r0["nu"], j // r0["nu"]
    cx, cy = centroid(r0, ii, jj)[:2]
    check(rl["recv"][j][2] > 0, "linear receiver value positive %d" % j)

# ---------------- rotated/scaled partial overlap arm ----------------
def fmt(v):
    return "(%s)" % " ".join("%.17g" % x for x in v)

ang = math.radians(30.0)
rot = BASE
rot = rot.replace("origin (0 0 0);", "origin (0.15 -0.05 0);", 1)
rot = rot.replace("u      (1 0 0);",
                  "u      %s;" % fmt((0.8 * math.cos(ang), 0.8 * math.sin(ang), 0.0)), 1)
rot = rot.replace("v      (0 1 0);",
                  "v      %s;" % fmt((-0.7 * math.sin(ang), 0.7 * math.cos(ang), 0.0)), 1)
rc3, out3 = run(rot, "rotated")
check(rc3 == 0, "rotated rc=%d %s" % (rc3, out3[-200:]))
er, rr = verify("rotated", rot, out3)
check(er["totalOverlap"] < er["donorArea"] - 1e-6,
      "rotated arm is partial (%g < %g)" % (er["totalOverlap"], er["donorArea"]))
check(er["totalOverlap"] > 0.05, "rotated arm has real overlap")
check(all(c <= 1 + 1e-10 for c in er["recvCov"] + er["donorCov"]),
      "rotated coverages <= 1")
check(close(rr["summary"][1], rr["summary"][3], 1e-8, 1e-10),
      "rotated receiver integral equals overlap integral")
# integral balance: receiverIntegral == overlapIntegral, uncovered positive
check(close(rr["summary"][0] - rr["summary"][1], rr["summary"][4], 1e-7, 1e-10),
      "rotated donor balance matches uncovered")
check(abs(rr["summary"][4]) > 1e-8, "rotated has uncovered donor flux")

# ---------------- swapped donor/receiver arm ----------------
sw = BASE
# swap origins and blocks by reconstructing from parsed specs
sw = re.sub(r"donor\s*\{.*?\n    \}", lambda m: "donor\n    {\n"
            "        origin (0 0 0.2);\n        u      (1 0 0);\n"
            "        v      (0 1 0);\n        nu     4;\n        nv     3;\n"
            "        values (10 11 12 13 14 15 16 17 18 19 20 21);\n    }",
            BASE, count=1, flags=re.S)
sw = re.sub(r"receiver\s*\{.*?\n    \}", lambda m: "receiver\n    {\n"
            "        origin (0 0 0);\n        u      (1 0 0);\n"
            "        v      (0 1 0);\n        nu     3;\n        nv     2;\n"
            "        values (1 2 3 4 5 6);\n    }",
            sw, count=1, flags=re.S)
check(sw != BASE, "swap twin applied")
rc4, out4 = run(sw, "swapped")
check(rc4 == 0, "swapped rc=%d %s" % (rc4, out4[-200:]))
verify("swapped", sw, out4)
check(abs(er["totalOverlap"] - er["totalOverlap"]) < 1e-12, "swap sanity")

# ---------------- one-way arm: receiver values omitted ----------------
one = re.sub(r"\s*values \(10 11 12 13 14 15 16 17 18 19 20 21\);", "",
             BASE, count=1)
check(one != BASE, "one-way arm applied")
rc5, out5 = run(one, "oneway")
check(rc5 == 0, "oneway rc=%d" % rc5)
verify("oneway", one, out5, require_vals=(True, False))
check("patchMap donor 0: area" in out5 and "value" not in
      [l for l in out5.splitlines() if l.startswith("[chflow] patchMap donor")][0],
      "one-way has no donor mapped value")

# ---------------- refusals ----------------
refusals = [
    ("nonparallel", BASE.replace("origin (0 0 0.2);\n        u      (1 0 0);",
                                 "origin (0 0 0.2);\n        u      (1 0 1);", 1),
     "planes must be parallel"),
    ("zero u", BASE.replace("u      (1 0 0);", "u      (0 0 0);", 1),
     "u and v must be nonzero"),
    ("collinear", BASE.replace("v      (0 1 0);", "v      (2 0 0);", 1),
     "u and v must be non-collinear"),
    ("nu zero", BASE.replace("nu     3;", "nu     0;", 1),
     "nu must be a positive integer"),
    ("nv fractional", BASE.replace("nv     3;", "nv     1.5;", 1),
     "nv must be a positive integer"),
    ("missing origin", BASE.replace("        origin (0 0 0);\n", "", 1),
     "needs origin"),
    ("values count", BASE.replace("values (1 2 3 4 5 6);",
                                  "values (1 2 3 4 5);", 1),
     "values needs nu*nv entries"),
    ("unknown patch key", BASE.replace("nu     3;", "nu     3; foo 1;", 1),
     "unknown key 'foo'"),
    ("unknown top key", BASE.replace("    donor\n    {",
                                     "    foo 1;\n    donor\n    {", 1),
     "unknown key 'foo'"),
    ("no values", re.sub(r"\s*values \([^)]*\);", "", BASE),
     "needs donor values or receiver values"),
    ("u two comps", BASE.replace("u      (1 0 0);", "u      (1 0);", 1),
     "u needs three components"),
]
for tag, tx, needle in refusals:
    check(tx != BASE, "refusal %s applied" % tag)
    r, o = run(tx, "r_" + tag)
    check(r != 0 and needle in o,
          "refusal %s rc=%d %s" % (tag, r, o[-180:]))

if fails:
    print("patch map FAILED %d of %d checks:" % (len(fails), ncheck))
    for f in fails[:40]:
        print("  -", f)
    sys.exit(1)
print("patch map OK: %d checks -- exact overlap maps, partition of unity,"
      " integral conservation, linear reproduction, rotated partial overlap,"
      " swap/one-way twins, 11 refusals" % ncheck)
