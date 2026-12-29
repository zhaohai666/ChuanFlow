#!/usr/bin/env python3
"""5.663 (P1): spray injection -- Rosin-Rammler PSD + cone angle + multi-stream.

The DPM launch state (per-particle diameter and direction) is printed before any
trajectory. This checker re-derives every particle's diameter from the stratified
inverse Rosin-Rammler CDF and every launch direction from the deterministic
golden-ratio cone spiral, proves the no-upgrade stream keeps the single declared
diameter/direction bit for bit, witnesses multi-stream injection, and probes loud
refusals.

usage: check_dpm_spray.py <dpm-binary> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile
import statistics

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE, encoding="utf-8").read()
GOLDEN = 0.6180339887498949

fails = []


def check(what, ok, detail=""):
    print(f"{'ok:  ' if ok else 'FAIL:'} {what}" + (f" ({detail})" if detail else ""))
    if not ok:
        fails.append(what)


def close(what, got, want, tol, scale=None):
    s = abs(want) if scale is None else scale
    ok = abs(got - want) <= tol * max(s, 1e-30)
    check(what, ok, f"got={got:.12g} want={want:.12g} tol={tol:.3g}")
    return ok


def body(txt):
    return "\n".join(line.split("//")[0] for line in txt.splitlines())


def scalar(txt, key, default=0.0):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", txt)
    return float(m.group(1)) if m else default


def numbers(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)", txt)
    return [float(x) for x in m.group(1).split()] if m else []


def bracket(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        return ""
    start = m.end() - 1
    depth = 0
    for j in range(start, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[start + 1:j]
    return ""


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def norm(a):
    m = math.sqrt(sum(x * x for x in a))
    return tuple(x / m for x in a)


FB = body(BASE)
DPM = bracket(FB, "dpm")
STREAMS = {}
for key in re.findall(r"\b(stream\d+)\s*\{", DPM):
    sb = bracket(DPM, key)
    vel = numbers(sb, "velocity")
    count = int(scalar(sb, "count"))
    diam = scalar(sb, "diameter")
    cone = scalar(sb, "coneAngle", 0.0)
    zd = bracket(sb, "sizeDistribution")
    rr = None
    model = None
    if zd.strip():
        m = re.search(r"\bmodel\s+(\w+)\s*;", zd)
        model = m.group(1) if m else "rosinRammler"
        rr = (scalar(zd, "meanDiameter"), scalar(zd, "spread"),
              scalar(zd, "minDiameter", 0.0), scalar(zd, "maxDiameter"))
    STREAMS[key] = dict(vel=vel, count=count, diam=diam, cone=cone, rr=rr,
                        model=model)


def expected_diameter(st, k):
    if st["rr"] is None:
        return st["diam"]
    dmean, n, dmin, dmax = st["rr"]
    u = (k + 0.5) / st["count"]
    if st.get("model") == "lognormal":
        z = statistics.NormalDist().inv_cdf(u)
        d = dmean * math.exp(math.log(n) * z)
    else:
        d = dmean * (-math.log(1.0 - u)) ** (1.0 / n)
    return min(max(d, dmin), dmax)


def expected_velocity(st, k):
    v = st["vel"]
    if not st["cone"] > 0:
        return tuple(v)
    speed = math.sqrt(sum(x * x for x in v))
    a = tuple(x / speed for x in v)
    ref = (0, 0, 1) if abs(a[2]) < 0.9 else (1, 0, 0)
    e1 = norm(cross(a, ref))
    e2 = cross(a, e1)
    theta = 0.5 * st["cone"] * math.pi / 180.0
    f = (k + 0.5) / st["count"]
    alpha = theta * math.sqrt(f)
    phi = 2.0 * math.pi * ((k * GOLDEN) % 1.0)
    dirn = tuple(a[i] * math.cos(alpha)
                 + (e1[i] * math.cos(phi) + e2[i] * math.sin(phi)) * math.sin(alpha)
                 for i in range(3))
    return tuple(x * speed for x in dirn)


def run(txt, tag):
    p = os.path.join(TD, tag + ".dict")
    open(p, "w", encoding="utf-8").write(txt)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
    if r.returncode != 0:
        raise SystemExit(f"arm {tag} failed rc={r.returncode}\n"
                         f"{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    launches = []
    for line in r.stdout.splitlines():
        m = re.search(
            r"dpm launch\s+(\d+):\s+stream\s+(\d+)\s+x\s+\(([^)]*)\)\s+"
            r"u\s+\(([^)]*)\)\s+diameter\s+([-+0-9.eE]+)\s+rho\s+([-+0-9.eE]+)",
            line)
        if m:
            launches.append(dict(
                id=int(m.group(1)), stream=int(m.group(2)),
                u=tuple(float(x) for x in m.group(4).split()),
                d=float(m.group(5))))
    return launches


with tempfile.TemporaryDirectory(prefix="cf_dpm_spray_") as TD:
    launches = run(BASE, "main")
    total = sum(st["count"] for st in STREAMS.values())
    check("every particle of every stream is launched", len(launches) == total,
          f"{len(launches)} of {total}")

    # group launches by stream, in id order, to recover the per-stream index k
    by_stream = {}
    for la in launches:
        by_stream.setdefault(la["stream"], []).append(la)
    stream_keys = sorted(STREAMS.keys())
    worst_d = 0.0
    worst_u = 0.0
    for si, key in enumerate(stream_keys):
        st = STREAMS[key]
        ls = sorted(by_stream.get(si, []), key=lambda x: x["id"])
        check(f"stream {key}: launched count matches declaration",
              len(ls) == st["count"], f"{len(ls)} of {st['count']}")
        for k, la in enumerate(ls):
            wd = expected_diameter(st, k)
            worst_d = max(worst_d, abs(la["d"] - wd) / max(wd, 1e-30))
            wu = expected_velocity(st, k)
            speed = math.sqrt(sum(x * x for x in st["vel"]))
            err = math.sqrt(sum((la["u"][i] - wu[i]) ** 2 for i in range(3)))
            worst_u = max(worst_u, err / max(speed, 1e-30))
    check("every diameter = stratified inverse Rosin-Rammler CDF",
          worst_d < 1e-9, f"worst rel {worst_d:.3e}")
    check("every launch direction = golden-ratio cone spiral (speed preserved)",
          worst_u < 1e-9, f"worst rel {worst_u:.3e}")

    # ---- the no-upgrade stream is the single declared state, bit for bit ----
    s1 = STREAMS["stream1"]
    ls1 = sorted(by_stream[1], key=lambda x: x["id"])
    check("stream1 (no PSD / no cone) keeps the single diameter exactly",
          all(la["d"] == s1["diam"] for la in ls1))
    check("stream1 keeps the single launch velocity exactly",
          all(la["u"] == tuple(s1["vel"]) for la in ls1))

    # ---- the Rosin-Rammler stream is genuinely polydisperse ----------------
    s0 = STREAMS["stream0"]
    ds = [la["d"] for la in by_stream[0]]
    check("stream0 diameters are polydisperse (not one diameter)",
          max(ds) > 1.2 * min(ds), f"max {max(ds):.6g} min {min(ds):.6g}")
    check("stream0 diameters respect the declared clamp",
          all(s0["rr"][2] - 1e-12 <= d <= s0["rr"][3] + 1e-12 for d in ds))
    # cone: directions spread about the axis, mean ~ axis
    us = [la["u"] for la in by_stream[0]]
    mean_u = tuple(sum(u[i] for u in us) / len(us) for i in range(3))
    axis = norm(s0["vel"])
    cos_mean = sum(mean_u[i] * axis[i] for i in range(3)) / math.sqrt(
        sum(x * x for x in mean_u))
    check("stream0 cone is symmetric about the axis (mean direction ~ axis)",
          cos_mean > 0.95, f"cos(mean,axis)={cos_mean:.6f}")
    half = 0.5 * s0["cone"] * math.pi / 180.0
    angles = [math.acos(max(-1, min(1, sum(u[i] * axis[i] for i in range(3))
                                    / math.sqrt(sum(x * x for x in u)))))
              for u in us]
    check("stream0 launch angles stay within the cone half-angle",
          max(angles) <= half + 1e-9, f"max {max(angles):.6f} half {half:.6f}")

    # ---- multi-stream witness: three streams, contiguous ids ---------------
    check("three independent streams are injected", len(by_stream) == 3)
    check("particle ids are contiguous across streams",
          [la["id"] for la in sorted(launches, key=lambda x: x["id"])]
          == list(range(total)))

    # ---- 5.686 (P1): lognormal PSD arm -------------------------------------
    LN_BASE = BASE.replace("model rosinRammler;", "model lognormal;").replace(
        "spread 2.5;", "spread 1.8;")
    ln_launches = run(LN_BASE, "lognormal")
    ln_by = {}
    for la in ln_launches:
        ln_by.setdefault(la["stream"], []).append(la)
    st_ln = dict(STREAMS["stream0"])
    st_ln["rr"] = (1e-3, 1.8, 2e-4, 3e-3)
    st_ln["model"] = "lognormal"
    lns0 = sorted(ln_by.get(0, []), key=lambda x: x["id"])
    worst_ln = max(abs(la["d"] - expected_diameter(st_ln, k))
                   / expected_diameter(st_ln, k)
                   for k, la in enumerate(lns0))
    check("lognormal stream0 diameters = stratified inverse lognormal CDF",
          len(lns0) == st_ln["count"] and worst_ln < 1e-9,
          f"n={len(lns0)} worst rel {worst_ln:.3e}")
    check("lognormal stream0 respects the declared clamp",
          all(2e-4 - 1e-12 <= la["d"] <= 3e-3 + 1e-12 for la in lns0))
    check("lognormal stream1 (no PSD) stays the single declared diameter",
          all(la["d"] == STREAMS["stream1"]["diam"] for la in ln_by.get(1, [])))

    # ---- loud refusals -----------------------------------------------------
    probes = [
        ("unknown sizeDistribution model",
         BASE.replace("model rosinRammler;", "model weibull;"),
         "is unknown"),
        ("lognormal spread below 1",
         LN_BASE.replace("spread 1.8;", "spread 0.5;"),
         "geometric"),
        ("unknown sizeDistribution key",
         BASE.replace("spread 2.5;", "spread 2.5; bogus 1;"),
         "unknown key"),
        ("non-positive meanDiameter",
         BASE.replace("meanDiameter 1e-3;", "meanDiameter -1e-3;"),
         "meanDiameter must be finite and"),
        ("non-positive spread",
         BASE.replace("spread 2.5;", "spread 0;"),
         "spread must be finite and"),
        ("maxDiameter below minDiameter",
         BASE.replace("maxDiameter 3e-3;", "maxDiameter 1e-4;"),
         "greater than minDiameter"),
        ("coneAngle at 360",
         BASE.replace("coneAngle 30;", "coneAngle 360;"),
         "[0, 360)"),
        ("coneAngle on a zero-velocity stream",
         BASE.replace("velocity (0.2 0 0);\n        diameter 5e-4;",
                      "velocity (0 0 0);\n        diameter 5e-4;\n        coneAngle 20;"),
         "non-zero velocity"),
    ]
    for tag, txt, needle in probes:
        p = os.path.join(TD, "probe_reject.dict")
        open(p, "w", encoding="utf-8").write(txt)
        rr = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {tag}: non-zero exit naming the reason", ok,
              f"needle '{needle}'")

if fails:
    raise SystemExit(f"dpmSpray FAILED: {len(fails)} checks -> {fails}")
print("dpmSpray OK: Rosin-Rammler + lognormal diameters + golden-ratio cone"
      " directions re-derived per particle, no-upgrade stream bit-identical,"
      " multi-stream, 8 loud refusals")