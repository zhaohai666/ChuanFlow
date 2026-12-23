#!/usr/bin/env python3
"""Pure-stdlib independent checker for chflow-3d-broadband (5.602 BROADBAND)."""
import math
import os
import re
import subprocess
import sys
import tempfile

EXE, CASE = sys.argv[1], sys.argv[2]
checks = 0
def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        raise SystemExit("FAIL: " + msg)

def run_text(text):
    fd, path = tempfile.mkstemp(suffix=".dict"); os.close(fd)
    try:
        open(path, "w").write(text)
        r = subprocess.run([EXE, path], capture_output=True, text=True, timeout=30)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)

def parse(out):
    res = {}
    for line in out.splitlines():
        if line.startswith("broadband:"):
            t = line[len("broadband:"):].split()
            for i in range(0, len(t) - 1, 2):
                try: res[t[i]] = float(t[i + 1])
                except ValueError: pass
    return res

def make_dict(sig, fs=12800.0, pref=None):
    s = "broadband { sampleRate %r; pressure (%s);" % (fs, " ".join("%.12g" % v for v in sig))
    if pref is not None: s += " referencePressure %r;" % pref
    return s + " }\n"

base = open(CASE).read()
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=30)
out = r.stdout + r.stderr
ok(r.returncode == 0 and "broadband fatal" not in out, "base exits cleanly")
m = parse(out)
for k in ("n","sampleRate","nyquist","df","mean","referencePressure","rms","spl","powerTime","powerFreq","parsevalError","peakFreq","peakPower","peakLevel","centroid"):
    ok(k in m, "field " + k)
ok(m["n"] == 128 and m["sampleRate"] == 12800 and m["nyquist"] == 6400 and m["df"] == 100, "grid fields")
ok(abs(m["mean"]) < 1e-10, "base mean near zero")
ok(abs(m["rms"] - math.sqrt(0.625)) < 1e-10, "base analytic RMS")
ok(abs(m["powerTime"] - 0.625) < 1e-12, "base time power")
ok(abs(m["parsevalError"]) < 1e-12, "Parseval error zero")
ok(abs(m["spl"] - 20 * math.log10(math.sqrt(0.625) / 2e-5)) < 1e-9, "base SPL")
ok(abs(m["peakFreq"] - 800) < 1e-9 and abs(m["peakPower"] - 0.5) < 1e-10, "base peak 800 Hz / 0.5")
ok(abs(m["peakLevel"] - 10 * math.log10(0.5 / (2e-5) ** 2)) < 1e-9, "base peak level")
ok(abs(m["centroid"] - 1280) < 1e-9, "base centroid 1280")

# add DC offset: removed mean, same rms/PSD/SPL
vals = [1.0 * math.cos(2 * math.pi * 8 * i / 128) + 0.5 * math.cos(2 * math.pi * 32 * i / 128 + 0.7) for i in range(128)]
vals_dc = [v + 5.0 for v in vals]
rc, out = run_text(make_dict(vals_dc))
md = parse(out)
ok(rc == 0 and abs(md["mean"] - 5.0) < 1e-10, "DC offset recovered as mean")
ok(abs(md["rms"] - m["rms"]) < 1e-9 and abs(md["peakFreq"] - 800) < 1e-9 and abs(md["centroid"] - 1280) < 1e-9, "DC removal keeps spectrum")

# reference pressure change shifts dB by -20 log10 ratio
rc, out = run_text(base.replace("referencePressure 2e-5", "referencePressure 2e-4"))
mp = parse(out)
ok(rc == 0 and abs((m["spl"] - mp["spl"]) - 20) < 1e-9, "SPL reference scaling")
ok(abs((m["peakLevel"] - mp["peakLevel"]) - 20) < 1e-9, "peak level reference scaling")

# omitted referencePressure defaults to 2e-5
rc, out = run_text(base.replace(" referencePressure 2e-5;", ""))
mx = parse(out)
ok(rc == 0 and abs(mx["referencePressure"] - 2e-5) < 1e-15 and abs(mx["spl"] - m["spl"]) < 1e-12, "default reference pressure")

# single tone amplitude 2 at bin 16
single = [2.0 * math.cos(2 * math.pi * 16 * i / 128) for i in range(128)]
rc, out = run_text(make_dict(single))
ms = parse(out)
ok(rc == 0 and abs(ms["rms"] - math.sqrt(2)) < 1e-10, "single tone rms")
ok(abs(ms["peakFreq"] - 1600) < 1e-9 and abs(ms["centroid"] - 1600) < 1e-9, "single tone freq/centroid")
ok(abs(ms["peakPower"] - 2.0) < 1e-10, "single tone peak power")

# Nyquist tone: bin n/2 gets no factor 2
nyq = [1.0 * math.cos(math.pi * i) for i in range(128)]
rc, out = run_text(make_dict(nyq))
mn = parse(out)
ok(rc == 0 and abs(mn["rms"] - 1.0) < 1e-10, "Nyquist tone rms")
ok(abs(mn["peakFreq"] - 6400) < 1e-9 and abs(mn["peakPower"] - 1.0) < 1e-10, "Nyquist tone unscaled")
ok(abs(mn["centroid"] - 6400) < 1e-9, "Nyquist centroid")

# constant signal: zero AC power, finite SPL clamp
const = [3.0] * 64
rc, out = run_text(make_dict(const))
mc = parse(out)
ok(rc == 0 and abs(mc["mean"] - 3.0) < 1e-12, "constant mean")
ok(abs(mc["rms"]) < 1e-12 and abs(mc["powerTime"]) < 1e-24, "constant zero AC")
ok(math.isfinite(mc["spl"]) and mc["centroid"] == 0, "constant finite SPL/zero centroid")

# fs doubling doubles frequencies and df, keeps rms
rc, out = run_text(make_dict(vals, fs=25600.0))
mf = parse(out)
ok(rc == 0 and abs(mf["df"] - 200) < 1e-12 and abs(mf["nyquist"] - 12800) < 1e-12, "fs scales df/Nyquist")
ok(abs(mf["peakFreq"] - 1600) < 1e-9 and abs(mf["centroid"] - 2560) < 1e-9, "fs scales freqs")
ok(abs(mf["rms"] - m["rms"]) < 1e-10, "fs keeps rms")

# deterministic pseudo-random signal: independent naive DFT agrees
x = 0.0
sig = []
for i in range(64):
    x = (1103515245 * int(round((x + 1) * 1e6)) + 12345) % 2147483648
    sig.append((x / 2147483648.0 - 0.5) * 2.0)
rc, out = run_text(make_dict(sig, fs=6400.0))
mr = parse(out)
ok(rc == 0, "random arm exits 0")
mean = sum(sig) / 64
cent = sig[:]
pwr = sum((v - mean) ** 2 for v in sig) / 64
ok(abs(mr["powerTime"] - pwr) < 1e-12 and abs(mr["parsevalError"]) < 1e-12, "random Parseval")
X = [0.0j] * 64
for k in range(33):
    s = 0.0j
    for n, v in enumerate(sig):
        s += (v - mean) * complex(math.cos(-2 * math.pi * k * n / 64), math.sin(-2 * math.pi * k * n / 64))
    X[k] = s
P = []
for k in range(33):
    pk = abs(X[k]) ** 2 / 64 ** 2
    P.append(pk if k in (0, 32) else 2 * pk)
ok(abs(sum(P) - pwr) < 1e-12, "independent naive DFT power")
centroid = sum(k * 100.0 * P[k] for k in range(33)) / sum(P)
pk = max(range(1, 33), key=lambda k: P[k])
ok(abs(mr["centroid"] - centroid) < 1e-8, "random centroid matches naive DFT")
ok(abs(mr["peakFreq"] - pk * 100.0) < 1e-9, "random peak bin matches naive DFT")

# refusals
bad = [
    ("", "missing block"),
    ("broadband { sampleRate 12800; }", "missing pressure"),
    ("broadband { pressure (1 2 3 4 5 6 7 8); }", "missing sampleRate"),
    (base.replace("sampleRate 12800", "sampleRate 0"), "sampleRate zero"),
    (base.replace("sampleRate 12800", "sampleRate -1"), "sampleRate negative"),
    (base.replace("referencePressure 2e-5", "referencePressure 0"), "pref zero"),
    (base.replace("referencePressure 2e-5", "referencePressure -1"), "pref negative"),
    (make_dict([1.0] * 4), "length < 8"),
    (make_dict([1.0] * 12), "length not power of two"),
    (make_dict([1.0] * 10), "length 10 not power of two"),
    (base.replace("sampleRate 12800.0;", "sampleRate 12800.0; bogus 2;"), "unknown key"),
]
for txt, label in bad:
    rc, out = run_text(txt)
    ok(rc != 0 and "broadband fatal" in out, "reject " + label)
print("verify.broadband: %d checks, %d rejections" % (checks, len(bad)))
