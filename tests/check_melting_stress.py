#!/usr/bin/env python3
"""5.588 (MELTSTRESS): phase-change thermal stress in the melting app.

`phaseStress{ youngModulus E; poissonRatio nu; thermalExpansion alpha;
referenceT T0; [residualStrength r;] }` adds a post-processing constrained
plane-stress thermal stress field scaled by the solid/mushy strength factor:

    strength = 1 - (1 - r) * f_l
    sxx = szz = -E alpha (T - T0)/(1 - nu) * strength,  syy = 0
    svm = |sxx|
    maxVm/meanVm/maxSxx/minSxx over all cells.

The checker parses every report frame (`cell` lines -> `t` line ->
`phaseStress` summary -> `stressCell` lines), rebuilds T/fl frame values and
every stress component from the deck constants, verifies the stress-free
liquid twin (residualStrength=0 -> zero stress at f_l=1), checks that the
diagnostic leaves the base flow/thermal lines byte-identical, and pins the
refusals.

usage: check_melting_stress.py <chflow-3d-melting> <meltingStress/case.dict>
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
    if m:
        return float(m.group(1))
    if default is not None:
        return default
    raise RuntimeError("no scalar " + key)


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


def remove_block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m:
        raise RuntimeError("no " + name + " block")
    i = m.end() - 1
    depth = 0
    for j in range(i, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[:m.start()] + txt[j + 1:]
    raise RuntimeError("unbalanced " + name)


if len(sys.argv) != 3:
    raise SystemExit("usage: check_melting_stress.py <binary> <case.dict>")
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="cf_meltstress_")


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def geom(txt):
    blk = block(txt, "block")
    cells = [int(float(v)) for v in re.search(
        r"cells\s*\(([^)]*)\)", blk).group(1).split()]
    ps = block(txt, "phaseStress")
    if ps is None:
        return None, cells[0] * cells[1] * cells[2]
    cfg = dict(
        E=scalar(ps, "youngModulus"), nu=scalar(ps, "poissonRatio"),
        alpha=scalar(ps, "thermalExpansion"),
        Tref=scalar(ps, "referenceT"),
        residual=scalar(ps, "residualStrength", 0.0))
    return cfg, cells[0] * cells[1] * cells[2]


T_RE = re.compile(r"^t (" + NUM + r") yF (" + NUM + r")")
C_RE = re.compile(r"^cell (\d+) T (" + NUM + r") fl (" + NUM + r")\s*$")
P_RE = re.compile(r"^phaseStress: maxVm (" + NUM + r") meanVm (" + NUM
                  + r") maxSxx (" + NUM + r") minSxx (" + NUM + r")\s*$")
S_RE = re.compile(r"^stressCell (\d+) sxx (" + NUM + r") syy (" + NUM
                  + r") szz (" + NUM + r") svm (" + NUM + r")\s*$")


def parse_frames(out):
    """Sequential report frames: each has cells, t, optional summary, stresses."""
    lines = out.splitlines()
    frames = []
    cur = dict(cells={}, t=None, summary=None, stress={}, cells_after=0)
    for line in lines:
        mc = C_RE.match(line)
        if mc:
            cur["cells"][int(mc.group(1))] = (float(mc.group(2)), float(mc.group(3)))
            continue
        mt = T_RE.match(line)
        if mt:
            if cur["t"] is not None or cur["cells"]:
                if cur["t"] is not None:
                    frames.append(cur)
                    cur = dict(cells={}, t=None, summary=None, stress={})
                else:
                    cur = dict(cells=cur["cells"], t=float(mt.group(1)),
                               summary=None, stress={})
            else:
                cur["t"] = float(mt.group(1))
            continue
        mp = P_RE.match(line)
        if mp:
            cur["summary"] = tuple(float(mp.group(i)) for i in range(1, 5))
            continue
        ms = S_RE.match(line)
        if ms:
            cur["stress"][int(ms.group(1))] = tuple(
                float(ms.group(i)) for i in range(2, 6))
            continue
    if cur["t"] is not None:
        frames.append(cur)
    # frames produced when stress lines follow t; ensure cell snapshot belongs
    # to the preceding t frame: reconstruct in a second explicit pass
    frames = []
    cells = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        mc = C_RE.match(line)
        if mc:
            cells[int(mc.group(1))] = (float(mc.group(2)), float(mc.group(3)))
            i += 1
            continue
        mt = T_RE.match(line)
        if mt:
            fr = dict(cells=dict(cells), t=float(mt.group(1)), summary=None,
                      stress={})
            i += 1
            mp = P_RE.match(lines[i]) if i < len(lines) else None
            if mp:
                fr["summary"] = tuple(float(mp.group(j)) for j in range(1, 5))
                i += 1
            while i < len(lines):
                ms = S_RE.match(lines[i])
                if not ms:
                    break
                fr["stress"][int(ms.group(1))] = tuple(
                    float(ms.group(j)) for j in range(2, 6))
                i += 1
            frames.append(fr)
            cells = {}
            continue
        i += 1
    return frames


def verify_frames(tag, txt, out, require_stress=True):
    cfg, nc = geom(txt)
    frames = parse_frames(out)
    check(len(frames) >= 3, "%s frames %d < 3" % (tag, len(frames)))
    if not frames:
        return frames
    seen_full = False
    for fi, fr in enumerate(frames):
        check(len(fr["cells"]) == nc, "%s frame %d cells %d != %d"
              % (tag, fi, len(fr["cells"]), nc))
        fls = [fl for _, fl in fr["cells"].values()]
        if min(fls) <= 1e-12 and max(fls) >= 1 - 1e-12:
            seen_full = True
        if not require_stress:
            check(fr["summary"] is None and not fr["stress"],
                  "%s frame %d has unexpected stress output" % (tag, fi))
            continue
        check(cfg is not None, "%s phaseStress config parsed" % tag)
        check(fr["summary"] is not None, "%s frame %d summary missing" % (tag, fi))
        check(len(fr["stress"]) == nc, "%s frame %d stress cells %d != %d"
              % (tag, fi, len(fr["stress"]), nc))
        if cfg is None:
            continue
        svm_exp, sxx_exp = [], []
        for c in range(nc):
            T, fl = fr["cells"].get(c, (0.0, 0.0))
            strength = max(0.0, min(1.0, 1.0 - (1.0 - cfg["residual"]) * fl))
            s = -cfg["E"] * cfg["alpha"] * (T - cfg["Tref"]) \
                / (1.0 - cfg["nu"]) * strength
            sxx_exp.append(s)
            svm_exp.append(abs(s))
            rec = fr["stress"].get(c)
            if rec is None:
                continue
            sxx, syy, szz, svm = rec
            check(close(sxx, s, 1e-5, 1e-3), "%s f%d c%d sxx %g != %g"
                  % (tag, fi, c, sxx, s))
            check(abs(syy) <= 1e-9, "%s f%d c%d syy %g != 0" % (tag, fi, c, syy))
            check(close(szz, s, 1e-5, 1e-3), "%s f%d c%d szz %g != %g"
                  % (tag, fi, c, szz, s))
            check(close(svm, abs(s), 1e-5, 1e-3), "%s f%d c%d svm %g != %g"
                  % (tag, fi, c, svm, abs(s)))
            if fl >= 1.0 - 1e-12:
                liqu = abs(cfg["residual"] * cfg["E"] * cfg["alpha"]
                           * (T - cfg["Tref"]) / (1 - cfg["nu"]))
                check(close(abs(svm), liqu, 1e-5, 1e-3),
                      "%s f%d c%d liquid stress uses residual=%g" % (tag, fi, c, cfg["residual"]))
            if fl <= 1e-12:
                pass  # full solid factor is 1, covered by the direct formula
        mx, mean, mxS, mnS = fr["summary"]
        check(close(mx, max(svm_exp), 1e-5, 1e-3), "%s f%d maxVm %g != %g"
              % (tag, fi, mx, max(svm_exp)))
        check(close(mean, sum(svm_exp) / nc, 1e-5, 1e-3), "%s f%d meanVm %g != %g"
              % (tag, fi, mean, sum(svm_exp) / nc))
        check(close(mxS, max(sxx_exp), 1e-5, 1e-3), "%s f%d maxSxx %g != %g"
              % (tag, fi, mxS, max(sxx_exp)))
        check(close(mnS, min(sxx_exp), 1e-5, 1e-3), "%s f%d minSxx %g != %g"
              % (tag, fi, mnS, min(sxx_exp)))
        check(mx >= mean >= 0 and mxS >= mnS, "%s f%d summary ordering" % (tag, fi))
    return frames


# ---------------- base run with phaseStress ----------------
rc0, out0 = run(BASE, "base")
check(rc0 == 0, "base rc=%d %s" % (rc0, out0[-200:]))
check("phaseStress:" in out0 and "stressCell" in out0, "base stress logs")
f0 = verify_frames("base", BASE, out0, True)
check(len(f0) >= 3, "base has >=3 frames")
check(any(f["summary"][0] > 1e6 for f in f0 if f["summary"]),
      "base stress magnitude nonzero")
check(f0[-1]["t"] == 0.002, "base end time 0.002 (got %s)" % f0[-1]["t"])
fl_end = [fl for _, fl in f0[-1]["cells"].values()]
check(min(fl_end) <= 1e-12 and max(fl_end) >= 1 - 1e-12,
      "base end has solid and liquid")

# ---------------- no-stress twin: identical base physics lines ----------------
nostress = remove_block(BASE, "phaseStress")
rc1, out1 = run(nostress, "nostress")
check(rc1 == 0, "no-stress twin rc=%d" % rc1)
base_lines = [l for l in out0.splitlines()
              if l.startswith("t ") or l.startswith("cell ")]
twin_lines = [l for l in out1.splitlines()
              if l.startswith("t ") or l.startswith("cell ")]
check(base_lines == twin_lines, "stress diagnostic leaves T/fl/t lines identical")
verify_frames("nostress", nostress, out1, False)
check("phaseStress:" not in out1 and "stressCell" not in out1,
      "no-stress twin has no stress logs")

# ---------------- residualStrength=0 twin: liquid is stress free ----------------
r0 = BASE.replace("residualStrength 0.05;", "residualStrength 0.0;")
check(r0 != BASE, "residual twin applied")
rc2, out2 = run(r0, "residual0")
check(rc2 == 0, "residual0 twin rc=%d" % rc2)
f2 = verify_frames("residual0", r0, out2, True)
check(any(f["summary"][0] > 0 for f in f2 if f["summary"]), "residual0 nonzero solid stress")
for fi, fr in enumerate(f2):
    for c, (T, fl) in fr["cells"].items():
        if fl >= 1.0 - 1e-12 and c in fr["stress"]:
            check(fr["stress"][c][3] <= 1e-6,
                  "residual0 f%d c%d liquid svm %g != 0"
                  % (fi, c, fr["stress"][c][3]))
if f0 and f2:
    liq_cells = [c for c, (_, fl) in f0[-1]["cells"].items() if fl >= 1 - 1e-12]
    check(len(liq_cells) > 0, "base end has liquid cells for residual check")
    if liq_cells:
        c = liq_cells[0]
        s_base = f0[-1]["stress"][c][3]
        s_zero = f2[-1]["stress"][c][3]
        check(s_base > 1.0 and s_zero <= 1e-6,
              "residual 0.05 keeps liquid stress %g while residual0 gives %g"
              % (s_base, s_zero))

# ---------------- referenceT shift twin ----------------
shift = BASE.replace("referenceT 275.0;", "referenceT 300.0;")
rc3, out3 = run(shift, "refshift")
check(rc3 == 0, "refshift twin rc=%d" % rc3)
f3 = verify_frames("refshift", shift, out3, True)
if f0 and f3:
    check(abs(f3[-1]["summary"][0] - f0[-1]["summary"][0]) > 1.0,
          "referenceT changes stress magnitude")

# ---------------- refusals ----------------
reject_cases = [
    ("unknown key", BASE.replace("referenceT 275.0;", "referenceT 275.0; foo 1;", 1),
     "declares unknown key 'foo'"),
    ("missing E", BASE.replace("    youngModulus 2.0e11;\n", "", 1),
     "needs youngModulus"),
    ("E zero", BASE.replace("youngModulus 2.0e11;", "youngModulus 0;", 1),
     "youngModulus must be finite and positive"),
    ("nu 0.5", BASE.replace("poissonRatio 0.3;", "poissonRatio 0.5;", 1),
     "poissonRatio must be in (-1, 0.5)"),
    ("nu -1", BASE.replace("poissonRatio 0.3;", "poissonRatio -1.0;", 1),
     "poissonRatio must be in (-1, 0.5)"),
    ("alpha neg", BASE.replace("thermalExpansion 1.2e-5;", "thermalExpansion -1e-5;", 1),
     "thermalExpansion must be finite and nonnegative"),
    ("residual neg", BASE.replace("residualStrength 0.05;", "residualStrength -0.1;", 1),
     "residualStrength must be in [0, 1]"),
    ("residual >1", BASE.replace("residualStrength 0.05;", "residualStrength 1.5;", 1),
     "residualStrength must be in [0, 1]"),
]
for tag, tx, needle in reject_cases:
    check(tx != BASE, "refusal %s applied" % tag)
    r, o = run(tx, "r_" + tag)
    check(r != 0 and needle in o,
          "refusal %s rc=%d %s" % (tag, r, o[-180:]))

if fails:
    print("melting stress FAILED %d of %d checks:" % (len(fails), ncheck))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)
print("melting stress OK: %d checks -- per-cell stress replay, summary anchors,"
      " no-stress byte-identical twin, residual/reference twins, 8 refusals"
      % ncheck)
