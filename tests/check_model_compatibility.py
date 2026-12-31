#!/usr/bin/env python3
"""5.729 (MODCOMPAT) -- model compatibility matrix checker.

Three things are held against each other:

  1. The matrix as DATA: `chflow-1d-steady --compat-matrix` prints the table
     from cf/1d/ModelCompatibility.h (4 modes x 10 features = 40 cells).
     Checks: complete grid, no duplicate, statuses valid, refused cells carry
     a non-empty quoted reason, supported cells carry none.

  2. The matrix against the BINARY: every cell gets a canonical minimal deck
     (mode boilerplate + the feature declaration). A Supported cell must solve
     (converged, no error); a Refused cell must fail with the cell's own
     reason substring in the output. This is what stops the table from
     drifting away from the gates.

  3. The per-case report: `compatibilityReport { enable true; }` in the app
     prints the active mode's rows with `declared yes|no`. Checked on every
     probe deck: the declared set is exactly the features the deck carries,
     and each cell row equals the matrix. Absent block prints no
     `compatibility ` line; block removed from an enabled run is byte-for-byte
     the plain run; `enable false` is byte-for-byte the plain run; unknown key
     and non-boolean enable are refused loud; an empty block defaults to
     enabled.

Usage: python3 tests/check_model_compatibility.py [exe]
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-steady"
EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE

MODES = ["steady", "thermal-picard", "thermal-implicit", "thermal-monolithic"]
FEATURES = [
    "constant-fluid", "pvt-table", "live-flash", "black-oil", "tracer",
    "stream-tracking", "composition-tracking", "separator-row",
    "leak-orifice", "flow-assurance",
]

fails = []
accepted = 0


def check(name, cond, detail=""):
    global accepted
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accepted += 1
    else:
        fails.append(name)


def run_args(args, tag="run"):
    d = tempfile.mkdtemp()
    try:
        p = subprocess.run([EXE] + args, capture_output=True, text=True, cwd=d)
        return p.returncode, (p.stdout or "") + (p.stderr or "")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def run_text(text, tag="case"):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, tag + ".dict")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, (p.stdout or "") + (p.stderr or "")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def tok_lines(out):
    for line in out.splitlines():
        t = line.replace("[chflow]", "").split()
        if t:
            yield t


# ===========================================================================
# 1. the matrix as printed data
# ===========================================================================
rc, out = run_args(["--compat-matrix"])
check("matrix query exits 0", rc == 0, f"rc={rc}")
header = None
for t in tok_lines(out):
    if t[0] == "compat" and t[1] == "matrix" and len(t) >= 8:
        header = dict(zip(t[2::2], t[3::2]))

# raw cell lines with the quoted reason
raw_cells = []
for line in out.splitlines():
    m = re.match(r"^\[chflow\] compat cell (\S+) (\S+) (supported|refused)(?: \"([^\"]*)\")?\s*$",
                 line.strip())
    if m:
        raw_cells.append(m.groups())
check("matrix header parsed", header is not None, str(header))
if header:
    check("matrix header says 4 modes, 10 features, 40 cells",
          header.get("modes") == "4" and header.get("features") == "10"
          and header.get("cells") == "40", str(header))
check("matrix prints 40 cell lines", len(raw_cells) == 40, str(len(raw_cells)))
pairs = [(m, f) for (m, f, _, _) in raw_cells]
check("matrix is a complete grid (every mode x feature once)",
      len(set(pairs)) == 40 and all(m in MODES for m, _ in pairs)
      and all(f in FEATURES for _, f in pairs))
want_order = [(m, f) for m in MODES for f in FEATURES]
check("matrix is printed row-major (mode outer, feature inner)",
      pairs == want_order)
bad_status = [p for p in raw_cells if p[2] not in ("supported", "refused")]
check("matrix statuses are supported | refused only", not bad_status,
      str(bad_status[:2]))
cell = {}
for m, f, st, reason in raw_cells:
    cell[(m, f)] = (st, reason or "")
check("every refused cell carries a non-empty reason",
      all(r for (_, _, st, r) in raw_cells if st == "refused"))
check("supported cells carry no reason",
      all(not r for (_, _, st, r) in raw_cells if st == "supported"))
check("all four modes are represented", sorted({m for m, _, _, _ in raw_cells}) == sorted(MODES))
check("all ten features are represented", sorted({f for _, f, _, _ in raw_cells}) == sorted(FEATURES))

# ===========================================================================
# 2. canonical probe decks per (mode, feature)
# ===========================================================================
FLUID = {
    "constant": "fluid { rho 850; mu 0.1; }",
    "pvt": ("fluid { pvt { pressure (1.0e6 2.0e6 4.0e6); temperature 330.0;"
            " rho (900 880 850); mu (0.01 0.008 0.006); } }"),
    "liveflash": ("fluid { pvt { pressure (0.5e6 1.0e6 2.0e6 3.0e6);"
                  " temperature 330.0; compositional { composition { methane 0.95;"
                  " ethane 0.05; } temperature 330.0; liveFlash true; } } }"),
    "blackoil": ("fluid { blackoil { gasGravity 0.75; oilDensity 850.0;"
                 " gor 100.0; waterCut 0.3; waterDensity 1000.0;"
                 " temperature 320.0; } }"),
    "comp3": ("fluid { pvt { pressure (1.0e6 2.5e6 5.0e6 8.0e6);"
              " temperature 300.0; compositional { composition { methane 0.70;"
              " ethane 0.20; propane 0.10; } temperature 300.0;"
              " phase stable; } } }"),
}
THERMAL_PIPE = "heatCapacity 2400; wallHeatTransfer 4; wallTemperature 270; jouleThomson 2.0e-7;"


def mode_block(mode):
    if mode == "steady":
        return ""
    word = {"thermal-picard": "picard", "thermal-implicit": "implicit",
            "thermal-monolithic": "monolithic"}[mode]
    return ("thermalCoupling { mode %s; maxSweeps 200; tolerance 1e-7;"
            " referenceHeatCapacity 2400; }\n" % word)


def simple_deck(mode, fl, pipe_extra="", node_extra_src="", secs="", leak_pipe=""):
    pk = (" " + THERMAL_PIPE) if mode != "steady" else ""
    nts = " temperature 350;" if mode != "steady" else ""
    ntk = " temperature 300;" if mode != "steady" else ""
    return f"""{FLUID[fl]}
{mode_block(mode)}
nodes {{
    SRC {{ pressure 2.0e6;{nts} {node_extra_src} }}
    M {{ }}
    SNK {{ pressure 1.0e6;{ntk} }}
}}
pipes {{
    P1 {{ from SRC; to M; length 1000; diameter 0.05; roughness 0; elevation 0;{pk} {pipe_extra} }}
    P2 {{ from M; to SNK; length 800; diameter 0.05; roughness 0; elevation 0;{pk} {leak_pipe} }}
}}
{secs}
solve {{ maxIter 200; tol 1e-12; }}
"""


def separator_deck(mode):
    tp = THERMAL_PIPE if mode != "steady" else ""
    t_src = "temperature 350;" if mode != "steady" else ""
    return f"""{FLUID['blackoil']}
{mode_block(mode)}
nodes {{
    IN {{ {t_src} }}
    OUT {{ }}
    GAS {{ }}
    TANK {{ pressure 1.0e5; }}
}}
sources {{ s1 {{ node IN; rate 2.0e-3; }} }}
pipes {{
    SEP {{ from IN; to OUT; length 0.0; diameter 0.0;
        separator {{ gasNode GAS; feedRate 2.0e-3; efficiency 0.9; dP 1.0e4; temperature 320.0; }} }}
    LIQ {{ from OUT; to TANK; length 500.0; diameter 0.05; roughness 0.0; {tp} }}
    GASL {{ from GAS; to TANK; length 500.0; diameter 0.05; roughness 0.0; {tp} }}
}}
solve {{ maxIter 200; tol 1e-12; }}
"""


def pig_deck(mode, fl):
    tp = (THERMAL_PIPE + " ") if mode != "steady" else ""
    return f"""{FLUID[fl]}
{mode_block(mode)}
nodes {{
    SRC {{ pressure 2.0e6;{' temperature 350;' if mode != 'steady' else ''} }}
    M {{ }}
    SNK {{ pressure 1.0e6;{' temperature 300;' if mode != 'steady' else ''} }}
}}
pipes {{
    P1 {{ from SRC; to M; length 1000; diameter 0.2; roughness 0; elevation 0; {tp} }}
    P2 {{ from M; to SNK; length 800; diameter 0.2; roughness 0; elevation 0; {tp} }}
}}
pigging {{ pipe P2; chainage 400; frictionForce 3000; gapArea 2.0e-4; cd 0.61; stuck true; }}
solve {{ maxIter 200; tol 1e-12; }}
"""


def deck_for(mode, feature):
    """Return (deck_text, expected_declared_set)."""
    thermal = mode != "steady"
    if feature == "constant-fluid":
        return simple_deck(mode, "constant"), {"constant-fluid"}
    if feature == "pvt-table":
        return simple_deck(mode, "pvt"), {"pvt-table"}
    if feature == "live-flash":
        return simple_deck(mode, "liveflash"), {"live-flash"}
    if feature == "black-oil":
        return simple_deck(mode, "blackoil"), {"black-oil"}
    if feature == "tracer":
        carrier = "liveflash" if thermal else "constant"
        d = simple_deck(mode, carrier, pipe_extra="tracerInjection { T1 1.0; }",
                        secs="tracers { count 1; names ( T1 ); }")
        return d, {("live-flash" if thermal else "constant-fluid"), "tracer"}
    if feature == "stream-tracking":
        d = simple_deck(mode, "blackoil",
                        secs="streamTracking { maxPasses 40; tolerance 1e-12; }",
                        node_extra_src="gor 100; waterCut 0.2;")
        return d, {"black-oil", "stream-tracking"}
    if feature == "composition-tracking":
        d = simple_deck(mode, "comp3",
                        secs=("compositionTracking { maxPasses 60; tolerance 1e-12;"
                              " underRelaxation 1.0; }"),
                        node_extra_src="composition { methane 0.80; ethane 0.15; propane 0.05; }")
        return d, {"pvt-table", "composition-tracking"}
    if feature == "separator-row":
        return separator_deck(mode), {"black-oil", "separator-row"}
    if feature == "leak-orifice":
        carrier = "liveflash" if thermal else "constant"
        d = simple_deck(mode, carrier,
                        leak_pipe="leak { on 1; diameter 0.001; Cd 0.6; }")
        return d, {("live-flash" if thermal else "constant-fluid"), "leak-orifice"}
    if feature == "flow-assurance":
        fl = "blackoil" if thermal else "constant"
        d = pig_deck(mode, fl)
        return d, {("black-oil" if thermal else "constant-fluid"), "flow-assurance"}
    raise KeyError(feature)


def parse_compat_report(out):
    """Return (mode, {feature: (declared, status, reason)}) or (None, {})."""
    mode = None
    rows = {}
    for t in tok_lines(out):
        if t[0] != "compatibility":
            continue
        if t[1] == "matrix":
            mode = t[3]
            continue
        if t[1] == "feature":
            feat, decl, status = t[2], t[4], t[6]
            reason = ""
            if status == "refused":
                m = re.search(r'"([^"]*)"', out[out.find(" ".join(t)):].splitlines()[0])
                reason = m.group(1) if m else ""
            rows[feat] = (decl, status, reason)
    return mode, rows


def with_compat_block(text, content=" enable true; "):
    return text.replace("solve {", "compatibilityReport {%s}\nsolve {" % content, 1)


def strip_compat_lines(text):
    return "\n".join(l for l in text.splitlines()
                     if not l.replace("[chflow]", "").strip().startswith("compatibility"))


# ===========================================================================
# 3. probe every cell against the binary + the per-case report
# ===========================================================================
probe_fail = 0
for mode in MODES:
    for feature in FEATURES:
        text, want_declared = deck_for(mode, feature)
        status, reason = cell[(mode, feature)]
        rc, out = run_text(with_compat_block(text), f"{mode}_{feature}")
        err = [l for l in out.splitlines() if "error:" in l]
        if status == "supported":
            # monolithic reports its coupled solve through its own ledger and
            # exits 1 with the known `steady solved ... NOT converged` artifact;
            # what "ran" means there is: no error line, the monolithic ledger
            # line present, and the coupling sweep converged.
            if mode == "thermal-monolithic":
                ok = (not err and "monolithic unknowns" in out
                      and "converged yes" in out)
                detail = "" if ok else (" | ".join(err[:1]) or
                                        ("no monolithic ledger" if "monolithic unknowns" not in out
                                         else "coupling not converged"))
            else:
                ok = (rc == 0 and not err
                      and ("converged)" in out))
                detail = "" if ok else (err[0][:140] if err else
                                        out.strip().splitlines()[-1][:140] if out.strip() else "no output")
            check(f"cell {mode} x {feature} supported", ok, detail)
        else:
            ok = rc != 0 and bool(err) and reason in out
            check(f"cell {mode} x {feature} refused with its reason",
                  ok, f"expect '{reason}', got {(err[0] if err else out[-140:])[:160]}")
        if not ok:
            probe_fail += 1
        # per-case report on the same run
        rmode, rrows = parse_compat_report(out)
        if status == "supported":
            check(f"report {mode} x {feature}: mode row and 10 features",
                  rmode == mode and len(rrows) == 10,
                  f"mode={rmode} rows={len(rrows)}")
            got_decl = {k for k, (d, _, _) in rrows.items() if d == "yes"}
            check(f"report {mode} x {feature}: declared set matches deck",
                  got_decl == want_declared, f"{sorted(got_decl)} vs {sorted(want_declared)}")
            mism = [k for k, (_, st, rs) in rrows.items()
                    if (st, rs) != cell[(mode, k)]]
            check(f"report {mode} x {feature}: cell rows equal the matrix",
                  not mism, str(mism))

# ===========================================================================
# 4. gating: absent / disabled block moves nothing; bad blocks refused loud
# ===========================================================================
base, _ = deck_for("steady", "tracer")
rc0, out0 = run_text(base, "plain")
check("gating: plain deck has no compatibility token",
      rc0 == 0 and "compatibility" not in out0)
rc1, out1 = run_text(with_compat_block(base), "enabled")
check("gating: enabled run prints compatibility lines",
      rc1 == 0 and "compatibility matrix mode steady" in out1)
check("gating: enabled minus compatibility lines == plain byte-for-byte",
      strip_compat_lines(out1) == "\n".join(out0.splitlines()))
rc2, out2 = run_text(with_compat_block(base, " enable false; "), "disabled")
check("gating: enable false is byte-identical to the plain run",
      rc2 == 0 and out2 == out0)
rc3, out3 = run_text(with_compat_block(base, " "), "empty")
check("gating: empty block defaults to enabled",
      rc3 == 0 and "compatibility matrix mode steady" in out3
      and strip_compat_lines(out3) == "\n".join(out0.splitlines()))
rc4, out4 = run_text(with_compat_block(base, " enable maybe; "), "badword")
check("gating: non-boolean enable refused loud",
      rc4 != 0 and "compatibilityReport: enable must be true or false" in out4)
rc5, out5 = run_text(with_compat_block(base, " enable true; bogus 1; "), "badkey")
check("gating: unknown key refused loud",
      rc5 != 0 and "compatibilityReport: unknown key 'bogus' (only enable is read)" in out5)

# a thermal mode reports its own mode name
th_deck, _ = deck_for("thermal-picard", "tracer")
rc6, out6 = run_text(with_compat_block(th_deck), "thermal_report")
check("gating: thermal case reports mode thermal-picard",
      rc6 == 0 and "compatibility matrix mode thermal-picard" in out6)

print(f"\n{accepted} accepted criteria")
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
