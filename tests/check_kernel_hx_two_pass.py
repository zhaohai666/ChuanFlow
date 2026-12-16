#!/usr/bin/env python3
"""5.477/5.478 (HX2P): the two-pass (tube/shell) heat exchanger.

hxTwoPass { hotPipe <name>; coldPipe <name>; ua <W/K> | effectiveness <eps>;
            arrangement counterflow | parallel; }

couples two streams across one element through the effectiveness-NTU law
  Q = eps * C_min * (T_hot,in - T_cold,in),   C = mdot * c_p,
  NTU = ua / C_min,  Cr = C_min / C_max,
  counterflow: eps = (1 - exp(-NTU (1 - Cr))) / (1 - Cr exp(-NTU (1 - Cr)))
  parallel:    eps = (1 - exp(-NTU (1 + Cr))) / (1 + Cr)

Steady side (5.477): both streams are pvt thermal marches under
thermalCoupling{}; the duty is booked at the last segment of each pipe
(m c_p dT = -Q hot, +Q cold), so the insulated outlets land on the closed form
and the hydraulic solve is untouched. Transient side (5.478): the two streams'
outlet nodes are coupled implicitly in the J4 node energy equation, reading
the upstream node temperatures and the committed pipe rates; the duty leaves
the hot outlet row and enters the cold outlet row with the same g = eps C_min,
so the pair conserves energy exactly.

Anchors:
  S1 counterflow equal C closed form + 25-point insulated profile + conservation
     + hydraulic passivity against the block-less twin;
  S2 unequal C (cold bore 0.08 m) general Cr closed form + conservation;
  S3 parallel closed form;
  S4 ua -> infinity: parallel outlets converge to the mixed mean (330 K);
     counterflow hot outlet -> cold inlet (300 K), cold outlet -> hot inlet
     (360 K);
  S5 declared effectiveness (0.6) exact;
  S6 zero ua: no duty (outlets equal inlets);
  T1 transient counterflow equal C: frame-by-frame implicit Euler replay to
     machine precision, final closed form, per-step conservation, hydraulic
     tokens identical to the block-less twin (energy is passive);
  T2 transient parallel closed form + replay;
  T3 transient ua -> infinity: parallel outlet temperatures converge to the
     common mixed mean; counterflow endpoints converge to the opposite inlets;
  T4 transient unequal C general closed form + conservation;
  T5 transient declared effectiveness exact;
  T6 transient zero ua: byte-identical to the independent two-stream J4 twin
     (the block removed);
  T7 transient reversal (both pipe declarations flipped, committed rates
     negative): same temperatures and rates, exchanger follows the committed
     direction;
  T8 transient zero flow (all pressures equal): duty zero, byte-identical twin;
  R* loud refusals (grammar, steady supported-subset gates, transient energy{})
     on both kernels.

usage: check_kernel_hx_two_pass.py <steady-exe> <transient-exe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

STEADY, TRANSIENT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
CANON = Path(sys.argv[3]).resolve()
TMP = Path(tempfile.mkdtemp(prefix="chflow-hx2p-"))
CHECKS = 0
FAILS = []


def ok(name, cond, detail=""):
    global CHECKS
    CHECKS += 1
    if not cond:
        FAILS.append(name)
        print(f"FAIL: {name} {detail}")
    else:
        print(f"ok:   {name} {detail}" if detail else f"ok:   {name}")


def near(a, b, rtol=1e-8, atol=0.0):
    return abs(a - b) <= max(atol, rtol * max(abs(a), abs(b)))


def run(exe, text, tag):
    p = TMP / f"{tag}.dict"
    p.write_text(text)
    r = subprocess.run([exe, str(p)], capture_output=True, text=True, cwd=str(TMP))
    return r.returncode, r.stdout + r.stderr


# ---------------------------------------------------------------- shared laws
def eps_ntu(ua, ch, cc, arr):
    cmin, cmax = min(ch, cc), max(ch, cc)
    if not (cmin > 0.0 and cmax > 0.0):
        return 0.0
    ntu = ua / cmin
    cr = cmin / cmax
    if arr == "counterflow":
        if abs(1.0 - cr) <= 1e-12:
            return ntu / (1.0 + ntu)
        e = math.exp(-ntu * (1.0 - cr))
        return (1.0 - e) / (1.0 - cr * e)
    return (1.0 - math.exp(-ntu * (1.0 + cr))) / (1.0 + cr)


def closed_form(ua, eff, arr, ch, cc, thi, tci):
    cmin = min(ch, cc)
    eps = eff if eff is not None else eps_ntu(ua, ch, cc, arr)
    q = eps * cmin * (thi - tci)
    return eps, q, thi - q / ch, tci + q / cc


# ------------------------------------------------------------------ steady
def parse_steady(out):
    """thermalEnd has Tin/Tout/mdot/cp key-value pairs (10 tokens)."""
    d = {"nodes": {}, "tnode": {}, "tend": {}, "pipes": {}, "pts": {}}
    for line in out.splitlines():
        t = line.replace("[chflow] ", "").split()
        if len(t) == 4 and t[0] == "node" and t[2] == "p":
            d["nodes"][t[1]] = float(t[3])
        elif len(t) == 6 and t[0] == "thermalNode":
            d["tnode"][t[1]] = float(t[3])
        elif len(t) >= 2 and t[0] == "thermalEnd":
            rec = {}
            i = 2
            while i + 1 < len(t):
                rec[t[i]] = float(t[i + 1])
                i += 2
            d["tend"][t[1]] = rec
        elif len(t) >= 3 and t[0] == "pipe" and t[2] == "Q":
            rec = {"Q": float(t[3]), "T": None}
            for i in range(4, len(t) - 1):
                if t[i] == "T":
                    rec["T"] = float(t[i + 1])
            d["pipes"][t[1]] = rec
        elif len(t) >= 8 and t[0] == "thermal" and t[2] == "pt":
            d["pts"].setdefault(t[1], []).append((int(t[3]), float(t[5]),
                                                   float(t[7]), float(t[9])))
    return d


def steady_variant(text, ua=None, eff=None, arr=None, cold_d=0.1,
                   strip_hx=False, strip_cp=False, add_key=None,
                   tc_extra=None, no_tc=False, blackoil=False,
                   hot_extra=None, hot_pipe="HOT", cold_pipe="COLD",
                   ref_cp=False):
    s = text
    if strip_hx:
        s = re.sub(r"hxTwoPass\s*\{[^{}]*\}\s*\n?", "", s)
    else:
        m = re.search(r"(hxTwoPass\s*\{)([^{}]*)(\})", s)
        assert m, "canonical case has no hxTwoPass block"
        body = m.group(2)
        if arr is not None:
            body = re.sub(r"arrangement\s+\S+;", f"arrangement {arr};", body)
        if ua is not None or eff is not None:
            repl = f"effectiveness {eff};" if eff is not None else f"ua {ua};"
            body = re.sub(r"(?:\bua|\beffectiveness)\s+[^;]+;", repl, body, count=1)
        if add_key:
            body = " " + add_key + body
        if hot_pipe != "HOT":
            body = re.sub(r"hotPipe\s+\w+", f"hotPipe {hot_pipe}", body)
        if cold_pipe != "COLD":
            body = re.sub(r"coldPipe\s+\w+", f"coldPipe {cold_pipe}", body)
        s = s[:m.start()] + m.group(1) + body + m.group(3) + s[m.end():]
    if cold_d != 0.1:
        s = re.sub(r"(COLD\s*\{[^{}]*?)diameter\s+0\.1", r"\g<1>diameter " + f"{cold_d}", s)
        s = re.sub(r"(DC\s*\{[^{}]*?)diameter\s+0\.1", r"\g<1>diameter " + f"{cold_d}", s)
    if strip_cp:
        s = re.sub(r"\s*heatCapacity\s+[0-9.eE+-]+\s*;", "", s)
    if no_tc:
        s = re.sub(r"thermalCoupling\s*\{[^{}]*\}\s*\n?", "", s)
    elif tc_extra:
        m = re.search(r"thermalCoupling\s*\{([^{}]*)\}", s)
        assert m
        s = s[:m.start()] + "thermalCoupling {" + m.group(1) + " " + tc_extra + "}" + s[m.end():]
    if ref_cp:
        m = re.search(r"thermalCoupling\s*\{([^{}]*)\}", s)
        assert m
        s = s[:m.start()] + "thermalCoupling {" + m.group(1) + " referenceHeatCapacity 2000; }" + s[m.end():]
    if blackoil:
        s = re.sub(r"fluid\s*\{.*?\n\}", """fluid
{
    blackoil
    {
        gasGravity 0.75; oilDensity 850; gor 80; waterCut 0; temperature 340;
    }
}""", s, count=1, flags=re.S)
    if hot_extra:
        m = re.search(r"(HOT\s*\{)([^{}]*?)(heatCapacity\s+\d+\s*;)", s)
        assert m
        s = s[:m.start()] + m.group(1) + m.group(2) + hot_extra + " " + m.group(3) + s[m.end():]
    return s


RHO_S, CP_S = 60.0, 2000.0


def steady_replay_check(text, tag, ua=1e5, eff=None, arr="counterflow"):
    rc, out = run(STEADY, text, tag)
    ok(f"steady {tag}: runs", rc == 0, out[-200:] if rc else "")
    if rc != 0:
        return None
    d = parse_steady(out)
    qh = d["pipes"]["HOT"]["Q"]
    qc = d["pipes"]["COLD"]["Q"]
    ch = RHO_S * qh * CP_S
    cc = RHO_S * qc * CP_S
    eps, q, tho, tco = closed_form(ua, eff, arr, ch, cc, 360.0, 300.0)
    eh, ec = d["tend"]["HOT"], d["tend"]["COLD"]
    ok(f"steady {tag}: HOT Tout is the closed form",
       near(eh["Tout"], tho, 1e-10), f"{eh['Tout']!r} vs {tho!r}")
    ok(f"steady {tag}: COLD Tout is the closed form",
       near(ec["Tout"], tco, 1e-10), f"{ec['Tout']!r} vs {tco!r}")
    ok(f"steady {tag}: mdot is rho*Q, cp is declared",
       near(eh["mdot"], RHO_S * qh, 1e-10) and near(ec["mdot"], RHO_S * qc, 1e-10)
       and eh["cp"] == CP_S and ec["cp"] == CP_S)
    ok(f"steady {tag}: pipe T tokens match thermalEnd",
       near(d["pipes"]["HOT"]["T"], tho, 1e-10)
       and near(d["pipes"]["COLD"]["T"], tco, 1e-10))
    ok(f"steady {tag}: outlet nodes carry the mixed outlet temperatures",
       near(d["tnode"]["Hout"], tho, 1e-10)
       and near(d["tnode"]["Cout"], tco, 1e-10))
    cons = abs(ch * (360.0 - tho) - cc * (tco - 300.0))
    ok(f"steady {tag}: conservation m_h cp (Thi-Tho) == m_c cp (Tco-Tci)",
       cons <= 1e-9 * max(1.0, abs(ch * (360.0 - tho))), f"resid {cons:.3e}")
    return d


def main():
    base = CANON.read_text()

    # ---------------- S1 canonical counterflow equal C ----------------
    rc, out = run(STEADY, base, "s1")
    ok("S1 steady canonical runs", rc == 0, out[-300:] if rc else "")
    d = parse_steady(out)
    qh = d["pipes"]["HOT"]["Q"]
    qc = d["pipes"]["COLD"]["Q"]
    ch, cc = RHO_S * qh * CP_S, RHO_S * qc * CP_S
    ok("S1: the two streams carry identical heat capacity rates",
       near(ch, cc, 1e-12), f"{ch} vs {cc}")
    eps, q, tho, tco = closed_form(1e5, None, "counterflow", ch, cc, 360.0, 300.0)
    ok("S1: equal-C counterflow eps is NTU/(1+NTU)",
       near(eps, (1e5 / ch) / (1.0 + 1e5 / ch), 1e-12))
    ok("S1: HOT Tout is reversed exactly by the twin (Tho+Tco=660)",
       near(d["tend"]["HOT"]["Tout"] + d["tend"]["COLD"]["Tout"], 660.0, 1e-10))
    ok("S1: HOT Tout 360 - eps*60", near(d["tend"]["HOT"]["Tout"], 360.0 - 60.0 * eps, 1e-10))
    ok("S1: COLD Tout 300 + eps*60", near(d["tend"]["COLD"]["Tout"], 300.0 + 60.0 * eps, 1e-10))
    # 25-point profile: 0..23 at Tin, 24 at Tout (insulated, duty at last seg)
    for name, tin, tout in (("HOT", 360.0, tho), ("COLD", 300.0, tco)):
        pts = d["pts"].get(name, [])
        ok(f"S1: {name} reports 25 profile points", len(pts) == 25, f"{len(pts)}")
        if len(pts) == 25:
            ok(f"S1: {name} pt 0..23 are the stream inlet (insulated)",
               all(abs(p[3] - tin) <= 1e-9 for p in pts[:24]),
               f"worst {max(abs(p[3]-tin) for p in pts[:24]):.2e}")
            ok(f"S1: {name} pt 24 is the exchanger outlet",
               near(pts[24][3], tout, 1e-10), f"{pts[24][3]} vs {tout}")
    # hydraulic passivity: block-less twin (also strip cp so the pipes parse)
    twin = steady_variant(base, strip_hx=True, strip_cp=True, ref_cp=True)
    rc2, out2 = run(STEADY, twin, "s1_twin")
    ok("S1 twin runs", rc2 == 0, out2[-200:] if rc2 else "")
    if rc2 == 0:
        d2 = parse_steady(out2)
        ok("S1: hydraulic node pressures identical to the block-less twin",
           all(near(d["nodes"][k], d2["nodes"][k], 1e-12) for k in d["nodes"]))
        ok("S1: pipe Q identical to the block-less twin",
           all(near(d["pipes"][k]["Q"], d2["pipes"][k]["Q"], 1e-12)
               for k in ("HOT", "COLD")))

    # ---------------- S2 unequal C general Cr ----------------
    var2 = steady_variant(base, cold_d=0.08)
    d2 = steady_replay_check(var2, "S2 unequal-C counterflow", 1e5, None, "counterflow")
    if d2:
        qh2 = d2["pipes"]["HOT"]["Q"]
        qc2 = d2["pipes"]["COLD"]["Q"]
        ok("S2: cold bore 0.08 makes the capacity rates unequal",
           abs(RHO_S * qh2 - RHO_S * qc2) > 1e-3 * RHO_S * qh2,
           f"q {qh2} vs {qc2}")

    # ---------------- S3 parallel ----------------
    var3 = steady_variant(base, arr="parallel")
    d3 = steady_replay_check(var3, "S3 parallel", 1e5, None, "parallel")
    if d3:
        val = d3["tend"]["HOT"]["Tout"]
        ok("S3: parallel differs from counterflow at the same ua",
           abs(val - d["tend"]["HOT"]["Tout"]) > 0.5,
           f"{val} vs {d['tend']['HOT']['Tout']}")

    # ---------------- S4 ua -> infinity ----------------
    var4 = steady_variant(base, arr="parallel", ua=1e15)
    rc4, out4 = run(STEADY, var4, "s4_par")
    ok("S4 parallel large ua runs", rc4 == 0, out4[-200:] if rc4 else "")
    if rc4 == 0:
        d4 = parse_steady(out4)
        ok("S4: parallel ua->inf both outlets converge to the mixed mean 330 K",
           abs(d4["tend"]["HOT"]["Tout"] - 330.0) < 1e-6
           and abs(d4["tend"]["COLD"]["Tout"] - 330.0) < 1e-6,
           f"{d4['tend']['HOT']['Tout']} / {d4['tend']['COLD']['Tout']}")
    var4b = steady_variant(base, arr="counterflow", ua=1e15)
    rc4b, out4b = run(STEADY, var4b, "s4_cf")
    ok("S4 counterflow large ua runs", rc4b == 0, out4b[-200:] if rc4b else "")
    if rc4b == 0:
        d4b = parse_steady(out4b)
        ok("S4: counterflow ua->inf hot outlet -> cold inlet 300 K, cold outlet -> hot inlet 360 K",
           abs(d4b["tend"]["HOT"]["Tout"] - 300.0) < 1e-6
           and abs(d4b["tend"]["COLD"]["Tout"] - 360.0) < 1e-6,
           f"{d4b['tend']['HOT']['Tout']} / {d4b['tend']['COLD']['Tout']}")

    # ---------------- S5 declared effectiveness ----------------
    var5 = steady_variant(base, eff=0.6)
    d5 = steady_replay_check(var5, "S5 effectiveness 0.6", 0.0, 0.6, "counterflow")
    if d5:
        want = 0.6 * min(ch, cc) * 60.0
        got = ch * (360.0 - d5["tend"]["HOT"]["Tout"])
        ok("S5: declared effectiveness books Q = eps Cmin dT",
           near(got, want, 1e-9), f"{got} vs {want}")

    # ---------------- S6 zero ua ----------------
    var6 = steady_variant(base, ua=0)
    rc6, out6 = run(STEADY, var6, "s6")
    ok("S6 zero ua runs", rc6 == 0, out6[-200:] if rc6 else "")
    if rc6 == 0:
        d6 = parse_steady(out6)
        ok("S6: zero ua leaves both outlets at their inlets",
           abs(d6["tend"]["HOT"]["Tout"] - 360.0) < 1e-12
           and abs(d6["tend"]["COLD"]["Tout"] - 300.0) < 1e-12,
           f"{d6['tend']['HOT']['Tout']} / {d6['tend']['COLD']['Tout']}")
        ok("S6: zero ua profile is the identity at every point",
           all(abs(p[3] - 360.0) <= 1e-12 for p in d6["pts"]["HOT"])
           and all(abs(p[3] - 300.0) <= 1e-12 for p in d6["pts"]["COLD"]))

    # ---------------- steady refusals ----------------
    refusals = [
        ("unknown key", steady_variant(base, add_key="foo 1;"), "unknown key"),
        ("missing hotPipe", base.replace("hotPipe HOT; ", ""), "needs hotPipe"),
        ("missing coldPipe", base.replace(" coldPipe COLD;", ""), "needs hotPipe and coldPipe"),
        ("same pipe", steady_variant(base, cold_pipe="HOT"), "same pipe"),
        ("unknown hotPipe", steady_variant(base, hot_pipe="NOPE"), "not declared in pipes"),
        ("unknown coldPipe", steady_variant(base, cold_pipe="NOPE"), "not declared in pipes"),
        ("both ua and effectiveness", base.replace("ua 1.0e5;", "ua 1.0e5; effectiveness 0.5;"), "exactly one"),
        ("neither ua nor effectiveness", base.replace("ua 1.0e5; ", ""), "exactly one"),
        ("negative ua", steady_variant(base, ua=-1.0), "non-negative"),
        ("effectiveness > 1", steady_variant(base, eff=1.5), "in [0, 1]"),
        ("bad arrangement", steady_variant(base, arr="cross"), "counterflow or parallel"),
        ("missing arrangement", base.replace(" arrangement counterflow;", ""), "needs arrangement"),
        ("no thermalCoupling", steady_variant(base, no_tc=True), "thermalCoupling"),
        ("mode implicit", steady_variant(base, tc_extra="mode implicit;"), "picard"),
        ("blackoil fluid", steady_variant(base, blackoil=True), "pvt-table"),
        ("missing heatCapacity", re.sub(r"(HOT\s*\{[^{}]*?)\s*heatCapacity\s+2000\s*;", r"\1", base, count=1, flags=re.S), "positive heatCapacity"),
        ("temperatureFeedback", steady_variant(base, hot_extra="temperatureFeedback true;"), "temperatureFeedback"),
        ("non-circular pipe", re.sub(r"(HOT\s*\{[^{}]*?)diameter\s+0\.1;", r"\1diameter 0.1; ductHeight 0.1;", base, count=1, flags=re.S), "circular"),
    ]
    for i, (name, txt, want) in enumerate(refusals):
        rc, out = run(STEADY, txt, f"sref{i}")
        msg = out.strip().splitlines()[-1] if out.strip() else ""
        good = rc != 0 and (want in out)
        ok(f"steady refusal: {name}", good, msg[-160:])

    # ---------------- transient builder ----------------
    def tdict(hx=None, ua="1.0e5", eff=None, arr="counterflow", reverse=False,
              zero_flow=False, end=1200.0, energy=True, hot="PH", cold="PC",
              extra_block=""):
        if hx is None:
            hx_block = ""
        else:
            spec = f"hxTwoPass {{ hotPipe {hot}; coldPipe {cold}; "
            spec += (f"effectiveness {eff};" if eff is not None else f"ua {ua};")
            spec += f" arrangement {arr}; {extra_block} }}"
            hx_block = spec
        en = ("energy { heatCapacity 2000; ambientTemperature 300; wallUA 0; }"
              if energy else "")
        if zero_flow:
            hin = "fixedPressure 3.5e5"
            p0 = "3.5e5"
            d0 = "fixedPressure 3.5e5"
        else:
            hin = "fixedPressure 6.0e5"
            p0 = "5.0e5"
            d0 = "fixedPressure 1.0e5"
        if reverse:
            ph_line = "from Hout; to Hin;"
            pc_line = "from Cout; to Cin;"
        else:
            ph_line = "from Hin; to Hout;"
            pc_line = "from Cin; to Cout;"
        return f"""fluid {{ rho 850; mu 0.1; }}
{en}
{hx_block}
nodes
{{
    Hin {{ {hin}; temperature 360; }}
    Cin {{ {hin}; temperature 300; }}
    Hout {{ volume 1.0; bulkModulus 2.0e8; pressure {p0}; temperature 330; }}
    Cout {{ volume 1.0; bulkModulus 2.0e8; pressure {p0}; temperature 330; }}
    D {{ {d0}; temperature 300; }}
}}
pipes
{{
    PH {{ {ph_line} length 100; diameter 0.1; roughness 0; elevation 0; }}
    PC {{ {pc_line} length 100; diameter 0.1; roughness 0; elevation 0; }}
    DH {{ from Hout; to D; length 100; diameter 0.1; roughness 0; elevation 0; }}
    DC {{ from Cout; to D; length 100; diameter 0.1; roughness 0; elevation 0; }}
}}
time {{ dt 1.0; endTime {end}; reportEvery 1; }}
"""

    def tparse(out):
        frames = []
        cur = None
        for line in out.splitlines():
            s = line.replace("[chflow] ", "")
            m = re.match(r"^t (\S+)$", s)
            if m:
                cur = {"t": float(m.group(1)), "nodes": {}, "pipes": {}}
                frames.append(cur)
                continue
            if cur is None:
                continue
            m = re.match(r"^node (\S+) p (\S+) alpha (\S+) hydrate (\S+) T (\S+)$", s)
            if m:
                cur["nodes"][m.group(1)] = {"p": float(m.group(2)),
                                            "T": float(m.group(5))}
                continue
            m = re.match(r"^pipe (\S+) Q (\S+)$", s)
            if m:
                cur["pipes"][m.group(1)] = float(m.group(2))
        return frames

    RHO_T, CP_T, VOL_T, DT = 850.0, 2000.0, 1.0, 1.0
    MC = RHO_T * CP_T * VOL_T

    def treplay(frames, ua, eff, arr):
        worst = 0.0
        worst_cons = 0.0
        for k in range(len(frames) - 1):
            a, b = frames[k], frames[k + 1]
            qh, qc = b["pipes"]["PH"], b["pipes"]["PC"]
            ch = RHO_T * CP_T * abs(qh)
            cc = RHO_T * CP_T * abs(qc)
            if ch > 0.0 and cc > 0.0:
                eps = eff if eff is not None else eps_ntu(ua, ch, cc, arr)
                g = eps * min(ch, cc)
            else:
                g = 0.0
            thi = b["nodes"]["Hin"]["T"]
            tci = b["nodes"]["Cin"]["T"]
            tho_old = a["nodes"]["Hout"]["T"]
            tco_old = a["nodes"]["Cout"]["T"]
            tho = (MC / DT * tho_old + ch * thi - g * (thi - tci)) / (MC / DT + ch)
            tco = (MC / DT * tco_old + cc * tci + g * (thi - tci)) / (MC / DT + cc)
            worst = max(worst, abs(tho - b["nodes"]["Hout"]["T"]),
                        abs(tco - b["nodes"]["Cout"]["T"]))
            if ch > 0.0 and cc > 0.0:
                # per-step conservation identity from printed temperatures:
                # heat leaving the hot outlet == heat entering the cold outlet
                q_hot = ch * (thi - b["nodes"]["Hout"]["T"]) \
                    - MC / DT * (b["nodes"]["Hout"]["T"] - tho_old)
                q_cold = MC / DT * (b["nodes"]["Cout"]["T"] - tco_old) \
                    - cc * (tci - b["nodes"]["Cout"]["T"])
                scale = max(1.0, abs(q_hot))
                worst_cons = max(worst_cons, abs(q_hot - q_cold) / scale)
        return worst, worst_cons

    def strip_T(out):
        return [re.sub(r" T [0-9.eE+-]+$", "", l) for l in out.splitlines()]

    # ---------------- T1 counterflow equal C ----------------
    t1 = tdict(hx=True)
    rc, out = run(TRANSIENT, t1, "t1")
    ok("T1 transient counterflow runs", rc == 0, out[-300:] if rc else "")
    fr = tparse(out)
    ok("T1: 1201 frames", len(fr) == 1201, f"{len(fr)}")
    worst, wcons = treplay(fr, 1e5, None, "counterflow")
    ok("T1: frame-by-frame implicit Euler replay matches every frame",
       worst <= 1e-9, f"worst {worst:.3e}")
    ok("T1: per-step conservation Q_hot == Q_cold", wcons <= 1e-8, f"worst rel {wcons:.2e}")
    f = fr[-1]
    qh, qc = f["pipes"]["PH"], f["pipes"]["PC"]
    ch, cc = RHO_T * CP_T * abs(qh), RHO_T * CP_T * abs(qc)
    ok("T1: equal streams carry identical heat capacity rates", near(ch, cc, 1e-9))
    eps, q, tho, tco = closed_form(1e5, None, "counterflow", ch, cc, 360.0, 300.0)
    ok("T1: final hot outlet is the closed form",
       abs(f["nodes"]["Hout"]["T"] - tho) < 1e-6,
       f"{f['nodes']['Hout']['T']} vs {tho}")
    ok("T1: final cold outlet is the closed form",
       abs(f["nodes"]["Cout"]["T"] - tco) < 1e-6,
       f"{f['nodes']['Cout']['T']} vs {tco}")
    ok("T1: hot outlet cools and cold outlet warms",
       f["nodes"]["Hout"]["T"] < 360.0 and f["nodes"]["Cout"]["T"] > 300.0)
    twin_out = run(TRANSIENT, tdict(hx=None), "t1_twin")[1]
    ok("T1: hydraulic/transport tokens are identical to the block-less twin",
       strip_T(out) == strip_T(twin_out))

    # ---------------- T2 parallel ----------------
    rc, out = run(TRANSIENT, tdict(hx=True, arr="parallel"), "t2")
    ok("T2 transient parallel runs", rc == 0, out[-300:] if rc else "")
    fr2 = tparse(out)
    worst, wcons = treplay(fr2, 1e5, None, "parallel")
    ok("T2: parallel replay matches every frame", worst <= 1e-9, f"worst {worst:.3e}")
    f2 = fr2[-1]
    qh, qc = f2["pipes"]["PH"], f2["pipes"]["PC"]
    eps, q, tho, tco = closed_form(1e5, None, "parallel",
                                   RHO_T * CP_T * abs(qh), RHO_T * CP_T * abs(qc),
                                   360.0, 300.0)
    ok("T2: parallel final outlets are the closed form",
       abs(f2["nodes"]["Hout"]["T"] - tho) < 1e-6
       and abs(f2["nodes"]["Cout"]["T"] - tco) < 1e-6,
       f"{f2['nodes']['Hout']['T']} / {f2['nodes']['Cout']['T']} vs {tho} / {tco}")
    ok("T2: parallel differs from counterflow",
       abs(f2["nodes"]["Hout"]["T"] - fr[-1]["nodes"]["Hout"]["T"]) > 0.5)

    # ---------------- T3 ua -> infinity ----------------
    rc, out = run(TRANSIENT, tdict(hx=True, arr="parallel", ua="1.0e15"), "t3p")
    ok("T3 parallel ua->inf runs", rc == 0, out[-300:] if rc else "")
    f3 = tparse(out)[-1]
    ok("T3: parallel ua->inf both outlets converge to the mixed mean 330 K",
       abs(f3["nodes"]["Hout"]["T"] - 330.0) < 1e-6
       and abs(f3["nodes"]["Cout"]["T"] - 330.0) < 1e-6,
       f"{f3['nodes']['Hout']['T']} / {f3['nodes']['Cout']['T']}")
    rc, out = run(TRANSIENT, tdict(hx=True, arr="counterflow", ua="1.0e15", end=1600.0), "t3c")
    ok("T3 counterflow ua->inf runs", rc == 0, out[-300:] if rc else "")
    f3c = tparse(out)[-1]
    ok("T3: counterflow ua->inf hot outlet -> cold inlet 300 K, cold outlet -> hot inlet 360 K",
       abs(f3c["nodes"]["Hout"]["T"] - 300.0) < 1e-5
       and abs(f3c["nodes"]["Cout"]["T"] - 360.0) < 1e-5,
       f"{f3c['nodes']['Hout']['T']} / {f3c['nodes']['Cout']['T']}")

    # ---------------- T4 unequal C ----------------
    t4 = tdict(hx=True).replace(
        "PC { from Cin; to Cout; length 100; diameter 0.1;",
        "PC { from Cin; to Cout; length 100; diameter 0.08;").replace(
        "DC { from Cout; to D; length 100; diameter 0.1;",
        "DC { from Cout; to D; length 100; diameter 0.08;")
    rc, out = run(TRANSIENT, t4, "t4")
    ok("T4 unequal-C transient runs", rc == 0, out[-300:] if rc else "")
    fr4 = tparse(out)
    worst, wcons = treplay(fr4, 1e5, None, "counterflow")
    ok("T4: replay matches every frame", worst <= 1e-9, f"worst {worst:.3e}")
    ok("T4: conservation Q_hot == Q_cold", wcons <= 1e-8, f"worst rel {wcons:.2e}")
    f4 = fr4[-1]
    qh, qc = f4["pipes"]["PH"], f4["pipes"]["PC"]
    ch, cc = RHO_T * CP_T * abs(qh), RHO_T * CP_T * abs(qc)
    ok("T4: the capacity rates are unequal", abs(ch - cc) > 1e-3 * ch,
       f"Ch {ch} Cc {cc}")
    eps, q, tho, tco = closed_form(1e5, None, "counterflow", ch, cc, 360.0, 300.0)
    ok("T4: unequal-C final outlets are the general-Cr closed form",
       abs(f4["nodes"]["Hout"]["T"] - tho) < 1e-6
       and abs(f4["nodes"]["Cout"]["T"] - tco) < 1e-6,
       f"{f4['nodes']['Hout']['T']} / {f4['nodes']['Cout']['T']} vs {tho} / {tco}")
    ok("T4: conservation from final temperatures: Ch(Thi-Tho) == Cc(Tco-Tci)",
       near(ch * (360.0 - f4["nodes"]["Hout"]["T"]),
            cc * (f4["nodes"]["Cout"]["T"] - 300.0), 1e-8))

    # ---------------- T5 declared effectiveness ----------------
    rc, out = run(TRANSIENT, tdict(hx=True, eff="0.6"), "t5")
    ok("T5 effectiveness 0.6 runs", rc == 0, out[-300:] if rc else "")
    fr5 = tparse(out)
    worst, _ = treplay(fr5, 0.0, 0.6, "counterflow")
    ok("T5: replay with declared eps matches every frame", worst <= 1e-9, f"worst {worst:.3e}")
    f5 = fr5[-1]
    qh, qc = f5["pipes"]["PH"], f5["pipes"]["PC"]
    ch = RHO_T * CP_T * abs(qh)
    ok("T5: declared effectiveness books Q = 0.6 Cmin dT",
       near(ch * (360.0 - f5["nodes"]["Hout"]["T"]), 0.6 * min(
           ch, RHO_T * CP_T * abs(qc)) * 60.0, 1e-6))

    # ---------------- T6 zero ua byte-identical twin ----------------
    out6 = run(TRANSIENT, tdict(hx=True, ua="0", end=600.0), "t6")[1]
    twin6 = run(TRANSIENT, tdict(hx=None, end=600.0), "t6_twin")[1]
    ok("T6: zero ua is byte-identical to the independent two-stream J4 twin",
       out6 == twin6)
    f6 = tparse(out6)[-1]
    ok("T6: zero ua leaves the hot stream its own inlet (approaches 360 K)",
       abs(f6["nodes"]["Hout"]["T"] - 360.0) < 1e-3 and
       abs(f6["nodes"]["Cout"]["T"] - 300.0) < 1e-3,
       f"{f6['nodes']['Hout']['T']} / {f6['nodes']['Cout']['T']}")

    # ---------------- T7 reversal ----------------
    rc, out = run(TRANSIENT, tdict(hx=True, reverse=True), "t7")
    ok("T7 reversed declaration runs", rc == 0, out[-300:] if rc else "")
    fr7 = tparse(out)
    ok("T7: committed rates are the negative of the forward run",
       all(near(fr7[k]["pipes"]["PH"], -fr[k]["pipes"]["PH"], 1e-10)
           for k in (100, 500, 1000, 1200)))
    ok("T7: reversed pipes give the same temperatures (exchanger follows flow)",
       max(abs(fr7[k]["nodes"]["Hout"]["T"] - fr[k]["nodes"]["Hout"]["T"])
           for k in (100, 500, 1000, 1200)) < 1e-6)
    worst, _ = treplay(fr7, 1e5, None, "counterflow")
    ok("T7: reversed run also replays", worst <= 1e-9, f"worst {worst:.3e}")

    # ---------------- T8 zero flow ----------------
    t8 = tdict(hx=True, zero_flow=True, end=40.0)
    rc, out = run(TRANSIENT, t8, "t8")
    ok("T8 zero-flow case runs", rc == 0, out[-300:] if rc else "")
    twin8 = run(TRANSIENT, tdict(hx=None, zero_flow=True, end=40.0), "t8_twin")[1]
    ok("T8: zero flow with a dead exchanger is byte-identical to the twin",
       out == twin8)
    f8 = tparse(out)[-1]
    ok("T8: zero flow leaves every temperature at its initial value",
       abs(f8["nodes"]["Hout"]["T"] - 330.0) < 1e-12
       and abs(f8["nodes"]["Cout"]["T"] - 330.0) < 1e-12
       and abs(f8["pipes"]["PH"]) == 0.0 and abs(f8["pipes"]["PC"]) == 0.0,
       f"{f8['nodes']['Hout']['T']} / {f8['nodes']['Cout']['T']}")

    # ---------------- transient refusals ----------------
    tref = [
        ("no energy block", tdict(hx=True, energy=False), "needs energy{}"),
        ("unknown hotPipe", tdict(hx=True, hot="NOPE"), "not declared in pipes"),
        ("unknown coldPipe", tdict(hx=True, cold="NOPE"), "not declared in pipes"),
        ("same pipe", tdict(hx=True, hot="PH", cold="PH"), "same pipe"),
        ("unknown key", tdict(hx=True, extra_block="foo 1;"), "unknown key"),
        ("both ua and effectiveness",
         tdict(hx=True).replace("ua 1.0e5;", "ua 1.0e5; effectiveness 0.5;"), "exactly one"),
        ("negative ua", tdict(hx=True, ua="-5"), "non-negative"),
        ("effectiveness > 1", tdict(hx=True, eff="1.2"), "in [0, 1]"),
        ("bad arrangement", tdict(hx=True, arr="cross"), "counterflow or parallel"),
        ("missing arrangement", tdict(hx=True).replace(" arrangement counterflow;", ""), "needs arrangement"),
    ]
    for i, (name, txt, want) in enumerate(tref):
        rc, out = run(TRANSIENT, txt, f"tref{i}")
        msg = out.strip().splitlines()[-1] if out.strip() else ""
        ok(f"transient refusal: {name}", rc != 0 and want in out, msg[-160:])

    print(f"\n{CHECKS - len(FAILS)}/{CHECKS} checks passed")
    if FAILS:
        print("FAILURES:")
        for f in FAILS:
            print("  -", f)
        sys.exit(1)


if __name__ == "__main__":
    main()
