#!/usr/bin/env python3
"""5.504: independent verification of the advanced ESP arms.

Three opt-in layers ride on the 5.279 BEP-anchored curve:

  gas separator   GVF_p = (1 - eps) GVF / (1 - eps GVF),
                  rho_mix = rho_L (1 - GVF_p) + rho_G GVF_p
  viscosity       ANSI/HI 9.6.7-2010 (metric)
                  B = 16.5 nu^0.5 H_bep^0.0625 / (Q_bep_m3h^0.375 N^0.25)
                  C_Q = 2.71^(-0.165 (log10 B)^3.15)
                  C_H = 1 - (1 - C_Q) x^0.75,   x = q / (r Q_bep)
                  C_eta = B^(-0.0547 B^0.69)   for 1 < B <= 40
                  B <= 1 -> all factors exactly 1; B > 40 refused
                  Q_v = C_Q q, H_v = C_H H_w, eta_v = C_eta eta_bep
  thermal         P_in = P_shaft / eta_m
                  I = P_in / (sqrt(3) U pf),  R20 = r_per_km L / 1000
                  P0 = 3 I^2 R20
                  P_cu = P0 (1 + alpha (T_w - 293.15)) / (1 - P0 alpha Rth_c)
                  T_c = T_w + Rth_c P_cu
                  T_m = T_w + Rth_m (P_in - P_shaft)
                  alpha = 0.00393 1/K

The checker re-derives every printed key from the case declarations alone,
pins the baseline (no new line, bit-identical 5.279 numbers), checks the BEP
identity C_H = C_Q and the B <= 1 identity, checks both thermal dispositions
and the viscous re-pricing of espDesign, and refuses each malformed
declaration loudly.

usage: check_esp_advanced.py <pointElementsExe> <case>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

POINT_EXE, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
G = 9.80665
ALPHA = 0.00393
TREF = 293.15

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def close(a, b, rel=1e-9, atol=1e-12):
    return abs(a - b) <= rel * max(abs(a), abs(b)) + atol


def block_body(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit("case: unbalanced block")


def top_names(src):
    names = []
    depth = 0
    for m in re.finditer(r"[{}]|([A-Za-z_][A-Za-z0-9_]*)\s*\{", src):
        tok = m.group(0)
        if tok == "{":
            depth += 1
        elif tok == "}":
            depth -= 1
        else:
            if depth == 0:
                names.append(m.group(1))
            depth += 1
    return names


def scalar(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", src)
    if m:
        return float(m.group(1))
    if default is None:
        raise SystemExit(f"case has no scalar '{key}'")
    return default


raw = re.sub(r"//[^\n]*", "", open(CASE).read())
esp_block = block_body(raw, "espPumps")
arms = {}
for name in top_names(esp_block):
    body = block_body(esp_block, name)
    a = {
        "n0": scalar(body, "ratedSpeed"),
        "n": scalar(body, "operatingSpeed"),
        "qb": scalar(body, "bepFlow"),
        "hb": scalar(body, "bepHead"),
        "hso": scalar(body, "shutoffHead"),
        "eta": scalar(body, "bepEfficiency"),
        "q": scalar(body, "operatingFlow"),
        "gvf": scalar(body, "gvf", 0.0),
        "rhoL": scalar(body, "rhoL"),
        "rhoG": scalar(body, "rhoG", 0.0),
        "eps": scalar(body, "gasSeparatorEfficiency", 0.0),
        "nu": scalar(body, "viscosityCSt", 0.0),
        "motorPower": scalar(body, "motorPower", 0.0),
    }
    tkeys = ["motorEfficiency", "motorVoltage", "powerFactor",
             "cableLength", "cableResistancePerKm",
             "cableThermalResistance", "cableTemperatureLimit",
             "motorThermalResistance", "motorTemperatureLimit",
             "wellTemperature"]
    a["thermal"] = any(re.search(r"\b" + k + r"\b", body) for k in tkeys)
    if a["thermal"]:
        for k in tkeys:
            a[k] = scalar(body, k)
    arms[name] = a


def ref_arm(a):
    r = a["n"] / a["n0"]
    x = a["q"] / r / a["qb"]
    hw = r * r * (a["hso"] - (a["hso"] - a["hb"]) * x * x)
    if a["eps"] > 0.0:
        gvfp = ((1.0 - a["eps"]) * a["gvf"]
                / (1.0 - a["eps"] * a["gvf"]))
    else:
        gvfp = a["gvf"]
    rhom = a["rhoL"] * (1.0 - gvfp) + a["rhoG"] * gvfp
    dp = rhom * G * hw
    ph = dp * a["q"]
    ps = ph / a["eta"]
    qb = r * a["qb"]
    hb = r * r * a["hb"]
    pbr = rhom * G * a["qb"] * a["hb"] / a["eta"]
    pb = r * r * r * pbr
    out = dict(r=r, hw=hw, gvfp=gvfp, rg=a["eps"] * a["gvf"], rhom=rhom,
               dp=dp, ph=ph, ps=ps, qb=qb, hb=hb, pbr=pbr, pb=pb,
               eta=a["eta"],
               B=0.0, cq=1.0, ch=1.0, ce=1.0, hv=hw, qv=a["q"],
               ev=a["eta"], dpv=dp, phv=ph, psv=ps)
    if a["nu"] > 0.0:
        b = (16.5 * math.sqrt(a["nu"]) * a["hb"] ** 0.0625
             / ((a["qb"] * 3600.0) ** 0.375 * a["n0"] ** 0.25))
        out["B"] = b
        if b > 1.0:
            cq = 2.71 ** (-0.165 * (math.log10(b)) ** 3.15)
            ch = 1.0 - (1.0 - cq) * x ** 0.75
            ce = b ** (-0.0547 * b ** 0.69)
            out.update(cq=cq, ch=ch, ce=ce)
        out["hv"] = out["ch"] * hw
        out["qv"] = out["cq"] * a["q"]
        out["ev"] = out["ce"] * a["eta"]
        out["dpv"] = rhom * G * out["hv"]
        out["phv"] = out["dpv"] * out["qv"]
        out["psv"] = out["phv"] / out["ev"]
    if a["thermal"]:
        pshaft = out["psv"]
        pin = pshaft / a["motorEfficiency"]
        cur = pin / (math.sqrt(3.0) * a["motorVoltage"] * a["powerFactor"])
        r20 = a["cableResistancePerKm"] * a["cableLength"] / 1000.0
        p0 = 3.0 * cur * cur * r20
        denom = 1.0 - p0 * ALPHA * a["cableThermalResistance"]
        pcu = (p0 * (1.0 + ALPHA * (a["wellTemperature"] - TREF))
               / denom)
        tc = a["wellTemperature"] + a["cableThermalResistance"] * pcu
        pml = pin - pshaft
        tm = a["wellTemperature"] + a["motorThermalResistance"] * pml
        out.update(pin=pin, cur=cur, p0=p0, pcu=pcu, tc=tc, pml=pml, tm=tm,
                   flag="OK" if (tc <= a["cableTemperatureLimit"]
                                 and tm <= a["motorTemperatureLimit"])
                   else "OVER")
    return out


def parse_kv(line, prefix):
    tok = line.replace("[chflow]", "").split()
    if not tok or tok[0] != prefix:
        return None
    d = {"name": tok[1]}
    i = 2
    while i < len(tok):
        if tok[i] in ("OK", "OVER"):
            d["flag"] = tok[i]
            i += 1
            continue
        if i + 1 < len(tok):
            try:
                d[tok[i]] = float(tok[i + 1])
            except ValueError:
                d[tok[i]] = tok[i + 1]
            i += 2
        else:
            d["flag"] = tok[i]
            i += 1
    return d


proc = subprocess.run([POINT_EXE, CASE], capture_output=True, text=True)
check("case ran", proc.returncode == 0, proc.stderr[-200:] if proc.returncode else "")
if proc.returncode != 0:
    raise SystemExit(1)

rows = {"esp": {}, "espSep": {}, "espVisc": {}, "espThermal": {},
        "espDesign": {}}
for line in proc.stdout.splitlines():
    for prefix in rows:
        r = parse_kv(line, prefix)
        if r:
            rows[prefix][r["name"]] = r

check("one esp row per arm", len(rows["esp"]) == len(arms))
check("espSep only on declared separators",
      set(rows["espSep"]) == {n for n, a in arms.items() if a["eps"] > 0.0},
      str(sorted(rows["espSep"])))
check("espVisc only on declared viscosity",
      set(rows["espVisc"]) == {n for n, a in arms.items() if a["nu"] > 0.0},
      str(sorted(rows["espVisc"])))
check("espThermal only on complete thermal blocks",
      set(rows["espThermal"]) == {n for n, a in arms.items() if a["thermal"]},
      str(sorted(rows["espThermal"])))
check("espDesign only on rated motors",
      set(rows["espDesign"]) == {n for n, a in arms.items()
                                 if a["motorPower"] > 0.0})

for name, a in arms.items():
    e = ref_arm(a)
    g = rows["esp"].get(name)
    check(f"{name} esp printed", g is not None)
    if not g:
        continue
    pairs = [("r", e["r"]), ("h", e["hw"]), ("rhom", e["rhom"]),
             ("dp", e["dp"]), ("ph", e["ph"]), ("ps", e["ps"]),
             ("qb", e["qb"]), ("hb", e["hb"]), ("pb", e["pb"]),
             ("pbr", e["pbr"])]
    for k, v in pairs:
        check(f"{name} esp.{k}", k in g and close(g[k], v),
              f"got {g.get(k)} want {v}")

    if a["eps"] > 0.0:
        s = rows["espSep"].get(name)
        check(f"{name} espSep printed", s is not None)
        if s:
            for k, v in [("eps", a["eps"]), ("gvf", a["gvf"]),
                         ("gvfp", e["gvfp"]), ("rg", e["rg"]),
                         ("rhom", e["rhom"]), ("dp", e["dp"])]:
                check(f"{name} espSep.{k}", k in s and close(s[k], v))
            check(f"{name} separator lowers GVF",
                  e["gvfp"] < a["gvf"] if a["gvf"] > 0 else e["gvfp"] == 0)
            base_rhom = a["rhoL"] * (1 - a["gvf"]) + a["rhoG"] * a["gvf"]
            check(f"{name} separator shifts mixture density toward liquid",
                  e["rhom"] > base_rhom if a["rhoG"] < a["rhoL"]
                  else e["rhom"] < base_rhom)

    if a["nu"] > 0.0:
        v = rows["espVisc"].get(name)
        check(f"{name} espVisc printed", v is not None)
        if v:
            for k, val in [("nu", a["nu"]), ("b", e["B"]), ("cq", e["cq"]),
                           ("ch", e["ch"]), ("ce", e["ce"]),
                           ("hw", e["hw"]), ("hv", e["hv"]),
                           ("qw", a["q"]), ("qv", e["qv"]),
                           ("ew", a["eta"]), ("ev", e["ev"]),
                           ("dpv", e["dpv"]), ("phv", e["phv"]),
                           ("psv", e["psv"])]:
                check(f"{name} espVisc.{k}", k in v and close(v[k], val),
                      f"got {v.get(k)} want {val}")
            if e["B"] > 1.0:
                check(f"{name} viscous factors below one",
                      0 < e["cq"] < 1 and 0 < e["ch"] < 1 and 0 < e["ce"] < 1)
                check(f"{name} viscous head/flow/efficiency drop",
                      e["hv"] < e["hw"] and e["qv"] < a["q"]
                      and e["ev"] < e["eta"])
                check(f"{name} viscous shaft power rises", e["psv"] > e["ps"])
            else:
                check(f"{name} B <= 1 leaves factors exactly one",
                      e["cq"] == 1.0 and e["ch"] == 1.0 and e["ce"] == 1.0
                      and e["psv"] == e["ps"])

    if a["thermal"]:
        t = rows["espThermal"].get(name)
        check(f"{name} espThermal printed", t is not None)
        if t:
            for k, val in [("pin", e["pin"]), ("il", e["cur"]),
                           ("pcu", e["pcu"]), ("tc", e["tc"]),
                           ("pml", e["pml"]), ("tm", e["tm"])]:
                check(f"{name} espThermal.{k}", k in t and close(t[k], val),
                      f"got {t.get(k)} want {val}")
            check(f"{name} thermal limits printed",
                  close(t.get("tcl", -1), a["cableTemperatureLimit"])
                  and close(t.get("tml", -1), a["motorTemperatureLimit"]))
            check(f"{name} thermal flag", t.get("flag") == e["flag"],
                  f"got {t.get('flag')} want {e['flag']}")
            check(f"{name} cable temperature = Tw + Rth pcu",
                  close(e["tc"], a["wellTemperature"]
                        + a["cableThermalResistance"] * e["pcu"]))
            check(f"{name} pcu exceeds cold resistance P0",
                  e["pcu"] > e["p0"] if e["p0"] > 0 else e["pcu"] == 0)

    mp = a["motorPower"]
    if mp > 0.0:
        d = rows["espDesign"].get(name)
        check(f"{name} espDesign printed", d is not None)
        if d:
            check(f"{name} design power is viscous when viscosity active",
                  close(d["ps"], e["psv"]))
            check(f"{name} design flow is viscous when viscosity active",
                  close(d["q"], e["qv"]))
            check(f"{name} design power ratio",
                  close(d["powerRatio"], e["psv"] / mp))
            check(f"{name} design flow ratio",
                  close(d["flowRatio"], e["qv"] / e["qb"]))
            check(f"{name} design flag",
                  d.get("flag") == ("OVER" if e["psv"] > mp else "OK"))

# ---- targeted arm invariants ----
e_base, e_sep0 = ref_arm(arms["EA_BASE"]), ref_arm(arms["EA_SEP0"])
check("EA_SEP0 has no espSep line", "EA_SEP0" not in rows["espSep"])
check("EA_SEP0 eps=0 equals EA_BASE bitwise",
      all(rows["esp"]["EA_SEP0"][k] == rows["esp"]["EA_BASE"][k]
          for k in ("r", "h", "rhom", "dp", "ph", "ps")))
check("EA_SEP raises rhom vs EA_BASE (lighter gas removed)",
      rows["esp"]["EA_SEP"]["rhom"] > rows["esp"]["EA_BASE"]["rhom"])

v = ref_arm(arms["EA_VISC"])
vb = ref_arm(arms["EA_VISC_BEP"])
vl = ref_arm(arms["EA_VISC_LOW"])
check("EA_VISC B in (1,40)", 1.0 < v["B"] < 40.0, str(v["B"]))
check("EA_VISC_BEP C_H == C_Q", close(vb["ch"], vb["cq"], 1e-12),
      f"{vb['ch']} vs {vb['cq']}")
check("EA_VISC_LOW B <= 1", vl["B"] <= 1.0, str(vl["B"]))
check("EA_VISC_LOW viscous equals base",
      rows["espVisc"]["EA_VISC_LOW"]["psv"] == rows["esp"]["EA_VISC_LOW"]["ps"])

t = ref_arm(arms["EA_THERM"])
to = ref_arm(arms["EA_THERM_OVER"])
check("EA_THERM thermal OK", t["flag"] == "OK")
check("EA_THERM_OVER thermal OVER", to["flag"] == "OVER")
check("EA_THERM_OVER both limits exceeded",
      to["tc"] > arms["EA_THERM_OVER"]["cableTemperatureLimit"]
      and to["tm"] > arms["EA_THERM_OVER"]["motorTemperatureLimit"])

ea = ref_arm(arms["EA_ALL"])
check("EA_ALL combines all three layers",
      "EA_ALL" in rows["espSep"] and "EA_ALL" in rows["espVisc"]
      and "EA_ALL" in rows["espThermal"])
check("EA_ALL design uses viscous shaft power",
      close(rows["espDesign"]["EA_ALL"]["ps"], ea["psv"])
      and rows["espDesign"]["EA_ALL"]["flag"] == "OVER")
check("EA_ALL thermal input follows viscous shaft power",
      close(ea["pin"], ea["psv"] / arms["EA_ALL"]["motorEfficiency"]))

# ---- refusals ----
PARTS = """ratedSpeed 3000; operatingSpeed 2400;
bepFlow 0.004; bepHead 1200; shutoffHead 1800;
bepEfficiency 0.6; operatingFlow 0.003;
gvf 0.25; rhoL 900; rhoG 40;
"""
THERM = """motorEfficiency 0.9; motorVoltage 3000; powerFactor 0.85;
cableLength 2000; cableResistancePerKm 0.5;
cableThermalResistance 0.02; cableTemperatureLimit 400;
motorThermalResistance 0.0005; motorTemperatureLimit 400;
wellTemperature 350;
"""


def refuse(name, needle, extra):
    text = "espPumps { R { " + PARTS + extra + " } }\n"
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "case.dict")
        with open(p, "w") as fh:
            fh.write(text)
        r = subprocess.run([POINT_EXE, p], capture_output=True, text=True)
        out = r.stdout + r.stderr
        check(name, r.returncode != 0 and needle in out,
              out.strip().splitlines()[-1] if r.returncode else "RAN OK")


refuse("reject separator efficiency > 1", "in [0,1]",
       "gasSeparatorEfficiency 1.2;")
refuse("reject negative separator efficiency", "in [0,1]",
       "gasSeparatorEfficiency -0.1;")
refuse("reject negative viscosity", "non-negative",
       "viscosityCSt -5;")
refuse("reject B above 40", "exceeds 40",
       "viscosityCSt 1e7;")
refuse("reject partial thermal block", "missing required key",
       "motorVoltage 3000;")
refuse("reject motor efficiency > 1", "in (0,1]",
       THERM + "motorEfficiency 1.2;")
refuse("reject zero power factor", "in (0,1]",
       THERM + "powerFactor 0;")
refuse("reject negative cable length", "non-negative",
       THERM + "cableLength -5;")
refuse("reject cable limit at/below well", "above the well temperature",
       THERM + "cableTemperatureLimit 350;")
refuse("reject motor limit at/below well", "above the well temperature",
       THERM + "motorTemperatureLimit 300;")
refuse("reject non-positive voltage", "positive",
       THERM + "motorVoltage 0;")
refuse("reject non-positive well temperature", "positive",
       THERM + "wellTemperature 0;")
refuse("reject cable thermal runaway", "thermal runaway",
       THERM + "cableResistancePerKm 1e9;")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    print("FAILED:", fails)
    raise SystemExit(1)
print("all checks passed")
