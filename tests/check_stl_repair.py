#!/usr/bin/env python3
"""5.591 (STLREPAIR): ASCII STL geometry repair (P1-14 CAD repair).

Independent pure-stdlib implementation of the weld -> drop degenerate -> drop
duplicate -> consistent/orient pipeline. Verifies the app's counts, area,
volume and bbox against independently repaired meshes, verifies output STL
geometry/idempotence, and pins loud refusals.
"""
import math
import os
from collections import deque
import re
import shutil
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


def close(a, b, rel=1e-6, abs_=1e-7):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vlen(a):
    return math.sqrt(a[0] ** 2 + a[1] ** 2 + a[2] ** 2)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def tri_area(t):
    return 0.5 * vlen(cross(vsub(t[1], t[0]), vsub(t[2], t[0])))


def tri_vol(t):
    return dot(t[0], cross(t[1], t[2])) / 6.0


def write_stl(path, tris, name="case"):
    out = [f"solid {name}"]
    for t in tris:
        n = cross(vsub(t[1], t[0]), vsub(t[2], t[0]))
        l = vlen(n) or 1.0
        out.append(f" facet normal {n[0]/l} {n[1]/l} {n[2]/l}")
        out.append("  outer loop")
        for p in t:
            out.append(f"   vertex {p[0]!r} {p[1]!r} {p[2]!r}")
        out.append("  endloop")
        out.append(" endfacet")
    out.append(f"endsolid {name}")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def read_stl(path):
    with open(path) as f:
        text = f.read()
    assert "\x00" not in text
    toks = text.split()
    assert toks[0] == "solid"
    tris = []
    cur = []
    i = 2  # skip solid name
    in_facet = False
    while i < len(toks):
        tok = toks[i]
        if tok in ("solid", "endsolid"):
            break
        if tok == "facet":
            assert toks[i + 1] == "normal"
            in_facet = True
            cur = []
            i += 5
        elif tok == "outer":
            assert toks[i + 1] == "loop"
            i += 2
        elif tok == "vertex":
            cur.append((float(toks[i + 1]), float(toks[i + 2]), float(toks[i + 3])))
            i += 4
        elif tok == "endloop":
            i += 1
        elif tok == "endfacet":
            assert len(cur) == 3
            tris.append(tuple(cur))
            i += 1
        else:
            raise AssertionError("unexpected token " + tok)
    return tris


def repair(tris, tol):
    """Independent reference implementation of the deterministic pipeline."""
    buckets = {}
    verts = []
    tol2 = tol * tol

    def weld(p):
        k = (math.floor(p[0] / tol), math.floor(p[1] / tol), math.floor(p[2] / tol))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for vid in buckets.get((k[0] + dx, k[1] + dy, k[2] + dz), []):
                        q = verts[vid]
                        if dot(vsub(q, p), vsub(q, p)) <= tol2:
                            return vid
        vid = len(verts)
        verts.append(p)
        buckets.setdefault(k, []).append(vid)
        return vid

    work = []
    drop_deg = 0
    for t in tris:
        ids = [weld(t[0]), weld(t[1]), weld(t[2])]
        if len(set(ids)) < 3:
            drop_deg += 1
            continue
        tt = tuple(verts[i] for i in ids)
        lm = max(vlen(vsub(tt[1], tt[0])), vlen(vsub(tt[2], tt[0])), vlen(vsub(tt[2], tt[1])))
        if tri_area(tt) <= 1e-14 * max(1.0, lm * lm):
            drop_deg += 1
            continue
        work.append((list(ids), tt))

    seen = set()
    uniq = []
    drop_dup = 0
    for ids, tt in work:
        key = tuple(sorted(ids))
        if key in seen:
            drop_dup += 1
            continue
        seen.add(key)
        uniq.append((ids, tt))

    n = len(uniq)
    edges = {}
    for i, (ids, _) in enumerate(uniq):
        for e in range(3):
            p, q = ids[e], ids[(e + 1) % 3]
            edges.setdefault((min(p, q), max(p, q)), []).append((i, p, q))
    nonman = sum(1 for v in edges.values() if len(v) > 2)
    open_e = sum(1 for v in edges.values() if len(v) == 1)

    flip = [False] * n
    visited = [False] * n
    comps = 0
    for seed in range(n):
        if visited[seed]:
            continue
        comps += 1
        comp = []
        stack = deque([seed])
        visited[seed] = True
        while stack:
            cur = stack.popleft()
            comp.append(cur)
            ids = uniq[cur][0]
            for e in range(3):
                p, q = ids[e], ids[(e + 1) % 3]
                for tri, frm, to in edges[(min(p, q), max(p, q))]:
                    if tri == cur:
                        continue
                    cur_dir = (p < q) != flip[cur]
                    nb_fwd = frm < to
                    nb_flip = (nb_fwd == cur_dir)
                    if not visited[tri]:
                        flip[tri] = nb_flip
                        visited[tri] = True
                        stack.append(tri)
        closed = all(len(edges[(min(uniq[ti][0][e], uniq[ti][0][(e + 1) % 3]),
                               max(uniq[ti][0][e], uniq[ti][0][(e + 1) % 3]))]) == 2
                     for ti in comp for e in range(3))
        if closed:
            vol = 0.0
            for ti in comp:
                tt = list(uniq[ti][1])
                if flip[ti]:
                    tt[1], tt[2] = tt[2], tt[1]
                vol += tri_vol(tt)
            if vol < 0:
                for ti in comp:
                    flip[ti] = not flip[ti]

    out = []
    flips = 0
    area = 0.0
    vol = 0.0
    pts = []
    used = set()
    for i in range(n):
        ids, tt = uniq[i]
        t = list(tt)
        if flip[i]:
            t[1], t[2] = t[2], t[1]
            flips += 1
        out.append(tuple(t))
        area += tri_area(t)
        vol += tri_vol(t)
        pts.extend(t)
        used.update(ids)
    bmin = tuple(min(p[k] for p in pts) for k in range(3)) if pts else (0, 0, 0)
    bmax = tuple(max(p[k] for p in pts) for k in range(3)) if pts else (0, 0, 0)
    closed = (n > 0 and open_e == 0 and nonman == 0)
    return dict(trianglesIn=len(tris), verticesRaw=3 * len(tris),
                verticesWelded=len(verts), droppedDegenerate=drop_deg,
                droppedDuplicate=drop_dup, components=comps, openEdges=open_e,
                nonManifoldEdges=nonman, orientationFlips=flips,
                trianglesOut=n, verticesUsed=len(used), edges=len(edges),
                area=area, volume=vol, bboxMin=bmin, bboxMax=bmax,
                closed=closed, watertight=closed)


P1 = re.compile(
    r"stlRepair: input .* trianglesIn (\d+) verticesRaw (\d+) verticesWelded (\d+)"
    r" droppedDegenerate (\d+) droppedDuplicate (\d+) components (\d+)"
    r" openEdges (\d+) nonManifoldEdges (\d+) orientationFlips (\d+)")
P2 = re.compile(
    r"stlRepair: geometry trianglesOut (\d+) verticesUsed (\d+) edges (\d+)"
    r" area (" + NUM + r") volume (" + NUM + r") bboxMin \((" + NUM + r") (" + NUM +
    r") (" + NUM + r")\) bboxMax \((" + NUM + r") (" + NUM + r") (" + NUM + r")\)")
P3 = re.compile(r"stlRepair: result closed (\d) watertight (\d)")


def parse_log(out):
    m1 = P1.search(out)
    m2 = P2.search(out)
    m3 = P3.search(out)
    assert m1 and m2 and m3, out
    g = {}
    names1 = ["trianglesIn", "verticesRaw", "verticesWelded", "droppedDegenerate",
              "droppedDuplicate", "components", "openEdges", "nonManifoldEdges",
              "orientationFlips"]
    for k, v in zip(names1, m1.groups()):
        g[k] = int(v)
    g["trianglesOut"], g["verticesUsed"], g["edges"] = map(int, m2.groups()[:3])
    g["area"], g["volume"] = float(m2.group(4)), float(m2.group(5))
    g["bboxMin"] = tuple(float(m2.group(i)) for i in (6, 7, 8))
    g["bboxMax"] = tuple(float(m2.group(i)) for i in (9, 10, 11))
    g["closed"] = m3.group(1) == "1"
    g["watertight"] = m3.group(2) == "1"
    return g


def run(exe, deck, cwd):
    return subprocess.run([exe, deck], cwd=cwd, capture_output=True, text=True)


def compare(got, exp, label):
    for k in ("trianglesIn", "verticesRaw", "verticesWelded", "droppedDegenerate",
              "droppedDuplicate", "components", "openEdges", "nonManifoldEdges",
              "orientationFlips", "trianglesOut", "verticesUsed", "edges"):
        check(got[k] == exp[k], f"{label}: {k} got {got[k]} exp {exp[k]}")
    check(close(got["area"], exp["area"], 1e-9), f"{label}: area {got['area']} vs {exp['area']}")
    check(close(got["volume"], exp["volume"], 1e-9), f"{label}: volume {got['volume']} vs {exp['volume']}")
    for k in range(3):
        check(close(got["bboxMin"][k], exp["bboxMin"][k], 1e-9, 1e-9), f"{label}: bmin {k}")
        check(close(got["bboxMax"][k], exp["bboxMax"][k], 1e-9, 1e-9), f"{label}: bmax {k}")
    check(got["closed"] == exp["closed"], f"{label}: closed")
    check(got["watertight"] == exp["watertight"], f"{label}: watertight")


def cube(cx=0.0, cy=0.0, cz=0.0, s=1.0, inward=False, drop=()):
    V = [(cx + s * x, cy + s * y, cz + s * z)
         for x, y, z in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                         (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]]
    F = [(0, 3, 2), (0, 2, 1), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
         (3, 7, 6), (3, 6, 2), (0, 4, 7), (0, 7, 3), (1, 2, 6), (1, 6, 5)]
    tris = []
    for fi, (a, b, c) in enumerate(F):
        if fi in drop:
            continue
        if inward:
            tris.append((V[a], V[c], V[b]))
        else:
            tris.append((V[a], V[b], V[c]))
    return tris


def verify_output_clean(tris, tol, label):
    exp = repair(tris, tol)
    check(len(tris) == exp["trianglesOut"], f"{label}: output tri count")
    edges = {}
    for i, t in enumerate(tris):
        if min(tri_area(t), 1e9) <= 1e-13:
            check(False, f"{label}: degenerate facet in output")
        # weld ids via exact coordinates
        for e in range(3):
            p, q = t[e], t[(e + 1) % 3]
            a, b = min(p, q), max(p, q)
            edges.setdefault((a, b), []).append((p, q))
    for (a, b), lst in edges.items():
        if len(lst) == 2:
            check(lst[0][0] != lst[1][0], f"{label}: inconsistent edge orientation")
    return exp


def main():
    exe = os.path.abspath(sys.argv[1])
    case_dict = os.path.abspath(sys.argv[2])
    case_dir = os.path.dirname(case_dict)
    tmp = tempfile.mkdtemp(prefix="stlrepair_")
    try:
        # 1) delivered base case in a writable copy
        d = os.path.join(tmp, "base")
        os.makedirs(d)
        shutil.copy(os.path.join(case_dir, "input.stl"), d)
        shutil.copy(case_dict, d)
        r = run(exe, "case.dict", d)
        check(r.returncode == 0, f"base run failed: {r.stderr}")
        txt = r.stdout + r.stderr
        got = parse_log(txt)
        raw = read_stl(os.path.join(case_dir, "input.stl"))
        exp = repair(raw, 1e-6)
        compare(got, exp, "base")
        check(got["trianglesIn"] == 14, "base trianglesIn=14")
        check(got["droppedDuplicate"] == 1, "base duplicate=1")
        check(got["droppedDegenerate"] == 1, "base degenerate=1")
        check(got["trianglesOut"] == 12 and got["verticesUsed"] == 8, "base repaired cube")
        check(got["components"] == 1 and got["edges"] == 18, "base topology")
        check(got["openEdges"] == 0 and got["nonManifoldEdges"] == 0, "base manifold")
        check(close(got["area"], 6.0, 1e-10) and close(got["volume"], 1.0, 1e-10), "base area/volume")
        check(abs(got["orientationFlips"] - 2) <= 4, "base flips repaired")
        outfile = os.path.join(d, "repaired.stl")
        check(os.path.exists(outfile), "base output written")
        out_tris = read_stl(outfile)
        check(len(out_tris) == 12, "base output has 12 facets")
        check(close(sum(tri_area(t) for t in out_tris), 6.0, 1e-9), "output area 6")
        check(close(sum(tri_vol(t) for t in out_tris), 1.0, 1e-9), "output volume 1")
        verify_output_clean(out_tris, 1e-6, "base-out")
        # idempotence: repair the repaired file
        d2 = os.path.join(d, "again")
        os.makedirs(d2)
        shutil.copy(outfile, os.path.join(d2, "in.stl"))
        with open(os.path.join(d2, "case.dict"), "w") as f:
            f.write('stlRepair { input "in.stl"; tolerance 1e-6; }\n')
        r2 = run(exe, "case.dict", d2)
        check(r2.returncode == 0, "idempotent run")
        g2 = parse_log(r2.stdout + r2.stderr)
        check(g2["trianglesIn"] == 12 and g2["trianglesOut"] == 12, "idempotent tri count")
        check(g2["droppedDegenerate"] == 0 and g2["droppedDuplicate"] == 0, "idempotent drops 0")
        check(g2["orientationFlips"] == 0, "idempotent flips 0")
        check(g2["closed"] and g2["watertight"], "idempotent closed")
        check(close(g2["area"], 6.0) and close(g2["volume"], 1.0), "idempotent area/vol")

        def arm(name, tris, tol=1e-6, extra="", expect_ok=True, check_out=True):
            a = os.path.join(tmp, name)
            os.makedirs(a, exist_ok=True)
            write_stl(os.path.join(a, "in.stl"), tris, name)
            with open(os.path.join(a, "case.dict"), "w") as f:
                f.write(f'stlRepair {{ input "in.stl"; tolerance {tol}; {extra} }}\n')
            rr = run(exe, "case.dict", a)
            check((rr.returncode == 0) == expect_ok, f"{name}: rc {rr.returncode} {rr.stderr[:200]}")
            if rr.returncode != 0:
                return None, a
            gg = parse_log(rr.stdout + rr.stderr)
            ee = repair(tris, tol)
            compare(gg, ee, name)
            if check_out:
                verify_output_clean(read_stl(os.path.join(a, "out.stl")), tol, name)
            return gg, a

        # 2) clean cube, inward cube, open box, two cubes
        g, _ = arm("clean", cube(), extra='output "out.stl";')
        check(g["droppedDegenerate"] == 0 and g["droppedDuplicate"] == 0, "clean drops 0")
        check(g["orientationFlips"] == 0 and g["closed"], "clean already outward/closed")
        check(close(g["area"], 6.0) and close(g["volume"], 1.0), "clean area/vol")

        ginv, _ = arm("inverted", cube(inward=True), extra='output "out.stl";')
        check(close(ginv["volume"], 1.0), "inverted repaired volume +1")
        check(ginv["orientationFlips"] == 12, "inverted all 12 flipped")
        check(ginv["closed"], "inverted closed after repair")

        gopen, _ = arm("open", cube(drop=(0, 1)), extra='output "out.stl";')
        check(gopen["openEdges"] == 4, f"open box 4 open edges, got {gopen['openEdges']}")
        check(not gopen["closed"] and not gopen["watertight"], "open not closed")
        check(gopen["trianglesOut"] == 10, "open 10 facets")
        check(close(gopen["area"], 5.0), "open area 5.0")

        two = cube() + cube(cx=2.0)
        gtwo, _ = arm("two", two, extra='output "out.stl";')
        check(gtwo["components"] == 2, "two components")
        check(close(gtwo["volume"], 2.0) and close(gtwo["area"], 12.0), "two cubes volume/area")
        check(gtwo["closed"], "two cubes closed")

        # 3) jittered vertices welded by tolerance
        jitter = [(0.3e-6, -0.3e-6, 0.2e-6), (-0.2e-6, 0.3e-6, -0.4e-6)]
        tr = []
        for i, t in enumerate(cube()):
            p = jitter[i % 2]
            tr.append(tuple((q[0] + p[0], q[1] + p[1], q[2] + p[2]) for q in t))
        gj, _ = arm("jitter", tr, tol=1e-5, extra='output "out.stl";')
        check(gj["verticesRaw"] == 36, "jitter raw vertices 36")
        check(gj["verticesWelded"] <= 12, f"jitter welded by tolerance got {gj['verticesWelded']}")
        check(close(gj["area"], 6.0, 1e-5) and close(gj["volume"], 1.0, 1e-5), "jitter area/vol")
        check(gj["trianglesOut"] == 12, "jitter 12 facets")
        # with tiny tolerance the jittered surface is cracked (more open edges / components)
        gsmall, _ = arm("jitter_small", tr, tol=1e-9, check_out=False)
        check(gsmall["verticesWelded"] > 8, f"small tolerance cracks vertices got {gsmall['verticesWelded']}")
        check(gsmall["openEdges"] > 0, f"small tol opens edges got {gsmall['openEdges']}")
        check(not gsmall["closed"], "small tol not closed")

        # 4) non-manifold: two tetrahedra sharing one edge
        A, B = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)
        C, D = (0.5, 1.0, 0.0), (0.5, 0.0, 1.0)
        E, F = (0.5, -1.0, 0.0), (0.5, 0.0, -1.0)
        def tet(p, q, r, s, flip=False):
            fs = [(p, q, r), (p, r, s), (p, s, q), (q, s, r)]
            if flip:
                fs = [(x, z, y) for x, y, z in fs]
            return fs
        # orient each tet consistently outward relative to its own interior
        def tet_out(vs):
            p, q, r, s = vs
            fs = [(p, q, r), (p, r, s), (p, s, q), (q, s, r)]
            cen = tuple(sum(v[k] for v in vs) / 4 if False else 0 for k in range(3))
            return fs
        t1 = [(A, B, C), (A, D, B), (A, C, D), (B, D, C)]
        t2 = [(A, B, F), (A, E, B), (A, F, E), (B, E, F)]
        # just feed any orientation; repair ensures consistency, +1 non-manifold edge AB
        gnm, _ = arm("nonmanifold", t1 + t2, check_out=False)
        check(gnm["nonManifoldEdges"] == 1, f"nonmanifold edge count 1 got {gnm['nonManifoldEdges']}")
        check(gnm["components"] == 1, "shared-edge tets one component")
        check(not gnm["closed"], "nonmanifold not closed")

        # 5) large-offset cube: volume unaffected by origin translation
        goff, _ = arm("offset", cube(cx=10.0, cy=-5.0, cz=3.0), check_out=False)
        check(close(goff["volume"], 1.0, 1e-8), "offset cube volume 1")
        check(goff["closed"], "offset closed")

        # 6) loud refusals
        bad_dir = os.path.join(tmp, "bad")
        os.makedirs(bad_dir)
        write_stl(os.path.join(bad_dir, "ok.stl"), cube())
        with open(os.path.join(bad_dir, "binary.stl"), "wb") as f:
            f.write(b"solid x\x00\x01\x02binary")
        with open(os.path.join(bad_dir, "empty.stl"), "w") as f:
            f.write("solid e\nendsolid e\n")
        with open(os.path.join(bad_dir, "unterminated.stl"), "w") as f:
            f.write('solid u\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n')
        with open(os.path.join(bad_dir, "nan.stl"), "w") as f:
            f.write('solid n\nfacet normal 0 0 1\nouter loop\nvertex 0 0 nan\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid n\n')
        with open(os.path.join(bad_dir, "garbage.stl"), "w") as f:
            f.write("solid g\nhello world\nendsolid g\n")
        with open(os.path.join(bad_dir, "inverted.stl"), "w") as f:
            f.write("solid i\nfacet 0 0 1\nendfacet\nendsolid i\n")
        cases = [
            ("missing_input_key", 'stlRepair { tolerance 1e-6; }', "needs input"),
            ("missing_tolerance", 'stlRepair { input "ok.stl"; }', "needs tolerance"),
            ("zero_tol", 'stlRepair { input "ok.stl"; tolerance 0; }', "tolerance"),
            ("neg_tol", 'stlRepair { input "ok.stl"; tolerance -1; }', "tolerance"),
            ("unknown_key", 'stlRepair { input "ok.stl"; tolerance 1e-6; foo 1; }', "unknown key"),
            ("no_block", 'other { a 1; }', "needs an stlRepair"),
            ("missing_file", 'stlRepair { input "nope.stl"; tolerance 1e-6; }', "cannot open"),
            ("binary", 'stlRepair { input "binary.stl"; tolerance 1e-6; }', "binary"),
            ("empty", 'stlRepair { input "empty.stl"; tolerance 1e-6; }', "no facets"),
            ("unterminated", 'stlRepair { input "unterminated.stl"; tolerance 1e-6; }', "unterminated"),
            ("nan", 'stlRepair { input "nan.stl"; tolerance 1e-6; }', "non-finite"),
            ("garbage", 'stlRepair { input "garbage.stl"; tolerance 1e-6; }', "unexpected token"),
            ("bad_normal", 'stlRepair { input "inverted.stl"; tolerance 1e-6; }', "normal"),
        ]
        for name, text, needle in cases:
            dd = os.path.join(bad_dir, name)
            os.makedirs(dd)
            with open(os.path.join(dd, "case.dict"), "w") as f:
                f.write(text + "\n")
            for fn in ("ok.stl", "binary.stl", "empty.stl", "unterminated.stl", "nan.stl", "garbage.stl", "inverted.stl"):
                shutil.copy(os.path.join(bad_dir, fn), dd)
            rr = run(exe, "case.dict", dd)
            check(rr.returncode != 0, f"refusal {name}: expected nonzero rc")
            check(needle in (rr.stdout + rr.stderr), f"refusal {name}: missing '{needle}' in {rr.stderr[:160]}")
            check(not os.path.exists(os.path.join(dd, "repaired.stl")), f"refusal {name}: no output")
        n_reject = len(cases)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    if fails:
        print(f"FAILED {len(fails)}/{ncheck} checks")
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print(f"stlRepair: {ncheck} checks passed, {n_reject} loud refusals")


if __name__ == "__main__":
    main()
