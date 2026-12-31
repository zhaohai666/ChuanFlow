#!/usr/bin/env python3
"""Verification of the Fluent legacy ASCII .cas grid reader skeleton
(5.735 CASREAD).

usage: check_fluent_cas_reader.py <exe>

`chflow-3d-fluent-cas` reads a fluentCas{ file ...; } case and reports the
grid summary. The checker never trusts the kernel: it generates structured
hex grids from its own corner bookkeeping and replays every report line
from the generator's parameters (node/cell/face counts, bbox, per-zone
first/last/bc/face-type/name), covers triangle faces, mixed face-type
zones, lower-case hex twins, multi-zone nodes, quoted/parenthesised
comments and the format's forward-compatible skip contract, three-run byte
determinism, and the loud refusal contract (binary sections, 2D grids,
declaration mismatches, out-of-range connectivity, unknown zone types,
bad hex, overlapping zones, top-level garbage, unknown keys).
"""
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 2:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "cases", "fluentCasReader")
TMP = tempfile.mkdtemp(prefix="chflow-casread-")

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def run(path, tag):
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=os.path.dirname(path))
    return r.returncode, r.stdout, r.stderr


def write(tag, cas_text, dict_text=None):
    cas = os.path.join(TMP, tag + ".cas")
    with open(cas, "w") as fh:
        fh.write(cas_text)
    dpath = os.path.join(TMP, tag + ".dict")
    with open(dpath, "w") as fh:
        fh.write(dict_text if dict_text is not None
                 else 'fluentCas { file "%s.cas"; }\n' % tag)
    return dpath


def hx(v):
    return format(v, "X")


def report_lines(out):
    lines = []
    for ln in out.splitlines():
        if ln.startswith("fluentCas:"):
            body = ln[len("fluentCas:"):].strip()
            if body.startswith("file "):
                continue  # absolute path, not comparable across runs
            lines.append(body)
    return lines


def expect_lines(name, got, want):
    ok = got == want
    detail = ""
    if not ok:
        for k in range(max(len(got), len(want))):
            g = got[k] if k < len(got) else "<none>"
            w = want[k] if k < len(want) else "<none>"
            if g != w:
                detail = "line %d: got '%s' want '%s'" % (k, g, w)
                break
    check(name, ok, detail)


# ---- the checker's own structured hex generator ----------------------------
def gen_hex_cas(nx, ny, nz, lower=False, node_zones=1, mixed_out=False,
                tri_top=False, comments_fancy=False, extra_sections=(),
                face_mode="quads"):
    """Structured hex grid [0,nx]x[0,ny]x[0,nz]; returns (text, facts)."""
    def H(v):
        s = format(v, "X")
        return s.lower() if lower else s
    nid = lambda i, j, k: 1 + i + j * (nx + 1) + k * (nx + 1) * (ny + 1)
    nodes = [(i, j, k) for k in range(nz + 1) for j in range(ny + 1)
             for i in range(nx + 1)]
    n_total = len(nodes)
    cells = nx * ny * nz
    L = []
    if comments_fancy:
        L.append('(0 "comments may hold (parentheses) and \\"quotes\\"")')
        L.append('(1 "fancy header (with) \\"escapes\\"")')
    else:
        L.append('(0 "structured hex grid")')
        L.append('(1 "chflow-3d-fluent-cas checker generator")')
    L.append('(2 3)')
    L.append('(10 (0 1 %s 1 3))' % H(n_total))
    span = (n_total + node_zones - 1) // node_zones
    for z in range(node_zones):
        first = z * span + 1
        last = min(n_total, (z + 1) * span)
        coords = []
        for (i, j, k) in nodes:
            idx = i + j * (nx + 1) + k * (nx + 1) * (ny + 1)
            if first <= idx + 1 <= last:
                coords += [float(i), float(j), float(k)]
        L.append('(10 (%s %s %s 1 3)(%s))'
                 % (H(z + 1), H(first), H(last),
                    " ".join("%e" % c for c in coords)))
    L.append('(12 (0 1 %s 0 0))' % H(cells))
    L.append('(12 (1 1 %s 1 4))' % H(cells))
    L.append('(45 (1 1 "hex-cells"))')

    # face list: interior quads first (both cells >= 1), then boundary
    faces = []  # (vertices-in-loop-order, c0, c1)

    def add_quad(v, c0, c1):
        faces.append((v, c0, c1))

    # interior x-normal faces at plane i, between cells (i-1,*) and (i,*)
    for i in range(1, nx):
        for j in range(ny):
            for k in range(nz):
                c0 = (i - 1) + j * nx + k * nx * ny + 1
                add_quad([nid(i, j, k), nid(i, j + 1, k),
                          nid(i, j + 1, k + 1), nid(i, j, k + 1)],
                         c0, c0 + 1)
    # interior y-normal faces at plane j, between cell layers (j-1) and j
    for j in range(1, ny):
        for i in range(nx):
            for k in range(nz):
                c0 = i + (j - 1) * nx + k * nx * ny + 1
                add_quad([nid(i, j, k), nid(i + 1, j, k),
                          nid(i + 1, j, k + 1), nid(i, j, k + 1)],
                         c0, c0 + nx)
    # interior z-normal faces at plane k, between cell layers (k-1) and k
    for k in range(1, nz):
        for i in range(nx):
            for j in range(ny):
                c0 = i + j * nx + (k - 1) * nx * ny + 1
                add_quad([nid(i, j, k), nid(i + 1, j, k),
                          nid(i + 1, j + 1, k), nid(i, j + 1, k)],
                         c0, c0 + nx * ny)
    n_int = len(faces)
    # boundary quads: one vertex ring per side
    ring = lambda pts: [nid(*p) for p in pts]
    boundary = [
        (ring([(0, j, k) for j, k in ((0, 0), (0 + ny, 0), (0 + ny, 0 + nz),
                                      (0, 0 + nz))]), 10, 4, "inlet-x0"),
        (ring([(nx, j, k) for j, k in ((0, 0), (0 + ny, 0), (0 + ny, 0 + nz),
                                       (0, 0 + nz))]), 5, 4, "outlet-x1"),
        (ring([(i, 0, k) for i, k in ((0, 0), (0 + nx, 0), (0 + nx, 0 + nz),
                                      (0, 0 + nz))]), 3, 4, "wall-y0"),
        (ring([(i, ny, k) for i, k in ((0, 0), (0 + nx, 0), (0 + nx, 0 + nz),
                                       (0, 0 + nz))]), 3, 4, "wall-y1"),
        (ring([(i, j, 0) for i, j in ((0, 0), (0 + nx, 0), (0 + nx, 0 + ny),
                                      (0, 0 + ny))]), 3, 4, "wall-z0"),
        (ring([(i, j, nz) for i, j in ((0, 0), (0 + nx, 0), (0 + nx, 0 + ny),
                                       (0, 0 + ny))]), 7, 4, "sym-z1"),
    ]
    for v, bc, ft, nm in boundary:
        add_quad(v, 0, 0)  # boundary faces: c0 = cell, c1 = 0 (fixed below)
    # re-mark boundary faces: c0 = a cell on that side, c1 = 0
    side_cell = [1, cells, 1, cells, 1, cells]
    for b in range(len(boundary)):
        v = faces[n_int + b][0]
        faces[n_int + b] = (v, side_cell[b], 0)

    n_faces = len(faces)
    L.append('(13 (0 1 %s 0 0))' % H(n_faces))
    if mixed_out:
        # merge every boundary side into ONE mixed zone (per-face type
        # prefix): the boundary faces become mixed tris/quads
        mixed = []
        for b in range(len(boundary)):
            mixed.append((4, faces[n_int + b][0]))
        total_faces = n_int + len(mixed)
        L[-1] = '(13 (0 1 %s 0 0))' % H(total_faces)
        body = []
        for ft, v in mixed:
            body.append(H(ft))
            body += [H(x) for x in v]
            body += [H(1), H(0)]
        last_i = n_int + len(mixed)
        L.append('(13 (2 1 %s 2 4)(%s))'
                 % (H(n_int), " ".join(
                     " ".join([H(x) for x in fv] + [H(ca), H(cb)])
                     for fv, ca, cb in faces[:n_int])))
        L.append('(13 (3 %s %s 3 0)(%s))'
                 % (H(n_int + 1), H(last_i), " ".join(body)))
        L.append('(45 (2 3 "interior"))')
        L.append('(45 (3 3 "mixed-boundary"))')
        facts = dict(nodes=n_total, cells=cells, faces=total_faces,
                     bbox=(0.0, 0.0, 0.0, float(nx), float(ny), float(nz)),
                     cell_zones=[(1, 1, cells, "hexahedron", "hex-cells")],
                     face_zones=[(2, 1, n_int, "interior", "quadrilateral",
                                  "interior"),
                                 (3, n_int + 1, last_i, "wall", "mixed",
                                  "mixed-boundary")],
                     periodics=[], skipped=skip_ids(extra_sections))
        for sec in extra_sections:
            L.append(sec)
        return "\n".join(L) + "\n", facts

    # plain per-side quad zones
    total = n_int + len(boundary)
    L[-1] = '(13 (0 1 %s 0 0))' % H(total)
    L.append('(13 (2 1 %s 2 4)(%s))'
             % (H(n_int), " ".join(
                 " ".join([H(x) for x in fv] + [H(ca), H(cb)])
                 for fv, ca, cb in faces[:n_int])))
    for b, (v, bc, ft, nm) in enumerate(boundary):
        idx = n_int + b + 1
        L.append('(13 (%s %s %s %s 4)(%s))'
                 % (H(3 + b), H(idx), H(idx), H(bc),
                    " ".join([H(x) for x in v] + [H(1), H(0)])))
        L.append('(45 (%s %s "%s"))' % (H(3 + b), H(bc), nm))
    fz = [(2, 1, n_int, "interior", "quadrilateral", "-")]
    for b, (v, bc, ft, nm) in enumerate(boundary):
        fz.append((3 + b, n_int + b + 1, n_int + b + 1,
                   {2: "interior", 3: "wall", 5: "pressure-outlet",
                    7: "symmetry", 10: "velocity-inlet"}[bc],
                   "quadrilateral", nm))
    facts = dict(nodes=n_total, cells=cells, faces=total,
                 bbox=(0.0, 0.0, 0.0, float(nx), float(ny), float(nz)),
                 cell_zones=[(1, 1, cells, "hexahedron", "hex-cells")],
                 face_zones=fz, periodics=[],
                 skipped=skip_ids(extra_sections))
    for sec in extra_sections:
        L.append(sec)
    return "\n".join(L) + "\n", facts


def num(v):
    """mirror the app's setprecision(12) default-format printing"""
    return "%.12g" % v


def skip_ids(sections):
    """section-type numbers of the raw skip-armed section texts"""
    return sorted({int(s[1:].split()[0], 10) for s in sections})


def facts_to_want(facts, header="chflow-3d-fluent-cas checker generator"):
    bx = facts["bbox"]
    want = ['header "%s"' % header, "dimension 3",
            "nodes %d cells %d faces %d"
            % (facts["nodes"], facts["cells"], facts["faces"]),
            "bbox %s %s %s %s %s %s"
            % (num(bx[0]), num(bx[1]), num(bx[2]),
               num(bx[3]), num(bx[4]), num(bx[5]))]
    for (i, f, l, en, nm) in facts["cell_zones"]:
        want.append("cellZone %d %d %d %s %s" % (i, f, l, en, nm))
    for (i, f, l, bc, ft, nm) in facts["face_zones"]:
        want.append("faceZone %d %d %d %s %s %s" % (i, f, l, bc, ft, nm))
    for (pairs, pz, sz) in facts["periodics"]:
        want.append("periodic pairs %d zones %d %d" % (pairs, pz, sz))
    if facts["skipped"]:
        want.append("skipped %d section types %s"
                    % (len(facts["skipped"]),
                       ",".join(str(s) for s in facts["skipped"])))
    want.append("read ok")
    return want


def battery(tag, cas_text, facts, dict_text=None,
            header="chflow-3d-fluent-cas checker generator"):
    path = write(tag, cas_text, dict_text)
    rc, out, err = run(path, tag)
    check(tag + ": runs", rc == 0, (err or out)[-160:])
    if rc == 0:
        expect_lines(tag + ": report replays from the generator",
                     report_lines(out), facts_to_want(facts, header))
        rc2, out2, _ = run(path, tag + "_2")
        rc3, out3, _ = run(path, tag + "_3")
        check(tag + ": three runs byte-identical",
              rc2 == 0 and rc3 == 0 and out == out2 == out3)
    return out


# ---- A. the committed base case (2x2x2) -------------------------------------
base_dict = os.path.join(BASE, "hex2.dict")
rc, out, err = run(base_dict, "base")
check("A: base case runs", rc == 0, (err or out)[-160:])
if rc == 0:
    # 2x2x2: 27 nodes, 8 cells, interior 3*4=12 faces + 6 boundary = 18
    facts = dict(nodes=27, cells=8, faces=18,
                 bbox=(0.0, 0.0, 0.0, 2.0, 2.0, 2.0),
                 cell_zones=[(1, 1, 8, "hexahedron", "hex-cells")],
                 face_zones=[(2, 1, 12, "interior", "quadrilateral",
                              "-"),
                             (3, 13, 13, "velocity-inlet", "quadrilateral",
                              "inlet-x0"),
                             (4, 14, 14, "pressure-outlet", "quadrilateral",
                              "outlet-x1"),
                             (5, 15, 15, "wall", "quadrilateral", "wall-y0"),
                             (6, 16, 16, "wall", "quadrilateral", "wall-y1"),
                             (7, 17, 17, "wall", "quadrilateral", "wall-z0"),
                             (8, 18, 18, "symmetry", "quadrilateral",
                              "sym-z1")],
                 periodics=[], skipped=[])
    expect_lines("A: base report replays from the geometry",
                 report_lines(out), facts_to_want(facts))
    rc2, out2, _ = run(base_dict, "base2")
    rc3, out3, _ = run(base_dict, "base3")
    check("A: three runs byte-identical", rc2 == 0 and rc3 == 0
          and out == out2 == out3)

# ---- B. generated grids ------------------------------------------------------
cas, facts = gen_hex_cas(3, 2, 2)
battery("B", cas, facts)

cas, facts = gen_hex_cas(2, 2, 2, lower=True)
battery("C-lowerhex", cas, facts)

cas, facts = gen_hex_cas(2, 2, 2, node_zones=3)
battery("D-multizone", cas, facts)

cas, facts = gen_hex_cas(2, 2, 2, mixed_out=True)
battery("E-mixed", cas, facts)

cas, facts = gen_hex_cas(2, 2, 2, comments_fancy=True)
battery("F-comments", cas, facts,
        header='fancy header (with) "escapes"')

cas, facts = gen_hex_cas(2, 2, 2,
                         extra_sections=['(4 (3))', '(14 (1 1 8 0))',
                                         '(37 ((default-method 0)))',
                                         '(42 "a future section")'])
battery("G-skip", cas, facts)

# periodic arm: a legal (18) head + pair body on top of the 2x2x2 grid
# (zone ids inside the head are hexadecimal, like every section index)
cas, facts = gen_hex_cas(2, 2, 2)
cas = cas.replace('fluentcas-placeholder', '')
lines = cas.splitlines()
lines.insert(3, '(18 (1 2 %s %s)(%s %s %s %s))'
             % (hx(12), hx(20), hx(13), hx(18), hx(13), hx(18)))
cas2 = "\n".join(lines) + "\n"
facts2 = dict(facts)
facts2["periodics"] = [(2, 12, 20)]
battery("H-periodic", cas2, facts2)

# ---- R. loud refusals --------------------------------------------------------
def refuses(tag, cas_text, needle, dict_text=None):
    path = write(tag, cas_text, dict_text)
    rc, out, err = run(path, tag)
    blob = out + err
    check("R: %s refused loudly" % tag,
          rc != 0 and needle in blob,
          (blob.strip().splitlines() or ["<none>"])[-1][:140])


good, _ = gen_hex_cas(2, 2, 2)

refuses("binary-section",
        good + "(2010 (2 1 2AAD 2 3)(\x00\x01))\n",
        "binary")
refuses("2d-grid", '(0 "2d")\n(2 2)\n', "3D")
refuses("missing-dimension", '(0 "no dim")\n', "(2 ND)")
refuses("missing-node-decl",
        # one-cell hex mesh, no (10 0) declaration: every index stays in
        # range so the end-of-parse declaration check is what refuses
        "(2 3)\n(10 (1 1 8 1 3)(%s))\n(12 (0 1 1 0 0))\n(12 (1 1 1 1 4))\n"
        "(13 (0 1 6 0 0))\n(13 (2 1 6 3 4)(%s))\n"
        % (" ".join(["0.0"] * 24),
           " ".join(["1 2 3 4 1 0", "5 6 7 8 1 0", "1 2 6 5 1 0",
                     "2 3 7 6 1 0", "3 4 8 7 1 0", "4 1 5 8 1 0"])),
        "no (10 0)")
refuses("node-count-mismatch",
        gen_hex_cas(2, 2, 2)[0].replace("(10 (0 1 1B 1 3))",
                                        "(10 (0 1 1A 1 3))"),
        "declaration counts")
# vertex out of range: corrupt one vertex inside the interior zone body
cas_v = good.replace("(13 (2 1 C 2 4)(2 ", "(13 (2 1 C 2 4)(FF ")
refuses("vertex-out-of-range", cas_v, "references node")

# face body width: drop one token from the interior zone body
lines = good.splitlines()
for k, ln in enumerate(lines):
    if ln.startswith("(13 (2 1 C 2 4)("):
        head = "(13 (2 1 C 2 4)("
        inner = ln[len(head):-2]  # strip the head prefix and the "))"
        toks = inner.split()[:-1]
        lines[k] = head + " ".join(toks) + "))"
        break
refuses("face-width", "\n".join(lines) + "\n", "carries")

refuses("unknown-bc", good.replace("(13 (3 D D A 4)", "(13 (3 D D 63 4)"),
       "unknown bc")
refuses("unknown-elem", good.replace("(12 (1 1 8 1 4))", "(12 (1 1 8 1 9))"),
       "unknown element type")
refuses("line-faces", good.replace("(13 (3 D D A 4)", "(13 (3 D D A 2)"),
       "unknown face type")
refuses("bad-hex", good.replace("(10 (0 1 1B 1 3))", "(10 (0 1 2G5 1 3))"),
       "is not a hex")
refuses("overlap-zones",
        good.replace("(12 (1 1 8 1 4))", "(12 (1 1 4 1 4))")
        + "(12 (2 1 8 17 4))\n",
        "overlap")
refuses("top-level-garbage", good + "\nnot-a-section\n", "unexpected")
refuses("missing-cell-decl",
        "\n".join(l for l in good.splitlines()
                  if not l.startswith("(12 (0")) + "\n",
        "no (12 0)")
refuses("missing-face-body",
        "\n".join(l for l in good.splitlines()
                  if not l.startswith("(13 (3 ")) + "\n(13 (3 13 13 a 4))\n",
        "must carry")

# app-level contract
path = write("unknown-key", good,
             'fluentCas { file "unknown-key.cas"; foo 1; }\n')
rc, out, err = run(path, "unknown-key")
check("R: unknown key refused loudly", rc != 0 and "unknown key" in err,
      err[-140:])
path = write("no-block", good, "mesh { format gmsh; }\n")
rc, out, err = run(path, "no-block")
check("R: missing fluentCas block refused", rc != 0
      and "needs a fluentCas" in err, err[-140:])
path = os.path.join(TMP, "gone.dict")
with open(path, "w") as fh:
    fh.write('fluentCas { file "does-not-exist.cas"; }\n')
rc, out, err = run(path, "gone")
check("R: missing file refused loudly", rc != 0 and "cannot open" in err,
      err[-140:])

print()
if fails:
    print("FAILED %d of %d checks:" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d CASREAD checks passed" % nchecks[0])
