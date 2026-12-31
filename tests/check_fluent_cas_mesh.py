#!/usr/bin/env python3
"""Verification of the Fluent .cas -> polyMesh build (5.739 CASMESH).

usage: check_fluent_cas_mesh.py <exe>

`chflow-3d-fluent-cas` now also builds a solver-grade polyMesh from the
retained connectivity. The checker never trusts the kernel: it generates
structured hex grids from its own corner bookkeeping (rings oriented
owner -> neighbour, boundary rings pointing out of the domain) and replays
every `polyMesh:` summary line from the generator's parameters (points,
cells, internal/boundary face split, exact volume, per-patch name/type/
start/size in zone file order, cell-region census). Covers the interior
(c0, c1) swap-and-reverse contract (the flipped grid must produce stdout
byte-identical to the canonical one), degenerate slabs and the single-cell
grid with zero internal faces, the committed hex2cells fixture, three-run
byte determinism, and the loud refusal contract (periodic-shadow pairs,
interface/porous-jump/parent bc types, interior face without neighbour,
boundary face with neighbour, face without owner).
"""
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 2:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
TMP = tempfile.mkdtemp(prefix="chflow-casmesh-")

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def run(path):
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


# ---- the checker's own structured hex generator ----------------------------
# Faces are tracked with an explicit (ring, c0, c1) bookkeeping where the
# ring normal points from c0 to c1 (the Fluent promise). Interior faces
# listed in `flips` are written with the cells swapped and the ring
# reversed -- the self-consistent "c0 > c1" Fluent output the kernel must
# recover via swap + reverse.
def gen_cas(nx, ny, nz, flips=(), bad=None, names=None):
    nm = dict(cells="hex-cells", interior="interior", inlet="inlet",
              outlet="outlet", wy0="wall-y0", wy1="wall-y1",
              wz0="wall-z0", wsym="sym-z1")
    if names:
        nm.update(names)
    bad = bad or {}
    flip = set(flips)

    def node(i, j, k):
        return 1 + i + j * (nx + 1) + k * (nx + 1) * (ny + 1)

    def cell(i, j, k):
        return 1 + i + j * nx + k * nx * ny

    # (ring, owner, neighbour, interior?)
    faces = []
    # x-normal interior faces: +x ring, owner = lower-x cell
    for i in range(1, nx):
        for j in range(ny):
            for k in range(nz):
                faces.append(([node(i, j, k), node(i, j + 1, k),
                               node(i, j + 1, k + 1), node(i, j, k + 1)],
                              cell(i - 1, j, k), cell(i, j, k), True))
    # y-normal interior faces: +y ring
    for j in range(1, ny):
        for i in range(nx):
            for k in range(nz):
                faces.append(([node(i, j, k), node(i, j, k + 1),
                               node(i + 1, j, k + 1), node(i + 1, j, k)],
                              cell(i, j - 1, k), cell(i, j, k), True))
    # z-normal interior faces: +z ring
    for k in range(1, nz):
        for i in range(nx):
            for j in range(ny):
                faces.append(([node(i, j, k), node(i + 1, j, k),
                               node(i + 1, j + 1, k), node(i, j + 1, k)],
                              cell(i, j, k - 1), cell(i, j, k), True))
    n_int_gen = len(faces)
    # boundary faces, outward rings, in zone order (3..8)
    bnd = [
        (nm["inlet"], 4, [([node(0, j, k), node(0, j, k + 1),
                            node(0, j + 1, k + 1), node(0, j + 1, k)],
                           cell(0, j, k))
                          for j in range(ny) for k in range(nz)]),
        (nm["outlet"], 5, [([node(nx, j, k), node(nx, j + 1, k),
                             node(nx, j + 1, k + 1), node(nx, j, k + 1)],
                            cell(nx - 1, j, k))
                           for j in range(ny) for k in range(nz)]),
        (nm["wy0"], 3, [([node(i, 0, k), node(i + 1, 0, k),
                          node(i + 1, 0, k + 1), node(i, 0, k + 1)],
                         cell(i, 0, k))
                        for i in range(nx) for k in range(nz)]),
        (nm["wy1"], 3, [([node(i, ny, k), node(i, ny, k + 1),
                          node(i + 1, ny, k + 1), node(i + 1, ny, k)],
                         cell(i, ny - 1, k))
                        for i in range(nx) for k in range(nz)]),
        (nm["wz0"], 3, [([node(i, j, 0), node(i, j + 1, 0),
                          node(i + 1, j + 1, 0), node(i + 1, j, 0)],
                         cell(i, j, 0))
                        for i in range(nx) for j in range(ny)]),
        (nm["wsym"], 7, [([node(i, j, nz), node(i + 1, j, nz),
                           node(i + 1, j + 1, nz), node(i, j + 1, nz)],
                          cell(i, j, nz - 1))
                         for i in range(nx) for j in range(ny)]),
    ]

    nnodes = (nx + 1) * (ny + 1) * (nz + 1)
    ncells = nx * ny * nz
    lines = ['(0 "structured hex grid for check_fluent_cas_mesh")',
             '(1 "generated by check_fluent_cas_mesh")',
             "(2 3)",
             "(10 (0 1 %s 1 3))" % hx(nnodes)]
    coords = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                coords += ["%.6e" % v for v in (float(i), float(j), float(k))]
    lines.append("(10 (1 1 %s 1 3)(%s))" % (hx(nnodes), " ".join(coords)))
    lines.append("(12 (0 1 %s 0 0))" % hx(ncells))
    lines.append("(12 (1 1 %s 1 4))" % hx(ncells))
    lines.append('(45 (1 1 "%s"))' % nm["cells"])
    nfaces = n_int_gen + sum(len(fl) for _, _, fl in bnd)
    lines.append("(13 (0 1 %s 0 0))" % hx(nfaces))

    def face_toks(ring, c0, c1):
        # no per-face width prefix: quad body = ring + (c0, c1)
        return [hx(v) for v in ring] + [hx(c0), hx(c1)]

    # interior zone (id 2), file order = x then y then z sweeps
    first = 1
    if n_int_gen:
        toks = []
        for fi, (ring, c0, c1, _) in enumerate(faces):
            if fi in flip:
                ring = list(reversed(ring))
                c0, c1 = c1, c0
            if bad.get("interior-no-neighbour") and fi == 0:
                c1 = 0
            toks += face_toks(ring, c0, c1)
        lines.append("(13 (2 1 %s 2 4)(%s))"
                     % (hx(n_int_gen), " ".join(toks)))
        lines.append('(45 (2 2 "%s"))' % nm["interior"])
        first += n_int_gen
    # boundary zones, ids 3..8
    zid = 3
    for zname, bc, fl in bnd:
        if bad.get("interface") and bc == 4:
            bc = 24  # interface
        if bad.get("porous") and bc == 5:
            bc = 14  # porous-jump
        if bad.get("parent") and bc == 3 and zname == nm["wy0"]:
            bc = 31  # parent
        toks = []
        for bi, (ring, c0) in enumerate(fl):
            c1 = 0
            if bad.get("boundary-with-neighbour") and bc == 3 \
                    and zname == nm["wy0"] and bi == 0:
                c1 = 2
            if bad.get("no-owner") and bc == 4 and bi == 0:
                c0 = 0
            toks += face_toks(ring, c0, c1)
        lines.append("(13 (%d %s %s %s 4)(%s))"
                     % (zid, hx(first), hx(first + len(fl) - 1), hx(bc),
                        " ".join(toks)))
        lines.append('(45 (%d %d "%s"))' % (zid, zid, zname))
        first += len(fl)
        zid += 1
    if bad.get("periodic"):
        lines.append("(18 (1 2 9 A)(1 2 3 4))")
    return "\n".join(lines) + "\n"


# ---- independent replay of the polyMesh summary ----------------------------
def expect_poly(nx, ny, nz, names=None):
    nm = dict(cells="hex-cells", inlet="inlet", outlet="outlet",
              wy0="wall-y0", wy1="wall-y1", wz0="wall-z0", wsym="sym-z1")
    if names:
        nm.update(names)
    n_int = (nx - 1) * ny * nz + nx * (ny - 1) * nz + nx * ny * (nz - 1)
    n_bnd = 2 * ny * nz + 2 * nx * nz + 2 * nx * ny
    want = ["polyMesh: points %d faces %d cells %d internal %d boundary %d"
            % ((nx + 1) * (ny + 1) * (nz + 1), n_int + n_bnd,
               nx * ny * nz, n_int, n_bnd)]
    want.append("polyMesh: volume %s" % format(float(nx * ny * nz), ".12g"))
    start = n_int
    for pname, ptype, size in (
            (nm["inlet"], "inlet", ny * nz),
            (nm["outlet"], "outlet", ny * nz),
            (nm["wy0"], "wall", nx * nz),
            (nm["wy1"], "wall", nx * nz),
            (nm["wz0"], "wall", nx * ny),
            (nm["wsym"], "symmetry", nx * ny)):
        want.append("polyMesh: patch %s %s start %d size %d"
                    % (pname, ptype, start, size))
        start += size
    want.append("polyMesh: cellRegion %s cells %d" % (nm["cells"],
                                                      nx * ny * nz))
    return want


def poly_lines(out):
    return [ln for ln in out.splitlines() if ln.startswith("polyMesh:")]


def strip_file(out):
    return [ln for ln in out.splitlines()
            if not ln.startswith("fluentCas: file ")]


def battery(tag, nx, ny, nz, **kw):
    path = write(tag, gen_cas(nx, ny, nz, **kw))
    rc, out, err = run(path)
    ok = rc == 0
    got = poly_lines(out) if ok else []
    want = expect_poly(nx, ny, nz, kw.get("names"))
    check("%s: polyMesh summary replayed" % tag, rc == 0 and got == want,
          err[-160:] if rc != 0 else
          "got %d lines want %d; first diff %s"
          % (len(got), len(want),
             next((str((g, w)) for g, w in zip(got, want) if g != w)
                  or ("len %d vs %d" % (len(got), len(want))), "")))
    # the polyMesh block must sit after the 5.735 summary and before read ok
    if ok:
        check("%s: polyMesh block additive before read ok" % tag,
              out.index("polyMesh:") > out.index("fluentCas:")
              and out.rindex("polyMesh:") < out.rindex("fluentCas: read ok"))
    return rc, out, err


# ---- replay battery --------------------------------------------------------
battery("hex-2x2x2", 2, 2, 2)
battery("hex-3x1x2", 3, 1, 2)
battery("hex-1x1x1", 1, 1, 1)

# swap-and-reverse contract: every interior face written c0 > c1 with the
# ring reversed must recover the canonical grid byte for byte
rc1, out1, _ = run(write("canon", gen_cas(2, 2, 2)))
rc2, out2, err2 = run(write("flipped", gen_cas(2, 2, 2, flips=range(12))))
check("flip: rc ok", rc1 == 0 and rc2 == 0, err2[-160:])
check("flip: stdout byte-identical to canonical",
      rc1 == 0 and rc2 == 0 and strip_file(out1) == strip_file(out2),
      "stdout differs")

# three-run byte determinism
outs = [run(write("det%d" % k, gen_cas(2, 2, 2)))[1] for k in range(3)]
check("determinism: three runs byte-identical",
      strip_file(outs[0]) == strip_file(outs[1]) == strip_file(outs[2]))

# committed fixture regression (2x1x1 with the 5.739 zone names)
fix = os.path.join(HERE, "cases", "fluentCasMesh", "case.dict")
rc, out, err = run(fix)
check("hex2cells: fixture replays", rc == 0
      and poly_lines(out) == expect_poly(2, 1, 1,
                                         names=dict(inlet="inlet-x0",
                                                    outlet="outlet-x2",
                                                    wy0="wall-y0",
                                                    wy1="wall-y1",
                                                    wz0="wall-z0",
                                                    wsym="sym-z1",
                                                    interior="interior-x1")),
      err[-160:] if rc != 0 else "polyMesh lines differ")
if rc == 0:
    check("hex2cells: 5.735 summary kept",
          "fluentCas: nodes 12 cells 2 faces 11" in out
          and "fluentCas: read ok" in out)

# ---- loud refusals ---------------------------------------------------------
def refuses(tag, needle, bad_key):
    rc, out, err = run(write("r-" + tag, gen_cas(2, 2, 2, bad={bad_key: True})))
    check("R: %s refused loudly" % tag,
          rc != 0 and needle in err, err[-160:])


refuses("periodic-shadow", "periodic-shadow pair", "periodic")
refuses("interface-bc", "bc type 24", "interface")
refuses("porous-jump-bc", "bc type 14", "porous")
refuses("parent-bc", "bc type 31", "parent")
refuses("interior-no-neighbour", "interior but carries no neighbour",
        "interior-no-neighbour")
refuses("boundary-with-neighbour", "boundary face but carries a neighbour",
        "boundary-with-neighbour")
refuses("no-owner", "has no owner cell", "no-owner")

print()
if fails:
    print("FAILED %d of %d checks:" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d CASMESH checks passed" % nchecks[0])
