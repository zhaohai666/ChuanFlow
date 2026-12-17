#!/usr/bin/env python3
"""5.497 (POSTFMT): CGNS (ADF) / EnSight Gold ASCII / Fluent legacy ASCII writers.

The checker drives the scalar transport app (one cell scalar T) and the
Euler-Euler app (cell scalars alphaG/alphaL/p/K and vectors UG/UL) with the
new opt-in output keys { cgns <path>; ensight <prefix>; fluent <prefix>; },
then independently parses every produced file:

  * CGNS: parses the binary ADF container (file header 186 + free table 80,
    12-char block/offset pointers, NoDe headers, SNTb child tables, DaTa/dEnD
    payloads), checks the full CGNS SIDS tree (CGNSLibraryVersion_t,
    CGNSBase_t, Zone_t/ZoneType_t, GridCoordinates_t X/Y/Z, FlowSolution_t
    GridLocation CellCenter, scalar DataArrays and vector X/Y/Z components),
    sizes, padding and values against the same run's VTU.
  * EnSight Gold: checks .case sections, .geo header/coordinates/nfaced
    topology (face counts, per-face node counts, 1-based connectivity),
    closed oriented polyhedron volume per cell and total volume, directed-edge
    balance, and per-element scalar/vector variable files against the VTU.
  * Fluent legacy: parses the parenthesised .cas/.dat sections, checks hex
    headers/connectivity ((10)/(12)/(13)), decimal zone declarations (39),
    node coordinates, face/cell counts, c0/c1 adjacency and zone ranges,
    .dat (300) subsection headers/values and the subsection-id mapping
    comments; cross-checks the Fluent polyhedra against the EnSight cells.
  * opt-in behaviour: absent keys produce no extra files; empty keys write
    nothing; adding the new keys leaves the VTU byte-identical; unwritable
    destinations fail loudly with a format-prefixed message.

usage: check_postFormats.py <chflow-scalar-transport> <chflow-3d-euler-euler>
       <advectionDiffusion/case.dict> <3dEulerEuler/case.dict> <tmpdir>
"""
import math
import os
import re
import struct
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

if len(sys.argv) != 6:
    raise SystemExit(__doc__)

SCALAR = os.path.abspath(sys.argv[1])
EULER = os.path.abspath(sys.argv[2])
CASE_ADV = Path(sys.argv[3]).read_text()
CASE_EE = Path(sys.argv[4]).read_text()
TMP = Path(sys.argv[5])
TMP.mkdir(parents=True, exist_ok=True)

nchecks = [0]
fails = []


def check(name, ok, note=""):
    nchecks[0] += 1
    if not ok:
        fails.append(name)
        print("FAIL:", name, ("- " + str(note)) if note else "")


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def close_vec(a, b, tol=1e-9):
    return all(close(x, y, tol) for x, y in zip(a, b))


def set_output(text, entries):
    block = "output\n{\n" + "".join("    %s;\n" % e for e in entries) + "}\n"
    out, n = re.subn(r"output\s*\{[^}]*\}", block, text, count=1)
    assert n == 1, "case has no output block"
    return out


def run_app(exe, work, dict_text):
    work.mkdir(parents=True, exist_ok=True)
    dict_path = work / "case.dict"
    dict_path.write_text(dict_text)
    r = subprocess.run([exe, str(dict_path)], capture_output=True, text=True,
                       cwd=str(work))
    return r


# ======================================================================
# VTU parser (output of the standing VtkWriter, the reference values)
# ======================================================================
def parse_vtu(path):
    text = path.read_text()
    m = re.search(r'<Piece NumberOfPoints="(\d+)" NumberOfCells="(\d+)">', text)
    assert m, "no Piece in VTU"
    npts, ncells = int(m.group(1)), int(m.group(2))
    pm = re.search(r"<Points>\s*<DataArray[^>]*>\s*(.*?)</DataArray>", text, re.S)
    pv = [float(x) for x in pm.group(1).split()]
    assert len(pv) == 3 * npts
    pts = [(pv[3 * i], pv[3 * i + 1], pv[3 * i + 2]) for i in range(npts)]
    scalars, vectors = {}, {}
    cd = text.split("<CellData>")[1].split("</CellData>")[0]
    for dm in re.finditer(r"<DataArray([^>]*)>\s*(.*?)</DataArray>", cd, re.S):
        attrs, body = dm.groups()
        name = re.search(r'Name="([^"]+)"', attrs).group(1)
        vals = [float(x) for x in body.split()]
        if 'NumberOfComponents="3"' in attrs:
            assert len(vals) == 3 * ncells
            vectors[name] = [(vals[3 * i], vals[3 * i + 1], vals[3 * i + 2])
                             for i in range(ncells)]
        else:
            assert len(vals) == ncells
            scalars[name] = vals
    return {"npts": npts, "ncells": ncells, "pts": pts,
            "scalars": scalars, "vectors": vectors}


# ======================================================================
# CGNS / ADF parser
# ======================================================================
ADF_MAGIC = b"\xc0\xa8\xa3\xa9ADF Database Version A02011>"
ADF_ITEMSIZE = {"C1": 1, "I4": 4, "I8": 8, "U4": 4, "U8": 8,
                "R4": 4, "R8": 8, "X4": 8, "X8": 16, "B1": 1, "LK": 1}
ADF_FMT = {"I4": "i", "I8": "q", "U4": "I", "U8": "Q",
           "R4": "f", "R8": "d"}


def adf_ptr(raw):
    assert len(raw) == 12, raw
    s = raw.decode("ascii")
    block = int(s[:8], 16)
    off = int(s[8:], 16)
    if block == 0 and off == 4096:
        return None  # blank pointer
    assert off < 4096, raw
    return block * 4096 + off


def parse_cgns(path):
    data = path.read_bytes()
    rep = {"data": data}
    check("CGNS: file is padded to whole 4096-byte blocks",
          len(data) > 0 and len(data) % 4096 == 0, len(data))
    check("CGNS: ADF what-string magic", data[:32] == ADF_MAGIC, data[:32])
    check("CGNS: AdF0 tag and date", data[32:36] == b"AdF0" and len(data[36:64]) == 28)
    check("CGNS: AdF1 tag", data[64:68] == b"AdF1" and len(data[68:96]) == 28)
    check("CGNS: AdF2 LL format", data[96:102] == b"AdF2LL", data[96:102])
    sizes_expected = b"01" + b"02" + b"04" + b"04" + b"04" + b"08" + b"08" * 6
    check("CGNS: AdF3 sizes table", data[102:106] == b"AdF3"
          and data[106:130] == sizes_expected
          and len(sizes_expected) == 24, data[106:130])
    check("CGNS: AdF4 tag", data[130:134] == b"AdF4")
    root_ptr = adf_ptr(data[134:146])
    eof_ptr = adf_ptr(data[146:158])
    free_ptr = adf_ptr(data[158:170])
    blank_ptr = adf_ptr(data[170:182])
    check("CGNS: root pointer is 266 (186+80)",
          root_ptr == 266, root_ptr)
    check("CGNS: free table pointer is 186", free_ptr == 186, free_ptr)
    check("CGNS: blank pointer decodes to blank", blank_ptr is None, blank_ptr)
    check("CGNS: AdF5 closes the header", data[182:186] == b"AdF5")
    check("CGNS: free chunk table empty",
          data[186:190] == b"fCbt" and data[262:266] == b"Fcte"
          and all(data[190 + 12 * i:190 + 12 * (i + 1)] == b"000000001000"
                  for i in range(6)))
    if eof_ptr is not None:
        check("CGNS: EOF pointer inside file and tail is zero padding",
              eof_ptr < len(data) and all(b == 0 for b in data[eof_ptr + 1:]))

    def parse_node(pos, depth=0):
        assert depth < 64
        assert data[pos:pos + 4] == b"NoDe", (pos, data[pos:pos + 4])
        name = data[pos + 4:pos + 36].decode("latin1").rstrip(" ")
        label = data[pos + 36:pos + 68].decode("latin1").rstrip(" ")
        nsub = int(data[pos + 68:pos + 76], 16)
        nsub2 = int(data[pos + 76:pos + 84], 16)
        sub_ptr = adf_ptr(data[pos + 84:pos + 96])
        dtype = data[pos + 96:pos + 128].decode("latin1").rstrip(" ")
        ndims = int(data[pos + 128:pos + 130], 16)
        dims = [int(data[pos + 130 + 8 * j:pos + 138 + 8 * j], 16)
                for j in range(ndims)]
        tail = data[pos + 242:pos + 246]
        nchunks = int(data[pos + 226:pos + 230], 16)
        data_ptr = adf_ptr(data[pos + 230:pos + 242])
        assert nsub == nsub2, (name, nsub, nsub2)
        assert tail == b"TaiL", (name, tail)
        assert ndims <= 12
        for j in range(ndims, 12):
            assert data[pos + 130 + 8 * j:pos + 138 + 8 * j] == b"00000000"
        payload = b""
        if dtype != "MT":
            assert dtype in ADF_ITEMSIZE, dtype
            assert nchunks == 1, (name, nchunks)
            assert data_ptr is not None, name
            assert data[data_ptr:data_ptr + 4] == b"DaTa", (name, data[data_ptr:data_ptr + 4])
            end = adf_ptr(data[data_ptr + 4:data_ptr + 16])
            assert end is not None and end >= data_ptr + 16
            assert data[end:end + 4] == b"dEnD", (name, data[end:end + 4])
            payload = data[data_ptr + 16:end]
            expect = ADF_ITEMSIZE[dtype]
            for d in dims:
                expect *= d
            assert len(payload) == expect, (name, len(payload), expect, dims)
        else:
            assert nchunks == 0 and data_ptr is None, name
        children = []
        if nsub:
            assert sub_ptr is not None, name
            assert data[sub_ptr:sub_ptr + 4] == b"SNTb", (name, data[sub_ptr:sub_ptr + 4])
            end = adf_ptr(data[sub_ptr + 4:sub_ptr + 16])
            assert data[end:end + 4] == b"snTE", name
            p = sub_ptr + 16
            for _ in range(nsub):
                cname = data[p:p + 32].decode("latin1").rstrip(" ")
                cptr = adf_ptr(data[p + 32:p + 44])
                assert cptr is not None
                children.append(parse_node(cptr, depth + 1))
                p += 44
            assert p == end, (name, p, end)
        return {"name": name, "label": label, "dtype": dtype, "dims": dims,
                "payload": payload, "children": children}

    root = parse_node(root_ptr)
    rep["root"] = root
    return rep


def cgns_child(node, name):
    hits = [c for c in node["children"] if c["name"] == name]
    assert len(hits) == 1, (node["name"], name, [c["name"] for c in node["children"]])
    return hits[0]


def cgns_children_label(node, label):
    return [c for c in node["children"] if c["label"] == label]


def cgns_text(node):
    assert node["dtype"] == "C1"
    return node["payload"].decode("latin1")


def cgns_array(node):
    if node["dtype"] == "C1":
        return cgns_text(node)
    assert node["dtype"] in ADF_FMT, node["dtype"]
    count = len(node["payload"]) // ADF_ITEMSIZE[node["dtype"]]
    return list(struct.unpack("<%d%s" % (count, ADF_FMT[node["dtype"]]),
                              node["payload"]))


def verify_cgns(rep, vtu, label):
    data = rep["data"]
    root = rep["root"]
    check("%s CGNS: root node name/label" % label,
          root["name"] == "ADF MotherNode"
          and root["label"] == "Root Node of ADF File"
          and root["dtype"] == "MT")
    ver = cgns_child(root, "CGNSLibraryVersion")
    check("%s CGNS: CGNSLibraryVersion_t data" % label,
          ver["label"] == "CGNSLibraryVersion_t"
          and ver["dtype"] == "R4"
          and len(cgns_array(ver)) == 1
          and abs(cgns_array(ver)[0] - 3.4) < 1e-6)
    base = cgns_child(root, "Base")
    check("%s CGNS: CGNSBase_t cell/phys dims 3/3" % label,
          base["label"] == "CGNSBase_t" and base["dtype"] == "I4"
          and cgns_array(base) == [3, 3])
    zone = cgns_child(base, "Zone1")
    zvals = cgns_array(zone)
    check("%s CGNS: Zone_t sizes (nPoints, nCells, 0)" % label,
          zone["label"] == "Zone_t" and zvals == [vtu["npts"], vtu["ncells"], 0],
          zvals)
    zt = cgns_child(zone, "ZoneType")
    check("%s CGNS: ZoneType_t Unstructured" % label,
          zt["label"] == "ZoneType_t" and cgns_text(zt) == "Unstructured")
    grid = cgns_child(zone, "GridCoordinates")
    coords = {}
    for axis in ("CoordinateX", "CoordinateY", "CoordinateZ"):
        node = cgns_child(grid, axis)
        check("%s CGNS: %s DataArray_t R8[nPoints]" % (label, axis),
              node["label"] == "DataArray_t" and node["dtype"] == "R8"
              and node["dims"] == [vtu["npts"]], node["dims"])
        coords[axis] = cgns_array(node)
    err = 0.0
    for i, p in enumerate(vtu["pts"]):
        for k, axis in enumerate(("CoordinateX", "CoordinateY", "CoordinateZ")):
            err = max(err, abs(coords[axis][i] - p[k]))
    check("%s CGNS: coordinates match VTU points" % label, err < 1e-9, err)
    sol = cgns_child(zone, "FlowSolution")
    gl = cgns_child(sol, "GridLocation")
    check("%s CGNS: FlowSolution CellCenter" % label,
          sol["label"] == "FlowSolution_t" and cgns_text(gl) == "CellCenter")
    arrays = {c["name"]: c for c in sol["children"]
              if c["label"] == "DataArray_t"}
    for name, vals in vtu["scalars"].items():
        check("%s CGNS: scalar %s present R8[nCells]" % (label, name),
              name in arrays and arrays[name]["dtype"] == "R8"
              and arrays[name]["dims"] == [vtu["ncells"]])
        if name in arrays:
            got = cgns_array(arrays[name])
            merr = max(abs(a - b) for a, b in zip(got, vals))
            check("%s CGNS: scalar %s matches VTU" % (label, name),
                  len(got) == len(vals) and merr <= 1e-9 * max(1.0, max(abs(v) for v in vals) if vals else 1.0), merr)
    for name, vals in vtu["vectors"].items():
        for k, axis in enumerate(("X", "Y", "Z")):
            key = name + axis
            check("%s CGNS: vector component %s present R8[nCells]" % (label, key),
                  key in arrays and arrays[key]["dtype"] == "R8"
                  and arrays[key]["dims"] == [vtu["ncells"]])
            if key in arrays:
                got = cgns_array(arrays[key])
                merr = max(abs(a - b[k]) for a, b in zip(got, vals))
                check("%s CGNS: vector component %s matches VTU" % (label, key),
                      len(got) == len(vals) and merr <= 1e-9 * max(1.0, max(abs(v[k]) for v in vals) if vals else 1.0), merr)
    return arrays


# ======================================================================
# EnSight Gold ASCII parser and geometry checks
# ======================================================================
def parse_ensight_case(path):
    lines = [l.rstrip() for l in path.read_text().splitlines()]
    info = {"scalars": {}, "vectors": {}, "model": None}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line == "FORMAT":
            i += 1
            assert i < len(lines) and lines[i].strip().startswith("type:")
            info["type"] = lines[i].split(":", 1)[1].strip()
        elif line == "GEOMETRY":
            i += 1
            assert i < len(lines) and lines[i].strip().startswith("model:")
            info["model"] = lines[i].split(":", 1)[1].strip()
        elif line == "VARIABLE":
            i += 1
            while i < len(lines) and ":" in lines[i]:
                kind, rest = lines[i].split(":", 1)
                parts = rest.split()
                assert len(parts) == 2, lines[i]
                name, fname = parts
                if kind.strip() == "scalar per element":
                    info["scalars"][name] = fname
                elif kind.strip() == "vector per element":
                    info["vectors"][name] = fname
                else:
                    assert False, kind
                i += 1
            continue
        i += 1
    return info


def parse_ensight_geo(path):
    lines = [l.rstrip() for l in path.read_text().splitlines()]
    i = 0
    desc1, desc2 = lines[0], lines[1]
    i = 2
    assert lines[i] == "node id off"; i += 1
    assert lines[i] == "element id off"; i += 1
    assert lines[i] == "part"; i += 1
    assert int(lines[i]) == 1; i += 1
    pdesc = lines[i]; i += 1
    assert lines[i] == "coordinates"; i += 1
    nn = int(lines[i]); i += 1
    xs = [float(lines[i + k]) for k in range(nn)]; i += nn
    ys = [float(lines[i + k]) for k in range(nn)]; i += nn
    zs = [float(lines[i + k]) for k in range(nn)]; i += nn
    pts = list(zip(xs, ys, zs))
    assert lines[i] == "nfaced"; i += 1
    ne = int(lines[i]); i += 1
    nfs = [int(lines[i + k]) for k in range(ne)]; i += ne
    np_lists = []
    for e in range(ne):
        row = [int(lines[i + k]) for k in range(nfs[e])]
        i += nfs[e]
        np_lists.append(row)
    cells = []
    for e in range(ne):
        faces = []
        for f in range(nfs[e]):
            vals = [int(x) for x in lines[i].split()]
            i += 1
            assert len(vals) == np_lists[e][f], (e, f, len(vals), np_lists[e][f])
            assert all(1 <= v <= nn for v in vals), (e, f, vals)
            faces.append([v - 1 for v in vals])
        cells.append(faces)
    assert i == len(lines), (i, len(lines))
    return {"desc": (desc1, desc2), "pdesc": pdesc, "pts": pts,
            "cells": cells, "nfs": nfs}


def parse_ensight_var(path, kind):
    lines = [l.rstrip() for l in path.read_text().splitlines()]
    assert len(lines) >= 4
    assert lines[1] == "part" and int(lines[2]) == 1 and lines[3] == "nfaced", lines[1:4]
    vals = [float(x) for x in lines[4:]]
    return vals


def poly_volume(pts, faces):
    vol = 0.0
    for f in faces:
        a = pts[f[0]]
        for k in range(1, len(f) - 1):
            b = pts[f[k]]
            c = pts[f[k + 1]]
            cr = (b[1] * c[2] - b[2] * c[1],
                  b[2] * c[0] - b[0] * c[2],
                  b[0] * c[1] - b[1] * c[0])
            vol += (a[0] * cr[0] + a[1] * cr[1] + a[2] * cr[2]) / 6.0
    return vol


def verify_ensight(case_path, vtu, expected_volume, label):
    info = parse_ensight_case(case_path)
    check("%s EnSight: FORMAT type ensight gold" % label,
          info.get("type") == "ensight gold")
    check("%s EnSight: model filename" % label,
          info["model"] == case_path.stem + ".geo", info["model"])
    geo_path = case_path.parent / info["model"]
    check("%s EnSight: geometry file exists" % label, geo_path.exists())
    if not geo_path.exists():
        return None
    geo = parse_ensight_geo(geo_path)
    check("%s EnSight: node count matches VTU" % label,
          len(geo["pts"]) == vtu["npts"], len(geo["pts"]))
    perr = 0.0
    for p, q in zip(geo["pts"], vtu["pts"]):
        perr = max(perr, max(abs(a - b) for a, b in zip(p, q)))
    check("%s EnSight: coordinates match VTU" % label, perr < 1e-9, perr)
    check("%s EnSight: cell count matches VTU" % label,
          len(geo["cells"]) == vtu["ncells"])
    vols = [poly_volume(geo["pts"], cell) for cell in geo["cells"]]
    check("%s EnSight: every nfaced cell has positive volume" % label,
          all(v > 0 for v in vols), min(vols) if vols else None)
    check("%s EnSight: total polyhedron volume matches mesh" % label,
          abs(sum(vols) - expected_volume) <= 1e-9 * expected_volume,
          sum(vols))
    if vols:
        expect_cell = expected_volume / len(vols)
        check("%s EnSight: uniform-cell volume matches" % label,
              all(abs(v - expect_cell) <= 1e-8 * expect_cell for v in vols),
              (min(vols), max(vols), expect_cell))
    edges = Counter()
    for cell in geo["cells"]:
        for f in cell:
            for k in range(len(f)):
                edges[(f[k], f[(k + 1) % len(f)])] += 1
    rev = Counter({(b, a): c for (a, b), c in edges.items()})
    check("%s EnSight: outward face orientation balances every directed edge" % label,
          edges == rev)
    total_inc = sum(len(c) for c in geo["cells"])
    unique_faces = len({frozenset(f) for c in geo["cells"] for f in c})
    check("%s EnSight: nfaced face incidence consistent" % label,
          total_inc >= unique_faces and unique_faces > 0,
          (total_inc, unique_faces))
    # variable files
    for name, fname in info["scalars"].items():
        p = case_path.parent / fname
        check("%s EnSight: scalar file %s exists" % (label, fname), p.exists())
        if not p.exists() or name not in vtu["scalars"]:
            continue
        vals = parse_ensight_var(p, "scalar")
        ref = vtu["scalars"][name]
        err = max(abs(a - b) for a, b in zip(vals, ref)) if len(vals) == len(ref) else 1e9
        check("%s EnSight: scalar %s matches VTU" % (label, name),
              len(vals) == len(ref) and err <= 1e-9 * max(1.0, max(abs(v) for v in ref)), err)
    for name, fname in info["vectors"].items():
        p = case_path.parent / fname
        check("%s EnSight: vector file %s exists" % (label, fname), p.exists())
        if not p.exists() or name not in vtu["vectors"]:
            continue
        vals = parse_ensight_var(p, "vector")
        n = vtu["ncells"]
        ref = vtu["vectors"][name]
        check("%s EnSight: vector %s has 3*nCells values" % (label, name),
              len(vals) == 3 * n, len(vals))
        if len(vals) == 3 * n:
            err = 0.0
            for i in range(n):
                err = max(err, abs(vals[i] - ref[i][0]),
                          abs(vals[n + i] - ref[i][1]),
                          abs(vals[2 * n + i] - ref[i][2]))
            check("%s EnSight: vector %s matches VTU (x/y/z blocks)" % (label, name),
                  err <= 1e-9 * max(1.0, max(abs(c) for v in ref for c in v)), err)
    check("%s EnSight: case lists every VTU field" % label,
          set(info["scalars"]) == set(vtu["scalars"])
          and set(info["vectors"]) == set(vtu["vectors"]),
          (list(info["scalars"]), list(info["vectors"])))
    return geo


# ======================================================================
# Fluent legacy ASCII parser and checks
# ======================================================================
def parse_sexpr(text):
    i, n = 0, len(text)

    def skip():
        nonlocal i
        while i < n and text[i].isspace():
            i += 1

    def parse():
        nonlocal i
        skip()
        if i >= n:
            raise ValueError("unexpected end")
        if text[i] == "(":
            i += 1
            out = []
            while True:
                skip()
                if i >= n:
                    raise ValueError("unterminated list")
                if text[i] == ")":
                    i += 1
                    return out
                out.append(parse())
        if text[i] == '"':
            i += 1
            j = i
            while i < n and text[i] != '"':
                i += 1
            if i >= n:
                raise ValueError("unterminated string")
            s = text[j:i]
            i += 1
            return ("str", s)
        j = i
        while i < n and (not text[i].isspace()) and text[i] not in "()":
            i += 1
        return text[j:i]

    roots = []
    while True:
        skip()
        if i >= n:
            break
        roots.append(parse())
    return roots


def parse_fluent_cas(path):
    roots = parse_sexpr(path.read_text())
    sections = defaultdict(list)
    for node in roots:
        assert isinstance(node, list) and node, node
        sections[node[0]].append(node)
    check("Fluent: only known section ids",
          set(sections).issubset({"0", "1", "2", "10", "12", "13", "39"}),
          sorted(sections))
    dims = sections["2"]
    check("Fluent: (2 3) dimension", len(dims) == 1 and dims[0][1:] == ["3"],
          dims)

    # ---- nodes
    node_decl = [n for n in sections["10"] if int(n[1][0], 16) == 0]
    node_zone = [n for n in sections["10"] if int(n[1][0], 16) != 0]
    check("Fluent: one node declaration and one node zone",
          len(node_decl) == 1 and len(node_zone) == 1,
          (len(node_decl), len(node_zone)))
    decl = node_decl[0][1]
    check("Fluent: node declaration header (0 1 nHex 0)",
          len(decl) == 4 and decl[0] == "0" and decl[1] == "1" and decl[3] == "0",
          decl)
    npts_decl = int(decl[2], 16)
    hdr = node_zone[0][1]
    check("Fluent: node zone header (1 1 nHex 1 3)",
          hdr[0] == "1" and int(hdr[1], 16) == 1 and int(hdr[2], 16) == npts_decl
          and hdr[3] == "1" and hdr[4] == "3", hdr)
    body = node_zone[0][2]
    check("Fluent: node body has 3*nPoints coordinates",
          len(body) == 3 * npts_decl, len(body))
    pts = [(float(body[3 * i]), float(body[3 * i + 1]), float(body[3 * i + 2]))
           for i in range(npts_decl)]

    # ---- cells
    cell_decl = [n for n in sections["12"] if int(n[1][0], 16) == 0]
    cell_zone = [n for n in sections["12"] if int(n[1][0], 16) != 0]
    check("Fluent: one cell declaration and one cell zone",
          len(cell_decl) == 1 and len(cell_zone) == 1)
    cd = cell_decl[0][1]
    ncells_decl = int(cd[2], 16)
    check("Fluent: cell declaration header (0 1 nHex 0)",
          cd[0] == "0" and cd[1] == "1" and cd[3] == "0", cd)
    cz = cell_zone[0][1]
    check("Fluent: polyhedral active cell zone (1 1 nHex 1 7)",
          cz[0] == "1" and int(cz[1], 16) == 1 and int(cz[2], 16) == ncells_decl
          and cz[3] == "1" and cz[4] == "7", cz)
    check("Fluent: cell zone has no body", len(cell_zone[0]) == 2)

    # ---- faces
    face_decl = [n for n in sections["13"] if int(n[1][0], 16) == 0]
    face_zones = [n for n in sections["13"] if int(n[1][0], 16) != 0]
    check("Fluent: one face declaration", len(face_decl) == 1)
    fd = face_decl[0][1]
    nfaces_decl = int(fd[2], 16)
    check("Fluent: face declaration header (0 1 nHex 5 polygonal)",
          fd[0] == "0" and fd[1] == "1" and fd[3] == "5", fd)
    faces = [None] * (nfaces_decl + 1)  # 1-based
    zone_info = []
    for zn in face_zones:
        zh = zn[1]
        assert len(zh) == 5, zh
        zid = int(zh[0], 16)
        first = int(zh[1], 16)
        last = int(zh[2], 16)
        bc = int(zh[3], 16)
        ftype = int(zh[4], 16)
        check("Fluent: face zone %d header range/type" % zid,
              1 <= first <= last <= nfaces_decl and ftype == 5, zh)
        toks = zn[2]
        idx = 0
        fnodes = []
        for face_no in range(first, last + 1):
            assert idx < len(toks)
            cnt = int(toks[idx], 16); idx += 1
            nodes = [int(toks[idx + k], 16) - 1 for k in range(cnt)]
            idx += cnt
            c0 = int(toks[idx], 16); idx += 1
            c1 = int(toks[idx], 16); idx += 1
            assert 0 <= c0 <= ncells_decl and 0 <= c1 <= ncells_decl, (face_no, c0, c1)
            assert len(nodes) >= 3 and all(0 <= v < npts_decl for v in nodes), (face_no, nodes)
            assert faces[face_no] is None, face_no
            faces[face_no] = (nodes, c0, c1)
            fnodes.append(nodes)
        check("Fluent: face zone %d consumes its body" % zid, idx == len(toks), (idx, len(toks)))
        zone_info.append({"id": zid, "first": first, "last": last, "bc": bc,
                          "type": ftype, "node_sets": [frozenset(n) for n in fnodes]})
    check("Fluent: face zones cover 1..nFaces exactly once",
          all(f is not None for f in faces[1:]) and len(face_zones) > 0)
    internal = [f for f in faces[1:] if f[1] != 0 and f[2] != 0]
    boundary = [f for f in faces[1:] if f[2] == 0]
    check("Fluent: every face has c0 and internal faces have c1",
          all(f[1] != 0 for f in faces[1:])
          and all((f[1] != 0) and (f[2] == 0 or f[2] != f[1])
                  for f in faces[1:]),
          len(internal))
    check("Fluent: internal + boundary face counts match nFaces",
          len(internal) + len(boundary) == nfaces_decl)

    # ---- zone sections (39)
    zones = {}
    for zn in sections["39"]:
        assert len(zn) == 3 and zn[2] == [], zn
        inner = zn[1]
        assert len(inner) == 4, inner
        zid = int(inner[0])
        assert zid not in zones, zid
        zones[zid] = {"type": inner[1], "name": inner[2], "domain": int(inner[3])}
    check("Fluent: cell zone 1 declared fluid",
          zones.get(1, {}).get("type") == "fluid"
          and zones.get(1, {}).get("name") == "fluid")
    for zi in zone_info:
        z = zones.get(zi["id"])
        check("Fluent: face zone %d has a matching (39) declaration" % zi["id"],
              z is not None, zones)
        if z:
            check("Fluent: face zone %d type %s consistent with bc %d"
                  % (zi["id"], z["type"], zi["bc"]),
                  (zi["bc"] == 2 and z["type"] == "interior")
                  or (zi["bc"] == 3 and z["type"] == "wall")
                  or (zi["bc"] == 5 and z["type"] == "pressure-outlet")
                  or (zi["bc"] == 7 and z["type"] == "symmetry")
                  or (zi["bc"] == 10 and z["type"] == "velocity-inlet")
                  or (zi["bc"] == 24 and z["type"] == "interface"),
                  (zi["bc"], z["type"]))
    declared_ranges = {(zi["first"], zi["last"]) for zi in zone_info}
    check("Fluent: zone declarations cover every face zone id",
          all(zi["id"] in zones for zi in zone_info)
          and len(declared_ranges) == len(zone_info))

    return {"pts": pts, "npts": npts_decl, "ncells": ncells_decl,
            "faces": faces[1:], "zones": zones, "zone_info": zone_info,
            "sections": sections}


def parse_fluent_dat(path):
    roots = parse_sexpr(path.read_text())
    comments = []
    data = {}
    for node in roots:
        assert isinstance(node, list) and node
        if node[0] == "0" and len(node) == 2 and isinstance(node[1], tuple):
            comments.append(node[1][1])
        elif node[0] == "1":
            pass
        elif node[0] == "300":
            inner, body = node[1], node[2]
            assert len(inner) == 7, inner
            sid, zone, size, nt, nph, first, last = [int(x) for x in inner]
            assert zone == 1 and nt == 0 and nph == 0
            assert len(body) == size * (last - first + 1), (sid, len(body), inner)
            vals = [float(x) for x in body]
            if size == 1:
                data[sid] = vals
            else:
                data[sid] = [tuple(vals[size * i:size * (i + 1)])
                             for i in range(len(vals) // size)]
        else:
            assert False, node[0]
    mapping = {}
    for c in comments:
        m = re.match(r"ChuanFlow field (\S+) subsection (\d+) size (\d+)$", c)
        if m:
            mapping[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    return data, mapping, comments


def verify_fluent(prefix, vtu, expected_volume, label):
    cas_path = Path(str(prefix) + ".cas")
    dat_path = Path(str(prefix) + ".dat")
    check("%s Fluent: .cas and .dat exist" % label,
          cas_path.exists() and dat_path.exists())
    if not (cas_path.exists() and dat_path.exists()):
        return None
    cas = parse_fluent_cas(cas_path)
    check("%s Fluent: node count matches VTU" % label,
          cas["npts"] == vtu["npts"], (cas["npts"], vtu["npts"]))
    check("%s Fluent: cell count matches VTU" % label,
          cas["ncells"] == vtu["ncells"], (cas["ncells"], vtu["ncells"]))
    perr = 0.0
    for p, q in zip(cas["pts"], vtu["pts"]):
        perr = max(perr, max(abs(a - b) for a, b in zip(p, q)))
    check("%s Fluent: coordinates match VTU" % label, perr < 1e-9, perr)

    # face-count consistency and cell reconstruction from c0/c1
    cell_faces = [[] for _ in range(cas["ncells"] + 1)]
    for fi, (nodes, c0, c1) in enumerate(cas["faces"], start=1):
        cell_faces[c0].append(fi)
        if c1:
            cell_faces[c1].append(fi)
    check("%s Fluent: every cell has at least 4 faces" % label,
          all(len(cell_faces[c]) >= 4 for c in range(1, cas["ncells"] + 1)))
    vols = []
    face_sets = []
    for c in range(1, cas["ncells"] + 1):
        faces = []
        sets = set()
        for fi in cell_faces[c]:
            nodes, c0, c1 = cas["faces"][fi - 1]
            oriented = nodes if c0 == c else list(reversed(nodes))
            faces.append(oriented)
            sets.add(frozenset(nodes))
        vols.append(poly_volume(cas["pts"], faces))
        face_sets.append(sets)
    check("%s Fluent: every cell has positive polyhedron volume" % label,
          all(v > 0 for v in vols), min(vols) if vols else None)
    check("%s Fluent: total volume matches mesh" % label,
          abs(sum(vols) - expected_volume) <= 1e-9 * expected_volume, sum(vols))
    if vols:
        ec = expected_volume / len(vols)
        check("%s Fluent: uniform-cell volume matches" % label,
              all(abs(v - ec) <= 1e-8 * ec for v in vols),
              (min(vols), max(vols), ec))

    # field data
    dat, mapping, comments = parse_fluent_dat(dat_path)
    check("%s Fluent: field mapping comments present" % label,
          set(mapping) == set(vtu["scalars"]) | set(vtu["vectors"]),
          (mapping, list(vtu["scalars"]), list(vtu["vectors"])))
    for name, vals in vtu["scalars"].items():
        if name not in mapping:
            continue
        sid, size = mapping[name]
        check("%s Fluent: scalar %s subsection size 1" % (label, name), size == 1)
        if name in ("p", "pressure"):
            check("%s Fluent: p uses subsection 1" % label, sid == 1, sid)
        if name in ("T", "temperature"):
            check("%s Fluent: T uses subsection 5" % label, sid == 5, sid)
        if name not in ("p", "pressure", "T", "temperature"):
            check("%s Fluent: custom scalar %s numbered from 100" % (label, name),
                  sid >= 100, sid)
        got = dat.get(sid)
        err = max(abs(a - b) for a, b in zip(got, vals)) if got and len(got) == len(vals) else 1e9
        check("%s Fluent: scalar %s values match VTU" % (label, name),
              got is not None and len(got) == len(vals)
              and err <= 1e-9 * max(1.0, max(abs(v) for v in vals)), err)
    for name, vals in vtu["vectors"].items():
        if name not in mapping:
            continue
        sid, size = mapping[name]
        check("%s Fluent: vector %s subsection size 3" % (label, name), size == 3)
        if name in ("U", "velocity"):
            check("%s Fluent: U uses subsection 2" % label, sid == 2, sid)
        got = dat.get(sid)
        err = 1e9
        if got is not None and len(got) == len(vals):
            err = max(max(abs(a[k] - b[k]) for k in range(3))
                      for a, b in zip(got, vals))
        check("%s Fluent: vector %s values match VTU" % (label, name),
              got is not None and len(got) == len(vals)
              and err <= 1e-9 * max(1.0, max(abs(c) for v in vals for c in v)), err)
    check("%s Fluent: .dat has no unnamed sections" % label,
          len(dat) == len(mapping) and all(sid in dat for sid, _ in mapping.values()))
    return {"cas": cas, "face_sets": face_sets, "vols": vols}


# ======================================================================
# Arms
# ======================================================================
# --- 1. scalarTransport: baseline (vtk only), empty new keys, all formats
base_vtu = TMP / "base" / "base.vtu"
r_base = run_app(SCALAR, TMP / "base",
                 set_output(CASE_ADV, ["vtk base.vtu"]))
check("scalar baseline exits 0", r_base.returncode == 0, r_base.stdout + r_base.stderr)
base_files = sorted(p.name for p in (TMP / "base").iterdir())
check("scalar baseline writes only the vtk (plus case.dict)",
      base_files == ["base.vtu", "case.dict"], base_files)

empty_dir = TMP / "empty"
r_empty = run_app(SCALAR, empty_dir,
                  set_output(CASE_ADV, ['vtk only.vtu', 'cgns ""', 'ensight ""', 'fluent ""']))
check("scalar empty output keys exit 0", r_empty.returncode == 0,
      r_empty.stdout + r_empty.stderr)
empty_files = sorted(p.name for p in empty_dir.iterdir())
check("scalar empty output keys write nothing else",
      empty_files == ["case.dict", "only.vtu"], empty_files)

all_dir = TMP / "all"
r_all = run_app(SCALAR, all_dir,
                set_output(CASE_ADV, ["vtk all.vtu", "cgns all.cgns",
                                      "ensight all", "fluent all"]))
check("scalar all formats exits 0", r_all.returncode == 0,
      r_all.stdout + r_all.stderr)
for fn in ("all.vtu", "all.cgns", "all.case", "all.geo", "all_T.scl",
           "all.cas", "all.dat"):
    check("scalar writes %s" % fn, (all_dir / fn).exists())
check("scalar adding formats leaves VTU byte-identical",
      (all_dir / "all.vtu").read_bytes() == base_vtu.read_bytes())
vtu_s = parse_vtu(all_dir / "all.vtu")
check("scalar VTU shape", vtu_s["npts"] == 404 and vtu_s["ncells"] == 100
      and set(vtu_s["scalars"]) == {"T"}, (vtu_s["npts"], vtu_s["ncells"], list(vtu_s["scalars"])))
cgns_s = parse_cgns(all_dir / "all.cgns")
verify_cgns(cgns_s, vtu_s, "scalar")
geo_s = verify_ensight(all_dir / "all.case", vtu_s, 0.01, "scalar")
fluent_s = verify_fluent(all_dir / "all", vtu_s, 0.01, "scalar")

# cross-check EnSight vs Fluent topology (same cells, same face node sets)
if geo_s and fluent_s:
    check("scalar: EnSight and Fluent describe the same cell count",
          len(geo_s["cells"]) == fluent_s["cas"]["ncells"])
    same = True
    for cell, fsets in zip(geo_s["cells"], fluent_s["face_sets"]):
        if {frozenset(f) for f in cell} != fsets:
            same = False
            break
    check("scalar: EnSight and Fluent cell face sets agree", same)
    check("scalar: Fluent and EnSight volumes agree per cell",
          all(abs(poly_volume(geo_s["pts"], c) - v) <= 1e-12
              for c, v in zip(geo_s["cells"], fluent_s["vols"])))
    fl_zones = {zi["id"]: zi for zi in fluent_s["cas"]["zone_info"]}
    names = {z["name"]: z["type"] for z in fluent_s["cas"]["zones"].values()}
    check("scalar: Fluent boundary zone types follow patch types",
          names.get("inlet") == "velocity-inlet"
          and names.get("outlet") == "pressure-outlet"
          and names.get("bottom") == "wall" and names.get("top") == "wall"
          and names.get("front") == "symmetry" and names.get("back") == "symmetry"
          and names.get("interior") == "interior", names)
    # total incidences = internal*2 + boundary
    inc = sum(len(c) for c in geo_s["cells"])
    nf = len(fluent_s["cas"]["faces"])
    nint = sum(1 for f in fluent_s["cas"]["faces"] if f[2] != 0)
    check("scalar: EnSight face incidences equal Fluent faces + internal faces",
          inc == nf + nint, (inc, nf, nint))

# --- 2. Euler-Euler: scalar + vector fields (3 time steps)
ee_case = re.sub(r"\bsteps\s+\d+\s*;", "steps 3;", CASE_EE, count=1)
ee_case = set_output(ee_case, ["vtk ee.vtu", "cgns ee.cgns", "ensight ee", "fluent ee"])
ee_dir = TMP / "ee"
r_ee = run_app(EULER, ee_dir, ee_case)
check("eulerEuler formats exit 0", r_ee.returncode == 0, r_ee.stdout + r_ee.stderr)
for fn in ("ee.vtu", "ee.cgns", "ee.case", "ee.geo", "ee.cas", "ee.dat"):
    check("eulerEuler writes %s" % fn, (ee_dir / fn).exists())
vtu_e = parse_vtu(ee_dir / "ee.vtu")
check("eulerEuler VTU shape/fields",
      vtu_e["npts"] == 99 and vtu_e["ncells"] == 40
      and set(vtu_e["scalars"]) == {"alphaG", "alphaL", "p", "K"}
      and set(vtu_e["vectors"]) == {"UG", "UL"},
      (vtu_e["npts"], vtu_e["ncells"], list(vtu_e["scalars"]), list(vtu_e["vectors"])))
cgns_e = parse_cgns(ee_dir / "ee.cgns")
verify_cgns(cgns_e, vtu_e, "euler")
geo_e = verify_ensight(ee_dir / "ee.case", vtu_e, 0.005, "euler")
fluent_e = verify_fluent(ee_dir / "ee", vtu_e, 0.005, "euler")
if geo_e and fluent_e:
    same = all({frozenset(f) for f in cell} == fsets
               for cell, fsets in zip(geo_e["cells"], fluent_e["face_sets"]))
    check("euler: EnSight and Fluent cell face sets agree", same)
    inc = sum(len(c) for c in geo_e["cells"])
    nf = len(fluent_e["cas"]["faces"])
    nint = sum(1 for f in fluent_e["cas"]["faces"] if f[2] != 0)
    check("euler: EnSight face incidences equal Fluent faces + internal faces",
          inc == nf + nint, (inc, nf, nint))

# --- 3. loud failures on unwritable destinations
for key, workname, needle in (
        ("cgns missing_dir/x.cgns", "err_cgns", "cgns: cannot open"),
        ("ensight missing_dir/out", "err_ensight", "ensight: cannot open"),
        ("fluent missing_dir/out", "err_fluent", "fluent: cannot open")):
    d = TMP / workname
    r = run_app(SCALAR, d, set_output(CASE_ADV, [key]))
    out = r.stdout + r.stderr
    check("scalar refuses unwritable %s" % key.split()[0],
          r.returncode != 0 and needle in out, (r.returncode, out[-300:]))
    check("scalar unwritable %s leaves no partial file" % key.split()[0],
          not any(p.suffix in (".cgns", ".case", ".geo", ".cas", ".dat", ".scl", ".vec")
                  for p in d.iterdir()), sorted(p.name for p in d.iterdir()))

# --- 4. geometry sanity against the declared boxes
if geo_s:
    xs = [p[0] for p in geo_s["pts"]]
    ys = [p[1] for p in geo_s["pts"]]
    zs = [p[2] for p in geo_s["pts"]]
    check("scalar: EnSight bounding box matches advection case",
          close(min(xs), 0) and close(max(xs), 1)
          and close(min(ys), 0) and close(max(ys), 0.1)
          and close(min(zs), 0) and close(max(zs), 0.1),
          (min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)))

nchecks[0] += 0
if fails:
    print("FAILED %d of %d checks" % (len(fails), nchecks[0]))
    sys.exit(1)
print("OK: %d checks passed" % nchecks[0])
