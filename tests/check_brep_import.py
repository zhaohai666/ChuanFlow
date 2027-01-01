#!/usr/bin/env python3
"""5.670 (BRAPSTEP): verify chflow-3d-brep-import, the planar-facet STEP B-rep
importer, against hand-built ISO 10303-21 fixtures whose answer is known in
closed form, and then feed its ASCII STL output to chflow-3d-stl-repair to
confirm the triangulation is a closed, watertight solid of the same volume.

Fixtures (all generated here, independent of the solver):
  A  unit cube                 faces 6  edges 12 vertices 8  tris 12  area 6  volume 1
  B  translated box (1x1.5x1)  volume 1.5  area 8  bbox checked
  C  L-shaped prism (concave)  volume 3 (= area 3 x height 1)  area 14
     faces 8  edges 18  vertices 12  tris 20  (the ear clipper must cut the
     two hexagon caps of a reflex polygon into 4 triangles each)
  D  flipped convention        the same cube written with every PLANE z
     pointing inward, FACE sameSense .F., loop CCW about that inward z;
     the importer must still emit the same outward solid (volume +1, closed)
  E  rejections, each exit != 0 with the message naming the cause:
     ellipse edge, swept-surface misuse (LINEAR_EXTRUSION with a non-CIRCLE/
     B-spline profile or oblique extrusion vector; REVOLUTION with a non-LINE
     generator, a generator perpendicular to the axis or out of the axial
     plane), offset-surface misuse (non-analytic basis, nested offset,
     distance collapsing the basis radius, non-numeric distance), b-spline
     misuse (profile leaving the extrusion-perpendicular plane, bound not a
     translate of the profile, knot vector length mismatch, degree out of
     range, rational weight count / non-positive weight / top-bound weight
     mismatch, incomplete rational complex entity instance, closed b-spline
     surface misuse (bounds attached, open in u or v, mismatched seam control
     row, non-rectangular control net, knot vector length mismatch, degree 0,
     point cap exceeded), rational surface misuse (weight grid not matching
     the control net, non-positive weight, mismatched seam weight row,
     incomplete complex entity instance)),
     inner bound outside outer, sphere bound, bad torus radii,
     vertex off plane, complex entity instance, dangling reference, loop not
     connected, degenerate face, endpoints off LINE, OPEN_SHELL, non-STEP file,
     and the dictionary gates (unknown key, missing tolerance, tolerance <= 0).
  F  cylinder r=1 h=2 (two circular planar caps + one CYLINDRICAL_SURFACE):
     N segments from the chord-sagitta rule, triangles 4N-4, polygonal
     prism volume/area in closed form, watertight in stl-repair.
  G  half-disc D-prism (semicircle arc + chord caps + partial cylinder [0,pi]).
  H  cone frustum r=1..1.01 h=1 (two circular caps + CONICAL_SURFACE).
  K  bound-free closed SPHERICAL_SURFACE r=1 (UV sphere, watertight)
  M  hemisphere solid: SPHERICAL_SURFACE cap r=1 + planar disk (circle bound)
  N  closed sphere from north+south spherical cap faces (shared equator edge)
  L  bound-free closed TOROIDAL_SURFACE R=1 r=0.25 (ring torus, watertight)
  J  two disjoint unit cubes in one STEP file (2 MANIFOLD_SOLID_BREP)
  I  square plate 2x2x1 with a circular through-hole r=0.5 (planar top/bottom
     faces with FACE_INNER_BOUND + inner cylindrical face); annular caps
     triangulated by hole bridging.
  P  cylinder written as SURFACE_OF_LINEAR_EXTRUSION (CIRCLE profile swept
     along the circle axis): two planar circular caps + swept lateral face,
     same polygon-prism volume/area as F, watertight.
  Q  cone frustum r=1..1.01 h=1 written as SURFACE_OF_REVOLUTION (LINE
     generator lying in the x-z axial half-plane revolved about +z): two
     circular caps + revolved lateral face, polygonal-frustum volume/area
     closed form, watertight.
  R  OFFSET_SURFACE over a CYLINDRICAL_SURFACE basis (r_basis 0.75 + d 0.25)
  S  OFFSET_SURFACE over a CONICAL_SURFACE basis (base + d/cos(semi))
  T  OFFSET_SURFACE over a PLANE basis (top face shifted along its normal)
  U  OFFSET_SURFACE over a SPHERICAL_SURFACE basis (R_basis + d, bound-free)
  V  OFFSET_SURFACE over a TOROIDAL_SURFACE basis (minor radius + d, bound-free)
     -- all resolve to the same closed-form solid as their plain twins
  W  SURFACE_OF_LINEAR_EXTRUSION over a quadratic clamped
     B_SPLINE_CURVE_WITH_KNOTS arch profile (chord-closed caps): de Boor
     evaluation + adaptive chord-height sampling; polygon-prism volume/area
     from the mirrored sampler, watertight in stl-repair
  X  cubic clamped B-spline profile with an interior knot (multiplicity 1)
  Y  closed quadratic B-spline lens profile: caps bounded by one closed
     B-spline edge and two seam LINEs on the swept lateral face
  Z1 exact unit-circle rational B-spline (NURBS) profile written as a STEP
     complex entity instance (B_SPLINE_CURVE + B_SPLINE_CURVE_WITH_KNOTS +
     RATIONAL_B_SPLINE_CURVE), weights 1/sqrt(2)/2 alternating, closed cap
     loop bounded by the closed rational curve
  Z2 rational quadratic arch profile (weights 1, 1.5, 1) raising the apex
     -- W/X/Y/Z each report `brepImport: spline splineEdges 4` and `swept
     extrudedFaces 1`
  S1 bound-free closed B_SPLINE_SURFACE_WITH_KNOTS face (torus topology, 9x9
     quadratic control net closed in both directions): tensor-product de Boor
     evaluation, uniform per-knot-span grid doubled until a 5-point cell
     flatness test passes tol/2, wrapped in both directions; polygon volume
     and area against the independent Python mirror, watertight in stl-repair
  S2 closed B-spline surface over a non-square 7x9 control net (three u
     spans, four v spans) -- S1/S2 report `brepImport: spline splineSurfaces 1`
     and no splineEdges line
  R1 rational closed surface written as a STEP complex entity instance
     (B_SPLINE_SURFACE + B_SPLINE_SURFACE_WITH_KNOTS +
     RATIONAL_B_SPLINE_SURFACE): exact rational torus (9x9 control net,
     weights 1/sqrt(2)/2 outer products), homogeneous tensor-product de Boor
     on a 32x32 grid, polygon volume/area against the independent Python
     mirror, watertight in stl-repair
  R2 rational surface over a non-square 7x9 control net with asymmetric u
     weights (R=3.0, r=0.8), 24x32 grid -- R1/R2 report
     `brepImport: spline splineSurfaces 1` and no splineEdges line

usage: check_brep_import.py <chflow-3d-brep-import> <chflow-3d-stl-repair>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile


# ------------------------------------------------------------------ STEP writer
class Step:
    def __init__(self):
        self.lines = []
        self.next = 1

    def add(self, text):
        i = self.next
        self.next += 1
        self.lines.append("#%d = %s;" % (i, text))
        return i

    def text(self):
        head = ("ISO-10303-21;\nHEADER;\n"
                "FILE_DESCRIPTION((''),'2;1');\n"
                "FILE_NAME('fixture','2026-01-01T00:00:00',(''),(''),'','','');\n"
                "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n")
        return head + "\n".join(self.lines) + "\nENDSEC;\nEND-ISO-10303-21;\n"


def fnum(x):
    s = "%.12g" % x
    if "." not in s and "e" not in s and "E" not in s:
        s += "."
    return s


def fvec(v):
    return "(" + ",".join(fnum(c) for c in v) + ")"


def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def unit(v):
    m = math.sqrt(dot(v, v))
    return [c / m for c in v]


class SolidBuilder:
    """Writes one or more MANIFOLD_SOLID_BREP solids sharing vertices/edges."""

    def __init__(self, st):
        self.s = st
        self.verts = {}   # rounded point -> CARTESIAN_POINT ref, VERTEX_POINT ref
        self.edges = {}   # (v1, v2) -> (EDGE_CURVE ref, stored orientation)
        self.faces = []

    def vertex(self, p):
        key = tuple(round(c, 9) for c in p)
        if key not in self.verts:
            pt = self.s.add("CARTESIAN_POINT('',%s)" % fvec(p))
            vp = self.s.add("VERTEX_POINT('',#%d)" % pt)
            self.verts[key] = (pt, vp, list(p))
        return self.verts[key]

    def edge(self, p0, p1):
        """Return (EDGE_CURVE ref, orientation T if stored p0->p1)."""
        v0 = self.vertex(p0)
        v1 = self.vertex(p1)
        forward = True
        key = (v0[1], v1[1])
        if key in self.edges:
            return self.edges[key]
        rkey = (v1[1], v0[1])
        if rkey in self.edges:
            return self.edges[rkey][0], False
        d = sub(p1, p0)
        if dot(d, d) == 0:
            raise ValueError("zero edge")
        dirn = self.s.add("DIRECTION('',%s)" % fvec(unit(d)))
        vec = self.s.add("VECTOR('',#%d,1.)" % dirn)
        line = self.s.add("LINE('',#%d,#%d)" % (v0[0], vec))
        ec = self.s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0[1], v1[1], line))
        self.edges[key] = (ec, forward)
        return ec, forward

    def face(self, pts, normal):
        """Add a planar face. `pts` must be CCW seen from outside (along
        `normal`); the PLANE z is the outward normal, sameSense .T."""
        n = len(pts)
        # pick x direction along first edge
        xdir = sub(pts[1], pts[0])
        zdir = unit(normal)
        axis = self.s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)"
                          % (self.vertex(pts[0])[0],
                             self.s.add("DIRECTION('',%s)" % fvec(zdir)),
                             self.s.add("DIRECTION('',%s)" % fvec(unit(xdir)))))
        plane = self.s.add("PLANE('',#%d)" % axis)
        oes = []
        for i in range(n):
            ec, fwd = self.edge(pts[i], pts[(i + 1) % n])
            oes.append(self.s.add("ORIENTED_EDGE('',*,*,#%d,%s)"
                                  % (ec, ".T." if fwd else ".F.")))
        loop = self.s.add("EDGE_LOOP('',(%s))" % ",".join("#%d" % o for o in oes))
        bound = self.s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
        return self.s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bound, plane))

    def solid(self, face_refs):
        shell = self.s.add("CLOSED_SHELL('',(%s))"
                           % ",".join("#%d" % f for f in face_refs))
        return self.s.add("MANIFOLD_SOLID_BREP('solid',#%d)" % shell)


def add_box(sb, lo, hi, flip=False):
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    faces_spec = [
        # (4 corners CCW seen from outside, outward normal)
        ([(x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0)], (0, 0, -1)),
        ([(x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)], (0, 0, 1)),
        ([(x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1)], (0, -1, 0)),
        ([(x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1)], (1, 0, 0)),
        ([(x1, y1, z0), (x0, y1, z0), (x0, y1, z1), (x1, y1, z1)], (0, 1, 0)),
        ([(x0, y1, z0), (x0, y0, z0), (x0, y0, z1), (x0, y1, z1)], (-1, 0, 0)),
    ]
    refs = []
    for pts, n in faces_spec:
        if flip:
            refs.append(add_flipped_face(sb, pts, n))
        else:
            refs.append(sb.face(pts, n))
    return sb.solid(refs)


def add_flipped_face(sb, pts, normal):
    """Write the same face with the PLANE z pointing INWARD and sameSense .F.
    (the loop is CCW about the inward z, i.e. reversed from `pts`)."""
    zdir = [-c for c in normal]
    # reorder so that the loop is CCW about zdir: reversed(pts)
    rp = list(reversed(pts))
    xdir = unit(sub(rp[1], rp[0]))
    axis = sb.s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)"
                    % (sb.vertex(rp[0])[0],
                       sb.s.add("DIRECTION('',%s)" % fvec(zdir)),
                       sb.s.add("DIRECTION('',%s)" % fvec(xdir))))
    plane = sb.s.add("PLANE('',#%d)" % axis)
    oes = []
    n = len(rp)
    for i in range(n):
        ec, fwd = sb.edge(rp[i], rp[(i + 1) % n])
        oes.append(sb.s.add("ORIENTED_EDGE('',*,*,#%d,%s)"
                            % (ec, ".T." if fwd else ".F.")))
    loop = sb.s.add("EDGE_LOOP('',(%s))" % ",".join("#%d" % o for o in oes))
    bound = sb.s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    return sb.s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (bound, plane))


def add_cylinder(sb, radius, z0, z1):
    """Unit-test cylinder along +z: two circular planar caps + lateral
    CYLINDRICAL_SURFACE with two full CIRCLE edges and two seam LINEs."""
    s = sb.s
    origin = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (origin, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((radius, 0, z0)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(radius)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))

    origin1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (origin1, zdir, xdir))
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((radius, 0, z1)))
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(radius)))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))

    cyl = s.add("CYLINDRICAL_SURFACE('',#%d,%s)" % (ax0, fnum(radius)))
    dz = z1 - z0
    dn = s.add("DIRECTION('',(0.,0.,-1.))" if dz > 0 else "DIRECTION('',(0.,0.,1.))")
    vec = s.add("VECTOR('',#%d,%s)" % (dn, fnum(abs(dz))))
    lineD = s.add("LINE('',#%d,#%d)" % (p1, vec))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, lineD))
    dup = s.add("DIRECTION('',(0.,0.,1.))")
    vecU = s.add("VECTOR('',#%d,%s)" % (dup, fnum(abs(dz))))
    lineU = s.add("LINE('',#%d,#%d)" % (p0, vecU))
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, lineU))
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, cyl))
    return sb.solid([f0, f1, fl])


def add_frustum(sb, r0, r1, z0, z1):
    """Cone frustum along +z: two circular planar caps + CONICAL_SURFACE."""
    s = sb.s
    origin0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    origin1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (origin0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (origin1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((r0, 0, z0)))
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((r1, 0, z1)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(r0)))
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(r1)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))
    h = z1 - z0
    tanA = (r1 - r0) / h
    semi = math.atan(tanA)
    cone = s.add("CONICAL_SURFACE('',#%d,%s,%s)" % (ax0, fnum(r0), fnum(semi)))
    down = unit((r0 - r1, 0, -h))  # from top seam point down the generator
    up = unit((r1 - r0, 0, h))
    dD = s.add("DIRECTION('',%s)" % fvec(down))
    vD = s.add("VECTOR('',#%d,%s)" % (dD, fnum(math.sqrt(h*h + (r1-r0)**2))))
    lD = s.add("LINE('',#%d,#%d)" % (p1, vD))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, lD))
    dU = s.add("DIRECTION('',%s)" % fvec(up))
    vU = s.add("VECTOR('',#%d,%s)" % (dU, fnum(math.sqrt(h*h + (r1-r0)**2))))
    lU = s.add("LINE('',#%d,#%d)" % (p0, vU))
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, lU))
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, cone))
    return sb.solid([f0, f1, fl])


def add_extruded(sb, radius, z0, z1, bad=None):
    """Cylinder written with SURFACE_OF_LINEAR_EXTRUSION: two circular planar
    caps + a lateral face swept from a CIRCLE profile along +z, bounded by two
    translated CIRCLE edges and two seam LINEs. `bad` injects a rejection:
    'profile_line' sweeps a LINE instead of a CIRCLE, 'oblique' tilts the
    extrusion vector off the circle axis."""
    s = sb.s
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((radius, 0, z0)))
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((radius, 0, z1)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(radius)))
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(radius)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))
    h = z1 - z0
    dzdir = s.add("DIRECTION('',(0.,0.,-1.))")
    dzvec = s.add("VECTOR('',#%d,%s)" % (dzdir, fnum(h)))
    uzvec = s.add("VECTOR('',#%d,%s)" % (zdir, fnum(h)))
    lineD = s.add("LINE('',#%d,#%d)" % (p1, dzvec))
    lineU = s.add("LINE('',#%d,#%d)" % (p0, uzvec))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, lineD))
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, lineU))
    if bad == "oblique":
        exdir = s.add("DIRECTION('',(1.,0.,0.))")
    else:
        exdir = zdir
    exvec = s.add("VECTOR('',#%d,%s)" % (exdir, fnum(h)))
    swept = lineU if bad == "profile_line" else circ0
    surf = s.add("SURFACE_OF_LINEAR_EXTRUSION('',#%d,#%d)" % (swept, exvec))
    if bad == "offset_basis":
        # 5.741 rejection arm: OFFSET_SURFACE over a non-analytic basis
        surf = s.add("OFFSET_SURFACE('',#%d,0.1)" % surf)
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf))
    return sb.solid([f0, f1, fl])


def add_revolved(sb, r0, r1, z0, z1, bad=None):
    """Cone frustum written with SURFACE_OF_REVOLUTION: two circular planar
    caps + a lateral face swept by a LINE generator in the x-z axial
    half-plane rotating about the +z axis. `bad` injects a rejection:
    'generator_circle' revolves a CIRCLE profile, 'perpendicular' aims the
    generator across the axis, 'skew' tilts it out of the axial plane."""
    s = sb.s
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((r0, 0, z0)))
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((r1, 0, z1)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(r0)))
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(r1)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))
    h = z1 - z0
    glen = math.sqrt((r1 - r0) ** 2 + h * h)
    if bad == "perpendicular":
        g = (1.0, 0.0, 0.0)
    elif bad == "skew":
        m = math.sqrt(3.0)
        g = (1.0 / m, 1.0 / m, 1.0 / m)
    else:
        g = ((r1 - r0) / glen, 0.0, h / glen)
    gdir = s.add("DIRECTION('',%s)" % fvec(g))
    gvec = s.add("VECTOR('',#%d,%s)" % (gdir, fnum(glen)))
    lineU = s.add("LINE('',#%d,#%d)" % (p0, gvec))
    gneg = s.add("DIRECTION('',%s)" % fvec([-c for c in g]))
    gvecD = s.add("VECTOR('',#%d,%s)" % (gneg, fnum(glen)))
    lineD = s.add("LINE('',#%d,#%d)" % (p1, gvecD))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, lineD))
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, lineU))
    aq = s.add("CARTESIAN_POINT('',(0.,0.,0.))")
    axis1 = s.add("AXIS1_PLACEMENT('',#%d,#%d)" % (aq, zdir))
    swept = circ0 if bad == "generator_circle" else lineU
    surf = s.add("SURFACE_OF_REVOLUTION('',#%d,#%d)" % (swept, axis1))
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf))
    return sb.solid([f0, f1, fl])


def add_offset_cylinder(sb, r_basis, d, z0, z1, dist_text=None, r_geom=None):
    """Cylinder whose lateral face is an OFFSET_SURFACE over a coaxial
    CYLINDRICAL_SURFACE basis of radius r_basis at signed distance d: the
    resolved radius is r_basis + d (r_basis=0.75, d=0.25 -> unit cylinder).
    r_geom overrides the cap/circle radius so a collapsing offset can still be
    written with valid caps."""
    s = sb.s
    r_eff = (r_basis + d) if r_geom is None else r_geom
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((r_eff, 0, z0)))
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((r_eff, 0, z1)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(r_eff)))
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(r_eff)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))
    basis = s.add("CYLINDRICAL_SURFACE('',#%d,%s)" % (ax0, fnum(r_basis)))
    dtxt = fnum(d) if dist_text is None else dist_text
    surf = s.add("OFFSET_SURFACE('',#%d,%s)" % (basis, dtxt))
    h = abs(z1 - z0)
    dn = s.add("DIRECTION('',(0.,0.,-1.))")
    vD = s.add("VECTOR('',#%d,%s)" % (dn, fnum(h)))
    lineD = s.add("LINE('',#%d,#%d)" % (p1, vD))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, lineD))
    vU = s.add("VECTOR('',#%d,%s)" % (zdir, fnum(h)))
    lineU = s.add("LINE('',#%d,#%d)" % (p0, vU))
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, lineU))
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf))
    return sb.solid([f0, f1, fl])


def add_offset_frustum(sb, r0, r1, z0, z1, d):
    """Cone frustum whose lateral face is an OFFSET_SURFACE over a coaxial
    CONICAL_SURFACE basis: the resolved base radius is
    basis + d/cos(semi-angle), so the caps at r0/r1 lie on the offset cone."""
    s = sb.s
    h = z1 - z0
    semi = math.atan((r1 - r0) / h)
    r_basis = r0 - d / math.cos(semi)
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((r0, 0, z0)))
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((r1, 0, z1)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(r0)))
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(r1)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))
    basis = s.add("CONICAL_SURFACE('',#%d,%s,%s)" % (ax0, fnum(r_basis), fnum(semi)))
    surf = s.add("OFFSET_SURFACE('',#%d,%s)" % (basis, fnum(d)))
    gd = math.sqrt(h * h + (r1 - r0) ** 2)
    down = unit((r0 - r1, 0, -h))
    up = unit((r1 - r0, 0, h))
    dD = s.add("DIRECTION('',%s)" % fvec(down))
    vD = s.add("VECTOR('',#%d,%s)" % (dD, fnum(gd)))
    lD = s.add("LINE('',#%d,#%d)" % (p1, vD))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, lD))
    dU = s.add("DIRECTION('',%s)" % fvec(up))
    vU = s.add("VECTOR('',#%d,%s)" % (dU, fnum(gd)))
    lU = s.add("LINE('',#%d,#%d)" % (p0, vU))
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, lU))
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf))
    return sb.solid([f0, f1, fl])


def add_offset_box(sb, d, bad=None):
    """Unit cube whose top face plane is an OFFSET_SURFACE over the z=0 PLANE
    basis shifted along +z by d (d=1 -> unit cube). bad='nested' wraps the
    offset surface in a second OFFSET_SURFACE."""
    s = sb.s
    refs = []
    refs.append(sb.face([(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)], (0, 0, -1)))
    refs.append(sb.face([(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)], (0, -1, 0)))
    refs.append(sb.face([(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)], (1, 0, 0)))
    refs.append(sb.face([(1, 1, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)], (0, 1, 0)))
    refs.append(sb.face([(0, 1, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1)], (-1, 0, 0)))
    bp = s.add("CARTESIAN_POINT('',(0.,0.,0.))")
    bz = s.add("DIRECTION('',(0.,0.,1.))")
    bx = s.add("DIRECTION('',(1.,0.,0.))")
    bax = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (bp, bz, bx))
    bpl = s.add("PLANE('',#%d)" % bax)
    surf = s.add("OFFSET_SURFACE('',#%d,%s)" % (bpl, fnum(d)))
    if bad == "nested":
        surf = s.add("OFFSET_SURFACE('',#%d,%s)" % (surf, fnum(d)))
    pts = [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    oes = []
    for i in range(4):
        ec, fwd = sb.edge(pts[i], pts[(i + 1) % 4])
        oes.append(s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (ec, ".T." if fwd else ".F.")))
    loop = s.add("EDGE_LOOP('',(%s))" % ",".join("#%d" % o for o in oes))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    refs.append(s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf)))
    return sb.solid(refs)


def add_offset_closed_surface(sb, kind, R, r0, d):
    """Bound-free closed SPHERICAL/TOROIDAL surface as an OFFSET_SURFACE over
    the basis surface: resolved radius R+d (sphere) or minor radius r0+d
    (torus, major radius R)."""
    s = sb.s
    ax = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (
        s.add("CARTESIAN_POINT('',(0.,0.,0.))"),
        s.add("DIRECTION('',(0.,0.,1.))"),
        s.add("DIRECTION('',(1.,0.,0.))")))
    if kind == "sphere":
        basis = s.add("SPHERICAL_SURFACE('',#%d,%s)" % (ax, fnum(R)))
    else:
        basis = s.add("TOROIDAL_SURFACE('',#%d,%s,%s)" % (ax, fnum(R), fnum(r0)))
    surf = s.add("OFFSET_SURFACE('',#%d,%s)" % (basis, fnum(d)))
    face = s.add("ADVANCED_FACE('',(),#%d,.T.)" % surf)
    return sb.solid([face])


def add_dprism(sb, z0=0.0, z1=1.0):
    """Half-disc prism (D-shape): semicircle arc + chord planar caps, flat
    rectangular face, and a PARTIAL CYLINDRICAL_SURFACE spanning [0, pi]."""
    s = sb.s
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    ydir = s.add("DIRECTION('',(0.,1.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    pR0 = s.add("CARTESIAN_POINT('',%s)" % fvec((1, 0, z0)))
    pL0 = s.add("CARTESIAN_POINT('',%s)" % fvec((-1, 0, z0)))
    pR1 = s.add("CARTESIAN_POINT('',%s)" % fvec((1, 0, z1)))
    pL1 = s.add("CARTESIAN_POINT('',%s)" % fvec((-1, 0, z1)))
    vR0 = s.add("VERTEX_POINT('',#%d)" % pR0)
    vL0 = s.add("VERTEX_POINT('',#%d)" % pL0)
    vR1 = s.add("VERTEX_POINT('',#%d)" % pR1)
    vL1 = s.add("VERTEX_POINT('',#%d)" % pL1)
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    planeB = s.add("PLANE('',#%d)" % ax0)
    planeT = s.add("PLANE('',#%d)" % ax1)
    circB = s.add("CIRCLE('',#%d,1.)" % ax0)
    circT = s.add("CIRCLE('',#%d,1.)" % ax1)
    ecArcB = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vR0, vL0, circB))
    ecArcT = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vR1, vL1, circT))
    oeArcB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecArcB)
    oeArcT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecArcT)
    # bottom cap (outward -z): arc R0->L0 then chord L0->R0, CCW about +z
    # with plane sameSense .F.
    ecChB, fwdB = sb.edge((-1, 0, z0), (1, 0, z0))
    oeChB = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (ecChB, ".T." if fwdB else ".F."))
    loopB = s.add("EDGE_LOOP('',(#%d,#%d))" % (oeArcB, oeChB))
    bndB = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loopB)
    fB = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (bndB, planeB))
    # top cap (outward +z): same CCW loop, sameSense .T.
    ecChT, fwdT = sb.edge((-1, 0, z1), (1, 0, z1))
    oeChT = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (ecChT, ".T." if fwdT else ".F."))
    loopT = s.add("EDGE_LOOP('',(#%d,#%d))" % (oeArcT, oeChT))
    bndT = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loopT)
    fT = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bndT, planeT))
    # flat face y=0 outward -y, rectangle CCW about -y
    pts = [(-1, 0, z0), (1, 0, z0), (1, 0, z1), (-1, 0, z1)]
    ny = (0, -1, 0)
    ya = s.add("CARTESIAN_POINT('',%s)" % fvec(pts[0]))
    yz = s.add("DIRECTION('',%s)" % fvec(ny))
    yx = s.add("DIRECTION('',%s)" % fvec(unit(sub(pts[1], pts[0]))))
    yax = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (ya, yz, yx))
    ypl = s.add("PLANE('',#%d)" % yax)
    yoes = []
    for i in range(4):
        ec, fw = sb.edge(pts[i], pts[(i + 1) % 4])
        yoes.append(s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (ec, ".T." if fw else ".F.")))
    yloop = s.add("EDGE_LOOP('',(%s))" % ",".join("#%d" % o for o in yoes))
    ybnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % yloop)
    fFlat = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (ybnd, ypl))
    # partial cylindrical lateral, angular interval [0, pi]
    cyl = s.add("CYLINDRICAL_SURFACE('',#%d,1.)" % ax0)
    seamL, fwL = sb.edge((-1, 0, z0), (-1, 0, z1))
    seamR, fwR = sb.edge((1, 0, z0), (1, 0, z1))
    oeSL = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (seamL, ".T." if fwL else ".F."))
    oeSR = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (seamR, ".T." if fwR else ".F."))
    lloop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeArcT, oeSL, oeArcB, oeSR))
    lbnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % lloop)
    fSide = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (lbnd, cyl))
    return sb.solid([fB, fT, fFlat, fSide])


def add_lprism(sb, z0=0.0, z1=1.0):
    poly = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]  # CCW, area 3
    bot = [(x, y, z0) for x, y in poly]
    top = [(x, y, z1) for x, y in poly]
    faces = []
    faces.append(sb.face(list(reversed(bot)), (0, 0, -1)))
    faces.append(sb.face(top, (0, 0, 1)))
    n = len(poly)
    for i in range(n):
        a = bot[i]
        b = bot[(i + 1) % n]
        a2 = top[i]
        b2 = top[(i + 1) % n]
        # outward normal = edge_dir x z
        faces.append(sb.face([a, b, b2, a2], cross(sub(b, a), [0, 0, 1])))
    return sb.solid(faces)


def add_plate_hole(sb, L=2.0, h=1.0, r=0.5, cx=0.0, cy=0.0):
    s=sb.s
    def axis(origin,zdir,xdir):
        return s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)"%(
            s.add("CARTESIAN_POINT('',%s)"%fvec(origin)),
            s.add("DIRECTION('',%s)"%fvec(unit(zdir))),
            s.add("DIRECTION('',%s)"%fvec(unit(xdir)))))
    def face_hole(pts, normal, cz):
        n=len(pts); xdir=sub(pts[1],pts[0]); zdir=unit(normal)
        ax=axis(pts[0],zdir,xdir); plane=s.add("PLANE('',#%d)"%ax)
        oes=[]
        for i in range(n):
            ec,fwd=sb.edge(pts[i],pts[(i+1)%n])
            oes.append(s.add("ORIENTED_EDGE('',*,*,#%d,%s)"%(ec,'.T.' if fwd else '.F.')))
        loop=s.add("EDGE_LOOP('',(%s))"%",".join("#%d"%o for o in oes))
        outer=s.add("FACE_OUTER_BOUND('',#%d,.T.)"%loop)
        # inner circle at z=cz centered (0,0,cz), axis +z
        cax=axis((cx,cy,cz),(0,0,1),(1,0,0))
        pt=s.add("CARTESIAN_POINT('',%s)"%fvec((cx+r,cy,cz)))
        vp=s.add("VERTEX_POINT('',#%d)"%pt)
        circ=s.add("CIRCLE('',#%d,%s)"%(cax,fnum(r)))
        ec=s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)"%(vp,vp,circ))
        oe=s.add("ORIENTED_EDGE('',*,*,#%d,.T.)"%ec)
        il=s.add("EDGE_LOOP('',(#%d))"%oe)
        inner=s.add("FACE_INNER_BOUND('',#%d,.T.)"%il)
        return s.add("ADVANCED_FACE('',(#%d,#%d),#%d,.T.)"%(outer,inner,plane))
    x0,x1=-L/2,L/2; y0,y1=-L/2,L/2; z0,z1=0.0,h
    refs=[]
    refs.append(face_hole([(x0,y0,z1),(x1,y0,z1),(x1,y1,z1),(x0,y1,z1)],(0,0,1),z1))
    refs.append(face_hole([(x0,y0,z0),(x0,y1,z0),(x1,y1,z0),(x1,y0,z0)],(0,0,-1),z0))
    # 4 outer side faces via sb.face
    sides=[([(x0,y0,z0),(x1,y0,z0),(x1,y0,z1),(x0,y0,z1)],(0,-1,0)),
           ([(x1,y0,z0),(x1,y1,z0),(x1,y1,z1),(x1,y0,z1)],(1,0,0)),
           ([(x1,y1,z0),(x0,y1,z0),(x0,y1,z1),(x1,y1,z1)],(0,1,0)),
           ([(x0,y1,z0),(x0,y0,z0),(x0,y0,z1),(x0,y1,z1)],(-1,0,0))]
    for pts,n in sides: refs.append(sb.face(pts,n))
    # inner cylindrical hole face
    ax=axis((cx,cy,0),(0,0,1),(1,0,0))
    cyl=s.add("CYLINDRICAL_SURFACE('',#%d,%s)"%(ax,fnum(r)))
    def circ_at(z):
        a=axis((cx,cy,z),(0,0,1),(1,0,0))
        p=s.add("CARTESIAN_POINT('',%s)"%fvec((cx+r,cy,z)))
        v=s.add("VERTEX_POINT('',#%d)"%p)
        c=s.add("CIRCLE('',#%d,%s)"%(a,fnum(r)))
        ec=s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)"%(v,v,c))
        oe=s.add("ORIENTED_EDGE('',*,*,#%d,.T.)"%ec)
        return v,oe
    vb,oe0=circ_at(z0); vt,oe1=circ_at(z1)
    loop=s.add("EDGE_LOOP('',(#%d,#%d))"%(oe0,oe1))
    bd=s.add("FACE_OUTER_BOUND('',#%d,.T.)"%loop)
    refs.append(s.add("ADVANCED_FACE('',(#%d),#%d,.F.)"%(bd,cyl)))
    return sb.solid(refs)



def add_closed_surface(sb, kind, R=1.0, r=0.25, with_bound=False):
    """Add a single bound-free closed SPHERICAL_SURFACE or TOROIDAL_SURFACE
    solid (one ADVANCED_FACE in a CLOSED_SHELL)."""
    s = sb.s
    ax = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (
        s.add("CARTESIAN_POINT('',(0.,0.,0.))"),
        s.add("DIRECTION('',(0.,0.,1.))"),
        s.add("DIRECTION('',(1.,0.,0.))")))
    if kind == "sphere":
        surf = s.add("SPHERICAL_SURFACE('',#%d,%s)" % (ax, fnum(R)))
    else:
        surf = s.add("TOROIDAL_SURFACE('',#%d,%s,%s)" % (ax, fnum(R), fnum(r)))
    bounds = "(%s)" % ("#%d" % ax if with_bound else "")
    face = s.add("ADVANCED_FACE('',%s,#%d,.T.)" % (bounds, surf))
    return sb.solid([face])



def add_hemisphere(sb, R=1.0):
    """North hemisphere solid: SPHERICAL_SURFACE cap bounded by the equator
    circle (CCW about +z => north cap) + planar bottom disk sharing the edge."""
    s = sb.s
    def axis(o, z, x):
        return s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (
            s.add("CARTESIAN_POINT('',%s)" % fvec(o)),
            s.add("DIRECTION('',%s)" % fvec(unit(z))),
            s.add("DIRECTION('',%s)" % fvec(unit(x)))))
    axs = axis((0,0,0), (0,0,1), (1,0,0))
    sphere = s.add("SPHERICAL_SURFACE('',#%d,%s)" % (axs, fnum(R)))
    pt = s.add("CARTESIAN_POINT('',%s)" % fvec((R,0,0)))
    vp = s.add("VERTEX_POINT('',#%d)" % pt)
    circ = s.add("CIRCLE('',#%d,%s)" % (axs, fnum(R)))
    ec = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vp, vp, circ))
    oe = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec)
    loop = s.add("EDGE_LOOP('',(#%d))" % oe)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, sphere))
    axp = axis((0,0,0), (0,0,-1), (1,0,0))
    plane = s.add("PLANE('',#%d)" % axp)
    b2 = s.add("FACE_OUTER_BOUND('',#%d,.F.)" % loop)
    f2 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b2, plane))
    return sb.solid([f1, f2])



def add_two_hemisphere_sphere(sb, R=1.0):
    """Closed sphere from two SPHERICAL_SURFACE faces sharing the equator
    circle: north face edge .T. (CCW => north cap), south face edge .F.
    (clockwise => south cap)."""
    s = sb.s
    ax = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (
        s.add("CARTESIAN_POINT('',(0.,0.,0.))"),
        s.add("DIRECTION('',(0.,0.,1.))"),
        s.add("DIRECTION('',(1.,0.,0.))")))
    sphere = s.add("SPHERICAL_SURFACE('',#%d,%s)" % (ax, fnum(R)))
    p = s.add("CARTESIAN_POINT('',%s)" % fvec((R,0,0)))
    vp = s.add("VERTEX_POINT('',#%d)" % p)
    circ = s.add("CIRCLE('',#%d,%s)" % (ax, fnum(R)))
    ec = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vp, vp, circ))
    oeN = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec)
    oeS = s.add("ORIENTED_EDGE('',*,*,#%d,.F.)" % ec)
    lN = s.add("EDGE_LOOP('',(#%d))" % oeN)
    lS = s.add("EDGE_LOOP('',(#%d))" % oeS)
    bN = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % lN)
    bS = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % lS)
    fN = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bN, sphere))
    fS = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bS, sphere))
    return sb.solid([fN, fS])


def add_sphere_zone_solid(sb, R=1.0, z0=-0.5, z1=0.5):
    """Spherical zone between two latitude circles (two circular bounds on
    one SPHERICAL_SURFACE) closed by two planar circular caps. Both circles
    share the +x angular frame; radii follow from z0/z1 on the sphere."""
    s = sb.s
    def axis(o, z, x):
        return s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (
            s.add("CARTESIAN_POINT('',%s)" % fvec(o)),
            s.add("DIRECTION('',%s)" % fvec(unit(z))),
            s.add("DIRECTION('',%s)" % fvec(unit(x)))))
    ax = axis((0, 0, 0), (0, 0, 1), (1, 0, 0))
    sphere = s.add("SPHERICAL_SURFACE('',#%d,%s)" % (ax, fnum(R)))
    circles = []
    loops = []
    for z in (z0, z1):
        rc = math.sqrt(max(0.0, R*R - z*z))
        axz = axis((0, 0, z), (0, 0, 1), (1, 0, 0))
        circ = s.add("CIRCLE('',#%d,%s)" % (axz, fnum(rc)))
        pt = s.add("CARTESIAN_POINT('',%s)" % fvec((rc, 0, z)))
        vp = s.add("VERTEX_POINT('',#%d)" % pt)
        ec = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vp, vp, circ))
        oe = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec)
        loop = s.add("EDGE_LOOP('',(#%d))" % oe)
        circles.append(circ)
        loops.append(loop)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loops[0])
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loops[1])
    fz = s.add("ADVANCED_FACE('',(#%d,#%d),#%d,.T.)" % (b0, b1, sphere))
    plTop = s.add("PLANE('',#%d)" % axis((0, 0, z1), (0, 0, 1), (1, 0, 0)))
    plBot = s.add("PLANE('',#%d)" % axis((0, 0, z0), (0, 0, -1), (1, 0, 0)))
    fTop = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (
        s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loops[1]), plTop))
    # bottom cap normal is -z, so its +z-ordered circle bound is reversed
    fBot = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (
        s.add("FACE_OUTER_BOUND('',#%d,.F.)" % loops[0]), plBot))
    return sb.solid([fz, fTop, fBot])


def write(tmp, name, text):
    p = os.path.join(tmp, name)
    with open(p, "w") as f:
        f.write(text)
    return p


# --------------------------------------------------- 5.742/5.743 B-spline reference
def bspline_knots(knots, mults):
    ek = []
    for k, m in zip(knots, mults):
        ek += [float(k)] * m
    return ek


def bspline_eval(ctrl, knots, degree, u, weights=None):
    """de Boor evaluation, mirroring the importer's C++ (same arithmetic).
    weights None = non-rational; otherwise the homogeneous (NURBS) variant."""
    n = len(ctrl) - 1
    p = degree
    if u < knots[p]: u = knots[p]
    if u > knots[n + 1]: u = knots[n + 1]
    span = p
    while span < n and u >= knots[span + 1]:
        span += 1
    if weights is None:
        d = [list(ctrl[span - p + j]) for j in range(p + 1)]
        for r in range(1, p + 1):
            for j in range(p, r - 1, -1):
                den = knots[span + 1 + j - r] - knots[span - p + j]
                a = (u - knots[span - p + j]) / den if den > 0 else 0.0
                d[j] = [d[j - 1][i] * (1.0 - a) + d[j][i] * a for i in range(3)]
        return d[p]
    d = []
    w = []
    for j in range(p + 1):
        idx = span - p + j
        d.append([ctrl[idx][i] * weights[idx] for i in range(3)])
        w.append(weights[idx])
    for r in range(1, p + 1):
        for j in range(p, r - 1, -1):
            den = knots[span + 1 + j - r] - knots[span - p + j]
            a = (u - knots[span - p + j]) / den if den > 0 else 0.0
            d[j] = [d[j - 1][i] * (1.0 - a) + d[j][i] * a for i in range(3)]
            w[j] = w[j - 1] * (1.0 - a) + w[j] * a
    return [d[p][i] / w[p] for i in range(3)]


def _mag3(v):
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def _bspline_refine(ctrl, knots, degree, ua, ub, pa, pb, tol, depth, out, limit,
                    weights=None):
    if depth >= 24 or len(out) >= limit:
        return
    um = 0.5 * (ua + ub)
    pm = bspline_eval(ctrl, knots, degree, um, weights)
    chord = [pb[i] - pa[i] for i in range(3)]
    ln = _mag3(chord)
    if ln > 0:
        dev = _mag3(cross([pm[i] - pa[i] for i in range(3)], chord)) / ln
    else:
        dev = _mag3([pm[i] - pa[i] for i in range(3)])
    if dev <= 0.5 * tol:
        return
    _bspline_refine(ctrl, knots, degree, ua, um, pa, pm, tol, depth + 1, out,
                    limit, weights)
    out.append(pm)
    _bspline_refine(ctrl, knots, degree, um, ub, pm, pb, tol, depth + 1, out,
                    limit, weights)


def bspline_sample(ctrl, knots, degree, tol, weights=None):
    """Adaptive chord-height sampling, mirroring the importer's C++."""
    limit = 4096
    n = len(ctrl) - 1
    breaks = []
    for i in range(degree, n + 2):
        if not breaks or knots[i] > breaks[-1]:
            breaks.append(knots[i])
    pts = [bspline_eval(ctrl, knots, degree, breaks[0], weights)]
    for i in range(len(breaks) - 1):
        ua, ub = breaks[i], breaks[i + 1]
        pa = bspline_eval(ctrl, knots, degree, ua, weights)
        pb = bspline_eval(ctrl, knots, degree, ub, weights)
        _bspline_refine(ctrl, knots, degree, ua, ub, pa, pb, tol, 0, pts, limit,
                        weights)
        if _mag3([pb[j] - pts[-1][j] for j in range(3)]) > 0:
            pts.append(pb)
    if len(pts) >= limit:
        raise RuntimeError("B-spline sampling exceeded 4096 points")
    clean = []
    for p in pts:
        if not clean or _mag3([clean[-1][j] - p[j] for j in range(3)]) > 0:
            clean.append(p)
    return clean


def bspline_expect(kind, z0, z1, tol):
    """Discrete polygon prism answer for the B-spline/NURBS profile solids."""
    p, ctrl_xy, knots, mults, closed, weights = BSPLINE_SPECS[kind]
    ctrl = [[x, y, z0] for (x, y) in ctrl_xy]
    ek = bspline_knots(knots, mults)
    pts = bspline_sample(ctrl, ek, p, tol, weights)
    ring = pts[:-1] if closed else pts
    m = len(ring)
    area2 = 0.0
    per = 0.0
    for i in range(m):
        a = ring[i]
        b = ring[(i + 1) % m]
        area2 += a[0] * b[1] - b[0] * a[1]
        per += _mag3([b[j] - a[j] for j in range(3)])
    cap_area = 0.5 * area2
    h = z1 - z0
    if closed:
        tris = 2 * (m - 2) + 2 * m
    else:
        tris = 2 * (m - 2) + 2 * (m - 1) + 2   # + flat chord face
    return {"cap_area": cap_area, "volume": cap_area * h,
            "area": 2.0 * cap_area + per * h, "tris": tris,
            "points": 2 * m, "ring": m}


# kind: (degree, ctrl xy at z0, distinct knots, multiplicities, closed, weights)
# weights None = non-rational simple B_SPLINE_CURVE_WITH_KNOTS; a list = rational
# NURBS written as a STEP complex entity instance (complex weights use the same
# %.12g decimal the fixture text carries, so the mirror parses identical doubles).
_RAT_W = float(fnum(math.sqrt(0.5)))
BSPLINE_SPECS = {
    "arch": (2, [(1.0, 0.0), (0.0, 2.0), (-1.0, 0.0)],
             [0.0, 1.0], [3, 3], False, None),
    "cubic": (3, [(1.0, 0.0), (1.0, 0.8), (0.0, 1.2), (-1.0, 0.8), (-1.0, 0.0)],
              [0.0, 0.5, 1.0], [4, 1, 4], False, None),
    "lens": (2, [(1.0, 0.0), (0.0, 1.5), (-1.0, 0.0), (0.0, -1.5), (1.0, 0.0)],
             [0.0, 0.5, 1.0], [3, 2, 3], True, None),
    # exact unit-circle NURBS: four rational quadratic quarter arcs, weights
    # 1 and sqrt(2)/2 alternating, C1 at the knots (multiplicity 2)
    "ratcircle": (2, [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0),
                      (-1.0, 0.0), (-1.0, -1.0), (0.0, -1.0), (1.0, -1.0),
                      (1.0, 0.0)],
                  [0.0, 1.0, 2.0, 3.0, 4.0], [3, 2, 2, 2, 3], True,
                  [1.0, _RAT_W, 1.0, _RAT_W, 1.0, _RAT_W, 1.0, _RAT_W, 1.0]),
    # rational arch: weights (1, 1.5, 1) pull the apex higher than the
    # non-rational quadratic arch (control polygon (1,0),(0,2),(-1,0))
    "ratarch": (2, [(1.0, 0.0), (0.0, 2.0), (-1.0, 0.0)],
                [0.0, 1.0], [3, 3], False, [1.0, 1.5, 1.0]),
}


def add_bspline_extruded(sb, z0=0.0, z1=1.0, kind="arch", bad=None):
    """Prism whose lateral face is SURFACE_OF_LINEAR_EXTRUSION over a
    B_SPLINE_CURVE_WITH_KNOTS profile (rational kinds are written as STEP
    complex entity instances combining B_SPLINE_CURVE + B_SPLINE_CURVE_WITH_KNOTS
    + RATIONAL_B_SPLINE_CURVE + REPRESENTATION_ITEM), capped by two PLANEs whose
    loops mix the B-spline edge with a chord LINE (open profiles) or a single
    closed B-spline edge (closed 'lens'/'ratcircle'). `bad` injects a rejection:
    'nonplanar' lifts the swept profile's interior control point off the
    profile plane, 'bound_mismatch' shifts a control point of the translated
    top bound, 'knots' writes a knot vector one entry short, 'degree' writes
    degree 0, 'weights_count' drops a rational weight, 'weight_zero' sets a
    rational weight to 0, 'bound_weights' rescales a top-bound weight,
    'complex_partial' omits the B_SPLINE_CURVE_WITH_KNOTS component."""
    p, ctrl_xy, knots, mults, closed, weights = BSPLINE_SPECS[kind]
    if bad == "degree":
        p = 0
    if bad == "knots":
        mults = mults[:-1] + [mults[-1] - 1]
    s = sb.s
    h = z1 - z0
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)

    def bspline_entity(z, overrides=None, is_top=False):
        refs = []
        for i, (x, y) in enumerate(ctrl_xy):
            c = [x, y, z]
            if overrides and i in overrides:
                c = overrides[i]
            refs.append(s.add("CARTESIAN_POINT('',%s)" % fvec(c)))
        mult_txt = ",".join("%d" % m for m in mults)
        knot_txt = ",".join(fnum(k) for k in knots)
        if weights is None:
            return s.add(
                "B_SPLINE_CURVE_WITH_KNOTS('',%d,(%s),.UNSPECIFIED.,%s,.F.,"
                "(%s),(%s),.UNSPECIFIED.)"
                % (p, ",".join("#%d" % r for r in refs),
                   ".T." if closed else ".F.", mult_txt, knot_txt))
        w_list = list(weights)
        if bad == "weights_count":
            w_list = w_list[:-1]
        if bad == "weight_zero":
            w_list[1] = 0.0
        if bad == "bound_weights" and is_top:
            w_list[1] = w_list[1] * 1.25
        wtxt = ",".join(fnum(w) for w in w_list)
        if bad == "complex_partial":
            return s.add(
                "( BOUNDED_CURVE() B_SPLINE_CURVE(%d,(%s),.UNSPECIFIED.,%s,.F.)"
                " CURVE() GEOMETRIC_REPRESENTATION_ITEM()"
                " RATIONAL_B_SPLINE_CURVE((%s)) REPRESENTATION_ITEM('') )"
                % (p, ",".join("#%d" % r for r in refs),
                   ".T." if closed else ".F.", wtxt))
        return s.add(
            "( BOUNDED_CURVE() B_SPLINE_CURVE(%d,(%s),.UNSPECIFIED.,%s,.F.)"
            " B_SPLINE_CURVE_WITH_KNOTS((%s),(%s),.UNSPECIFIED.)"
            " CURVE() GEOMETRIC_REPRESENTATION_ITEM()"
            " RATIONAL_B_SPLINE_CURVE((%s)) REPRESENTATION_ITEM('') )"
            % (p, ",".join("#%d" % r for r in refs),
               ".T." if closed else ".F.", mult_txt, knot_txt, wtxt))

    ax_, ay_ = ctrl_xy[0]
    bx_, by_ = ctrl_xy[-1]
    vA0 = sb.vertex((ax_, ay_, z0))[1]
    vA1 = sb.vertex((ax_, ay_, z1))[1]
    if closed:
        vB0, vB1 = vA0, vA1
    else:
        vB0 = sb.vertex((bx_, by_, z0))[1]
        vB1 = sb.vertex((bx_, by_, z1))[1]
    bs0 = bspline_entity(z0)
    bs1 = bspline_entity(z1, is_top=True, overrides=(
        {1: [ctrl_xy[1][0] + 0.1, ctrl_xy[1][1], z1]}
        if bad == "bound_mismatch" else None))
    ecBs0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vA0, vB0, bs0))
    ecBs1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (vA1, vB1, bs1))
    oeBs0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecBs0)
    oeBs1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecBs1)
    if closed:
        loopB = s.add("EDGE_LOOP('',(#%d))" % oeBs0)
        loopT = s.add("EDGE_LOOP('',(#%d))" % oeBs1)
    else:
        ecChB, fwB = sb.edge((bx_, by_, z0), (ax_, ay_, z0))
        ecChT, fwT = sb.edge((bx_, by_, z1), (ax_, ay_, z1))
        oeChB = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (ecChB, ".T." if fwB else ".F."))
        oeChT = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (ecChT, ".T." if fwT else ".F."))
        loopB = s.add("EDGE_LOOP('',(#%d,#%d))" % (oeBs0, oeChB))
        loopT = s.add("EDGE_LOOP('',(#%d,#%d))" % (oeBs1, oeChT))
    bndB = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loopB)
    bndT = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loopT)
    fB = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (bndB, plane0))
    fT = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bndT, plane1))
    exvec = s.add("VECTOR('',#%d,%s)" % (zdir, fnum(h)))
    prof = bs0
    if bad == "nonplanar":
        prof = bspline_entity(z0, overrides={
            1: [ctrl_xy[1][0], ctrl_xy[1][1], z0 + 0.1]})
    surf = s.add("SURFACE_OF_LINEAR_EXTRUSION('',#%d,#%d)" % (prof, exvec))
    if closed:
        seamD, fwD = sb.edge((ax_, ay_, z1), (ax_, ay_, z0))
        seamU, fwU = sb.edge((ax_, ay_, z0), (ax_, ay_, z1))
        oeD = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (seamD, ".T." if fwD else ".F."))
        oeU = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (seamU, ".T." if fwU else ".F."))
        loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeBs1, oeD, oeBs0, oeU))
    else:
        seamB, fwSB = sb.edge((bx_, by_, z1), (bx_, by_, z0))
        seamA, fwSA = sb.edge((ax_, ay_, z0), (ax_, ay_, z1))
        oeSB = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (seamB, ".T." if fwSB else ".F."))
        oeSA = s.add("ORIENTED_EDGE('',*,*,#%d,%s)" % (seamA, ".T." if fwSA else ".F."))
        oeBs0r = s.add("ORIENTED_EDGE('',*,*,#%d,.F.)" % ecBs0)
        loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))"
                     % (oeBs1, oeSB, oeBs0r, oeSA))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf))
    if closed:
        return sb.solid([fB, fT, fl])
    # flat chord face y = 0, outward -y
    fFlat = sb.face([(bx_, by_, z0), (ax_, ay_, z0), (ax_, ay_, z1),
                     (bx_, by_, z1)], (0, -1, 0))
    return sb.solid([fB, fT, fl, fFlat])


# --------------------------------------------------- 5.744 closed B-spline surface reference
def _q(v):
    """Round a coordinate through the fixture's %.12g decimal so the mirror
    evaluates exactly the doubles the importer parses back from the STEP text."""
    return float(fnum(v))


_BSURF_RING = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0),
               (-1.0, -1.0), (0.0, -1.0), (1.0, -1.0), (1.0, 0.0)]
_BSURF_RING7 = [(1.0, 0.0), (0.5, 0.866025403784), (-0.5, 0.866025403784),
                (-1.0, 0.0), (-0.5, -0.866025403784), (0.5, -0.866025403784),
                (1.0, 0.0)]


def _bsurf_net(ring_u, ring_v, R, r):
    """Torus-like tensor control net: rho(v) = R + r*ring_v.x times ring_u,
    height r*ring_v.y; closed because ring_u[0] == ring_u[-1] and
    ring_v[0] == ring_v[-1]."""
    net = []
    for (ux, uy) in ring_u:
        row = []
        for (vx, vy) in ring_v:
            rho = R + r * vx
            row.append((_q(rho * ux), _q(rho * uy), _q(r * vy)))
        net.append(row)
    return net


_SURF_RING_W = [1.0, _RAT_W, 1.0, _RAT_W, 1.0, _RAT_W, 1.0, _RAT_W, 1.0]
_SURF_RING7_W = [1.0, 0.8, 0.9, 1.0, 0.9, 0.8, 1.0]


def _bsurf_weights(wu, wv):
    return [[_q(wu[i] * wv[j]) for j in range(len(wv))] for i in range(len(wu))]


BSPLINE_SURFACE_SPECS = {
    "tube": {
        "pu": 2, "pv": 2,
        "ku": [0.0, 1.0, 2.0, 3.0, 4.0], "mu": [3, 2, 2, 2, 3],
        "kv": [0.0, 1.0, 2.0, 3.0, 4.0], "mv": [3, 2, 2, 2, 3],
        "net": _bsurf_net(_BSURF_RING, _BSURF_RING, 1.0, 0.35),
    },
    "tube7": {
        "pu": 2, "pv": 2,
        "ku": [0.0, 1.0, 2.0, 3.0], "mu": [3, 2, 2, 3],
        "kv": [0.0, 1.0, 2.0, 3.0, 4.0], "mv": [3, 2, 2, 2, 3],
        "net": _bsurf_net(_BSURF_RING7, _BSURF_RING, 1.5, 0.4),
    },
    # 5.745 rational surfaces: weights grid = outer product of closed-ring
    # weights (1, _RAT_W alternating for the exact circle rings). rtorus is an
    # exact rational torus (major R=1, minor r=0.4); rtorus7 uses the 7-point
    # u ring with asymmetric weights (0.8, 0.9) and R=3.0, r=0.8.
    "rtorus": {
        "pu": 2, "pv": 2,
        "ku": [0.0, 1.0, 2.0, 3.0, 4.0], "mu": [3, 2, 2, 2, 3],
        "kv": [0.0, 1.0, 2.0, 3.0, 4.0], "mv": [3, 2, 2, 2, 3],
        "net": _bsurf_net(_BSURF_RING, _BSURF_RING, 1.0, 0.4),
        "weights": _bsurf_weights(_SURF_RING_W, _SURF_RING_W),
    },
    "rtorus7": {
        "pu": 2, "pv": 2,
        "ku": [0.0, 1.0, 2.0, 3.0], "mu": [3, 2, 2, 3],
        "kv": [0.0, 1.0, 2.0, 3.0, 4.0], "mv": [3, 2, 2, 2, 3],
        "net": _bsurf_net(_BSURF_RING7, _BSURF_RING, 3.0, 0.8),
        "weights": _bsurf_weights(_SURF_RING7_W, _SURF_RING_W),
    },
}


def bspline_surface_eval(net, ku, kv, pu, pv, u, v, weights=None):
    """Tensor-product de Boor, mirroring the importer's C++ arithmetic;
    weights None = non-rational, otherwise the homogeneous 4D variant."""
    nu = len(net) - 1
    nv = len(net[0]) - 1
    if u < ku[pu]:
        u = ku[pu]
    if u > ku[nu + 1]:
        u = ku[nu + 1]
    if v < kv[pv]:
        v = kv[pv]
    if v > kv[nv + 1]:
        v = kv[nv + 1]
    su = pu
    while su < nu and u >= ku[su + 1]:
        su += 1
    sv = pv
    while sv < nv and v >= kv[sv + 1]:
        sv += 1
    if weights is None:
        tmp = []
        for i in range(pu + 1):
            d = [list(net[su - pu + i][sv - pv + j]) for j in range(pv + 1)]
            for r in range(1, pv + 1):
                for j in range(pv, r - 1, -1):
                    den = kv[sv + 1 + j - r] - kv[sv - pv + j]
                    a = (v - kv[sv - pv + j]) / den if den > 0 else 0.0
                    d[j] = [d[j - 1][t] * (1.0 - a) + d[j][t] * a
                            for t in range(3)]
            tmp.append(d[pv])
        for r in range(1, pu + 1):
            for j in range(pu, r - 1, -1):
                den = ku[su + 1 + j - r] - ku[su - pu + j]
                a = (u - ku[su - pu + j]) / den if den > 0 else 0.0
                tmp[j] = [tmp[j - 1][t] * (1.0 - a) + tmp[j][t] * a
                          for t in range(3)]
        return tmp[pu]
    tmp = []
    tw = []
    for i in range(pu + 1):
        row = net[su - pu + i]
        wrow = weights[su - pu + i]
        d = []
        dw = []
        for j in range(pv + 1):
            idx = sv - pv + j
            dw.append(wrow[idx])
            d.append([row[idx][t] * wrow[idx] for t in range(3)])
        for r in range(1, pv + 1):
            for j in range(pv, r - 1, -1):
                den = kv[sv + 1 + j - r] - kv[sv - pv + j]
                a = (v - kv[sv - pv + j]) / den if den > 0 else 0.0
                d[j] = [d[j - 1][t] * (1.0 - a) + d[j][t] * a for t in range(3)]
                dw[j] = dw[j - 1] * (1.0 - a) + dw[j] * a
        tmp.append(d[pv])
        tw.append(dw[pv])
    for r in range(1, pu + 1):
        for j in range(pu, r - 1, -1):
            den = ku[su + 1 + j - r] - ku[su - pu + j]
            a = (u - ku[su - pu + j]) / den if den > 0 else 0.0
            tmp[j] = [tmp[j - 1][t] * (1.0 - a) + tmp[j][t] * a for t in range(3)]
            tw[j] = tw[j - 1] * (1.0 - a) + tw[j] * a
    return [tmp[pu][t] / tw[pu] for t in range(3)]


def _surf_breaks(knots, degree, count):
    n = count - 1
    br = []
    for i in range(degree, n + 2):
        if not br or knots[i] > br[-1]:
            br.append(knots[i])
    return br


def bspline_surface_expect(kind, tol):
    """Mirror of the closed-surface tessellator: uniform per-knot-span grid
    doubled until every cell passes the 5-point flatness test within tol/2."""
    spec = BSPLINE_SURFACE_SPECS[kind]
    net = spec["net"]
    weights = spec.get("weights")
    pu, pv = spec["pu"], spec["pv"]
    ku = bspline_knots(spec["ku"], spec["mu"])
    kv = bspline_knots(spec["kv"], spec["mv"])
    bu = _surf_breaks(ku, pu, len(net))
    bv = _surf_breaks(kv, pv, len(net[0]))
    cap = 16384
    subU = subV = 1
    while True:
        nU = (len(bu) - 1) * subU
        nV = (len(bv) - 1) * subV
        if nU * nV > cap:
            raise RuntimeError("B-spline surface sampling exceeded 16384 points")
        us = [bu[k] + (bu[k + 1] - bu[k]) * float(t) / float(subU)
              for k in range(len(bu) - 1) for t in range(subU)]
        vs = [bv[k] + (bv[k + 1] - bv[k]) * float(t) / float(subV)
              for k in range(len(bv) - 1) for t in range(subV)]
        grid = [[bspline_surface_eval(net, ku, kv, pu, pv, u, v, weights)
                 for v in vs] for u in us]
        need = False
        half = 0.5 * tol

        def dev(actual, ref):
            return _mag3([actual[t] - ref[t] for t in range(3)])

        def ev(u, v):
            return bspline_surface_eval(net, ku, kv, pu, pv, u, v, weights)

        for i in range(nU):
            if need:
                break
            in_ = (i + 1) % nU
            ui = us[i]
            un = us[i + 1] if i + 1 < nU else bu[-1]
            um = 0.5 * (ui + un)
            for j in range(nV):
                jn = (j + 1) % nV
                vj = vs[j]
                vn = vs[j + 1] if j + 1 < nV else bv[-1]
                vm = 0.5 * (vj + vn)
                p00 = grid[i][j]
                p10 = grid[in_][j]
                p11 = grid[in_][jn]
                p01 = grid[i][jn]
                avg = [(p00[t] + p10[t] + p11[t] + p01[t]) * 0.25 for t in range(3)]
                if dev(ev(um, vm), avg) > half:
                    need = True
                    break
                e = [(p00[t] + p10[t]) * 0.5 for t in range(3)]
                if dev(ev(um, vj), e) > half:
                    need = True
                    break
                e = [(p01[t] + p11[t]) * 0.5 for t in range(3)]
                if dev(ev(um, vn), e) > half:
                    need = True
                    break
                e = [(p00[t] + p01[t]) * 0.5 for t in range(3)]
                if dev(ev(ui, vm), e) > half:
                    need = True
                    break
                e = [(p10[t] + p11[t]) * 0.5 for t in range(3)]
                if dev(ev(un, vm), e) > half:
                    need = True
                    break
        if not need:
            break
        subU *= 2
        subV *= 2
    tris = []
    for i in range(nU):
        in_ = (i + 1) % nU
        for j in range(nV):
            jn = (j + 1) % nV
            a = grid[i][j]
            b = grid[in_][j]
            c = grid[in_][jn]
            d = grid[i][jn]
            tris.append((a, b, c))
            tris.append((a, c, d))
    vol6 = 0.0
    for a, b, c in tris:
        vol6 += dot(a, cross(b, c))
    if vol6 < 0:
        tris = [(a, c, b) for a, b, c in tris]
    area = 0.0
    vol = 0.0
    for a, b, c in tris:
        cr = cross(sub(b, a), sub(c, a))
        area += 0.5 * math.sqrt(dot(cr, cr))
        vol += dot(a, cross(b, c)) / 6.0
    return {"subU": subU, "subV": subV, "nU": nU, "nV": nV,
            "points": nU * nV, "tris": 2 * nU * nV,
            "area": area, "volume": vol}


def add_bspline_closed_surface(sb, kind="tube", bad=None):
    """Closed bound-free B_SPLINE_SURFACE_WITH_KNOTS / RATIONAL_B_SPLINE_SURFACE
    solid (one ADVANCED_FACE in a CLOSED_SHELL) from BSPLINE_SURFACE_SPECS.
    Rational kinds are written as STEP complex entity instances (B_SPLINE_SURFACE
    + B_SPLINE_SURFACE_WITH_KNOTS + RATIONAL_B_SPLINE_SURFACE). `bad` injects a
    rejection: 'bounds' attaches a dummy bound, 'open_u'/'open_v' clears a closed
    flag, 'seam' shifts the last control row, 'grid' shortens one row, 'knots'
    trims a u multiplicity, 'degree' writes u degree 0, 'weight_row' shortens a
    weight row, 'weight_zero' sets one weight to 0, 'weight_seam' rescales the
    last seam weight row, 'complex_partial' omits the WITH_KNOTS component."""
    spec = BSPLINE_SURFACE_SPECS[kind]
    pu, pv = spec["pu"], spec["pv"]
    mu = list(spec["mu"])
    net = [list(row) for row in spec["net"]]
    weights = spec.get("weights")
    if weights is not None:
        weights = [list(row) for row in weights]
    if bad == "degree":
        pu = 0
    if bad == "knots":
        mu[0] = mu[0] - 1
    if bad == "seam":
        net[-1] = [(x + 0.05, y, z) for (x, y, z) in net[-1]]
    if bad == "grid":
        net[0] = net[0][:-1]
    if weights is not None:
        if bad == "weight_row":
            weights[0] = weights[0][:-1]
        if bad == "weight_zero":
            weights[1][1] = 0.0
        if bad == "weight_seam":
            weights[-1][0] = weights[-1][0] * 1.25
    s = sb.s
    rows = []
    for row in net:
        refs = []
        for (x, y, z) in row:
            refs.append(s.add("CARTESIAN_POINT('',%s)" % fvec((x, y, z))))
        rows.append("(%s)" % ",".join("#%d" % r for r in refs))
    ctrl = "(%s)" % ",".join(rows)
    ku_txt = ",".join(fnum(k) for k in spec["ku"])
    kv_txt = ",".join(fnum(k) for k in spec["kv"])
    mu_txt = ",".join("%d" % m for m in mu)
    mv_txt = ",".join("%d" % m for m in spec["mv"])
    uclosed = ".F." if bad == "open_u" else ".T."
    vclosed = ".F." if bad == "open_v" else ".T."
    if weights is None:
        surf = s.add(
            "B_SPLINE_SURFACE_WITH_KNOTS('',%d,%d,%s,.UNSPECIFIED.,%s,%s,.F.,"
            "(%s),(%s),(%s),(%s),.UNSPECIFIED.)"
            % (pu, pv, ctrl, uclosed, vclosed, mu_txt, mv_txt, ku_txt, kv_txt))
    else:
        wrows = ",".join("(" + ",".join(fnum(w) for w in row) + ")"
                         for row in weights)
        wtxt = "(%s)" % wrows
        base = ("BOUNDED_SURFACE() B_SPLINE_SURFACE(%d,%d,%s,.UNSPECIFIED.,"
                "%s,%s,.F.)" % (pu, pv, ctrl, uclosed, vclosed))
        if bad == "complex_partial":
            surf = s.add(
                "( %s GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(%s)"
                " REPRESENTATION_ITEM('') SURFACE() )" % (base, wtxt))
        else:
            surf = s.add(
                "( %s B_SPLINE_SURFACE_WITH_KNOTS((%s),(%s),(%s),(%s),.UNSPECIFIED.)"
                " GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(%s)"
                " REPRESENTATION_ITEM('') SURFACE() )"
                % (base, mu_txt, mv_txt, ku_txt, kv_txt, wtxt))
    bounds = "()"
    if bad == "bounds":
        dummy = s.add("CARTESIAN_POINT('',(0.,0.,0.))")
        bounds = "(#%d)" % dummy
    face = s.add("ADVANCED_FACE('',%s,#%d,.T.)" % (bounds, surf))
    return sb.solid([face])


# --------------------------------------------------- 5.747 pole-closed B-spline surface reference
# u periodic (9-point quadratic ring, seam row == row 0), v clamped at both
# ends with coincident pole rows. rsphere is the exact rational unit sphere
# (quarter-circle meridian with weight sqrt(2)/2); dome is non-rational.
def _pole_net(radii, zs):
    """Pole-closed control net indexed net[u][v]: ring_u in azimuth,
    radii/zs along the clamped meridian v with collapsed pole columns."""
    return [[(_q(radii[j] * ux), _q(radii[j] * uy), _q(zs[j]))
             for j in range(len(radii))]
            for (ux, uy) in _BSURF_RING]


_POLE_V_W = [1.0, _RAT_W, 1.0, _RAT_W, 1.0]

POLE_SURFACE_SPECS = {
    "rsphere": {
        "pu": 2, "pv": 2,
        "ku": [0.0, 1.0, 2.0, 3.0, 4.0], "mu": [3, 2, 2, 2, 3],
        "kv": [0.0, 1.0, 2.0], "mv": [3, 2, 3],
        "net": _pole_net([0.0, 1.0, 1.0, 1.0, 0.0], [1.0, 1.0, 0.0, -1.0, -1.0]),
        "weights": _bsurf_weights(_SURF_RING_W, _POLE_V_W),
    },
    "dome": {
        "pu": 2, "pv": 2,
        "ku": [0.0, 1.0, 2.0, 3.0, 4.0], "mu": [3, 2, 2, 2, 3],
        "kv": [0.0, 1.0, 2.0], "mv": [3, 2, 3],
        "net": _pole_net([0.0, 1.2, 1.6, 1.0, 0.0], [1.5, 1.0, 0.0, -1.2, -1.5]),
    },
}


def pole_surface_expect(kind, tol):
    """Mirror of the pole-closed B-spline surface tessellator (5.747)."""
    spec = POLE_SURFACE_SPECS[kind]
    net = spec["net"]
    weights = spec.get("weights")
    pu, pv = spec["pu"], spec["pv"]
    ku = bspline_knots(spec["ku"], spec["mu"])
    kv = bspline_knots(spec["kv"], spec["mv"])
    bu = _surf_breaks(ku, pu, len(net))
    bv = _surf_breaks(kv, pv, len(net[0]))
    cap = 16384
    subU = subV = 1

    def ev(u, v):
        return bspline_surface_eval(net, ku, kv, pu, pv, u, v, weights)

    def dev(actual, ref):
        return _mag3([actual[t] - ref[t] for t in range(3)])

    while True:
        nU = (len(bu) - 1) * subU
        nV = (len(bv) - 1) * subV + 1
        if nU * nV > cap:
            raise RuntimeError("pole surface sampling exceeded 16384 points")
        us = [bu[k] + (bu[k + 1] - bu[k]) * float(t) / float(subU)
              for k in range(len(bu) - 1) for t in range(subU)]
        vs = [bv[k] + (bv[k + 1] - bv[k]) * float(t) / float(subV)
              for k in range(len(bv) - 1) for t in range(subV)] + [bv[-1]]
        grid = [[ev(u, v) for v in vs] for u in us]
        need = False
        half = 0.5 * tol
        for i in range(nU):
            if need:
                break
            in_ = (i + 1) % nU
            ui = us[i]
            un = us[i + 1] if i + 1 < nU else bu[-1]
            um = 0.5 * (ui + un)
            for j in range(nV - 1):
                vj, vn = vs[j], vs[j + 1]
                vm = 0.5 * (vj + vn)
                p00, p10 = grid[i][j], grid[in_][j]
                p01, p11 = grid[i][j + 1], grid[in_][j + 1]
                north = (j == 0)
                south = (j + 2 == nV)
                ref = ([(p01[t] + p11[t] + p00[t]) / 3.0 for t in range(3)]
                       if north else
                       ([(p00[t] + p10[t] + p01[t]) / 3.0 for t in range(3)]
                        if south else
                        [(p00[t] + p10[t] + p11[t] + p01[t]) * 0.25
                         for t in range(3)]))
                if (dev(ev(um, vn), [(p01[t] + p11[t]) * 0.5 for t in range(3)]) > half
                    or dev(ev(um, vj), [(p00[t] + p10[t]) * 0.5 for t in range(3)]) > half
                    or dev(ev(um, vm), ref) > half
                    or (not north and dev(ev(ui, vm),
                                          [(p00[t] + p01[t]) * 0.5
                                           for t in range(3)]) > half)
                    or (not south and dev(ev(un, vm),
                                          [(p10[t] + p11[t]) * 0.5
                                           for t in range(3)]) > half)):
                    need = True
                    break
        if not need:
            break
        subU *= 2
        subV *= 2
    tris = []
    for i in range(nU):
        in_ = (i + 1) % nU
        for j in range(nV - 1):
            a, b = grid[i][j], grid[in_][j]
            c, d = grid[in_][j + 1], grid[i][j + 1]
            if j == 0:
                tris.append((a, c, d))
            elif j + 2 == nV:
                tris.append((a, b, c))
            else:
                tris.append((a, b, c))
                tris.append((a, c, d))
    vol6 = 0.0
    for a, b, c in tris:
        vol6 += dot(a, cross(b, c))
    if vol6 < 0:
        tris = [(a, c, b) for a, b, c in tris]
    area = 0.0
    vol = 0.0
    keys = set()

    def llround(x):
        return int(math.floor(x + 0.5)) if x >= 0 else int(math.ceil(x - 0.5))

    for a, b, c in tris:
        cr = cross(sub(b, a), sub(c, a))
        area += 0.5 * math.sqrt(dot(cr, cr))
        vol += dot(a, cross(b, c)) / 6.0
        for p in (a, b, c):
            keys.add(tuple(llround(p[t] / tol) for t in range(3)))
    return {"subU": subU, "subV": subV, "nU": nU, "nV": nV,
            "points": len(keys), "tris": len(tris),
            "area": area, "volume": vol}


def add_pole_surface(sb, kind="rsphere", bad=None):
    """Bound-free pole-closed surface solid from POLE_SURFACE_SPECS. `bad`
    injects a rejection: 'open_u', 'pole' (north pole row split), 'unclamped'
    (v start knot multiplicity < degree+1), 'seam', 'weight_seam',
    'interior_pole', 'same_pole', 'bounds'."""
    spec = POLE_SURFACE_SPECS[kind]
    pu, pv = spec["pu"], spec["pv"]
    kv = list(spec["kv"])
    mv = list(spec["mv"])
    net = [list(row) for row in spec["net"]]
    weights = spec.get("weights")
    if weights is not None:
        weights = [list(row) for row in weights]
    if bad == "pole":
        x, y, z = net[1][0]
        net[1][0] = (_q(x + 0.3), y, z)
    if bad == "seam":
        net[-1] = [(_q(x + 0.05), y, z) for (x, y, z) in net[-1]]
    if bad == "interior_pole":
        for row in net:
            row[2] = list(net[0][0])
    if bad == "same_pole":
        for row in net:
            row[-1] = list(net[0][0])
    if bad == "unclamped":
        kv = [0.0, 1.0, 2.0, 3.0]
        mv = [2, 1, 2, 3]
    if weights is not None and bad == "weight_seam":
        weights[-1][0] = _q(weights[-1][0] * 1.25)
    s = sb.s
    rows = []
    for row in net:
        refs = [s.add("CARTESIAN_POINT('',%s)" % fvec(p)) for p in row]
        rows.append("(%s)" % ",".join("#%d" % r for r in refs))
    ctrl = "(%s)" % ",".join(rows)
    ku_txt = ",".join(fnum(k) for k in spec["ku"])
    kv_txt = ",".join(fnum(k) for k in kv)
    mu_txt = ",".join("%d" % m for m in spec["mu"])
    mv_txt = ",".join("%d" % m for m in mv)
    uclosed = ".F." if bad == "open_u" else ".T."
    if weights is None:
        surf = s.add(
            "B_SPLINE_SURFACE_WITH_KNOTS('',%d,%d,%s,.UNSPECIFIED.,%s,.F.,.F.,"
            "(%s),(%s),(%s),(%s),.UNSPECIFIED.)"
            % (pu, pv, ctrl, uclosed, mu_txt, mv_txt, ku_txt, kv_txt))
    else:
        wrows = ",".join("(" + ",".join(fnum(w) for w in row) + ")"
                         for row in weights)
        wtxt = "(%s)" % wrows
        surf = s.add(
            "( BOUNDED_SURFACE() B_SPLINE_SURFACE(%d,%d,%s,.UNSPECIFIED.,%s,.F.,.F.)"
            " B_SPLINE_SURFACE_WITH_KNOTS((%s),(%s),(%s),(%s),.UNSPECIFIED.)"
            " GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(%s)"
            " REPRESENTATION_ITEM('') SURFACE() )"
            % (pu, pv, ctrl, uclosed, mu_txt, mv_txt, ku_txt, kv_txt, wtxt))
    bounds = "()"
    if bad == "bounds":
        dummy = s.add("CARTESIAN_POINT('',(0.,0.,0.))")
        bounds = "(#%d)" % dummy
    face = s.add("ADVANCED_FACE('',%s,#%d,.T.)" % (bounds, surf))
    return sb.solid([face])


# --------------------------------------------------- 5.748 trimmed B-spline patch reference
# Canonical STEP trimmed faces on one shared B_SPLINE_SURFACE_WITH_KNOTS
# (the 9x9 "tube" surface of 5.744): FACE_OUTER_BOUND / FACE_BOUND ->
# EDGE_LOOP -> ORIENTED_EDGE -> EDGE_CURVE -> SURFACE_CURVE(curve_3d,
# PCURVE(basis_surface, 2D LINE), .PCURVE_S1.). Trim rectangles align with the
# surface's knot breaks {0,1,2,3,4}; control index for break k is 2*k.
_TRIM_SPEC = BSPLINE_SURFACE_SPECS["tube"]


def _trim_net():
    return _TRIM_SPEC["net"]


def _trim_eval(u, v):
    return bspline_surface_eval(_trim_net(),
                                bspline_knots(_TRIM_SPEC["ku"], _TRIM_SPEC["mu"]),
                                bspline_knots(_TRIM_SPEC["kv"], _TRIM_SPEC["mv"]),
                                _TRIM_SPEC["pu"], _TRIM_SPEC["pv"], u, v)


def _trim_iso_controls(axis, fixed, lo, hi):
    """3D iso-curve control points and knots for a knot-aligned span."""
    net = _trim_net()
    ks = [0, 1, 2, 3, 4]
    sub = [k for k in ks if lo <= k <= hi]
    mults = [3] + [2] * (len(sub) - 2) + [3]
    knots = [float(k) for k in sub]
    idxs = list(range(2 * sub[0], 2 * sub[-1] + 1))
    if axis == "u":
        cps = [net[k][2 * fixed] for k in idxs]
    else:
        cps = [net[2 * fixed][k] for k in idxs]
    return cps, knots, mults


def _trim_subdivisions(tol):
    """Mirror of trimmedSurfaceSubdivisions: full-domain 5-point flatness."""
    spec = _TRIM_SPEC
    net = spec["net"]
    pu, pv = spec["pu"], spec["pv"]
    ku = bspline_knots(spec["ku"], spec["mu"])
    kv = bspline_knots(spec["kv"], spec["mv"])
    bu = _surf_breaks(ku, pu, len(net))
    bv = _surf_breaks(kv, pv, len(net[0]))
    subU = subV = 1

    def ev(u, v):
        return bspline_surface_eval(net, ku, kv, pu, pv, u, v)

    def dev(a, b):
        return _mag3([a[t] - b[t] for t in range(3)])

    while True:
        nU = (len(bu) - 1) * subU
        nV = (len(bv) - 1) * subV
        if nU * nV > 16384:
            raise RuntimeError("trimmed surface exceeded 16384 points")
        us = [bu[k] + (bu[k + 1] - bu[k]) * float(t) / float(subU)
              for k in range(len(bu) - 1) for t in range(subU)]
        vs = [bv[k] + (bv[k + 1] - bv[k]) * float(t) / float(subV)
              for k in range(len(bv) - 1) for t in range(subV)]
        grid = [[ev(u, v) for v in vs] for u in us]
        need = False
        half = 0.5 * tol
        for i in range(nU):
            if need:
                break
            in_ = (i + 1) % nU
            ui, un = us[i], (us[i + 1] if i + 1 < nU else bu[-1])
            um = 0.5 * (ui + un)
            for j in range(nV):
                jn = (j + 1) % nV
                vj, vn = vs[j], (vs[j + 1] if j + 1 < nV else bv[-1])
                vm = 0.5 * (vj + vn)
                p00, p10 = grid[i][j], grid[in_][j]
                p11, p01 = grid[in_][jn], grid[i][jn]
                if (dev(ev(um, vm), [(p00[t] + p10[t] + p11[t] + p01[t]) * 0.25
                                     for t in range(3)]) > half
                    or dev(ev(um, vj), [(p00[t] + p10[t]) * 0.5
                                        for t in range(3)]) > half
                    or dev(ev(um, vn), [(p01[t] + p11[t]) * 0.5
                                        for t in range(3)]) > half
                    or dev(ev(ui, vm), [(p00[t] + p01[t]) * 0.5
                                        for t in range(3)]) > half
                    or dev(ev(un, vm), [(p10[t] + p11[t]) * 0.5
                                        for t in range(3)]) > half):
                    need = True
                    break
        if not need:
            return subU, subV
        subU *= 2
        subV *= 2


def _trim_stations(breaks, sub, lo, hi):
    out = []
    for k in range(len(breaks) - 1):
        if breaks[k + 1] < lo - 1e-12 or breaks[k] > hi + 1e-12:
            continue
        for t in range(sub):
            x = breaks[k] + (breaks[k + 1] - breaks[k]) * float(t) / float(sub)
            if lo - 1e-12 <= x <= hi + 1e-12:
                out.append(max(lo, min(hi, x)))
    if hi >= breaks[-1] - 1e-12:
        out.append(hi)
    if not out or abs(out[0] - lo) > 1e-12:
        out.insert(0, lo)
    if abs(out[-1] - hi) > 1e-12:
        out.append(hi)
    return out


def trimmed_surface_expect(patches, tol):
    """Mirror of trimmed patch tessellation: global subdivisions, per-patch
    station grids, outer minus inner rectangle clipping and tolerance welding."""
    spec = _TRIM_SPEC
    net = spec["net"]
    ku = bspline_knots(spec["ku"], spec["mu"])
    kv = bspline_knots(spec["kv"], spec["mv"])
    bu = _surf_breaks(ku, spec["pu"], len(net))
    bv = _surf_breaks(kv, spec["pv"], len(net[0]))
    subU, subV = _trim_subdivisions(tol)
    all_tris = []
    for patch in patches:
        o = patch["outer"]
        holes = patch.get("holes", [])
        us = _trim_stations(bu, subU, o[0], o[1])
        vs = _trim_stations(bv, subV, o[2], o[3])
        grid = [[_trim_eval(u, v) for v in vs] for u in us]
        for i in range(len(us) - 1):
            um = 0.5 * (us[i] + us[i + 1])
            for j in range(len(vs) - 1):
                vm = 0.5 * (vs[j] + vs[j + 1])
                if any(h[0] < um < h[1] and h[2] < vm < h[3] for h in holes):
                    continue
                a, b = grid[i][j], grid[i + 1][j]
                c, d = grid[i + 1][j + 1], grid[i][j + 1]
                pC = _trim_eval(um, vm)
                du = (us[i + 1] - us[i]) * 1e-3
                dv = (vs[j + 1] - vs[j]) * 1e-3
                target = cross(sub(_trim_eval(um + du, vm), pC),
                               sub(_trim_eval(um, vm + dv), pC))
                for t in ((a, b, c), (a, c, d)):
                    if dot(cross(sub(t[1], t[0]), sub(t[2], t[0])), target) < 0:
                        all_tris.append((t[0], t[2], t[1]))
                    else:
                        all_tris.append(t)

    def llround(x):
        return int(math.floor(x + 0.5)) if x >= 0 else int(math.ceil(x - 0.5))

    area = 0.0
    vol = 0.0
    keys = set()
    for a, b, c in all_tris:
        cr = cross(sub(b, a), sub(c, a))
        area += 0.5 * math.sqrt(dot(cr, cr))
        vol += dot(a, cross(b, c)) / 6.0
        for p in (a, b, c):
            keys.add(tuple(llround(p[t] / tol) for t in range(3)))
    return {"subU": subU, "subV": subV, "tris": len(all_tris),
            "points": len(keys), "area": area, "volume": vol}


def add_trimmed_surface(sb, patches, bad=None):
    """Write a CLOSED_SHELL of trimmed faces on the shared 'tube' surface.
    Each patch is {'outer': (u0,u1,v0,v1), 'holes': [...]} with knot-aligned
    coordinates. `bad` injects one of: 'nonrect', 'unaligned', 'hole_outside',
    'holes_overlap', 'no_pcurve', 'bad_curve2d', 'plain_edge', 'c3d_off'."""
    s = sb.s
    net = _trim_net()
    spec = _TRIM_SPEC
    rows = []
    for row in net:
        refs = [s.add("CARTESIAN_POINT('',%s)" % fvec(p)) for p in row]
        rows.append("(%s)" % ",".join("#%d" % r for r in refs))
    ctrl = "(%s)" % ",".join(rows)
    surf = s.add(
        "B_SPLINE_SURFACE_WITH_KNOTS('',%d,%d,%s,.UNSPECIFIED.,.T.,.T.,.F.,"
        "(%s),(%s),(%s),(%s),.UNSPECIFIED.)"
        % (spec["pu"], spec["pv"], ctrl,
           ",".join(str(m) for m in spec["mu"]),
           ",".join(str(m) for m in spec["mv"]),
           ",".join(fnum(k) for k in spec["ku"]),
           ",".join(fnum(k) for k in spec["kv"])))

    def side_entities(uv0, uv1, axis, fixed, lo, hi, shift=0.0):
        cps, knots, mults = _trim_iso_controls(axis, fixed, lo, hi)
        cps = [(x, y, z + shift) for (x, y, z) in cps]
        refs = [s.add("CARTESIAN_POINT('',%s)" % fvec(p)) for p in cps]
        ctxt = "(%s)" % ",".join("#%d" % r for r in refs)
        c3d = s.add(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,%s,.UNSPECIFIED.,.F.,.F.,"
            "(%s),(%s),.UNSPECIFIED.)"
            % (ctxt, ",".join(str(m) for m in mults),
               ",".join(fnum(k) for k in knots)))
        p0 = s.add("CARTESIAN_POINT('',(%s,%s))" % (fnum(uv0[0]), fnum(uv0[1])))
        du, dv = uv1[0] - uv0[0], uv1[1] - uv0[1]
        if bad == "nonrect":
            dv += 0.25
        d2 = s.add("DIRECTION('',(%s,%s))" % (fnum(du), fnum(dv)))
        v2 = s.add("VECTOR('',#%d,1.)" % d2)
        c2d = s.add("LINE('',#%d,#%d)" % (p0, v2))
        if bad == "bad_curve2d":
            q0 = s.add("CARTESIAN_POINT('',(%s,%s))" % (fnum(uv0[0]), fnum(uv0[1])))
            q1 = s.add("CARTESIAN_POINT('',(%s,%s))"
                       % (fnum(0.5 * (uv0[0] + uv1[0])),
                          fnum(0.5 * (uv0[1] + uv1[1]))))
            q2 = s.add("CARTESIAN_POINT('',(%s,%s))" % (fnum(uv1[0]), fnum(uv1[1])))
            c2d = s.add("B_SPLINE_CURVE_WITH_KNOTS('',2,(#%d,#%d,#%d),"
                        ".UNSPECIFIED.,.F.,.F.,(3,3),(0,1),.UNSPECIFIED.)"
                        % (q0, q1, q2))
        if bad == "unaligned":
            pa = _trim_eval(*uv0)
            pb = _trim_eval(uv0[0] + du, uv0[1] + dv)
            p_s = s.add("CARTESIAN_POINT('',%s)" % fvec(pa))
            dd = [pb[t] - pa[t] for t in range(3)]
            v_s = s.add("VECTOR('',#%d,%s)"
                        % (s.add("DIRECTION('',(%s,%s,%s))"
                                 % (fnum(dd[0]), fnum(dd[1]), fnum(dd[2]))),
                           fnum(_mag3(dd))))
            c3d = s.add("LINE('',#%d,#%d)" % (p_s, v_s))
        if bad == "c3d_off":
            off = s.add("CARTESIAN_POINT('',%s)"
                        % fvec((cps[0][0] + 0.5, cps[0][1], cps[0][2])))
            vec = s.add("VECTOR('',#%d,1.)"
                        % s.add("DIRECTION('',(%s,%s,%s))"
                                % (fnum(cps[-1][0] - cps[0][0]),
                                   fnum(cps[-1][1] - cps[0][1]),
                                   fnum(cps[-1][2] - cps[0][2]))))
            c3d = s.add("LINE('',#%d,#%d)" % (off, vec))
        pc = s.add("PCURVE('',#%d,#%d)" % (surf, c2d))
        if bad == "no_pcurve":
            other = s.add("CARTESIAN_POINT('',(0.,0.))")
            pc = s.add("PCURVE('',#%d,#%d)" % (other, c2d))
        assoc = "(#%d)" % pc
        sc = s.add("SURFACE_CURVE('',#%d,%s,.PCURVE_S1.)" % (c3d, assoc))
        if bad == "plain_edge":
            sc = c3d
        return sc

    def bound_loop(rect, is_outer, first=False):
        u0, u1, v0, v1 = rect
        if bad == "unaligned" and is_outer:
            u0 += 0.5
        corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        oes = []
        for k in range(4):
            a, b = corners[k], corners[(k + 1) % 4]
            axis = "u" if abs(a[1] - b[1]) < 1e-12 else "v"
            fixed = int(round(a[1] if axis == "u" else a[0]))
            lo, hi = (a[0], b[0]) if axis == "u" else (a[1], b[1])
            lo, hi = min(lo, hi), max(lo, hi)
            sc = side_entities(a, b, axis, fixed, lo, hi)
            pa = _trim_eval(*a)
            pb = _trim_eval(*b)
            va = s.add("VERTEX_POINT('',#%d)" % s.add("CARTESIAN_POINT('',%s)" % fvec(pa)))
            vb = s.add("VERTEX_POINT('',#%d)" % s.add("CARTESIAN_POINT('',%s)" % fvec(pb)))
            ec = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (va, vb, sc))
            oes.append(s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec))
        loop = s.add("EDGE_LOOP('',(%s))" % ",".join("#%d" % o for o in oes))
        return s.add("FACE_OUTER_BOUND('',#%d,.T.)" % (loop,) if is_outer
                     else "FACE_BOUND('',#%d,.T.)" % (loop,))

    faces = []
    for idx, patch in enumerate(patches):
        holes = list(patch.get("holes", []))
        if bad == "hole_outside" and idx == 0:
            holes = [(2.0, 4.0, 2.0, 4.0)]
        if bad == "holes_overlap" and idx == 0:
            holes = [(1.0, 3.0, 1.0, 3.0), (2.0, 3.0, 2.0, 3.0)]
        bounds = [bound_loop(patch["outer"], True)]
        bounds += [bound_loop(h, False) for h in holes]
        faces.append(s.add("ADVANCED_FACE('',(%s),#%d,.T.)"
                           % (",".join("#%d" % b for b in bounds), surf)))
    return sb.solid(faces)


# --------------------------------------------------- 5.746 revolved B-spline generator reference
# (control points (r,0,z) in the x-z axial half-plane, distinct knots,
# multiplicities, optional rational weights)
REVSURF_SPECS = {
    "quad": ([(1.1, 0.0, 0.0), (1.0, 0.0, 0.5), (1.2, 0.0, 1.0)],
             [0.0, 1.0], [3, 3], None),
    "ratquad": ([(1.1, 0.0, 0.0), (1.0, 0.0, 0.5), (1.2, 0.0, 1.0)],
                [0.0, 1.0], [3, 3], [1.0, 1.5, 1.0]),
}


def rev_bspline_expect(kind, tol):
    """Mirror of the B-spline-generator revolution: adaptive meridian stations
    times the cap circle angular count at the larger endpoint radius."""
    ctrl, knots, mults, weights = REVSURF_SPECS[kind]
    ek = bspline_knots(knots, mults)
    stations = bspline_sample(ctrl, ek, 2, tol, weights)
    zs = [p[2] for p in stations]
    rs = [p[0] for p in stations]
    c = tol / max(rs[0], rs[-1])
    tmax = 2.0 * math.acos(max(-1.0, 1.0 - c)) if c < 2.0 else math.pi
    n = max(1, min(4096, math.ceil(2.0 * math.pi / tmax)))
    tris = []
    for j in range(len(stations) - 1):
        for k in range(n):
            tk = 2.0 * math.pi * k / n
            tj = 2.0 * math.pi * (k + 1) / n
            b0 = [rs[j] * math.cos(tk), rs[j] * math.sin(tk), zs[j]]
            b1 = [rs[j] * math.cos(tj), rs[j] * math.sin(tj), zs[j]]
            t0 = [rs[j + 1] * math.cos(tk), rs[j + 1] * math.sin(tk), zs[j + 1]]
            t1 = [rs[j + 1] * math.cos(tj), rs[j + 1] * math.sin(tj), zs[j + 1]]
            tris.append((b0, b1, t1))
            tris.append((b0, t1, t0))
    # two planar n-gon caps (fan triangulation of the convex polygon,
    # outward -z at the bottom and +z at the top)
    for rad, zc, nz in ((rs[0], zs[0], -1.0), (rs[-1], zs[-1], 1.0)):
        ring = [[rad * math.cos(2.0 * math.pi * k / n),
                 rad * math.sin(2.0 * math.pi * k / n), zc] for k in range(n)]
        for j in range(1, n - 1):
            a, b, cpt = ring[0], ring[j], ring[j + 1]
            if dot(cross(sub(b, a), sub(cpt, a)), [0, 0, nz]) < 0:
                b, cpt = cpt, b
            tris.append((a, b, cpt))
    area = 0.0
    vol = 0.0
    for a, b, cpt in tris:
        cr = cross(sub(b, a), sub(cpt, a))
        area += 0.5 * math.sqrt(dot(cr, cr))
        vol += dot(a, cross(b, cpt)) / 6.0
    return {"stations": len(stations), "n": n, "tris": len(tris),
            "points": n * len(stations), "area": area, "volume": vol}


def add_revolved_bspline(sb, kind="quad", bad=None):
    """Solid with two planar circular caps + a SURFACE_OF_REVOLUTION whose
    swept_curve is a B-spline (or rational complex entity) meridian generator,
    closed by two seam B-spline copies of the generator. `bad` injects a
    rejection: 'skew' lifts a control point off the axial plane, 'axis' crosses
    the revolution axis, 'bulge' pushes the meridian radius past the cap radii,
    'nonmonotone' bends the axial coordinate back, 'seam' shifts a seam curve."""
    ctrl, knots, mults, weights = REVSURF_SPECS[kind]
    ctrl = [list(p) for p in ctrl]
    w = list(weights) if weights is not None else None
    if bad == "skew":
        ctrl[1][1] = 0.3
    if bad == "axis":
        ctrl[1][0] = -0.5
    if bad == "bulge":
        ctrl[1][0] = 2.0
    if bad == "nonmonotone":
        ctrl[1][2] = 1.5
    rev_ctrl = [list(p) for p in reversed(ctrl)]
    rev_w = list(reversed(w)) if w is not None else None
    if bad == "seam":
        rev_ctrl[1][0] += 0.5
    s = sb.s
    z0, z1 = ctrl[0][2], ctrl[-1][2]
    r0, r1 = ctrl[0][0], ctrl[-1][0]
    xdir = s.add("DIRECTION('',(1.,0.,0.))")
    zdir = s.add("DIRECTION('',(0.,0.,1.))")
    orig0 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z0)))
    orig1 = s.add("CARTESIAN_POINT('',%s)" % fvec((0, 0, z1)))
    ax0 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig0, zdir, xdir))
    ax1 = s.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (orig1, zdir, xdir))
    plane0 = s.add("PLANE('',#%d)" % ax0)
    plane1 = s.add("PLANE('',#%d)" % ax1)
    p0 = s.add("CARTESIAN_POINT('',%s)" % fvec((r0, 0, z0)))
    p1 = s.add("CARTESIAN_POINT('',%s)" % fvec((r1, 0, z1)))
    v0 = s.add("VERTEX_POINT('',#%d)" % p0)
    v1 = s.add("VERTEX_POINT('',#%d)" % p1)
    circ0 = s.add("CIRCLE('',#%d,%s)" % (ax0, fnum(r0)))
    circ1 = s.add("CIRCLE('',#%d,%s)" % (ax1, fnum(r1)))
    ec0 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v0, circ0))
    ec1 = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v1, circ1))
    oe0 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oe1 = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    loop0 = s.add("EDGE_LOOP('',(#%d))" % oe0)
    loop1 = s.add("EDGE_LOOP('',(#%d))" % oe1)
    b0 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop0)
    b1 = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop1)
    f0 = s.add("ADVANCED_FACE('',(#%d),#%d,.F.)" % (b0, plane0))
    f1 = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (b1, plane1))
    mtxt = ",".join("%d" % m for m in mults)
    ktxt = ",".join(fnum(k) for k in knots)

    def curve_entity(cpts, ww):
        refs = [s.add("CARTESIAN_POINT('',%s)" % fvec(p)) for p in cpts]
        ctext = "(%s)" % ",".join("#%d" % r for r in refs)
        if ww is None:
            return s.add(
                "B_SPLINE_CURVE_WITH_KNOTS('',2,%s,.UNSPECIFIED.,.F.,.F.,"
                "(%s),(%s),.UNSPECIFIED.)" % (ctext, mtxt, ktxt))
        wtxt = ",".join(fnum(wv) for wv in ww)
        return s.add(
            "( BOUNDED_CURVE() B_SPLINE_CURVE(2,%s,.UNSPECIFIED.,.F.,.F.)"
            " B_SPLINE_CURVE_WITH_KNOTS((%s),(%s),.UNSPECIFIED.) CURVE()"
            " GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((%s))"
            " REPRESENTATION_ITEM('') )" % (ctext, mtxt, ktxt, wtxt))

    gen = curve_entity(ctrl, w)
    gen_rev = curve_entity(rev_ctrl, rev_w)
    ecU = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v0, v1, gen))
    ecD = s.add("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (v1, v0, gen_rev))
    aq = s.add("CARTESIAN_POINT('',(0.,0.,0.))")
    axis1 = s.add("AXIS1_PLACEMENT('',#%d,#%d)" % (aq, zdir))
    surf = s.add("SURFACE_OF_REVOLUTION('',#%d,#%d)" % (gen, axis1))
    oeT = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec1)
    oeD = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecD)
    oeB = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ec0)
    oeU = s.add("ORIENTED_EDGE('',*,*,#%d,.T.)" % ecU)
    loop = s.add("EDGE_LOOP('',(#%d,#%d,#%d,#%d))" % (oeT, oeD, oeB, oeU))
    bnd = s.add("FACE_OUTER_BOUND('',#%d,.T.)" % loop)
    fl = s.add("ADVANCED_FACE('',(#%d),#%d,.T.)" % (bnd, surf))
    return sb.solid([f0, f1, fl])


# --------------------------------------------------- 5.749 STEP assembly reference
def _asm_basis(xdir, zdir):
    """Right-handed orthonormal frame (ex, ey, ez) from x and z directions."""
    z = unit(zdir)
    x = unit(sub(xdir, [c * dot(xdir, z) for c in z]))
    return x, cross(z, x), z


def _asm_frame(st, origin, xdir, zdir):
    ex, ey, ez = _asm_basis(xdir, zdir)
    op = st.add("CARTESIAN_POINT('',%s)" % fvec(origin))
    dz = st.add("DIRECTION('',%s)" % fvec(ez))
    dx = st.add("DIRECTION('',%s)" % fvec(ex))
    return st.add("AXIS2_PLACEMENT_3D('',#%d,#%d,#%d)" % (op, dz, dx))


def _asm_llround(x):
    """Mirror of C++ std::llround (ties away from zero)."""
    return int(math.floor(x + 0.5)) if x >= 0 else int(math.ceil(x - 0.5))


def assembly_expect(xforms, tol=1e-9):
    """Independent mirror of N placed instances of the [0,2]x[0,1]x[0,1] box."""
    box = [(x, y, z) for x in (0.0, 2.0) for y in (0.0, 1.0) for z in (0.0, 1.0)]
    pts = []
    placed = 0
    ident = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    for origin, ex, ey, ez in xforms:
        if tuple(origin) != (0.0, 0.0, 0.0) or (tuple(ex), tuple(ey), tuple(ez)) != ident:
            placed += 1
        for v in box:
            pts.append([origin[i] + ex[i] * v[0] + ey[i] * v[1] + ez[i] * v[2]
                        for i in range(3)])
    grid = {tuple(_asm_llround(c / tol) for c in p) for p in pts}
    n = len(xforms)
    # All instances share one CLOSED_SHELL topology, so distinct EDGE_CURVE /
    # VERTEX_POINT entity counts stay at 12 / 8 while triangle count scales.
    return {
        "solids": n, "faces": 6 * n, "edges": 12, "vertices": 8,
        "triangles": 12 * n, "tris": 12 * n, "points": len(grid),
        "placed": placed, "area": 10.0 * n, "volume": 2.0 * n,
        "bmin": [min(p[i] for p in pts) for i in range(3)],
        "bmax": [max(p[i] for p in pts) for i in range(3)],
    }


def _asm_add_usage(st, rep_parent, rep_child, frame_parent, frame_child, bad=None):
    """Write one NAUO + IDT + RRWT chain linking two representations."""
    pd_parent = None
    pd_child = None
    # Look up the product definitions owning the two representations.
    shape_to_pd = {}
    rep_to_pd = {}
    for line in st.lines:
        m = re.match(r"#(\d+) = PRODUCT_DEFINITION_SHAPE\('','',#(\d+)\);", line)
        if m:
            shape_to_pd[int(m.group(1))] = int(m.group(2))
        m = re.match(r"#(\d+) = SHAPE_DEFINITION_REPRESENTATION\('','',#(\d+),#(\d+)\);",
                     line)
        if m:
            rep_to_pd[int(m.group(3))] = shape_to_pd.get(int(m.group(2)))
    pd_parent = rep_to_pd[rep_parent]
    pd_child = rep_to_pd.get(rep_child, pd_parent)
    if bad == "nauo_links":
        st.add("NEXT_ASSEMBLY_USAGE_OCCURRENCE('bad','','',#%d,'x')" % pd_parent)
    else:
        st.add("NEXT_ASSEMBLY_USAGE_OCCURRENCE('u','','',#%d,#%d)"
               % (pd_parent, pd_child))
    if bad == "no_idt":
        return
    t1, t2 = frame_parent, frame_child
    if bad == "nonframe":
        t2 = next(int(m.group(1)) for line in st.lines
                  for m in [re.match(r"#(\d+) = CARTESIAN_POINT\(", line)] if m)
    idt = st.add("ITEM_DEFINED_TRANSFORMATION('','',#%d,#%d)" % (t1, t2))
    op = idt
    if bad == "no_rrwt_op":
        op = t2
    st.add("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
           "('','',#%d,#%d,#%d)" % (rep_parent, rep_child, op))


def add_assembly(st, places, bad=None, extra_root=False):
    """
    AP214/AP210 assembly with N instances of one shared B-rep box [0,2]x[0,1]x[0,1].
    `places`: list of (origin, xdir, zdir) describing each child frame in root coords.
    """
    sb = SolidBuilder(st)
    proto = add_box(sb, (0, 0, 0), (2, 1, 1))
    shell = int(re.search(r"MANIFOLD_SOLID_BREP\('solid',#(\d+)\)",
                          st.lines[proto - 1]).group(1))
    ctx = st.add("GEOMETRIC_REPRESENTATION_CONTEXT(3)")
    prod_a = st.add("PRODUCT('assembly','assembly','',())")
    pdf_a = st.add("PRODUCT_DEFINITION_FORMATION('','',#%d)" % prod_a)
    pd_a = st.add("PRODUCT_DEFINITION('design','',#%d,#%d)" % (pdf_a, ctx))
    shape_a = st.add("PRODUCT_DEFINITION_SHAPE('','',#%d)" % pd_a)
    f_ident = _asm_frame(st, (0, 0, 0), (1, 0, 0), (0, 0, 1))
    rep_a = st.add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#%d),#%d)"
                   % (f_ident, ctx))
    st.add("SHAPE_DEFINITION_REPRESENTATION('','',#%d,#%d)" % (shape_a, rep_a))
    if extra_root:
        # A second root above pd_a so a child->root back edge forms a cycle.
        pd_r = st.add("PRODUCT_DEFINITION('root','',#%d,#%d)" % (pdf_a, ctx))
        sh_r = st.add("PRODUCT_DEFINITION_SHAPE('','',#%d)" % pd_r)
        rep_r = st.add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#%d),#%d)"
                       % (f_ident, ctx))
        st.add("SHAPE_DEFINITION_REPRESENTATION('','',#%d,#%d)" % (sh_r, rep_r))
        st.add("NEXT_ASSEMBLY_USAGE_OCCURRENCE('top','','',#%d,#%d)"
               % (pd_r, pd_a))
        idt_r = st.add("ITEM_DEFINED_TRANSFORMATION('','',#%d,#%d)"
                       % (f_ident, f_ident))
        st.add("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
               "('','',#%d,#%d,#%d)" % (rep_r, rep_a, idt_r))
    prod_p = st.add("PRODUCT('part','part','',())")
    pdf_p = st.add("PRODUCT_DEFINITION_FORMATION('','',#%d)" % prod_p)
    first_pd = None
    first_rep = None

    for i, (org, xdir, zdir) in enumerate(places):
        sid = proto if i == 0 else st.add("MANIFOLD_SOLID_BREP('solid',#%d)" % shell)
        items = "(#%d)" % sid
        if bad == "rep_place" and i == 0:
            fp = _asm_frame(st, (0, 0, 3), (1, 0, 0), (0, 0, 1))
            items = "(#%d,#%d)" % (sid, fp)
        rep_i = st.add("ADVANCED_BREP_SHAPE_REPRESENTATION('',%s,#%d)" % (items, ctx))
        pd_i = st.add("PRODUCT_DEFINITION('usage','',#%d,#%d)" % (pdf_p, ctx))
        shape_i = None if bad == "no_pd_shape" else st.add(
            "PRODUCT_DEFINITION_SHAPE('','',#%d)" % pd_i)
        if shape_i is not None:
            sdr = ("('','',#%d,#%d)" % (rep_i, shape_i)) if bad == "bad_sdr" else (
                "('','',#%d,#%d)" % (shape_i, rep_i))
            st.add("SHAPE_DEFINITION_REPRESENTATION" + sdr)
        frame_i = _asm_frame(st, org, xdir, zdir)
        if i == 0:
            first_pd, first_rep = pd_i, rep_i
        if bad in ("bad_sdr", "no_pd_shape"):
            # Keep the NAUO/IDT/RRWT chain valid so the importer reaches the
            # specific malformed SHAPE_DEFINITION_REPRESENTATION / shape check.
            st.add("NEXT_ASSEMBLY_USAGE_OCCURRENCE('u','','',#%d,#%d)"
                   % (pd_a, pd_i))
            idt_i = st.add("ITEM_DEFINED_TRANSFORMATION('','',#%d,#%d)"
                           % (f_ident, frame_i))
            st.add("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
                   "('','',#%d,#%d,#%d)" % (rep_a, rep_i, idt_i))
        else:
            _asm_add_usage(st, rep_a, rep_i, f_ident, frame_i, bad=bad)
        if bad == "conflict" and i == 0:
            frame_alt = _asm_frame(st, (0, 0, 7), (1, 0, 0), (0, 0, 1))
            _asm_add_usage(st, rep_a, rep_i, f_ident, frame_alt)
    if bad == "orphan":
        st.add("MANIFOLD_SOLID_BREP('solid',#%d)" % shell)
    if bad == "cycle":
        # Back edge from the first child PD to the root PD.
        st.add("NEXT_ASSEMBLY_USAGE_OCCURRENCE('back','','',#%d,#%d)"
               % (first_pd, pd_a))
        idt = st.add("ITEM_DEFINED_TRANSFORMATION('','',#%d,#%d)"
                     % (f_ident, f_ident))
        st.add("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
               "('','',#%d,#%d,#%d)" % (first_rep, rep_a, idt))


def add_nested_assembly(st, sub_place, places, bad=None):
    """Two-level assembly: root -> subassembly -> N shared box occurrences."""
    sb = SolidBuilder(st)
    proto = add_box(sb, (0, 0, 0), (2, 1, 1))
    shell = int(re.search(r"MANIFOLD_SOLID_BREP\('solid',#(\d+)\)",
                          st.lines[proto - 1]).group(1))
    ctx = st.add("GEOMETRIC_REPRESENTATION_CONTEXT(3)")
    prod = st.add("PRODUCT('root','root','',())")
    pdf = st.add("PRODUCT_DEFINITION_FORMATION('','',#%d)" % prod)
    pd_root = st.add("PRODUCT_DEFINITION('design','',#%d,#%d)" % (pdf, ctx))
    sh_root = st.add("PRODUCT_DEFINITION_SHAPE('','',#%d)" % pd_root)
    f_ident = _asm_frame(st, (0, 0, 0), (1, 0, 0), (0, 0, 1))
    rep_root = st.add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#%d),#%d)"
                      % (f_ident, ctx))
    st.add("SHAPE_DEFINITION_REPRESENTATION('','',#%d,#%d)" % (sh_root, rep_root))

    pd_sub = st.add("PRODUCT_DEFINITION('sub','',#%d,#%d)" % (pdf, ctx))
    sh_sub = st.add("PRODUCT_DEFINITION_SHAPE('','',#%d)" % pd_sub)
    rep_sub = st.add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#%d),#%d)"
                     % (f_ident, ctx))
    st.add("SHAPE_DEFINITION_REPRESENTATION('','',#%d,#%d)" % (sh_sub, rep_sub))
    org, xdir, zdir = sub_place
    f_sub = _asm_frame(st, org, xdir, zdir)
    _asm_add_usage(st, rep_root, rep_sub, f_ident, f_sub, bad=bad)

    for i, (corg, cxdir, czdir) in enumerate(places):
        sid = proto if i == 0 else st.add("MANIFOLD_SOLID_BREP('solid',#%d)" % shell)
        rep_i = st.add("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#%d),#%d)"
                       % (sid, ctx))
        pd_i = st.add("PRODUCT_DEFINITION('leaf','',#%d,#%d)" % (pdf, ctx))
        sh_i = st.add("PRODUCT_DEFINITION_SHAPE('','',#%d)" % pd_i)
        st.add("SHAPE_DEFINITION_REPRESENTATION('','',#%d,#%d)" % (sh_i, rep_i))
        f_leaf = _asm_frame(st, corg, cxdir, czdir)
        _asm_add_usage(st, rep_sub, rep_i, f_ident, f_leaf, bad=bad)


def main():
    brep = os.path.abspath(sys.argv[1])
    repair = os.path.abspath(sys.argv[2])
    work = tempfile.mkdtemp(prefix="chflow_brep_")
    fails = []

    def check(name, cond, detail=""):
        print("%s %s %s" % ("ok:  " if cond else "FAIL:", name, detail))
        if not cond:
            fails.append(name)

    def run_brep(step_path, tag, extra="", tol="1e-9", out="out.stl", raw_dict=None):
        d = os.path.join(work, tag)
        os.makedirs(d, exist_ok=True)
        case = raw_dict if raw_dict is not None else (
            "brepImport\n{\n    input \"%s\";\n    output \"%s\";\n"
            "    tolerance %s;\n%s}\n" % (step_path, out, tol, extra))
        with open(os.path.join(d, "case.dict"), "w") as f:
            f.write(case)
        r = subprocess.run([brep, "case.dict"], cwd=d, capture_output=True,
                           text=True)
        return r, d

    def parse_out(out):
        m = re.search(r"brepImport: input (\S+) solids (\d+) faces (\d+) edges "
                      r"(\d+) vertices (\d+) triangles (\d+)", out)
        g = re.search(r"brepImport: geometry points (\d+) area (\S+) volume "
                      r"(\S+) bboxMin \((\S+) (\S+) (\S+)\) bboxMax \((\S+) (\S+) "
                      r"(\S+)\)", out)
        if not m or not g:
            return None
        return {
            "solids": int(m.group(2)), "faces": int(m.group(3)),
            "edges": int(m.group(4)), "vertices": int(m.group(5)),
            "triangles": int(m.group(6)), "points": int(g.group(1)),
            "area": float(g.group(2)), "volume": float(g.group(3)),
            "bmin": [float(g.group(i)) for i in (4, 5, 6)],
            "bmax": [float(g.group(i)) for i in (7, 8, 9)],
        }

    def check_repair(stl, tag, expvol, exparea, exptris, rel=1e-9):
        d = os.path.join(work, tag + "_repair")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "case.dict"), "w") as f:
            f.write("stlRepair\n{\n    input \"%s\";\n    tolerance 1e-9;\n}\n" % stl)
        r = subprocess.run([repair, "case.dict"], cwd=d, capture_output=True,
                           text=True)
        out = r.stdout
        m = re.search(r"trianglesOut (\d+) .* area (\S+) volume (\S+)", out)
        c = re.search(r"result closed (\d+) watertight (\d+)", out)
        ok = (r.returncode == 0 and m and c and int(c.group(1)) == 1
              and int(c.group(2)) == 1 and int(m.group(1)) == exptris
              and abs(float(m.group(3)) - expvol) <= rel * max(abs(expvol), 1.0)
              and abs(float(m.group(2)) - exparea) <= rel * max(abs(exparea), 1.0))
        check(tag + ": stl-repair closed, watertight, volume/area/tris match",
              ok, "" if ok else (out[-400:] + r.stderr[-300:]))

    # ---------------------------------------------------------- A unit cube
    st = Step()
    sb = SolidBuilder(st)
    add_box(sb, (0, 0, 0), (1, 1, 1))
    pa = write(work, "cube.step", st.text())
    r, d = run_brep(pa, "A")
    check("A: cube exits 0", r.returncode == 0, r.stderr[-300:])
    o = parse_out(r.stdout)
    check("A: cube report parsed", o is not None)
    if o:
        check("A: counts 1/6/12/8/12/8",
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 6, 12, 8, 12, 8), str(o))
        check("A: area 6", abs(o["area"] - 6.0) < 1e-9, str(o["area"]))
        check("A: volume 1", abs(o["volume"] - 1.0) < 1e-9, str(o["volume"]))
        check("A: bbox (0,0,0)-(1,1,1)",
              max(abs(c) for c in o["bmin"]) < 1e-12
              and max(abs(c - 1.0) for c in o["bmax"]) < 1e-12)
    check_repair(os.path.join(d, "out.stl"), "A", 1.0, 6.0, 12)

    # ---------------------------------------------------------- B translated box
    st = Step()
    sb = SolidBuilder(st)
    add_box(sb, (2, -1, 0.25), (3, 0.5, 1.25))  # 1 x 1.5 x 1
    pb = write(work, "box.step", st.text())
    r, d = run_brep(pb, "B")
    o = parse_out(r.stdout)
    check("B: box exits 0 and parsed", r.returncode == 0 and o is not None,
          r.stderr[-300:])
    if o:
        check("B: volume 1.5", abs(o["volume"] - 1.5) < 1e-9, str(o["volume"]))
        check("B: area 8", abs(o["area"] - 8.0) < 1e-9, str(o["area"]))
        check("B: bbox shifted",
              o["bmin"] == [2.0, -1.0, 0.25] and o["bmax"] == [3.0, 0.5, 1.25],
              str((o["bmin"], o["bmax"])))
    check_repair(os.path.join(d, "out.stl"), "B", 1.5, 8.0, 12)

    # ---------------------------------------------------------- C L-prism
    st = Step()
    sb = SolidBuilder(st)
    add_lprism(sb)
    pc = write(work, "lprism.step", st.text())
    r, d = run_brep(pc, "C")
    o = parse_out(r.stdout)
    check("C: L-prism exits 0 and parsed", r.returncode == 0 and o is not None,
          r.stderr[-300:])
    if o:
        check("C: counts 1/8/18/12/20",
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"]) == (1, 8, 18, 12, 20), str(o))
        check("C: concave volume 3", abs(o["volume"] - 3.0) < 1e-9,
              str(o["volume"]))
        check("C: area 14", abs(o["area"] - 14.0) < 1e-9, str(o["area"]))
    check_repair(os.path.join(d, "out.stl"), "C", 3.0, 14.0, 20)

    # ---------------------------------------------------------- D flipped
    st = Step()
    sb = SolidBuilder(st)
    add_box(sb, (0, 0, 0), (1, 1, 1), flip=True)
    pd = write(work, "flip.step", st.text())
    r, d = run_brep(pd, "D")
    o = parse_out(r.stdout)
    check("D: flipped-convention cube exits 0", r.returncode == 0 and o is not None,
          r.stderr[-300:])
    if o:
        check("D: volume still +1", abs(o["volume"] - 1.0) < 1e-9,
              str(o["volume"]))
        check("D: area 6", abs(o["area"] - 6.0) < 1e-9, str(o["area"]))
    check_repair(os.path.join(d, "out.stl"), "D", 1.0, 6.0, 12)

    # ---------------------------------------------------------- F cylinder
    st = Step()
    sb = SolidBuilder(st)
    add_cylinder(sb, 1.0, 0.0, 2.0)
    pf = write(work, "cylinder.step", st.text())
    r, d = run_brep(pf, "F", tol="0.05")
    check("F: cylinder exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("F: cylinder report parsed", o is not None)
    if o:
        ratio = 0.05 / 1.0
        n = max(8, min(4096, math.ceil(2.0 * math.pi /
                                         (2.0 * math.acos(1.0 - ratio)))))
        cap_area = 0.5 * n * 1.0 * 1.0 * math.sin(2.0 * math.pi / n)
        side_area = n * (2.0 * 1.0 * math.sin(math.pi / n)) * 2.0
        vol = cap_area * 2.0
        area = 2.0 * cap_area + side_area
        check("F: cylinder counts 1/3/4/2/%d/%d" % (4*n - 4, 2*n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 3, 4, 2, 4*n - 4, 2*n),
              "N=%d %s" % (n, str(o)))
        check("F: polygon-prism volume closed form",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("F: polygon-prism area closed form",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("F: cylindrical face reported",
              ("curved planarFaces 2 cylindricalFaces 1 circleEdges 4" in
               r.stdout),
              r.stdout[-300:])
        check("F: bbox spans z 0..2 with radius 1",
              abs(o["bmin"][2]) < 1e-12 and abs(o["bmax"][2] - 2.0) < 1e-12
              and abs(o["bmax"][0] - 1.0) < 1e-12
              and abs(o["bmin"][0] + 1.0) < 1e-12)
    check_repair(os.path.join(d, "out.stl"), "F", vol, area, 4*n - 4, rel=1e-5)

    # ---------------------------------------------------------- G D-prism (partial arc)
    st = Step()
    sb = SolidBuilder(st)
    add_dprism(sb, 0.0, 1.0)
    pg = write(work, "dprism.step", st.text())
    r, d = run_brep(pg, "G", tol="0.05")
    check("G: half-disc prism exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("G: D-prism report parsed", o is not None)
    if o:
        ratio = 0.05
        n = max(1, min(4096, math.ceil((math.pi) / (2.0 * math.acos(1.0 - ratio)))))
        cap_area = 0.5 * n * math.sin(math.pi / n)  # upper semicircle fan
        side_area = n * (2.0 * math.sin(math.pi / (2 * n))) * 1.0
        vol = cap_area * 1.0
        area = 2.0 * cap_area + side_area + 2.0 * 1.0
        tris = 2 * (n + 1 - 2) + 2 * n + 2  # caps + lateral + flat face
        check("G: D-prism counts 1/4/6/8/%d/%d" % (tris, 2 * (n + 1)),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 4, 6, 8, tris, 2 * (n + 1)), "N=%d %s" % (n, str(o)))
        check("G: partial arc face reported", "planarFaces 3 cylindricalFaces 1" in r.stdout)
        check("G: D-prism half-disc volume closed form",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("G: D-prism area closed form (2 caps + flat + curved)",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
    check_repair(os.path.join(d, "out.stl"), "G", vol, area, tris, rel=1e-5)

    # ---------------------------------------------------------- H cone frustum
    st = Step()
    sb = SolidBuilder(st)
    add_frustum(sb, 1.0, 1.01, 0.0, 1.0)
    ph = write(work, "frustum.step", st.text())
    r, d = run_brep(ph, "H", tol="0.05")
    check("H: cone frustum exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("H: cone frustum report parsed", o is not None)
    if o:
        n0 = max(8, min(4096, math.ceil(2*math.pi/(2*math.acos(1-0.05/1.0)))))
        n1 = max(8, min(4096, math.ceil(2*math.pi/(2*math.acos(1-0.05/1.01)))))
        check("H: frustum N0=N1=10 so rings share vertices", (n0, n1) == (10, 10), "%d %d" % (n0, n1))
        n = max(n0, n1)
        A0 = 0.5 * n * 1.0**2 * math.sin(2*math.pi/n)
        A1 = 0.5 * n * 1.01**2 * math.sin(2*math.pi/n)
        vol = (A0 + A1 + math.sqrt(A0*A1)) / 3.0
        def tri_area(a, b, c):
            u = [b[i]-a[i] for i in range(3)]
            v = [c[i]-a[i] for i in range(3)]
            cr = [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]
            return 0.5 * math.sqrt(sum(x*x for x in cr))
        side = 0.0
        for k in range(n):
            t0a = 2*math.pi*k/n; t1a = 2*math.pi*(k+1)/n
            b0 = [1.0*math.cos(t0a), 1.0*math.sin(t0a), 0.0]
            b1 = [1.0*math.cos(t1a), 1.0*math.sin(t1a), 0.0]
            top0 = [1.01*math.cos(t0a), 1.01*math.sin(t0a), 1.0]
            top1 = [1.01*math.cos(t1a), 1.01*math.sin(t1a), 1.0]
            side += tri_area(b0, b1, top1) + tri_area(b0, top1, top0)
        area = A0 + A1 + side
        tris = 2 * (n - 2) + 2 * n
        check("H: frustum counts 1/3/4/2/%d/%d" % (tris, 2*n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 3, 4, 2, tris, 2*n), str(o))
        check("H: polygonal frustum volume closed form",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("H: polygonal frustum area closed form",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("H: conical face reported",
              ("curved planarFaces 2 cylindricalFaces 1 circleEdges 4" in r.stdout),
              r.stdout[-300:])
    check_repair(os.path.join(d, "out.stl"), "H", vol, area, tris, rel=1e-5)

    # ---------------------------------------------------------- I plate with circular hole
    st = Step()
    sb = SolidBuilder(st)
    add_plate_hole(sb, L=2.0, h=1.0, r=0.5)
    ph = write(work, "plate_hole.step", st.text())
    r, d = run_brep(ph, "I", tol="0.05")
    check("I: plate with circular hole exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("I: plate-hole report parsed", o is not None)
    if o:
        n = max(8, min(4096, math.ceil(2*math.pi/(2*math.acos(1-0.05/0.5)))))
        # arcSegments uses the same chord-sagitta rule without the floor at 8
        n = max(1, min(4096, math.ceil(2*math.pi/(2*math.acos(1-0.05/0.5)))))
        holeA = 0.5 * n * 0.5**2 * math.sin(2*math.pi/n)
        area = 2*(4.0 - holeA) + 8.0 + n*(2*0.5*math.sin(math.pi/n))*1.0
        vol = 4.0 - holeA
        tris = 2 * (4 + n + 2 - 2) + 8 + 2*n
        check("I: N=%d plate-hole counts 1/7/16/12/%d/%d" % (n, tris, 2*(4+n)),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 7, 16, 12, tris, 2*(4+n)), str(o))
        check("I: plate-hole volume closed form",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("I: plate-hole area closed form",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("I: inner-bound hole reported",
              ("curved planarFaces 6 cylindricalFaces 1 circleEdges 4" in r.stdout),
              r.stdout[-300:])
    check_repair(os.path.join(d, "out.stl"), "I", vol, area, tris, rel=1e-5)

    # ---------------------------------------------------------- J multi-solid file
    st = Step()
    sb = SolidBuilder(st)
    add_box(sb, (0, 0, 0), (1, 1, 1))
    add_box(sb, (2, 0, 0), (3, 1, 1))
    ph = write(work, "two_boxes.step", st.text())
    r, d = run_brep(ph, "J", tol="1e-9")
    check("J: two MANIFOLD_SOLID_BREP exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("J: multi-solid report parsed", o is not None)
    if o:
        check("J: two disjoint cubes counts 2/12/24/16/24/16",
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (2, 12, 24, 16, 24, 16), str(o))
        check("J: two cubes volume 2 and area 12",
              abs(o["volume"] - 2.0) < 1e-12 and abs(o["area"] - 12.0) < 1e-12,
              "%r %r" % (o["volume"], o["area"]))
        check("J: two cubes bbox spans x=0..3",
              o["bmin"] == [0.0, 0.0, 0.0] and o["bmax"] == [3.0, 1.0, 1.0],
              "%r %r" % (o["bmin"], o["bmax"]))
    check_repair(os.path.join(d, "out.stl"), "J", 2.0, 12.0, 24, rel=1e-9)

    # ---------------------------------------------------------- K closed sphere
    st = Step()
    sb = SolidBuilder(st)
    add_closed_surface(sb, "sphere", R=1.0)
    ph = write(work, "sphere.step", st.text())
    r, d = run_brep(ph, "K", tol="0.05")
    check("K: closed sphere exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("K: sphere report parsed", o is not None)
    if o:
        thmax = 2*math.acos(1 - 0.05/1.0)
        nLat = max(2, min(4096, math.ceil(math.pi/thmax)))
        nLon = max(3, min(4096, math.ceil(2*math.pi/thmax)))
        def ring(i):
            th = math.pi * i / nLat
            return [[math.sin(th)*math.cos(2*math.pi*j/nLon),
                     math.sin(th)*math.sin(2*math.pi*j/nLon),
                     math.cos(th)] for j in range(nLon)]
        def tri_stats(tris):
            area = 0.0; vol = 0.0
            for a,b,c in tris:
                cr = cross(sub(b,a), sub(c,a))
                area += 0.5*math.sqrt(dot(cr,cr))
                vol += dot(a, cross(b,c))/6.0
            return area, vol
        tris = []
        north = [0.0, 0.0, 1.0]; south = [0.0, 0.0, -1.0]
        r1 = ring(1); rl = ring(nLat-1)
        for j in range(nLon):
            tris.append((north, r1[j], r1[(j+1)%nLon]))
            tris.append((south, rl[j], rl[(j+1)%nLon]))
        for i in range(1, nLat-1):
            ra, rb = ring(i), ring(i+1)
            for j in range(nLon):
                jn = (j+1)%nLon
                tris.append((ra[j], rb[j], rb[jn]))
                tris.append((ra[j], rb[jn], ra[jn]))
        # orient outward from origin
        otris = []
        for a,b,c in tris:
            cen = [(a[k]+b[k]+c[k])/3 for k in range(3)]
            if dot(cross(sub(b,a), sub(c,a)), cen) < 0:
                b, c = c, b
            otris.append((a,b,c))
        exp_area, exp_vol = tri_stats(otris)
        tris_n = 2*nLon*(nLat-1)
        pts_n = nLon*(nLat-1) + 2
        check("K: sphere counts 1/1/0/0/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 1, 0, 0, tris_n, pts_n), str(o))
        check("K: sphere area/volume vs independent triangulation",
              abs(o["area"]-exp_area) < 1e-8 and abs(o["volume"]-exp_vol) < 1e-8,
              "%r %r vs %r %r" % (o["area"], o["volume"], exp_area, exp_vol))
        check("K: sphere closedSurface reported",
              "closedSurface sphericalFaces 1 toroidalFaces 0" in r.stdout)
    check_repair(os.path.join(d, "out.stl"), "K", exp_vol, exp_area, tris_n, rel=1e-5)

    # ---------------------------------------------------------- L closed torus
    st = Step()
    sb = SolidBuilder(st)
    add_closed_surface(sb, "torus", R=1.0, r=0.25)
    ph = write(work, "torus.step", st.text())
    r, d = run_brep(ph, "L", tol="0.05")
    check("L: closed torus exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("L: torus report parsed", o is not None)
    if o:
        def circ_n(rad):
            tmax = 2*math.acos(1 - 0.05/rad) if 0.05/rad < 2 else 2.0
            return max(3, min(4096, math.ceil(2*math.pi/tmax)))
        nMajor = circ_n(1.25); nMinor = circ_n(0.25)
        def tor_pt(i,j):
            u = 2*math.pi*i/nMajor; v = 2*math.pi*j/nMinor
            er = [math.cos(u), math.sin(u), 0.0]
            c = [er[k]*1.0 for k in range(3)]
            return [c[k] + er[k]*0.25*math.cos(v) + ([0,0,1][k])*0.25*math.sin(v)
                    for k in range(3)]
        def tstats(tris):
            area = 0.0; vol = 0.0
            for a,b,c in tris:
                cr = cross(sub(b,a), sub(c,a))
                area += 0.5*math.sqrt(dot(cr,cr))
                vol += dot(a, cross(b,c))/6.0
            return area, vol
        tris = []
        for i in range(nMajor):
            for j in range(nMinor):
                inn = (i+1)%nMajor; jn = (j+1)%nMinor
                tris.append((tor_pt(i,j), tor_pt(inn,j), tor_pt(inn,jn)))
                tris.append((tor_pt(i,j), tor_pt(inn,jn), tor_pt(i,jn)))
        exp_area, exp_vol = tstats(tris)
        tris_n = 2*nMajor*nMinor; pts_n = nMajor*nMinor
        check("L: torus counts 1/1/0/0/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 1, 0, 0, tris_n, pts_n), str(o))
        check("L: torus area/volume vs independent triangulation",
              abs(o["area"]-exp_area) < 1e-8 and abs(o["volume"]-exp_vol) < 1e-8,
              "%r %r vs %r %r" % (o["area"], o["volume"], exp_area, exp_vol))
        check("L: torus closedSurface reported",
              "closedSurface sphericalFaces 0 toroidalFaces 1" in r.stdout)
    check_repair(os.path.join(d, "out.stl"), "L", exp_vol, exp_area, tris_n, rel=1e-5)

    # ---------------------------------------------------------- M spherical cap hemisphere
    st = Step()
    sb = SolidBuilder(st)
    add_hemisphere(sb, R=1.0)
    ph = write(work, "hemisphere.step", st.text())
    r, d = run_brep(ph, "M", tol="0.05")
    check("M: hemisphere exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("M: hemisphere report parsed", o is not None)
    if o:
        def circ_n(rad):
            tmax = 2*math.acos(1 - 0.05/rad) if 0.05/rad < 2 else 2.0
            return max(3, min(4096, math.ceil(2*math.pi/tmax)))
        nLon = circ_n(1.0)
        thmax = 2*math.acos(1 - 0.05/1.0)
        theta0 = math.pi/2
        m = max(1, math.ceil(abs(0.0 - theta0)/thmax))
        def ring_pt(th, j):
            ph = 2*math.pi*j/nLon
            return [math.sin(th)*math.cos(ph), math.sin(th)*math.sin(ph), math.cos(th)]
        rings = [[ring_pt(theta0 + (0.0-theta0)*k/m, j) for j in range(nLon)]
                 for k in range(m)]
        def tri_stats(tris):
            area = 0.0; vol = 0.0
            for a,b,c in tris:
                cr = cross(sub(b,a), sub(c,a))
                area += 0.5*math.sqrt(dot(cr,cr))
                vol += dot(a, cross(b,c))/6.0
            return area, vol
        cap_tris = []
        for k in range(m-1):
            for j in range(nLon):
                jn = (j+1)%nLon
                cap_tris.append((rings[k][j], rings[k+1][j], rings[k+1][jn]))
                cap_tris.append((rings[k][j], rings[k+1][jn], rings[k][jn]))
        pole = [0.0,0.0,1.0]
        for j in range(nLon):
            cap_tris.append((rings[m-1][j], pole, rings[m-1][(j+1)%nLon]))
        otris = []
        for a,b,c in cap_tris:
            cen = [(a[k]+b[k]+c[k])/3 for k in range(3)]
            if dot(cross(sub(b,a), sub(c,a)), cen) < 0: b, c = c, b
            otris.append((a,b,c))
        cap_area, cap_vol = tri_stats(otris)
        disk_area = 0.5*nLon*math.sin(2*math.pi/nLon)
        exp_area = cap_area + disk_area; exp_vol = cap_vol
        tris_n = len(otris) + (nLon - 2)
        pts_n = m*nLon + 1
        check("M: hemisphere counts 1/2/1/1/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 2, 1, 1, tris_n, pts_n), str(o))
        check("M: cap hemisphere area/volume vs independent triangulation",
              abs(o["area"]-exp_area) < 1e-8 and abs(o["volume"]-exp_vol) < 1e-8,
              "%r %r vs %r %r" % (o["area"], o["volume"], exp_area, exp_vol))
        check("M: cap spherical face reported",
              "closedSurface sphericalFaces 1 toroidalFaces 0" in r.stdout)
    check_repair(os.path.join(d, "out.stl"), "M", exp_vol, exp_area, tris_n, rel=1e-5)

    # ---------------------------------------------------------- N north+south caps closed sphere
    st = Step()
    sb = SolidBuilder(st)
    add_two_hemisphere_sphere(sb, R=1.0)
    ph = write(work, "two_hemispheres.step", st.text())
    r, d = run_brep(ph, "N", tol="0.05")
    check("N: two-cap closed sphere exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("N: two-cap sphere report parsed", o is not None)
    if o:
        nLon = max(3, min(4096, math.ceil(2*math.pi/(2*math.acos(1-0.05/1.0)))))
        thmax = 2*math.acos(1-0.05/1.0)
        m = max(1, math.ceil((math.pi/2)/thmax))
        def tri_stats(tris):
            area = 0.0; vol = 0.0
            for a,b,c in tris:
                cr = cross(sub(b,a), sub(c,a))
                area += 0.5*math.sqrt(dot(cr,cr))
                vol += dot(a, cross(b,c))/6.0
            return area, vol
        def cap(theta0, thetaEnd, pole):
            rings = []
            for k in range(m):
                th = theta0 + (thetaEnd-theta0)*k/m
                rings.append([[math.sin(th)*math.cos(2*math.pi*j/nLon),
                               math.sin(th)*math.sin(2*math.pi*j/nLon),
                               math.cos(th)] for j in range(nLon)])
            tris = []
            for k in range(m-1):
                for j in range(nLon):
                    jn=(j+1)%nLon
                    tris.append((rings[k][j], rings[k+1][j], rings[k+1][jn]))
                    tris.append((rings[k][j], rings[k+1][jn], rings[k][jn]))
            for j in range(nLon):
                tris.append((rings[m-1][j], pole, rings[m-1][(j+1)%nLon]))
            out = []
            for a,b,c in tris:
                cen = [(a[k]+b[k]+c[k])/3 for k in range(3)]
                if dot(cross(sub(b,a), sub(c,a)), cen) < 0: b, c = c, b
                out.append((a,b,c))
            return out
        tris = cap(math.pi/2, 0.0, [0,0,1]) + cap(math.pi/2, math.pi, [0,0,-1])
        exp_area, exp_vol = tri_stats(tris)
        tris_n = len(tris); pts_n = 2*(m*nLon+1) - nLon
        check("N: two caps counts 1/2/1/1/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 2, 1, 1, tris_n, pts_n), str(o))
        check("N: two-cap sphere area/volume vs independent triangulation",
              abs(o["area"]-exp_area) < 1e-8 and abs(o["volume"]-exp_vol) < 1e-8,
              "%r %r vs %r %r" % (o["area"], o["volume"], exp_area, exp_vol))
        check("N: two spherical faces reported",
              "closedSurface sphericalFaces 2 toroidalFaces 0" in r.stdout)
    check_repair(os.path.join(d, "out.stl"), "N", exp_vol, exp_area, tris_n, rel=1e-5)

    # ---------------------------------------------------------- O spherical zone + two caps
    st = Step()
    sb = SolidBuilder(st)
    add_sphere_zone_solid(sb, R=1.0, z0=-0.5, z1=0.5)
    ph = write(work, "sphere_zone.step", st.text())
    r, d = run_brep(ph, "O", tol="0.05")
    check("O: spherical zone with two caps exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("O: spherical zone report parsed", o is not None)
    if o:
        R = 1.0; z0 = -0.5; z1 = 0.5; tol = 0.05
        rc = math.sqrt(R*R - z0*z0)
        nLon = max(3, min(4096, math.ceil(2*math.pi/(2*math.acos(1 - tol/rc)))))
        thmax = 2*math.acos(1 - tol/R)
        th0 = math.acos(z1/R); th1 = math.acos(z0/R)
        m = max(1, math.ceil((th1-th0)/thmax))
        def tri_stats(tris):
            area = 0.0; vol = 0.0
            for a,b,c in tris:
                cr = cross(sub(b,a), sub(c,a))
                area += 0.5*math.sqrt(dot(cr,cr))
                vol += dot(a, cross(b,c))/6.0
            return area, vol
        def fan(c, ring, flip=False):
            out = []
            for j in range(nLon):
                a, b = ring[j], ring[(j+1)%nLon]
                if flip: a, b = b, a
                out.append((c, a, b))
            return out
        rings = []
        for k in range(m+1):
            th = th0 + (th1-th0)*k/m
            rings.append([[R*math.sin(th)*math.cos(2*math.pi*j/nLon),
                           R*math.sin(th)*math.sin(2*math.pi*j/nLon),
                           R*math.cos(th)] for j in range(nLon)])
        tris = []
        for k in range(m):
            for j in range(nLon):
                jn = (j+1)%nLon
                tris.append((rings[k][j], rings[k+1][j], rings[k+1][jn]))
                tris.append((rings[k][j], rings[k+1][jn], rings[k][jn]))
        out = []
        for a,b,c in tris:
            cen = [(a[i]+b[i]+c[i])/3 for i in range(3)]
            if dot(cross(sub(b,a), sub(c,a)), cen) < 0: b, c = c, b
            out.append((a,b,c))
        out += fan([0,0,z1], rings[0], flip=False)
        out += fan([0,0,z0], rings[m], flip=True)
        exp_area, exp_vol = tri_stats(out)
        exp_vol = abs(exp_vol)
        tris_n = 2*m*nLon + 2*(nLon-2); pts_n = (m+1)*nLon
        check("O: zone counts 1/3/2/2/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 3, 2, 2, tris_n, pts_n), str(o))
        check("O: zone area/volume vs independent triangulation",
              abs(o["area"]-exp_area) < 1e-8 and abs(o["volume"]-exp_vol) < 1e-8,
              "%r %r vs %r %r" % (o["area"], o["volume"], exp_area, exp_vol))
        check("O: spherical face reported",
              "closedSurface sphericalFaces 1 toroidalFaces 0" in r.stdout)
    check_repair(os.path.join(d, "out.stl"), "O", exp_vol, exp_area, tris_n, rel=1e-5)

    # ---------------------------------------------------------- P extruded cylinder (5.740)
    st = Step()
    sb = SolidBuilder(st)
    add_extruded(sb, 1.0, 0.0, 2.0)
    ph = write(work, "extruded.step", st.text())
    r, d = run_brep(ph, "P", tol="0.05")
    check("P: SURFACE_OF_LINEAR_EXTRUSION cylinder exits 0", r.returncode == 0,
          r.stderr[-400:])
    o = parse_out(r.stdout)
    check("P: extruded cylinder report parsed", o is not None)
    if o:
        ratio = 0.05 / 1.0
        n = max(1, min(4096, math.ceil(2.0 * math.pi /
                                         (2.0 * math.acos(1.0 - ratio)))))
        cap_area = 0.5 * n * 1.0 * 1.0 * math.sin(2.0 * math.pi / n)
        side_area = n * (2.0 * 1.0 * math.sin(math.pi / n)) * 2.0
        vol = cap_area * 2.0
        area = 2.0 * cap_area + side_area
        check("P: extruded cylinder counts 1/3/4/2/%d/%d" % (4*n - 4, 2*n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 3, 4, 2, 4*n - 4, 2*n),
              "N=%d %s" % (n, str(o)))
        check("P: extruded cylinder volume closed form",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("P: extruded cylinder area closed form",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("P: swept extrudedFaces 1 reported",
              "brepImport: swept extrudedFaces 1 revolvedFaces 0" in r.stdout,
              r.stdout[-300:])
        check("P: bbox spans z 0..2 with radius 1",
              abs(o["bmin"][2]) < 1e-12 and abs(o["bmax"][2] - 2.0) < 1e-12
              and abs(o["bmax"][0] - 1.0) < 1e-12
              and abs(o["bmin"][0] + 1.0) < 1e-12)
    check_repair(os.path.join(d, "out.stl"), "P", vol, area, 4*n - 4, rel=1e-5)

    # ---------------------------------------------------------- Q revolved frustum (5.740)
    st = Step()
    sb = SolidBuilder(st)
    add_revolved(sb, 1.0, 1.01, 0.0, 1.0)
    ph = write(work, "revolved.step", st.text())
    r, d = run_brep(ph, "Q", tol="0.05")
    check("Q: SURFACE_OF_REVOLUTION frustum exits 0", r.returncode == 0,
          r.stderr[-400:])
    o = parse_out(r.stdout)
    check("Q: revolved frustum report parsed", o is not None)
    if o:
        def arc_n(rad):
            c = 0.05 / rad
            tmax = 2.0 * math.acos(max(-1.0, 1.0 - c)) if c < 2.0 else math.pi
            return max(1, min(4096, math.ceil(2.0 * math.pi / tmax)))
        n0 = arc_n(1.0); n1 = arc_n(1.01); nl = arc_n(1.01)
        check("Q: cap/lateral segment counts agree at 10", (n0, n1) == (10, 10),
              "%d %d %d" % (n0, n1, nl))
        n = max(n0, n1)
        A0 = 0.5 * n * 1.0**2 * math.sin(2 * math.pi / n)
        A1 = 0.5 * n * 1.01**2 * math.sin(2 * math.pi / n)
        vol = (A0 + A1 + math.sqrt(A0 * A1)) / 3.0 * 1.0
        def tri_area(a, b, c):
            u = [b[i] - a[i] for i in range(3)]
            v = [c[i] - a[i] for i in range(3)]
            cr = [u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2],
                  u[0]*v[1] - u[1]*v[0]]
            return 0.5 * math.sqrt(sum(x * x for x in cr))
        side = 0.0
        for k in range(n):
            t0 = 2 * math.pi * k / n; t1 = 2 * math.pi * (k + 1) / n
            b0 = [1.0 * math.cos(t0), 1.0 * math.sin(t0), 0.0]
            b1 = [1.0 * math.cos(t1), 1.0 * math.sin(t1), 0.0]
            top0 = [1.01 * math.cos(t0), 1.01 * math.sin(t0), 1.0]
            top1 = [1.01 * math.cos(t1), 1.01 * math.sin(t1), 1.0]
            side += tri_area(b0, b1, top1) + tri_area(b0, top1, top0)
        area = A0 + A1 + side
        tris = 2 * (n - 2) + 2 * n
        check("Q: revolved frustum counts 1/3/4/2/%d/%d" % (tris, 2 * n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 3, 4, 2, tris, 2 * n), str(o))
        check("Q: revolved frustum volume closed form",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("Q: revolved frustum area closed form",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("Q: swept revolvedFaces 1 reported",
              "brepImport: swept extrudedFaces 0 revolvedFaces 1" in r.stdout,
              r.stdout[-300:])
    check_repair(os.path.join(d, "out.stl"), "Q", vol, area, tris, rel=1e-5)

    # ---------------------------------------------------------- R offset cylinder (5.741)
    st = Step()
    sb = SolidBuilder(st)
    add_offset_cylinder(sb, 0.75, 0.25, 0.0, 2.0)
    ph = write(work, "offset_cylinder.step", st.text())
    r, d = run_brep(ph, "R", tol="0.05")
    check("R: OFFSET_SURFACE cylinder exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("R: offset cylinder report parsed", o is not None)
    if o:
        n = max(1, min(4096, math.ceil(2.0 * math.pi /
                                         (2.0 * math.acos(1.0 - 0.05 / 1.0)))))
        cap_area = 0.5 * n * math.sin(2.0 * math.pi / n)
        side_area = n * (2.0 * math.sin(math.pi / n)) * 2.0
        vol = cap_area * 2.0
        area = 2.0 * cap_area + side_area
        check("R: offset cylinder counts 1/3/4/2/%d/%d" % (4*n - 4, 2*n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 3, 4, 2, 4*n - 4, 2*n),
              "N=%d %s" % (n, str(o)))
        check("R: offset cylinder volume closed form (basis+d)",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("R: offset cylinder area closed form (basis+d)",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("R: offset offsetFaces 1 reported",
              "brepImport: offset offsetFaces 1" in r.stdout, r.stdout[-300:])
        check("R: bbox spans z 0..2 with radius 1",
              abs(o["bmin"][2]) < 1e-12 and abs(o["bmax"][2] - 2.0) < 1e-12
              and abs(o["bmax"][0] - 1.0) < 1e-12
              and abs(o["bmin"][0] + 1.0) < 1e-12)
    check_repair(os.path.join(d, "out.stl"), "R", vol, area, 4*n - 4, rel=1e-5)

    # ---------------------------------------------------------- S offset cone frustum (5.741)
    st = Step()
    sb = SolidBuilder(st)
    add_offset_frustum(sb, 1.0, 1.01, 0.0, 1.0, 0.25)
    ph = write(work, "offset_frustum.step", st.text())
    r, d = run_brep(ph, "S", tol="0.05")
    check("S: OFFSET_SURFACE frustum exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("S: offset frustum report parsed", o is not None)
    if o:
        n1 = max(1, min(4096, math.ceil(2 * math.pi /
                                        (2 * math.acos(1 - 0.05 / 1.01)))))
        check("S: offset cone segments N=10", n1 == 10, str(n1))
        n = n1
        A0 = 0.5 * n * 1.0**2 * math.sin(2 * math.pi / n)
        A1 = 0.5 * n * 1.01**2 * math.sin(2 * math.pi / n)
        vol = (A0 + A1 + math.sqrt(A0 * A1)) / 3.0
        def tri_area(a, b, c):
            u = [b[i] - a[i] for i in range(3)]
            v = [c[i] - a[i] for i in range(3)]
            cr = [u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2],
                  u[0]*v[1] - u[1]*v[0]]
            return 0.5 * math.sqrt(sum(x * x for x in cr))
        side = 0.0
        for k in range(n):
            t0 = 2 * math.pi * k / n; t1 = 2 * math.pi * (k + 1) / n
            b0 = [1.0 * math.cos(t0), 1.0 * math.sin(t0), 0.0]
            b1 = [1.0 * math.cos(t1), 1.0 * math.sin(t1), 0.0]
            top0 = [1.01 * math.cos(t0), 1.01 * math.sin(t0), 1.0]
            top1 = [1.01 * math.cos(t1), 1.01 * math.sin(t1), 1.0]
            side += tri_area(b0, b1, top1) + tri_area(b0, top1, top0)
        area = A0 + A1 + side
        tris = 2 * (n - 2) + 2 * n
        check("S: offset frustum counts 1/3/4/2/%d/%d" % (tris, 2 * n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (1, 3, 4, 2, tris, 2 * n), str(o))
        check("S: offset frustum volume closed form (d/cos(semi))",
              abs(o["volume"] - vol) < 1e-9, "%r vs %r" % (o["volume"], vol))
        check("S: offset frustum area closed form (d/cos(semi))",
              abs(o["area"] - area) < 1e-9, "%r vs %r" % (o["area"], area))
        check("S: offset offsetFaces 1 reported",
              "brepImport: offset offsetFaces 1" in r.stdout, r.stdout[-300:])
    check_repair(os.path.join(d, "out.stl"), "S", vol, area, tris, rel=1e-5)

    # ---------------------------------------------------------- T offset plane face (5.741)
    st = Step()
    sb = SolidBuilder(st)
    add_offset_box(sb, 1.0)
    ph = write(work, "offset_box.step", st.text())
    r, d = run_brep(ph, "T", tol="1e-9")
    check("T: OFFSET_SURFACE plane box exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("T: offset plane box report parsed", o is not None)
    if o:
        check("T: offset-plane cube counts 1/6/12/8/12/8",
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 6, 12, 8, 12, 8), str(o))
        check("T: offset-plane cube volume 1 and area 6",
              abs(o["volume"] - 1.0) < 1e-12 and abs(o["area"] - 6.0) < 1e-12,
              "%r %r" % (o["volume"], o["area"]))
        check("T: offset-plane bbox (0,0,0)-(1,1,1)",
              max(abs(c) for c in o["bmin"]) < 1e-12
              and max(abs(c - 1.0) for c in o["bmax"]) < 1e-12,
              str((o["bmin"], o["bmax"])))
        check("T: offset offsetFaces 1 reported",
              "brepImport: offset offsetFaces 1" in r.stdout, r.stdout[-300:])
    check_repair(os.path.join(d, "out.stl"), "T", 1.0, 6.0, 12, rel=1e-9)

    # ---------------------------------------------------------- U offset sphere (5.741)
    st = Step()
    sb = SolidBuilder(st)
    add_offset_closed_surface(sb, "sphere", 0.75, 0.0, 0.25)
    ph = write(work, "offset_sphere.step", st.text())
    r, d = run_brep(ph, "U", tol="0.05")
    check("U: OFFSET_SURFACE sphere exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("U: offset sphere report parsed", o is not None)
    if o:
        thmax = 2 * math.acos(1 - 0.05 / 1.0)
        nLat = max(2, min(4096, math.ceil(math.pi / thmax)))
        nLon = max(3, min(4096, math.ceil(2 * math.pi / thmax)))
        tris_n = 2 * nLon * (nLat - 1)
        pts_n = nLon * (nLat - 1) + 2
        check("U: offset sphere counts 1/1/0/0/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 1, 0, 0, tris_n, pts_n), str(o))
        check("U: offset offsetFaces 1 reported",
              "brepImport: offset offsetFaces 1" in r.stdout, r.stdout[-300:])
        st2 = Step()
        sb2 = SolidBuilder(st2)
        add_closed_surface(sb2, "sphere", R=1.0)
        ph2 = write(work, "plain_sphere_ref.step", st2.text())
        r2, d2 = run_brep(ph2, "U_ref", tol="0.05")
        o2 = parse_out(r2.stdout)
        check("U: offset sphere equals plain R=1 sphere",
              r2.returncode == 0 and o2 is not None
              and abs(o["area"] - o2["area"]) < 1e-9
              and abs(o["volume"] - o2["volume"]) < 1e-9,
              "" if o2 is None else "%r %r vs %r %r"
              % (o["area"], o["volume"], o2["area"], o2["volume"]))
        if o2 is not None:
            check_repair(os.path.join(d, "out.stl"), "U", o2["volume"],
                         o2["area"], tris_n, rel=1e-5)

    # ---------------------------------------------------------- V offset torus (5.741)
    st = Step()
    sb = SolidBuilder(st)
    add_offset_closed_surface(sb, "torus", 1.0, 0.15, 0.10)
    ph = write(work, "offset_torus.step", st.text())
    r, d = run_brep(ph, "V", tol="0.05")
    check("V: OFFSET_SURFACE torus exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("V: offset torus report parsed", o is not None)
    if o:
        def circ_n(rad):
            tmax = 2 * math.acos(1 - 0.05 / rad) if 0.05 / rad < 2 else 2.0
            return max(3, min(4096, math.ceil(2 * math.pi / tmax)))
        nMajor = circ_n(1.25); nMinor = circ_n(0.25)
        tris_n = 2 * nMajor * nMinor
        pts_n = nMajor * nMinor
        check("V: offset torus counts 1/1/0/0/%d/%d" % (tris_n, pts_n),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) == (1, 1, 0, 0, tris_n, pts_n), str(o))
        check("V: offset offsetFaces 1 reported",
              "brepImport: offset offsetFaces 1" in r.stdout, r.stdout[-300:])
        st2 = Step()
        sb2 = SolidBuilder(st2)
        add_closed_surface(sb2, "torus", R=1.0, r=0.25)
        ph2 = write(work, "plain_torus_ref.step", st2.text())
        r2, d2 = run_brep(ph2, "V_ref", tol="0.05")
        o2 = parse_out(r2.stdout)
        check("V: offset torus equals plain R=1 r=0.25 torus",
              r2.returncode == 0 and o2 is not None
              and abs(o["area"] - o2["area"]) < 1e-9
              and abs(o["volume"] - o2["volume"]) < 1e-9,
              "" if o2 is None else "%r %r vs %r %r"
              % (o["area"], o["volume"], o2["area"], o2["volume"]))
        if o2 is not None:
            check_repair(os.path.join(d, "out.stl"), "V", o2["volume"],
                         o2["area"], tris_n, rel=1e-5)

    # ---------------------------------------------------------- W/X/Y b-spline profiles (5.742)
    # W quadratic clamped arch, X cubic clamped with an interior knot, Y closed
    # quadratic lens (single closed B-spline edge in each cap loop).
    for tag, kind in (("W", "arch"), ("X", "cubic"), ("Y", "lens")):
        ex = bspline_expect(kind, 0.0, 1.0, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_bspline_extruded(sb, 0.0, 1.0, kind=kind)
        ph = write(work, "bspline_%s.step" % kind, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: B_SPLINE_CURVE_WITH_KNOTS %s prism exits 0" % (tag, kind),
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: b-spline %s report parsed" % (tag, kind), o is not None)
        if o:
            edges = 3 if kind == "lens" else 6
            verts = 2 if kind == "lens" else 4
            faces = 3 if kind == "lens" else 4
            check("%s: b-spline %s counts 1/%d/%d/%d/%d/%d"
                  % (tag, kind, faces, edges, verts, ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, faces, edges, verts, ex["tris"], ex["points"]),
                  "ring=%d %s" % (ex["ring"], str(o)))
            check("%s: b-spline %s volume polygon-prism" % (tag, kind),
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: b-spline %s area polygon-prism" % (tag, kind),
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: spline splineEdges 4 reported" % tag,
                  "brepImport: spline splineEdges 4" in r.stdout,
                  r.stdout[-300:])
            check("%s: swept extrudedFaces 1 reported" % tag,
                  "brepImport: swept extrudedFaces 1 revolvedFaces 0" in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- Z NURBS profiles (5.743)
    # Rational B-spline profiles written as STEP complex entity instances
    # (B_SPLINE_CURVE + B_SPLINE_CURVE_WITH_KNOTS + RATIONAL_B_SPLINE_CURVE):
    # Z1 exact unit-circle NURBS (weights 1/sqrt(2)/2 alternating, closed),
    # Z2 rational quadratic arch (weights 1, 1.5, 1 raising the apex).
    for tag, kind in (("Z1", "ratcircle"), ("Z2", "ratarch")):
        ex = bspline_expect(kind, 0.0, 1.0, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_bspline_extruded(sb, 0.0, 1.0, kind=kind)
        ph = write(work, "nurbs_%s.step" % kind, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: RATIONAL_B_SPLINE_CURVE %s prism exits 0" % (tag, kind),
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: rational %s report parsed" % (tag, kind), o is not None)
        if o:
            closed = kind == "ratcircle"
            edges = 3 if closed else 6
            verts = 2 if closed else 4
            faces = 3 if closed else 4
            check("%s: rational %s counts 1/%d/%d/%d/%d/%d"
                  % (tag, kind, faces, edges, verts, ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, faces, edges, verts, ex["tris"], ex["points"]),
                  "ring=%d %s" % (ex["ring"], str(o)))
            check("%s: rational %s volume polygon-prism" % (tag, kind),
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: rational %s area polygon-prism" % (tag, kind),
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: spline splineEdges 4 reported" % tag,
                  "brepImport: spline splineEdges 4" in r.stdout,
                  r.stdout[-300:])
            check("%s: swept extrudedFaces 1 reported" % tag,
                  "brepImport: swept extrudedFaces 1 revolvedFaces 0" in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- S closed B-spline surfaces (5.744)
    # Bound-free closed B_SPLINE_SURFACE_WITH_KNOTS faces (torus topology):
    # S1 9x9 quadratic tube net, S2 7x9 non-square net with three u spans.
    for tag, kind in (("S1", "tube"), ("S2", "tube7")):
        ex = bspline_surface_expect(kind, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_bspline_closed_surface(sb, kind=kind)
        ph = write(work, "bsurface_%s.step" % kind, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: closed B_SPLINE_SURFACE_WITH_KNOTS %s exits 0" % (tag, kind),
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: b-spline surface %s report parsed" % (tag, kind), o is not None)
        if o:
            check("%s: b-spline surface %s counts 1/1/0/0/%d/%d"
                  % (tag, kind, ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, 1, 0, 0, ex["tris"], ex["points"]),
                  "grid=%dx%d %s" % (ex["nU"], ex["nV"], str(o)))
            check("%s: b-spline surface %s volume matches mirror" % (tag, kind),
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: b-spline surface %s area matches mirror" % (tag, kind),
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: spline splineSurfaces 1 reported" % tag,
                  "brepImport: spline splineSurfaces 1" in r.stdout,
                  r.stdout[-300:])
            check("%s: no splineEdges line" % tag,
                  "brepImport: spline splineEdges" not in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- R rational surfaces (5.745)
    # RATIONAL_B_SPLINE_SURFACE complex entity instances: R1 exact rational
    # torus (9x9 control net, weights 1/sqrt(2)/2 products), R2 non-square 7x9
    # rational net with asymmetric u weights (R=3.0, r=0.8).
    for tag, kind in (("R1", "rtorus"), ("R2", "rtorus7")):
        ex = bspline_surface_expect(kind, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_bspline_closed_surface(sb, kind=kind)
        ph = write(work, "nurbs_surface_%s.step" % kind, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: RATIONAL_B_SPLINE_SURFACE %s exits 0" % (tag, kind),
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: rational surface %s report parsed" % (tag, kind), o is not None)
        if o:
            check("%s: rational surface %s counts 1/1/0/0/%d/%d"
                  % (tag, kind, ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, 1, 0, 0, ex["tris"], ex["points"]),
                  "grid=%dx%d %s" % (ex["nU"], ex["nV"], str(o)))
            check("%s: rational surface %s volume matches mirror" % (tag, kind),
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: rational surface %s area matches mirror" % (tag, kind),
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: spline splineSurfaces 1 reported" % tag,
                  "brepImport: spline splineSurfaces 1" in r.stdout,
                  r.stdout[-300:])
            check("%s: no splineEdges line" % tag,
                  "brepImport: spline splineEdges" not in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- T revolved B-spline generators (5.746)
    # T1 non-rational B-spline meridian, T2 rational (complex entity) meridian,
    # both revolved between two full coaxial circular caps.
    for tag, kind in (("T1", "quad"), ("T2", "ratquad")):
        ex = rev_bspline_expect(kind, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_revolved_bspline(sb, kind=kind)
        ph = write(work, "revsurf_%s.step" % kind, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: revolved B-spline generator %s exits 0" % (tag, kind),
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: revolved B-spline %s report parsed" % (tag, kind), o is not None)
        if o:
            check("%s: revolved B-spline %s counts 1/3/4/2/%d/%d"
                  % (tag, kind, ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, 3, 4, 2, ex["tris"], ex["points"]),
                  "stations=%d n=%d %s" % (ex["stations"], ex["n"], str(o)))
            check("%s: revolved B-spline %s volume matches mirror" % (tag, kind),
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: revolved B-spline %s area matches mirror" % (tag, kind),
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: swept extrudedFaces 0 revolvedFaces 1 reported" % tag,
                  "brepImport: swept extrudedFaces 0 revolvedFaces 1" in r.stdout,
                  r.stdout[-300:])
            check("%s: spline splineEdges 2 reported" % tag,
                  "brepImport: spline splineEdges 2" in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- P pole-closed B-spline surfaces (5.747)
    # P1 exact rational unit sphere (R=1, 9x5 control net), P2 non-rational
    # pole-closed 9x5 spheroid; u periodic, v clamped with pole rows.
    for tag, kind in (("P1", "rsphere"), ("P2", "dome")):
        ex = pole_surface_expect(kind, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_pole_surface(sb, kind=kind)
        ph = write(work, "polesurface_%s.step" % kind, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: pole-closed B-spline surface %s exits 0" % (tag, kind),
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: pole-closed surface %s report parsed" % (tag, kind), o is not None)
        if o:
            check("%s: pole-closed surface %s counts 1/1/0/0/%d/%d"
                  % (tag, kind, ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, 1, 0, 0, ex["tris"], ex["points"]),
                  "grid=%dx%d %s" % (ex["nU"], ex["nV"], str(o)))
            check("%s: pole-closed surface %s volume matches mirror" % (tag, kind),
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: pole-closed surface %s area matches mirror" % (tag, kind),
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: spline splineSurfaces 1 reported" % tag,
                  "brepImport: spline splineSurfaces 1" in r.stdout,
                  r.stdout[-300:])
            check("%s: no splineEdges line" % tag,
                  "brepImport: spline splineEdges" not in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- Q trimmed B-spline patches (5.748)
    # Q1: 2x2 knot-aligned patches on the shared 9x9 'tube' surface with
    # SURFACE_CURVE/PCURVE parameter bounds; Q2: one full-domain patch with an
    # inner rectangular hole filled by four 1x1 patches (watertight shell).
    q1_patches = [
        {"outer": (0.0, 2.0, 0.0, 2.0)},
        {"outer": (2.0, 4.0, 0.0, 2.0)},
        {"outer": (0.0, 2.0, 2.0, 4.0)},
        {"outer": (2.0, 4.0, 2.0, 4.0)},
    ]
    q2_patches = [
        {"outer": (0.0, 4.0, 0.0, 4.0), "holes": [(1.0, 3.0, 1.0, 3.0)]},
        {"outer": (1.0, 2.0, 1.0, 2.0)},
        {"outer": (2.0, 3.0, 1.0, 2.0)},
        {"outer": (1.0, 2.0, 2.0, 3.0)},
        {"outer": (2.0, 3.0, 2.0, 3.0)},
    ]
    for tag, patches in (("Q1", q1_patches), ("Q2", q2_patches)):
        ex = trimmed_surface_expect(patches, 0.05)
        st = Step()
        sb = SolidBuilder(st)
        add_trimmed_surface(sb, patches)
        ph = write(work, "trimsurface_%s.step" % tag, st.text())
        r, d = run_brep(ph, tag, tol="0.05")
        check("%s: trimmed B-spline patches exits 0" % tag,
              r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: trimmed surface report parsed" % tag, o is not None)
        if o:
            check("%s: trimmed surface counts 1/%d/0/0/%d/%d"
                  % (tag, len(patches), ex["tris"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (1, len(patches), 0, 0, ex["tris"], ex["points"]),
                  "sub=%dx%d %s" % (ex["subU"], ex["subV"], str(o)))
            check("%s: trimmed surface volume matches mirror" % tag,
                  abs(o["volume"] - ex["volume"]) < 1e-9,
                  "%r vs %r" % (o["volume"], ex["volume"]))
            check("%s: trimmed surface area matches mirror" % tag,
                  abs(o["area"] - ex["area"]) < 1e-9,
                  "%r vs %r" % (o["area"], ex["area"]))
            check("%s: spline splineSurfaces %d reported" % (tag, len(patches)),
                  "brepImport: spline splineSurfaces %d" % len(patches) in r.stdout,
                  r.stdout[-300:])
            check("%s: spline trimmedFaces %d reported" % (tag, len(patches)),
                  "brepImport: spline trimmedFaces %d" % len(patches) in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-5)

    # ---------------------------------------------------------- A assembly placement (5.749)
    # A1: three occurrences of one shared B-rep box [0,2]x[0,1]x[0,1]
    # (identity, pure translation, 90-degree z rotation + translation);
    # A2: two-level hierarchy root -> subassembly (rotated+translated) -> two leaves.
    a1_places = [
        ((0.0, 0.0, 0.0), (1, 0, 0), (0, 0, 1)),
        ((3.0, -2.0, 0.5), (1, 0, 0), (0, 0, 1)),
        ((0.0, 5.0, 0.0), (0, 1, 0), (0, 0, 1)),
    ]
    a1_xforms = [(org,) + _asm_basis(xd, zd) for org, xd, zd in a1_places]
    for tag, places, xforms in (("A1", a1_places, a1_xforms),):
        ex = assembly_expect(xforms)
        st = Step()
        add_assembly(st, places)
        ph = write(work, "assembly_%s.step" % tag, st.text())
        r, d = run_brep(ph, tag)
        check("%s: assembly exits 0" % tag, r.returncode == 0, r.stderr[-400:])
        o = parse_out(r.stdout)
        check("%s: assembly report parsed" % tag, o is not None)
        if o:
            check("%s: assembly counts %d/%d/%d/%d/%d/%d"
                  % (tag, ex["solids"], ex["faces"], ex["edges"],
                     ex["vertices"], ex["triangles"], ex["points"]),
                  (o["solids"], o["faces"], o["edges"], o["vertices"],
                   o["triangles"], o["points"]) ==
                  (ex["solids"], ex["faces"], ex["edges"], ex["vertices"],
                   ex["triangles"], ex["points"]), str(o))
            check("%s: assembly volume/area/bbox match mirror" % tag,
                  abs(o["volume"] - ex["volume"]) < 1e-9
                  and abs(o["area"] - ex["area"]) < 1e-9
                  and max(abs(o["bmin"][i] - ex["bmin"][i]) for i in range(3)) < 1e-12
                  and max(abs(o["bmax"][i] - ex["bmax"][i]) for i in range(3)) < 1e-12,
                  "%s vs %s" % (str(o), str(ex)))
            check("%s: assembly placedSolids %d reported" % (tag, ex["placed"]),
                  "brepImport: assembly placedSolids %d" % ex["placed"] in r.stdout,
                  r.stdout[-300:])
        check_repair(os.path.join(d, "out.stl"), tag, ex["volume"], ex["area"],
                     ex["tris"], rel=1e-9)

    a2_sub = ((1.0, 0.0, 0.0), (0, 1, 0), (0, 0, 1))
    a2_places = [
        ((0.0, 0.0, 0.0), (1, 0, 0), (0, 0, 1)),
        ((2.5, 0.0, 0.0), (1, 0, 0), (0, 0, 1)),
    ]
    sex, sey, sez = _asm_basis(a2_sub[1], a2_sub[2])
    a2_xforms = []
    for corg, cxd, czd in a2_places:
        cex, cey, cez = _asm_basis(cxd, czd)
        org = [a2_sub[0][i] + sex[i] * corg[0] + sey[i] * corg[1]
               + sez[i] * corg[2] for i in range(3)]
        ex_v = [sex[i] * cex[0] + sey[i] * cex[1] + sez[i] * cex[2] for i in range(3)]
        ey_v = [sex[i] * cey[0] + sey[i] * cey[1] + sez[i] * cey[2] for i in range(3)]
        ez_v = [sex[i] * cez[0] + sey[i] * cez[1] + sez[i] * cez[2] for i in range(3)]
        a2_xforms.append((org, ex_v, ey_v, ez_v))
    ex = assembly_expect(a2_xforms)
    st = Step()
    add_nested_assembly(st, a2_sub, a2_places)
    ph = write(work, "assembly_A2.step", st.text())
    r, d = run_brep(ph, "A2")
    check("A2: nested assembly exits 0", r.returncode == 0, r.stderr[-400:])
    o = parse_out(r.stdout)
    check("A2: nested assembly report parsed", o is not None)
    if o:
        check("A2: composed counts %d/%d/%d/%d/%d/%d"
              % (ex["solids"], ex["faces"], ex["edges"],
                 ex["vertices"], ex["triangles"], ex["points"]),
              (o["solids"], o["faces"], o["edges"], o["vertices"],
               o["triangles"], o["points"]) ==
              (ex["solids"], ex["faces"], ex["edges"], ex["vertices"],
               ex["triangles"], ex["points"]), str(o))
        check("A2: composed volume/area/bbox match mirror",
              abs(o["volume"] - ex["volume"]) < 1e-9
              and abs(o["area"] - ex["area"]) < 1e-9
              and max(abs(o["bmin"][i] - ex["bmin"][i]) for i in range(3)) < 1e-12
              and max(abs(o["bmax"][i] - ex["bmax"][i]) for i in range(3)) < 1e-12,
              "%s vs %s" % (str(o), str(ex)))
        check("A2: assembly placedSolids %d reported" % ex["placed"],
              "brepImport: assembly placedSolids %d" % ex["placed"] in r.stdout,
              r.stdout[-300:])
    check_repair(os.path.join(d, "out.stl"), "A2", ex["volume"], ex["area"],
                 ex["tris"], rel=1e-9)

    # ---------------------------------------------------------- E rejections
    def case_text():
        st = Step()
        sb = SolidBuilder(st)
        add_box(sb, (0, 0, 0), (1, 1, 1))
        return st, sb

    def expect_fail(tag, path_or_text, needle, extra="", tol="1e-9",
                    raw_dict=None):
        if raw_dict is None:
            if "\n" in path_or_text or path_or_text.startswith("ISO-10303-21"):
                path = write(work, tag + ".step", path_or_text)
            else:
                path = path_or_text
            r, _ = run_brep(path, tag, extra=extra, tol=tol)
        else:
            r, _ = run_brep(None, tag, raw_dict=raw_dict)
        blob = (r.stdout + r.stderr)
        ok = r.returncode != 0 and needle.lower() in blob.lower()
        check("E %s: rejected (%s)" % (tag, needle), ok,
              "" if ok else "rc=%d %s" % (r.returncode, blob[-300:]))

    # E1 swept-surface rejections (5.740): LINEAR_EXTRUSION with a non-CIRCLE
    # profile or an oblique extrusion vector; REVOLUTION with a non-LINE
    # generator, a generator perpendicular to the axis or out of the axial plane
    st = Step()
    sb = SolidBuilder(st)
    add_extruded(sb, 1.0, 0.0, 1.0, bad="profile_line")
    expect_fail("E1a_extrusion_profile", st.text(),
                "only CIRCLE, B_SPLINE_CURVE_WITH_KNOTS and RATIONAL_B_SPLINE_CURVE "
                "profiles are supported")

    st = Step()
    sb = SolidBuilder(st)
    add_extruded(sb, 1.0, 0.0, 1.0, bad="oblique")
    expect_fail("E1b_extrusion_oblique", st.text(),
                "not along the swept circle axis")

    st = Step()
    sb = SolidBuilder(st)
    add_revolved(sb, 1.0, 1.01, 0.0, 1.0, bad="generator_circle")
    expect_fail("E1c_revolution_generator", st.text(),
                "only LINE profiles are supported")

    st = Step()
    sb = SolidBuilder(st)
    add_revolved(sb, 1.0, 1.01, 0.0, 1.0, bad="perpendicular")
    expect_fail("E1d_revolution_perpendicular", st.text(),
                "perpendicular to the axis")

    st = Step()
    sb = SolidBuilder(st)
    add_revolved(sb, 1.0, 1.01, 0.0, 1.0, bad="skew")
    expect_fail("E1e_revolution_axial_plane", st.text(),
                "not in an axial plane")

    # 5.741 offset-surface rejections
    st = Step()
    sb = SolidBuilder(st)
    add_extruded(sb, 1.0, 0.0, 1.0, bad="offset_basis")
    expect_fail("E16_offset_basis", st.text(),
                "is not one of the supported analytic surfaces")

    st = Step()
    sb = SolidBuilder(st)
    add_offset_box(sb, 1.0, bad="nested")
    expect_fail("E17_offset_nested", st.text(),
                "nested offset surfaces are not supported")

    st = Step()
    sb = SolidBuilder(st)
    # caps use radius 1 while basis 1.5 - 1.5 collapses the resolved radius to 0
    add_offset_cylinder(sb, 1.5, -1.5, 0.0, 1.0, r_geom=1.0)
    expect_fail("E18_offset_collapse", st.text(),
                "collapses the basis CYLINDRICAL_SURFACE radius")

    st = Step()
    sb = SolidBuilder(st)
    add_offset_cylinder(sb, 0.75, 0.25, 0.0, 2.0, dist_text="$")
    expect_fail("E19_offset_distance", st.text(), "distance is not a number")

    # 5.742 b-spline rejections
    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="arch", bad="nonplanar")
    expect_fail("E20_bspline_nonplanar", st.text(),
                "profile is not perpendicular to the extrusion vector", tol="0.05")

    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="arch", bad="bound_mismatch")
    expect_fail("E21_bspline_bound_mismatch", st.text(),
                "is not a translate of the swept profile", tol="0.05")

    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="arch", bad="knots")
    expect_fail("E22_bspline_knots", st.text(),
                "knot vector length does not match")

    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="arch", bad="degree")
    expect_fail("E23_bspline_degree", st.text(),
                "degree must be an integer in [1, 25]")

    # a quadratic arch cannot honour tolerance 1e-9 within the 4096-point cap;
    # the importer refuses loudly instead of silently coarsening
    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="arch")
    expect_fail("E24_bspline_dense", st.text(),
                "discretisation exceeds 4096 points at this tolerance")

    # 5.743 rational B-spline (NURBS) rejections
    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="ratarch", bad="weights_count")
    expect_fail("E25_nurbs_weight_count", st.text(),
                "weight count does not match the control point count", tol="0.05")

    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="ratarch", bad="weight_zero")
    expect_fail("E26_nurbs_weight_zero", st.text(),
                "weights must be positive and finite", tol="0.05")

    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="ratarch", bad="bound_weights")
    expect_fail("E27_nurbs_bound_weights", st.text(),
                "weights do not match the swept profile", tol="0.05")

    # complex entity instance missing the B_SPLINE_CURVE_WITH_KNOTS component
    st = Step()
    sb = SolidBuilder(st)
    add_bspline_extruded(sb, 0.0, 1.0, kind="ratarch", bad="complex_partial")
    expect_fail("E28_nurbs_complex_partial", st.text(), "complex entity")

    # 5.744 closed B-spline surface rejections
    for tag, bad, needle in (
            ("E29_bsurf_bounds", "bounds",
             "carries bounds; only bound-free closed b-spline surfaces are supported"),
            ("E30_bsurf_open_u", "open_u",
             "is not closed in both parameter directions"),
            ("E31_bsurf_open_v", "open_v",
             "is not closed in both parameter directions"),
            ("E32_bsurf_seam", "seam",
             "closed u seam control points do not coincide"),
            ("E33_bsurf_grid", "grid",
             "control_points_list rows do not have equal length"),
            ("E34_bsurf_knots", "knots",
             "u knot vector length does not match the control point count"),
            ("E35_bsurf_degree", "degree",
             "u degree must be an integer in [1, 25]")):
        st = Step()
        sb = SolidBuilder(st)
        add_bspline_closed_surface(sb, kind="tube", bad=bad)
        expect_fail(tag, st.text(), needle, tol="0.05")

    # 5.746 revolved B-spline generator rejections
    for tag, bad, needle in (
            ("E41_revsurf_skew", "skew",
             "generator B-spline is not in an axial plane"),
            ("E42_revsurf_axis", "axis",
             "generator B-spline collapses the radius to the axis"),
            ("E43_revsurf_bulge", "bulge",
             "generator radius exceeds the circular bounds"),
            ("E44_revsurf_nonmonotone", "nonmonotone",
             "generator is not monotone along the revolution axis"),
            ("E45_revsurf_seam", "seam",
             "does not match the revolution generator")):
        st = Step()
        sb = SolidBuilder(st)
        add_revolved_bspline(sb, kind="quad", bad=bad)
        expect_fail(tag, st.text(), needle, tol="0.05")

    # 5.747 pole-closed B-spline surface rejections
    for tag, bad, needle in (
            ("E46_pole_open_u", "open_u",
             "is not closed in both parameter directions"),
            ("E47_pole_row", "pole",
             "pole control row does not collapse to a single point"),
            ("E48_pole_unclamped", "unclamped",
             "pole end knots are not clamped"),
            ("E49_pole_seam", "seam",
             "closed u seam control points do not coincide"),
            ("E50_pole_weight_seam", "weight_seam",
             "closed u seam weights do not coincide"),
            ("E51_pole_interior", "interior_pole",
             "interior control row collapses to a pole"),
            ("E52_pole_same", "same_pole",
             "pole points coincide"),
            ("E53_pole_bounds", "bounds",
             "carries bounds")):
        st = Step()
        sb = SolidBuilder(st)
        add_pole_surface(sb, kind="rsphere", bad=bad)
        expect_fail(tag, st.text(), needle, tol="0.05")

    # 5.748 trimmed B-spline patch rejections
    for tag, bad, needle in (
            ("E54_trim_nonrect", "nonrect",
             "trim edge is not axis-aligned in parameter space"),
            ("E55_trim_unaligned", "unaligned",
             "trim loop boundary is not aligned with surface knot breaks"),
            ("E56_trim_hole_outside", "hole_outside",
             "inner trim loop lies outside its outer loop"),
            ("E57_trim_holes_overlap", "holes_overlap",
             "inner trim loops overlap"),
            ("E58_trim_no_pcurve", "no_pcurve",
             "has no PCURVE on surface"),
            ("E59_trim_bad_curve2d", "bad_curve2d",
             "must be a LINE or degree-1 B-spline"),
            ("E60_trim_plain_edge", "plain_edge",
             "SURFACE_CURVE with PCURVE is required"),
            ("E61_trim_c3d_off", "c3d_off",
             "3D curve does not lie on the PCURVE endpoints")):
        st = Step()
        sb = SolidBuilder(st)
        add_trimmed_surface(sb, q2_patches if bad == "holes_overlap" else q1_patches,
                            bad=bad)
        expect_fail(tag, st.text(), needle, tol="0.05")

    st = Step()
    sb = SolidBuilder(st)
    add_trimmed_surface(sb, q1_patches)
    expect_fail("E62_trim_dense", st.text(),
                "discretisation exceeds 16384 points at this tolerance")

    # 5.749 assembly placement rejections
    a_bad_places = [
        ((0.0, 0.0, 0.0), (1, 0, 0), (0, 0, 1)),
        ((3.0, -2.0, 0.5), (1, 0, 0), (0, 0, 1)),
    ]
    for tag, bad, needle, extra in (
            ("E63_asm_no_rrwt", "no_idt",
             "missing REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION", {}),
            ("E64_asm_no_rrwt_op", "no_rrwt_op",
             "has no ITEM_DEFINED_TRANSFORMATION operator", {}),
            ("E65_asm_nonframe", "nonframe",
             "requires two AXIS2_PLACEMENT_3D frames", {}),
            ("E66_asm_orphan", "orphan",
             "is outside the assembly hierarchy", {}),
            ("E67_asm_conflict", "conflict",
             "conflicting transformations for representation", {}),
            ("E68_asm_rep_place", "rep_place",
             "has a non-identity representation placement", {}),
            ("E69_asm_bad_sdr", "bad_sdr",
             "has no representation", {}),
            ("E70_asm_no_pd_shape", "no_pd_shape",
             "has no PRODUCT_DEFINITION_SHAPE", {}),
            ("E71_asm_nauo_links", "nauo_links",
             "has malformed product links", {}),
            ("E72_asm_cycle", "cycle",
             "assembly cycle at product definition", {"extra_root": True})):
        st = Step()
        add_assembly(st, a_bad_places, bad=bad, **extra)
        expect_fail(tag, st.text(), needle)

    st = Step()
    sb = SolidBuilder(st)
    add_bspline_closed_surface(sb, kind="tube")
    expect_fail("E36_bsurf_dense", st.text(),
                "discretisation exceeds 16384 points at this tolerance")

    # 5.745 rational B-spline surface rejections
    for tag, bad, needle in (
            ("E37_nurbsurf_weight_grid", "weight_row",
             "weight grid does not match the control net"),
            ("E38_nurbsurf_weight_zero", "weight_zero",
             "weights must be positive and finite"),
            ("E39_nurbsurf_weight_seam", "weight_seam",
             "closed u seam weights do not coincide"),
            ("E40_nurbsurf_complex_partial", "complex_partial",
             "complex entity")):
        st = Step()
        sb = SolidBuilder(st)
        add_bspline_closed_surface(sb, kind="rtorus", bad=bad)
        expect_fail(tag, st.text(), needle, tol="0.05")

    # E2 ellipse edge (outside LINE/CIRCLE)
    st, sb = case_text()
    ell = st.add("ELLIPSE('',#1,0.5,0.25)")
    expect_fail("E2_ellipse", st.text(), "outside the planar-facet subset")

    # E3 inner bound lying outside its outer loop (hole validity)
    st = Step()
    sb = SolidBuilder(st)
    add_plate_hole(sb, L=2.0, h=1.0, r=0.5, cx=5.0)
    expect_fail("E3_inner_outside", st.text(), "lies outside its outer loop")

    # E13 toroidal face carrying a bound (only bound-free tori supported)
    st = Step()
    sb = SolidBuilder(st)
    add_closed_surface(sb, "torus", R=1.0, r=0.25, with_bound=True)
    expect_fail("E13_torus_bound", st.text(), "carries bounds")

    # E14 torus minor radius >= major radius (self-intersecting horn/spindle)
    st = Step()
    sb = SolidBuilder(st)
    add_closed_surface(sb, "torus", R=1.0, r=1.0)
    expect_fail("E14_torus_minor", st.text(), "major_radius > minor_radius")

    # E15 spherical zone with both circular bounds at the same latitude
    st = Step()
    sb = SolidBuilder(st)
    add_sphere_zone_solid(sb, R=1.0, z0=0.5, z1=0.5)
    expect_fail("E15_zone_same_station", st.text(), "same axial station")

    # E4 vertex off plane: tilt one face's PLANE normal so its vertices no
    # longer lie on the plane (the edges stay on their own LINEs)
    st, sb = case_text()
    txt = st.text().replace("DIRECTION('',(0.,0.,1.))",
                            "DIRECTION('',(0.,0.1,1.))", 1)
    txt = txt.replace("DIRECTION('',(1.,0.,0.))",
                      "DIRECTION('',(1.,0.,0.))", 1)
    check("E4 fixture changed", "0.1,1." in txt)
    expect_fail("E4_off_plane", txt, "off its PLANE")

    # E5 complex entity instance
    st, sb = case_text()
    txt = st.text().replace("ENDSEC;\nEND-ISO-10303-21;",
                            "#%d = (GEOMETRIC_REPRESENTATION_ITEM() "
                            "REPRESENTATION_ITEM(''));\nENDSEC;\nEND-ISO-10303-21;"
                            % (st.next + 5))
    expect_fail("E5_complex", txt, "complex entity")

    # E6 dangling reference
    st, sb = case_text()
    txt = re.sub(r"ENDSEC;\nEND-ISO-10303-21;",
                 "#999 = ADVANCED_FACE('bad',(#9999),#9999,.T.);\nENDSEC;\n"
                 "END-ISO-10303-21;", st.text())
    # reach it through the shell: replace first face id in CLOSED_SHELL by #999
    m = re.search(r"CLOSED_SHELL\('',\(#(\d+)", st.text())
    txt = txt.replace("CLOSED_SHELL('',(#%s" % m.group(1),
                      "CLOSED_SHELL('',(#999", 1)
    expect_fail("E6_dangling", txt, "not defined")

    # E7 loop not connected: flip the orientation of the first ORIENTED_EDGE
    st, sb = case_text()
    txt = st.text()
    m = re.search(r"(ORIENTED_EDGE\('',\*,\*,#\d+,)\.T\.", txt)
    txt = txt[:m.start(1)] + m.group(1) + ".F." + txt[m.end():]
    expect_fail("E7_broken_loop", txt, "not connected")

    # E8 degenerate face: append a collinear triangle face to the cube shell
    st, sb = case_text()
    txt = st.text()
    m = re.search(r"CLOSED_SHELL\('',\((#[0-9,#]+)\)\)", txt)
    deg = """#900 = CARTESIAN_POINT('',(0.,0.,0.));
#901 = CARTESIAN_POINT('',(1.,0.,0.));
#902 = CARTESIAN_POINT('',(0.5,0.,0.));
#903 = VERTEX_POINT('',#900);
#904 = VERTEX_POINT('',#901);
#905 = VERTEX_POINT('',#902);
#906 = DIRECTION('',(1.,0.,0.));
#907 = VECTOR('',#906,1.);
#908 = LINE('',#900,#907);
#909 = EDGE_CURVE('',#903,#905,#908,.T.);
#910 = EDGE_CURVE('',#905,#904,#908,.T.);
#911 = EDGE_CURVE('',#904,#903,#908,.T.);
#912 = ORIENTED_EDGE('',*,*,#909,.T.);
#913 = ORIENTED_EDGE('',*,*,#910,.T.);
#914 = ORIENTED_EDGE('',*,*,#911,.T.);
#915 = EDGE_LOOP('',(#912,#913,#914));
#916 = FACE_OUTER_BOUND('',#915,.T.);
#917 = DIRECTION('',(0.,0.,1.));
#918 = AXIS2_PLACEMENT_3D('',#900,#917,#906);
#919 = PLANE('',#918);
#920 = ADVANCED_FACE('',(#916),#919,.T.);
"""
    txt = txt.replace("ENDSEC;\nEND-ISO-10303-21;", deg + "ENDSEC;\nEND-ISO-10303-21;")
    txt = txt.replace("CLOSED_SHELL('',(%s))" % m.group(1),
                      "CLOSED_SHELL('',(%s,#920))" % m.group(1))
    expect_fail("E8_degenerate", txt, "degenerate")

    # E9 endpoints off LINE: retarget a LINE's own DIRECTION so the edge is
    # no longer parallel to the curve it references
    st, sb = case_text()
    txt = st.text()
    ids = {int(k): v for k, v in re.findall(r"#(\d+) = (.*);", txt)}
    vec_id = next(int(re.match(r"LINE\('',#\d+,#(\d+)", v).group(1))
                  for v in ids.values() if v.startswith("LINE("))
    dir_id = int(re.search(r"VECTOR\('',#(\d+)", ids[vec_id]).group(1))
    old = ids[dir_id]
    v = [float(x) for x in re.findall(r"\(([^()]*)\)", old)[-1].split(",")]
    newd = (0.0, 0.0, 1.0) if abs(v[2]) < 0.5 else (1.0, 0.0, 0.0)
    txt = txt.replace("#%d = %s;" % (dir_id, old),
                      "#%d = DIRECTION('',%s);" % (dir_id, fvec(newd)))
    expect_fail("E9_off_line", txt, "LINE")

    # E10 OPEN_SHELL instead of CLOSED_SHELL
    st, sb = case_text()
    txt = st.text().replace("CLOSED_SHELL(", "OPEN_SHELL(")
    expect_fail("E10_open_shell", txt, "outside the planar-facet subset")

    # E11 not a STEP file
    expect_fail("E11_not_step", "solid foo\nendsolid foo\n", "ISO-10303-21")

    # E12 dictionary gates
    r, _ = run_brep(pa, "E12_unknown", extra="    foo 1;\n")
    check("E12 unknown key rejected",
          r.returncode != 0 and "unknown key" in (r.stdout + r.stderr))
    r, _ = run_brep(pa, "E12_notol", raw_dict='brepImport\n{\n    input "%s";\n}\n' % pa)
    check("E12 missing tolerance rejected",
          r.returncode != 0 and "needs tolerance" in (r.stdout + r.stderr))
    r, _ = run_brep(pa, "E12_negtol", tol="-1e-9")
    check("E12 negative tolerance rejected",
          r.returncode != 0 and "tolerance" in (r.stdout + r.stderr))
    r, _ = run_brep(os.path.join(work, "nope.step"), "E12_missing")
    check("E12 missing input file rejected",
          r.returncode != 0 and "cannot open" in (r.stdout + r.stderr))

    shutil.rmtree(work, ignore_errors=True)
    if fails:
        print("brep import verification FAILED (%d)" % len(fails))
        raise SystemExit(1)
    print("brep import verification OK")


if __name__ == "__main__":
    main()