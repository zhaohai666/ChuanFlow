// Unit tests for the axisymmetric wedge source (5.415, T11): case-block
// parsing and refusal, prism wedge geometry through the gmsh reader, and the
// per-cell assembly of the cylindrical geometric terms against closed forms
// that are EXACT on the chosen fields (solid-body rotation, uniform swirl, a
// free vortex's radial balance, linear and quadratic scalars, a line source).
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "cf/common/Error.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/GmshMesh.h"
#include "cf/fvm/WedgeSource.h"

#ifndef CF_MESH_DIR
#define CF_MESH_DIR "."
#endif

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                       \
    do {                                                                       \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }     \
        else          { std::cout << "ok:   " << (msg) << "\n"; }               \
    } while (0)

static bool near(double a, double b, double tol = 1e-10)
{
    return std::abs(a - b) < tol;
}

static std::string meshPath(const char* name)
{
    return std::string(CF_MESH_DIR) + "/" + name;
}

static bool threw(bool& caught, const std::function<void()>& fn)
{
    try { fn(); } catch (const Error&) { caught = true; }
    return caught;
}

int main()
{
    // ---- the case block ----
    {
        CHECK(!WedgeSource::fromDict(Dictionary::parseString("nu 1.0;")).active(),
              "parse: no axisymmetric block -> inactive");
        CHECK(!WedgeSource::fromDict(Dictionary::parseString(
                  "axisymmetric { on false; }")).active(),
              "parse: on false -> inactive");

        const WedgeSource w = WedgeSource::fromDict(Dictionary::parseString(
            "axisymmetric { on true; origin (1 2 3); axis (0 2 0); }"));
        CHECK(w.active() && near(w.origin().x, 1) && near(w.origin().z, 3)
                  && near(w.axis().y, 1) && near(w.axis().x, 0),
              "parse: origin kept, axis normalised");

        bool caught = false;
        threw(caught, [] { WedgeSource::fromDict(Dictionary::parseString(
              "axisymmetric { axis (0 0 0); }")); });
        CHECK(caught, "parse: zero axis refused");

        caught = false;
        threw(caught, [] { WedgeSource::fromDict(Dictionary::parseString(
              "axisymmetric { swirl true; }")); });
        CHECK(caught, "parse: unknown key refused");

        caught = false;
        threw(caught, [] { WedgeSource::fromDict(Dictionary::parseString(
              "axisymmetric { origin (1 2); }")); });
        CHECK(caught, "parse: malformed origin refused");
    }

    // ---- the prism wedge mesh: geometry through the gmsh reader ----
    polyMesh prismMesh = GmshMesh::fromFile(meshPath("wedgeAnnulus_16.msh"));
    {
        scalar volSum = 0;
        for (const scalar v : prismMesh.cellVolumes()) volSum += v;
        // 0.08 x 0.005 x 0.005 swept as 32 prisms
        CHECK(prismMesh.nCells() == 32, "prism wedge: 32 prism cells");
        CHECK(near(volSum, 0.08 * 0.005 * 0.005, 1e-14), "prism wedge: exact volume");

        // closure: the oriented area vectors of every cell sum to zero
        std::vector<Vector> acc(static_cast<std::size_t>(prismMesh.nCells()), Vector::zero());
        for (label f = 0; f < prismMesh.nFaces(); ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            acc[static_cast<std::size_t>(prismMesh.owner()[u])] += prismMesh.faceSf()[u];
            if (f < prismMesh.nInternalFaces())
                acc[static_cast<std::size_t>(prismMesh.neighbour()[u])] -= prismMesh.faceSf()[u];
        }
        double worst = 0;
        for (const Vector& a : acc) worst = std::max(worst, static_cast<double>(mag(a)));
        CHECK(worst < 1e-16, "prism wedge: closed faces");

        const WedgeSource w = WedgeSource::fromDict(Dictionary::parseString(
            "axisymmetric { on true; origin (0 0 0); axis (0 0 1); }"));
        bool radiiOk = true;
        for (label c = 0; c < prismMesh.nCells(); ++c)
        {
            const Vector& p = prismMesh.cellCentres()[static_cast<std::size_t>(c)];
            if (!near(w.radius(prismMesh, c), std::sqrt(p.x * p.x + p.y * p.y), 1e-12))
                radiiOk = false;
        }
        CHECK(radiiOk, "prism wedge: cell-centre radius from the axis");
    }

    // ---- momentum assembly on a slab whose centres sit at y = 0 ----
    // cells (4 1 2) over x in [0.05, 0.25]: every centre has y = 0, so e_r is
    // exactly (1 0 0) and the 1/r terms divide the plain x coordinate.
    const Dictionary wDict = Dictionary::parseString(
        "axisymmetric { on true; origin (0 0 0); axis (0 0 1); }");
    const WedgeSource w = WedgeSource::fromDict(wDict);
    polyMesh slab = BlockMesh::create({0.05, -0.01, 0.0}, {0.25, 0.01, 0.04}, 4, 1, 2);

    {
        // solid-body rotation u = omega x p: centrifugal omega^2 r, and the
        // viscous curvature and swirl terms cancel EXACTLY (du_t/dr = omega).
        // The circumferential component omega*x is linear in x and constant on
        // the x-normal faces, so fixedValue there makes the reconstructed
        // gradient exact; the y and z faces carry no x-flux and stay inert.
        volVectorField U(slab, "U");
        const scalar om = 2.0, nu = 0.25;
        for (label c = 0; c < slab.nCells(); ++c)
            U.internalField()[static_cast<std::size_t>(c)] = Vector{0, om * slab.cellCentres()[static_cast<std::size_t>(c)].x, 0};
        U.setPatchValue(slab.patchIdByName("xmin"), "fixedValue", Vector{0, om * 0.05, 0});
        U.setPatchValue(slab.patchIdByName("xmax"), "fixedValue", Vector{0, om * 0.25, 0});
        U.setPatchValue(slab.patchIdByName("ymin"), "zeroGradient", Vector::zero());
        U.setPatchValue(slab.patchIdByName("ymax"), "zeroGradient", Vector::zero());
        U.setPatchValue(slab.patchIdByName("zmin"), "zeroGradient", Vector::zero());
        U.setPatchValue(slab.patchIdByName("zmax"), "zeroGradient", Vector::zero());

        Field<Vector> f;
        w.momentumForce(slab, U, nu, Schemes{}, f);
        bool exact = true;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar r = slab.cellCentres()[u].x;
            exact = exact && near(f[u].x, om * om * r, 1e-9 * om * om * r)
                       && std::abs(f[u].y) < 1e-9 && std::abs(f[u].z) < 1e-9;
        }
        CHECK(exact, "solid-body rotation: force = omega^2 r e_r, tangential cancels");
    }

    {
        // free vortex u_theta = Gamma / (2 pi r): the centrifugal row is the
        // static pressure-gradient balance dp/dr = u_theta^2 / r and needs no
        // gradient reconstruction at all (u_r = 0), so it is exact per cell.
        volVectorField U(slab, "U");
        const scalar gam = 1.0;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar r = slab.cellCentres()[u].x;
            U.internalField()[u] = Vector{0, gam / (2 * M_PI) / r, 0};
        }
        Field<Vector> f;
        w.momentumForce(slab, U, 0.01, Schemes{}, f);
        bool balance = true;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar r = slab.cellCentres()[u].x;
            const scalar ut = gam / (2 * M_PI) / r;
            // dp/dr = u_theta^2 / r = Gamma^2 / (4 pi^2 r^3)
            balance = balance && near(f[u].x, ut * ut / r, 1e-12 * ut * ut / r);
        }
        CHECK(balance, "Rankine vortex: radial force equals the analytic dp/dr = u_t^2/r");
    }

    {
        // uniform swirl u_theta = u0: constant component fields have an exact
        // zero Gauss gradient (closed faces), so what survives is the viscous
        // curvature -nu u0 / r^2 in the tangential row.
        volVectorField U(slab, "U", Vector{0, 0.5, 0});
        Field<Vector> f;
        const scalar nu = 0.1, u0 = 0.5;
        w.momentumForce(slab, U, nu, Schemes{}, f);
        bool ok = true;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar r = slab.cellCentres()[u].x;
            ok = ok && near(f[u].x, u0 * u0 / r, 1e-12 * u0 * u0 / r)
                     && near(f[u].y, -nu * u0 / (r * r), 1e-12 * nu * u0 / (r * r))
                     && std::abs(f[u].z) < 1e-12;
        }
        CHECK(ok, "uniform swirl: centrifugal u0^2/r and viscous curvature -nu u0/r^2");
    }

    {
        // scalar source with an exact supplied gradient: phi = r^2 has
        // (1/r) dphi/dr = 2, so the extensive source is 2 Gamma V per cell.
        const auto& cc = slab.cellCentres();
        Field<scalar> phi(static_cast<std::size_t>(slab.nCells()));
        Field<Vector> g(static_cast<std::size_t>(slab.nCells()));
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            phi[u] = cc[u].x * cc[u].x;
            g[u] = Vector{2 * cc[u].x, 0, 0};
        }
        Field<scalar> src;
        w.scalarSource(slab, phi, g, 3.0, src);
        bool ok = true;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            ok = ok && near(src[u], 2.0 * 3.0 * slab.cellVolumes()[u], 1e-14);
        }
        CHECK(ok, "scalar source: phi = r^2 gives the constant 2 Gamma V");
    }

    {
        // continuity source: u = Q r e_r (a line source) gives -V Q exactly.
        const auto& cc = slab.cellCentres();
        Field<Vector> U(static_cast<std::size_t>(slab.nCells()));
        const scalar Q = 0.75;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            U[u] = Vector{Q * cc[u].x, Q * cc[u].y, 0};
        }
        Field<scalar> src;
        w.continuitySource(slab, U, src);
        bool ok = true;
        for (label c = 0; c < slab.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            ok = ok && near(src[u], -Q * slab.cellVolumes()[u], 1e-14);
        }
        CHECK(ok, "continuity source: -V u_r/r = -V Q for a line source");
    }

    {
        // a cell centre ON the axis takes a zero source instead of dividing
        // by the radius floor, and nothing downstream turns into NaN.
        polyMesh mid = BlockMesh::create({-0.15, -0.01, 0.0}, {0.15, 0.01, 0.04}, 3, 1, 1);
        volVectorField U(mid, "U", Vector{0, 0.4, 0});
        Field<Vector> f;
        w.momentumForce(mid, U, 0.1, Schemes{}, f);
        bool axisZero = true, finite = true;
        for (label c = 0; c < mid.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (std::abs(mid.cellCentres()[u].x) < 1e-12 && mag(f[u]) != 0) axisZero = false;
            finite = finite && std::isfinite(f[u].x) && std::isfinite(f[u].y)
                                  && std::isfinite(f[u].z);
        }
        CHECK(axisZero && finite, "axis cell: zero source at r = 0, no NaN anywhere");
    }

    if (failures)
    {
        std::cout << failures << " wedge source checks failed\n";
        return 1;
    }
    std::cout << "all wedge source checks passed\n";
    return 0;
}
