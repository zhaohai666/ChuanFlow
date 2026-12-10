// 5.445: the total-pressure boundary on both fields. The anchors here are the
// refusals that stop a half-wired boundary (zero direction, a partner on
// another mesh, a partner that was never handed over) and the Bernoulli
// face-value itself: speed sqrt(2 (p0 - p)) along the direction, clamped to
// zero on backflow, and p0 - |U|^2/2 on the pressure side -- each rebuilt live
// from the partner field, because a total pressure is a statement about the
// flow that is there now, not the one the case was loaded with.
#include <cmath>
#include <functional>
#include <iostream>

#include "cf/common/Error.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/Fields.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                      \
    do {                                                                      \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }  \
        else          { std::cout << "ok:   " << (msg) << "\n"; }             \
    } while (0)

namespace
{

bool threwError(const std::function<void()>& fn)
{
    try { fn(); }
    catch (const Error&) { return true; }
    return false;
}

polyMesh box(const Vector& size, const Vector& cells, const BlockSides& s)
{
    return BlockMesh::create(Vector::zero(), size,
                             static_cast<label>(cells.x), static_cast<label>(cells.y),
                             static_cast<label>(cells.z), s);
}

// a boundary face of the named patch
label faceOf(const polyMesh& m, const char* patch)
{
    const label pid = m.patchIdByName(patch);
    const polyMesh::Patch& pa = m.patches()[static_cast<std::size_t>(pid)];
    return pa.start;
}

} // namespace

int main()
{
    polyMesh m = box(Vector{0.1, 0.04, 0.02}, Vector{4, 4, 1}, BlockSides{});
    volVectorField U(m, "U");
    volScalarField p(m, "p");

    // ---- refusals: a total pressure that cannot mean anything dies ----
    CHECK(threwError([&] {
        U.setPatchTotalPressure(0, 1.0, Vector::zero(), p);
    }), "zero flow direction refused");
    CHECK(threwError([&] {
        polyMesh m2 = box(Vector{0.1, 0.04, 0.02}, Vector{2, 2, 1}, BlockSides{});
        volScalarField p2(m2, "p");
        U.setPatchTotalPressure(0, 1.0, Vector{1, 0, 0}, p2);
    }), "velocity totalPressure on another mesh refused");
    CHECK(threwError([&] {
        polyMesh m2 = box(Vector{0.1, 0.04, 0.02}, Vector{2, 2, 1}, BlockSides{});
        volVectorField U2(m2, "U");
        p.setPatchTotalPressure(0, 1.0, U2);
    }), "pressure totalPressure on another mesh refused");

    // a patch typed totalPressure without its partner is a half-wired
    // boundary: the read must die loudly, not read a null field
    CHECK(threwError([&] {
        volScalarField q(m, "q");
        q.setPatchValue(m.patchIdByName("xmin"), "totalPressure", 1.0);
        scalar c = 0, k = 0;
        q.linearise(faceOf(m, "xmin"), c, k);
    }), "scalar totalPressure without velocity partner refused");
    CHECK(threwError([&] {
        volVectorField v(m, "v");
        v.setPatchValue(m.patchIdByName("xmin"), "totalPressure", Vector{1, 0, 0});
        scalar c = 0, k = 0;
        v.linearise(faceOf(m, "xmin"), 0, c, k);
    }), "vector totalPressure without pressure partner refused");

    // ---- the Bernoulli face value, live from the partner ----
    const label inlet = m.patchIdByName("xmin");
    const label fIn = faceOf(m, "xmin");
    const label owner = m.owner()[static_cast<std::size_t>(fIn)];

    // velocity side: p_owner = p0 - head -> face speed sqrt(2 head) along +x
    U.setPatchTotalPressure(inlet, 2.0, Vector{2, 0, 0}, p);  // dir normalised
    p.internalField()[static_cast<std::size_t>(owner)] = 1.2;
    Vector uf = U.faceValue(fIn);
    CHECK(std::abs(uf.x - std::sqrt(1.6)) < 1e-12 && std::abs(uf.y) < 1e-12
              && std::abs(uf.z) < 1e-12,
          "face speed is sqrt(2 (p0 - p)) along the direction");

    // backflow (p >= p0) clamps to zero instead of sucking fluid in
    p.internalField()[static_cast<std::size_t>(owner)] = 2.5;
    uf = U.faceValue(fIn);
    CHECK(mag(uf) == 0.0, "backflow clamps the face speed to zero");

    // live: the same read follows the partner without any re-wiring
    p.internalField()[static_cast<std::size_t>(owner)] = 1.0;
    uf = U.faceValue(fIn);
    CHECK(std::abs(uf.x - std::sqrt(2.0)) < 1e-12, "face value reads the partner live");

    // pressure side: p_f = p0 - |U|^2 / 2, same live rule
    const label outlet = m.patchIdByName("xmax");
    const label fOut = faceOf(m, "xmax");
    const label oOut = m.owner()[static_cast<std::size_t>(fOut)];
    p.setPatchTotalPressure(outlet, 3.0, U);
    U.internalField()[static_cast<std::size_t>(oOut)] = Vector{0.6, 0.8, 0.0};
    CHECK(std::abs(p.faceValue(fOut) - (3.0 - 0.5)) < 1e-12,
          "pressure face carries p0 - |U|^2/2");
    U.internalField()[static_cast<std::size_t>(oOut)] = Vector{2.0, 0.0, 0.0};
    CHECK(std::abs(p.faceValue(fOut) - 1.0) < 1e-12,
          "pressure face follows the velocity live");

    // totalPressureBc exposes the parameters so a solver can mirror them
    scalar p0 = 0;
    Vector dir;
    const volScalarField* partner = nullptr;
    CHECK(U.totalPressureBc(inlet, p0, dir, partner) && p0 == 2.0
              && std::abs(dir.x - 1.0) < 1e-12 && partner == &p,
          "totalPressureBc reports the wired parameters");
    CHECK(!U.totalPressureBc(outlet, p0, dir, partner),
          "a plain patch is not a total pressure");

    if (failures)
    {
        std::cout << failures << " totalPressure checks FAILED\n";
        return 1;
    }
    std::cout << "totalPressure: all checks pass\n";
    return 0;
}
