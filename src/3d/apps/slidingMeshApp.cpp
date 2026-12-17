// chflow-3d-sliding-mesh (5.501 S1): transient sliding mesh -- a rotating
// annular rotor zone turns by omega*dt per step against a fixed stator zone,
// the GCL of the rotation is measured after every move, and the non-conformal
// interface at r = r_m transfers a scalar conservatively through azimuthal
// overlap weights. See SlidingMesh.h and AnnularMesh.h for the kernel.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/AnnularMesh.h"
#include "cf/fvm/Ale.h"
#include "cf/fvm/MeshMotion.h"
#include "cf/fvm/SlidingMesh.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

constexpr scalar piScalar = 3.14159265358979323846;

scalar cellAngle(const Vector& p, const Vector& axis, const Vector& origin)
{
    const scalar m = mag(axis);
    const Vector n = axis / m;
    Vector ref = Vector{1, 0, 0};
    if (std::abs(n.y) < std::abs(n.x) && std::abs(n.y) <= std::abs(n.z))
        ref = Vector{0, 1, 0};
    else if (std::abs(n.z) < std::abs(n.x) && std::abs(n.z) < std::abs(n.y))
        ref = Vector{0, 0, 1};
    Vector t = ref - n * dot(n, ref);
    const Vector e1 = t / mag(t);
    const Vector e2 = cross(n, e1);
    const Vector r = p - origin;
    const Vector rp = r - n * dot(n, r);
    scalar a = std::atan2(dot(rp, e2), dot(rp, e1));
    while (a < 0) a += 2.0 * piScalar;
    while (a >= 2.0 * piScalar) a -= 2.0 * piScalar;
    return a;
}

struct TrigField
{
    scalar a = 0, b = 0, c = 0;
};

TrigField readField(const Dictionary& d, const std::string& who)
{
    if (!d.has("a")) cfFatal(who + ": needs a");
    TrigField f;
    f.a = d.getScalar("a");
    f.b = d.getScalarOr("b", 0.0);
    f.c = d.getScalarOr("c", 0.0);
    return f;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-sliding-mesh <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("slidingMesh"))
            cfFatal("slidingMeshApp: needs a slidingMesh{} declaration");
        const Dictionary& sd = caseDict.getDict("slidingMesh");

        Vector axis{0, 0, 1}, origin = Vector::zero();
        if (sd.has("axis"))
        {
            const auto v = sd.getScalarList("axis");
            if (v.size() != 3) cfFatal("slidingMesh: axis needs three components");
            axis = Vector{v[0], v[1], v[2]};
        }
        if (sd.has("origin"))
        {
            const auto v = sd.getScalarList("origin");
            if (v.size() != 3) cfFatal("slidingMesh: origin needs three components");
            origin = Vector{v[0], v[1], v[2]};
        }
        Vector centre{origin.x, origin.y, 0.0};
        if (sd.has("centre"))
        {
            const auto v = sd.getScalarList("centre");
            if (v.size() != 2) cfFatal("slidingMesh: centre needs two components");
            centre = Vector{v[0], v[1], 0.0};
        }
        const scalar omega = sd.getScalarOr("omega", 0.0);
        const scalar dt = sd.getScalarOr("dt", 0.0);
        const int steps = static_cast<int>(sd.getScalarOr("steps", 0.0));
        const int reportEvery = static_cast<int>(sd.getScalarOr("reportEvery", 1.0));
        if (!std::isfinite(omega)) cfFatal("slidingMesh: omega must be finite");
        if (!(dt > 0) || !std::isfinite(dt)) cfFatal("slidingMesh: dt must be positive");
        if (steps < 0) cfFatal("slidingMesh: steps must be non-negative");
        if (reportEvery < 1) cfFatal("slidingMesh: reportEvery must be >= 1");
        if (std::abs(origin.z) > 1e-12)
            cfFatal("slidingMesh: origin.z must be 0 for the annular zones");

        if (!sd.has("rotor") || !sd.has("stator"))
            cfFatal("slidingMesh: needs rotor{} and stator{} zones");
        AnnularSpec rotorSpec = readAnnularSpec(sd.getDict("rotor"), "sliding rotor");
        AnnularSpec statorSpec = readAnnularSpec(sd.getDict("stator"), "sliding stator");
        rotorSpec.centre = centre;
        statorSpec.centre = centre;
        if (std::abs(rotorSpec.r1 - statorSpec.r0) > 1e-12 * std::max(rotorSpec.r1, 1.0))
            cfFatal("slidingMesh: rotor outer radius must equal stator inner radius");
        if (rotorSpec.nt != statorSpec.nt || rotorSpec.nz != statorSpec.nz
            || std::abs(rotorSpec.z0 - statorSpec.z0) > 1e-12
            || std::abs(rotorSpec.z1 - statorSpec.z1) > 1e-12)
            cfFatal("slidingMesh: rotor and stator must share nt, nz and z range");

        const TrigField fr = sd.has("rotorField")
            ? readField(sd.getDict("rotorField"), "slidingMesh rotorField")
            : TrigField{};
        const TrigField fs = sd.has("statorField")
            ? readField(sd.getDict("statorField"), "slidingMesh statorField")
            : TrigField{};

        polyMesh rotor = buildAnnularMesh(rotorSpec);
        polyMesh stator = buildAnnularMesh(statorSpec);
        const Field<scalar> rotorVol0 = rotor.cellVolumes();

        Field<scalar> phiR(static_cast<std::size_t>(rotor.nCells()), 0.0);
        Field<scalar> phiS(static_cast<std::size_t>(stator.nCells()), 0.0);
        for (label c = 0; c < rotor.nCells(); ++c)
        {
            const scalar th = cellAngle(rotor.cellCentres()[static_cast<std::size_t>(c)],
                                        axis, origin);
            phiR[static_cast<std::size_t>(c)] =
                fr.a + fr.b * std::cos(th) + fr.c * std::sin(th);
        }
        for (label c = 0; c < stator.nCells(); ++c)
        {
            const scalar th = cellAngle(stator.cellCentres()[static_cast<std::size_t>(c)],
                                        axis, origin);
            phiS[static_cast<std::size_t>(c)] =
                fs.a + fs.b * std::cos(th) + fs.c * std::sin(th);
        }

        SlidingInterface r2s = buildSlidingInterface(rotor, rotorSpec.outerName,
                                                     stator, statorSpec.innerName,
                                                     axis, origin);
        SlidingInterface s2r = buildSlidingInterface(stator, statorSpec.innerName,
                                                     rotor, rotorSpec.outerName,
                                                     axis, origin);
        log::info("SLIDING mesh: rotorCells ", rotor.nCells(), " statorCells ",
                  stator.nCells(), " rotorFaces ", r2s.donor.size(),
                  " statorFaces ", r2s.target.size());

        auto report = [&](int step, scalar angle, scalar maxGcl, scalar maxVolDrift)
        {
            const Field<scalar>& donorR = phiR;
            const std::vector<scalar> toS = transferSliding(r2s, donorR);
            const std::vector<scalar> toR = transferSliding(s2r, phiS);
            const SlidingTransferStats stS = slidingTransferStats(r2s, donorR, toS);
            const SlidingTransferStats stR = slidingTransferStats(s2r, phiS, toR);
            log::info("SLIDING step ", step, ": t ", num(step * dt), " angle ", num(angle),
                      " maxGcl ", num(maxGcl), " maxVolDrift ", num(maxVolDrift),
                      " rowErrR ", num(stR.rowError), " rowErrS ", num(stS.rowError),
                      " consR ", num(stR.conservationError), " consS ", num(stS.conservationError));
            for (std::size_t j = 0; j < s2r.target.size(); ++j)
            {
                const SlidingInterfaceFace& f = s2r.target[j];
                log::info("SLIDING rotorFace ", step, " ", j, ": theta ", num(f.theta),
                          " r ", num(f.radius), " area ", num(f.area),
                          " donor ", num(phiR[static_cast<std::size_t>(f.cell)]),
                          " value ", num(toR[j]));
            }
            for (std::size_t i = 0; i < r2s.target.size(); ++i)
            {
                const SlidingInterfaceFace& f = r2s.target[i];
                log::info("SLIDING statorFace ", step, " ", i, ": theta ", num(f.theta),
                          " r ", num(f.radius), " area ", num(f.area),
                          " donor ", num(phiS[static_cast<std::size_t>(f.cell)]),
                          " value ", num(toS[i]));
            }
        };

        report(0, 0.0, 0.0, 0.0);
        for (int step = 1; step <= steps; ++step)
        {
            rotatePoints(rotor, axis, origin, omega * dt);
            // Rigid rotation is divergence-free and volume-preserving: the
            // solid-body face velocity at the new geometry sums to zero over
            // each closed cell, so the GCL residual is pure round-off.
            const Field<Vector> vVert =
                rigidRotationVertexVelocity(rotor, axis, origin, omega);
            const Field<scalar> gcl = gclResidual(rotor, rotorVol0, vVert, dt);
            scalar maxGcl = 0, maxVolDrift = 0;
            for (scalar r : gcl) maxGcl = std::max(maxGcl, std::abs(r));
            const Field<scalar>& rv = rotor.cellVolumes();
            scalar v0sum = 0, v1sum = 0;
            for (std::size_t c = 0; c < rotorVol0.size(); ++c)
            {
                maxVolDrift = std::max(maxVolDrift,
                                       std::abs(rv[c] - rotorVol0[c]) / rotorVol0[c]);
                v0sum += rotorVol0[c];
                v1sum += rv[c];
            }
            (void)v0sum;
            (void)v1sum;
            r2s = buildSlidingInterface(rotor, rotorSpec.outerName,
                                        stator, statorSpec.innerName, axis, origin);
            s2r = buildSlidingInterface(stator, statorSpec.innerName,
                                        rotor, rotorSpec.outerName, axis, origin);
            if (step % reportEvery == 0 || step == steps)
                report(step, omega * step * dt, maxGcl, maxVolDrift);
        }
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("slidingMeshApp: ", e.what());
        return 1;
    }
}
