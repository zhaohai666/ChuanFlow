#include "cf/fvm/Dpm.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

Vector vectorFromList(const std::vector<double>& v, const std::string& what)
{
    if (v.size() != 3)
        cfFatal("dpm: " + what + " needs exactly three components, got "
                + std::to_string(v.size()));
    return Vector{v[0], v[1], v[2]};
}

bool finiteVector(const Vector& v)
{
    return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

constexpr scalar piScalar = 3.14159265358979323846;

scalar carrierTemperature(const DpmHeatTransfer& h, const Vector& x)
{
    return h.carrierT + dot(h.gradient, x - h.reference);
}

} // namespace

void DpmConfig::validate() const
{
    if (streams.empty())
        cfFatal("dpm: at least one stream0{ point; velocity; diameter; density; count; }"
                " block is required");
    if (!(dt > 0) || !std::isfinite(dt))
        cfFatal("dpm: dt must be finite and positive (s)");
    if (maxSteps < 1)
        cfFatal("dpm: maxSteps must be at least 1");
    if (!(carrierRho > 0) || !std::isfinite(carrierRho))
        cfFatal("dpm: carrierRho must be finite and positive (kg/m3)");
    if (!finiteVector(gravity))
        cfFatal("dpm: gravity must be finite");
    if (heat.enabled)
    {
        if (heat.model != "ranzMarshall" && heat.model != "evaporation")
            cfFatal("dpm: heatTransfer model '" + heat.model
                    + "' is not implemented; use ranzMarshall or evaporation");
        if (!(heat.carrierT > 0) || !std::isfinite(heat.carrierT))
            cfFatal("dpm: heatTransfer carrierT must be finite and positive (K)");
        if (!(heat.particleT > 0) || !std::isfinite(heat.particleT))
            cfFatal("dpm: heatTransfer particleT must be finite and positive (K)");
        if (!(heat.gasK > 0) || !std::isfinite(heat.gasK))
            cfFatal("dpm: heatTransfer gasK must be finite and positive (W/(m K))");
        if (!(heat.gasCp > 0) || !std::isfinite(heat.gasCp))
            cfFatal("dpm: heatTransfer gasCp must be finite and positive (J/(kg K))");
        if (!(heat.particleCp > 0) || !std::isfinite(heat.particleCp))
            cfFatal("dpm: heatTransfer particleCp must be finite and positive (J/(kg K))");
        if (!finiteVector(heat.gradient) || !finiteVector(heat.reference))
            cfFatal("dpm: heatTransfer gradient and reference must be finite");
        if (heat.model == "evaporation")
        {
            if (!(heat.latentHeat > 0) || !std::isfinite(heat.latentHeat))
                cfFatal("dpm: heatTransfer evaporation needs a finite positive latentHeat");
            if (!(heat.Tsat > 0) || !std::isfinite(heat.Tsat))
                cfFatal("dpm: heatTransfer evaporation needs a finite positive Tsat");
            if (heat.particleT > heat.Tsat)
                cfFatal("dpm: heatTransfer evaporation needs particleT <= Tsat");
        }
    }
    if (drag != "schillerNaumann")
        cfFatal("dpm: drag law '" + drag + "' is not implemented; this increment"
                " only owns the published Schiller-Naumann sphere law");
    if (reportEvery < 1 || traceSteps < 0 || traceId < 0)
        cfFatal("dpm: reportEvery must be >= 1 and traceId/traceSteps non-negative");
    if (twoWay)
    {
        if (outerIterations < 1)
            cfFatal("dpm: twoWay outerIterations must be at least 1");
        if (!(twoWayRelax > 0) || twoWayRelax > 1)
            cfFatal("dpm: twoWayRelax must be in (0, 1]");
        if (!(twoWayTol > 0) || !std::isfinite(twoWayTol))
            cfFatal("dpm: twoWayTol must be finite and positive");
    }
    for (std::size_t i = 0; i < streams.size(); ++i)
    {
        const DpmStream& s = streams[i];
        if (!finiteVector(s.point) || !finiteVector(s.velocity))
            cfFatal("dpm: stream " + std::to_string(i)
                    + " has a non-finite point or velocity");
        if (!(s.diameter > 0) || !std::isfinite(s.diameter))
            cfFatal("dpm: stream " + std::to_string(i)
                    + " diameter must be finite and positive (m)");
        if (!(s.density > 0) || !std::isfinite(s.density))
            cfFatal("dpm: stream " + std::to_string(i)
                    + " density must be finite and positive (kg/m3)");
        if (s.count < 1)
            cfFatal("dpm: stream " + std::to_string(i) + " count must be >= 1");
    }
}

DpmConfig readDpmConfig(const Dictionary& caseDict)
{
    if (!caseDict.has("dpm"))
        cfFatal("dpm: the chflow-3d-dpm app needs a dpm{} declaration");
    const Dictionary& d = caseDict.getDict("dpm");
    DpmConfig cfg;
    cfg.dt = d.getScalarOr("dt", cfg.dt);
    cfg.maxSteps = static_cast<int>(d.getScalarOr("maxSteps", cfg.maxSteps));
    cfg.carrierRho = d.getScalarOr("carrierRho", cfg.carrierRho);
    cfg.drag = d.getWordOr("drag", cfg.drag);
    cfg.reportEvery = static_cast<int>(d.getScalarOr("reportEvery", cfg.reportEvery));
    cfg.traceId = static_cast<int>(d.getScalarOr("traceId", cfg.traceId));
    cfg.traceSteps = static_cast<int>(d.getScalarOr("traceSteps", cfg.traceSteps));
    if (d.has("twoWay")) cfg.twoWay = d.getBool("twoWay");
    cfg.outerIterations = static_cast<int>(d.getScalarOr("outerIterations", cfg.outerIterations));
    cfg.twoWayRelax = d.getScalarOr("twoWayRelax", cfg.twoWayRelax);
    cfg.twoWayTol = d.getScalarOr("twoWayTol", cfg.twoWayTol);
    if (d.has("gravity")) cfg.gravity = vectorFromList(d.getScalarList("gravity"), "gravity");
    if (d.has("heatTransfer"))
    {
        const Dictionary& hd = d.getDict("heatTransfer");
        cfg.heat.enabled = true;
        cfg.heat.model = hd.getWordOr("model", cfg.heat.model);
        auto req = [&](const char* key) -> scalar
        {
            if (!hd.has(key))
                cfFatal(std::string("dpm: heatTransfer needs ") + key);
            return hd.getScalar(key);
        };
        cfg.heat.carrierT = req("carrierT");
        cfg.heat.particleT = req("particleT");
        cfg.heat.gasK = req("gasK");
        cfg.heat.gasCp = req("gasCp");
        cfg.heat.particleCp = req("particleCp");
        if (cfg.heat.model == "evaporation")
        {
            cfg.heat.latentHeat = req("latentHeat");
            cfg.heat.Tsat = req("Tsat");
        }
        else
        {
            cfg.heat.latentHeat = hd.getScalarOr("latentHeat", 0.0);
            cfg.heat.Tsat = hd.getScalarOr("Tsat", 0.0);
        }
        if (hd.has("gradient"))
            cfg.heat.gradient = vectorFromList(hd.getScalarList("gradient"),
                                               "heatTransfer gradient");
        if (hd.has("reference"))
            cfg.heat.reference = vectorFromList(hd.getScalarList("reference"),
                                                "heatTransfer reference");
    }

    for (const std::string& key : d.keys())
    {
        if (key.rfind("stream", 0) != 0) continue;
        const Dictionary& sd = d.getDict(key);
        DpmStream s;
        s.point = vectorFromList(sd.getScalarList("point"), key + " point");
        s.velocity = vectorFromList(sd.getScalarList("velocity"), key + " velocity");
        s.diameter = sd.getScalar("diameter");
        s.density = sd.getScalar("density");
        s.count = static_cast<int>(sd.getScalar("count"));
        cfg.streams.push_back(s);
    }
    cfg.validate();
    return cfg;
}

scalar sphereDragCoefficient(scalar reynolds)
{
    if (!(reynolds > 0))
        cfFatal("dpm: particle Reynolds number must be positive");
    if (reynolds <= 1000.0)
        return (24.0 / reynolds) * (1.0 + 0.15 * std::pow(reynolds, 0.687));
    return 0.44;
}

Vector particleDragAcceleration(const Vector& uFluid, const Vector& uParticle,
                                scalar carrierRho, scalar rhoParticle,
                                scalar diameter, scalar mu)
{
    const Vector rel = uFluid - uParticle;
    const scalar relMag = mag(rel);
    if (!(relMag > 0)) return Vector::zero();
    const scalar re = carrierRho * relMag * diameter / mu;
    // Below Re = 1e-6 the published law is its Stokes limit; evaluating
    // 24/Re directly would multiply two huge/opposite numbers.
    if (re < 1.0e-6)
        return rel * (18.0 * mu / (rhoParticle * diameter * diameter));
    const scalar cd = sphereDragCoefficient(re);
    return rel * (3.0 * carrierRho * cd / (4.0 * rhoParticle * diameter));
}

const char* dpmStatusName(DpmStatus status)
{
    switch (status)
    {
    case DpmStatus::active: return "active";
    case DpmStatus::outlet: return "outlet";
    case DpmStatus::wall: return "wall";
    case DpmStatus::evaporated: return "evaporated";
    case DpmStatus::expired: return "expired";
    }
    return "unknown";
}

label locateDpmCell(const polyMesh& mesh, const Vector& point)
{
    const auto& centres = mesh.cellCentres();
    const Vector lo = mesh.minX();
    const Vector hi = mesh.maxX();
    const scalar scale = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1.0});
    const scalar tol = 1.0e-9 * scale;
    if (point.x < lo.x - tol || point.x > hi.x + tol
        || point.y < lo.y - tol || point.y > hi.y + tol
        || point.z < lo.z - tol || point.z > hi.z + tol)
        cfFatal("dpm: point (" + std::to_string(point.x) + " "
                + std::to_string(point.y) + " " + std::to_string(point.z)
                + ") is outside the mesh; particles must be injected inside it");

    // Zero-order sampling: the nearest CELL CENTRE owns the particle. For
    // the block/gmsh cells this is the Voronoi location and needs no face
    // half-space test; it also stays defined at the outlet face, where a
    // strict inside test can reject a particle the mesh itself still owns.
    label best = -1;
    scalar bestD2 = std::numeric_limits<scalar>::max();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const scalar d2 = mag2(point - centres[static_cast<std::size_t>(c)]);
        if (d2 < bestD2)
        {
            bestD2 = d2;
            best = c;
        }
    }
    return best;
}

DpmResult runDpm(const polyMesh& mesh, const volVectorField& U,
                 const DpmConfig& cfg, scalar mu)
{
    if (!(mu > 0) || !std::isfinite(mu))
        cfFatal("dpm: carrier dynamic viscosity must be finite and positive");
    const auto& uCells = U.internalField();
    const Vector lo = mesh.minX();
    const Vector hi = mesh.maxX();
    DpmResult out;
    out.cellDragImpulse.assign(static_cast<std::size_t>(mesh.nCells()), Vector::zero());
    int id = 0;

    for (std::size_t s = 0; s < cfg.streams.size(); ++s)
    {
        const DpmStream& stream = cfg.streams[s];
        const label startCell = locateDpmCell(mesh, stream.point);
        for (int n = 0; n < stream.count; ++n, ++id)
        {
            DpmParticle p;
            p.id = id;
            p.stream = static_cast<int>(s);
            p.x0 = stream.point;
            p.u0 = stream.velocity;
            p.x = stream.point;
            p.u = stream.velocity;
            p.cell = startCell;
            p.diameter = stream.diameter;
            p.rhoParticle = stream.density;
            // A rigid sphere's mass; 5.500 evaporation shrinks it, otherwise
            // it stays fixed for the whole trajectory.
            const scalar particleMass = p.rhoParticle * piScalar
                * p.diameter * p.diameter * p.diameter / 6.0;
            p.mass0 = particleMass;
            p.mass = particleMass;
            p.diameter0 = p.diameter;
            p.temperature = cfg.heat.enabled ? cfg.heat.particleT : 0;

            for (int step = 0; step <= cfg.maxSteps; ++step)
            {
                p.cell = locateDpmCell(mesh, p.x);
                const Vector uFluid = uCells[static_cast<std::size_t>(p.cell)];
                const scalar relMag = mag(uFluid - p.u);
                const scalar re = cfg.carrierRho * relMag * p.diameter / mu;
                scalar heatH = 0, heatArea = 0, heatQdot = 0, heatNu = 0;
                scalar heatPr = 0, heatTg = 0, heatMDot = 0;
                if (cfg.heat.enabled)
                {
                    heatTg = carrierTemperature(cfg.heat, p.x);
                    heatPr = cfg.heat.gasCp * mu / cfg.heat.gasK;
                    heatNu = 2.0 + 0.6 * std::sqrt(re) * std::cbrt(heatPr);
                    heatH = heatNu * cfg.heat.gasK / p.diameter;
                    heatArea = piScalar * p.diameter * p.diameter;
                    heatQdot = heatH * heatArea * (heatTg - p.temperature);
                    if (cfg.heat.model == "evaporation"
                        && p.temperature >= cfg.heat.Tsat
                        && heatTg > cfg.heat.Tsat)
                        heatMDot = heatH * heatArea * (heatTg - cfg.heat.Tsat)
                                   / cfg.heat.latentHeat;
                }
                if (re > 0 && (p.id == cfg.traceId)
                    && (step < cfg.traceSteps || step % cfg.reportEvery == 0))
                {
                    DpmSample sample;
                    sample.id = p.id;
                    sample.step = step;
                    sample.t = step * cfg.dt;
                    sample.x = p.x;
                    sample.u = p.u;
                    sample.uFluid = uFluid;
                    sample.reynolds = re;
                    sample.cd = sphereDragCoefficient(re);
                    sample.dragAcceleration = particleDragAcceleration(
                        uFluid, p.u, cfg.carrierRho, p.rhoParticle, p.diameter, mu);
                    if (cfg.heat.enabled)
                    {
                        sample.temperature = p.temperature;
                        sample.temperatureFluid = heatTg;
                        sample.diameter = p.diameter;
                        sample.mass = p.mass;
                        sample.prandtl = heatPr;
                        sample.nusselt = heatNu;
                        sample.heatTransferCoeff = heatH;
                        sample.heatFlux = heatQdot;
                        sample.evaporationRate = heatMDot;
                    }
                    out.samples.push_back(sample);
                }
                if (step == cfg.maxSteps)
                {
                    p.status = DpmStatus::expired;
                    break;
                }
                const Vector drag = particleDragAcceleration(
                    uFluid, p.u, cfg.carrierRho, p.rhoParticle, p.diameter, mu);
                const Vector body = (1.0 - cfg.carrierRho / p.rhoParticle) * cfg.gravity;
                // Only the drag reaction is momentum taken from the carrier:
                // gravity is an external body force on the particle. Sum the
                // impulse m_p a_drag dt in the cell that supplied U_f.
                out.cellDragImpulse[static_cast<std::size_t>(p.cell)] =
                    out.cellDragImpulse[static_cast<std::size_t>(p.cell)]
                    + p.mass * drag * cfg.dt;
                p.u = p.u + cfg.dt * (drag + body);
                p.x = p.x + cfg.dt * p.u;
                p.age = (step + 1) * cfg.dt;
                if (cfg.heat.enabled)
                {
                    if (cfg.heat.model == "evaporation"
                        && p.temperature >= cfg.heat.Tsat)
                    {
                        if (heatMDot > 0)
                        {
                            const scalar dm = heatMDot * cfg.dt;
                            if (dm >= p.mass || p.mass - dm <= 0)
                            {
                                p.evaporatedMass += p.mass;
                                p.mass = 0;
                                p.diameter = 0;
                                p.status = DpmStatus::evaporated;
                                break;
                            }
                            p.mass -= dm;
                            p.evaporatedMass += dm;
                            p.diameter = std::cbrt(6.0 * p.mass
                                / (piScalar * p.rhoParticle));
                        }
                    }
                    else if (cfg.heat.model == "evaporation")
                    {
                        const scalar dT = cfg.dt * heatQdot
                            / (p.mass * cfg.heat.particleCp);
                        p.temperature = std::min(p.temperature + dT,
                                                 cfg.heat.Tsat);
                    }
                    else
                    {
                        const scalar mcp = p.mass * cfg.heat.particleCp;
                        const scalar decay = std::exp(
                            -cfg.dt * heatH * heatArea / mcp);
                        p.temperature = heatTg + (p.temperature - heatTg) * decay;
                    }
                }

                const scalar r = 0.5 * p.diameter;
                if (p.x.x >= hi.x - r)
                {
                    p.status = DpmStatus::outlet;
                    break;
                }
                if (p.x.y <= lo.y + r || p.x.y >= hi.y - r
                    || p.x.z <= lo.z + r || p.x.z >= hi.z - r)
                {
                    p.status = DpmStatus::wall;
                    break;
                }
            }
            if (p.status == DpmStatus::outlet) ++out.outletCount;
            else if (p.status == DpmStatus::wall) ++out.wallCount;
            else if (p.status == DpmStatus::evaporated) ++out.evaporatedCount;
            else ++out.expiredCount;
            out.totalEvaporated += p.evaporatedMass;
            out.sourceWindow = std::max(out.sourceWindow, p.age);
            out.particles.push_back(p);
        }
    }
    return out;
}

} // namespace cf
