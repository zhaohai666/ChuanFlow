#include "cf/fvm/Dpm.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "cf/common/Error.h"
#include "cf/fvm/Qmom.h"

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
// 5.571 (DPMRAD): Stefan-Boltzmann constant (SI exact, 2019 redefinition).
constexpr scalar sigmaSB = 5.670374419e-8;

/// 5.663 (P1): the k-th particle diameter of a stream. Without a size
/// distribution it is the single declared diameter (the old path). With
/// Rosin-Rammler it is the deterministic stratified inverse CDF
///   u_k = (k+0.5)/count,  d_k = dMean * (-ln(1-u_k))^(1/n),
/// clamped to [minDiameter,maxDiameter]. No RNG: a checker rebuilds d_k from the
/// declaration alone.
scalar normalQuantile(scalar p)
{
    if (!(p > 0.0)) return -38.0;
    if (!(p < 1.0)) return 38.0;
    scalar lo = -9.0, hi = 9.0;
    const scalar target = 2.0 * p - 1.0;
    for (int it = 0; it < 100; ++it)
    {
        const scalar mid = 0.5 * (lo + hi);
        if (std::erf(mid / std::sqrt(2.0)) < target) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

scalar streamDiameter(const DpmStream& s, int k)
{
    if (!s.rosinRammler && !s.lognormal) return s.diameter;
    const scalar u = (static_cast<scalar>(k) + 0.5) / static_cast<scalar>(s.count);
    scalar d = 0.0;
    if (s.lognormal)
        d = s.rrMeanDiameter
          * std::exp(std::log(s.rrSpread) * normalQuantile(u));
    else
        d = s.rrMeanDiameter
          * std::pow(-std::log(1.0 - u), 1.0 / s.rrSpread);
    return std::clamp(d, s.rrMinDiameter, s.rrMaxDiameter);
}

/// 5.663 (P1): the k-th particle launch velocity. Without a cone angle it is the
/// single declared velocity (the old path). With coneAngle (FULL apex, deg) the
/// speed is preserved and the direction is spread over a cone of half-angle
/// theta about the velocity axis by a deterministic golden-ratio spiral:
///   f_k=(k+0.5)/count, alpha_k=theta*sqrt(f_k), phi_k=2*pi*frac(k*golden).
/// The basis (e1,e2) perpendicular to the axis is fixed by a reference vector
/// (z unless the axis is parallel to z, then x), so the launch is reproducible.
Vector streamLaunchVelocity(const DpmStream& s, int k)
{
    if (!(s.coneAngle > 0)) return s.velocity;
    const scalar speed = mag(s.velocity);
    const Vector a = s.velocity * (1.0 / speed);
    const Vector ref = (std::abs(a.z) < 0.9) ? Vector{0, 0, 1} : Vector{1, 0, 0};
    Vector e1 = cross(a, ref);
    e1 = e1 * (1.0 / mag(e1));
    const Vector e2 = cross(a, e1);
    const scalar theta = 0.5 * s.coneAngle * piScalar / 180.0;
    const scalar f = (static_cast<scalar>(k) + 0.5) / static_cast<scalar>(s.count);
    const scalar alpha = theta * std::sqrt(f);
    const scalar golden = 0.6180339887498949;
    scalar phi = 2.0 * piScalar * (static_cast<scalar>(k) * golden);
    phi -= std::floor(phi / (2.0 * piScalar)) * 2.0 * piScalar;
    const Vector dir = a * std::cos(alpha)
        + (e1 * std::cos(phi) + e2 * std::sin(phi)) * std::sin(alpha);
    return dir * speed;
}

/// 5.571: implicit-Euler temperature root of
///   mcp (T' - Told)/dt = hA (Tg - T') + epsSigmaA (Tamb^4 - T'^4).
/// F(T') is strictly increasing (mcp/dt + hA + 4 epsSigmaA T'^3 > 0), so a
/// bracketed bisection needs no derivative and cannot select another root.
scalar radiationImplicitT(scalar Told, scalar mcp, scalar hA, scalar Tg,
                          scalar epsSigmaA, scalar Tamb, scalar dt)
{
    auto residual = [&](scalar T)
    {
        return mcp * (T - Told) / dt - hA * (Tg - T)
               - epsSigmaA * (Tamb * Tamb * Tamb * Tamb - T * T * T * T);
    };
    scalar lo = 1.0;
    scalar hi = std::max(std::max(Told, Tg), std::max(Tamb, 1.0)) * 2.0 + 100.0;
    while (residual(lo) > 0.0) lo *= 0.5;
    int guard = 0;
    while (residual(hi) < 0.0 && guard++ < 60) hi *= 2.0;
    for (int it = 0; it < 100; ++it)
    {
        const scalar mid = 0.5 * (lo + hi);
        if (residual(mid) > 0.0) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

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
            if (!(heat.Tsat > 0) || !std::isfinite(heat.Tsat))
                cfFatal("dpm: heatTransfer evaporation needs a finite positive Tsat");
            if (heat.particleT > heat.Tsat)
                cfFatal("dpm: heatTransfer evaporation needs particleT <= Tsat");
            if (heat.components.empty())
            {
                if (!(heat.latentHeat > 0) || !std::isfinite(heat.latentHeat))
                    cfFatal("dpm: heatTransfer evaporation needs a finite positive latentHeat");
            }
            else
            {
                if (heat.components.size() < 2)
                    cfFatal("dpm: heatTransfer components needs at least two components");
                scalar fracSum = 0;
                for (const DpmComponent& c : heat.components)
                {
                    if (c.name.empty())
                        cfFatal("dpm: heatTransfer component name must be non-empty");
                    if (!(c.massFraction > 0) || !std::isfinite(c.massFraction))
                        cfFatal("dpm: heatTransfer component '" + c.name
                                + "' massFraction must be finite and positive");
                    if (!(c.latentHeat > 0) || !std::isfinite(c.latentHeat))
                        cfFatal("dpm: heatTransfer component '" + c.name
                                + "' latentHeat must be finite and positive");
                    if (!(c.volatility > 0) || !std::isfinite(c.volatility))
                        cfFatal("dpm: heatTransfer component '" + c.name
                                + "' volatility must be finite and positive");
                    fracSum += c.massFraction;
                }
                if (std::abs(fracSum - 1.0) > 1e-12)
                    cfFatal("dpm: heatTransfer component massFraction must sum to 1"
                            " (got " + std::to_string(fracSum) + ")");
            }
        }
        else if (!heat.components.empty())
            cfFatal("dpm: heatTransfer components needs model evaporation");
        if (heat.radiation.enabled)
        {
            if (!(heat.radiation.emissivity > 0)
                || heat.radiation.emissivity > 1
                || !std::isfinite(heat.radiation.emissivity))
                cfFatal("dpm: heatTransfer radiation emissivity must be in (0, 1]");
            if (!(heat.radiation.ambientT > 0)
                || !std::isfinite(heat.radiation.ambientT))
                cfFatal("dpm: heatTransfer radiation ambientT must be finite and positive (K)");
        }
    }
    if (wallInteraction.enabled)
    {
        if (!std::isfinite(wallInteraction.restitution)
            || wallInteraction.restitution < 0
            || wallInteraction.restitution > 1)
            cfFatal("dpm: wallInteraction restitution must be in [0, 1]");
        if (!std::isfinite(wallInteraction.criticalVelocity)
            || wallInteraction.criticalVelocity < 0)
            cfFatal("dpm: wallInteraction criticalVelocity must be finite and nonnegative (m/s)");
        if (wallInteraction.erosion.enabled)
        {
            const std::string& em = wallInteraction.erosion.model;
            if (em != "normal" && em != "eCrc")
                cfFatal("dpm: wallInteraction erosion model '" + em
                        + "' is unknown; the kernel owns 'normal' and 'eCrc'");
            if (!std::isfinite(wallInteraction.erosion.coefficient)
                || wallInteraction.erosion.coefficient < 0)
                cfFatal("dpm: wallInteraction erosion coefficient must be finite and nonnegative");
            if (!std::isfinite(wallInteraction.erosion.exponent)
                || !(wallInteraction.erosion.exponent > 0))
                cfFatal("dpm: wallInteraction erosion exponent must be finite and positive");
            if (em == "eCrc")
            {
                if (!(wallInteraction.erosion.hardness > 0)
                    || !std::isfinite(wallInteraction.erosion.hardness))
                    cfFatal("dpm: wallInteraction erosion eCrc hardness must be finite and positive");
                if (!(wallInteraction.erosion.shapeFactor > 0)
                    || !std::isfinite(wallInteraction.erosion.shapeFactor))
                    cfFatal("dpm: wallInteraction erosion eCrc shapeFactor must be finite and positive");
            }
        }
    }
    if (population.enabled)
    {
        if (!(population.breakupWe > 0) || !(population.surfaceTension > 0)
            || !std::isfinite(population.breakupWe + population.surfaceTension))
            cfFatal("dpm: population breakupWe and surfaceTension must be positive finite");
        if (!(population.coalescenceKernel >= 0) || !std::isfinite(population.coalescenceKernel))
            cfFatal("dpm: population coalescenceKernel must be finite and non-negative");
        if (!(population.demStiffness >= 0) || !std::isfinite(population.demStiffness))
            cfFatal("dpm: population demStiffness must be finite and non-negative");
        if (!(population.demRestitution > 0 && population.demRestitution <= 1)
            || !std::isfinite(population.demRestitution))
            cfFatal("dpm: population demRestitution must be in (0,1]");
        if (population.continuousSteps < 1 || population.demSteps < 1
            || population.continuousSteps > 100000 || population.demSteps > 10000)
            cfFatal("dpm: population continuousSteps/demSteps must be positive integers");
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
        // 5.663 (P1): Rosin-Rammler / cone validation.
        if (s.rosinRammler || s.lognormal)
        {
            if (!(s.rrMeanDiameter > 0) || !std::isfinite(s.rrMeanDiameter))
                cfFatal("dpm: stream " + std::to_string(i)
                        + " sizeDistribution meanDiameter must be finite and"
                          " positive (m)");
            if (!(s.rrSpread > 0) || !std::isfinite(s.rrSpread))
                cfFatal("dpm: stream " + std::to_string(i)
                        + " sizeDistribution spread must be finite and"
                          " positive");
            if (s.lognormal && s.rrSpread < 1.0)
                cfFatal("dpm: stream " + std::to_string(i)
                        + " lognormal sizeDistribution spread is the geometric"
                          " standard deviation and must be >= 1");
            if (!(s.rrMinDiameter >= 0) || !std::isfinite(s.rrMinDiameter))
                cfFatal("dpm: stream " + std::to_string(i)
                        + " sizeDistribution minDiameter must be finite and"
                          " >= 0 (m)");
            if (!(s.rrMaxDiameter > s.rrMinDiameter)
                || !std::isfinite(s.rrMaxDiameter))
                cfFatal("dpm: stream " + std::to_string(i)
                        + " sizeDistribution maxDiameter must be finite and"
                          " greater than minDiameter (m)");
        }
        if (!(s.coneAngle >= 0) || !std::isfinite(s.coneAngle)
            || s.coneAngle >= 360.0)
            cfFatal("dpm: stream " + std::to_string(i)
                    + " coneAngle must be finite and in [0, 360) degrees");
        if (s.coneAngle > 0 && !(mag(s.velocity) > 0))
            cfFatal("dpm: stream " + std::to_string(i)
                    + " coneAngle needs a non-zero velocity to define a cone"
                      " axis");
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
    if (d.has("radiation"))
        cfFatal("dpm: radiation{} belongs inside heatTransfer{}");
    if (d.has("erosion"))
        cfFatal("dpm: erosion{} belongs inside wallInteraction{}");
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
        if (hd.has("components"))
        {
            const Dictionary& cd = hd.getDict("components");
            for (const std::string& name : cd.keys())
            {
                const Dictionary& cb = cd.getDict(name);
                for (const std::string& k : cb.keys())
                    if (k != "massFraction" && k != "latentHeat"
                        && k != "volatility")
                        cfFatal("dpm: heatTransfer component '" + name
                                + "' declares unknown key '" + k
                                + "' (allowed: massFraction, latentHeat,"
                                " volatility)");
                if (!cb.has("massFraction"))
                    cfFatal("dpm: heatTransfer component '" + name
                            + "' needs massFraction");
                if (!cb.has("latentHeat"))
                    cfFatal("dpm: heatTransfer component '" + name
                            + "' needs latentHeat");
                DpmComponent comp;
                comp.name = name;
                comp.massFraction = cb.getScalar("massFraction");
                comp.latentHeat = cb.getScalar("latentHeat");
                comp.volatility = cb.getScalarOr("volatility", 1.0);
                cfg.heat.components.push_back(comp);
            }
        }
        if (cfg.heat.model == "evaporation")
        {
            cfg.heat.latentHeat = hd.getScalarOr("latentHeat", 0.0);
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
        if (hd.has("radiation"))
        {
            const Dictionary& rd = hd.getDict("radiation");
            for (const std::string& k : rd.keys())
            {
                if (k != "emissivity" && k != "ambientT")
                    cfFatal("dpm: heatTransfer radiation declares unknown key '"
                            + k + "' (allowed: emissivity, ambientT)");
            }
            if (!rd.has("emissivity"))
                cfFatal("dpm: heatTransfer radiation needs emissivity");
            if (!rd.has("ambientT"))
                cfFatal("dpm: heatTransfer radiation needs ambientT");
            cfg.heat.radiation.enabled = true;
            cfg.heat.radiation.emissivity = rd.getScalar("emissivity");
            cfg.heat.radiation.ambientT = rd.getScalar("ambientT");
        }
    }

    if (d.has("wallInteraction"))
    {
        const Dictionary& wd = d.getDict("wallInteraction");
        for (const std::string& k : wd.keys())
        {
            if (k != "restitution" && k != "criticalVelocity" && k != "erosion")
                cfFatal("dpm: wallInteraction declares unknown key '" + k
                        + "' (allowed: restitution, criticalVelocity, erosion)");
        }
        if (!wd.has("restitution"))
            cfFatal("dpm: wallInteraction needs restitution");
        cfg.wallInteraction.enabled = true;
        cfg.wallInteraction.restitution = wd.getScalar("restitution");
        cfg.wallInteraction.criticalVelocity =
            wd.getScalarOr("criticalVelocity", 0.0);
        if (wd.has("erosion"))
        {
            const Dictionary& ed = wd.getDict("erosion");
            for (const std::string& k : ed.keys())
            {
                if (k != "model" && k != "coefficient" && k != "exponent"
                    && k != "hardness" && k != "shapeFactor")
                    cfFatal("dpm: wallInteraction erosion declares unknown key '"
                            + k + "' (allowed: model, coefficient, exponent,"
                            " hardness, shapeFactor)");
            }
            DpmErosion er;
            er.enabled = true;
            er.model = ed.getWordOr("model", "normal");
            if (er.model == "normal")
            {
                if (ed.has("hardness") || ed.has("shapeFactor"))
                    cfFatal("dpm: wallInteraction erosion hardness/shapeFactor"
                            " are only valid for model eCrc");
                if (!ed.has("coefficient"))
                    cfFatal("dpm: wallInteraction erosion needs coefficient");
                if (!ed.has("exponent"))
                    cfFatal("dpm: wallInteraction erosion needs exponent");
                er.coefficient = ed.getScalar("coefficient");
                er.exponent = ed.getScalar("exponent");
            }
            else if (er.model == "eCrc")
            {
                if (!ed.has("hardness"))
                    cfFatal("dpm: wallInteraction erosion eCrc needs hardness");
                if (!ed.has("shapeFactor"))
                    cfFatal("dpm: wallInteraction erosion eCrc needs shapeFactor");
                er.hardness = ed.getScalar("hardness");
                er.shapeFactor = ed.getScalar("shapeFactor");
                er.coefficient = ed.getScalarOr("coefficient", 2.17e-7);
                er.exponent = ed.getScalarOr("exponent", 2.41);
            }
            else
            {
                cfFatal("dpm: wallInteraction erosion model '" + er.model
                        + "' is unknown; the kernel owns 'normal' and 'eCrc'");
            }
            cfg.wallInteraction.erosion = er;
        }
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
        // 5.663 (P1): opt-in Rosin-Rammler size distribution.
        if (sd.has("sizeDistribution"))
        {
            const Dictionary& zd = sd.getDict("sizeDistribution");
            const std::string model = zd.getWordOr("model", "rosinRammler");
            if (model != "rosinRammler" && model != "lognormal")
                cfFatal("dpm: " + key + " sizeDistribution model '" + model
                        + "' is unknown; it understands 'rosinRammler' and"
                          " 'lognormal'");
            for (const std::string& zk : zd.keys())
                if (zk != "model" && zk != "meanDiameter" && zk != "spread"
                    && zk != "minDiameter" && zk != "maxDiameter")
                    cfFatal("dpm: " + key + " sizeDistribution unknown key '"
                            + zk + "'");
            s.rosinRammler = (model == "rosinRammler");
            s.lognormal = (model == "lognormal");
            s.rrMeanDiameter = zd.getScalar("meanDiameter");
            s.rrSpread = zd.getScalar("spread");
            s.rrMinDiameter = zd.getScalarOr("minDiameter", 0.0);
            s.rrMaxDiameter = zd.getScalar("maxDiameter");
        }
        // 5.663 (P1): opt-in full cone apex angle (degrees).
        s.coneAngle = sd.getScalarOr("coneAngle", 0.0);
        cfg.streams.push_back(s);
    }
    if (d.has("population"))
    {
        const Dictionary& pd = d.getDict("population");
        cfg.population.enabled = true;
        cfg.population.breakupWe = pd.getScalarOr("breakupWe", cfg.population.breakupWe);
        cfg.population.surfaceTension = pd.getScalarOr("surfaceTension", cfg.population.surfaceTension);
        cfg.population.coalescenceKernel = pd.getScalarOr("coalescenceKernel", cfg.population.coalescenceKernel);
        cfg.population.demStiffness = pd.getScalarOr("demStiffness", cfg.population.demStiffness);
        cfg.population.demRestitution = pd.getScalarOr("demRestitution", cfg.population.demRestitution);
        if (pd.has("continuousBreakup"))
        {
            const std::string w = pd.getWord("continuousBreakup");
            if (w == "true" || w == "yes" || w == "on") cfg.population.continuousBreakup = true;
            else if (w == "false" || w == "no" || w == "off") cfg.population.continuousBreakup = false;
            else cfFatal("dpm: population continuousBreakup must be a boolean word");
        }
        cfg.population.continuousSteps = static_cast<int>(pd.getScalarOr("continuousSteps", cfg.population.continuousSteps));
        cfg.population.demSteps = static_cast<int>(pd.getScalarOr("demSteps", cfg.population.demSteps));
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
    case DpmStatus::eroded: return "eroded";
    case DpmStatus::expired: return "expired";
    case DpmStatus::coalesced: return "coalesced";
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
    if (cfg.heat.multiComponent())
        out.evaporatedByComponent.assign(cfg.heat.components.size(), 0.0);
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
            // 5.663 (P1): per-particle launch direction (cone) and diameter
            // (Rosin-Rammler); both reduce to the single declared value when
            // the opt-in keys are absent, so the old launch is bit for bit.
            const Vector launchU = streamLaunchVelocity(stream, n);
            p.u0 = launchU;
            p.x = stream.point;
            p.u = launchU;
            p.cell = startCell;
            p.diameter = streamDiameter(stream, n);
            p.rhoParticle = stream.density;
            // A rigid sphere's mass; 5.500 evaporation shrinks it, otherwise
            // it stays fixed for the whole trajectory.
            const scalar particleMass = p.rhoParticle * piScalar
                * p.diameter * p.diameter * p.diameter / 6.0;
            p.mass0 = particleMass;
            p.mass = particleMass;
            if (cfg.heat.multiComponent())
            {
                p.componentMass.resize(cfg.heat.components.size(), 0.0);
                for (std::size_t i = 0; i < cfg.heat.components.size(); ++i)
                    p.componentMass[i] =
                        cfg.heat.components[i].massFraction * particleMass;
            }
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
                scalar heatQrad = 0, epsSigmaA = 0;
                std::vector<scalar> heatZ; // 5.585 vapour split at this step
                if (cfg.heat.enabled)
                {
                    heatTg = carrierTemperature(cfg.heat, p.x);
                    heatPr = cfg.heat.gasCp * mu / cfg.heat.gasK;
                    heatNu = 2.0 + 0.6 * std::sqrt(re) * std::cbrt(heatPr);
                    heatH = heatNu * cfg.heat.gasK / p.diameter;
                    heatArea = piScalar * p.diameter * p.diameter;
                    const scalar T4 = p.temperature * p.temperature
                                      * p.temperature * p.temperature;
                    if (cfg.heat.radiation.enabled)
                    {
                        const DpmRadiation& rad = cfg.heat.radiation;
                        epsSigmaA = rad.emissivity * sigmaSB * heatArea;
                        const scalar Ta = rad.ambientT;
                        heatQrad = epsSigmaA * (Ta * Ta * Ta * Ta - T4);
                    }
                    heatQdot = heatH * heatArea * (heatTg - p.temperature)
                               + heatQrad;
                    if (cfg.heat.model == "evaporation"
                        && p.temperature >= cfg.heat.Tsat)
                    {
                        scalar qEvap = heatH * heatArea
                                       * (heatTg - cfg.heat.Tsat);
                        scalar qForEvap = 0;
                        if (cfg.heat.radiation.enabled)
                        {
                            const scalar Ta = cfg.heat.radiation.ambientT;
                            const scalar Ts = cfg.heat.Tsat;
                            qEvap += epsSigmaA
                                     * (Ta * Ta * Ta * Ta
                                        - Ts * Ts * Ts * Ts);
                            if (qEvap > 0) qForEvap = qEvap;
                        }
                        else if (heatTg > cfg.heat.Tsat)
                            qForEvap = qEvap;
                        if (qForEvap > 0)
                        {
                            if (cfg.heat.multiComponent())
                            {
                                const std::size_t nc =
                                    cfg.heat.components.size();
                                heatZ.assign(nc, 0.0);
                                scalar denom = 0;
                                for (std::size_t i = 0; i < nc; ++i)
                                {
                                    const scalar yi =
                                        p.mass > 0
                                            ? p.componentMass[i] / p.mass
                                            : 0.0;
                                    heatZ[i] = yi
                                        * cfg.heat.components[i].volatility;
                                    denom += heatZ[i];
                                }
                                if (denom > 0)
                                {
                                    scalar lMix = 0;
                                    for (std::size_t i = 0; i < nc; ++i)
                                    {
                                        heatZ[i] /= denom;
                                        lMix += heatZ[i]
                                            * cfg.heat.components[i].latentHeat;
                                    }
                                    if (lMix > 0)
                                        heatMDot = qForEvap / lMix;
                                }
                            }
                            else
                                heatMDot = qForEvap / cfg.heat.latentHeat;
                        }
                    }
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
                        sample.radiationFlux = heatQrad;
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
                                if (cfg.heat.multiComponent())
                                    for (std::size_t i = 0;
                                         i < cfg.heat.components.size(); ++i)
                                        out.evaporatedByComponent[i]
                                            += p.componentMass[i];
                                p.evaporatedMass += p.mass;
                                p.mass = 0;
                                p.diameter = 0;
                                p.status = DpmStatus::evaporated;
                                break;
                            }
                            if (cfg.heat.multiComponent()
                                && heatZ.size() == cfg.heat.components.size())
                            {
                                // Allocate dm by the current volatility split,
                                // capping at each component's remaining mass
                                // and redistributing any excess among the
                                // remaining components (5.585).
                                const std::size_t nc =
                                    cfg.heat.components.size();
                                const scalar oldMass = p.mass;
                                std::vector<scalar> dmi(nc, 0.0);
                                scalar left = dm;
                                for (std::size_t pass = 0;
                                     pass < nc + 2 && left > 0; ++pass)
                                {
                                    scalar wsum = 0.0;
                                    for (std::size_t i = 0; i < nc; ++i)
                                        wsum += p.componentMass[i]
                                                * cfg.heat.components[i].volatility;
                                    if (!(wsum > 0)) break;
                                    bool capped = false;
                                    for (std::size_t i = 0; i < nc; ++i)
                                    {
                                        if (!(p.componentMass[i] > 0)) continue;
                                        const scalar alloc = left
                                            * p.componentMass[i]
                                            * cfg.heat.components[i].volatility
                                            / wsum;
                                        if (alloc >= p.componentMass[i])
                                        {
                                            left -= p.componentMass[i];
                                            dmi[i] += p.componentMass[i];
                                            p.componentMass[i] = 0;
                                            capped = true;
                                        }
                                    }
                                    if (capped) continue;
                                    for (std::size_t i = 0; i < nc; ++i)
                                    {
                                        if (!(p.componentMass[i] > 0)) continue;
                                        const scalar alloc = left
                                            * p.componentMass[i]
                                            * cfg.heat.components[i].volatility
                                            / wsum;
                                        dmi[i] += alloc;
                                        p.componentMass[i] -= alloc;
                                    }
                                    left = 0;
                                }
                                scalar newMass = 0;
                                for (std::size_t i = 0; i < nc; ++i)
                                {
                                    p.componentMass[i] =
                                        std::max(0.0, p.componentMass[i]);
                                    out.evaporatedByComponent[i] += dmi[i];
                                    newMass += p.componentMass[i];
                                }
                                p.mass = newMass;
                                p.evaporatedMass += oldMass - newMass;
                                p.diameter = std::cbrt(6.0 * p.mass
                                    / (piScalar * p.rhoParticle));
                            }
                            else
                            {
                                p.mass -= dm;
                                p.evaporatedMass += dm;
                                p.diameter = std::cbrt(6.0 * p.mass
                                    / (piScalar * p.rhoParticle));
                            }
                        }
                    }
                    else if (cfg.heat.model == "evaporation")
                    {
                        if (cfg.heat.radiation.enabled)
                        {
                            const scalar mcp = p.mass * cfg.heat.particleCp;
                            const scalar hA = heatH * heatArea;
                            const scalar Tn = radiationImplicitT(
                                p.temperature, mcp, hA, heatTg, epsSigmaA,
                                cfg.heat.radiation.ambientT, cfg.dt);
                            p.temperature = std::min(Tn, cfg.heat.Tsat);
                        }
                        else
                        {
                            const scalar dT = cfg.dt * heatQdot
                                / (p.mass * cfg.heat.particleCp);
                            p.temperature = std::min(p.temperature + dT,
                                                     cfg.heat.Tsat);
                        }
                    }
                    else if (cfg.heat.radiation.enabled)
                    {
                        const scalar mcp = p.mass * cfg.heat.particleCp;
                        const scalar hA = heatH * heatArea;
                        p.temperature = radiationImplicitT(
                            p.temperature, mcp, hA, heatTg, epsSigmaA,
                            cfg.heat.radiation.ambientT, cfg.dt);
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
                    if (!cfg.wallInteraction.enabled)
                    {
                        p.status = DpmStatus::wall;
                        break;
                    }
                    const DpmWallInteraction& wi = cfg.wallInteraction;
                    std::string wname;
                    Vector n = Vector::zero();
                    if (p.x.y <= lo.y + r)
                    {
                        wname = "ymin"; n = Vector{0.0, 1.0, 0.0};
                    }
                    else if (p.x.y >= hi.y - r)
                    {
                        wname = "ymax"; n = Vector{0.0, -1.0, 0.0};
                    }
                    else if (p.x.z <= lo.z + r)
                    {
                        wname = "zmin"; n = Vector{0.0, 0.0, 1.0};
                    }
                    else
                    {
                        wname = "zmax"; n = Vector{0.0, 0.0, -1.0};
                    }
                    const scalar vN = std::max<scalar>(0.0, -dot(p.u, n));
                    const bool eCrcModel = wi.erosion.enabled
                                           && wi.erosion.model == "eCrc";
                    scalar impactSpeed = 0.0, impactAngle = 0.0;
                    if (eCrcModel)
                    {
                        impactSpeed = mag(p.u);
                        const scalar vTan = std::sqrt(std::max<scalar>(
                            0.0, impactSpeed * impactSpeed - vN * vN));
                        impactAngle = std::atan2(vN, vTan);
                    }
                    const scalar massBefore = p.mass;
                    scalar eroded = 0.0;
                    std::string outcome;
                    p.wallHits += 1;
                    out.wallImpactsCount += 1;
                    bool vanished = false;
                    if (vN < wi.criticalVelocity)
                    {
                        outcome = "deposited";
                        p.status = DpmStatus::wall;
                        out.depositedCount += 1;
                        out.totalDepositedMass += p.mass;
                    }
                    else
                    {
                        if (wi.erosion.enabled
                            && wi.erosion.coefficient > 0
                            && (wi.erosion.model == "eCrc"
                                ? (impactSpeed > 0 && vN > 0)
                                : true))
                        {
                            scalar yield = 0.0;
                            if (wi.erosion.model == "normal")
                            {
                                yield = wi.erosion.coefficient
                                    * std::pow(vN, wi.erosion.exponent);
                            }
                            else
                            {
                                // 5.578: E/CRC (Zhang et al.) impact-angle model
                                const scalar t = impactAngle;
                                const scalar F = t * (5.40 + t * (-10.11
                                    + t * (10.93 + t * (-6.33 + t * 1.42))));
                                yield = wi.erosion.coefficient
                                    * std::pow(wi.erosion.hardness, -0.59)
                                    * wi.erosion.shapeFactor
                                    * std::pow(impactSpeed, wi.erosion.exponent)
                                    * std::max<scalar>(0.0, F);
                            }
                            eroded = std::min(p.mass, p.mass * yield);
                            p.mass -= eroded;
                            p.erodedMass += eroded;
                            out.totalErodedMass += eroded;
                            if (!(p.mass > 0.0))
                            {
                                p.mass = 0.0;
                                p.diameter = 0.0;
                                p.status = DpmStatus::eroded;
                                outcome = "eroded";
                                vanished = true;
                            }
                            else
                            {
                                p.diameter = std::cbrt(6.0 * p.mass
                                    / (piScalar * p.rhoParticle));
                            }
                        }
                        if (!vanished)
                        {
                            if (wi.restitution > 0.0)
                            {
                                p.u = p.u - n * ((1.0 + wi.restitution)
                                                 * dot(p.u, n));
                                const scalar eps = 1e-12
                                    * std::max({hi.x - lo.x, hi.y - lo.y,
                                                hi.z - lo.z, 1.0});
                                if (wname == "ymin") p.x.y = lo.y + r + eps;
                                else if (wname == "ymax") p.x.y = hi.y - r - eps;
                                else if (wname == "zmin") p.x.z = lo.z + r + eps;
                                else p.x.z = hi.z - r - eps;
                                p.status = DpmStatus::active;
                                outcome = "rebound";
                            }
                            else
                            {
                                p.status = DpmStatus::wall;
                                outcome = "stick";
                            }
                        }
                    }
                    DpmWallImpact rec;
                    rec.id = p.id;
                    rec.step = step;
                    rec.wall = wname;
                    rec.vN = vN;
                    rec.massBefore = massBefore;
                    rec.erodedMass = eroded;
                    rec.restitution = wi.restitution;
                    rec.outcome = outcome;
                    if (eCrcModel)
                    {
                        rec.hasAngle = true;
                        rec.angleRad = impactAngle;
                        rec.speed = impactSpeed;
                    }
                    out.wallImpacts.push_back(rec);
                    if (outcome != "rebound") break;
                }
            }
            if (p.status == DpmStatus::outlet) ++out.outletCount;
            else if (p.status == DpmStatus::wall) ++out.wallCount;
            else if (p.status == DpmStatus::evaporated) ++out.evaporatedCount;
            else if (p.status == DpmStatus::eroded) ++out.erodedCount;
            else ++out.expiredCount;
            out.totalEvaporated += p.evaporatedMass;
            out.sourceWindow = std::max(out.sourceWindow, p.age);
            out.particles.push_back(p);
        }
    }

    // 5.654 (P1-11): field-level DPM population closure on the tracked cloud.
    if (cfg.population.enabled)
    {
        const auto& pc = cfg.population;
        scalar domainVol = 0;
        for (scalar v : mesh.cellVolumes()) domainVol += v;
        // Breakup: Weber criterion on the carrier-relative speed at each
        // particle's final cell.  Each event creates a second daughter of equal
        // volume, conserving total mass.
        const std::size_t nBase = out.particles.size();
        for (std::size_t pi = 0; pi < nBase; ++pi)
        {
            DpmParticle& p = out.particles[pi];
            if ((p.status != DpmStatus::active && p.status != DpmStatus::expired)
                || !(p.diameter > 0)) continue;
            const label cell = locateDpmCell(mesh, p.x);
            const scalar rel = mag(uCells[static_cast<std::size_t>(cell)] - p.u);
            const scalar we = cfg.carrierRho * rel * rel * p.diameter / pc.surfaceTension;
            if (we > pc.breakupWe)
            {
                const scalar childD = p.diameter * std::pow(0.5, 1.0 / 3.0);
                const scalar childM = 0.5 * p.mass;
                p.diameter = childD;
                p.mass = childM;
                DpmParticle child = p;
                child.id = id++;
                child.x = p.x + Vector{childD * 1.1, 0.0, 0.0};
                const Vector sep = Vector{-1.0, 0.0, 0.0};
                child.u = p.u + 0.1 * rel * (mag(sep) > 0 ? sep / mag(sep) : Vector{1,0,0});
                out.particles.push_back(child);
                ++out.breakupCount;
            }
        }
        // 5.659 (P1-11): continuous daughter trajectories. Every particle
        // present after the breakup check is advanced through drag + body
        // acceleration for continuousSteps, with further breakup events
        // spawning daughters that join the same active list and are stepped
        // in later continuous steps (not a one-shot end-of-trajectory branch).
        if (pc.continuousBreakup)
        {
            for (int cs = 0; cs < pc.continuousSteps; ++cs)
            {
                const std::size_t nStep = out.particles.size();
                for (std::size_t pi = 0; pi < nStep && out.particles.size() < 100000; ++pi)
                {
                    DpmParticle& p = out.particles[pi];
                    if ((p.status != DpmStatus::active && p.status != DpmStatus::expired)
                        || !(p.diameter > 0) || !(p.mass > 0)) continue;
                    p.cell = locateDpmCell(mesh, p.x);
                    const Vector uFluid = uCells[static_cast<std::size_t>(p.cell)];
                    const Vector drag = particleDragAcceleration(
                        uFluid, p.u, cfg.carrierRho, p.rhoParticle, p.diameter, mu);
                    const Vector body = (1.0 - cfg.carrierRho / p.rhoParticle) * cfg.gravity;
                    p.u = p.u + cfg.dt * (drag + body);
                    p.x = p.x + cfg.dt * p.u;
                    p.age += cfg.dt;
                    const scalar rel = mag(uFluid - p.u);
                    const scalar we = cfg.carrierRho * rel * rel * p.diameter / pc.surfaceTension;
                    if (we > pc.breakupWe)
                    {
                        const scalar childD = p.diameter * std::pow(0.5, 1.0 / 3.0);
                        const scalar childM = 0.5 * p.mass;
                        p.diameter = childD;
                        p.mass = childM;
                        DpmParticle child = p;
                        child.id = id++;
                        child.x = p.x + Vector{childD * 1.1, 0.0, 0.0};
                        child.u = p.u + Vector{-0.05 * rel, 0.0, 0.0};
                        child.age = 0;
                        out.particles.push_back(child);
                        ++out.breakupCount;
                        ++out.continuousSplits;
                    }
                }
            }
        }
        // Coalescence and DEM contact: pairwise on active particles in the same
        // cell.  A pair that overlaps either merges (coalescenceKernel > 0) or
        // receives the normal Kelvin-Voigt impulse (demStiffness > 0).
        const std::size_t nNow = out.particles.size();
        std::vector<bool> gone(nNow, false);
        for (std::size_t i = 0; i < nNow; ++i)
        {
            if (gone[i] || (out.particles[i].status != DpmStatus::active
                            && out.particles[i].status != DpmStatus::expired)) continue;
            DpmParticle& a = out.particles[i];
            for (std::size_t j = i + 1; j < nNow; ++j)
            {
                if (gone[j] || (out.particles[j].status != DpmStatus::active
                                && out.particles[j].status != DpmStatus::expired)) continue;
                DpmParticle& b = out.particles[j];
                const Vector d = b.x - a.x;
                const scalar dist = mag(d);
                const scalar rSum = 0.5 * (a.diameter + b.diameter);
                if (!(dist < rSum)) continue;
                if (pc.coalescenceKernel > 0)
                {
                    const scalar mt = a.mass + b.mass;
                    a.u = (a.mass * a.u + b.mass * b.u) / std::max(mt, 1e-30);
                    a.x = (a.mass * a.x + b.mass * b.x) / std::max(mt, 1e-30);
                    a.mass = mt;
                    a.diameter = std::cbrt(6.0 * mt / (piScalar * a.rhoParticle));
                    b.status = DpmStatus::coalesced;
                    gone[j] = true;
                    ++out.coalescenceCount;
                }
                else if (pc.demStiffness > 0 && dist > 1e-30)
                {
                    const Vector n = d / dist;
                    const scalar overlap = rSum - dist;
                    out.demMaxOverlap = std::max(out.demMaxOverlap, overlap);
                    const scalar vRel = dot(b.u - a.u, n);
                    const scalar mEff = (a.mass * b.mass) / std::max(a.mass + b.mass, 1e-30);
                    if (pc.demSteps <= 1)
                    {
                        if (vRel < 0)
                        {
                            const scalar impulse = -(1.0 + pc.demRestitution) * mEff * vRel;
                            a.u = a.u - n * (impulse / std::max(a.mass, 1e-30));
                            b.u = b.u + n * (impulse / std::max(b.mass, 1e-30));
                        }
                    }
                    else
                    {
                        // 5.659 (P1-11): multi-step soft-sphere Kelvin-Voigt
                        // contact: Fn = max(0, k*overlap - gamma*vRel) with
                        // gamma = 2 beta sqrt(k mEff),
                        // beta = -ln(e)/sqrt(pi^2+ln^2(e)).
                        const scalar e = pc.demRestitution;
                        const scalar lne = (e < 1.0) ? std::log(e) : 0.0;
                        const scalar beta = lne < 0.0
                            ? -lne / std::sqrt(3.14159265358979323846 * 3.14159265358979323846 + lne * lne)
                            : 0.0;
                        const scalar gamma = 2.0 * beta * std::sqrt(pc.demStiffness * mEff);
                        const scalar subDt = cfg.dt / static_cast<scalar>(pc.demSteps);
                        for (int sub = 0; sub < pc.demSteps; ++sub)
                        {
                            const scalar vr = dot(b.u - a.u, n);
                            const scalar fn = std::max(0.0, pc.demStiffness * overlap - gamma * vr);
                            const scalar imp = fn * subDt;
                            a.u = a.u - n * (imp / std::max(a.mass, 1e-30));
                            b.u = b.u + n * (imp / std::max(b.mass, 1e-30));
                        }
                        out.demSubSteps += pc.demSteps;
                    }
                    ++out.demContacts;
                }
            }
        }
        // PBM moments over the tracked cloud, normalised by domain volume, plus
        // the two-node Gaussian quadrature shared with the QMOM kernel.
        scalar M[4] = {0, 0, 0, 0};
        for (const DpmParticle& p : out.particles)
        {
            if ((p.status != DpmStatus::active && p.status != DpmStatus::expired)
                || !(p.diameter > 0)) continue;
            const scalar volp = piScalar * p.diameter * p.diameter * p.diameter / 6.0;
            scalar vk = 1.0;
            for (int k = 0; k < 4; ++k) { M[k] += vk; vk *= volp; }
        }
        const scalar norm = domainVol > 0 ? 1.0 / domainVol : 1.0;
        out.pbmMoments.assign(4, 0.0);
        for (int k = 0; k < 4; ++k) out.pbmMoments[static_cast<std::size_t>(k)] = M[k] * norm;
        out.pbmQuadratureOk = quadratureFromMoments(out.pbmMoments.data(),
                                                    out.pbmWeights, out.pbmNodes);
    }
    return out;
}

} // namespace cf
