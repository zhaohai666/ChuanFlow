#include <algorithm>
#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Error.h"
#include "cf/fvm/CompressibleFlow.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/PengRobinson.h"

namespace cf::compressible
{

namespace
{

Field<scalar> component(const Field<Vector>& u, int comp)
{
    Field<scalar> out(u.size());
    for (std::size_t i = 0; i < u.size(); ++i)
        out[i] = u[i][comp];
    return out;
}

scalar ownerWeight(const polyMesh& mesh, label f)
{
    const auto& mf = mesh.faceCentres()[static_cast<std::size_t>(f)];
    const auto& cp = mesh.cellCentres()[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(f)])];
    const auto& d = mesh.deltaCoeffVec()[static_cast<std::size_t>(f)];
    const scalar d2 = dot(d, d);
    if (d2 <= 0) cfFatal("compressible: zero face distance");
    return std::min(1.0, std::max(0.0, dot(mf - cp, d) / d2));
}

/// Green-Gauss gradient of a cell field. Mirrors gradScheme.cpp's Gauss pass
/// (V*grad = sum_f Tf*Sf) but takes an explicit face-value callback so the
/// caller can supply velocity components without a FieldView.
Field<Vector> gaussGradient(const polyMesh& mesh, const Field<scalar>& data,
                            const std::function<scalar(label, const Field<scalar>&)>& faceValue)
{
    const label n = mesh.nCells();
    Field<Vector> sum(static_cast<std::size_t>(n), Vector::zero());
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const Vector flux = mesh.faceSf()[u] * faceValue(f, data);
        sum[static_cast<std::size_t>(mesh.owner()[u])] += flux;
        if (f < mesh.nInternalFaces())
            sum[static_cast<std::size_t>(mesh.neighbour()[u])] -= flux;
    }
    Field<Vector> out(static_cast<std::size_t>(n), Vector::zero());
    for (label c = 0; c < n; ++c)
        out[static_cast<std::size_t>(c)] = sum[static_cast<std::size_t>(c)] / mesh.cellVolumes()[static_cast<std::size_t>(c)];
    return out;
}

} // namespace

IdealGasEos IdealGasEos::fromCase(const Dictionary& caseDict)
{
    IdealGasEos eos;
    eos.gamma = caseDict.getDict("fluid").getScalar("gamma");
    // R lives in the opt-in eos{} block, never in fluid{}: adding it there
    // would change the declared interface of the existing Euler case.
    if (caseDict.has("eos"))
        eos.R = caseDict.getDict("eos").getScalar("R");
    if (!(eos.gamma > 1.0) || !std::isfinite(eos.gamma))
        cfFatal("compressible: gamma must be finite and > 1");
    if (eos.R < 0.0 || !std::isfinite(eos.R))
        cfFatal("compressible: R must be finite and non-negative");
    return eos;
}

scalar IdealGasEos::pressure(scalar rho, scalar rhoE, const Vector& mom) const
{
    const scalar e = rhoE / rho - 0.5 * dot(mom, mom) / (rho * rho);
    return (gamma - 1.0) * rho * e;
}

scalar IdealGasEos::soundSpeed(scalar rho, scalar p) const
{
    return std::sqrt(gamma * p / rho);
}

scalar IdealGasEos::temperature(scalar p, scalar rho) const
{
    if (R <= 0.0)
        cfFatal("compressible: temperature requires a declared gas constant R");
    return p / (rho * R);
}

Flux physicalFlux(const State& u, scalar p, scalar un, const Vector& nHat)
{
    return {u.rho * un, u.mom * un + p * nHat, (u.rhoE + p) * un};
}

scalar twoRarefactionPressure(scalar pL, scalar unL, scalar cL,
                              scalar pR, scalar unR, scalar cR, scalar gamma)
{
    const scalar k = (gamma - 1.0) / (2.0 * gamma);
    const scalar num = 0.5 * (gamma - 1.0) * (unL - unR) + cL + cR;
    const scalar den = cL * std::pow(pL, -k) + cR * std::pow(pR, -k);
    return std::pow(num / den, 1.0 / k);
}

Flux hllc(const State& uL, scalar pL, const Vector& vL, scalar cL,
          const State& uR, scalar pR, const Vector& vR, scalar cR,
          const Vector& nHat, scalar gamma)
{
    const auto valid = [](const State& u, scalar p)
    {
        return std::isfinite(u.rho) && u.rho > 0.0
            && std::isfinite(p) && p > 0.0;
    };
    if (!valid(uL, pL) || !valid(uR, pR))
    {
        // vacuum / negative-pressure guard: HLLC is only defined for
        // positive states, so a broken state falls back to the local
        // Lax-Friedrichs flux on the clamped positive state instead of
        // feeding NaN into the update.
        const scalar rhoL = std::max(uL.rho, 1e-12);
        const scalar rhoR = std::max(uR.rho, 1e-12);
        const scalar ppL = std::max(pL, 1e-12);
        const scalar ppR = std::max(pR, 1e-12);
        const scalar unL = dot(vL, nHat);
        const scalar unR = dot(vR, nHat);
        const Flux fL = physicalFlux(uL, ppL, unL, nHat);
        const Flux fR = physicalFlux(uR, ppR, unR, nHat);
        const scalar sMax = std::max(
            std::abs(unL) + std::sqrt(gamma * ppL / rhoL),
            std::abs(unR) + std::sqrt(gamma * ppR / rhoR));
        return {0.5 * (fL.mass + fR.mass) - 0.5 * sMax * (uR.rho - uL.rho),
                0.5 * (fL.mom + fR.mom) - 0.5 * sMax * (uR.mom - uL.mom),
                0.5 * (fL.energy + fR.energy)
                    - 0.5 * sMax * (uR.rhoE - uL.rhoE)};
    }
    const scalar unL = dot(vL, nHat);
    const scalar unR = dot(vR, nHat);
    const scalar pStar = twoRarefactionPressure(pL, unL, cL, pR, unR, cR, gamma);
    const auto q = [pStar, gamma](scalar pK)
    {
        if (pStar <= pK) return scalar{1};
        return std::sqrt((gamma + 1.0) / (2.0 * gamma) * (pStar / pK)
                       + (gamma - 1.0) / (2.0 * gamma));
    };
    const scalar sL = unL - cL * q(pL);
    const scalar sR = unR + cR * q(pR);
    const scalar sM = (pR - pL + uL.rho * unL * (sL - unL) - uR.rho * unR * (sR - unR))
                    / (uL.rho * (sL - unL) - uR.rho * (sR - unR));

    const Flux fL = physicalFlux(uL, pL, unL, nHat);
    const Flux fR = physicalFlux(uR, pR, unR, nHat);
    const Vector tL = vL - unL * nHat;
    const Vector tR = vR - unR * nHat;
    const scalar rhoLs = uL.rho * (sL - unL) / (sL - sM);
    const scalar rhoRs = uR.rho * (sR - unR) / (sR - sM);
    const State usL{rhoLs, rhoLs * (sM * nHat + tL),
                    rhoLs * (uL.rhoE / uL.rho + (sM - unL) * (sM + pL / (uL.rho * (sL - unL))))};
    const State usR{rhoRs, rhoRs * (sM * nHat + tR),
                    rhoRs * (uR.rhoE / uR.rho + (sM - unR) * (sM + pR / (uR.rho * (sR - unR))))};

    if (sL >= 0.0) return fL;
    if (sR <= 0.0) return fR;
    const State uSel = sM >= 0.0 ? usL : usR;
    const Flux fSel = sM >= 0.0 ? fL : fR;
    const scalar sSel = sM >= 0.0 ? sL : sR;
    const State uOwn = sM >= 0.0 ? uL : uR;
    return {fSel.mass + sSel * (uSel.rho - uOwn.rho),
            fSel.mom + sSel * (uSel.mom - uOwn.mom),
            fSel.energy + sSel * (uSel.rhoE - uOwn.rhoE)};
}

// ---------------- 5.447: the gamma-free HLLC ----------------
//
// Same star-state skeleton as hllc; the isentropic exponent is consumed from
// each side's acoustic data (Gamma_K = rho c^2 / p, k_K = (Gamma-1)/(2 Gamma)),
// so the rarefaction index and the shock compression ratio price the REAL gas
// on each side instead of a shared declared gamma. The two-rarefaction pStar
// uses the mean index (exact closed form when both sides share it, which is
// what the ideal-gas twin does to round-off); sM and the star states carry no
// gamma at all. A broken state is refused, not clamped: the ideal path's LF
// fallback needs sqrt(gamma p / rho) and this function has no gamma to fall
// back on -- and a non-positive pressure or sound speed from a real EOS is a
// state the run must not march over silently.
Flux hllcAcoustic(const State& uL, scalar pL, const Vector& vL, scalar cL,
                  const State& uR, scalar pR, const Vector& vR, scalar cR,
                  const Vector& nHat)
{
    const auto valid = [](const State& u, scalar p, scalar c)
    {
        return std::isfinite(u.rho) && u.rho > 0.0 && std::isfinite(p)
            && p > 0.0 && std::isfinite(c) && c > 0.0;
    };
    if (!valid(uL, pL, cL) || !valid(uR, pR, cR))
        cfFatal("hllcAcoustic: a non-positive density, pressure or sound speed"
                " is a broken state, not a clampable one");
    const scalar kL = 0.5 * (1.0 - pL / (uL.rho * cL * cL));
    const scalar kR = 0.5 * (1.0 - pR / (uR.rho * cR * cR));
    if (!(kL > 0.0 && kR > 0.0))
        cfFatal("hllcAcoustic: Gamma = rho c^2 / p is not above 1 -- the EOS"
                " handed back a state whose sound speed is below the"
                " isothermal one, which no HLLC star region can price");
    const scalar unL = dot(vL, nHat);
    const scalar unR = dot(vR, nHat);
    const scalar kBar = 0.5 * (kL + kR);
    const scalar gammaBar = 1.0 / (1.0 - 2.0 * kBar);
    const scalar pStar = twoRarefactionPressure(pL, unL, cL, pR, unR, cR, gammaBar);
    const auto q = [pStar](scalar pK, scalar kK)
    {
        if (pStar <= pK) return scalar{1};
        return std::sqrt((1.0 - kK) * (pStar / pK) + kK);
    };
    const scalar sL = unL - cL * q(pL, kL);
    const scalar sR = unR + cR * q(pR, kR);
    const scalar sM = (pR - pL + uL.rho * unL * (sL - unL) - uR.rho * unR * (sR - unR))
                    / (uL.rho * (sL - unL) - uR.rho * (sR - unR));

    const Flux fL = physicalFlux(uL, pL, unL, nHat);
    const Flux fR = physicalFlux(uR, pR, unR, nHat);
    const Vector tL = vL - unL * nHat;
    const Vector tR = vR - unR * nHat;
    const scalar rhoLs = uL.rho * (sL - unL) / (sL - sM);
    const scalar rhoRs = uR.rho * (sR - unR) / (sR - sM);
    const State usL{rhoLs, rhoLs * (sM * nHat + tL),
                    rhoLs * (uL.rhoE / uL.rho + (sM - unL) * (sM + pL / (uL.rho * (sL - unL))))};
    const State usR{rhoRs, rhoRs * (sM * nHat + tR),
                    rhoRs * (uR.rhoE / uR.rho + (sM - unR) * (sM + pR / (uR.rho * (sR - unR))))};

    if (sL >= 0.0) return fL;
    if (sR <= 0.0) return fR;
    const State uSel = sM >= 0.0 ? usL : usR;
    const Flux fSel = sM >= 0.0 ? fL : fR;
    const scalar sSel = sM >= 0.0 ? sL : sR;
    const State uOwn = sM >= 0.0 ? uL : uR;
    return {fSel.mass + sSel * (uSel.rho - uOwn.rho),
            fSel.mom + sSel * (uSel.mom - uOwn.mom),
            fSel.energy + sSel * (uSel.rhoE - uOwn.rhoE)};
}

// ---------------- 5.447: pure-component Peng-Robinson ----------------

namespace
{

// the universal gas constant, from the single source in src/pvt
constexpr scalar kRgas = pvt::kGasConstant;

struct PrCore
{
    scalar aC = 0;   // Pa m6 / mol2
    scalar b = 0;    // m3 / mol
    scalar kappa = 0;
};

PrCore prCore(const PengRobinsonEos& e)
{
    PrCore c;
    c.kappa = pvt::prKappa(e.omega);
    c.aC = 0.45724 * kRgas * kRgas * e.Tc * e.Tc / e.Pc;
    c.b = 0.07780 * kRgas * e.Tc / e.Pc;
    return c;
}

// alpha(T) and its first two temperature derivatives on the PR76 Soave-type
// arm, alpha = [1 + kappa (1 - sqrt(T/Tc))]^2. d2alpha/dT2 is what the sound
// speed's cv departure needs; it is derived here in closed form, so the
// kernel never finite-differences its own EOS.
void prAlpha(const PrCore& c, scalar Tc, scalar T,
             scalar& a, scalar& da, scalar& d2a)
{
    const scalar s = std::sqrt(T / Tc);
    const scalar f = 1.0 + c.kappa * (1.0 - s);
    const scalar rootTTc = std::sqrt(T * Tc);
    a = c.aC * f * f;
    da = -c.aC * c.kappa * f / rootTTc;
    d2a = c.aC * (c.kappa * c.kappa / (2.0 * T * Tc)
                  + c.kappa * f / (2.0 * T * rootTTc));
}

// molar volume from the mass density, with the hard-core refusal.
scalar prVolume(const PengRobinsonEos& e, const PrCore& c, scalar rho)
{
    if (!std::isfinite(rho) || !(rho > 0.0))
        cfFatal("pengRobinson eos: non-positive density");
    const scalar v = e.molarMass / rho;
    if (!(v > c.b))
        cfFatal("pengRobinson eos: density beyond the covolume (v <= b) -- the"
                " PR gas branch does not price compressed states past the"
                " hard core");
    return v;
}

// (v, p) -> T: Newton on p(T) = R T/(v-b) - a(T)/den. dp/dT|v > 0 on the gas
// branch (a' < 0), so the solve is monotone; the ideal estimate starts it.
scalar prTempFromPressure(const PengRobinsonEos& e, const PrCore& c,
                          scalar v, scalar p)
{
    scalar T = p * v / kRgas;
    if (!(T > 0.0)) cfFatal("pengRobinson eos: the (rho, p) state is not hot"
                            " (the ideal estimate came back non-positive)");
    for (int it = 0; it < 80; ++it)
    {
        scalar a, da, d2a;
        prAlpha(c, e.Tc, T, a, da, d2a);
        const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
        const scalar f = kRgas * T / (v - c.b) - a / den - p;
        const scalar df = kRgas / (v - c.b) - da / den;
        if (!(df > 0.0))
            cfFatal("pengRobinson eos: the (rho, p) inversion met a"
                    " non-increasing isochore -- the state sits on the"
                    " spinodal; the 3D real-gas arm prices only stable gas"
                    " states");
        if (std::abs(f) <= 1e-13 * std::max(std::abs(p), scalar{1.0})) return T;
        T -= f / df;
        if (!(T > 0.0))
            cfFatal("pengRobinson eos: the (rho, p) -> T inversion left the"
                    " hot half-line -- no PR gas root for this state");
    }
    cfFatal("pengRobinson eos: the (rho, p) -> T inversion did not converge");
}

// (v, e_mass) -> T: Newton on e(T) with de/dT = cv(T) > 0 (refused if not).
scalar prTempFromEnergy(const PengRobinsonEos& e, const PrCore& c,
                        scalar v, scalar eMass)
{
    const scalar sq2 = std::sqrt(2.0);
    const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
    // ideal quadratic start: cpA T + cpB T^2/2 - R T = M * eMass
    const scalar aa = 0.5 * e.cpB;
    const scalar bb = e.cpA - kRgas;
    const scalar cc = -e.molarMass * eMass;
    scalar T = 300.0;
    if (aa > 0.0)
    {
        const scalar disc = bb * bb - 4.0 * aa * cc;
        if (disc >= 0.0) T = (-bb + std::sqrt(disc)) / (2.0 * aa);
    }
    else if (bb > 0.0) T = -cc / bb;
    if (!(T > 0.0)) T = 300.0;
    for (int it = 0; it < 100; ++it)
    {
        scalar a, da, d2a;
        prAlpha(c, e.Tc, T, a, da, d2a);
        const scalar uDep = (T * da - a) * L / (2.0 * sq2 * c.b);
        const scalar cvDep = T * d2a * L / (2.0 * sq2 * c.b);
        const scalar eM = e.cpA * T + 0.5 * e.cpB * T * T - kRgas * T + uDep;
        const scalar cvM = e.cpA + e.cpB * T - kRgas + cvDep;
        if (!(cvM > 0.0))
            cfFatal("pengRobinson eos: a non-positive heat capacity at T ="
                    " the state left the gas phase");
        const scalar f = eM / e.molarMass - eMass;
        if (std::abs(f) <= 1e-13 * std::max(std::abs(eMass), scalar{1.0})) return T;
        T -= f / (cvM / e.molarMass);
        if (!(T > 0.0))
            cfFatal("pengRobinson eos: the (rho, e) -> T inversion left the hot"
                    " half-line -- no PR gas root for this energy");
    }
    cfFatal("pengRobinson eos: the (rho, e) -> T inversion did not converge");
}

} // namespace

void PengRobinsonEos::validate() const
{
    if (!std::isfinite(Tc) || !(Tc > 0.0) || !std::isfinite(Pc) || !(Pc > 0.0)
        || !std::isfinite(molarMass) || !(molarMass > 0.0)
        || !std::isfinite(cpA) || !(cpA > 0.0) || !std::isfinite(cpB))
        cfFatal("pengRobinson eos: Tc, Pc, M and cpA must be finite and"
                " positive, cpB finite");
    if (!std::isfinite(omega) || omega < 0.0 || omega > 1.5)
        cfFatal("pengRobinson eos: omega must be finite in [0, 1.5] (the PR76/"
                "PR78 kappa branch this kernel prices)");
}

PengRobinsonEos PengRobinsonEos::fromCase(const Dictionary& d)
{
    PengRobinsonEos e;
    static const std::vector<std::string> allowed =
        {"type", "Tc", "Pc", "omega", "M", "cpA", "cpB"};
    for (const std::string& k : d.keys())
        if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
            cfFatal("pengRobinson eos: unknown key '" + k + "'");
    e.Tc = d.getScalar("Tc");
    e.Pc = d.getScalar("Pc");
    e.omega = d.getScalar("omega");
    e.molarMass = d.getScalar("M");
    e.cpA = d.getScalar("cpA");
    e.cpB = d.getScalarOr("cpB", 0.0);
    e.validate();
    return e;
}

scalar PengRobinsonEos::pressure(scalar rho, scalar rhoE, const Vector& mom) const
{
    const PrCore c = prCore(*this);
    const scalar v = prVolume(*this, c, rho);
    const scalar eMass = rhoE / rho - 0.5 * dot(mom, mom) / (rho * rho);
    const scalar T = prTempFromEnergy(*this, c, v, eMass);
    scalar a, da, d2a;
    prAlpha(c, Tc, T, a, da, d2a);
    const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
    return kRgas * T / (v - c.b) - a / den;
}

scalar PengRobinsonEos::temperature(scalar p, scalar rho) const
{
    const PrCore c = prCore(*this);
    const scalar v = prVolume(*this, c, rho);
    return prTempFromPressure(*this, c, v, p);
}

scalar PengRobinsonEos::internalEnergy(scalar rho, scalar p) const
{
    const PrCore c = prCore(*this);
    const scalar v = prVolume(*this, c, rho);
    const scalar T = prTempFromPressure(*this, c, v, p);
    scalar a, da, d2a;
    prAlpha(c, Tc, T, a, da, d2a);
    const scalar sq2 = std::sqrt(2.0);
    const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
    const scalar uDep = (T * da - a) * L / (2.0 * sq2 * c.b);
    return (cpA * T + 0.5 * cpB * T * T - kRgas * T + uDep) / molarMass;
}

scalar PengRobinsonEos::soundSpeed(scalar rho, scalar p) const
{
    const PrCore c = prCore(*this);
    const scalar v = prVolume(*this, c, rho);
    const scalar T = prTempFromPressure(*this, c, v, p);
    scalar a, da, d2a;
    prAlpha(c, Tc, T, a, da, d2a);
    const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
    const scalar dpdT = kRgas / (v - c.b) - da / den;
    const scalar dpdv = -kRgas * T / ((v - c.b) * (v - c.b))
                       + a * (2.0 * v + 2.0 * c.b) / (den * den);
    if (!(dpdv < 0.0))
        cfFatal("pengRobinson eos: a mechanically unstable isotherm (dp/dv >= 0)"
                " -- the state sits inside the spinodal");
    const scalar sq2 = std::sqrt(2.0);
    const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
    const scalar cvM = cpA + cpB * T - kRgas + T * d2a * L / (2.0 * sq2 * c.b);
    if (!(cvM > 0.0))
        cfFatal("pengRobinson eos: a non-positive heat capacity at the state");
    const scalar cpM = cvM - T * dpdT * dpdT / dpdv;
    const scalar dpdrhoT = -(v * v / molarMass) * dpdv;
    const scalar c2 = (cpM / cvM) * dpdrhoT;
    if (!(c2 > 0.0) || !std::isfinite(c2))
        cfFatal("pengRobinson eos: a non-positive squared sound speed at the"
                " state -- no real characteristic speed");
    return std::sqrt(c2);
}

TransportConfig TransportConfig::fromCase(const Dictionary& caseDict)
{
    TransportConfig cfg;
    if (caseDict.has("viscous"))
    {
        const Dictionary& v = caseDict.getDict("viscous");
        cfg.mu = v.getScalar("mu");
    }
    if (caseDict.has("heatFlux"))
    {
        const Dictionary& h = caseDict.getDict("heatFlux");
        cfg.kappa = h.getScalar("kappa");
    }
    validateTransport(cfg);
    return cfg;
}

void validateTransport(const TransportConfig& cfg)
{
    if (!std::isfinite(cfg.mu) || cfg.mu < 0.0)
        cfFatal("compressible: viscous mu must be finite and non-negative");
    if (!std::isfinite(cfg.kappa) || cfg.kappa < 0.0)
        cfFatal("compressible: heatFlux kappa must be finite and non-negative");
}

Field<Vector> cellGradient(const polyMesh& mesh, const Field<scalar>& data,
                           const std::string& gradScheme)
{
    // "linear" is the plain Gauss gradient; "corrected" is accepted as an
    // alias here because the block cases are orthogonal. Anything else is a
    // loud refusal rather than a silent fallback.
    if (gradScheme != "linear" && gradScheme != "corrected")
        cfFatal("compressible: unknown grad scheme '" + gradScheme + "'");
    const label nInt = mesh.nInternalFaces();
    return gaussGradient(mesh, data,
        [&mesh, nInt](label f, const Field<scalar>& d) -> scalar
        {
            const std::size_t u = static_cast<std::size_t>(f);
            if (f < nInt)
            {
                const scalar w = ownerWeight(mesh, f);
                return w * d[static_cast<std::size_t>(mesh.owner()[u])]
                     + (1.0 - w) * d[static_cast<std::size_t>(mesh.neighbour()[u])];
            }
            return d[static_cast<std::size_t>(mesh.owner()[u])];
        });
}

void velocityGradients(const polyMesh& mesh, const Field<Vector>& U,
                       const std::string& gradScheme, Field<Vector> gradU[3])
{
    for (int comp = 0; comp < 3; ++comp)
    {
        const Field<scalar> u = component(U, comp);
        gradU[comp] = cellGradient(mesh, u, gradScheme);
    }
}

Vector viscousStressFaceFlux(const polyMesh& mesh, const Field<Vector>* gradU,
                             scalar mu, label face)
{
    const std::size_t u = static_cast<std::size_t>(face);
    const label o = mesh.owner()[u];
    const std::size_t oc = static_cast<std::size_t>(o);
    const Vector& Sf = mesh.faceSf()[u];
    scalar divU = 0;
    for (int i = 0; i < 3; ++i) divU += gradU[i][oc][i];
    const Vector tauSf(
        mu * (gradU[0][oc].x * Sf.x + gradU[0][oc].y * Sf.y + gradU[0][oc].z * Sf.z)
          + mu * (gradU[0][oc].x * Sf.x + gradU[1][oc].x * Sf.y + gradU[2][oc].x * Sf.z)
          - (2.0 / 3.0) * mu * divU * Sf.x,
        mu * (gradU[1][oc].x * Sf.x + gradU[1][oc].y * Sf.y + gradU[1][oc].z * Sf.z)
          + mu * (gradU[0][oc].y * Sf.x + gradU[1][oc].y * Sf.y + gradU[2][oc].y * Sf.z)
          - (2.0 / 3.0) * mu * divU * Sf.y,
        mu * (gradU[2][oc].x * Sf.x + gradU[2][oc].y * Sf.y + gradU[2][oc].z * Sf.z)
          + mu * (gradU[0][oc].z * Sf.x + gradU[1][oc].z * Sf.y + gradU[2][oc].z * Sf.z)
          - (2.0 / 3.0) * mu * divU * Sf.z);
    return tauSf;
}

Field<Vector> viscousStressDivergence(const polyMesh& mesh,
                                      const Field<Vector>* gradU,
                                      scalar mu)
{
    const label n = mesh.nCells();
    Field<Vector> out(static_cast<std::size_t>(n), Vector::zero());
    if (mu <= 0.0) return out;
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
    {
        const Vector flux = viscousStressFaceFlux(mesh, gradU, mu, f);
        out[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(f)])] += flux;
        out[static_cast<std::size_t>(mesh.neighbour()[static_cast<std::size_t>(f)])] -= flux;
    }
    // walls are free-slip / adiabatic here: no viscous or heat exchange
    for (label c = 0; c < n; ++c)
        out[static_cast<std::size_t>(c)] =
            out[static_cast<std::size_t>(c)] / mesh.cellVolumes()[static_cast<std::size_t>(c)];
    return out;
}

scalar heatFluxFace(const polyMesh& mesh, const Field<Vector>& gradT,
                    scalar kappa, label face)
{
    const std::size_t u = static_cast<std::size_t>(face);
    return -kappa * dot(gradT[static_cast<std::size_t>(mesh.owner()[u])],
                        mesh.faceSf()[u]);
}

Field<scalar> heatFluxDivergence(const polyMesh& mesh,
                                 const Field<Vector>& gradT,
                                 scalar kappa)
{
    Field<scalar> out(static_cast<std::size_t>(mesh.nCells()), 0.0);
    if (kappa <= 0.0) return out;
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
    {
        const scalar flux = heatFluxFace(mesh, gradT, kappa, f);
        out[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(f)])] += flux;
        out[static_cast<std::size_t>(mesh.neighbour()[static_cast<std::size_t>(f)])] -= flux;
    }
    for (label c = 0; c < mesh.nCells(); ++c)
        out[static_cast<std::size_t>(c)] /= mesh.cellVolumes()[static_cast<std::size_t>(c)];
    return out;
}

} // namespace cf::compressible
