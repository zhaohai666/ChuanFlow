#include "cf/1d/ChokeValve.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

ChokeValveFlow chokeValveSolve(const ChokeValve& v)
{
    if (!(v.area > 0.0))
        cfFatal("chokeValve: the bore area is positive");
    if (!(v.dischargeCoeff > 0.0) || !(v.dischargeCoeff <= 1.0))
        cfFatal("chokeValve: the discharge coefficient must be in (0,1]");
    if (!(v.upstreamPressure > 0.0))
        cfFatal("chokeValve: the upstream pressure is absolute");
    if (!(v.downstreamPressure >= 0.0))
        cfFatal("chokeValve: the downstream pressure is non-negative");
    if (!(v.density > 0.0))
        cfFatal("chokeValve: the upstream density is positive");

    // The phase arm's own envelope, checked before any flow is priced.
    double rc = 0;
    if (v.gas)
    {
        if (!(v.kappa > 1.0))
            cfFatal("chokeValve: the gas arm needs kappa > 1: the exponent "
                    "k/(k-1) is what places the critical ratio");
        // The bracket's own maximum: d/dr [r^(2/k) - r^((k+1)/k)] = 0
        // gives r* = (2/(k+1))^(k/(k-1)) -- the textbook 0.528 at k = 1.4.
        rc = std::pow(2.0 / (v.kappa + 1.0), v.kappa / (v.kappa - 1.0));
    }
    else
    {
        if (!(v.vaporPressure >= 0.0) || !(v.vaporPressure < v.upstreamPressure))
            cfFatal("chokeValve: the liquid arm needs a vapour pressure in "
                    "[0, p_up): at or above the upstream pressure the bore is "
                    "already full of vapour and there is no liquid flow to "
                    "price");
    }

    ChokeValveFlow f;
    f.pressureRatio = v.downstreamPressure / v.upstreamPressure;
    f.criticalDownstreamPressure =
        v.gas ? v.upstreamPressure * rc : v.vaporPressure;

    // A check valve by nature: the bore cannot pull fluid backwards.
    if (v.downstreamPressure >= v.upstreamPressure) return f;

    if (v.gas)
    {
        const double k = v.kappa;
        f.choked = f.pressureRatio <= rc;
        // The bracket is monotone increasing up to rc, so past the critical
        // point the flux pins at its value AT rc -- the downstream pressure
        // is no longer felt.
        const double rEff = f.choked ? rc : f.pressureRatio;
        const double bracket =
            std::pow(rEff, 2.0 / k) - std::pow(rEff, (k + 1.0) / k);
        const double flux2 = 2.0 * v.density * v.upstreamPressure
                           * (k / (k - 1.0)) * bracket;
        f.massRate = v.dischargeCoeff * v.area
                   * std::sqrt(std::max(flux2, 0.0));
        return f;
    }

    // Liquid: Bernoulli until the throat flashes at the vapour pressure.
    f.choked = v.downstreamPressure <= v.vaporPressure;
    const double spent =
        v.upstreamPressure
        - std::max(v.downstreamPressure, v.vaporPressure);
    f.massRate = v.dischargeCoeff * v.area
               * std::sqrt(std::max(2.0 * v.density * spent, 0.0));
    return f;
}

double twoPhaseChokeLiquidRate(const TwoPhaseChoke& c)
{
    if (!(c.upstreamPressure > 0.0))
        cfFatal("twoPhaseChoke: the upstream pressure is absolute");
    if (!(c.diameter > 0.0))
        cfFatal("twoPhaseChoke: the choke bore is positive");
    if (!(c.gasLiquidRatio > 0.0))
        cfFatal("twoPhaseChoke: the gas-liquid ratio is positive: the "
                "correlation prices the liquid against the gas it carries");

    // The published Gilbert-family table, verbatim in the vendor's
    // choke model.
    double C = 0, m = 0, n = 0;
    switch (c.model)
    {
        case TwoPhaseChoke::Model::gilbert:   C = 10.0;  m = 0.546; n = 1.89; break;
        case TwoPhaseChoke::Model::ros:       C = 17.4;  m = 0.5;   n = 2.0;  break;
        case TwoPhaseChoke::Model::baxendell: C = 9.56;  m = 0.546; n = 1.93; break;
        case TwoPhaseChoke::Model::achong:    C = 3.82;  m = 0.65;  n = 1.88; break;
        case TwoPhaseChoke::Model::pilehvari: C = 46.67; m = 0.313; n = 2.11; break;
    }

    // Field units: q_L [stb/d] = p1 [psia] * s[64ths]^n / (C * GLR[scf/stb]^m).
    const double psi = 6894.757293168;
    const double stb = 0.158987294928;
    const double pPsia = c.upstreamPressure / psi;
    const double s64 = c.diameter * 64.0 / 0.0254;
    // m3/m3 -> scf/stb: 1 liquid m3 = 6.2898 stb carries GLR gas m3 =
    // GLR*35.3147 scf, so scf/stb = GLR * 35.3147/6.2898 = GLR * 5.61458.
    const double glrScf = c.gasLiquidRatio * 35.314666721 * stb;
    const double qStbd = pPsia * std::pow(s64, n) / (C * std::pow(glrScf, m));
    return qStbd * stb / 86400.0;
}

bool twoPhaseChokeParseModel(const std::string& name, TwoPhaseChoke::Model& out)
{
    if (name == "gilbert")   out = TwoPhaseChoke::Model::gilbert;
    else if (name == "ros")  out = TwoPhaseChoke::Model::ros;
    else if (name == "baxendell") out = TwoPhaseChoke::Model::baxendell;
    else if (name == "achong")    out = TwoPhaseChoke::Model::achong;
    else if (name == "pilehvari") out = TwoPhaseChoke::Model::pilehvari;
    else return false;
    return true;
}

ApiChokeFlow apiChokeSolve(const ApiChoke& v)
{
    using Theory = ApiChoke::Theory;

    if (!(v.diameter > 0.0))
        cfFatal("apiChoke: the bean bore diameter is positive");
    if (!(v.upstreamPressure > 0.0))
        cfFatal("apiChoke: the upstream pressure is absolute");
    if (!(v.downstreamPressure >= 0.0))
        cfFatal("apiChoke: the downstream pressure is non-negative");
    if (v.gas)
    {
        if (!(v.upstreamTemperature > 0.0))
            cfFatal("apiChoke: the gas arm needs an absolute upstream "
                    "temperature: T1 sits under the square root");
        if (!(v.gasSpecificGravity > 0.0))
            cfFatal("apiChoke: the gas arm needs a positive gas specific "
                    "gravity (air = 1)");
        if (!(v.compressibility > 0.0))
            cfFatal("apiChoke: the gas arm needs a positive compressibility");
        if (!(v.kappa > 1.0))
            cfFatal("apiChoke: the gas arm needs kappa > 1: the exponent "
                    "k/(k-1) is what places the critical ratio");
    }
    else
    {
        if (!(v.liquidDensity > 0.0))
            cfFatal("apiChoke: the liquid arm needs a positive liquid "
                    "density");
    }

    // The vendor's the vendor choke flow routine defaults:
    // 0.90 API14B gas / 0.85 API14B liquid /
    // 0.67 API11V2.
    double cd = v.dischargeCoeff;
    if (cd == 0.0)
    {
        if (v.theory == Theory::api14b)
            cd = v.gas ? 0.90 : 0.85;
        else
            cd = 0.67;
    }
    if (!(cd > 0.0) || !(cd <= 1.0))
        cfFatal("apiChoke: the discharge coefficient must be in (0,1]");

    const double ratio = v.downstreamPressure / v.upstreamPressure;

    ApiChokeFlow f;
    if (ratio >= 1.0) return f; // a choke is not a pump: no reverse flow

    if (v.gas)
    {
        // The isentropic nozzle critical ratio. API11V2 guards the k -> 1
        // limit: the critical-ratio routine branches on |k-1| < 0.001
        // and uses exp(-0.5 - 0.375*(k-1)) there --
        // which is exactly the Taylor limit of the power form: with
        // k = 1+eps, k/(k-1)*ln(2/(k+1)) = -1/2 - 3*eps/8 + O(eps^2).
        // The 2.0 is the numerator of 2/(k+1) itself.
        const double k = v.kappa;
        double rc = 0;
        if (v.theory == Theory::api11v2 && std::fabs(k - 1.0) < 1e-3)
            rc = std::exp(-0.5 - 0.375 * (k - 1.0));
        else
            rc = std::pow(2.0 / (k + 1.0), k / (k - 1.0));
        f.criticalDownstreamPressure = v.upstreamPressure * rc;
        f.choked = ratio <= rc;
        const double rEff = f.choked ? rc : ratio;

        // First-principles re-derivation of the API 14B constant 879:
        // the SI nozzle mass flux priced with rho1 = gamma_g*M_air*p1/
        // (Z1*R*T1) and metered against the surface density at 14.7 psia
        // / 520 degR reproduces
        //   qsc [Mscf/d] = 878.6 Cd A p1 sqrt(k/(gamma_g T1 Z1))
        //                  (2/(k+1))^((k+1)/(2(k-1)))
        // to 0.05%; the checker re-derives the constant to 1e-9. The
        // molar mass below is the 28.97 lb/lbmol of the handbook chain,
        // not modern dry air -- the anchor and the constant agree only
        // with that value.
        const double psc = 14.7 * 6894.757293168; // Pa
        const double tsc = 520.0 / 1.8;           // K
        const double rGas = 8.314462618;          // J/(mol K)
        const double molar = v.gasSpecificGravity * 0.02897; // kg/mol
        const double rhoUp = v.upstreamPressure * molar
                           / (v.compressibility * rGas * v.upstreamTemperature);
        const double rhoSurf = psc * molar / (rGas * tsc);
        const double bracket =
            std::pow(rEff, 2.0 / k) - std::pow(rEff, (k + 1.0) / k);
        const double massFlux = cd * (3.14159265358979323846 / 4.0)
                              * v.diameter * v.diameter
                              * std::sqrt(std::max(
                                    2.0 * rhoUp * v.upstreamPressure
                                        * (k / (k - 1.0)) * bracket,
                                    0.0));
        f.rate = massFlux / rhoSurf; // m3/s at surface conditions
        return f;
    }

    // Liquid: the orifice equation with the differential capped at the
    // upstream pressure itself -- the API 14B arm has no vapour-pressure
    // input, so the bore cannot spend more head than it has. The vendor's
    // field-unit form q[bbl/d] = 8074 Cd d[in]^2 sqrt(dp[psi]/rho[lb/ft3])
    // is the same square root through g_c; the SI form here is exact and
    // the checker re-derives 8074 to 1e-9.
    // The API 14B liquid arm has no vapour-pressure input, hence no flash
    // cap: the full differential is priced and there is no critical point.
    f.criticalDownstreamPressure = 0.0;
    f.choked = false;
    const double spent = v.upstreamPressure - v.downstreamPressure;
    f.rate = cd * (3.14159265358979323846 / 4.0) * v.diameter * v.diameter
           * std::sqrt(std::max(2.0 * spent / v.liquidDensity, 0.0));
    return f;
}

bool apiChokeParseTheory(const std::string& name, ApiChoke::Theory& out)
{
    if (name == "api14b")  out = ApiChoke::Theory::api14b;
    else if (name == "api11v2") out = ApiChoke::Theory::api11v2;
    else return false;
    return true;
}

} // namespace cf
