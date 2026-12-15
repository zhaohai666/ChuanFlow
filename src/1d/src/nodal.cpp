#include "cf/1d/Nodal.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/common/Log.h"

namespace cf
{

double IpR::transientPI() const
{
    if (form != Form::transient) return 0.0;
    // Infinite-acting transient radial flow, line-source asymptote
    // (van Everdingen & Hurst 1949; Ramey 1965): the dimensionless pressure
    // drop of a constant-rate well is p_D = 0.5 [ln t_D + 0.80907] + s, so
    //   J(t) = 4 pi k h / (mu B [ln t_D + 0.80907 + 2 s]),
    //   t_D  = k t / (phi mu c_t r_w^2).
    // The asymptote is the published late-transient form (t_D >~ 25); the
    // parse below refuses a non-positive bracket so the curve never inverts.
    const double tD = permeability * time
                    / (porosity * viscosity * compressibility
                        * wellboreRadius * wellboreRadius);
    double s = skin;
    if (damagePermeability > 0.0 && damageDiameter > 0.0)
    {
        // D'Arcy mechanical skin of a damaged annulus, the public law the
        // vendor's DAMAGEDID/DAMAGEDPERM pair stands for.
        s += (permeability / damagePermeability - 1.0)
           * std::log(0.5 * damageDiameter / wellboreRadius);
    }
    const double bracket = std::log(tD) + 0.80907 + 2.0 * s;
    if (!(bracket > 0.0)) return 0.0;
    return 4.0 * M_PI * permeability * thickness
         / (viscosity * formationVolumeFactor * bracket);
}

double IpR::horizontalPI() const
{
    if (form != Form::horizontal) return 0.0;
    // Joshi (1988) steady-state horizontal well productivity:
    //   q = 2 pi k_h h (p_res - p_wf) / (mu B [ln(R_e/r_w) + (h/L) ln(h/(2 r_w)) + s])
    //   R_e = sqrt(A / pi) for a circular drainage area A
    //   when k_v > 0, k_e = sqrt(k_h k_v) replaces k_h (anisotropy correction)
    // The vendor's DWellHorizModel / FrmJoshiBabu dialog carries this model
    // with the property map HORIZONTALWELLLENGTH/WELLBOREDIAMETER/RESERVOIRTHICKNESS
    // /PERMEABILITY/DRAINAGEAREA/VERTICALPERMEABILITY (the vendor's well model).
    const double k_h = permeability;
    const double h = thickness;
    const double L = horizontalLength;
    const double r_w = wellboreRadius;
    const double A = drainageArea;
    const double k_v = verticalPermeability;
    const double mu = viscosity;
    const double B = formationVolumeFactor;
    const double s = skin;
    if (!(k_h > 0) || !(h > 0) || !(L > 0) || !(r_w > 0) || !(A > 0)
        || !(mu > 0) || !(B > 0))
        return 0.0;
    const double R_e = std::sqrt(A / M_PI);
    if (!(R_e > r_w)) return 0.0;
    const double k_e = (k_v > 0) ? std::sqrt(k_h * k_v) : k_h;
    const double bracket = std::log(R_e / r_w) + (h / L) * std::log(h / (2.0 * r_w)) + s;
    if (!(bracket > 0.0)) return 0.0;
    return 2.0 * M_PI * k_e * h / (mu * B * bracket);
}

double IpR::fracturePI() const
{
    if (form != Form::fractured) return 0.0;
    // Cinco-Ley & Samaniego (1981) vertical-fractor productivity, expressed
    // through Ramey's (1974) effective wellbore radius so the outer boundary
    // is the drainage radius (a fracture replaces the wellbore, so r_w does
    // not set the IPR - x_f and R_e do):
    //   infinite conductivity: r_wa = x_f / 4.16  (x_f / (2 e^0.732))
    //     J = 2 pi k h / (mu B [ln(R_e / r_wa) + s])
    //   finite conductivity F_CD = C_f / (k x_f): the fracture face adds a
    //     skin that vanishes as F_CD -> infinity and grows as the fracture
    //     chokes, s_f = ln(1 + 1/F_CD) (monotone, correct in both limits,
    //     consistent with the Cinco-Ley-Samaniego type-curve behaviour)
    //     J = 2 pi k h / (mu B [ln(R_e / r_wa) + s + s_f])
    // The vendor's DWellHydFract carries the CONDUCTIVITY/XF property map
    // (the vendor's well model); the exact finite-conductivity coefficient sits behind an
    // opaque float10 property-getter boundary and is not recovered here.
    const double k = permeability;
    const double h = thickness;
    const double x_f = fractureHalfLength;
    const double A = drainageArea;
    const double mu = viscosity;
    const double B = formationVolumeFactor;
    const double s = skin;
    const double C_f = fractureConductivity;
    if (!(k > 0) || !(h > 0) || !(x_f > 0) || !(A > 0)
        || !(mu > 0) || !(B > 0))
        return 0.0;
    const double R_e = std::sqrt(A / M_PI);
    const double r_wa = x_f / 4.1628; // x_f / (2 e^0.732), Ramey infinite-cond.
    if (!(R_e > r_wa)) return 0.0;
    double bracket = std::log(R_e / r_wa) + s;
    if (C_f > 0.0)
    {
        const double fCD = C_f / (k * x_f);
        if (!(fCD > 0.0)) return 0.0;
        bracket += std::log(1.0 + 1.0 / fCD);
    }
    if (!(bracket > 0.0)) return 0.0;
    return 2.0 * M_PI * k * h / (mu * B * bracket);
}

double IpR::rateMax() const
{
    switch (form)
    {
        case Form::linear:
            return productivityIndex * reservoirPressure;
        case Form::vogel:
            return maxRate;
        case Form::jones:
            return deliverability * std::pow(reservoirPressure, 2.0 * exponent);
        case Form::jones3:
        {
            const double dp = reservoirPressure;
            return deliverability * dp
                 * (1.0 + jonesA * std::sqrt(dp) + jonesB * dp);
        }
        case Form::transient:
            return transientPI() * reservoirPressure;
        case Form::horizontal:
            return horizontalPI() * reservoirPressure;
        case Form::fractured:
            return fracturePI() * reservoirPressure;
        case Form::hvogel:
            // AOF of the combined PI/Vogel curve at p_wf = 0:
            //   q_b + J p_b / 1.8,  q_b = J (p_res - p_b)
            return productivityIndex * (reservoirPressure - bubblePressure)
                 + productivityIndex * bubblePressure / 1.8;
    }
    return 0.0;
}

double IpR::pWf(double rate) const
{
    const double q = std::max(0.0, std::min(rate, rateMax()));
    switch (form)
    {
        case Form::linear:
            return reservoirPressure - q / productivityIndex;
        case Form::vogel:
        {
            // q/qmax = 1 - 0.2x - 0.8x^2 -> 0.8x^2 + 0.2x + (q/qmax - 1) = 0,
            // positive root: x = (-0.2 + sqrt(3.24 - 3.2 q/qmax)) / 1.6
            const double x = (-0.2 + std::sqrt(3.24 - 3.2 * q / maxRate)) / 1.6;
            return reservoirPressure * x;
        }
        case Form::jones:
        {
            const double arg = reservoirPressure * reservoirPressure
                             - std::pow(q / deliverability, 1.0 / exponent);
            return std::sqrt(std::max(arg, 0.0));
        }
        case Form::jones3:
        {
            // q = C x^2 (1 + A x + B x^2) with x = sqrt(dP) >= 0, strictly
            // increasing for A, B >= 0 (the parser refuses negatives), so the
            // inverse on [0, sqrt(p_res)] is a monotone bisection. 90 halvings
            // put the root far below any pressure scale the nodal secant sees.
            if (q >= rateMax()) return 0.0;
            double xLo = 0.0, xHi = std::sqrt(reservoirPressure);
            for (int it = 0; it < 90; ++it)
            {
                const double x = 0.5 * (xLo + xHi);
                const double f = deliverability * x * x
                               * (1.0 + jonesA * x + jonesB * x * x);
                if (f < q) xLo = x; else xHi = x;
            }
            const double x = 0.5 * (xLo + xHi);
            return reservoirPressure - x * x;
        }
        case Form::transient:
            return reservoirPressure
                 - q / (transientPI() > 0.0 ? transientPI() : 1.0);
        case Form::horizontal:
            return reservoirPressure
                 - q / (horizontalPI() > 0.0 ? horizontalPI() : 1.0);
        case Form::fractured:
            return reservoirPressure
                 - q / (fracturePI() > 0.0 ? fracturePI() : 1.0);
        case Form::hvogel:
        {
            // Above the bubble point the line inverts directly; below it the
            // Vogel parabola q = q_b + A (1 - 0.2x - 0.8x^2) with
            // A = J p_b / 1.8, x = p_wf / p_b inverts on the same positive
            // root as the pure vogel form: x = (-0.2 + sqrt(3.24 - 3.2 t))/1.6
            // for t = (q - q_b) / A in [0, 1].
            const double qb = productivityIndex
                            * (reservoirPressure - bubblePressure);
            if (q <= qb) return reservoirPressure - q / productivityIndex;
            const double amp = productivityIndex * bubblePressure / 1.8;
            const double t = (q - qb) / amp;
            const double x = (-0.2 + std::sqrt(3.24 - 3.2 * t)) / 1.6;
            return bubblePressure * x;
        }
    }
    return 0.0;
}

double IpR::rate(double pWf) const
{
    const double p = std::max(0.0, std::min(pWf, reservoirPressure));
    const double x = p / reservoirPressure;
    switch (form)
    {
        case Form::linear:
            return productivityIndex * (reservoirPressure - p);
        case Form::vogel:
            return maxRate * (1.0 - 0.2 * x - 0.8 * x * x);
        case Form::jones:
            return deliverability * std::pow(reservoirPressure * reservoirPressure - p * p, exponent);
        case Form::jones3:
        {
            const double dp = reservoirPressure - p;
            return deliverability * dp
                 * (1.0 + jonesA * std::sqrt(dp) + jonesB * dp);
        }
        case Form::transient:
            return transientPI() * (reservoirPressure - p);
        case Form::horizontal:
            return horizontalPI() * (reservoirPressure - p);
        case Form::fractured:
            return fracturePI() * (reservoirPressure - p);
        case Form::hvogel:
        {
            // Combined PI/Vogel (the vendor WellMdl's HVOGEL): Darcy line
            // above the bubble point, Vogel parabola through (p_b, q_b) and
            // tangent to the line there below it.
            if (p >= bubblePressure)
                return productivityIndex * (reservoirPressure - p);
            const double qb = productivityIndex
                            * (reservoirPressure - bubblePressure);
            const double x = p / bubblePressure;
            return qb + productivityIndex * bubblePressure / 1.8
                 * (1.0 - 0.2 * x - 0.8 * x * x);
        }
    }
    return 0.0;
}

namespace
{

/// The bottom-hole inlet whose upward Beggs-Brill march lands exactly on the
/// wellhead pressure. pOutlet rises sublinearly in pIn (higher pressure packs
/// the free gas smaller and eases the friction), so the residual g(pIn) =
/// pOutlet - pWellhead is monotone and the bracket expands from the wellhead
/// pressure itself; a zero rate degenerates to the static column.
double wellboreInletForRate(const pvt::BlackOilFluid& fluid, const WellLift& well,
                            double rate, double wellheadPressure)
{
    if (!(well.length > 0) || !(well.diameter > 0))
        cfFatal("nodal: well needs positive length and diameter");
    const double sinTheta = well.elevation / well.length;
    const bool profiled = well.geothermalGradient > 0.0 || well.surfaceTemperature > 0.0;
    auto g = [&](double pIn)
    {
        if (!profiled)
        {
            // isothermal whole-column march: bit for bit the standing VLP.
            const BeggsBrillMarchOut m = marchBeggsBrillPipe(
                fluid, rate, pIn, well.length, well.diameter, well.roughness,
                sinTheta, 24);
            return m.ok ? m.pOutlet - wellheadPressure
                        : std::max(0.02 * pIn, 1000.0) - wellheadPressure;
        }
        // 5.430 (T32): non-isothermal. March bottomhole -> wellhead in depth
        // segments; each segment prices its black-oil state at the segment's own
        // temperature along the profile T(z). Hotter (deeper) fluid is lighter, so
        // the lift gradient, GOR and friction all follow the wellbore T(z).
        const int NS = well.segments;
        const double segLen = well.length / NS;
        const double G = well.geothermalGradient;
        const double Ts = well.surfaceTemperature;   // 0 -> anchored at bottomhole
        const double Tbh = fluid.temperature;
        double p = pIn;
        for (int j = 0; j < NS; ++j)
        {
            const double zMid = (j + 0.5) * segLen;          // height above bottomhole
            const double Tz = (Ts > 0.0)
                ? Ts + G * (well.elevation - zMid)            // anchor at the surface
                : Tbh - G * zMid;                            // anchor at bottomhole
            auto seg = fluid;
            seg.temperature = Tz;
            const BeggsBrillMarchOut m = marchBeggsBrillPipe(
                seg, rate, p, segLen, well.diameter, well.roughness, sinTheta, 8);
            if (!m.ok)
                return std::max(0.02 * pIn, 1000.0) - wellheadPressure;
            p = m.pOutlet;
        }
        return p - wellheadPressure;
    };

    double pLo = wellheadPressure; // the march only ever drops pressure: g <= 0
    double fLo = g(pLo);
    if (fLo > 0.0)
        cfFatal("nodal: the wellbore gains pressure toward the wellhead - "
                "a producer profile needs elevation >= 0");
    // the early return must stay far tighter than the outer nodal secant's
    // 1e-7 residual, or horizontal wells would have a hidden floor error in f
    if (fLo > -1e-12 * wellheadPressure) return pLo;
    double pHi = pLo + std::max(1e4, 0.05 * wellheadPressure);
    double fHi = g(pHi);
    int expansions = 0;
    while (fHi < 0.0)
    {
        pLo = pHi;
        fLo = fHi;
        pHi *= 2.0;
        fHi = g(pHi);
        if (++expansions > 100)
            cfFatal("nodal: the wellbore march cannot reach the wellhead "
                    "pressure at the imposed rate");
    }

    // Illinois secant between pLo (g<0) and pHi (g>0). The gates sit far
    // below the outer nodal secant's 1e-7 residual: this solve is nested
    // inside f(q), so its own floor has to be invisible there.
    double p = pLo + (pHi - pLo) * fLo / (fLo - fHi);
    for (int it = 0; it < 100; ++it)
    {
        const double fp = g(p);
        if (std::abs(fp) < 1e-12 * wellheadPressure) break;
        if (fp > 0.0)
        {
            pHi = p;
            fHi = fp;
            fHi *= 0.5;
        }
        else
        {
            pLo = p;
            fLo = fp;
            fLo *= 0.5;
        }
        const double pNew = pLo + (pHi - pLo) * fLo / (fLo - fHi);
        p = (pNew > pLo && pNew < pHi) ? pNew : 0.5 * (pLo + pHi);
        if (std::abs(pHi - pLo) < 1e-12 * pHi) break;
    }
    return p;
}

/// Parse one ipr{} block. `who` prefixes the diagnostics: empty for the main
/// bore's own curve (the single-well messages stay byte-identical), "lateral
/// 'L1' " for a 5.157 lateral.
void parseIpR(const Dictionary& id, const std::string& who, IpR& ipr)
{
    ipr.reservoirPressure = id.getScalar("reservoirPressure");
    const std::string form = id.getWordOr("form", "vogel");
    if (form == "linear")
    {
        ipr.form = IpR::Form::linear;
        ipr.productivityIndex = id.getScalar("productivityIndex");
    }
    else if (form == "vogel")
    {
        ipr.form = IpR::Form::vogel;
        ipr.maxRate = id.getScalar("maxRate");
    }
    else if (form == "jones")
    {
        ipr.form = IpR::Form::jones;
        ipr.deliverability = id.getScalar("deliverability");
        ipr.exponent = id.getScalarOr("exponent", 1.0);
    }
    else if (form == "jones3")
    {
        // Jones (1976) three-term Forchheimer IPR; the vendor's DWellJones
        // property map is the per-phase LIQA/LIQB pair (the vendor's well model).
        ipr.form = IpR::Form::jones3;
        ipr.deliverability = id.getScalar("deliverability");
        ipr.jonesA = id.getScalarOr("jonesA", 0.0);
        ipr.jonesB = id.getScalarOr("jonesB", 0.0);
        if (!(ipr.deliverability > 0) || ipr.jonesA < 0.0 || ipr.jonesB < 0.0)
            cfFatal("nodal: " + who + "jones3 ipr needs a positive "
                    "deliverability and non-negative jonesA/jonesB");
    }
    else if (form == "transient")
    {
        ipr.form = IpR::Form::transient;
        ipr.permeability = id.getScalar("permeability");
        ipr.porosity = id.getScalar("porosity");
        ipr.thickness = id.getScalar("thickness");
        ipr.viscosity = id.getScalar("viscosity");
        ipr.compressibility = id.getScalar("compressibility");
        ipr.wellboreRadius = id.getScalar("wellboreRadius");
        ipr.time = id.getScalar("time");
        ipr.skin = id.getScalarOr("skin", 0.0);
        ipr.formationVolumeFactor = id.getScalarOr("formationVolumeFactor", 1.0);
        ipr.damageDiameter = id.getScalarOr("damageDiameter", 0.0);
        ipr.damagePermeability = id.getScalarOr("damagePermeability", 0.0);
        if (!(ipr.permeability > 0) || !(ipr.porosity > 0)
            || !(ipr.thickness > 0) || !(ipr.viscosity > 0)
            || !(ipr.compressibility > 0) || !(ipr.wellboreRadius > 0)
            || !(ipr.time > 0) || !(ipr.formationVolumeFactor > 0)
            || ((ipr.damageDiameter > 0) != (ipr.damagePermeability > 0)))
            cfFatal("nodal: " + who + "transient ipr needs positive "
                    "permeability/porosity/thickness/viscosity/compressibility/"
                    "wellboreRadius/time/formationVolumeFactor and either both "
                    "damageDiameter and damagePermeability or neither");
        if (!(ipr.transientPI() > 0))
            cfFatal("nodal: " + who + "transient ipr: ln(t_D) + 0.80907 + 2s "
                    "must be positive (the late-transient asymptote needs "
                    "t_D well above 1 and skin not strongly negative)");
    }
    else if (form == "horizontal")
    {
        // Joshi (1988) horizontal-well productivity; the vendor's
        // DWellHorizModel / FrmJoshiBabu (the vendor's well model) model family.
        ipr.form = IpR::Form::horizontal;
        ipr.permeability = id.getScalar("permeability");
        ipr.thickness = id.getScalar("thickness");
        ipr.viscosity = id.getScalar("viscosity");
        ipr.wellboreRadius = id.getScalar("wellboreRadius");
        ipr.horizontalLength = id.getScalar("horizontalLength");
        ipr.drainageArea = id.getScalar("drainageArea");
        ipr.verticalPermeability = id.getScalarOr("verticalPermeability", 0.0);
        ipr.skin = id.getScalarOr("skin", 0.0);
        ipr.formationVolumeFactor = id.getScalarOr("formationVolumeFactor", 1.0);
        if (!(ipr.permeability > 0) || !(ipr.thickness > 0)
            || !(ipr.viscosity > 0) || !(ipr.wellboreRadius > 0)
            || !(ipr.horizontalLength > 0) || !(ipr.drainageArea > 0)
            || !(ipr.formationVolumeFactor > 0)
            || (ipr.verticalPermeability < 0.0))
            cfFatal("nodal: " + who + "horizontal ipr needs positive "
                    "permeability/thickness/viscosity/wellboreRadius/"
                    "horizontalLength/drainageArea/formationVolumeFactor and a "
                    "non-negative verticalPermeability");
        if (!(ipr.horizontalPI() > 0))
            cfFatal("nodal: " + who + "horizontal ipr: the Joshi bracket "
                    "ln(R_e/r_w) + (h/L) ln(h/(2 r_w)) + s must be positive "
                    "(needs R_e > r_w and skin not strongly negative)");
    }
    else if (form == "fractured")
    {
        // Cinco-Ley & Samaniego (1981) vertical-fractor productivity; the
        // vendor's DWellHydFract CONDUCTIVITY/XF family (the vendor's well model).
        ipr.form = IpR::Form::fractured;
        ipr.permeability = id.getScalar("permeability");
        ipr.thickness = id.getScalar("thickness");
        ipr.viscosity = id.getScalar("viscosity");
        ipr.fractureHalfLength = id.getScalar("fractureHalfLength");
        ipr.drainageArea = id.getScalar("drainageArea");
        ipr.fractureConductivity = id.getScalarOr("fractureConductivity", 0.0);
        ipr.skin = id.getScalarOr("skin", 0.0);
        ipr.formationVolumeFactor = id.getScalarOr("formationVolumeFactor", 1.0);
        if (!(ipr.permeability > 0) || !(ipr.thickness > 0)
            || !(ipr.viscosity > 0) || !(ipr.fractureHalfLength > 0)
            || !(ipr.drainageArea > 0) || !(ipr.formationVolumeFactor > 0)
            || (ipr.fractureConductivity < 0.0))
            cfFatal("nodal: " + who + "fractured ipr needs positive "
                    "permeability/thickness/viscosity/fractureHalfLength/"
                    "drainageArea/formationVolumeFactor and a non-negative "
                    "fractureConductivity (0 = infinite conductivity)");
        if (!(ipr.fracturePI() > 0))
            cfFatal("nodal: " + who + "fractured ipr: R_e must exceed the "
                    "Ramey effective radius x_f/4.16 and the bracket must be "
                    "positive");
    }
    else if (form == "hvogel")
    {
        // Combined PI/Vogel IPR (the vendor WellMdl's Vogel-composite form
        // HVOGEL): Darcy line q = J (p_res - p_wf) above the bubble point,
        // Vogel parabola q = q_b + (J p_b / 1.8)(1 - 0.2x - 0.8x^2) below it,
        // q_b = J (p_res - p_b), x = p_wf / p_b. Continuous and tangent at
        // p_b by construction (the parabola amplitude J p_b / 1.8 is Vogel's
        // own tangent slope 1.8 qmax / p_b inverted). Published form: e.g.
        // Halek (ATPET 2017, eqs. 9-12) and the classical nodal-analysis
        // literature; the AOF is q_b + J p_b / 1.8.
        ipr.form = IpR::Form::hvogel;
        ipr.productivityIndex = id.getScalar("productivityIndex");
        ipr.bubblePressure = id.getScalar("bubblePressure");
        if (!(ipr.productivityIndex > 0) || !(ipr.bubblePressure > 0)
            || ipr.bubblePressure > ipr.reservoirPressure)
            cfFatal("nodal: " + who + "hvogel ipr needs a positive "
                    "productivityIndex and a bubblePressure in "
                    "(0, reservoirPressure]");
    }
    else
        cfFatal("nodal: " + who +
                "ipr form must be linear, vogel, jones, jones3, transient, "
                "horizontal, fractured or hvogel, not " + form);
    if (!(ipr.reservoirPressure > 0) || !(ipr.rateMax() > 0))
        cfFatal("nodal: " + who +
                "ipr needs positive reservoirPressure and capacity");
}

/// Parse one well{} bore. Same `who` convention as parseIpR; with an empty
/// prefix every refusal reads exactly the single-well wording it always had.
void parseWell(const Dictionary& wd, const std::string& who, WellLift& well)
{
    well.length = wd.getScalar("length");
    well.diameter = wd.getScalar("diameter");
    well.roughness = wd.getScalarOr("roughness", 0.0);
    well.elevation = wd.getScalarOr("elevation", 0.0);
    // 5.430 (T32): non-isothermal VLP profile (opt-in). Absent -> isothermal
    // whole-column march, bit for bit the standing behaviour.
    well.geothermalGradient = wd.getScalarOr("geothermalGradient", 0.0);
    well.surfaceTemperature = wd.getScalarOr("surfaceTemperature", 0.0);
    well.segments = static_cast<int>(wd.getScalarOr("segments", 24.0));
    if (well.geothermalGradient < 0.0)
        cfFatal("nodal: " + who + "well geothermalGradient is K per metre of "
                "vertical depth: a negative gradient (cooler with depth) is not a "
                "geothermal profile");
    if (well.surfaceTemperature < 0.0
        || (well.surfaceTemperature > 0.0 && !(well.surfaceTemperature > 1.0)))
        cfFatal("nodal: " + who + "well surfaceTemperature is kelvin at the "
                "wellhead: give a positive temperature (or omit it to anchor the "
                "profile at bottomhole)");
    if (!(well.segments >= 1))
        cfFatal("nodal: " + who + "well segments is the depth-segment count of "
                "the non-isothermal VLP march: give at least 1");
    // 5.88 (D4 increment 2): the writable flow-pattern dispatch is a network
    // pipe declaration. This march keeps the map's own choice, and a key here
    // would be silently dropped rather than honoured - so it is refused.
    if (wd.has("flowPattern"))
        cfFatal("nodal: " + who + "well declares flowPattern: the writable "
                "flow-pattern dispatch (5.88) is a steady-network pipe "
                "declaration; the VLP well marches with the flow-pattern "
                "map's own choice");
    if (wd.has("flowPatternMap"))
        cfFatal("nodal: " + who + "well declares flowPatternMap: the map "
                "selection axis is a steady-network pipe declaration; the "
                "VLP well marches with the Beggs-Brill map");
    // 5.143 (G4): same reason. The alternative holdup laws are a network
    // pipe declaration; this march prices the Beggs-Brill law and a key
    // here would be silently dropped rather than honoured.
    if (wd.has("correlation"))
        cfFatal("nodal: " + who + "well declares correlation: the alternative "
                "holdup laws (5.143) are a steady-network pipe declaration; "
                "the VLP well marches with the Beggs-Brill holdup law");
    if (wd.has("correlationVariant") || wd.has("correlationLibrary"))
        cfFatal("nodal: " + who + "well declares correlationVariant / "
                "correlationLibrary: the correlation family and its user "
                "plug-in (5.269, 5.270) are steady-network pipe declarations; "
                "the VLP well marches with the Beggs-Brill holdup law");
    if (wd.has("device"))
        cfFatal("nodal: " + who + "well declares device: the user machine "
                "plug-in is a steady-network pipe declaration; the VLP well "
                "marches its bare tubing and prices no series machine");
    // 5.144 (G6): the passive TEMPERATURE MARCH (wall heat transfer, JT, a
    // transported pipe temperature field) is a steady-network pipe declaration
    // and is refused here. But 5.430 (T32) HONOURS a geothermal gradient / surface
    // temperature as a prescribed VLP temperature profile: the black-oil column is
    // marched in depth segments at their own temperature, so the lift gradient,
    // GOR and friction follow the wellbore T(z) -- the nodal engine is no longer
    // forced isothermal. A well with no profile stays the isothermal whole-column
    // march bit for bit.
    if (wd.has("jouleThomson") || wd.has("wallHeatTransfer")
        || wd.has("wallHeatTransferSegments") || wd.has("wallModel")
        || wd.has("wallTemperature") || wd.has("heatCapacity"))
        cfFatal("nodal: " + who + "well declares a steady temperature-march "
                "parameter (wall heat / JT / heat capacity): the transported "
                "march (5.144) is a steady-network pipe declaration. A geothermal "
                "gradient or surface temperature IS honoured here as a VLP "
                "temperature profile (5.430).");
    // 5.89 (D1 increment 3): same reason. A VLP well is marched with a gas rate
    // it is handed; the valve that would have set that rate lives on the steady
    // network, so the keys are refused rather than left unread.
    if (wd.has("liftDomePressure") || wd.has("liftAreaRatio")
        || wd.has("liftSpringPressure") || wd.has("liftDischargeCoeff")
        || wd.has("liftKappa"))
        cfFatal("nodal: " + who + "well declares a lift valve: the gas-lift "
                "valve (5.89) is a steady-network injection-string element "
                "priced on node pressures; the VLP march is handed its gas "
                "rate and does not own a bellows to open");
    // 5.90 (D1 increment 4): same reason. The rod pump takes its rate from the
    // stroke and the barrel, which is the opposite of the VLP march asking the
    // column what rate it will carry.
    if (wd.has("rodPlungerDiameter") || wd.has("rodStrokeLength")
        || wd.has("rodStrokesPerMinute") || wd.has("rodDiameter")
        || wd.has("rodLength") || wd.has("rodYoungModulus")
        || wd.has("rodDensity"))
        cfFatal("nodal: " + who + "well declares a rod pump: the subsurface "
                "rod pump (5.90) is a steady-network element whose rate is "
                "its stroke times its barrel; the VLP march solves for the "
                "rate the reservoir and the column agree on and does not own "
                "a polished rod to pull a card against");
    if (!(well.length > 0) || !(well.diameter > 0))
        cfFatal("nodal: " + who + "well needs positive length and diameter");
}

} // namespace

double vlpBottomHolePressure(const pvt::BlackOilFluid& fluid, const WellLift& well,
                             double rate, double wellheadPressure)
{
    return wellboreInletForRate(fluid, well, rate, wellheadPressure);
}

NodalResult solveNodalAnalysis(const IpR& ipr, const pvt::BlackOilFluid& fluid,
                               const WellLift& well, double wellheadPressure,
                               const NodalControls& ctl)
{
    if (!(ipr.reservoirPressure > 0) || !(ipr.rateMax() > 0))
        cfFatal("nodal: the IPR needs positive reservoirPressure and capacity");
    if (!(wellheadPressure > 0))
        cfFatal("nodal: wellheadPressure must be positive");

    NodalResult res;
    res.staticBottomPressure = wellboreInletForRate(fluid, well, 0.0, wellheadPressure);

    // f(q) = p_vlp(q) - p_ipr(q): p_vlp is U-shaped (holdup relief first,
    // friction later) and p_ipr falls monotonically, so the stable operating
    // point is the LARGEST root - bracket from the high-rate end downward,
    // exactly like the network pipe law, never from q = 0 upward.
    const double qMax = ipr.rateMax();
    auto f = [&](double q)
    { return wellboreInletForRate(fluid, well, q, wellheadPressure) - ipr.pWf(q); };

    double qHi = qMax;
    double fHi = f(qHi); // p_ipr(qMax) = 0, so fHi = p_vlp(qMax) > 0
    double qLo = 0.0, fLo = 0.0;
    bool bracketed = false;
    double qProbe = qHi;
    for (int k = 0; k < 60 && !bracketed; ++k)
    {
        qProbe *= 0.5;
        const double fk = f(qProbe);
        if (fk <= 0.0)
        {
            qLo = qProbe;
            fLo = fk;
            bracketed = true;
        }
    }
    if (!bracketed && f(0.0) <= 0.0)
    {
        // the crossing hides below the finest probe: the bracket still ends
        // at the static rate
        qLo = 0.0;
        fLo = f(0.0);
        bracketed = true;
    }
    if (!bracketed)
    {
        // no rate in reach makes f negative: the reservoir cannot lift the
        // static column, the well is dead
        res.bottomHolePressure = res.staticBottomPressure;
        res.converged = true;
        return res;
    }

    // Illinois secant between qLo (f<0) and qHi (f>0)
    const double pScale = std::max(ipr.reservoirPressure, wellheadPressure);
    double q = qLo + (qHi - qLo) * fLo / (fLo - fHi);
    bool converged = false;
    for (int it = 0; it < ctl.maxIter; ++it)
    {
        const double fq = f(q);
        res.iterations = it + 1;
        if (std::abs(fq) < 1e-7 * pScale)
        {
            converged = true;
            break;
        }
        if (fq > 0.0)
        {
            qHi = q;
            fHi = fq;
            fHi *= 0.5;
        }
        else
        {
            qLo = q;
            fLo = fq;
            fLo *= 0.5;
        }
        const double qNew = qLo + (qHi - qLo) * fLo / (fLo - fHi);
        q = (qNew > qLo && qNew < qHi) ? qNew : 0.5 * (qLo + qHi);
        if (std::abs(qHi - qLo) < ctl.tol * std::max(qHi, 1e-30))
        {
            converged = true;
            break;
        }
    }

    res.rate = q;
    res.bottomHolePressure = wellboreInletForRate(fluid, well, q, wellheadPressure);
    const BeggsBrillMarchOut m = marchBeggsBrillPipe(
        fluid, q, res.bottomHolePressure, well.length, well.diameter,
        well.roughness, well.elevation / well.length, 24);
    res.holdup = m.holdupOutlet;
    res.regime = m.regimeMax;
    res.flows = true;
    res.converged = converged;
    return res;
}

MultiLateralResult solveNodalLaterals(const pvt::BlackOilFluid& fluid,
                                      const WellLift& mainWell,
                                      double wellheadPressure,
                                      const std::vector<LateralSpec>& laterals,
                                      const NodalControls& ctl)
{
    if (laterals.empty())
        cfFatal("nodal: the multi-lateral solve needs at least one lateral");
    if (!(wellheadPressure > 0))
        cfFatal("nodal: wellheadPressure must be positive");
    double pResMax = 0.0;
    for (const LateralSpec& lat : laterals)
    {
        if (!(lat.ipr.reservoirPressure > 0) || !(lat.ipr.rateMax() > 0))
            cfFatal("nodal: lateral '" + lat.name
                    + "' ipr needs positive reservoirPressure and capacity");
        if (!(lat.well.length > 0) || !(lat.well.diameter > 0))
            cfFatal("nodal: lateral '" + lat.name
                    + "' well needs positive length and diameter");
        pResMax = std::max(pResMax, lat.ipr.reservoirPressure);
    }

    MultiLateralResult out;
    out.main.staticBottomPressure =
        wellboreInletForRate(fluid, mainWell, 0.0, wellheadPressure);

    // q_i(p_j): lateral i's own IPR x VLP operating point at back-pressure p_j
    // (the junction, i.e. the main bore's bottom hole). A lateral whose
    // reservoir cannot lift its column against p_j contributes rate 0.
    auto junctionRates = [&](double pJ)
    {
        double sum = 0.0;
        for (const LateralSpec& lat : laterals)
            sum += solveNodalAnalysis(lat.ipr, fluid, lat.well, pJ, ctl).rate;
        return sum;
    };
    // F(p_j) = p_j - p_vlp_main(sum q_i(p_j)). Each q_i falls with the back-
    // pressure and the main VLP rises with the rate it carries, so F rises:
    // one root, bracketed and cut by the same Illinois secant family as the
    // single-well nodal and the network pipe law.
    auto f = [&](double pJ)
    {
        return pJ - wellboreInletForRate(fluid, mainWell, junctionRates(pJ),
                                         wellheadPressure);
    };

    // the march only ever drops pressure, so p_vlp_main >= wellheadPressure
    // and F(wellheadPressure) <= 0: the low end of the bracket is the wellhead
    double pLo = wellheadPressure;
    double fLo = f(pLo);
    // at or above the largest reservoir pressure every lateral is dead, the
    // total is 0 and F reads p_j - static > 0: the high end is within reach
    double pHi = std::max({2.0 * pLo, 1.05 * out.main.staticBottomPressure,
                           1.05 * pResMax}) + 1e4;
    double fHi = f(pHi);
    int expansions = 0;
    while (fHi <= 0.0)
    {
        pLo = pHi;
        fLo = fHi;
        pHi *= 2.0;
        fHi = f(pHi);
        if (++expansions > 100)
            cfFatal("nodal: the junction residual never turns positive - the "
                    "laterals keep flowing at every back-pressure");
    }

    const double pScale = std::max({out.main.staticBottomPressure,
                                    wellheadPressure, pResMax});
    double p = pLo + (pHi - pLo) * fLo / (fLo - fHi);
    bool converged = false;
    for (int it = 0; it < ctl.maxIter; ++it)
    {
        const double fp = f(p);
        out.iterations = it + 1;
        if (std::abs(fp) < 1e-7 * pScale)
        {
            converged = true;
            break;
        }
        if (fp > 0.0)
        {
            pHi = p;
            fHi = fp;
            fHi *= 0.5;
        }
        else
        {
            pLo = p;
            fLo = fp;
            fLo *= 0.5;
        }
        const double pNew = pLo + (pHi - pLo) * fLo / (fLo - fHi);
        p = (pNew > pLo && pNew < pHi) ? pNew : 0.5 * (pLo + pHi);
        if (std::abs(pHi - pLo) < ctl.tol * std::max(pHi, 1e-30))
        {
            converged = true;
            break;
        }
    }

    // the final readout at the converged junction: every lateral's operating
    // point against p, the total by exact summation (mass conservation at the
    // junction is a construction, not a tolerance), and the main column's
    // state carrying that total up to the wellhead
    double total = 0.0;
    for (const LateralSpec& lat : laterals)
    {
        const NodalResult lr =
            solveNodalAnalysis(lat.ipr, fluid, lat.well, p, ctl);
        LateralResult rec;
        rec.name = lat.name;
        rec.rate = lr.rate;
        rec.bottomHolePressure = lr.bottomHolePressure;
        rec.staticBottomPressure = lr.staticBottomPressure;
        rec.holdup = lr.holdup;
        rec.regime = lr.regime;
        rec.flows = lr.flows;
        rec.converged = lr.converged;
        total += lr.rate;
        out.laterals.push_back(rec);
    }
    out.main.rate = total;
    out.main.bottomHolePressure = p;
    const BeggsBrillMarchOut m = marchBeggsBrillPipe(
        fluid, total, p, mainWell.length, mainWell.diameter, mainWell.roughness,
        mainWell.elevation / mainWell.length, 24);
    out.main.holdup = m.holdupOutlet;
    out.main.regime = m.regimeMax;
    out.main.flows = total > 0.0;
    out.main.iterations = out.iterations;
    out.main.converged = converged;
    out.converged = converged;
    return out;
}

NodalCase loadNodalCaseFromDict(const Dictionary& caseDict)
{
    NodalCase c;

    if (!caseDict.has("fluid")
        || !caseDict.getDict("fluid").has("blackoil"))
        cfFatal("nodal: case needs a fluid{ blackoil{...} } block");
    const Dictionary& bd = caseDict.getDict("fluid").getDict("blackoil");
    c.fluid.gasGravity = bd.getScalarOr("gasGravity", c.fluid.gasGravity);
    c.fluid.oilDensityStd = bd.getScalarOr("oilDensity", c.fluid.oilDensityStd);
    c.fluid.gorStd = bd.getScalarOr("gor", c.fluid.gorStd);
    c.fluid.waterCut = bd.getScalarOr("waterCut", c.fluid.waterCut);
    c.fluid.temperature = bd.getScalarOr("temperature", c.fluid.temperature);
    c.fluid.surfaceTension = bd.getScalarOr("surfaceTension", c.fluid.surfaceTension);
    if (!(c.fluid.oilDensityStd > 0))
        cfFatal("nodal: blackoil needs positive oilDensity");

    if (!caseDict.has("ipr")) cfFatal("nodal: case has no ipr{} block");
    parseIpR(caseDict.getDict("ipr"), "", c.ipr);

    if (!caseDict.has("well")) cfFatal("nodal: case has no well{} block");
    parseWell(caseDict.getDict("well"), "", c.well);

    // 5.157 (P5): the multi-lateral completion. Each named child of laterals{}
    // carries its own ipr{} and well{}; the main bore above keeps its VLP and
    // becomes the lift conduit for the summed lateral flow. An empty laterals{}
    // block is refused - a declared completion with zero branches is a typo,
    // not a single-well case (that case simply omits the block). Heterogeneous
    // IPR forms across the laterals (and against the main ipr{}) are honoured:
    // each branch brings its own inflow physics.
    if (caseDict.has("laterals"))
    {
        const Dictionary& ld = caseDict.getDict("laterals");
        if (ld.keys().empty())
            cfFatal("nodal: laterals{} declares no lateral: a multi-lateral "
                    "case needs at least one named lateral block");
        for (const std::string& name : ld.keys())
        {
            const Dictionary& sd = ld.getDict(name);
            LateralSpec lat;
            lat.name = name;
            const std::string who = "lateral '" + name + "' ";
            if (!sd.has("ipr"))
                cfFatal("nodal: " + who + "has no ipr{} block: a lateral "
                        "carries its own inflow curve");
            parseIpR(sd.getDict("ipr"), who, lat.ipr);
            if (!sd.has("well"))
                cfFatal("nodal: " + who + "has no well{} block: a lateral "
                        "carries its own VLP bore");
            parseWell(sd.getDict("well"), who, lat.well);
            c.laterals.push_back(std::move(lat));
        }
    }

    c.wellheadPressure = caseDict.getScalar("wellheadPressure");
    if (!(c.wellheadPressure > 0))
        cfFatal("nodal: wellheadPressure must be positive");

    if (caseDict.has("solve"))
    {
        const Dictionary& sd = caseDict.getDict("solve");
        c.controls.maxIter = static_cast<int>(sd.getScalarOr("maxIter", c.controls.maxIter));
        c.controls.tol = sd.getScalarOr("tol", c.controls.tol);
    }
    return c;
}

} // namespace cf
