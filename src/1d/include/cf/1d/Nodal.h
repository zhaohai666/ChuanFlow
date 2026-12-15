#pragma once

#include <string>
#include <vector>

#include "cf/1d/BeggsBrill.h"
#include "cf/common/Dictionary.h"

namespace cf
{

/// Inflow performance relationship of a producer: bottom-hole flowing
/// pressure p_wf as a function of the stock-tank oil rate q. Eight classic
/// models, SI throughout (Pa, sm3/s of stock-tank oil):
///   linear (Darcy inflow, single-phase or undersaturated oil, p_wf > pb):
///     q = J (p_res - p_wf),  J = productivityIndex
///   vogel (solution-gas drive, Vogel 1968):
///     q/qmax = 1 - 0.2 x - 0.8 x^2 with x = p_wf / p_res, qmax the AOF
///   jones (Rawlins-Schellhardt style deliverability):
///     q = C (p_res^2 - p_wf^2)^n,  C = deliverability
///   jones3 (Jones 1976 three-term Forchheimer IPR, the model the vendor's
///   the vendor's DWellJones model carries as per-phase LIQA/LIQB coefficients):
///     q = C dP (1 + A sqrt(dP) + B dP),  dP = p_res - p_wf, C = deliverability
///   transient (infinite-acting transient radial flow, van Everdingen-Hurst
///   line-source asymptote as restated by Ramey; the vendor's DWellTransient
///   property map is PERMEABILITY/THICKNESS/SKIN/WELLBOREID/DAMAGEDPERM...):
///     q = J(t) (p_res - p_wf),
///     J(t) = 4 pi k h / (mu B [ln(t_D) + 0.80907 + 2 s]),
///     t_D  = k t / (phi mu c_t r_w^2),
///     s    = skin + (k/k_d - 1) ln(r_d/r_w) when a damaged zone is declared
///   horizontal (Joshi 1988 steady-state horizontal-well productivity, the
///   model the vendor's DWellHorizModel / FrmJoshiBabu dialog carries; the
///   property map is horizontal length L, wellbore radius r_w, pay thickness
///   h, horizontal perm k_h, vertical perm k_v, drainage area A, skin s):
///     q = 2 pi k_h h (p_res - p_wf) / (mu B [ln(R_e/r_w) + (h/L) ln(h/(2 r_w)) + s])
///     R_e = sqrt(A / pi) (equivalent circular drainage radius)
///     the anisotropy k_e = sqrt(k_h k_v) may replace k_h in the numerator
///     when a vertical permeability is declared (k_v > 0)
///   fractured (Cinco-Ley & Samaniego 1981 vertical fracture through Ramey's
///   effective wellbore radius, the vendor's DWellHydFract with CONDUCTIVITY/
///   XF property map; half-length x_f, conductivity C_f = k_f w_f, drainage
///   area A, skin s - a fracture replaces the wellbore, so R_e and x_f set
///   the IPR, not r_w):
///     r_wa = x_f / 4.1628   (x_f / (2 e^0.732), Ramey infinite-conductivity)
///     q = 2 pi k h (p_res - p_wf) / (mu B [ln(R_e/r_wa) + s + s_f])
///     R_e = sqrt(A / pi); s_f = ln(1 + 1/F_CD) when C_f > 0 else 0,
///     F_CD = C_f / (k x_f) (dimensionless conductivity; the fracture-face
///     skin vanishes as C_f -> infinity and grows as the fracture chokes)
///   hvogel (combined PI/Vogel IPR for an undersaturated oil reservoir, the
///   vendor WellMdl's Vogel-composite form HVOGEL - the classical construction
///   of Vogel's parabola grafted onto Darcy's straight line at the bubble
///   point, e.g. Fetkovich 1973 / Halek 1981):
///     q = J (p_res - p_wf)                              for p_wf >= p_b
///     q = q_b + (J p_b / 1.8) [1 - 0.2 x - 0.8 x^2]     for p_wf <  p_b,
///         x = p_wf / p_b,  q_b = J (p_res - p_b)
///     The Vogel parabola amplitude J p_b / 1.8 is the one that makes the
///     curve pass through the bubble point (q(p_b) = q_b, continuous) and
///     tangent to the straight line there (Vogel's slope at x = 1 is
///     -1.8 qmax / p_b = -J), so the composite IPR is C1 at p_b. The AOF is
///     q(0) = q_b + J p_b / 1.8.
/// Each form carries its own inverse; pWf() clamps the rate into the form's
/// domain [0, rateMax()] and rate() the pressure into [0, p_res], so the
/// curves are total functions on their bracket. jones3 and transient are
/// closed-form forward; jones3's inverse is a monotone bisection in
/// x = sqrt(dP) (the forward curve is strictly increasing for A, B >= 0).
struct IpR
{
    enum class Form
    {
        linear, vogel, jones, jones3, transient, horizontal, fractured,
        hvogel
    };

    Form form = Form::linear;
    double reservoirPressure = 0; // Pa, average reservoir pressure
    double productivityIndex = 0; // linear: sm3/(s Pa)
    double maxRate = 0;           // vogel: absolute open flow, sm3/s
    double deliverability = 0;    // jones: C, sm3/(s Pa^(2n)); jones3: C, sm3/(s Pa)
    double exponent = 1;          // jones: n
    double jonesA = 0;            // jones3: A, s^0.5 m^-1.5 Pa^-0.5 (>= 0)
    double jonesB = 0;            // jones3: B, s m^-3 Pa^-1 (>= 0)
    // transient: reservoir + completion inputs, SI (m2, m, Pa.s, 1/Pa, s)
    double permeability = 0;      // k, m2 (1 darcy = 9.86923e-13 m2)
    double porosity = 0;          // phi, fraction
    double thickness = 0;         // h, m
    double viscosity = 0;         // mu, Pa.s
    double compressibility = 0;   // c_t, 1/Pa
    double wellboreRadius = 0;    // r_w, m
    double time = 0;              // t, s of producing time
    double skin = 0;              // s, dimensionless (>= 0 mechanical damage
                                  // may be added from the two keys below)
    double formationVolumeFactor = 1; // B, res m3 / sm3
    double damageDiameter = 0;    // optional r_d*2, m
    double damagePermeability = 0; // optional k_d, m2
    // horizontal (Joshi 1988): L, drainage area A, vertical perm k_v (optional)
    double horizontalLength = 0;  // horizontal section length L, m
    double drainageArea = 0;      // A, m2 -> R_e = sqrt(A/pi)
    double verticalPermeability = 0; // optional k_v, m2 (k_e = sqrt(k_h k_v))
    // fractured (Cinco-Ley & Samaniego 1982): half-length x_f, conductivity C_f
    double fractureHalfLength = 0; // x_f, m
    double fractureConductivity = 0; // optional C_f = k_f w_f, m2.m (0 = infinite)
    // hvogel (combined PI/Vogel): bubble pressure p_b, Pa, in (0, p_res]
    double bubblePressure = 0;

    /// The transient form's time-dependent productivity index, sm3/(s Pa);
    /// 0 for every other form.
    double transientPI() const;

    /// The horizontal form's Joshi (1988) productivity index, sm3/(s Pa);
    /// 0 for every other form.
    double horizontalPI() const;

    /// The fractured form's Cinco-Ley & Samaniego (1982) productivity index,
    /// sm3/(s Pa); 0 for every other form.
    double fracturePI() const;

    /// Rate at which p_wf reaches 0: J p_res / qmax / C p_res^(2n) /
    /// C p_res (1 + A sqrt(p_res) + B p_res) / J(t) p_res / J (p_res - p_b)
    /// + J p_b / 1.8 (hvogel).
    double rateMax() const;
    double pWf(double rate) const;  // Pa; the closed-form inverse
    double rate(double pWf) const;  // sm3/s; the curve itself
};

/// The wellbore as one Beggs-Brill pipe: measured depth along the flow path
/// plus the elevation rise from bottom hole to wellhead.
struct WellLift
{
    double length = 0;    // m
    double diameter = 0;  // m
    double roughness = 0; // m
    double elevation = 0; // m, z(wellhead) - z(bottomhole)
    // 5.430 (T32): non-isothermal VLP. Absent (both 0) the whole column is
    // marched at `fluid.temperature` -- the standing isothermal behaviour, bit
    // for bit. With a geothermal gradient (K/m of vertical depth) and/or a
    // surface temperature, the column is marched in depth segments, each priced
    // with its own black-oil temperature, so the density / GOR / friction of the
    // lift gradient follow the real wellbore T profile. `surfaceTemperature` is
    // the K at the wellhead; if only a gradient is given, the bottomhole reads
    // `fluid.temperature` and the top is cooler by G*elevation.
    double geothermalGradient = 0;  // K/m of vertical depth
    double surfaceTemperature = 0;  // K at the wellhead (0 -> anchored at BH)
    int segments = 24;              // depth segments of the profiled march
};

/// Vertical lift performance: the bottom-hole pressure that carries `rate`
/// of stock-tank oil (with the fluid's GOR / water cut / temperature) from
/// bottom hole up to a wellhead held at `wellheadPressure`. The producer's
/// stream flows upward, so the march runs bottom-up: the returned pressure
/// is the inlet whose Beggs-Brill march lands exactly on the wellhead
/// pressure (expanding bracket + Illinois secant, the same solver family as
/// the network pipe law - pOutlet rises sublinearly in pIn because higher
/// pressure packs the free gas smaller and eases the friction).
double vlpBottomHolePressure(const pvt::BlackOilFluid& fluid,
                             const WellLift& well, double rate,
                             double wellheadPressure);

struct NodalControls
{
    int maxIter = 100;   // secant iterations
    double tol = 1e-9;   // relative rate tolerance of the final bracket
};

struct NodalResult
{
    double rate = 0;               // sm3/s stock-tank oil at the operating point
    double bottomHolePressure = 0; // Pa
    double staticBottomPressure = 0; // Pa, the rate-0 column, for diagnosis
    double holdup = 0;             // outlet liquid holdup at the operating point
    int regime = -1;               // Beggs-Brill regime of the last segment
    int iterations = 0;
    bool flows = false;  // false when the reservoir cannot lift the static
                         // column: the rate stays 0 and the result is the
                         // static column itself
    bool converged = false;
};

/// Nodal analysis (the Pipesim well planner): the operating point is where
/// the IPR and the VLP cross, i.e. the largest root of
///   f(q) = p_vlp(q) - p_ipr(q).
/// p_vlp is U-shaped in q - holdup relief lowers the column before friction
/// raises it - and p_ipr falls monotonically, so f can vanish more than
/// once; the stable operating point is the largest root, bracketed from the
/// high-rate end exactly like the network pipe law. A well whose reservoir
/// cannot overcome the static column reports flows=false with rate 0.
NodalResult solveNodalAnalysis(const IpR& ipr, const pvt::BlackOilFluid& fluid,
                               const WellLift& well, double wellheadPressure,
                               const NodalControls& ctl = {});

/// 5.157 (P5): one lateral of a multi-lateral well. A lateral carries its own
/// IPR (any of the five forms, independently of the main bore and of
/// its siblings) and its own VLP bore (the same Beggs-Brill family as the
/// main wellbore). Its top opens into the main bore's bottom hole, so the
/// junction pressure - the main bore's flowing bottom-hole pressure - is the
/// lateral's wellhead back-pressure.
struct LateralSpec
{
    std::string name;
    IpR ipr;
    WellLift well;
};

/// 5.157: one lateral's operating point at the solved junction pressure.
struct LateralResult
{
    std::string name;
    double rate = 0;                 // sm3/s stock-tank oil
    double bottomHolePressure = 0;   // Pa, the lateral's own bottom hole
    double staticBottomPressure = 0; // Pa, its rate-0 column at the junction
    double holdup = 0;
    int regime = -1;
    bool flows = false;
    bool converged = false;
};

/// 5.157: the multi-lateral nodal solve. `main` carries the total rate
/// Q = sum(q_i) and the junction (main bottom-hole) pressure; `laterals`
/// holds one entry per declared lateral, in declaration order.
struct MultiLateralResult
{
    NodalResult main;
    std::vector<LateralResult> laterals;
    int iterations = 0;
    bool converged = false;
};

/// Multi-lateral nodal analysis (the Pipesim multi-lateral completion): the
/// junction pressure p_j is the fixed point of
///   F(p_j) = p_j - p_vlp_main( sum_i q_i(p_j) ),
/// where q_i(p_j) is lateral i's own IPR x VLP operating point at back-pressure
/// p_j (solveNodalAnalysis on the lateral's bore). Each q_i falls with p_j and
/// the main VLP rises with the total, so F rises and the bracket has exactly
/// one root; the solve is the same expanding-bracket + Illinois secant family
/// as the single-well nodal and the network pipe law. A lateral whose
/// reservoir cannot lift its own column against p_j contributes rate 0.
MultiLateralResult solveNodalLaterals(const pvt::BlackOilFluid& fluid,
                                      const WellLift& mainWell,
                                      double wellheadPressure,
                                      const std::vector<LateralSpec>& laterals,
                                      const NodalControls& ctl = {});

/// One nodal-analysis case parsed from a dictionary:
///   fluid { blackoil { gasGravity 0.65; oilDensity 850; gor 90;
///                      waterCut 0; temperature 340; surfaceTension 0.03; } }
///   ipr { form vogel; reservoirPressure 2.2e7; maxRate 0.006; }
///        // linear: form linear; reservoirPressure; productivityIndex
///        // jones:  form jones; reservoirPressure; deliverability; exponent
///        // jones3: form jones3; reservoirPressure; deliverability;
///        //         jonesA; jonesB
///        // transient: form transient; reservoirPressure; permeability;
///        //         porosity; thickness; viscosity; compressibility;
///        //         wellboreRadius; time; skin; formationVolumeFactor
///        //         (optional damageDiameter/damagePermeability)
///        // hvogel: form hvogel; reservoirPressure; productivityIndex;
///        //         bubblePressure
///   well { length 2400; diameter 0.062; roughness 1e-5; elevation 2200; }
///   wellheadPressure 2.5e6;
///   solve { maxIter 100; tol 1e-9; }
///   laterals { L1 { ipr { ... } well { ... } } L2 { ... } }  // 5.157, optional
/// When laterals{} is declared the case is a multi-lateral completion: the
/// main bore is a pure lift conduit, the total rate is the sum of the lateral
/// rates and the main ipr{} no longer feeds the solve (the header still
/// reports it, and the lateral lines announce the switch).
struct NodalCase
{
    pvt::BlackOilFluid fluid;
    IpR ipr;
    WellLift well;
    double wellheadPressure = 0;
    NodalControls controls;
    std::vector<LateralSpec> laterals; // 5.157: empty = the single-well case
};

NodalCase loadNodalCaseFromDict(const Dictionary& caseDict);

} // namespace cf
