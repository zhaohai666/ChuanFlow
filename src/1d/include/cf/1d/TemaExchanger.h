#pragma once

namespace cf
{

/// 5.503 (TEMARATE): a TEMA E-shell (single shell pass, segmental baffles)
/// shell-and-tube heat exchanger rated at one steady operating point.
///
/// This is the equipment-level rating that sits beside the 5.477 two-stream
/// ε-NTU kernel: where 5.477 gives the exchanger's UA directly, a TEMA
/// rating starts from the tube bundle, baffles and stream properties and
/// computes UA from the two film coefficients plus wall and fouling
/// resistances, then finds the duty the fouled, multi-pass exchanger can
/// actually transfer.
///
/// Geometry and conventions (all declared, SI):
///   do, di, L        tube outer/inner diameter and tube length (m)
///   N_t, n_p         tube count and tube passes (1 or an even number)
///   Pt, layout       pitch (m), layout angle 30 (triangular) | 45 | 90
///   Ds, N_b          shell inside diameter and number of segmental baffles
///   k_w              tube wall conductivity
///   R_fi, R_fo       tube-side / shell-side fouling resistances (m2 K/W)
///   e_t              tube inside roughness (m)
///   hotSide          "shell" or "tube": which stream runs hot
///
/// Tube side (inside tubes, flow per pass):
///   A_t = (N_t / n_p) (pi/4) di^2,  G_t = m_t / A_t,  u_t = G_t / rho_t
///   Re_t = G_t di / mu_t,  Pr_t = cp_t mu_t / k_t
///   f_t = Colebrook-White Darcy factor at (Re_t, e_t/di) (pvt kernel)
///   Nu_t = 3.66 (Re_t <= 2300), otherwise Gnielinski (1976):
///          Nu_t = (f_t/8)(Re_t-1000)Pr_t /
///                 [1 + 12.7 sqrt(f_t/8)(Pr_t^(2/3)-1)]
///   h_i = Nu_t k_t / di
///   dp_t = n_p (f_t L/di + 4) G_t^2 / (2 rho_t)
/// (the 4 counts one entrance/exit/return loss pair of four velocity heads
/// per pass, the declared Kern convention).
///
/// Shell side (Kern 1950, segmental baffles, single E shell):
///   C = Pt - do,  B = L / (N_b + 1)
///   A_s = Ds C B / Pt,  G_s = m_s / A_s,  u_s = G_s / rho_s
///   De = 4 (sqrt(3)/2 Pt^2 - pi do^2/4) / (pi do)   for layout 30
///      = 4 (Pt^2 - pi do^2/4) / (pi do)             for layout 45 or 90
///   Re_s = De G_s / mu_s,  Pr_s = cp_s mu_s / k_s
///   Nu_s = 0.36 Re_s^0.55 Pr_s^(1/3),  h_o = Nu_s k_s / De
///   f_s = exp(0.576 - 0.19 ln Re_s)
///   dp_s = f_s G_s^2 Ds (N_b + 1) / (2 rho_s De)
/// (the viscosity-ratio correction is set to 1, as declared.)
///
/// Overall coefficient based on the OUTER tube area A_o = N_t pi do L:
///   1/U_o = do/(di h_i) + do ln(do/di)/(2 k_w)
///           + R_fi (do/di) + R_fo + 1/h_o.
///
/// Duty (constant stream properties at the declared values):
///   The 1-shell-pass even-tube-pass temperature correction is the TEMA
///   Bowman-Mueller-Nagel closed form
///     F_T = sqrt(R^2+1)/(R-1) ln[(1-P)/(1-PR)] /
///           ln[(2/P-1-R+sqrt(R^2+1))/(2/P-1-R-sqrt(R^2+1))],
///   with P = (tube out - tube in)/(shell in - tube in) and
///   R = (shell in - shell out)/(tube out - tube in), evaluated stably via
///   log1p; for n_p = 1 F_T = 1 (pure counterflow). The duty solves
///     Q = U_o A_o F_T(P,R) LMTD(Q),
///   LMTD(Q) the counterflow log mean of (Th,in - Tc,out) and
///   (Th,out - Tc,in), by bracketed bisection on [0, C_min (Th,in-Tc,in)]
///   (the left residual is negative, the right positive). Outlet
///   temperatures follow from Q/C_h and Q/C_c.
struct TemaExchanger
{
    // Geometry
    double tubeOuterDiameter = 0; // do, m
    double tubeInnerDiameter = 0; // di, m, in (0, do)
    double tubeLength = 0;        // L, m
    double tubeCount = 0;         // N_t, whole number >= 1
    double tubePasses = 0;        // n_p, 1 or an even number
    double tubePitch = 0;         // Pt, m, > do
    double layoutAngle = 0;       // 30, 45 or 90
    double shellDiameter = 0;     // Ds, m
    double baffleCount = 0;       // N_b, whole number >= 1
    double wallConductivity = 0;  // k_w, W/(m K)
    double foulingTube = 0;       // R_fi, m2 K/W >= 0
    double foulingShell = 0;      // R_fo, m2 K/W >= 0
    double tubeRoughness = 0;     // e_t, m >= 0

    // Shell-side stream
    double shellMassRate = 0;     // kg/s
    double shellDensity = 0;      // kg/m3
    double shellCp = 0;           // J/(kg K)
    double shellViscosity = 0;    // Pa s
    double shellConductivity = 0; // W/(m K)
    double shellInletTemperature = 0; // K

    // Tube-side stream
    double tubeMassRate = 0;      // kg/s
    double tubeDensity = 0;       // kg/m3
    double tubeCp = 0;            // J/(kg K)
    double tubeViscosity = 0;     // Pa s
    double tubeConductivity = 0;  // W/(m K)
    double tubeInletTemperature = 0; // K

    bool hotShell = true;         // hotSide shell (true) or tube (false)
};

struct TemaExchangerSolution
{
    double duty = 0;                  // W
    double hotInletTemperature = 0;
    double hotOutletTemperature = 0;
    double coldInletTemperature = 0;
    double coldOutletTemperature = 0;
    double shellInletTemperature = 0;
    double shellOutletTemperature = 0;
    double tubeInletTemperature = 0;
    double tubeOutletTemperature = 0;
    double capacityShell = 0;         // m_s cp_s, W/K
    double capacityTube = 0;          // m_t cp_t, W/K
    double capacityMin = 0;
    double capacityMax = 0;
    double capacityRatio = 0;         // C_min / C_max
    double effectiveness = 0;         // Q / (C_min (Th,in - Tc,in))
    double lmtd = 0;                  // K
    double ft = 1;                    // TEMA temperature correction
    double pFactor = 0;               // P
    double rFactor = 0;               // R
    double overallU = 0;              // W/(m2 K), outer area basis
    double area = 0;                  // N_t pi do L, m2
    double ua = 0;                    // W/K

    // Tube side
    double tubeFlowArea = 0;          // m2 per pass
    double tubeMassFlux = 0;          // G_t, kg/(m2 s)
    double tubeVelocity = 0;          // m/s
    double tubeRe = 0;
    double tubePr = 0;
    double tubeFriction = 0;          // Darcy
    double tubeNu = 0;
    double tubeH = 0;                 // W/(m2 K)
    double tubePressureDrop = 0;      // Pa

    // Shell side
    double shellCrossArea = 0;        // A_s, m2
    double baffleSpacing = 0;         // B, m
    double shellEquivalentDiameter = 0; // De, m
    double shellMassFlux = 0;         // G_s, kg/(m2 s)
    double shellVelocity = 0;         // m/s
    double shellRe = 0;
    double shellPr = 0;
    double shellFriction = 0;         // Kern f_s
    double shellNu = 0;
    double shellH = 0;                // W/(m2 K)
    double shellPressureDrop = 0;     // Pa
};

/// TEMA temperature correction F_T for one shell pass and an even number of
/// tube passes, evaluated from P and R with the stable log1p form. Returns
/// 0 when P <= 0, R <= 0, P R >= 1 or the log argument is non-positive
/// (outside the chart's domain), and 1 for the pure-counterflow arm is
/// applied by the solver (n_p = 1) rather than here.
double temaFt(double P, double R);

/// Rate one TEMA E-shell operating point. Refused loudly: non-positive
/// geometry or stream properties, di not strictly inside (0, do), pitch not
/// above do, tube count / baffle count not a whole number >= 1, tube passes
/// neither 1 nor an even number, layout not 30/45/90, a tube bundle that
/// does not fit inside the declared shell area (N_t * cellArea > pi Ds^2/4
/// with cellArea Pt^2 sqrt(3)/2 for layout 30 and Pt^2 for 45/90), negative
/// fouling or roughness, non-positive mass rates or inlet temperatures, and
/// equal or inverted inlet temperatures (the hot inlet must sit above the
/// cold inlet).
TemaExchangerSolution temaExchangerSolve(const TemaExchanger& c);

} // namespace cf
