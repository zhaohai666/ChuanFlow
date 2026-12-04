#pragma once

namespace cf
{

/// PIPESIM XIAO (the TULSA X-model routine) as correlation 22.
/// A near-horizontal (the +/-15 deg effective band) mechanistic model: its
/// own regime map (segregated stratified smooth/wavy, intermittent, annular,
/// dispersed bubble, single phase) dispatches a Taitel-Dukler force-balance
/// stratified arm, a Gregory-Aziz-form slug unit cell, an entrainment-power
/// annular arm and a drift bisection for dispersed bubble. This is the
/// vendor model re-derived function-by-function from the published
/// specification (formulas,
/// constants, and the declared deviations from the vendor's iteration
/// bookkeeping). All inputs and outputs are SI (Pa/m gradients, no
/// psi/ft conversion); g = 9.81 inside the model as the vendor uses it,
/// NOT the kernel-wide 9.80665.
struct XiaoOut
{
    double hl = 0;      // in-situ liquid holdup
    double fric = 0;    // Pa/m friction gradient
    double elev = 0;    // Pa/m elevation gradient (positive = uphill drop)
    double acc = 0;     // Pa/m acceleration gradient (SINGLE arm only)
    double total = 0;   // Pa/m total gradient
    int regime = 0;     // 1 LIQ 2 GAS 3 S-S 4 S-W 5 ITMI 6 ANUL 7 DBUB, 0 NA
    int status = 0;     // 0 ok, -1 out-of-domain warning (still priced),
                        // 1 the model cannot price this segment
};

/// angleDeg from horizontal, d bore m, epsR relative roughness (dimensionless
/// epsilon/D), pPa absolute pressure, vm mixture velocity, ens the no-slip
/// liquid content lambda_L, then the phase properties in SI.
XiaoOut xiaoModel(double angleDeg, double d, double epsR, double pPa,
                  double vm, double ens, double rhoL, double rhoG,
                  double muL, double muG, double sigma);

} // namespace cf
