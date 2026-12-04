#pragma once

namespace cf
{

/// A subsurface beam (sucker-rod) pump with the three correction arms the
/// API sizing literature charges against the swept volume: the rod-string
/// elastic stretch (Hooke, the same statement the rod-pump card makes in
/// 5.90), the gas-interference factor (the fraction of the intake charge
/// that is free gas, which has to be re-compressed from intake to
/// discharge before the standing valve opens), and the plunger/valve slip
/// line (the Stokes backflow proportional to the differential). Each arm
/// is an independent multiplicative factor on the swept volume, and each
/// is off until its own data is declared -- a case that does not declare
/// any of the three arms is the bare kinematic pump, byte-identical to
/// the swept-volume formula alone.
///
/// The displacement closed form is the same as the rod pump's:
///     Q_th = (pi/4) D^2 S N
/// with D the plunger diameter, S the stroke and N the strokes per second
/// (strokesPerMinute / 60). The three correction arms multiply it:
///     Q_net = Q_th * E_elastic * E_gas * E_slip,
/// with
///     E_elastic = (S - delta) / S,  delta = dp A_p L / (A_r E),
///     E_gas     = 1 - phi (1 - (p_i / p_d)^(1/n)),
///     E_slip    = max(1 - q_slip / Q_th, 0),  q_slip = k_s dp.
/// The gas factor is the standard API "gas interference" closed form: the
/// free gas occupying the fraction phi of the intake charge is compressed
/// polytropically from p_i to p_d before the discharge valve opens, so
/// the volume lost per stroke is phi V (1 - (p_i/p_d)^(1/n)). The slip
/// line is the same Poiseuille form the PCP carries in 5.140 -- a
/// laminar annulus whose rate is linear in the differential.
///
/// The hydraulic power is the product the machine actually delivers to
/// the fluid, q_net * dp -- the same convention as the PCP.
struct BeamPump
{
    double plungerDiameter = 0;   // m, barrel bore (A_p)
    double strokeLength = 0;      // m, polished-rod stroke S
    double strokesPerMinute = 0;  // spm
    double rodDiameter = 0;       // m, rod string gauge (A_r)
    double rodLength = 0;         // m, pump setting depth L
    double youngModulus = 0;      // Pa, rod string E
    double fluidDensity = 0;      // kg/m3
    double intakePressure = 0;    // Pa abs, the intake side
    double dischargePressure = 0; // Pa abs, the discharge side
    // Correction arms -- each off until its own data is declared.
    double freeGasFraction = 0;   // phi, [0,1); fraction of intake charge
                                  // that is free gas
    double gasExponent = 0;       // n, polytropic exponent of the free
                                  // gas (required when phi > 0)
    double slipPerPressure = 0;   // m3/s per Pa of backflow through the
                                  // plunger/valve clearance (Stokes line)
};

enum class BeamPumpState
{
    pumping = 0,
    noLoad = 1,   // dp <= 0: the machine strokes but lifts nothing
    stalled = 2,  // net rate is zero at a positive rise
};

struct BeamPumpCard
{
    BeamPumpState state = BeamPumpState::pumping;
    double plungerArea = 0;         // A_p, m2
    double sweptRate = 0;           // Q_th, m3/s
    double pressureRise = 0;        // the (clamped) dp it is priced at, Pa
    double stretch = 0;             // delta, m (0 in NO-LOAD)
    double effectiveStroke = 0;     // S - delta, m (clamped)
    double elasticFactor = 1;       // S_eff / S
    double gasFactor = 1;           // 1 - phi (1 - (p_i/p_d)^(1/n))
    double slipRate = 0;            // k_s dp, m3/s (0 in NO-LOAD)
    double slipFactor = 1;          // 1 - q_slip / Q_th, clamped to [0,1]
    double volumetricEfficiency = 1;// E_elastic * E_gas * E_slip
    double netRate = 0;             // Q_th * EV, m3/s
    double massRate = 0;            // rho * Q_net, kg/s
    double hydraulicPower = 0;      // Q_net * dp, W (0 in NO-LOAD)
};

BeamPumpCard beamPumpCardOf(const BeamPump& pump);

} // namespace cf
