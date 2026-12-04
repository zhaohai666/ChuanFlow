#pragma once

#include <vector>

#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// Hankinson & Thomson (1979, AIChE J. 25:653) COSTALD saturated-liquid
/// volume -- the correlation Multiflash carries as
/// models::HankinsonThomsonRhoSatCorrelation (the vendor PVT model's keyword list).
/// The API is SI; the published constants are dimensionless in Tr.
///
///   Vs / V* = Vr0 (1 - omegaSrK Vr1)
///   Vr0 = 1 + a1 (1-Tr)^(1/3) + a2 (1-Tr)^(2/3) + a3 (1-Tr) + a4 (1-Tr)^(4/3)
///   Vr1 = (b1 + b2 Tr + b3 Tr^2 + b4 Tr^3) / (Tr - 1.00001)
///   a = (-1.52816, 1.43907, -0.81446, 0.190454)
///   b = (-0.296123, 0.386914, -0.0427258, -0.0480645)
/// valid 0.25 < Tr < 0.95 (Vr0) / < 1 (Vr1). omegaSrK is the SRK acentric
/// factor (the tabulated COSTALD constant); V* the characteristic volume
/// [m3/mol] (tabulated, ~Vc).

struct CostaldResult
{
    scalar Vr0 = 0;
    scalar Vr1 = 0;
    scalar Vs = 0; // m3/mol saturated liquid volume
};

/// Pure-component COSTALD saturated volume at T [K].
CostaldResult costaldSaturatedVolume(scalar T, scalar Tc, scalar omegaSrK,
                                     scalar Vstar);

/// Mixture COSTALD with the published corresponding-states mixing rules
/// (kij = 0, so Tc,ij = sqrt(Tc_i Tc_j)):
///   V*m  = (1/4) sum xi V*i + (3/4) (sum xi V*i^(2/3))(sum xi V*i^(1/3))
///   Tcm  = sum_i sum_j xi xj (V*i V*j)^(1/2) Tc,ij / (2 V*m)
///   omegam = sum xi omega_i
///   Vs   = V*m Vr0(T/Tcm) (1 - omegam Vr1(T/Tcm))
/// xs need not be normalised (normalised internally); all arrays equal length.
CostaldResult costaldMixture(scalar T, const std::vector<scalar>& xs,
                             const std::vector<scalar>& Tcs,
                             const std::vector<scalar>& omegaSrKs,
                             const std::vector<scalar>& Vstars);

} // namespace cf::pvt
