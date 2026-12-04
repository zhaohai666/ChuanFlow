#pragma once

#include <vector>

#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.294: truncated virial equation of state,
///   Z = 1 + B/V + C/V^2,   B' = B/(R T),   Z = 1 + B' p + ...
/// with the second coefficient from Tsonopoulos (1974):
///   B0 = 0.083 - 0.422 / Tr^1.6
///   B1 = 0.139 - 0.172 / Tr^4.2
///   B  = (R Tc / Pc) (B0 + omega B1 + B2),  B2 declared per component
///        (0 = pure non-polar Tsonopoulos, bit-identical to the closed form)
/// The virial series is a density expansion: the low-pressure limit Z -> 1
/// is exact by construction, and Z(p) follows from the pressure series
///   Z = 1 + (B/RT) p + ((C - B^2)/RT^2) p^2
/// truncated at the declared order.

struct VirialComponent
{
    scalar B = 0;   // m3/mol
    scalar Bp = 0;  // B/(R T), 1/Pa
    scalar B0 = 0, B1 = 0, B2 = 0;
};

struct VirialState
{
    std::vector<VirialComponent> perComponent;
    scalar Bmix = 0;  // linear-in-x blend of the declared B_i
    scalar Z = 0;     // at the declared T, p
    scalar v = 0;     // m3/mol from the truncated pressure series
    scalar rho = 0;   // kg/m3
};

/// B(T) for one component from the published Tsonopoulos closed form.
VirialComponent virialCoefficient(const Component& c, scalar T, scalar B2 = 0.0);

/// Mixture state at (T, p) using the linear (Kay-type) blend of the per-
/// component B and a declared C (0 = two-term truncation).
VirialState virialState(const Mixture& mix, scalar T, scalar p, scalar Cmix = 0.0);

} // namespace cf::pvt
