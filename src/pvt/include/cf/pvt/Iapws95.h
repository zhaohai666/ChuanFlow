#pragma once

#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.297: IAPWS-95 Helmholtz-energy engine. The kernel implements the
/// published IAPWS-95 functional form (Wagner & Pruss 2002) -- ideal part
///   alpha^0 = ln delta + sum_i n_i tau^J_i
/// and residual part
///   alpha^r = sum_i n_i delta^d_i tau^t_i
///           + sum_i n_i delta^d_i tau^t_i exp(-delta^l_i)
/// with pressure p = rho R T (1 + delta alpha^r_delta) and the ideal-gas
/// limit Z -> 1 as delta -> 0 by construction. Following the no-tabulated-
/// data paradigm (5.203), every coefficient is declared in the case; the
/// official IAPWS-95 check points reproduce when the case declares the
/// published Region-1 / Region-2 coefficients.

struct Iapws95Fluid
{
    std::vector<double> idealN;
    std::vector<double> idealJ;
    std::vector<double> resN;
    std::vector<double> resD;
    std::vector<double> resT;
    std::vector<double> resL; // 0 = polynomial, >0 = exponential gate
};

/// Pressure (Pa) at molar density rho (mol/m3), T (K).
scalar iapws95Pressure(const Iapws95Fluid& f, scalar T, scalar rho);

/// Solve rho at (T, p) by Newton; residual and iteration count are the
/// convergence witness.
scalar iapws95Density(const Iapws95Fluid& f, scalar T, scalar p,
                      double& residual, int& iterations, bool& converged);

Iapws95Fluid loadIapws95Fluid(const Dictionary& id);

} // namespace cf::pvt
