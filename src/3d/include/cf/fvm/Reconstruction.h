#pragma once

#include <string>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{
namespace reconstruction
{

/// Slope limiter family for MUSCL face reconstruction. Every limiter reduces
/// to the exact slope on a linear field (both one-sided slopes equal) and is
/// TVD: the limited slope never exceeds the magnitude of the downwind slope.
enum class Limiter
{
    Minmod,   ///< min(|s1|,|s2|) -- the most diffusive, always TVD
    VanLeer,  ///< harmonic mean of the two slopes
    MC,       ///< monotonized central: minmod(2s1, 2s2, (s1+s2)/2)
    Superbee  ///< max(min(2s1,s2), min(s1,2s2))
};

/// Parse a limiter name; cfFatals on anything unknown.
Limiter parseLimiter(const std::string& name);
const char* limiterName(Limiter limiter);

/// Limiter function phi(r) in the audit's ratio form:
///   vanLeer(r)  = r <= 0 ? 0 : 2r/(1+r)
///   MC(r)       = r <= 0 ? 0 : min(2r, 0.5*(1+r), 2)
///   minmod(r)   = r <= 0 ? 0 : min(r, 1)
///   superbee(r) = r <= 0 ? 0 : max(min(2r,1), min(r,2))
/// phi(1) = 1 for every limiter, which is what makes linear fields exact.
scalar limiterPhi(scalar r, Limiter limiter);

/// Limited slope from three consecutive cell values along the flow direction:
///   a = far-upwind cell value, b = upwind cell value, c = downwind cell value.
/// The upwind-biased slope is s1 = b - a (the projected cell gradient gP*dx)
/// and the downwind slope is s2 = c - b (the face slope gC*L). The ratio
/// r = s2/s1 is exactly the audit's rP = gC/gP, so the returned value
/// phi(r)*s1 is the audit's limited slope phi(rP)*gP in discretised form.
/// Returns 0 when the values are not monotone (a sign change or a flat).
scalar limitedSlope(scalar a, scalar b, scalar c, Limiter limiter);

/// First-order upwind face values (reconstruction `none`): each face takes the
/// value of the cell it is upwind of; boundary faces use the owner value.
Field<scalar> upwindFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                               const Field<scalar>& phi);

/// MUSCL second-order face values. For every internal face the upwind cell's
/// slope is limited with `limiter` and extrapolated to the face centre along
/// the owner-neighbour centre line; the result is clamped to the values of the
/// two cells sharing the face, so it is bounded on discontinuities. Boundary
/// faces use the owner (zeroGradient). Pure function: it never touches
/// fvMatrix or any equation assembly.
Field<scalar> musclFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                              const Field<scalar>& phi, Limiter limiter);

/// 5.495: canonical convection-scheme word helpers. The two-point family
/// (upwind / linear / blend) is assembled once; the high-order family
/// (minmod / vanLeer / MC / superbee / quick / nvd / weno) is a deferred
/// correction that must be re-assembled against the current iterate. QUICK /
/// NVD / WENO are accepted in either the conventional upper case or lower
/// case; canonicalDivScheme maps them to "quick" / "nvd" / "weno".
std::string canonicalDivScheme(const std::string& scheme);
bool isLimitedDivScheme(const std::string& scheme);
bool isDeferredDivScheme(const std::string& scheme);
bool isKnownDivScheme(const std::string& scheme);

/// 5.495: QUICK (Leonard 1979) quadratic upstream face values. For an internal
/// face the upwind cell U, its upstream neighbour UU and the downwind cell D
/// define a quadratic in the arc-length coordinate along the flow direction,
/// evaluated at the face centre:
///   T_f = L_UU(x_f) T_UU + L_U(x_f) T_U + L_D(x_f) T_D
/// (weights 3/8, 6/8, -1/8 on a uniform mesh, exact for any quadratic field
/// on any line-stencil geometry). At the domain inflow where UU is missing the
/// ghost cell is the linear extrapolation T_UU = 2 T_U - T_D at x_UU = 2 x_U
/// - x_D, which keeps linear fields exact and degrades the closure to first
/// order there. Boundary faces take the owner value (upwind).
Field<scalar> quickFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                              const Field<scalar>& phi);

/// 5.495: NVD (normalized variable diagram) face values. Normalize the
/// far-upstream / upwind / downwind values as
///   c = (T_U - T_UU) / (T_D - T_UU)
/// and take the SMART curve (Gaskell & Lau 1988; Leonard 1988)
///   F(c) = min(3 c, 0.75 c + 0.375, 1)      for 0 < c < 1
///   F(c) = c                                otherwise (upwind, bounded)
/// giving T_f = T_UU + F(c) (T_D - T_UU). On a uniform stencil a linear field
/// has c = 0.5 and F = 0.75, i.e. the exact midpoint; F(c) lies in [c, 1] for
/// 0 < c < 1 so T_f stays between the upwind and downwind values, and at
/// extrema (c outside (0,1)) the scheme reverts to upwind. Missing UU uses
/// the same linear ghost as QUICK. Degenerate T_D == T_UU falls back to upwind.
Field<scalar> nvdFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                            const Field<scalar>& phi);

/// 5.495: WENO5 (Jiang & Shu 1996) face values along the flow line stencil.
/// Five cells UUU, UU, U, D, DD define the three quadratic candidate
/// reconstructions at the face centre on the sub-stencils {UUU,UU,U},
/// {UU,U,D}, {U,D,DD} with the optimal linear weights (0.1, 0.6, 0.3) and the
/// Jiang-Shu smoothness indicators beta_k = h int (p_k')^2 dx +
/// h^3 int (p_k'')^2 dx in the local coordinate (h = half the candidate
/// stencil span); nonlinear weights alpha_k = d_k / (eps + beta_k)^2. Linear
/// and quadratic fields are reproduced exactly (all candidate quadratics
/// coincide); smooth fields get the fifth-order weighted stencil while a
/// discontinuity is biased away from the non-smooth sub-stencils. Missing
/// outer cells use linear ghost extrapolation (2 T - T_neighbour at the
/// mirror position), which keeps the linear closure at domain boundaries.
Field<scalar> wenoFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                             const Field<scalar>& phi, scalar epsilon = 1e-6);

} // namespace reconstruction
} // namespace cf
