#pragma once

#include <string>

#include "cf/common/Labels.h"

namespace cf
{

/// Wall-layer constants shared by the turbulence models and their tests.
namespace turb
{
inline constexpr scalar kappa = 0.41;   // von Karman constant
inline constexpr scalar logE = 9.8;     // log-law roughness constant, u+ = ln(E y+)/kappa
/// Spalding's intercept: the additive constant of u+ = ln(y+)/kappa + C.
inline constexpr scalar spaldingC = 5.5676;
} // namespace turb

/// Spalding's full-range law of the wall, written the way Spalding wrote it -
/// y+ as an explicit function of u+:
///   y+ = u+ + e^(-k C) [e^(k u+) - 1 - k u+ - (k u+)^2/2 - (k u+)^3/6]
/// It tends to y+ = u+ in the viscous sublayer and to the log law
/// u+ = ln(y+)/kappa + C for large u+, so one formula serves both resolved
/// (y+ < 1) and wall-function (y+ > 30) near-wall meshes.
scalar spaldingYPlus(scalar uPlus);

/// u+ at the given y+: the inverse of Spalding's law (bisection, since the
/// relation is strictly increasing).
scalar lawOfWall(scalar yPlus);

/// State of the wall layer at the first cell centre of a wall face.
struct WallState
{
    scalar yPlus = 0;  // u_tau y / nu
    scalar uTau = 0;   // friction velocity, sqrt(tau_wall/rho)
    scalar nut = 0;    // eddy viscosity at the wall face, u_tau y / u_parallel - nu
};

/// Invert the law of the wall: find u_tau > 0 with
///   uParallel = u_tau u+(u_tau y / nu)
/// Rather than invert the law and then invert again, the two relations are
/// combined into one monotone equation for u+:
///   u+ y+(u+) = uParallel y / nu
/// whose root gives u_tau = uParallel/u+ and y+ = uParallel y/(nu u+). In the
/// viscous limit y+ = u+ makes it u_parallel = u_tau^2 y/nu, so the wall-face
/// viscosity degenerates to the molecular one and a mesh that resolves the
/// sublayer is treated as such. nut = u_tau^2 y/u_parallel - nu is then the
/// eddy viscosity that makes the momentum diffusion through the wall face
/// equal to the prescribed shear.
/// Zero tangential speed, zero distance or zero viscosity give the trivial
/// state (no shear to report).
WallState wallState(scalar uParallel, scalar y, scalar nu);

/// 5.659 (P1-10): wall-function family selector.
///   standard  - Spalding all-y+ composite (the historical default)
///   enhanced  - Reichardt composite law blending viscous sublayer and log layer
///   scalable  - log law clipped at y+_limit = 11.06 so coarse/resolved cells
///               cannot drive the log argument to the viscous limit
///   nonEquilibrium - Launder-Spalding non-equilibrium wall function: the
///               friction velocity is anchored on the wall-cell TKE through
///               u_star = Cmu^{1/4} sqrt(k), the log-layer shear is
///               tau_w/rho = kappa u_star U / ln(E y_star) with
///               y_star = u_star y / nu, and a y_star <= 11.225 cell falls
///               back to the viscous Spalding state.
enum class WallFamily { Standard, Enhanced, Scalable, NonEquilibrium };
WallFamily parseWallFamily(const std::string& word);
const char* wallFamilyName(WallFamily f);
scalar reichardtUPlus(scalar yPlus);
WallState wallStateWith(scalar uParallel, scalar y, scalar nu, WallFamily family);
WallState wallStateNonEquilibrium(scalar uParallel, scalar y, scalar nu,
                                  scalar kCell);

/// Jayatilleke's thermal log-layer resistance P (dimensionless): the additive
/// intercept the temperature log law carries when the molecular Prandtl number
/// differs from the turbulent one. Zero at Pr = Prt (the Reynolds analogy
/// holds exactly), positive for Pr > Prt (the thermal sublayer is thinner than
/// the momentum one - more resistance), negative below.
scalar jayatillekeP(scalar Pr, scalar Prt);

/// Thickness y+_T of the thermal sublayer: the root of
///   Pr y+ = Prt/kappa ln(E y+) + Prt P
/// on the branch where the linear term overtakes the log (the residual
/// decreases to a minimum at y+ = Prt/(kappa Pr) and rises from there, so the
/// root is bracketed upward from that minimum and bisected).
scalar thermalSublayerYPlus(scalar Pr, scalar Prt);

/// T+ at the given y+ on the two-branch thermal law of the wall:
///   T+ = Pr y+                        y+ <= y+_T  (conductive sublayer)
///   T+ = Prt/kappa ln(E y+) + Prt P   y+ >  y+_T  (turbulent log region)
/// continuous at the switch by construction of y+_T. In the sublayer limit the
/// wall diffusivity u_tau y/T+ = nu/Pr is exactly the molecular one, so the
/// law degenerates to plain conduction on a sublayer-resolving mesh.
scalar thermalTPlus(scalar yPlus, scalar Pr, scalar Prt, scalar yPlusSublayer);

} // namespace cf
