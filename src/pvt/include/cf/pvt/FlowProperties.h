#pragma once

#include "cf/pvt/Components.h"
#include "cf/pvt/Flash.h"
#include "cf/pvt/Viscosity.h"

#include <string>
#include <vector>

namespace cf::pvt
{

/// 5.409 (T14, §11): the property pair a flow solver needs from a composition,
/// in one call.
///
/// The README has claimed a "unified PVT" since `cf_pvt` existed, and §10's
/// ④-d measured how much of that was true: `pvt::` appeared 24 times under
/// `src/1d` against 4 times under `src/3d` + `src/coupling` (all four in one VOF
/// surface-tension hook). So every 3D case ran on a `nu` typed into the case
/// file, and every coupled 1D <-> 3D case ran on a `phases{ rhoL; muL; ... }`
/// typed by the same hand, while the 1D network flashed the very same fluid. Two
/// halves of one simulation were allowed to disagree about what the fluid weighs,
/// and nothing in the build would notice.
///
/// This is the single place that answers "what are the density and viscosity of
/// the phases of this feed at this state", stated the way `chflow-pvt`'s report
/// already computes it -- `tpFlash` for the phase mass densities, then LBC
/// residual viscosity per phase with the molar volume taken as that phase's own
/// M/rho, and the critical volumes either declared or the PR-Zc estimate
/// 0.3074 R Tc / Pc. Bit-identical by construction, because there is now one
/// implementation, not a copy in each app.
struct FlowPhaseProperties
{
    scalar rhoL = 0.0;      // kg/m3, liquid phase at the flashed composition
    scalar rhoV = 0.0;      // kg/m3, vapour phase
    scalar muL = 0.0;       // Pa s, LBC residual viscosity of the liquid
    scalar muV = 0.0;       // Pa s
    scalar molarMassL = 0.0; // kg/mol
    scalar molarMassV = 0.0; // kg/mol
    scalar beta = 0.0;      // vapour fraction, mole basis
    bool singlePhase = false;
    bool converged = false;
    int iterations = 0;
    std::string message;
};

/// Critical volumes (m3/mol, feed order). An empty list keeps the historical
/// PR-Zc estimate, so a case that declares nothing gets the same number
/// `chflow-pvt` prints for the same case.
FlowPhaseProperties flowPhaseProperties(const Mixture& feed, scalar T, scalar p,
                                        const FlashControls& controls = FlashControls{},
                                        const std::vector<scalar>& criticalVolumes = {});

/// kg/m3 -> the kinematic viscosity a transport solver consumes. Refuses the
/// nonsense combinations loudly: a zero density means the phase is not there, and
/// a solver running on nu = 0 is not inviscid, it is broken.
scalar kinematicViscosity(scalar mu, scalar rho, const std::string& what);

} // namespace cf::pvt
