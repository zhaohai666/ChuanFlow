#pragma once

#include "cf/pvt/Components.h"
#include "cf/pvt/Flash.h"

#include <string>

namespace cf
{

class Dictionary;

/// 5.481 (PVTMP): the same `cf_pvt` TP flash that prices the single-phase 3D
/// momentum/energy (§5.409/§5.480) behind the MULTIPHASE apps. VOF and
/// Euler-Euler used to declare their fluid by hand (`sigma/rho/nu` in
/// `surfaceTension{}`, `rhoG/rhoL/muG/muL` in `fluid{}`), while every 1D case
/// on the same composition flashed it. One `properties{}` block now answers
/// both phases at once:
///
///     rhoL, rhoV   phase mass densities        (flowPhaseProperties, TP flash)
///     muL,  muV    LBC phase viscosities       (flowPhaseProperties)
///     sigma        Weinaug-Katz [N/m]          (only when parachors declared)
///
/// A multiphase state is two-phase by construction: a flash that finds one
/// phase is refused, because the second phase's density and viscosity would be
/// the surviving root copied onto both lines and the two-fluid / VOF equations
/// would run on a fluid that does not have two phases there.
struct MultiphaseState
{
    bool enabled = false;
    std::string model = "liveFlash";
    scalar T = 0.0;     // K
    scalar p = 0.0;     // Pa
    scalar rhoL = 0.0;  // kg/m3
    scalar rhoV = 0.0;  // kg/m3
    scalar muL = 0.0;   // Pa s
    scalar muV = 0.0;   // Pa s
    scalar beta = 0.0;  // vapour mole fraction of the flash
    bool hasSigma = false;
    scalar sigma = 0.0; // N/m

    scalar nuL() const { return muL / rhoL; }
    scalar nuV() const { return muV / rhoV; }
};

/// Read the case-level `properties { ... }` block for the multiphase apps, or
/// return a disabled state when the case declares none (every existing case,
/// therefore every existing number). `requireSigma` demands `parachors` (VOF
/// reads sigma; Euler-Euler has no surface force and may omit it).
///
///   properties
///   {
///       model         liveFlash;
///       composition   { methane 0.4; ethane 0.3; propane 0.3; };
///       temperature   280.0;        // K
///       pressure      3.0e6;        // Pa
///       parachors     fromTable;    // or an SI list, one per component
///       flashTol      1.0e-12;      // optional
///       flashMaxIter  1000;         // optional
///   }
MultiphaseState loadMultiphaseProperties(const Dictionary& caseDict,
                                         bool requireSigma);

/// The log line the apps print when the block is present; 17 digits so a
/// checker can compare it with `chflow-pvt` digit for digit:
///   multiphase properties: model liveFlash T .. p .. rhoL .. rhoV ..
///                          muL .. muV .. beta .. sigma ..|none
std::string multiphasePropertiesReading(const MultiphaseState& s);

} // namespace cf
