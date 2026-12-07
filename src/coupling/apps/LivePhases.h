#pragma once

#include "cf/coupling/CoupledNetwork.h"

namespace cf
{
class Dictionary;
}

namespace cf::coupling
{

/// 5.409 (T14, §11): let a coupled 1D <-> 3D case ask `cf_pvt` for its phase
/// properties instead of typing them.
///
/// `readPhases` takes `rhoL / rhoG / muL / muG` as numbers, which is fine as a
/// interface and dangerous as a practice: the 1D network on the other side of the
/// interface has been flashing the same fluid all along, so the two halves of one
/// simulation were free to disagree about what the gas weighs, and nothing in the
/// build would notice. This turns the declaration into a state:
///
///     phases
///     {
///         rhoL 850; rhoG 60; muL 5e-4; muG 1e-5;   // still honoured as the
///                                                  // fallback and the reference
///         pvt
///         {
///             composition { methane 0.7; propane 0.3; };
///             temperature 320.0;                    // K
///             pressure    8.0e6;                    // Pa
///             criticalVolumes (...);                // optional, m3/mol
///         };
///     };
///
/// With `pvt{}` present the four numbers are overwritten by the flash, in the
/// same call the 3D block and the 1D line make (`flowPhaseProperties`), so the
/// interface cannot be fed two different fluids. Without it nothing changes --
/// every registered coupled case keeps its exact numbers.
///
/// A state that does not carry two phases is refused rather than degraded: a
/// coupled block whose gas density came back as zero would price an interface that
/// is not there.
void applyLivePvt(PhaseConfig& phases, const Dictionary& detailDict);

} // namespace cf::coupling
