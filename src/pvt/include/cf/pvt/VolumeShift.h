#pragma once

#include <vector>

#include "cf/pvt/PengRobinson.h"

namespace cf::pvt
{

/// 5.297: Peneloux / Salis volume translation. The translated EOS pressure
/// is p = P_EoS(v + c_mix) with c_mix = sum_i x_i c_i (linear blend); the
/// fugacity coefficient shifts by exp(-c_i p / RT), so at fixed (T, p) the
/// ratio phi_i^L / phi_i^V is unchanged and the pure-component saturation
/// pressure is bit-identical to the unshifted EOS. The translation is an
/// opt-in echo on top of the PR state.

struct VolumeShiftResult
{
    scalar cMix = 0;              // m3/mol
    scalar vShifted = 0;          // m3/mol
    scalar rhoShifted = 0;        // kg/m3
    std::vector<scalar> lnPhiShifted;
    scalar gibbsShifted = 0;
};

VolumeShiftResult volumeShift(const EosState& eos, const Mixture& mix,
                              scalar T, scalar p,
                              const std::vector<scalar>& c);

/// Zudkevitch & Joffe (1970): the translation that forces an unshifted cubic
/// EoS through the experimental critical volume. The EoS critical volume is
/// fixed at Omega_c·R·Tc/Pc (PR 0.3074, SRK 1/3), the experimental one at
/// Zc_exp·R·Tc/Pc, so the per-component shift is the difference:
/// c_i = (Omega_c - Zc_i)·R·Tc_i/Pc_i (with the app's p = P_EoS(v + c) sign).
/// Every component must declare criticalCompressibility; a missing one is a
/// fatal error rather than a silent fallback.
std::vector<scalar> zudkevitchJoffeC(const Mixture& mix, scalar omegaC);

} // namespace cf::pvt
