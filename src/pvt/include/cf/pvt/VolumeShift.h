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

/// 5.471 (PVT): TEMPERATURE-dependent volume translation arms, opt-in.
/// The linear form c_i(T) = c0_i + c1_i (T - tRef) is the published shape of
/// Ungerer & Batut, Revue de l'Institut Francais du Petrole 52(6):609-623
/// (1997), eqs. (6)-(7): c(T) = [v(Tref, Pref) - MW/rho_ref] + (0.023 -
/// 0.00056 MW)(T - Tref) in cm3/mol (open access, HAL hal-02079140) - i.e. a
/// constant Peneloux anchor plus a linear temperature arm whose coefficients
/// are DECLARED here, never embedded. The table-driven arm (piecewise linear
/// through declared (T, c) nodes, no extrapolation) is the PSRK/VTPR data
/// convention documented by DDBST "DDB Regression Pure" section 10 (volume
/// translation c(T) fitted as DIPPR105/DIPPR116/Polynomial in T).
/// Boundary recorded honestly: Privat & Jaubert, Fluid Phase Equilibria 567
/// (2023) 113697, argue T-dependent c breaks thermodynamic consistency of the
/// covolume limit; the translation read-out here stays exactly the 5.297 one
/// (v' = v - sum x_i c_i(T), lnPhi shift by c_i(T) p/(R T)), which is
/// VLE-invariant AT FIXED T because c(T) is constant along an isotherm.
/// linearShiftC: c1 must be finite; c0[i] + c1[i] (T - tRef) in double
/// operation order reproduced by the checker.
std::vector<scalar> linearShiftC(scalar T, scalar tRef,
                                 const std::vector<scalar>& c0,
                                 const std::vector<scalar>& c1);

/// tableShiftC: Ts strictly increasing (>= 2 nodes), one c row per component
/// with one value per node, T inside [Ts.front(), Ts.back()] (outside is a
/// loud rejection, never a silent extrapolation). Between nodes the value is
/// the linear blend; AT a node the declared value is returned bit-for-bit.
std::vector<scalar> tableShiftC(scalar T, const std::vector<scalar>& Ts,
                                const std::vector<std::vector<scalar>>& cs);

} // namespace cf::pvt
