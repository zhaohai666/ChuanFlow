#pragma once

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// Batch-10 (low priority, flow assurance): the de Waard & Milliams (1975)
/// CO2 corrosion rate of carbon steel — the public closed form PIPESIM's
/// corrosion RATE profile is built on (the
/// kernel's §5.159 corrosion{} only grades partial pressures against
/// declared bands; the RATE was missing).
///
///   log10(V_cr [mm/yr]) = 7.28 - 1720 / T[K] + 0.62 * log10(pCO2 [bar])
///
/// The three constants (7.28, 1720 K, 0.62) are the published de Waard-
/// Milliams values, nothing is fitted or invented. pCO2 is taken in the
/// kernel's SI unit (Pa) and converted to bar (1 bar = 1e5 Pa) inside; T is
/// kelvin. V rises with both T and pCO2 and is positive for any physical
/// input.
///
/// HONEST SCOPE: the later de Waard (1995) velocity / pH / protective-scale
/// corrections differ in coefficient between publications and the vendor's
/// specific arm is not statically recoverable, so they are NOT baked in here.
/// The optional velocity arm below takes the correction EXPONENT and
/// REFERENCE VELOCITY as declared inputs (the case owns the coefficient), so
/// no vendor constant is fabricated; with exponent 0 it is the 1975 base form.
scalar deWaardCo2CorrosionRate(scalar T, scalar pCo2Pa);

/// The 1975 base rate with a declared power-law velocity correction:
///   log10(V_corr) = log10(V_1975) + velExponent * log10(velocity / velRef)
/// velocity, velRef > 0 (m/s); velExponent >= 0. velExponent == 0 reproduces
/// the base form bit-for-bit.
scalar deWaardCo2CorrosionRate(scalar T, scalar pCo2Pa, scalar velocity,
                               scalar velExponent, scalar velRef);

} // namespace cf::pvt
