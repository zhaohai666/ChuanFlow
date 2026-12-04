#pragma once

#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// Pure-component vapour-pressure correlations -- the closed forms behind
/// Multiflash's models::PsatCorrelations family (Wagner / ExtendedAntoine /
/// IAPWS,the vendor PVT model's keyword list). Both return Pa at T [K]; the published
/// coefficient sets stay in their native units inside each function.

/// Antoine (1888) in the NIST-transcription form, coefficients fitted to
/// log10(P [mmHg]) = A - B / (T[degC] + C):
///   water, 1..100 degC:   A 8.07131  B 1730.63   C 233.426
///   water, 99..374 degC:  A 8.14019  B 1810.94   C 244.485
/// T [K] is converted to degC internally; result converted mmHg -> Pa.
scalar antoinePsat(scalar T, scalar A, scalar B, scalar C);

/// Wagner (1973) form in the IAPWS-92 supplementary release transcription
/// (Eq. 1, with the tau^7.5 arm a6):
///   ln(P/Pc) = (Tc/T) (a1 tau + a2 tau^1.5 + a3 tau^3
///                      + a4 tau^3.5 + a5 tau^4 + a6 tau^7.5)
///   tau = 1 - T/Tc
/// For water: a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411,
/// -15.9618719, 1.80122502), Tc = 647.096 K, Pc = 22.064e6 Pa; it reproduces
/// the IAPWS verification table: 611.657 Pa at 273.16 K and 101325 Pa at
/// 373.1243 K (normal boiling point).
scalar wagnerPsat(scalar T, scalar Tc, scalar Pc,
                  scalar a1, scalar a2, scalar a3, scalar a4, scalar a5,
                  scalar a6);

} // namespace cf::pvt
