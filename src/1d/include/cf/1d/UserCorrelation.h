#pragma once

#include <string>

namespace cf
{

/// 5.270 (batch I3): the USER correlation plug-in surface. The steady network
/// accepts `correlation userN;` (N = 1..40) on a marched black-oil pipe, and
/// the library that prices it is named by `correlationLibrary "path";` on the
/// same pipe. The library is a shared object exporting ONE C symbol:
///
///     double cfUserHoldup(const CfUserCorrelationIn* in);
///
/// returning the liquid holdup (liquid volume fraction) for the segment. The
/// kernel hands it the local SI state it would have priced its own laws with;
/// the returned number is clamped to [0, 1] and a non-finite return is a
/// fatal error (a plug-in that cannot answer is a broken declaration, not a
/// flow regime).
///
/// The signature is a C ABI on purpose: a user writes plain C (or
/// extern "C" C++), no ChuanFlow headers, no name mangling. The struct is
/// fixed-layout and versioned by field order; new fields may only be APPENDED.
struct CfUserCorrelationIn
{
    double rhoL;       // kg/m3, in-situ liquid density
    double rhoG;       // kg/m3, in-situ gas density
    double muL;        // Pa s, liquid viscosity
    double muG;        // Pa s, gas viscosity
    double sigma;      // N/m, surface tension
    double vsl;        // m/s, superficial liquid velocity
    double vsg;        // m/s, superficial gas velocity
    double pPa;        // Pa, absolute pressure
    double diameter;   // m
    double roughness;  // m
    double lambda;     // no-slip liquid content vsl/(vsl+vsg)
    double sinTheta;   // signed elevation ratio of the flow direction
};

/// The exported symbol's type, as the kernel calls it.
using CfUserHoldupFn = double (*)(const CfUserCorrelationIn*);

/// Load (once per path, cached) a user correlation library and resolve its
/// `cfUserHoldup` symbol. A path that cannot be opened, or an object that
/// does not export the symbol with the right signature, is a fatal error at
/// PARSE time - never a silent fallback to a shipped law.
CfUserHoldupFn cfUserCorrelationLoad(const std::string& path);

} // namespace cf
