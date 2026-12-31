#pragma once
// Shared valve-schedule evaluators (5.736 TFVALVE).
//
// Both transient kernels price a pipe valve the same way: a dimensionless
// loss coefficient K(t) that either follows the single-cycle close/open
// ramps or a piecewise-linear multi-segment event table, and enters the
// momentum row as the concentrated form loss
//     dp_valve = K(t) * rho * |q| * q / (2 A^2)   (= K * rho * |u| * u / 2)
// The two helpers below were the transient.cpp file-local evaluators; they
// moved here verbatim so the two-fluid kernel (5.736) and the network
// transient share one schedule semantics. Moving code, not changing it:
// every transient case answers bit for bit as before.

#include <algorithm>
#include <cmath>
#include <cf/1d/Transient.h>

namespace cf {

/// The loss coefficient K at time t of the single-cycle valve schedule:
/// K = kOpen before the close ramp, ramps linearly to kClosed over
/// [closeStart, closeEnd), holds kClosed, ramps back to kOpen over
/// [openStart, openEnd) and holds kOpen after. closeStart < 0 disables the
/// schedule (constant kOpen). Continuous in t.
inline double valveKAt(double kOpen, double kClosed,
                       double cs, double ce, double os, double oe, double t)
{
    if (cs < 0) return kOpen;
    if (t < cs) return kOpen;
    if (t < ce) return kOpen + (t - cs) / (ce - cs) * (kClosed - kOpen);
    if (os < 0 || t < os) return kClosed;
    if (t < oe) return kClosed + (t - os) / (oe - os) * (kOpen - kClosed);
    return kOpen;
}

/// The value at time t of a piecewise-linear event table: times ascending,
/// EQUAL ADJACENT TIMES ARE A STEP (the value jumps from the earlier point's
/// to the later point's at that instant), before the first event the first
/// value holds and after the last the last value holds. One helper for both
/// the valve's K(t) and a source's rate(t): binary search the upper bound of
/// t, then interpolate the segment it closes. At a step instant the AFTER
/// value is taken -- the jump happens at the instant itself -- so a schedule
/// evaluated at the implicit new time answers for the state the step runs
/// in. The table is validated at load time (non-empty, t >= 0, ascending),
/// so the search below has a front and a back to stand on.
inline double eventTableAt(const std::vector<double>& ts,
                           const std::vector<double>& vs, double t)
{
    if (t < ts.front()) return vs.front();
    if (t >= ts.back()) return vs.back();
    const std::size_t hi = static_cast<std::size_t>(
        std::upper_bound(ts.begin(), ts.end(), t) - ts.begin());
    const std::size_t lo = hi - 1;
    const double span = ts[hi] - ts[lo];
    if (!(span > 0)) return vs[hi]; // t landed exactly on a step: after value
    return vs[lo] + (t - ts[lo]) / span * (vs[hi] - vs[lo]);
}

} // namespace cf
