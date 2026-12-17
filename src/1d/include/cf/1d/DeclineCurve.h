#pragma once

#include <string>
#include <vector>

namespace cf
{

/// 5.509 (DCLARPS): Arps (1945) decline-curve production forecast.
///
/// The audit's field-level workflow row lists "production decline
/// forecasting" as missing: the tree already fits history (5.x historyMatch)
/// and optimises allocations, but it had no decline law to extrapolate a
/// well or a field to an economic limit. This element supplies the classical
/// Arps family exactly as published, with the modified-hyperbolic terminal
/// decline switch used by every reservoir-evaluation workflow, and nothing
/// empirical of our own invention.
///
/// Equations (Arps, J. J., "Analysis of Decline Curves", Trans. AIME 160,
/// 1945, pp. 228-247; SPE-945228-G):
///
///   nominal decline rate      D(t) = - (1/q) dq/dt
///   Arps law                  D(t) = Di (q / qi)^b
///   general solution          q(t) = qi (1 + b Di t)^(-1/b)
///   cumulative (b != 1)       Np(t) = qi / ((1 - b) Di)
///                                     * [1 - (q(t)/qi)^(1-b)]
///   exponential  (b = 0)      q = qi exp(-Di t),  Np = (qi - q)/Di
///   harmonic     (b = 1)      q = qi/(1 + Di t),  Np = (qi/Di) ln(qi/q)
///   instantaneous decline     D(t) = Di/(1 + b Di t)
///
/// Rate and cumulative are one closed form each, evaluated through log1p /
/// expm1 so the b -> 0 and b -> 1 limits do not lose digits; b == 0 and
/// b == 1 are still selected by exact comparison so the printed labels and
/// every closed-form reduction stay exact.
///
/// Nominal and effective decline (the same law over one declared period P):
///
///   De = 1 - (1 + b Di P)^(-1/b)  =  -expm1(-ln1p(b Di P)/b)
///   Di = ((1 - De)^(-b) - 1)/(b P) =  expm1(-b ln(1 - De))/(b P)
///   b = 0 exponential:  De = 1 - exp(-Di P),  Di = -ln(1 - De)/P
/// (the b = 1 harmonic reduction De = Di P/(1 + Di P) follows from the
/// general expression; Aucerna/Quorum Value Navigator "Choosing a Decline
/// Type" and the HSM University PET-450 lesson print the same three
/// effective-decline relations).
///
/// Terminal decline (modified hyperbolic, e.g. HSM PET-450 lesson; Arps
/// curve fitted with b then exponential at the terminal nominal rate Dmin):
/// the switch happens when D(t) reaches Dmin > 0,
///
///   t_switch = (Di/Dmin - 1)/(b Di),   q_switch = qi (1 + b Di t_switch)^(-1/b)
///            = qi (Dmin/Di)^(1/b),
///   Np_switch = Np(t_switch),
///   q(t)  = q_switch exp(-Dmin (t - t_switch))     for t > t_switch,
///   Np(t) = Np_switch + (q_switch - q(t))/Dmin.
///
/// For b = 0 the nominal decline is the constant Di, so the curve never
/// reaches a lower Dmin: declaring Dmin below Di is accepted (it is the
/// floor the modified-hyperbolic rule would impose if D could fall) but the
/// terminal arm stays off, reported as terminalActive = 0. Dmin >= Di is
/// refused: a "terminal" rate at or above the initial rate is not a switch.
///
/// Ultimate recovery to q -> 0:
///   terminal arm active:  Np_switch + q_switch/Dmin  (finite for any b)
///   no terminal, b < 1:   qi / ((1 - b) Di)
///   no terminal, b >= 1:  divergent (reported finite = 0, value 0).
///
/// Economic limit qLimit in (0, qi): the forecast stops at the first time
/// the rate reaches it: on the Arps arm, t = ((qi/qLimit)^b - 1)/(b Di)
/// (b = 0: ln(qi/qLimit)/Di), or, when the limit lies below q_switch on the
/// terminal arm, t = t_switch + ln(q_switch/qLimit)/Dmin; Np to that time
/// is the economic-limit cumulative (the classical "reserves" number).
struct ArpsForecast
{
    double qi = 0;        // initial producing rate (unit of volume per time)
    double b = 0;         // hyperbolic exponent, >= 0 (0 exp, 1 harmonic)
    bool hasDi = false;   // initial nominal decline rate declared: di > 0
    double di = 0;        // 1/time
    bool hasDe = false;   // initial effective decline over one period, (0,1)
    double de = 0;        // per period
    double period = 0;    // effective-decline period, same time unit as times
    bool hasDmin = false; // terminal nominal decline declared
    double dmin = 0;      // 1/time, 0 < dmin < di
    bool hasLimit = false; // qLimit declared
    double qLimit = 0;    // economic limit rate, 0 < qLimit < qi
    std::vector<double> times; // reporting times, >= 0, arbitrary order
};

struct ArpsForecastPoint
{
    double t = 0;
    double rate = 0;       // q(t)
    double cumulative = 0; // Np(t)
    double decline = 0;    // instantaneous nominal decline D(t), 1/time
};

struct ArpsDeclineSolution
{
    std::string type;      // "exponential" | "harmonic" | "hyperbolic"
    double qi = 0;
    double b = 0;
    double di = 0;          // initial nominal decline actually used
    double de = 0;          // initial effective decline over `period` (0 if
                            // period was not declared)
    double period = 0;
    double dmin = 0;        // 0 when not declared
    double qLimit = 0;      // 0 when not declared
    double initialEffective = 0; // De over `period` (0 if period == 0)

    bool terminalActive = false;
    double tSwitch = 0;     // 0 when inactive
    double qSwitch = 0;
    double npSwitch = 0;

    bool ultimateFinite = false;
    double ultimate = 0;    // Np to q -> 0 (finite arm only)

    bool limitOn = false;
    double tLimit = 0;
    double npLimit = 0;

    std::vector<ArpsForecastPoint> points; // one per declared time
};

/// Evaluate the Arps rate q(t), cumulative Np(t) and nominal decline D(t).
/// Valid for qi > 0, b >= 0, di > 0, t >= 0; callers validate first.
double arpsRate(double qi, double b, double di, double t);
double arpsCumulative(double qi, double b, double di, double t);
double arpsDecline(double qi, double b, double di, double t);

/// Price one decline forecast. Refuses loudly (cfFatal): non-positive or
/// non-finite qi; negative or non-finite b; neither or both of di / de;
/// non-positive or non-finite di; de not strictly inside (0,1); de without a
/// positive finite period; negative or non-finite dmin; dmin >= di; negative
/// or non-finite qLimit; qLimit >= qi; any negative or non-finite time.
ArpsDeclineSolution arpsDeclineSolve(const ArpsForecast& f);

} // namespace cf
