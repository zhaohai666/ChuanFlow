#include "cf/1d/SlugCatcher.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

SlugCatcherSolution slugCatcherSolve(const SlugCatcherInput& in)
{
    // ---- physical state refusals ----------------------------------------
    if (!(in.qL > 0.0))
        cfFatal("slugCatcher: the arriving liquid rate must be positive: a "
                "zero-liquid stream has no holdup to hold");
    if (!(in.qG > 0.0))
        cfFatal("slugCatcher: the arriving gas rate must be positive: the "
                "gas-side capacity cannot be priced on a zero-gas stream");
    if (!(in.rhoL > 0.0))
        cfFatal("slugCatcher: liquid density must be positive");
    if (!(in.rhoG > 0.0))
        cfFatal("slugCatcher: gas density must be positive");
    if (!(in.rhoL > in.rhoG))
        cfFatal("slugCatcher: no gravity separation: the liquid density "
                "must exceed the gas density");
    if (!(in.separationK > 0.0))
        cfFatal("slugCatcher: the Souders-Brown separation factor K must be "
                "declared positive; K has no project-wide default (GPSA / "
                "Trimeric / Sepco ranges disagree)");
    if (!(in.drainRate > 0.0))
        cfFatal("slugCatcher: the drain rate q_drain must be declared "
                "positive: without it the surge inventory cannot be balanced");

    const bool residenceOn = in.residenceTimeS > 0.0;
    const bool surgeOn = !in.train.empty();
    if (!residenceOn && !surgeOn && !(in.slugVolume > 0.0))
        cfFatal("slugCatcher: no volume basis: declare a residence time "
                "and/or a slug train/volume - an average feed rate cannot "
                "stand in for a design slug");

    if (surgeOn && !(in.surgeFactorFs > 0.0))
        cfFatal("slugCatcher: the surge factor f_s must be declared positive "
                "for a train design (1.20-1.30 engineering range; SPE "
                "minimum 25% - no hidden default)");
    for (const SlugArrival& a : in.train)
        if (!(a.volume > 0.0))
            cfFatal("slugCatcher: every train arrival volume must be "
                    "positive: a zero/negative pooled volume is not an "
                    "arrival");

    SlugCatcherSolution s;
    s.residenceOn = residenceOn;
    s.surgeOn = surgeOn;
    s.type = in.type;

    // ---- criterion (a): residence / degassing ----------------------------
    if (residenceOn)
        s.vRet = in.qL * in.residenceTimeS;

    // ---- criterion (b): surge recurrence (JPT 2014, Eq. 1) ---------------
    // V^{j+1} = max(0, V^j + V_in^{j+1} - V_in^j - q_drain . dt_j); the
    // design surge takes the whole-history peak and applies f_s.
    if (surgeOn)
    {
        double inventory = 0.0;
        double prevIn = 0.0;
        for (std::size_t j = 0; j < in.train.size(); ++j)
        {
            const double dt = j == 0 ? 0.0
                                     : in.train[j].t - in.train[j - 1].t;
            if (!(dt >= 0.0))
                cfFatal("slugCatcher: train arrival times must be non-"
                        "decreasing");
            inventory = std::max(0.0, inventory + in.train[j].volume - prevIn
                                 - in.drainRate * dt);
            s.surgePeak = std::max(s.surgePeak, inventory);
            prevIn = in.train[j].volume;
        }
        s.vSurge = in.surgeFactorFs * s.surgePeak;
    }

    // Simplified inventory, reported beside the recurrence when t_slug and
    // the design slug volume are both declared. It is the quick engineering
    // estimate, not a replacement for the tracked peak.
    s.simpleOn = in.slugDurationS > 0.0 && in.slugVolume > 0.0;
    if (s.simpleOn)
    {
        s.vSimple = std::max(0.0, in.slugVolume - in.drainRate * in.slugDurationS
                              + in.bufferVolume);
        if (surgeOn)
            s.simpleDelta = s.vSurge - s.vSimple;
    }

    // ---- criterion (c): Souders-Brown gas capacity -----------------------
    // Souders & Brown, I&EC 26, 1934, pp. 98-103.
    s.vMax = in.separationK * std::sqrt((in.rhoL - in.rhoG) / in.rhoG);
    s.aGasMin = in.qG / s.vMax;

    // ---- checks ----------------------------------------------------------
    s.drainOk = in.drainRate >= in.qL;
    s.vLiquid = std::max(residenceOn ? s.vRet : 0.0,
                         surgeOn ? s.vSurge : 0.0);

    // ---- geometry --------------------------------------------------------
    const double pi = M_PI;
    if (in.type == "vessel")
    {
        if (!(in.vesselLength > 0.0))
            cfFatal("slugCatcher: vesselLength must be declared positive");
        if (!(in.maxFillFraction > 0.0 && in.maxFillFraction <= 1.0))
            cfFatal("slugCatcher: maxFillFraction must lie in (0,1]");
        const double dLiq = std::sqrt(4.0 * s.vLiquid
                                      / (pi * in.maxFillFraction
                                         * in.vesselLength));
        const double dGas = std::sqrt(4.0 * s.aGasMin / pi);
        s.vesselL = in.vesselLength;
        s.vesselD = std::max(dLiq, dGas);
        const bool gasControls = dGas >= dLiq;
        s.governing = gasControls ? "gas"
            : (surgeOn && (!residenceOn || s.vSurge >= s.vRet)) ? "surge"
                                                                 : "residence";
    }
    else if (in.type == "finger")
    {
        if (!(in.fingerDiameter > 0.0))
            cfFatal("slugCatcher: fingerDiameter must be declared positive");
        if (!(in.fingerLength > 0.0))
            cfFatal("slugCatcher: fingerLength must be declared positive");
        if (!(in.maxFillFraction > 0.0 && in.maxFillFraction <= 1.0))
            cfFatal("slugCatcher: maxFillFraction must lie in (0,1] (fingers "
                    "are commonly filled to <= 0.75, leaving the upper "
                    "quarter as gas space)");
        const double areaFinger = pi * in.fingerDiameter
                                 * in.fingerDiameter / 4.0;
        const double nGas = std::ceil(s.aGasMin / areaFinger);
        const double nLiq = std::ceil(s.vLiquid / (in.maxFillFraction
                                                   * areaFinger
                                                   * in.fingerLength));
        const double nReq = std::max(nGas, nLiq);
        if (in.fingerCount > 0.0 && in.fingerCount < nReq)
            cfFatal("slugCatcher: declared finger count "
                    + std::to_string(in.fingerCount)
                    + " is below the required " + std::to_string(nReq));
        s.fingerN = in.fingerCount > 0.0 ? in.fingerCount : nReq;
        s.fingerL = in.fingerLength;
        s.fingerD = in.fingerDiameter;
        s.fingerLiquidCapacity = in.maxFillFraction * areaFinger
                                 * in.fingerLength * s.fingerN;
        const bool gasControls = nGas >= nLiq;
        s.governing = gasControls ? "gas"
            : (surgeOn && (!residenceOn || s.vSurge >= s.vRet)) ? "surge"
                                                                 : "residence";
    }
    else
    {
        cfFatal("slugCatcher: unknown catcher type '" + in.type
                + "': must be vessel or finger");
    }

    return s;
}

} // namespace cf
