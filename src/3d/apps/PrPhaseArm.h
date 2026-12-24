#pragma once

// 5.659 (P1-17): Peng-Robinson phase arm for the VOF and Euler-Euler apps.
// Reads `pr { T; p; Tc; Pc; omega; M; cpA; cpB; alpha{...}; }` and evaluates
// the liquid (smallest Z root) and vapour (largest Z root) states from the
// PR cubic, including the isentropic sound speed from PengRobinsonEos. The
// VOF arm re-evaluates the vapour root at each cell's local pressure so the
// pressure equation's storage coefficient follows the real-gas density field.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "RealGasEos.h"

namespace cf::compressible
{

struct PrPhaseArm
{
    bool enabled = false;
    PengRobinsonEos pr;
    scalar T = 300.0;
    scalar p = 101325.0;
    scalar rhoL = 0, rhoG = 0, cL = 0, cG = 0;

    static PrPhaseArm fromDict(const Dictionary& d, const std::string& where)
    {
        PrPhaseArm a;
        a.enabled = true;
        if (!d.has("T") || !d.has("p"))
            cfFatal(where + ": pr{} must declare T and p (reference state)");
        a.T = d.getScalar("T");
        a.p = d.getScalar("p");
        if (!(a.T > 0) || !(a.p > 0))
            cfFatal(where + ": pr{} T and p must be positive");
        Dictionary prd;
        const bool hasType = d.has("type");
        if (!hasType)
            prd.insert("type", Dictionary::Node{Dictionary::Kind::word, 0.0,
                                                "pengRobinson", {}, {}, nullptr});
        for (const std::string& k : d.keys())
        {
            if (k == "T" || k == "p") continue;
            if (!hasType && k == "type") continue;
            prd.insert(k, d.find(k));
        }
        a.pr = PengRobinsonEos::fromCase(prd);
        a.evaluateAt(a.T, a.p, a.rhoL, a.rhoG, a.cL, a.cG);
        if (!(a.rhoL > 0) || !(a.rhoG > 0) || !(a.cL > 0) || !(a.cG > 0))
            cfFatal(where + ": pr{} produced a non-positive phase state");
        return a;
    }

    /// Liquid (smallest root) and vapour (largest root) states at (T, p).
    void evaluateAt(scalar Tk, scalar pk, scalar& rhoLo, scalar& rhoGo,
                    scalar& cLo, scalar& cGo) const
    {
        const prdetail::PrCore c = prdetail::prCore(pr.Tc, pr.Pc, pr.omega);
        scalar aT = 0, da = 0, d2a = 0;
        prdetail::prAlpha(c, pr.Tc, Tk, pr.alphaModel, aT, da, d2a);
        pvt::PengRobinsonParams par;
        par.aMix = aT;
        par.bMix = c.b;
        const scalar RT = prdetail::kRgas * Tk;
        par.A = aT * pk / (RT * RT);
        par.B = c.b * pk / RT;
        std::vector<scalar> Z = pvt::compressibilityRoots(par);
        if (Z.empty()) cfFatal("pr phase arm: PR cubic has no physical root");
        std::sort(Z.begin(), Z.end());
        const scalar zL = Z.front();
        const scalar zG = Z.back();
        const scalar vL = zL * RT / pk;
        const scalar vG = zG * RT / pk;
        rhoLo = pr.molarMass / vL;
        rhoGo = pr.molarMass / vG;
        // isentropic sound speed at each root (the (rho,p) state is on the
        // equilibrium branch of that root)
        cLo = pr.soundSpeed(rhoLo, pk);
        cGo = pr.soundSpeed(rhoGo, pk);
    }

    scalar rhoVapourAt(scalar pk, scalar& cOut) const
    {
        scalar rl = 0, rg = 0, cl = 0, cg = 0;
        evaluateAt(T, pk, rl, rg, cl, cg);
        cOut = cg;
        return rg;
    }
};

} // namespace cf::compressible
