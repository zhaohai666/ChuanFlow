#include <cmath>
#include <string>

#include "cf/common/Error.h"
#include "cf/pvt/PvtCase.h"

namespace cf::pvt
{

Mixture loadComposition(const Dictionary& compDict)
{
    Mixture mix;
    for (const std::string& key : compDict.keys())
    {
        const Dictionary::Node& node = compDict.find(key);
        // 5.238: a block entry declares a CUSTOM component -- the built-in
        // tables stop at water (omega 0.344), and the PR1978 alpha branch is
        // for omega > 0.491, so the heavier fractions a field model carries
        // (C7+, H2S-rich runs) must be declarable. fraction is the mole
        // fraction; Tc/Pc/omega/molarMass are the four EOS constants. A
        // scalar entry is the historical built-in lookup, byte-identical.
        if (node.kind == Dictionary::Kind::block)
        {
            const Dictionary& cd = *node.block;
            Component c;
            c.name = key;
            c.Tc = cd.getScalar("Tc");
            c.Pc = cd.getScalar("Pc");
            c.acentric = cd.getScalar("omega");
            c.molarMass = cd.getScalar("molarMass");
            const double fraction = cd.getScalar("fraction");
            if (!(c.Tc > 0.0) || !(c.Pc > 0.0) || !(c.molarMass > 0.0))
                cfFatal("pvt: custom component '" + key
                        + "' needs positive Tc, Pc and molarMass");
            if (!std::isfinite(c.acentric))
                cfFatal("pvt: custom component '" + key
                        + "' needs a finite omega");
            if (!(fraction > 0.0))
                cfFatal("pvt: custom component '" + key
                        + "' needs a positive fraction");
            // Optional experimental critical compressibility for the
            // Zudkevitch-Joffe translation: criticalCompressibility <value>.
            // Absent == zc 0 (undeclared), bit-identical to before.
            if (cd.has("criticalCompressibility"))
            {
                c.zc = cd.getScalar("criticalCompressibility");
                if (!(c.zc > 0.0) || !std::isfinite(c.zc))
                    cfFatal("pvt: custom component '" + key
                            + "' criticalCompressibility must be positive"
                              " and finite");
            }
            // Optional Mathias-Copeman arm: mcAlpha (c1 c2 c3). Absent ==
            // the PR76/PR78 kappa branch, bit-identical to before.
            if (cd.has("mcAlpha"))
            {
                c.mcAlpha = cd.getScalarList("mcAlpha");
                if (c.mcAlpha.size() != 3)
                    cfFatal("pvt: custom component '" + key
                            + "' mcAlpha needs exactly (c1 c2 c3)");
                for (const scalar v : c.mcAlpha)
                    if (!std::isfinite(v))
                        cfFatal("pvt: custom component '" + key
                                + "' mcAlpha coefficients must be finite");
            }
            // Optional Twu (1995) arm: twuAlpha (L M K). Absent == the
            // Soave-type arm, bit-identical to before. The two declared
            // alpha extensions are mutually exclusive: the kernel would
            // otherwise have to pick, silently, which alpha it priced.
            if (cd.has("twuAlpha"))
            {
                if (!c.mcAlpha.empty())
                    cfFatal("pvt: custom component '" + key
                            + "' declares both mcAlpha and twuAlpha; pick one"
                              " alpha extension");
                c.twuAlpha = cd.getScalarList("twuAlpha");
                if (c.twuAlpha.size() != 3)
                    cfFatal("pvt: custom component '" + key
                            + "' twuAlpha needs exactly (L M K)");
                for (const scalar v : c.twuAlpha)
                    if (!std::isfinite(v))
                        cfFatal("pvt: custom component '" + key
                                + "' twuAlpha coefficients must be finite");
            }
            // Optional volume translation: shiftC <c> (m3/mol) declared
            // directly, or zra <Z_RA> for the Peneloux (1982) estimate
            //   c_i = 0.40768 (R Tc_i / Pc_i) (0.29441 - Z_RA,i).
            // The two are mutually exclusive; absent both, shiftC stays 0
            // and the read-out is bit-identical to before.
            if (cd.has("shiftC") && cd.has("zra"))
                cfFatal("pvt: custom component '" + key
                        + "' declares both shiftC and zra; the Peneloux"
                          " estimate replaces the declared c, pick one");
            if (cd.has("shiftC"))
            {
                c.shiftC = cd.getScalar("shiftC");
                if (!std::isfinite(c.shiftC))
                    cfFatal("pvt: custom component '" + key
                            + "' shiftC must be finite");
            }
            if (cd.has("zra"))
            {
                c.zra = cd.getScalar("zra");
                if (!(c.zra > 0.0) || !std::isfinite(c.zra))
                    cfFatal("pvt: custom component '" + key
                            + "' zra must be positive and finite");
                c.shiftC = 0.40768 * kGasConstant * c.Tc / c.Pc
                         * (0.29441 - c.zra);
            }
            // Whitelist: a typo in a component block must be a loud error,
            // not a silently ignored declaration (the alpha/shift arms above
            // are all opt-in, so an unknown key can only mean a mistake).
            for (const std::string& k : cd.keys())
            {
                static const char* const allowed[] = {
                    "fraction", "Tc", "Pc", "omega", "molarMass",
                    "criticalCompressibility", "mcAlpha", "twuAlpha",
                    "shiftC", "zra" };
                bool known = false;
                for (const char* a : allowed)
                    if (k == a) { known = true; break; }
                if (!known)
                    cfFatal("pvt: custom component '" + key
                            + "' has an unknown entry '" + k
                            + "' (allowed: fraction, Tc, Pc, omega, molarMass,"
                              " criticalCompressibility, mcAlpha, twuAlpha,"
                              " shiftC, zra)");
            }
            mix.add(c, fraction);
            continue;
        }
        if (node.kind != Dictionary::Kind::scalar)
            cfFatal("pvt: composition entry '" + key + "' must be a number"
                    " or a custom-component block");
        mix.add(requireComponent(key), node.scalar);
    }
    if (mix.size() == 0) cfFatal("pvt: empty composition block");
    mix.normalise();
    return mix;
}

FlashCase loadFlashCase(const Dictionary& caseDict)
{
    FlashCase c;
    if (!caseDict.has("composition"))
        cfFatal("pvt: case needs a composition { } block");
    c.feed = loadComposition(caseDict.getDict("composition"));

    // Optional declared binary-interaction parameters: a name-based symmetric
    // matrix, binaryInteraction { methane { carbonDioxide 0.10; water 0.50; } }.
    // Absent == kij = 0 everywhere, which is bit-identical to the legacy rule.
    if (caseDict.has("binaryInteraction"))
    {
        const Dictionary& bi = caseDict.getDict("binaryInteraction");
        for (const std::string& ni : bi.keys())
        {
            const std::size_t i = c.feed.index(ni);
            const Dictionary::Node& nodeI = bi.find(ni);
            if (nodeI.kind != Dictionary::Kind::block)
                cfFatal("pvt: binaryInteraction entry '" + ni
                        + "' must be a block of { component value; } pairs");
            const Dictionary& row = *nodeI.block;
            for (const std::string& nj : row.keys())
            {
                const std::size_t j = c.feed.index(nj);
                c.feed.setBinaryInteraction(i, j, row.getScalar(nj));
            }
        }
    }

    // 5.471 (PVT): optional per-pair TEMPERATURE-dependent binary interaction,
    //   binaryInteractionT { methane { carbonDioxide { k0 0.10; kT -3.0e-4; }; }; }
    // evaluated as kij(T) = k0 + kT (T - 273.15): the published Stryjek linear
    // arm (Privat & Jaubert, Fluid Phase Equilibria 567 (2023) 113697, Eq. (33);
    // the same linear-in-T term is the D*T arm of the DECHEMA/Knapp (1982)
    // kij(T) polynomial tabulated in EN ISO 18453:2005). `k0` may instead be
    // derived with `method chuehPrausnitz;` from the declared critical volumes
    // (Chueh & Prausnitz, AIChE J. 13 (1967) 109, via Privat & Jaubert Eq. (28)
    // and arXiv:2408.05947v1 Eq. (11)-(15)); both components must then declare
    // criticalCompressibility. Absent the block, every kij is constant and the
    // kernel is bit-identical to the historical path.
    if (caseDict.has("binaryInteractionT"))
    {
        const Dictionary& bi = caseDict.getDict("binaryInteractionT");
        for (const std::string& ni : bi.keys())
        {
            const std::size_t i = c.feed.index(ni);
            const Dictionary::Node& nodeI = bi.find(ni);
            if (nodeI.kind != Dictionary::Kind::block)
                cfFatal("pvt: binaryInteractionT entry '" + ni
                        + "' must be a block of { component { ... } } pairs");
            const Dictionary& row = *nodeI.block;
            for (const std::string& nj : row.keys())
            {
                const std::size_t j = c.feed.index(nj);
                const Dictionary::Node& nodeJ = row.find(nj);
                if (nodeJ.kind != Dictionary::Kind::block)
                    cfFatal("pvt: binaryInteractionT pair '" + ni + "'/'" + nj
                            + "' must be a block { k0; kT; method; }");
                const Dictionary& pd = *nodeJ.block;
                for (const std::string& k : pd.keys())
                    if (k != "k0" && k != "kT" && k != "method")
                        cfFatal("pvt: binaryInteractionT pair '" + ni + "'/'"
                                + nj + "' has an unknown entry '" + k
                                + "' (allowed: k0, kT, method)");
                const bool hasK0 = pd.has("k0");
                const bool hasKT = pd.has("kT");
                const std::string method = pd.getWordOr("method", "");
                if (!hasK0 && !hasKT && method.empty())
                    cfFatal("pvt: binaryInteractionT pair '" + ni + "'/'" + nj
                            + "' declares nothing (need k0 and/or kT and/or"
                              " method)");
                if (!method.empty() && method != "chuehPrausnitz")
                    cfFatal("pvt: binaryInteractionT unknown method '" + method
                            + "' (only chuehPrausnitz)");
                if (method == "chuehPrausnitz" && hasK0)
                    cfFatal("pvt: binaryInteractionT pair '" + ni + "'/'"
                            + nj + "' declares both k0 and method"
                              " chuehPrausnitz; the derived k0 replaces the"
                              " declared one, pick one");
                scalar k0 = 0.0;
                if (hasK0)
                {
                    k0 = pd.getScalar("k0");
                    if (!std::isfinite(k0))
                        cfFatal("pvt: binaryInteractionT k0 must be finite for"
                                " pair '" + ni + "'/'" + nj + "'");
                }
                if (method == "chuehPrausnitz")
                    k0 = chuehPrausnitzKij(c.feed.components()[i],
                                           c.feed.components()[j]);
                c.feed.setBinaryInteraction(i, j, k0);
                if (hasKT)
                    c.feed.setBinaryInteractionSlope(i, j, pd.getScalar("kT"));
            }
        }
    }

    c.temperature = caseDict.getScalarOr("temperature", 300.0);
    if (caseDict.has("pressures"))
        c.pressures = caseDict.getScalarList("pressures");
    else if (caseDict.has("pressure"))
        c.pressures = {caseDict.getScalar("pressure")};
    else
        cfFatal("pvt: case needs pressure or pressures ( ... )");

    if (caseDict.has("solve"))
    {
        const Dictionary& solve = caseDict.getDict("solve");
        c.controls.tol = solve.getScalarOr("tol", c.controls.tol);
        if (solve.has("maxIter")) c.controls.maxIter = solve.getInt("maxIter");
        if (solve.has("bubblePoint")) c.computeBubblePoint = solve.getBool("bubblePoint");
    }
    return c;
}

} // namespace cf::pvt
