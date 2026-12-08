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
