#include "cf/pvt/brine.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf::pvt
{

scalar brineDensityStdLbFt3(scalar salinityWtPct)
{
    if (!(salinityWtPct >= 0.0) || salinityWtPct > 30.0)
        cfFatal("pvt: brineDensityStdLbFt3 needs 0 <= S[wt%] <= 30");
    return 62.368 + 0.438603 * salinityWtPct
           + 1.60074e-3 * salinityWtPct * salinityWtPct;
}

scalar brineDensityStdKgM3(scalar salinityWtPct)
{
    return brineDensityStdLbFt3(salinityWtPct) * kLbFt3ToKgM3;
}

scalar brineViscosityAtmCp(scalar TF, scalar salinityWtPct)
{
    if (!(TF > 0.0)) cfFatal("pvt: brineViscosityAtmCp needs positive T[degF]");
    if (!(salinityWtPct >= 0.0) || salinityWtPct > 26.0)
        cfFatal("pvt: brineViscosityAtmCp needs 0 <= S[wt%] <= 26");
    const scalar A = 109.574 - 8.40564 * salinityWtPct
                     + 0.313314 * salinityWtPct * salinityWtPct
                     + 8.72213e-3 * salinityWtPct * salinityWtPct * salinityWtPct;
    const scalar S2 = salinityWtPct * salinityWtPct;
    const scalar B = 1.12166 - 2.63951e-2 * salinityWtPct
                     + 6.79461e-4 * S2 + 5.47119e-5 * S2 * salinityWtPct
                     - 1.55586e-6 * S2 * S2;
    return A * std::pow(TF, -B);
}

scalar brineViscosityCp(scalar TF, scalar salinityWtPct, scalar pPsia)
{
    if (!(pPsia >= 0.0)) cfFatal("pvt: brineViscosityCp needs p >= 0");
    const scalar mu1 = brineViscosityAtmCp(TF, salinityWtPct);
    return mu1 * (0.9994 + 4.0295e-5 * pPsia + 3.1062e-9 * pPsia * pPsia);
}

scalar brineCompressibilityPsiInv(scalar pPsia, scalar salinityMgL, scalar TF)
{
    if (!(pPsia > 0.0) || !(TF > 0.0) || !(salinityMgL >= 0.0)
        || salinityMgL > 200000.0)
        cfFatal("pvt: brineCompressibilityPsiInv needs p, T > 0 and"
                " 0 <= S[mg/L] <= 200000");
    const scalar den = 7.033 * pPsia + 0.5415 * salinityMgL - 537.0 * TF + 403300.0;
    if (!(den > 0.0))
        cfFatal("pvt: brineCompressibilityPsiInv: non-positive denominator");
    return 1.0 / den;
}

} // namespace cf::pvt
