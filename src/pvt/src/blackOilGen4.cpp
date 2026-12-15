
#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/blackOilGen4.h"

namespace cf::pvt
{

double deGhettoHeavyGammaGcorr(double gasGravity, double api, double tSepF,
                               double pSepPsia)
{
    if (!(gasGravity > 0.0) || !(api > 0.0) || !(pSepPsia > 0.0))
        cfFatal("pvt: deGhettoHeavyGammaGcorr needs positive gamma_g, API, "
                "p_sp");
    const double corr = 1.0 + 0.5912 * api * tSepF
                      * std::log10(pSepPsia / 114.7) * 1.0e-4;
    if (!(corr > 0.0))
        cfFatal("pvt: deGhettoHeavyGammaGcorr: the separator correction "
                "1 + 0.5912 API T_sp log10(p_sp/114.7) 1e-4 must stay "
                "positive");
    return gasGravity * corr;
}

double deGhettoHeavyRsScfStb(double gammaGcorr, double pPsia, double api,
                             double TF)
{
    if (!(gammaGcorr > 0.0) || !(pPsia > 0.0) || !(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: deGhettoHeavyRsScfStb needs positive gamma_gcorr, p, "
                "API, T[degF]");
    return gammaGcorr * std::pow(pPsia, 1.2057)
           * std::pow(10.0, 10.9267 * api / (TF + 459.67)) / 56.434;
}

double deGhettoHeavyBubblePointPsia(double gammaGcorr, double rsScfStb,
                                    double api, double TF)
{
    if (!(gammaGcorr > 0.0) || !(rsScfStb > 0.0) || !(api > 0.0)
        || !(TF > 0.0))
        cfFatal("pvt: deGhettoHeavyBubblePointPsia needs positive inputs");
    const double den = gammaGcorr
                     * std::pow(10.0, 10.9267 * api / (TF + 459.67));
    return std::pow(56.434 * rsScfStb / den, 0.829393713195654);
}

BlackOilTable4 blackOilTableGen4(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb, double pSepPsia,
                                 double tSepF,
                                 const std::vector<double>& pressuresPsia)
{
    if (pressuresPsia.empty())
        cfFatal("pvt: blackOilTableGen4 needs a non-empty pressure grid");
    if (!(rsBubbleScfStb > 0.0))
        cfFatal("pvt: blackOilTableGen4 needs positive rsBubble");
    const double ggc = deGhettoHeavyGammaGcorr(gasGravity, api, tSepF,
                                               pSepPsia);
    const double pbDG = deGhettoHeavyBubblePointPsia(ggc, rsBubbleScfStb,
                                                     api, TF);

    BlackOilTable4 table;
    table.gammaGcorr = ggc;
    table.pbDGPsia = pbDG;
    for (const double p : pressuresPsia)
    {
        if (!(p > 0.0)) cfFatal("pvt: blackOilTableGen4 pressures must be positive");
        BlackOilTable4Row row;
        row.pPsia = p;
        row.rsDG = p <= pbDG ? deGhettoHeavyRsScfStb(ggc, p, api, TF)
                             : rsBubbleScfStb;
        table.rows.push_back(row);
    }
    return table;
}

} // namespace cf::pvt
