#include "cf/pvt/blackOilGen1.h"

#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/BlackOil.h"

namespace cf::pvt
{

double bealDeadOilViscosityCp(double api, double TF)
{
    if (!(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: bealDeadOilViscosityCp needs positive API and T[degF]");
    const double a = std::pow(10.0, 0.43 + 8.33 / api);
    return (0.32 + 1.8e7 / std::pow(api, 4.53))
           * std::pow(360.0 / (TF + 200.0), a);
}

double glasoRsScfStb(double pPsia, double gasGravity, double api, double TF)
{
    if (!(pPsia > 0.0) || !(gasGravity > 0.0) || !(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: glasoRsScfStb needs positive p, gamma_g, API, T");
    const double disc = 14.1811 - 3.3093 * std::log10(pPsia);
    if (!(disc >= 0.0))
        cfFatal("pvt: glasoRsScfStb outside domain (14.1811 - 3.3093 log10 p < 0)");
    const double F = 2.8869 - std::sqrt(disc);
    const double inner = std::pow(api, 0.989) / std::pow(TF, 0.172)
                         * std::pow(10.0, F);
    return gasGravity * std::pow(inner, 1.2255);
}

double glasoBubblePointPsia(double rsScfStb, double gasGravity, double api,
                            double TF)
{
    if (!(rsScfStb > 0.0) || !(gasGravity > 0.0) || !(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: glasoBubblePointPsia needs positive inputs");
    const double pbStar = std::pow(rsScfStb / gasGravity, 0.816)
                          * std::pow(TF, 0.172) * std::pow(api, -0.989);
    const double lg = std::log10(pbStar);
    return std::pow(10.0, 1.7669 + 1.7447 * lg - 0.30218 * lg * lg);
}

BlackOilTable1 blackOilTableGen1(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb,
                                 const std::vector<double>& pressuresPsia)
{
    if (pressuresPsia.empty())
        cfFatal("pvt: blackOilTableGen1 needs a non-empty pressure grid");
    const double pb = glasoBubblePointPsia(rsBubbleScfStb, gasGravity, api, TF);
    const double muodBeal = bealDeadOilViscosityCp(api, TF);
    const double muodBR = beggsRobinsonDeadOilCp(api, TF);

    BlackOilTable1 table;
    table.pbPsia = pb;
    for (const double p : pressuresPsia)
    {
        if (!(p > 0.0)) cfFatal("pvt: blackOilTableGen1 pressures must be positive");
        BlackOilTable1Row row;
        row.pPsia = p;
        row.rsGlaso = p <= pb ? glasoRsScfStb(p, gasGravity, api, TF)
                              : rsBubbleScfStb;
        row.rsVB = p <= pb ? vazquezBeggsRsScfStb(p, gasGravity, api, TF)
                           : rsBubbleScfStb;
        row.boVB = vazquezBeggsBoRbStb(p, row.rsGlaso, pb, gasGravity, api, TF);
        row.muodBeal = muodBeal;
        row.muodBR = muodBR;
        row.muoBR = beggsRobinsonLiveOilCp(muodBR, row.rsGlaso);
        table.rows.push_back(row);
    }
    return table;
}

} // namespace cf::pvt
