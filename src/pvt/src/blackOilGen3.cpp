#include "cf/pvt/blackOilGen3.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/BlackOil.h"

namespace cf::pvt
{

double elSharkawyRsScfStb(double api, double gasGravity, double pPsia,
                          double TF)
{
    if (!(api > 0.0) || !(gasGravity > 0.0) || !(pPsia > 0.0) || !(TF > 0.0))
        cfFatal("pvt: elSharkawyRsScfStb needs positive API, gamma_g, p, T");
    if (api > 30.0)
        return std::pow(gasGravity, 0.04439) * std::pow(pPsia, 0.94776)
               * std::pow(api, 1.1394)
               * std::pow(10.0, 0.0008392 * TF - 2.188);
    return gasGravity * std::pow(pPsia, 1.18026)
           * std::pow(10.0, 0.4636 * api / TF - 1.2179);
}

double elSharkawyBubblePointPsia(double api, double gasGravity,
                                 double rsScfStb, double TF)
{
    if (!(api > 0.0) || !(gasGravity > 0.0) || !(rsScfStb > 0.0)
        || !(TF > 0.0))
        cfFatal("pvt: elSharkawyBubblePointPsia needs positive inputs");
    if (api > 30.0)
    {
        const double den = std::pow(gasGravity, 0.04439)
                           * std::pow(api, 1.1394)
                           * std::pow(10.0, 0.0008392 * TF - 2.188);
        return std::pow(rsScfStb / den, 1.0551194395205536);
    }
    const double den = gasGravity
                       * std::pow(10.0, 0.4636 * api / TF - 1.2179);
    return std::pow(rsScfStb / den, 0.8472709403012895);
}

double elSharkawySaturatedOilFvfRbStb(double gasGravity, double api,
                                       double TF, double rsScfStb)
{
    if (!(api > 0.0) || !(gasGravity > 0.0) || !(TF > 0.0)
        || !(rsScfStb >= 0.0))
        cfFatal("pvt: elSharkawySaturatedOilFvfRbStb needs positive API, gamma_g, T");
    return 1.0 + 4.0428e-4 * rsScfStb + 6.3802e-4 * (TF - 60.0)
           + 7.8e-6 * rsScfStb * (TF - 60.0) * gasGravity / api;
}

double elSharkawyDeadOilViscosityCp(double api, double TF)
{
    if (!(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: elSharkawyDeadOilViscosityCp needs positive API and T[degF]");
    const double e = 2.16924 - 0.68875 * std::log10(TF) - 0.02525 * api;
    return std::pow(10.0, std::pow(10.0, e)) - 1.0;
}

double elSharkawySaturatedViscosityCp(double rsScfStb, double muodCp)
{
    if (!(rsScfStb >= 0.0) || !(muodCp > 0.0))
        cfFatal("pvt: elSharkawySaturatedViscosityCp needs Rs >= 0, muod > 0");
    const double a = 1241.932 * std::pow(rsScfStb + 641.026, -1.1241);
    const double b = 1768.841 * std::pow(rsScfStb + 1180.335, -1.06622);
    return a * std::pow(muodCp, b);
}

double hossainDeadOilViscosityCp(double api, double TF)
{
    if (!(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: hossainDeadOilViscosityCp needs positive API and T[degF]");
    return std::pow(10.0, 22.13766 - 0.71523 * api)
           * std::pow(TF, 0.269024 * api - 8.268047);
}

double hossainSaturatedViscosityCp(double rsScfStb, double muodCp)
{
    if (!(rsScfStb >= 0.0) || !(muodCp > 0.0))
        cfFatal("pvt: hossainSaturatedViscosityCp needs Rs >= 0, muod > 0");
    const double a = (1.58031e-6 * rsScfStb - 1.718831e-3) * rsScfStb + 1.0;
    const double b = (3.47559e-6 * rsScfStb - 2.052461e-3) * rsScfStb + 1.0;
    return a * std::pow(muodCp, b);
}

double hossainUndersaturatedViscosityCp(double muosCp, double pPsia,
                                        double pbPsia)
{
    if (!(muosCp > 0.0) || !(pPsia > 0.0) || !(pbPsia > 0.0))
        cfFatal("pvt: hossainUndersaturatedViscosityCp needs positive inputs");
    if (pPsia <= pbPsia) return muosCp;
    const double dp = pPsia - pbPsia;
    const double f = 0.004481 * (0.555955 * std::pow(muosCp, 1.068099)
                                 - 0.527737 * std::pow(muosCp, 1.063547));
    return muosCp + dp * f;
}

double bergmanUndersaturatedViscosityCp(double muRefCp, double pPsia,
                                        double pbPsia)
{
    if (!(muRefCp > 0.0) || !(pPsia > 0.0) || !(pbPsia > 0.0))
        cfFatal("pvt: bergmanUndersaturatedViscosityCp needs positive inputs");
    if (pPsia <= pbPsia) return muRefCp;
    const double L = std::log(muRefCp);
    const double e = (6.5698e-7 * L - 1.48211e-5) * L + 2.27877e-4;
    const double q = std::pow(pPsia - pbPsia, 0.873204 + 0.0224623 * L);
    return muRefCp * std::exp(e * q);
}

double kartoatmodjoDeadOilViscosityCp(double api, double TF)
{
    if (!(api > 1.0) || !(TF > 0.0))
        cfFatal("pvt: kartoatmodjoDeadOilViscosityCp needs API > 1, T[degF] > 0");
    const double e = 5.7526 * std::log10(TF) - 26.9718;
    return 1.6e9 * std::pow(TF, -2.8177) * std::pow(std::log10(api), e);
}

double egbogahDeadOilViscosityCp(double api, double TF)
{
    if (!(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: egbogahDeadOilViscosityCp needs positive API and T[degF]");
    const double tc = std::max(TF - 32.0, 1.0) * 5.0 / 9.0;
    const double g = 131.5 + api;
    const double e = 389.45 / g - 1.7095
                     + (138.585 / g - 1.2943) * std::log10(tc);
    return std::pow(10.0, std::pow(10.0, e)) - 1.0;
}

double labediBubblePointPsia(double api, double gasGravity, double rsScfStb,
                             double TF)
{
    if (!(api > 0.0) || !(gasGravity > 0.0) || !(rsScfStb > 0.0)
        || !(TF > 0.0))
        cfFatal("pvt: labediBubblePointPsia needs positive inputs");
    const double inner = std::pow(rsScfStb / gasGravity, 0.83)
                         * std::pow(10.0, 0.00091 * TF - 0.0125 * api);
    return 21.38 * std::pow(inner, 0.9653);
}

double labediDeadOilViscosityCp(double api, double TF)
{
    if (!(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: labediDeadOilViscosityCp needs positive API and T[degF]");
    return 1.6749428760264382e9
           / (std::pow(api, 4.7013) * std::pow(TF, 0.6739));
}

double vazquezBeggsBubblePointPsia(double api, double gasGravity,
                                   double rsScfStb, double TF)
{
    if (!(api > 0.0) || !(gasGravity > 0.0) || !(rsScfStb > 0.0)
        || !(TF > 0.0))
        cfFatal("pvt: vazquezBeggsBubblePointPsia needs positive inputs");
    const double tr = TF + 459.67;
    if (api > 30.0)
        return 29.7818 * std::pow(rsScfStb / gasGravity, 0.8425)
               * std::exp(-20.1609 * api / tr);
    return 20.7880 * std::pow(rsScfStb / gasGravity, 0.9143)
           * std::exp(-23.5202 * api / tr);
}

double khanUndersaturatedViscosityCp(double muosCp, double pPsia,
                                     double pbPsia)
{
    if (!(muosCp > 0.0) || !(pPsia > 0.0) || !(pbPsia > 0.0))
        cfFatal("pvt: khanUndersaturatedViscosityCp needs positive inputs");
    if (pPsia <= pbPsia) return muosCp;
    return muosCp * std::exp(9.6e-5 * (pPsia - pbPsia));
}

double kouzelUndersaturatedViscosityCp(double muosCp, double pPsia,
                                       double pbPsia)
{
    if (!(muosCp > 0.0) || !(pPsia > 0.0) || !(pbPsia > 0.0))
        cfFatal("pvt: kouzelUndersaturatedViscosityCp needs positive inputs");
    if (pPsia <= pbPsia) return muosCp;
    const double alpha = 5.50318e-5 + 3.77163e-5 * std::pow(muosCp, 0.278);
    return muosCp * std::exp(alpha * (pPsia - pbPsia));
}

double joghettiUndersaturatedViscosityCp(double api, double muodCp,
                                         double muosCp, double pPsia,
                                         double pbPsia)
{
    if (!(api > 0.0) || !(muodCp > 0.0) || !(muosCp > 0.0)
        || !(pPsia > 0.0) || !(pbPsia > 0.0))
        cfFatal("pvt: joghettiUndersaturatedViscosityCp needs positive inputs");
    if (pPsia <= pbPsia) return muosCp;
    const double ratio = pPsia / pbPsia - 1.0;
    if (api <= 10.0)
        return muosCp + std::pow(10.0, -2.19) * std::pow(muodCp, 1.055)
               * std::pow(pbPsia, 0.3132)
               / std::pow(10.0, 0.0099 * api) * ratio;
    if (api > 22.3 && api <= 31.1)
        return muosCp + std::pow(10.0, -3.8055) * std::pow(muodCp, 1.4131)
               * std::pow(pbPsia, 0.6957)
               / std::pow(10.0, 0.00288 * api) * ratio;
    // 10 < API <= 22.3 (suspect published intercept) and API > 31.1 (no
    // published branch): inert, the saturated reference is returned.
    return muosCp;
}

BlackOilTable3 blackOilTableGen3(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb,
                                 const std::vector<double>& pressuresPsia)
{
    if (pressuresPsia.empty())
        cfFatal("pvt: blackOilTableGen3 needs a non-empty pressure grid");
    if (!(rsBubbleScfStb > 0.0))
        cfFatal("pvt: blackOilTableGen3 needs positive rsBubble");
    const double pbES = elSharkawyBubblePointPsia(api, gasGravity,
                                                  rsBubbleScfStb, TF);
    const double pbLab = labediBubblePointPsia(api, gasGravity,
                                               rsBubbleScfStb, TF);
    const double pbVB = vazquezBeggsBubblePointPsia(api, gasGravity,
                                                    rsBubbleScfStb, TF);
    const double muodES = elSharkawyDeadOilViscosityCp(api, TF);
    const double muodHoss = hossainDeadOilViscosityCp(api, TF);
    const double muodKart = kartoatmodjoDeadOilViscosityCp(api, TF);
    const double muodEgb = egbogahDeadOilViscosityCp(api, TF);
    const double muodLab = labediDeadOilViscosityCp(api, TF);
    const double muodBR = beggsRobinsonDeadOilCp(api, TF);

    BlackOilTable3 table;
    table.pbESPsia = pbES;
    table.pbLabediPsia = pbLab;
    table.pbVazquezBeggsPsia = pbVB;
    for (const double p : pressuresPsia)
    {
        if (!(p > 0.0)) cfFatal("pvt: blackOilTableGen3 pressures must be positive");
        BlackOilTable3Row row;
        row.pPsia = p;
        row.rsES = p <= pbES ? elSharkawyRsScfStb(api, gasGravity, p, TF)
                             : rsBubbleScfStb;
        row.boES = elSharkawySaturatedOilFvfRbStb(gasGravity, api, TF, row.rsES);
        row.muodES = muodES;
        row.muosES = elSharkawySaturatedViscosityCp(row.rsES, muodES);
        row.muodHossain = muodHoss;
        row.muosHossain = hossainSaturatedViscosityCp(row.rsES, muodHoss);
        row.muouHossain = hossainUndersaturatedViscosityCp(row.muosHossain,
                                                           p, pbES);
        row.muouBergman = bergmanUndersaturatedViscosityCp(row.muosES, p, pbES);
        row.muodKartoatmodjo = muodKart;
        row.muodEgbogah = muodEgb;
        row.muodLabedi = muodLab;
        row.muodBeggsRobinson = muodBR;
        row.muosBeggsRobinson = beggsRobinsonLiveOilCp(muodBR, row.rsES);
        row.muouKhan = khanUndersaturatedViscosityCp(row.muosES, p, pbES);
        row.muouKouzel = kouzelUndersaturatedViscosityCp(row.muosES, p, pbES);
        row.muouJoghetti = joghettiUndersaturatedViscosityCp(api, muodES,
                                                             row.muosES,
                                                             p, pbES);
        table.rows.push_back(row);
    }
    return table;
}

} // namespace cf::pvt
