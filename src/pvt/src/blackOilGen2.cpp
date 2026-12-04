#include "cf/pvt/blackOilGen2.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf::pvt
{

double chewConnallySaturatedViscosityCp(double muodCp, double rsScfStb)
{
    if (!(muodCp > 0.0) || !(rsScfStb >= 0.0))
        cfFatal("pvt: chewConnallySaturatedViscosityCp needs muod > 0, Rs >= 0");
    const double A = 10.715 * std::pow(rsScfStb + 100.0, -0.515);
    const double B = 5.44 * std::pow(rsScfStb + 150.0, -0.338);
    return A * std::pow(muodCp, B);
}

double petroskyFarshadBubblePointPsia(double rsScfStb, double gasGravity,
                                      double api, double TF)
{
    if (!(rsScfStb > 0.0) || !(gasGravity > 0.0) || !(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: petroskyFarshadBubblePointPsia needs positive inputs");
    const double X = 7.916e-4 * std::pow(api, 1.5410)
                     - 4.561e-5 * std::pow(TF, 1.3911);
    return 112.727 * std::pow(rsScfStb, 0.577421)
           / (std::pow(gasGravity, 0.8439) * std::pow(10.0, X)) - 1391.051;
}

double petroskyFarshadRsScfStb(double pPsia, double gasGravity, double api,
                               double TF)
{
    if (!(pPsia > 0.0) || !(gasGravity > 0.0) || !(api > 0.0) || !(TF > 0.0))
        cfFatal("pvt: petroskyFarshadRsScfStb needs positive inputs");
    const double X = 7.916e-4 * std::pow(api, 1.5410)
                     - 4.561e-5 * std::pow(TF, 1.3911);
    const double inner = (pPsia / 112.727 + 12.340)
                         * std::pow(gasGravity, 0.8439) * std::pow(10.0, X);
    return std::pow(inner, 1.73184);
}

double alMarhounBubblePointPsia(double rsScfStb, double gasGravity, double api,
                                double TR)
{
    if (!(rsScfStb > 0.0) || !(gasGravity > 0.0) || !(api > 0.0) || !(TR > 0.0))
        cfFatal("pvt: alMarhounBubblePointPsia needs positive inputs");
    const double gammaO = 141.5 / (131.5 + api);
    return 5.38088e-3 * std::pow(rsScfStb, 0.715082)
           * std::pow(gasGravity, -1.87784) * std::pow(gammaO, 3.1437)
           * std::pow(TR, 1.32657);
}

double alMarhounRsScfStb(double pPsia, double gasGravity, double api, double TR)
{
    if (!(pPsia > 0.0) || !(gasGravity > 0.0) || !(api > 0.0) || !(TR > 0.0))
        cfFatal("pvt: alMarhounRsScfStb needs positive inputs");
    const double gammaO = 141.5 / (131.5 + api);
    // Inverse of the bubble-point form: 1/0.715082 ~ 1.3984, gamma_o and T
    // carry NEGATIVE exponents here (they are positive in the pb form).
    const double inner = 185.843208 * std::pow(gasGravity, 1.87784)
                         * std::pow(gammaO, -3.1437) * std::pow(TR, -1.32657)
                         * pPsia;
    return std::pow(inner, 1.3984);
}

BlackOilTable2 blackOilTableGen2(double gasGravity, double api, double TF,
                                 double TR, double rsBubbleScfStb,
                                 double muodCp,
                                 const std::vector<double>& pressuresPsia)
{
    if (pressuresPsia.empty())
        cfFatal("pvt: blackOilTableGen2 needs a non-empty pressure grid");
    if (!(TR > 0.0)) cfFatal("pvt: blackOilTableGen2 needs positive TR");
    const double pbPF = petroskyFarshadBubblePointPsia(rsBubbleScfStb, gasGravity,
                                                       api, TF);
    const double pbAM = alMarhounBubblePointPsia(rsBubbleScfStb, gasGravity,
                                                 api, TR);
    BlackOilTable2 table;
    for (const double p : pressuresPsia)
    {
        if (!(p > 0.0)) cfFatal("pvt: blackOilTableGen2 pressures must be positive");
        BlackOilTable2Row row;
        row.pPsia = p;
        row.rsPF = petroskyFarshadRsScfStb(p, gasGravity, api, TF);
        row.rsAM = alMarhounRsScfStb(p, gasGravity, api, TR);
        row.pbPF = pbPF;
        row.pbAM = pbAM;
        row.muosCC = chewConnallySaturatedViscosityCp(muodCp, row.rsPF);
        table.rows.push_back(row);
    }
    return table;
}

} // namespace cf::pvt
