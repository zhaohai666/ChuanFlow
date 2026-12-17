#pragma once

#include "cf/turbulence/KOmegaSST.h"

namespace cf
{

/// Langtry-Menter local correlation-based transition model (gamma-Re_theta,
/// Langtry & Menter AIAA J 47(12) 2009; the OpenFOAM kOmegaSSTLM form) as a
/// four-equation extension of kOmegaSST in kinematic form:
///
///   gamma (intermittency):
///     dg/dt + div(phi, g) - laplacian(nu + nut, g)
///       = Pg - ce1 Pg g + Eg - ce2 Eg g
///     Pg = ca1 Flength S sqrt(g Fonset),  Eg = ca2 Omega Fturb g
///     Fturb = exp(-(RT/4)^4),  RT = k/(nu omega)
///   ReThetat (transition onset momentum-thickness Reynolds number):
///     dRt/dt + div(phi, Rt) - laplacian(sigmaThetat (nu + nut), Rt)
///       = Ptheta (ReThetat0 - Rt),  Ptheta = cThetat/t (1 - Fthetat),
///     t = 500 nu / Us^2, Us = |U|,
///     Fthetat = min(max(Fwake exp(-(y/delta)^4),
///                       1 - ((g - 1/ce2)/(1 - 1/ce2))^2), 1)
///     Fwake = exp(-(ReOmega/1e5)^2), ReOmega = y^2 omega/nu,
///     y/delta = Us^2 / max(375 Omega nu Rt, deltaU^2)
///   F1 = max(F1_SST, F3),  F3 = exp(-(Ry/120)^8), Ry = y sqrt(k)/nu
///   Pk = g_eff Pk_SST,  k destruction = min(max(g_eff, 0.1), 1) betaStar k omega
///   g_sep = min(2 max(Re_v/(3.235 Re_theta_c) - 1, 0) F_reattach, 2) Fthetat
///   g_eff = max(g, g_sep),  Re_v = y^2 |S|/nu
///   F_onset = max(min(max(Re_v/(2.193 Re_theta_c),
///                         (Re_v/(2.193 Re_theta_c))^4), 2)
///                 - max(1 - (RT/2.5)^3, 0), 0)
///   Re_theta_c from the Langtry-Menter piecewise correlation of Rt.
/// Constants: ca1 = 2, ca2 = 0.06, ce1 = 1, ce2 = 50, cThetat = 0.03,
/// sigmaThetat = 2, sigma_f = 1.
/// The inlet Re_theta_t0 comes from the Langtry-Menter Tu correlation
/// (Tu in per-cent) solved locally with the pressure-gradient correction
/// lambda = lambda(theta), and `gammaInlet` (default 1, the turbulent
/// freestream value) seeds gamma. The transition onset is therefore predicted
/// by the transported intermittency, not a prescribed x_t.
class GammaReTheta : public KOmegaSST
{
public:
    GammaReTheta(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
                 scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "gammaReTheta"; }

    static constexpr scalar ca1 = 2.0;
    static constexpr scalar ca2 = 0.06;
    static constexpr scalar ce1 = 1.0;
    static constexpr scalar ce2 = 50.0;
    static constexpr scalar cThetat = 0.03;
    static constexpr scalar sigmaThetat = 2.0;
    static constexpr scalar vnn = 2.193;
    static constexpr scalar cR = 3.235;

    /// explicit correlation pieces, exposed for re-derivation by the checker
    static scalar ReThetacOf(scalar ReThetat);
    static scalar FlengthOf(scalar ReThetat, scalar Fsublayer);
    static scalar FonsetOf(scalar Rev, scalar ReThetac, scalar RT);
    static scalar ReThetat0Of(scalar Tu, scalar dUsds, scalar nu, scalar Us);

    const Field<scalar>& gamma() const { return gamma_.internalField(); }
    const Field<scalar>& reTheta() const { return reTheta_.internalField(); }

    const Field<scalar>* auxField() const override { return &gamma_.internalField(); }
    std::string auxFieldName() const override { return "gamma"; }
    std::vector<std::pair<std::string, const Field<scalar>*>> extraAuxFields() const override
    {
        return {{"ReThetat", &reTheta_.internalField()}};
    }

protected:
    void initializeFields() override;
    void preSolve(scalar dt) override;
    Field<scalar> kProduction() const override;
    Field<scalar> destructionSp() const override;
    scalar blendF1(scalar k, scalar omega, scalar y, scalar cdKw) const override;

private:
    void solveReTheta(scalar dt, const Field<scalar>& Fthetat, const Field<scalar>& Us,
                      const Field<scalar>& rt0);
    void solveGamma(scalar dt, const Field<scalar>& Flength, const Field<scalar>& Fonset,
                    const Field<scalar>& Omega, const Field<scalar>& RT);

    volScalarField gamma_;
    volScalarField reTheta_;
    Field<scalar> gammaEff_;
};

} // namespace cf
