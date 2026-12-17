#pragma once

#include "cf/turbulence/KOmegaSST.h"
#include "cf/turbulence/TurbulenceModel.h"

namespace cf
{

/// Standard Wilcox k-omega model (Wilcox 1998/2006 constants) in kinematic
/// form, no cross diffusion and no blend:
///   dk/dt + div(phi,k) - laplacian(nu + sigmaStar nut, k) = Pk - betaStar k omega
///   dw/dt + div(phi,w) - laplacian(nu + sigma nut, w)
///        = alpha (w/k) Pk - beta w^2
///   nut = k / omega,   Pk = nut |S|^2
/// with alpha = 13/25, beta = 9/125, betaStar = 9/100, sigma = sigmaStar = 1/2.
/// On a wall-function mesh the wall faces carry the same blended viscous-
/// sublayer/log value as SST (with beta of this model) and the wall-adjacent
/// cell is held at the log-layer pair k = u_tau^2/sqrt(betaStar),
/// omega = u_tau/(sqrt(betaStar) kappa y).
class KOmega : public RansModel
{
public:
    KOmega(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
           scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "kOmega"; }
    std::string dissipationName() const override { return "omega"; }

    static constexpr scalar alpha = 0.52;       // 13/25, Wilcox 1998
    static constexpr scalar beta = 0.072;       // 9/125
    static constexpr scalar betaStar = 0.09;    // 9/100
    static constexpr scalar sigma = 0.5;        // omega diffusion multiplier
    static constexpr scalar sigmaStar = 0.5;    // k diffusion multiplier

protected:
    void initializeFields() override;
    void solveDissipation(scalar dt) override;
    void updateNut() override;
    void updateTurbDissipation() override;
    Field<scalar> kDiffusivity() const override;
    Field<scalar> destructionSp() const override;
    scalar wallDissipation(const WallState& ws, scalar kCell, scalar y) const override;
    void wallEquilibrium(const WallState& ws, scalar y,
                         scalar& kEq, scalar& dissEq) const override;
};

/// Menter's baseline (BSL) k-omega model (Menter 1994 AIAA J 32(8), 1598):
/// the same F1 blend of k-omega and transformed k-epsilon coefficients and
/// the same cross-diffusion term as SST, but WITHOUT the SST shear-stress
/// transport limiter:
///   nut = k / omega,   production in omega = gamma |S|^2
/// i.e. the eddy viscosity is not bounded by a1 k / (F2 |S|) and the k and
/// omega production terms carry no ten-times-destruction limiter. Implemented
/// as the SST transport with sstLimited() = false, so its difference from
/// kOmegaSST is exactly the limiter, and its difference from the standard
/// Wilcox model is the F1 blend and cross diffusion.
class KOmegaBSL : public KOmegaSST
{
public:
    KOmegaBSL(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
              scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "kOmegaBSL"; }

protected:
    bool sstLimited() const override { return false; }
};

} // namespace cf
