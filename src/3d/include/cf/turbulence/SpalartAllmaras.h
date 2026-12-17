#pragma once

#include "cf/turbulence/TurbulenceModel.h"

namespace cf
{

/// Spalart-Allmaras one-equation model (Spalart & Allmaras 1992/1994; the
/// standard fully-turbulent positive form, no SA-neg branch), kinematic:
///   d(nuTilda)/dt + div(phi, nuTilda)
///     = Cb1 (1 - ft2) Stilda nuTilda
///       + (1/sigma)[ div((nu + nuTilda) grad nuTilda) + Cb2 |grad nuTilda|^2 ]
///       - [ Cw1 fw - (Cb1/kappa^2) ft2 ] (nuTilda/d)^2
///   chi = nuTilda/nu,  fv1 = chi^3/(chi^3 + Cv1^3),  fv2 = 1 - chi/(1 + chi fv1)
///   Stilda = max(|S| + fv2 nuTilda/(kappa^2 d^2), 0.3 |S|)
///   r = min(nuTilda/(Stilda kappa^2 d^2), 10),  g = r + Cw2 (r^6 - r)
///   fw = g [(1 + Cw3^6)/(g^6 + Cw3^6)]^(1/6),  ft2 = Ct3 exp(-Ct4 chi^2)
///   nut = nuTilda fv1
/// Constants: Cb1 = 0.1355, sigma = 2/3, Cb2 = 0.622, kappa = 0.41,
/// Cv1 = 7.1, Cw2 = 0.3, Cw3 = 2, Ct3 = 1.2, Ct4 = 0.5,
/// Cw1 = Cb1/kappa^2 + (1 + Cb2)/sigma.
///
/// The model resolves its own wall layer: nuTilda is Dirichlet zero at wall
/// faces and the wall-layer viscosity stays 0 (no wall-function nut), so the
/// wall shear is the molecular one at the wall face. It transports a single
/// variable, therefore it has no k equation, no wall-equilibrium overwrite
/// and reports its dissipation as the local production nut |S|^2 (the
/// equilibrium value of k-epsilon) for the energy source.
class SpalartAllmaras : public RansModel
{
public:
    SpalartAllmaras(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
                    scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "spalartAllmaras"; }
    std::string dissipationName() const override { return "nuTilda"; }
    bool transportsK() const override { return false; }

    static constexpr scalar Cb1 = 0.1355;
    static constexpr scalar sigma = 2.0 / 3.0;
    static constexpr scalar Cb2 = 0.622;
    static constexpr scalar Cv1 = 7.1;
    static constexpr scalar Cw2 = 0.3;
    static constexpr scalar Cw3 = 2.0;
    static constexpr scalar Ct3 = 1.2;
    static constexpr scalar Ct4 = 0.5;
    static constexpr scalar rLimit = 10.0;
    static constexpr scalar Cw1 = Cb1 / (turb::kappa * turb::kappa) + (1.0 + Cb2) / sigma;

    /// fv1 = chi^3/(chi^3 + Cv1^3), chi = nuTilda/nu
    static scalar fv1(scalar chi);
    /// fw from r, exposed for the verification re-derivation
    static scalar fw(scalar r);

protected:
    bool wallFunctionLayer() const override { return false; }
    void initializeFields() override;
    void solveDissipation(scalar dt) override;
    void updateNut() override;
    void updateTurbDissipation() override;
    Field<scalar> kDiffusivity() const override;
    Field<scalar> destructionSp() const override;
    scalar wallDissipation(const WallState& ws, scalar kCell, scalar y) const override;
};

} // namespace cf
