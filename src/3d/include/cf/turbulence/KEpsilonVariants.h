#pragma once

#include "cf/turbulence/KEpsilon.h"

namespace cf
{

/// 5.491 (KEEPS): Realizable k-epsilon (Shih, Zhu & Lumley 1995) on the same
/// transport skeleton as the standard model:
///   dk/dt + div(phi,k) - laplacian(nu + nut/sigmaK, k) = P - eps
///   deps/dt + div(phi,eps) - laplacian(nu + nut/sigmaE, eps)
///        = C1 S eps - C2 eps^2 / (k + sqrt(nu eps))
///   nut = Cmu k^2/eps,
///   Cmu = 1 / (A0 + As k U*/eps),  As = sqrt(6) cos(phi),
///   phi = acos(min(max(sqrt(6) W, -1), 1)) / 3,  W = S_ij S_jk S_ki / (S:S)^1.5,
///   U* = sqrt(S:S + Omega:Omega),
///   C1 = max(0.43, eta/(eta+5)),  eta = S k / eps,  C2 = 1.9, sigmaE = 1.2.
/// The k equation, its production and its destruction are the standard ones
/// (sigmaK = 1). The wall-adjacent cell keeps the algebraic log-layer pair of
/// the wall function (C_mu = 0.09, eps = u_tau^3/(kappa y), k = u_tau^2/
/// sqrt(0.09)); its nut is still rebuilt from the realizable C_mu formula.
class KEpsilonRealizable : public KEpsilon
{
public:
    KEpsilonRealizable(const polyMesh& mesh, volVectorField& U,
                       const surfaceScalarField& phi, scalar nu,
                       const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "kEpsilonRealizable"; }

    static constexpr scalar A0 = 4.04;
    static constexpr scalar C2 = 1.9;
    static constexpr scalar sigmaE = 1.2;

protected:
    void initializeFields() override;
    void solveDissipation(scalar dt) override;
    void updateNut() override;
};

/// 5.491 (KEEPS): RNG k-epsilon (Yakhot & Orszag 1986, Orszag et al. 1993):
///   dk/dt + div(phi,k) - laplacian(nu + nut/sigmaK, k) = P - eps
///   deps/dt + div(phi,eps) - laplacian(nu + nut/sigmaE, eps)
///        = C1e (eps/k) P - (C2e + R) eps^2/k
///   R = Cmu eta^3 (1 - eta/eta0)/(1 + beta eta^3), eta = S k/eps,
///   nut = Cmu k^2/eps,
///   Cmu = 0.0845, C1e = 1.42, C2e = 1.68, sigmaK = sigmaE = 0.7179,
///   eta0 = 4.38, beta = 0.012.
/// The wall function keeps the RNG log-layer pair k = u_tau^2/sqrt(Cmu),
/// eps = u_tau^3/(kappa y).
class KEpsilonRNG : public KEpsilon
{
public:
    KEpsilonRNG(const polyMesh& mesh, volVectorField& U,
                const surfaceScalarField& phi, scalar nu,
                const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "kEpsilonRNG"; }

    static constexpr scalar CmuRNG = 0.0845;
    static constexpr scalar C1e = 1.42;
    static constexpr scalar C2e = 1.68;
    static constexpr scalar sigmaK = 0.7179;
    static constexpr scalar sigmaE = 0.7179;
    static constexpr scalar eta0 = 4.38;
    static constexpr scalar beta = 0.012;

protected:
    void initializeFields() override;
    Field<scalar> kDiffusivity() const override;
    void solveDissipation(scalar dt) override;
    void updateNut() override;
    void wallEquilibrium(const WallState& ws, scalar y, scalar& kEq,
                         scalar& dissEq) const override;
};

} // namespace cf
