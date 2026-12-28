#include "cf/turbulence/KOmega.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Log.h"

namespace cf
{

KOmega::KOmega(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
               scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg)
    : RansModel(mesh, U, phi, nu, schemes, cfg, "omega")
{
}

void KOmega::initializeFields()
{
    const scalar u = uReference();
    const scalar k0 = 1.5 * std::pow(u * cfg_.intensity, 2);
    // the initial length scale enters as omega = k^(1/2)/(Cmu^(1/4) L), the
    // same equilibrium relation k-epsilon uses to seed its dissipation
    const scalar w0 = std::sqrt(std::max(k0, turb::kFloor))
                    / (std::pow(0.09, 0.25) * lengthScale());
    initializeUniform(k0, w0);
    log::info("turbulence kOmega: uRef=", u, " k0=", k0, " omega0=", w0,
              " lengthScale=", lengthScale());
}

Field<scalar> KOmega::kDiffusivity() const
{
    return Field<scalar>(static_cast<std::size_t>(mesh_.nCells()), sigmaStar);
}

Field<scalar> KOmega::destructionSp() const
{
    const auto& vol = mesh_.cellVolumes();
    Field<scalar> sp(static_cast<std::size_t>(mesh_.nCells()));
    for (std::size_t c = 0; c < sp.size(); ++c)
    {
        sp[c] = vol[c] * betaStar * std::max(diss_.internalField()[c], turb::dissFloor);
    }
    return sp;
}

void KOmega::solveDissipation(scalar dt)
{
    const Field<scalar> wOld = diss_.internalField();
    const auto& vol = mesh_.cellVolumes();
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());

    fvMatrix eqn(mesh_, viewOf(diss_), "omegaEqn");
    eqn.schemes() = schemes_;
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        fvm::ScalarHistory& h = histFor("omega");
        const bool quad = fvm::ddtScheme(eqn, wOld, dt, schemes_, "omega",
                                         h.hist(), "turbulence");
        h.roll(wOld, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);

    Field<scalar> sigmaCell(nC, sigma);
    Field<scalar> gamma(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        gamma[c] = nu_ + nut_[c] * sigmaCell[c];
    }
    fvm::laplacianFace(eqn, diffusionFace(gamma, sigmaCell), schemes_.laplacian, -1);

    // omega production alpha (omega/k) Pk, with the lagged Pk = nut |S|^2, and
    // the implicit destruction beta omega^2
    Field<scalar> destr(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar w = std::max(wOld[c], turb::dissFloor);
        eqn.addRhs(static_cast<label>(c), 0, vol[c] * alpha * (w / k) * prod_[c]);
        destr[c] = vol[c] * beta * w;
    }
    fvm::sp(eqn, destr, 1);

    eqn.solve(fvMatrix::Controls{turb::linearTol, turb::linearMaxIter, 2, "", nullptr});

    const Field<scalar>& x = eqn.solution()[0];
    const scalar rl = cfg_.relaxation;
    for (std::size_t c = 0; c < diss_.internalField().size(); ++c)
    {
        const scalar wNew = wOld[c] + rl * (x[c] - wOld[c]);
        diss_.internalField()[c] = std::max(wNew, turb::dissFloor);
    }
}

void KOmega::updateNut()
{
    for (std::size_t c = 0; c < nut_.size(); ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar w = std::max(diss_.internalField()[c], turb::dissFloor);
        nut_[c] = std::max(k / w, 0.0);
    }
}

void KOmega::updateTurbDissipation()
{
    const Field<scalar>& k = k_.internalField();
    const Field<scalar>& w = diss_.internalField();
    for (std::size_t c = 0; c < eps_.size(); ++c) eps_[c] = betaStar * k[c] * w[c];
}

scalar KOmega::wallDissipation(const WallState& ws, scalar /*kCell*/, scalar y) const
{
    // viscous-sublayer limit omega -> 6 nu/(beta y^2) and log-layer value
    // omega -> u_tau/(sqrt(betaStar) kappa y), combined in quadrature
    const scalar wVis = 6.0 * nu_ / (beta * y * y);
    const scalar wLog = ws.uTau / (std::sqrt(betaStar) * turb::kappa * y);
    const scalar wBlend = std::sqrt(wVis * wVis + wLog * wLog);
    return std::max(wBlend, turb::dissFloor);
}

void KOmega::wallEquilibrium(const WallState& ws, scalar y,
                             scalar& kEq, scalar& dissEq) const
{
    kEq = ws.uTau * ws.uTau / std::sqrt(betaStar);
    dissEq = ws.uTau / (std::sqrt(betaStar) * turb::kappa * y);
}

KOmegaBSL::KOmegaBSL(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
                     scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg)
    : KOmegaSST(mesh, U, phi, nu, schemes, cfg)
{
}

} // namespace cf
