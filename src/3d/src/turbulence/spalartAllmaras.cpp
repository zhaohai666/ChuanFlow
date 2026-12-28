#include "cf/turbulence/SpalartAllmaras.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Log.h"

namespace cf
{

scalar SpalartAllmaras::fv1(scalar chi)
{
    const scalar c = std::max(chi, 0.0);
    const scalar c3 = c * c * c;
    return c3 / (c3 + Cv1 * Cv1 * Cv1);
}

scalar SpalartAllmaras::fw(scalar r)
{
    const scalar rr = std::max(r, 0.0);
    const scalar r6 = std::pow(rr, 6.0);
    const scalar g = rr + Cw2 * (r6 - rr);
    const scalar g6 = std::pow(std::max(g, 0.0), 6.0);
    const scalar c3 = Cw3 * Cw3 * Cw3;
    const scalar c36 = c3 * c3;
    return g * std::pow((1.0 + c36) / (g6 + c36), 1.0 / 6.0);
}

SpalartAllmaras::SpalartAllmaras(const polyMesh& mesh, volVectorField& U,
                                 const surfaceScalarField& phi, scalar nu,
                                 const Schemes& schemes, const TurbulenceConfig& cfg)
    : RansModel(mesh, U, phi, nu, schemes, cfg, "nuTilda")
{
}

void SpalartAllmaras::initializeFields()
{
    // Seed nuTilda so the model starts with the eddy viscosity the intensity
    // and length scale imply in the k-omega equilibrium used by the other
    // models: nut0 = sqrt(k0) Cmu^(1/4) L, and nuTilda ~ nut / fv1.
    const scalar u = uReference();
    const scalar k0 = 1.5 * std::pow(u * cfg_.intensity, 2);
    const scalar nut0 = std::sqrt(std::max(k0, turb::kFloor)) * std::pow(0.09, 0.25)
                      * lengthScale();
    const scalar nuT0 = std::max(nut0, turb::dissFloor);
    initializeUniform(k0, nuT0);
    log::info("turbulence spalartAllmaras: uRef=", u, " nuTilda0=", nuT0,
              " lengthScale=", lengthScale());
}

Field<scalar> SpalartAllmaras::kDiffusivity() const
{
    return Field<scalar>(static_cast<std::size_t>(mesh_.nCells()), 0.0);
}

Field<scalar> SpalartAllmaras::destructionSp() const
{
    return Field<scalar>(static_cast<std::size_t>(mesh_.nCells()), 0.0);
}

scalar SpalartAllmaras::wallDissipation(const WallState&, scalar, scalar) const
{
    // Dirichlet wall value of nuTilda
    return 0.0;
}

void SpalartAllmaras::solveDissipation(scalar dt)
{
    const Field<scalar> old = diss_.internalField();
    const auto& vol = mesh_.cellVolumes();
    const auto& y = cellWallDistance();
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    const Field<Vector> gradNu = fvc::grad(diss_, schemes_.grad);

    fvMatrix eqn(mesh_, viewOf(diss_), "nuTildaEqn");
    eqn.schemes() = schemes_;
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        fvm::ScalarHistory& h = histFor("nuTilda");
        const bool quad = fvm::ddtScheme(eqn, old, dt, schemes_, "nuTilda",
                                         h.hist(), "turbulence");
        h.roll(old, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);

    // diffusion (1/sigma) div((nu + nuTilda) grad nuTilda); the wall faces are
    // Dirichlet nuTilda = 0, so the face diffusivity there is nu/sigma
    Field<scalar> gammaCell(nC);
    for (std::size_t c = 0; c < nC; ++c) gammaCell[c] = nu_ + std::max(old[c], 0.0);
    Field<scalar> faceG = harmonicFaceGamma(mesh_, gammaCell);
    for (scalar& g : faceG) g /= sigma;
    for (const label f : wallFaces_)
    {
        faceG[static_cast<std::size_t>(f)] = nu_ / sigma;
    }
    fvm::laplacianFace(eqn, faceG, schemes_.laplacian, -1);

    Field<scalar> sp(nC, 0.0);
    Field<scalar> rhs(nC, 0.0);
    const scalar kap2 = turb::kappa * turb::kappa;
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar nuT = std::max(old[c], 0.0);
        const scalar d = std::max(y[c], 1e-12);
        const scalar chi = nuT / nu_;
        const scalar f1 = fv1(chi);
        const scalar f2 = 1.0 - chi / (1.0 + chi * f1);
        const scalar st = std::max(strain_[c] + nuT * f2 / (kap2 * d * d),
                                   0.3 * strain_[c]);
        const scalar ft2 = Ct3 * std::exp(-Ct4 * chi * chi);
        const scalar prod = Cb1 * (1.0 - ft2) * st * nuT;
        const scalar r = std::min(st > 0 ? nuT / (st * kap2 * d * d) : rLimit, rLimit);
        const scalar cw = Cw1 * fw(r) - (Cb1 / kap2) * ft2;
        const scalar cross = Cb2 / sigma * dot(gradNu[c], gradNu[c]);
        rhs[c] = vol[c] * (prod + cross);
        if (cw > 0)
        {
            // linearised implicit sink -cw nuTilda^2/d^2
            sp[c] = vol[c] * cw * nuT / (d * d);
        }
        else
        {
            rhs[c] += -vol[c] * cw * nuT * nuT / (d * d);
        }
    }
    fvm::sp(eqn, sp, 1);
    for (label c = 0; c < mesh_.nCells(); ++c)
    {
        eqn.addRhs(c, 0, rhs[static_cast<std::size_t>(c)]);
    }

    eqn.solve(fvMatrix::Controls{turb::linearTol, turb::linearMaxIter, 2, "", nullptr});

    const Field<scalar>& x = eqn.solution()[0];
    const scalar rl = cfg_.relaxation;
    for (std::size_t c = 0; c < old.size(); ++c)
    {
        const scalar v = old[c] + rl * (x[c] - old[c]);
        // positive SA branch: nuTilda never goes negative
        diss_.internalField()[c] = std::max(v, 0.0);
    }
}

void SpalartAllmaras::updateNut()
{
    for (std::size_t c = 0; c < nut_.size(); ++c)
    {
        const scalar nuT = std::max(diss_.internalField()[c], 0.0);
        nut_[c] = std::max(nuT * fv1(nuT / nu_), 0.0);
    }
}

void SpalartAllmaras::updateTurbDissipation()
{
    // SA transports no dissipation scale; the equilibrium estimate of the
    // dissipation rate is the production nut |S|^2
    eps_ = prod_;
}

} // namespace cf
