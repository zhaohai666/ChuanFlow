#include "cf/turbulence/AdvancedTurbulence.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Log.h"

namespace cf
{

SasFieldModel::SasFieldModel(const polyMesh& mesh, volVectorField& U,
                             const surfaceScalarField& phi, scalar nu,
                             const Schemes& schemes, const TurbulenceConfig& cfg)
    : KEpsilon(mesh, U, phi, nu, schemes, cfg),
      lsas_(static_cast<std::size_t>(mesh.nCells()), 0.0)
{
}

void SasFieldModel::updateNut()
{
    KEpsilon::updateNut();
    const Field<scalar>& y = cellWallDistance();
    for (std::size_t c = 0; c < nut_.size(); ++c)
    {
        const scalar yc = std::max(y[c], 1e-12);
        const scalar len = cfg_.sasC * turb::kappa * yc;
        lsas_[c] = len;
        const scalar nutSas = len * len * std::max(strain_[c], 0.0);
        nut_[c] = std::min(std::max(nut_[c], 0.0), nutSas);
    }
}

V2fFieldModel::V2fFieldModel(const polyMesh& mesh, volVectorField& U,
                             const surfaceScalarField& phi, scalar nu,
                             const Schemes& schemes, const TurbulenceConfig& cfg)
    : KEpsilon(mesh, U, phi, nu, schemes, cfg),
      v2_(mesh, "v2", 0.0), f_(mesh, "f", 0.0),
      timeScale_(static_cast<std::size_t>(mesh.nCells()), 0.0)
{
    for (const polyMesh::Patch& p : mesh.patches())
    {
        const label id = mesh.patchIdByName(p.name);
        const bool wall = p.type == "wall";
        v2_.setPatchValue(id, wall ? "fixedValue" : "zeroGradient", 0.0);
        f_.setPatchValue(id, wall ? "fixedValue" : "zeroGradient", 0.0);
    }
}

void V2fFieldModel::initializeFields()
{
    KEpsilon::initializeFields();
    v2_.internalField() = k_.internalField();
    f_.internalField().assign(f_.internalField().size(), 0.0);
    updateNut();
}

void V2fFieldModel::solveDissipation(scalar dt)
{
    KEpsilon::solveDissipation(dt);
    const auto& vol = mesh_.cellVolumes();
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    Field<scalar> L2(nC, 0.0), sp(nC, 0.0), rhs(nC, 0.0);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar e = std::max(diss_.internalField()[c], turb::dissFloor);
        const scalar sqrtT = std::sqrt(std::max(nu_ / e, 0.0));
        const scalar T = std::max(k / e, cfg_.v2fCt * sqrtT);
        timeScale_[c] = T;
        const scalar y = std::max(cellWallDistance()[c], 1e-12);
        const scalar L = cfg_.v2fCl * std::max(y, std::pow(std::max(nu_, 0.0) * nu_ * nu_ / e, 0.25));
        L2[c] = L * L;
        sp[c] = vol[c];
        const scalar v2old = (c < v2_.internalField().size())
                                 ? std::max(v2_.internalField()[c], 0.0)
                                 : k;
        const scalar ratio = v2old / k;
        rhs[c] = vol[c] * ((cfg_.v2fC1 - 1.0) / T * (ratio - 2.0 / 3.0)
                           - cfg_.v2fC2 * prod_[c] / (k * T));
    }
    fvMatrix eqnF(mesh_, viewOf(f_), "fEqn");
    eqnF.schemes() = schemes_;
    eqnF.schemes().relaxation = 1.0;
    fvm::laplacian(eqnF, L2, schemes_.laplacian, -1);
    fvm::sp(eqnF, sp, +1);
    for (std::size_t c = 0; c < nC; ++c)
        eqnF.addRhs(static_cast<label>(c), 0, rhs[c]);
    const SolverReport rep = eqnF.solve(fvMatrix::Controls{1e-8, 2000, 2, "", nullptr});
    if (!rep.converged)
        cfFatal("v2f: elliptic f solve did not converge");
    const Field<scalar>& fnew = eqnF.solution()[0];
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar f = std::isfinite(fnew[c]) ? fnew[c] : 0.0;
        f_.internalField()[c] = 0.5 * f + 0.5 * f_.internalField()[c];
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        scalar ratio = 2.0 / 3.0 + f_.internalField()[c] * timeScale_[c];
        ratio = std::min(std::max(ratio, 0.05), 1.5);
        v2_.internalField()[c] = k * ratio;
    }
}

void V2fFieldModel::updateNut()
{
    const std::size_t nC = nut_.size();
    if (timeScale_.size() != nC) timeScale_.assign(nC, 0.0);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar e = std::max(diss_.internalField()[c], turb::dissFloor);
        const scalar T = timeScale_[c] > 0
            ? timeScale_[c]
            : std::max(k / e, cfg_.v2fCt * std::sqrt(std::max(nu_ / e, 0.0)));
        timeScale_[c] = T;
        const scalar v2 = c < v2_.internalField().size()
            ? std::max(v2_.internalField()[c], 0.0) : k;
        const scalar nutV2f = cfg_.v2fCmu * v2 * T;
        const scalar nutKe = 0.09 * k * k / e;
        nut_[c] = std::max(std::min(nutV2f, nutKe), 0.0);
    }
}

} // namespace cf
