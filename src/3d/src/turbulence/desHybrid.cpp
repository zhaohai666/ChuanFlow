#include "cf/turbulence/DesHybrid.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

DesDDES::DesDDES(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
                 scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg)
    : KOmegaSST(mesh, U, phi, nu, schemes, cfg),
      length_(static_cast<std::size_t>(mesh.nCells()), 0.0),
      lRans_(static_cast<std::size_t>(mesh.nCells()), 0.0),
      lLes_(static_cast<std::size_t>(mesh.nCells()), 0.0),
      fdelay_(static_cast<std::size_t>(mesh.nCells()), 0.0),
      fhyb_(static_cast<std::size_t>(mesh.nCells()), 1.0),
      fdes_(static_cast<std::size_t>(mesh.nCells()), 1.0)
{
    cDES_ = cfg.cDES;
    if (!(cDES_ > 0)) cfFatal("ddes: C_DES must be positive");
}

void DesDDES::initializeFields()
{
    KOmegaSST::initializeFields();
    updateShielding();
}

void DesDDES::preSolve(scalar dt)
{
    (void)dt;
    updateShielding();
}

void DesDDES::updateShielding()
{
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    const auto& y = cellWallDistance();
    const auto& vol = mesh_.cellVolumes();
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar w = std::max(diss_.internalField()[c], turb::dissFloor);
        const scalar lRans = std::sqrt(k) / (betaStar * w);
        const scalar delta = std::cbrt(vol[c]);
        const scalar lLes = cDES_ * delta;
        // SST RANS eddy viscosity for the shield's velocity scale
        const scalar f2c = f2(k, w, y[c], nu_);
        const scalar nutSST = std::max(a1 * k / std::max(a1 * w, strain_[c] * f2c), 0.0);
        const scalar d = std::max(y[c], 1e-12);
        const scalar rd = (nutSST + nu_)
                        / (turb::kappa * turb::kappa * d * d * std::max(strain_[c], 1e-10));
        const scalar fd = 1.0 - std::tanh(std::pow(Cd1 * rd, Cd2));
        const scalar lHyb = lRans - fd * std::max(0.0, lRans - lLes);
        lRans_[c] = lRans;
        lLes_[c] = lLes;
        fdelay_[c] = fd;
        fhyb_[c] = 1.0 - fd;
        length_[c] = std::max(lHyb, 1e-12);
        fdes_[c] = lRans / length_[c];
    }
}

Field<scalar> DesDDES::destructionSp() const
{
    Field<scalar> sp = KOmegaSST::destructionSp();
    for (std::size_t c = 0; c < sp.size(); ++c) sp[c] *= fdes_[c];
    return sp;
}

DesIDDES::DesIDDES(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
                   scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg)
    : DesDDES(mesh, U, phi, nu, schemes, cfg)
{
}

void DesIDDES::updateShielding()
{
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    const auto& y = cellWallDistance();
    const auto& vol = mesh_.cellVolumes();
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar w = std::max(diss_.internalField()[c], turb::dissFloor);
        const scalar lRans = std::sqrt(k) / (betaStar * w);
        const scalar delta = std::cbrt(vol[c]);
        const scalar lLes = cDES_ * delta;
        const scalar f2c = f2(k, w, y[c], nu_);
        const scalar nutSST = std::max(a1 * k / std::max(a1 * w, strain_[c] * f2c), 0.0);
        const scalar d = std::max(y[c], 1e-12);
        const scalar s = std::max(strain_[c], 1e-10);
        const scalar rd = (nutSST + nu_)
                        / (turb::kappa * turb::kappa * d * d * s);
        const scalar fd = 1.0 - std::tanh(std::pow(Cd1 * rd, Cd2));

        const scalar alpha = std::max(0.25 - d / delta, -5.0);
        const scalar fB = std::min(2.0 * std::exp(-9.0 * alpha * alpha), 1.0);
        const scalar fhyb = std::max(1.0 - fd, fB);

        const scalar fHill = alpha > 0
            ? 2.0 * std::exp(-11.09 * alpha * alpha)
            : 2.0 * std::exp(-9.0 * alpha * alpha);
        const scalar rdNut = std::min(nutSST / (s * turb::kappa * turb::kappa * d * d), 10.0);
        const scalar ft = std::tanh(std::pow(ct * ct * rdNut, 3.0));
        const scalar fl = std::tanh(std::pow(cl * cl * rdNut, 10.0));
        const scalar fAmp = 1.0 - std::max(ft, fl);
        const scalar fRestore = std::max(fHill - 1.0, 0.0) * fAmp;

        const scalar lHyb = fhyb * (1.0 + fRestore) * lRans + (1.0 - fhyb) * lLes;
        lRans_[c] = lRans;
        lLes_[c] = lLes;
        fdelay_[c] = fd;
        fhyb_[c] = fhyb;
        length_[c] = std::max(lHyb, 1e-12);
        fdes_[c] = lRans / length_[c];
    }
}

} // namespace cf
