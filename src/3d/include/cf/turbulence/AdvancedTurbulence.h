#pragma once

#include "cf/turbulence/KEpsilon.h"

namespace cf
{

/// 5.652 (P1-10): scale-adaptive simulation (SAS). Standard k-epsilon
/// transport is kept, while nut is limited by the SAS von-Karman scale
///   L_vk = kappa * y,  nut <= (C_sas * L_vk)^2 * |S|
/// so the model can depart from the equilibrium RANS eddy viscosity when the
/// resolved strain supplies a shorter scale.
class SasFieldModel : public KEpsilon
{
public:
    SasFieldModel(const polyMesh& mesh, volVectorField& U,
                  const surfaceScalarField& phi, scalar nu,
                  const Schemes& schemes, const TurbulenceConfig& cfg);
    std::string name() const override { return "sas"; }
    const Field<scalar>& sasLength() const { return lsas_; }

protected:
    void updateNut() override;

private:
    Field<scalar> lsas_;
};

/// 5.652 (P1-10): v2-f elliptic-relaxation model on the k-epsilon base.
/// The elliptic equation
///   -div(L^2 grad f) + f = (C1-1)/T (v2/k - 2/3) - C2 P/(k T)
/// supplies the wall-normal stress damping v2 and the turbulence time scale
/// T = max(k/epsilon, Ct sqrt(nu/epsilon)); nut = Cmu v2 T capped by k-epsilon.
class V2fFieldModel : public KEpsilon
{
public:
    V2fFieldModel(const polyMesh& mesh, volVectorField& U,
                  const surfaceScalarField& phi, scalar nu,
                  const Schemes& schemes, const TurbulenceConfig& cfg);
    std::string name() const override { return "v2f"; }
    const Field<scalar>& v2() const { return v2_.internalField(); }
    const Field<scalar>& ellipticF() const { return f_.internalField(); }

protected:
    void initializeFields() override;
    void solveDissipation(scalar dt) override;
    void updateNut() override;

private:
    volScalarField v2_;
    volScalarField f_;
    Field<scalar> timeScale_;
};

} // namespace cf
