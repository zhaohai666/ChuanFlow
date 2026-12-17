#pragma once

#include "cf/turbulence/KOmegaSST.h"

namespace cf
{

/// SST-based delayed detached-eddy simulation (DDES).
///
/// Built on kOmegaSST: the RANS length scale l_RANS = sqrt(k)/(betaStar omega)
/// and the LES length l_LES = C_DES Delta (Delta = V^(1/3)) are blended by the
/// delayed shielding function of Spalart et al. (2006):
///   r_d = (nut + nu)/(kappa^2 d^2 max(|S|, 1e-10))
///   f_d = 1 - tanh((C_d1 r_d)^C_d2),  C_d1 = 8, C_d2 = 3
///   l_DDES = l_RANS - f_d max(0, l_RANS - l_LES)
/// and the k-equation destruction betaStar k omega is multiplied by
/// F_DES = l_RANS / l_DDES (the SST-DES destruction substitution; equal to 1
/// where the model stays RANS, so an attached wall-function layer where
/// f_d -> 0 reproduces kOmegaSST exactly). The eddy viscosity keeps the SST
/// formula, as in the SST-DES formulation.
class DesDDES : public KOmegaSST
{
public:
    DesDDES(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
            scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "ddes"; }
    const Field<scalar>& hybridLength() const { return length_; }
    const Field<scalar>& shielding() const { return fdelay_; }

    static constexpr scalar Cd1 = 8.0;
    static constexpr scalar Cd2 = 3.0;

protected:
    void initializeFields() override;
    void preSolve(scalar dt) override;
    Field<scalar> destructionSp() const override;
    const Field<scalar>* auxField() const override { return &length_; }
    std::string auxFieldName() const override { return "ddesLength"; }
    virtual void updateShielding();

    scalar cDES_ = 0.61;
    Field<scalar> length_;
    Field<scalar> lRans_;
    Field<scalar> lLes_;
    Field<scalar> fdelay_;
    Field<scalar> fhyb_;
    Field<scalar> fdes_;
};

/// SST-based improved DDES (IDDES; Shur et al. 2008). Adds to DDES the
/// background blending function of the wall-modelled LES branch:
///   alpha = max(0.25 - d/Delta, -5)
///   f_B = min(2 exp(-9 alpha^2), 1)
///   f_hyb = max(1 - f_d, f_B)
///   f_hill = 2 exp(-11.09 alpha^2)  (alpha > 0)
///          = 2 exp(-9 alpha^2)      (alpha <= 0)
///   r_d,nut = min(nut/(max(|S|,1e-10) (kappa d)^2), 10)
///   ft = tanh((ct^2 r_d,nut)^3), fl = tanh((cl^2 r_d,nut)^10),
///   ct = 1.63, cl = 3.55,  f_amp = 1 - max(ft, fl)
///   f_e = max(f_hill - 1, 0) f_amp
///   l_IDDES = f_hyb (1 + f_e) l_RANS + (1 - f_hyb) l_LES
/// with Delta = V^(1/3) (h_max is taken equal to Delta; the SST eddy-viscosity
/// elevation Psi of the SA-IDDES form is 1 here). Near a wall f_B = 1 restores
/// the RANS length and f_e elevates it in the wall-modelled LES mode, so
/// l_IDDES >= l_RANS there and the destruction factor F_DES = l_RANS/l_IDDES
/// drops below 1, which is how IDDES differs from DDES on a wall-function mesh.
class DesIDDES : public DesDDES
{
public:
    DesIDDES(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
             scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "iddes"; }
    std::string auxFieldName() const override { return "iddesLength"; }

    static constexpr scalar ct = 1.63;
    static constexpr scalar cl = 3.55;

protected:
    void updateShielding() override;
};

} // namespace cf
