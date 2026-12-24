#pragma once

#include "cf/turbulence/RsmModel.h"
#include "cf/turbulence/TurbulenceModel.h"

namespace cf
{

/// 5.649 (P1-10): field-level LRR/SSG Reynolds-stress model behind the main
/// solver's `turbulence{ model lrrRsm|ssgRsm; }` entry. It owns an RsmModel
/// (six stress transport equations + epsilon) and mirrors its nut/face state
/// onto the RansModel base so SIMPLE/PISO and the energy model consume it
/// through the standard IEddyViscosity path.
class RsmFieldModel : public RansModel
{
public:
    RsmFieldModel(const polyMesh& mesh, volVectorField& U,
                  const surfaceScalarField& phi, scalar nu,
                  const Schemes& schemes, const TurbulenceConfig& cfg, bool ssg);
    std::string name() const override { return cfg_.model; }
    std::string dissipationName() const override { return "epsilon"; }
    bool transportsK() const override { return true; }
    std::vector<std::pair<std::string, const Field<scalar>*>> extraAuxFields() const override;

protected:
    void initializeFields() override {}
    bool hasDissipation() const override { return false; }
    bool fieldLevelUpdate(scalar dt) override;
    void solveDissipation(scalar) override {}
    void updateNut() override {}
    void updateTurbDissipation() override {}
    Field<scalar> kDiffusivity() const override { return Field<scalar>(); }
    Field<scalar> destructionSp() const override { return Field<scalar>(); }
    scalar wallDissipation(const WallState&, scalar, scalar) const override { return 0.0; }

private:
    RsmModel rsm_;
    bool ssg_ = false;
};

/// 5.649 (P1-10): field-level algebraic LES closures for the main solver:
/// dynamic Smagorinsky (scale-similarity Germano identity with a face-filtered
/// test field, local clipping) and WMLES (min(kappa y (1-exp(-y+/A+)), Cdes
/// Delta) length with wall distance and friction velocity).
class LesFieldModel : public RansModel
{
public:
    LesFieldModel(const polyMesh& mesh, volVectorField& U,
                  const surfaceScalarField& phi, scalar nu,
                  const Schemes& schemes, const TurbulenceConfig& cfg, bool wmles);
    std::string name() const override { return wmles_ ? "wmles" : "dynamicSmagorinsky"; }
    std::string dissipationName() const override { return "none"; }
    bool transportsK() const override { return false; }
    const Field<scalar>& cs2() const { return cs2_; }

protected:
    void initializeFields() override {}
    bool hasDissipation() const override { return wmles_; }
    bool wallFunctionLayer() const override { return wmles_; }
    bool fieldLevelUpdate(scalar dt) override;
    void solveDissipation(scalar) override {}
    void updateNut() override {}
    void updateTurbDissipation() override {}
    Field<scalar> kDiffusivity() const override { return Field<scalar>(); }
    Field<scalar> destructionSp() const override { return Field<scalar>(); }
    scalar wallDissipation(const WallState&, scalar, scalar) const override { return 0.0; }

private:
    bool wmles_ = false;
    Field<scalar> cs2_;
};

} // namespace cf
