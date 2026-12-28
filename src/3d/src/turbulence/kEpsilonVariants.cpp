#include "cf/turbulence/KEpsilonVariants.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Log.h"
#include "gradU.h"

namespace cf
{
namespace
{

/// Shared explicit-relaxed write-back of one turbulence field.
template<typename FieldT>
void relaxField(FieldT& field, const Field<scalar>& x, scalar rl, scalar floor)
{
    for (std::size_t c = 0; c < field.size(); ++c)
    {
        const scalar v = field[c] + rl * (x[c] - field[c]);
        field[c] = std::max(v, floor);
    }
}

} // namespace

// ---------------------------------------------------------------------------
// realizable k-epsilon
// ---------------------------------------------------------------------------

KEpsilonRealizable::KEpsilonRealizable(const polyMesh& mesh, volVectorField& U,
                                       const surfaceScalarField& phi, scalar nu,
                                       const Schemes& schemes,
                                       const TurbulenceConfig& cfg)
    : KEpsilon(mesh, U, phi, nu, schemes, cfg)
{
}

void KEpsilonRealizable::initializeFields()
{
    // the realizable model has no single C_mu; the initial equilibrium uses
    // the standard log-layer value 0.09, the same one its wall function uses
    const scalar u = uReference();
    const scalar k0 = 1.5 * std::pow(u * cfg_.intensity, 2);
    const scalar e0 = std::pow(KEpsilon::Cmu, 0.25)
                    * std::pow(std::max(k0, turb::kFloor), 1.5)
                    / lengthScale();
    initializeUniform(k0, e0);
    log::info("turbulence kEpsilonRealizable: uRef=", u, " k0=", k0,
              " eps0=", e0, " lengthScale=", lengthScale());
}

void KEpsilonRealizable::solveDissipation(scalar dt)
{
    const Field<scalar> eOld = diss_.internalField();
    const auto& vol = mesh_.cellVolumes();

    fvMatrix eqn(mesh_, viewOf(diss_), "epsilonEqn");
    eqn.schemes() = schemes_;
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        fvm::ScalarHistory& h = histFor("epsilon");
        const bool quad = fvm::ddtScheme(eqn, eOld, dt, schemes_, "epsilon",
                                         h.hist(), "turbulence");
        h.roll(eOld, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);

    Field<scalar> sigma(static_cast<std::size_t>(mesh_.nCells()), 1.0 / sigmaE);
    Field<scalar> gamma(static_cast<std::size_t>(mesh_.nCells()));
    for (std::size_t c = 0; c < gamma.size(); ++c)
    {
        gamma[c] = nu_ + nut_[c] * sigma[c];
    }
    fvm::laplacianFace(eqn, diffusionFace(gamma, sigma), schemes_.laplacian, -1);

    // realizable epsilon production C1 S eps (S = |S| = sqrt(2 S:S)) and
    // destruction C2 eps^2/(k + sqrt(nu eps)), the latter implicit in eps
    Field<scalar> destr(static_cast<std::size_t>(mesh_.nCells()));
    for (std::size_t c = 0; c < gamma.size(); ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar e = std::max(eOld[c], turb::dissFloor);
        const scalar S = strain_[c];
        const scalar eta = S * k / e;
        const scalar C1 = std::max(0.43, eta / (eta + 5.0));
        eqn.addRhs(static_cast<label>(c), 0, vol[c] * C1 * S * e);
        destr[c] = vol[c] * C2 * e / (k + std::sqrt(nu_ * e));
    }
    fvm::sp(eqn, destr, 1);

    eqn.solve(fvMatrix::Controls{turb::linearTol, turb::linearMaxIter, 2, "", nullptr});

    const Field<scalar>& x = eqn.solution()[0];
    relaxField(diss_.internalField(), x, cfg_.relaxation, turb::dissFloor);
}

void KEpsilonRealizable::updateNut()
{
    Field<Vector> gradU[3];
    turb_detail::computeGradU(mesh_, U_, schemes_, gradU);

    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    for (std::size_t c = 0; c < nC; ++c)
    {
        scalar S[3][3];
        scalar O[3][3];
        scalar s2 = 0, o2 = 0;
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                const scalar gij = gradU[i][c][j];
                const scalar gji = gradU[j][c][i];
                S[i][j] = 0.5 * (gij + gji);
                O[i][j] = 0.5 * (gij - gji);
                s2 += S[i][j] * S[i][j];
                o2 += O[i][j] * O[i][j];
            }
        }
        scalar traceS3 = 0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    traceS3 += S[i][j] * S[j][k] * S[k][i];
        const scalar Ustar = std::sqrt(s2 + o2);
        scalar Cmu = 0.09;
        if (s2 > 1e-300)
        {
            const scalar W = traceS3 / std::pow(s2, 1.5);
            const scalar arg = std::max(-1.0, std::min(1.0,
                                                      std::sqrt(6.0) * W));
            const scalar phi = std::acos(arg) / 3.0;
            const scalar As = std::sqrt(6.0) * std::cos(phi);
            const scalar k = std::max(k_.internalField()[c], turb::kFloor);
            const scalar e = std::max(diss_.internalField()[c], turb::dissFloor);
            const scalar denom = A0 + As * k * Ustar / e;
            if (denom > 0 && std::isfinite(denom))
            {
                Cmu = 1.0 / denom;
            }
        }
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar e = std::max(diss_.internalField()[c], turb::dissFloor);
        nut_[c] = std::max(Cmu * k * k / e, 0.0);
    }
}

// ---------------------------------------------------------------------------
// RNG k-epsilon
// ---------------------------------------------------------------------------

KEpsilonRNG::KEpsilonRNG(const polyMesh& mesh, volVectorField& U,
                         const surfaceScalarField& phi, scalar nu,
                         const Schemes& schemes, const TurbulenceConfig& cfg)
    : KEpsilon(mesh, U, phi, nu, schemes, cfg)
{
}

void KEpsilonRNG::initializeFields()
{
    const scalar u = uReference();
    const scalar k0 = 1.5 * std::pow(u * cfg_.intensity, 2);
    const scalar e0 = std::pow(CmuRNG, 0.25)
                    * std::pow(std::max(k0, turb::kFloor), 1.5)
                    / lengthScale();
    initializeUniform(k0, e0);
    log::info("turbulence kEpsilonRNG: uRef=", u, " k0=", k0, " eps0=", e0,
              " lengthScale=", lengthScale());
}

Field<scalar> KEpsilonRNG::kDiffusivity() const
{
    return Field<scalar>(static_cast<std::size_t>(mesh_.nCells()), 1.0 / sigmaK);
}

void KEpsilonRNG::solveDissipation(scalar dt)
{
    const Field<scalar> eOld = diss_.internalField();
    const auto& vol = mesh_.cellVolumes();

    fvMatrix eqn(mesh_, viewOf(diss_), "epsilonEqn");
    eqn.schemes() = schemes_;
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        fvm::ScalarHistory& h = histFor("epsilon");
        const bool quad = fvm::ddtScheme(eqn, eOld, dt, schemes_, "epsilon",
                                         h.hist(), "turbulence");
        h.roll(eOld, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);

    Field<scalar> sigma(static_cast<std::size_t>(mesh_.nCells()), 1.0 / sigmaE);
    Field<scalar> gamma(static_cast<std::size_t>(mesh_.nCells()));
    for (std::size_t c = 0; c < gamma.size(); ++c)
    {
        gamma[c] = nu_ + nut_[c] * sigma[c];
    }
    fvm::laplacianFace(eqn, diffusionFace(gamma, sigma), schemes_.laplacian, -1);

    const Field<scalar> pk = kProduction();
    Field<scalar> destr(static_cast<std::size_t>(mesh_.nCells()));
    for (std::size_t c = 0; c < gamma.size(); ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar e = std::max(eOld[c], turb::dissFloor);
        const scalar eta = strain_[c] * k / e;
        const scalar e3 = eta * eta * eta;
        const scalar R = CmuRNG * e3 * (1.0 - eta / eta0)
                       / (1.0 + beta * e3);
        eqn.addRhs(static_cast<label>(c), 0, vol[c] * C1e * e * pk[c] / k);
        // the R term can turn the effective destruction negative at very high
        // strain rates; the diagonal is kept non-negative (floored at zero)
        destr[c] = std::max(0.0, vol[c] * (C2e + R) * e / k);
    }
    fvm::sp(eqn, destr, 1);

    eqn.solve(fvMatrix::Controls{turb::linearTol, turb::linearMaxIter, 2, "", nullptr});

    const Field<scalar>& x = eqn.solution()[0];
    relaxField(diss_.internalField(), x, cfg_.relaxation, turb::dissFloor);
}

void KEpsilonRNG::updateNut()
{
    for (std::size_t c = 0; c < nut_.size(); ++c)
    {
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar e = std::max(diss_.internalField()[c], turb::dissFloor);
        nut_[c] = std::max(CmuRNG * k * k / e, 0.0);
    }
}

void KEpsilonRNG::wallEquilibrium(const WallState& ws, scalar y, scalar& kEq,
                                  scalar& dissEq) const
{
    kEq = ws.uTau * ws.uTau / std::sqrt(CmuRNG);
    dissEq = std::pow(ws.uTau, 3) / (turb::kappa * y);
}

} // namespace cf
