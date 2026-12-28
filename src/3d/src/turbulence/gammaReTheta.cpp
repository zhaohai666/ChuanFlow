#include "cf/turbulence/GammaReTheta.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "gradU.h"

namespace cf
{
namespace
{

scalar clamp01(scalar v) { return std::min(std::max(v, 0.0), 1.0); }

inline scalar gradComp(const Field<Vector> gradU[3], std::size_t c, int i, int j)
{
    return gradU[i][c][static_cast<std::size_t>(j)];
}

/// vorticity magnitude Omega = sqrt(2 Omega_ij Omega_ij)
scalar OmegaValue(const Field<Vector> gradU[3], std::size_t c)
{
    scalar o2 = 0;
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            const scalar sk = 0.5 * (gradComp(gradU, c, i, j) - gradComp(gradU, c, j, i));
            o2 += sk * sk;
        }
    }
    return std::sqrt(2.0 * o2);
}

/// dUs/ds and |U| from the velocity and its gradient tensor
void localFlow(scalar ux, scalar uy, scalar uz, const Field<Vector> gradU[3], std::size_t c,
               scalar& magU, scalar& dUsds)
{
    magU = std::sqrt(ux * ux + uy * uy + uz * uz);
    dUsds = 0.0;
    if (magU <= 0) return;
    const scalar acc0 = ux * gradComp(gradU, c, 0, 0) + uy * gradComp(gradU, c, 0, 1)
                      + uz * gradComp(gradU, c, 0, 2);
    const scalar acc1 = ux * gradComp(gradU, c, 1, 0) + uy * gradComp(gradU, c, 1, 1)
                      + uz * gradComp(gradU, c, 1, 2);
    const scalar acc2 = ux * gradComp(gradU, c, 2, 0) + uy * gradComp(gradU, c, 2, 1)
                      + uz * gradComp(gradU, c, 2, 2);
    dUsds = (ux * acc0 + uy * acc1 + uz * acc2) / (magU * magU);
}

} // namespace

scalar GammaReTheta::ReThetacOf(scalar ReThetat)
{
    const scalar r = std::max(ReThetat, 0.0);
    if (r <= 1870.0)
    {
        return r - 396.035e-2 + 120.656e-4 * r - 868.230e-6 * r * r
             + 696.506e-9 * r * r * r - 174.105e-12 * r * r * r * r;
    }
    return r - 593.11 - 0.482 * (r - 1870.0);
}

scalar GammaReTheta::FlengthOf(scalar ReThetat, scalar Fsublayer)
{
    const scalar r = std::max(ReThetat, 0.0);
    scalar f = 0.3188;
    if (r < 400.0)
    {
        f = 398.189e-1 - 119.270e-4 * r - 132.567e-6 * r * r;
    }
    else if (r < 596.0)
    {
        f = 263.404 - 123.939e-2 * r + 194.548e-5 * r * r
          - 101.695e-8 * r * r * r;
    }
    else if (r < 1200.0)
    {
        f = 0.5 - 3e-4 * (r - 596.0);
    }
    return f * (1.0 - Fsublayer) + 40.0 * Fsublayer;
}

scalar GammaReTheta::FonsetOf(scalar Rev, scalar ReThetac, scalar RT)
{
    const scalar rc = std::max(ReThetac, 1e-12);
    const scalar f1 = Rev / (vnn * rc);
    const scalar f2 = std::min(std::max(f1, std::pow(f1, 4.0)), 2.0);
    const scalar rt3 = std::pow(std::max(RT, 0.0) / 2.5, 3.0);
    const scalar f3 = std::max(1.0 - rt3, 0.0);
    return std::max(f2 - f3, 0.0);
}

scalar GammaReTheta::ReThetat0Of(scalar Tu, scalar dUsds, scalar nu, scalar Us)
{
    if (!(Us > 0) || !(nu > 0)) return 20.0;
    const scalar tu = std::max(Tu, 0.027);
    scalar lambda = 0.0;
    scalar thetat = 0.0;
    for (int it = 0; it < 50; ++it)
    {
        const scalar lambda0 = lambda;
        scalar Flambda = 1.0;
        if (tu <= 1.3)
        {
            Flambda = dUsds <= 0
                ? 1.0 - (-12.986 * lambda - 123.66 * lambda * lambda
                         - 405.689 * lambda * lambda * lambda)
                            * std::exp(-std::pow(tu / 1.5, 1.5))
                : 1.0 + 0.275 * (1.0 - std::exp(-35.0 * lambda))
                            * std::exp(-tu / 0.5);
            const scalar base = (1173.51 - 589.428 * tu + 0.2196 / (tu * tu));
            thetat = base * Flambda * nu / Us;
        }
        else
        {
            Flambda = dUsds <= 0
                ? 1.0 - (-12.986 * lambda - 123.66 * lambda * lambda
                         - 405.689 * lambda * lambda * lambda)
                            * std::exp(-std::pow(tu / 1.5, 1.5))
                : 1.0 + 0.275 * (1.0 - std::exp(-35.0 * lambda)) * std::exp(-2.0 * tu);
            thetat = 331.50 * std::pow(tu - 0.5658, -0.671) * Flambda * nu / Us;
        }
        lambda = thetat * thetat / nu * dUsds;
        lambda = std::max(std::min(lambda, 0.1), -0.1);
        if (std::abs(lambda - lambda0) < 1e-6) break;
    }
    return std::max(thetat * Us / nu, 20.0);
}

GammaReTheta::GammaReTheta(const polyMesh& mesh, volVectorField& U,
                           const surfaceScalarField& phi, scalar nu,
                           const Schemes& schemes, const TurbulenceConfig& cfg)
    : KOmegaSST(mesh, U, phi, nu, schemes, cfg),
      gamma_(mesh, "gamma", 0.0),
      reTheta_(mesh, "ReThetat", 0.0),
      gammaEff_(static_cast<std::size_t>(mesh.nCells()), 0.0)
{
    if (!(cfg.gammaInlet >= 0.0 && cfg.gammaInlet <= 1.0))
        cfFatal("gammaReTheta: gammaInlet must be in [0, 1]");
    for (const polyMesh::Patch& p : mesh_.patches())
    {
        const label patch = mesh_.patchIdByName(p.name);
        const bool inlet = p.type == "inlet";
        gamma_.setPatchValue(patch, inlet ? "fixedValue" : "zeroGradient", cfg_.gammaInlet);
        reTheta_.setPatchValue(patch, inlet ? "fixedValue" : "zeroGradient", 0.0);
    }
}

void GammaReTheta::initializeFields()
{
    KOmegaSST::initializeFields();

    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    Field<Vector> gradU[3];
    turb_detail::computeGradU(mesh_, U_, schemes_, gradU);

    for (std::size_t c = 0; c < nC; ++c)
    {
        gamma_.internalField()[c] = cfg_.gammaInlet;
        const Vector& u = U_.internalField()[c];
        scalar magU = 0, dUsds = 0;
        localFlow(u[0], u[1], u[2], gradU, c, magU, dUsds);
        const scalar us = std::max(magU, 1e-10);
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar Tu = std::max(100.0 * std::sqrt((2.0 / 3.0) * k) / us, 0.027);
        reTheta_.internalField()[c] = ReThetat0Of(Tu, dUsds, nu_, us);
    }
    scalar rtMean = 0;
    for (std::size_t c = 0; c < nC; ++c) rtMean += reTheta_.internalField()[c];
    if (nC > 0) rtMean /= static_cast<scalar>(nC);
    for (const polyMesh::Patch& p : mesh_.patches())
    {
        if (p.type != "inlet") continue;
        const label patch = mesh_.patchIdByName(p.name);
        gamma_.setPatchValue(patch, "fixedValue", cfg_.gammaInlet);
        reTheta_.setPatchValue(patch, "fixedValue", rtMean);
    }
    gammaEff_ = gamma_.internalField();
    log::info("turbulence gammaReTheta: gammaInlet=", cfg_.gammaInlet,
              " ReThetat0 mean=", rtMean);
}

void GammaReTheta::preSolve(scalar dt)
{
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    const auto& y = cellWallDistance();

    Field<Vector> gradU[3];
    turb_detail::computeGradU(mesh_, U_, schemes_, gradU);

    Field<scalar> Us(nC), dUsds(nC), RT(nC), rt0(nC), Fthetat(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const Vector& u = U_.internalField()[c];
        scalar magU = 0, ds = 0;
        localFlow(u[0], u[1], u[2], gradU, c, magU, ds);
        Us[c] = std::max(magU, 1e-10);
        dUsds[c] = ds;
        const scalar k = std::max(k_.internalField()[c], turb::kFloor);
        const scalar w = std::max(diss_.internalField()[c], turb::dissFloor);
        RT[c] = k / (nu_ * w);
        const scalar Tu = std::max(100.0 * std::sqrt((2.0 / 3.0) * k) / Us[c], 0.027);
        rt0[c] = ReThetat0Of(Tu, ds, nu_, Us[c]);

        // freestream intermittency blending function
        const scalar rt = std::max(reTheta_.internalField()[c], 0.0);
        const scalar ybydelta = Us[c] * Us[c]
            / std::max(375.0 * std::max(OmegaValue(gradU, c), 0.0) * nu_ * std::max(rt, 1e-12),
                       1e-20);
        const scalar ReOmega = y[c] * y[c] * w / nu_;
        const scalar Fwake = std::exp(-std::pow(ReOmega / 1e5, 2.0));
        const scalar g1 = (gamma_.internalField()[c] - 1.0 / ce2) / (1.0 - 1.0 / ce2);
        Fthetat[c] = std::min(std::max(Fwake * std::exp(-std::pow(ybydelta, 4.0)),
                                       1.0 - g1 * g1),
                              1.0);
    }

    solveReTheta(dt, Fthetat, Us, rt0);

    // critical Reynolds number and intermittency
    Field<scalar> Flength(nC), Fonset(nC), Omega(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar rt = std::max(reTheta_.internalField()[c], 0.0);
        const scalar rc = ReThetacOf(rt);
        const scalar Fsub = std::exp(-std::pow(y[c] * y[c] * std::max(diss_.internalField()[c],
                                                                      turb::dissFloor)
                                               / (200.0 * nu_), 4.0));
        Flength[c] = FlengthOf(rt, Fsub);
        const scalar Rev = y[c] * y[c] * strain_[c] / nu_;
        Fonset[c] = FonsetOf(Rev, rc, RT[c]);
        Omega[c] = OmegaValue(gradU, c);
    }

    solveGamma(dt, Flength, Fonset, Omega, RT);

    // effective intermittency including the separation branch
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar rt = std::max(reTheta_.internalField()[c], 0.0);
        const scalar rc = ReThetacOf(rt);
        const scalar Rev = y[c] * y[c] * strain_[c] / nu_;
        const scalar Freattach = std::exp(-std::pow(RT[c] / 20.0, 4.0));
        const scalar gsep = std::min(2.0 * std::max(Rev / (cR * std::max(rc, 1e-12)) - 1.0, 0.0)
                                         * Freattach,
                                     2.0)
                          * Fthetat[c];
        gammaEff_[c] = std::max(gamma_.internalField()[c], gsep);
    }
}

void GammaReTheta::solveReTheta(scalar dt, const Field<scalar>& Fthetat,
                                const Field<scalar>& Us, const Field<scalar>& rt0)
{
    const Field<scalar> old = reTheta_.internalField();
    const auto& vol = mesh_.cellVolumes();
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());

    fvMatrix eqn(mesh_, viewOf(reTheta_), "ReThetatEqn");
    eqn.schemes() = schemes_;
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        fvm::ScalarHistory& h = histFor("ReThetat");
        const bool quad = fvm::ddtScheme(eqn, old, dt, schemes_, "ReThetat",
                                         h.hist(), "turbulence");
        h.roll(old, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);

    Field<scalar> diffCell(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        diffCell[c] = sigmaThetat * (nu_ + nut_[c]);
    }
    fvm::laplacianFace(eqn, harmonicFaceGamma(mesh_, diffCell), schemes_.laplacian, -1);

    Field<scalar> sp(nC), rhs(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar t = 500.0 * nu_ / (Us[c] * Us[c]);
        const scalar p = cThetat / t * (1.0 - Fthetat[c]);
        sp[c] = vol[c] * p;
        rhs[c] = vol[c] * p * rt0[c];
    }
    fvm::sp(eqn, sp, 1);
    for (label c = 0; c < mesh_.nCells(); ++c)
    {
        eqn.addRhs(c, 0, rhs[static_cast<std::size_t>(c)]);
    }

    eqn.solve(fvMatrix::Controls{turb::linearTol, turb::linearMaxIter, 2, "", nullptr});

    const Field<scalar>& x = eqn.solution()[0];
    const scalar rl = cfg_.relaxation;
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar v = old[c] + rl * (x[c] - old[c]);
        reTheta_.internalField()[c] = std::max(v, 0.0);
    }
}

void GammaReTheta::solveGamma(scalar dt, const Field<scalar>& Flength,
                              const Field<scalar>& Fonset, const Field<scalar>& Omega,
                              const Field<scalar>& RT)
{
    const Field<scalar> old = gamma_.internalField();
    const auto& vol = mesh_.cellVolumes();
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());

    fvMatrix eqn(mesh_, viewOf(gamma_), "gammaEqn");
    eqn.schemes() = schemes_;
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        fvm::ScalarHistory& h = histFor("gamma");
        const bool quad = fvm::ddtScheme(eqn, old, dt, schemes_, "gamma",
                                         h.hist(), "turbulence");
        h.roll(old, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);

    Field<scalar> diffCell(nC);
    for (std::size_t c = 0; c < nC; ++c) diffCell[c] = nu_ + nut_[c];
    fvm::laplacianFace(eqn, harmonicFaceGamma(mesh_, diffCell), schemes_.laplacian, -1);

    Field<scalar> sp(nC), rhs(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar g = clamp01(old[c]);
        const scalar S = strain_[c];
        const scalar Pgamma = ca1 * Flength[c] * S * std::sqrt(std::max(g * Fonset[c], 0.0));
        const scalar Egamma = ca2 * Omega[c] * std::exp(-std::pow(RT[c] / 4.0, 4.0)) * g;
        sp[c] = vol[c] * (ce1 * Pgamma + ce2 * Egamma);
        rhs[c] = vol[c] * (Pgamma + Egamma);
    }
    fvm::sp(eqn, sp, 1);
    for (label c = 0; c < mesh_.nCells(); ++c)
    {
        eqn.addRhs(c, 0, rhs[static_cast<std::size_t>(c)]);
    }

    eqn.solve(fvMatrix::Controls{turb::linearTol, turb::linearMaxIter, 2, "", nullptr});

    const Field<scalar>& x = eqn.solution()[0];
    const scalar rl = cfg_.relaxation;
    for (std::size_t c = 0; c < nC; ++c)
    {
        gamma_.internalField()[c] = clamp01(old[c] + rl * (x[c] - old[c]));
    }
    for (const polyMesh::Patch& p : mesh_.patches())
    {
        if (p.type != "inlet") continue;
        const label patch = mesh_.patchIdByName(p.name);
        gamma_.setPatchValue(patch, "fixedValue", cfg_.gammaInlet);
    }
}

Field<scalar> GammaReTheta::kProduction() const
{
    Field<scalar> p = KOmegaSST::kProduction();
    for (std::size_t c = 0; c < p.size(); ++c) p[c] *= gammaEff_[c];
    return p;
}

Field<scalar> GammaReTheta::destructionSp() const
{
    Field<scalar> sp = KOmegaSST::destructionSp();
    for (std::size_t c = 0; c < sp.size(); ++c)
    {
        sp[c] *= std::min(std::max(gammaEff_[c], 0.1), 1.0);
    }
    return sp;
}

scalar GammaReTheta::blendF1(scalar k, scalar omega, scalar y, scalar cdKw) const
{
    const scalar F1 = KOmegaSST::f1(k, omega, y, nu_, cdKw);
    const scalar kk = std::max(k, turb::kFloor);
    const scalar yy = std::max(y, 1e-12);
    const scalar Ry = yy * std::sqrt(kk) / nu_;
    const scalar F3 = std::exp(-std::pow(Ry / 120.0, 8.0));
    return std::max(F1, F3);
}

} // namespace cf
