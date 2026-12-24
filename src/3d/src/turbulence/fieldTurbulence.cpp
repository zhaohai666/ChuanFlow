#include "cf/turbulence/FieldTurbulence.h"

#include <algorithm>
#include <cmath>
#include <map>

#include "cf/fvm/EddyViscosity.h"
#include "gradU.h"

namespace cf
{
namespace
{

Field<scalar> testFilterField(const polyMesh& mesh, const Field<scalar>& fld)
{
    const label nC = mesh.nCells();
    std::vector<double> sum(static_cast<std::size_t>(nC), 0.0);
    std::vector<double> w(static_cast<std::size_t>(nC), 0.0);
    const auto& vol = mesh.cellVolumes();
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        sum[u] = 2.0 * vol[u] * fld[u];
        w[u] = 2.0 * vol[u];
    }
    const auto& own = mesh.owner();
    const auto& nei = mesh.neighbour();
    const auto& area = mesh.faceAreas();
    for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
    {
        const std::size_t f = static_cast<std::size_t>(fi);
        const label o = own[f], n = nei[f];
        const double a = area[f];
        sum[static_cast<std::size_t>(o)] += a * fld[static_cast<std::size_t>(n)];
        sum[static_cast<std::size_t>(n)] += a * fld[static_cast<std::size_t>(o)];
        w[static_cast<std::size_t>(o)] += a;
        w[static_cast<std::size_t>(n)] += a;
    }
    Field<scalar> out(static_cast<std::size_t>(nC), 0.0);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        out[u] = w[u] > 0.0 ? sum[u] / w[u] : fld[u];
    }
    return out;
}

void refreshPlainFaceNut(const polyMesh& mesh, scalar nu, const Field<scalar>& nut,
                         Field<scalar>& nutFace, Field<scalar>& nuEffFace)
{
    nutFace = harmonicFaceGamma(mesh, nut);
    for (std::size_t f = 0; f < nuEffFace.size(); ++f)
        nuEffFace[f] = nu + nutFace[f];
}

} // namespace

RsmFieldModel::RsmFieldModel(const polyMesh& mesh, volVectorField& U,
                             const surfaceScalarField& phi, scalar nu,
                             const Schemes& schemes, const TurbulenceConfig& cfg,
                             bool ssg)
    : RansModel(mesh, U, phi, nu, schemes, cfg, "epsilon"),
      rsm_(mesh, U, phi, nu, schemes,
           [&]() {
               RsmModel::Config rc;
               rc.pressureStrain = ssg ? "ssg" : "lrr";
               // Main-solver pressure-velocity sweeps are less forgiving than
               // the standalone homogeneous-shear app; under-relax the stress
               // transport a little harder and keep nut bounded.
               rc.relaxation = 0.5;
               rc.nutLimit = 100.0 * nu;
               rc.linearSolver.clear();
               return rc;
           }()),
      ssg_(ssg)
{
    (void)ssg_;
}

std::vector<std::pair<std::string, const Field<scalar>*>>
RsmFieldModel::extraAuxFields() const
{
    static const char* names[6] = {"R11", "R22", "R33", "R12", "R13", "R23"};
    std::vector<std::pair<std::string, const Field<scalar>*>> out;
    for (int c = 0; c < 6; ++c)
        out.emplace_back(names[c], &rsm_.stress(c).internalField());
    return out;
}

bool RsmFieldModel::fieldLevelUpdate(scalar dt)
{
    rsm_.correctTurbulence(dt);
    const scalar nutCap = 1000.0 * nu_;
    for (std::size_t c = 0; c < nut_.size(); ++c)
    {
        const scalar v = rsm_.nut()[c];
        nut_[c] = std::isfinite(v) ? std::min(std::max(v, 0.0), nutCap) : 0.0;
        k_.internalField()[c] = rsm_.k()[c];
        diss_.internalField()[c] = rsm_.epsilon()[c];
        eps_[c] = rsm_.epsilon()[c];
    }
    refreshPlainFaceNut(mesh_, nu_, nut_, nutFace_, nuEffFace_);
    return true;
}

LesFieldModel::LesFieldModel(const polyMesh& mesh, volVectorField& U,
                             const surfaceScalarField& phi, scalar nu,
                             const Schemes& schemes, const TurbulenceConfig& cfg,
                             bool wmles)
    : RansModel(mesh, U, phi, nu, schemes, cfg, "none"),
      wmles_(wmles),
      cs2_(static_cast<std::size_t>(mesh.nCells()), 0.0)
{
}

bool LesFieldModel::fieldLevelUpdate(scalar /*dt*/)
{
    const std::size_t nC = static_cast<std::size_t>(mesh_.nCells());
    const auto& vol = mesh_.cellVolumes();
    if (wmles_)
    {
        const Field<scalar>& y = cellWallDistance();
        const scalar uTauMean = meanFrictionVelocity();
        for (std::size_t c = 0; c < nC; ++c)
        {
            const scalar delta = std::cbrt(vol[c]);
            const scalar yc = std::max(y[c], 1e-12);
            scalar uTau = uTauMean;
            if (!(uTau > 0)) uTau = std::sqrt(std::max(nu_ * strain_[c], 0.0));
            const scalar yPlus = uTau * yc / nu_;
            const scalar damp = 1.0 - std::exp(-yPlus / cfg_.wmlesAplus);
            const scalar lRans = cfg_.wmlesKappa * yc * damp;
            const scalar lLes = cfg_.wmlesCdes * delta;
            const scalar len = std::min(lRans, lLes);
            nut_[c] = len * len * strain_[c];
            cs2_[c] = 0.0;
        }
        refreshPlainFaceNut(mesh_, nu_, nut_, nutFace_, nuEffFace_);
        return true;
    }

    // ---- dynamic Smagorinsky (Germano-Lilly, face-filtered test field) ----
    Field<Vector> gradU[3];
    turb_detail::computeGradU(mesh_, U_, schemes_, gradU);
    Field<scalar> S11(nC), S12(nC), S13(nC), S22(nC), S23(nC), S33(nC), Smag(nC);
    std::vector<double> uu(nC), uv(nC), uw(nC), vv(nC), vw(nC), ww(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        scalar S[3][3];
        scalar mS = 0.0;
        turb_detail::strainAt(gradU, c, S, mS);
        S11[c] = S[0][0]; S12[c] = S[0][1]; S13[c] = S[0][2];
        S22[c] = S[1][1]; S23[c] = S[1][2]; S33[c] = S[2][2];
        Smag[c] = mS;
        const Vector& u = U_.internalField()[c];
        uu[c] = u.x * u.x; uv[c] = u.x * u.y; uw[c] = u.x * u.z;
        vv[c] = u.y * u.y; vw[c] = u.y * u.z; ww[c] = u.z * u.z;
    }
    Field<scalar> ux(nC), uy(nC), uz(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        ux[c] = U_.internalField()[c].x;
        uy[c] = U_.internalField()[c].y;
        uz[c] = U_.internalField()[c].z;
    }
    const Field<scalar> uxH = testFilterField(mesh_, ux);
    const Field<scalar> uyH = testFilterField(mesh_, uy);
    const Field<scalar> uzH = testFilterField(mesh_, uz);
    std::vector<Field<scalar>> LH(6);
    const Field<scalar>* basePairs[6] = {&uu[0] == nullptr ? nullptr : nullptr,
                                         nullptr, nullptr, nullptr, nullptr, nullptr};
    (void)basePairs;
    Field<scalar> uuF(nC), uvF(nC), uwF(nC), vvF(nC), vwF(nC), wwF(nC);
    for (std::size_t c = 0; c < nC; ++c)
    {
        uuF[c] = uu[c]; uvF[c] = uv[c]; uwF[c] = uw[c];
        vvF[c] = vv[c]; vwF[c] = vw[c]; wwF[c] = ww[c];
    }
    Field<scalar> L[6];
    L[0] = testFilterField(mesh_, uuF);
    L[1] = testFilterField(mesh_, uvF);
    L[2] = testFilterField(mesh_, uwF);
    L[3] = testFilterField(mesh_, vvF);
    L[4] = testFilterField(mesh_, vwF);
    L[5] = testFilterField(mesh_, wwF);
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar uH = uxH[c], vH = uyH[c], wH = uzH[c];
        L[0][c] -= uH * uH;
        L[1][c] -= uH * vH;
        L[2][c] -= uH * wH;
        L[3][c] -= vH * vH;
        L[4][c] -= vH * wH;
        L[5][c] -= wH * wH;
    }
    // filtered velocity strain
    Field<Vector> gH[3];
    for (int comp = 0; comp < 3; ++comp)
    {
        Field<scalar> g(static_cast<std::size_t>(mesh_.nCells()));
        for (std::size_t i = 0; i < g.size(); ++i)
            g[i] = comp == 0 ? uxH[i] : (comp == 1 ? uyH[i] : uzH[i]);
        Field<Vector> dummy = gradU[comp];
        (void)dummy;
        // reuse fvc::grad on the filtered field via the same face-value helper
        const FieldView view = viewOf(U_);
        gH[comp] = fvc::grad(mesh_, g, makeFaceValueFn(mesh_, view, comp), schemes_.grad);
    }
    Field<scalar> M[6];
    for (int m = 0; m < 6; ++m) M[m].assign(nC, 0.0);
    Field<scalar> f[6];
    for (int m = 0; m < 6; ++m) f[m].assign(nC, 0.0);
    for (std::size_t c = 0; c < nC; ++c)
    {
        f[0][c] = Smag[c] * S11[c]; f[1][c] = Smag[c] * S12[c];
        f[2][c] = Smag[c] * S13[c]; f[3][c] = Smag[c] * S22[c];
        f[4][c] = Smag[c] * S23[c]; f[5][c] = Smag[c] * S33[c];
    }
    Field<scalar> fH[6];
    for (int m = 0; m < 6; ++m) fH[m] = testFilterField(mesh_, f[m]);
    scalar globalNum = 0.0, globalDen = 0.0;
    const scalar ratio2 = cfg_.testRatio * cfg_.testRatio;
    for (std::size_t c = 0; c < nC; ++c)
    {
        scalar SH[3][3], mSH = 0.0;
        turb_detail::strainAt(gH, c, SH, mSH);
        const scalar delta = std::cbrt(vol[c]);
        const scalar pref = 2.0 * delta * delta;
        const scalar mArr[6] = {
            pref * (fH[0][c] - ratio2 * mSH * SH[0][0]),
            pref * (fH[1][c] - ratio2 * mSH * SH[0][1]),
            pref * (fH[2][c] - ratio2 * mSH * SH[0][2]),
            pref * (fH[3][c] - ratio2 * mSH * SH[1][1]),
            pref * (fH[4][c] - ratio2 * mSH * SH[1][2]),
            pref * (fH[5][c] - ratio2 * mSH * SH[2][2])};
        // L symmetric: [11,12,13,22,23,33]
        const scalar lArr[6] = {L[0][c], L[1][c], L[2][c], L[3][c], L[4][c], L[5][c]};
        const scalar w[6] = {1, 2, 2, 1, 2, 1};
        scalar num = 0.0, den = 0.0;
        for (int m = 0; m < 6; ++m)
        {
            num += w[m] * lArr[m] * mArr[m];
            den += w[m] * mArr[m] * mArr[m];
        }
        M[0][c] = num; M[1][c] = den;
        globalNum += num; globalDen += den;
    }
    const scalar gCs2 = globalDen > 1e-30 ? globalNum / globalDen : 0.0;
    for (std::size_t c = 0; c < nC; ++c)
    {
        const scalar den = M[1][c];
        scalar cs2 = den > 1e-30 ? M[0][c] / den : gCs2;
        if (!(cs2 >= 0) || !std::isfinite(cs2)) cs2 = 0.0;
        cs2 = std::min(cs2, 0.04);
        cs2_[c] = cs2;
        const scalar delta = std::cbrt(vol[c]);
        nut_[c] = cs2 * delta * delta * strain_[c];
    }
    refreshPlainFaceNut(mesh_, nu_, nut_, nutFace_, nuEffFace_);
    return true;
}

} // namespace cf
