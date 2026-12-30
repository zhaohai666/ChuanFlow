#pragma once

// §5.718 (P0-1b): opt-in distributed k-epsilon for chflow-3d-mpi-piso.
//
// The serial KEpsilon (src/3d/src/turbulence/kEpsilon.cpp + RansModel base)
// runs its per-step order -- strain rate, wall layer, solve k, solve epsilon,
// impose wall equilibrium, update nut, refresh face nut -- and this header
// reproduces that order on the DomainMesh with the app's own halo machinery:
//
//   * production from the Gauss "linear" gradient of each velocity component
//     (localGrad's arithmetic; the corrected skew pass is refused at case load
//     and vanishes on orthogonal blockMesh anyway),
//   * the wall layer is per owned wall face and purely local -- the serial
//     wallDist_ is the owner-centre-to-face normal distance of that face, not
//     a global wall-distance field, so nothing here crosses a rank,
//   * k and epsilon ride scalarTransportSolve (upwind convection + harmonic
//     face diffusion + implicit destruction), with the per-face wall epsilon
//     and the implicit C2*eps/k diagonal as the two new optional inputs,
//   * nut faces are the serial harmonicFaceGamma: distance-weighted harmonic
//     mean of owner/neighbour, owner value on boundary faces, wall faces take
//     the law-of-the-wall nut. Both ranks of a coupled face read the same
//     haloed inputs and write the identical double, so the gathered fields
//     agree between rank counts to the last digits.
//
// Boundary values follow the serial model exactly: inlet k/eps fixed at the
// initialization pair (k0, eps0), wall k zeroGradient, wall epsilon the
// log-layer dissipation uTau^3/(kappa y), outlet zeroGradient. Only standard
// kEpsilon with wall functions is implemented; every other model,
// wallFunction false, and energy+turbulence together refuse loudly rather
// than run half the physics.
//
// This header is included inside mpiPisoSolverApp.cpp's anonymous namespace,
// after PatchBC/FaceGeom/scalarTransportSolve, so the serial-twin arithmetic
// is literally the same functions.
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "cf/parallel/DomainDecomposition.h"
#include "cf/turbulence/KEpsilon.h"
#include "cf/turbulence/TurbulenceModel.h"
#include "cf/turbulence/WallFunction.h"

namespace cf
{
namespace app
{

struct MpiTurb
{
    TurbulenceConfig cfg;
    scalar nu = 0;
    scalar uRef = 0;
    scalar k0 = 0, eps0 = 0;
    scalar lengthScale = 0;

    // haloed slot fields (owned written, halo exchanged)
    Field<scalar> k, eps, nut;
    // per local face: the serial nutFace_/nuEffFace_ pair
    Field<scalar> nutFace, nuEffFace;

    // per owned wall face (index into dm.faces())
    std::vector<label> wallFaceK;
    std::vector<scalar> wallDist, uTau, yPlus, nutWall, epsWall;

    bool on = false;
    scalar yPlusMax = 0, uTauMax = 0, nutMax = 0;

    using PatchBCVec = std::vector<PatchBC>;

    void build(const polyMesh& mesh, const DomainMesh& dm,
               const FaceGeom& fg, const PatchBCVec& bc,
               scalar nuIn, const TurbulenceConfig& cfgIn, label rank,
               const Field<Vector>& uInit)
    {
        (void)fg;
        cfg = cfgIn;
        nu = nuIn;
        on = true;

        // the serial uReference: the largest fixedValue inlet-patch speed,
        // else the fastest internal cell. This mesh's inlet patches may be
        // typed `patch` rather than `inlet` (the blockMesh grammar lets the
        // case name decide), so scan every patch for a fixedValue U and fall
        // back to the case's own initial field, which is exactly the internal
        // state the serial fallback reads at step 0.
        for (const polyMesh::Patch& p : mesh.patches())
        {
            const label pid = mesh.patchIdByName(p.name);
            const PatchBC& b = bc[static_cast<std::size_t>(pid)];
            if (b.uType == "fixedValue")
                uRef = std::max(uRef, mag(b.uValue));
        }
        if (!(uRef > 0))
        {
            for (const Vector& v : uInit)
                uRef = std::max(uRef, mag(v));
        }
        if (!(uRef > 0))
            cfFatal("mpiPiso turbulence: no fixedValue U anywhere and a zero"
                    " initial field, so the k/epsilon initialization has no"
                    " reference speed");

        const Vector d = mesh.maxX() - mesh.minX();
        lengthScale = cfg.lengthScale > 0
                          ? cfg.lengthScale
                          : 0.07 * std::sqrt(dot(d, d));
        k0 = std::max(1.5 * std::pow(uRef * cfg.intensity, 2), turb::kFloor);
        eps0 = std::max(std::pow(KEpsilon::Cmu, 0.25)
                            * std::pow(k0, 1.5) / lengthScale,
                        turb::dissFloor);

        const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
        k.assign(nL, k0);
        eps.assign(nL, eps0);
        nut.assign(nL, 0.0);
        updateNutOwned(dm);
        // the initial field is uniform on every slot, halo included: the
        // first refreshNutFace must not read zero halo nut or every coupled
        // face would start from half the eddy viscosity (an np-dependent
        // momentum matrix the laminar twin never sees)
        for (std::size_t s = 0; s < nL; ++s)
        {
            const scalar kc = std::max(k[s], turb::kFloor);
            const scalar ec = std::max(eps[s], turb::dissFloor);
            nut[s] = std::max(KEpsilon::Cmu * kc * kc / ec, 0.0);
        }

        // owned wall faces: the serial wallDist_ per face -- the normal
        // distance from the owner centre to the face
        for (const polyMesh::Patch& p : mesh.patches())
        {
            if (p.type != "wall") continue;
            const label pid = mesh.patchIdByName(p.name);
            for (std::size_t kk = 0; kk < dm.faces().size(); ++kk)
            {
                const DomainFace& df = dm.faces()[kk];
                if (df.peer >= 0) continue;
                if (fg.patch[df.face] != pid) continue;
                const std::size_t u = static_cast<std::size_t>(df.cell);
                const Vector n = dm.faceSf()[kk] / mag(dm.faceSf()[kk]);
                const scalar y = dot(n, dm.faceCentres()[kk]
                                        - dm.cellCentres()[u]);
                if (!(y > 0))
                    cfFatal("mpiPiso turbulence: wall face not outside its"
                            " owner cell");
                wallFaceK.push_back(static_cast<label>(kk));
                wallDist.push_back(y);
            }
        }
        const std::size_t nw = wallFaceK.size();
        uTau.assign(nw, 0.0);
        yPlus.assign(nw, 0.0);
        nutWall.assign(nw, 0.0);
        epsWall.assign(nw, 0.0);

        nutFace.assign(dm.faces().size(), 0.0);
        nuEffFace.assign(dm.faces().size(), nu);
        storeFaceGeometry(dm, mesh);
        refreshNutFace(dm);

        if (rank == 0)
            log::info("mpiPisoSolver turbulence kEpsilon: uRef ", num(uRef),
                      " k0 ", num(k0), " eps0 ", num(eps0),
                      " lengthScale ", num(lengthScale),
                      " wallFaces ", wallFaceK.size());
    }

    // the serial updateNut
    void updateNutOwned(const DomainMesh& dm)
    {
        for (label i = 0; i < dm.nOwned(); ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            const scalar kc = std::max(k[u], turb::kFloor);
            const scalar ec = std::max(eps[u], turb::dissFloor);
            nut[u] = std::max(KEpsilon::Cmu * kc * kc / ec, 0.0);
        }
    }

    // one step of the serial correctTurbulence on the step's closed phi
    void correctStep(const parallel::Decomposition& dec, label rank,
                      MPI_Comm comm, const polyMesh& mesh, const DomainMesh& dm,
                      const Field<scalar>& phi, const Field<Vector>& U,
                      const PatchBCVec& bc, const FaceGeom& fg,
                      scalar dt, int sweeps, int maxIters, scalar tol,
                      label& haloMoved,
                      const std::function<void(Field<scalar>&)>& exchange)
    {
        // ---- strain rate: the serial computeStrainRate, component gradients
        // through the app's Gauss "linear" stencil
        const std::size_t nOwn = static_cast<std::size_t>(dm.nOwned());
        std::vector<scalar> prod(nOwn, 0.0);
        {
            Field<Vector> grad[3];
            for (int comp = 0; comp < 3; ++comp)
            {
                Field<scalar> g(static_cast<std::size_t>(dm.nLocal()), 0.0);
                for (std::size_t s = 0; s < g.size(); ++s)
                    g[s] = U[s][comp];
                gradComp(dm, g, bc, fg, comp, grad[comp], exchange);
            }
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t c = static_cast<std::size_t>(i);
                scalar s2 = 0;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                    {
                        const scalar sij = 0.5 * (grad[a][c][b] + grad[b][c][a]);
                        s2 += sij * sij;
                    }
                prod[c] = nut[c] * 2.0 * s2;
            }
        }

        // ---- wall layer (local per owned wall face)
        yPlusMax = 0; uTauMax = 0; nutMax = 0;
        const WallFamily fam = parseWallFamily(cfg.wallFunctionFamily);
        for (std::size_t i = 0; i < wallFaceK.size(); ++i)
        {
            const std::size_t kk = static_cast<std::size_t>(wallFaceK[i]);
            const DomainFace& df = dm.faces()[kk];
            const std::size_t c = static_cast<std::size_t>(df.cell);
            const Vector n = dm.faceSf()[kk] / mag(dm.faceSf()[kk]);
            const Vector un = n * dot(U[c], n);
            const scalar parallel = mag(U[c] - un);
            const WallState ws = wallStateWith(parallel, wallDist[i], nu, fam);
            uTau[i] = ws.uTau;
            yPlus[i] = ws.yPlus;
            nutWall[i] = ws.nut;
            epsWall[i] = std::max(std::pow(ws.uTau, 3)
                                      / (turb::kappa * wallDist[i]),
                                  turb::dissFloor);
            yPlusMax = std::max(yPlusMax, ws.yPlus);
            uTauMax = std::max(uTauMax, ws.uTau);
            nutMax = std::max(nutMax, ws.nut);
        }

        // ---- k transport (implicit destruction, harmonic diffusion)
        {
            PatchBCVec bcK = bc;
            for (std::size_t pid = 0; pid < bcK.size(); ++pid)
            {
                bcK[pid].tType = "zeroGradient";
                bcK[pid].tValue = 0.0;
            }
            for (const polyMesh::Patch& p : mesh.patches())
            {
                if (p.type != "inlet") continue;
                const label pid = mesh.patchIdByName(p.name);
                bcK[static_cast<std::size_t>(pid)].tType = "fixedValue";
                bcK[static_cast<std::size_t>(pid)].tValue = k0;
            }
            std::vector<scalar> spExt(nOwn);
            Field<scalar> srcExt(nOwn, 0.0);
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                const scalar kc = std::max(k[u], turb::kFloor);
                const scalar ec = std::max(eps[u], turb::dissFloor);
                spExt[u] = dm.cellVolumes()[u] * KEpsilon::C2 * ec / kc;
                srcExt[u] = dm.cellVolumes()[u] * prod[u];
            }
            const Field<scalar> gammaK = kEpsDiffusionFace(dm, KEpsilon::sigmaK);
            const Field<scalar> kOld = k;
            scalarTransportSolve(dec, rank, comm, dm, phi, gammaK, srcExt, dt,
                                 bcK, fg, sweeps, maxIters, tol, k, haloMoved,
                                 &spExt, nullptr);
            const scalar rl = cfg.relaxation;
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                k[u] = std::max(kOld[u] + rl * (k[u] - kOld[u]), turb::kFloor);
            }
        }

        // ---- epsilon transport (per-face wall values)
        {
            PatchBCVec bcE = bc;
            for (std::size_t pid = 0; pid < bcE.size(); ++pid)
            {
                bcE[pid].tType = "zeroGradient";
                bcE[pid].tValue = 0.0;
            }
            for (const polyMesh::Patch& p : mesh.patches())
            {
                const label pid = mesh.patchIdByName(p.name);
                if (p.type == "inlet")
                {
                    bcE[static_cast<std::size_t>(pid)].tType = "fixedValue";
                    bcE[static_cast<std::size_t>(pid)].tValue = eps0;
                }
                if (p.type == "wall")
                {
                    // per-face values ride bValueFace below; the patch-level
                    // value is only the type statement
                    bcE[static_cast<std::size_t>(pid)].tType = "fixedValue";
                    bcE[static_cast<std::size_t>(pid)].tValue = 0.0;
                }
            }
            std::vector<scalar> bValueFace(dm.faces().size(), 0.0);
            for (std::size_t i = 0; i < wallFaceK.size(); ++i)
                bValueFace[static_cast<std::size_t>(wallFaceK[i])] = epsWall[i];
            std::vector<scalar> spExt(nOwn);
            Field<scalar> srcExt(nOwn, 0.0);
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                const scalar kc = std::max(k[u], turb::kFloor);
                const scalar ec = std::max(eps[u], turb::dissFloor);
                spExt[u] = dm.cellVolumes()[u] * KEpsilon::C2 * ec / kc;
                srcExt[u] = dm.cellVolumes()[u] * KEpsilon::C1 * ec * prod[u] / kc;
            }
            const Field<scalar> gammaE = kEpsDiffusionFace(dm, KEpsilon::sigmaE);
            const Field<scalar> eOld = eps;
            scalarTransportSolve(dec, rank, comm, dm, phi, gammaE, srcExt, dt,
                                 bcE, fg, sweeps, maxIters, tol, eps, haloMoved,
                                 &spExt, &bValueFace);
            const scalar rl = cfg.relaxation;
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                eps[u] = std::max(eOld[u] + rl * (eps[u] - eOld[u]),
                                  turb::dissFloor);
            }
        }

        // ---- impose wall equilibrium (the serial pair, strongest shear wins)
        {
            std::vector<scalar> kEq(nOwn, 0.0), dissEq(nOwn, 0.0);
            for (std::size_t i = 0; i < wallFaceK.size(); ++i)
            {
                if (!(uTau[i] > 0)) continue;
                const std::size_t kk = static_cast<std::size_t>(wallFaceK[i]);
                const std::size_t o =
                    static_cast<std::size_t>(dm.faces()[kk].cell);
                const scalar kEqf = uTau[i] * uTau[i] / std::sqrt(KEpsilon::Cmu);
                const scalar dissEqf = std::pow(uTau[i], 3)
                                       / (turb::kappa * wallDist[i]);
                if (kEqf > kEq[o])
                {
                    kEq[o] = kEqf;
                    dissEq[o] = dissEqf;
                }
            }
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                if (kEq[u] > 0)
                {
                    k[u] = kEq[u];
                    eps[u] = dissEq[u];
                }
                nutMax = std::max(nutMax, nut[u]);
            }
        }

        updateNutOwned(dm);
        for (label i = 0; i < dm.nOwned(); ++i)
            nutMax = std::max(nutMax, nut[static_cast<std::size_t>(i)]);
        exchange(nut);
        refreshNutFace(dm);
        (void)rank;
    }

private:
    // Gauss "linear" gradient of one haloed velocity component with the U
    // boundary reading (fixedValue patch value, else the owner cell value)
    void gradComp(const DomainMesh& dm, Field<scalar> g,
                  const PatchBCVec& bc, const FaceGeom& fg, int comp,
                  Field<Vector>& grad,
                  const std::function<void(Field<scalar>&)>& exchange)
    {
        exchange(g);
        const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
        Field<Vector> sum(nL, Vector::zero());
        grad.assign(nL, Vector::zero());
        const auto faceValue = [&](std::size_t kk) -> scalar
        {
            const DomainFace& df = dm.faces()[kk];
            if (df.peer < 0)
            {
                const PatchBC& pb =
                    bc[static_cast<std::size_t>(fg.patch[df.face])];
                return pb.uType == "fixedValue"
                           ? pb.uValue[comp]
                           : g[static_cast<std::size_t>(df.cell)];
            }
            label o = -1, n = -1;
            ownerNeighbour(df, o, n);
            const scalar w = dm.faceOwnerWeight()[kk];
            return w * g[static_cast<std::size_t>(o)]
                 + (1.0 - w) * g[static_cast<std::size_t>(n)];
        };
        for (std::size_t kk = 0; kk < dm.faces().size(); ++kk)
        {
            const DomainFace& df = dm.faces()[kk];
            const Vector flux = dm.faceSf()[kk] * faceValue(kk);
            if (df.sign > 0) sum[static_cast<std::size_t>(df.cell)] += flux;
            else             sum[static_cast<std::size_t>(df.cell)] -= flux;
        }
        for (label i = 0; i < dm.nOwned(); ++i)
            grad[static_cast<std::size_t>(i)] =
                sum[static_cast<std::size_t>(i)]
                / dm.cellVolumes()[static_cast<std::size_t>(i)];
    }

    // the serial harmonicFaceGamma weight's two half distances for a coupled
    // face, precomputed from the global mesh so both ranks of the cut read
    // the same geometry
    void faceHalfDist(const DomainMesh& dm, std::size_t kk,
                      scalar& dP, scalar& dN) const
    {
        const DomainFace& df = dm.faces()[kk];
        if (df.peer < 0) { dP = dN = 0.0; return; }
        dP = ownHalfDist_[kk];
        dN = peerHalfDistArr_[kk];
    }

    // the serial diffusionFace for k (sigma = 1/sigmaK) / epsilon
    // (sigma = 1/sigmaE): distance-weighted harmonic mean of
    // nu + nut*sigma on both sides, wall faces taking nu + nutWall*sigma
    Field<scalar> kEpsDiffusionFace(const DomainMesh& dm, scalar sigmaInv) const
    {
        Field<scalar> gFace(dm.faces().size(), 0.0);
        for (std::size_t kk = 0; kk < dm.faces().size(); ++kk)
        {
            const DomainFace& df = dm.faces()[kk];
            scalar g;
            if (df.peer < 0)
            {
                g = nu + nut[static_cast<std::size_t>(df.cell)] * sigmaInv;
            }
            else
            {
                label o = -1, n = -1;
                ownerNeighbour(df, o, n);
                scalar dP, dN;
                faceHalfDist(dm, kk, dP, dN);
                const scalar gp =
                    nu + nut[static_cast<std::size_t>(o)] * sigmaInv;
                const scalar gn =
                    nu + nut[static_cast<std::size_t>(n)] * sigmaInv;
                const scalar tot = dP + dN;
                g = (tot > 0 && gp > 0 && gn > 0)
                        ? tot * gp * gn / (dN * gp + dP * gn)
                        : 0.5 * (gp + gn);
            }
            gFace[kk] = g;
        }
        for (std::size_t i = 0; i < wallFaceK.size(); ++i)
        {
            const std::size_t kk = static_cast<std::size_t>(wallFaceK[i]);
            gFace[kk] = nu + nutWall[i] * sigmaInv;
        }
        return gFace;
    }

public:
    // the serial refreshFaceNut: distance-weighted harmonic mean of the two
    // cell nut values on internal/coupled faces, owner value on boundary
    // faces, wall faces take the law-of-the-wall nut
    void refreshNutFace(const DomainMesh& dm)
    {
        for (std::size_t kk = 0; kk < dm.faces().size(); ++kk)
        {
            const DomainFace& df = dm.faces()[kk];
            scalar g;
            if (df.peer < 0)
            {
                g = nut[static_cast<std::size_t>(df.cell)];
            }
            else
            {
                label o = -1, n = -1;
                ownerNeighbour(df, o, n);
                scalar dP, dN;
                faceHalfDist(dm, kk, dP, dN);
                const scalar gp = nut[static_cast<std::size_t>(o)];
                const scalar gn = nut[static_cast<std::size_t>(n)];
                const scalar tot = dP + dN;
                g = (tot > 0 && gp > 0 && gn > 0)
                        ? tot * gp * gn / (dN * gp + dP * gn)
                        : 0.5 * (gp + gn);
            }
            nutFace[kk] = g;
            nuEffFace[kk] = nu + g;
        }
        for (std::size_t i = 0; i < wallFaceK.size(); ++i)
        {
            const std::size_t kk = static_cast<std::size_t>(wallFaceK[i]);
            nutFace[kk] = nutWall[i];
            nuEffFace[kk] = nu + nutWall[i];
        }
    }

private:
    // per coupled face: BOTH half distances (global owner and global
    // neighbour to the face centre), filled once from the global mesh. Both
    // ranks of a cut read the same geometry, and the global owner may sit on
    // a halo slot of the neighbour-side rank, so the DomainMesh's owned-only
    // centre array is never used here.
    std::vector<scalar> ownHalfDist_, peerHalfDistArr_;

public:
    void storeFaceGeometry(const DomainMesh& dm, const polyMesh& mesh)
    {
        ownHalfDist_.assign(dm.faces().size(), 0.0);
        peerHalfDistArr_.assign(dm.faces().size(), 0.0);
        const auto centreOf = [&](label slot) -> Vector
        {
            return slot < dm.nOwned()
                ? mesh.cellCentres()[static_cast<std::size_t>(
                      dm.cells()[static_cast<std::size_t>(slot)])]
                : mesh.cellCentres()[static_cast<std::size_t>(
                      dm.haloCells()[static_cast<std::size_t>(
                          slot - dm.nOwned())])];
        };
        for (std::size_t kk = 0; kk < dm.faces().size(); ++kk)
        {
            const DomainFace& df = dm.faces()[kk];
            if (df.peer < 0) continue;
            label o = -1, n = -1;
            ownerNeighbour(df, o, n);
            const Vector& cf = dm.faceCentres()[kk];
            ownHalfDist_[kk] = mag(cf - centreOf(o));
            peerHalfDistArr_[kk] = mag(centreOf(n) - cf);
        }
    }
};

} // namespace app
} // namespace cf
