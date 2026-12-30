// chflow-3d-mpi-piso: the transient incompressible PISO coupling distributed
// over real MPI (5.448, increment 6), the unsteady twin of chflow-3d-mpi-flow
// (5.233). One domain per rank over a Decomposition-split blockMesh.
//
// The step mirrors src/3d/src/solvers/pisoSolver.cpp structurally: momentum
// assembled once per step with the Euler ddt diagonal V/dt and history
// (V/dt) U_old, rAU = V/aDiag, HbyA rebuilt from the corrected velocity at the
// top of every later corrector (the neighbour correction), a FULL-pressure
// Poisson laplacian(rAUf, p) = div(phiHbyA) per corrector, then
// U = HbyA - rAU grad(p) and phi -= rAUf SnGrad(p) closed on the owner side.
// Every operator runs as its per-domain twin on rank-local slots: the stencils
// are the same formulas on the DomainMesh (Gauss sums with the ownerWeight the
// decomposition carries), each stencil application is preceded by an
// MPI_Sendrecv halo exchange (mpiTransport.h), and the pressure Poisson is the
// shared distributed Jacobi-CG of mpiDistCG.h -- the same shell
// chflow-3d-mpi-linear-solver runs, with the residual/dot collectives as
// MPI_Allreduce. Global stop decisions (continuity, CG convergence) are
// collectives, so every rank takes the same number of correctors and steps.
//
// Scope, declared loudly rather than silently approximated: laminar, fixed
// mesh, uniform nu, Euler ddt, wall/symmetry/inlet/outlet patches with the
// velocity fixedValue / pressure fixedValue reading of simpleFoamApp, plus
// (opt-in, §5.716) the scalar-property incompressible energy equation with
// Boussinesq buoyancy fed back into the momentum force. The case must carry
// at least one fixedValue pressure patch (the Poisson reference -- the serial
// step has the same requirement, it just does not say so). Anything the
// serial step offers beyond that -- turbulence, porous, MRF, cyclic,
// totalPressure, ALE mesh motion, BDF2, backflow, corrected gradients,
// variable-property / phase-change / wall-function energy -- is refused with
// cfFatal, because a distributed run quietly dropping one of those would
// print a number for different physics than the case declared.
//
// Like the SIMPLE twin: the coordinate-median cut keeps interface cells
// complete, the SUM reductions match the serial accumulate to round-off only
// (tree order), MIN/MAX are exact; the checker compares rank counts at 1e-8
// relative because the GS sweep order and reduction order move the last
// digits. cf3d / cf_common stay MPI-free.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include <mpi.h>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Field.h"
#include "cf/common/Log.h"
#include "cf/fvm/AmgPreconditioner.h"
#include "cf/fvm/EnergySolver.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/PolyMesh.h"
#include "cf/common/Matrix.h"
#include "cf/parallel/DomainDecomposition.h"

#include "mpiDistCG.h"
#include "mpiGlobalAmg.h"

using namespace cf;
using cf::parallel::DomainFace;
using cf::parallel::DomainMesh;
using cf::parallel::mpi::LocalCSR;
using cf::parallel::mpi::solveDistCG;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

/// Local slots of the global owner and neighbour behind a stencil face --
/// the same helper domainOperators.cpp and chflow-3d-mpi-flow use.
inline void ownerNeighbour(const DomainFace& df, label& o, label& n)
{
    if (df.sign > 0) { o = df.cell; n = df.peer; }
    else             { o = df.peer; n = df.cell; }
}

struct PatchBC
{
    std::string uType = "zeroGradient"; // fixedValue | zeroGradient
    Vector uValue = Vector::zero();
    std::string pType = "zeroGradient"; // fixedValue | zeroGradient
    scalar pValue = 0;
    bool zeroNormal = false;            // symmetry / empty: phi stays 0
    std::string tType = "zeroGradient"; // fixedValue | fixedGradient | zeroGradient
    scalar tValue = 0;                  // fixedValue temperature, or outward gradient
};

struct FaceGeom
{
    Field<scalar> ortho;      // dot(Sf, d) / |d|^2
    Field<label> patch;       // boundary patch id, -1 internal
    Field<scalar> magSf;
};

FaceGeom makeFaceGeom(const polyMesh& mesh)
{
    const label nF = mesh.nFaces();
    FaceGeom g;
    g.ortho.assign(static_cast<std::size_t>(nF), 0.0);
    g.patch = mesh.facePatchMap();
    g.magSf = mesh.faceAreas();
    const auto& sf = mesh.faceSf();
    const auto& dcv = mesh.deltaCoeffVec();
    for (label f = 0; f < nF; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar d2 = dot(dcv[u], dcv[u]);
        if (d2 <= 0) cfFatal("mpiPiso: zero face distance at face " + std::to_string(f));
        g.ortho[u] = dot(sf[u], dcv[u]) / d2;
    }
    return g;
}

inline Vector uFaceValue(const PatchBC& bc, const Vector& cellU)
{
    if (bc.uType == "fixedValue") return bc.uValue;
    return cellU;
}

/// Gauss gradient ("linear") of a haloed local field, owned slots written.
/// The corrected skew pass is not offered here (refused at case load); on the
/// orthogonal blockMesh the correction vanishes anyway, as the SIMPLE twin
/// documents.
void localGrad(const DomainMesh& dm, const Field<scalar>& pLocal,
               const std::vector<PatchBC>& bc, const FaceGeom& fg,
               Field<Vector>& grad)
{
    const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
    std::fill(grad.begin(), grad.end(), Vector::zero());
    Field<Vector> sum(nL, Vector::zero());

    const auto faceValue = [&](std::size_t k) -> scalar
    {
        const DomainFace& df = dm.faces()[k];
        if (df.peer < 0)
            return bc[static_cast<std::size_t>(fg.patch[df.face])].pType == "fixedValue"
                       ? bc[static_cast<std::size_t>(fg.patch[df.face])].pValue
                       : pLocal[static_cast<std::size_t>(df.cell)];
        label o = -1, n = -1;
        ownerNeighbour(df, o, n);
        const scalar w = dm.faceOwnerWeight()[k];
        return w * pLocal[static_cast<std::size_t>(o)]
             + (1.0 - w) * pLocal[static_cast<std::size_t>(n)];
    };

    for (std::size_t k = 0; k < dm.faces().size(); ++k)
    {
        const DomainFace& df = dm.faces()[k];
        const Vector flux = dm.faceSf()[k] * faceValue(k);
        if (df.sign > 0) sum[static_cast<std::size_t>(df.cell)] += flux;
        else             sum[static_cast<std::size_t>(df.cell)] -= flux;
    }
    for (label i = 0; i < dm.nOwned(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        grad[u] = sum[u] / dm.cellVolumes()[u];
    }
}

/// Face fluxes of a haloed cell velocity on the local face array: interior
/// faces interpolate with the mesh's own owner weight, boundary faces take the
/// BC value, zero-normal patches stay exactly zero. Both ranks of a coupled
/// face compute the identical double from identical inputs (chflow-3d-mpi-flow
/// faceFluxes, verbatim).
void faceFluxes(const DomainMesh& dm, const Field<Vector>& U,
                const std::vector<PatchBC>& bc, const FaceGeom& fg,
                Field<scalar>& phi)
{
    for (std::size_t k = 0; k < dm.faces().size(); ++k)
    {
        const DomainFace& df = dm.faces()[k];
        const Vector& sf = dm.faceSf()[k];
        if (df.peer < 0)
        {
            const PatchBC& pb = bc[static_cast<std::size_t>(fg.patch[df.face])];
            if (pb.zeroNormal) { phi[k] = 0.0; continue; }
            phi[k] = dot(uFaceValue(pb, U[static_cast<std::size_t>(df.cell)]), sf);
            continue;
        }
        label o = -1, n = -1;
        ownerNeighbour(df, o, n);
        const scalar w = dm.faceOwnerWeight()[k];
        const Vector uf = w * U[static_cast<std::size_t>(o)]
                        + (1.0 - w) * U[static_cast<std::size_t>(n)];
        phi[k] = dot(uf, sf);
    }
}

void cellDivPhi(const DomainMesh& dm, const Field<scalar>& phi, Field<scalar>& div)
{
    const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
    std::fill(div.begin(), div.end(), 0.0);
    for (std::size_t k = 0; k < dm.faces().size(); ++k)
    {
        const DomainFace& df = dm.faces()[k];
        const std::size_t i = static_cast<std::size_t>(df.cell);
        if (i < nL) div[i] += df.sign * phi[k];
    }
}

/// The per-step momentum solve: Euler ddt (V/dt diagonal, (V/dt) U_old
/// history), upwind convection on the step's phi, uniform-nu diffusion,
/// explicit -V grad(p^n) + V force on the right.
///
/// Unlike the steady SIMPLE twin, PISO has no outer iteration to re-solve the
/// momentum, so the rank-local Gauss-Seidel cannot be left frozen at the
/// step-start halo: its fixed point would be the local sub-system with the
/// old cut values, not the serial linear system. The sweeps are therefore
/// wrapped in a domain iteration -- GS rounds on owned cells, an MPI_Sendrecv
/// halo exchange, repeat -- until the GLOBAL relative velocity change
/// (reduceMax, order independent and exact) falls below `momentumTol`. The
/// fixed point of that iteration is exactly the serial GS fixed point, the
/// same A U = rhs, which is what makes the gathered fields agree between rank
/// counts to the last digits rather than to a splitting error.
///
/// Stores the pressure-free extensive source rhsBase = (V/dt) U_old + V force
/// and the coupling links so the correctors can rebuild
/// HbyA = rAU (rhsBase + sum coef U_peer) / V from the corrected velocity,
/// the serial rebuildHbyA's twin.
struct MomentumLocal
{
    std::vector<std::vector<std::pair<label, scalar>>> links; // (slot, coef)
    std::vector<Vector> rhsBase;
};

scalar momentumSolve(const parallel::Decomposition& dec, label rank, MPI_Comm comm,
                     const DomainMesh& dm, const Field<scalar>& phi,
                     const Field<Vector>& UOld, const Field<Vector>& gradPn,
                     const Field<Vector>& bodyForce, scalar nu, scalar dt,
                     const std::vector<PatchBC>& bc, const FaceGeom& fg,
                     int sweeps, int maxIters, scalar momentumTol,
                     Field<Vector>& U, MomentumLocal& m,
                     Field<scalar>& rAU, label& haloMoved,
                     double* haloTime = nullptr,
                     const Field<scalar>* nuEffFace = nullptr)
{
    const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
    m.links.assign(nL, {});
    m.rhsBase.assign(nL, Vector::zero());
    std::vector<scalar> aP(nL, 0.0);
    std::vector<Vector> rhs(nL, Vector::zero());

    const auto& vol = dm.cellVolumes();
    for (label i = 0; i < dm.nOwned(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        const scalar vd = vol[u] / dt;
        aP[u] += vd;
        m.rhsBase[u] = vd * UOld[u] + bodyForce[u] * vol[u];
        rhs[u] = m.rhsBase[u] - gradPn[u] * vol[u];
    }

    for (std::size_t k = 0; k < dm.faces().size(); ++k)
    {
        const DomainFace& df = dm.faces()[k];
        const std::size_t i = static_cast<std::size_t>(df.cell);
        const scalar Fi = df.sign * phi[k];           // outward from cell i
        const std::size_t f = static_cast<std::size_t>(df.face);
        // §5.718: per-face effective viscosity (nu + harmonic nut) when the
        // case declares turbulence; absent, the uniform molecular nu keeps
        // the laminar arithmetic bit for bit
        const scalar nuFace = nuEffFace ? (*nuEffFace)[k] : nu;
        const scalar coef = nuFace * fg.ortho[f];

        if (df.peer < 0)
        {
            const PatchBC& pb = bc[static_cast<std::size_t>(fg.patch[df.face])];
            if (pb.uType == "fixedValue")
            {
                aP[i] += coef;
                rhs[i] += pb.uValue * coef;
            }
            if (Fi >= 0) aP[i] += Fi;
            else rhs[i] += pb.uValue * (-Fi);
            continue;
        }
        aP[i] += coef;
        m.links[i].push_back({df.peer, coef});
        if (Fi >= 0) aP[i] += Fi;
        else m.links[i].push_back({df.peer, -Fi});
    }

    int iters = 0;
    for (int outer = 1; outer <= maxIters; ++outer)
    {
        iters = outer;
        const double th0 = haloTime ? MPI_Wtime() : 0.0;
        haloMoved += parallel::mpi::exchange(dec, rank, U, comm);
        if (haloTime) *haloTime += MPI_Wtime() - th0;
        const Field<Vector> UPrev = U;
        for (int sweep = 0; sweep < sweeps; ++sweep)
        {
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                Vector acc = rhs[u];
                for (const auto& L : m.links[u])
                    acc += U[static_cast<std::size_t>(L.first)] * L.second;
                U[u] = acc / std::max(aP[u], 1e-300);
            }
        }
        scalar dU = 0, uScale = 0;
        for (label i = 0; i < dm.nOwned(); ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            dU = std::max(dU, mag(U[u] - UPrev[u]));
            uScale = std::max(uScale, mag(U[u]));
        }
        const scalar dG = parallel::mpi::reduceMax(dU, comm);
        const scalar sG = std::max(parallel::mpi::reduceMax(uScale, comm), 1e-300);
        if (dG / sG < momentumTol) break;
    }
    for (label i = 0; i < dm.nOwned(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        rAU[u] = vol[u] / std::max(aP[u], 1e-300);
    }
    return static_cast<scalar>(iters);
}

/// Distributed scalar transport on the same decomposition and PISO flux:
///   V (s - sOld)/dt + sum_f [ phi_f s_up + gamma_f SnGrad(s) ] = sourceExt
///
/// The boundary linearisation is volScalarField::linearise's own: fixedValue
/// gives c=0, k=s_bc (both convection and diffusion read the prescribed face
/// value), fixedGradient gives c=1, k=grad*d (diffusion adds gamma |Sf| grad
/// to the rhs, convection upwinds the owner), zeroGradient gives c=1, k=0.
/// On internal faces upwind convection and the harmonic/constant face
/// diffusivity are the serial fvm::div / fvm::laplacianFace stencils. The GS
/// outer domain iteration's fixed point is that serial linear system's GS
/// fixed point, so every rank converges to the same global field.
scalar scalarTransportSolve(const parallel::Decomposition& dec, label rank, MPI_Comm comm,
                            const DomainMesh& dm, const Field<scalar>& phi,
                            const Field<scalar>& gammaFace,
                            const Field<scalar>& sourceExt, scalar dt,
                            const std::vector<PatchBC>& bc, const FaceGeom& fg,
                            int sweeps, int maxIters, scalar tol,
                            Field<scalar>& s, label& haloMoved,
                            const std::vector<scalar>* spExt = nullptr,
                            const std::vector<scalar>* bValueFace = nullptr)
{
    const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
    const Field<scalar> sOld = s;
    std::vector<scalar> aP(nL, 0.0);
    std::vector<std::vector<std::pair<label, scalar>>> links(nL);
    std::vector<scalar> rhs(nL, 0.0);
    const auto& vol = dm.cellVolumes();

    for (label i = 0; i < dm.nOwned(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        const scalar vd = vol[u] / dt;
        aP[u] = vd;
        if (spExt) aP[u] += (*spExt)[u];   // §5.718: implicit destruction
        rhs[u] = vd * sOld[u] + sourceExt[u];
    }

    for (std::size_t k = 0; k < dm.faces().size(); ++k)
    {
        const DomainFace& df = dm.faces()[k];
        const std::size_t i = static_cast<std::size_t>(df.cell);
        const std::size_t f = static_cast<std::size_t>(df.face);
        const scalar Fi = df.sign * phi[k];
        const scalar coef = gammaFace[k] * fg.ortho[f];

        if (df.peer < 0)
        {
            const PatchBC& pb = bc[static_cast<std::size_t>(fg.patch[df.face])];
            // §5.718: a per-face boundary value (the log-layer wall epsilon)
            // overrides the patch-level one; absent, the serial patch value
            const scalar bValue =
                bValueFace ? (*bValueFace)[k] : pb.tValue;
            if (pb.tType == "fixedValue")
            {
                // linearise: c=0, k=s_bc, for div (+1) and laplacian (-1)
                aP[i] += coef;
                rhs[i] += coef * bValue - Fi * bValue;
            }
            else if (pb.tType == "fixedGradient")
            {
                // gamma |Sf| grad enters the rhs; convection upwinds the owner
                rhs[i] += gammaFace[k] * fg.magSf[f] * pb.tValue;
                aP[i] += Fi;
            }
            else
            {
                aP[i] += Fi;
            }
            continue;
        }
        aP[i] += coef;
        links[i].push_back({df.peer, coef});
        if (Fi >= 0) aP[i] += Fi;
        else         links[i].push_back({df.peer, -Fi});
    }

    int iters = 0;
    for (int outer = 1; outer <= maxIters; ++outer)
    {
        iters = outer;
        haloMoved += parallel::mpi::exchange(dec, rank, s, comm);
        const Field<scalar> sPrev = s;
        for (int sweep = 0; sweep < sweeps; ++sweep)
        {
            for (label i = 0; i < dm.nOwned(); ++i)
            {
                const std::size_t u = static_cast<std::size_t>(i);
                scalar acc = rhs[u];
                for (const auto& L : links[u])
                    acc += s[static_cast<std::size_t>(L.first)] * L.second;
                s[u] = acc / std::max(aP[u], 1e-300);
            }
        }
        scalar dS = 0, sScale = 0;
        for (label i = 0; i < dm.nOwned(); ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            dS = std::max(dS, std::abs(s[u] - sPrev[u]));
            sScale = std::max(sScale, std::abs(s[u]));
        }
        const scalar dG = parallel::mpi::reduceMax(dS, comm);
        const scalar sG = std::max(parallel::mpi::reduceMax(sScale, comm), 1e-300);
        if (dG / sG < tol) break;
    }
    return static_cast<scalar>(iters);
}

// §5.718 (P0-1b): distributed k-epsilon, defined in terms of the scalar
// transport above (it reads the anonymous-namespace serial-twin arithmetic
// from inside cf::app, so the formulas are literally the same functions)

/// HbyA on owned slots from the current (haloed) velocity: the serial
/// rebuildHbyA's arithmetic, rAU (rhsBase + sum coef U_peer) / V.
void buildHbyA(const DomainMesh& dm, const Field<Vector>& U, const MomentumLocal& m,
               const Field<scalar>& rAU, Field<Vector>& HbyA)
{
    const auto& vol = dm.cellVolumes();
    for (label i = 0; i < dm.nOwned(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        Vector h = m.rhsBase[u];
        for (const auto& L : m.links[u])
            h += U[static_cast<std::size_t>(L.first)] * L.second;
        HbyA[u] = rAU[u] * h / vol[u];
    }
}


/// 5.684 (K5 AMG): distributed CG with a domain-local AMG block-Jacobi
/// preconditioner. Each rank builds the aggregation AMG hierarchy on its
/// owned principal submatrix (owned rows/cols of LocalCSR; halo couplings
/// stay in the diagonal and are dropped from the off-diagonal block, which
/// is an SPD M-matrix block for every decomposition) and applies one local
/// V-cycle to the owned residual. Dot products and norms are the same
/// MPI_Allreduce collectives as solveDistCG; the outer system is unchanged.
parallel::mpi::DistReport solveDistAMGCG(
    const parallel::Decomposition& dec, label rank, const LocalCSR& L,
    const std::vector<double>& bOwned, double tol, int maxIter, MPI_Comm comm,
    const AmgPreconditioner& prec)
{
    using parallel::mpi::Vec;
    using parallel::mpi::localMatvec;
    using parallel::mpi::globalDot;
    using parallel::mpi::globalInfNorm;
    const label nOwn = dec.nCells(rank);
    const label nLocal = dec.nLocal(rank);
    const std::size_t no = static_cast<std::size_t>(nOwn);

    parallel::mpi::DistReport rep;
    Vec x(static_cast<std::size_t>(nLocal), 0.0);
    Vec r(no, 0.0), z(no, 0.0), p(no, 0.0), Ap(no, 0.0);

    const Vec Ax = localMatvec(dec, rank, L, x, comm);
    for (label i = 0; i < nOwn; ++i)
        r[static_cast<std::size_t>(i)] =
            bOwned[static_cast<std::size_t>(i)] - Ax[static_cast<std::size_t>(i)];

    double bInf = 0;
    for (label i = 0; i < nOwn; ++i)
        bInf = std::max(bInf, std::abs(bOwned[static_cast<std::size_t>(i)]));
    rep.bnorm = std::max(parallel::mpi::reduceMax(bInf, comm), 1e-300);
    rep.finalResidual = globalInfNorm(dec, rank, r, comm);
    if (rep.finalResidual / rep.bnorm < tol)
    {
        rep.converged = true;
        rep.x = x;
        return rep;
    }

    auto applyPrec = [&](const Vec& rin, Vec& zout)
    {
        std::vector<double> rv(no), zv(no, 0.0);
        for (label i = 0; i < nOwn; ++i)
            rv[static_cast<std::size_t>(i)] = rin[static_cast<std::size_t>(i)];
        prec.apply(rv, zv);
        for (label i = 0; i < nOwn; ++i)
            zout[static_cast<std::size_t>(i)] = zv[static_cast<std::size_t>(i)];
    };
    applyPrec(r, z);

    Vec pLocal(static_cast<std::size_t>(nLocal), 0.0);
    for (label i = 0; i < nOwn; ++i)
        pLocal[static_cast<std::size_t>(i)] = z[static_cast<std::size_t>(i)];
    double rz = globalDot(dec, rank, r, z, comm);

    for (int it = 1; it <= maxIter; ++it)
    {
        Ap = localMatvec(dec, rank, L, pLocal, comm);
        const double pAp = globalDot(dec, rank, pLocal, Ap, comm);
        if (pAp <= 0 || std::abs(rz) < 1e-300) break;

        const double alpha = rz / pAp;
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            x[u] += alpha * pLocal[u];
            r[u] -= alpha * Ap[u];
        }
        rep.iterations = it;
        rep.finalResidual = globalInfNorm(dec, rank, r, comm);
        if (rep.finalResidual / rep.bnorm < tol)
        {
            rep.converged = true;
            break;
        }

        applyPrec(r, z);
        const double rzNew = globalDot(dec, rank, r, z, comm);
        const double beta = rzNew / rz;
        rz = rzNew;
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            pLocal[u] = z[u] + beta * pLocal[u];
        }
    }

    rep.x = x;
    return rep;
}

/// 5.715 (K5): distributed CG with the global cross-rank aggregation AMG
/// preconditioner (one hierarchy across ranks, global coarse direct solve).
/// The outer CG is the same collectives as solveDistCG / solveDistAMGCG; only
/// applyPrec changes to the distributed V-cycle of GlobalAmg.
parallel::mpi::DistReport solveDistGlobalAMGCG(
    const parallel::Decomposition& dec, label rank, const LocalCSR& L,
    const std::vector<double>& bOwned, double tol, int maxIter, MPI_Comm comm,
    parallel::mpi::GlobalAmg& prec, const std::vector<label>& gRow)
{
    using parallel::mpi::Vec;
    using parallel::mpi::localMatvec;
    using parallel::mpi::globalDot;
    using parallel::mpi::globalInfNorm;
    const label nOwn = dec.nCells(rank);
    const label nLocal = dec.nLocal(rank);
    const std::size_t no = static_cast<std::size_t>(nOwn);

    parallel::mpi::DistReport rep;
    Vec x(static_cast<std::size_t>(nLocal), 0.0);
    Vec r(no, 0.0), z(static_cast<std::size_t>(nLocal), 0.0), p(no, 0.0), Ap(no, 0.0);

    const Vec Ax = localMatvec(dec, rank, L, x, comm);
    for (label i = 0; i < nOwn; ++i)
        r[static_cast<std::size_t>(i)] =
            bOwned[static_cast<std::size_t>(i)] - Ax[static_cast<std::size_t>(i)];

    double bInf = 0;
    for (label i = 0; i < nOwn; ++i)
        bInf = std::max(bInf, std::abs(bOwned[static_cast<std::size_t>(i)]));
    rep.bnorm = std::max(parallel::mpi::reduceMax(bInf, comm), 1e-300);
    rep.finalResidual = globalInfNorm(dec, rank, r, comm);
    if (rep.finalResidual / rep.bnorm < tol)
    {
        rep.converged = true;
        rep.x = x;
        return rep;
    }

    auto applyPrec = [&](const Vec& rin, Vec& pOut)
    {
        Vec zLocal(static_cast<std::size_t>(nLocal), 0.0);
        prec.apply(dec, rank, comm, L, gRow, rin, zLocal);
        pOut.assign(no, 0.0);
        for (label i = 0; i < nOwn; ++i)
            pOut[static_cast<std::size_t>(i)] = zLocal[static_cast<std::size_t>(i)];
    };
    applyPrec(r, z);

    Vec pLocal(static_cast<std::size_t>(nLocal), 0.0);
    for (label i = 0; i < nOwn; ++i)
        pLocal[static_cast<std::size_t>(i)] = z[static_cast<std::size_t>(i)];
    double rz = globalDot(dec, rank, r, z, comm);

    for (int it = 1; it <= maxIter; ++it)
    {
        Ap = localMatvec(dec, rank, L, pLocal, comm);
        const double pAp = globalDot(dec, rank, pLocal, Ap, comm);
        if (pAp <= 0 || std::abs(rz) < 1e-300) break;

        const double alpha = rz / pAp;
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            x[u] += alpha * pLocal[u];
            r[u] -= alpha * Ap[u];
        }
        rep.iterations = it;
        rep.finalResidual = globalInfNorm(dec, rank, r, comm);
        if (rep.finalResidual / rep.bnorm < tol)
        {
            rep.converged = true;
            break;
        }

        applyPrec(r, z);
        const double rzNew = globalDot(dec, rank, r, z, comm);
        const double beta = rzNew / rz;
        rz = rzNew;
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            pLocal[u] = z[u] + beta * pLocal[u];
        }
    }

    rep.x = x;
    return rep;
}

/// The full-p Poisson as a rank-local CSR: laplacian(rAUf, p) = div(phi) with
/// the case's own pressure BCs. Diagonal from every incident face coefficient,
/// off-diagonal -coef on the neighbour slot (owned or halo), Dirichlet faces
/// folded into the diagonal with the prescribed value on the right.
void assemblePoisson(const DomainMesh& dm, const Field<scalar>& rAU,
                     const Field<scalar>& divPhi, const std::vector<PatchBC>& bc,
                     const FaceGeom& fg, LocalCSR& L, std::vector<double>& b)
{
    const label nOwn = dm.nOwned();
    struct Entry { label col; double val; };
    std::vector<std::vector<Entry>> mat(static_cast<std::size_t>(nOwn));
    std::vector<double> diag(static_cast<std::size_t>(nOwn), 0.0);

    b.assign(static_cast<std::size_t>(nOwn), 0.0);
    for (label i = 0; i < nOwn; ++i)
        b[static_cast<std::size_t>(i)] = -divPhi[static_cast<std::size_t>(i)];

    // rAUf needs the neighbour's rAU: haloed before this call.
    for (std::size_t k = 0; k < dm.faces().size(); ++k)
    {
        const DomainFace& df = dm.faces()[k];
        const std::size_t i = static_cast<std::size_t>(df.cell);
        if (df.cell >= nOwn) continue; // halo-side duplicate: rows are owned only
        const std::size_t f = static_cast<std::size_t>(df.face);
        if (df.peer < 0)
        {
            const PatchBC& pb = bc[static_cast<std::size_t>(fg.patch[df.face])];
            if (pb.pType != "fixedValue") continue; // zeroGradient: no term
            const scalar coef = rAU[i] * fg.ortho[f];
            diag[i] += coef;
            b[i] += coef * pb.pValue;
            continue;
        }
        label o = -1, n = -1;
        ownerNeighbour(df, o, n);
        const scalar w = dm.faceOwnerWeight()[k];
        const scalar rAUf = w * rAU[static_cast<std::size_t>(o)]
                          + (1.0 - w) * rAU[static_cast<std::size_t>(n)];
        const scalar coef = rAUf * fg.ortho[f];
        diag[i] += coef;
        mat[i].push_back({df.peer, -coef});
    }

    L.nRows = nOwn;
    L.rowStart.clear();
    L.cols.clear();
    L.vals.clear();
    L.rowStart.push_back(0);
    for (label i = 0; i < nOwn; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        L.cols.push_back(i);
        L.vals.push_back(diag[u]);
        for (const Entry& e : mat[u])
        {
            L.cols.push_back(e.col);
            L.vals.push_back(e.val);
        }
        L.rowStart.push_back(static_cast<label>(L.cols.size()));
    }
    parallel::mpi::buildInvDiag(L);
}

} // namespace

// §5.718 (P0-1b): distributed k-epsilon; reads the anonymous-namespace
// serial-twin arithmetic above from inside cf::app
#include "mpiTurbulence.h"
using cf::app::MpiTurb;

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank = 0, size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    int exitCode = 0;
    try
    {
        if (argc < 2)
            cfFatal("usage: chflow-3d-mpi-piso <case.dict> (run under mpiexec -np N)");
        const std::string casePath = argv[1];
        const Dictionary dict = Dictionary::parseFile(casePath);

        // ---- scope refusals: anything the serial step offers beyond the
        // fixed-mesh core must be refused, not quietly dropped. §5.718 moved
        // `turbulence` out of this list: opt-in kEpsilon is implemented
        // distributed (kEpsilon + wall functions only, validated below).
        for (const char* key : {"porous", "rotatingFrame",
                                "mrf", "cyclic", "ale", "meshMotion", "vof",
                                "eulerEuler", "radiation", "dpm", "combustion"})
        {
            if (dict.has(key))
                cfFatal(std::string("mpiPiso: the distributed PISO implements the laminar")
                        + " fixed-mesh step only; the case declares '" + key
                        + "', which the distributed app would silently drop");
        }
        if (dict.has("schemes"))
        {
            const Dictionary& sch = dict.getDict("schemes");
            const std::string ddt = sch.getWordOr("ddt", "Euler");
            if (ddt != "Euler")
                cfFatal("mpiPiso: schemes ddt '" + ddt + "' is not implemented"
                        " distributed: the step honours Euler only here (BDF2 needs"
                        " three levels carried across the decomposition)");
            const std::string grad = sch.getWordOr("grad", "linear");
            if (grad != "linear")
                cfFatal("mpiPiso: schemes grad '" + grad + "' is not implemented"
                        " distributed: only the linear Gauss gradient is");
        }

        // ---- declared decomposition, refused before anything is built ----
        label declaredDomains = size;
        if (dict.has("mpi") && dict.getDict("mpi").has("domains"))
            declaredDomains = dict.getDict("mpi").getInt("domains");
        if (declaredDomains != size)
            cfFatal("mpiPiso: the case declares " + std::to_string(declaredDomains)
                    + " domains, which does not match the launched np=" +
                    std::to_string(size) + "; np and the decomposition must agree");

        const polyMesh mesh = MeshLoader::fromCase(dict, casePath);
        const label nC = mesh.nCells();
        if (size > nC)
            cfFatal("mpiPiso: " + std::to_string(size) + " domains for " + std::to_string(nC)
                    + " cells -- more domains than mesh segments, an empty domain "
                      "owns no face and its stencil degenerates");

        const scalar nu = dict.getScalar("nu");
        const FaceGeom fg = makeFaceGeom(mesh);

        // ---- boundary conditions, the simpleFoamApp reading ----
        std::vector<PatchBC> bc(static_cast<std::size_t>(mesh.nPatches()));
        const auto& patches = mesh.patches();
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            const std::string& pname = patches[static_cast<std::size_t>(patch)].name;
            const std::string ptype = patches[static_cast<std::size_t>(patch)].type;
            if (ptype == "cyclic" || ptype == "totalPressure")
                cfFatal("mpiPiso: patch '" + pname + "' is type '" + ptype
                        + "', which the distributed step does not implement");
            PatchBC b;
            b.zeroNormal = ptype == "symmetry" || ptype == "empty";
            if (dict.has("patches"))
            {
                const Dictionary& ps = dict.getDict("patches");
                if (ps.has(pname))
                {
                    const Dictionary& pd = ps.getDict(pname);
                    if (pd.has("U"))
                    {
                        const auto ul = pd.getScalarList("U");
                        if (ul.size() != 3) cfFatal("mpiPiso: patch U needs 3 values");
                        b.uType = pd.getWordOr("UType", "fixedValue");
                        b.uValue = Vector{ul[0], ul[1], ul[2]};
                    }
                    else if (ptype == "wall") { b.uType = "fixedValue"; }
                    if (pd.has("p"))
                    {
                        b.pType = pd.getWordOr("pType", "fixedValue");
                        b.pValue = pd.getScalar("p");
                    }
                    if (pd.has("T"))
                    {
                        b.tType = pd.getWordOr("TType", "fixedValue");
                        b.tValue = pd.getScalar("T");
                    }
                    else if (pd.has("heatFlux"))
                    {
                        b.tType = "fixedGradient";
                        b.tValue = pd.getScalar("heatFlux");
                    }
                    else if (pd.has("TType"))
                    {
                        b.tType = pd.getWord("TType");
                        b.tValue = pd.getScalarOr("TValue", 0.0);
                    }
                    if (b.tType != "zeroGradient" && b.tType != "fixedValue"
                        && b.tType != "fixedGradient")
                        cfFatal("mpiPiso: patch '" + pname + "' temperature type '"
                                + b.tType + "' is not implemented distributed"
                                " (zeroGradient, fixedValue or fixedGradient)");
                }
            }
            bc[static_cast<std::size_t>(patch)] = b;
        }
        {
            bool anyFixedP = false;
            for (const PatchBC& b : bc) if (b.pType == "fixedValue") anyFixedP = true;
            if (!anyFixedP)
                cfFatal("mpiPiso: no patch carries a fixedValue pressure -- the"
                        " full-p Poisson has no reference (the serial step needs"
                        " one too, it only fails to say so)");
        }

        // ---- PISO controls ----
        scalar dt = 0.0, endTime = 0.0;
        int correctors = 2;
        scalar continuityTol = 1e-10, linearTol = 1e-10;
        scalar momentumTol = 1e-10;
        int linearMaxIter = 2000, gsSweeps = 60, reportEvery = 10;
        int momentumIters = 200;
        std::string pressurePreconditioner = "diag";
        Vector bodyForce = Vector::zero();

        // ---- §5.718 (P0-1b): opt-in distributed k-epsilon
        bool turbOn = dict.has("turbulence");
        TurbulenceConfig turbCfg;
        if (turbOn)
        {
            turbCfg = TurbulenceConfig::fromCase(dict);
            // the serial fromCase silently ignores unknown words; the
            // distributed step refuses them instead
            {
                static const char* known[] = {
                    "model", "intensity", "lengthScale", "relaxation",
                    "wallFunction", "wallFunctionFamily", "C_DES", "reOnset",
                    "onsetWidth", "gammaRate", "gammaInlet", "testRatio",
                    "Cdes", "Aplus", "kappa", "sasC",
                    "v2fCmu", "v2fC1", "v2fC2", "v2fCt", "v2fCl"};
                const Dictionary& td = dict.getDict("turbulence");
                for (const std::string& k : td.keys())
                {
                    bool ok = false;
                    for (const char* w : known)
                        if (k == w) { ok = true; break; }
                    if (!ok)
                        cfFatal("mpiPiso: turbulence{ " + k
                                + " } is not recognised");
                }
            }
            if (turbCfg.model != "kEpsilon")
                cfFatal("mpiPiso: turbulence model '" + turbCfg.model
                        + "' is not implemented distributed (kEpsilon only);"
                          " use chflow-piso-foam for the full family");
            if (!turbCfg.wallFunction)
                cfFatal("mpiPiso: turbulence wallFunction false is not"
                        " implemented distributed (the wall layer is the"
                        " law-of-the-wall nut; use chflow-piso-foam for"
                        " wall-resolved runs)");
        }

        // ---- §5.716 (P0-1): opt-in distributed scalar-property energy ----
        // Parsed through EnergyProps::fromCase so key spellings and validation
        // stay aligned with the serial EnergyModel; the distributed stencil
        // implements the constant-property convection-diffusion equation plus
        // Boussinesq buoyancy. Anything that needs per-cell properties, wall
        // functions, CN or enthalpy latent capacity is refused explicitly.
        bool energyOn = dict.has("energy");
        EnergyProps energyProps;
        if (energyOn && turbOn)
            cfFatal("mpiPiso: energy{} and turbulence{} together are not"
                    " implemented distributed (the energy arm has no turbulent"
                    " diffusivity to read nut from); run them separately");
        if (energyOn)
        {
            energyProps = EnergyProps::fromCase(dict);
            if (energyProps.variableProperties || energyProps.variableDensityBuoyancy
                || energyProps.pRgh || energyProps.phase.enabled)
                cfFatal("mpiPiso: energy variableProperties /"
                        " variableDensityBuoyancy / pRgh / phaseChange are not"
                        " implemented distributed; use chflow-piso-foam for"
                        " those thermal arms");
            if (energyProps.viscousDissipation || energyProps.turbulentDissipation)
                cfFatal("mpiPiso: energy viscousDissipation /"
                        " turbulentDissipation need turbulence state, which the"
                        " distributed step does not carry");
            if (dict.has("patches"))
            {
                const Dictionary& ps = dict.getDict("patches");
                for (const std::string& pname : ps.keys())
                {
                    const Dictionary& pd = ps.getDict(pname);
                    if (pd.has("heatFlux"))
                    {
                        const label pid = mesh.patchIdByName(pname);
                        bc[static_cast<std::size_t>(pid)].tType = "fixedGradient";
                        bc[static_cast<std::size_t>(pid)].tValue =
                            pd.getScalar("heatFlux") / energyProps.kappa;
                    }
                }
            }
        }

        if (!dict.has("piso"))
            cfFatal("mpiPiso: the case needs a piso { dt; endTime; ... } block");
        {
            const Dictionary& sd = dict.getDict("piso");
            dt = sd.getScalar("dt");
            endTime = sd.getScalar("endTime");
            correctors = static_cast<int>(sd.getScalarOr("correctors", correctors));
            continuityTol = sd.getScalarOr("continuityTol", continuityTol);
            linearTol = sd.getScalarOr("linearTol", linearTol);
            linearMaxIter = static_cast<int>(sd.getScalarOr("linearMaxIter", linearMaxIter));
            gsSweeps = static_cast<int>(sd.getScalarOr("gsSweeps", gsSweeps));
            reportEvery = static_cast<int>(sd.getScalarOr("reportEvery", reportEvery));
            momentumTol = sd.getScalarOr("momentumTol", momentumTol);
            momentumIters = static_cast<int>(sd.getScalarOr("momentumIters", momentumIters));
            if (sd.has("pressurePreconditioner"))
            {
                pressurePreconditioner = sd.getWord("pressurePreconditioner");
                if (pressurePreconditioner != "diag"
                    && pressurePreconditioner != "amg"
                    && pressurePreconditioner != "gamg")
                    cfFatal("mpiPiso: piso pressurePreconditioner '"
                            + pressurePreconditioner
                            + "' is not recognised (diag, amg or gamg)");
            }
            if (sd.has("force"))
            {
                const auto fv = sd.getScalarList("force");
                if (fv.size() != 3) cfFatal("mpiPiso: force needs 3 values");
                bodyForce = Vector{fv[0], fv[1], fv[2]};
            }
        }
        if (!(dt > 0.0) || !(endTime > 0.0))
            cfFatal("mpiPiso: piso{ dt endTime } must both be positive");
        if (correctors < 1)
            cfFatal("mpiPiso: piso{ correctors } must be at least 1");
        if (!(momentumTol > 0.0) || momentumIters < 1)
            cfFatal("mpiPiso: piso{ momentumTol momentumIters } must be a positive"
                    " tolerance and at least one domain iteration -- zero would"
                    " freeze the halo at the step start and solve a different"
                    " system than the serial step");

        Vector uInit = Vector::zero();
        if (dict.has("initial"))
        {
            const Dictionary& ini = dict.getDict("initial");
            if (ini.has("U"))
            {
                const auto ul = ini.getScalarList("U");
                if (ul.size() != 3) cfFatal("mpiPiso: initial U needs 3 values");
                uInit = Vector{ul[0], ul[1], ul[2]};
            }
        }

        std::string dumpName = "flow.dat";
        if (dict.has("output"))
            dumpName = dict.getDict("output").getWordOr("dump", dumpName);

        // ---- 5.713 (K5): opt-in per-phase wall-clock timing ----
        // Off by default so an existing case's stdout and dumps stay byte-for-byte
        // identical. `timing {}` enables the breakdown; `enabled false` disables
        // it explicitly; `file` overrides the TSV path (rank 0 writes it).
        bool doTiming = false;
        std::string timingFile;
        if (dict.has("timing"))
        {
            const Dictionary& td = dict.getDict("timing");
            for (const std::string& k : td.keys())
                if (k != "enabled" && k != "file")
                    cfFatal("mpiPiso: timing{ " + k
                            + " } is not recognised (enabled or file)");
            doTiming = td.has("enabled") ? td.getBool("enabled") : true;
            const std::string base = dumpName.substr(0, dumpName.find_last_of('.'));
            timingFile = td.getWordOr(
                "file", base + "_timing_np" + std::to_string(size) + ".tsv");
        }

        const parallel::Decomposition dec(mesh, size);
        const parallel::DomainSet ds(dec);
        const parallel::DomainMesh& dm = ds[rank];

        scalar maxArea = 0;
        for (label f = 0; f < mesh.nFaces(); ++f)
            maxArea = std::max(maxArea, fg.magSf[static_cast<std::size_t>(f)]);
        maxArea = std::max(parallel::mpi::reduceMax(maxArea, comm), 1e-300);

        const std::size_t nL = static_cast<std::size_t>(dm.nLocal());
        Field<Vector> U(nL, uInit);
        Field<scalar> p(nL, 0.0);
        Field<scalar> phi(dm.faces().size(), 0.0);
        Field<scalar> rAU(nL, 0.0);
        Field<scalar> rAUhalo(nL, 0.0);
        Field<Vector> gradPn(nL, Vector::zero());
        Field<Vector> gradP(nL, Vector::zero());
        Field<Vector> HbyA(nL, Vector::zero());
        Field<scalar> divPhi(nL, 0.0);
        Field<Vector> UOld;

        // §5.716: distributed scalar-property energy. alphaCell is uniform so
        // harmonicFaceGamma is that same number on every face; Boussinesq
        // buoyancy rides into the momentum solve as a per-cell force.
        Field<scalar> T;
        Field<scalar> gammaFace;
        Field<scalar> sourceExt;
        Field<Vector> bodyForceLocal(nL, bodyForce);
        const bool buoyancyOn = energyOn && energyProps.beta != 0.0
                             && mag2(energyProps.gravity) > 0.0;
        if (energyOn)
        {
            const scalar alpha = energyProps.alphaMolecular();
            gammaFace.assign(dm.faces().size(), alpha);
            sourceExt.assign(static_cast<std::size_t>(dm.nOwned()), 0.0);
            const scalar sExt = energyProps.volumetricSource
                              / (energyProps.rho * energyProps.cp);
            for (label i = 0; i < dm.nOwned(); ++i)
                sourceExt[static_cast<std::size_t>(i)] =
                    dm.cellVolumes()[static_cast<std::size_t>(i)] * sExt;
            T.assign(nL, energyProps.initialT);
            if (energyProps.initialMode > 0)
            {
                Vector lo = mesh.minX(), hi = mesh.maxX();
                for (int a = 0; a < 3; ++a)
                {
                    lo[a] = parallel::mpi::reduceMin(lo[a], comm);
                    hi[a] = parallel::mpi::reduceMax(hi[a], comm);
                }
                const int axis = energyProps.initialAxis == "x" ? 0
                               : energyProps.initialAxis == "y" ? 1 : 2;
                const scalar span = hi[axis] - lo[axis];
                if (!(span > 0))
                    cfFatal("mpiPiso: energy initialAxis has no extent");
                for (label i = 0; i < dm.nOwned(); ++i)
                {
                    const Vector& c = mesh.cellCentres()[static_cast<std::size_t>(dm.cells()[static_cast<std::size_t>(i)])];
                    const scalar xi = (c[axis] - lo[axis]) / span;
                    T[static_cast<std::size_t>(i)] =
                        energyProps.initialT
                        + energyProps.initialAmplitude
                          * std::cos(energyProps.initialMode * M_PI * xi);
                }
            }
            parallel::mpi::exchange(dec, rank, T, comm);
        }

        // §5.718: the distributed k-epsilon state, built once from the same
        // BCs and face geometry the momentum arm reads
        MpiTurb turb;
        const Field<scalar>* nuEffFacePtr = nullptr;
        if (turbOn)
        {
            turb.build(mesh, dm, fg, bc, nu, turbCfg, rank, U);
            nuEffFacePtr = &turb.nuEffFace;
        }

        parallel::mpi::exchange(dec, rank, U, comm);
        faceFluxes(dm, U, bc, fg, phi);

        if (rank == 0)
        {
            log::info("mpiPisoSolver start ranks ", size, " cells ", nC,
                      " domains ", dec.nDomains(), " coupledFaces ", dec.nCoupledFaces(),
                      " nu ", num(nu), " dt ", num(dt), " endTime ", num(endTime),
                      " correctors ", correctors, " gsSweeps ", gsSweeps,
                      " pressurePreconditioner ", pressurePreconditioner,
                      " turbulence ", (turbOn ? "kEpsilon" : "off"),
                      " energy ", (energyOn ? "on" : "off"));
            if (energyOn)
                log::info("mpiPisoSolver energy alpha ", num(energyProps.alphaMolecular()),
                          " expansion ", num(energyProps.beta),
                          " initialT ", num(energyProps.initialT));
        }
        AmgSetupCache localAmg;
        int localRefreshes = 0;
        parallel::mpi::GlobalAmg globalAmg(parallel::mpi::GlobalAmgOptions{});
        // Global cell id of each owned row / local column slot: the bridge
        // from the rank-local CSR to the global aggregation hierarchy.
        std::vector<label> gRow(static_cast<std::size_t>(dm.nOwned()));
        for (label i = 0; i < dm.nOwned(); ++i)
            gRow[static_cast<std::size_t>(i)] = dm.cells()[static_cast<std::size_t>(i)];

        label haloMoved = 0;
        int step = 0;
        scalar t = 0.0, contErr = 1e300, cgItsTotal = 0;
        int cgFailures = 0;
        double tMomentum = 0.0, tPoisson = 0.0, tCg = 0.0, tHalo = 0.0, tWall = 0.0;
        const double tLoop0 = doTiming ? MPI_Wtime() : 0.0;

        // Step-level halo exchanges, timed without touching the default path.
        auto ex = [&](auto& f)
        {
            const double t0 = doTiming ? MPI_Wtime() : 0.0;
            const label moved = parallel::mpi::exchange(dec, rank, f, comm);
            if (doTiming) tHalo += MPI_Wtime() - t0;
            return moved;
        };
        while (t < endTime - 1e-12 * std::max(endTime, 1.0))
        {
            ++step;
            t += dt;

            // ---------------- momentum, once per step ----------------
            haloMoved += ex(U);
            haloMoved += ex(p);
            UOld = U; // owned + halo history: the halo slots are read by no
                      // owned-only loop, copying keeps the exchange honest
            localGrad(dm, p, bc, fg, gradPn);

            if (buoyancyOn)
                for (label i = 0; i < dm.nOwned(); ++i)
                {
                    const std::size_t u = static_cast<std::size_t>(i);
                    bodyForceLocal[u] = bodyForce
                        - energyProps.beta * (T[u] - energyProps.tRef)
                          * energyProps.gravity;
                }
            MomentumLocal m;
            const double tm0 = doTiming ? MPI_Wtime() : 0.0;
            double haloMomentum = 0.0;
            const scalar mIters = momentumSolve(dec, rank, comm, dm, phi, UOld,
                                                gradPn, bodyForceLocal, nu, dt, bc, fg,
                                                gsSweeps, momentumIters, momentumTol,
                                                U, m, rAU, haloMoved,
                                                doTiming ? &haloMomentum : nullptr,
                                                nuEffFacePtr);
            if (doTiming)
            {
                // momentumSolve's GS halo exchange is timed separately so the
                // compute and halo buckets stay disjoint (never double-counted).
                tMomentum += (MPI_Wtime() - tm0) - haloMomentum;
                tHalo += haloMomentum;
            }

            // ---------------- correctors ----------------
            int corrUsed = 0;
            contErr = 1e300;
            while (corrUsed < correctors)
            {
                ++corrUsed;
                haloMoved += ex(U);
                buildHbyA(dm, U, m, rAU, HbyA);
                // constrainHbyA: prescribed velocity keeps its face value at a
                // fixedValue patch; zero-normal patches stay zero (faceFluxes
                // reads both from bc). HbyA is then haloed itself: a coupled
                // face's interpolation reads the peer side's response, and the
                // peer computed it from the same frozen-halo inputs, so both
                // ranks write the identical double into phiHbyA.
                haloMoved += ex(HbyA);
                Field<scalar> phiHbyA(phi);
                faceFluxes(dm, HbyA, bc, fg, phiHbyA);

                cellDivPhi(dm, phiHbyA, divPhi);

                rAUhalo = rAU;
                haloMoved += ex(rAUhalo);
                LocalCSR L;
                std::vector<double> b;
                const double tp0 = doTiming ? MPI_Wtime() : 0.0;
                assemblePoisson(dm, rAUhalo, divPhi, bc, fg, L, b);
                parallel::mpi::DistReport rep;
                if (pressurePreconditioner == "amg")
                {
                    // owned principal submatrix for the local block AMG
                    SparseMatrix::Builder sb(dm.nOwned());
                    for (label i = 0; i < dm.nOwned(); ++i)
                        for (label k = L.rowStart[static_cast<std::size_t>(i)];
                             k < L.rowStart[static_cast<std::size_t>(i) + 1]; ++k)
                        {
                            const label c = L.cols[static_cast<std::size_t>(k)];
                            if (c < dm.nOwned())
                                sb.add(i, c, L.vals[static_cast<std::size_t>(k)]);
                        }
                    const SparseMatrix Aown = sb.finish();
                    if (!localAmg.matches(Aown))
                    {
                        const bool samePattern = localAmg.prec
                            && localAmg.rowStart == Aown.rowStart()
                            && localAmg.cols == Aown.cols();
                        if (samePattern
                            && localAmg.prec->refreshValues(Aown))
                        {
                            // 5.684: same local sparsity, new rAU values:
                            // keep the aggregation/coarse modes and refresh
                            // smoothers + Galerkin operators in place.
                            localAmg.rowStart = Aown.rowStart();
                            localAmg.cols = Aown.cols();
                            localAmg.vals = Aown.vals();
                            ++localAmg.reuses;
                            ++localRefreshes;
                        }
                        else
                            localAmg.store(Aown,
                                           std::make_unique<AmgPreconditioner>(Aown));
                    }
                    const double tc0 = doTiming ? MPI_Wtime() : 0.0;
                    rep = solveDistAMGCG(dec, rank, L, b, linearTol,
                                         linearMaxIter, comm, *localAmg.prec);
                    if (doTiming) tCg += MPI_Wtime() - tc0;
                }
                else if (pressurePreconditioner == "gamg")
                {
                    std::vector<label> gCol(L.cols.size());
                    for (std::size_t k = 0; k < L.cols.size(); ++k)
                    {
                        const label slot = L.cols[k];
                        gCol[k] = slot < dm.nOwned()
                                      ? dm.cells()[static_cast<std::size_t>(slot)]
                                      : dm.haloCells()[static_cast<std::size_t>(slot - dm.nOwned())];
                    }
                    globalAmg.refreshOrBuild(dec, rank, comm, L, gRow, gCol);
                    const double tc0 = doTiming ? MPI_Wtime() : 0.0;
                    rep = solveDistGlobalAMGCG(dec, rank, L, b, linearTol,
                                               linearMaxIter, comm, globalAmg, gRow);
                    if (doTiming) tCg += MPI_Wtime() - tc0;
                }
                else
                {
                    const double tc0 = doTiming ? MPI_Wtime() : 0.0;
                    rep = solveDistCG(dec, rank, L, b, linearTol,
                                      linearMaxIter, comm);
                    if (doTiming) tCg += MPI_Wtime() - tc0;
                }
                if (doTiming) tPoisson += MPI_Wtime() - tp0;
                cgItsTotal += rep.iterations;
                if (!rep.converged) ++cgFailures;

                Field<scalar> pSolved(static_cast<std::size_t>(nL), 0.0);
                for (label i = 0; i < dm.nOwned(); ++i)
                    pSolved[static_cast<std::size_t>(i)] = rep.x[static_cast<std::size_t>(i)];
                haloMoved += ex(pSolved);
                p = pSolved;

                localGrad(dm, p, bc, fg, gradP);
                for (label i = 0; i < dm.nOwned(); ++i)
                {
                    const std::size_t u = static_cast<std::size_t>(i);
                    U[u] = HbyA[u] - rAU[u] * gradP[u];
                }

                // consistent flux: phi = phiHbyA - rAUf SnGrad(p)|Sf|, owner-
                // oriented so both ranks of a cut write the identical double.
                for (std::size_t k = 0; k < dm.faces().size(); ++k)
                {
                    const DomainFace& df = dm.faces()[k];
                    const std::size_t f = static_cast<std::size_t>(df.face);
                    if (df.peer < 0)
                    {
                        const PatchBC& pb = bc[static_cast<std::size_t>(fg.patch[df.face])];
                        if (pb.pType != "fixedValue") { phi[k] = phiHbyA[k]; continue; }
                        const std::size_t i = static_cast<std::size_t>(df.cell);
                        const scalar coef = rAUhalo[i] * fg.ortho[f];
                        phi[k] = phiHbyA[k] - coef * (pb.pValue - p[i]);
                        continue;
                    }
                    label o = -1, n = -1;
                    ownerNeighbour(df, o, n);
                    const scalar w = dm.faceOwnerWeight()[k];
                    const scalar rAUf = w * rAUhalo[static_cast<std::size_t>(o)]
                                      + (1.0 - w) * rAUhalo[static_cast<std::size_t>(n)];
                    const scalar coef = rAUf * fg.ortho[f];
                    const scalar dp = p[static_cast<std::size_t>(n)]
                                    - p[static_cast<std::size_t>(o)];
                    phi[k] = phiHbyA[k] - coef * dp;
                }

                cellDivPhi(dm, phi, divPhi);
                scalar contLocal = 0;
                for (label i = 0; i < dm.nOwned(); ++i)
                    contLocal = std::max(contLocal, std::abs(divPhi[static_cast<std::size_t>(i)]));
                contErr = parallel::mpi::reduceMax(contLocal, comm) / maxArea;
                if (contErr < continuityTol) break;
            }

            // ---------------- turbulence, once per step on the closed phi
            if (turbOn)
            {
                haloMoved += ex(U);
                turb.correctStep(dec, rank, comm, mesh, dm, phi, U, bc, fg,
                                 dt, gsSweeps, momentumIters, momentumTol,
                                 haloMoved, ex);
                if (rank == 0 && ((step % reportEvery == 0)
                                  || t >= endTime - 1e-12 * endTime))
                    log::info("mpiPisoSolver turbulence t ", num(t),
                              " yPlusMax ", num(turb.yPlusMax),
                              " uTauMax ", num(turb.uTauMax),
                              " nutMax ", num(turb.nutMax));
            }

            // ---------------- energy, once per step on the closed phi ----------------
            if (energyOn)
            {
                const double te0 = doTiming ? MPI_Wtime() : 0.0;
                scalarTransportSolve(dec, rank, comm, dm, phi, gammaFace,
                                     sourceExt, dt, bc, fg, gsSweeps,
                                     momentumIters, momentumTol, T, haloMoved);
                if (doTiming) tMomentum += MPI_Wtime() - te0;
                haloMoved += ex(T);
                scalar tMin = 1e300, tMax = -1e300;
                for (label i = 0; i < dm.nOwned(); ++i)
                {
                    tMin = std::min(tMin, T[static_cast<std::size_t>(i)]);
                    tMax = std::max(tMax, T[static_cast<std::size_t>(i)]);
                }
                const scalar tLo = parallel::mpi::reduceMin(tMin, comm);
                const scalar tHi = parallel::mpi::reduceMax(tMax, comm);
                if (rank == 0 && ((step % reportEvery == 0) || t >= endTime - 1e-12 * endTime))
                    log::info("mpiPisoSolver energy t ", num(t),
                              " Tmin ", num(tLo), " Tmax ", num(tHi));
            }

            if (rank == 0 && ((step % reportEvery == 0) || t >= endTime - 1e-12 * endTime))
                log::info("mpiPisoSolver step ", step, " t ", num(t),
                          " cont ", num(contErr), " corr ", corrUsed,
                          " mIters ", static_cast<int>(mIters));
        }
        if (doTiming) tWall += MPI_Wtime() - tLoop0;

        const int allFail = parallel::mpi::reduceSumInt(cgFailures, comm);
        const bool converged = contErr < continuityTol && allFail == 0;

        // final halo-consistent state for the dumps
        haloMoved += parallel::mpi::exchange(dec, rank, U, comm);
        haloMoved += parallel::mpi::exchange(dec, rank, p, comm);
        if (turbOn)
        {
            haloMoved += parallel::mpi::exchange(dec, rank, turb.k, comm);
            haloMoved += parallel::mpi::exchange(dec, rank, turb.eps, comm);
            haloMoved += parallel::mpi::exchange(dec, rank, turb.nut, comm);
        }
        cellDivPhi(dm, phi, divPhi);

        // ---- per-rank halo dump + checksum (the SIMPLE twin's format: the
        // checker ties every halo slot to the owner's owned slot bit for bit)
        {
            const std::string base = dumpName.substr(0, dumpName.find_last_of('.'));
            std::ofstream hf(base + "_halo_np" + std::to_string(size)
                             + "_r" + std::to_string(rank) + ".dat");
            hf << std::setprecision(17);
            scalar checksum = 0;
            const std::vector<label>& halo = dm.haloCells();
            for (std::size_t h = 0; h < halo.size(); ++h)
            {
                const std::size_t slot = static_cast<std::size_t>(dm.nOwned()) + h;
                hf << halo[h] << ' ' << p[slot] << ' ' << U[slot].x << ' '
                   << U[slot].y << ' ' << U[slot].z;
                checksum += std::abs(p[slot]) + std::abs(U[slot].x)
                          + std::abs(U[slot].y) + std::abs(U[slot].z);
                if (energyOn)
                {
                    hf << ' ' << T[slot];
                    checksum += std::abs(T[slot]);
                }
                if (turbOn)
                {
                    hf << ' ' << turb.k[slot] << ' ' << turb.eps[slot]
                       << ' ' << turb.nut[slot];
                    checksum += std::abs(turb.k[slot])
                              + std::abs(turb.eps[slot])
                              + std::abs(turb.nut[slot]);
                }
                hf << '\n';
            }
            log::info("mpiPisoSolver halo rank ", rank, " slots ",
                      static_cast<label>(halo.size()), " checksum ", num(checksum));
        }

        // ---- per-rank face-flux dump (global face, owner, neighbour, phi) ----
        {
            const std::string base = dumpName.substr(0, dumpName.find_last_of('.'));
            std::ofstream pf(base + "_phi_np" + std::to_string(size)
                             + "_r" + std::to_string(rank) + ".dat");
            pf << std::setprecision(17);
            for (std::size_t k = 0; k < dm.faces().size(); ++k)
            {
                const DomainFace& df = dm.faces()[k];
                const Vector& fc = dm.faceCentres()[k];
                pf << df.face << ' ' << mesh.owner()[df.face] << ' '
                   << (df.face < mesh.nInternalFaces() ? mesh.neighbour()[df.face] : -1)
                   << ' ' << phi[k] << ' ' << df.sign << ' '
                   << fc.x << ' ' << fc.y << ' ' << fc.z << '\n';
            }
        }

        // ---- gather the fields and report ----
        const Field<scalar> pG = parallel::mpi::gatherScalar(dec, rank, p, comm);
        const Field<Vector> uG = parallel::mpi::gatherVector(dec, rank, U, comm);
        const Field<scalar> tG = energyOn
            ? parallel::mpi::gatherScalar(dec, rank, T, comm) : Field<scalar>{};
        // §5.718: k / epsilon / nut as the flow dump's trailing columns
        Field<scalar> kG, epsG, nutG;
        if (turbOn)
        {
            kG = parallel::mpi::gatherScalar(dec, rank, turb.k, comm);
            epsG = parallel::mpi::gatherScalar(dec, rank, turb.eps, comm);
            nutG = parallel::mpi::gatherScalar(dec, rank, turb.nut, comm);
        }
        scalar divMaxLocal = 0;
        for (label i = 0; i < dm.nOwned(); ++i)
            divMaxLocal = std::max(divMaxLocal, std::abs(divPhi[static_cast<std::size_t>(i)]));
        const scalar divMax = parallel::mpi::reduceMax(divMaxLocal, comm);

        const int amgBuildsAll = parallel::mpi::reduceSumInt(localAmg.setups, comm);
        const int amgReusesAll = parallel::mpi::reduceSumInt(localAmg.reuses, comm);
        const int amgRefreshAll = parallel::mpi::reduceSumInt(localRefreshes, comm);
        if (rank == 0 && pressurePreconditioner == "amg")
            log::info("mpiPisoSolver pressure amg builds ", amgBuildsAll,
                      " reuses ", amgReusesAll, " refreshes ", amgRefreshAll);
        if (rank == 0 && pressurePreconditioner == "gamg")
            log::info("mpiPisoSolver pressure gamg builds ", globalAmg.setups(),
                      " reuses ", globalAmg.reuses(),
                      " broadcasts ", globalAmg.broadcasts(),
                      " levels ", globalAmg.levels(),
                      " coarsestSize ", globalAmg.coarsestSize(),
                      " crossRankAggregates ", globalAmg.crossRankAggregates());
        if (rank == 0)
        {
            log::info("mpiPisoSolver solve ranks ", size, " steps ", step,
                      " converged ", (converged ? 1 : 0), " cgFail ", allFail,
                      " contErr ", num(contErr), " cgIts ", num(cgItsTotal),
                      " haloMoved ", haloMoved, " divPhiMax ", num(divMax));
            if (turbOn)
                log::info("mpiPisoSolver turbulence final yPlusMax ",
                          num(turb.yPlusMax), " uTauMax ", num(turb.uTauMax),
                          " nutMax ", num(turb.nutMax));

            const std::string base = dumpName.substr(0, dumpName.find_last_of('.'));
            std::ofstream out(base + "_np" + std::to_string(size) + ".dat");
            out << std::setprecision(17);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const Vector& x = mesh.cellCentres()[u];
                out << c << ' ' << x.x << ' ' << x.y << ' ' << x.z << ' '
                    << pG[u] << ' ' << uG[u].x << ' ' << uG[u].y << ' ' << uG[u].z;
                if (energyOn) out << ' ' << tG[u];
                if (turbOn) out << ' ' << kG[u] << ' ' << epsG[u] << ' ' << nutG[u];
                out << '\n';
            }
        }

        // ---- 5.713 (K5): per-rank / aggregate phase timing ----
        // The phases are rank-local wall clocks around the solve loop only
        // (dumps and field gathers are outside); `cg` is a subset of `poisson`,
        // and `halo` is the Sendrecv/Allreduce exchange time disjoint from the
        // local compute phases. `wall` is the whole solve loop, so the gap
        // wall - (momentum + poisson + halo) is the residual sync / step overhead.
        if (doTiming)
        {
            const double local[5] = {tMomentum, tPoisson, tCg, tHalo, tWall};
            std::vector<double> all(static_cast<std::size_t>(size) * 5, 0.0);
            MPI_Gather(local, 5, MPI_DOUBLE, all.data(), 5, MPI_DOUBLE, 0, comm);
            if (rank == 0)
            {
                double sum[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                double mx[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                for (int r = 0; r < size; ++r)
                    for (int q = 0; q < 5; ++q)
                    {
                        const double v = all[static_cast<std::size_t>(r) * 5 + q];
                        sum[q] += v;
                        mx[q] = std::max(mx[q], v);
                    }
                std::ofstream tf(timingFile);
                tf << "rank\tsteps\tmomentum_s\tpoisson_s\tcg_s\thalo_s\twall_s\n";
                tf << std::setprecision(17);
                for (int r = 0; r < size; ++r)
                    tf << r << '\t' << step << '\t'
                       << all[static_cast<std::size_t>(r) * 5 + 0] << '\t'
                       << all[static_cast<std::size_t>(r) * 5 + 1] << '\t'
                       << all[static_cast<std::size_t>(r) * 5 + 2] << '\t'
                       << all[static_cast<std::size_t>(r) * 5 + 3] << '\t'
                       << all[static_cast<std::size_t>(r) * 5 + 4] << '\n';
                tf << "SUM\t" << step << '\t' << sum[0] << '\t' << sum[1] << '\t'
                   << sum[2] << '\t' << sum[3] << '\t' << sum[4] << '\n';
                tf << "MAX\t" << step << '\t' << mx[0] << '\t' << mx[1] << '\t'
                   << mx[2] << '\t' << mx[3] << '\t' << mx[4] << '\n';
                log::info("mpiPisoSolver timing ranks ", size, " steps ", step,
                          " momentum ", num(sum[0]), " poisson ", num(sum[1]),
                          " cg ", num(sum[2]), " halo ", num(sum[3]),
                          " wall ", num(sum[4]), " wallMax ", num(mx[4]));
            }
        }

        if (!converged)
        {
            if (rank == 0) log::error("mpiPisoSolver: the distributed PISO did not converge");
            exitCode = 1;
        }
    }
    catch (const std::exception& e)
    {
        log::error("mpiPisoSolver (rank ", rank, "): ", e.what());
        exitCode = 1;
    }

    int anyBad = 0;
    MPI_Allreduce(&exitCode, &anyBad, 1, MPI_INT, MPI_MAX, comm);
    MPI_Finalize();
    return anyBad ? 1 : 0;
}
