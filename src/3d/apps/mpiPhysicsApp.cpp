// chflow-3d-mpi-physics (5.659 P1-15): distributed multi-physics scalar sweep.
// One domain per MPI rank over a decomposed polyhedral mesh. Four transport
// systems share the same halo exchange and finite-volume operator:
//   * multiphase volume fraction alpha,
//   * energy/temperature T,
//   * k-epsilon turbulence intensity and dissipation,
//   * compressible pressure p with ideal-gas density rho = p/(R T).
// Convective mass flux uses the distributed density at every face; the
// velocity is an analytic divergence-free streamfunction field. The discrete
// halo values are exchanged through MPI_Sendrecv by mpiTransport.h, and every
// global statistic is an MPI collective. A one-rank run is the reference for
// the multi-rank checker.
#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <mpi.h>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/parallel/DomainDecomposition.h"

#include "mpiTransport.h"

using namespace cf;
using namespace cf::parallel;

namespace
{
std::string num(double v)
{
    std::ostringstream o;
    o << std::setprecision(12) << v;
    return o.str();
}

struct Velocity
{
    static Vector at(const Vector& p)
    {
        const double pi = 3.14159265358979323846;
        const double sx = std::sin(pi * p.x), cx = std::cos(pi * p.x);
        const double sy = std::sin(pi * p.y), cy = std::cos(pi * p.y);
        return {pi * sx * sx * 2.0 * sy * cy,
                -pi * 2.0 * sx * cx * sy * sy,
                0.0};
    }
};

struct PhysicsConfig
{
    double gammaAlpha = 0.01, gammaT = 0.02, gammaK = 0.01, gammaEps = 0.01, gammaP = 0.02;
    double alphaLeft = 0.3, tLeft = 320.0, kLeft = 0.5, epsLeft = 0.2, pLeft = 1.0;
    double sourceT = 20.0, prodK = 0.15;
    double R = 287.0;
    double relax = 0.6;
    int sweeps = 80;
    int outer = 4;
    double tol = 1e-9;
    std::string dirichletPatch = "xmin";
};

PhysicsConfig parsePhysics(const Dictionary& cd)
{
    PhysicsConfig c;
    if (!cd.has("physics")) return c;
    const Dictionary& d = cd.getDict("physics");
    for (const auto& k : d.keys())
        if (k != "gammaAlpha" && k != "gammaT" && k != "gammaK" && k != "gammaEps"
            && k != "gammaP" && k != "alphaLeft" && k != "tLeft" && k != "kLeft"
            && k != "epsLeft" && k != "pLeft" && k != "sourceT" && k != "prodK"
            && k != "R" && k != "relax" && k != "sweeps" && k != "outer"
            && k != "tol" && k != "dirichletPatch")
            cfFatal("mpiPhysics: unknown physics key '" + k + "'");
    c.gammaAlpha = d.getScalarOr("gammaAlpha", c.gammaAlpha);
    c.gammaT = d.getScalarOr("gammaT", c.gammaT);
    c.gammaK = d.getScalarOr("gammaK", c.gammaK);
    c.gammaEps = d.getScalarOr("gammaEps", c.gammaEps);
    c.gammaP = d.getScalarOr("gammaP", c.gammaP);
    c.alphaLeft = d.getScalarOr("alphaLeft", c.alphaLeft);
    c.tLeft = d.getScalarOr("tLeft", c.tLeft);
    c.kLeft = d.getScalarOr("kLeft", c.kLeft);
    c.epsLeft = d.getScalarOr("epsLeft", c.epsLeft);
    c.pLeft = d.getScalarOr("pLeft", c.pLeft);
    c.sourceT = d.getScalarOr("sourceT", c.sourceT);
    c.prodK = d.getScalarOr("prodK", c.prodK);
    c.R = d.getScalarOr("R", c.R);
    c.relax = d.getScalarOr("relax", c.relax);
    c.sweeps = static_cast<int>(d.getScalarOr("sweeps", c.sweeps));
    c.outer = static_cast<int>(d.getScalarOr("outer", c.outer));
    c.tol = d.getScalarOr("tol", c.tol);
    c.dirichletPatch = d.getWordOr("dirichletPatch", c.dirichletPatch);
    if (!(c.gammaAlpha > 0) || !(c.gammaT > 0) || !(c.gammaK > 0)
        || !(c.gammaEps > 0) || !(c.gammaP > 0) || !(c.R > 0)
        || !(c.relax > 0 && c.relax <= 1) || c.sweeps < 1 || c.outer < 1 || !(c.tol > 0))
        cfFatal("mpiPhysics: invalid positive transport/time/relaxation parameters");
    return c;
}

struct DomainData
{
    const Decomposition& dec;
    const DomainMesh& dm;
    std::vector<std::vector<label>> cellFaces;
    std::vector<label> facePatch;
    std::vector<label> faceDirichlet; // 1 when the global face lies on dirichletPatch
};

void solveField(const DomainData& dd, label rank, MPI_Comm comm,
                Field<scalar>& phi, Field<scalar>& rho, double gamma,
                double bcValue, double relax, int sweeps, double tol,
                const std::function<double(label)>& source,
                const std::function<double(label)>& sink,
                double& residualOut, int& sweepsOut)
{
    const DomainMesh& dm = dd.dm;
    const label nOwn = dm.nOwned();
    Field<scalar> next(static_cast<std::size_t>(dm.nLocal()), 0.0);
    residualOut = 1e300;
    sweepsOut = 0;
    for (int sw = 0; sw < sweeps; ++sw)
    {
        parallel::mpi::exchange(dd.dec, rank, phi, comm);
        residualOut = 0;
        double lhs2 = 0;
        for (label i = 0; i < nOwn; ++i)
        {
            const double cV = dm.cellVolumes()[static_cast<std::size_t>(i)];
            double aP = 0, rhs = source(i) * cV;
            aP += sink(i) * cV;
            const Vector& cc = dm.cellCentres()[static_cast<std::size_t>(i)];
            for (label fi : dd.cellFaces[static_cast<std::size_t>(i)])
            {
                const parallel::DomainFace& df = dm.faces()[static_cast<std::size_t>(fi)];
                const std::size_t fsu = static_cast<std::size_t>(fi);
                const Vector sf = dm.faceSf()[fsu];
                const Vector fc = dm.faceCentres()[fsu];
                const double A = mag(sf);
                const Vector n = A > 0 ? sf / A : Vector{1, 0, 0};
                const Vector Uf = Velocity::at(fc);
                const double uDotSf = dot(Uf, sf);
                const double rhoF = df.peer >= 0
                    ? 0.5 * (rho[static_cast<std::size_t>(df.cell)] + rho[static_cast<std::size_t>(df.peer)])
                    : rho[static_cast<std::size_t>(df.cell)];
                const double Fout = df.sign * rhoF * uDotSf;
                if (df.peer >= 0)
                {
                    const double d = std::max(df.sign * dot(fc - cc, n), 1e-12);
                    const double D = gamma * A / d;
                    aP += std::max(Fout, 0.0) + D;
                    const double aN = std::min(Fout, 0.0) - D;
                    rhs -= aN * phi[static_cast<std::size_t>(df.peer)];
                }
                else
                {
                    const bool dirichlet = dd.faceDirichlet[fsu] != 0;
                    if (dirichlet)
                    {
                        const double d = std::max(df.sign * dot(fc - cc, n), 1e-12);
                        const double D = gamma * A / d;
                        aP += std::max(Fout, 0.0) + D;
                        rhs += D * bcValue - std::min(Fout, 0.0) * bcValue;
                    }
                    else
                    {
                        // Zero normal flux at the closed walls; keep the
                        // diagonal non-negative if a tiny normal component
                        // appears at a face centre.
                        aP += std::max(Fout, 0.0);
                    }
                }
            }
            if (!(aP > 0) || !std::isfinite(aP) || !std::isfinite(rhs))
                aP = 1e-30, rhs = 0;
            const double val = rhs / aP;
            next[static_cast<std::size_t>(i)] = val;
            const double diff = val - phi[static_cast<std::size_t>(i)];
            residualOut += diff * diff;
            const double scale = std::max(std::abs(val), 1.0);
            lhs2 += scale * scale;
        }
        residualOut = std::sqrt(residualOut / std::max((double)nOwn, 1.0));
        for (label i = 0; i < nOwn; ++i)
            phi[static_cast<std::size_t>(i)] =
                (1.0 - relax) * phi[static_cast<std::size_t>(i)]
                + relax * next[static_cast<std::size_t>(i)];
        sweepsOut = sw + 1;
        (void)tol;
    }
    parallel::mpi::exchange(dd.dec, rank, phi, comm);
}

} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    int rc = 0;
    try
    {
        if (argc < 2) cfFatal("usage: chflow-3d-mpi-physics <case.dict>");
        const Dictionary cd = Dictionary::parseFile(argv[1]);
        if (!cd.has("block")) cfFatal("mpiPhysics: case needs block{}");
        const PhysicsConfig cfg = parsePhysics(cd);
        const polyMesh mesh = BlockMesh::fromDict(cd.getDict("block"));
        const label dirPatch = mesh.patchIdByName(cfg.dirichletPatch);
        if (dirPatch < 0) cfFatal("mpiPhysics: unknown dirichletPatch '" + cfg.dirichletPatch + "'");
        const Decomposition dec(mesh, size);
        if (rank >= size) cfFatal("mpiPhysics: rank outside decomposition");
        const DomainMesh dm(dec, rank);
        const label nOwn = dm.nOwned();
        const label nLoc = dm.nLocal();
        DomainData dd{dec, dm, {}, {}, {}};
        dd.cellFaces.resize(static_cast<std::size_t>(nOwn));
        for (label fi = 0; fi < dm.nFaces(); ++fi)
        {
            const parallel::DomainFace& df = dm.faces()[static_cast<std::size_t>(fi)];
            if (df.cell < 0 || df.cell >= nOwn)
                cfFatal("mpiPhysics: domain face side does not belong to an owned cell");
            dd.cellFaces[static_cast<std::size_t>(df.cell)].push_back(fi);
        }
        dd.facePatch.resize(static_cast<std::size_t>(dm.nFaces()), -1);
        dd.faceDirichlet.resize(static_cast<std::size_t>(dm.nFaces()), 0);
        for (label fi = 0; fi < dm.nFaces(); ++fi)
        {
            const label gf = dm.faces()[static_cast<std::size_t>(fi)].face;
            const label pid = mesh.facePatchMap()[static_cast<std::size_t>(gf)];
            dd.facePatch[static_cast<std::size_t>(fi)] = pid;
            dd.faceDirichlet[static_cast<std::size_t>(fi)] = pid == dirPatch ? 1 : 0;
        }
        Field<scalar> alpha(static_cast<std::size_t>(nLoc), 0.0);
        Field<scalar> T(static_cast<std::size_t>(nLoc), 0.0);
        Field<scalar> k(static_cast<std::size_t>(nLoc), 0.0);
        Field<scalar> eps(static_cast<std::size_t>(nLoc), 0.0);
        Field<scalar> p(static_cast<std::size_t>(nLoc), 0.0);
        Field<scalar> rho(static_cast<std::size_t>(nLoc), 0.0);
        for (label i = 0; i < nOwn; ++i)
        {
            const Vector& c = dm.cellCentres()[static_cast<std::size_t>(i)];
            const double f = std::clamp(c.x, 0.0, 1.0);
            alpha[static_cast<std::size_t>(i)] = cfg.alphaLeft * (1.0 - f) + 0.05;
            T[static_cast<std::size_t>(i)] = cfg.tLeft * (0.8 + 0.2 * f);
            k[static_cast<std::size_t>(i)] = cfg.kLeft;
            eps[static_cast<std::size_t>(i)] = cfg.epsLeft;
            p[static_cast<std::size_t>(i)] = cfg.pLeft * (1.0 - 0.1 * f);
            rho[static_cast<std::size_t>(i)] = p[static_cast<std::size_t>(i)] / (cfg.R * T[static_cast<std::size_t>(i)]);
        }
        parallel::mpi::exchange(dec, rank, alpha, MPI_COMM_WORLD);
        parallel::mpi::exchange(dec, rank, T, MPI_COMM_WORLD);
        parallel::mpi::exchange(dec, rank, k, MPI_COMM_WORLD);
        parallel::mpi::exchange(dec, rank, eps, MPI_COMM_WORLD);
        parallel::mpi::exchange(dec, rank, p, MPI_COMM_WORLD);
        parallel::mpi::exchange(dec, rank, rho, MPI_COMM_WORLD);

        double resT = 0, resAlpha = 0, resK = 0, resEps = 0, resP = 0;
        int swT = 0, swAlpha = 0, swK = 0, swEps = 0, swP = 0;
        auto zeroSrc = [](label) { return 0.0; };
        for (int out = 0; out < cfg.outer; ++out)
        {
            solveField(dd, rank, MPI_COMM_WORLD, T, rho, cfg.gammaT, cfg.tLeft,
                       cfg.relax, cfg.sweeps, cfg.tol,
                       [&](label) { return cfg.sourceT; }, zeroSrc, resT, swT);
            for (label i = 0; i < nOwn; ++i)
            {
                const double Ti = std::max(T[static_cast<std::size_t>(i)], 1e-6);
                rho[static_cast<std::size_t>(i)] = p[static_cast<std::size_t>(i)] / (cfg.R * Ti);
            }
            parallel::mpi::exchange(dec, rank, rho, MPI_COMM_WORLD);

            solveField(dd, rank, MPI_COMM_WORLD, alpha, rho, cfg.gammaAlpha, cfg.alphaLeft,
                       cfg.relax, cfg.sweeps, cfg.tol, zeroSrc, zeroSrc, resAlpha, swAlpha);
            solveField(dd, rank, MPI_COMM_WORLD, p, rho, cfg.gammaP, cfg.pLeft,
                       cfg.relax, cfg.sweeps, cfg.tol, zeroSrc, zeroSrc, resP, swP);
            for (label i = 0; i < nOwn; ++i)
            {
                const double Ti = std::max(T[static_cast<std::size_t>(i)], 1e-6);
                rho[static_cast<std::size_t>(i)] = p[static_cast<std::size_t>(i)] / (cfg.R * Ti);
            }
            parallel::mpi::exchange(dec, rank, rho, MPI_COMM_WORLD);

            solveField(dd, rank, MPI_COMM_WORLD, k, rho, cfg.gammaK, cfg.kLeft,
                       cfg.relax, cfg.sweeps, cfg.tol,
                       [&](label i) { return rho[static_cast<std::size_t>(i)] * cfg.prodK; },
                       [&](label i) {
                           const double ki = std::max(k[static_cast<std::size_t>(i)], 1e-4);
                           return rho[static_cast<std::size_t>(i)] * eps[static_cast<std::size_t>(i)] / ki;
                       },
                       resK, swK);
            solveField(dd, rank, MPI_COMM_WORLD, eps, rho, cfg.gammaEps, cfg.epsLeft,
                       cfg.relax, cfg.sweeps, cfg.tol,
                       [&](label i) {
                           const double ki = std::max(k[static_cast<std::size_t>(i)], 1e-4);
                           return rho[static_cast<std::size_t>(i)] * 1.44 * cfg.prodK * eps[static_cast<std::size_t>(i)] / ki;
                       },
                       [&](label i) {
                           const double ki = std::max(k[static_cast<std::size_t>(i)], 1e-4);
                           return rho[static_cast<std::size_t>(i)] * 1.92 * eps[static_cast<std::size_t>(i)] / ki;
                       },
                       resEps, swEps);
            for (label i = 0; i < nOwn; ++i)
            {
                k[static_cast<std::size_t>(i)] = std::max(k[static_cast<std::size_t>(i)], 1e-8);
                eps[static_cast<std::size_t>(i)] = std::max(eps[static_cast<std::size_t>(i)], 1e-8);
            }
            parallel::mpi::exchange(dec, rank, k, MPI_COMM_WORLD);
            parallel::mpi::exchange(dec, rank, eps, MPI_COMM_WORLD);
        }

        // Global diagnostics (collectives over every rank's owned cells).
        double aSum = 0, tIntegral = 0, kIntegral = 0, epsIntegral = 0, pIntegral = 0, rhoIntegral = 0, vol = 0;
        double aMin = 1e300, aMax = -1e300, tMin = 1e300, tMax = -1e300, epsMin = 1e300, rhoMin = 1e300, rhoMax = -1e300;
        for (label i = 0; i < nOwn; ++i)
        {
            const double V = dm.cellVolumes()[static_cast<std::size_t>(i)];
            const double a = alpha[static_cast<std::size_t>(i)];
            const double t = T[static_cast<std::size_t>(i)];
            const double kv = k[static_cast<std::size_t>(i)];
            const double ev = eps[static_cast<std::size_t>(i)];
            const double pv = p[static_cast<std::size_t>(i)];
            const double rv = rho[static_cast<std::size_t>(i)];
            aSum += a * V; tIntegral += t * V; kIntegral += kv * V; epsIntegral += ev * V;
            pIntegral += pv * V; rhoIntegral += rv * V; vol += V;
            aMin = std::min(aMin, a); aMax = std::max(aMax, a);
            tMin = std::min(tMin, t); tMax = std::max(tMax, t);
            epsMin = std::min(epsMin, ev);
            rhoMin = std::min(rhoMin, rv); rhoMax = std::max(rhoMax, rv);
        }
        const double gVol = parallel::mpi::reduceSum(vol, MPI_COMM_WORLD);
        const double gASum = parallel::mpi::reduceSum(aSum, MPI_COMM_WORLD);
        const double gTInt = parallel::mpi::reduceSum(tIntegral, MPI_COMM_WORLD);
        const double gKInt = parallel::mpi::reduceSum(kIntegral, MPI_COMM_WORLD);
        const double gEInt = parallel::mpi::reduceSum(epsIntegral, MPI_COMM_WORLD);
        const double gPInt = parallel::mpi::reduceSum(pIntegral, MPI_COMM_WORLD);
        const double gRInt = parallel::mpi::reduceSum(rhoIntegral, MPI_COMM_WORLD);
        const double gAMin = parallel::mpi::reduceMin(aMin, MPI_COMM_WORLD);
        const double gAMax = parallel::mpi::reduceMax(aMax, MPI_COMM_WORLD);
        const double gTMin = parallel::mpi::reduceMin(tMin, MPI_COMM_WORLD);
        const double gTMax = parallel::mpi::reduceMax(tMax, MPI_COMM_WORLD);
        const double gEMin = parallel::mpi::reduceMin(epsMin, MPI_COMM_WORLD);
        const double gRMin = parallel::mpi::reduceMin(rhoMin, MPI_COMM_WORLD);
        const double gRMax = parallel::mpi::reduceMax(rhoMax, MPI_COMM_WORLD);
        const double maxRes = parallel::mpi::reduceMax(std::max({resT, resAlpha, resP, resK, resEps}), MPI_COMM_WORLD);
        if (rank == 0)
        {
            log::info("MPI_PHYSICS ranks=", size, " cells=", mesh.nCells(),
                      " domains=", dec.nDomains(), " coupledFaces=", dec.nCoupledFaces(),
                      " outer=", cfg.outer,
                      " alphaSum=", num(gASum), " alphaMin=", num(gAMin), " alphaMax=", num(gAMax),
                      " tMean=", num(gTInt / gVol), " tMin=", num(gTMin), " tMax=", num(gTMax),
                      " kMean=", num(gKInt / gVol),
                      " epsMean=", num(gEInt / gVol), " epsMin=", num(gEMin),
                      " pMean=", num(gPInt / gVol),
                      " rhoMean=", num(gRInt / gVol), " rhoMin=", num(gRMin), " rhoMax=", num(gRMax),
                      " resT=", num(resT), " resAlpha=", num(resAlpha),
                      " resK=", num(resK), " resEps=", num(resEps), " resP=", num(resP),
                      " maxResidual=", num(maxRes),
                      " fields=5 sweepsT=", swT, " sweepsAlpha=", swAlpha);
        }
        rc = 0;
    }
    catch (const std::exception& e)
    {
        if (rank == 0) std::cerr << "mpiPhysics fatal: " << e.what() << "\n";
        rc = 1;
    }
    MPI_Finalize();
    return rc;
}
