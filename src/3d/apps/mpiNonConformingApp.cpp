// chflow-3d-mpi-nonconforming (5.659 P1-16): two-rank parallel coupling across
// a 1:2 non-conforming interface. Rank 0 owns the coarse side (N x 1 x 1),
// rank 1 owns the refined side (2N x 2 x 1); the interface trace is exchanged
// with MPI_Sendrecv and the conservative flux imbalance drives the trace
// update until both sides agree. No serial copy of the subdomains is used.
#include <algorithm>
#include <cmath>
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
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream o;
    o << std::setprecision(12) << v;
    return o.str();
}

double patchFlux(const polyMesh& m, const volScalarField& T, const std::string& pname,
                 double D, int& count)
{
    double flux = 0;
    count = 0;
    for (const auto& p : m.patches())
        if (p.name == pname)
            for (label f = p.start; f < p.start + p.size; ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const label c = m.owner()[u];
                const Vector sf = m.faceSf()[u];
                const double A = mag(sf);
                const Vector n = A > 0 ? sf / A : Vector{1, 0, 0};
                const double dist = std::max(
                    dot(m.faceCentres()[u] - m.cellCentres()[static_cast<std::size_t>(c)], n), 1e-12);
                flux += -D * A * (T.faceValue(f) - T.internalField()[static_cast<std::size_t>(c)]) / dist;
                ++count;
            }
    return flux;
}
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    int rc = 0;
    try
    {
        if (argc < 2) cfFatal("usage: chflow-3d-mpi-nonconforming <case.dict>");
        if (size != 2) cfFatal("mpiNonConforming: exactly 2 ranks required (got " + std::to_string(size) + ")");
        const Dictionary cd = Dictionary::parseFile(argv[1]);
        if (!cd.has("nonConforming")) cfFatal("mpiNonConforming: needs nonConforming{}");
        const Dictionary& d = cd.getDict("nonConforming");
        for (const auto& k : d.keys())
            if (k != "coarseCount" && k != "diffusivity" && k != "leftValue"
                && k != "rightValue" && k != "tol" && k != "maxIter" && k != "relax")
                cfFatal("mpiNonConforming: unknown key '" + k + "'");
        const double nc = d.getScalar("coarseCount");
        if (!std::isfinite(nc) || std::floor(nc) != nc || nc < 1 || nc > 1000)
            cfFatal("mpiNonConforming: coarseCount must be a positive integer");
        const int N = static_cast<int>(nc);
        const double D = d.getScalarOr("diffusivity", 1.0);
        const double leftValue = d.getScalarOr("leftValue", 1.0);
        const double rightValue = d.getScalarOr("rightValue", 0.0);
        const double tol = d.getScalarOr("tol", 1e-10);
        const int maxIter = static_cast<int>(d.getScalarOr("maxIter", 500));
        const double relax = d.getScalarOr("relax", 1.0);
        if (!(D > 0) || !(tol > 0) || maxIter < 1 || !(relax > 0 && relax <= 1))
            cfFatal("mpiNonConforming: invalid diffusivity/tol/maxIter/relax");

        BlockSides sides;
        sides.xmin = rank == 0 ? std::make_pair(std::string("left"), std::string("wall"))
                               : std::make_pair(std::string("iface"), std::string("wall"));
        sides.xmax = rank == 0 ? std::make_pair(std::string("iface"), std::string("wall"))
                               : std::make_pair(std::string("right"), std::string("wall"));
        sides.ymin = {"ymin", "symmetry"}; sides.ymax = {"ymax", "symmetry"};
        sides.zmin = {"zmin", "symmetry"}; sides.zmax = {"zmax", "symmetry"};
        const polyMesh mesh = rank == 0
            ? BlockMesh::create(Vector{0, 0, 0}, Vector{1, 1, 1}, N, 1, 1, sides)
            : BlockMesh::create(Vector{1, 0, 0}, Vector{2, 1, 1}, 2 * N, 2, 1, sides);
        volScalarField T(mesh, "T", rank == 0 ? leftValue : rightValue);
        const std::string ownEnd = rank == 0 ? "left" : "right";
        const double ownValue = rank == 0 ? leftValue : rightValue;
        for (const auto& p : mesh.patches())
        {
            if (p.name == "iface") continue;
            T.setPatchValue(mesh.patchIdByName(p.name),
                            p.name == ownEnd ? "fixedValue" : "zeroGradient",
                            p.name == ownEnd ? ownValue : 0.0);
        }
        // Linear initial guess filling the domain.
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const Vector cc = mesh.cellCentres()[static_cast<std::size_t>(c)];
            T.internalField()[static_cast<std::size_t>(c)] = leftValue + (rightValue - leftValue) * 0.5 * cc.x;
        }
        Schemes sc;
        sc.laplacian = "corrected";
        fvMatrix::Controls ctl;
        ctl.tol = 1e-13;
        ctl.maxIter = 5000;
        ctl.nonOrth = 2;
        const label ip = mesh.patchIdByName("iface");
        double tb = 0.5 * (leftValue + rightValue);
        const double areaOwn = rank == 0 ? 1.0 : 1.0;
        const double dxL = 1.0 / static_cast<double>(N);
        const double dxR = 1.0 / static_cast<double>(2 * N);
        const double G = D * areaOwn * (1.0 / dxL + 1.0 / dxR);
        int it = 0;
        double residual = 1e300, fluxL = 0, fluxR = 0;
        int lastCount = 0;
        for (it = 1; it <= maxIter; ++it)
        {
            T.setPatchValue(ip, "fixedValue", tb);
            fvMatrix eq(mesh, viewOf(T), "TEqn");
            eq.schemes() = sc;
            fvm::laplacian(eq, D, sc.laplacian, -1);
            const SolverReport sr = eq.solve(ctl);
            if (!sr.converged) cfFatal("mpiNonConforming: local diffusion did not converge");
            T.internalField() = eq.solution()[0];
            int ncIface = 0;
            const double ownFlux = patchFlux(mesh, T, "iface", D, ncIface);
            double localMean = 0;
            for (label f = mesh.patches()[static_cast<std::size_t>(ip)].start;
                 f < mesh.patches()[static_cast<std::size_t>(ip)].start + mesh.patches()[static_cast<std::size_t>(ip)].size; ++f)
                localMean += mag(mesh.faceSf()[static_cast<std::size_t>(f)]) * T.faceValue(f);
            double totalArea = 0;
            for (label f = mesh.patches()[static_cast<std::size_t>(ip)].start;
                 f < mesh.patches()[static_cast<std::size_t>(ip)].start + mesh.patches()[static_cast<std::size_t>(ip)].size; ++f)
                totalArea += mag(mesh.faceSf()[static_cast<std::size_t>(f)]);
            const double traceMean = totalArea > 0 ? localMean / totalArea : 0;
            double otherFlux = 0, otherTrace = 0;
            MPI_Sendrecv(&ownFlux, 1, MPI_DOUBLE, 1 - rank, 11,
                         &otherFlux, 1, MPI_DOUBLE, 1 - rank, 11, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&traceMean, 1, MPI_DOUBLE, 1 - rank, 12,
                         &otherTrace, 1, MPI_DOUBLE, 1 - rank, 12, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            fluxL = rank == 0 ? ownFlux : otherFlux;
            fluxR = rank == 0 ? otherFlux : ownFlux;
            const double imbalance = fluxL + fluxR;
            const double scale = std::max({std::abs(fluxL), std::abs(fluxR), 1e-30});
            residual = std::abs(imbalance) / scale;
            const double jump = std::abs(traceMean - otherTrace);
            lastCount = ncIface;
            if (rank == 0 && (it == 1 || it % 50 == 0 || residual <= tol || it == maxIter))
                log::info("MPI_NONCONF iter=", it, " fluxL=", num(fluxL), " fluxR=", num(fluxR),
                          " residual=", num(residual), " jump=", num(jump));
            if (residual <= tol) break;
            tb -= relax * imbalance / std::max(G, 1e-30);
        }
        double localSum = 0, localVol = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            localSum += T.internalField()[static_cast<std::size_t>(c)] * mesh.cellVolumes()[static_cast<std::size_t>(c)];
            localVol += mesh.cellVolumes()[static_cast<std::size_t>(c)];
        }
        double otherSum = 0, otherVol = 0;
        MPI_Sendrecv(&localSum, 1, MPI_DOUBLE, 1 - rank, 13, &otherSum, 1, MPI_DOUBLE, 1 - rank, 13, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Sendrecv(&localVol, 1, MPI_DOUBLE, 1 - rank, 14, &otherVol, 1, MPI_DOUBLE, 1 - rank, 14, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        if (rank == 0)
        {
            log::info("MPI_NONCONF ranks=", size, " coarseN=", N, " fineN=", 2 * N,
                      " iterations=", std::min(it, maxIter), " fluxL=", num(fluxL),
                      " fluxR=", num(fluxR), " fluxSum=", num(fluxL + fluxR),
                      " residual=", num(residual), " interfaceFacesCoarse=", lastCount,
                      " converged=", (residual <= tol ? 1 : 0));
            log::info("MPI_NONCONF fields coarse=", localSum, " fine=", otherSum,
                      " totalVolume=", localVol + otherVol);
        }
        rc = (residual <= tol) ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        if (rank == 0) std::cerr << "mpiNonConforming fatal: " << e.what() << "\n";
        rc = 1;
    }
    MPI_Finalize();
    return rc;
}
