// chflow-3d-mpi-amr (5.672, P2 / P1-16): distributed AMR decision, work-weighted
// load migration / rebalance, and partitioned aggregation of the refined mesh.
//
// One MPI rank per coordinate-median domain of the coarse block mesh.
//   1. every rank marks only its OWNED cells against the refine box and
//      weights each owned cell by the number of children the conforming
//      operator would create for it: w = sum over the cell's faces of the face
//      corner count for a marked cell (a hexahedron -> 6*4 = 24 tetrahedra),
//      w = 1 for an unmarked cell;
//   2. the weights are Allgatherv'ed so every rank holds the full global list
//      and runs the SAME deterministic longest-processing-time greedy
//      assignment (heaviest cell first -> currently lightest rank, ties to the
//      lowest rank); every rank therefore agrees on the new owner of every
//      cell without further negotiation;
//   3. cells whose new owner differs from the current owner are genuinely
//      migrated with MPI_Alltoallv (global cell ids), so each rank ends with
//      ownedAfter = ownedBefore - movedOut + movedIn and
//      weightAfter = weightBefore - weightOut + weightIn;
//   4. the conforming refinement operator (PolyhedralAmr::refine) is executed
//      once on rank 0 on the assembled selection; the refined mesh is then
//      re-partitioned (Decomposition of the refined polyMesh) and each rank
//      receives its partition's cell volumes and counts with MPI_Send/Recv,
//      aggregates them rank-locally, and a final Allreduce checks that the
//      distributed volume equals the serial refined volume.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include <mpi.h>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/PolyhedralAmr.h"
#include "cf/parallel/DomainDecomposition.h"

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
} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, np = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);
    int rc = 0;
    try
    {
        if (argc < 2) cfFatal("usage: chflow-3d-mpi-amr <case.dict>");
        const Dictionary cd = Dictionary::parseFile(argv[1]);
        if (!cd.has("block")) cfFatal("mpiAmr: case needs block{}");
        if (!cd.has("polyAmr")) cfFatal("mpiAmr: case needs polyAmr{}");
        const polyMesh mesh = BlockMesh::fromDict(cd.getDict("block"));
        const PolyhedralAmrOptions opt = PolyhedralAmr::parse(cd.getDict("polyAmr"));
        if (np > mesh.nCells())
            cfFatal("mpiAmr: " + std::to_string(np) + " ranks for "
                    + std::to_string(mesh.nCells()) + " cells");
        // the refine selection is a box (or all); `all` has no unmarked cell to
        // skew the load, so both are supported
        std::vector<char> sel(static_cast<std::size_t>(mesh.nCells()), 0);
        if (opt.all)
            std::fill(sel.begin(), sel.end(), 1);
        else
            sel = PolyhedralAmr::selectByBox(mesh, opt.boxLo, opt.boxHi);
        label globalMarkedTotal = 0;
        for (char s : sel) globalMarkedTotal += s ? 1 : 0;
        if (globalMarkedTotal == 0)
            cfFatal("mpiAmr: refine box selects no cell");

        // child count the operator would create for a marked cell, read off the
        // mesh topology: one tetrahedron per face-fan edge = face corner count
        std::vector<double> childCost(static_cast<std::size_t>(mesh.nCells()), 1.0);
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            double n = 0;
            for (label f : mesh.cells()[static_cast<std::size_t>(c)])
                n += static_cast<double>(mesh.faces()[static_cast<std::size_t>(f)].size());
            childCost[static_cast<std::size_t>(c)] = std::max(1.0, n);
        }

        const Decomposition dec(mesh, np);
        const std::vector<label>& owned = dec.cells()[static_cast<std::size_t>(rank)];
        // -------------------------------------------------- 1. local marking
        // mark only OWNED cells (a rank never touches another rank's marking)
        std::vector<label> localIds;
        std::vector<double> localW;
        for (label c : owned)
        {
            localIds.push_back(c);
            localW.push_back(sel[static_cast<std::size_t>(c)]
                                 ? childCost[static_cast<std::size_t>(c)]
                                 : 1.0);
        }
        std::vector<int> counts(static_cast<std::size_t>(np)), displs(static_cast<std::size_t>(np));
        for (int d = 0; d < np; ++d)
        {
            counts[static_cast<std::size_t>(d)] = static_cast<int>(dec.nCells(d));
            displs[static_cast<std::size_t>(d)] =
                d == 0 ? 0 : displs[static_cast<std::size_t>(d - 1)] + counts[static_cast<std::size_t>(d - 1)];
        }
        std::vector<double> gatheredW(static_cast<std::size_t>(mesh.nCells()), 0.0);
        MPI_Allgatherv(localW.data(), static_cast<int>(localW.size()), MPI_DOUBLE,
                       gatheredW.data(), counts.data(), displs.data(), MPI_DOUBLE,
                       MPI_COMM_WORLD);
        // the Allgatherv buffer is in decomposition order (domain after domain,
        // each in its own owned-cell order), not in global cell id order: map
        // it back through the (identical on every rank) decomposition
        std::vector<double> allW(static_cast<std::size_t>(mesh.nCells()), 0.0);
        for (int d = 0; d < np; ++d)
        {
            const auto& cs = dec.cells()[static_cast<std::size_t>(d)];
            for (std::size_t k = 0; k < cs.size(); ++k)
                allW[static_cast<std::size_t>(cs[k])] =
                    gatheredW[static_cast<std::size_t>(displs[static_cast<std::size_t>(d)]) + k];
        }

        // ------------------------------------------- 2. deterministic LPT
        std::vector<label> order(static_cast<std::size_t>(mesh.nCells()));
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](label a, label b)
                  {
                      const double wa = allW[static_cast<std::size_t>(a)];
                      const double wb = allW[static_cast<std::size_t>(b)];
                      if (wa != wb) return wa > wb;
                      return a < b;
                  });
        std::vector<double> loadBefore(static_cast<std::size_t>(np), 0.0);
        for (int d = 0; d < np; ++d)
            for (label c : dec.cells()[static_cast<std::size_t>(d)])
                loadBefore[static_cast<std::size_t>(d)] += allW[static_cast<std::size_t>(c)];
        // uniform weights (e.g. `polyAmr { all true; }`): the greedy would only
        // relabel owners without improving balance, so keep the current
        // decomposition and migrate nothing
        bool uniformW = true;
        for (double w : allW)
            if (w != allW[0]) { uniformW = false; break; }
        std::vector<double> load(static_cast<std::size_t>(np), 0.0);
        std::vector<label> newOwner(static_cast<std::size_t>(mesh.nCells()), 0);
        if (uniformW)
        {
            for (int d = 0; d < np; ++d)
                for (label c : dec.cells()[static_cast<std::size_t>(d)])
                    newOwner[static_cast<std::size_t>(c)] = d;
        }
        for (label c : order)
        {
            if (uniformW) break;
            int best = 0;
            for (int d = 1; d < np; ++d)
                if (load[static_cast<std::size_t>(d)] < load[static_cast<std::size_t>(best)] - 1e-12)
                    best = d;
            newOwner[static_cast<std::size_t>(c)] = best;
            load[static_cast<std::size_t>(best)] += allW[static_cast<std::size_t>(c)];
        }

        // ------------------------------------------- 3. real migration msgs
        std::vector<int> sendCount(static_cast<std::size_t>(np), 0);
        std::vector<std::vector<int>> sendBuf(static_cast<std::size_t>(np));
        for (label c : owned)
        {
            const int to = static_cast<int>(newOwner[static_cast<std::size_t>(c)]);
            if (to == rank) continue;
            sendBuf[static_cast<std::size_t>(to)].push_back(static_cast<int>(c));
        }
        for (int d = 0; d < np; ++d)
            sendCount[static_cast<std::size_t>(d)] =
                static_cast<int>(sendBuf[static_cast<std::size_t>(d)].size());
        std::vector<int> recvCount(static_cast<std::size_t>(np), 0);
        MPI_Alltoall(sendCount.data(), 1, MPI_INT, recvCount.data(), 1, MPI_INT, MPI_COMM_WORLD);
        std::vector<int> sendFlat, recvFlat;
        std::vector<int> sdispls(static_cast<std::size_t>(np), 0), rdispls(static_cast<std::size_t>(np), 0);
        for (int d = 0; d < np; ++d)
        {
            if (d > 0)
            {
                sdispls[static_cast<std::size_t>(d)] =
                    sdispls[static_cast<std::size_t>(d - 1)] + sendCount[static_cast<std::size_t>(d - 1)];
                rdispls[static_cast<std::size_t>(d)] =
                    rdispls[static_cast<std::size_t>(d - 1)] + recvCount[static_cast<std::size_t>(d - 1)];
            }
            sendFlat.insert(sendFlat.end(), sendBuf[static_cast<std::size_t>(d)].begin(),
                            sendBuf[static_cast<std::size_t>(d)].end());
        }
        recvFlat.resize(static_cast<std::size_t>(rdispls.back() + recvCount.back()));
        MPI_Alltoallv(sendFlat.data(), sendCount.data(), sdispls.data(), MPI_INT,
                      recvFlat.data(), recvCount.data(), rdispls.data(), MPI_INT, MPI_COMM_WORLD);

        // after migration: ownedAfter = kept + received
        std::vector<label> ownedAfter;
        for (label c : owned)
            if (newOwner[static_cast<std::size_t>(c)] == rank) ownedAfter.push_back(c);
        for (int cid : recvFlat)
            ownedAfter.push_back(static_cast<label>(cid));
        long long movedOut = static_cast<long long>(sendFlat.size());
        long long movedIn = static_cast<long long>(recvFlat.size());
        double weightBefore = 0, weightAfter = 0;
        label markedBefore = 0, markedAfter = 0;
        for (label c : owned)
        {
            weightBefore += allW[static_cast<std::size_t>(c)];
            markedBefore += sel[static_cast<std::size_t>(c)] ? 1 : 0;
        }
        for (label c : ownedAfter)
        {
            weightAfter += allW[static_cast<std::size_t>(c)];
            markedAfter += sel[static_cast<std::size_t>(c)] ? 1 : 0;
        }
        log::info("MPI_AMR rank ", rank, ": ownedBefore ", static_cast<long long>(owned.size()),
                  " marked ", static_cast<long long>(markedBefore), " weightBefore ", num(weightBefore),
                  " movedOut ", movedOut, " movedIn ", movedIn, " ownedAfter ",
                  static_cast<long long>(ownedAfter.size()), " markedAfter ",
                  static_cast<long long>(markedAfter), " weightAfter ", num(weightAfter));

        // global load balance before / after (root prints from Allgather)
        std::vector<double> wBeforeAll(static_cast<std::size_t>(np), 0.0),
            wAfterAll(static_cast<std::size_t>(np), 0.0);
        MPI_Allgather(&weightBefore, 1, MPI_DOUBLE, wBeforeAll.data(), 1, MPI_DOUBLE, MPI_COMM_WORLD);
        MPI_Allgather(&weightAfter, 1, MPI_DOUBLE, wAfterAll.data(), 1, MPI_DOUBLE, MPI_COMM_WORLD);
        long long moTotal = 0, miTotal = 0, markedTotal = 0;
        MPI_Allreduce(&movedOut, &moTotal, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&movedIn, &miTotal, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&markedAfter, &markedTotal, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        double totalWeight = 0;
        for (double w : loadBefore) totalWeight += w;
        double totalAfter = 0;
        for (double w : wAfterAll) totalAfter += w;
        const double minB = *std::min_element(loadBefore.begin(), loadBefore.end());
        const double maxB = *std::max_element(loadBefore.begin(), loadBefore.end());
        const double minA = *std::min_element(wAfterAll.begin(), wAfterAll.end());
        const double maxA = *std::max_element(wAfterAll.begin(), wAfterAll.end());
        if (rank == 0)
        {
            log::info("MPI_AMR summary np ", np, " coarseCells ", mesh.nCells(), " selected ",
                      globalMarkedTotal, " totalWeight ", num(totalWeight), " weightAfterAll ",
                      num(totalAfter), " imbalBefore ", num(minB > 0 ? maxB / minB : 0.0),
                      " imbalAfter ", num(minA > 0 ? maxA / minA : 0.0), " movedOut ", moTotal,
                      " movedIn ", miTotal, " markedAfterTotal ", markedTotal, " weightConserved ",
                      std::abs(totalAfter - totalWeight) <= 1e-9 * totalWeight ? 1 : 0);
        }

        // ------------------------------------------- 4. refinement + partition
        double localPartVol = 0.0;
        double serialVol = 0.0;
        label refinedCells = 0;
        if (rank == 0)
        {
            const PolyhedralAmrResult r = PolyhedralAmr::refine(mesh, sel);
            serialVol = r.newVolume;
            log::info("MPI_AMR refined originalCells ", r.originalCells, " selected ", r.selectedCells,
                      " newCells ", r.newCells, " newPoints ", r.newPoints, " newFaces ", r.newFaces,
                      " internalFaces ", r.newInternalFaces, " boundaryFaces ", r.newBoundaryFaces,
                      " volume ", num(r.newVolume), " volumeError ", num(r.volumeError),
                      " boundaryArea ", num(r.newBoundaryArea), " minVolume ", num(r.minVolume));
            if (r.mesh)
            {
                const Decomposition dref(*r.mesh, np);
                refinedCells = dref.nCells();
                const auto& vols = r.mesh->cellVolumes();
                for (int d = 0; d < np; ++d)
                {
                    std::vector<double> part;
                    for (label c : dref.cells()[static_cast<std::size_t>(d)])
                        part.push_back(vols[static_cast<std::size_t>(c)]);
                    if (d == 0)
                    {
                        for (double v : part) localPartVol += v;
                        log::info("MPI_AMR partition rank 0: refinedOwned ", static_cast<long long>(part.size()),
                                  " volume ", num(localPartVol));
                        continue;
                    }
                    const int n = static_cast<int>(part.size());
                    MPI_Send(&n, 1, MPI_INT, d, 42, MPI_COMM_WORLD);
                    if (n > 0) MPI_Send(part.data(), n, MPI_DOUBLE, d, 43, MPI_COMM_WORLD);
                }
            }
        }
        else
        {
            int n = 0;
            MPI_Recv(&n, 1, MPI_INT, 0, 42, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            std::vector<double> part(static_cast<std::size_t>(n), 0.0);
            if (n > 0) MPI_Recv(part.data(), n, MPI_DOUBLE, 0, 43, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            for (double v : part) localPartVol += v;
            log::info("MPI_AMR partition rank ", rank, ": refinedOwned ", n, " volume ", num(localPartVol));
            MPI_Send(&localPartVol, 1, MPI_DOUBLE, 0, 44, MPI_COMM_WORLD);
        }
        if (rank == 0)
        {
            double total = localPartVol;
            for (int d = 1; d < np; ++d)
            {
                double part = 0;
                MPI_Recv(&part, 1, MPI_DOUBLE, d, 44, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                total += part;
            }
            log::info("MPI_AMR distributedAggregate refinedCells ", refinedCells, " sum ", num(total),
                      " serialVolume ", num(serialVol), " partitionError ", num(std::abs(total - serialVol)));
        }
    }
    catch (const std::exception& e)
    {
        log::error("mpiAmr: ", e.what());
        rc = 1;
    }
    MPI_Finalize();
    return rc;
}