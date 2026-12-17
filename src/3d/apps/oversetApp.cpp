// chflow-3d-overset (5.501 S2): hole cutting and fringe donor interpolation
// between a stationary structured background box and a rotating annular
// component. See Overset.h for the cut rule and the trilinear stencil.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/AnnularMesh.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/MeshMotion.h"
#include "cf/fvm/Overset.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

std::string vec(const Vector& v)
{
    return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")";
}

struct Poly
{
    scalar a = 0, bx = 0, by = 0, bz = 0;
    scalar qxx = 0, qyy = 0, qzz = 0, qxy = 0;
    scalar at(const Vector& x) const
    {
        return a + bx * x.x + by * x.y + bz * x.z + qxx * x.x * x.x
               + qyy * x.y * x.y + qzz * x.z * x.z + qxy * x.x * x.y;
    }
};

Poly readPoly(const Dictionary& d)
{
    Poly p;
    if (!d.has("a")) cfFatal("overset field: needs a");
    p.a = d.getScalar("a");
    p.bx = d.getScalarOr("bx", 0.0);
    p.by = d.getScalarOr("by", 0.0);
    p.bz = d.getScalarOr("bz", 0.0);
    p.qxx = d.getScalarOr("qxx", 0.0);
    p.qyy = d.getScalarOr("qyy", 0.0);
    p.qzz = d.getScalarOr("qzz", 0.0);
    p.qxy = d.getScalarOr("qxy", 0.0);
    return p;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-overset <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("overset"))
            cfFatal("oversetApp: needs an overset{} declaration");
        const Dictionary& od = caseDict.getDict("overset");

        Vector centre{0, 0, 0};
        if (od.has("centre"))
        {
            const auto v = od.getScalarList("centre");
            if (v.size() != 2) cfFatal("overset: centre needs two components");
            centre = Vector{v[0], v[1], 0.0};
        }
        const scalar omega = od.getScalarOr("omega", 0.0);
        const scalar dt = od.getScalarOr("dt", 0.0);
        const int steps = static_cast<int>(od.getScalarOr("steps", 0.0));
        const int reportEvery = static_cast<int>(od.getScalarOr("reportEvery", 1.0));
        if (!std::isfinite(omega)) cfFatal("overset: omega must be finite");
        if (!(dt > 0) || !std::isfinite(dt)) cfFatal("overset: dt must be positive");
        if (steps < 0) cfFatal("overset: steps must be non-negative");
        if (reportEvery < 1) cfFatal("overset: reportEvery must be >= 1");

        if (!od.has("background") || !od.has("component"))
            cfFatal("overset: needs background{} and component{}");
        const Dictionary& bgDict = od.getDict("background");
        const Dictionary& compDict = od.getDict("component");
        const auto bgMin = bgDict.getScalarList("min");
        const auto bgMax = bgDict.getScalarList("max");
        const auto bgCells = bgDict.getScalarList("cells");
        if (bgMin.size() != 3 || bgMax.size() != 3 || bgCells.size() != 3)
            cfFatal("overset background: min/max/cells need three values each");
        AnnularSpec compSpec = readAnnularSpec(compDict, "overset component");
        compSpec.centre = centre;

        OversetOptions opt;
        opt.centre = centre;
        opt.holeRadius = od.getScalar("holeRadius");
        opt.z0 = compSpec.z0;
        opt.z1 = compSpec.z1;
        opt.validate();

        BoxGrid grid;
        grid.mn = Vector{bgMin[0], bgMin[1], bgMin[2]};
        grid.mx = Vector{bgMax[0], bgMax[1], bgMax[2]};
        grid.n[0] = static_cast<label>(bgCells[0]);
        grid.n[1] = static_cast<label>(bgCells[1]);
        grid.n[2] = static_cast<label>(bgCells[2]);
        grid.validate();

        polyMesh bg = BlockMesh::create(grid.mn, grid.mx, grid.n[0], grid.n[1], grid.n[2]);
        polyMesh comp = buildAnnularMesh(compSpec);
        if (!od.has("field")) cfFatal("overset: needs a field{} block");
        const Poly poly = readPoly(od.getDict("field"));

        Field<scalar> bgPhi(static_cast<std::size_t>(bg.nCells()), 0.0);
        for (label c = 0; c < bg.nCells(); ++c)
            bgPhi[static_cast<std::size_t>(c)] =
                poly.at(bg.cellCentres()[static_cast<std::size_t>(c)]);
        Field<scalar> compPhi(static_cast<std::size_t>(comp.nCells()), 0.0);
        for (label c = 0; c < comp.nCells(); ++c)
            compPhi[static_cast<std::size_t>(c)] =
                poly.at(comp.cellCentres()[static_cast<std::size_t>(c)]);

        const std::vector<char> blank = oversetBlanked(bg, opt);
        const std::vector<char> fringe = oversetFringe(comp, opt);
        label nBlank = 0, nFringe = 0;
        std::string blankList, fringeList;
        for (label c = 0; c < bg.nCells(); ++c)
        {
            if (!blank[static_cast<std::size_t>(c)]) continue;
            ++nBlank;
            if (!blankList.empty()) blankList += " ";
            blankList += std::to_string(c);
        }
        std::vector<label> fringeCells;
        for (label c = 0; c < comp.nCells(); ++c)
        {
            if (!fringe[static_cast<std::size_t>(c)]) continue;
            ++nFringe;
            fringeCells.push_back(c);
            if (!fringeList.empty()) fringeList += " ";
            fringeList += std::to_string(c);
        }
        log::info("OVERSET mesh: bgCells ", bg.nCells(), " compCells ", comp.nCells(),
                  " blanked ", nBlank, " active ", bg.nCells() - nBlank,
                  " fringe ", nFringe);
        log::info("OVERSET blanked: ", blankList);
        log::info("OVERSET fringeCells: ", fringeList);

        auto interpolateFringe = [&](int step, scalar angle)
        {
            scalar maxErr = 0;
            for (const label c : fringeCells)
            {
                const Vector p = comp.cellCentres()[static_cast<std::size_t>(c)];
                const TrilinearStencil st = trilinearStencil(grid, p);
                const scalar v = trilinearSample(grid, bgPhi, p);
                compPhi[static_cast<std::size_t>(c)] = v;
                const scalar exact = poly.at(p);
                const scalar err = std::abs(v - exact);
                maxErr = std::max(maxErr, err);
                log::info("OVERSET cell ", step, " ", c, ": x ", vec(p),
                          " donor ", st.cell[0], " value ", num(v),
                          " exact ", num(exact));
            }
            log::info("OVERSET step ", step, ": t ", num(step * dt), " angle ",
                      num(angle), " fringe ", nFringe, " maxErr ", num(maxErr));
        };

        interpolateFringe(0, 0.0);
        const Vector axis{0, 0, 1};
        for (int step = 1; step <= steps; ++step)
        {
            rotatePoints(comp, axis, centre, omega * dt);
            if (step % reportEvery == 0 || step == steps)
                interpolateFringe(step, omega * step * dt);
        }
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("oversetApp: ", e.what());
        return 1;
    }
}
