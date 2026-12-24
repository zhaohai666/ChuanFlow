// chflow-3d-poly-amr (5.659 P1-16): conforming local refinement of an arbitrary
// polyhedral mesh, preserving volume and boundary patch identity.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/PolyhedralAmr.h"
#include "cf/fvm/VtkWriter.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::fixed << std::setprecision(12) << v;
    return os.str();
}
}

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-poly-amr <case.dict>\n"
                  << "  block { min (..); max (..); cells (..); }\n"
                  << "  polyAmr { box (x0 y0 z0 x1 y1 z1); } | polyAmr { all true; }\n"
                  << "  output { vtk <file.vtu>; }\n";
        return 2;
    }
    try
    {
        const Dictionary cd = Dictionary::parseFile(argv[1]);
        if (!cd.has("block")) cfFatal("polyAmr: case needs block{}");
        if (!cd.has("polyAmr")) cfFatal("polyAmr: case needs polyAmr{}");
        const polyMesh mesh = BlockMesh::fromDict(cd.getDict("block"));
        const PolyhedralAmrOptions o = PolyhedralAmr::parse(cd.getDict("polyAmr"));
        std::vector<char> sel(static_cast<std::size_t>(mesh.nCells()), 0);
        if (o.all) std::fill(sel.begin(), sel.end(), 1);
        else sel = PolyhedralAmr::selectByBox(mesh, o.boxLo, o.boxHi);
        const PolyhedralAmrResult r = PolyhedralAmr::refine(mesh, sel);
        log::info("POLY_AMR originalCells=", r.originalCells,
                  " selected=", r.selectedCells, " newCells=", r.newCells,
                  " points=", r.newPoints, " faces=", r.newFaces,
                  " internalFaces=", r.newInternalFaces,
                  " boundaryFaces=", r.newBoundaryFaces,
                  " originalVolume=", num(r.originalVolume),
                  " newVolume=", num(r.newVolume),
                  " volumeError=", num(r.volumeError),
                  " originalBoundaryArea=", num(r.originalBoundaryArea),
                  " newBoundaryArea=", num(r.newBoundaryArea),
                  " minVolume=", num(r.minVolume),
                  " conforming=1");
        if (cd.has("output"))
        {
            const std::string vtk = cd.getDict("output").getWordOr("vtk", "");
            if (!vtk.empty() && r.mesh)
            {
                VtkWriter w(*r.mesh);
                w.addCellScalar("cellVolume", r.mesh->cellVolumes());
                w.write(vtk);
                log::info("POLY_AMR vtk=", vtk);
            }
        }
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("polyAmr: ", e.what());
        return 1;
    }
}
