// chflow-3d-brep-import (5.670 BRAPSTEP): ISO 10303-21 planar-facet B-rep
// solid -> triangulated ASCII STL for the 3D mesh front-end.
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/BrepImport.h"
#include "cf/fvm/StlGeometry.h"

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
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-brep-import <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("brepImport"))
            cfFatal("brepImportApp: needs a brepImport{} declaration");
        const Dictionary& d = caseDict.getDict("brepImport");
        for (const auto& key : d.keys())
            if (key != "input" && key != "output" && key != "tolerance")
                cfFatal("brepImport: unknown key '" + key + "'");
        if (!d.has("input")) cfFatal("brepImport: needs input");
        if (!d.has("tolerance")) cfFatal("brepImport: needs tolerance");
        const std::string input = d.getWord("input");
        const scalar tol = d.getScalar("tolerance");
        if (!(tol > 0) || !std::isfinite(tol))
            cfFatal("brepImport: tolerance must be finite and > 0");
        const BrepImportResult r = importStepBrep(input, tol);
        log::info("brepImport: input ", input, " solids ", r.solids, " faces ", r.faces,
                  " edges ", r.edges, " vertices ", r.vertices, " triangles ",
                  r.triangles);
        log::info("brepImport: geometry points ", r.points, " area ", num(r.area),
                  " volume ", num(r.volume), " bboxMin ", vec(r.bboxMin), " bboxMax ",
                  vec(r.bboxMax));
        if (r.cylindricalFaces > 0)
            log::info("brepImport: curved planarFaces ", r.planarFaces, " cylindricalFaces ",
                      r.cylindricalFaces, " circleEdges ", r.circleEdges);
        if (r.sphericalFaces > 0 || r.toroidalFaces > 0)
            log::info("brepImport: closedSurface sphericalFaces ", r.sphericalFaces,
                      " toroidalFaces ", r.toroidalFaces);
        if (r.extrudedFaces > 0 || r.revolvedFaces > 0)
            log::info("brepImport: swept extrudedFaces ", r.extrudedFaces,
                      " revolvedFaces ", r.revolvedFaces);
        if (r.offsetFaces > 0)
            log::info("brepImport: offset offsetFaces ", r.offsetFaces);
        if (r.splineEdges > 0)
            log::info("brepImport: spline splineEdges ", r.splineEdges);
        if (r.splineSurfaces > 0)
            log::info("brepImport: spline splineSurfaces ", r.splineSurfaces);
        if (r.trimmedFaces > 0)
            log::info("brepImport: spline trimmedFaces ", r.trimmedFaces);
        if (r.placedSolids > 0)
            log::info("brepImport: assembly placedSolids ", r.placedSolids);
        if (d.has("output"))
            writeAsciiStl(d.getWord("output"), r.tris);
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "brepImport failed: " << e.what() << "\n";
        return 1;
    }
}
