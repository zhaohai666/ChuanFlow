// chflow-3d-stl-repair (5.591 STLREPAIR): weld/clean/orient an ASCII STL
// facet soup and report geometric diagnostics (P1-14 CAD geometry repair).
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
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
        std::cerr << "usage: chflow-3d-stl-repair <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("stlRepair"))
            cfFatal("stlRepairApp: needs an stlRepair{} declaration");
        const Dictionary& d = caseDict.getDict("stlRepair");
        for (const auto& key : d.keys())
            if (key != "input" && key != "output" && key != "tolerance")
                cfFatal("stlRepair: unknown key '" + key + "'");
        if (!d.has("input")) cfFatal("stlRepair: needs input");
        if (!d.has("tolerance")) cfFatal("stlRepair: needs tolerance");
        const std::string input = d.getWord("input");
        const scalar tol = d.getScalar("tolerance");
        if (!(tol > 0) || !std::isfinite(tol))
            cfFatal("stlRepair: tolerance must be finite and > 0");
        const auto raw = readAsciiStl(input);
        const StlRepairResult r = repairStl(raw, tol);
        const auto& s = r.stats;
        log::info("stlRepair: input ", input, " trianglesIn ", s.trianglesIn,
                  " verticesRaw ", s.verticesRaw, " verticesWelded ",
                  s.verticesWelded, " droppedDegenerate ", s.droppedDegenerate,
                  " droppedDuplicate ", s.droppedDuplicate, " components ",
                  s.components, " openEdges ", s.openEdges,
                  " nonManifoldEdges ", s.nonManifoldEdges,
                  " orientationFlips ", s.orientationFlips);
        log::info("stlRepair: geometry trianglesOut ", s.trianglesOut,
                  " verticesUsed ", s.verticesUsed, " edges ", s.edges,
                  " area ", num(s.area), " volume ", num(s.volume),
                  " bboxMin ", vec(s.bboxMin), " bboxMax ", vec(s.bboxMax));
        log::info("stlRepair: result closed ", s.closed ? 1 : 0, " watertight ",
                  s.watertight ? 1 : 0);
        if (d.has("output"))
            writeAsciiStl(d.getWord("output"), r.triangles);
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "stlRepair failed: " << e.what() << "\n";
        return 1;
    }
}
