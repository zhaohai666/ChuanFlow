// chflow-3d-fluent-cas (5.735 CASREAD): Fluent legacy ASCII .cas grid
// reader skeleton point kernel. Parses the scheme-like section structure,
// validates the counts / coverage / connectivity ranges / zone types and
// reports the grid summary; the polyMesh build is the next increment.
//
//   fluentCas { file "meshes/channel.cas"; }   # resolved like mesh{}:
//                                              # relative to the .dict
#include <iomanip>
#include <map>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/FluentCasMesh.h"
#include "cf/fvm/PolyMesh.h"

using namespace cf;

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
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-fluent-cas <case.dict>\n";
        return 2;
    }
    try
    {
        const std::string casePath = argv[1];
        const Dictionary cd = Dictionary::parseFile(casePath);
        if (!cd.has("fluentCas"))
            cfFatal("fluentCas: needs a fluentCas{} declaration");
        const Dictionary& d = cd.getDict("fluentCas");
        for (const auto& k : d.keys())
            if (k != "file")
                cfFatal("fluentCas: unknown key '" + k + "' (supported: file)");
        if (!d.has("file"))
            cfFatal("fluentCas: needs a file path");
        std::string file = d.getWord("file");
        if (file.empty())
            cfFatal("fluentCas: file path is empty");
        if (!file.empty() && file.front() != '/')
        {
            const std::size_t slash = casePath.find_last_of('/');
            if (slash != std::string::npos)
                file = casePath.substr(0, slash + 1) + file;
        }

        const FluentCasData g = FluentCasMesh::parse(file);
        std::cout << "fluentCas: file " << file << "\n";
        if (!g.header.empty())
            std::cout << "fluentCas: header \"" << g.header << "\"\n";
        std::cout << "fluentCas: dimension " << g.dimension << "\n";
        std::cout << "fluentCas: nodes " << g.nodeCount << " cells "
                  << g.cellCount << " faces " << g.faceCount << "\n";
        std::cout << "fluentCas: bbox " << num(g.bboxMin[0]) << " "
                  << num(g.bboxMin[1]) << " " << num(g.bboxMin[2]) << " "
                  << num(g.bboxMax[0]) << " " << num(g.bboxMax[1]) << " "
                  << num(g.bboxMax[2]) << "\n";
        for (const FluentCasZone& z : g.cellZones)
        {
            const char* en = FluentCasMesh::elementTypeName(z.subType);
            std::cout << "fluentCas: cellZone " << z.id << " " << z.first
                      << " " << z.last << " "
                      << (en ? en : ("type" + std::to_string(z.subType)))
                      << " " << (z.name.empty() ? "-" : z.name) << "\n";
        }
        for (const FluentCasZone& z : g.faceZones)
        {
            const char* bn = FluentCasMesh::faceBcTypeName(z.type);
            const char* fn = FluentCasMesh::faceTypeName(z.subType);
            std::cout << "fluentCas: faceZone " << z.id << " " << z.first
                      << " " << z.last << " "
                      << (bn ? bn : ("type" + std::to_string(z.type))) << " "
                      << (fn ? fn : ("type" + std::to_string(z.subType)))
                      << " " << (z.name.empty() ? "-" : z.name) << "\n";
        }
        for (const FluentCasPeriodic& p : g.periodics)
            std::cout << "fluentCas: periodic pairs " << (p.last - p.first + 1)
                      << " zones " << p.periodicZone << " " << p.shadowZone
                      << "\n";
        if (!g.skippedSections.empty())
        {
            std::ostringstream o;
            for (std::size_t i = 0; i < g.skippedSections.size(); ++i)
                o << (i ? "," : "") << g.skippedSections[i];
            std::cout << "fluentCas: skipped " << g.skippedSections.size()
                      << " section types " << o.str() << "\n";
        }
        // 5.739 (CASMESH): the solver-grade polyMesh build. The face-zone
        // summary lines above keep their 5.735 form; everything below is
        // additive, so the 5.735 checker's stdout contract is unchanged.
        {
            const polyMesh m = FluentCasMesh::toPolyMesh(file, {});
            std::cout << "polyMesh: points " << m.nPoints() << " faces "
                      << m.nFaces() << " cells " << m.nCells()
                      << " internal " << m.nInternalFaces() << " boundary "
                      << m.nBoundaryFaces() << "\n";
            double vol = 0.0;
            for (const double v : m.cellVolumes()) vol += v;
            std::cout << "polyMesh: volume " << num(vol) << "\n";
            for (const polyMesh::Patch& p : m.patches())
                std::cout << "polyMesh: patch " << p.name << " " << p.type
                          << " start " << p.start << " size " << p.size
                          << "\n";
            if (!m.cellRegions().empty())
            {
                std::map<std::string, int> counted;
                for (const std::string& r : m.cellRegions())
                    if (!r.empty()) ++counted[r];
                for (const auto& kv : counted)
                    std::cout << "polyMesh: cellRegion " << kv.first
                              << " cells " << kv.second << "\n";
            }
        }
        std::cout << "fluentCas: read ok\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "fluentCas fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
