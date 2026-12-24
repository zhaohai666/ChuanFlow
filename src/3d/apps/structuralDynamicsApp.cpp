// chflow-3d-structure (5.659 P1-16): general 3D linear structural dynamics
// (P1 tetrahedral FEM, lumped mass, implicit Newmark, Rayleigh damping).
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/StructuralDynamics.h"
#include "cf/fvm/VtkWriter.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
}

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-structure <case.dict>\n"
                  << "  block { min (..); max (..); cells (..); fixed { name ..; type wall; } }\n"
                  << "  structure { young ..; poisson ..; density ..; dt ..; steps ..; "
                     "bodyForce (..); fixedPatches (xmin); traction true; tractionPatches (ymax); tractionValue (..); }\n"
                  << "  output { vtk <file.vtu>; }\n";
        return 2;
    }
    try
    {
        const Dictionary cd = Dictionary::parseFile(argv[1]);
        if (!cd.has("block")) cfFatal("structure: case needs block{}");
        if (!cd.has("structure")) cfFatal("structure: case needs structure{}");
        const polyMesh mesh = BlockMesh::fromDict(cd.getDict("block"));
        StructuralControls c = StructuralDynamics::parse(cd.getDict("structure"));
        if (cd.has("traction"))
        {
            const Dictionary& td = cd.getDict("traction");
            for (const auto& k : td.keys())
                if (k != "patches" && k != "value") cfFatal("structure: unknown traction key '" + k + "'");
            c.traction = true;
            c.tractionPatches = td.getWordList("patches");
            const auto v = td.getScalarList("value");
            if (v.size() != 3) cfFatal("structure: traction value needs 3 components");
            c.tractionValue = {v[0], v[1], v[2]};
            if (c.tractionPatches.empty()) cfFatal("structure: traction needs patches");
        }
        Field<Vector> disp, cellDisp;
        const StructuralReport r = StructuralDynamics::solve(mesh, c, &disp, &cellDisp);
        log::info("STRUCTURE nodes=", r.nodes, " tets=", r.tets,
                  " freeDofs=", r.freeDofs, " fixedDofs=", r.fixedDofs,
                  " mass=", num(r.totalMass), " stiffnessTrace=", num(r.stiffnessTrace),
                  " steps=", c.steps, " dt=", num(c.dt),
                  " maxDisplacement=", num(r.maxDisplacement),
                  " maxVelocity=", num(r.maxVelocity),
                  " kineticEnergy=", num(r.finalKineticEnergy),
                  " strainEnergy=", num(r.finalStrainEnergy),
                  " linearResidual=", num(r.linearResidual),
                  " cgIterations=", r.cgIterations,
                  " converged=", r.converged ? 1 : 0);
        if (cd.has("output"))
        {
            const std::string vtk = cd.getDict("output").getWordOr("vtk", "");
            if (!vtk.empty())
            {
                VtkWriter w(mesh);
                w.addCellVector("disp", cellDisp);
                w.write(vtk);
                log::info("STRUCTURE vtk=", vtk);
            }
        }
        return r.converged ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("structure: ", e.what());
        return 1;
    }
}
