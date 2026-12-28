// chflow-3d-granular (5.665): the N-phase granular Euler-Euler solver on a
// declared case. One carrier fluid plus N solid species, each with its own
// velocity and transported fraction, Gidaspow/Syamlal fluid-solid drag and a
// kinetic-theory-of-granular-flow solids stress. The app owns the case loader
// and the per-frame report; cf/multiphase/Granular.h owns the physics.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/VtkWriter.h"
#include "cf/multiphase/Granular.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

Vector vectorFromList(const std::vector<double>& v, const std::string& what)
{
    if (v.size() != 3)
        cfFatal("granular: " + what + " needs exactly three components, got "
                + std::to_string(v.size()));
    return Vector{v[0], v[1], v[2]};
}

granular::FluidProps loadFluid(const Dictionary& caseDict)
{
    if (!caseDict.has("fluid")) cfFatal("granular: case has no fluid{} block");
    const Dictionary& fd = caseDict.getDict("fluid");
    granular::FluidProps p;
    p.rho = fd.getScalar("rho");
    p.mu = fd.getScalar("mu");
    return p;
}

std::vector<granular::SolidPhase> loadSolids(const Dictionary& caseDict)
{
    if (!caseDict.has("solids")) cfFatal("granular: case has no solids{} block");
    const Dictionary& sd = caseDict.getDict("solids");
    std::vector<granular::SolidPhase> out;
    for (const std::string& name : sd.keys())
    {
        const Dictionary& bd = sd.getDict(name);
        for (const std::string& k : bd.keys())
            if (k != "rho" && k != "diameter" && k != "restitution"
                && k != "alpha0")
                cfFatal("granular solids " + name + ": unknown key '" + k + "'");
        granular::SolidPhase s;
        s.name = name;
        s.rho = bd.getScalar("rho");
        s.diameter = bd.getScalar("diameter");
        s.restitution = bd.getScalarOr("restitution", 0.9);
        s.alpha0 = bd.getScalar("alpha0");
        out.push_back(s);
    }
    return out;
}

granular::DragModel loadDrag(const Dictionary& caseDict)
{
    granular::DragModel m;
    if (!caseDict.has("drag")) return m;
    const Dictionary& dd = caseDict.getDict("drag");
    for (const std::string& k : dd.keys())
        if (k != "model")
            cfFatal("granular drag: unknown key '" + k + "'");
    m.model = dd.getWordOr("model", "gidaspow");
    return m;
}

granular::KtgfModel loadKtgf(const Dictionary& caseDict)
{
    granular::KtgfModel m;
    if (!caseDict.has("ktgf")) return m;
    const Dictionary& kd = caseDict.getDict("ktgf");
    for (const std::string& k : kd.keys())
        if (k != "thetaMin" && k != "alphaMax" && k != "enabled")
            cfFatal("granular ktgf: unknown key '" + k + "'");
    if (kd.has("enabled"))
    {
        const std::string w = kd.getWordOr("enabled", "true");
        if (w != "true" && w != "false")
            cfFatal("granular ktgf: enabled must be true or false");
        m.enabled = (w == "true");
    }
    m.thetaMin = kd.getScalarOr("thetaMin", m.thetaMin);
    m.alphaMax = kd.getScalarOr("alphaMax", m.alphaMax);
    return m;
}

struct Bounds
{
    std::vector<std::string> inlet, outlet, walls;
    Vector uFluidInlet = Vector::zero();
    std::vector<Vector> uSolidInlet;
    std::vector<scalar> alphaSolidInlet;
    scalar pOutlet = 0;
    bool hasWallP = false;
    scalar pWall = 0;
    std::string pWallPatch;
};

Bounds loadBounds(const Dictionary& caseDict, const polyMesh& mesh,
                  const std::vector<granular::SolidPhase>& solids)
{
    if (!caseDict.has("bounds")) cfFatal("granular: case has no bounds{} block");
    const Dictionary& bd = caseDict.getDict("bounds");
    Bounds b;
    b.uSolidInlet.assign(solids.size(), Vector::zero());
    b.alphaSolidInlet.assign(solids.size(), 0.0);
    const auto claim = [&](const Dictionary& g, std::vector<std::string>& into)
    {
        for (const std::string& name : g.getWordList("patches"))
        {
            if (mesh.patchIdByName(name) < 0)
                cfFatal("granular: bounds patch '" + name + "' is not in the mesh");
            into.push_back(name);
        }
    };
    if (bd.has("inlet"))
    {
        const Dictionary& g = bd.getDict("inlet");
        claim(g, b.inlet);
        if (g.has("Ufluid"))
            b.uFluidInlet = vectorFromList(g.getScalarList("Ufluid"), "inlet Ufluid");
        for (std::size_t s = 0; s < solids.size(); ++s)
        {
            const std::string uk = "U_" + solids[s].name;
            const std::string ak = "alpha_" + solids[s].name;
            if (g.has(uk))
                b.uSolidInlet[s] = vectorFromList(g.getScalarList(uk), "inlet " + uk);
            if (g.has(ak)) b.alphaSolidInlet[s] = g.getScalar(ak);
        }
    }
    if (bd.has("outlet"))
    {
        const Dictionary& g = bd.getDict("outlet");
        claim(g, b.outlet);
        b.pOutlet = g.getScalarOr("p", 0.0);
    }
    if (bd.has("walls"))
    {
        const Dictionary& g = bd.getDict("walls");
        claim(g, b.walls);
        if (g.has("p"))
        {
            b.hasWallP = true;
            b.pWall = g.getScalar("p");
            b.pWallPatch = g.getWordOr("pOn", "");
            if (b.pWallPatch.empty())
                cfFatal("granular: walls p needs pOn <patch>");
        }
    }
    for (const polyMesh::Patch& patch : mesh.patches())
    {
        const auto in = [&](const std::vector<std::string>& v)
        { return std::find(v.begin(), v.end(), patch.name) != v.end(); };
        if (!in(b.inlet) && !in(b.outlet) && !in(b.walls))
            cfFatal("granular: patch '" + patch.name
                    + "' is claimed by no bounds group");
    }
    return b;
}

void applyBounds(const Bounds& b, polyMesh& mesh, granular::Fields& f,
                 const std::vector<granular::SolidPhase>& solids)
{
    for (const std::string& name : b.inlet)
    {
        const label patch = mesh.patchIdByName(name);
        f.U[0].setPatchValue(patch, "fixedValue", b.uFluidInlet);
        f.alpha[0].setPatchValue(patch, "zeroGradient", 0.0);
        f.p.setPatchValue(patch, "zeroGradient", 0.0);
        for (std::size_t s = 0; s < solids.size(); ++s)
        {
            f.U[s + 1].setPatchValue(patch, "fixedValue", b.uSolidInlet[s]);
            f.alpha[s + 1].setPatchValue(patch, "fixedValue", b.alphaSolidInlet[s]);
        }
    }
    for (const std::string& name : b.outlet)
    {
        const label patch = mesh.patchIdByName(name);
        for (std::size_t k = 0; k < f.U.size(); ++k)
            f.U[k].setPatchValue(patch, "zeroGradient", Vector::zero());
        for (std::size_t k = 0; k < f.alpha.size(); ++k)
            f.alpha[k].setPatchValue(patch, "zeroGradient", 0.0);
        f.p.setPatchValue(patch, "fixedValue", b.pOutlet);
    }
    for (const std::string& name : b.walls)
    {
        const label patch = mesh.patchIdByName(name);
        for (std::size_t k = 0; k < f.U.size(); ++k)
            f.U[k].setPatchValue(patch, "wall", Vector::zero());
        for (std::size_t k = 0; k < f.alpha.size(); ++k)
            f.alpha[k].setPatchValue(patch, "zeroGradient", 0.0);
        const bool anchor = b.hasWallP && name == b.pWallPatch;
        f.p.setPatchValue(patch, anchor ? "fixedValue" : "zeroGradient", b.pWall);
    }
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-granular <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        log::info("mesh: ", mesh.nCells(), " cells, ", mesh.nFaces(), " faces");

        const granular::FluidProps fluid = loadFluid(caseDict);
        const std::vector<granular::SolidPhase> solids = loadSolids(caseDict);
        const granular::DragModel drag = loadDrag(caseDict);
        const granular::KtgfModel ktgf = loadKtgf(caseDict);

        if (!caseDict.has("run")) cfFatal("granular: case has no run{} block");
        const Dictionary& rd = caseDict.getDict("run");
        const int steps = static_cast<int>(rd.getScalar("steps"));
        const scalar dt = rd.getScalar("dt");
        const int reportEvery =
            std::max(1, static_cast<int>(rd.getScalarOr("reportEvery", 10.0)));

        granular::validateCase(fluid, solids, drag, ktgf, steps, dt);

        Schemes schemes = loadSchemes(caseDict);
        if (schemes.ddt != "Euler")
            cfFatal("granular: schemes ddt must be Euler (the granular transport"
                    " is backward-Euler; BDF2 history is a declared boundary)");

        granular::Fields f(mesh, fluid, solids, ktgf);

        // initial velocities / gravity / imposed pressure gradient
        Vector gravity = Vector::zero(), gradPImposed = Vector::zero();
        if (caseDict.has("fields"))
        {
            const Dictionary& fd = caseDict.getDict("fields");
            if (fd.has("Ufluid"))
                f.U[0].internalField() = Field<Vector>(
                    static_cast<std::size_t>(mesh.nCells()),
                    vectorFromList(fd.getScalarList("Ufluid"), "fields Ufluid"));
            for (std::size_t s = 0; s < solids.size(); ++s)
            {
                const std::string uk = "U_" + solids[s].name;
                if (fd.has(uk))
                    f.U[s + 1].internalField() = Field<Vector>(
                        static_cast<std::size_t>(mesh.nCells()),
                        vectorFromList(fd.getScalarList(uk), "fields " + uk));
            }
            if (fd.has("gravity"))
                gravity = vectorFromList(fd.getScalarList("gravity"), "fields gravity");
            if (fd.has("dpdz"))
                gradPImposed = Vector{0.0, 0.0, fd.getScalar("dpdz")};
        }

        const Bounds bounds = loadBounds(caseDict, mesh, solids);
        applyBounds(bounds, mesh, f, solids);

        granular::Controls ctl;
        ctl.dt = dt;
        if (caseDict.has("solver"))
        {
            const Dictionary& sd = caseDict.getDict("solver");
            ctl.linearTol = sd.getScalarOr("linearTol", ctl.linearTol);
            ctl.maxIter = static_cast<int>(sd.getScalarOr("maxIter", ctl.maxIter));
            ctl.correctors =
                std::max(1, static_cast<int>(sd.getScalarOr("correctors", 2.0)));
            ctl.nonOrth = std::max(0, static_cast<int>(sd.getScalarOr("nonOrth", 2.0)));
        }

        log::info("granular: fluid rho ", num(fluid.rho), " mu ", num(fluid.mu),
                  " drag ", drag.model, " ktgf ", ktgf.enabled ? "on" : "off",
                  " solids ", solids.size(), " dt ", num(dt), " steps ", steps);
        for (const granular::SolidPhase& s : solids)
            log::info("granular: solid ", s.name, " rho ", num(s.rho),
                      " d ", num(s.diameter), " e ", num(s.restitution),
                      " alpha0 ", num(s.alpha0));

        const auto report = [&](scalar t, const granular::StepReport& r)
        {
            std::cout << "GR " << num(t)
                      << " alphaSumMax " << num(r.alphaSumMax)
                      << " alphaSumMin " << num(r.alphaSumMin)
                      << " alphaSolidMax " << num(r.alphaSolidMax)
                      << " massFluid " << num(r.massFluid);
            for (std::size_t s = 0; s < solids.size(); ++s)
                std::cout << " massS" << s << " " << num(r.massSolid[s]);
            std::cout << " dpdz " << num(r.dpdz)
                      << " cont " << num(r.continuityError)
                      << " Ufz " << num(r.uFluidProbe.z);
            for (std::size_t s = 0; s < solids.size(); ++s)
                std::cout << " Us" << s << "z " << num(r.uSolidProbe[s].z);
            for (std::size_t s = 0; s < solids.size(); ++s)
                std::cout << " theta" << s << " " << num(r.thetaProbe[s])
                          << " ps" << s << " " << num(r.psProbe[s])
                          << " mus" << s << " " << num(r.musProbe[s])
                          << " K" << s << " " << num(r.dragProbe[s]);
            std::cout << std::endl;
        };

        bool ok = true;
        for (int step = 1; step <= steps; ++step)
        {
            const granular::StepReport r = granular::advanceStep(
                mesh, f, fluid, solids, drag, ktgf, gravity, gradPImposed,
                schemes, ctl);
            if (step % reportEvery == 0 || step == steps)
                report(static_cast<scalar>(step) * dt, r);
            if (!std::isfinite(r.alphaSumMax) || !std::isfinite(r.massFluid)
                || !std::isfinite(r.continuityError))
            {
                log::error("granular: non-finite field at step ", step);
                ok = false;
                break;
            }
            if (r.alphaSumMax > 1.0 + 1e-6 || r.alphaSumMin < 1.0 - 1e-6)
            {
                log::error("granular: phase fractions left sum=1 at step ", step);
                ok = false;
                break;
            }
            if (!r.converged)
                log::warn("granular: a linear solve did not converge at step ", step);
        }

        std::string vtk;
        if (caseDict.has("output"))
            vtk = caseDict.getDict("output").getWordOr("vtk", "");
        if (ok && !vtk.empty())
        {
            VtkWriter w(mesh);
            for (std::size_t k = 0; k < f.U.size(); ++k)
            {
                w.addCellVector("U" + std::to_string(k), f.U[k].internalField());
                w.addCellScalar("alpha" + std::to_string(k),
                                f.alpha[k].internalField());
            }
            for (std::size_t s = 0; s < solids.size(); ++s)
                w.addCellScalar("theta" + std::to_string(s),
                                f.theta[s].internalField());
            w.addCellScalar("p", f.p.internalField());
            w.write(vtk);
        }
        return ok ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("granular: ", e.what());
        return 1;
    }
}