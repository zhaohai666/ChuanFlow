#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/common/Matrix.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/SimpleSolver.h"
#include "cf/fvm/SolverDiagnostics.h"
#include "cf/fvm/SpatialPbm.h"
#include "cf/fvm/MeshQualityCheck.h"
#include "cf/fvm/PorousZone.h"
#include "cf/fvm/MrfZone.h"
#include "cf/fvm/UQ.h"
#include "FluidProperties.h"
#include "cf/fvm/VtkWriter.h"

#include "caseEnergy.h"
#include "caseInit.h"
#include "caseTurbulence.h"
#include "caseBoundaries.h"

namespace
{
// log::info() stringifies with ostringstream defaults (6 digits); the p_rgh
// report is asserted against by the checker, so emit 12 significant digits.
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

// the adjoint sensitivity and the uq statistics are anchored by the checker
// against central differences and its own recap, so emit 17 digits.
std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}
} // namespace

using namespace cf;

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-simple-foam <case.dict>\n";
        std::exit(2);
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        const DiagnosticsConfig diag = diagnosticsFromCase(caseDict);
        const SpatialPbmConfig pbmCfg = spatialPbmFromCase(caseDict);
        SpatialPbmResult pbmRes;
        if (diag.version) log::info("version: ", chflowVersion());

        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        (void)applyMeshQualityGate(mesh, meshQualityGateFromCase(caseDict));
        log::info("mesh: ", mesh.nCells(), " cells, ", mesh.nPatches(), " patches");

        // 5.409 (T14): same rule as the transient app -- either the case names a
        // viscosity or it names a fluid, never both. The scalar carried below
        // (turbulence seeding, energy diffusivity) becomes the provider's own.
        const std::unique_ptr<IProperties> props =
            loadProperties(caseDict, mesh.nCells());
        if (props && caseDict.has("nu"))
            cfFatal("SIMPLE: the case declares both 'nu' and 'properties'; a"
                    " properties provider IS the viscosity, so drop the scalar"
                    " (model constant reproduces exactly what it said)");
        const scalar nu = props ? props->nuCell()[0] : caseDict.getScalar("nu");

        volVectorField U(mesh, "U");
        volScalarField p(mesh, "p");
        surfaceScalarField phi(mesh, "phi", 0.0);

        // 5.445: rotational cyclic pairs:
        //   cyclic { cutA { partner cutB; axis (0 0 1); origin (0 0 0); angle 90; } }
        // The turn (radians right-handed about the axis through the origin)
        // maps sideA onto sideB; the mesh refuses anything that is not a rigid
        // bijection of equal-area, opposing-normal faces. The block also writes
        // the boundary on both patches for both fields -- a cyclic patch whose
        // field still reads zeroGradient is a silent wall, so the app does not
        // leave that combination behind, and it refuses patches-block entries
        // for a cyclic patch rather than letting them override the pairing.
        std::vector<std::string> cyclicNames;
        if (caseDict.has("cyclic"))
        {
            const Dictionary& cs = caseDict.getDict("cyclic");
            for (const std::string& name : cs.keys())
            {
                const Dictionary& cd = cs.getDict(name);
                for (const std::string& k : cd.keys())
                {
                    if (k == "partner" || k == "axis" || k == "origin" || k == "angle")
                        continue;
                    cfFatal("cyclic: unknown key '" + k + "' in pair '" + name + "'");
                }
                const label pa = mesh.patchIdByName(name);
                const label pb = mesh.patchIdByName(cd.getWord("partner"));
                const auto ax = cd.getScalarList("axis");
                const auto oc = cd.getScalarList("origin");
                if (ax.size() != 3) cfFatal("cyclic: axis needs three components");
                if (oc.size() != 3) cfFatal("cyclic: origin needs three components");
                const scalar angle = cd.getScalar("angle");
                if (angle == 0) cfFatal("cyclic: angle is zero");
                mesh.setPatchCyclicRotation(
                    pa, pb, Vector{ax[0], ax[1], ax[2]}, Vector{oc[0], oc[1], oc[2]},
                    angle * 0.017453292519943295);
                U.setPatchValue(pa, "cyclic", Vector::zero());
                U.setPatchValue(pb, "cyclic", Vector::zero());
                p.setPatchValue(pa, "cyclic", 0.0);
                p.setPatchValue(pb, "cyclic", 0.0);
                cyclicNames.push_back(name);
                cyclicNames.push_back(cd.getWord("partner"));
            }
        }

        // field BCs per patch:
        //   patches { inlet { U (1 0 0); p zeroGradient; } ... }
        // 5.561 (SIMPLEOUT): the steady twin of the transient pressure outlet
        // (5.401 N3): a side declared `type pressureOutlet` prescribes the
        // static pressure, lets the velocity go (zeroGradient) and feeds
        // `backflow` back in through the faces the flow reverses into. The
        // rules are the piso app's, so a case moves between the two solvers
        // without rewriting its boundaries.
        label outletPatch = -1;
        Vector backflow = Vector::zero();
        if (caseDict.has("patches"))
        {
            const Dictionary& ps = caseDict.getDict("patches");
            for (const auto& name : ps.keys())
            {
                for (const std::string& cn : cyclicNames)
                {
                    if (cn == name)
                        cfFatal("SIMPLE: patch '" + name + "' is cyclic; its boundary is"
                                " carried by the cyclic block -- remove the patches entry");
                }
                const Dictionary& pd = ps.getDict(name);
                const label patch = mesh.patchIdByName(name);
                const bool isOutlet
                    = mesh.patches()[static_cast<std::size_t>(patch)].type
                      == "pressureOutlet";
                const std::string uTypeWord = pd.getWordOr("UType", "");
                if (isOutlet && (uTypeWord == "slip" || uTypeWord == "movingWall"
                                 || uTypeWord == "massFlowInlet"
                                 || uTypeWord == "profile"))
                    cfFatal("SIMPLE: pressureOutlet patch '" + name
                            + "' cannot also declare UType " + uTypeWord);
                if (isOutlet)
                {
                    if (!pd.has("p"))
                        cfFatal("SIMPLE: patch '" + name + "' is a pressureOutlet"
                                " but declares no p: an outlet whose pressure is"
                                " unknown is a zeroGradient face, not a pressure"
                                " outlet");
                    if (pd.has("U"))
                        cfFatal("SIMPLE: patch '" + name + "' declares both U"
                                " and the pressureOutlet type: an outlet"
                                " prescribes the pressure and extrapolates the"
                                " velocity, so a fixed U would over-determine"
                                " it");
                    if (outletPatch >= 0)
                        cfFatal("SIMPLE: two pressureOutlet patches ('"
                                + mesh.patches()[static_cast<std::size_t>(
                                      outletPatch)].name
                                + "' and '" + name + "'): this increment"
                                  " carries one backflow velocity, not one per"
                                  " outlet");
                    outletPatch = patch;
                    U.setPatchValue(patch, "zeroGradient", Vector::zero());
                    if (pd.has("backflow"))
                    {
                        const auto bl = pd.getScalarList("backflow");
                        if (bl.size() != 3)
                            cfFatal("SIMPLE: pressureOutlet patch '" + name
                                    + "': backflow needs three components");
                        if (!std::isfinite(bl[0]) || !std::isfinite(bl[1])
                            || !std::isfinite(bl[2]))
                            cfFatal("SIMPLE: pressureOutlet patch '" + name
                                    + "': backflow is not finite");
                        backflow = Vector{bl[0], bl[1], bl[2]};
                    }
                    log::info("pressureOutlet ", name, " p ", pd.getScalar("p"),
                              " backflow (", backflow.x, ", ", backflow.y, ", ",
                              backflow.z, ")");
                }
                else if (pd.has("backflow"))
                    cfFatal("SIMPLE: patch '" + name + "' declares backflow"
                            " but is not a pressureOutlet: backflow is what an"
                            " outlet feeds back into the domain");
                // 5.540: slip wall / moving wall / mass-flow inlet are parsed
                // here and leave the fixedValue/zeroGradient rules below for
                // every other case (byte for byte the old path).
                if (isOutlet && pd.has("UType") && uTypeWord != "zeroGradient")
                    cfFatal("SIMPLE: pressureOutlet patch '" + name
                            + "' declares UType " + uTypeWord
                            + ": the outlet's velocity law is zeroGradient,"
                              " declared by its type");
                if (!isOutlet && !app::applyVelocityBoundaryFamily(mesh, patch, name, pd, U))
                {
                    if (pd.has("U"))
                    {
                        const auto ul = pd.getScalarList("U");
                        const std::string type = pd.getWordOr("UType", "fixedValue");
                        U.setPatchValue(patch, type, Vector{ul[0], ul[1], ul[2]});
                    }
                    else
                    {
                        // a wall patch is a no-slip wall unless the case says
                        // otherwise: the old zeroGradient default silently turned
                        // it into a free-slip wall.
                        const bool isWall
                            = mesh.patches()[static_cast<std::size_t>(patch)].type
                              == "wall";
                        U.setPatchValue(patch,
                                        isWall ? "fixedValue"
                                               : pd.getWordOr("UType", "zeroGradient"),
                                        Vector::zero());
                    }
                }
                if (pd.has("p"))
                {
                    p.setPatchValue(patch, pd.getWordOr("pType", "fixedValue"), pd.getScalar("p"));
                }
                else
                {
                    p.setPatchValue(patch, "zeroGradient", 0.0);
                }
                // 5.445: totalPressure { p0 ...; direction (...); } replaces the
                // prescription of whichever field asked for it -- UType
                // totalPressure gives the face the Bernoulli speed, pType
                // totalPressure gives it p0 - |U|^2/2.
                if (pd.has("totalPressure"))
                {
                    const Dictionary& tp = pd.getDict("totalPressure");
                    for (const std::string& k : tp.keys())
                    {
                        if (k == "p0" || k == "direction") continue;
                        cfFatal("totalPressure: unknown key '" + k + "'");
                    }
                    const scalar p0 = tp.getScalar("p0");
                    if (pd.getWordOr("UType", "") == "totalPressure")
                    {
                        const auto dl = tp.getScalarList("direction");
                        if (dl.size() != 3)
                            cfFatal("totalPressure: direction needs three components");
                        U.setPatchTotalPressure(patch, p0,
                                                Vector{dl[0], dl[1], dl[2]}, p);
                    }
                    if (pd.getWordOr("pType", "") == "totalPressure")
                        p.setPatchTotalPressure(patch, p0, U);
                }
            }
        }

        // 5.560 (PROFTIME): a profile whose factor is a function of time has no
        // meaning in a steady solve -- nothing advances the clock, so the run
        // would silently freeze the t = 0 factor. Refused loudly instead.
        {
            const auto tp = app::collectTimeProfiles(mesh, caseDict);
            if (!tp.empty())
                cfFatal("SIMPLE: profile inlet '" + tp.front().name
                        + "' declares a time{} factor table: a steady solve has"
                          " no time to evaluate it at (run the transient piso"
                          " solver)");
        }

        // initial flux: boundary from inlet velocity BCs, interior zero
        phi.correctBoundaryFlux(U);
        app::seedInitialVelocity(caseDict, mesh, U, phi);

        Schemes schemes = loadSchemes(caseDict);

        // The model reads U and phi on every correctTurbulence(), so it is
        // created after the boundary conditions and the initial flux exist.
        const std::unique_ptr<RansModel> turb =
            app::makeTurbulence(caseDict, mesh, U, phi, nu, schemes);

        // The energy equation reads the flux the coupling closes and, through
        // the turbulence model, the eddy viscosity and strain rate, so it is
        // built once both exist.
        // 5.480 (PVT3D): the same liveFlash provider also prices the energy
        // equation's rho/cp/kappa/beta when it carries a thermo{} block; the
        // cast is null for every provider that does not, so existing cases
        // keep their scalar energy prose byte for byte.
        IEnergyFluid* efluid = (props && propertiesHasThermo(*props))
                                   ? dynamic_cast<IEnergyFluid*>(props.get())
                                   : nullptr;
        app::CaseEnergy energy = app::makeEnergy(
            caseDict, mesh, phi, nu, schemes, turb.get(), efluid,
            propertiesOnline(caseDict));

        SimpleControls ctl;
        if (outletPatch >= 0)
        {
            ctl.backflowPatch = outletPatch;
            ctl.backflowVelocity = backflow;
        }

        // 5.407 (T7): the Darcy-Forchheimer zones. Outlives the solve because
        // the controls only carry a pointer; declared or not, a case without a
        // `porous` block never hands one over.
        PorousZone porous;
        // 5.444 (M1): the rotating frame. Same lifetime rule as the porous
        // zone: declared or not, a case without a `rotatingFrame` block never
        // hands one over.
        MrfZone mrf;
        // p_rgh mode: the dict's uniform force is the hydrostatic gravity that
        // p_rgh = p - force.x absorbs exactly; see pisoFoamApp.
        Vector grav = Vector::zero();
        bool pRgh = false;
        if (caseDict.has("simple"))
        {
            const Dictionary& sd = caseDict.getDict("simple");
            ctl.maxIterations = static_cast<int>(sd.getScalarOr("maxIterations", ctl.maxIterations));
            ctl.continuityTol = sd.getScalarOr("continuityTol", ctl.continuityTol);
            ctl.pcorrTol = sd.getScalarOr("pcorrTol", ctl.pcorrTol);
            ctl.relaxU = sd.getScalarOr("relaxU", ctl.relaxU);
            ctl.relaxP = sd.getScalarOr("relaxP", ctl.relaxP);
            ctl.pRelaxStart = sd.getScalarOr("pRelaxStart", ctl.pRelaxStart);
            ctl.nonOrthCorrectors = static_cast<int>(sd.getScalarOr("nonOrthCorrectors", ctl.nonOrthCorrectors));
            ctl.momentumTol = sd.getScalarOr("momentumTol", ctl.momentumTol);
            ctl.momentumFloor = sd.getScalarOr("momentumFloor", ctl.momentumFloor);
            // 5.418 (W4): the opt-in pressure linear solver, plus the same
            // optional linear tolerances the piso app has always read.
            // Absent keys keep the defaults every existing case ran with.
            ctl.linearTol = sd.getScalarOr("linearTol", ctl.linearTol);
            ctl.linearMaxIter = static_cast<int>(sd.getScalarOr("linearMaxIter", ctl.linearMaxIter));
            ctl.linearSolver = sd.getWordOr("linearSolver", "");
            checkLinearSolverWord(ctl.linearSolver, "simple");
            // FL2 (W4): optional AMG setup-reuse ceiling. Absent (0) keeps the
            // 5.418 bit-exact rule; a value outside (0,1) or a declaration
            // without `linearSolver amg` dies here, before any assembly.
            ctl.amgReuseTol = sd.getScalarOr("amgReuseTol", ctl.amgReuseTol);
            checkAmgReuseTol(ctl.amgReuseTol, ctl.linearSolver, "simple");
            // 5.417 (W4): `pressureFreePredictor yes` removes the deferred
            // pressure response from the predictor flux (see SimpleSolver.h).
            ctl.pressureFreePredictor =
                sd.getWordOr("pressureFreePredictor", "no") == "yes";
            pRgh = sd.getWordOr("pRgh", "false") == "true";
            if (sd.has("force"))
            {
                const auto f = sd.getScalarList("force");
                ctl.bodyForce = Vector{f[0], f[1], f[2]};
            }
        }
        // 5.714 (K3-3): app-level transient momentum arm. One implicit step
        // from the seeded velocity, closed by the SIMPLE pressure coupling,
        // sharing the unified fvMatrix theta split with turbulence, VOF alpha,
        // EE transport and energy. Absent `simple{ dt }` leaves the steady path
        // byte-for-byte unchanged. The app calls correctTurbulence(0) and has
        // no transient energy integrator, so dt is refused with either.
        scalar dtTransient = 0.0;
        Field<Vector> uOld;
        if (caseDict.has("simple") && caseDict.getDict("simple").has("dt"))
        {
            dtTransient = caseDict.getDict("simple").getScalar("dt");
            if (!std::isfinite(dtTransient) || !(dtTransient > 0.0))
                cfFatal("SIMPLE: simple{ dt } must be finite and positive");
            if (turb || energy.model)
                cfFatal("SIMPLE: simple{ dt } advances momentum by one step while"
                        " the app calls correctTurbulence(0) and has no transient"
                        " energy integrator; use pisoFoam for coupled transient"
                        " physics");
            const std::string ddtU = schemes.ddtFor("U");
            if (ddtU != "Euler" && ddtU != "CrankNicolson")
                cfFatal("SIMPLE: simple{ dt } requires schemes ddt (or the U"
                        " exception) to be 'Euler' or 'CrankNicolson', not '"
                        + ddtU + "'");
            uOld = U.internalField();
            ctl.dt = dtTransient;
            ctl.uTimeOld = &uOld;
            log::info("SIMPLE: transient one-step momentum dt ", num(dtTransient),
                      " ddt ", ddtU, " cnTheta ", num(schemes.cnTheta));
        }
        if (props)
        {
            ctl.props = props.get();
            // 5.415 (W3): online by default -- the provider is re-asked every
            // sweep at the pressure (and temperature) the sweep has reached.
            ctl.propsOnline = propertiesOnline(caseDict);
            ctl.temperature = energy.model ? energy.model->temperatureField() : nullptr;
            log::info("SIMPLE: properties come from the fluid model '",
                      props->modelName(), "' for ", mesh.nCells(), " cells, online ",
                      ctl.propsOnline ? "yes" : "no");
        }
        if (caseDict.has("porous"))
        {
            porous = PorousZone::fromDict(mesh, caseDict.getDict("porous"));
            ctl.porous = &porous;
            for (std::size_t z = 0; z < porous.nZones(); ++z)
            {
                const PorousZone::Zone& zz = porous.zone(z);
                log::info("porous ", zz.name, " cells ", zz.cells.size(),
                          " permeability ", num(zz.invK > 0 ? 1.0 / zz.invK : 0.0),
                          " inertialResistance ", num(zz.inertial),
                          " volume ", num(porous.zoneVolume(static_cast<label>(z), mesh)));
            }
        }
        if (caseDict.has("rotatingFrame"))
        {
            mrf = MrfZone::fromDict(mesh, caseDict.getDict("rotatingFrame"));
            ctl.mrf = &mrf;
            for (std::size_t z = 0; z < mrf.nZones(); ++z)
            {
                const MrfZone::Zone& zz = mrf.zone(z);
                log::info("rotatingFrame ", zz.name, " cells ", zz.cells.size(),
                          " omega ", num(zz.omega),
                          " tipRadius ", num(mrf.tipRadius(static_cast<label>(z))),
                          " tipSpeed ", num(std::abs(zz.omega) * mrf.tipRadius(static_cast<label>(z))),
                          " volume ", num(mrf.zoneVolume(static_cast<label>(z), mesh)));
            }
        }
        if (pRgh)
        {
            grav = ctl.bodyForce;
            ctl.bodyForce = Vector::zero();
            log::info("p_rgh mode: absorbing force into p_rgh = p - force.x");
        }

        // 5.720 (K7-2): opt-in frozen-flow adjoint and Monte Carlo UQ on the
        // CONVERGED momentum row. At the SIMPLE fixed point the assembled
        // frozen system holds exactly (aDiag*U - offdiag*U = V*force
        // - V*grad(p), documented in SimpleSolver) and its viscosity enters
        // only through the laplacian, so the discrete adjoint of that linear
        // system prices dJ/dnu with the same formula the scalar-transport
        // adjoint uses. The flow answers (phi, p) stay frozen: this is the
        // derivative of the converged discrete state w.r.t. nu, verified
        // against a central difference of the frozen system itself.
        std::vector<label> objectiveCells;
        std::string objectiveComp = "x";
        const bool hasAdjoint = caseDict.has("adjoint");
        const bool hasUq = caseDict.has("uq");
        if (caseDict.has("objective"))
        {
            const Dictionary& od = caseDict.getDict("objective");
            for (const auto& k : od.keys())
                if (k != "cells" && k != "component")
                    cfFatal("SIMPLE: unknown objective key '" + k + "'");
            const std::vector<double> raw = od.getScalarList("cells");
            if (raw.empty())
                cfFatal("SIMPLE: objective cells must not be empty");
            std::vector<label> seen(static_cast<std::size_t>(mesh.nCells()), 0);
            for (double v : raw)
            {
                const double r = std::round(v);
                if (std::abs(v - r) > 1e-12 || r < 0
                    || r >= static_cast<double>(mesh.nCells()))
                    cfFatal("SIMPLE: objective cell out of range");
                const label c = static_cast<label>(r);
                if (seen[static_cast<std::size_t>(c)])
                    cfFatal("SIMPLE: duplicate objective cell");
                seen[static_cast<std::size_t>(c)] = 1;
                objectiveCells.push_back(c);
            }
            objectiveComp = od.getWordOr("component", "x");
            if (objectiveComp != "x" && objectiveComp != "y" && objectiveComp != "z")
                cfFatal("SIMPLE: objective component must be x, y or z, not '"
                        + objectiveComp + "'");
            log::info("SIMPLE: objective cells ", objectiveCells.size(),
                      " component ", objectiveComp, " (J = sum of U)",
                      hasAdjoint || hasUq ? "" : " (reported only)");
        }
        bool uqRelative = true;
        int uqSamples = 0;
        scalar uqSpread = 0.0;
        std::uint64_t uqSeed = 1;
        bool uqReportSamples = false;
        if (hasAdjoint)
        {
            const Dictionary& ad = caseDict.getDict("adjoint");
            if (!ad.keys().empty())
                cfFatal("SIMPLE: unknown adjoint key '" + ad.keys()[0] + "'");
        }
        if (hasUq)
        {
            const Dictionary& ud = caseDict.getDict("uq");
            for (const auto& k : ud.keys())
                if (k != "samples" && k != "relativeStddev" && k != "stddev"
                    && k != "seed" && k != "reportSamples")
                    cfFatal("SIMPLE: unknown uq key '" + k + "'");
            uqSamples = static_cast<int>(ud.getScalar("samples"));
            if (uqSamples < 1)
                cfFatal("SIMPLE: uq samples must be a positive integer");
            if (ud.has("relativeStddev") == ud.has("stddev"))
                cfFatal("SIMPLE: uq needs exactly one of relativeStddev or"
                        " stddev");
            uqRelative = ud.has("relativeStddev");
            uqSpread = ud.getScalar(uqRelative ? "relativeStddev" : "stddev");
            if (!(uqSpread > 0.0) || !std::isfinite(uqSpread))
                cfFatal("SIMPLE: uq spread must be positive and finite");
            if (ud.has("seed"))
            {
                const scalar sv = ud.getScalar("seed");
                if (!(sv >= 0.0) || sv != std::floor(sv))
                    cfFatal("SIMPLE: uq seed must be a non-negative integer");
                uqSeed = static_cast<std::uint64_t>(sv);
            }
            const std::string rs = ud.getWordOr("reportSamples", "false");
            if (rs == "true") uqReportSamples = true;
            else if (rs != "false")
                cfFatal("SIMPLE: uq reportSamples must be true or false");
        }
        if (hasAdjoint || hasUq)
        {
            if (objectiveCells.empty())
                cfFatal("SIMPLE: adjoint/uq needs objective { cells (..); }");
            if (turb)
                cfFatal("SIMPLE: the frozen-flow adjoint differentiates the"
                        " laminar constant-nu momentum row; a turbulence model"
                        " makes nuEff a field the solve updates");
            if (energy.model)
                cfFatal("SIMPLE: the frozen-flow adjoint does not carry the"
                        " energy equation's buoyancy and property feedback");
            if (props)
                cfFatal("SIMPLE: the frozen-flow adjoint needs the case scalar"
                        " 'nu'; a properties provider IS the viscosity");
            if (caseDict.has("porous"))
                cfFatal("SIMPLE: the frozen-flow adjoint does not carry the"
                        " porous sink");
            if (caseDict.has("rotatingFrame"))
                cfFatal("SIMPLE: the frozen-flow adjoint does not carry the"
                        " rotating-frame Coriolis term");
            bool hasForce = pRgh;
            if (caseDict.has("simple")
                && caseDict.getDict("simple").has("force"))
                hasForce = true;
            if (hasForce)
                cfFatal("SIMPLE: the frozen-flow adjoint does not carry a body"
                        " force or p_rgh hydrostatic absorption");
            if (dtTransient != 0.0)
                cfFatal("SIMPLE: the frozen-flow adjoint needs the steady"
                        " solve; simple{ dt } is a one-step transient arm");
            if (pbmCfg.enabled)
                cfFatal("SIMPLE: the frozen-flow adjoint does not carry the"
                        " population-balance transport");
        }

        const SimpleResult res = solveIncompressibleSimple(mesh, U, p, phi, nu, schemes, ctl,
                                                          turb.get(), energy.model.get());

        log::info("SIMPLE done: iterations=", res.iterations,
                  " continuity=", res.finalContinuityError,
                  " momentum=", res.finalMomentumResidual,
                  res.converged ? " (converged)" : " (NOT converged)");
        if (props)
            log::info("properties online: updates ", res.propsUpdates,
                      " moved ", res.propsMoved,
                      ctl.propsOnline ? " (online)" : " (offline: one post-solve ask)");
        if (outletPatch >= 0)
        {
            // the outlet's own statement: the level it was given, the rate that
            // actually crossed it, and how many faces were fed back through
            const polyMesh::Patch& pa
                = mesh.patches()[static_cast<std::size_t>(outletPatch)];
            scalar outFlow = 0.0;
            for (label f = pa.start; f < pa.start + pa.size; ++f)
                outFlow += phi.values()[static_cast<std::size_t>(f)];
            log::info("outlet ", pa.name, " p ",
                      num(p.internalField()[static_cast<std::size_t>(
                          mesh.owner()[static_cast<std::size_t>(pa.start)])]),
                      " flow ", num(outFlow), " backflowFaces ",
                      res.backflowFaces, " backflow (", num(backflow.x), " ",
                      num(backflow.y), " ", num(backflow.z), ")");
        }

        if (turb) app::logWallReport(*turb);
        if (pbmCfg.enabled)
        {
            pbmRes = solveSpatialPbm(mesh, phi, pbmCfg);
            log::info("pbmTransport: steps ", pbmCfg.steps, " M0 integral ",
                      num(pbmRes.volumeIntegralM0), " M1 initial ", num(pbmRes.massInitial),
                      " final ", num(pbmRes.massFinal), " massError ", num(pbmRes.massError));
        }
        if (diag.adaptive.enabled)
        {
            const scalar co = maxCourant(mesh, phi, 1.0);
            log::info("adaptiveDt: finalCo ", num(co),
                      " maxCo ", num(diag.adaptive.maxCo),
                      " suggestedDt ", num(nextAdaptiveDt(diag.adaptive, 1.0, co)));
        }
        if (diag.errorEstimate)
        {
            ErrorStats es;
            Field<scalar> src = p.internalField();
            if (diag.errorField == "U")
            {
                src = Field<scalar>(static_cast<std::size_t>(mesh.nCells()), 0.0);
                for (std::size_t c = 0; c < src.size(); ++c) src[c] = mag(U.internalField()[c]);
            }
            (void)jumpErrorIndicator(mesh, src, es);
            log::info("errorEstimate field=", diag.errorField, " mean ", num(es.mean),
                      " p95 ", num(es.p95), " max ", num(es.max));
        }
        if (diag.forceCoeffs)
        {
            for (const auto& pn : diag.forcePatches)
            {
                const ForceCoeffs fc = computeForceCoeffs(mesh, U, p, nu, turb.get(), pn,
                                                           diag.rho, diag.freestream,
                                                           diag.liftDir, diag.aRef);
                log::info("forceCoeffs patch ", pn, " Cd ", num(fc.cd), " Cl ", num(fc.cl),
                          " Fx ", num(fc.force.x), " Fy ", num(fc.force.y),
                          " Fz ", num(fc.force.z), " area ", num(fc.area));
            }
        }
        if (diag.yPlus)
        {
            const YPlusStats ys = wallYPlusStats(mesh, U, nu, turb.get());
            log::info("yPlus: faces ", ys.faces, " mean ", num(ys.mean), " max ", num(ys.max));
        }
        if (energy.model) energy.logBalance();

        scalar uMax = 0;
        for (const Vector& u : U.internalField()) uMax = std::max(uMax, mag(u));
        log::info("U max magnitude: ", uMax);
        log::info("p range: ", p.min(), " .. ", p.max());
        if (props)
        {
            const Field<scalar>& pCell = p.internalField();
            log::info(propertiesReading(*props, props->update(pCell, Field<scalar>(), 1.0e-6)));
            scalar rlo = 0.0, rhi = 0.0;
            propertyRange(props->rhoCell(), rlo, rhi);
            log::info("p dynamic range [Pa]: ",
                      num((p.max() - p.min()) * (rlo > 0.0 ? rlo : 1.0)), " at rho ",
                      num(rlo));
            if (propertiesHasThermo(*props))
                log::info(propertiesThermoReading(
                    *props, energy.model ? energy.model->fluidUpdates() : 0,
                    energy.model ? energy.model->fluidMovedCount() : 0));
        }

        // ---- 5.720 (K7-2): frozen-flow adjoint + Monte Carlo UQ ----------
        if (!objectiveCells.empty() && (hasAdjoint || hasUq))
        {
            if (!res.converged)
                cfFatal("SIMPLE: the frozen-flow adjoint needs a converged"
                        " solve");
            const int compIdx
                = objectiveComp == "x" ? 0 : objectiveComp == "y" ? 1 : 2;
            double J = 0.0;
            for (const label c : objectiveCells)
                J += U.internalField()[static_cast<std::size_t>(c)][compIdx];
            log::info("objective: cells ", objectiveCells.size(), " value ",
                      num17(J));

            // the frozen system: div(phi,U) - lap(nu,U) = -V grad(p) with the
            // CONVERGED flux and pressure. At the SIMPLE fixed point this
            // balance holds exactly (see SimpleSolver's fixed-point note), so
            // its solution is the converged velocity up to the linear
            // tolerance and its matrix is what the adjoint transposes.
            const auto& vol = mesh.cellVolumes();
            auto assembleFrozen = [&](scalar nuK)
            {
                auto eqnPtr = std::make_unique<fvMatrix>(mesh, viewOf(U), "UEqn");
                eqnPtr->schemes() = schemes;
                eqnPtr->schemes().relaxation = 1.0;
                fvm::div(*eqnPtr, phi.values(), schemes.div);
                fvm::laplacian(*eqnPtr, nuK, schemes.laplacian, -1);
                const Field<Vector> gradP = fvc::grad(p, schemes.grad);
                for (label c = 0; c < mesh.nCells(); ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    for (int k = 0; k < 3; ++k)
                        eqnPtr->addRhs(c, k, -vol[u] * gradP[u][k]);
                }
                return eqnPtr;
            };
            fvMatrix::Controls mctl{1e-10, 5000, ctl.nonOrthCorrectors, "",
                                    nullptr};
            auto solveJ = [&](scalar nuK)
            {
                auto eqn = assembleFrozen(nuK);
                const SolverReport r = eqn->solve(mctl);
                if (!r.converged)
                    cfFatal("SIMPLE: the frozen momentum system did not"
                            " converge");
                double Jk = 0.0;
                for (const label c : objectiveCells)
                    Jk += eqn->solution()[static_cast<std::size_t>(compIdx)]
                        [static_cast<std::size_t>(c)];
                return Jk;
            };

            auto baseEqn = assembleFrozen(nu);
            const SolverReport fr = baseEqn->solve(mctl);
            if (!fr.converged)
                cfFatal("SIMPLE: the frozen momentum system did not converge");
            const Field<scalar>& Uc
                = baseEqn->solution()[static_cast<std::size_t>(compIdx)];
            double uErr = 0.0, uScale = 0.0;
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                uErr = std::max(uErr, std::abs(
                    Uc[u] - U.internalField()[u][compIdx]));
                uScale = std::max(uScale,
                    std::abs(U.internalField()[u][compIdx]));
            }
            log::info("frozen: rows ", mesh.nCells(), " nnz ",
                      baseEqn->matrix(compIdx).vals().size(), " solveUError ",
                      num17(uErr / std::max(uScale, 1e-300)));

            if (hasAdjoint)
            {
                const label n = mesh.nCells();
                const SparseMatrix& A = baseEqn->matrix(compIdx);
                const SparseMatrix AT = transpose(A);
                Field<scalar> gradJ(static_cast<std::size_t>(n), 0.0);
                for (const label c : objectiveCells)
                    gradJ[static_cast<std::size_t>(c)] = 1.0;
                Field<scalar> lam(static_cast<std::size_t>(n), 0.0);
                const int restartAdj = std::max(
                    1, std::min(120, static_cast<int>(n)));
                const SolverReport ar = solveGMRES(
                    AT, gradJ, lam, mctl.tol, mctl.maxIter, restartAdj);
                if (!ar.converged)
                    cfFatal("SIMPLE: the adjoint transpose solve did not"
                            " converge");
                std::vector<double> ATl;
                AT.product(std::vector<double>(lam.begin(), lam.end()), ATl);
                double rmax = 0.0, gmax = 0.0, lmax = 0.0;
                for (label i = 0; i < n; ++i)
                {
                    const std::size_t u = static_cast<std::size_t>(i);
                    rmax = std::max(rmax, std::abs(ATl[u] - gradJ[u]));
                    gmax = std::max(gmax, std::abs(gradJ[u]));
                    lmax = std::max(lmax, std::abs(lam[u]));
                }
                // dR/dnu for the frozen row R(x,nu) = A_div x + nu*A_lap x
                // - nu*b_lap - b_p is A_lap*x - b_lap (the laplacian's own
                // static rhs carries its fixedValue boundary contribution),
                // so the sensitivity is lambda^T (b_lap - A_lap*U) -- the
                // same expression the scalar-transport adjoint prices with.
                fvMatrix dEqn(mesh, viewOf(U), "dUEqn");
                dEqn.schemes() = schemes;
                fvm::laplacian(dEqn, 1.0, schemes.laplacian, -1);
                // the SparseMatrix per component is materialised at solve
                // time (the builder flushes there), so the unit-viscosity
                // laplacian must be solved before its matrix can be read
                const SolverReport dr = dEqn.solve(mctl);
                if (!dr.converged)
                    cfFatal("SIMPLE: the adjoint unit-viscosity laplacian"
                            " matrix solve did not converge");
                std::vector<double> Uvec(static_cast<std::size_t>(n), 0.0);
                for (label c = 0; c < n; ++c)
                    Uvec[static_cast<std::size_t>(c)]
                        = U.internalField()[static_cast<std::size_t>(c)][compIdx];
                std::vector<double> lapU;
                dEqn.matrix(compIdx).product(Uvec, lapU);
                const Field<scalar>& blap = dEqn.baseRhs(compIdx);
                double sens = 0.0;
                for (label i = 0; i < n; ++i)
                {
                    const std::size_t u = static_cast<std::size_t>(i);
                    sens += lam[u] * (blap[u] - lapU[u]);
                }
                // the derivative this adjoint actually prices: a central
                // difference of the FROZEN system itself (re-assembled at
                // nu +- delta with the same frozen flux and pressure)
                const scalar dNu = std::abs(nu) * 1e-3;
                const scalar fd = (solveJ(nu + dNu) - solveJ(nu - dNu))
                                  / (2.0 * dNu);
                log::info("adjoint: rows ", n, " nnz ", A.vals().size(),
                          " converged 1 lambdaResidual ",
                          num17(rmax / std::max(1.0, gmax)), " lambdaMax ",
                          num17(lmax), " dJdNu ", num17(sens),
                          " frozenFd ", num17(fd));
            }

            if (hasUq)
            {
                UqRng rng(uqSeed);
                std::vector<double> vals;
                vals.reserve(static_cast<std::size_t>(uqSamples));
                const scalar spreadNu
                    = uqRelative ? nu * uqSpread : uqSpread;
                for (int s = 0; s < uqSamples; ++s)
                {
                    const double z = rng.normal();
                    const scalar nuK = uqRelative ? nu * (1.0 + uqSpread * z)
                                                  : nu + uqSpread * z;
                    if (!(nuK > 0.0) || !std::isfinite(nuK))
                        cfFatal("SIMPLE: uq sample viscosity is non-positive"
                                " or non-finite; reduce the spread");
                    const double Jk = solveJ(nuK);
                    vals.push_back(Jk);
                    if (uqReportSamples)
                        log::info("uq sample ", s, " z ", num17(z), " nu ",
                                  num17(nuK), " objective ", num17(Jk));
                }
                const UqStatistics st = summarizeUq(vals);
                log::info("uq: samples ", st.samples, " mean ",
                          num17(st.mean), " stddev ", num17(st.stddev),
                          " min ", num17(st.min), " p05 ", num17(st.p05),
                          " p50 ", num17(st.p50), " p95 ", num17(st.p95),
                          " max ", num17(st.max), " parameter viscosity"
                          " meanNu ", num17(nu), " stddevNu ",
                          num17(spreadNu));
            }
        }

        Field<scalar> pTrue(static_cast<std::size_t>(mesh.nCells()), 0.0);
        if (pRgh)
        {
            // see pisoFoamApp: rest, a structure-free p_rgh and a linear
            // reconstructed p are the whole statement
            const auto& centres = mesh.cellCentres();
            scalar meanPrgh = 0;
            for (const scalar& v : p.internalField()) meanPrgh += v;
            meanPrgh /= static_cast<scalar>(mesh.nCells());
            scalar prghSpread = 0, pTrueMin = 1e300, pTrueMax = -1e300;
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                prghSpread = std::max(prghSpread, std::abs(p.internalField()[u] - meanPrgh));
                pTrue[u] = p.internalField()[u] + dot(grav, centres[u]);
                pTrueMin = std::min(pTrueMin, pTrue[u]);
                pTrueMax = std::max(pTrueMax, pTrue[u]);
            }
            log::info("p_rgh: uMaxAll ", num(uMax),
                      " prghSpread ", num(prghSpread),
                      " pTrueRange ", num(pTrueMax - pTrueMin));
        }

        // 5.669 (P1-LOWMACH): energy pRgh — the hydrostatic head sits outside
        // the solved pressure; reconstruct p = p_rgh (+ force.x) + pHead.
        const Field<scalar>* pHead =
            energy.model ? energy.model->hydrostaticHead() : nullptr;
        if (pHead)
        {
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                if (!pRgh) pTrue[u] = p.internalField()[u];
                pTrue[u] += (*pHead)[u];
            }
            scalar headMin = 1e300, headMax = -1e300;
            for (const scalar& v : *pHead)
            {
                headMin = std::min(headMin, v);
                headMax = std::max(headMax, v);
            }
            log::info("energy pRgh: layers ", energy.model->hydrostaticLayers(),
                      " headRange ", num(headMax - headMin),
                      " deviatoricMax ", num(energy.model->hydrostaticResidual()));
        }

        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            const std::string vtk = od.getWordOr("vtk", "");
            if (!vtk.empty())
            {
                app::WallFields wallFields;
                Field<scalar> errorField;
                Field<scalar> yPlusDiagField;
                VtkWriter w(mesh);
                w.addCellVector("U", U.internalField());
                if (pRgh || (energy.model && energy.model->hydrostaticHead()))
                {
                    w.addCellScalar("p", pTrue);
                    w.addCellScalar("p_rgh", p.internalField());
                }
                else
                {
                    w.addCellScalar("p", p.internalField());
                }
                if (turb) app::writeTurbulence(w, *turb);
                if (turb)
                {
                    wallFields = app::computeWallFields(mesh, *turb);
                    w.addCellScalar("yPlus", wallFields.yPlus);
                    w.addCellScalar("wallShear", wallFields.wallShear);
                }
                if (diag.errorEstimate)
                {
                    ErrorStats es;
                    Field<scalar> src = p.internalField();
                    if (diag.errorField == "U")
                    {
                        src = Field<scalar>(static_cast<std::size_t>(mesh.nCells()), 0.0);
                        for (std::size_t c = 0; c < src.size(); ++c) src[c] = mag(U.internalField()[c]);
                    }
                    errorField = jumpErrorIndicator(mesh, src, es);
                    w.addCellScalar("errorIndicator", errorField);
                }
                if (diag.yPlus && !turb)
                {
                    yPlusDiagField = wallYPlusField(mesh, U, nu, nullptr);
                    w.addCellScalar("yPlus", yPlusDiagField);
                }
                if (pbmCfg.enabled && pbmRes.moments.size() == 4)
                {
                    w.addCellScalar("M0", pbmRes.moments[0]);
                    w.addCellScalar("M1", pbmRes.moments[1]);
                    w.addCellScalar("M2", pbmRes.moments[2]);
                    w.addCellScalar("M3", pbmRes.moments[3]);
                }
                if (energy.model) energy.write(w);
                w.write(vtk);
            }
        }

        return res.converged ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("simpleFoam: ", e.what());
        return 1;
    }
}
