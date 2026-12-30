#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/SimpleSolver.h"
#include "cf/fvm/SolverDiagnostics.h"
#include "cf/fvm/SpatialPbm.h"
#include "cf/fvm/MeshQualityCheck.h"
#include "cf/fvm/PorousZone.h"
#include "cf/fvm/MrfZone.h"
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
