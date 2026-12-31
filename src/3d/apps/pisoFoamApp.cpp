#include <cmath>
#include <filesystem>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Checkpoint.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/PisoSolver.h"
#include "cf/fvm/SolverDiagnostics.h"
#include "cf/fvm/MeshQualityCheck.h"
#include "cf/fvm/Acoustics.h"
#include "cf/fvm/AmgPreconditioner.h"
#include "cf/fvm/PorousZone.h"
#include "cf/fvm/MrfZone.h"
#include "cf/fvm/WedgeSource.h"
#include "FluidProperties.h"
#include "cf/fvm/CgnsWriter.h"
#include "cf/fvm/EnSightWriter.h"
#include "cf/fvm/FluentWriter.h"
#include "cf/fvm/VtkWriter.h"

#include "caseEnergy.h"
#include "caseInit.h"
#include "caseTurbulence.h"
#include "caseBoundaries.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-piso-foam <case.dict>\n";
        std::exit(2);
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        DiagnosticsConfig diag = diagnosticsFromCase(caseDict);
        if (diag.version) log::info("version: ", chflowVersion());

        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        (void)applyMeshQualityGate(mesh, meshQualityGateFromCase(caseDict));
        // The face split and the total volume are printed because a periodic
        // direction changes both: its two side patches disappear, the wrap
        // faces become internal, and the mesh must still hold exactly the box
        // volume. 5.401 (N2).
        {
            scalar volSum = 0.0;
            for (const scalar& cv : mesh.cellVolumes()) volSum += cv;
            log::info("mesh: ", mesh.nCells(), " cells, ", mesh.nFaces(), " faces (",
                      mesh.nInternalFaces(), " internal, ", mesh.nPeriodicFaces(),
                      " periodic), ", mesh.nPatches(), " patches, volume ", num(volSum));
        }

        // 5.409 (T14): a `properties {}` block makes the fluid answer for itself
        // instead of a number typed next to the mesh. Declaring both is refused:
        // the case would not know which fluid it ran. The scalar `nu` the rest of
        // this app carries (turbulence seeding, the energy equation's Prandtl
        // diffusivity) becomes the provider's own mean, so "laminar viscosity"
        // means one thing throughout the run.
        const std::unique_ptr<IProperties> props =
            loadProperties(caseDict, mesh.nCells());
        if (props && caseDict.has("nu"))
            cfFatal("piso: the case declares both 'nu' and 'properties'; a"
                    " properties provider IS the viscosity, so drop the scalar"
                    " (model constant reproduces exactly what it said)");
        const scalar nu = props ? props->nuCell()[0] : caseDict.getScalar("nu");

        // 5.482 (VARDEN): variable-density momentum is declared in piso{}.
        // Read the toggle here (word validated) so the boundary block below
        // can refuse the patch models this step does not carry.
        bool varDensity = false;
        if (caseDict.has("piso"))
        {
            const Dictionary& pd0 = caseDict.getDict("piso");
            const std::string w = pd0.getWordOr("variableDensity", "no");
            if (w == "yes" || w == "true" || w == "on") varDensity = true;
            else if (w != "no" && w != "false" && w != "off")
                cfFatal("piso: variableDensity must be yes or no, got '" + w + "'");
        }

        volVectorField U(mesh, "U");
        volScalarField p(mesh, "p");
        surfaceScalarField phi(mesh, "phi", 0.0);

        // 5.445: rotational cyclic pairs -- the same block simpleFoamApp reads:
        //   cyclic { cutA { partner cutB; axis (0 0 1); origin (0 0 0); angle 90; } }
        // The mesh refuses anything that is not a rigid bijection of the two
        // cuts; the block then writes the cyclic boundary on both patches for
        // both fields so a paired cut can never fall back to a silent wall.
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
                    log::error("piso-foam: cyclic unknown key '", k, "' in pair '",
                               name, "'");
                    std::exit(2);
                }
                const label pa = mesh.patchIdByName(name);
                const label pb = mesh.patchIdByName(cd.getWord("partner"));
                const auto ax = cd.getScalarList("axis");
                const auto oc = cd.getScalarList("origin");
                if (ax.size() != 3 || oc.size() != 3)
                {
                    log::error("piso-foam: cyclic axis/origin need three components");
                    std::exit(2);
                }
                const scalar angle = cd.getScalar("angle");
                if (angle == 0)
                {
                    log::error("piso-foam: cyclic pair '", name, "' has a zero angle");
                    std::exit(2);
                }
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

        //   patches { inlet { U (1 0 0); p zeroGradient; } ... }
        // 5.401 (N3): a side declared `type pressureOutlet` prescribes the
        // static pressure and lets the velocity go: the flow the outlet passes
        // is the flow the rest of the domain drives, which is the whole point of
        // a pressure outlet (a body force or a fixed inlet rate decides the
        // rate, the outlet decides only the level). `backflow` says what comes
        // back in when that rate reverses.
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
                    {
                        log::error("piso-foam: patch '", name, "' is cyclic; its"
                                   " boundary is carried by the cyclic block --"
                                   " remove the patches entry");
                        std::exit(2);
                    }
                }
                const Dictionary& pd = ps.getDict(name);
                if (varDensity && pd.has("totalPressure"))
                    cfFatal("piso-foam: variableDensity does not carry"
                            " totalPressure{} on patch '" + name + "': its flux"
                            " law is volumetric while the pressure Poisson"
                            " closes on mass flux here");
                const label patch = mesh.patchIdByName(name);
                const bool isOutlet
                    = mesh.patches()[static_cast<std::size_t>(patch)].type
                      == "pressureOutlet";
                // 5.540: the boundary families of caseBoundaries.h; a
                // pressureOutlet already prescribes its velocity law, and the
                // variable-density momentum closes on mass flux (a volumetric
                // massFlowInlet would be a different rate at every density).
                const std::string uTypeWord = pd.getWordOr("UType", "");
                if (isOutlet
                    && (uTypeWord == "slip" || uTypeWord == "movingWall"
                        || uTypeWord == "massFlowInlet"
                        || uTypeWord == "profile"))
                    cfFatal("piso-foam: pressureOutlet patch '" + name + "'"
                            " cannot also declare UType " + uTypeWord);
                if (varDensity && uTypeWord == "massFlowInlet")
                    cfFatal("piso-foam: variableDensity does not carry the"
                            " massFlowInlet patch '" + name + "': its rate is"
                            " volumetric while this momentum closes on mass"
                            " flux; use a fixedValue inlet with the mass rate"
                            " already divided by the density");
                if (isOutlet)
                {
                    if (varDensity)
                        cfFatal("piso-foam: variableDensity does not carry the"
                                " pressureOutlet patch '" + name + "': the"
                                " outlet's backflow model prescribes a"
                                " volumetric flux, not a mass flux; use a"
                                " fixed-p patch with UType zeroGradient");
                    if (!pd.has("p"))
                    {
                        log::error("piso-foam: patch '", name,
                                   "' is a pressureOutlet but declares no p: an"
                                   " outlet whose pressure is unknown is a"
                                   " zeroGradient face, not a pressure outlet");
                        std::exit(2);
                    }
                    if (pd.has("U"))
                    {
                        log::error("piso-foam: patch '", name,
                                   "' declares both U and the pressureOutlet"
                                     " type: an outlet prescribes the pressure"
                                       " and extrapolates the velocity, so a"
                                         " fixed U would over-determine it");
                        std::exit(2);
                    }
                    if (outletPatch >= 0)
                    {
                        log::error("piso-foam: two pressureOutlet patches ('",
                                   mesh.patches()[static_cast<std::size_t>(outletPatch)].name,
                                   "' and '", name,
                                   "'): this increment carries one backflow"
                                     " velocity, not one per outlet");
                        std::exit(2);
                    }
                    outletPatch = patch;
                    U.setPatchValue(patch, "zeroGradient", Vector::zero());
                    if (pd.has("backflow"))
                    {
                        const auto bl = pd.getScalarList("backflow");
                        if (bl.size() != 3)
                        {
                            log::error("piso-foam: backflow needs 3 values");
                            std::exit(2);
                        }
                        backflow = Vector{bl[0], bl[1], bl[2]};
                    }
                }
                else if (pd.has("backflow"))
                {
                    log::error("piso-foam: patch '", name, "' declares backflow"
                               " but is not a pressureOutlet: backflow is what"
                                 " an outlet feeds back into the domain");
                    std::exit(2);
                }
                if (!app::applyVelocityBoundaryFamily(mesh, patch, name, pd, U))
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
                // prescription of whichever field asked for it -- the same block
                // simpleFoamApp reads, so a case can move between the steady and
                // transient solver without rewriting its boundaries.
                if (pd.has("totalPressure"))
                {
                    const Dictionary& tp = pd.getDict("totalPressure");
                    for (const std::string& k : tp.keys())
                    {
                        if (k == "p0" || k == "direction") continue;
                        log::error("piso-foam: totalPressure unknown key '", k, "'");
                        std::exit(2);
                    }
                    const scalar p0 = tp.getScalar("p0");
                    if (pd.getWordOr("UType", "") == "totalPressure")
                    {
                        const auto dl = tp.getScalarList("direction");
                        if (dl.size() != 3)
                        {
                            log::error("piso-foam: totalPressure direction needs"
                                       " three components");
                            std::exit(2);
                        }
                        U.setPatchTotalPressure(patch, p0,
                                                Vector{dl[0], dl[1], dl[2]}, p);
                    }
                    if (pd.getWordOr("pType", "") == "totalPressure")
                        p.setPatchTotalPressure(patch, p0, U);
                }
            }
        }

        // 5.560 (PROFTIME): profile inlets whose velocity carries a time{}
        // factor table, re-written on the patch faces at every new time level.
        // Empty for every case that declares none, so the old path is unchanged.
        const std::vector<app::TimeProfilePatch> timeProfiles
            = app::collectTimeProfiles(mesh, caseDict);
        if (!timeProfiles.empty())
            log::info("profile time patches ", timeProfiles.size());

        // 5.401 (N1): the case's time scheme is honoured instead of being
        // overwritten. Every existing case declares `ddt Euler`, so this is the
        // same solve they always got; `backward` is the new second-order arm and
        // anything else the transient step cannot represent is refused.
        Schemes schemes = loadSchemes(caseDict);
        if (schemes.ddt.empty()) schemes.ddt = "Euler";
        if (schemes.ddt != "Euler" && schemes.ddt != "backward"
            && schemes.ddt != "CrankNicolson")
        {
            log::error("piso-foam: schemes ddt '", schemes.ddt,
                       "' is not a transient scheme: use Euler, backward or"
                       " CrankNicolson");
            std::exit(2);
        }
        log::info("time scheme: ", schemes.ddt == "backward"
                    ? "backward (2nd order)"
                    : (schemes.ddt == "CrankNicolson" ? "CrankNicolson (theta)"
                                                      : "Euler (1st order)"));

        PisoControls ctl;
        // 5.418 (W4): the AMG setup cache outlives every step, so an
        // unchanged pressure operator is set up once for the whole run.
        AmgSetupCache amgCache;

        // 5.407 (T7): the Darcy-Forchheimer zones. Outlives the solve because
        // the controls only carry a pointer; declared or not, a case without a
        // `porous` block never hands one over.
        PorousZone porous;
        // 5.444 (M1): the rotating frame, same lifetime rule as the porous zone.
        MrfZone mrf;
        scalar endTime = 1.0;
        int reportEvery = 10;
        // p_rgh mode: the dict's uniform force is the hydrostatic gravity that
        // p_rgh = p - force.x absorbs exactly. The momentum then never sees it
        // and the solved pressure carries no ramp, which is the only field the
        // patch-uniform BCs of a closed box can represent; the written p
        // restores force.x.
        Vector grav = Vector::zero();
        bool pRgh = false;
        if (caseDict.has("piso"))
        {
            const Dictionary& sd = caseDict.getDict("piso");
            ctl.dt = sd.getScalar("dt");
            endTime = sd.getScalar("endTime");
            ctl.correctors = static_cast<int>(sd.getScalarOr("correctors", ctl.correctors));
            ctl.continuityTol = sd.getScalarOr("continuityTol", ctl.continuityTol);
            ctl.linearTol = sd.getScalarOr("linearTol", ctl.linearTol);
            ctl.linearMaxIter = static_cast<int>(sd.getScalarOr("linearMaxIter", ctl.linearMaxIter));
            ctl.nonOrthCorrectors =
                static_cast<int>(sd.getScalarOr("nonOrthCorrectors", ctl.nonOrthCorrectors));
            // 5.418 (W4): opt-in pressure linear solver; unknown words die
            // here at parse time, before any assembly.
            ctl.linearSolver = sd.getWordOr("linearSolver", "");
            checkLinearSolverWord(ctl.linearSolver, "piso");
            // 5.678 (K3): theta weight for a CrankNicolson momentum scheme.
            ctl.cnTheta = sd.getScalarOr("cnTheta", ctl.cnTheta);
            if (!(ctl.cnTheta >= 0.5 && ctl.cnTheta <= 1.0))
                cfFatal("piso: cnTheta must lie in [0.5, 1.0] (0.5 is pure"
                        " Crank-Nicolson, 1.0 is backward Euler)");
            // FL2 (parked wip-amg, merged): see simpleFoamApp; same rule,
            // same refusals.
            ctl.amgReuseTol = sd.getScalarOr("amgReuseTol", ctl.amgReuseTol);
            checkAmgReuseTol(ctl.amgReuseTol, ctl.linearSolver, "piso");
            if (ctl.linearSolver == "amg")
            {
                ctl.amgCache = &amgCache;
                amgCache.reuseTol = ctl.amgReuseTol;
            }
            loadDualTime(sd, ctl);   // 5.413 (T9): absent block -> the plain step
            reportEvery = static_cast<int>(sd.getScalarOr("reportEvery", reportEvery));
            pRgh = sd.getWordOr("pRgh", "false") == "true";
            if (sd.has("force"))
            {
                const auto f = sd.getScalarList("force");
                ctl.bodyForce = Vector{f[0], f[1], f[2]};
            }
        }
        else
        {
            cfFatal("piso: case needs a piso { dt; endTime; ... } block");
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
        if (props)
        {
            ctl.props = props.get();
            // 5.415 (W3): online by default -- the provider is re-asked at the
            // start of every step, at the pressure (and temperature) the run
            // has reached.
            ctl.propsOnline = propertiesOnline(caseDict);
            log::info("piso: properties come from the fluid model '",
                      props->modelName(), "' for ", mesh.nCells(), " cells, nu "
                      "mean ", num(props->nuCell()[0]), ", online ",
                      ctl.propsOnline ? "yes" : "no");
        }
        // 5.482 (VARDEN): variable-density momentum and EOS density coupling.
        IDensityFromPressure* densityEos = nullptr;
        if (varDensity)
        {
            if (pRgh)
                cfFatal("piso: variableDensity needs the full absolute pressure"
                        " p [Pa]; pRgh absorbs a uniform force into p_rgh ="
                        " p - force.x, which is a kinematic potential and"
                        " cannot seed the EOS -- drop pRgh (declare force"
                        " inside piso{} and seed initial p)");
            if (!props)
                cfFatal("piso: variableDensity needs a properties{} provider for"
                        " the EOS density and viscosity; the case declares none");
            if (!ctl.propsOnline)
                cfFatal("piso: variableDensity re-prices the density from the"
                        " pressure every step, so properties must stay online"
                        " (online yes, the default); online no was declared");
            densityEos = dynamic_cast<IDensityFromPressure*>(props.get());
            if (!densityEos)
                cfFatal("piso: the properties provider '" + props->modelName()
                        + "' has no EOS density hook; variableDensity carries"
                          " model constant (density fixed) and liveFlash"
                          " (density from the flash at each cell's pressure)");
            ctl.densityEos = densityEos;
            ctl.props = props.get();
            ctl.propsOnline = true;
            log::info("piso: variable-density momentum on (provider '",
                      props->modelName(), "', density model '",
                      densityEos->densityName(), "'); p is absolute Pa and rho"
                      " is re-priced from it each step");
        }
        if (pRgh)
        {
            grav = ctl.bodyForce;
            ctl.bodyForce = Vector::zero();
            log::info("p_rgh mode: absorbing force (", num(grav.x), " ",
                      num(grav.y), " ", num(grav.z),
                      ") into p_rgh = p - force.x");
        }

        // 5.415 (T11): the axisymmetric wedge source. The geometric 1/r terms
        // depend on the velocity they correct, so the app re-assembles them
        // from the current field before every step -- the same per-step
        // refresh the surface-tension force uses -- and hands them over on the
        // momentum force and the pressure-equation source hooks. A case
        // without the block never enters this branch.
        const WedgeSource wedge = WedgeSource::fromDict(caseDict);
        Field<Vector> wedgeForce;
        Field<scalar> wedgeCont;
        if (varDensity && wedge.active())
            cfFatal("piso: variableDensity does not carry the axisymmetric wedge"
                    " source: its 1/r momentum and continuity terms have not"
                    " been priced with rho; drop axisymmetric{} or"
                    " variableDensity");
        if (wedge.active())
        {
            log::info("axisymmetric wedge source: origin (", num(wedge.origin().x), " ",
                      num(wedge.origin().y), " ", num(wedge.origin().z),
                      ") axis (", num(wedge.axis().x), " ", num(wedge.axis().y), " ",
                      num(wedge.axis().z), ")");
        }

        phi.correctBoundaryFlux(U);
        app::seedInitialVelocity(caseDict, mesh, U, phi);
        app::seedInitialPressure(caseDict, mesh, p);
        // The model transports k and the dissipation variable with phi and the
        // current U, so it is created once the initial flux exists.
        const std::unique_ptr<RansModel> turb =
            app::makeTurbulence(caseDict, mesh, U, phi, nu, schemes);

        // The energy equation reads the flux the coupling closes and, through
        // the turbulence model, the eddy viscosity and strain rate, so it is
        // built once both exist.
        // 5.480 (PVT3D): the same liveFlash provider also prices the energy
        // equation's rho/cp/kappa/beta when it carries a thermo{} block.
        IEnergyFluid* efluid = (props && propertiesHasThermo(*props))
                                   ? dynamic_cast<IEnergyFluid*>(props.get())
                                   : nullptr;
        app::CaseEnergy energy = app::makeEnergy(
            caseDict, mesh, phi, nu, schemes, turb.get(), efluid,
            propertiesOnline(caseDict));
        // 5.415 (W3): the temperature the energy equation solves is what the
        // fluid is asked about; a case with no energy equation asks about
        // pressure alone, exactly as before.
        if (ctl.props && energy.model) ctl.temperature = energy.model->temperatureField();

        // 5.676 (K6): optional checkpoint/restart block, same grammar as the
        // eulerEuler app:
        //   checkpoint { prefix "cp"; every 10; restartFrom "cp_000005.chk"; }
        // prefix writes <prefix>_<step:06>.chk at every `every`-th committed
        // step and at the final step; restartFrom restores U, p, the face flux
        // phi, T (energy cases), k/dissipation (RANS cases), the backward-scheme
        // history, adaptiveDt, t and the step counter.
        std::string cpPrefix, cpRestart;
        long long cpEvery = 1;
        long long cpBase = 0;
        if (caseDict.has("checkpoint"))
        {
            const Dictionary& cpd = caseDict.getDict("checkpoint");
            for (const std::string& k : cpd.keys())
            {
                if (k != "prefix" && k != "every" && k != "restartFrom")
                    cfFatal("piso checkpoint: unknown key '" + k + "'");
            }
            cpPrefix = cpd.getWordOr("prefix", "");
            cpRestart = cpd.getWordOr("restartFrom", "");
            if (cpd.has("every"))
            {
                const scalar ev = cpd.getScalar("every");
                if (!(ev >= 1.0) || ev != std::floor(ev))
                    cfFatal("piso checkpoint: every must be a positive integer");
                cpEvery = static_cast<long long>(ev);
            }
            if (cpd.has("every") && cpPrefix.empty())
                cfFatal("piso checkpoint: every requires prefix");
            if (cpPrefix.empty() && cpRestart.empty())
                cfFatal("piso checkpoint: needs prefix or restartFrom");
        }
        const std::string cpTurbName =
            turb ? (turb->transportsK() ? turb->dissipationName() : "noK") : "off";
        if (turb && (turb->auxField() != nullptr || !turb->extraAuxFields().empty()))
        {
            if (!cpPrefix.empty() || !cpRestart.empty())
                cfFatal("piso checkpoint: turbulence model '" + turb->name()
                        + "' carries transported aux fields that the checkpoint"
                          " does not save; drop checkpoint or use a two-equation"
                          " k/dissipation model");
        }
        const bool cpEnergy = energy.model != nullptr;

        const AcousticConfig acousticCfg = acousticsFromCase(caseDict);
        AcousticSampler acoustics(acousticCfg, mesh);
        scalar t = 0;
        int step = 0, maxCorrectors = 0, maxBackflow = 0, bdfSteps = 0;
        scalar worstContinuity = 0;
        PisoStepResult res;
        long propsUpdates = 0;
        label propsMovedLast = 0;
        long densityUpdates = 0;
        label densityMovedLast = 0;

        // 5.401 (N1): the third time level BDF2 needs. `levelOld` is U as the
        // step being taken starts from (the solver reads it itself), so the
        // history the controls carry is the level before that one, plus the step
        // that separated the two. The first iteration has no such level, which is
        // exactly the Euler start-up the scheme wants.
        Field<Vector> levelBeforeOld;
        scalar dtPrev = 0.0;
        scalar adaptiveDt = ctl.dt;
        if (!cpRestart.empty())
        {
            const Checkpoint cp = Checkpoint::read(cpRestart);
            if (cp.metaString("dimension") != "3")
                cfFatal("piso checkpoint: expected a 3D checkpoint, got '"
                        + cp.metaString("dimension") + "'");
            if (cp.integer("nCells") != mesh.nCells()
                || cp.integer("nFaces") != mesh.nFaces())
                cfFatal("piso checkpoint: mesh mismatch (file "
                        + std::to_string(cp.integer("nCells")) + " cells / "
                        + std::to_string(cp.integer("nFaces")) + " faces, case "
                        + std::to_string(mesh.nCells()) + " / "
                        + std::to_string(mesh.nFaces()) + ")");
            if (cp.metaString("ddt") != schemes.ddt)
                cfFatal("piso checkpoint: ddt scheme mismatch (file '"
                        + cp.metaString("ddt") + "', case '" + schemes.ddt + "')");
            if ((cp.metaStringOr("energy", "off") == "on") != cpEnergy)
                cfFatal("piso checkpoint: energy model mismatch (file '"
                        + cp.metaStringOr("energy", "off") + "', case '"
                        + (cpEnergy ? "on" : "off") + "')");
            if (cp.metaStringOr("turbulence", "off") != cpTurbName)
                cfFatal("piso checkpoint: turbulence mismatch (file '"
                        + cp.metaStringOr("turbulence", "off") + "', case '"
                        + cpTurbName + "')");
            const std::size_t nC = static_cast<std::size_t>(mesh.nCells());
            const auto scalarFromCp = [&](const char* name) {
                std::vector<double> v = cp.scalarArray(name);
                if (v.size() != nC)
                    cfFatal(std::string("piso checkpoint: array '") + name
                            + "' has " + std::to_string(v.size())
                            + " entries, expected " + std::to_string(nC));
                return Field<scalar>(v.begin(), v.end());
            };
            std::vector<Vector> uv = cp.vectorArray("U");
            if (uv.size() != nC)
                cfFatal("piso checkpoint: array 'U' has "
                        + std::to_string(uv.size()) + " entries, expected "
                        + std::to_string(nC));
            U.internalField() = Field<Vector>(uv.begin(), uv.end());
            p.internalField() = scalarFromCp("p");
            std::vector<double> ph = cp.scalarArray("phi");
            if (ph.size() != static_cast<std::size_t>(mesh.nFaces()))
                cfFatal("piso checkpoint: array 'phi' has "
                        + std::to_string(ph.size()) + " entries, expected "
                        + std::to_string(mesh.nFaces()));
            phi.values() = Field<scalar>(ph.begin(), ph.end());
            if (cpEnergy)
                energy.model->temperature().internalField() = scalarFromCp("T");
            if (turb)
                turb->restoreTransportedFields(scalarFromCp("k"),
                                               scalarFromCp("dissipation"),
                                               scalarFromCp("nut"));
            t = cp.number("time");
            cpBase = cp.integer("step");
            if (cpBase < 0 || !(t >= 0.0))
                cfFatal("piso checkpoint: invalid time/step in restart file");
            step = static_cast<int>(cpBase);
            adaptiveDt = cp.numberOr("adaptiveDt", adaptiveDt);
            if (schemes.ddt == "backward")
            {
                if (cp.hasArray("UPrevOld"))
                {
                    std::vector<Vector> pv = cp.vectorArray("UPrevOld");
                    if (pv.size() != nC)
                        cfFatal("piso checkpoint: array 'UPrevOld' size mismatch");
                    levelBeforeOld = Field<Vector>(pv.begin(), pv.end());
                    dtPrev = cp.numberOr("dtPrev", ctl.dt);
                }
                else if (cpBase > 1)
                {
                    cfFatal("piso checkpoint: backward scheme needs the"
                            " UPrevOld history, which the file does not carry");
                }
            }
            log::info("piso: restarted from ", cpRestart, " at step ", cpBase,
                      " t ", num(t));
        }
        const auto writeCheckpoint = [&](long long stepNo)
        {
            if (cpPrefix.empty()) return;
            Checkpoint cp;
            cp.setMeta("dimension", "3");
            cp.setInteger("nCells", mesh.nCells());
            cp.setInteger("nFaces", mesh.nFaces());
            cp.setInteger("step", stepNo);
            cp.setNumber("time", t);
            cp.setMeta("ddt", schemes.ddt);
            cp.setMeta("energy", cpEnergy ? "on" : "off");
            cp.setMeta("turbulence", cpTurbName);
            cp.addVector("U", U.internalField());
            cp.addScalar("p", p.internalField());
            cp.addScalar("phi", phi.values());
            if (cpEnergy) cp.addScalar("T", energy.model->temperature().internalField());
            if (turb)
            {
                cp.addScalar("k", turb->kField().internalField());
                cp.addScalar("dissipation", turb->dissipationField().internalField());
                cp.addScalar("nut", turb->nutField());
            }
            if (schemes.ddt == "backward" && !levelBeforeOld.empty())
            {
                cp.addVector("UPrevOld", levelBeforeOld);
                cp.setNumber("dtPrev", dtPrev);
            }
            cp.setNumber("adaptiveDt", adaptiveDt);
            std::ostringstream name;
            name << cpPrefix << '_' << std::setw(6) << std::setfill('0') << stepNo
                 << ".chk";
            cp.write(name.str());
            log::info("piso: checkpoint wrote ", name.str(), " step ", stepNo,
                      " t ", num(t));
        };
        scalar nextOutput = diag.outputTime ? diag.outputInterval : 0.0;
        label outputIndex = 0;
        const label nCellOut = mesh.nCells();
        while (t < endTime - 1e-12 * std::max(1.0, endTime))
        {
            const scalar dt = std::min(adaptiveDt, endTime - t);
            PisoControls stepCtl = ctl;
            stepCtl.dt = dt;
            const Field<Vector> levelOld = U.internalField();
            // 5.412 (T12): counted (and handed over) only when the momentum
            // really runs backward - ddtExceptions { U Euler; } keeps the level in
            // the app but the solver takes the first-order step, and the report
            // must follow the solver, not the declaration.
            if (!levelBeforeOld.empty() && schemes.ddtFor("U") == "backward")
            {
                stepCtl.uTimeOldOld = &levelBeforeOld;
                stepCtl.dtPrev = dtPrev;
                ++bdfSteps;
            }
            if (outletPatch >= 0)
            {
                stepCtl.backflowPatch = outletPatch;
                stepCtl.backflowVelocity = backflow;
            }
            if (wedge.active())
            {
                wedge.momentumForce(mesh, U, nu, schemes, wedgeForce);
                wedge.continuitySource(mesh, U.internalField(), wedgeCont);
                stepCtl.cellForce = &wedgeForce;
                stepCtl.continuitySource = &wedgeCont;
            }
            // 5.560 (PROFTIME): the new time level's boundary velocity is
            // spatial(coord) * factor(t + dt), written before the step solves.
            if (!timeProfiles.empty())
                app::applyTimeProfiles(timeProfiles, mesh, U, t + dt);
            res = solveTransientIncompressiblePiso(mesh, U, p, phi, nu, schemes, stepCtl,
                                                   turb.get(), energy.model.get());
            levelBeforeOld = levelOld;
            dtPrev = dt;
            t += dt;
            if (acousticCfg.enabled) acoustics.sample(t, p, U);
            if (diag.adaptive.enabled)
            {
                const scalar co = maxCourant(mesh, phi, dt);
                const scalar dtOld = adaptiveDt;
                adaptiveDt = nextAdaptiveDt(diag.adaptive, adaptiveDt, co);
                if (step < 5 || std::abs(adaptiveDt - dtOld) > 1e-12 * adaptiveDt)
                    log::info("adaptiveDt: step ", step, " t ", num(t), " co ", num(co),
                              " dt ", num(dt), " nextDt ", num(adaptiveDt));
            }
            if (diag.forceCoeffs)
            {
                for (const auto& pn : diag.forcePatches)
                {
                    const ForceCoeffs fc = computeForceCoeffs(mesh, U, p, nu, turb.get(), pn,
                                                               diag.rho, diag.freestream,
                                                               diag.liftDir, diag.aRef);
                    diag.forceAccum += fc.force * dt;
                }
                diag.timeAccum += dt;
                diag.samples += 1;
            }
            if (diag.outputTime && t >= nextOutput - 1e-12 * std::max(1.0, nextOutput))
            {
                try { std::filesystem::create_directories(diag.outputDir); }
                catch (const std::exception& e)
                { cfFatal(std::string("outputTime: cannot create directory: ") + e.what()); }
                std::ostringstream os;
                os << diag.outputDir << "/t_" << std::setw(6) << std::setfill('0')
                   << outputIndex++ << ".vtu";
                app::WallFields wallFields;
                VtkWriter w(mesh);
                w.addCellVector("U", U.internalField());
                w.addCellScalar("p", p.internalField());
                if (turb)
                {
                    if (turb->dissipationName() != "none") app::writeTurbulence(w, *turb);
                    wallFields = app::computeWallFields(mesh, *turb);
                    w.addCellScalar("yPlus", wallFields.yPlus);
                    w.addCellScalar("wallShear", wallFields.wallShear);
                }
                w.write(os.str());
                nextOutput += diag.outputInterval;
            }
            ++step;
            if (!cpPrefix.empty()
                && (step % cpEvery == 0 || t >= endTime - 1e-12 * std::max(1.0, endTime)))
                writeCheckpoint(step);
            if (!timeProfiles.empty())
            {
                for (const app::TimeProfilePatch& tp : timeProfiles)
                {
                    const auto& mp = mesh.patches()[static_cast<std::size_t>(tp.patch)];
                    scalar flux = 0.0;
                    for (label f = mp.start; f < mp.start + mp.size; ++f)
                        flux += phi.values()[static_cast<std::size_t>(f)];
                    log::info("profile time-step ", tp.name, " t ", num(t),
                              " factor ", num(app::profileTimeFactor(tp.spec, t)),
                              " flux ", num(flux));
                }
            }
            propsUpdates += res.propsUpdates;
            propsMovedLast = res.propsMoved;
            densityUpdates += res.densityUpdates;
            densityMovedLast = res.densityMoved;
            maxCorrectors = std::max(maxCorrectors, res.correctorsUsed);
            maxBackflow = std::max(maxBackflow, res.backflowFaces);
            worstContinuity = std::max(worstContinuity, res.continuityError);

            if (step % reportEvery == 0 || t >= endTime - 1e-12 * endTime)
            {
                scalar uMax = 0;
                for (const Vector& u : U.internalField()) uMax = std::max(uMax, u.x);
                log::info("t ", num(t), " uMax ", num(uMax),
                          " cont ", num(res.continuityError),
                          " correctors ", res.correctorsUsed);
                if (energy.model)
                {
                    const volScalarField& T = energy.temperature();
                    log::info("energy t ", num(t), " Tmin ", num(T.min()),
                              " Tmax ", num(T.max()));
                }
            }
        }

        if (ctl.linearSolver == "amg")
        {
            log::info("amg: setups total ", amgCache.setups,
                      " reuses ", amgCache.reuses);
            // FL2 (W4): see simpleSolver -- reported, not asserted from outside.
            if (amgCache.reuseTol > 0)
                log::info("amg: refreshes ", amgCache.refreshes, " tol ", amgCache.reuseTol,
                          " setupWall ", amgCache.setupSeconds, " solveWall ",
                          amgCache.cycleSeconds, " cgSolves ", amgCache.solves);
        }

        // final profile on the first x-column: the checker compares it against
        // the analytic parabola
        const auto& cc = mesh.cellCentres();
        scalar x0 = 1e300;
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            x0 = std::min(x0, cc[static_cast<std::size_t>(c)].x);
        }
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (std::abs(cc[u].x - x0) <= 1e-9 * std::max(1.0, std::abs(x0)))
            {
                log::info("profile y ", num(cc[u].y), " u ", num(U.internalField()[u].x));
            }
        }

        // The last step corrected the turbulence at the start of the step, so
        // evaluate it once more against the final velocity: the wall report and
        // the vtu then describe the field the run ended with.
        if (turb) turb->correctTurbulence(ctl.dt);
        if (turb) app::logWallReport(*turb);
        if (energy.model) energy.logBalance();

        // 5.413 (T9): the inner iteration is only worth having if the run says
        // whether it converged. A step that spent maxInner passes and still moved
        // is reported as not converged rather than quietly accepted.
        if (ctl.dual.on)
            log::info("dual time: inner passes ", res.innerIterations,
                      " defect ", res.dualDefect,
                      res.dualConverged ? "" : " NOT CONVERGED (raise maxInner or"
                                               " loosen innerTol)");

        // 5.401 (N1): how much of the run really ran on three time levels. A
        // backward case that never carried the history would otherwise report
        // its scheme without ever using it.
        if (schemes.ddt == "backward")
            log::info("time scheme backward: BDF2 steps ", bdfSteps,
                      " of ", step, " (the first step is Euler by construction)");

        // 5.412 (T12): the same honesty check for the equations this app also
        // time-marches. Printed for either global word, because ddtExceptions can
        // put one field on backward inside an Euler run (or the reverse), and the
        // count is what proves which of them actually carried three levels.
        if (energy.model)
            log::info("time scheme T ", schemes.ddtFor("T"), ": quadratic ",
                      energy.model->thermalQuadraticSteps(), " of ",
                      energy.model->thermalSteps(),
                      " (quadratic > 0 only when the app fed the solver the level"
                        " two steps back)");
        if (turb)
        {
            for (const char* f : {"k", "epsilon", "omega", "gamma"})
            {
                if (turb->advancedSteps(f) <= 0) continue;
                log::info("time scheme ", f, " ", schemes.ddtFor(f), ": quadratic ",
                          turb->quadraticSteps(f), " of ", turb->advancedSteps(f));
            }
        }
        if (outletPatch >= 0)
        {
            // the outlet's own statement: the level it was given, the rate that
            // actually crossed it, and whether anything came back
            const polyMesh::Patch& pa
                = mesh.patches()[static_cast<std::size_t>(outletPatch)];
            scalar outFlow = 0.0;
            for (label f = pa.start; f < pa.start + pa.size; ++f)
                outFlow += phi.values()[static_cast<std::size_t>(f)];
            log::info("outlet ", pa.name, " p ",
                      num(p.internalField()[static_cast<std::size_t>(
                          mesh.owner()[static_cast<std::size_t>(pa.start)])]),
                      " flow ", num(outFlow), " backflowFaces ", maxBackflow,
                      " backflow (", num(backflow.x), " ", num(backflow.y), " ",
                      num(backflow.z), ")");
        }
        // 5.407 (T7): SIMPLE prints the pressure span and a porous-zone anchor
        // is a pressure span -- the drop across the slab IS the answer.
        log::info("p range: ", num(p.min()), " .. ", num(p.max()));
        if (props)
        {
            if (varDensity)
            {
                // 5.482: p is already absolute Pa and rho was priced by the EOS
                // at the solved state of the last step; re-interpreting p as a
                // kinematic field (the update below) would corrupt the state.
                log::info(propertiesReading(*props, densityMovedLast));
                scalar rlo = 0.0, rhi = 0.0;
                propertyRange(props->rhoCell(), rlo, rhi);
                const Field<scalar>& slope = densityEos->drhoDpCell();
                scalar slo = 0.0, shi = 0.0;
                if (!slope.empty())
                {
                    slo = slope[0];
                    shi = slope[0];
                    for (std::size_t i = 1; i < slope.size(); ++i)
                    {
                        slo = std::min(slo, slope[i]);
                        shi = std::max(shi, slope[i]);
                    }
                }
                log::info("variable density: model ",
                          densityEos->densityName(),
                          " updates ", densityUpdates, " moved ", densityMovedLast,
                          " rho ", num(rlo), " .. ", num(rhi), " [kg/m3] p ",
                          num(p.min()), " .. ", num(p.max()), " [Pa] psi ",
                          num(slo), " .. ", num(shi), " [kg/(m3 Pa)]");
                if (propertiesHasThermo(*props))
                    log::info(propertiesThermoReading(
                        *props, energy.model ? energy.model->fluidUpdates() : 0,
                        energy.model ? energy.model->fluidMovedCount() : 0));
            }
            else
            {
                // The state the flow actually reached, re-asked of the fluid: the
                // count is the honest answer to "was a constant viscosity safe here".
                const label moved = props->update(p.internalField(), Field<scalar>(), 1.0e-6);
                log::info(propertiesReading(*props, moved));
                scalar rlo = 0.0, rhi = 0.0;
                propertyRange(props->rhoCell(), rlo, rhi);
                // The kinematic solve carries m2/s2; rho is what the user needs it in.
                log::info("p dynamic range [Pa]: ",
                          num((p.max() - p.min()) * (rlo > 0.0 ? rlo : 1.0)), " at rho ",
                          num(rlo));
                if (propertiesHasThermo(*props))
                    log::info(propertiesThermoReading(
                        *props, energy.model ? energy.model->fluidUpdates() : 0,
                        energy.model ? energy.model->fluidMovedCount() : 0));
            }
        }
        if (props && !varDensity)
            log::info("properties online: updates ", propsUpdates,
                      " moved ", propsMovedLast,
                      ctl.propsOnline ? " (online)" : " (offline: one post-solve ask)");
        log::info("piso done: steps ", step, " endTime ", num(t),
                  " maxCorrectors ", maxCorrectors,
                  " worstContinuity ", num(worstContinuity));

        Field<scalar> pTrue(static_cast<std::size_t>(mesh.nCells()), 0.0);
        if (pRgh)
        {
            // the solved field is p_rgh; the written p restores force.x. The
            // report is the whole p_rgh statement in three numbers: the box
            // stays at rest, p_rgh carries no structure, and the reconstructed
            // p is exactly the linear potential over the cell centres.
            const auto& centres = mesh.cellCentres();
            scalar meanPrgh = 0;
            for (const scalar& v : p.internalField()) meanPrgh += v;
            meanPrgh /= static_cast<scalar>(mesh.nCells());
            scalar uMaxAll = 0, prghSpread = 0, pTrueMin = 1e300, pTrueMax = -1e300;
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                uMaxAll = std::max(uMaxAll, mag(U.internalField()[u]));
                prghSpread = std::max(prghSpread, std::abs(p.internalField()[u] - meanPrgh));
                pTrue[u] = p.internalField()[u] + dot(grav, centres[u]);
                pTrueMin = std::min(pTrueMin, pTrue[u]);
                pTrueMax = std::max(pTrueMax, pTrue[u]);
            }
            log::info("p_rgh: uMaxAll ", num(uMaxAll),
                      " prghSpread ", num(prghSpread),
                      " pTrueRange ", num(pTrueMax - pTrueMin));
        }

        // 5.669 (P1-LOWMACH): the energy pRgh formulation leaves the
        // hydrostatic head outside the solved pressure; reconstruct
        // p = p_rgh (+ force.x if the solver owns a uniform force) + pHead.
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

        if (acousticCfg.enabled)
        {
            const AcousticSummary as = acoustics.finish();
            log::info("acoustics: samples ", as.samples, " fwhRms ", num(as.fwhRms),
                      " quadRms ", num(as.quadRms), " broadbandSPL ", num(as.broadbandSpl),
                      " peakFreq ", num(as.peakFreq), " output ", acousticCfg.outputDir);
        }
        if (diag.adaptive.enabled)
            log::info("adaptiveDt: final dt ", num(adaptiveDt), " maxCo ", num(diag.adaptive.maxCo));
        if (diag.forceCoeffs)
        {
            const scalar dynT = 0.5 * diag.rho * mag(diag.freestream) * mag(diag.freestream) * diag.aRef;
            const Vector avgF = diag.timeAccum > 0 ? diag.forceAccum / diag.timeAccum : Vector{0, 0, 0};
            const Vector uHat = mag(diag.freestream) > 0 ? diag.freestream / mag(diag.freestream) : Vector{1, 0, 0};
            const Vector lHat = mag(diag.liftDir) > 0 ? diag.liftDir / mag(diag.liftDir) : Vector{0, 1, 0};
            if (dynT > 0)
                log::info("forceCoeffs: timeAvg samples ", diag.samples, " time ", num(diag.timeAccum),
                          " Cd ", num(dot(avgF, uHat) / dynT), " Cl ", num(dot(avgF, lHat) / dynT));
            for (const auto& pn : diag.forcePatches)
            {
                const ForceCoeffs fc = computeForceCoeffs(mesh, U, p, nu, turb.get(), pn,
                                                           diag.rho, diag.freestream,
                                                           diag.liftDir, diag.aRef);
                log::info("forceCoeffs patch ", pn, " final Cd ", num(fc.cd), " Cl ", num(fc.cl),
                          " Fx ", num(fc.force.x), " Fy ", num(fc.force.y),
                          " Fz ", num(fc.force.z), " area ", num(fc.area));
            }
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
        if (diag.yPlus)
        {
            const YPlusStats ys = wallYPlusStats(mesh, U, nu, turb.get());
            log::info("yPlus: faces ", ys.faces, " mean ", num(ys.mean), " max ", num(ys.max));
        }

        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            const std::string vtk = od.getWordOr("vtk", "");
            const std::string cgns = od.getWordOr("cgns", "");
            const std::string ensight = od.getWordOr("ensight", "");
            const std::string fluent = od.getWordOr("fluent", "");
            if (!vtk.empty() || !cgns.empty() || !ensight.empty() || !fluent.empty())
            {
                // 5.482: the EOS density the variable-density step ran on, so a
                // checker compares it against the pressure field it was priced
                // from rather than against a declared constant.
                Field<scalar> muOut(static_cast<std::size_t>(mesh.nCells()), 0.0);
                if (varDensity && props)
                {
                    for (std::size_t c = 0; c < muOut.size(); ++c)
                        muOut[c] = props->rhoCell()[c] * props->nuCell()[c];
                }
                app::WallFields wallFields;
                Field<scalar> errorField;
                Field<scalar> yPlusDiagField;
                const auto addFields = [&](auto& w) {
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
                    if (varDensity && props)
                        w.addCellScalar("rho", props->rhoCell());
                    if (varDensity && props)
                        w.addCellScalar("mu", muOut);
                    // Only write turbulence fields the model actually transports:
                    // the laminar model (explicit `model laminar`) owns no k, no
                    // dissipation variable and a nut that stays identically zero,
                    // so writing it would be a zero placeholder for a field the
                    // solver never built. dissipationName() == "none" is that
                    // model's marker; every other model carries k, its dissipation
                    // variable and nut for real.
                    if (turb && turb->dissipationName() != "none")
                        app::writeTurbulence(w, *turb);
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
                    if (energy.model) energy.write(w);
                };
                if (!vtk.empty())
                {
                    VtkWriter w(mesh);
                    addFields(w);
                    w.write(vtk);
                }
                if (!cgns.empty())
                {
                    CgnsWriter w(mesh);
                    addFields(w);
                    w.write(cgns);
                }
                if (!ensight.empty())
                {
                    EnSightWriter w(mesh);
                    addFields(w);
                    w.write(ensight);
                }
                if (!fluent.empty())
                {
                    FluentWriter w(mesh);
                    addFields(w);
                    w.write(fluent);
                }
            }
        }

        return std::isfinite(worstContinuity) ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("pisoFoam: ", e.what());
        return 1;
    }
}
