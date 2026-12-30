// chflow-coupled-1d3d-transient: a transient 1D pipe network with one 3D
// detailed region embedded in it. The region is a `coupledResistance` pipe on
// the 1D side and a SIMPLE block on the 3D side; inside every time step the two
// exchange rate-for-drop until the drop the network charges is the drop the
// block reports at the rate that step delivers.
//
// Every step is logged with its own state, so a regression can check the
// interface at each time level rather than only at the end: the ramp the two
// solvers produce together is the result, not a number the case was given.
#include "LivePhases.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

#include "cf/1d/Transient.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/coupling/CoupledNetwork.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/VtkWriter.h"

using namespace cf;
using namespace cf::coupling;

namespace
{
// log::info() stringifies with ostringstream defaults (6 digits); the checker
// asserts cross-solver identities, so emit every reported number in full.
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

// simpleFoam reads its own simple{} block and no other app needs these keys,
// so the coupling app parses its own copy rather than a shared loader.
SimpleControls loadSimple(const Dictionary& d)
{
    SimpleControls ctl;
    if (!d.has("simple")) return ctl;
    const Dictionary& sd = d.getDict("simple");
    ctl.maxIterations = static_cast<int>(sd.getScalarOr("maxIterations", ctl.maxIterations));
    ctl.continuityTol = sd.getScalarOr("continuityTol", ctl.continuityTol);
    ctl.pcorrTol = sd.getScalarOr("pcorrTol", ctl.pcorrTol);
    ctl.momentumTol = sd.getScalarOr("momentumTol", ctl.momentumTol);
    ctl.linearTol = sd.getScalarOr("linearTol", ctl.linearTol);
    ctl.linearMaxIter = static_cast<int>(sd.getScalarOr("linearMaxIter", ctl.linearMaxIter));
    ctl.nonOrthCorrectors = static_cast<int>(sd.getScalarOr("nonOrthCorrectors", ctl.nonOrthCorrectors));
    ctl.relaxU = sd.getScalarOr("relaxU", ctl.relaxU);
    ctl.relaxP = sd.getScalarOr("relaxP", ctl.relaxP);
    ctl.pRelaxStart = sd.getScalarOr("pRelaxStart", ctl.pRelaxStart);
    return ctl;
}

/// Write only the fields the solver actually built (T / alpha / nut) on top
/// of U/p; a case that declared none keeps its old U/p-only VTU.
void writeBlockFields(VtkWriter& w, const DetailBlock& block)
{
    if (const EnergyModel* energy = block.energy())
        w.addCellScalar("T", energy->temperature().internalField());
    if (const PhaseField* ph = block.phases())
        w.addCellScalar("alpha", ph->alphaCell());
    if (const RansModel* turb = block.turbulence())
        w.addCellScalar("nut", turb->nut());
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-coupled-1d3d-transient <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);

        // ---- the 1D side ----
        const TransientCase c = loadTransientFromDict(caseDict);
        if (c.fluid.rho <= 0 || c.fluid.mu <= 0)
            cfFatal("coupled1d3dTransient: fluid rho and mu must both be positive");
        const TransientTimeControls tc = loadTransientControls(caseDict);

        const Dictionary& cd = caseDict.getDict("couple");
        const std::string edgeName = cd.getWord("edge");
        TransientCoupledControls ctl;
        ctl.maxSubIterations = static_cast<label>(cd.getScalarOr("maxSubIterations", ctl.maxSubIterations));
        ctl.relax = cd.getScalarOr("relax", ctl.relax);
        ctl.accelerate = cd.has("accelerate") && cd.getBool("accelerate");
        // J5 (5.453): the flow-sign diagram, opt-in; absent = the old
        // magnitude-only interface, byte-identical.
        ctl.flowSignDiagram = cd.has("flowSign") && cd.getBool("flowSign");
        // 5.719 (P0-2): the alpha feedback is a steady-interface exchange (the
        // holdup gravity feeds a row the transient march does not carry); a
        // transient case declaring it is refused instead of silently ignored.
        if (cd.has("feedback"))
            cfFatal("coupled1d3dTransient: couple.feedback is a steady-interface"
                    " exchange; the transient interface does not carry the"
                    " holdup gravity row it needs");
        ctl.tolerance = cd.getScalarOr("tolerance", ctl.tolerance);
        // §5.717 (P1-5): opt-in checkpoint/restart; absent = the old
        // behaviour, byte-identical.
        if (cd.has("checkpoint"))
        {
            const Dictionary& cpd = cd.getDict("checkpoint");
            for (const std::string& k : cpd.keys())
                if (k != "prefix" && k != "every" && k != "restartFrom")
                    cfFatal("coupled1d3dTransient: checkpoint{ " + k
                            + " } is not recognised (prefix, every or"
                              " restartFrom)");
            ctl.checkpointPrefix = cpd.getWordOr("prefix", "");
            ctl.checkpointRestartFrom = cpd.getWordOr("restartFrom", "");
            if (cpd.has("every"))
            {
                const scalar ev = cpd.getScalar("every");
                if (!(ev >= 1.0) || ev != std::floor(ev))
                    cfFatal("coupled1d3dTransient: checkpoint every must be"
                            " a positive integer");
                ctl.checkpointEvery = static_cast<long long>(ev);
            }
            if (ctl.checkpointEvery > 0 && ctl.checkpointPrefix.empty())
                cfFatal("coupled1d3dTransient: checkpoint every requires"
                        " prefix");
            if (ctl.checkpointPrefix.empty() && ctl.checkpointRestartFrom.empty())
                cfFatal("coupled1d3dTransient: checkpoint needs prefix or"
                        " restartFrom");
        }
        // the starting interface coefficients: each one runs the whole transient
        // series on its own, so a seed that lands anywhere else is not a
        // coupling but a trajectory the initial value still owns
        std::vector<double> seeds;
        if (cd.has("seeds")) seeds = cd.getScalarList("seeds");
        if (seeds.empty())
            cfFatal("coupled1d3dTransient: couple{} needs at least one starting"
                    " resistance in seeds ( )");

        // Where the detailed region's inertance comes from, one entry per seed
        // arm. `network` keeps the coupled pipe's own rho*L/A, which is only as
        // good as the bore the case typed for the region; `partner` installs the
        // block's rho*V/A^2 measured on the region's mesh in its place. Same
        // equation either way -- which is what running both as arms of one case
        // is for -- and the two numbers differ by the bore's shape error.
        std::vector<std::string> inertias;
        if (cd.has("inertias")) inertias = cd.getWordList("inertias");
        if (inertias.empty()) inertias.push_back("network");
        if (inertias.size() == 1 && seeds.size() > 1)
        {
            // copy the value out first: assign() may reallocate and free the
            // old buffer before reading a reference that points into it
            const std::string all = inertias[0];
            inertias.assign(seeds.size(), all);
        }
        if (inertias.size() != seeds.size())
            cfFatal("coupled1d3dTransient: couple{} needs inertias ( ) with one"
                    " entry per seed, or one entry for all of them");
        for (const std::string& w : inertias)
            if (w != "network" && w != "partner")
                cfFatal("coupled1d3dTransient: inertias entry '" + w
                        + "' is neither network nor partner");

        // ---- the 3D side ----
        const Dictionary& dd = caseDict.getDict("detail");
        polyMesh mesh = MeshLoader::fromCase(dd, argv[1]);
        const Schemes schemes = loadSchemes(dd);
        SimpleControls blockCtl = loadSimple(dd);
        // 5.419 (T22): a `properties{}` block on the detail feeds the block's own
        // SIMPLE solve the same flash the 1D line uses; online makes it per-sweep.
        const bool liveProps = dd.has("properties");
        if (liveProps)
        {
            blockCtl.propsOnline = blockPropertiesOnline(dd);
            blockCtl.propsTol = dd.getDict("properties").getScalarOr("onlineTol", blockCtl.propsTol);
        }
        const TurbulenceConfig blockTurb = TurbulenceConfig::fromCase(dd);
        scalar probeMin = -std::numeric_limits<scalar>::infinity();
        scalar probeMax = probeMin;
        if (dd.has("probe"))
        {
            const Dictionary& pd = dd.getDict("probe");
            probeMin = pd.getScalar("min");
            probeMax = pd.getScalar("max");
            if (!(probeMin < probeMax))
                cfFatal("coupled1d3dTransient: detail probe min must be below max");
        }
        else
        {
            cfFatal("coupled1d3dTransient: detail{} needs probe{ min max; }, the"
                    " cross-section window the developed gradient is measured"
                    " over");
        }

        const Rheology blockRheology = readPartnerRheology(caseDict, edgeName);
        const GeneralizedNewtonianControls gnCtl =
            readGeneralizedNewtonianControls(caseDict);
        // 5.78: a two-phase partner block (absent in every older case).
        PhaseConfig blockPhases = readPhases(dd);
        applyLivePvt(blockPhases, dd);
        const CompressibleConfig blockCompressible = readCompressible(dd);
        // 5.101 / D8 increment 1: an optional energy pass over the coupled
        // edge. An undeclared detail{} leaves this disabled and the interface
        // runs the hydraulic-only loop it always ran.
        const ThermalCouplingConfig blockThermal = readThermalCoupling(dd);
        ctl.thermal = blockThermal;
        if (blockThermal.enabled)
            log::info("transient thermal: sourceT ", num(blockThermal.sourceTemperature),
                      " initialT ", num(blockThermal.initial1dTemperature),
                      " C1 ", num(blockThermal.capacity1d),
                      " wall ", blockThermal.wallPatch, " Tw ",
                      num(blockThermal.wallTemperature), " length ",
                      num(blockThermal.length), " kappa ",
                      num(blockThermal.energy.kappa));
        log::info("transient network+block: block has ", mesh.nCells(), " cells and ",
                  mesh.nPatches(), " patches; nu ", num(c.fluid.mu / c.fluid.rho),
                  "; dt ", num(tc.dt), " endTime ", num(tc.endTime),
                  "; interface ", (ctl.accelerate ? "quasi-Newton" : "plain Gauss-Seidel"),
                  "; region inertia ", inertias[0],
                  (inertias.size() > 1 ? " (arms)" : ""));

        for (std::size_t s = 0; s < seeds.size(); ++s)
        {
            // one fresh block per seed: the block warm-starts from its own
            // previous solution, so sharing it between seeds would let seed 2
            // inherit seed 1's interface history
            std::unique_ptr<IProperties> props =
                liveProps ? loadBlockProperties(dd, mesh.nCells()) : nullptr;
            DetailBlock block(mesh, c.fluid.mu / c.fluid.rho, c.fluid.rho, schemes,
                               blockCtl, probeMin, probeMax, blockTurb, "flat",
                               blockRheology, gnCtl, blockPhases,
                               blockCompressible, blockThermal, std::move(props));

            // and one fresh network: the agreed coefficient carries from step to
            // step, so a reused instance would start the series where the
            // previous seed left it
            TransientNetwork net(c);
            label edge = -1;
            for (std::size_t i = 0; i < net.pipeNames().size(); ++i)
            {
                if (net.pipeNames()[i] == edgeName) edge = static_cast<label>(i);
            }
            if (edge < 0)
                cfFatal("coupled1d3dTransient: no pipe named '" + edgeName
                        + "' in the network");
            net.setCoupledResistance(edge, seeds[s]);

            ctl.inertiaFromPartner = (inertias[s] == "partner");
            log::info("transient seed ", s, " starting resistance ", num(seeds[s]),
                      " inertia ", inertias[s]);
            const TransientCoupledResult res =
                solveTransientCoupled1d3d(net, {edge}, {&block}, ctl, tc.dt, tc.endTime);

            for (std::size_t i = 0; i < res.steps.size(); ++i)
            {
                const TransientCoupledStep& st = res.steps[i];
                const TransientInterfacePass& p = st.history.back();
                const EdgeExchange& ex = st.edges[0];
                // J5 (5.453): the diagram's own columns, only when declared
                // (empty suffix = the shipped line byte-for-byte).
                std::string sfx;
                if (ctl.flowSignDiagram)
                    sfx = " s " + num(ex.flowSign) + " dq " + num(ex.dq);
                log::info("transient step ", i + 1, ": t ", num(st.t),
                          " q ", num(ex.q), " dpNetwork ",
                          num(ex.resistance * ex.q),
                          " dpBlock ", num(ex.dpPa), " R ", num(ex.resistance),
                          " residual ", num(ex.residual),
                          " passes ", st.passes, " subPasses ", st.history.size(),
                          " sweeps ", ex.sweeps, " newton ", num(p.newtonResidual),
                          " M ", num(ex.inertance), sfx,
                          " blockConverged ", (ex.blockConverged ? 1 : 0),
                          (ex.thermalOn ? (" thermal 1 Tin " + num(ex.inletTemperature)
                                           + " T1 " + num(ex.t1d)
                                           + " qWall " + num(ex.wallHeatRate)
                                           + " qIn " + num(ex.inletHeatRate)
                                           + " qPrime " + num(ex.lineHeatFlux)
                                           + " tres " + num(ex.thermalResidual)
                                           + " hOut " + num(ex.enthalpyOut)
                                           + " hbal " + num(ex.thermalBalance))
                                        : std::string(" thermal 0")));

                std::ostringstream nodes;
                nodes << std::setprecision(17);
                for (std::size_t i2 = 0; i2 < res.nodeNames.size(); ++i2)
                    nodes << " " << res.nodeNames[i2] << " " << st.pressure[i2];
                log::info("nodes step ", i + 1, ":", nodes.str());

                std::ostringstream pipes;
                pipes << std::setprecision(17);
                for (std::size_t i2 = 0; i2 < res.pipeNames.size(); ++i2)
                    pipes << " " << res.pipeNames[i2] << " " << st.flowRate[i2];
                log::info("pipes step ", i + 1, ":", pipes.str());
            }

            // the block's own field describes the last rate it was asked for,
            // which is the rate the series ended at
            const BlockMeasure& m = block.measure();
            log::info("transient block ", s, ": cells ", m.cells,
                      " sweeps ", m.sweeps,
                      " blockConverged ", (m.converged ? 1 : 0),
                      " fluxIn ", num(m.fluxIn), " fluxOut ", num(m.fluxOut),
                      " planeFluxMin ", num(m.planeFluxMin),
                      " planeFluxMax ", num(m.planeFluxMax),
                      " inletArea ", num(m.inletArea), " plugSpeed ", num(m.plugSpeed),
                      " uxMax ", num(m.uxMax), " uxCentre ", num(m.uxCentre),
                      " probeSections ", m.probeSections,
                      " probeSlope ", num(m.probeSlope),
                      " probeSpread ", num(m.probeSpread),
                      " dpPa ", num(m.dpPa),
                      " inertance ", num(m.inertance),
                      " turb ", (m.turbModel.empty() ? std::string("laminar")
                                                     : m.turbModel),
                      " nutMax ", num(m.nutMax),
                      " wallYPlusMax ", num(m.wallYPlusMax),
                      " wallUTau ", num(m.wallUTau));
            if (const GeneralizedNewtonianViscosity* gn =
                    block.generalizedNewtonian())
                log::info("transient block fluid ", s, ": n ",
                          num(gn->rheology().index()),
                          " K ", num(gn->rheology().consistencyOr(c.fluid.mu)),
                          " tau0 ", num(gn->rheology().yieldStress),
                          " gdotMax ", num(gn->maxShearRate()),
                          " nuWall ", num(gn->meanWallViscosity()),
                          " gdotWall ", num(gn->meanWallShearRate()),
                          " tauWall ", num(gn->meanWallShearPa()));

            // J5 (5.453): the diagram names the side the edge ran on, only
            // when it was declared (shipped lines unchanged).
            if (ctl.flowSignDiagram)
                log::info("transient coupled seed ", s, ": edge ", edgeName,
                          " steps ", res.steps.size(), " q ",
                          num(res.state[0].q),
                          " dp ", num(res.state[0].dpPa),
                          " R ", num(res.state[0].resistance),
                          " residual ", num(res.residual),
                          " s ", num(res.state[0].flowSign),
                          " t ", num(net.time()));
            else
                log::info("transient coupled seed ", s, ": edge ", edgeName,
                          " steps ", res.steps.size(), " q ",
                          num(res.state[0].q),
                          " dp ", num(res.state[0].dpPa),
                          " R ", num(res.state[0].resistance),
                          " residual ", num(res.residual),
                          " t ", num(net.time()));

            if (s + 1 == seeds.size() && caseDict.has("output"))
            {
                const std::string vtk =
                    caseDict.getDict("output").getWordOr("vtk", "");
                if (!vtk.empty())
                {
                    VtkWriter w(block.mesh());
                    w.addCellVector("U", block.U().internalField());
                    w.addCellScalar("p", block.p().internalField());
                    writeBlockFields(w, block);
                    w.write(vtk);
                }
            }
        }

        // a step the interface cannot agree on is fatal inside the loop, so
        // reaching here means every time level was solved consistently
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("coupled1d3dTransient: ", e.what());
        return 1;
    }
}
