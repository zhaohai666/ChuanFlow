// pybind11 exports of the 1D kernels and the PVT layer (README section
// "绑定层 src/bindings"): build a network, solve steady or transient, and get
// equation-of-state properties in Python.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "cf/1d/BeggsBrill.h"
#include "cf/1d/Network.h"
#include "cf/1d/Nodal.h"
#include "cf/1d/Transient.h"
#include "cf/pvt/Flash.h"
#include "cf/pvt/PvtCase.h"
#include "cf/pvt/PvtTable.h"

namespace py = pybind11;

void registerCouplingBindings(py::module_& m);
void registerCouplingTransientBindings(py::module_& m);
void registerScalarTransportBindings(py::module_& m);
void registerMeltingBindings(py::module_& m);
void registerCombustionBindings(py::module_& m);
void registerVofBindings(py::module_& m);
void registerDpmBindings(py::module_& m);
void registerPbmBindings(py::module_& m);
void registerQmomBindings(py::module_& m);
void registerLesBindings(py::module_& m);
void registerRsmBindings(py::module_& m);
void registerRadiationDoBindings(py::module_& m);
void registerAleBindings(py::module_& m);
void registerDynMeshBindings(py::module_& m);
void registerNsBindings(py::module_& m);
void registerFields3dBindings(py::module_& m);

PYBIND11_MODULE(chflow_core, m)
{
    m.doc() = "ChuanFlow 1D pipe-network kernel (steady + transient), PVT layer, "
              "1D<->3D coupling and 3D FVM fields";

    py::class_<cf::FluidProperties>(m, "FluidProperties")
        .def(py::init<>())
        .def(py::init<double, double>(), py::arg("rho"), py::arg("mu"))
        .def_readwrite("rho", &cf::FluidProperties::rho)
        .def_readwrite("mu", &cf::FluidProperties::mu);

    py::class_<cf::NetworkPipe>(m, "NetworkPipe")
        .def(py::init<>())
        .def_readwrite("name", &cf::NetworkPipe::name)
        .def_readwrite("from_name", &cf::NetworkPipe::fromName)
        .def_readwrite("to_name", &cf::NetworkPipe::toName)
        .def_readwrite("length", &cf::NetworkPipe::length)
        .def_readwrite("diameter", &cf::NetworkPipe::diameter)
        .def_readwrite("roughness", &cf::NetworkPipe::roughness)
        .def_readwrite("elevation", &cf::NetworkPipe::elevation)
        .def_readonly("from", &cf::NetworkPipe::from)
        .def_readonly("to", &cf::NetworkPipe::to);

    py::class_<cf::OneDNetwork>(m, "OneDNetwork")
        .def(py::init<>())
        .def_readwrite("fluid", &cf::OneDNetwork::fluid)
        .def("add_node", &cf::OneDNetwork::addNode, py::arg("name"))
        .def("node_index", &cf::OneDNetwork::nodeIndex, py::arg("name"))
        .def("add_pipe", &cf::OneDNetwork::addPipe, py::arg("pipe"))
        .def("set_node_pressure", &cf::OneDNetwork::setNodePressure,
             py::arg("node"), py::arg("pressure"))
        .def("set_node_rate", &cf::OneDNetwork::setNodeRate,
             py::arg("node"), py::arg("rate"))
        .def("n_nodes", &cf::OneDNetwork::nNodes)
        .def_readonly("node_names", &cf::OneDNetwork::nodeNames)
        .def_readonly("pipes", &cf::OneDNetwork::pipes);

    py::class_<cf::SteadyControls>(m, "SteadyControls")
        .def(py::init<>())
        .def_readwrite("max_iter", &cf::SteadyControls::maxIter)
        .def_readwrite("tol", &cf::SteadyControls::tol)
        .def_readwrite("relax", &cf::SteadyControls::relax);

    py::class_<cf::PipeFlowResult>(m, "PipeFlowResult")
        .def_readonly("name", &cf::PipeFlowResult::name)
        .def_readonly("dp_total", &cf::PipeFlowResult::dpTotal)
        .def_readonly("dp_friction", &cf::PipeFlowResult::dpFriction)
        .def_readonly("velocity", &cf::PipeFlowResult::velocity)
        .def_readonly("flow_rate", &cf::PipeFlowResult::flowRate)
        .def_readonly("reynolds", &cf::PipeFlowResult::reynolds)
        .def_readonly("friction_factor", &cf::PipeFlowResult::frictionFactor)
        .def_readonly("conductance", &cf::PipeFlowResult::conductance);

    py::class_<cf::SteadyNetworkResult>(m, "SteadyNetworkResult")
        .def_readonly("node_pressure", &cf::SteadyNetworkResult::nodePressure)
        .def_readonly("pipe_flows", &cf::SteadyNetworkResult::pipeFlows)
        .def_readonly("iterations", &cf::SteadyNetworkResult::iterations)
        .def_readonly("residual", &cf::SteadyNetworkResult::residual)
        .def_readonly("relative_residual", &cf::SteadyNetworkResult::relativeResidual)
        .def_readonly("converged", &cf::SteadyNetworkResult::converged);

    m.def("solve_steady_network", &cf::solveSteadyNetwork,
          py::call_guard<py::gil_scoped_release>(),
          py::arg("network"), py::arg("controls") = cf::SteadyControls{});

    m.def("churchill_friction", &cf::churchillFriction,
          py::arg("reynolds"), py::arg("relative_roughness"));

    // 5.85 (D4 increment 1): the Beggs-Brill flow-pattern map as a standalone
    // dispatch surface, queryable without a flow solve.
    m.def("beggs_brill_pattern",
          [](double lambda, double nfr)
          {
              const cf::BeggsBrillPattern p = cf::beggsBrillPattern(lambda, nfr);
              py::dict d;
              d["regime"] = p.regime;
              d["l1"] = p.l1;
              d["l2"] = p.l2;
              d["l3"] = p.l3;
              d["l4"] = p.l4;
              d["transition_weight"] = p.transitionWeight;
              return d;
          },
          py::arg("lambda"), py::arg("nfr"));

    m.def("load_network", [](const std::string& caseDictPath)
          { return cf::loadNetworkFromDict(cf::Dictionary::parseFile(caseDictPath)); },
          py::arg("case_dict_path"));
    m.def("load_steady_controls", [](const std::string& caseDictPath)
          { return cf::loadSteadyControls(cf::Dictionary::parseFile(caseDictPath)); },
          py::arg("case_dict_path"));

    // ---- nodal analysis (IPR-VLP) ----
    py::class_<cf::pvt::BlackOilFluid>(m, "BlackOilFluid")
        .def(py::init<>())
        .def_readwrite("gas_gravity", &cf::pvt::BlackOilFluid::gasGravity)
        .def_readwrite("oil_density_std", &cf::pvt::BlackOilFluid::oilDensityStd)
        .def_readwrite("gor_std", &cf::pvt::BlackOilFluid::gorStd)
        .def_readwrite("water_cut", &cf::pvt::BlackOilFluid::waterCut)
        .def_readwrite("water_density", &cf::pvt::BlackOilFluid::waterDensity)
        .def_readwrite("water_viscosity", &cf::pvt::BlackOilFluid::waterViscosity)
        .def_readwrite("temperature", &cf::pvt::BlackOilFluid::temperature)
        .def_readwrite("surface_tension", &cf::pvt::BlackOilFluid::surfaceTension);

    py::enum_<cf::IpR::Form>(m, "IpRForm")
        .value("linear", cf::IpR::Form::linear)
        .value("vogel", cf::IpR::Form::vogel)
        .value("jones", cf::IpR::Form::jones)
        .value("jones3", cf::IpR::Form::jones3)
        .value("transient", cf::IpR::Form::transient);

    py::class_<cf::IpR>(m, "IpR")
        .def(py::init<>())
        .def_readwrite("form", &cf::IpR::form)
        .def_readwrite("reservoir_pressure", &cf::IpR::reservoirPressure)
        .def_readwrite("productivity_index", &cf::IpR::productivityIndex)
        .def_readwrite("max_rate", &cf::IpR::maxRate)
        .def_readwrite("deliverability", &cf::IpR::deliverability)
        .def_readwrite("exponent", &cf::IpR::exponent)
        .def_readwrite("jones_a", &cf::IpR::jonesA)
        .def_readwrite("jones_b", &cf::IpR::jonesB)
        .def_readwrite("permeability", &cf::IpR::permeability)
        .def_readwrite("porosity", &cf::IpR::porosity)
        .def_readwrite("thickness", &cf::IpR::thickness)
        .def_readwrite("viscosity", &cf::IpR::viscosity)
        .def_readwrite("compressibility", &cf::IpR::compressibility)
        .def_readwrite("wellbore_radius", &cf::IpR::wellboreRadius)
        .def_readwrite("time", &cf::IpR::time)
        .def_readwrite("skin", &cf::IpR::skin)
        .def_readwrite("formation_volume_factor", &cf::IpR::formationVolumeFactor)
        .def_readwrite("damage_diameter", &cf::IpR::damageDiameter)
        .def_readwrite("damage_permeability", &cf::IpR::damagePermeability)
        .def("transient_pi", &cf::IpR::transientPI)
        .def("rate_max", &cf::IpR::rateMax)
        .def("p_wf", &cf::IpR::pWf, py::arg("rate"))
        .def("rate", &cf::IpR::rate, py::arg("p_wf"));

    py::class_<cf::WellLift>(m, "WellLift")
        .def(py::init<>())
        .def_readwrite("length", &cf::WellLift::length)
        .def_readwrite("diameter", &cf::WellLift::diameter)
        .def_readwrite("roughness", &cf::WellLift::roughness)
        .def_readwrite("elevation", &cf::WellLift::elevation);

    py::class_<cf::NodalControls>(m, "NodalControls")
        .def(py::init<>())
        .def_readwrite("max_iter", &cf::NodalControls::maxIter)
        .def_readwrite("tol", &cf::NodalControls::tol);

    py::class_<cf::NodalResult>(m, "NodalResult")
        .def_readonly("rate", &cf::NodalResult::rate)
        .def_readonly("bottom_hole_pressure", &cf::NodalResult::bottomHolePressure)
        .def_readonly("static_bottom_pressure", &cf::NodalResult::staticBottomPressure)
        .def_readonly("holdup", &cf::NodalResult::holdup)
        .def_readonly("regime", &cf::NodalResult::regime)
        .def_readonly("iterations", &cf::NodalResult::iterations)
        .def_readonly("flows", &cf::NodalResult::flows)
        .def_readonly("converged", &cf::NodalResult::converged);

    py::class_<cf::NodalCase>(m, "NodalCase")
        .def(py::init<>())
        .def_readwrite("fluid", &cf::NodalCase::fluid)
        .def_readwrite("ipr", &cf::NodalCase::ipr)
        .def_readwrite("well", &cf::NodalCase::well)
        .def_readwrite("wellhead_pressure", &cf::NodalCase::wellheadPressure)
        .def_readwrite("controls", &cf::NodalCase::controls);

    m.def("solve_nodal_analysis", &cf::solveNodalAnalysis,
          py::call_guard<py::gil_scoped_release>(),
          py::arg("ipr"), py::arg("fluid"), py::arg("well"),
          py::arg("wellhead_pressure"),
          py::arg("controls") = cf::NodalControls{});

    m.def("vlp_bottom_hole_pressure", &cf::vlpBottomHolePressure,
          py::call_guard<py::gil_scoped_release>(),
          py::arg("fluid"), py::arg("well"), py::arg("rate"),
          py::arg("wellhead_pressure"));

    m.def("load_nodal_case", [](const std::string& caseDictPath)
          { return cf::loadNodalCaseFromDict(cf::Dictionary::parseFile(caseDictPath)); },
          py::arg("case_dict_path"));

    // ---- transient kernel ----
    py::class_<cf::TransientNodeConfig>(m, "TransientNodeConfig")
        .def(py::init<>())
        .def_readwrite("name", &cf::TransientNodeConfig::name)
        .def_readwrite("volume", &cf::TransientNodeConfig::volume)
        .def_readwrite("bulk_modulus", &cf::TransientNodeConfig::bulkModulus)
        .def_readwrite("pressure_fixed", &cf::TransientNodeConfig::pressureFixed)
        .def_readwrite("pressure", &cf::TransientNodeConfig::pressure)
        .def_readwrite("liquid_fraction", &cf::TransientNodeConfig::liquidFraction)
        .def_readwrite("hydrate_fraction", &cf::TransientNodeConfig::hydrateFraction)
        .def_readwrite("hydrate_rate", &cf::TransientNodeConfig::hydrateRate);

    py::class_<cf::TransientPipeConfig>(m, "TransientPipeConfig")
        .def(py::init<>())
        .def_readwrite("name", &cf::TransientPipeConfig::name)
        .def_readwrite("from_name", &cf::TransientPipeConfig::fromName)
        .def_readwrite("to_name", &cf::TransientPipeConfig::toName)
        .def_readwrite("length", &cf::TransientPipeConfig::length)
        .def_readwrite("diameter", &cf::TransientPipeConfig::diameter)
        .def_readwrite("roughness", &cf::TransientPipeConfig::roughness)
        .def_readwrite("elevation", &cf::TransientPipeConfig::elevation)
        .def_readwrite("initial_flow", &cf::TransientPipeConfig::initialFlow);

    py::class_<cf::TransientSource>(m, "TransientSource")
        .def(py::init<>())
        .def_readwrite("node_name", &cf::TransientSource::nodeName)
        .def_readwrite("rate", &cf::TransientSource::rate)
        .def_readwrite("fraction", &cf::TransientSource::fraction);

    py::class_<cf::TransientCase>(m, "TransientCase")
        .def(py::init<>())
        .def_readwrite("fluid", &cf::TransientCase::fluid)
        .def_readwrite("nodes", &cf::TransientCase::nodes)
        .def_readwrite("pipes", &cf::TransientCase::pipes)
        .def_readwrite("sources", &cf::TransientCase::sources);

    py::class_<cf::TransientSample>(m, "TransientSample")
        .def_readonly("t", &cf::TransientSample::t)
        .def_readonly("pressure", &cf::TransientSample::pressure)
        .def_readonly("liquid_fraction", &cf::TransientSample::liquidFraction)
        .def_readonly("hydrate_fraction", &cf::TransientSample::hydrateFraction)
        .def_readonly("flow_rate", &cf::TransientSample::flowRate);

    py::class_<cf::TransientSeries>(m, "TransientSeries")
        .def_readonly("node_names", &cf::TransientSeries::nodeNames)
        .def_readonly("pipe_names", &cf::TransientSeries::pipeNames)
        .def_readonly("samples", &cf::TransientSeries::samples);

    py::class_<cf::TransientTimeControls>(m, "TransientTimeControls")
        .def(py::init<>())
        .def_readwrite("dt", &cf::TransientTimeControls::dt)
        .def_readwrite("end_time", &cf::TransientTimeControls::endTime)
        .def_readwrite("report_every", &cf::TransientTimeControls::reportEvery)
        .def_readwrite("cfl", &cf::TransientTimeControls::cfl)
        .def_readwrite("dt_min", &cf::TransientTimeControls::dtMin)
        .def_readwrite("dt_max", &cf::TransientTimeControls::dtMax);

    py::class_<cf::TransientNetwork>(m, "TransientNetwork")
        .def(py::init<const cf::TransientCase&>(), py::arg("case"))
        .def("step", &cf::TransientNetwork::step, py::arg("dt"),
             py::call_guard<py::gil_scoped_release>())
        .def("time", &cf::TransientNetwork::time)
        .def("node_names", &cf::TransientNetwork::nodeNames)
        .def("pipe_names", &cf::TransientNetwork::pipeNames)
        .def("pressure", &cf::TransientNetwork::pressure)
        .def("pipe_flows", &cf::TransientNetwork::pipeFlows)
        .def("liquid_fractions", &cf::TransientNetwork::liquidFractions)
        .def("hydrate_fractions", &cf::TransientNetwork::hydrateFractions)
        .def("liquid_volumes", &cf::TransientNetwork::liquidVolumes)
        .def("hydrate_volumes", &cf::TransientNetwork::hydrateVolumes)
        .def("pipe_convective", &cf::TransientNetwork::pipeConvectiveOf)
        .def("pipe_beta_in", &cf::TransientNetwork::pipeBetaInOf)
        .def("pipe_beta_out", &cf::TransientNetwork::pipeBetaOutOf);

    m.def("hydrate_kinetics_step",
          [](double liquidVolume, double hydrateVolume, double rate, double dt)
          { double vL = liquidVolume, vH = hydrateVolume;
            cf::hydrateKineticsStep(vL, vH, rate, dt);
            return std::make_pair(vL, vH); },
          py::arg("liquid_volume"), py::arg("hydrate_volume"),
          py::arg("rate"), py::arg("dt"));

    m.def("run_transient", static_cast<cf::TransientSeries (*)(
              const cf::TransientCase&, double, double, int, double,
              const std::string&)>(
              &cf::runTransient),
          py::call_guard<py::gil_scoped_release>(),
          py::arg("case"), py::arg("dt"), py::arg("end_time"),
          py::arg("report_every") = 1, py::arg("start_time") = 0.0,
          py::arg("end_controller") = std::string());
    // 5.68 / D5: the controls-driven overload -- cfl > 0 runs the
    // CFL-adaptive march.
    m.def("run_transient",
          static_cast<cf::TransientSeries (*)(
              const cf::TransientCase&, const cf::TransientTimeControls&)>(
              &cf::runTransient),
          py::call_guard<py::gil_scoped_release>(),
          py::arg("case"), py::arg("controls"));

    m.def("load_transient_case", [](const std::string& caseDictPath)
          { return cf::loadTransientFromDict(cf::Dictionary::parseFile(caseDictPath)); },
          py::arg("case_dict_path"));
    m.def("load_transient_controls", [](const std::string& caseDictPath)
          { return cf::loadTransientControls(cf::Dictionary::parseFile(caseDictPath)); },
          py::arg("case_dict_path"));

    // ---- PVT layer: Peng-Robinson EOS, TP flash, tabulated properties ----
    py::class_<cf::pvt::Component>(m, "Component")
        .def(py::init<>())
        .def_readwrite("name", &cf::pvt::Component::name)
        .def_readwrite("molar_mass", &cf::pvt::Component::molarMass)
        .def_readwrite("tc", &cf::pvt::Component::Tc)
        .def_readwrite("pc", &cf::pvt::Component::Pc)
        .def_readwrite("acentric", &cf::pvt::Component::acentric);

    py::class_<cf::pvt::Mixture>(m, "Mixture")
        .def(py::init<>())
        .def("add", &cf::pvt::Mixture::add, py::arg("component"), py::arg("mole_fraction"))
        .def("index", &cf::pvt::Mixture::index, py::arg("name"))
        .def("components", [](const cf::pvt::Mixture& self) { return self.components(); })
        .def("fractions", [](const cf::pvt::Mixture& self) { return self.fractions(); })
        .def("set_fractions", &cf::pvt::Mixture::setFractions, py::arg("fractions"))
        .def("normalise", &cf::pvt::Mixture::normalise)
        .def("molar_mass", &cf::pvt::Mixture::molarMass)
        .def("mass_fraction", &cf::pvt::Mixture::massFraction, py::arg("index"))
        .def("describe", &cf::pvt::Mixture::describe)
        .def("size", &cf::pvt::Mixture::size);

    py::enum_<cf::pvt::RootPreference>(m, "RootPreference")
        .value("lowest_gibbs", cf::pvt::RootPreference::LowestGibbs)
        .value("liquid", cf::pvt::RootPreference::Liquid)
        .value("vapor", cf::pvt::RootPreference::Vapor);

    py::class_<cf::pvt::EosState>(m, "EosState")
        .def_readonly("z", &cf::pvt::EosState::Z)
        .def_readonly("molar_volume", &cf::pvt::EosState::molarVolume)
        .def_readonly("number_density_molar", &cf::pvt::EosState::numberDensityMolar)
        .def_readonly("mass_density", &cf::pvt::EosState::massDensity)
        .def_readonly("molar_volume_over_b", &cf::pvt::EosState::molarVolumeOverB)
        .def_readonly("ln_phi", &cf::pvt::EosState::lnPhi)
        .def_readonly("gibbs", &cf::pvt::EosState::gibbs)
        .def_readonly("had_two_roots", &cf::pvt::EosState::hadTwoRoots);

    py::class_<cf::pvt::FlashControls>(m, "FlashControls")
        .def(py::init<>())
        .def_readwrite("tol", &cf::pvt::FlashControls::tol)
        .def_readwrite("max_iter", &cf::pvt::FlashControls::maxIter);

    py::class_<cf::pvt::FlashResult>(m, "FlashResult")
        .def_readonly("converged", &cf::pvt::FlashResult::converged)
        .def_readonly("iterations", &cf::pvt::FlashResult::iterations)
        .def_readonly("vapor_fraction", &cf::pvt::FlashResult::vaporFraction)
        .def_readonly("liquid_composition", &cf::pvt::FlashResult::liquidComposition)
        .def_readonly("vapour_composition", &cf::pvt::FlashResult::vapourComposition)
        .def_readonly("liquid", &cf::pvt::FlashResult::liquid)
        .def_readonly("vapour", &cf::pvt::FlashResult::vapour)
        .def_readonly("liquid_mass_density", &cf::pvt::FlashResult::liquidMassDensity)
        .def_readonly("vapour_mass_density", &cf::pvt::FlashResult::vapourMassDensity)
        .def_readonly("liquid_molar_mass", &cf::pvt::FlashResult::liquidMolarMass)
        .def_readonly("vapour_molar_mass", &cf::pvt::FlashResult::vapourMolarMass)
        .def_readonly("single_phase", &cf::pvt::FlashResult::singlePhase)
        .def_readonly("residual", &cf::pvt::FlashResult::residual)
        .def_readonly("message", &cf::pvt::FlashResult::message);

    py::class_<cf::pvt::BilinearTable>(m, "BilinearTable")
        .def(py::init<std::vector<double>, std::vector<double>,
                      std::vector<double>>(),
             py::arg("p_grid"), py::arg("t_grid"), py::arg("values"))
        .def("sample", &cf::pvt::BilinearTable::sample, py::arg("p"), py::arg("t"))
        .def_property_readonly("p_grid", &cf::pvt::BilinearTable::xGrid)
        .def_property_readonly("t_grid", &cf::pvt::BilinearTable::yGrid)
        .def("size", &cf::pvt::BilinearTable::size);

    m.def("component", &cf::pvt::requireComponent, py::arg("name"));
    m.def("wilson_k", &cf::pvt::wilsonK, py::arg("component"),
          py::arg("t"), py::arg("p"));
    m.def("pure_vapor_pressure", &cf::pvt::pureVaporPressure, py::arg("component"),
          py::arg("t"));
    m.def("peng_robinson_state", &cf::pvt::pengRobinsonState, py::arg("mixture"),
          py::arg("t"), py::arg("p"),
          py::arg("pref") = cf::pvt::RootPreference::LowestGibbs);
    m.def("tp_flash",
          [](const cf::pvt::Mixture& feed, double t, double p,
             const cf::pvt::FlashControls& controls)
          { return cf::pvt::tpFlash(feed, t, p, controls); },
          py::call_guard<py::gil_scoped_release>(),
          py::arg("feed"), py::arg("t"), py::arg("p"),
          py::arg("controls") = cf::pvt::FlashControls{});
    m.def("bubble_pressure", &cf::pvt::bubblePressure,
          py::call_guard<py::gil_scoped_release>(), py::arg("feed"), py::arg("t"));
    m.def("liquid_density_table", &cf::pvt::liquidDensityTable,
          py::call_guard<py::gil_scoped_release>(),
          py::arg("feed"), py::arg("p_grid"), py::arg("t_grid"));
    m.def("vapour_density_table", &cf::pvt::vapourDensityTable,
          py::call_guard<py::gil_scoped_release>(),
          py::arg("feed"), py::arg("p_grid"), py::arg("t_grid"));
    m.def("vapour_fraction_table", &cf::pvt::vapourFractionTable,
          py::call_guard<py::gil_scoped_release>(),
          py::arg("feed"), py::arg("p_grid"), py::arg("t_grid"));

    py::class_<cf::pvt::FlashCase>(m, "FlashCase")
        .def(py::init<>())
        .def_readwrite("feed", &cf::pvt::FlashCase::feed)
        .def_readwrite("temperature", &cf::pvt::FlashCase::temperature)
        .def_readwrite("pressures", &cf::pvt::FlashCase::pressures)
        .def_readwrite("controls", &cf::pvt::FlashCase::controls)
        .def_readwrite("compute_bubble_point", &cf::pvt::FlashCase::computeBubblePoint);

    m.def("load_flash_case", [](const std::string& caseDictPath)
          { return cf::pvt::loadFlashCase(cf::Dictionary::parseFile(caseDictPath)); },
          py::arg("case_dict_path"));

    // ---- 1D<->3D coupling family and 3D FVM fields ----
    registerCouplingBindings(m);
    registerCouplingTransientBindings(m);
    registerScalarTransportBindings(m);
    registerMeltingBindings(m);
    registerCombustionBindings(m);
    registerVofBindings(m);
    registerDpmBindings(m);
    registerPbmBindings(m);
    registerQmomBindings(m);
    registerLesBindings(m);
    registerRsmBindings(m);
    registerRadiationDoBindings(m);
    registerAleBindings(m);
    registerDynMeshBindings(m);
    registerNsBindings(m);
    registerFields3dBindings(m);
}
