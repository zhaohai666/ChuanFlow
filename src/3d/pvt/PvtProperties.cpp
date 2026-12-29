// 5.675 (K1): the cf_pvt-backed property provider, compiled into the cf3d-side
// library `cf3d_pvt` (cf3d + cf_pvt) instead of per-app.
#include "cf/fvm/PvtProperties.h"

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/pvt/PvtCase.h"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

namespace cf
{
namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

bool yesNo(const Dictionary& d, const std::string& key, bool def, const std::string& where)
{
    if (!d.has(key)) return def;
    const std::string w = d.getWordOr(key, "");
    if (w == "yes" || w == "true" || w == "on") return true;
    if (w == "no" || w == "false" || w == "off") return false;
    const double n = d.getScalar(key);
    if (n == 1.0) return true;
    if (n == 0.0) return false;
    cfFatal(where + ": '" + key + "' must be yes/no or 0/1, got " + std::to_string(n));
    return def;
}

} // namespace

/// The constant provider: a case that wants the interface without a fluid model
/// (a study that varies nu deliberately, or a 3D block mirroring a 1D line that
/// was itself given constants). Both numbers are demanded, because a density
/// that only scales a report is still a number the user must have chosen.
class ConstantFluid : public IProperties, public IDensityFromPressure
{
public:
    ConstantFluid(label nCells, scalar nu, scalar rho)
        : impl_(nCells, nu, rho), zeroSlope_(static_cast<std::size_t>(nCells), 0.0)
    {
    }
    const Field<scalar>& nuCell() const override { return impl_.nuCell(); }
    const Field<scalar>& rhoCell() const override { return impl_.rhoCell(); }
    label update(const Field<scalar>&, const Field<scalar>&, scalar) override { return 0; }
    std::string modelName() const override { return "constant"; }

    /// 5.482 (VARDEN): a constant density has no EOS to re-price, so nothing
    /// moves. The absolute pressure field is still checked: a variable-density
    /// step with no positive pressure seed (or a kinematic p field in Pa's
    /// place) would otherwise be accepted as a state and the refusal would
    /// surface later as an incomprehensible pressure force.
    label refreshDensity(const Field<scalar>& pPa, const Field<scalar>&,
                         scalar) override
    {
        for (std::size_t i = 0; i < pPa.size(); ++i)
        {
            if (!(pPa[i] > 0.0) || !std::isfinite(pPa[i]))
                cfFatal("properties: variable-density momentum needs a positive"
                        " absolute pressure [Pa] at every cell; cell "
                        + std::to_string(i) + " carries "
                        + std::to_string(pPa[i]) + " -- seed initial { p ...; }"
                          " or fix a pressure boundary in Pa");
        }
        return 0;
    }
    /// A constant density does not move with pressure, so the storage term
    /// d(rho)/dp is identically zero and the projection stays the original
    /// divergence-free one (bit for bit at any matched scaling).
    const Field<scalar>& drhoDpCell() const override { return zeroSlope_; }
    std::string densityName() const override { return "constant"; }

private:
    ConstantProperties impl_;
    Field<scalar> zeroSlope_;
};

std::unique_ptr<IProperties> loadProperties(const Dictionary& caseDict, label nCells)
{
    if (!caseDict.has("properties")) return nullptr;
    const Dictionary& pd = caseDict.getDict("properties");
    if (pd.keys().empty())
        cfFatal("properties: the block is empty; either fill it in or drop it"
                " -- an empty block does not mean 'use the case nu', it means the"
                  " case said nothing");

    const std::string model = pd.getWordOr("model", "");
    if (model.empty())
        cfFatal("properties: no 'model' declared (liveFlash or constant)");

    if (model == "constant")
    {
        if (pd.has("thermo"))
            cfFatal("properties: thermo{} needs model liveFlash; a constant"
                    " provider has no flash or EOS to take heat properties from");
        if (!pd.has("nu") || !pd.has("rho"))
            cfFatal("properties: model constant needs both 'nu' (m2/s) and 'rho'"
                    " (kg/m3); one of them alone is not a fluid");
        const scalar nu = pd.getScalar("nu");
        const scalar rho = pd.getScalar("rho");
        if (!(nu > 0.0) || !std::isfinite(nu))
            cfFatal("properties: constant nu must be positive and finite, got "
                    + num(nu));
        if (!(rho > 0.0) || !std::isfinite(rho))
            cfFatal("properties: constant rho must be positive and finite, got "
                    + num(rho));
        return std::unique_ptr<IProperties>(new ConstantFluid(nCells, nu, rho));
    }

    if (model != "liveFlash")
        cfFatal("properties: unknown model '" + model
                + "' (liveFlash or constant) -- a fluid model that is not"
                  " implemented must not be accepted at the parse stage, because"
                  " the case would then report results from a different fluid");

    if (!pd.has("composition"))
        cfFatal("properties: liveFlash needs a 'composition' block, e.g."
                " composition { methane 0.5; propane 0.5; }");
    const Dictionary& comp = pd.getDict("composition");
    if (comp.keys().empty())
        cfFatal("properties: composition is empty");

    const cf::pvt::Mixture feed = cf::pvt::loadComposition(comp);

    if (!(pd.has("temperature") && pd.has("pressure")))
        cfFatal("properties: liveFlash needs 'temperature' (K) and 'pressure' (Pa):"
                " the flash is a TP question, and taking one of them from a"
                  " default would decide the phase without the user saying so");
    const scalar T = pd.getScalar("temperature");
    const scalar pRef = pd.getScalar("pressure");
    if (!(T > 0.0) || !std::isfinite(T))
        cfFatal("properties: temperature must be positive in kelvin, got " + num(T));
    if (!(pRef > 0.0) || !std::isfinite(pRef))
        cfFatal("properties: pressure must be positive in Pa, got " + num(pRef));

    const std::string phase = pd.getWordOr("phase", "liquid");
    bool vapour = false;
    if (phase == "liquid") vapour = false;
    else if (phase == "vapour" || phase == "vapor") vapour = true;
    else
        cfFatal("properties: phase must be liquid or vapour, got '" + phase + "'");

    cf::pvt::FlashControls fc;
    if (pd.has("flashTol"))
    {
        fc.tol = pd.getScalar("flashTol");
        if (!(fc.tol > 0.0)) cfFatal("properties: flashTol must be positive");
    }
    if (pd.has("flashMaxIter"))
    {
        fc.maxIter = pd.getInt("flashMaxIter");
        if (fc.maxIter < 1) cfFatal("properties: flashMaxIter must be at least 1");
    }

    std::vector<scalar> declaredVc;
    if (pd.has("criticalVolumes"))
    {
        declaredVc = pd.getScalarList("criticalVolumes");
        if (declaredVc.size() != feed.size())
            cfFatal("properties: criticalVolumes must give one value per component ("
                    + std::to_string(declaredVc.size()) + " given, "
                    + std::to_string(feed.size()) + " expected)");
        for (const scalar vc : declaredVc)
            if (!(vc > 0.0)) cfFatal("properties: criticalVolumes must be positive");
    }

    const bool perCell = yesNo(pd, "perCell", false, "properties");

    std::unique_ptr<PvtProperties> props(
        new PvtProperties(nCells, feed, T, pRef, vapour, fc, perCell));
    if (!declaredVc.empty()) props->setCriticalVolumes(declaredVc);
    // setCriticalVolumes only rebuilds lazily, so re-flash once to put the
    // declared Vc into the numbers the mesh is born with.
    props->update(Field<scalar>(), Field<scalar>(), 0.0);

    // 5.480 (PVT3D): the optional thermodynamic arm. It is priced from the SAME
    // provider/feed/state as nu and rho, and only a case with an energy block
    // can consume it (silently accepting it without one would be a switch that
    // does nothing).
    if (pd.has("thermo"))
    {
        if (!caseDict.has("energy"))
            cfFatal("properties: thermo{} prices the 3D energy equation, and this"
                    " case has no energy{} block to consume it");
        const Dictionary& ed = caseDict.getDict("energy");
        for (const char* key : {"rho", "cp", "kappa", "expansion"})
            if (ed.has(key))
                cfFatal(std::string("properties: thermo{} and energy{ ") + key
                        + " } both declare the fluid's heat properties; one PVT"
                          " state must not be contradicted by a hand-typed"
                          " number (drop one)");
        const Dictionary& td = pd.getDict("thermo");
        if (td.keys().empty())
            cfFatal("properties: thermo is empty; either declare cpA/conductivity"
                    " or drop the block");
        for (const std::string& k : td.keys())
            if (k != "cpA" && k != "cpB" && k != "step" && k != "conductivity")
                cfFatal("properties: unknown thermo key '" + k + "'");
        if (!td.has("cpA"))
            cfFatal("properties: thermo needs 'cpA' (ideal-gas cp_i = cpA_i +"
                    " cpB_i T per component, J/mol/K)");
        PvtThermoConfig cfg;
        cfg.cpA = td.getScalarList("cpA");
        if (cfg.cpA.size() != feed.size())
            cfFatal("properties: thermo cpA must hold one value per component ("
                    + std::to_string(cfg.cpA.size()) + " given, "
                    + std::to_string(feed.size()) + " expected)");
        for (const scalar v : cfg.cpA)
            if (!(v > 0.0) || !std::isfinite(v))
                cfFatal("properties: thermo cpA values must be positive and finite"
                        " (the ideal-gas term of the declared cp model)");
        if (td.has("cpB"))
        {
            cfg.cpB = td.getScalarList("cpB");
            if (cfg.cpB.size() != feed.size())
                cfFatal("properties: thermo cpB must hold one value per component ("
                        + std::to_string(cfg.cpB.size()) + " given, "
                        + std::to_string(feed.size()) + " expected)");
            for (const scalar v : cfg.cpB)
                if (!std::isfinite(v))
                    cfFatal("properties: thermo cpB values must be finite");
        }
        else
        {
            cfg.cpB.assign(feed.size(), 0.0);
        }
        if (td.has("step"))
        {
            cfg.step = td.getScalar("step");
            if (!(cfg.step > 0.0) || !std::isfinite(cfg.step))
                cfFatal("properties: thermo step must be a positive finite"
                        " temperature step in kelvin");
        }
        if (!td.has("conductivity"))
            cfFatal("properties: thermo needs conductivity{ model prandtl; pr ...; }"
                    " or conductivity{ model eucken; } (no default closure)");
        const Dictionary& cd = td.getDict("conductivity");
        for (const std::string& k : cd.keys())
            if (k != "model" && k != "pr")
                cfFatal("properties: unknown conductivity key '" + k + "'");
        cfg.conductivity = cd.getWordOr("model", "");
        if (cfg.conductivity.empty())
            cfFatal("properties: conductivity has no model (prandtl or eucken)");
        if (cfg.conductivity == "prandtl")
        {
            if (!cd.has("pr"))
                cfFatal("properties: conductivity model prandtl needs 'pr'"
                        " (the declared molecular Prandtl number)");
            cfg.prandtl = cd.getScalar("pr");
            if (!(cfg.prandtl > 0.0) || !std::isfinite(cfg.prandtl))
                cfFatal("properties: conductivity pr must be positive and finite");
        }
        else if (cfg.conductivity == "eucken")
        {
            if (cd.has("pr"))
                cfFatal("properties: conductivity model eucken does not read 'pr';"
                        " remove the key so nothing looks like it was used");
        }
        else
        {
            cfFatal("properties: unknown conductivity model '" + cfg.conductivity
                    + "' (prandtl or eucken)");
        }
        // Computes the declared-state heat state now: an unphysical cp/kappa,
        // an absent phase at T +/- step, or a non-converged flanking flash
        // fails here, before a single sweep runs.
        props->enableThermo(cfg);
    }
    return std::unique_ptr<IProperties>(std::move(props));
}

bool propertiesOnline(const Dictionary& caseDict)
{
    if (!caseDict.has("properties")) return false;
    const Dictionary& pd = caseDict.getDict("properties");
    const std::string w = pd.getWordOr("online", "yes");
    if (w == "yes" || w == "on" || w == "true") return true;
    if (w == "no" || w == "off" || w == "false") return false;
    cfFatal("properties: online must be yes or no, got '" + w + "'");
}

std::string propertiesReading(const IProperties& props, label cellsUpdated)
{
    scalar lo = 0.0, hi = 0.0;
    propertyRange(props.nuCell(), lo, hi);
    scalar rlo = 0.0, rhi = 0.0;
    propertyRange(props.rhoCell(), rlo, rhi);
    std::ostringstream os;
    os << "properties: model " << props.modelName() << " nu " << num(lo) << " .. "
       << num(hi) << " rho " << num(rlo) << " .. " << num(rhi) << " updated "
       << cellsUpdated;
    const PvtProperties* live0 = dynamic_cast<const PvtProperties*>(&props);
    if (live0) os << " maxRel " << num(live0->maxRelativeChange());
    const PvtProperties* live = dynamic_cast<const PvtProperties*>(&props);
    if (live)
    {
        scalar rhoL = 0.0, muL = 0.0, rhoV = 0.0, muV = 0.0, beta = 0.0;
        bool single = false;
        live->stateReading(rhoL, muL, rhoV, muV, beta, single);
        os << " state rhoL " << num(rhoL) << " muL " << num(muL) << " rhoV "
           << num(rhoV) << " muV " << num(muV) << " beta " << num(beta)
           << " single " << (single ? 1 : 0);
    }
    return os.str();
}

bool propertiesHasThermo(const IProperties& props)
{
    const PvtProperties* p = dynamic_cast<const PvtProperties*>(&props);
    return p != nullptr && p->hasThermo();
}

std::string propertiesThermoReading(const IProperties& props, long updates, long moved)
{
    const PvtProperties* p = dynamic_cast<const PvtProperties*>(&props);
    if (p == nullptr || !p->hasThermo()) return std::string();
    const EnergyFluidState s = p->fluidState();
    std::ostringstream os;
    os << "properties: thermo model " << p->fluidName() << " T " << num(s.T)
       << " rho " << num(s.rho) << " mu " << num(s.mu) << " cp " << num(s.cp)
       << " kappa " << num(s.kappa) << " beta " << num(s.beta) << " updates "
       << updates << " moved " << moved;
    return os.str();
}

} // namespace cf
