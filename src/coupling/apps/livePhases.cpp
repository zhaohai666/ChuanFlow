#include "LivePhases.h"

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/Properties.h"
#include "cf/pvt/FlowProperties.h"
#include "cf/pvt/PvtCase.h"

#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace cf::coupling
{
namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

bool yesNo(const Dictionary& d, const std::string& key, bool def,
           const std::string& where)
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

/// 5.419 (T22): the coupled block's live-flash provider. It reaches the SAME
/// `cf::pvt::flowPhaseProperties` as `chflow-pvt`, the 3D simple/piso `properties{}`
/// and the 1D `phases.pvt{}`, so the phase density and viscosity this mesh is
/// built on cannot drift from what any of them reports for the same composition,
/// temperature and pressure. The reader mirrors the 3D `loadProperties` key-for-
/// key on purpose: a case should not be able to declare a fluid one way on the
/// 3D app and another on a coupled block.
class BlockPvtProperties : public IProperties
{
public:
    BlockPvtProperties(label nCells, const cf::pvt::Mixture& feed, scalar T,
                       scalar pRefPa, bool vapour, const cf::pvt::FlashControls& fc,
                       bool perCell)
        : nCells_(nCells),
          feed_(feed),
          T_(T),
          pRefPa_(pRefPa),
          vapour_(vapour),
          controls_(fc),
          perCell_(perCell),
          nuCell_(static_cast<std::size_t>(nCells), 0.0),
          rhoCell_(static_cast<std::size_t>(nCells), 0.0)
    {
        flashCell(0, T_, pRefPa_);
        for (label c = 1; c < nCells_; ++c)
        {
            nuCell_[static_cast<std::size_t>(c)] = nuCell_[0];
            rhoCell_[static_cast<std::size_t>(c)] = rhoCell_[0];
        }
    }

    const Field<scalar>& nuCell() const override { return nuCell_; }
    const Field<scalar>& rhoCell() const override { return rhoCell_; }
    std::string modelName() const override
    {
        return vapour_ ? "liveFlashVapour" : "liveFlash";
    }

    label update(const Field<scalar>& pKin, const Field<scalar>& T, scalar tol) override
    {
        scalar pMean = 0.0;
        if (!pKin.empty())
        {
            for (std::size_t i = 0; i < pKin.size(); ++i) pMean += pKin[i];
            pMean /= static_cast<scalar>(pKin.size());
        }
        Field<scalar> nuOld = nuCell_;
        changed_ = 0;
        if (!perCell_)
        {
            flashCell(0, T_, pRefPa_);
            for (label c = 1; c < nCells_; ++c)
            {
                nuCell_[static_cast<std::size_t>(c)] = nuCell_[0];
                rhoCell_[static_cast<std::size_t>(c)] = rhoCell_[0];
            }
            const scalar base = nuOld[0] > 0.0 ? nuOld[0] : 1.0;
            if (std::fabs(nuCell_[0] - base) / base > tol) changed_ = nCells_;
            return changed_;
        }
        for (label c = 0; c < nCells_; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            scalar dP = 0.0, Tc = T_;
            if (!pKin.empty() && u < pKin.size()) dP = rhoCell_[u] * (pKin[u] - pMean);
            if (!T.empty() && u < T.size()) Tc = T[u];
            flashCell(c, Tc, pRefPa_ + dP);
            const scalar old = nuOld[u] > 0.0 ? nuOld[u] : 1.0;
            if (std::fabs(nuCell_[u] - old) / old > tol) ++changed_;
        }
        return changed_;
    }

    void setCriticalVolumes(const std::vector<scalar>& vc) { declaredVc_ = vc; }

private:
    void flashCell(label c, scalar T, scalar pPa)
    {
        const cf::pvt::FlowPhaseProperties fp =
            cf::pvt::flowPhaseProperties(feed_, T, pPa, controls_, declaredVc_);
        if (!fp.converged)
            cfFatal("properties: the coupled block's flash at T " + std::to_string(T)
                    + " K, p " + std::to_string(pPa) + " Pa did not converge ("
                    + fp.message + ") -- refusing to price an interface the fluid"
                      " model cannot answer");
        if (fp.singlePhase)
        {
            if (vapour_ && !(fp.beta > 0.0))
                cfFatal("properties: the block's state is single-phase LIQUID (beta "
                        + std::to_string(fp.beta) + "), so there is no vapour to"
                          " model");
            if (!vapour_ && fp.beta >= 1.0)
                cfFatal("properties: the block's state is single-phase VAPOUR (beta "
                        + std::to_string(fp.beta) + "), so there is no liquid to"
                          " model");
        }
        const scalar rho = vapour_ ? fp.rhoV : fp.rhoL;
        const scalar mu = vapour_ ? fp.muV : fp.muL;
        if (!(rho > 0.0))
            cfFatal(std::string("properties: the block's requested phase '")
                    + (vapour_ ? "vapour" : "liquid") + "' has no density at this"
                      " state; declare the phase the fluid is actually in");
        const std::size_t u = static_cast<std::size_t>(c);
        rhoCell_[u] = rho;
        nuCell_[u] = cf::pvt::kinematicViscosity(mu, rho,
                                                 vapour_ ? "vapour" : "liquid");
    }

    label nCells_ = 0;
    cf::pvt::Mixture feed_;
    scalar T_ = 0.0;
    scalar pRefPa_ = 0.0;
    bool vapour_ = false;
    cf::pvt::FlashControls controls_;
    bool perCell_ = false;
    Field<scalar> nuCell_;
    Field<scalar> rhoCell_;
    std::vector<scalar> declaredVc_;
    label changed_ = 0;
};

} // namespace

std::unique_ptr<IProperties> loadBlockProperties(const Dictionary& detailDict,
                                                 label nCells)
{
    if (!detailDict.has("properties")) return nullptr;
    const Dictionary& pd = detailDict.getDict("properties");
    if (pd.keys().empty())
        cfFatal("properties: the block is empty; either fill it in or drop it");

    const std::string model = pd.getWordOr("model", "");
    if (model.empty())
        cfFatal("properties: no 'model' declared (liveFlash or constant)");

    if (model == "constant")
    {
        if (!pd.has("nu") || !pd.has("rho"))
            cfFatal("properties: model constant needs both 'nu' (m2/s) and 'rho'"
                    " (kg/m3)");
        const scalar nu = pd.getScalar("nu");
        const scalar rho = pd.getScalar("rho");
        if (!(nu > 0.0) || !std::isfinite(nu))
            cfFatal("properties: constant nu must be positive and finite, got " + num(nu));
        if (!(rho > 0.0) || !std::isfinite(rho))
            cfFatal("properties: constant rho must be positive and finite, got " + num(rho));
        return std::make_unique<ConstantProperties>(nCells, nu, rho);
    }

    if (model != "liveFlash")
        cfFatal("properties: unknown model '" + model
                + "' (liveFlash or constant) -- a fluid model that is not"
                  " implemented must not be accepted at parse time");

    if (!pd.has("composition"))
        cfFatal("properties: liveFlash needs a 'composition' block, e.g."
                " composition { methane 0.7; propane 0.3; }");
    const Dictionary& comp = pd.getDict("composition");
    if (comp.keys().empty()) cfFatal("properties: composition is empty");
    const cf::pvt::Mixture feed = cf::pvt::loadComposition(comp);

    if (!(pd.has("temperature") && pd.has("pressure")))
        cfFatal("properties: liveFlash needs 'temperature' (K) and 'pressure' (Pa)");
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
    else cfFatal("properties: phase must be liquid or vapour, got '" + phase + "'");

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
            cfFatal("properties: criticalVolumes must give one value per component");
        for (const scalar vc : declaredVc)
            if (!(vc > 0.0)) cfFatal("properties: criticalVolumes must be positive");
    }
    const bool perCell = yesNo(pd, "perCell", false, "properties");

    std::unique_ptr<BlockPvtProperties> props(
        new BlockPvtProperties(nCells, feed, T, pRef, vapour, fc, perCell));
    if (!declaredVc.empty()) props->setCriticalVolumes(declaredVc);
    props->update(Field<scalar>(), Field<scalar>(), 0.0);
    return std::unique_ptr<IProperties>(std::move(props));
}

bool blockPropertiesOnline(const Dictionary& detailDict)
{
    if (!detailDict.has("properties")) return false;
    const Dictionary& pd = detailDict.getDict("properties");
    const std::string w = pd.getWordOr("online", "yes");
    if (w == "yes" || w == "on" || w == "true") return true;
    if (w == "no" || w == "off" || w == "false") return false;
    cfFatal("properties: online must be yes or no, got '" + w + "'");
}

void applyLivePvt(PhaseConfig& phases, const Dictionary& detailDict)
{
    if (!detailDict.has("phases")) return;
    const Dictionary& pd = detailDict.getDict("phases");
    if (!pd.has("pvt")) return;
    const Dictionary& vd = pd.getDict("pvt");

    if (!phases.enabled)
    {
        cfFatal("phases.pvt: the block declares a fluid but the phases themselves"
                " are not enabled -- a live flash has nothing to fill");
    }
    if (vd.keys().empty())
    {
        cfFatal("phases.pvt: the block is empty; either name a composition or"
                " remove it and keep the typed rhoL/rhoG/muL/muG");
    }
    if (!vd.has("composition"))
    {
        cfFatal("phases.pvt: needs a 'composition' block, e.g."
                " composition { methane 0.7; propane 0.3; }");
    }
    const Dictionary& comp = vd.getDict("composition");
    if (comp.keys().empty()) cfFatal("phases.pvt: composition is empty");
    if (!(vd.has("temperature") && vd.has("pressure")))
    {
        cfFatal("phases.pvt: needs 'temperature' (K) and 'pressure' (Pa). Taking one"
                " from a default would decide which phases exist without the case"
                  " saying so");
    }

    const cf::pvt::Mixture feed = cf::pvt::loadComposition(comp);
    const scalar T = vd.getScalar("temperature");
    const scalar p = vd.getScalar("pressure");
    if (!(T > 0.0) || !std::isfinite(T))
        cfFatal("phases.pvt: temperature must be positive in kelvin, got " + num(T));
    if (!(p > 0.0) || !std::isfinite(p))
        cfFatal("phases.pvt: pressure must be positive in Pa, got " + num(p));

    cf::pvt::FlashControls fc;
    if (vd.has("flashTol"))
    {
        fc.tol = vd.getScalar("flashTol");
        if (!(fc.tol > 0.0)) cfFatal("phases.pvt: flashTol must be positive");
    }
    if (vd.has("flashMaxIter"))
    {
        fc.maxIter = vd.getInt("flashMaxIter");
        if (fc.maxIter < 1) cfFatal("phases.pvt: flashMaxIter must be at least 1");
    }

    std::vector<scalar> vcs;
    if (vd.has("criticalVolumes"))
    {
        vcs = vd.getScalarList("criticalVolumes");
        if (vcs.size() != feed.size())
        {
            cfFatal("phases.pvt: criticalVolumes must give one value per component ("
                    + std::to_string(vcs.size()) + " given, "
                    + std::to_string(feed.size()) + " expected)");
        }
        for (const scalar vc : vcs)
            if (!(vc > 0.0)) cfFatal("phases.pvt: criticalVolumes must be positive");
    }

    const cf::pvt::FlowPhaseProperties fp =
        cf::pvt::flowPhaseProperties(feed, T, p, fc, vcs);
    if (!fp.converged)
    {
        cfFatal("phases.pvt: the flash at T " + num(T) + " K, p " + num(p)
                + " Pa did not converge (" + fp.message
                + ") -- the interface would be fed properties the fluid model cannot"
                  " answer with");
    }
    if (!(fp.rhoL > 0.0) || !(fp.rhoV > 0.0))
    {
        cfFatal("phases.pvt: T " + num(T) + " K, p " + num(p) + " Pa carries "
                + std::to_string(fp.beta) + " mole fraction of vapour, so this state"
                  " does not have both phases a coupled block asks for. Move the"
                  " state, or run the single-phase case without rhoG");
    }
    if (!(fp.muL > 0.0) || !(fp.muV > 0.0))
    {
        cfFatal("phases.pvt: the flash returned no phase viscosity at T " + num(T)
                + " K, p " + num(p) + " Pa; LBC is out of range for this state");
    }

    const scalar rhoL0 = phases.rhoL, rhoG0 = phases.rhoG;
    const scalar muL0 = phases.muL, muG0 = phases.muG;
    phases.rhoL = fp.rhoL;
    phases.rhoG = fp.rhoV;
    phases.muL = fp.muL;
    phases.muG = fp.muV;

    std::ostringstream os;
    os << "components " << feed.size() << " T " << num(T) << " p " << num(p)
       << " rhoL " << num(fp.rhoL) << " rhoG " << num(fp.rhoV) << " muL "
       << num(fp.muL) << " muG " << num(fp.muV) << " beta " << num(fp.beta)
       << " single " << (fp.singlePhase ? 1 : 0);
    if (rhoL0 > 0.0 || rhoG0 > 0.0)
    {
        // The typed numbers stay in the log, because the honest comparison a user
        // needs is "how wrong was my guess", and a silent overwrite hides it.
        os << " replaced rhoL " << num(rhoL0) << " rhoG " << num(rhoG0) << " muL "
           << num(muL0) << " muG " << num(muG0);
    }
    log::info("phases pvt: ", os.str());
}

} // namespace cf::coupling
