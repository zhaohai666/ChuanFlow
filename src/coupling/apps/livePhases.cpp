#include "LivePhases.h"

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/PvtProperties.h"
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

} // namespace

std::unique_ptr<IProperties> loadBlockProperties(const Dictionary& detailDict,
                                                 label nCells)
{
    // 5.675 (K1): one provider, one parser. The coupled block used to carry its
    // own copy of the `properties{}` reader (BlockPvtProperties); it now
    // delegates to the cf3d_pvt provider so the 3D block and the coupled block
    // cannot drift key-for-key.
    return cf::loadProperties(detailDict, nCells);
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
