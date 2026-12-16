#include "MultiphaseProperties.h"

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/pvt/ComponentData.h"
#include "cf/pvt/FlowProperties.h"
#include "cf/pvt/PvtCase.h"
#include "cf/pvt/SurfaceTension.h"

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
    os << std::setprecision(17) << v;
    return os.str();
}

} // namespace

std::string multiphasePropertiesReading(const MultiphaseState& s)
{
    std::ostringstream os;
    os << "multiphase properties: model " << s.model << " T " << num(s.T)
       << " p " << num(s.p) << " rhoL " << num(s.rhoL) << " rhoV "
       << num(s.rhoV) << " muL " << num(s.muL) << " muV " << num(s.muV)
       << " beta " << num(s.beta) << " sigma "
       << (s.hasSigma ? num(s.sigma) : std::string("none"));
    return os.str();
}

MultiphaseState loadMultiphaseProperties(const Dictionary& caseDict,
                                         bool requireSigma)
{
    MultiphaseState out;
    if (!caseDict.has("properties")) return out;
    const Dictionary& pd = caseDict.getDict("properties");
    if (pd.keys().empty())
        cfFatal("properties: the block is empty; either fill it in or drop it"
                " -- an empty block does not mean 'keep the case scalars', it"
                " means the case said nothing");

    const std::string model = pd.getWordOr("model", "");
    if (model.empty())
        cfFatal("properties: no 'model' declared (the multiphase apps implement"
                " liveFlash: a TP flash of the declared composition)");
    if (model != "liveFlash")
        cfFatal("properties: unknown model '" + model + "' for the multiphase"
                " apps; they implement liveFlash only, because a constant table"
                " is a different fluid model and accepting it here would"
                " mislabel the run");

    for (const std::string& k : pd.keys())
    {
        if (k == "model" || k == "composition" || k == "temperature"
            || k == "pressure" || k == "parachors" || k == "flashTol"
            || k == "flashMaxIter")
            continue;
        if (k == "phase")
            cfFatal("properties: 'phase' selects one phase of a single-phase"
                    " flash, and a two-phase app needs both phases priced;"
                    " drop 'phase' so the TP flash decides what is there");
        cfFatal("properties: unknown key '" + k + "' in the multiphase block"
                " (liveFlash reads model, composition, temperature, pressure,"
                " parachors, flashTol, flashMaxIter)");
    }

    if (!pd.has("composition"))
        cfFatal("properties: liveFlash needs a 'composition' block, e.g."
                " composition { methane 0.4; ethane 0.3; propane 0.3; }");
    const Dictionary& comp = pd.getDict("composition");
    if (comp.keys().empty()) cfFatal("properties: composition is empty");
    for (const std::string& name : comp.keys())
    {
        const Dictionary::Node& node = comp.find(name);
        if (node.kind != Dictionary::Kind::scalar)
            cfFatal("properties: composition entry '" + name + "' must be a number");
        if (!(node.scalar >= 0.0) || !std::isfinite(node.scalar))
            cfFatal("properties: composition entry '" + name
                    + "' must be non-negative and finite");
    }
    const cf::pvt::Mixture feed = cf::pvt::loadComposition(comp);

    if (!(pd.has("temperature") && pd.has("pressure")))
        cfFatal("properties: liveFlash needs 'temperature' (K) and 'pressure' (Pa):"
                " the flash is a TP question, and taking one of them from a"
                " default would decide the phase without the user saying so");
    const scalar T = pd.getScalar("temperature");
    const scalar p = pd.getScalar("pressure");
    if (!(T > 0.0) || !std::isfinite(T))
        cfFatal("properties: temperature must be positive in kelvin, got " + num(T));
    if (!(p > 0.0) || !std::isfinite(p))
        cfFatal("properties: pressure must be positive in Pa, got " + num(p));

    cf::pvt::FlashControls fc;
    if (pd.has("flashTol"))
    {
        fc.tol = pd.getScalar("flashTol");
        if (!(fc.tol > 0.0) || !std::isfinite(fc.tol))
            cfFatal("properties: flashTol must be positive and finite, got "
                    + num(fc.tol));
    }
    if (pd.has("flashMaxIter"))
    {
        const scalar it = pd.getScalar("flashMaxIter");
        if (!(it >= 1.0) || !std::isfinite(it))
            cfFatal("properties: flashMaxIter must be at least 1, got " + num(it));
        fc.maxIter = static_cast<int>(it);
    }

    const cf::pvt::FlowPhaseProperties fp =
        cf::pvt::flowPhaseProperties(feed, T, p, fc);
    if (!fp.converged)
        cfFatal("properties: the flash at T " + num(T) + " K, p " + num(p)
                + " Pa did not converge (" + fp.message + ") -- refusing to run"
                  " a multiphase case on a state the fluid model cannot answer");
    if (fp.singlePhase)
        cfFatal("properties: the state at T " + num(T) + " K, p " + num(p)
                + " Pa is single-phase (beta " + num(fp.beta) + "): a multiphase"
                  " case needs both phases priced by the same flash, so move the"
                  " state or drop properties{} for scalar phase properties");
    if (!(fp.rhoL > 0.0) || !(fp.rhoV > 0.0) || !(fp.muL > 0.0) || !(fp.muV > 0.0)
        || !std::isfinite(fp.rhoL) || !std::isfinite(fp.rhoV)
        || !std::isfinite(fp.muL) || !std::isfinite(fp.muV))
        cfFatal("properties: the two-phase flash at T " + num(T) + " K, p "
                + num(p) + " Pa gave rhoL " + num(fp.rhoL) + ", rhoV "
                + num(fp.rhoV) + ", muL " + num(fp.muL) + ", muV " + num(fp.muV)
                + "; a phase the flash did not price (non-positive density or"
                  " viscosity) is not a fluid the solver may run on");

    out.enabled = true;
    out.model = "liveFlash";
    out.T = T;
    out.p = p;
    out.rhoL = fp.rhoL;
    out.rhoV = fp.rhoV;
    out.muL = fp.muL;
    out.muV = fp.muV;
    out.beta = fp.beta;

    if (pd.has("parachors"))
    {
        std::vector<scalar> ps;
        const Dictionary::Node& pn = pd.find("parachors");
        if (pn.kind == Dictionary::Kind::word && pn.word == "fromTable")
        {
            ps = cf::pvt::parachorsFromTableSi(feed.components());
        }
        else if (pn.kind == Dictionary::Kind::list)
        {
            ps = pd.getScalarList("parachors");
            if (ps.size() != feed.size())
                cfFatal("properties: parachors need one SI value per component ("
                        + std::to_string(ps.size()) + " given, "
                        + std::to_string(feed.size()) + " expected)");
            for (const scalar q : ps)
                if (!(q > 0.0) || !std::isfinite(q))
                    cfFatal("properties: parachors must be positive and finite"
                            " (N^0.25 m^2.75 / mol)");
        }
        else
        {
            cfFatal("properties: parachors must be fromTable or an SI list");
        }
        const scalar sigma = cf::pvt::weinaugKatzSurfaceTension(feed, T, p, ps);
        if (!(sigma > 0.0) || !std::isfinite(sigma))
            cfFatal("properties: the Weinaug-Katz surface tension at T " + num(T)
                    + " K, p " + num(p) + " Pa is " + num(sigma)
                    + "; a positive sigma needs a two-phase state");
        out.hasSigma = true;
        out.sigma = sigma;
    }
    else if (requireSigma)
    {
        cfFatal("properties: the case needs 'parachors' to evaluate the"
                " Weinaug-Katz surface tension (fromTable or one SI value per"
                " component in feed order); none was declared");
    }
    return out;
}

} // namespace cf
