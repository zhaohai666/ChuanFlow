#include "cf/coupling/CoupledNetwork.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "cf/common/Error.h"
#include "cf/common/Log.h"

namespace cf
{
namespace coupling
{
namespace
{

/// Standard gravity, the same number the 1D rows price their static heads with
/// (network.cpp's own file-local constant; the value must agree by definition).
constexpr double kGravity = 9.80665;

/// Coordinate band used to decide "same cross-section": geometric noise, not a
/// physical separation. Centroids of a structured block agree to ~1e-16, so a
/// band this wide collapses them into one section without ever merging two
/// cells of a mesh whose spacing is resolved.
scalar bandOf(scalar extent)
{
    return 1e-9 * std::max(extent, 1e-30);
}

std::vector<double> checkpointScalars(const Checkpoint& cp, const std::string& name,
                                      std::size_t expected)
{
    std::vector<double> v = cp.scalarArray(name);
    if (v.size() != expected)
        cfFatal("coupling checkpoint: array '" + name + "' has "
                + std::to_string(v.size()) + " entries, expected "
                + std::to_string(expected));
    return v;
}

/// §5.731 (MULTICKPT): the turbulence models whose entire evolving block state
/// is the pair of transported fields (k and the dissipation variable) plus nut
/// and the inlet Dirichlet values, which the block checkpoint carries. Models
/// with auxiliary transported / stress fields (transition gamma & Re_theta,
/// RSM stresses, DES/IDDES length banks, SAS, v2f, dynamic Smagorinsky /
/// WMLES closures) are refused loudly by checkpointUnsupportedPhysics().
bool turbulenceCheckpointCarried(const std::string& model)
{
    return model == "laminar" || model == "kEpsilon"
        || model == "kEpsilonRealizable" || model == "kEpsilonRNG"
        || model == "kOmegaSST" || model == "kOmega"
        || model == "kOmegaBSL" || model == "spalartAllmaras";
}

Vector patchAreaVector(const polyMesh& mesh, label patch)
{
    const auto& patches = mesh.patches();
    const polyMesh::Patch& pt = patches[static_cast<std::size_t>(patch)];
    const auto& sf = mesh.faceSf();
    Vector s = Vector::zero();
    for (label f = pt.start; f < pt.start + pt.size; ++f)
        s += sf[static_cast<std::size_t>(f)];
    return s;
}

/// Unit vector along mesh axis `axis` (0=x, 1=y, 2=z).
Vector unitAxis(int axis)
{
    Vector v = Vector::zero();
    v[axis] = 1.0;
    return v;
}

/// Full-precision number for the fatal messages: a stalled interface residual
/// is by definition small, and six digits would print it as 0.
std::string fmt(scalar v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

scalar dot(const std::vector<scalar>& a, const std::vector<scalar>& b)
{
    scalar s = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        s += a[i] * b[i];
    return s;
}

scalar norm(const std::vector<scalar>& a) { return std::sqrt(dot(a, a)); }

void axpy(std::vector<scalar>& y, const std::vector<scalar>& x, scalar a)
{
    for (std::size_t i = 0; i < y.size(); ++i)
        y[i] += a * x[i];
}

/// Interface quasi-Newton over the whole coefficient vector (Aitken / IQN-ILS).
///
/// The interface fixed point is `r(x) = g(x) - x = 0`, where `x` is the vector of
/// coefficients the network carries and `g(x)` what the partners report for the
/// rates that `x` delivers. Each pass supplies one secant pair, so the stored
/// pairs define an approximate inverse of `r'` on the subspace their `dr`
/// directions span; the step is Newton there and the plain relaxed step along the
/// directions nothing has been measured yet.
///
/// One edge and one stored pair is exactly Aitken's delta-squared step: the
/// residual's component along `dr` is projected out, so only the secant term
/// `dr·r` survives. That is the case the un-accelerated loop cannot do - a
/// strongly nonlinear partner makes the map's derivative far above 1, and plain
/// Gauss-Seidel then diverges however many passes it is given.
///
/// Vectors are normalised by each edge's starting coefficient, so the least
/// squares is not decided by which edge happens to carry the larger resistance.
class InterfaceQuasiNewton
{
public:
    InterfaceQuasiNewton(label history, scalar limit)
        : maxPairs_(history < 1 ? 1 : static_cast<std::size_t>(history)), limit_(limit)
    {}

    InterfaceQuasiNewton(const InterfaceQuasiNewton&) = delete;
    InterfaceQuasiNewton& operator=(const InterfaceQuasiNewton&) = delete;

    /// `x` is what `r` was measured at; returns the next `x`.
    std::vector<scalar> next(const std::vector<scalar>& x,
                             const std::vector<scalar>& r,
                             scalar relax)
    {
        if (hasPrev_)
        {
            std::vector<scalar> dx(x.size()), dr(r.size());
            for (std::size_t i = 0; i < dx.size(); ++i)
            {
                dx[i] = x[i] - xPrev_[i];
                dr[i] = r[i] - rPrev_[i];
            }
            note(std::move(dx), std::move(dr));
        }
        xPrev_ = x;
        rPrev_ = r;
        hasPrev_ = true;
        buildBasis(x.size());

        std::vector<scalar> perp = r;
        for (const std::vector<scalar>& q : pairsQ_)
            axpy(perp, q, -dot(q, r));

        std::vector<scalar> step;
        for (const scalar v : perp)
            step.push_back(relax * v);
        for (std::size_t j = 0; j < pairsQ_.size(); ++j)
            axpy(step, pairsX_[j], -dot(pairsQ_[j], r));

        const scalar rn = norm(r);
        const scalar sn = norm(step);
        if (limit_ > 0 && rn > 0 && sn > limit_ * rn)
        {
            const scalar cap = (limit_ * rn) / sn;
            for (scalar& v : step)
                v *= cap;
        }

        std::vector<scalar> out = x;
        axpy(out, step, 1.0);
        // a coefficient at or below zero would charge the network a drop that
        // opposes its own rate; a secant pair built from a far-from-linear map can
        // ask for that, so the step is floored at a millionth of the seed instead.
        for (scalar& v : out)
            if (!(v > 1e-6)) v = 1e-6;
        return out;
    }

    /// The map changed, so the pairs no longer measure it: a new time step solves
    /// a different interface problem even when the partners are unchanged.
    void reset()
    {
        windowX_.clear();
        windowR_.clear();
        pairsX_.clear();
        pairsQ_.clear();
        hasPrev_ = false;
    }

private:
    /// Record the pair just measured.
    void note(std::vector<scalar> dx, std::vector<scalar> dr)
    {
        if (!(norm(dr) > 0))
            return;
        windowX_.push_back(std::move(dx));
        windowR_.push_back(std::move(dr));
        while (windowX_.size() > maxPairs_)
        {
            windowX_.erase(windowX_.begin());
            windowR_.erase(windowR_.begin());
        }
    }

    /// Re-orthogonalise the window from the newest pair downwards. The newest pair
    /// is the best local description of the map, so it always keeps a column; an
    /// older one survives only for the directions the newer pair cannot see.
    /// Keeping the *oldest* instead is what freezes a single-edge interface: all
    /// its pairs are parallel, so only the first would ever be stored and every
    /// later step would be Newton on one stale measurement rather than a secant
    /// on the two most recent ones.
    void buildBasis(std::size_t size)
    {
        pairsX_.clear();
        pairsQ_.clear();
        for (std::size_t p = windowR_.size(); p-- > 0;)
        {
            std::vector<scalar> q = windowR_[p];
            std::vector<scalar> w = windowX_[p];
            const scalar raw = norm(q);
            // the same combinations on both vectors keep the secant condition
            // holding, and the dr columns then span an orthonormal basis, so the
            // least squares is a projection and needs no matrix solve.
            for (std::size_t j = 0; j < pairsQ_.size(); ++j)
            {
                const scalar s = dot(pairsQ_[j], q);
                axpy(q, pairsQ_[j], -s);
                axpy(w, pairsX_[j], -s);
            }
            const scalar kept = norm(q);
            if (!(kept > 1e-6 * raw))
                continue;   // adds no direction the newer pairs do not already have
            for (scalar& v : q) v /= kept;
            for (scalar& v : w) v /= kept;
            pairsQ_.push_back(std::move(q));
            pairsX_.push_back(std::move(w));
            if (pairsQ_.size() == size)
                break;   // the interface operator cannot have more rank than this
        }
    }

    std::vector<std::vector<scalar>> windowX_;
    std::vector<std::vector<scalar>> windowR_;
    std::vector<std::vector<scalar>> pairsX_;
    std::vector<std::vector<scalar>> pairsQ_;
    std::vector<scalar> xPrev_;
    std::vector<scalar> rPrev_;
    bool hasPrev_ = false;
    std::size_t maxPairs_;
    scalar limit_;
};

} // namespace

Rheology readPartnerRheology(const Dictionary& caseDict,
                             const std::string& edgeName)
{
    Rheology r;
    if (!caseDict.has("pipes")) return r;
    const Dictionary& pipes = caseDict.getDict("pipes");
    if (!pipes.has(edgeName)) return r;
    const Dictionary& pd = pipes.getDict(edgeName);
    r.flowIndex = pd.getScalarOr("flowIndex", 0.0);
    r.consistency = pd.getScalarOr("consistency", 0.0);
    r.yieldStress = pd.getScalarOr("yieldStress", 0.0);
    return r;
}

GeneralizedNewtonianControls readGeneralizedNewtonianControls(
    const Dictionary& caseDict)
{
    GeneralizedNewtonianControls ctl;
    if (!caseDict.has("detail")) return ctl;
    const Dictionary& detail = caseDict.getDict("detail");
    if (!detail.has("generalizedNewtonian")) return ctl;
    const Dictionary& gn = detail.getDict("generalizedNewtonian");
    ctl.shearFloor = gn.getScalarOr("shearFloor", ctl.shearFloor);
    ctl.regularization = gn.getScalarOr("regularization", ctl.regularization);
    ctl.relaxation = gn.getScalarOr("relaxation", ctl.relaxation);
    return ctl;
}

PhaseConfig readPhases(const Dictionary& detailDict)
{
    PhaseConfig cfg;
    if (!detailDict.has("phases")) return cfg;
    const Dictionary& pd = detailDict.getDict("phases");
    cfg.enabled = true;
    // 0 means "not declared": PhaseField substitutes the case's own rho/mu.
    cfg.rhoL = pd.getScalarOr("rhoL", 0.0);
    cfg.rhoG = pd.getScalarOr("rhoG", 0.0);
    cfg.muL = pd.getScalarOr("muL", 0.0);
    cfg.muG = pd.getScalarOr("muG", 0.0);
    if (cfg.rhoL < 0 || cfg.rhoG < 0 || cfg.muL < 0 || cfg.muG < 0)
        cfFatal("detailBlock: phases rhoL/rhoG/muL/muG cannot be negative");
    if (pd.has("gravity"))
    {
        const std::vector<double> g = pd.getScalarList("gravity");
        if (g.size() != 3 || !std::isfinite(g[0]) || !std::isfinite(g[1])
            || !std::isfinite(g[2]))
            cfFatal("detailBlock: phases gravity must be three finite"
                    " components (gx gy gz)");
        cfg.gravity = Vector(g[0], g[1], g[2]);
    }
    cfg.alpha0 = pd.getScalarOr("alpha0", 0.0);
    if (pd.has("alpha") && pd.has("alpha0"))
        cfFatal("detailBlock: phases alpha and alpha0 are mutually exclusive"
                " (one declares bands, the other a uniform fraction)");
    if (pd.has("alpha")) cfg.alphaBands = pd.getScalarList("alpha");
    if (cfg.alphaBands.empty() && !(cfg.alpha0 >= 0 && cfg.alpha0 <= 1))
        cfFatal("detailBlock: phases alpha0 must be in [0,1]");
    for (const scalar a : cfg.alphaBands)
        if (!(a >= 0 && a <= 1))
            cfFatal("detailBlock: every phases alpha band must be in [0,1]");
    if (!cfg.alphaBands.empty() && cfg.alphaBands.size() < 2)
        cfFatal("detailBlock: phases alpha needs at least two bands");
    const std::string mix = pd.getWordOr("viscosityMix", "no");
    if (mix != "yes" && mix != "no")
        cfFatal("detailBlock: phases viscosityMix is '" + mix
                + "'; it understands 'yes' and 'no'");
    cfg.viscosityMix = mix == "yes";
    // 5.661 (P0): the transported-alpha opt-in. Absent `transport`, the field
    // stays the frozen snapshot it always was, bit for bit.
    const std::string tr = pd.getWordOr("transport", "no");
    if (tr != "yes" && tr != "no")
        cfFatal("detailBlock: phases transport is '" + tr
                + "'; it understands 'yes' and 'no'");
    cfg.transport = tr == "yes";
    if (cfg.transport)
    {
        if (!cfg.alphaBands.empty())
            cfFatal("detailBlock: phases transport advects an inlet condition;"
                    " it cannot also carry frozen alpha bands (drop `alpha` or"
                    " `transport`)");
        cfg.alphaInlet = pd.getScalarOr("alphaInlet", cfg.alpha0);
        if (!(cfg.alphaInlet >= 0 && cfg.alphaInlet <= 1))
            cfFatal("detailBlock: phases alphaInlet must be in [0,1]");
        cfg.diffusivity = pd.getScalarOr("diffusivity", 0.0);
        if (!(cfg.diffusivity >= 0) || !std::isfinite(cfg.diffusivity))
            cfFatal("detailBlock: phases diffusivity must be finite and"
                    " non-negative (m2/s)");
        // 5.719 (P0-2): the EE/drift-flux slip. Any sign is legal (a positive
        // slip lets the declared phase run ahead, a negative one accumulates
        // holdup); the monotonicity bound against the plug speed is checked
        // per solve, where the rate is known.
        cfg.slipVelocity = pd.getScalarOr("slipVelocity", 0.0);
        if (!std::isfinite(cfg.slipVelocity))
            cfFatal("detailBlock: phases slipVelocity must be finite (m/s)");
    }
    else
    {
        if (pd.has("alphaInlet") || pd.has("diffusivity"))
            cfFatal("detailBlock: phases alphaInlet/diffusivity need"
                    " `transport yes`; a frozen field has no inlet condition to"
                    " advect and no diffusion to solve");
        if (pd.has("slipVelocity"))
            cfFatal("detailBlock: phases slipVelocity needs `transport yes`;"
                    " a frozen field has no flux to carry a drift velocity");
    }
    return cfg;
}

CompressibleConfig readCompressible(const Dictionary& detailDict)
{
    CompressibleConfig cfg;
    if (!detailDict.has("compressible")) return cfg;
    const Dictionary& cd = detailDict.getDict("compressible");
    cfg.enabled = true;
    cfg.pRef = cd.getScalarOr("pRef", 0.0);
    cfg.RsT = cd.getScalarOr("RsT", 0.0);
    // 0 means "not declared": solveCompressibleDuct substitutes rho*nu from
    // the case's own fluid, so `compressible{}` never invents a viscosity.
    cfg.mu = cd.getScalarOr("mu", 0.0);
    if (!(cfg.pRef > 0) || !std::isfinite(cfg.pRef))
        cfFatal("detailBlock: compressible pRef must be a finite positive"
                " absolute pressure (Pa)");
    if (!(cfg.RsT > 0) || !std::isfinite(cfg.RsT))
        cfFatal("detailBlock: compressible RsT (R_specific*T) must be finite"
                " and positive (m2/s2)");
    if (cfg.mu < 0 || !std::isfinite(cfg.mu))
        cfFatal("detailBlock: compressible mu cannot be negative or non-finite");
    return cfg;
}

void ThermalCouplingConfig::validate() const
{
    if (!enabled) return;
    if (!std::isfinite(sourceTemperature) || !std::isfinite(initial1dTemperature)
        || !std::isfinite(wallTemperature))
        cfFatal("coupling: thermal temperatures must all be finite");
    if (!(capacity1d > 0) || !std::isfinite(capacity1d))
        cfFatal("coupling: thermal capacity1d must be finite and positive (J/K)");
    if (!(length > 0) || !std::isfinite(length))
        cfFatal("coupling: thermal length must be finite and positive (m)");
    if (!(relax > 0 && relax <= 1) || !std::isfinite(relax))
        cfFatal("coupling: thermal relax must be in (0, 1]");
    if (!(tolerance > 0) || !std::isfinite(tolerance))
        cfFatal("coupling: thermal tolerance must be finite and positive (K)");
    if (wallPatch.empty())
        cfFatal("coupling: thermal{} needs a wallPatch name when enabled");
    energy.validate();
}

ThermalCouplingConfig readThermalCoupling(const Dictionary& detailDict)
{
    ThermalCouplingConfig cfg;
    if (!detailDict.has("thermal"))
    {
        if (detailDict.has("energy"))
            cfFatal("detailBlock: energy{} is declared without thermal{}; the"
                    " coupling app would solve a temperature field no edge"
                    " could read");
        return cfg;
    }
    const Dictionary& td = detailDict.getDict("thermal");
    if (td.has("enabled") && !td.getBool("enabled"))
    {
        if (detailDict.has("energy"))
            cfFatal("detailBlock: energy{} is declared while thermal enabled no;"
                    " the coupling app would solve a field no edge could read");
        return cfg;
    }
    cfg.enabled = true;
    cfg.sourceTemperature = td.getScalarOr("sourceTemperature", 0.0);
    cfg.initial1dTemperature = td.getScalarOr("initial1dTemperature", 0.0);
    cfg.capacity1d = td.getScalarOr("capacity1d", 0.0);
    cfg.relax = td.getScalarOr("relax", cfg.relax);
    cfg.tolerance = td.getScalarOr("tolerance", cfg.tolerance);
    cfg.length = td.getScalarOr("length", 0.0);
    cfg.wallPatch = td.getWordOr("wallPatch", "");
    cfg.wallTemperature = td.getScalarOr("wallTemperature", 0.0);
    if (!detailDict.has("energy"))
        cfFatal("detailBlock: thermal{} needs an energy{} block in the same"
                " detail{} dictionary");
    cfg.energy = EnergyProps::fromCase(detailDict);
    cfg.validate();
    return cfg;
}

PhaseField::PhaseField(const polyMesh& mesh, int axis, int flowSign,
                       scalar rhoRef, scalar nuRef, const PhaseConfig& cfg)
{
    const label nC = mesh.nCells();
    const auto& centres = mesh.cellCentres();
    const scalar lo = mesh.minX()[axis];
    const scalar hi = mesh.maxX()[axis];
    const scalar span = hi - lo;
    if (!(span > 0))
        cfFatal("detailBlock: the phase field needs a non-degenerate flow axis");
    const scalar inletCoord = flowSign > 0 ? lo : hi;

    alpha_.assign(static_cast<std::size_t>(nC), 0);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        scalar s = (centres[u][axis] - inletCoord) * flowSign / span;
        s = std::clamp(s, 0.0, std::nextafter(1.0, 0.0));
        if (cfg.alphaBands.empty()) alpha_[u] = cfg.alpha0;
        else
        {
            const std::size_t k = std::min(
                static_cast<std::size_t>(s * cfg.alphaBands.size()),
                cfg.alphaBands.size() - 1);
            alpha_[u] = cfg.alphaBands[k];
        }
    }

    // 5.661 (P0): keep the constitutive constants and the mesh so the
    // transported refresh rebuilds the mixture exactly as the frozen init does.
    mesh_ = &mesh;
    axis_ = axis;
    flowSign_ = flowSign;
    rhoRef_ = rhoRef;
    nuRef_ = nuRef;
    gravity_ = cfg.gravity;
    viscosityMix_ = cfg.viscosityMix;
    rhoL_ = cfg.rhoL > 0 ? cfg.rhoL : rhoRef;
    rhoG_ = cfg.rhoG > 0 ? cfg.rhoG : rhoRef;
    const scalar muRef = rhoRef * nuRef;
    muL_ = cfg.muL > 0 ? cfg.muL : muRef;
    muG_ = cfg.muG > 0 ? cfg.muG : muRef;
    rebuildMixing();
}

void PhaseField::rebuildMixing()
{
    const polyMesh& mesh = *mesh_;
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    const auto& centres = mesh.cellCentres();

    scalar totalV = 0, rhoSum = 0, muSum = 0, alphaSum = 0;
    buoy_.assign(static_cast<std::size_t>(nC), Vector::zero());
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar a = alpha_[u];
        const scalar rhoM = a * rhoL_ + (1.0 - a) * rhoG_;
        const scalar muM = a * muL_ + (1.0 - a) * muG_;
        // The kernel's p is kinematic. An acceleration g*rho_m/rho_ref
        // therefore becomes, once measure() multiplies p by rho_ref, the
        // physical head gradient rho_m*g -- only the LIQUID share of a cell
        // is heavy, exactly the 5.77 distributed-threshold idea one dimension
        // up.
        buoy_[u] = gravity_ * (rhoM / rhoRef_);
        totalV += vol[u];
        rhoSum += vol[u] * rhoM;
        muSum += vol[u] * muM;
        alphaSum += vol[u] * a;
    }
    alphaMean_ = alphaSum / totalV;
    rhoMean_ = rhoSum / totalV;
    muMean_ = muSum / totalV;

    nuFace_.assign(static_cast<std::size_t>(mesh.nFaces()), nuRef_);
    if (viscosityMix_)
    {
        const Field<label>& owner = mesh.owner();
        const Field<label>& neighbour = mesh.neighbour();
        for (label f = 0; f < mesh.nFaces(); ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            scalar a = alpha_[static_cast<std::size_t>(owner[u])];
            if (f < mesh.nInternalFaces())
                a = 0.5 * (a + alpha_[static_cast<std::size_t>(neighbour[u])]);
            nuFace_[u] = (a * muL_ + (1.0 - a) * muG_) / rhoRef_;
        }
    }

    // The reported drop is p(first section centre) - p(last section centre),
    // so the head it integrates spans the CELL CENTRES, not the whole block
    // bounding box: on a uniform Nx-cell line that is (Nx-1)/Nx of L. Using
    // the bounding box here would overstate the body force by one cell.
    scalar cMin = centres[0][axis_], cMax = centres[0][axis_];
    for (label c = 1; c < nC; ++c)
    {
        const scalar xc = centres[static_cast<std::size_t>(c)][axis_];
        cMin = std::min(cMin, xc);
        cMax = std::max(cMax, xc);
    }
    const scalar spanMeasure = cMax - cMin;
    const scalar gFlow = dot(gravity_, unitAxis(axis_) * scalar(flowSign_));
    bodyDropPa_ = -rhoMean_ * gFlow * spanMeasure;
}

void PhaseField::restoreAlpha(const Field<scalar>& alpha)
{
    if (alpha.size() != alpha_.size())
        cfFatal("detailBlock: restored phase field has "
                + std::to_string(alpha.size()) + " cells, expected "
                + std::to_string(alpha_.size()));
    alpha_ = alpha;
    if (alphaField_) alphaField_->internalField() = alpha;
    // The first sweep of a restart asks buoyancyForce() (and viscosityMix's
    // nuFace) before correctEnergy() runs, so the derived state follows the
    // restored field at once instead of resting on the constructor's alpha0.
    rebuildMixing();
}

void PhaseField::initTransport(const volVectorField& U, const surfaceScalarField& phi,
                               label inletPatch, label outletPatch,
                               const Schemes& schemes,
                               scalar alphaInlet, scalar diffusivity,
                               scalar slipVelocity)
{
    transport_ = true;
    U_ = &U;
    phi_ = &phi;
    inletPatch_ = inletPatch;
    outletPatch_ = outletPatch;
    schemes_ = schemes;
    alphaInlet_ = alphaInlet;
    diffusivity_ = diffusivity;
    slipVelocity_ = slipVelocity;
    // The alpha field rides the block's mesh; its inlet carries the prescribed
    // liquid fraction, every other patch is zero-gradient (walls included), so
    // the steady transport fills the duct from the inlet condition alone.
    alphaField_ = std::make_unique<volScalarField>(*mesh_, "alpha", alphaInlet_);
    alphaField_->internalField() = alpha_;
    for (label p = 0; p < mesh_->nPatches(); ++p)
        alphaField_->setPatchValue(p, "zeroGradient", 0.0);
    alphaField_->setPatchValue(inletPatch_, "fixedValue", alphaInlet_);
    // 5.719: the drift monotonicity bound is stated against the plug speed, so
    // the inlet area is precomputed once from the same faces the balance reads.
    const auto& patches = mesh_->patches();
    const auto& sf = mesh_->faceSf();
    const polyMesh::Patch& pin = patches[static_cast<std::size_t>(inletPatch_)];
    for (label j = 0; j < pin.size; ++j)
        inletArea_ += mag(sf[static_cast<std::size_t>(pin.start + j)]);
}

void PhaseField::correctEnergy(scalar dt)
{
    if (!transport_) return;  // frozen field: algebraic, nothing to refresh
    (void)dt;
    const polyMesh& mesh = *mesh_;
    // One steady advection(-diffusion) pass for the liquid fraction against the
    // flux the momentum solve just produced: div(phi, alpha) - lap(D, alpha) = 0.
    // Upwind keeps alpha bounded in [0,1] for a divergence-free flux; the inlet
    // fixedValue / outlet zeroGradient pair makes the duct fill from the inlet.
    // 5.719: with a declared Wallis drift the phase flux is
    //   j_l = alpha*phi + alpha*(1-alpha)*u_s*(Sf . flowAxis)
    // and the drift half enters as an EXPLICIT face-flux source (it must not be
    // folded into phi: the upwind kernel would multiply it by alpha a second
    // time). On the inlet plane the mixture is made, so the declared
    // composition enters with no drift; inside and on the outlet it develops.
    const scalar uS = slipVelocity_;
    const Vector flowAxis = unitAxis(axis_) * scalar(flowSign_);
    const auto& sfAll = mesh.faceSf();
    const auto& ownAll = mesh.owner();
    const auto& nbAll = mesh.neighbour();
    const label nInt = mesh.nInternalFaces();
    const Field<scalar>& phivIn = phi_->values();
    if (uS != 0)
    {
        // The face flux F(alpha) = alpha*u + u_s*alpha*(1-alpha) must be
        // monotone in alpha for the upwind solve to have the bounded root the
        // analytic holdup comes from: F'(alpha) = u + u_s*(1-2*alpha) >=
        // u - |u_s| per unit area, i.e. |u_s| < the plug speed. Refuse with
        // both numbers rather than converge to a spurious branch.
        scalar qIn = 0;
        const auto& patches = mesh.patches();
        const polyMesh::Patch& pin = patches[static_cast<std::size_t>(inletPatch_)];
        for (label j = 0; j < pin.size; ++j)
            qIn += -phivIn[static_cast<std::size_t>(pin.start + j)];
        const scalar uPlug = inletArea_ > 0 ? qIn / inletArea_ : 0;
        if (!(std::abs(uS) < 0.9 * uPlug))
            cfFatal("detailBlock: phases slipVelocity "
                    + std::to_string(uS) + " m/s is not below 0.9x the plug"
                    " speed " + std::to_string(uPlug) + " m/s of this pass;"
                    " the drift flux alpha*u + u_s*alpha*(1-alpha) would not be"
                    " monotone in alpha and the upwind holdup has no bounded"
                    " root");
    }
    // 5.719: the drift half of the phase flux enters the upwind transport as a
    // Newton-linearized face flux (derivative on the upwind coefficient,
    // constant on the right-hand side), so the transport solve runs as an
    // inner Newton loop - assemble with the current alpha, solve, repeat until
    // the field stops moving. Without a declared slip the map is linear and
    // the first solve IS the fixed point, so the loop runs once - the old
    // path, bit for bit. Boundary faces: the outlet carries the drift, the
    // inlet does not (the declared composition enters the duct, the slip
    // develops inside), and walls/symmetry drop out on their own through
    // Sf.flowAxis == 0.
    //
    // The drift rides the faces whose mixture flux actually ADVANCES along
    // the declared axis (theta below). Wherever the local flow runs along the
    // axis at least as fast as the slip, theta is 1 and the drift is exactly
    // the declared Wallis term alpha*(1-alpha)*u_s (the duct core, where the
    // analytic holdup root lives).
    const auto& patches = mesh.patches();
    const polyMesh::Patch& pin = patches[static_cast<std::size_t>(inletPatch_)];
    Field<scalar>& a = alphaField_->internalField();
    const int maxPic = uS != 0 ? 500 : 1;
    bool picConverged = false;
    for (int pic = 0; pic < maxPic && !picConverged; ++pic)
    {
        fvMatrix eqn(mesh, viewOf(*alphaField_), "alphaEqn");
        eqn.schemes() = schemes_;
        eqn.schemes().relaxation = 1.0;
        fvm::div(eqn, phi_->values(), "upwind");
        if (diffusivity_ > 0)
            fvm::laplacian(eqn, diffusivity_, schemes_.laplacian, -1);
        if (uS != 0)
        {
            // 5.719: the drift face flux d(alpha_up) = theta*u_s*alpha_up*
            // (1-alpha_up)*Sf.flowAxis enters the upwind transport NEWTON-
            // linearized, not as a lagged explicit source: its derivative
            // joins the upwind coefficient the div scheme already built (so
            // the matrix stays an M-matrix - |d'| <= |phi_f| by the theta
            // bound) and the constant part joins the right-hand side. A
            // lagged Picard here crawls against the [0,1] clamp on the wall
            // cells (an undamped update limit-cycles at the clamp's own
            // amplitude); the Newton form converges in a handful of passes.
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const scalar sfa = dot(sfAll[u], flowAxis);
                if (sfa == 0) continue;  // walls / symmetry: no axial drift
                const bool internal = f < nInt;
                if (!internal && f >= pin.start && f < pin.start + pin.size)
                    continue;  // the inlet composition enters with no drift
                const label o = ownAll[u];
                const bool upIsOwner = phivIn[u] >= 0;
                const std::size_t upC = static_cast<std::size_t>(
                    upIsOwner ? o : nbAll[u]);
                const scalar up = a[upC];
                // forward-flux damping: the drift rides only the faces whose
                // mixture advances along the declared axis, scaled by how far
                // that face's flux can carry the slip. Both sides are volume
                // rates (m3/s): the face's flux signed along the axis against
                // the slip flux through the same face. Wherever the local
                // flow runs along the axis at least as fast as the slip,
                // theta is 1 and the drift is exactly the declared Wallis
                // term (the duct core, where the analytic holdup root lives);
                // where it is slower the drift fades with it; and on a face
                // whose flow runs AGAINST the axis theta is 0 - a constant
                // slip closure has nothing to say inside a reversed eddy,
                // and pumping one there traps the liquid fraction at the
                // clamp.
                const scalar fwdFlux = phivIn[u] * (sfa > 0 ? 1.0 : -1.0);
                const scalar slipFlux = std::abs(uS * sfa);
                const scalar theta =
                    fwdFlux > 0 ? std::min(1.0, fwdFlux / slipFlux) : 0.0;
                if (theta == 0) continue;
                const scalar dprimeRaw = theta * uS * (1.0 - 2.0 * up) * sfa;
                const scalar dprev = theta * uS * up * (1.0 - up) * sfa;
                // Under-linearize where the Newton derivative would cancel the
                // advective diagonal: a wall cell pinned at the clamp with a
                // local flux at the slip bound has d' = -phi exactly, and a
                // zero diagonal stalls the linear solve. The floor keeps the
                // M-matrix strictly dominant; the loop's fixed point satisfies
                // the TRUE face flux either way, because at a_new == a_prev
                // the assembled row reduces to phi*a + d(a) whatever d' was.
                const scalar dFloor = -0.9 * phivIn[u];
                const scalar dprime = std::max(dprimeRaw, dFloor);
                const scalar dConst = dprev - dprime * up;
                if (upIsOwner)
                {
                    eqn.addDiag(o, 0, dprime);
                    eqn.addRhs(o, 0, -dConst);
                    if (internal)
                    {
                        eqn.addOffDiag(nbAll[u], o, 0, -dprime);
                        eqn.addRhs(nbAll[u], 0, dConst);
                    }
                }
                else
                {
                    eqn.addOffDiag(o, nbAll[u], 0, dprime);
                    eqn.addRhs(o, 0, -dConst);
                    if (internal)
                    {
                        eqn.addDiag(nbAll[u], 0, -dprime);
                        eqn.addRhs(nbAll[u], 0, dConst);
                    }
                }
            }
        }
        // the drift loop needs the linear solve tighter than the loop
        // tolerance itself, else the iteration floors at the solve residual
        const SolverReport rep =
            eqn.solve(fvMatrix::Controls{uS != 0 ? 1e-11 : 1e-10, 2000, 0, "",
                                         nullptr});
        if (!rep.converged)
            cfFatal("detailBlock: the transported alpha equation did not"
                    " converge (residual " + std::to_string(rep.finalResidual)
                    + ")");
        const Field<scalar> aOld = a;
        Field<scalar> aSolved = eqn.solution()[0];
        for (scalar& v : aSolved) v = std::clamp(v, 0.0, 1.0);
        a = aSolved;
        scalar worst = 0;
        for (std::size_t c = 0; c < a.size(); ++c)
            worst = std::max(worst, std::abs(a[c] - aOld[c]));
        // 5.719: where the local mixture flux barely carries the slip the
        // damped closure has phi == theta*u_s*|Sf| per face identically, and
        // at the pure-liquid clamp the cell balance derivative vanishes - a
        // DEGENERATE (double) root. There the per-pass field change decays
        // only like O(1-alpha) while the true balance residual decays like
        // O((1-alpha)^2), so a |Delta alpha| stopping rule crawls past any
        // pass budget on a field that is already a fixed point to tolerance.
        // Accept the loop on the statement the fixed point must satisfy: the
        // discrete alpha balance below, per cell, against the inlet alpha
        // flux - the same face fluxes the outlet ledger reports. A genuine
        // limit cycle or divergence keeps a large residual and still dies on
        // the pass budget.
        scalar worstRes = 0;
        if (uS != 0)
        {
            std::vector<scalar> res(mesh.cellCentres().size(), 0.0);
            scalar fluxInScale = 0;
            for (label j = 0; j < pin.size; ++j)
                fluxInScale +=
                    -phivIn[static_cast<std::size_t>(pin.start + j)]
                    * alphaInlet_;
            fluxInScale = std::max(std::abs(fluxInScale), 1e-30);
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const scalar sfa = dot(sfAll[u], flowAxis);
                const scalar phif = phivIn[u];
                scalar af = 0, driftSfa = sfa;
                if (f >= nInt)
                {
                    if (f >= pin.start && f < pin.start + pin.size)
                    {
                        af = alphaInlet_;  // the declared composition, no drift
                        driftSfa = 0;
                    }
                    else
                        af = alphaField_->faceValue(f);
                }
                else
                {
                    const bool upIsOwner = phif >= 0;
                    af = a[static_cast<std::size_t>(
                        upIsOwner ? ownAll[u] : nbAll[u])];
                }
                scalar d = 0;
                if (driftSfa != 0)
                {
                    const scalar fwdFlux = phif * (sfa > 0 ? 1.0 : -1.0);
                    const scalar theta =
                        fwdFlux > 0
                            ? std::min(1.0, fwdFlux / std::abs(uS * sfa))
                            : 0.0;
                    d = theta * uS * af * (1.0 - af) * sfa;
                }
                const scalar F = phif * af + d;
                if (F == 0) continue;
                res[static_cast<std::size_t>(ownAll[u])] += F;
                if (f < nInt)
                    res[static_cast<std::size_t>(nbAll[u])] -= F;
            }
            for (const scalar r : res)
                worstRes = std::max(worstRes, std::abs(r));
            if (worstRes <= 1e-9 * fluxInScale)
                picConverged = true;
        }
        // no slip: the map is linear, the first solve IS the fixed point, and
        // the field moved from its initial guess - there is nothing to iterate
        picConverged = picConverged || uS == 0 || worst <= 1e-10;
    }
    if (!picConverged)
        cfFatal("detailBlock: the drift-flux alpha Picard did not converge"
                " within " + std::to_string(maxPic) + " passes");
    alpha_ = a;
    rebuildMixing();

    // The discrete conservation statement: net alpha flux out of the outlet
    // minus into the inlet, relative to the inlet alpha flux. phi is the volume
    // flux (m3/s) per face, outward on the inlet patch, so the inlet alpha flux
    // is -sum_inlet phi*alphaInlet and the outlet is sum_outlet phi*alpha_face
    // (+ the drift the outlet carries, which the inlet deliberately does not:
    // the declared composition enters the duct, the slip develops inside).
    const Field<scalar>& phiv = phi_->values();
    scalar fluxIn = 0, fluxOut = 0, alphaOutNum = 0;
    for (label j = 0; j < pin.size; ++j)
    {
        const std::size_t f = static_cast<std::size_t>(pin.start + j);
        fluxIn += -phiv[f] * alphaInlet_;
    }
    const polyMesh::Patch& pout = patches[static_cast<std::size_t>(outletPatch_)];
    for (label j = 0; j < pout.size; ++j)
    {
        const std::size_t f = static_cast<std::size_t>(pout.start + j);
        const scalar af = alphaField_->faceValue(static_cast<label>(f));
        scalar d = 0;
        if (uS != 0)
        {
            // the same forward-flux damping the equation's drift uses, so the
            // balance below is the statement the discrete solve actually
            // satisfies, not a prettier one
            const scalar sfa = dot(sfAll[f], flowAxis);
            const scalar fwdFlux = phiv[f] * (sfa > 0 ? 1.0 : -1.0);
            const scalar theta =
                fwdFlux > 0
                    ? std::min(1.0, fwdFlux / std::abs(uS * sfa))
                    : 0.0;
            d = theta * uS * af * (1.0 - af) * sfa;
        }
        fluxOut += phiv[f] * af + d;
        alphaOutNum += phiv[f] * af;
    }
    scalar qOut = 0;
    for (label j = 0; j < pout.size; ++j)
        qOut += phiv[static_cast<std::size_t>(pout.start + j)];
    alphaOutlet_ = qOut > 0 ? alphaOutNum / qOut : alphaInlet_;
    const scalar scale = std::max(std::abs(fluxIn), 1e-30);
    fluxImbalance_ = std::abs(fluxOut - fluxIn) / scale;
}

DetailBlock::DetailBlock(polyMesh mesh, scalar nu, scalar rho,
                         const Schemes& schemes, const SimpleControls& ctl,
                         scalar probeMin, scalar probeMax,
                         const TurbulenceConfig& turb,
                         const std::string& inletShape,
                         const Rheology& rheology,
                         const GeneralizedNewtonianControls& gnCtl,
                         const PhaseConfig& phases,
                         const CompressibleConfig& compressible,
                         const ThermalCouplingConfig& thermal,
                         std::unique_ptr<IProperties> props)
    : mesh_(std::move(mesh)),
      nu_(nu),
      rho_(rho),
      rhoEff_(rho),
      schemes_(schemes),
      ctl_(ctl),
      probeMin_(probeMin),
      probeMax_(probeMax),
      turb_(turb),
      inletShape_(inletShape),
      U_(mesh_, "U"),
      p_(mesh_, "p"),
      phi_(mesh_, "phi", 0.0),
      rheology_(rheology),
      gnCtl_(gnCtl),
      phaseCfg_(phases),
      compressCfg_(compressible),
      thermalCfg_(thermal)
{
    if (!(nu_ > 0) || !(rho_ > 0))
        cfFatal("detailBlock: nu and rho must be positive");
    turb_.validate();

    // 5.419 (T22): a unified-PVT provider owns the block's SIMPLE momentum
    // diffusion and prices the kinematic-pressure-to-Pascal scale at the flashed
    // density. It is the block's ONLY viscosity law, so every other owner of that
    // law -- a RANS model, a shear-thinning fluid, a mixed-phase viscosity, or a
    // compressible march that computes its own state -- is refused rather than
    // silently overridden (5.63's single-owner rule, the same rule the phase and
    // thermal fields above obey). A null provider (every case that has ever run)
    // leaves rhoEff_ == rho_ and ctl_.props == nullptr: the old solve, bit for bit.
    if (props)
    {
        if (turb_.model != "laminar")
            cfFatal("detailBlock: a `properties{}` block and a '" + turb_.model
                    + "' turbulence model cannot both supply the per-face"
                      " viscosity");
        if (!rheology_.isNewtonian())
            cfFatal("detailBlock: a `properties{}` block and a non-Newtonian fluid"
                    " cannot both supply the per-face viscosity");
        if (phases.enabled && phases.viscosityMix)
            cfFatal("detailBlock: a `properties{}` block and `phases viscosityMix`"
                    " cannot both own the per-face viscosity");
        if (compressCfg_.enabled)
            cfFatal("detailBlock: a `properties{}` block and a `compressible{}`"
                    " march cannot both own the partner's density and viscosity");
        rhoEff_ = static_cast<scalar>(mesh_.cellVolumes().size());
        if (rhoEff_ > 0)
        {
            const auto& vol = mesh_.cellVolumes();
            const auto& rc = props->rhoCell();
            scalar num = 0, den = 0;
            for (std::size_t u = 0; u < vol.size() && u < rc.size(); ++u)
            {
                num += rc[u] * vol[u];
                den += vol[u];
            }
            if (den > 0 && num > 0) rhoEff_ = num / den;
        }
        ctl_.props = props.get();
        props_ = std::move(props);
    }

    // The solver owns ONE per-face viscosity hook. A RANS model supplies
    // nu + nut through it; a generalized-Newtonian fluid supplies the whole
    // effective viscosity through it. Asking both would silently discard one
    // of the two laws, so it is refused rather than resolved by precedence.
    // Every case that declares no rheology takes neither path and solves
    // exactly the constant-nu equation it always did.
    if (!rheology_.isNewtonian())
    {
        if (turb_.model != "laminar")
            cfFatal("detailBlock: a non-Newtonian fluid and a '"
                    + turb_.model + "' turbulence model cannot both supply"
                    " the per-face viscosity");
        nonNewtonian_ = std::make_unique<GeneralizedNewtonianViscosity>(
            mesh_, U_, rho_, nu_, rheology_, schemes_, gnCtl_);
    }

    // Whether this region carries its own acceleration is the case's statement,
    // not the interface's: `schemes{ ddt Euler; }` in the block's own dict. Only
    // the two words the kernel implements are accepted, because a block that
    // quietly ignored a third would report a quasi-steady drop and let the
    // interface charge it to a momentum row it never solved.
    if (schemes_.ddt == "steady") unsteady_ = false;
    else if (schemes_.ddt == "Euler") unsteady_ = true;
    else
        cfFatal("detailBlock: schemes ddt is '" + schemes_.ddt
                + "'; a detailed region understands 'steady' and 'Euler'");

    for (label patch = 0; patch < mesh_.nPatches(); ++patch)
    {
        const std::string& type = mesh_.patches()[static_cast<std::size_t>(patch)].type;
        if (type == "inlet" && inletPatch_ < 0) inletPatch_ = patch;
        else if (type == "outlet" && outletPatch_ < 0) outletPatch_ = patch;
    }
    if (inletPatch_ < 0 || outletPatch_ < 0)
        cfFatal("detailBlock: the detailed region needs one patch of type inlet"
                " and one of type outlet (found inlet "
                + std::to_string(inletPatch_) + ", outlet "
                + std::to_string(outletPatch_) + ")");

    const Vector inSf = patchAreaVector(mesh_, inletPatch_);
    const Vector outSf = patchAreaVector(mesh_, outletPatch_);
    inletArea_ = mag(inSf);
    if (!(inletArea_ > 0))
        cfFatal("detailBlock: the inlet patch has no area");
    if (mag(inSf + outSf) > 1e-6 * inletArea_)
        cfFatal("detailBlock: the inlet and outlet patches are not opposed"
                " (their area vectors do not cancel to 1e-6 of the inlet area)");

    // The flow axis and direction come from the mesh: the inlet patch's area
    // vector points OUT of the region, so its dominant component names the
    // axis and its sign says which end is upstream. Nothing here assumes the
    // detailed region lies along x.
    const Vector nrm = inSf * (1.0 / inletArea_);
    axis_ = 0;
    if (std::abs(nrm[1]) > std::abs(nrm[axis_])) axis_ = 1;
    if (std::abs(nrm[2]) > std::abs(nrm[axis_])) axis_ = 2;
    flowSign_ = nrm[axis_] < 0 ? 1 : -1;

    buildSections();
    buildInletProfile();

    // 5.78: the phase field owns the per-cell body force hook unconditionally,
    // but shares the ONE per-face viscosity hook with RANS and with the
    // generalized-Newtonian law. Asking for two owners of that hook is refused
    // rather than silently resolved by precedence (5.63's rule).
    if (phaseCfg_.enabled)
    {
        if (phaseCfg_.viscosityMix && !rheology_.isNewtonian())
            cfFatal("detailBlock: phases viscosityMix and a non-Newtonian"
                    " fluid cannot both own the per-face viscosity");
        if (phaseCfg_.viscosityMix && turb_.model != "laminar")
            cfFatal("detailBlock: phases viscosityMix and the '"
                    + turb_.model + "' turbulence model cannot both own the"
                    " per-face viscosity");
        phase_ = std::make_unique<PhaseField>(mesh_, axis_, flowSign_, rho_,
                                              nu_, phaseCfg_);
        // 5.661 (P0): arm the transported-alpha path. It refreshes inside the
        // steady SIMPLE sweep, so a region carrying its own du/dt (ddt Euler)
        // would need a transient alpha history this increment does not solve;
        // and a unified-PVT provider already owns the block's density/viscosity
        // answer, so the two are refused rather than resolved by precedence.
        if (phaseCfg_.transport)
        {
            if (unsteady_)
                cfFatal("detailBlock: phases transport is a steady field-level"
                        " exchange; schemes ddt 'Euler' would ask it for a"
                        " transient alpha history it does not solve");
            if (props_)
                cfFatal("detailBlock: phases transport and a `properties{}`"
                        " provider cannot both own the partner's mixture state");
            phase_->initTransport(U_, phi_, inletPatch_, outletPatch_, schemes_,
                                  phaseCfg_.alphaInlet, phaseCfg_.diffusivity,
                                  phaseCfg_.slipVelocity);
        }
    }

    // 5.79: the compressible duct computes its own density and viscosity
    // station by station. Sharing the block with a frozen phase field, a
    // generalized-Newtonian law, a RANS wall model or an unsteady level would
    // leave two owners of the same constitutive answer, so every combination
    // is refused rather than resolved by precedence (5.63's rule).
    if (compressCfg_.enabled)
    {
        if (phaseCfg_.enabled)
            cfFatal("detailBlock: compressible and phases cannot both own the"
                    " partner's density");
        if (!rheology_.isNewtonian())
            cfFatal("detailBlock: compressible and a non-Newtonian fluid"
                    " cannot both own the partner's viscosity");
        if (turb_.model != "laminar")
            cfFatal("detailBlock: compressible and the '" + turb_.model
                    + "' turbulence model cannot both own the partner's"
                    " viscosity");
        if (schemes_.ddt != "steady")
            cfFatal("detailBlock: a compressible partner is quasi-steady;"
                    " schemes ddt '" + schemes_.ddt + "' would give it a"
                    " history lossAt(q) cannot carry");
    }

    // A thermal partner owns the SIMPLE energy hook. This increment keeps it
    // single-owner and steady: a phase field, a compressible march, a RANS or
    // non-Newtonian wall model, or a region carrying its own du/dt would each
    // claim the same constitutive answer, so every such combination is refused
    // rather than silently resolved by precedence.
    if (thermalCfg_.enabled)
    {
        if (compressCfg_.enabled || phaseCfg_.enabled || !rheology_.isNewtonian()
            || turb_.model != "laminar" || unsteady_)
            cfFatal("detailBlock: thermal coupling is only available on a"
                    " steady Newtonian laminar block without phases or a"
                    " compressible march; this increment owns the energy hook"
                    " and refuses to share it");
        thermalWallPatch_ = mesh_.patchIdByName(thermalCfg_.wallPatch);
        if (thermalWallPatch_ == inletPatch_ || thermalWallPatch_ == outletPatch_)
            cfFatal("detailBlock: thermal wallPatch '" + thermalCfg_.wallPatch
                    + "' is the inlet or outlet patch; the heat boundary must"
                      " be on a separate wall");
        thermalInletT_ = thermalCfg_.initial1dTemperature;
        energy_ = std::make_unique<EnergyModel>(mesh_, phi_, schemes_,
                                                thermalCfg_.energy, nu_);
        volScalarField& t = energy_->temperature();
        t.setPatchValue(inletPatch_, "fixedValue", thermalInletT_);
        t.setPatchValue(thermalWallPatch_, "fixedValue", thermalCfg_.wallTemperature);
        energy_->initialize();
    }
}

void DetailBlock::setThermalBoundary(scalar temperature)
{
    if (!energy_) return;
    thermalInletT_ = temperature;
    energy_->temperature().setPatchValue(inletPatch_, "fixedValue", temperature);
}

ThermalLedger DetailBlock::thermalLedger() const
{
    ThermalLedger ledger;
    if (!energy_) return ledger;
    ledger.enabled = true;
    ledger.inletTemperature = thermalInletT_;
    ledger.wallHeatRate = energy_->patchHeatRate(thermalWallPatch_);
    ledger.inletHeatRate = energy_->patchHeatRate(inletPatch_);
    ledger.enthalpyOut = energy_->netEnthalpyRate();
    ledger.heatBalance = ledger.wallHeatRate + ledger.inletHeatRate
                       + energy_->volumetricHeatRate() - ledger.enthalpyOut;
    ledger.length = thermalCfg_.length;
    return ledger;
}

// §5.731 (MULTICKPT): the warm-start state the next `lossAt` accelerates
// from. Velocity, pressure and face fluxes cover every block; an unsteady
// block adds the level history its du/dt row is assembled against. Each
// physics adds its own field: turbulence carries k, the dissipation variable
// and nut plus the inlet values those fields were seeded with (the model is
// created lazily from a rate the restart does not re-see), energy carries T
// (steady, so no time-level history), phases carry the liquid fraction, and
// the compressible duct is a stateless algebraic march whose answer depends on
// the rate alone. Only turbulence models with auxiliary transported/stress
// fields are refused: restoring half of those would print numbers for physics
// the checkpoint did not restore.
std::string DetailBlock::checkpointUnsupportedPhysics() const
{
    if (!turbulenceCheckpointCarried(turb_.model))
        return "declares turbulence model '" + turb_.model + "', whose"
               " auxiliary transported/stress fields the block checkpoint does"
               " not carry (supported models: kEpsilon, kEpsilonRealizable,"
               " kEpsilonRNG, kOmegaSST, kOmega, kOmegaBSL, spalartAllmaras)";
    return {};
}

void DetailBlock::saveState(Checkpoint& cp, const std::string& tag) const
{
    cp.addVector(tag + "U", std::vector<Vector>(U_.internalField().begin(),
                                                U_.internalField().end()));
    cp.addScalar(tag + "p", std::vector<double>(p_.internalField().begin(),
                                                p_.internalField().end()));
    cp.addScalar(tag + "phi", std::vector<double>(phi_.values().begin(),
                                                  phi_.values().end()));
    cp.addScalar(tag + "unsteady", std::vector<double>{unsteady_ ? 1.0 : 0.0});
    if (unsteady_)
    {
        cp.addVector(tag + "UOldLevel",
                     std::vector<Vector>(UOldLevel_.begin(), UOldLevel_.end()));
        cp.addScalar(tag + "levelDt", std::vector<double>{levelDt_});
        cp.addScalar(tag + "levelQPrev", std::vector<double>{levelQPrev_});
    }
    // §5.731: the physics declaration guards the restart the same way the ddt
    // meta does -- a file written for a different model configuration must not
    // silently restart into a different state history.
    cp.setMeta(tag + "Turbulence", turb_.model);
    cp.setMeta(tag + "Energy", energy_ ? "on" : "off");
    cp.setMeta(tag + "Phases",
               !phase_ ? "off"
                       : (phase_->transported() ? "transported" : "frozen"));
    cp.setMeta(tag + "Compressible", compressCfg_.enabled ? "on" : "off");
    if (turb_.model != "laminar")
    {
        if (!turbModel_)
            cfFatal("coupling checkpoint: block '" + tag + "' declares"
                    " turbulence model '" + turb_.model + "' but no model was"
                    " created before the checkpoint was written");
        const Field<scalar>& k = turbModel_->kField().internalField();
        const Field<scalar>& diss =
            turbModel_->dissipationField().internalField();
        const Field<scalar>& nut = turbModel_->nutField();
        cp.addScalar(tag + "k", std::vector<double>(k.begin(), k.end()));
        cp.addScalar(tag + "diss", std::vector<double>(diss.begin(), diss.end()));
        cp.addScalar(tag + "nut", std::vector<double>(nut.begin(), nut.end()));
        cp.addScalar(tag + "turbInlet",
                     std::vector<double>{
                         turbModel_->kField().patchValue(inletPatch_),
                         turbModel_->dissipationField().patchValue(inletPatch_)});
    }
    if (energy_)
    {
        const Field<scalar>& t = energy_->temperature().internalField();
        cp.addScalar(tag + "T", std::vector<double>(t.begin(), t.end()));
    }
    if (phase_)
    {
        const Field<scalar>& a = phase_->alphaCell();
        cp.addScalar(tag + "alpha", std::vector<double>(a.begin(), a.end()));
    }
}

void DetailBlock::restoreState(const Checkpoint& cp, const std::string& tag)
{
    const auto expectMeta = [&](const char* suffix, const std::string& want)
    {
        const std::string got = cp.metaStringOr(tag + suffix, "(missing)");
        if (got != want)
            cfFatal("coupling checkpoint: block '" + tag + "' " + suffix
                    + " mismatch (file '" + got + "', case '" + want + "')");
    };
    expectMeta("Turbulence", turb_.model);
    expectMeta("Energy", energy_ ? "on" : "off");
    expectMeta("Phases", !phase_ ? "off"
                     : (phase_->transported() ? "transported" : "frozen"));
    expectMeta("Compressible", compressCfg_.enabled ? "on" : "off");
    const auto get = [&](const char* suffix, std::size_t expected)
    {
        std::vector<double> v = cp.scalarArray(tag + suffix);
        if (v.size() != expected)
            cfFatal("coupling checkpoint: block state '" + tag + suffix
                    + "' has " + std::to_string(v.size()) + " entries, expected "
                    + std::to_string(expected));
        return v;
    };
    const auto getV = [&](const char* suffix, std::size_t expected)
    {
        std::vector<Vector> v = cp.vectorArray(tag + suffix);
        if (v.size() != expected)
            cfFatal("coupling checkpoint: block state '" + tag + suffix
                    + "' has " + std::to_string(v.size()) + " entries, expected "
                    + std::to_string(expected));
        return v;
    };
    const std::size_t n = static_cast<std::size_t>(mesh_.nCells());
    const std::size_t nf = static_cast<std::size_t>(mesh_.nFaces());
    const std::vector<Vector> u = getV("U", n);
    const std::vector<double> p = get("p", n);
    const std::vector<double> phi = get("phi", nf);
    const std::vector<double> unsteady = get("unsteady", 1);
    if ((unsteady[0] != 0.0 && unsteady[0] != 1.0)
        || (unsteady[0] != 0.0) != unsteady_)
        cfFatal("coupling checkpoint: block '" + tag
                + "' unsteady flag mismatches the case's own schemes ddt");
    for (std::size_t c = 0; c < n; ++c)
    {
        U_.internalField()[static_cast<label>(c)] = u[c];
        p_.internalField()[static_cast<label>(c)] = p[c];
    }
    for (std::size_t f = 0; f < nf; ++f)
        phi_.values()[static_cast<label>(f)] = phi[f];
    if (unsteady[0] != 0.0)
    {
        const std::vector<Vector> uOld = getV("UOldLevel", n);
        for (std::size_t c = 0; c < n; ++c)
            UOldLevel_[static_cast<label>(c)] = uOld[c];
        levelDt_ = get("levelDt", 1)[0];
        levelQPrev_ = get("levelQPrev", 1)[0];
    }
    if (turb_.model != "laminar")
    {
        const std::vector<double> k = get("k", n);
        const std::vector<double> diss = get("diss", n);
        const std::vector<double> nut = get("nut", n);
        const std::vector<double> inlet = get("turbInlet", 2);
        turbK_.assign(k.begin(), k.end());
        turbDiss_.assign(diss.begin(), diss.end());
        turbNut_.assign(nut.begin(), nut.end());
        turbInletK_ = inlet[0];
        turbInletDiss_ = inlet[1];
        if (turbModel_)
        {
            turbModel_->restoreTransportedFields(turbK_, turbDiss_, turbNut_);
            turbModel_->restoreInletValues(turbInletK_, turbInletDiss_);
            turbPending_ = false;
        }
        else
        {
            turbPending_ = true;
        }
    }
    if (energy_)
    {
        const std::vector<double> t = get("T", n);
        Field<scalar>& tf = energy_->temperature().internalField();
        for (std::size_t c = 0; c < n; ++c)
            tf[static_cast<label>(c)] = t[c];
        energy_->refreshAfterRestore();
    }
    if (phase_)
    {
        const std::vector<double> a = get("alpha", n);
        phase_->restoreAlpha(Field<scalar>(a.begin(), a.end()));
    }
}

void DetailBlock::buildSections()
{
    const auto& centres = mesh_.cellCentres();
    const scalar extent = std::abs(mesh_.maxX()[axis_] - mesh_.minX()[axis_]);
    const scalar band = bandOf(extent);

    // Cross-sections in the order the flow meets them.
    std::vector<label> order(static_cast<std::size_t>(mesh_.nCells()));
    for (label c = 0; c < mesh_.nCells(); ++c) order[static_cast<std::size_t>(c)] = c;
    const auto coord = [&](label c) { return centres[static_cast<std::size_t>(c)][axis_]; };
    std::sort(order.begin(), order.end(), [&](label a, label b) {
        const scalar ka = coord(a), kb = coord(b);
        if (ka != kb) return ka < kb;
        return a < b;
    });
    if (flowSign_ < 0) std::reverse(order.begin(), order.end());

    std::size_t g = 0;
    while (g < order.size())
    {
        const scalar anchor = coord(order[g]);
        std::size_t h = g + 1;
        while (h < order.size() && std::abs(coord(order[h]) - anchor) <= band) ++h;
        sections_.emplace_back(order.begin() + static_cast<std::ptrdiff_t>(g),
                               order.begin() + static_cast<std::ptrdiff_t>(h));
        sectionX_.push_back(anchor);
        g = h;
    }

    // Face planes across the duct. Only faces that are predominantly normal to
    // the flow axis count: a transverse face sitting in the same coordinate
    // band would otherwise leak its own (cross-stream) flux into the section
    // total, and a plane sum is supposed to be the rate carried downstream.
    const auto& fc = mesh_.faceCentres();
    const auto& sf = mesh_.faceSf();
    std::vector<std::pair<scalar, label>> planeFaces;
    for (label f = 0; f < mesh_.nFaces(); ++f)
    {
        const Vector& fv = sf[static_cast<std::size_t>(f)];
        const scalar a = mag(fv);
        if (a <= 0) continue;
        if (std::abs(fv[axis_]) < 0.5 * a) continue;
        planeFaces.emplace_back(fc[static_cast<std::size_t>(f)][axis_], f);
    }
    std::sort(planeFaces.begin(), planeFaces.end(),
              [](const std::pair<scalar, label>& x, const std::pair<scalar, label>& y) {
                  if (x.first != y.first) return x.first < y.first;
                  return x.second < y.second;
              });
    std::size_t k = 0;
    while (k < planeFaces.size())
    {
        const scalar anchor = planeFaces[k].first;
        std::size_t m = k + 1;
        while (m < planeFaces.size() && std::abs(planeFaces[m].first - anchor) <= band) ++m;
        std::vector<label> group;
        for (std::size_t j = k; j < m; ++j) group.push_back(planeFaces[j].second);
        planes_.push_back(std::move(group));
        k = m;
    }

    // The region's own hydraulic inertance, for the interface convention that
    // lets the block state its region's momentum: rho*V/A^2. It is a property of
    // this mesh, not of the proxy pipe the 1D side declares, so the two can be
    // compared rather than assumed equal. The formula needs one section, and a
    // region whose planes differ in area has no single inertance at all, so the
    // areas are checked instead of trusted.
    scalar areaRef = 0.0;
    bool firstPlane = true;
    for (const std::vector<label>& plane : planes_)
    {
        scalar a = 0.0;
        for (const label f : plane) a += std::abs(sf[static_cast<std::size_t>(f)][axis_]);
        if (firstPlane)
        {
            areaRef = a;
            firstPlane = false;
        }
        else if (std::abs(a - areaRef) > 1e-9 * areaRef)
            cfFatal("detailBlock: the detailed region's cross-section is not"
                    " constant (plane areas " + std::to_string(areaRef) + " vs "
                    + std::to_string(a) + " m2), so its momentum has no single"
                      " inertance for the interface to carry");
    }
    if (!(areaRef > 0) || !(areaRef < std::numeric_limits<scalar>::max()))
        cfFatal("detailBlock: the detailed region's cross-section area is not a"
                " positive, finite number (" + std::to_string(areaRef)
                + " m2), so rho*V/A^2 has no value for the interface to carry");
    scalar volume = 0.0;
    for (label c = 0; c < mesh_.nCells(); ++c)
        volume += mesh_.cellVolumes()[static_cast<std::size_t>(c)];
    // A region with no section to refer its momentum to -- or one whose cell
    // volumes do not add up to a finite volume -- has no inertance to hand the
    // interface, so the block says so on its own geometry instead of letting a
    // NaN reach a momentum row.
    inertance_ = rhoEff_ * volume / (areaRef * areaRef);
    if (!(areaRef > 0) || !(volume > 0) || !std::isfinite(inertance_))
        cfFatal("detailBlock: the detailed region measures"
                " " + std::to_string(volume) + " m3 of fluid across a"
                " " + std::to_string(areaRef) + " m2 section, which is no"
                  " rho*V/A^2 for the interface to install");

    // The same number over the slab the drop is actually measured across. The
    // probe range is a statement about which part of the region the interface is
    // charging the network for, and the momentum that belongs to that charge is
    // the slab's, not the whole duct's: the two differ by exactly the length the
    // probe leaves out. A block that steps in time can say which of them its own
    // acceleration agrees with, so the difference becomes a measurement instead
    // of a convention.
    scalar probeVolume = 0.0;
    for (std::size_t k = 0; k < sections_.size(); ++k)
    {
        if (sectionX_[k] < probeMin_ || sectionX_[k] > probeMax_) continue;
        for (const label c : sections_[k])
            probeVolume += mesh_.cellVolumes()[static_cast<std::size_t>(c)];
    }
    inertanceProbe_ = rhoEff_ * probeVolume / (areaRef * areaRef);
    if (!(probeVolume > 0) || !std::isfinite(inertanceProbe_))
        cfFatal("detailBlock: the probe range [" + std::to_string(probeMin_) + ", "
                + std::to_string(probeMax_) + "] m covers no fluid of this region"
                  " (" + std::to_string(probeVolume) + " m3), so the drop measured"
                    " across it has no momentum of its own");
}

void DetailBlock::buildInletProfile()
{
    // "flat" is the condition this coupling has always written: one vector over
    // the whole patch. It stays that way, so a case that names no shape gets the
    // numbers it got before any of this existed.
    if (inletShape_ == "flat") return;
    if (inletShape_ != "parabolic" && inletShape_ != "power1over7")
        cfFatal("detailBlock: the inlet profile '" + inletShape_ + "' is not one"
                " this block can write (flat, parabolic, power1over7)");

    // Which transverse directions this section is confined by no-slip walls. A
    // boundary layer grows off a wall, so a profile is a statement about the
    // direction the walls bound; varying across a symmetry side would ask the
    // mesh for shear where that condition forbids any.
    const auto& patches = mesh_.patches();
    int bounds[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    for (label patch = 0; patch < mesh_.nPatches(); ++patch)
    {
        const polyMesh::Patch& pd = patches[static_cast<std::size_t>(patch)];
        if (pd.type != "wall") continue;
        const Vector sf = patchAreaVector(mesh_, patch);
        if (!(mag(sf) > 0)) continue;
        int k = 0;
        for (int c = 1; c < 3; ++c)
            if (std::abs(sf[c]) > std::abs(sf[k])) k = c;
        if (k == axis_) continue;
        bounds[k][sf[k] < 0 ? 0 : 1] = 1;
    }
    std::vector<int> axes;
    for (int k = 0; k < 3; ++k)
        if (k != axis_ && bounds[k][0] && bounds[k][1]) axes.push_back(k);
    if (axes.empty())
        cfFatal("detailBlock: the inlet profile '" + inletShape_ + "' has no"
                " wall-confined transverse direction to vary along, so no shape can"
                " be written on this section");

    // The shape evaluated at the inlet face centres, scaled so that its section
    // integral is exactly the section: the rate the network delivered is then
    // carried to the last digit and only its distribution over the section
    // changes. Nothing here knows what the developed profile should be -- that is
    // what the solve then has to say.
    const polyMesh::Patch& pin = patches[static_cast<std::size_t>(inletPatch_)];
    const auto& fc = mesh_.faceCentres();
    const auto& sfAll = mesh_.faceSf();
    // The section's bounds are the walls' bounds, not the outermost face
    // centres' -- a boundary face always sits inside the wall it belongs to, so
    // taking the face centres as the extent would put eta at +-1 on the first
    // and last face and write a zero velocity there.
    const Vector loBox = mesh_.minX();
    const Vector hiBox = mesh_.maxX();
    scalar lo[3], hi[3];
    for (int k = 0; k < 3; ++k)
    {
        lo[k] = loBox[k];
        hi[k] = hiBox[k];
    }
    scalar wMin = std::numeric_limits<scalar>::max();
    for (const int k : axes)
    {
        if (!(hi[k] > lo[k]))
            cfFatal("detailBlock: the inlet section has no extent along axis "
                    + std::to_string(k) + " to spread a profile over");
    }
    std::vector<scalar> w(static_cast<std::size_t>(pin.size), 0.0);
    for (std::size_t j = 0; j < static_cast<std::size_t>(pin.size); ++j)
    {
        const std::size_t u = static_cast<std::size_t>(pin.start) + j;
        scalar value = 1.0;
        for (const int k : axes)
        {
            const scalar mid = 0.5 * (hi[k] + lo[k]);
            const scalar half = 0.5 * (hi[k] - lo[k]);
            const scalar eta = (fc[u][k] - mid) / half;
            value *= inletShape_ == "parabolic"
                         ? (1.0 - eta * eta)
                         : std::pow(1.0 - std::abs(eta), 1.0 / 7.0);
        }
        w[j] = value;
        wMin = std::min(wMin, value);
    }
    if (!(wMin > 0))
        cfFatal("detailBlock: the inlet profile '" + inletShape_ + "' writes a"
                " zero or reversed weight on a face of this section, so the section"
                " cannot carry the rate at all");

    inletFaces_.clear();
    inletWeights_.clear();
    scalar sumWA = 0, sumA = 0;
    for (std::size_t j = 0; j < static_cast<std::size_t>(pin.size); ++j)
    {
        const std::size_t u = static_cast<std::size_t>(pin.start) + j;
        const scalar a = mag(sfAll[u]);
        sumWA += w[j] * a;
        sumA += a;
    }
    if (!(sumA > 0) || !(sumWA > 0))
        cfFatal("detailBlock: the inlet section integrates to no area or no shape");
    if (std::abs(sumA - inletArea_) > 1e-9 * inletArea_)
        cfFatal("detailBlock: the inlet patch's face areas add to "
                + std::to_string(sumA) + " m2 against its own area vector of "
                + std::to_string(inletArea_) + " m2, so the section cannot be"
                  " normalised");
    const scalar norm = sumWA / sumA;
    for (std::size_t j = 0; j < static_cast<std::size_t>(pin.size); ++j)
    {
        inletFaces_.push_back(pin.start + static_cast<label>(j));
        inletWeights_.push_back(w[j] / norm);
    }
}

void DetailBlock::applyBoundary(scalar qMag)
{
    const auto& patches = mesh_.patches();
    // the imposed velocity points INTO the region, opposite its outward area
    const Vector inletU = unitAxis(axis_) * (flowSign_ * qMag / inletArea_);

    for (label patch = 0; patch < mesh_.nPatches(); ++patch)
    {
        const std::string& type = patches[static_cast<std::size_t>(patch)].type;
        if (patch == inletPatch_)
        {
            U_.setPatchValue(patch, "fixedValue", inletU);
            // A shape replaces the value face by face, never the condition: the
            // patch still prescribes velocity, and `phi` below still comes from
            // these faces, so the rate entering the region is the one the
            // interface asked for whichever way the section is filled.
            if (!inletWeights_.empty())
            {
                for (std::size_t j = 0; j < inletFaces_.size(); ++j)
                    U_.setFaceValue(inletFaces_[j], inletU * inletWeights_[j]);
            }
            p_.setPatchValue(patch, "zeroGradient", 0.0);
        }
        else if (patch == outletPatch_)
        {
            U_.setPatchValue(patch, "zeroGradient", Vector::zero());
            p_.setPatchValue(patch, "fixedValue", 0.0);
        }
        else if (type == "wall")
        {
            U_.setPatchValue(patch, "fixedValue", Vector::zero());
            p_.setPatchValue(patch, "zeroGradient", 0.0);
        }
        else
        {
            // symmetry planes and anything else: no statement about either
            // field. A `symmetry` condition would pin the normal velocity
            // component while leaving the tangential ones free, and SIMPLE
            // builds one momentum matrix whose diagonal the three components
            // share -- so the side patches take the same zeroGradient the
            // shipped channel case leaves them at. There is no driver for a
            // cross-stream velocity here, so the flux through these faces
            // stays zero, which is what a symmetry plane asks for.
            U_.setPatchValue(patch, "zeroGradient", Vector::zero());
            p_.setPatchValue(patch, "zeroGradient", 0.0);
        }
    }
    phi_.correctBoundaryFlux(U_);
}

void DetailBlock::beginTimeLevel(double dt, scalar qPrev)
{
    if (!unsteady_) return;   // the region has no history to take
    if (!(dt > 0))
        cfFatal("detailBlock: a time level of " + std::to_string(dt)
                + " s was declared for a region that steps in time");
    levelDt_ = dt;
    levelQPrev_ = qPrev;
    // THE level's history, taken once: every pass of this level - and every
    // sweep inside a pass - accelerates away from this field, so re-solving the
    // level is an iteration on one time step rather than a step along the
    // trajectory. The field itself keeps warm-starting from the previous pass,
    // which is what makes the level cheap to re-solve.
    UOldLevel_ = U_.internalField();
}

void DetailBlock::solveCompressibleDuct(scalar qMag)
{
    const CompressibleConfig& cfg = compressCfg_;
    const scalar mu = cfg.mu > 0 ? cfg.mu : rho_ * nu_;
    const Vector lo = mesh_.minX();
    const Vector hi = mesh_.maxX();
    scalar transverse[2];
    int nt = 0;
    for (int k = 0; k < 3; ++k)
        if (k != axis_) transverse[nt++] = hi[k] - lo[k];
    const scalar H = std::min(transverse[0], transverse[1]);
    const scalar W = std::max(transverse[0], transverse[1]);
    if (!(H > 0) || !(W > 0))
        cfFatal("detailBlock: a compressible duct needs two positive"
                " transverse extents");
    const scalar A = W * H;
    if (!(inletArea_ > 0) || std::abs(A - inletArea_) > 1e-6 * A)
        cfFatal("detailBlock: compressible duct W*H disagrees with the"
                " inlet patch area; the duct law and the mesh must describe"
                " the same section");
    if (sectionX_.size() < 2)
        cfFatal("detailBlock: a compressible duct needs at least two axial"
                " sections to march");
    const scalar x0 = sectionX_.front();
    const scalar L = std::abs(sectionX_.back() - x0);
    if (!(L > 0))
        cfFatal("detailBlock: a compressible duct needs a non-degenerate"
                " axial span");

    // Isothermal ideal gas + plane Poiseuille friction, no axial inertia:
    //   rho = p/(RsT),  mDot = rho_in q_in,  dp/dx = -12 mu u/H^2,
    //   u = mDot/(rho A)  =>  p dp/dx = -12 mu mDot RsT/(W H^3)
    //   =>  p_in^2 - p_out^2 = 24 mu L mDot RsT/(W H^3)
    // L is the first-to-last CELL CENTRE span (5.78), because that is the
    // span whose pressure difference the block reports.
    const scalar pIn = cfg.pRef;
    const scalar rhoIn = pIn / cfg.RsT;
    const scalar mDot = rhoIn * qMag;
    const scalar K = 24.0 * mu * L * mDot * cfg.RsT / (W * H * H * H);
    // Refuse a choked duct before marching: p_in^2 - K <= 0 has no real outlet.
    const scalar p2Out = pIn * pIn - K;
    if (!(p2Out > 0) || !std::isfinite(p2Out))
        cfFatal("detailBlock: the compressible partner is choked at "
                + fmt(qMag) + " m3/s (p_in^2 - " + fmt(K)
                + " <= 0): the isothermal duct has no real outlet state,"
                  " so the rate must be reduced or pRef raised");

    CompressibleMeasure& cm = compressMeasure_;
    cm = CompressibleMeasure{};
    cm.sections = static_cast<label>(sectionX_.size());
    cm.length = L;
    cm.height = H;
    cm.width = W;
    cm.area = A;
    cm.pIn = pIn;
    cm.rhoIn = rhoIn;
    cm.qIn = qMag;
    cm.massRate = mDot;
    cm.uIn = qMag / A;
    // Analytic d(p^2)/dx, kept only as the checker's reference. The march never
    // reads it: it recomputes the gradient from each station's own rho and u.
    cm.p2Slope = -K / L;

    // March station by station in the order the flow meets them: the EOS fixes
    // rho at the local pressure, mDot conservation fixes u, plane Poiseuille
    // fixes the wall friction at that u, and p^2 advances by the LOCAL
    // 2*p*(dp/dx). Because p*u = mDot*RsT/A is constant along an isothermal
    // duct, that local gradient is the same at every station, so the marched
    // p^2 lands on the analytic line to round-off rather than being read off it.
    scalar p2 = pIn * pIn;
    for (std::size_t k = 0; k < sectionX_.size(); ++k)
    {
        const scalar x = std::abs(sectionX_[k] - x0);
        const scalar pk = std::sqrt(std::max(p2, 0.0));
        const scalar rk = pk / cfg.RsT;
        const scalar qk = mDot / rk;
        const scalar uk = qk / A;
        const scalar dpdx = -12.0 * mu * uk / (H * H);
        cm.xStation.push_back(x);
        cm.pStation.push_back(pk);
        cm.rhoStation.push_back(rk);
        cm.qStation.push_back(qk);
        cm.uStation.push_back(uk);
        if (k + 1 < sectionX_.size())
        {
            const scalar dx = std::abs(sectionX_[k + 1] - sectionX_[k]);
            p2 += 2.0 * pk * dpdx * dx;
        }
    }
    // The outlet state is the march's own last station, not a second sqrt.
    const scalar pOut = cm.pStation.back();
    const scalar dp = pIn - pOut;
    cm.pOut = pOut;
    cm.dpPa = dp;
    cm.rhoOut = cm.rhoStation.back();
    cm.qOut = cm.qStation.back();
    cm.uOut = cm.uStation.back();

    // Fill the same BlockMeasure the SIMPLE path owns, so the app's existing
    // `block seed` line still means something. A compressible duct carries NO
    // constant volume rate: fluxOut > fluxIn, and probeSpread (how far p(x)
    // bows away from a straight line while p(x)^2 stays exactly linear) are
    // the two visible signatures of the EOS.
    measure_ = BlockMeasure{};
    measure_.cells = mesh_.nCells();
    measure_.sweeps = cm.sections;
    measure_.converged = true;
    measure_.dpPa = dp;
    measure_.imposedQ = qMag;
    measure_.fluxIn = qMag;
    measure_.fluxOut = cm.qOut;
    measure_.planeFluxMin =
        *std::min_element(cm.qStation.begin(), cm.qStation.end());
    measure_.planeFluxMax =
        *std::max_element(cm.qStation.begin(), cm.qStation.end());
    measure_.probeSlope = -dp / L;
    measure_.probeSections = cm.sections;
    scalar spread = 0;
    for (std::size_t k = 0; k < cm.xStation.size(); ++k)
    {
        const scalar linearP = pIn + (pOut - pIn) * (cm.xStation[k] / L);
        spread = std::max(spread, std::abs(cm.pStation[k] - linearP));
    }
    measure_.probeSpread = spread;
    measure_.inletArea = A;
    measure_.plugSpeed = cm.uIn;
    measure_.uxMax = cm.uOut;
    measure_.uxCentre = cm.uStation[cm.uStation.size() / 2];
    measure_.inertance = inertance_;
    measure_.inletShape = "flat";
    measure_.fluxImposed = qMag;
    measure_.betaImposed = 1.0;
    measure_.betaIn = 1.0;
    measure_.betaOut = 1.0;
}

scalar DetailBlock::lossAt(scalar qMag)
{
    if (!(qMag > 0))
        cfFatal("detailBlock: asked for the drop of a detailed region at a"
                " non-positive rate (" + std::to_string(qMag)
                + " m3/s): a region's resistance carries no information at"
                  " zero flow");

    // 5.79: the compressible duct owns the WHOLE answer. Neither SIMPLE nor
    // the boundary conditions are touched; an undeclared case never enters
    // this branch, so its solve is the old one bit for bit.
    if (compressCfg_.enabled)
    {
        solveCompressibleDuct(qMag);
        if (!std::isfinite(measure_.dpPa))
            cfFatal("detailBlock: non-finite pressure drop");
        if (measure_.dpPa <= 0)
            cfFatal("detailBlock: the compressible region reports a"
                    " non-positive drop (" + std::to_string(measure_.dpPa)
                    + " Pa) at " + std::to_string(qMag) + " m3/s");
        return measure_.dpPa;
    }

    if (unsteady_)
    {
        if (!(levelDt_ > 0))
            cfFatal("detailBlock: this region is asked to carry its own du/dt but"
                    " was solved at an instant: no time level was declared, so"
                    " there is no field for it to accelerate away from");
        ctl_.dt = levelDt_;
        ctl_.uTimeOld = &UOldLevel_;
    }

    applyBoundary(qMag);
    // Built on the rate the interface first delivers, because the model's inlet
    // turbulence is scaled by the imposed plug speed: `applyBoundary` has just
    // put that speed on the inlet patch, and the factory reads it from there.
    // Later passes keep the inlet k/omega at that scale and warm-start the rest
    // of the field, which is what the wall layer is solved for anyway.
    if (!turbModel_ && turb_.model != "laminar")
    {
        turbModel_ = RansModel::create(mesh_, U_, phi_, nu_, schemes_, turb_);
        // §5.731: a restart's turbulence state waited for the model create()
        // (whose inlet seeding reads the rate this call carries); install the
        // checkpointed fields and inlet values before the first sweep uses them.
        if (turbPending_)
        {
            turbModel_->restoreTransportedFields(turbK_, turbDiss_, turbNut_);
            turbModel_->restoreInletValues(turbInletK_, turbInletDiss_);
            turbPending_ = false;
        }
    }

    // One hook, two possible owners. A block that declares a fluid assembles
    // its viscosity from the local shear rate instead of from nu + nut; a
    // Newtonian block keeps exactly the pointer it always handed the solver.
    IEddyViscosity* viscosity = nonNewtonian_
                                    ? static_cast<IEddyViscosity*>(nonNewtonian_.get())
                                    : static_cast<IEddyViscosity*>(turbModel_.get());
    // 5.78: a declared phase field ALWAYS owns the cell-centred body force
    // (mixed-density gravity); only `viscosityMix yes` also lets it price the
    // wall law. An undeclared case leaves both pointers exactly as they were,
    // so the SIMPLE call below is the old one bit for bit.
    if (phase_ && phaseCfg_.viscosityMix)
        viscosity = static_cast<IEddyViscosity*>(phase_.get());
    // A thermal block owns the ONE energy hook; a phase field without thermal
    // keeps the pointer it always had. Both cannot be enabled (checked in the
    // constructor), so no case can silently lose one of the two answers.
    IEnergyCoupling* energy = energy_
                                  ? static_cast<IEnergyCoupling*>(energy_.get())
                                  : (phase_ ? static_cast<IEnergyCoupling*>(phase_.get())
                                            : nullptr);
    const SimpleResult res = solveIncompressibleSimple(mesh_, U_, p_, phi_, nu_,
                                                       schemes_, ctl_,
                                                       viscosity, energy);
    measure(res, qMag);
    if (!std::isfinite(measure_.dpPa))
        cfFatal("detailBlock: non-finite pressure drop");
    if (measure_.dpPa <= 0)
        cfFatal("detailBlock: the detailed region reports a non-positive drop ("
                + std::to_string(measure_.dpPa) + " Pa) at "
                + std::to_string(qMag) + " m3/s");
    return measure_.dpPa;
}

void DetailBlock::measure(const SimpleResult& res, scalar qMag)
{
    const auto& volumes = mesh_.cellVolumes();
    const auto& pIn = p_.internalField();
    const auto& uIn = U_.internalField();
    const auto& phiV = phi_.values();
    const auto& patches = mesh_.patches();

    measure_ = BlockMeasure{};
    measure_.cells = mesh_.nCells();
    measure_.inertance = inertance_;
    measure_.sweeps = res.iterations;
    measure_.converged = res.converged;
    measure_.imposedQ = qMag;
    measure_.inletArea = inletArea_;
    measure_.plugSpeed = qMag / inletArea_;

    // 5.419 (T22): record the unified-PVT provider the solve was fed, so a
    // regression grades the block against the flash rather than against the typed
    // constant. Empty for every case that declared none.
    if (props_)
    {
        measure_.propsModel = props_->modelName();
        measure_.rhoPa = rhoEff_;
        const auto& nuC = props_->nuCell();
        scalar lo = std::numeric_limits<scalar>::infinity();
        scalar hi = 0;
        for (const scalar v : nuC)
        {
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
        measure_.nuLo = nuC.empty() ? nu_ : lo;
        measure_.nuHi = nuC.empty() ? nu_ : hi;
        measure_.propsMoved = res.propsMoved;
        measure_.propsUpdates = res.propsUpdates;
    }

    // 5.661 (P0): the transported-alpha ledger, read off the field the sweep
    // just solved. Zero / false for a frozen or single-phase block.
    if (phase_ && phase_->transported())
    {
        measure_.phaseTransport = true;
        measure_.alphaMean = phase_->alphaMean();
        measure_.alphaInlet = phase_->alphaInlet();
        measure_.alphaOutlet = phase_->alphaOutlet();
        measure_.alphaFluxImbalance = phase_->alphaFluxImbalance();
        measure_.phaseBodyDropPa = phase_->bodyDropPa();
    }

    if (sections_.size() < 2)
        cfFatal("detailBlock: the detailed region has fewer than two"
                " cross-sections to measure a drop between");

    // Volume-weighted mean pressure per cross-section, converted to Pa: the
    // kernel's p is kinematic (p/rho), the network's is not, and the interface
    // has to speak Pa.
    std::vector<scalar> pPa(sections_.size(), 0.0);
    for (std::size_t k = 0; k < sections_.size(); ++k)
    {
        scalar num = 0, den = 0;
        for (const label c : sections_[k])
        {
            const std::size_t u = static_cast<std::size_t>(c);
            num += pIn[u] * volumes[u];
            den += volumes[u];
        }
        pPa[k] = rhoEff_ * (den > 0 ? num / den : 0.0);
    }
    measure_.dpPa = pPa.front() - pPa.back();

    // Boundary phi counts positive out of the domain, so the inlet reads
    // negative: -fin is the rate entering, fout the rate leaving.
    scalar fin = 0, fout = 0;
    const polyMesh::Patch& pin = patches[static_cast<std::size_t>(inletPatch_)];
    const polyMesh::Patch& pout = patches[static_cast<std::size_t>(outletPatch_)];
    for (label f = pin.start; f < pin.start + pin.size; ++f)
        fin += phiV[static_cast<std::size_t>(f)];
    for (label f = pout.start; f < pout.start + pout.size; ++f)
        fout += phiV[static_cast<std::size_t>(f)];
    measure_.fluxIn = -fin;
    measure_.fluxOut = fout;

    scalar planeMin = std::numeric_limits<scalar>::max();
    scalar planeMax = -std::numeric_limits<scalar>::max();
    for (const auto& plane : planes_)
    {
        scalar s = 0;
        for (const label f : plane) s += std::abs(phiV[static_cast<std::size_t>(f)]);
        planeMin = std::min(planeMin, s);
        planeMax = std::max(planeMax, s);
    }
    if (planes_.empty())
        cfFatal("detailBlock: no cross-section plane of axis-normal faces");
    measure_.planeFluxMin = planeMin;
    measure_.planeFluxMax = planeMax;

    // Developed-region gradient: a straight line through the section means. The
    // spread around it says whether the region is developed at all, which is
    // what the regression then compares against a developed-flow law.
    std::vector<scalar> xs, ys;
    for (std::size_t k = 0; k < sections_.size(); ++k)
    {
        if (sectionX_[k] >= probeMin_ && sectionX_[k] <= probeMax_)
        {
            xs.push_back(sectionX_[k]);
            ys.push_back(pPa[k]);
        }
    }
    measure_.probeSections = static_cast<label>(xs.size());
    if (xs.size() >= 2)
    {
        const scalar n = static_cast<scalar>(xs.size());
        scalar mx = 0, my = 0;
        for (std::size_t k = 0; k < xs.size(); ++k) { mx += xs[k]; my += ys[k]; }
        mx /= n; my /= n;
        scalar sxy = 0, sxx = 0;
        for (std::size_t k = 0; k < xs.size(); ++k)
        {
            sxy += (xs[k] - mx) * (ys[k] - my);
            sxx += (xs[k] - mx) * (xs[k] - mx);
        }
        measure_.probeSlope = sxx > 0 ? sxy / sxx : 0;
        scalar spread = 0;
        for (std::size_t k = 0; k < xs.size(); ++k)
            spread = std::max(spread, std::abs(ys[k] - my - measure_.probeSlope * (xs[k] - mx)));
        measure_.probeSpread = spread;
    }

    // Streamwise speed, signed against the flow direction so a reversed cell
    // reads as a recirculation instead of hiding inside a magnitude.
    std::vector<char> inProbe(static_cast<std::size_t>(mesh_.nCells()), 0);
    for (std::size_t k = 0; k < sections_.size(); ++k)
    {
        const char hit = (sectionX_[k] >= probeMin_ && sectionX_[k] <= probeMax_) ? 1 : 0;
        for (const label c : sections_[k]) inProbe[static_cast<std::size_t>(c)] = hit;
    }
    const Vector axisUnit = unitAxis(axis_) * static_cast<scalar>(flowSign_);
    scalar uxMax = 0, uxCentre = 0;
    for (label c = 0; c < mesh_.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar ux = dot(uIn[u], axisUnit);
        uxMax = std::max(uxMax, ux);
        if (inProbe[u]) uxCentre = std::max(uxCentre, ux);
    }
    measure_.uxMax = uxMax;
    measure_.uxCentre = uxCentre;

    // What the interface handed the inlet, as the region received it: the
    // section integral of the condition is the rate, and the shape factor of the
    // same faces says how that rate sits across the section. Both are read off
    // the boundary condition itself, so they grade the mapping rather than the
    // flow -- and the flux identity is the statement that a shape was traded for
    // a shape and not for a different amount of fluid.
    {
        const polyMesh::Patch& pin = patches[static_cast<std::size_t>(inletPatch_)];
        const auto& sfIn = mesh_.faceSf();
        scalar sumA = 0, sumU = 0, sumU2 = 0;
        for (label f = pin.start; f < pin.start + pin.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const scalar a = mag(sfIn[u]);
            const scalar ux = dot(U_.faceValue(f), axisUnit);
            sumA += a;
            sumU += ux * a;
            sumU2 += ux * ux * a;
        }
        measure_.fluxImposed = sumU;
        measure_.betaImposed = std::abs(sumU) > 0
                                   ? (sumU2 * sumA) / (sumU * sumU) : 1.0;
        measure_.momentumFluxImposedPa =
            rhoEff_ * measure_.betaImposed * sumU * sumU / sumA;
        measure_.inletShape = inletShape_;
    }

    // The same factor, measured on the field the region actually solved, station
    // by station: the profile the inlet arrived with is not the profile that
    // leaves, and the distance over which one becomes the other is what a single
    // imposed rate could never say.
    {
        const std::size_t nSec = sections_.size();
        const std::size_t stride = std::max<std::size_t>(1, (nSec + 15) / 16 - 1);
        for (std::size_t k = 0; k < nSec; k += stride)
        {
            scalar v = 0, u1 = 0, u2 = 0;
            for (const label c : sections_[k])
            {
                const std::size_t t = static_cast<std::size_t>(c);
                const scalar ux = dot(uIn[t], axisUnit);
                v += volumes[t];
                u1 += ux * volumes[t];
                u2 += ux * ux * volumes[t];
            }
            const scalar beta = (v > 0 && std::abs(u1) > 0)
                                    ? (u2 * v) / (u1 * u1) : 0.0;
            measure_.betaStations.emplace_back(sectionX_[k], beta);
            measure_.pressureStations.emplace_back(sectionX_[k], pPa[k]);
        }
        if ((nSec - 1) % stride != 0)
        {
            scalar v = 0, u1 = 0, u2 = 0;
            for (const label c : sections_[nSec - 1])
            {
                const std::size_t t = static_cast<std::size_t>(c);
                const scalar ux = dot(uIn[t], axisUnit);
                v += volumes[t];
                u1 += ux * volumes[t];
                u2 += ux * ux * volumes[t];
            }
            measure_.betaStations.emplace_back(
                sectionX_[nSec - 1],
                (v > 0 && std::abs(u1) > 0) ? (u2 * v) / (u1 * u1) : 0.0);
            measure_.pressureStations.emplace_back(sectionX_[nSec - 1],
                                                   pPa[nSec - 1]);
        }
        if (measure_.betaStations.size() < 2)
            cfFatal("detailBlock: the region solved with fewer than two"
                    " cross-sections to measure a shape at");
        measure_.betaIn = measure_.betaStations.front().second;
        measure_.betaOut = measure_.betaStations.back().second;
    }

    if (turbModel_)
    {
        scalar nutMax = 0;
        for (const scalar v : turbModel_->nut()) nutMax = std::max(nutMax, v);
        measure_.turbModel = turbModel_->name();
        measure_.nutMax = nutMax;
        measure_.wallYPlusMax = turbModel_->maxWallYPlus();
        measure_.wallUTau = turbModel_->meanFrictionVelocity();
    }

    // The region's own acceleration, measured on the slab the drop above is
    // taken across: `rho * int du/dt dV / A` between the first and the last
    // probe section, from the field just solved and the field the previous
    // level left. Nothing is assumed about inertance here; what this force is
    // worth per unit rate-of-change is then a number the 1D side's momentum row
    // can be graded against instead of a number it declares.
    measure_.unsteady = unsteady_;
    measure_.inertanceProbe = inertanceProbe_;
    if (unsteady_)
    {
        measure_.dtLevel = levelDt_;
        measure_.dqPrev = qMag - levelQPrev_;
        scalar sumV = 0, sumU = 0, sumU2 = 0, sumVdu = 0;
        for (label c = 0; c < mesh_.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (!inProbe[u]) continue;
            const scalar v = volumes[u];
            const scalar ux = dot(uIn[u], axisUnit);
            const scalar uxo = dot(UOldLevel_[u], axisUnit);
            sumV += v;
            sumU += v * ux;
            sumU2 += v * ux * ux;
            sumVdu += v * (ux - uxo);
        }
        if (!(sumV > 0))
            cfFatal("detailBlock: the probe slab holds no fluid to accelerate");
        if (!(levelDt_ > 0))
            cfFatal("detailBlock: measured an acceleration against a level of "
                    + std::to_string(levelDt_) + " s");
        measure_.dpInertialPa = rhoEff_ * sumVdu / (levelDt_ * inletArea_);
        measure_.dpFrictionPa = measure_.dpPa - measure_.dpInertialPa;
        const scalar accel = measure_.dqPrev / levelDt_;
        if (std::abs(accel) > 0)
            measure_.inertanceDynamic = measure_.dpInertialPa / accel;
        // <u_x^2> / <u_x>^2 over the same slab: the momentum-flux correction a
        // flat-rate picture cannot see, measured on the profile the block
        // actually solved. A plug profile reads 1.0.
        if (std::abs(sumU) > 0)
            measure_.betaProfile = (sumU2 * sumV) / (sumU * sumU);
    }
}

// ------------------------------------------------------------------
// the partitioned outer loop
// ------------------------------------------------------------------

CoupledResult solveCoupled1d3d(OneDNetwork& net,
                               const std::vector<label>& edges,
                               std::vector<ICoupledElement*> blocks,
                               const CoupledControls& ctl,
                               const SteadyControls& netCtl)
{
    if (edges.empty())
        cfFatal("coupling: the interface needs at least one coupled edge");
    if (blocks.size() != edges.size())
        cfFatal("coupling: " + std::to_string(edges.size()) + " coupled edges need"
                " one partner each, got " + std::to_string(blocks.size()));
    if (!(ctl.relax > 0 && ctl.relax <= 1))
        cfFatal("coupling: the interface relaxation must be in (0, 1]");

    // every edge is a pipe the network can charge a coefficient for, and one
    // pipe cannot carry two partners: they would overwrite each other's drop
    std::vector<NetworkPipe*> coupled;
    for (std::size_t i = 0; i < edges.size(); ++i)
    {
        const label edge = edges[i];
        if (edge < 0 || static_cast<std::size_t>(edge) >= net.pipes.size())
            cfFatal("coupling: no pipe at index " + std::to_string(edge));
        bool repeats = false;
        for (std::size_t j = 0; j < i; ++j)
            repeats = repeats || (edges[j] == edge);
        NetworkPipe& pipe = net.pipes[static_cast<std::size_t>(edge)];
        if (repeats)
            cfFatal("coupling: pipe '" + pipe.name + "' is coupled twice");
        if (blocks[i] == nullptr)
            cfFatal("coupling: edge '" + pipe.name + "' has no partner");
        if (!(pipe.coupledResistance > 0))
            cfFatal("coupling: pipe '" + pipe.name + "' is a coupled edge but"
                    " carries no starting resistance");
        // 5.719 (P0-2): alpha feedback needs a partner that can report a
        // holdup. The blocked reason names the actual configuration error -
        // usually a phases{} gravity the 1D row would price a second time.
        if (ctl.feedbackAlpha && !blocks[i]->feedbackAlphaReady())
            cfFatal("coupling: edge '" + pipe.name + "' asked for alpha"
                    " feedback but " + blocks[i]->feedbackAlphaBlocked());
        coupled.push_back(&pipe);
    }

    CoupledResult out;
    out.edges = edges;

    // the coefficients the run starts from: the quasi-Newton works in units of
    // them, so the interface operator is scaled edge by edge
    std::vector<scalar> seed(coupled.size());
    for (std::size_t i = 0; i < coupled.size(); ++i)
        seed[i] = coupled[i]->coupledResistance;

    std::unique_ptr<InterfaceQuasiNewton> qn;
    if (ctl.accelerate)
        qn = std::make_unique<InterfaceQuasiNewton>(ctl.qnHistory, ctl.qnLimit);

    for (label it = 1; it <= ctl.maxOuterIterations; ++it)
    {
        SteadyNetworkResult res = solveSteadyNetwork(net, netCtl);
        if (!res.converged)
            cfFatal("coupling: the 1D network did not converge at interface"
                    " iteration " + std::to_string(it) + " (residual "
                    + fmt(res.relativeResidual) + " after "
                    + std::to_string(res.iterations) + " iterations)");

        OuterIteration step;
        step.iteration = it;
        step.networkResidual = res.relativeResidual;
        scalar worst = 0;

        for (std::size_t i = 0; i < coupled.size(); ++i)
        {
            const NetworkPipe& pipe = *coupled[i];
            const label edge = edges[i];
            const PipeFlowResult& edgeFlow =
                res.pipeFlows[static_cast<std::size_t>(edge)];
            const scalar q = std::abs(edgeFlow.flowRate);
            if (!(q > 0))
                cfFatal("coupling: the network delivers no rate through coupled"
                        " pipe '" + pipe.name + "'; a partner cannot be evaluated"
                        " at zero rate");
            const scalar dpBlock = blocks[i]->lossAt(q);
            // J5 (5.453): the edge runs against the drawing when the network's
            // own rate is negative; the partner's law is a magnitude, so the
            // network's SIGNED drop has to be priced on the same side of it.
            // With the diagram off the comparison is the old one verbatim.
            const int sgn = ctl.flowSignDiagram
                                ? (edgeFlow.flowRate < 0 ? -1 : 1) : 1;
            // 5.719 (P0-2): with alpha feedback the 1D row owns the mixed-
            // density static head the partner's holdup prices (the row law is
            // `R*q + rhoMix*g*elevation`), so the interface splits the same
            // way: the partner's drop is compared against the row's drop
            // minus that head, on the same side of the diagram. Without the
            // feedback the comparison is the old one verbatim.
            const scalar holdupHeadPa =
                pipe.coupledHoldupRhoMix > 0
                    ? pipe.coupledHoldupRhoMix * kGravity * pipe.elevation
                    : 0.0;

            EdgeExchange ex;
            ex.edge = edge;
            ex.name = pipe.name;
            ex.resistance = pipe.coupledResistance;
            ex.q = q;
            ex.flowSign = sgn;
            ex.dpPa = dpBlock;
            // The network's own statement about this edge against the partner's.
            // Both come out of a solver, so this gap is a cross-solver residual and
            // not a number compared with itself.
            ex.residual =
                ctl.feedbackAlpha
                    ? std::abs(edgeFlow.dpTotal * sgn - sgn * holdupHeadPa
                               - dpBlock)
                          / std::max(std::abs(dpBlock), 1e-300)
                    : std::abs(edgeFlow.dpTotal * sgn - dpBlock)
                          / std::max(std::abs(dpBlock), 1e-300);
            ex.sweeps = blocks[i]->lastSweeps();
            ex.blockConverged = blocks[i]->lastConverged();
            ex.alphaFeedbackOn = ctl.feedbackAlpha
                                 && blocks[i]->feedbackAlphaReady();
            ex.holdup3d = ex.alphaFeedbackOn
                              ? blocks[i]->feedbackAlphaHoldup() : 0.0;
            ex.rhoMix1d = ex.alphaFeedbackOn
                              ? pipe.coupledHoldupRhoMix : 0.0;
            ex.holdupHeadPa = ex.alphaFeedbackOn ? holdupHeadPa : 0.0;
            ex.rowDpPa = edgeFlow.dpTotal;
            worst = std::max(worst, ex.residual);
            step.edges.push_back(ex);
        }

        out.history.push_back(step);
        // this pass is a state of the coupled system: the network was solved with
        // these coefficients, so each rate is the rate that coefficient delivers,
        // and every partner was measured at exactly its own rate. Record it as the
        // answer before touching the coefficients, so a caller that reads
        // (R, q, dpNetwork, dpBlock) per edge reads one operating point and not
        // two solves apart.
        out.network = res;
        out.state = step.edges;
        out.residual = worst;
        out.iterations = it;
        out.converged = worst <= ctl.tolerance;
        if (out.converged) break;

        // the next pass starts from the refreshed coefficients; the accepted
        // state above keeps the ones it was solved with
        if (qn)
        {
            std::vector<scalar> x(coupled.size()), r(coupled.size());
            for (std::size_t i = 0; i < coupled.size(); ++i)
            {
                const EdgeExchange& ex = step.edges[i];
                x[i] = ex.resistance / seed[i];
                r[i] = (ex.dpPa / ex.q - ex.resistance) / seed[i];
            }
            const std::vector<scalar> next = qn->next(x, r, ctl.relax);
            for (std::size_t i = 0; i < coupled.size(); ++i)
                coupled[i]->coupledResistance = next[i] * seed[i];
        }
        else
        {
            for (std::size_t i = 0; i < coupled.size(); ++i)
            {
                const EdgeExchange& ex = step.edges[i];
                coupled[i]->coupledResistance =
                    (1.0 - ctl.relax) * ex.resistance + ctl.relax * (ex.dpPa / ex.q);
            }
        }
        // 5.719 (P0-2): the holdup feedback rides the same relaxation as the
        // resistance. The next pass's network solve prices the coupled row's
        // gravity with the mixed density the partner just reported; the
        // accepted state above keeps the head it was solved with, so a caller
        // reading (R, q, dpNetwork, dpBlock, holdup) reads one operating point.
        if (ctl.feedbackAlpha)
        {
            for (std::size_t i = 0; i < coupled.size(); ++i)
            {
                const scalar fresh = blocks[i]->feedbackAlphaRhoMix();
                coupled[i]->coupledHoldupRhoMix =
                    (1.0 - ctl.relax) * coupled[i]->coupledHoldupRhoMix
                    + ctl.relax * fresh;
            }
        }
    }

    return out;
}

// ------------------------------------------------------------------
// the transient partitioned loop
// ------------------------------------------------------------------

TransientCoupledResult solveTransientCoupled1d3d(TransientNetwork& net,
                                                 const std::vector<label>& edges,
                                                 std::vector<ICoupledElement*> blocks,
                                                 const TransientCoupledControls& ctl,
                                                 double dt, double endTime)
{
    if (edges.empty())
        cfFatal("coupling: the transient interface needs at least one coupled edge");
    if (blocks.size() != edges.size())
        cfFatal("coupling: " + std::to_string(edges.size()) + " coupled edges need"
                " one partner each, got " + std::to_string(blocks.size()));
    if (!(ctl.relax > 0 && ctl.relax <= 1))
        cfFatal("coupling: the interface relaxation must be in (0, 1]");
    if (ctl.maxSubIterations < 1)
        cfFatal("coupling: the transient interface needs at least one pass per"
                " time step");
    if (!(dt > 0))
        cfFatal("coupling: the transient step size must be positive (dt "
                + fmt(dt) + ")");
    if (!(endTime > 0))
        cfFatal("coupling: the transient run needs a positive endTime ("
                + fmt(endTime) + ")");
    ctl.thermal.validate();
    const bool thermalOn = ctl.thermal.enabled;
    // J5 (5.453): the thermal ledger's inlet/outlet stations are fixed by the
    // mesh, so handing the 1D node's temperature to the region's inlet is only
    // an upwind statement while the flow runs along the drawing. Closing the
    // thermal exchange on a reversed edge is not done yet - refuse the
    // combination loudly instead of reporting a one-sided upwind.
    if (ctl.flowSignDiagram && thermalOn)
        cfFatal("coupling: flowSign with a thermal block exchange: the region's"
                " inlet/outlet stations are mesh-fixed, the thermal upwind is"
                " not closed on a reversed edge yet (5.453 v1 boundary)");
    // The edge sign latched level by level: a rate crossing zero mid-level
    // must not make the step's own history term ambiguous.
    std::vector<int> signs(edges.size(), 1);
    // The 1D side of D8 increment 1: one lumped thermal node per coupled edge.
    // It starts where the case says and is advanced only at an agreed pass,
    // exactly like the hydraulic coefficients the interface carries.
    std::vector<scalar> t1(edges.size(), ctl.thermal.initial1dTemperature);
    const std::size_t nSteps = static_cast<std::size_t>(endTime / dt + 0.5);
    if (nSteps < 1)
        cfFatal("coupling: endTime " + fmt(endTime) + " is shorter than one"
                " step of " + fmt(dt));

    // §5.717 (P1-5): checkpoint/restart of the coupled transient state. The
    // 1D network's own writeState/readState carries its committed state; the
    // interface adds the installed coupled coefficients, the latched flow
    // signs, the lumped thermal node and the carried interface resistance R[]
    // (a restart that re-seeds from the case's starting resistance would
    // re-converge through the interface tolerance instead of continuing the
    // trajectory bit-for-bit). Restoring BEFORE R[] is seeded lets the
    // quasi-Newton start from the restored coefficients.
    std::vector<scalar> R(edges.size());
    std::vector<double> rRestored;
    std::size_t sStart = 0;
    if (ctl.checkpointEvery > 0 && ctl.checkpointPrefix.empty())
        cfFatal("coupling checkpoint: every requires prefix");
    if (ctl.accelerate && (!ctl.checkpointPrefix.empty()
                           || !ctl.checkpointRestartFrom.empty()))
        cfFatal("coupling checkpoint: accelerate true carries a secant history"
                " that the checkpoint does not save; drop accelerate or checkpoint");
    if (!ctl.checkpointPrefix.empty() || !ctl.checkpointRestartFrom.empty())
        for (std::size_t i = 0; i < blocks.size(); ++i)
        {
            const std::string why = blocks[i]->checkpointUnsupportedPhysics();
            if (!why.empty())
                cfFatal("coupling checkpoint: block " + std::to_string(i)
                        + " " + why + "; drop the checkpoint or use a model"
                          " whose state it carries");
        }
    if (!ctl.checkpointRestartFrom.empty())
    {
        const Checkpoint cp = Checkpoint::read(ctl.checkpointRestartFrom);
        if (cp.metaStringOr("app", "") != "coupled-1d3d-transient")
            cfFatal("coupling checkpoint: expected app 'coupled-1d3d-transient', got '"
                    + cp.metaStringOr("app", "(none)") + "'");
        if (cp.numberOr("dt", -1.0) != dt || cp.numberOr("endTime", -1.0) != endTime)
            cfFatal("coupling checkpoint: dt/endTime mismatch");
        net.readState(cp);
        const std::vector<double> conv = checkpointScalars(
            cp, "coupledConvective", edges.size());
        for (std::size_t i = 0; i < conv.size(); ++i)
            net.setCoupledConvective(edges[i], conv[i]);
        const std::vector<double> sg = checkpointScalars(
            cp, "signs", edges.size());
        for (std::size_t i = 0; i < edges.size(); ++i)
        {
            const int v = static_cast<int>(sg[i]);
            if (sg[i] != v || (v != -1 && v != 0 && v != 1))
                cfFatal("coupling checkpoint: invalid sign entry");
            signs[i] = v;
        }
        t1 = checkpointScalars(cp, "t1", edges.size());
        rRestored = checkpointScalars(cp, "interfaceR", edges.size());
        for (std::size_t i = 0; i < blocks.size(); ++i)
            blocks[i]->restoreState(cp, "block" + std::to_string(i));
        const long long stepBase = cp.integer("step");
        if (stepBase < 0)
            cfFatal("coupling checkpoint: invalid step in restart file");
        sStart = static_cast<std::size_t>(stepBase);
        if (sStart >= nSteps)
            cfFatal("coupling checkpoint: step " + std::to_string(stepBase)
                    + " is beyond endTime (" + std::to_string(nSteps) + " steps)");
        log::info("coupling: restarted from ", ctl.checkpointRestartFrom,
                  " at step ", stepBase, " t ", fmt(net.time()));
    }
    const auto writeCheckpoint = [&](std::size_t stepNo)
    {
        if (ctl.checkpointPrefix.empty()) return;
        Checkpoint cp;
        net.writeState(cp);
        cp.setMeta("app", "coupled-1d3d-transient");
        cp.setInteger("step", static_cast<long long>(stepNo));
        cp.setNumber("dt", dt);
        cp.setNumber("endTime", endTime);
        // only the coupled edges own interface coefficients: pipes without a
        // partner have none, and setCoupledConvective refuses them by design
        std::vector<double> conv(edges.size(), 0.0);
        for (std::size_t i = 0; i < edges.size(); ++i)
            conv[i] = net.coupledConvectiveOf(edges[i]);
        cp.addScalar("coupledConvective", conv);
        cp.addScalar("signs", std::vector<double>(signs.begin(), signs.end()));
        cp.addScalar("t1", t1);
        cp.addScalar("interfaceR", std::vector<double>(R.begin(), R.end()));
        for (std::size_t i = 0; i < blocks.size(); ++i)
            blocks[i]->saveState(cp, "block" + std::to_string(i));
        std::ostringstream name;
        name << ctl.checkpointPrefix << '_' << std::setw(6) << std::setfill('0')
             << stepNo << ".chk";
        cp.write(name.str());
        log::info("coupling: checkpoint wrote ", name.str(), " step ", stepNo,
                  " t ", fmt(net.time()));
    };

    for (std::size_t i = 0; i < edges.size(); ++i)
    {
        const label edge = edges[i];
        if (edge < 0 || static_cast<std::size_t>(edge) >= net.pipeNames().size())
            cfFatal("coupling: no transient pipe at index " + std::to_string(edge));
        const std::string& name = net.pipeNames()[static_cast<std::size_t>(edge)];
        bool repeats = false;
        for (std::size_t j = 0; j < i; ++j)
            repeats = repeats || (edges[j] == edge);
        if (repeats)
            cfFatal("coupling: transient pipe '" + name + "' is coupled twice");
        if (blocks[i] == nullptr)
            cfFatal("coupling: transient edge '" + name + "' has no partner");
        R[i] = net.coupledResistanceOf(edge);
        if (!(R[i] > 0))
            cfFatal("coupling: transient pipe '" + name
                    + "' is a coupled edge but carries no starting resistance");
    }

    // the coefficients the run starts from: the quasi-Newton works in units of
    // them, edge by edge
    if (!rRestored.empty())
        for (std::size_t i = 0; i < R.size(); ++i)
        {
            R[i] = rRestored[i];
            // the installed resistance is what the network's momentum row
            // reads before any pass updates it; a restart that leaves the
            // case's seed installed would re-converge through the interface
            // tolerance instead of continuing the trajectory bit-for-bit
            net.setCoupledResistance(edges[i], R[i]);
        }
    for (std::size_t i = 0; i < R.size(); ++i)
        if (!(R[i] > 0))
            cfFatal("coupling checkpoint: restored interface resistance on"
                    " edge '" + net.pipeNames()[static_cast<std::size_t>(edges[i])]
                    + "' is not positive");
    const std::vector<scalar> Rseed = R;

    TransientCoupledResult out;
    out.edges = edges;
    out.nodeNames.assign(net.nodeNames().begin(), net.nodeNames().end());    out.pipeNames.assign(net.pipeNames().begin(), net.pipeNames().end());

    std::unique_ptr<InterfaceQuasiNewton> qn;
    if (ctl.accelerate)
        qn = std::make_unique<InterfaceQuasiNewton>(ctl.qnHistory, ctl.qnLimit);

    // Where the detailed region's inertance comes from - per edge if the caller
    // says so, otherwise one answer for the whole interface. A partner that
    // measures its own hands the number to the network's momentum row, which
    // keeps it implicit exactly as the pipe's own rho*L/A was kept - the one way
    // a detailed region can state its momentum without putting it into the
    // interface coefficient, where a rate falling through the step would turn it
    // negative. The measurement is a property of the mesh, so it is taken once
    // before any step is solved, and every edge that is asked for is checked
    // before any of them is installed: a partner that states no region must not
    // leave the network half-declared, and an edge the caller did not name a
    // source for keeps the drawing's number rather than inheriting its
    // neighbour's.
    {
        const std::vector<int>& perEdge = ctl.inertiaFromPartnerPerEdge;
        if (!perEdge.empty() && perEdge.size() != edges.size())
            cfFatal("coupling: transient controls name an inertia source for "
                    + std::to_string(perEdge.size()) + " edges but the interface"
                      " has " + std::to_string(edges.size()));
        std::vector<int> source(edges.size(), ctl.inertiaFromPartner ? 1 : 0);
        for (std::size_t i = 0; i < perEdge.size(); ++i) source[i] = perEdge[i];

        std::vector<scalar> measured(edges.size(), 0.0);
        for (std::size_t i = 0; i < edges.size(); ++i)
        {
            const std::string& name =
                net.pipeNames()[static_cast<std::size_t>(edges[i])];
            if (source[i] == 0) continue;
            measured[i] = source[i] == 1 ? blocks[i]->regionInertance()
                                         : blocks[i]->probeInertance();
            if (!(measured[i] > 0))
                cfFatal("coupling: transient pipe '" + name + "' is to take its"
                        " inertance from "
                        + std::string(source[i] == 1
                                          ? "its partner's region"
                                          : "the slab of it the partner measures")
                        + ", which measures " + std::to_string(measured[i])
                        + " kg/m4: a partner that states no region has nothing to"
                          " install");
        }
        for (std::size_t i = 0; i < edges.size(); ++i)
        {
            if (source[i] != 0) net.setCoupledInertia(edges[i], measured[i]);
        }
    }

    // Which edges' rows pay for their own region's changing profile. Checked
    // here, once, so a case that names a source for a number of edges the
    // interface does not have fails before it has solved anything. Nothing is
    // installed yet: every row starts on the shape account it was given by the
    // pass before, and the first pass of the first step reports the account
    // without charging it, exactly as the run that never asks does.
    std::vector<int> charge(edges.size(), 0);
    {
        const std::vector<int>& perEdge = ctl.convectiveIntoRowPerEdge;
        if (!perEdge.empty() && perEdge.size() != edges.size())
            cfFatal("coupling: transient controls name a shape charge for "
                    + std::to_string(perEdge.size()) + " edges but the interface"
                      " has " + std::to_string(edges.size()));
        for (std::size_t i = 0; i < perEdge.size(); ++i)
        {
            if (perEdge[i] != 0 && perEdge[i] != 1)
                cfFatal("coupling: transient edge " + std::to_string(i)
                        + " is asked to charge its row with "
                        + std::to_string(perEdge[i])
                        + ", which is neither report (0) nor charge (1)");
            charge[i] = perEdge[i];
        }
    }

    for (std::size_t s = sStart; s < nSteps; ++s)
    {
        TransientCoupledStep step;
        label passes = 0;
        bool agreed = false;
        if (qn)
            qn->reset();

        // The level's history goes to the partners before anything is solved:
        // the committed rate is what this level accelerates away from, and a
        // partner that carries its own `du/dt` takes the field it stands on here
        // and only here, so no number of re-solves of this level can move it.
        std::vector<scalar> qPrev(edges.size(), 0.0);
        {
            const std::vector<double> committed = net.pipeFlows();
            for (std::size_t i = 0; i < edges.size(); ++i)
            {
                const double qCom = committed[static_cast<std::size_t>(edges[i])];
                qPrev[i] = std::abs(qCom);
                // J5 (5.453): latch the level's edge sign from the committed
                // rate; an exactly-zero commit keeps the previous side (the
                // two-sided continuous convention through a crossing).
                if (ctl.flowSignDiagram && qCom < 0.0) signs[i] = -1;
                else if (ctl.flowSignDiagram && qCom > 0.0) signs[i] = 1;
                blocks[i]->beginTimeLevel(dt, qPrev[i]);
            }
        }

        // The thermal node's implicit-Euler base is this level's committed
        // temperature: every pass may re-evaluate the wall heat at a new T1,
        // but none may move the time level it is stepping away from.
        const std::vector<scalar> t1Start = t1;

        // Re-solve the same step from the same committed start until every
        // partner's drop belongs to the rate the step delivers through its edge.
        // Nothing is advanced in here, so the refresh is a real iteration on one
        // time level rather than a drift along the trajectory.
        for (label pass = 1; pass <= ctl.maxSubIterations; ++pass)
        {
            const double newton = net.solveStep(dt);

            TransientInterfacePass rec;
            rec.pass = pass;
            rec.newtonResidual = newton;
            scalar worst = 0;
            scalar worstThermal = 0;
            for (std::size_t i = 0; i < edges.size(); ++i)
            {
                const label edge = edges[i];
                EdgeExchange ex;
                ex.edge = edge;
                ex.name = net.pipeNames()[static_cast<std::size_t>(edge)];
                ex.resistance = R[i];
                const double qRaw = net.pendingPipeFlow(edge);
                ex.q = std::abs(qRaw);
                // J5 (5.453): which side of the flow-sign diagram this trial
                // runs on (always +1 while the diagram is off, so every
                // shipped reading and refusal is unchanged).
                const int sgnTrial = ctl.flowSignDiagram
                                         ? (qRaw < 0.0 ? -1 : 1) : 1;
                ex.flowSign = sgnTrial;
                if (!(ex.q > 0))
                {
                    if (!ctl.flowSignDiagram)
                        cfFatal("coupling: the transient step delivers no rate"
                                " through coupled pipe '" + ex.name + "'; a"
                                " partner cannot be evaluated at zero rate");
                    // Two-sided continuous convention through a crossing:
                    // price the partner at a floor instead of refusing the
                    // step. Both drops tend to zero with the rate, so the
                    // residual keeps the ratio it had before the crossing.
                    ex.q = std::max(1e-9 * qPrev[i], 1e-15);
                }
                // D8 increment 1: the temperature this edge's 1D node carries
                // is the inlet condition the 3D energy solve must answer at.
                // An undeclared case never calls this hook.
                if (thermalOn) blocks[i]->setThermalBoundary(t1[i]);
                ex.dpPa = blocks[i]->lossAt(ex.q);
                ex.inertance = net.pipeInertia(edge);
                ex.unsteady = blocks[i]->unsteadyDrop();
                ex.qPrev = qPrev[i];
                // J5 (5.453): on a level where the flow crossed zero the
                // change is the full |q| + |qPrev|: the difference of
                // magnitudes would report a step that barely moved while
                // the signed rate swung through zero.
                ex.dq = (sgnTrial != signs[i] && qPrev[i] > 0.0)
                            ? ex.q + qPrev[i] : ex.q - qPrev[i];
                // What the region's momentum is worth is a claim the row makes,
                // so it is kept out of the equation the interface iterates on:
                // the partner's friction is what the resistance is charged with,
                // whether or not the partner also carried an acceleration.
                ex.dpInertialPa = ex.unsteady ? blocks[i]->lastInertialDrop() : 0.0;
                ex.dpFrictionPa = ex.dpPa - ex.dpInertialPa;
                // The shape is part of what this level asked for, so it is read
                // back level by level rather than once at the end of the run: the
                // inlet is the declared profile, the outlet is the region's own,
                // and which way the two differ says whether the region had to grow
                // the profile or shed the excess. It is read before the chord
                // because on an edge whose row pays for it, the difference is not
                // the block's alone to carry any more.
                const ProfileLedger ledger = blocks[i]->profileLedger();
                ex.inletShape = ledger.shape;
                ex.fluxImposed = ledger.fluxImposed;
                ex.betaImposed = ledger.betaImposed;
                ex.betaIn = ledger.betaIn;
                ex.betaOut = ledger.betaOut;
                ex.inletArea = ledger.inletArea;
                // The same solve's pressure stations, reduced to the one number
                // that says whether the inlet was fuller than the region: the
                // height of the highest station above the first. Captured here,
                // with the rest of the ledger, so the level keeps its own rise.
                ex.pRisePa = ledger.pRisePa;
                ex.pRiseX = ledger.pRiseX;
                ex.dpConvectivePa = ledger.dpConvectivePa;
                // Who pays for it is the case's decision, taken per edge, and it
                // is stated once for both sides of it: the row's new term and the
                // part of the block's friction the resistance gives up are the
                // same number. An edge that was only asked to report it leaves
                // the account where it was -- on the line, in no equation.
                ex.convectiveRowPa = charge[i] ? ex.dpConvectivePa : 0.0;
                const scalar base = ex.unsteady ? ex.dpFrictionPa : ex.dpPa;
                ex.chordPa = base - ex.convectiveRowPa;
                if (charge[i] && !(ex.chordPa > 0))
                    cfFatal("coupling: transient pipe '" + ex.name + "' has "
                            + fmt(base) + " Pa for its resistance to carry, of"
                              " which its own region's changing profile is worth "
                            + fmt(ex.dpConvectivePa)
                            + " Pa: charging this edge's row with the shape account"
                              " would leave " + fmt(ex.chordPa)
                              + " Pa for the wall, so the friction this region"
                                " reports cannot pay for the profile it reports");
                if (!(ex.chordPa > 0))
                    cfFatal("coupling: transient pipe '" + ex.name
                            + "' reports a drop of " + fmt(ex.dpPa) + " Pa of which"
                              " the acceleration of its own region is worth "
                            + fmt(ex.dpInertialPa)
                            + " Pa, leaving no friction for a resistance to carry:"
                              " the inertance installed on this edge (M "
                            + fmt(ex.inertance) + " kg/m4 over a rate change of "
                            + fmt(ex.dq) + " m3/s in " + fmt(dt)
                            + " s) is larger than the momentum the region itself"
                              " can account for");
                ex.residual = std::abs(ex.resistance * ex.q - ex.chordPa)
                              / std::max(std::abs(ex.chordPa), 1e-300);
                // The row as the 1D side writes it, against the drop as the
                // region's own momentum balance reports it. This is the number
                // the interface cannot iterate away, and the only one that says
                // whether the inertance installed above belongs to this region.
                // The shape term belongs here too, because the chord it came from
                // stopped carrying it: split the account between the two sides or
                // not, the row answers for the same statement either way.
                ex.rowDropPa = ex.resistance * ex.q
                               + ex.inertance * ex.dq / static_cast<scalar>(dt)
                               + ex.convectiveRowPa;
                ex.rowError = ex.unsteady
                              ? (ex.rowDropPa - ex.dpPa) / ex.dpPa : 0.0;
                ex.sweeps = blocks[i]->lastSweeps();
                ex.blockConverged = blocks[i]->lastConverged();

                if (thermalOn)
                {
                    const ThermalLedger tl = blocks[i]->thermalLedger();
                    if (!tl.enabled || !(tl.length > 0))
                        cfFatal("coupling: transient pipe '" + ex.name
                                + "' is asked for a thermal exchange but its"
                                  " partner reports no energy ledger");
                    ex.thermalOn = true;
                    ex.inletTemperature = tl.inletTemperature;
                    ex.wallHeatRate = tl.wallHeatRate;
                    ex.inletHeatRate = tl.inletHeatRate;
                    ex.enthalpyOut = tl.enthalpyOut;
                    ex.lineHeatFlux = tl.wallHeatRate / tl.length;
                    ex.t1d = t1[i];
                    ex.thermalBalance = tl.heatBalance;
                    // One lumped node per coupled edge: advection brings the
                    // source temperature in, the 3D wall heat goes in, and the
                    // node's own capacity is the only storage. A pass is
                    // agreed only when the candidate equals the T that was
                    // just handed to the 3D inlet.
                    const scalar rhoCp = ctl.thermal.energy.rho * ctl.thermal.energy.cp;
                    const scalar advection =
                        rhoCp * ex.q * (ctl.thermal.sourceTemperature - t1[i]);
                    const scalar candidate = t1Start[i]
                        + dt / ctl.thermal.capacity1d * (advection + ex.wallHeatRate);
                    ex.thermalResidual = candidate - t1[i];
                    worstThermal = std::max(worstThermal, std::abs(ex.thermalResidual));
                    t1[i] += ctl.thermal.relax * ex.thermalResidual;
                }
                worst = std::max(worst, ex.residual);
                rec.edges.push_back(ex);
            }
            step.history.push_back(rec);
            passes = pass;
            step.thermalResidual = worstThermal;

            if (worst <= ctl.tolerance
                && (!thermalOn || worstThermal <= ctl.thermal.tolerance))
            {
                agreed = true;
                break;
            }
            if (qn)
            {
                std::vector<scalar> x(R.size()), r(R.size());
                for (std::size_t i = 0; i < R.size(); ++i)
                {
                    const EdgeExchange& ex = rec.edges[i];
                    x[i] = ex.resistance / Rseed[i];
                    r[i] = (ex.chordPa / ex.q - ex.resistance) / Rseed[i];
                }
                const std::vector<scalar> next = qn->next(x, r, ctl.relax);
                for (std::size_t i = 0; i < R.size(); ++i)
                {
                    R[i] = next[i] * Rseed[i];
                    net.setCoupledResistance(edges[i], R[i]);
                }
            }
            else
            {
                for (std::size_t i = 0; i < edges.size(); ++i)
                {
                    const EdgeExchange& ex = rec.edges[i];
                    R[i] = (1.0 - ctl.relax) * R[i] + ctl.relax * (ex.chordPa / ex.q);
                    net.setCoupledResistance(edges[i], R[i]);
                }
            }

            // and the row's shape term is installed with it, reduced to the
            // coefficient the row multiplies by |Q|*Q: the two refreshes come
            // from the same solve, so an edge that was told to charge its row
            // never has its account paid twice, once by the chord and once by
            // the row. An edge that was told only to report it is installed
            // with 0, which is the term the row has been carrying all along.
            for (std::size_t i = 0; i < edges.size(); ++i)
            {
                const EdgeExchange& ex = rec.edges[i];
                net.setCoupledConvective(
                    edges[i], ex.convectiveRowPa / (ex.q * ex.q));
            }
        }

        if (!agreed)
        {
            const EdgeExchange& worst = *std::max_element(
                step.history.back().edges.begin(),
                step.history.back().edges.end(),
                [](const EdgeExchange& a, const EdgeExchange& b)
                { return a.residual < b.residual; });
            cfFatal("coupling: the transient interface did not agree at step "
                    + std::to_string(s + 1) + " after "
                    + std::to_string(passes) + " passes (worst edge '" + worst.name
                    + "': residual " + fmt(worst.residual) + ", rate "
                    + fmt(worst.q) + " m3/s, thermal residual "
                    + fmt(step.thermalResidual) + " K at t "
                    + fmt(net.time() + dt) + " s)");
        }

        // the accepted step is the one solved with the coefficients it reports,
        // and those coefficients are what the next step starts from
        net.commitStep();
        // J5 (5.453): the accepted step's rates set the next level's diagram.
        if (ctl.flowSignDiagram)
        {
            const std::vector<double> done = net.pipeFlows();
            for (std::size_t i = 0; i < edges.size(); ++i)
            {
                const double q = done[static_cast<std::size_t>(edges[i])];
                if (q < 0.0) signs[i] = -1;
                else if (q > 0.0) signs[i] = 1;
            }
        }
        step.t = net.time();
        step.passes = passes;
        step.edges = step.history.back().edges;
        step.pressure = net.pressure();
        step.flowRate = net.pipeFlows();
        out.steps.push_back(std::move(step));
        if (ctl.checkpointEvery > 0
            && ((s + 1) % static_cast<std::size_t>(ctl.checkpointEvery) == 0
                || s + 1 == nSteps))
            writeCheckpoint(s + 1);
    }

    out.state = out.steps.back().edges;
    for (const EdgeExchange& ex : out.state)
        out.residual = std::max(out.residual, ex.residual);
    return out;
}

} // namespace coupling
} // namespace cf
