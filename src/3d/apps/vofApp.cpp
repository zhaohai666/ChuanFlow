// chflow-vof: two things done to one interface. Either transport a phase
// fraction in a prescribed divergence-free velocity and report the geometry it
// implies, or keep the interface still and report the pressure-velocity
// response to the surface force it implies.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Checkpoint.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/PisoSolver.h"
#include "cf/fvm/VtkWriter.h"
#include "cf/multiphase/Plic.h"
#include "cf/multiphase/VoF.h"
#include "cf/multiphase/VofContactAngle.h"
#include "cf/multiphase/VofFilm.h"
#include "cf/multiphase/VofPhaseChange.h"
#include "cf/pvt/ComponentData.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/PvtCase.h"
#include "cf/pvt/SurfaceTension.h"

#include "MultiphaseProperties.h"
#include "PrPhaseArm.h"
#include "caseTurbulence.h"
#include "cf/fvm/VofCompressible.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

/// The two analytic fields the transport increment is verified with. Both are
/// linear in the coordinates, which makes the discrete flux divergence of every
/// cell exactly zero -- summing U(x_f) & Sf over a closed polyhedron is the
/// integral of div(U) whenever U is linear -- so the transport is conservative
/// and bounded by construction rather than by luck.
struct VelocityField
{
    enum Kind { Uniform, Rotation } kind = Uniform;
    Vector u = Vector::zero();      // Uniform
    scalar omega = 0;               // Rotation
    Vector center = Vector::zero(); // Rotation

    Vector at(const Vector& x) const
    {
        if (kind == Uniform) return u;
        const Vector r = x - center;
        return omega * Vector{-r.y, r.x, 0.0};
    }
};

/// Absent means the case drives the momentum instead of the transport, which is
/// what `surfaceTension{}` is for; the caller rejects a case with neither.
bool loadVelocity(const Dictionary& caseDict, VelocityField& v)
{
    if (!caseDict.has("velocity")) return false;
    const Dictionary& vd = caseDict.getDict("velocity");
    const std::string type = vd.getWord("type");
    if (type == "uniform")
    {
        const auto l = vd.getScalarList("U");
        v.kind = VelocityField::Uniform;
        v.u = Vector{l[0], l[1], l[2]};
    }
    else if (type == "rotation")
    {
        v.kind = VelocityField::Rotation;
        v.omega = vd.getScalar("omega");
        const auto l = vd.getScalarList("center");
        v.center = Vector{l[0], l[1], l[2]};
    }
    else
    {
        cfFatal("vof: velocity type must be uniform or rotation");
    }
    return true;
}

/// An analytic absolute thermodynamic pressure on cell centres, used only as
/// the input to the per-cell Weinaug-Katz sigma. It is deliberately unrelated
/// to the solved (kinematic, density-scaled) momentum pressure `p`.
///     p_cell = p0 + gradient . (x_cell - reference)
struct LinearPressureField
{
    scalar p0 = 0;
    Vector gradient = Vector::zero();
    Vector reference = Vector::zero();

    Vector centreAt(const Vector& x) const { return x - reference; }
    scalar at(const Vector& x) const { return p0 + dot(gradient, centreAt(x)); }
};

/// The opt-in per-cell sigma source. Every field is read from the case; nothing
/// is inferred, so a checker can re-derive sigma from (T, p_cell, z, P) alone.
struct SigmaFromP
{
    scalar T = 0;
    pvt::Mixture mixture;            // feed, normalised once at load time
    std::vector<scalar> parachorsSi; // SI parachors in feed order
    LinearPressureField pressure;
};

bool loadSigmaFromP(const Dictionary& sd, SigmaFromP& s)
{
    if (!sd.has("sigmaFromP")) return false;
    const Dictionary& bd = sd.getDict("sigmaFromP");
    s.T = bd.getScalar("temperature");
    if (!(s.T > 0.0)) cfFatal("vof: sigmaFromP temperature must be positive");

    const Dictionary& comp = bd.getDict("composition");
    if (comp.keys().empty()) cfFatal("vof: sigmaFromP composition is empty");
    for (const std::string& name : comp.keys())
    {
        const Dictionary::Node& node = comp.find(name);
        if (node.kind != Dictionary::Kind::scalar)
            cfFatal("vof: sigmaFromP composition entry '" + name + "' must be a number");
        if (!(node.scalar >= 0.0))
            cfFatal("vof: sigmaFromP composition entry '" + name + "' must not be negative");
    }
    // The canonical loader owns the component registry and normalisation, so
    // VOF cannot drift from what pvtApp reads for the same composition block.
    s.mixture = pvt::loadComposition(comp);

    const Dictionary::Node& pn = bd.find("parachors");
    if (pn.kind == Dictionary::Kind::word && pn.word == "fromTable")
    {
        // Use the verified built-in table rather than transcribing parachors.
        s.parachorsSi = pvt::parachorsFromTableSi(s.mixture.components());
    }
    else if (pn.kind == Dictionary::Kind::list)
    {
        s.parachorsSi = bd.getScalarList("parachors");
        if (s.parachorsSi.size() != s.mixture.size())
            cfFatal("vof: sigmaFromP parachors need one SI value per component");
        for (const scalar p : s.parachorsSi)
            if (!(p > 0.0)) cfFatal("vof: sigmaFromP parachors must be positive");
    }
    else
    {
        cfFatal("vof: sigmaFromP parachors must be fromTable or an SI list");
    }

    const Dictionary& pd = bd.getDict("pressureField");
    if (pd.getWord("type") != "linear")
        cfFatal("vof: sigmaFromP pressureField type must be linear");
    s.pressure.p0 = pd.getScalar("p0");
    if (!(s.pressure.p0 > 0.0)) cfFatal("vof: sigmaFromP pressureField p0 must be positive");
    const auto g = pd.getScalarList("gradient");
    if (g.size() != 3) cfFatal("vof: sigmaFromP pressureField gradient needs 3 numbers");
    s.pressure.gradient = Vector{g[0], g[1], g[2]};
    if (pd.has("reference"))
    {
        const auto r = pd.getScalarList("reference");
        if (r.size() != 3) cfFatal("vof: sigmaFromP pressureField reference needs 3 numbers");
        s.pressure.reference = Vector{r[0], r[1], r[2]};
    }
    return true;
}

/// The surface force the interface implies. The incompressible momentum
/// equation this app drives is in acceleration form, so the case gives the
/// surface tension (N/m) and the density it is scaled by, and `nu` is the
/// kinematic viscosity that damps whatever the force starts. `advect` couples
/// the transport to the flux the coupling solves: the interface then moves, and
/// the case becomes a droplet pushed around by its own surface force.
struct SurfaceTension
{
    bool enabled = false;
    bool advect = false;   // two-way: alpha is carried by the solved flux
    bool plicKappa = false; // the force reads the reconstruction's curvature
    scalar sigma = 0;      // N/m, used only when sigmaFromP is absent
    scalar rho = 1;        // kg/m3
    scalar nu = 0;         // m2/s
    int correctors = 2;
    scalar continuityTol = 1e-10;
    bool perCellSigma = false;
    SigmaFromP sigmaModel;
};

/// 5.650 (P1-11): Wood compressibility storage for the VOF pressure equation.
/// betaK = rhoMix * (alpha/(rhoL cL^2) + (1-alpha)/(rhoG cG^2)) is the
/// kinematic coefficient of div(U) = -betaK Dp/Dt; PISO adds C = betaK V/dt
/// to the diagonal of the pressure equation. The momentum equation keeps the
/// one-fluid density/nu of surfaceTension{}; this closes the pressure storage
/// term, not a full compressible energy/mass EOS.
struct CompressibleVof
{
    bool enabled = false;
    scalar rhoL = 1000, rhoG = 1, cL = 1500, cG = 340;
    bool prArm = false;
    compressible::PrPhaseArm pr;
};

CompressibleVof loadCompressible(const Dictionary& caseDict)
{
    CompressibleVof c;
    if (!caseDict.has("compressible")) return c;
    c.enabled = true;
    const Dictionary& d = caseDict.getDict("compressible");
    for (const auto& k : d.keys())
        if (k != "rhoL" && k != "rhoG" && k != "cL" && k != "cG" && k != "pr")
            cfFatal("vof: compressible unknown key '" + k + "'");
    if (d.has("pr"))
    {
        c.prArm = true;
        c.pr = compressible::PrPhaseArm::fromDict(d.getDict("pr"), "vof compressible");
        c.rhoL = c.pr.rhoL; c.rhoG = c.pr.rhoG;
        c.cL = c.pr.cL; c.cG = c.pr.cG;
        for (const char* k : {"rhoL", "rhoG", "cL", "cG"})
            if (d.has(k))
                cfFatal("vof: compressible pr{} and explicit phase properties "
                        "conflict; declare one source");
    }
    else
    {
        c.rhoL = d.getScalar("rhoL"); c.rhoG = d.getScalar("rhoG");
        c.cL = d.getScalar("cL"); c.cG = d.getScalar("cG");
    }
    if (!(c.rhoL > 0 && c.rhoG > 0 && c.cL > 0 && c.cG > 0)
        || !std::isfinite(c.rhoL + c.rhoG + c.cL + c.cG))
        cfFatal("vof: compressible rhoL/rhoG/cL/cG must be positive finite");
    return c;
}

/// 5.650 (P1-11): field-level VOF-DPM two-way drag source. Each cell carries
/// `particlesPerCell` droplets (radius, rhoP) with their own velocity field
/// `Up`; Schiller-Naumann drag exchanges momentum with the VOF gas fraction
/// (1-alpha). The gas acceleration is added to PISO's cellForce, so the VOF
/// pressure-velocity step responds to the droplets cell by cell instead of
/// the 0D single-cell model of §5.598.
struct VofDpmSource
{
    bool enabled = false;
    scalar particlesPerCell = 0;
    scalar rhoP = 1000;
    scalar radius = 1e-4;
    Vector slip = Vector::zero();
};

VofDpmSource loadVofDpm(const Dictionary& caseDict)
{
    VofDpmSource p;
    if (!caseDict.has("vofDpm"))
    {
        if (caseDict.has("dpm")) cfFatal("vof: use vofDpm{} (the vofApp field source), not dpm{}");
        return p;
    }
    p.enabled = true;
    const Dictionary& d = caseDict.getDict("vofDpm");
    for (const auto& k : d.keys())
        if (k != "particlesPerCell" && k != "rhoP" && k != "radius" && k != "slip")
            cfFatal("vof: vofDpm unknown key '" + k + "'");
    p.particlesPerCell = d.getScalar("particlesPerCell");
    p.rhoP = d.getScalar("rhoP");
    p.radius = d.getScalar("radius");
    if (d.has("slip"))
    {
        const auto l = d.getScalarList("slip");
        if (l.size() != 3) cfFatal("vof: vofDpm slip needs 3 numbers");
        p.slip = Vector{l[0], l[1], l[2]};
    }
    if (!(p.particlesPerCell > 0 && p.rhoP > 0 && p.radius > 0)
        || !std::isfinite(p.particlesPerCell + p.rhoP + p.radius))
        cfFatal("vof: vofDpm particlesPerCell/rhoP/radius must be positive finite");
    return p;
}

/// 5.481 (PVTMP): with a case-level `properties{}` block the fluid numbers are
/// no longer typed here: the block flashes the composition at its own (T, p)
/// and supplies sigma (Weinaug-Katz), the liquid reference density rhoL and
/// the liquid kinematic viscosity nuL = muL/rhoL. The one-fluid kinematic
/// momentum carries a single density and viscosity, so the alpha = 1 phase is
/// that reference; the vapour phase's rhoV/muV are computed and logged too,
/// and a per-phase variable-density momentum is not claimed here.
SurfaceTension loadSurfaceTension(const Dictionary& caseDict, bool fromProperties)
{
    SurfaceTension st;
    if (!caseDict.has("surfaceTension")) return st;
    const Dictionary& sd = caseDict.getDict("surfaceTension");
    st.enabled = true;
    st.advect = sd.getWordOr("advect", "false") == "true";
    st.plicKappa = sd.getWordOr("kappaPlic", "false") == "true";
    st.correctors = std::max(1, static_cast<int>(sd.getScalarOr("correctors", 2.0)));
    st.continuityTol = sd.getScalarOr("continuityTol", 1e-10);
    if (fromProperties)
    {
        // One source per number: the properties block already derives them,
        // and a typed twin beside it would be silently ignored or summed.
        for (const char* key : {"sigma", "rho", "nu", "sigmaFromP"})
            if (sd.has(key))
                cfFatal(std::string("vof: surfaceTension ") + key
                        + " and properties{} both declare the fluid; keep one"
                          " (properties{} derives sigma, rho and nu from the"
                          " flash)");
        return st;
    }
    st.perCellSigma = loadSigmaFromP(sd, st.sigmaModel);
    if (!st.perCellSigma) st.sigma = sd.getScalar("sigma");
    st.rho = sd.getScalarOr("rho", 1.0);
    st.nu = sd.getScalar("nu");
    if ((!st.perCellSigma && !(st.sigma > 0)) || !(st.rho > 0) || !(st.nu > 0))
        cfFatal("vof: surfaceTension needs positive sigma (or sigmaFromP), rho and nu");
    return st;
}

/// Velocity and pressure conditions for the momentum mode, read from the same
/// `patches{}` block the phase fraction uses. A closed box has to anchor the
/// pressure somewhere: the patch that carries `p` gets a Dirichlet, and because
/// it is also a no-slip wall the flux through it stays whatever the velocity
/// condition says, so the anchor costs nothing physically.
void loadMomentumPatches(const Dictionary& caseDict, const polyMesh& mesh,
                         volVectorField& U, volScalarField& p)
{
    if (!caseDict.has("patches")) cfFatal("vof: the momentum mode needs patches{}");
    const Dictionary& ps = caseDict.getDict("patches");
    bool anchored = false;
    for (const std::string& name : ps.keys())
    {
        const Dictionary& pd = ps.getDict(name);
        const label patch = mesh.patchIdByName(name);
        if (patch < 0) cfFatal("vof: patch '" + name + "' is not in the mesh");
        if (pd.has("U"))
        {
            const auto l = pd.getScalarList("U");
            U.setPatchValue(patch, pd.getWordOr("UType", "fixedValue"), Vector{l[0], l[1], l[2]});
        }
        if (pd.has("p"))
        {
            p.setPatchValue(patch, pd.getWordOr("pType", "fixedValue"), pd.getScalar("p"));
            anchored = true;
        }
    }
    if (!anchored) cfFatal("vof: the momentum mode needs one patch with p to anchor the pressure");
}

/// The initial interface. `plane` and `circle` with `fill cell` (the default)
/// fill whole cells, which is the standard VOF filling; `smooth > 0` writes a
/// tanh profile that many cells thick, because a geometry measurement needs an
/// interface the normal operator can actually see while the dynamics do not care
/// how the step is smeared. `fill exact` instead gives every cell the fraction of
/// itself the geometry really covers, which is what a PLIC reconstruction is
/// measured against: the field then holds no information the interface does not,
/// so anything the reconstruction reports is the scheme's and not the
/// initialisation's.
void loadAlpha(const Dictionary& caseDict, volScalarField& alpha)
{
    if (!caseDict.has("alpha")) cfFatal("vof: case has no alpha{} block");
    const Dictionary& ad = caseDict.getDict("alpha");
    const polyMesh& mesh = alpha.mesh();
    const Field<Vector>& c = mesh.cellCentres();
    const Field<scalar>& v = mesh.cellVolumes();
    Field<scalar>& a = alpha.internalField();

    if (ad.has("plane"))
    {
        const Dictionary& pd = ad.getDict("plane");
        const auto p = pd.getScalarList("point");
        const auto n = pd.getScalarList("normal");
        const Vector point{p[0], p[1], p[2]};
        Vector normal{n[0], n[1], n[2]};
        if (mag(normal) == 0) cfFatal("vof: alpha plane normal is zero");
        normal = normal / mag(normal);
        for (label i = 0; i < mesh.nCells(); ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            a[u] = dot(c[u] - point, normal) < 0 ? 1.0 : 0.0;
        }
        log::info("alpha: plane through (", point.x, ", ", point.y, ", ", point.z,
                  ") normal (", normal.x, ", ", normal.y, ", ", normal.z,
                  "), phase 1 on the negative side");
        return;
    }

    if (ad.has("circle") || ad.has("ellipse"))
    {
        const bool round = ad.has("circle");
        const Dictionary& cd = ad.getDict(round ? "circle" : "ellipse");
        const auto p = cd.getScalarList("center");
        const Vector center{p[0], p[1], p[2]};
        const scalar radiusA = cd.getScalar(round ? "radius" : "radiusA");
        const scalar radiusB = round ? radiusA : cd.getScalar("radiusB");
        const scalar smooth = cd.getScalarOr("smooth", 0.0);
        const std::string fill = cd.getWordOr("fill", "cell");
        if (fill == "exact")
        {
            if (!round) cfFatal("vof: alpha fill exact is a circle's; an ellipse fills by cell");
            if (smooth > 0) cfFatal("vof: an exactly filled interface has no smoothing to smear");
            a = vof::exactDiskAlpha(mesh, center, radiusA);
            log::info("alpha: circle centre (", center.x, ", ", center.y, ", ", center.z,
                      ") radius ", num(radiusA), " filled by its exact overlap area");
            return;
        }
        if (fill != "cell") cfFatal("vof: alpha fill must be cell or exact");
        // one representative cell edge, used only for the thickness of the
        // profile: the case is 2D by construction, so the diagonal of a cell
        // face is what the interface resolves against
        scalar dx = 0;
        for (label i = 0; i < mesh.nCells(); ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            dx = std::max(dx, std::sqrt(v[u]));
        }
        const scalar eps = smooth > 0 ? smooth * dx : 0.0;
        for (label i = 0; i < mesh.nCells(); ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            // the ellipse is a circle in the scaled coordinates, so its own
            // level set is r = 1 there; a circle keeps the plain distance so
            // its smoothing stays measured in cell widths
            const scalar r = round ? mag(c[u] - center)
                                   : std::sqrt(std::pow((c[u].x - center.x) / radiusA, 2) +
                                               std::pow((c[u].y - center.y) / radiusB, 2) +
                                               std::pow((c[u].z - center.z) / radiusA, 2));
            const scalar level = round ? radiusA : 1.0;
            a[u] = eps > 0 ? 0.5 * (1.0 - std::tanh((r - level) / eps))
                           : (r < level ? 1.0 : 0.0);
        }
        log::info("alpha: ", round ? "circle" : "ellipse", " centre (", center.x,
                  ", ", center.y, ", ", center.z, ") semi-axes ", num(radiusA),
                  " / ", num(radiusB), smooth > 0 ? " smoothed" : " cell filled");
        return;
    }

    cfFatal("vof: alpha needs a plane { point; normal; } or circle { center; radius; }");
}

/// alpha at the boundary. A phase fraction has to be fed in wherever the
/// prescribed flux enters the domain, and the initial field has to agree with
/// what is fed in, or the first reports carry a boundary artefact instead of
/// the interface.
void loadAlphaPatches(const Dictionary& caseDict, const polyMesh& mesh, volScalarField& alpha)
{
    if (!caseDict.has("patches")) return;
    const Dictionary& ps = caseDict.getDict("patches");
    for (const std::string& name : ps.keys())
    {
        const Dictionary& pd = ps.getDict(name);
        if (!pd.has("alphaType")) continue;
        const label patch = mesh.patchIdByName(name);
        if (patch < 0) cfFatal("vof: patch '" + name + "' is not in the mesh");
        alpha.setPatchValue(patch, pd.getWord("alphaType"), pd.getScalarOr("alpha", 0.0));
    }
}

/// 5.499 (VOFPHASE): opt-in phase change block. Absent keeps the legacy path.
struct PhaseChangeConfig
{
    bool enabled = false;
    vof::PhaseChangeModel model;
    scalar T0 = 0;
    Vector gradient = Vector::zero();
    Vector reference = Vector::zero();
    bool boiling() const { return model.kind == vof::PhaseChangeKind::Boiling; }
};

PhaseChangeConfig loadPhaseChange(const Dictionary& caseDict, const polyMesh& mesh)
{
    PhaseChangeConfig pc;
    if (!caseDict.has("phaseChange")) return pc;
    const Dictionary& pd = caseDict.getDict("phaseChange");
    pc.enabled = true;
    if (!pd.has("model")) cfFatal("vof: phaseChange needs model");
    const std::string m = pd.getWord("model");
    if (m == "evaporation") pc.model.kind = vof::PhaseChangeKind::Evaporation;
    else if (m == "condensation") pc.model.kind = vof::PhaseChangeKind::Condensation;
    else if (m == "boiling") pc.model.kind = vof::PhaseChangeKind::Boiling;
    else cfFatal("vof: phaseChange model must be evaporation, condensation or boiling");

    if (!pd.has("latentHeat")) cfFatal("vof: phaseChange needs latentHeat");
    pc.model.latentHeat = pd.getScalar("latentHeat");
    if (!(pc.model.latentHeat > 0))
        cfFatal("vof: phaseChange latentHeat must be positive");
    pc.model.rhoLiquid = pd.getScalarOr("rhoLiquid", 1.0);
    if (!(pc.model.rhoLiquid > 0))
        cfFatal("vof: phaseChange rhoLiquid must be positive");
    pc.model.rhoVapour = pd.getScalarOr("rhoVapour", 1.0);
    if (!(pc.model.rhoVapour > 0))
        cfFatal("vof: phaseChange rhoVapour must be positive");

    if (pc.boiling())
    {
        if (!pd.has("patch")) cfFatal("vof: phaseChange boiling needs patch");
        const std::string name = pd.getWord("patch");
        pc.model.patch = mesh.patchIdByName(name);
        if (pc.model.patch < 0)
            cfFatal("vof: phaseChange patch '" + name + "' is not in the mesh");
        const bool hasFlux = pd.has("heatFlux");
        const bool hasNuc = pd.has("nucleation");
        if (!hasFlux && !hasNuc)
            cfFatal("vof: phaseChange boiling needs heatFlux or nucleation");
        if (hasFlux && hasNuc)
            cfFatal("vof: phaseChange boiling cannot declare both heatFlux and nucleation");
        if (hasFlux)
        {
            pc.model.heatFlux = pd.getScalar("heatFlux");
            if (!(pc.model.heatFlux > 0) || !std::isfinite(pc.model.heatFlux))
                cfFatal("vof: phaseChange boiling heatFlux must be positive");
        }
        else
        {
            if (!pd.has("Tsat"))
                cfFatal("vof: phaseChange nucleation needs Tsat");
            pc.model.Tsat = pd.getScalar("Tsat");
            if (!(pc.model.Tsat > 0) || !std::isfinite(pc.model.Tsat))
                cfFatal("vof: phaseChange nucleation Tsat must be positive");
            if (!(pc.model.rhoLiquid > pc.model.rhoVapour))
                cfFatal("vof: phaseChange nucleation needs rhoLiquid > rhoVapour");
            const Dictionary& nd = pd.getDict("nucleation");
            for (const std::string& k : nd.keys())
            {
                if (k != "wallSuperheat" && k != "contactAngle" && k != "cavityRadius"
                    && k != "siteDensity" && k != "thermalBoundaryLayer"
                    && k != "surfaceTension" && k != "gravity")
                    cfFatal("vof: phaseChange nucleation declares unknown key '" + k + "'");
            }
            auto need = [&](const char* key) -> scalar
            {
                if (!nd.has(key))
                    cfFatal(std::string("vof: phaseChange nucleation needs ") + key);
                return nd.getScalar(key);
            };
            vof::NucleateBoilingModel& nm = pc.model.nucleation;
            nm.enabled = true;
            nm.wallSuperheat = need("wallSuperheat");
            nm.contactAngle = need("contactAngle");
            nm.cavityRadius = need("cavityRadius");
            nm.siteDensity = need("siteDensity");
            nm.thermalBoundaryLayer = need("thermalBoundaryLayer");
            nm.surfaceTension = need("surfaceTension");
            nm.gravity = nd.has("gravity") ? nd.getScalar("gravity") : 9.81;
            if (!(nm.wallSuperheat > 0) || !std::isfinite(nm.wallSuperheat))
                cfFatal("vof: phaseChange nucleation wallSuperheat must be positive");
            if (!(nm.contactAngle > 0 && nm.contactAngle < 180)
                || !std::isfinite(nm.contactAngle))
                cfFatal("vof: phaseChange nucleation contactAngle must be in (0,180) degrees");
            if (!(nm.cavityRadius > 0) || !std::isfinite(nm.cavityRadius))
                cfFatal("vof: phaseChange nucleation cavityRadius must be positive");
            if (!(nm.siteDensity > 0) || !std::isfinite(nm.siteDensity))
                cfFatal("vof: phaseChange nucleation siteDensity must be positive");
            if (!(nm.thermalBoundaryLayer > 0) || !std::isfinite(nm.thermalBoundaryLayer))
                cfFatal("vof: phaseChange nucleation thermalBoundaryLayer must be positive");
            if (!(nm.surfaceTension > 0) || !std::isfinite(nm.surfaceTension))
                cfFatal("vof: phaseChange nucleation surfaceTension must be positive");
            if (!(nm.gravity > 0) || !std::isfinite(nm.gravity))
                cfFatal("vof: phaseChange nucleation gravity must be positive");
        }
    }
    else
    {
        if (!pd.has("Tsat")) cfFatal("vof: phaseChange needs Tsat");
        pc.model.Tsat = pd.getScalar("Tsat");
        if (!(pc.model.Tsat > 0)) cfFatal("vof: phaseChange Tsat must be positive");
        if (!pd.has("heatTransfer"))
            cfFatal("vof: phaseChange needs heatTransfer");
        pc.model.heatTransfer = pd.getScalar("heatTransfer");
        if (!(pc.model.heatTransfer > 0))
            cfFatal("vof: phaseChange heatTransfer must be positive");
        if (!pd.has("temperatureField"))
            cfFatal("vof: phaseChange needs a temperatureField block");
        const Dictionary& tf = pd.getDict("temperatureField");
        if (!tf.has("type") || tf.getWord("type") != "linear")
            cfFatal("vof: phaseChange temperatureField type must be linear");
        if (!tf.has("T0")) cfFatal("vof: phaseChange temperatureField needs T0");
        pc.T0 = tf.getScalar("T0");
        if (!(pc.T0 > 0)) cfFatal("vof: phaseChange T0 must be positive");
        if (!tf.has("gradient"))
            cfFatal("vof: phaseChange temperatureField needs gradient");
        const auto g = tf.getScalarList("gradient");
        if (g.size() != 3)
            cfFatal("vof: phaseChange temperatureField gradient needs 3 numbers");
        pc.gradient = Vector{g[0], g[1], g[2]};
        if (tf.has("reference"))
        {
            const auto r = tf.getScalarList("reference");
            if (r.size() != 3)
                cfFatal("vof: phaseChange temperatureField reference needs 3 numbers");
            pc.reference = Vector{r[0], r[1], r[2]};
        }
    }
    return pc;
}

/// 5.499 (VOFANGLE): opt-in wall contact angle block, keyed by patch name.
struct ContactAngleConfig
{
    bool enabled = false;
    std::vector<vof::ContactAngleWall> walls;
};

ContactAngleConfig loadContactAngle(const Dictionary& caseDict, const polyMesh& mesh)
{
    ContactAngleConfig ca;
    if (!caseDict.has("contactAngle")) return ca;
    const Dictionary& cd = caseDict.getDict("contactAngle");
    if (!cd.has("walls")) cfFatal("vof: contactAngle needs a walls{} block");
    const Dictionary& wd = cd.getDict("walls");
    if (wd.keys().empty()) cfFatal("vof: contactAngle walls must not be empty");
    ca.enabled = true;
    for (const std::string& name : wd.keys())
    {
        const label patch = mesh.patchIdByName(name);
        if (patch < 0)
            cfFatal("vof: contactAngle wall '" + name + "' is not in the mesh");
        const Dictionary& pd = wd.getDict(name);
        if (!pd.has("angle"))
            cfFatal("vof: contactAngle wall '" + name + "' needs angle");
        const scalar theta = pd.getScalar("angle");
        if (!(theta >= 0.0 && theta <= 180.0) || !std::isfinite(theta))
            cfFatal("vof: contactAngle angle must lie in [0, 180] degrees");
        ca.walls.push_back(vof::ContactAngleWall{patch, theta});
    }
    return ca;
}

/// 5.499 (VOFFILM): standalone wall film mode.
struct FilmCaseConfig
{
    vof::FilmControls ctl;
    scalar thickness = 0;
    scalar bandStart = 0;
    scalar bandEnd = 0;
    bool hasBand = false;
    Vector reference = Vector::zero();
};

FilmCaseConfig loadFilmCase(const Dictionary& caseDict, const polyMesh& mesh)
{
    if (!caseDict.has("time")) cfFatal("vof: film case has no time{} block");
    if (caseDict.has("evaporation"))
        cfFatal("vof: evaporation{} belongs inside film{}");
    const Dictionary& fd = caseDict.getDict("film");
    FilmCaseConfig fc;
    if (!fd.has("patch")) cfFatal("vof: film needs patch");
    const std::string pname = fd.getWord("patch");
    fc.ctl.patch = mesh.patchIdByName(pname);
    if (fc.ctl.patch < 0)
        cfFatal("vof: film patch '" + pname + "' is not in the mesh");
    if (!fd.has("thickness")) cfFatal("vof: film needs thickness");
    fc.thickness = fd.getScalar("thickness");
    if (!(fc.thickness > 0)) cfFatal("vof: film thickness must be positive");
    fc.ctl.rho = fd.getScalarOr("rho", 1000.0);
    fc.ctl.mu = fd.getScalarOr("mu", 1e-3);
    fc.ctl.gravity = fd.getScalarOr("gravity", 9.81);
    fc.ctl.shear = fd.getScalarOr("shear", 0.0);
    if (fd.has("direction"))
    {
        const auto d = fd.getScalarList("direction");
        if (d.size() != 3) cfFatal("vof: film direction needs 3 numbers");
        const Vector v{d[0], d[1], d[2]};
        if (!(mag(v) > 0)) cfFatal("vof: film direction is zero");
        fc.ctl.direction = v * (1.0 / mag(v));
    }
    if (fd.has("gravityDir"))
    {
        const auto g = fd.getScalarList("gravityDir");
        if (g.size() != 3) cfFatal("vof: film gravityDir needs 3 numbers");
        const Vector v{g[0], g[1], g[2]};
        if (!(mag(v) > 0)) cfFatal("vof: film gravityDir is zero");
        fc.ctl.gravityDir = v * (1.0 / mag(v));
    }
    if (fd.has("reference"))
    {
        const auto r = fd.getScalarList("reference");
        if (r.size() != 3) cfFatal("vof: film reference needs 3 numbers");
        fc.reference = Vector{r[0], r[1], r[2]};
    }
    if (fd.has("evaporation"))
    {
        const Dictionary& ed = fd.getDict("evaporation");
        for (const std::string& k : ed.keys())
        {
            if (k != "heatFlux" && k != "latentHeat")
                cfFatal("vof: film evaporation declares unknown key '" + k
                        + "' (allowed: heatFlux, latentHeat)");
        }
        if (!ed.has("heatFlux"))
            cfFatal("vof: film evaporation needs heatFlux");
        if (!ed.has("latentHeat"))
            cfFatal("vof: film evaporation needs latentHeat");
        fc.ctl.evaporation.enabled = true;
        fc.ctl.evaporation.heatFlux = ed.getScalar("heatFlux");
        fc.ctl.evaporation.latentHeat = ed.getScalar("latentHeat");
        if (!(fc.ctl.evaporation.heatFlux > 0)
            || !std::isfinite(fc.ctl.evaporation.heatFlux))
            cfFatal("vof: film evaporation heatFlux must be finite and positive (W/m2)");
        if (!(fc.ctl.evaporation.latentHeat > 0)
            || !std::isfinite(fc.ctl.evaporation.latentHeat))
            cfFatal("vof: film evaporation latentHeat must be finite and positive (J/kg)");
    }
    if (fd.has("band"))
    {
        const Dictionary& bd = fd.getDict("band");
        fc.hasBand = true;
        if (!bd.has("start") || !bd.has("end"))
            cfFatal("vof: film band needs start and end");
        fc.bandStart = bd.getScalar("start");
        fc.bandEnd = bd.getScalar("end");
        if (fc.bandEnd < fc.bandStart)
            cfFatal("vof: film band end must not precede start");
    }
    (void)mesh;
    return fc;
}

int runFilmCase(const polyMesh& mesh, const Dictionary& caseDict)
{
    const FilmCaseConfig fc = loadFilmCase(caseDict, mesh);
    const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(fc.ctl.patch)];
    Field<scalar> delta(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    const Field<Vector>& fcen = mesh.faceCentres();
    for (label f = p.start; f < p.start + p.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar s = dot(fcen[u] - fc.reference, fc.ctl.direction);
        if (!fc.hasBand || (s >= fc.bandStart && s <= fc.bandEnd))
            delta[u] = fc.thickness;
    }
    scalar vol0 = 0, u0 = 0;
    int wetFaces = 0;
    for (label f = p.start; f < p.start + p.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        vol0 += delta[u] * mesh.faceAreas()[u];
        if (delta[u] > 0)
        {
            ++wetFaces;
            u0 = std::max(u0, vof::filmVelocity(delta[u], fc.ctl));
        }
    }
    log::info("vof film start: patch ",
              mesh.patches()[static_cast<std::size_t>(fc.ctl.patch)].name,
              " faces ", p.size, " wetFaces ", wetFaces,
              " thickness ", num(fc.thickness), " volume ", num(vol0),
              " uMax ", num(u0));
    if (fc.ctl.evaporation.enabled)
        log::info("vof film evaporation: heatFlux ",
                  num(fc.ctl.evaporation.heatFlux), " latentHeat ",
                  num(fc.ctl.evaporation.latentHeat), " massFlux ",
                  num(fc.ctl.evaporation.heatFlux
                      / fc.ctl.evaporation.latentHeat));

    const Dictionary& td = caseDict.getDict("time");
    const scalar dt = td.getScalar("dt");
    const scalar endTime = td.getScalar("endTime");
    const int reportEvery = std::max(1, static_cast<int>(td.getScalarOr("reportEvery", 1.0)));
    const int nSteps = static_cast<int>(std::llround(endTime / dt));
    bool ok = true;
    vof::FilmStepResult last;
    scalar cumEvapVol = 0, cumEvapMass = 0;
    for (int step = 1; step <= nSteps; ++step)
    {
        last = vof::stepFilm(mesh, delta, fc.ctl, dt);
        cumEvapVol += last.evaporatedVolume;
        cumEvapMass += last.evaporatedMass;
        if (step % reportEvery != 0 && step != nSteps) continue;
        log::info("vof film t ", num(static_cast<scalar>(step) * dt),
                  " vol ", num(last.volume),
                  " volErr ", num(vol0 > 0 ? last.volume / vol0 - 1.0 : 0.0),
                  " min ", num(last.minDelta), " max ", num(last.maxDelta),
                  " mean ", num(last.meanDelta),
                  " uMax ", num(last.maxSpeed),
                  " maxCourant ", num(last.maxCourant),
                  " substeps ", last.substeps, " active ", last.activeFaces);
        if (fc.ctl.evaporation.enabled)
            log::info("vof film evaporation t ",
                      num(static_cast<scalar>(step) * dt),
                      " evapVol ", num(last.evaporatedVolume),
                      " evapMass ", num(last.evaporatedMass),
                      " cumMass ", num(cumEvapMass),
                      " balanceErr ",
                      num(vol0 > 0 ? (last.volume + cumEvapVol) / vol0 - 1.0 : 0.0),
                      " dryFaces ", last.dryFaces);
        if (!std::isfinite(last.volume) || !std::isfinite(last.minDelta) ||
            !std::isfinite(last.maxDelta) || !std::isfinite(last.maxSpeed))
        {
            log::error("vof: non-finite film state at step ", step);
            ok = false;
            break;
        }
        if (last.minDelta < -1e-12)
        {
            log::error("vof: film thickness went negative at step ", step);
            ok = false;
            break;
        }
    }
    if (fc.ctl.evaporation.enabled)
        log::info("vof film evaporation summary: evapVol ", num(cumEvapVol),
                  " evapMass ", num(cumEvapMass),
                  " balanceErr ",
                  num(vol0 > 0 ? (last.volume + cumEvapVol) / vol0 - 1.0 : 0.0));
    std::string vtk;
    if (caseDict.has("output")) vtk = caseDict.getDict("output").getWordOr("vtk", "");
    if (ok && !vtk.empty())
    {
        const label nC = mesh.nCells();
        Field<scalar> cellDelta(static_cast<std::size_t>(nC), 0.0);
        Field<scalar> cellArea(static_cast<std::size_t>(nC), 0.0);
        Field<scalar> cellSpeed(static_cast<std::size_t>(nC), 0.0);
        for (label f = p.start; f < p.start + p.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const std::size_t o = static_cast<std::size_t>(mesh.owner()[u]);
            const scalar A = mesh.faceAreas()[u];
            cellDelta[o] += delta[u] * A;
            cellArea[o] += A;
        }
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (cellArea[u] > 0) cellDelta[u] /= cellArea[u];
            cellSpeed[u] = cellDelta[u] > 0 ? vof::filmVelocity(cellDelta[u], fc.ctl) : 0.0;
        }
        VtkWriter w(mesh);
        w.addCellScalar("filmDelta", cellDelta);
        w.addCellScalar("filmSpeed", cellSpeed);
        w.write(vtk);
    }
    return ok ? 0 : 1;
}

/// Where alpha crosses 0.5 along x on the row of cells holding the phase
/// centroid. For a plane interface carried by the flow that is the position of
/// the interface; for a closed one it is its upstream crossing, which is all a
/// checker needs in order to follow the motion.
scalar crossingX50(const polyMesh& mesh, const Field<scalar>& alpha, const Vector& centroid)
{
    const Field<Vector>& c = mesh.cellCentres();
    label row = -1;
    scalar best = std::numeric_limits<scalar>::max();
    for (label i = 0; i < mesh.nCells(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        // the row is the cell nearest the centroid in the plane perpendicular
        // to x, so a one-cell-thick 2D case keeps its whole interface in it
        const scalar d = std::abs(c[u].y - centroid.y) + std::abs(c[u].z - centroid.z);
        if (d < best) { best = d; row = i; }
    }
    if (row < 0) return std::numeric_limits<scalar>::quiet_NaN();
    const Vector ref = c[static_cast<std::size_t>(row)];
    std::vector<label> cells;
    for (label i = 0; i < mesh.nCells(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        if (std::abs(c[u].y - ref.y) < 1e-9 && std::abs(c[u].z - ref.z) < 1e-9)
            cells.push_back(i);
    }
    std::sort(cells.begin(), cells.end(), [&](label a, label b)
              { return c[static_cast<std::size_t>(a)].x < c[static_cast<std::size_t>(b)].x; });
    for (std::size_t i = 1; i < cells.size(); ++i)
    {
        const scalar a0 = alpha[static_cast<std::size_t>(cells[i - 1])];
        const scalar a1 = alpha[static_cast<std::size_t>(cells[i])];
        if ((a0 - 0.5) * (a1 - 0.5) <= 0 && a0 != a1)
        {
            const scalar x0 = c[static_cast<std::size_t>(cells[i - 1])].x;
            const scalar x1 = c[static_cast<std::size_t>(cells[i])].x;
            return x0 + (x1 - x0) * (0.5 - a0) / (a1 - a0);
        }
    }
    return std::numeric_limits<scalar>::quiet_NaN();
}

/// mean kappa over the cells that carry an interface, and how many they are
void interfaceStatistics(const volScalarField& alpha, const Schemes& schemes,
                         scalar thresholdFraction,
                         const std::vector<vof::ContactAngleWall>& walls,
                         scalar& kappaMean, int& nInterface)
{
    Field<Vector> n = vof::interfaceNormal(alpha, schemes.grad, thresholdFraction);
    if (!walls.empty()) n = vof::applyContactAngle(alpha.mesh(), n, walls);
    kappaMean = 0;
    nInterface = 0;
    for (const Vector& v : n)
    {
        if (mag(v) > 0) ++nInterface;
    }
    if (nInterface == 0) return;
    const Field<scalar> k = vof::interfaceCurvature(alpha.mesh(), n);
    for (std::size_t i = 0; i < static_cast<std::size_t>(n.size()); ++i)
    {
        if (mag(n[i]) > 0) kappaMean += k[i];
    }
    kappaMean /= static_cast<scalar>(nInterface);
}

/// The geometric reconstruction the case may ask for: every cell whose alpha says
/// it holds the interface gets the plane that cuts that fraction, and the report
/// is the plane's own geometry rather than the field's slope. Absent the block,
/// the case reports the smeared-band geometry alone.
///
/// With `normal` the planes are measured and written but the transport stays the
/// finite-volume one: the surface force still reads the gradient path's curvature,
/// because the curvature of a one-cell band taken through the cell-centred divergence
/// stencil is not yet better than the smoothed one the droplet cases are verified with.
/// With `transport geometric` the alpha equation is dropped and the planes carry the
/// phase - see vof::advectGeometric.
struct ReconstructionControls
{
    bool enabled = false;
    vof::NormalChoice choice = vof::NormalChoice::Mixed;
    scalar bandTolerance = 1e-6;
    bool geometricAdvect = false;
};

ReconstructionControls loadReconstruction(const Dictionary& caseDict)
{
    ReconstructionControls rc;
    if (!caseDict.has("reconstruction")) return rc;
    const Dictionary& rd = caseDict.getDict("reconstruction");
    const std::string w = rd.getWordOr("normal", "mixed");
    rc.enabled = true;
    if (w == "youngs") rc.choice = vof::NormalChoice::Youngs;
    else if (w == "centroid") rc.choice = vof::NormalChoice::Centroid;
    else if (w == "mixed") rc.choice = vof::NormalChoice::Mixed;
    else if (w == "fit") rc.choice = vof::NormalChoice::Fit;
    else cfFatal("vof: reconstruction normal must be youngs, centroid, mixed or fit");
    rc.bandTolerance = rd.getScalarOr("bandTolerance", 1e-6);
    if (!(rc.bandTolerance >= 0.0)) cfFatal("vof: bandTolerance must not be negative");
    const std::string tr = rd.getWordOr("transport", "alpha");
    if (tr == "alpha") rc.geometricAdvect = false;
    else if (tr == "geometric") rc.geometricAdvect = true;
    else cfFatal("vof: reconstruction transport must be alpha or geometric");
    return rc;
}

/// The band, the interface area it spans, the fraction the planes read back
/// against the field they were given, and the curvature of the reconstructed
/// normals. `stamp` says when the geometry was taken, so a checker can follow the
/// band as the field moves. `k` is the curvature the case also writes, so the
/// report and the file describe the same geometry. A fitted normal reports last
/// what its neighbourhood was worth: the mean distance its planes still disagree
/// by, and the most rounds any cell took.
void logReconstruction(const volScalarField& alpha, const vof::Reconstruction& r,
                       const Field<scalar>& k, const std::string& stamp)
{
    const Field<scalar>& a = alpha.internalField();
    scalar area = 0, readBack = 0, kappaSum = 0, scatter = 0;
    int counted = 0;
    for (std::size_t u = 0; u < a.size(); ++u)
    {
        if (mag2(r.normal[u]) == 0) continue;
        ++counted;
        area += r.area[u];
        readBack = std::max(readBack, std::abs(r.fraction[u] - a[u]));
        kappaSum += k[u];
        scatter += r.fitScatter[u];
    }
    if (counted == 0)
    {
        log::info("plic ", stamp, ": band 0 cells");
        return;
    }
    log::info("plic ", stamp, ": band ", r.bandCells, " cells area ", num(area),
              " readBack ", num(readBack), " kappa ",
              num(kappaSum / static_cast<scalar>(counted)),
              r.fitRounds > 0 ? " scatter " + num(scatter / static_cast<scalar>(counted))
                                + " rounds " + std::to_string(r.fitRounds)
                              : "");
}

/// Mean pressure on each side of the interface, away from the band. The jump the
/// surface force has to balance is between the two bulk phases: the cells
/// the force actually acts on carry the smearing of the profile, so reading p
/// there would report the interface structure rather than the Laplace jump.
void phasePressures(const volScalarField& p, const Field<scalar>& alpha,
                    scalar& pIn, scalar& pOut)
{
    double si = 0, so = 0;
    int ni = 0, no = 0;
    for (std::size_t u = 0; u < static_cast<std::size_t>(p.internalField().size()); ++u)
    {
        if (alpha[u] > 0.99) { si += p.internalField()[u]; ++ni; }
        else if (alpha[u] < 0.01) { so += p.internalField()[u]; ++no; }
    }
    pIn = ni > 0 ? si / ni : std::numeric_limits<scalar>::quiet_NaN();
    pOut = no > 0 ? so / no : std::numeric_limits<scalar>::quiet_NaN();
}

/// The axes ratio of the alpha-weighted second-moment ellipse. For a uniformly
/// filled ellipse of semi-axes (a, b) it is exactly a/b, and it is what an
/// oscillating droplet's shape signal reads its period from: surface tension
/// drives it back towards 1, inertia overshoots, viscosity damps it.
scalar phaseAspect(const polyMesh& mesh, const Field<scalar>& alpha)
{
    const Field<Vector>& c = mesh.cellCentres();
    const Vector cen = vof::phaseCentroid(mesh, alpha);
    double ixx = 0, iyy = 0;
    for (label i = 0; i < mesh.nCells(); ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        const double dx = c[u].x - cen.x, dy = c[u].y - cen.y;
        ixx += alpha[u] * dx * dx;
        iyy += alpha[u] * dy * dy;
    }
    return ixx > 0 && iyy > 0 ? std::sqrt(ixx / iyy) : 1.0;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-vof <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        log::info("mesh: ", mesh.nCells(), " cells, ", mesh.nFaces(), " faces");

        // 5.499 (VOFFILM): a film{} case is a standalone wall-film sweep; it
        // does not read alpha, surfaceTension{} or momentum at all.
        if (caseDict.has("film"))
        {
            if (caseDict.has("checkpoint"))
                cfFatal("vof checkpoint: film{} does not support checkpoint");
            if (caseDict.has("velocity") || caseDict.has("surfaceTension") ||
                caseDict.has("properties") || caseDict.has("turbulence"))
                cfFatal("vof: film{} is a standalone mode; drop velocity{},"
                        " surfaceTension{}, properties{} and turbulence{}");
            return runFilmCase(mesh, caseDict);
        }

        VelocityField vel;
        const bool transport = loadVelocity(caseDict, vel);
        const bool hasProperties = caseDict.has("properties");
        if (transport && hasProperties)
            cfFatal("vof: properties{} prices the surface-tension momentum, but"
                    " this case is driven by velocity{} alone; drop properties{}"
                    " (the prescribed-velocity transport has no fluid force to"
                    " price)");
        if (hasProperties && !caseDict.has("surfaceTension"))
            cfFatal("vof: properties{} needs a surfaceTension{} block to declare"
                    " the momentum driver (advect, kappaPlic, correctors,"
                    " continuityTol); the fluid numbers themselves come from"
                    " properties{}");
        SurfaceTension st = loadSurfaceTension(caseDict, hasProperties);
        const CompressibleVof cv = loadCompressible(caseDict);
        const VofDpmSource dpmSrc = loadVofDpm(caseDict);
        if ((cv.enabled || dpmSrc.enabled) && !st.enabled)
            cfFatal("vof: compressible{} and vofDpm{} need surfaceTension{} (momentum mode)");
        if (!transport && !st.enabled)
            cfFatal("vof: case needs velocity{} to drive the transport or surfaceTension{} to drive the momentum");
        if (transport && st.enabled)
            cfFatal("vof: a case drives either the transport or the momentum, not both");
        // 5.721 (VOFTURB): the turbulence family prices the momentum diffusion
        // of the surface-tension branch. The prescribed-velocity transport has
        // no momentum to carry nut, so a turbulence{} block beside velocity{}
        // is refused instead of being silently ignored.
        const bool hasTurbulence = caseDict.has("turbulence");
        if (hasTurbulence && transport)
            cfFatal("vof: turbulence{} prices the momentum diffusion, but this"
                    " case is driven by velocity{} transport; drop turbulence{}"
                    " (the prescribed-velocity transport has no turbulent stress"
                    " to price)");
        MultiphaseState mp;
        if (hasProperties)
        {
            mp = loadMultiphaseProperties(caseDict, true);
            st.sigma = mp.sigma;
            st.rho = mp.rhoL;
            st.nu = mp.nuL();
            log::info(multiphasePropertiesReading(mp));
        }

        Schemes schemes = loadSchemes(caseDict);
        // 5.412 (T12): unlocked. This driver's transport loop now carries the
        // alpha level two steps back, so `backward` is honoured instead of refused
        // for want of a third level. `steady` and an unset word keep the step this
        // kernel has always taken; anything else is still refused rather than
        // quietly downgraded.

        if (schemes.ddt.empty() || schemes.ddt == "steady") schemes.ddt = "Euler";
        // 5.712 (K3-2): alpha advection rides vof::advectAlpha ->
        // fvm::ddtScheme, which now honours the unified CrankNicolson theta
        // split (cnTheta from the schemes block).
        if (schemes.ddt != "Euler" && schemes.ddt != "backward"
            && schemes.ddt != "CrankNicolson")
            cfFatal("vof: schemes ddt '" + schemes.ddt
                    + "' is not a time scheme this solver honours"
                      " (Euler, backward or CrankNicolson)");

        volScalarField alpha(mesh, "alpha", 0.0);
        loadAlpha(caseDict, alpha);
        loadAlphaPatches(caseDict, mesh, alpha);

        if (!caseDict.has("time")) cfFatal("vof: case has no time{} block");
        const Dictionary& td = caseDict.getDict("time");
        const scalar dt = td.getScalar("dt");
        const scalar endTime = td.getScalar("endTime");
        const int reportEvery = std::max(1, static_cast<int>(td.getScalarOr("reportEvery", 1.0)));
        const scalar threshold = td.getScalarOr("interfaceThreshold", 0.1);
        const ReconstructionControls plic = loadReconstruction(caseDict);
        if (plic.geometricAdvect && schemes.ddtFor("alpha") == "CrankNicolson"
            && schemes.cnTheta < 1.0)
            cfFatal("vof: CrankNicolson (cnTheta<1) does not apply to"
                    " reconstruction { transport geometric; }: geometric PLIC"
                    " remaps the interface by swept face prisms with no fvMatrix"
                    " time derivative to split; use transport alpha for CN");
        const PhaseChangeConfig pc = loadPhaseChange(caseDict, mesh);
        const ContactAngleConfig ca = loadContactAngle(caseDict, mesh);
        const label nCellsPc = mesh.nCells();
        Field<scalar> pcTemperature(static_cast<std::size_t>(nCellsPc), 0.0);
        if (pc.enabled && !pc.boiling())
        {
            const Field<Vector>& cc = mesh.cellCentres();
            for (label c = 0; c < nCellsPc; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                pcTemperature[u] = pc.T0 + dot(pc.gradient, cc[u] - pc.reference);
                if (!std::isfinite(pcTemperature[u]) || !(pcTemperature[u] > 0))
                    cfFatal("vof: phaseChange temperatureField gives a non-positive temperature");
            }
        }
        Field<scalar> pcRate(static_cast<std::size_t>(nCellsPc), 0.0);
        Field<Vector> pcGradAlpha(static_cast<std::size_t>(nCellsPc), Vector::zero());
        scalar pcTransferred = 0, pcExpansion = 0;
        long pcLimitedTotal = 0;
        if (pc.enabled)
        {
            log::info("vof phaseChange: model ",
                      pc.boiling() ? "boiling"
                      : pc.model.kind == vof::PhaseChangeKind::Evaporation
                            ? "evaporation" : "condensation",
                      " latentHeat ", num(pc.model.latentHeat),
                      " rhoLiquid ", num(pc.model.rhoLiquid),
                      " rhoVapour ", num(pc.model.rhoVapour),
                      pc.boiling() ? " heatFlux " : " Tsat ",
                      num(pc.boiling() ? pc.model.heatFlux : pc.model.Tsat),
                      pc.boiling()
                          ? " patch " + mesh.patches()[static_cast<std::size_t>(pc.model.patch)].name
                          : " heatTransfer " + num(pc.model.heatTransfer));
            if (pc.boiling() && pc.model.nucleation.enabled)
            {
                const vof::NucleateBoilingResult nb = vof::nucleateBoiling(pc.model);
                log::info("vof phaseChange nucleation: active ", nb.active ? 1 : 0,
                          " discriminant ", num(nb.discriminant),
                          " rcMin ", num(nb.rcMin), " rcMax ", num(nb.rcMax),
                          " departureDiameter ", num(nb.departureDiameter),
                          " departureFrequency ", num(nb.departureFrequency),
                          " heatFlux ", num(nb.heatFlux));
            }
        }
        if (ca.enabled)
        {
            const Field<Vector> rawN = vof::interfaceNormal(alpha, schemes.grad, threshold);
            const Field<Vector> appliedN = vof::applyContactAngle(mesh, rawN, ca.walls);
            const vof::ContactAngleState cs =
                vof::contactAngleState(mesh, appliedN, ca.walls);
            std::ostringstream os;
            for (std::size_t i = 0; i < ca.walls.size(); ++i)
                os << (i ? " " : "")
                   << mesh.patches()[static_cast<std::size_t>(ca.walls[i].patch)].name
                   << " " << num(ca.walls[i].thetaDeg);
            log::info("vof contactAngle: walls ",
                      static_cast<int>(ca.walls.size()), " [", os.str(), "] deg cells ",
                      cs.cells, " meanCos ", num(cs.meanCos),
                      " maxDev ", num(cs.maxDeviation));
        }
        const auto advancePhaseChange = [&](scalar t)
        {
            if (!pc.enabled) return;
            const vof::PhaseChangeStep ps = vof::applyPhaseChange(
                mesh, alpha, pc.model, dt, pcTemperature, schemes.grad,
                pc.boiling() ? nullptr : &pcGradAlpha);
            pcRate = ps.rate;
            pcTransferred += dt * ps.totalRate;
            pcExpansion += dt * ps.totalRate
                * (1.0 / pc.model.rhoVapour - 1.0 / pc.model.rhoLiquid);
            pcLimitedTotal += ps.limitedCells;
            log::info("vof phaseChange t ", num(t),
                      " totalRate ", num(ps.totalRate),
                      " transferred ", num(pcTransferred),
                      " expansion ", num(pcExpansion),
                      " cells ", ps.activeCells, " limited ", ps.limitedCells,
                      " alphaMin ", num(alpha.min()),
                      " alphaMax ", num(alpha.max()));
        };
        if (st.plicKappa && !plic.enabled)
            cfFatal("vof: surfaceTension kappaPlic needs a reconstruction{} block "
                    "to take its curvature from");
        if (plic.enabled)
            log::info("vof reconstruction: planes in every band cell, normal from ",
                      plic.choice == vof::NormalChoice::Youngs ? "youngs"
                      : plic.choice == vof::NormalChoice::Centroid ? "centroid"
                      : plic.choice == vof::NormalChoice::Fit ? "fit" : "mixed",
                      " bandTolerance ", num(plic.bandTolerance));

        vof::Controls vc;
        vc.tol = caseDict.getScalarOr("solverTol", 1e-10);
        vc.maxIter = static_cast<int>(caseDict.getScalarOr("solverMaxIter", 2000));

        const scalar mass0 = vof::phaseVolume(mesh, alpha.internalField());
        scalar kappa0 = 0;
        int nIface0 = 0;
        interfaceStatistics(alpha, schemes, threshold, ca.walls, kappa0, nIface0);
        log::info("vof start: mass ", num(mass0), " dt ", num(dt),
                  " endTime ", num(endTime), " kappa ", num(kappa0),
                  " iface ", nIface0);

        // The reconstruction of the field as it now is, with the curvature of its
        // own normals. Both are fields the report and the written geometry read,
        // and the writer keeps what it is given rather than copying it, so they
        // live here, next to the state they describe. `stamp` says when the
        // geometry was taken.
        vof::Reconstruction plicNow;
        Field<scalar> kappaPlicNow(static_cast<std::size_t>(mesh.nCells()), 0.0);
        const auto rebuildPlic = [&]()
        {
            if (!plic.enabled) return;
            plicNow = vof::reconstruct(alpha, schemes.grad, plic.choice, plic.bandTolerance);
            kappaPlicNow = vof::interfaceCurvaturePlic(mesh, plicNow);
        };
        const auto refreshPlic = [&](const std::string& stamp)
        {
            if (!plic.enabled) return;
            rebuildPlic();
            logReconstruction(alpha, plicNow, kappaPlicNow, stamp);
        };
        refreshPlic("start");

        // The initial geometry is the one with an analytic answer, so it is
        // what a case measures the normal and curvature operators against:
        // advection numerically diffuses the interface and tilts its normals
        // along the flow, which is a property of the transport, not of the
        // operators.
        const auto writeGeometry = [&](const std::string& path)
        {
            Field<Vector> n = vof::interfaceNormal(alpha, schemes.grad, threshold);
            if (ca.enabled) n = vof::applyContactAngle(mesh, n, ca.walls);
            const Field<scalar> k = vof::interfaceCurvature(mesh, n);
            VtkWriter w(mesh);
            w.addCellScalar("alpha", alpha.internalField());
            w.addCellVector("nHat", n);
            w.addCellScalar("kappa", k);
            if (plic.enabled)
            {
                w.addCellVector("nHatPlic", plicNow.normal);
                w.addCellScalar("offsetPlic", plicNow.offset);
                w.addCellScalar("areaPlic", plicNow.area);
                w.addCellVector("centrePlic", plicNow.areaCentroid);
                w.addCellScalar("kappaPlic", kappaPlicNow);
            }
            if (pc.enabled)
            {
                w.addCellScalar("mDot", pcRate);
                if (!pc.boiling())
                {
                    w.addCellScalar("T", pcTemperature);
                    w.addCellVector("gradAlphaPhase", pcGradAlpha);
                }
            }
            vof::ContactAngleState caState;
            if (ca.enabled)
            {
                caState = vof::contactAngleState(mesh, n, ca.walls);
                w.addCellScalar("cosTheta", caState.cosTheta);
            }
            w.write(path);
        };
        std::string vtkInitial;
        if (caseDict.has("output"))
            vtkInitial = caseDict.getDict("output").getWordOr("vtkInitial", "");
        if (!vtkInitial.empty()) writeGeometry(vtkInitial);

        std::string vtk;
        if (caseDict.has("output")) vtk = caseDict.getDict("output").getWordOr("vtk", "");

        const int nSteps = static_cast<int>(std::llround(endTime / dt));
        bool ok = true;

        // 5.682 (K6): optional checkpoint/restart for the surface-tension
        // momentum branch, same grammar as chflow-piso-foam:
        //   checkpoint { prefix "cp"; every 10; restartFrom "cp_000020.chk"; }
        bool cpOn = false;
        std::string cpPrefix, cpRestartPath;
        int cpEvery = 0;
        if (caseDict.has("checkpoint"))
        {
            cpOn = true;
            const Dictionary& cpd = caseDict.getDict("checkpoint");
            for (const auto& k : cpd.keys())
                if (k != "prefix" && k != "every" && k != "restartFrom")
                    cfFatal("vof checkpoint: unknown key '" + k + "'");
            if (cpd.has("prefix")) cpPrefix = cpd.getWord("prefix");
            if (cpd.has("every"))
            {
                const scalar ev = cpd.getScalar("every");
                cpEvery = static_cast<int>(ev);
                if (!(ev == static_cast<scalar>(cpEvery)) || cpEvery < 1)
                    cfFatal("vof checkpoint: every must be a positive integer");
            }
            if (cpd.has("restartFrom")) cpRestartPath = cpd.getWord("restartFrom");
            if (cpEvery > 0 && cpPrefix.empty())
                cfFatal("vof checkpoint: every requires prefix");
            if (cpPrefix.empty() && cpRestartPath.empty())
                cfFatal("vof checkpoint: needs prefix or restartFrom");
            if (transport)
                cfFatal("vof checkpoint: supports only the surfaceTension{}"
                        " momentum branch, not velocity{} transport");
        }

        if (transport)
        {
            Field<scalar> phi(static_cast<std::size_t>(mesh.nFaces()), 0.0);
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                phi[u] = dot(vel.at(mesh.faceCentres()[u]), mesh.faceSf()[u]);
            }
            // the discrete continuity of the prescribed field, reported because
            // everything the transport conserves rests on it being zero
            scalar maxDiv = 0;
            const Field<scalar> divPhi = fvc::divPhi(mesh, phi);
            for (const scalar d : divPhi) maxDiv = std::max(maxDiv, std::abs(d));
            log::info("vof velocity: ",
                      vel.kind == VelocityField::Uniform ? "uniform" : "rotation",
                      " max |div(phi)| ", num(maxDiv));

            SolverReport last;
            // 5.412 (T12): the transport's own three-level history. The caller
            // keeps it because only the caller knows whether the previous level
            // is the previous TIME level (a PLIC re-solve is not).
            Field<scalar> alphaOldOld;
            scalar dtAlpha = 0.0;
            long alphaBdf2 = 0, alphaSteps = 0;
            for (int step = 1; step <= nSteps; ++step)
            {
                const scalar t = static_cast<scalar>(step) * dt;
                vof::GeometricStep geo;
                if (plic.geometricAdvect)
                {
                    // the planes are the ones the field was reconstructed into at the
                    // end of the previous step, so what crosses a face is the interface
                    // the case also reports and writes
                    rebuildPlic();
                    geo = vof::advectGeometric(alpha, phi, dt, plicNow);
                }
                else
                {
                    const Field<scalar> alphaLevel = alpha.internalField();
                    const bool alphaHist = !alphaOldOld.empty() && dtAlpha > 0.0
                        && schemes.ddtFor("alpha") == "backward";
                    last = vof::advectAlpha(alpha, phi, dt, schemes, vc,
                                            alphaHist ? &alphaOldOld : nullptr,
                                            alphaHist ? dtAlpha : 0.0);
                    if (alphaHist) ++alphaBdf2;
                    ++alphaSteps;
                    alphaOldOld = alphaLevel;
                    dtAlpha = dt;
                }
                advancePhaseChange(t);
                if (step % reportEvery != 0 && step != nSteps) continue;
                const scalar mass = vof::phaseVolume(mesh, alpha.internalField());
                const Vector c = vof::phaseCentroid(mesh, alpha.internalField());
                scalar kappa = 0;
                int nIface = 0;
                interfaceStatistics(alpha, schemes, threshold, ca.walls, kappa, nIface);
                refreshPlic("t " + num(t));
                if (plic.geometricAdvect)
                {
                    log::info("geo t ", num(t), " flux ", geo.fluxFaces,
                              " limited ", geo.limitedFaces, " rounds ", geo.limiterRounds,
                              " minFactor ", num(geo.minFactor),
                              " maxCourant ", num(geo.maxCourant),
                              " clamp ", num(geo.clampVolume),
                              " volErr ", num(geo.volumeError / mass0),
                              " min ", num(geo.minAlpha), " max ", num(geo.maxAlpha));
                }
                log::info("vof t ", num(t),
                          " mass ", num(mass), " massErr ", num(mass / mass0 - 1.0),
                          " min ", num(alpha.min()), " max ", num(alpha.max()),
                          " cx ", num(c.x), " cy ", num(c.y),
                          " x50 ", num(crossingX50(mesh, alpha.internalField(), c)),
                          " kappa ", num(kappa), " iface ", nIface,
                          plic.geometricAdvect ? "" : " solver ",
                          plic.geometricAdvect ? "" : num(last.iterations),
                          plic.geometricAdvect ? "" : " residual ",
                          plic.geometricAdvect ? "" : num(last.finalResidual));
                log::info("vof alpha history: three-level steps ", alphaBdf2,
                          " of ", alphaSteps, " (a transport counts three-level"
                          " steps only when it really runs backward)");
                if (!std::isfinite(mass) || !std::isfinite(alpha.min()) || !std::isfinite(alpha.max()))
                {
                    log::error("vof: non-finite phase fraction at step ", step);
                    ok = false;
                    break;
                }
            }
            // endTime 0 is a legal case: it writes the initial field and geometry
            if (ok && nSteps > 0 && !last.converged && !plic.geometricAdvect)
            {
                log::error("vof: the transport did not converge");
                ok = false;
            }
            if (ok && !vtk.empty()) writeGeometry(vtk);
        }
        else
        {
            volVectorField U(mesh, "U");
            volScalarField p(mesh, "p");
            surfaceScalarField phi(mesh, "phi", 0.0);
            loadMomentumPatches(caseDict, mesh, U, p);

            // 5.721 (VOFTURB): the boundary flux the piso-foam momentum
            // twin starts from -- an inlet carrying U prescribes the face
            // flux from the patch value, and a restart from zero flux
            // would solve the first step's momentum without the convective
            // inlet contribution the piso-foam arm has. Same ordering as
            // pisoFoamApp: the flux exists before the turbulence model is
            // created, because the model transports k with phi.
            phi.correctBoundaryFlux(U);

            // 5.721 (VOFTURB): opt-in makeTurbulence full family on the
            // surface-tension momentum branch. The one-fluid kinematic
            // momentum is the exact per-unit-mass form the RansModel family
            // is written for (matching chflow-piso-foam on the same
            // PisoSolver), which prices nuEffFace from the model every step
            // and refuses the CrankNicolson momentum that cannot carry it.
            // The laminar nu is the one fluid number the surface-tension mode
            // (or the properties{} flash) already owns and nut is the
            // additional viscosity, so properties{} + turbulence{} is the
            // cf3d_pvt wiring -- one laminar source, one eddy source, no
            // double supply.
            const std::unique_ptr<RansModel> turb =
                app::makeTurbulence(caseDict, mesh, U, phi, st.nu, schemes);
            const std::string cpTurbName =
                turb ? (turb->transportsK() ? turb->dissipationName() : "noK")
                     : "off";
            if (turb && (turb->auxField() != nullptr
                         || !turb->extraAuxFields().empty()))
                cfFatal("vof checkpoint: turbulence model '" + turb->name()
                        + "' carries stress/aux fields the checkpoint does not"
                          " store; drop turbulence{} or checkpoint{}");

            // 5.682 (K6): restore the momentum-branch state before any
            // derived field (normal/kappa/force/betaK) is built from alpha.
            Checkpoint cpData;
            bool cpRestart = false;
            int cpStepBase = 0;
            const std::size_t nCCp = static_cast<std::size_t>(mesh.nCells());
            const std::size_t nFCp = static_cast<std::size_t>(mesh.nFaces());
            if (cpOn && dpmSrc.enabled)
                cfFatal("vof checkpoint: vofDpm source state has no checkpoint"
                        " fields; drop checkpoint or vofDpm");
            if (cpOn && !cpRestartPath.empty())
            {
                cpData = Checkpoint::read(cpRestartPath);
                cpRestart = true;
                if (cpData.metaString("dimension") != "3")
                    cfFatal("vof checkpoint: expected a 3D checkpoint, got '"
                            + cpData.metaString("dimension") + "'");
                if (cpData.integer("nCells") != mesh.nCells()
                    || cpData.integer("nFaces") != mesh.nFaces())
                    cfFatal("vof checkpoint: mesh mismatch");
                if (cpData.metaString("ddt") != schemes.ddt)
                    cfFatal("vof checkpoint: ddt scheme mismatch (file '"
                            + cpData.metaString("ddt") + "', case '"
                            + schemes.ddt + "')");
                if (!cpData.hasNumber("mass0")
                    || std::abs(cpData.number("mass0") - mass0)
                           > 1e-12 * std::max(1.0, std::abs(mass0)))
                    cfFatal("vof checkpoint: initial phase volume (mass0)"
                            " does not match this deck");
                const auto scalarFromCp = [&](const char* name) {
                    std::vector<double> v = cpData.scalarArray(name);
                    if (v.size() != nCCp)
                        cfFatal(std::string("vof checkpoint: array '") + name
                                + "' has " + std::to_string(v.size())
                                + " entries, expected " + std::to_string(nCCp));
                    return Field<scalar>(v.begin(), v.end());
                };
                const std::vector<Vector> uv = cpData.vectorArray("U");
                if (uv.size() != nCCp)
                    cfFatal("vof checkpoint: array 'U' size mismatch");
                U.internalField() = Field<Vector>(uv.begin(), uv.end());
                p.internalField() = scalarFromCp("p");
                std::vector<double> ph = cpData.scalarArray("phi");
                if (ph.size() != nFCp)
                    cfFatal("vof checkpoint: array 'phi' size mismatch");
                phi.values() = Field<scalar>(ph.begin(), ph.end());
                // 5.721 (VOFTURB): the turbulence meta guards the restart the
                // same way the ddt meta does -- a file written without the
                // model (or with another one) must not silently restart into
                // a different eddy-viscosity history.
                if (cpData.metaStringOr("turbulence", "off") != cpTurbName)
                    cfFatal("vof checkpoint: turbulence mismatch (file '"
                            + cpData.metaStringOr("turbulence", "off")
                            + "', case '" + cpTurbName + "')");
                if (turb)
                    turb->restoreTransportedFields(
                        scalarFromCp("k"), scalarFromCp("dissipation"),
                        scalarFromCp("nut"));
                alpha.internalField() = scalarFromCp("alpha");
                if (pc.enabled)
                {
                    pcRate = scalarFromCp("pcRate");
                    const std::vector<Vector> pga =
                        cpData.vectorArray("pcGradAlpha");
                    if (pga.size() != nCCp)
                        cfFatal("vof checkpoint: array 'pcGradAlpha' size mismatch");
                    pcGradAlpha = Field<Vector>(pga.begin(), pga.end());
                    pcTransferred = cpData.numberOr("pcTransferred", 0.0);
                    pcExpansion = cpData.numberOr("pcExpansion", 0.0);
                    pcLimitedTotal = cpData.integerOr("pcLimitedTotal", 0);
                }
                cpStepBase = static_cast<int>(cpData.integer("step"));
                if (cpStepBase < 0 || cpStepBase > nSteps)
                    cfFatal("vof checkpoint: invalid step in restart file");
                log::info("vof: restarted from ", cpRestartPath, " at step ",
                          cpStepBase, " t ", num(static_cast<scalar>(cpStepBase) * dt));
            }

            // Per-cell sigma. Undeclared (the legacy path): one constant field,
            // which is exactly the value the original scalar kernel used.
            // sigmaFromP: each cell's thermodynamic pressure is evaluated from
            // the analytic field on its own centre, then flashed with WK.
            const label nC = mesh.nCells();
            scalar sigmaReport = st.sigma;
            Field<scalar> sigmaCell(static_cast<std::size_t>(nC), st.sigma);
            Field<scalar> sigmaOverRhoCell(static_cast<std::size_t>(nC), st.sigma / st.rho);
            Field<scalar> pThermo(static_cast<std::size_t>(nC), 0.0);
            if (st.perCellSigma)
            {
                const Field<Vector>& cc = mesh.cellCentres();
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar pc = st.sigmaModel.pressure.at(cc[u]);
                    if (!(pc > 0.0))
                        cfFatal("vof: sigmaFromP pressureField gives a non-positive pressure");
                    pThermo[u] = pc;
                    sigmaCell[u] = pvt::weinaugKatzSurfaceTension(
                        st.sigmaModel.mixture, st.sigmaModel.T, pc,
                        st.sigmaModel.parachorsSi);
                    sigmaOverRhoCell[u] = sigmaCell[u] / st.rho;
                }
                scalar sMin = sigmaCell[0], sMax = sigmaCell[0], sSum = 0;
                scalar pMin = pThermo[0], pMax = pThermo[0];
                for (const scalar s : sigmaCell)
                {
                    sMin = std::min(sMin, s);
                    sMax = std::max(sMax, s);
                    sSum += s;
                }
                for (const scalar pc : pThermo)
                {
                    pMin = std::min(pMin, pc);
                    pMax = std::max(pMax, pc);
                }
                // the single `sigma/rho` report keeps its legacy meaning on the
                // scalar path; here it is the mean kinematic value of the field
                sigmaReport = sSum / static_cast<scalar>(nC);
                log::info("vof sigmaFromP: T ", num(st.sigmaModel.T), " components ",
                          st.sigmaModel.mixture.size(),
                          " p [", num(pMin), ", ", num(pMax), "] Pa sigma [",
                          num(sMin), ", ", num(sMax), "] N/m");
            }

            // The interface drives the momentum. One-way (`advect false`) it is
            // frozen and only reads out the pressure-velocity response to the
            // force it implies; two-way the flux the coupling solves carries
            // alpha, whose new shape then drives the next step -- the loop
            // interFoam runs. The PISO flux is divergence-free to the
            // linear-solver tolerance rather than to round-off, so the two-way
            // mass statement is the boundary exchange (zero on a closed box
            // whose walls carry alpha = 0), not a closed form.
            // The slope's own read of the interface is what the written vtu
            // reports; the force reads the reconstruction's quadric when the
            // case says kappaPlic, whose curvature is what the Laplace jump
            // below is measured against.
            Field<Vector> normal = vof::interfaceNormal(alpha, schemes.grad, threshold);
            if (ca.enabled) normal = vof::applyContactAngle(mesh, normal, ca.walls);
            Field<scalar> kappa = vof::interfaceCurvature(mesh, normal);
            if (st.plicKappa) kappa = kappaPlicNow;
            Field<Vector> force = st.perCellSigma
                ? vof::surfaceTensionForce(sigmaOverRhoCell, alpha, kappa, schemes.grad)
                : vof::surfaceTensionForce(st.sigma / st.rho, alpha, kappa, schemes.grad);
            scalar fMax = 0;
            for (const Vector& f : force) fMax = std::max(fMax, mag(f));
            // the band mean of the curvature the force actually reads, which is
            // the report the Laplace jump is measured against
            scalar kBand = 0;
            label kCells = 0;
            for (scalar k : kappa)
                if (k != 0)
                {
                    kBand += k;
                    ++kCells;
                }
            if (kCells) kBand /= static_cast<scalar>(kCells);
            log::info("vof csf: sigma/rho ", num(sigmaReport / st.rho), " nu ", num(st.nu),
                      " advect ", st.advect ? "true" : "false",
                      " kappa ", num(kBand), " max |f| ", num(fMax));

            const label nCmom = mesh.nCells();
            Field<scalar> betaK(static_cast<std::size_t>(nCmom), 0.0);
            auto refreshBetaK = [&]() {
                if (!cv.enabled) return;
                const scalar invCL2 = 1.0 / (cv.cL * cv.cL);
                const scalar invCG2 = 1.0 / (cv.cG * cv.cG);
                for (label c = 0; c < nCmom; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar al = std::min(std::max(alpha.internalField()[u], 0.0), 1.0);
                    scalar rhoL = cv.rhoL, rhoG = cv.rhoG, cL = cv.cL, cG = cv.cG;
                    if (cv.prArm)
                    {
                        // field-level pressure -> real-gas vapour state: the
                        // solver pressure is kinematic, so pThermo is the
                        // declared operating pressure plus rhoMix * p.
                        const scalar rhoTmp = al * cv.rhoL + (1.0 - al) * cv.rhoG;
                        const scalar pThermo = std::max(cv.pr.p + rhoTmp * p.internalField()[u],
                                                        cv.pr.p * 1e-6);
                        rhoG = cv.pr.rhoVapourAt(pThermo, cG);
                        rhoL = cv.pr.rhoL;
                        cL = cv.pr.cL;
                    }
                    const WoodMixtureState ws = woodMixtureState(al, rhoL, rhoG, cL, cG);
                    betaK[u] = ws.rhoMix * ws.beta;
                }
            };
            refreshBetaK();
            if (cv.enabled)
            {
                scalar bMin = betaK[0], bMax = betaK[0];
                for (const scalar b : betaK) { bMin = std::min(bMin, b); bMax = std::max(bMax, b); }
                log::info("vof compressible: rhoL ", num(cv.rhoL),
                          " rhoG ", num(cv.rhoG), " cL ", num(cv.cL),
                          " cG ", num(cv.cG), " eos ",
                          cv.prArm ? "pengRobinson" : "wood");
                log::info("vof compressible: betaK [", num(bMin), ", ", num(bMax), "]");
            }
            Field<Vector> upCell;
            Field<Vector> dpmAccel(static_cast<std::size_t>(nCmom), Vector::zero());
            if (dpmSrc.enabled)
            {
                upCell.resize(static_cast<std::size_t>(nCmom));
                for (label c = 0; c < nCmom; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    upCell[u] = U.internalField()[u] + dpmSrc.slip;
                }
                log::info("vof dpm: particlesPerCell ", num(dpmSrc.particlesPerCell),
                          " rhoP ", num(dpmSrc.rhoP), " radius ", num(dpmSrc.radius));
            }

            PisoControls ctl;
            ctl.dt = dt;
            ctl.correctors = st.correctors;
            ctl.continuityTol = st.continuityTol;
            ctl.linearTol = vc.tol;
            ctl.linearMaxIter = vc.maxIter;
            ctl.cellForce = &force;
            if (cv.enabled) ctl.compressibility = &betaK;

            PisoStepResult last;
            SolverReport transport;
            // 5.412 (T12): the transport's own three-level history. The caller
            // keeps it because only the caller knows whether the previous level
            // is the previous TIME level (a PLIC re-solve is not).
            Field<scalar> alphaOldOld;
            scalar dtAlpha = 0.0;
            long alphaBdf2 = 0, alphaSteps = 0;
            if (cpRestart)
            {
                dtAlpha = cpData.numberOr("dtAlpha", 0.0);
                alphaBdf2 = cpData.integerOr("alphaBdf2", 0);
                alphaSteps = cpData.integerOr("alphaSteps", 0);
                if (schemes.ddtFor("alpha") == "backward" && st.advect
                    && cpStepBase > 0)
                {
                    if (cpData.hasArray("alphaOldOld"))
                    {
                        const std::vector<double> ao =
                            cpData.scalarArray("alphaOldOld");
                        if (ao.size() != nCCp)
                            cfFatal("vof checkpoint: array 'alphaOldOld' size"
                                    " mismatch");
                        alphaOldOld = Field<scalar>(ao.begin(), ao.end());
                    }
                    else
                        cfFatal("vof checkpoint: backward alpha scheme needs the"
                                " alphaOldOld history, which the file does not"
                                " carry");
                }
            }
            const auto writeVofCheckpoint = [&](int stepNo, scalar stepTime)
            {
                if (cpPrefix.empty()) return;
                if (dpmSrc.enabled)
                    cfFatal("vof checkpoint: vofDpm source state has no"
                            " checkpoint fields; drop checkpoint or vofDpm");
                Checkpoint cp;
                cp.setMeta("dimension", "3");
                cp.setInteger("nCells", mesh.nCells());
                cp.setInteger("nFaces", mesh.nFaces());
                cp.setInteger("step", stepNo);
                cp.setNumber("time", stepTime);
                cp.setMeta("ddt", schemes.ddt);
                cp.setNumber("mass0", mass0);
                cp.setMeta("turbulence", cpTurbName);
                cp.addScalar("alpha", alpha.internalField());
                cp.addVector("U", U.internalField());
                cp.addScalar("p", p.internalField());
                cp.addScalar("phi", phi.values());
                if (turb)
                {
                    cp.addScalar("k", turb->kField().internalField());
                    cp.addScalar("dissipation",
                                 turb->dissipationField().internalField());
                    cp.addScalar("nut", turb->nutField());
                }
                if (!alphaOldOld.empty())
                    cp.addScalar("alphaOldOld", alphaOldOld);
                cp.setNumber("dtAlpha", dtAlpha);
                cp.setInteger("alphaBdf2", alphaBdf2);
                cp.setInteger("alphaSteps", alphaSteps);
                if (pc.enabled)
                {
                    cp.addScalar("pcRate", pcRate);
                    cp.addVector("pcGradAlpha", pcGradAlpha);
                    cp.setNumber("pcTransferred", pcTransferred);
                    cp.setNumber("pcExpansion", pcExpansion);
                    cp.setInteger("pcLimitedTotal", pcLimitedTotal);
                }
                std::ostringstream name;
                name << cpPrefix << '_' << std::setw(6) << std::setfill('0')
                     << stepNo << ".chk";
                cp.write(name.str());
                log::info("vof: checkpoint wrote ", name.str(), " step ", stepNo,
                          " t ", num(stepTime));
            };
            const scalar kPi = 3.14159265358979323846;
            for (int step = cpStepBase + 1; step <= nSteps; ++step)
            {
                Field<Vector> forceStep = force;
                if (dpmSrc.enabled)
                {
                    const scalar areaP = kPi * dpmSrc.radius * dpmSrc.radius;
                    const scalar mp = 4.0 / 3.0 * kPi * dpmSrc.radius * dpmSrc.radius
                                      * dpmSrc.radius * dpmSrc.rhoP;
                    const auto& volC = mesh.cellVolumes();
                    scalar dragMax = 0, slipMax = 0;
                    for (label c = 0; c < nCmom; ++c)
                    {
                        const std::size_t u = static_cast<std::size_t>(c);
                        const Vector slip = U.internalField()[u] - upCell[u];
                        const scalar aslip = mag(slip);
                        slipMax = std::max(slipMax, aslip);
                        scalar K = 0.0;
                        if (aslip > 1e-12)
                        {
                            const scalar Re = 2.0 * dpmSrc.radius * aslip / st.nu;
                            const scalar Cd = Re <= 1000.0
                                ? 24.0 / Re * (1.0 + 0.15 * std::pow(Re, 0.687)) : 0.44;
                            K = 0.5 * Cd * st.rho * areaP * aslip;
                        }
                        const scalar nPart = dpmSrc.particlesPerCell;
                        const scalar alphaGas = 1.0 - std::min(std::max(alpha.internalField()[u], 0.0), 1.0);
                        if (alphaGas > 1e-6 && volC[u] > 0)
                        {
                            // gas acceleration from the drag of all droplets in the cell
                            dpmAccel[u] = -(nPart * K / (st.rho * alphaGas * volC[u])) * slip;
                            dragMax = std::max(dragMax, mag(dpmAccel[u]));
                        }
                        else
                        {
                            dpmAccel[u] = Vector::zero();
                        }
                        // semi-implicit particle velocity update over this step
                        const scalar fac = std::min(dt * K / mp, 1.0);
                        upCell[u] = (upCell[u] + fac * U.internalField()[u]) / (1.0 + fac);
                        forceStep[u] = force[u] + dpmAccel[u];
                    }
                    ctl.cellForce = &forceStep;
                    if (step == nSteps)
                        log::info("vof dpm: slipMax ", num(slipMax), " dragAccelMax ", num(dragMax));
                }
                else
                {
                    ctl.cellForce = &force;
                }
                last = solveTransientIncompressiblePiso(mesh, U, p, phi, st.nu,
                                                        schemes, ctl,
                                                        turb.get());
                if (st.advect)
                {
                    const Field<scalar> alphaLevel = alpha.internalField();
                    const bool alphaHist = !alphaOldOld.empty() && dtAlpha > 0.0
                        && schemes.ddtFor("alpha") == "backward";
                    transport = vof::advectAlpha(alpha, phi.values(), dt, schemes,
                                                 vc,
                                                 alphaHist ? &alphaOldOld : nullptr,
                                                 alphaHist ? dtAlpha : 0.0);
                    if (alphaHist) ++alphaBdf2;
                    ++alphaSteps;
                    alphaOldOld = alphaLevel;
                    dtAlpha = dt;
                    refreshBetaK();
                }
                if (pc.enabled) advancePhaseChange(static_cast<scalar>(step) * dt);
                if (cpOn && cpEvery > 0 && step % cpEvery == 0)
                    writeVofCheckpoint(step, static_cast<scalar>(step) * dt);
                if (st.advect || pc.enabled)
                {
                    // the next step is driven by the interface as it now is
                    normal = vof::interfaceNormal(alpha, schemes.grad, threshold);
                    if (ca.enabled) normal = vof::applyContactAngle(mesh, normal, ca.walls);
                    kappa = vof::interfaceCurvature(mesh, normal);
                    if (st.plicKappa)
                    {
                        rebuildPlic();
                        kappa = kappaPlicNow;
                    }
                    force = st.perCellSigma
                        ? vof::surfaceTensionForce(sigmaOverRhoCell, alpha, kappa,
                                                   schemes.grad)
                        : vof::surfaceTensionForce(st.sigma / st.rho, alpha, kappa,
                                                   schemes.grad);
                }
                if (step % reportEvery != 0 && step != nSteps) continue;
                const scalar mass = vof::phaseVolume(mesh, alpha.internalField());
                const Vector c = vof::phaseCentroid(mesh, alpha.internalField());
                scalar pIn = 0, pOut = 0;
                phasePressures(p, alpha.internalField(), pIn, pOut);
                scalar uMax = 0;
                for (const Vector& u : U.internalField()) uMax = std::max(uMax, mag(u));
                refreshPlic("t " + num(static_cast<scalar>(step) * dt));
                log::info("vof t ", num(static_cast<scalar>(step) * dt),
                          " mass ", num(mass), " massErr ", num(mass / mass0 - 1.0),
                          " min ", num(alpha.min()), " max ", num(alpha.max()),
                          " cx ", num(c.x), " cy ", num(c.y),
                          " dp ", num(pIn - pOut), " pIn ", num(pIn), " pOut ", num(pOut),
                          " umax ", num(uMax), " aspect ", num(phaseAspect(mesh, alpha.internalField())),
                          " corr ", last.correctorsUsed,
                          " cont ", num(last.continuityError),
                          " dpMax ", num(last.pressureCorrectionMax),
                          " solver ", transport.iterations, " residual ", num(transport.finalResidual));
                log::info("vof alpha history: three-level steps ", alphaBdf2,
                          " of ", alphaSteps, " (a transport counts three-level"
                          " steps only when it really runs backward)");
                // 5.721: a uniform alpha field has no second phase, so the
                // cross-phase pressure read pIn - pOut is undefined there
                // (phasePressures reports NaN for the empty side). That is a
                // legal single-phase configuration, not divergence: gate the
                // dp check on an interface actually existing, and cover the
                // lost pressure-divergence signal for the single-phase case
                // with the continuity error instead (phi goes non-finite
                // together with p inside PISO).
                const bool hasInterface = alpha.max() - alpha.min() > 0.01;
                if (!std::isfinite(uMax) || !std::isfinite(alpha.min()) ||
                    !std::isfinite(alpha.max()) ||
                    (hasInterface && !std::isfinite(pIn - pOut)) ||
                    !std::isfinite(last.continuityError))
                {
                    log::error("vof: non-finite field at step ", step);
                    ok = false;
                    break;
                }
            }
            if (ok && nSteps > 0 && st.advect && !transport.converged)
            {
                log::error("vof: the transport did not converge");
                ok = false;
            }
            if (ok && !vtk.empty())
            {
                VtkWriter w(mesh);
                Field<Vector> gradAlpha;
                w.addCellScalar("alpha", alpha.internalField());
                w.addCellVector("nHat", normal);
                w.addCellScalar("kappa", kappa);
                w.addCellVector("U", U.internalField());
                w.addCellScalar("p", p.internalField());
                w.addCellVector("csf", force);
                if (st.perCellSigma)
                {
                    // Extra fields exist only for a sigmaFromP case, so a case
                    // that declares nothing new keeps a bit-identical .vtu.
                    gradAlpha = fvc::grad(alpha, schemes.grad);
                    w.addCellScalar("sigma", sigmaCell);
                    w.addCellScalar("sigmaOverRho", sigmaOverRhoCell);
                    w.addCellScalar("pThermo", pThermo);
                    w.addCellVector("gradAlpha", gradAlpha);
                }
                if (plic.enabled)
                {
                    w.addCellVector("nHatPlic", plicNow.normal);
                    w.addCellScalar("offsetPlic", plicNow.offset);
                    w.addCellScalar("areaPlic", plicNow.area);
                    w.addCellVector("centrePlic", plicNow.areaCentroid);
                    w.addCellScalar("kappaPlic", kappaPlicNow);
                }
                if (pc.enabled)
                {
                    w.addCellScalar("mDot", pcRate);
                    if (!pc.boiling())
                    {
                        w.addCellScalar("T", pcTemperature);
                        w.addCellVector("gradAlphaPhase", pcGradAlpha);
                    }
                }
                vof::ContactAngleState caState;
                if (ca.enabled)
                {
                    caState = vof::contactAngleState(mesh, normal, ca.walls);
                    w.addCellScalar("cosTheta", caState.cosTheta);
                }
                w.write(vtk);
            }
        }

        return ok ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("vof: ", e.what());
        return 1;
    }
}
