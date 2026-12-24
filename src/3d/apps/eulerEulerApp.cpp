// chflow-3d-euler-euler (5.232): the two-fluid Euler-Euler kernel on a
// declared case. Per phase a velocity field, one shared pressure, a gas
// volume fraction advected by its own phase flux, an interphase drag and a
// mixture-continuity PISO-like coupling -- all on ChuanFlow's own FVM
// operators (see cf/multiphase/EulerEuler.h). The app owns the case loader
// and the per-frame report; the module owns the physics.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Checkpoint.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/CgnsWriter.h"
#include "cf/fvm/EnSightWriter.h"
#include "cf/fvm/FluentWriter.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/VtkWriter.h"
#include "cf/multiphase/EulerEuler.h"

#include "MultiphaseProperties.h"
#include "PrPhaseArm.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

Vector vectorFromList(const std::vector<double>& v, const std::string& what)
{
    if (v.size() != 3)
        cfFatal("eulerEuler: " + what + " needs exactly three components, got "
                + std::to_string(v.size()));
    return Vector{v[0], v[1], v[2]};
}

/// 5.481 (PVTMP): a case-level `properties{}` block flashes the composition at
/// its own (T, p) and fills the four phase numbers the two-fluid kernel reads:
/// the gas phase is the flashed vapour (rhoV, muV), the liquid phase is
/// (rhoL, muL). Declaring both properties{} and fluid{} is refused: one fluid
/// source per case, for the same reason a typed twin beside properties{} in the
/// VOF app is refused.
eulerEuler::FluidProps loadFluid(const Dictionary& caseDict, MultiphaseState& mp)
{
    const bool hasProperties = caseDict.has("properties");
    const bool hasFluid = caseDict.has("fluid");
    if (hasProperties && hasFluid)
        cfFatal("eulerEuler: properties{} and fluid{} both declare the phase"
                " properties; keep one");
    if (hasProperties)
    {
        mp = loadMultiphaseProperties(caseDict, false);
        eulerEuler::FluidProps p;
        p.rhoG = mp.rhoV;
        p.rhoL = mp.rhoL;
        p.muG = mp.muV;
        p.muL = mp.muL;
        return p;
    }
    if (!hasFluid) cfFatal("eulerEuler: case has no fluid{} block");
    const Dictionary& fd = caseDict.getDict("fluid");
    eulerEuler::FluidProps p;
    if (fd.has("pr"))
    {
        if (fd.has("rhoG") || fd.has("rhoL"))
            cfFatal("eulerEuler: fluid{} declares pr{} and explicit phase "
                    "densities; keep one source");
        const compressible::PrPhaseArm arm =
            compressible::PrPhaseArm::fromDict(fd.getDict("pr"), "eulerEuler fluid");
        p.rhoG = arm.rhoG;
        p.rhoL = arm.rhoL;
        log::info("eulerEuler: pr phase arm T ", num(arm.T), " p ", num(arm.p),
                  " rhoG ", num(arm.rhoG), " rhoL ", num(arm.rhoL),
                  " cG ", num(arm.cG), " cL ", num(arm.cL));
    }
    else
    {
        p.rhoG = fd.getScalar("rhoG");
        p.rhoL = fd.getScalar("rhoL");
    }
    p.muG = fd.getScalar("muG");
    p.muL = fd.getScalar("muL");
    return p;
}

eulerEuler::DragModel loadDrag(const Dictionary& caseDict)
{
    if (!caseDict.has("drag")) cfFatal("eulerEuler: case has no drag{} block");
    const Dictionary& dd = caseDict.getDict("drag");
    eulerEuler::DragModel m;
    m.model = dd.getWord("model");
    m.beta = dd.getScalarOr("beta", 0.0);
    m.diameter = dd.getScalarOr("diameter", 0.0);
    return m;
}

/// 5.492: optional lift{} block; absent is the standing kernel (`none`).
eulerEuler::LiftModel loadLift(const Dictionary& caseDict)
{
    eulerEuler::LiftModel m;
    if (!caseDict.has("lift")) return m;
    const Dictionary& ld = caseDict.getDict("lift");
    m.model = ld.getWordOr("model", "none");
    m.diameter = ld.getScalarOr("diameter", 0.0);
    return m;
}

/// 5.492: optional virtualMass{ coefficient <Cvm>; } block; absent is zero.
/// A declared block must carry the coefficient (no silent zero).
scalar loadVirtualMass(const Dictionary& caseDict)
{
    if (!caseDict.has("virtualMass")) return 0.0;
    return caseDict.getDict("virtualMass").getScalar("coefficient");
}

/// 5.493: optional wallLubrication{ model antal; diameter; Cw1; Cw2; } block;
/// absent is the standing kernel (`none`). Cw1/Cw2 default to Antal's
/// calibrated -0.01 / 0.05.
eulerEuler::WallLubricationModel loadWallLubrication(const Dictionary& caseDict)
{
    eulerEuler::WallLubricationModel m;
    if (!caseDict.has("wallLubrication")) return m;
    const Dictionary& wd = caseDict.getDict("wallLubrication");
    m.model = wd.getWordOr("model", "none");
    m.diameter = wd.getScalarOr("diameter", 0.0);
    m.Cw1 = wd.getScalarOr("Cw1", m.Cw1);
    m.Cw2 = wd.getScalarOr("Cw2", m.Cw2);
    return m;
}

/// 5.574: optional turbulentDispersion{ model diffusion; turbulentViscosity;
/// schmidtNumber; coefficient; } block; absent is the standing kernel (none).
/// Every key is required when the model is active (no silent defaults).
eulerEuler::TurbulentDispersionModel loadTurbulentDispersion(
    const Dictionary& caseDict)
{
    eulerEuler::TurbulentDispersionModel m;
    if (!caseDict.has("turbulentDispersion")) return m;
    const Dictionary& td = caseDict.getDict("turbulentDispersion");
    for (const std::string& k : td.keys())
        if (k != "model" && k != "turbulentViscosity" && k != "schmidtNumber"
            && k != "coefficient" && k != "fromTurbulence")
            cfFatal("eulerEuler turbulentDispersion: unknown key '" + k + "'");
    m.model = td.getWordOr("model", "none");
    if (td.has("fromTurbulence"))
    {
        const std::string w = td.getWordOr("fromTurbulence", "false");
        if (w != "true" && w != "false")
            cfFatal("eulerEuler turbulentDispersion: fromTurbulence must be"
                    " true or false");
        m.fromTurbulence = (w == "true");
    }
    if (m.model == "none")
    {
        if (m.fromTurbulence)
            cfFatal("eulerEuler turbulentDispersion fromTurbulence needs model"
                    " diffusion");
        return m;
    }
    if (m.fromTurbulence)
    {
        if (td.has("turbulentViscosity"))
            cfFatal("eulerEuler turbulentDispersion: cannot give both"
                    " turbulentViscosity and fromTurbulence true");
        if (!td.has("schmidtNumber") || !td.has("coefficient"))
            cfFatal("eulerEuler turbulentDispersion: fromTurbulence needs"
                    " schmidtNumber and coefficient");
    }
    else
    {
        if (!td.has("turbulentViscosity") || !td.has("schmidtNumber")
            || !td.has("coefficient"))
            cfFatal("eulerEuler turbulentDispersion: needs turbulentViscosity,"
                    " schmidtNumber and coefficient");
        m.turbulentViscosity = td.getScalar("turbulentViscosity");
    }
    m.schmidtNumber = td.getScalar("schmidtNumber");
    m.coefficient = td.getScalar("coefficient");
    return m;
}

/// 5.577: optional turbulence{ model mixtureKEpsilon; Cmu; C1; C2; k0; eps0;
/// [bubbleInduced{ coefficient; diameter; }] } block; absent is the standing
/// two-fluid kernel.
eulerEuler::EeTurbulenceModel loadTurbulence(const Dictionary& caseDict)
{
    eulerEuler::EeTurbulenceModel m;
    if (!caseDict.has("turbulence")) return m;
    const Dictionary& td = caseDict.getDict("turbulence");
    for (const std::string& k : td.keys())
        if (k != "model" && k != "Cmu" && k != "C1" && k != "C2"
            && k != "k0" && k != "eps0" && k != "bubbleInduced"
            && k != "transport" && k != "sigmaK" && k != "sigmaEps"
            && k != "wallFunction" && k != "kappa" && k != "E"
            && k != "yPlusLam" && k != "roughnessHeight"
            && k != "roughnessConstant" && k != "wallShear")
            cfFatal("eulerEuler turbulence: unknown key '" + k + "'");
    if (!td.has("model"))
        cfFatal("eulerEuler turbulence: needs model");
    m.enabled = true;
    m.model = td.getWord("model");
    if (!td.has("k0") || !td.has("eps0"))
        cfFatal("eulerEuler turbulence: needs k0 and eps0");
    m.k0 = td.getScalar("k0");
    m.eps0 = td.getScalar("eps0");
    m.Cmu = td.getScalarOr("Cmu", 0.09);
    m.C1 = td.getScalarOr("C1", 1.44);
    m.C2 = td.getScalarOr("C2", 1.92);
    if (td.has("transport"))
    {
        const std::string w = td.getWordOr("transport", "false");
        if (w != "true" && w != "false")
            cfFatal("eulerEuler turbulence: transport must be true or false");
        m.transport = (w == "true");
    }
    if (!m.transport && (td.has("sigmaK") || td.has("sigmaEps")))
        cfFatal("eulerEuler turbulence: sigmaK/sigmaEps need transport true");
    m.sigmaK = td.getScalarOr("sigmaK", 1.0);
    m.sigmaEps = td.getScalarOr("sigmaEps", 1.3);
    if (td.has("wallFunction"))
    {
        const std::string w = td.getWordOr("wallFunction", "false");
        if (w != "true" && w != "false")
            cfFatal("eulerEuler turbulence: wallFunction must be true or"
                    " false");
        m.wallFunction = (w == "true");
    }
    if (!m.wallFunction
        && (td.has("kappa") || td.has("E") || td.has("yPlusLam")))
        cfFatal("eulerEuler turbulence: kappa/E/yPlusLam need wallFunction"
                " true");
    m.kappa = td.getScalarOr("kappa", 0.41);
    m.E = td.getScalarOr("E", 9.0);
    m.yPlusLam = td.getScalarOr("yPlusLam", 11.225);
    if (!m.wallFunction
        && (td.has("roughnessHeight") || td.has("roughnessConstant")))
        cfFatal("eulerEuler turbulence: roughnessHeight/roughnessConstant"
                " need wallFunction true");
    m.roughnessHeight = td.getScalarOr("roughnessHeight", 0.0);
    m.roughnessConstant = td.getScalarOr("roughnessConstant", 0.5);
    if (td.has("wallShear"))
    {
        const std::string w = td.getWordOr("wallShear", "false");
        if (w != "true" && w != "false")
            cfFatal("eulerEuler turbulence: wallShear must be true or false");
        m.wallShear = (w == "true");
    }
    if (m.wallShear && !m.wallFunction)
        cfFatal("eulerEuler turbulence: wallShear needs wallFunction true");
    if (td.has("bubbleInduced"))
    {
        const Dictionary& bd = td.getDict("bubbleInduced");
        for (const std::string& k : bd.keys())
            if (k != "coefficient" && k != "diameter")
                cfFatal("eulerEuler turbulence bubbleInduced: unknown key '"
                        + k + "'");
        if (!bd.has("coefficient") || !bd.has("diameter"))
            cfFatal("eulerEuler turbulence bubbleInduced: needs coefficient and"
                    " diameter");
        m.bubbleInduced = true;
        m.bubbleCoefficient = bd.getScalar("coefficient");
        m.bubbleDiameter = bd.getScalar("diameter");
    }
    return m;
}

/// 5.494: optional heatTransfer{ model ranzMarshall; diameter; cpG; cpL;
/// kG; kL; phaseChange none|thermal; Tsat; latentHeat; } block; absent is
/// the standing isothermal kernel (`none`).
eulerEuler::HeatTransferModel loadHeatTransfer(const Dictionary& caseDict)
{
    eulerEuler::HeatTransferModel m;
    if (!caseDict.has("heatTransfer")) return m;
    const Dictionary& hd = caseDict.getDict("heatTransfer");
    m.model = hd.getWordOr("model", "none");
    m.diameter = hd.getScalarOr("diameter", 0.0);
    m.cpG = hd.getScalarOr("cpG", 0.0);
    m.cpL = hd.getScalarOr("cpL", 0.0);
    m.kG = hd.getScalarOr("kG", 0.0);
    m.kL = hd.getScalarOr("kL", 0.0);
    m.phaseChange = hd.getWordOr("phaseChange", "none");
    m.Tsat = hd.getScalarOr("Tsat", 0.0);
    m.latentHeat = hd.getScalarOr("latentHeat", 0.0);
    return m;
}

/// 5.558: optional smooth initial phase-fraction profile
///   fields { alphaProfile { plane { point (x y z); normal (nx ny nz); }
///                           thickness <w>; [low <a0>;] [high <a1>;] } }
///   alpha(x) = low + (high - low) * 0.5 (1 + tanh(((x - P).n_hat) / w))
/// which overrides the uniform alphaG0 seed (alphaG0 stays required and is
/// the uniform fill the profile replaces cell by cell).
struct AlphaProfile
{
    bool on = false;
    Vector point = Vector::zero();
    Vector normal = Vector::zero();
    scalar thickness = 0;
    scalar low = 0;
    scalar high = 1;
};

/// 5.579: optional smooth positive scalar seeds for k and epsilon
///   fields { kProfile { plane { point; normal; } thickness; low; high; } }
/// with the same tanh plane shape as alphaProfile.
struct ScalarProfile
{
    bool on = false;
    Vector point = Vector::zero();
    Vector normal = Vector::zero();
    scalar thickness = 0;
    scalar low = 0;
    scalar high = 0;
};

ScalarProfile loadScalarProfile(const Dictionary& fd, const std::string& key)
{
    ScalarProfile p;
    if (!fd.has(key)) return p;
    const Dictionary& sd = fd.getDict(key);
    const std::string pre = "eulerEuler " + key;
    for (const std::string& k : sd.keys())
        if (k != "plane" && k != "thickness" && k != "low" && k != "high")
            cfFatal(pre + ": unknown key '" + k + "'");
    if (!sd.has("plane"))
        cfFatal(pre + ": missing required block 'plane'");
    const Dictionary& pd = sd.getDict("plane");
    for (const std::string& k : pd.keys())
        if (k != "point" && k != "normal")
            cfFatal(pre + " plane: unknown key '" + k + "'");
    if (!pd.has("point") || !pd.has("normal"))
        cfFatal(pre + " plane: needs point and normal");
    p.point = vectorFromList(pd.getScalarList("point"), key + " plane point");
    p.normal = vectorFromList(pd.getScalarList("normal"), key + " plane normal");
    for (int i = 0; i < 3; ++i)
        if (!std::isfinite(p.point[i]) || !std::isfinite(p.normal[i]))
            cfFatal(pre + " plane: point/normal must be finite");
    if (!(mag(p.normal) > 0.0))
        cfFatal(pre + " plane: normal must be non-zero");
    if (!sd.has("thickness") || !sd.has("low") || !sd.has("high"))
        cfFatal(pre + ": needs thickness, low and high");
    p.thickness = sd.getScalar("thickness");
    p.low = sd.getScalar("low");
    p.high = sd.getScalar("high");
    if (!(p.thickness > 0.0) || !std::isfinite(p.thickness))
        cfFatal(pre + " thickness must be finite and positive (m)");
    if (!(p.low > 0.0) || !(p.high > 0.0) || !std::isfinite(p.low)
        || !std::isfinite(p.high))
        cfFatal(pre + " low/high must be finite and positive");
    if (p.low == p.high)
        cfFatal(pre + " low and high must be distinct");
    p.on = true;
    return p;
}

AlphaProfile loadAlphaProfile(const Dictionary& fd)
{
    AlphaProfile p;
    if (!fd.has("alphaProfile")) return p;
    const Dictionary& ad = fd.getDict("alphaProfile");
    for (const std::string& k : ad.keys())
        if (k != "plane" && k != "thickness" && k != "low" && k != "high")
            cfFatal("eulerEuler alphaProfile: unknown key '" + k + "'");
    if (!ad.has("plane"))
        cfFatal("eulerEuler alphaProfile: missing required block 'plane'");
    const Dictionary& pd = ad.getDict("plane");
    for (const std::string& k : pd.keys())
        if (k != "point" && k != "normal")
            cfFatal("eulerEuler alphaProfile plane: unknown key '" + k + "'");
    if (!pd.has("point") || !pd.has("normal"))
        cfFatal("eulerEuler alphaProfile plane: needs point and normal");
    p.point = vectorFromList(pd.getScalarList("point"), "alphaProfile plane point");
    p.normal = vectorFromList(pd.getScalarList("normal"), "alphaProfile plane normal");
    for (int i = 0; i < 3; ++i)
        if (!std::isfinite(p.point[i]) || !std::isfinite(p.normal[i]))
            cfFatal("eulerEuler alphaProfile plane: point/normal must be finite");
    if (!(mag(p.normal) > 0.0))
        cfFatal("eulerEuler alphaProfile plane: normal must be non-zero");
    if (!ad.has("thickness"))
        cfFatal("eulerEuler alphaProfile: missing required key 'thickness'");
    p.thickness = ad.getScalar("thickness");
    p.low = ad.getScalarOr("low", 0.0);
    p.high = ad.getScalarOr("high", 1.0);
    if (!(p.thickness > 0.0) || !std::isfinite(p.thickness))
        cfFatal("eulerEuler alphaProfile thickness must be finite and positive (m)");
    if (!(p.low >= 0.0) || !(p.high <= 1.0) || !(p.low < p.high)
        || !std::isfinite(p.low) || !std::isfinite(p.high))
        cfFatal("eulerEuler alphaProfile low/high must satisfy 0 <= low < high <= 1");
    p.on = true;
    return p;
}

/// 5.558: optional interfaceSharpening{ cAlpha <v>; } block. Present but
/// cAlpha 0 is accepted (it is the zero-flux twin); unknown or missing keys
/// are refused loudly.
struct SharpState
{
    bool declared = false;
    eulerEuler::InterfaceCompression model;
};

SharpState loadInterfaceSharpening(const Dictionary& caseDict)
{
    SharpState s;
    if (!caseDict.has("interfaceSharpening")) return s;
    const Dictionary& sd = caseDict.getDict("interfaceSharpening");
    for (const std::string& k : sd.keys())
        if (k != "cAlpha")
            cfFatal("eulerEuler interfaceSharpening: unknown key '" + k + "'");
    if (!sd.has("cAlpha"))
        cfFatal("eulerEuler interfaceSharpening: missing required key 'cAlpha'");
    s.declared = true;
    s.model.cAlpha = sd.getScalar("cAlpha");
    return s;
}

/// 5.558: optional sizeGroups{ smallDiameter; largeDiameter; smallFraction;
/// [coalescence;] [breakup;] } block (two bubble-size groups). The transfer
/// coefficients default to 0 (pure area transport).
struct GroupState
{
    bool on = false;
    eulerEuler::SizeGroupModel model;
};

GroupState loadSizeGroups(const Dictionary& caseDict)
{
    GroupState g;
    if (!caseDict.has("sizeGroups")) return g;
    const Dictionary& sd = caseDict.getDict("sizeGroups");
    for (const std::string& k : sd.keys())
        if (k != "smallDiameter" && k != "largeDiameter" && k != "smallFraction"
            && k != "coalescence" && k != "breakup" && k != "pbm")
            cfFatal("eulerEuler sizeGroups: unknown key '" + k + "'");
    if (!sd.has("smallDiameter") || !sd.has("largeDiameter")
        || !sd.has("smallFraction"))
        cfFatal("eulerEuler sizeGroups: needs smallDiameter, largeDiameter and"
                " smallFraction");
    g.on = true;
    g.model.dSmall = sd.getScalar("smallDiameter");
    g.model.dLarge = sd.getScalar("largeDiameter");
    g.model.smallFraction = sd.getScalar("smallFraction");
    g.model.coalescence = sd.getScalarOr("coalescence", 0.0);
    g.model.breakup = sd.getScalarOr("breakup", 0.0);
    if (sd.has("pbm"))
    {
        const Dictionary& pd = sd.getDict("pbm");
        for (const std::string& k : pd.keys())
            if (k != "nucleationRate" && k != "diffusivity"
                && k != "coalescenceKernel" && k != "kernelCoefficient"
                && k != "dissipation")
                cfFatal("eulerEuler sizeGroups pbm: unknown key '" + k + "'");
        eulerEuler::SizeGroupPbm& sk = g.model.pbm;
        sk.enabled = true;
        sk.nucleationRate = pd.getScalarOr("nucleationRate", 0.0);
        sk.diffusivity = pd.getScalarOr("diffusivity", 0.0);
        sk.coalescenceKernel = pd.getWordOr("coalescenceKernel", "none");
        sk.kernelCoefficient = pd.getScalarOr("kernelCoefficient", 0.0);
        sk.dissipation = pd.getScalarOr("dissipation", 0.0);
        if (sk.coalescenceKernel != "none")
        {
            if (!pd.has("kernelCoefficient"))
                cfFatal("eulerEuler sizeGroups pbm: coalescenceKernel needs"
                        " kernelCoefficient");
            if (sk.coalescenceKernel == "turbulent" && !pd.has("dissipation"))
                cfFatal("eulerEuler sizeGroups pbm: turbulent kernel needs"
                        " dissipation");
        }
    }
    return g;
}

/// 5.492: optional linear initial velocity seed for the lift verification:
///   UGgrad / ULgrad { x (dU/dx dU/dy dU/dz); y (...); z (...); }
/// adds G . (x - x_min) to the uniform seed already in the field. Every row
/// must be three finite numbers; anything else is refused.
void addLinearGradient(const Dictionary& fd, const std::string& key,
                       volVectorField& U, const polyMesh& mesh)
{
    if (!fd.has(key)) return;
    const Dictionary& gd = fd.getDict(key);
    scalar row[3][3];
    const char* names[3] = {"x", "y", "z"};
    for (int i = 0; i < 3; ++i)
    {
        const auto vals = gd.getScalarList(names[i]);
        if (vals.size() != 3)
            cfFatal("eulerEuler: fields " + key + "." + names[i]
                    + " needs three components");
        for (int j = 0; j < 3; ++j)
        {
            row[i][j] = vals[static_cast<std::size_t>(j)];
            if (!std::isfinite(row[i][j]))
                cfFatal("eulerEuler: fields " + key + " must be finite");
        }
    }
    const Vector x0 = mesh.minX();
    for (std::size_t u = 0; u < U.internalField().size(); ++u)
    {
        const Vector d = mesh.cellCentres()[u] - x0;
        for (int i = 0; i < 3; ++i)
            U.internalField()[u][i] += row[i][0] * d.x + row[i][1] * d.y
                                     + row[i][2] * d.z;
    }
}

/// The bounds groups. Every mesh patch must be claimed by exactly one of
/// inlet / outlet / walls, loudly: a silently-defaulted boundary is how a
/// two-fluid case starts leaking one phase.
struct Bounds
{
    std::vector<std::string> inlet, outlet, walls;
    Vector uGInlet = Vector::zero();
    Vector uLInlet = Vector::zero();
    scalar alphaGInlet = 0;
    bool hasInletU = false;
    scalar pOutlet = 0;
    bool hasWallP = false;
    scalar pWall = 0;
    std::string pWallPatch; // the single wall patch that anchors p
};

Bounds loadBounds(const Dictionary& caseDict, const polyMesh& mesh)
{
    if (!caseDict.has("bounds")) cfFatal("eulerEuler: case has no bounds{} block");
    const Dictionary& bd = caseDict.getDict("bounds");
    Bounds b;
    const auto claim = [&](const Dictionary& g, std::vector<std::string>& into)
    {
        for (const std::string& name : g.getWordList("patches"))
        {
            if (mesh.patchIdByName(name) < 0)
                cfFatal("eulerEuler: bounds patch '" + name + "' is not in the mesh");
            into.push_back(name);
        }
    };
    if (bd.has("inlet"))
    {
        const Dictionary& g = bd.getDict("inlet");
        claim(g, b.inlet);
        if (g.has("UG")) { b.uGInlet = vectorFromList(g.getScalarList("UG"), "inlet UG"); b.hasInletU = true; }
        if (g.has("UL")) b.uLInlet = vectorFromList(g.getScalarList("UL"), "inlet UL");
        if (g.has("alphaG")) b.alphaGInlet = g.getScalar("alphaG");
    }
    if (bd.has("outlet"))
    {
        const Dictionary& g = bd.getDict("outlet");
        claim(g, b.outlet);
        b.pOutlet = g.getScalarOr("p", 0.0);
    }
    if (bd.has("walls"))
    {
        const Dictionary& g = bd.getDict("walls");
        claim(g, b.walls);
        if (g.has("p"))
        {
            b.hasWallP = true;
            b.pWall = g.getScalar("p");
            b.pWallPatch = g.getWordOr("pOn", "");
            if (b.pWallPatch.empty())
                cfFatal("eulerEuler: walls p needs pOn <patch> to anchor the"
                        " pressure on one wall only");
        }
    }
    for (const polyMesh::Patch& patch : mesh.patches())
    {
        const auto in = [&](const std::vector<std::string>& v)
        { return std::find(v.begin(), v.end(), patch.name) != v.end(); };
        if (!in(b.inlet) && !in(b.outlet) && !in(b.walls))
            cfFatal("eulerEuler: patch '" + patch.name
                    + "' is claimed by no bounds group");
    }
    return b;
}

void applyBounds(const Bounds& b, polyMesh& mesh, eulerEuler::Fields& f)
{
    for (const std::string& name : b.inlet)
    {
        const label patch = mesh.patchIdByName(name);
        f.UG.setPatchValue(patch, "fixedValue", b.uGInlet);
        f.UL.setPatchValue(patch, "fixedValue", b.uLInlet);
        f.alphaG.setPatchValue(patch, "fixedValue", b.alphaGInlet);
        f.p.setPatchValue(patch, "zeroGradient", 0.0);
    }
    for (const std::string& name : b.outlet)
    {
        const label patch = mesh.patchIdByName(name);
        f.UG.setPatchValue(patch, "zeroGradient", Vector::zero());
        f.UL.setPatchValue(patch, "zeroGradient", Vector::zero());
        f.alphaG.setPatchValue(patch, "zeroGradient", 0.0);
        f.p.setPatchValue(patch, "fixedValue", b.pOutlet);
    }
    for (const std::string& name : b.walls)
    {
        const label patch = mesh.patchIdByName(name);
        f.UG.setPatchValue(patch, "wall", Vector::zero());
        f.UL.setPatchValue(patch, "wall", Vector::zero());
        f.alphaG.setPatchValue(patch, "zeroGradient", 0.0);
        const bool anchor = b.hasWallP && name == b.pWallPatch;
        f.p.setPatchValue(patch, anchor ? "fixedValue" : "zeroGradient", b.pWall);
    }
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-euler-euler <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        log::info("mesh: ", mesh.nCells(), " cells, ", mesh.nFaces(), " faces");

        MultiphaseState mp;
        const eulerEuler::FluidProps fluid = loadFluid(caseDict, mp);
        if (mp.enabled) log::info(multiphasePropertiesReading(mp));
        const eulerEuler::DragModel drag = loadDrag(caseDict);
        const eulerEuler::LiftModel lift = loadLift(caseDict);
        const eulerEuler::WallLubricationModel wallLub = loadWallLubrication(caseDict);
        const eulerEuler::HeatTransferModel heat = loadHeatTransfer(caseDict);
        const eulerEuler::TurbulentDispersionModel turbDisp =
            loadTurbulentDispersion(caseDict);
        const eulerEuler::EeTurbulenceModel turb = loadTurbulence(caseDict);
        const scalar virtualMass = loadVirtualMass(caseDict);
        const SharpState sharp = loadInterfaceSharpening(caseDict);
        const GroupState groups = loadSizeGroups(caseDict);
        if (!caseDict.has("fields")) cfFatal("eulerEuler: case has no fields{} block");
        const Dictionary& fd = caseDict.getDict("fields");
        const scalar alphaG0 = fd.getScalar("alphaG0");
        const AlphaProfile alphaProfile = loadAlphaProfile(fd);
        const ScalarProfile kProfile = loadScalarProfile(fd, "kProfile");
        const ScalarProfile epsProfile = loadScalarProfile(fd, "epsProfile");
        if ((kProfile.on || epsProfile.on) && !turb.enabled)
            cfFatal("eulerEuler: fields kProfile/epsProfile needs an enabled"
                    " turbulence{} block");
        // 5.494: initial phase temperatures (K); required when heatTransfer
        // is active, ignored on the standing isothermal path.
        scalar tg0 = 0.0, tl0 = 0.0;
        const bool hasTemps = fd.has("TG0") && fd.has("TL0");
        if (hasTemps)
        {
            tg0 = fd.getScalar("TG0");
            tl0 = fd.getScalar("TL0");
            if (!std::isfinite(tg0) || !std::isfinite(tl0))
                cfFatal("eulerEuler: fields TG0/TL0 must be finite (K)");
        }
        if (heat.model != "none")
        {
            if (!hasTemps)
                cfFatal("eulerEuler: heatTransfer needs declared fields TG0 and"
                        " TL0 (K)");
            if (!(tg0 > 0.0) || !(tl0 > 0.0))
                cfFatal("eulerEuler: fields TG0/TL0 must be positive (K)");
        }
        Vector uG0 = Vector::zero(), uL0 = Vector::zero(), gravity = Vector::zero();
        if (fd.has("UG")) uG0 = vectorFromList(fd.getScalarList("UG"), "fields UG");
        if (fd.has("UL")) uL0 = vectorFromList(fd.getScalarList("UL"), "fields UL");
        if (fd.has("gravity")) gravity = vectorFromList(fd.getScalarList("gravity"), "fields gravity");
        if (!std::isfinite(gravity.x) || !std::isfinite(gravity.y) || !std::isfinite(gravity.z))
            cfFatal("eulerEuler: gravity must be finite");
        // declared constant pressure gradient (Pa/m): the only way an open
        // column holds its own mixture weight; zero unless declared
        Vector gradPImposed = Vector::zero();
        if (fd.has("dpdz"))
        {
            const scalar g = fd.getScalar("dpdz");
            if (!std::isfinite(g)) cfFatal("eulerEuler: fields dpdz must be finite");
            gradPImposed = Vector{0.0, 0.0, g};
        }

        if (!caseDict.has("run")) cfFatal("eulerEuler: case has no run{} block");
        const Dictionary& rd = caseDict.getDict("run");
        const int steps = static_cast<int>(rd.getScalar("steps"));
        const scalar dt = rd.getScalar("dt");
        const int reportEvery = std::max(1, static_cast<int>(rd.getScalarOr("reportEvery", 10.0)));

        eulerEuler::validateCase(fluid, drag, lift, wallLub, heat, virtualMass,
                                 alphaG0, steps, dt,
                                 sharp.declared ? &sharp.model : nullptr,
                                 groups.on ? &groups.model : nullptr,
                                 &turbDisp, &turb);

        Schemes schemes = loadSchemes(caseDict);
        if (turb.transport && schemes.ddt != "Euler")
            cfFatal("eulerEuler: turbulence transport supports schemes ddt"
                    " Euler only");
        // 5.443 (increment 1): the phase-fraction transport accepts the same
        // Euler | backward pair as every other transient field; the phase
        // momenta are alpha-weighted backward Euler by construction and are
        // untouched by the word. Anything else is refused loudly.
        if (schemes.ddt != "Euler" && schemes.ddt != "backward")
            cfFatal("eulerEuler: schemes ddt must be Euler or backward");

        eulerEuler::Fields f(mesh, alphaG0);
        if (turb.enabled)
        {
            f.k.internalField() = Field<scalar>(
                static_cast<std::size_t>(mesh.nCells()), turb.k0);
            f.epsilon.internalField() = Field<scalar>(
                static_cast<std::size_t>(mesh.nCells()), turb.eps0);
            auto applyScalarProfile = [&](const ScalarProfile& sp,
                                          volScalarField& field) {
                if (!sp.on) return;
                const Vector nhat = sp.normal * (1.0 / mag(sp.normal));
                for (label c = 0; c < mesh.nCells(); ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar d =
                        dot(mesh.cellCentres()[u] - sp.point, nhat);
                    const scalar t =
                        0.5 * (1.0 + std::tanh(d / sp.thickness));
                    field.internalField()[u] = sp.low + (sp.high - sp.low) * t;
                }
            };
            applyScalarProfile(kProfile, f.k);
            applyScalarProfile(epsProfile, f.epsilon);
        }
        f.UG.internalField() = Field<Vector>(static_cast<std::size_t>(mesh.nCells()), uG0);
        f.UL.internalField() = Field<Vector>(static_cast<std::size_t>(mesh.nCells()), uL0);
        addLinearGradient(fd, "UGgrad", f.UG, mesh);
        addLinearGradient(fd, "ULgrad", f.UL, mesh);
        // 5.558: a smooth plane profile overrides the uniform alphaG0 seed
        if (alphaProfile.on)
        {
            const Vector nhat =
                alphaProfile.normal * (1.0 / mag(alphaProfile.normal));
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar d =
                    dot(mesh.cellCentres()[u] - alphaProfile.point, nhat);
                const scalar t =
                    0.5 * (1.0 + std::tanh(d / alphaProfile.thickness));
                f.alphaG.internalField()[u] =
                    alphaProfile.low + (alphaProfile.high - alphaProfile.low) * t;
            }
        }
        // 5.558: split the local gas fraction into the two size groups
        if (groups.on)
        {
            constexpr scalar kPi = 3.14159265358979323846;
            const scalar vS = kPi / 6.0 * std::pow(groups.model.dSmall, 3);
            const scalar vL = kPi / 6.0 * std::pow(groups.model.dLarge, 3);
            const scalar fS = groups.model.smallFraction;
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar a = f.alphaG.internalField()[u];
                f.nSmall.internalField()[u] = fS * a / vS;
                f.nLarge.internalField()[u] = (1.0 - fS) * a / vL;
            }
        }
        if (heat.model != "none")
        {
            f.TG.internalField() =
                Field<scalar>(static_cast<std::size_t>(mesh.nCells()), tg0);
            f.TL.internalField() =
                Field<scalar>(static_cast<std::size_t>(mesh.nCells()), tl0);
        }
        const Bounds bounds = loadBounds(caseDict, mesh);
        applyBounds(bounds, mesh, f);

        eulerEuler::Controls ctl;
        ctl.dt = dt;
        if (caseDict.has("solver"))
        {
            const Dictionary& sd = caseDict.getDict("solver");
            ctl.linearTol = sd.getScalarOr("linearTol", ctl.linearTol);
            ctl.maxIter = static_cast<int>(sd.getScalarOr("maxIter", ctl.maxIter));
            ctl.correctors = std::max(1, static_cast<int>(sd.getScalarOr("correctors", 2.0)));
            ctl.nonOrth = std::max(0, static_cast<int>(sd.getScalarOr("nonOrth", 2.0)));
        }
        if (!(ctl.linearTol > 0)) cfFatal("eulerEuler: solver linearTol must be positive");
        // 5.493: the wall-lubrication closure measures its wall distance to
        // the declared bounds walls; a run asking for it with no wall patch
        // cannot define a wall distance and is refused.
        if (wallLub.model != "none")
        {
            if (bounds.walls.empty())
                cfFatal("eulerEuler: wallLubrication '" + wallLub.model
                        + "' needs at least one declared wall patch");
            for (const std::string& name : bounds.walls)
                ctl.wallPatches.push_back(mesh.patchIdByName(name));
        }
        if (turb.enabled && turb.wallFunction)
        {
            if (bounds.walls.empty())
                cfFatal("eulerEuler: turbulence wallFunction needs at least"
                        " one declared wall patch");
            for (const std::string& name : bounds.walls)
            {
                const label pid = mesh.patchIdByName(name);
                if (std::find(ctl.wallPatches.begin(), ctl.wallPatches.end(),
                              pid) == ctl.wallPatches.end())
                    ctl.wallPatches.push_back(pid);
            }
        }

        log::info("eulerEuler: rhoG ", num(fluid.rhoG), " rhoL ", num(fluid.rhoL),
                  " muG ", num(fluid.muG), " muL ", num(fluid.muL),
                  " drag ", drag.model,
                  drag.model == "constant" ? " beta " + num(drag.beta)
                                           : " diameter " + num(drag.diameter),
                  " alphaG0 ", num(alphaG0), " dt ", num(dt), " steps ", steps);
        if (turbDisp.model != "none")
            log::info("eulerEuler: turbulentDispersion ", turbDisp.model,
                      turbDisp.fromTurbulence ? " fromTurbulence true" : "",
                      " turbulentViscosity ", num(turbDisp.turbulentViscosity),
                      " schmidtNumber ", num(turbDisp.schmidtNumber),
                      " coefficient ", num(turbDisp.coefficient));
        if (turb.enabled)
            log::info("eulerEuler: turbulence ", turb.model,
                      " Cmu ", num(turb.Cmu), " C1 ", num(turb.C1),
                      " C2 ", num(turb.C2), " k0 ", num(turb.k0),
                      " eps0 ", num(turb.eps0),
                      " bubbleCoefficient ", num(turb.bubbleCoefficient),
                      " bubbleDiameter ", num(turb.bubbleDiameter));
        if (turb.enabled && turb.transport)
            log::info("eulerEuler: turbulence transport true sigmaK ",
                      num(turb.sigmaK), " sigmaEps ", num(turb.sigmaEps));
        if (turb.enabled && turb.wallFunction)
            log::info("eulerEuler: turbulence wallFunction true kappa ",
                      num(turb.kappa), " E ", num(turb.E),
                      " yPlusLam ", num(turb.yPlusLam));
        if (turb.enabled && turb.wallFunction && turb.roughnessHeight > 0.0)
            log::info("eulerEuler: turbulence wallRoughness height ",
                      num(turb.roughnessHeight), " constant ",
                      num(turb.roughnessConstant));
        if (turb.enabled && turb.wallFunction && turb.wallShear)
            log::info("eulerEuler: turbulence wallShear true");
        if (kProfile.on)
            log::info("eulerEuler: fields kProfile thickness ",
                      num(kProfile.thickness), " low ", num(kProfile.low),
                      " high ", num(kProfile.high));
        if (epsProfile.on)
            log::info("eulerEuler: fields epsProfile thickness ",
                      num(epsProfile.thickness), " low ", num(epsProfile.low),
                      " high ", num(epsProfile.high));
        if (lift.model != "none")
            log::info("eulerEuler: lift ", lift.model, " diameter ",
                      num(lift.diameter));
        if (virtualMass > 0.0)
            log::info("eulerEuler: virtualMass coefficient ", num(virtualMass));
        if (wallLub.model != "none")
            log::info("eulerEuler: wallLubrication ", wallLub.model, " diameter ",
                      num(wallLub.diameter), " Cw1 ", num(wallLub.Cw1),
                      " Cw2 ", num(wallLub.Cw2));
        if (heat.model != "none")
            log::info("eulerEuler: heatTransfer ", heat.model, " diameter ",
                      num(heat.diameter), " cpG ", num(heat.cpG), " cpL ",
                      num(heat.cpL), " kG ", num(heat.kG), " kL ",
                      num(heat.kL), " phaseChange ", heat.phaseChange);
        if (heat.phaseChange == "thermal")
            log::info("eulerEuler: thermal phaseChange Tsat ", num(heat.Tsat),
                      " latentHeat ", num(heat.latentHeat));
        if (sharp.declared)
            log::info("eulerEuler: interfaceSharpening cAlpha ",
                      num(sharp.model.cAlpha));
        if (groups.on)
            log::info("eulerEuler: sizeGroups dSmall ", num(groups.model.dSmall),
                      " dLarge ", num(groups.model.dLarge),
                      " smallFraction ", num(groups.model.smallFraction),
                      " coalescence ", num(groups.model.coalescence),
                      " breakup ", num(groups.model.breakup));
        if (groups.on && groups.model.pbm.enabled)
            log::info("eulerEuler: sizeGroups pbm nucleationRate ",
                      num(groups.model.pbm.nucleationRate),
                      " diffusivity ", num(groups.model.pbm.diffusivity),
                      " coalescenceKernel ", groups.model.pbm.coalescenceKernel,
                      " kernelCoefficient ",
                      num(groups.model.pbm.kernelCoefficient),
                      " dissipation ", num(groups.model.pbm.dissipation));
        if (alphaProfile.on)
            log::info("eulerEuler: alphaProfile plane point (",
                      num(alphaProfile.point.x), " ", num(alphaProfile.point.y),
                      " ", num(alphaProfile.point.z), ") normal (",
                      num(alphaProfile.normal.x), " ", num(alphaProfile.normal.y),
                      " ", num(alphaProfile.normal.z), ") thickness ",
                      num(alphaProfile.thickness), " low ", num(alphaProfile.low),
                      " high ", num(alphaProfile.high));

        const auto report = [&](scalar t, const eulerEuler::StepReport& r)
        {
            std::cout << "EE " << num(t)
                      << " alphaGmax " << num(r.alphaMax)
                      << " UGz " << num(r.UGz.z)
                      << " ULz " << num(r.ULz.z)
                      << " dpdz " << num(r.dpdz)
                      << " alphaGmin " << num(r.alphaMin)
                      << " massG " << num(r.massG)
                      << " massL " << num(r.massL)
                      << " cont " << num(r.continuityError)
                      // 5.443 (increment 1): the volume centroid of the gas
                      // fraction - the time-order witness the mass columns
                      // cannot be: the boundary flux fixes the inventory
                      // exactly for every dt, only the front PHASE carries
                      // the O(dt) vs O(dt^2) step error
                      << " alphaCent " << [&]() -> double
                      {
                          double cn = 0.0, cd = 0.0;
                          for (label c = 0; c < mesh.nCells(); ++c)
                          {
                              const std::size_t u = static_cast<std::size_t>(c);
                              const scalar w = f.alphaG.internalField()[u]
                                             * mesh.cellVolumes()[u];
                              cn += mesh.cellCentres()[u].z * w;
                              cd += w;
                          }
                          return cd > 1e-30 ? cn / cd : 0.0;
                      }();
            // 5.492/5.493: when lift or wall lubrication is active the probe's
            // transverse velocity components are published too (the shear-
            // lift and wall-lubrication arms move UGy/ULy or UGx/ULx); with
            // both none the line stays byte-identical.
            if (lift.model != "none" || wallLub.model != "none"
                || turbDisp.model != "none")
                std::cout << " UGx " << num(r.UGprobe.x)
                          << " UGy " << num(r.UGprobe.y)
                          << " ULx " << num(r.ULprobe.x)
                          << " ULy " << num(r.ULprobe.y);
            // 5.494: thermal probe temperatures (K) and, for thermal phase
            // change, the total mass source rate sum(m_dot V) (kg/s)
            if (heat.model != "none")
                std::cout << " TG " << num(r.TGprobe)
                          << " TL " << num(r.TLprobe);
            if (heat.phaseChange == "thermal")
                std::cout << " mdot " << num(r.massSource);
            // 5.558: interface sharpening / size-group diagnostics. Printed
            // only when the corresponding block is declared, so the standing
            // report line stays byte-identical without them.
            if (sharp.declared)
            {
                scalar sv = 0, sz = 0;
                const Field<scalar>& vol = mesh.cellVolumes();
                for (label c = 0; c < mesh.nCells(); ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar a = f.alphaG.internalField()[u];
                    const scalar w = a * (1.0 - a) * vol[u];
                    sv += w;
                    sz += w * mesh.cellCentres()[u].z;
                }
                std::cout << " sharpVol " << num(sv) << " sharpZ "
                          << num(sv > 0 ? sz / sv : 0.0);
            }
            if (groups.on)
            {
                constexpr scalar kPi = 3.14159265358979323846;
                const scalar dS = groups.model.dSmall;
                const scalar dL = groups.model.dLarge;
                const scalar vS = kPi / 6.0 * std::pow(dS, 3);
                const scalar vL = kPi / 6.0 * std::pow(dL, 3);
                const Field<scalar>& vol = mesh.cellVolumes();
                scalar nG1 = 0, nG2 = 0, aI1 = 0, aI2 = 0;
                for (label c = 0; c < mesh.nCells(); ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar n1 = f.nSmall.internalField()[u];
                    const scalar n2 = f.nLarge.internalField()[u];
                    nG1 += n1 * vol[u];
                    nG2 += n2 * vol[u];
                    aI1 += 6.0 * (n1 * vS) / dS * vol[u];
                    aI2 += 6.0 * (n2 * vL) / dL * vol[u];
                }
                std::cout << " NG1 " << num(nG1) << " NG2 " << num(nG2)
                          << " AI1 " << num(aI1) << " AI2 " << num(aI2);
                if (groups.model.pbm.enabled)
                    std::cout << " pbmNucRate " << num(r.pbmNucleationRate)
                              << " pbmNucMass " << num(r.pbmNucleatedMass)
                              << " pbmCoal " << num(r.pbmCoalescence)
                              << " pbmDiff " << num(r.pbmDiffusion)
                              << " pbmN1 " << num(r.pbmN1Probe)
                              << " pbmN2 " << num(r.pbmN2Probe);
            }
            if (turb.enabled)
                std::cout << " k " << num(r.kProbe)
                          << " eps " << num(r.epsProbe)
                          << " nut " << num(r.nutProbe)
                          << " turbProd " << num(r.turbProdProbe)
                          << " bubbleProd " << num(r.bubbleProdProbe);
            std::cout << std::endl;
        };

        bool ok = true;
        // 5.443 (increment 1): the transport's own three-level history, the
        // vofApp contract - only the caller knows the previous level is a
        // TIME level, and the quadratic count is published because a case
        // that asks for backward and never carries the history is a
        // first-order run wearing a second-order name.
        fvm::ScalarHistory alphaHist;
        long alphaBdf2 = 0;

        // 5.496 (RSTCHK): optional checkpoint/restart block:
        //   checkpoint { prefix "cp"; every 10; restartFrom "cp_000005.chk"; }
        // prefix writes <prefix>_<step:06>.chk at every `every`-th committed
        // step and at the final step; restartFrom restores a committed field
        // state (plus the backward-scheme history) and resumes at that step.
        std::string cpPrefix, cpRestart;
        long long cpEvery = 1;
        long long cpBase = 0;
        if (caseDict.has("checkpoint"))
        {
            const Dictionary& cpd = caseDict.getDict("checkpoint");
            for (const std::string& k : cpd.keys())
            {
                if (k != "prefix" && k != "every" && k != "restartFrom")
                    cfFatal("eulerEuler checkpoint: unknown key '" + k + "'");
            }
            cpPrefix = cpd.getWordOr("prefix", "");
            cpRestart = cpd.getWordOr("restartFrom", "");
            if (cpd.has("every"))
            {
                const scalar ev = cpd.getScalar("every");
                if (!(ev >= 1.0) || ev != std::floor(ev))
                    cfFatal("eulerEuler checkpoint: every must be a positive integer");
                cpEvery = static_cast<long long>(ev);
            }
            if (cpd.has("every") && cpPrefix.empty())
                cfFatal("eulerEuler checkpoint: every requires prefix");
            if (cpPrefix.empty() && cpRestart.empty())
                cfFatal("eulerEuler checkpoint: needs prefix or restartFrom");
        }
        if (!cpRestart.empty())
        {
            const Checkpoint cp = Checkpoint::read(cpRestart);
            if (cp.metaString("dimension") != "3")
                cfFatal("eulerEuler checkpoint: expected a 3D checkpoint, got '"
                        + cp.metaString("dimension") + "'");
            if (cp.integer("nCells") != mesh.nCells()
                || cp.integer("nFaces") != mesh.nFaces())
                cfFatal("eulerEuler checkpoint: mesh mismatch (file "
                        + std::to_string(cp.integer("nCells")) + " cells / "
                        + std::to_string(cp.integer("nFaces")) + " faces, case "
                        + std::to_string(mesh.nCells()) + " / "
                        + std::to_string(mesh.nFaces()) + ")");
            if (cp.metaString("ddt") != schemes.ddt)
                cfFatal("eulerEuler checkpoint: ddt scheme mismatch (file '"
                        + cp.metaString("ddt") + "', case '" + schemes.ddt + "')");
            if (cp.metaString("heat") != heat.model
                || cp.metaString("phaseChange") != heat.phaseChange)
                cfFatal("eulerEuler checkpoint: thermal model mismatch (file '"
                        + cp.metaString("heat") + "'/" + cp.metaString("phaseChange")
                        + "', case '" + heat.model + "'/" + heat.phaseChange + ")");
            // 5.558: a checkpoint carries the two size-group fields iff the
            // case does; an old file without the meta entry reads as 'off'.
            const std::string cpGroups = cp.metaStringOr("sizeGroups", "off");
            if (groups.on != (cpGroups == "on"))
                cfFatal("eulerEuler checkpoint: sizeGroups mismatch (file '"
                        + cpGroups + "', case '" + (groups.on ? "on" : "off")
                        + "')");
            const std::string cpTurb = cp.metaStringOr("turbulence", "off");
            if (turb.enabled != (cpTurb == "on"))
                cfFatal("eulerEuler checkpoint: turbulence mismatch (file '"
                        + cpTurb + "', case '" + (turb.enabled ? "on" : "off")
                        + "')");
            const std::string cpTurbTrans =
                cp.metaStringOr("turbulenceTransport", "off");
            if (turb.transport != (cpTurbTrans == "on"))
                cfFatal("eulerEuler checkpoint: turbulenceTransport mismatch"
                        " (file '" + cpTurbTrans + "', case '"
                        + (turb.transport ? "on" : "off") + "')");
            const std::string cpTurbWall =
                cp.metaStringOr("turbulenceWallFunction", "off");
            if (turb.wallFunction != (cpTurbWall == "on"))
                cfFatal("eulerEuler checkpoint: turbulenceWallFunction"
                        " mismatch (file '" + cpTurbWall + "', case '"
                        + (turb.wallFunction ? "on" : "off") + "')");
            const std::string cpRough = cp.metaStringOr(
                "turbulenceWallRoughness", "off");
            const std::string caseRough =
                (turb.wallFunction && turb.roughnessHeight > 0.0)
                    ? ("h=" + num(turb.roughnessHeight) + ",C="
                       + num(turb.roughnessConstant))
                    : "off";
            if (caseRough != cpRough)
                cfFatal("eulerEuler checkpoint: turbulenceWallRoughness"
                        " mismatch (file '" + cpRough + "', case '"
                        + caseRough + "')");
            const std::string cpShear = cp.metaStringOr(
                "turbulenceWallShear", "off");
            if ((turb.wallShear ? "on" : "off") != cpShear)
                cfFatal("eulerEuler checkpoint: turbulenceWallShear mismatch"
                        " (file '" + cpShear + "', case '"
                        + (turb.wallShear ? "on" : "off") + "')");
            const std::size_t nC = static_cast<std::size_t>(mesh.nCells());
            const auto scalarFromCp = [&](const char* name) {
                std::vector<double> v = cp.scalarArray(name);
                if (v.size() != nC)
                    cfFatal(std::string("eulerEuler checkpoint: array '") + name
                            + "' has " + std::to_string(v.size())
                            + " entries, expected " + std::to_string(nC));
                return Field<scalar>(v.begin(), v.end());
            };
            const auto vectorFromCp = [&](const char* name) {
                std::vector<Vector> v = cp.vectorArray(name);
                if (v.size() != nC)
                    cfFatal(std::string("eulerEuler checkpoint: array '") + name
                            + "' has " + std::to_string(v.size())
                            + " entries, expected " + std::to_string(nC));
                return Field<Vector>(v.begin(), v.end());
            };
            f.alphaG.internalField() = scalarFromCp("alphaG");
            f.UG.internalField() = vectorFromCp("UG");
            f.UL.internalField() = vectorFromCp("UL");
            f.p.internalField() = scalarFromCp("p");
            if (heat.model != "none")
            {
                f.TG.internalField() = scalarFromCp("TG");
                f.TL.internalField() = scalarFromCp("TL");
            }
            if (groups.on)
            {
                f.nSmall.internalField() = scalarFromCp("nSmall");
                f.nLarge.internalField() = scalarFromCp("nLarge");
            }
            if (turb.enabled)
            {
                f.k.internalField() = scalarFromCp("k");
                f.epsilon.internalField() = scalarFromCp("epsilon");
            }
            if (schemes.ddt == "backward")
            {
                if (!cp.hasArray("alphaPrevOld"))
                    cfFatal("eulerEuler checkpoint: backward scheme needs the"
                            " alphaPrevOld history, which the file does not carry");
                alphaHist.prevOld = scalarFromCp("alphaPrevOld");
                alphaHist.prevDt = cp.number("alphaPrevDt");
                alphaHist.have = true;
            }
            cpBase = cp.integer("step");
            if (cpBase < 0 || cpBase > steps)
                cfFatal("eulerEuler checkpoint: step "
                        + std::to_string(cpBase) + " is outside the declared run"
                        " of " + std::to_string(steps) + " steps");
            log::info("eulerEuler: restarted from ", cpRestart, " at step ",
                      cpBase, " t ", num(static_cast<scalar>(cpBase) * dt));
        }
        const auto writeCheckpoint = [&](long long stepNo)
        {
            if (cpPrefix.empty()) return;
            Checkpoint cp;
            cp.setMeta("dimension", "3");
            cp.setInteger("nCells", mesh.nCells());
            cp.setInteger("nFaces", mesh.nFaces());
            cp.setInteger("step", stepNo);
            cp.setNumber("time", static_cast<scalar>(stepNo) * dt);
            cp.setMeta("ddt", schemes.ddt);
            cp.setMeta("heat", heat.model);
            cp.setMeta("phaseChange", heat.phaseChange);
            cp.setMeta("sizeGroups", groups.on ? "on" : "off");
            cp.setMeta("turbulence", turb.enabled ? "on" : "off");
            cp.setMeta("turbulenceTransport", turb.transport ? "on" : "off");
            cp.setMeta("turbulenceWallFunction",
                       turb.wallFunction ? "on" : "off");
            cp.setMeta("turbulenceWallRoughness",
                       (turb.wallFunction && turb.roughnessHeight > 0.0)
                           ? ("h=" + num(turb.roughnessHeight) + ",C="
                              + num(turb.roughnessConstant))
                           : "off");
            cp.setMeta("turbulenceWallShear",
                       turb.wallShear ? "on" : "off");
            cp.addScalar("alphaG", f.alphaG.internalField());
            cp.addVector("UG", f.UG.internalField());
            cp.addVector("UL", f.UL.internalField());
            cp.addScalar("p", f.p.internalField());
            if (heat.model != "none")
            {
                cp.addScalar("TG", f.TG.internalField());
                cp.addScalar("TL", f.TL.internalField());
            }
            if (groups.on)
            {
                cp.addScalar("nSmall", f.nSmall.internalField());
                cp.addScalar("nLarge", f.nLarge.internalField());
            }
            if (turb.enabled)
            {
                cp.addScalar("k", f.k.internalField());
                cp.addScalar("epsilon", f.epsilon.internalField());
            }
            if (schemes.ddt == "backward")
            {
                if (!alphaHist.have)
                    cfFatal("eulerEuler checkpoint: backward run has no alpha"
                            " history to save");
                cp.addScalar("alphaPrevOld", alphaHist.prevOld);
                cp.setNumber("alphaPrevDt", alphaHist.prevDt);
            }
            std::ostringstream name;
            name << cpPrefix << '_' << std::setw(6) << std::setfill('0') << stepNo
                 << ".chk";
            cp.write(name.str());
            log::info("eulerEuler: checkpoint wrote ", name.str(), " step ",
                      stepNo, " t ", num(static_cast<scalar>(stepNo) * dt));
        };

        // the initial state is a frame too: the per-step replay needs it
        // (a restarted run starts from the checkpoint frame and skips it)
        if (cpBase == 0)
        {
            eulerEuler::StepReport r0;
            r0.alphaMin = f.alphaG.min();
            r0.alphaMax = f.alphaG.max();
            r0.massG = eulerEuler::phaseMass(mesh, f.alphaG.internalField(), fluid.rhoG);
            Field<scalar> aL(static_cast<std::size_t>(mesh.nCells()));
            for (std::size_t u = 0; u < aL.size(); ++u) aL[u] = 1.0 - f.alphaG.internalField()[u];
            r0.massL = eulerEuler::phaseMass(mesh, aL, fluid.rhoL);
            const Vector centre = 0.5 * (mesh.minX() + mesh.maxX());
            label probe = 0;
            scalar best = std::numeric_limits<double>::max();
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar d = mag2(mesh.cellCentres()[u] - centre);
                if (d < best) { best = d; probe = c; }
            }
            r0.UGz = f.UG.internalField()[static_cast<std::size_t>(probe)];
            r0.ULz = f.UL.internalField()[static_cast<std::size_t>(probe)];
            r0.UGprobe = r0.UGz;
            r0.ULprobe = r0.ULz;
            if (heat.model != "none")
            {
                r0.TGprobe = f.TG.internalField()[static_cast<std::size_t>(probe)];
                r0.TLprobe = f.TL.internalField()[static_cast<std::size_t>(probe)];
            }
            if (turb.enabled)
            {
                r0.kProbe = f.k.internalField()[static_cast<std::size_t>(probe)];
                r0.epsProbe = f.epsilon.internalField()[static_cast<std::size_t>(probe)];
                r0.nutProbe = turb.Cmu * r0.kProbe * r0.kProbe / r0.epsProbe;
            }
            r0.dpdz = gradPImposed.z;
            report(0.0, r0);
        }

        for (int step = static_cast<int>(cpBase) + 1; step <= steps; ++step)
        {
            const Field<scalar> alphaLevel = f.alphaG.internalField();
            const fvm::TimeHistory<scalar> th = alphaHist.hist();
            const bool quad = th.live() && schemes.ddtFor("alpha") == "backward";
            const eulerEuler::StepReport r = eulerEuler::advanceStep(
                mesh, f, fluid, drag, lift, wallLub, heat, virtualMass, gravity,
                gradPImposed, schemes, ctl, quad ? th.older : nullptr,
                quad ? th.dtPrev : 0.0,
                sharp.declared ? &sharp.model : nullptr,
                groups.on ? &groups.model : nullptr,
                &turbDisp, &turb);
            if (quad) ++alphaBdf2;
            alphaHist.roll(alphaLevel, dt, quad);
            if (step % reportEvery == 0 || step == steps)
                report(static_cast<scalar>(step) * dt, r);
            if (!cpPrefix.empty() && (step % cpEvery == 0 || step == steps))
                writeCheckpoint(step);
            if (!std::isfinite(r.alphaMin) || !std::isfinite(r.alphaMax)
                || !std::isfinite(r.massG) || !std::isfinite(r.massL)
                || !std::isfinite(r.UGz.z) || !std::isfinite(r.ULz.z)
                || (turb.enabled
                    && (!std::isfinite(r.kProbe) || !std::isfinite(r.epsProbe)
                        || !std::isfinite(r.nutProbe)
                        || !std::isfinite(r.turbProdProbe)
                        || !std::isfinite(r.bubbleProdProbe)))
                || (heat.model != "none"
                    && (!std::isfinite(r.TGprobe) || !std::isfinite(r.TLprobe)
                        || !std::isfinite(r.massSource))))
            {
                log::error("eulerEuler: non-finite field at step ", step);
                ok = false;
                break;
            }
            if (r.alphaMin < -1e-9 || r.alphaMax > 1.0 + 1e-9)
            {
                log::error("eulerEuler: alphaG left [0,1] at step ", step);
                ok = false;
                break;
            }
            if (!r.converged)
            {
                log::warn("eulerEuler: a linear solve did not converge at step ", step);
            }
        }

        // the honest ladder witness, only on the declared-backward arm so the
        // standing Euler runs keep their exact byte-identical report
        if (schemes.ddt == "backward")
            log::info("eulerEuler: alpha BDF2 steps ", alphaBdf2,
                      " of ", steps);

        std::string vtk, cgns, ensight, fluent;
        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            vtk = od.getWordOr("vtk", "");
            cgns = od.getWordOr("cgns", "");
            ensight = od.getWordOr("ensight", "");
            fluent = od.getWordOr("fluent", "");
        }
        if (ok && (!vtk.empty() || !cgns.empty() || !ensight.empty() || !fluent.empty()))
        {
            Field<scalar> aL(static_cast<std::size_t>(mesh.nCells()));
            for (std::size_t u = 0; u < aL.size(); ++u) aL[u] = 1.0 - f.alphaG.internalField()[u];
            const Field<scalar> K = eulerEuler::dragCoefficient(
                f, fluid, drag, groups.on ? &groups.model : nullptr);
            const bool hasHeat = heat.model != "none";
            const auto addFields = [&](auto& w) {
                w.addCellScalar("alphaG", f.alphaG.internalField());
                w.addCellScalar("alphaL", aL);
                w.addCellVector("UG", f.UG.internalField());
                w.addCellVector("UL", f.UL.internalField());
                w.addCellScalar("p", f.p.internalField());
                w.addCellScalar("K", K);
                if (hasHeat)
                {
                    w.addCellScalar("TG", f.TG.internalField());
                    w.addCellScalar("TL", f.TL.internalField());
                }
                if (groups.on)
                {
                    w.addCellScalar("nSmall", f.nSmall.internalField());
                    w.addCellScalar("nLarge", f.nLarge.internalField());
                }
                if (turb.enabled)
                {
                    w.addCellScalar("k", f.k.internalField());
                    w.addCellScalar("epsilon", f.epsilon.internalField());
                }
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

        return ok ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("eulerEuler: ", e.what());
        return 1;
    }
}
