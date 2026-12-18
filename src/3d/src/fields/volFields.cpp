#include "cf/fvm/Fields.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{
namespace
{

/// unit face normal (outward of owner) and normal distance owner-centre->face
scalar normalDistance(const polyMesh& mesh, label face)
{
    const Vector& sf = mesh.faceSf()[static_cast<std::size_t>(face)];
    const scalar a = mag(sf);
    if (a <= 0) cfFatal("fields: zero-area face");
    const Vector n = sf / a;
    return dot(mesh.deltaCoeffVec()[static_cast<std::size_t>(face)], n);
}

/// 5.445: a patch declared cyclic must actually be paired on the mesh, or the
/// boundary would read a partner through an unpaired face and die at the first
/// assembly. Refusing at setPatchValue puts the error at the declaration.
void requireCyclicPatch(const polyMesh& mesh, label patchId, const char* what)
{
    const polyMesh::Patch& pp = mesh.patches()[static_cast<std::size_t>(patchId)];
    for (label f = pp.start; f < pp.start + pp.size; ++f)
    {
        if (mesh.cyclicPartner(f) < 0)
        {
            cfFatal(std::string(what) + ": patch '" + pp.name + "' is declared cyclic"
                    " but face " + std::to_string(f) + " has no mesh pairing; call"
                      " polyMesh::setPatchCyclicRotation before setting the boundary");
        }
    }
}

int dominantAxis(const Vector& n)
{
    const scalar ax = std::abs(n.x), ay = std::abs(n.y), az = std::abs(n.z);
    if (ax >= ay && ax >= az)
    {
        if (ax < 1.0 - 1e-6) cfFatal("fields: symmetry normal not axis aligned");
        return 0;
    }
    if (ay >= az)
    {
        if (ay < 1.0 - 1e-6) cfFatal("fields: symmetry normal not axis aligned");
        return 1;
    }
    if (az < 1.0 - 1e-6) cfFatal("fields: symmetry normal not axis aligned");
    return 2;
}

} // namespace

// ------------------------------------------------------------------
// volScalarField
// ------------------------------------------------------------------

volScalarField::volScalarField(const polyMesh& mesh, const std::string& name, scalar init)
    : mesh_(mesh), name_(name), internal_(static_cast<std::size_t>(mesh.nCells()), init),
      bc_(static_cast<std::size_t>(mesh.nPatches()))
{
}

label volScalarField::patchIdOfFace(label face) const
{
    return mesh_.facePatchMap()[static_cast<std::size_t>(face)];
}

void volScalarField::setPatchValue(label patchId, const std::string& bcType, scalar value)
{
    if (bcType == "cyclic") requireCyclicPatch(mesh_, patchId, "volScalarField::setPatchValue");
    auto& bc = bc_[static_cast<std::size_t>(patchId)];
    bc.type = bcType;
    bc.value = value;
}

void volScalarField::setPatchTotalPressure(label patchId, scalar p0, const volVectorField& U)
{
    if (&U.mesh() != &mesh_)
        cfFatal("volScalarField::setPatchTotalPressure: velocity is on another mesh");
    auto& bc = bc_[static_cast<std::size_t>(patchId)];
    bc.type = "totalPressure";
    bc.value = p0;
    bc.p0 = p0;
    bc.vel = &U;
}

void volScalarField::setFaceValue(label face, scalar value)
{
    const std::size_t u = static_cast<std::size_t>(face);
    if (static_cast<label>(u) < mesh_.nInternalFaces())
    {
        cfFatal("volScalarField::setFaceValue: internal face " + std::to_string(face));
    }
    if (u >= faceValueSet_.size())
    {
        faceValueOverride_.resize(static_cast<std::size_t>(mesh_.nFaces()), 0.0);
        faceValueSet_.resize(static_cast<std::size_t>(mesh_.nFaces()), 0);
    }
    faceValueOverride_[u] = value;
    faceValueSet_[u] = 1;
}

void volScalarField::clearFaceValues()
{
    faceValueOverride_.clear();
    faceValueSet_.clear();
}

void volScalarField::adoptFaceValuesFrom(const volScalarField& source)
{
    if (source.mesh_.nFaces() != mesh_.nFaces())
        cfFatal("volScalarField::adoptFaceValuesFrom: fields are on different meshes");
    for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (u >= source.faceValueSet_.size() || !source.faceValueSet_[u]) continue;
        if (u >= faceValueSet_.size())
        {
            faceValueOverride_.resize(static_cast<std::size_t>(mesh_.nFaces()), 0.0);
            faceValueSet_.resize(static_cast<std::size_t>(mesh_.nFaces()), 0);
        }
        faceValueOverride_[u] = source.faceValueOverride_[u];
        faceValueSet_[u] = 1;
    }
}

std::string volScalarField::patchBcType(label patchId) const
{
    return bc_[static_cast<std::size_t>(patchId)].type;
}

scalar volScalarField::patchValue(label patchId) const
{
    return bc_[static_cast<std::size_t>(patchId)].value;
}

scalar volScalarField::faceValue(label face) const
{
    const std::size_t u = static_cast<std::size_t>(face);
    const label o = mesh_.owner()[u];
    const scalar tp = internal_[static_cast<std::size_t>(o)];
    if (face < mesh_.nInternalFaces())
    {
        const std::size_t n = static_cast<std::size_t>(mesh_.neighbour()[u]);
        const Vector& d = mesh_.deltaCoeffVec()[u];
        const scalar d2 = dot(d, d);
        const scalar w = d2 > 0
            ? std::min(1.0, std::max(0.0, dot(mesh_.faceCentres()[u] -
                          mesh_.cellCentres()[static_cast<std::size_t>(o)], d) / d2))
            : 0.5;
        return w * tp + (1.0 - w) * internal_[n];
    }
    scalar c = 0, k = 0;
    linearise(face, c, k);
    return c * tp + k;
}

void volScalarField::linearise(label face, scalar& coeff, scalar& konst) const
{
    if (face < mesh_.nInternalFaces())
    {
        cfFatal("volScalarField::linearise called on internal face");
    }
    const label p = patchIdOfFace(face);
    const auto& bc = bc_[static_cast<std::size_t>(p)];
    const std::size_t u = static_cast<std::size_t>(face);
    const scalar value = (u < faceValueSet_.size() && faceValueSet_[u]) ? faceValueOverride_[u]
                                                                       : bc.value;
    if (bc.type == "fixedValue")
    {
        coeff = 0;
        konst = value;
    }
    else if (bc.type == "fixedGradient")
    {
        coeff = 1;
        konst = value * normalDistance(mesh_, face);
    }
    else if (bc.type == "zeroGradient" || bc.type == "symmetry" || bc.type == "slip"
             || bc.type == "outlet")
    {
        coeff = 1;
        konst = 0;
    }
    else if (bc.type == "totalPressure")
    {
        // the face carries the Bernoulli pressure of the cell's own speed:
        // p_f = p0 - |U|^2/2, read live so backflow stays finite
        if (!bc.vel)
            cfFatal("volScalarField: patch '" + name_ + "' is totalPressure but"
                    " was never given its velocity partner");
        coeff = 0;
        const label o = mesh_.owner()[u];
        const Vector& vel = bc.vel->internalField()[static_cast<std::size_t>(o)];
        konst = bc.p0 - 0.5 * dot(vel, vel);
    }
    else if (bc.type == "cyclic")
    {
        // the face interpolates across the cut like an internal face
        // interpolates across its owner-neighbour line: the partner owner's
        // value, read live so the outer iteration converges to the closed
        // domain
        const label part = mesh_.cyclicPartner(face);
        if (part < 0)
            cfFatal("volScalarField: cyclic patch of '" + name_ + "' lost its mesh pairing");
        const label po = mesh_.owner()[static_cast<std::size_t>(part)];
        const scalar w = mesh_.cyclicWeight(face);
        coeff = w;
        konst = (1.0 - w) * internal_[static_cast<std::size_t>(po)];
    }
    else
    {
        cfFatal("volScalarField: unknown patch bc type '" + bc.type + "'");
    }
}

scalar volScalarField::min() const
{
    return *std::min_element(internal_.begin(), internal_.end());
}

scalar volScalarField::max() const
{
    return *std::max_element(internal_.begin(), internal_.end());
}

// ------------------------------------------------------------------
// volVectorField
// ------------------------------------------------------------------

volVectorField::volVectorField(const polyMesh& mesh, const std::string& name, const Vector& init)
    : mesh_(mesh), name_(name),
      internal_(static_cast<std::size_t>(mesh.nCells()), init),
      bc_(static_cast<std::size_t>(mesh.nPatches()))
{
}

label volVectorField::patchIdOfFace(label face) const
{
    return mesh_.facePatchMap()[static_cast<std::size_t>(face)];
}

void volVectorField::setPatchValue(label patchId, const std::string& bcType, const Vector& value)
{
    if (bcType == "cyclic") requireCyclicPatch(mesh_, patchId, "volVectorField::setPatchValue");
    auto& bc = bc_[static_cast<std::size_t>(patchId)];
    bc.type = bcType;
    bc.value = value;
}

scalar volVectorField::patchArea(label patchId) const
{
    const auto& mp = mesh_.patches()[static_cast<std::size_t>(patchId)];
    scalar a = 0;
    for (label f = mp.start; f < mp.start + mp.size; ++f)
        a += mag(mesh_.faceSf()[static_cast<std::size_t>(f)]);
    return a;
}

void volVectorField::setPatchMassFlow(label patchId, scalar volumetricFlow)
{
    if (!(volumetricFlow > 0) || !std::isfinite(volumetricFlow))
        cfFatal("volVectorField::setPatchMassFlow: volumetricFlow must be finite"
                " and positive (the rate entering the domain)");
    const auto& mp = mesh_.patches()[static_cast<std::size_t>(patchId)];
    if (mp.type == "wall" || mp.type == "symmetry" || mp.type == "empty")
        cfFatal("volVectorField::setPatchMassFlow: patch '" + mp.name + "' is a "
                + mp.type + " face; a mass-flow inlet needs an open patch");
    if (mp.type == "cyclic")
        cfFatal("volVectorField::setPatchMassFlow: patch '" + mp.name + "' is"
                " cyclic; the cut carries the partner's flux, not a mass-flow"
                " inlet");
    const scalar area = patchArea(patchId);
    if (!(area > 0))
        cfFatal("volVectorField::setPatchMassFlow: patch '" + mp.name + "' has"
                " zero area");
    setPatchMassFlow(patchId, volumetricFlow, area);
}

void volVectorField::setPatchMassFlow(label patchId, scalar volumetricFlow,
                                      scalar patchFaceArea)
{
    if (patchFaceArea != patchArea(patchId))
        cfFatal("volVectorField::setPatchMassFlow: the supplied patch area does"
                " not match the mesh");
    auto& bc = bc_[static_cast<std::size_t>(patchId)];
    bc.type = "massFlowInlet";
    bc.value = Vector::zero();
    bc.volumetricFlow = volumetricFlow;
    bc.inletArea = patchFaceArea;
}

bool volVectorField::massFlowBc(label patchId, scalar& volumetricFlow,
                                scalar& patchFaceArea) const
{
    const auto& bc = bc_[static_cast<std::size_t>(patchId)];
    if (bc.type != "massFlowInlet") return false;
    volumetricFlow = bc.volumetricFlow;
    patchFaceArea = bc.inletArea;
    return true;
}

void volVectorField::setPatchTotalPressure(label patchId, scalar p0, const Vector& direction,
                                           const volScalarField& p)
{
    const scalar dm = mag(direction);
    if (dm == 0.0)
        cfFatal("volVectorField::setPatchTotalPressure: zero flow direction");
    if (&p.mesh() != &mesh_)
        cfFatal("volVectorField::setPatchTotalPressure: pressure is on another mesh");
    auto& bc = bc_[static_cast<std::size_t>(patchId)];
    bc.type = "totalPressure";
    bc.value = direction * (1.0 / dm);
    bc.p0 = p0;
    bc.dir = direction * (1.0 / dm);
    bc.press = &p;
}

bool volVectorField::totalPressureBc(label patchId, scalar& p0, Vector& dir,
                                     const volScalarField*& press) const
{
    const auto& bc = bc_[static_cast<std::size_t>(patchId)];
    if (bc.type != "totalPressure") return false;
    p0 = bc.p0;
    dir = bc.dir;
    press = bc.press;
    return true;
}

std::string volVectorField::patchBcType(label patchId) const
{
    return bc_[static_cast<std::size_t>(patchId)].type;
}

void volVectorField::setFaceValue(label face, const Vector& value)
{
    const std::size_t u = static_cast<std::size_t>(face);
    if (static_cast<label>(u) < mesh_.nInternalFaces())
    {
        cfFatal("volVectorField::setFaceValue: internal face " + std::to_string(face));
    }
    if (u >= faceValueSet_.size())
    {
        faceValueOverride_.resize(static_cast<std::size_t>(mesh_.nFaces()), Vector::zero());
        faceValueSet_.resize(static_cast<std::size_t>(mesh_.nFaces()), 0);
    }
    faceValueOverride_[u] = value;
    faceValueSet_[u] = 1;
}

void volVectorField::clearFaceValues()
{
    faceValueOverride_.clear();
    faceValueSet_.clear();
}

void volVectorField::adoptFaceValuesFrom(const volVectorField& source)
{
    if (source.mesh_.nFaces() != mesh_.nFaces())
        cfFatal("volVectorField::adoptFaceValuesFrom: fields are on different meshes");
    for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (u >= source.faceValueSet_.size() || !source.faceValueSet_[u]) continue;
        if (u >= faceValueSet_.size())
        {
            faceValueOverride_.resize(static_cast<std::size_t>(mesh_.nFaces()), Vector::zero());
            faceValueSet_.resize(static_cast<std::size_t>(mesh_.nFaces()), 0);
        }
        faceValueOverride_[u] = source.faceValueOverride_[u];
        faceValueSet_[u] = 1;
    }
}

Vector volVectorField::patchValue(label patchId) const
{
    return bc_[static_cast<std::size_t>(patchId)].value;
}

Vector volVectorField::faceValue(label face) const
{
    const label o = mesh_.owner()[static_cast<std::size_t>(face)];
    const Vector tp = internal_[static_cast<std::size_t>(o)];
    Vector out;
    for (int c = 0; c < 3; ++c)
    {
        scalar coeff = 0, konst = 0;
        linearise(face, c, coeff, konst);
        out[c] = coeff * tp[c] + konst;
    }
    return out;
}

void volVectorField::linearise(label face, int comp, scalar& coeff, scalar& konst) const
{
    if (face < mesh_.nInternalFaces())
    {
        cfFatal("volVectorField::linearise called on internal face");
    }
    const label p = patchIdOfFace(face);
    const auto& bc = bc_[static_cast<std::size_t>(p)];
    const std::size_t u = static_cast<std::size_t>(face);
    const Vector value = (u < faceValueSet_.size() && faceValueSet_[u])
                             ? faceValueOverride_[u] : bc.value;
    if (bc.type == "fixedValue")
    {
        coeff = 0;
        konst = value[comp];
    }
    else if (bc.type == "fixedGradient")
    {
        coeff = 1;
        konst = bc.value[comp] * normalDistance(mesh_, face);
    }
    else if (bc.type == "totalPressure")
    {
        // Bernoulli speed of the owner cell's static pressure, live: the face
        // is sqrt(2 (p0 - p)) along dir, clamped to zero when p >= p0
        if (!bc.press)
            cfFatal("volVectorField: patch '" + name_ + "' is totalPressure but"
                    " was never given its pressure partner");
        coeff = 0;
        const label o = mesh_.owner()[static_cast<std::size_t>(face)];
        const scalar head = bc.p0 - bc.press->internalField()[static_cast<std::size_t>(o)];
        const scalar spd = head > 0.0 ? std::sqrt(2.0 * head) : 0.0;
        konst = spd * bc.dir[comp];
    }
    else if (bc.type == "cyclic")
    {
        // as the scalar cyclic, with the partner vector turned into this
        // face's frame: the tangential components flip sign across the cut the
        // way the normals do, which is what makes the pair flux-conserving
        const label part = mesh_.cyclicPartner(face);
        if (part < 0)
            cfFatal("volVectorField: cyclic patch of '" + name_ + "' lost its mesh pairing");
        const label po = mesh_.owner()[static_cast<std::size_t>(part)];
        const scalar w = mesh_.cyclicWeight(face);
        const Vector pv = mesh_.cyclicImageVector(face, internal_[static_cast<std::size_t>(po)]);
        coeff = w;
        konst = (1.0 - w) * pv[comp];
    }
    else if (bc.type == "zeroGradient" || bc.type == "outlet" || bc.type == "slip")
    {
        // 5.540: slip is zeroGradient for BOTH components here -- its zero
        // normal velocity is carried by the boundary FLUX (correctBoundaryFlux
        // forces phi = 0), not by a Dirichlet face value: a per-component
        // Dirichlet would add diffusion only to the normal component's
        // diagonal and SIMPLE/PISO require the three momentum diagonals to
        // agree (V/aDiag is the single pressure response). The tangential face
        // keeps the owner's value, which is the shear-free condition.
        coeff = 1;
        konst = 0;
    }
    else if (bc.type == "massFlowInlet")
    {
        // 5.540: uniform inward mass flux over the whole patch: the face speed
        // is the volumetric rate / patch area along -n (into the owner cell).
        // Per face so a patch whose faces do not share one normal still has
        // total inward flux = volumetricFlow.
        if (!(bc.inletArea > 0))
            cfFatal("volVectorField: patch '" + name_ + "' is massFlowInlet but"
                    " carries no positive patch area");
        const Vector& sf = mesh_.faceSf()[u];
        const scalar a = mag(sf);
        if (!(a > 0)) cfFatal("volVectorField: massFlowInlet on a zero-area face");
        coeff = 0;
        konst = -(bc.volumetricFlow / bc.inletArea) * (sf[comp] / a);
    }
    else if (bc.type == "symmetry" || bc.type == "wall")
    {
        const Vector& sf = mesh_.faceSf()[static_cast<std::size_t>(face)];
        const int k = dominantAxis(sf / mag(sf));
        coeff = (comp == k) ? 0.0 : 1.0;
        konst = 0;
    }
    else
    {
        cfFatal("volVectorField: unknown patch bc type '" + bc.type + "'");
    }
}

// ------------------------------------------------------------------
// surfaceScalarField
// ------------------------------------------------------------------

surfaceScalarField::surfaceScalarField(const polyMesh& mesh, const std::string& name, scalar init)
    : mesh_(mesh), name_(name), values_(static_cast<std::size_t>(mesh.nFaces()), init)
{
}

void surfaceScalarField::correctBoundaryFlux(const volVectorField& U,
                                             const Field<Vector>* faceMeshVel)
{
    if (faceMeshVel && faceMeshVel->size() != values_.size())
        cfFatal("correctBoundaryFlux: the mesh face velocity is not per-face"
                " (pass Ale.h's faceMeshVelocity output)");
    for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const std::string type = U.patchBcType(U.patchIdOfFace(f));
        if (bcIsSurfaceEmpty(type))
        {
            values_[u] = 0;
            continue;
        }
        if (type == "wall" || type == "symmetry" || type == "slip")
        {
            // 5.446/5.540: impermeable faces carry no (relative) flux even
            // when the mesh moves through them -- no penetration is the face's
            // own law. A slip wall's zero normal velocity is enforced here, on
            // the flux: its vector face value keeps the owner's components
            // (linearise), which is what keeps the momentum diagonals equal.
            values_[u] = 0;
            continue;
        }
        const Vector uf = U.faceValue(f);
        values_[u] = faceMeshVel ? dot(uf - (*faceMeshVel)[u], mesh_.faceSf()[u])
                                 : dot(uf, mesh_.faceSf()[u]);
    }
}

void surfaceScalarField::fixBoundaryVelocity(const Vector& U0)
{
    for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f)
    {
        values_[static_cast<std::size_t>(f)] = dot(U0, mesh_.faceSf()[static_cast<std::size_t>(f)]);
    }
}

} // namespace cf
