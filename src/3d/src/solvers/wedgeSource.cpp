#include "cf/fvm/WedgeSource.h"

#include <algorithm>
#include <cmath>
#include <functional>

#include "cf/common/Error.h"

namespace cf
{

WedgeSource WedgeSource::fromDict(const Dictionary& caseDict)
{
    WedgeSource w;
    if (!caseDict.has("axisymmetric")) return w;   // inactive: the case as it was
    const Dictionary& d = caseDict.getDict("axisymmetric");

    if (d.getWordOr("on", "true") == "false") return w;

    if (d.has("origin"))
    {
        const auto o = d.getScalarList("origin");
        if (o.size() != 3)
            cfFatal("axisymmetric: origin needs 3 values");
        w.origin_ = Vector{o[0], o[1], o[2]};
    }
    if (d.has("axis"))
    {
        const auto a = d.getScalarList("axis");
        if (a.size() != 3)
            cfFatal("axisymmetric: axis needs 3 values");
        w.axis_ = Vector{a[0], a[1], a[2]};
    }
    const scalar an = mag(w.axis_);
    if (an <= 0) cfFatal("axisymmetric: the axis vector has zero length");
    w.axis_ = w.axis_ / an;

    for (const std::string& k : d.keys())
    {
        if (k == "on" || k == "origin" || k == "axis") continue;
        cfFatal("axisymmetric declares unknown key '" + k + "'");
    }

    w.on_ = true;
    return w;
}

void WedgeSource::frame(const Vector& p, scalar& r, Vector& eR, Vector& eT) const
{
    const Vector v = p - origin_;
    const Vector d = v - axis_ * dot(v, axis_);
    r = mag(d);
    if (r > 0)
    {
        eR = d / r;
        eT = cross(axis_, eR);   // right-handed (e_r, e_theta, axis), unit
    }
    else
    {
        // on the axis the frame is degenerate; any perpendicular pair will do
        // (the caller skips these cells through the radius floor)
        eR = Vector{1, 0, 0};
        if (std::abs(dot(eR, axis_)) > 0.9) eR = Vector{0, 1, 0};
        const Vector a = axis_ - eR * dot(eR, axis_);
        eR = a / mag(a);
        eT = cross(axis_, eR);
    }
}

scalar WedgeSource::radius(const polyMesh& mesh, label cell) const
{
    scalar r = 0;
    Vector eR, eT;
    frame(mesh.cellCentres()[static_cast<std::size_t>(cell)], r, eR, eT);
    return r;
}

scalar WedgeSource::radiusFloor(const polyMesh& mesh) const
{
    const Vector lo = mesh.minX(), hi = mesh.maxX();
    return 1e-9 * std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z,
                            std::abs(origin_.x), std::abs(origin_.y), std::abs(origin_.z),
                            1e-300});
}

namespace
{

/// A cell-centred scalar component of the velocity, with the boundary
/// conditions mirrored from the vector field: a prescribed patch keeps its
/// prescribed component on the frame of its first owner cell (the fixedValue
/// patches of a sector mesh are the inlet/outlet, an axial datum, and the
/// wall, zero), everything else is zeroGradient (which is what the symmetry
/// planes of the sector are). The gradient of this field is what the 1/r
/// terms divide. A profile-prescribed face keeps zeroGradient on the scalar,
/// which is the documented limit of the mirror.
volScalarField componentField(const polyMesh& mesh, const volVectorField& U,
                              const std::string& name,
                              const std::function<Vector(label)>& basisOf)
{
    volScalarField f(mesh, name);
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        f.internalField()[u] = dot(U.internalField()[u], basisOf(c));
    }
    for (label patch = 0; patch < mesh.nPatches(); ++patch)
    {
        const bool fixed = U.patchBcType(patch) == "fixedValue";
        if (fixed)
        {
            const std::size_t firstOwner = static_cast<std::size_t>(
                mesh.owner()[static_cast<std::size_t>(
                    mesh.patches()[static_cast<std::size_t>(patch)].start)]);
            f.setPatchValue(patch, "fixedValue",
                            dot(U.patchValue(patch), basisOf(static_cast<label>(firstOwner))));
        }
        else
        {
            f.setPatchValue(patch, "zeroGradient", 0.0);
        }
    }
    return f;
}

} // namespace

void WedgeSource::momentumForce(const polyMesh& mesh, const volVectorField& U,
                                scalar nu, const Schemes& schemes,
                                Field<Vector>& force) const
{
    if (!on_) cfFatal("wedgeSource: momentumForce on an inactive source");
    const label nC = mesh.nCells();
    const auto& cc = mesh.cellCentres();
    force.assign(static_cast<std::size_t>(nC), Vector::zero());
    const scalar rFloor = radiusFloor(mesh);

    // the local triad, cached per cell for the component fields and the assembly
    std::vector<Vector> eR(static_cast<std::size_t>(nC)), eT(static_cast<std::size_t>(nC));
    std::vector<scalar> rr(static_cast<std::size_t>(nC), 0.0);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        frame(cc[u], rr[u], eR[u], eT[u]);
    }
    const Vector axis = axis_;
    volScalarField ur = componentField(mesh, U, "ur",
                                       [&](label c) { return eR[static_cast<std::size_t>(c)]; });
    volScalarField ut = componentField(mesh, U, "ut",
                                       [&](label c) { return eT[static_cast<std::size_t>(c)]; });
    volScalarField ua = componentField(mesh, U, "ua", [&](label) { return axis; });

    const Field<Vector> gUr = fvc::grad(ur, schemes.grad);
    const Field<Vector> gUt = fvc::grad(ut, schemes.grad);
    const Field<Vector> gUa = fvc::grad(ua, schemes.grad);

    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar r = rr[u];
        if (r <= rFloor) continue;   // the axis itself: no 1/r anything
        const scalar vr = dot(U.internalField()[u], eR[u]);
        const scalar vt = dot(U.internalField()[u], eT[u]);
        const scalar gR = dot(gUr[u], eR[u]);   // du_r/dr, du_t/dr, du_a/dr
        const scalar gT = dot(gUt[u], eR[u]);
        const scalar gA = dot(gUa[u], eR[u]);
        const scalar sr = nu * gR / r - nu * vr / (r * r) + vt * vt / r;
        const scalar st = nu * gT / r - nu * vt / (r * r) - vr * vt / r;
        const scalar sa = nu * gA / r;
        force[u] = eR[u] * sr + eT[u] * st + axis * sa;
    }
}

void WedgeSource::scalarSource(const polyMesh& mesh, const Field<scalar>& phi,
                               const Field<Vector>& gradPhi, scalar gamma,
                               Field<scalar>& source) const
{
    if (!on_) cfFatal("wedgeSource: scalarSource on an inactive source");
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    const auto& cc = mesh.cellCentres();
    source.assign(static_cast<std::size_t>(nC), 0.0);
    const scalar rFloor = radiusFloor(mesh);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        scalar r = 0;
        Vector eR, eT;
        frame(cc[u], r, eR, eT);
        if (r <= rFloor) continue;
        source[u] = vol[u] * gamma * dot(gradPhi[u], eR) / r;
    }
}

void WedgeSource::addScalarDiffusion(fvMatrix& eqn, const FieldView& T, scalar gamma) const
{
    if (!on_) cfFatal("wedgeSource: addScalarDiffusion on an inactive source");
    const polyMesh& mesh = eqn.mesh();
    const label nC = mesh.nCells();
    const auto& sf = mesh.faceSf();
    const auto& cc = mesh.cellCentres();
    const Field<scalar> ow = makeInternalOwnerWeights(mesh);
    const scalar rFloor = radiusFloor(mesh);

    std::vector<Vector> eR(static_cast<std::size_t>(nC), Vector::zero());
    std::vector<scalar> rr(static_cast<std::size_t>(nC), 0.0);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        Vector eT;
        frame(cc[u], rr[u], eR[u], eT);
    }

    // V_c * (1/r) dphi/dr = (Gamma / r_c) sum over the cell's faces of
    // +/- (Sf & e_r) phi_f, with phi_f expanded on the interpolation weights
    // (internal) or the BC linearisation (boundary). Added to the left with the
    // same sign the Laplacian carried, so the row reads -L(phi) - S(phi).
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = mesh.owner()[u];
        if (rr[static_cast<std::size_t>(o)] > rFloor)
        {
            const scalar coef = gamma * dot(sf[u], eR[static_cast<std::size_t>(o)])
                              / rr[static_cast<std::size_t>(o)];
            if (f < mesh.nInternalFaces())
            {
                const label n = mesh.neighbour()[u];
                const scalar w = ow[u];
                eqn.addDiag(o, 0, -coef * w);
                eqn.addOffDiag(o, n, 0, -coef * (1.0 - w));
            }
            else
            {
                scalar coeff = 0, konst = 0;
                T.lin(f, 0, coeff, konst);
                eqn.addDiag(o, 0, -coef * coeff);
                eqn.addRhs(o, 0, coef * konst);
            }
        }
        if (f < mesh.nInternalFaces())
        {
            const label n = mesh.neighbour()[u];
            if (rr[static_cast<std::size_t>(n)] <= rFloor) continue;
            // the neighbour's outward normal across this face is -Sf
            const scalar coef = -gamma * dot(sf[u], eR[static_cast<std::size_t>(n)])
                              / rr[static_cast<std::size_t>(n)];
            const scalar w = ow[u];
            eqn.addDiag(n, 0, -coef * (1.0 - w));
            eqn.addOffDiag(n, o, 0, -coef * w);
        }
    }
    eqn.markNonSymmetric();
}

void WedgeSource::continuitySource(const polyMesh& mesh, const Field<Vector>& U,
                                   Field<scalar>& source) const
{
    if (!on_) cfFatal("wedgeSource: continuitySource on an inactive source");
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    const auto& cc = mesh.cellCentres();
    source.assign(static_cast<std::size_t>(nC), 0.0);
    const scalar rFloor = radiusFloor(mesh);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        scalar r = 0;
        Vector eR, eT;
        frame(cc[u], r, eR, eT);
        if (r <= rFloor) continue;
        source[u] = -vol[u] * dot(U[u], eR) / r;
    }
}

} // namespace cf
