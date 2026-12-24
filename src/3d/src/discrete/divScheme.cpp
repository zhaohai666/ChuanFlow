#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/Reconstruction.h"

namespace cf
{
namespace fvm
{

namespace
{
/// 5.427 (T30): is `scheme` one of the second-order limited convection words? The
/// linear two-point family (upwind / linear / blend) is NOT limited; these are.
bool isLimitedScheme(const std::string& s)
{
    return s == "minmod" || s == "vanLeer" || s == "MC" || s == "superbee";
}
} // namespace

void div(fvMatrix& eqn, const Field<scalar>& phi, const std::string& scheme, int sign)
{
    const polyMesh& mesh = eqn.mesh();
    const FieldView& T = eqn.unknown();

    // 5.427 (T30): a limited high-resolution convection scheme, assembled as a
    // BOUNDED deferred correction. The implicit matrix keeps the first-order
    // upwind fluxes exactly (an M-matrix, monotone, no new diagonals), and the
    // anti-diffusive part -- the MUSCL face-value excess over upwind -- is added
    // to the right-hand side from the CURRENT iterate. Where the field is smooth
    // the limiter returns phi(r)=1 and the face value becomes the linear midpoint
    // T_U + (T_D-T_U)/2 -> second order; at an extremum or discontinuity the
    // limiter drives phi to 0 and the scheme reverts to upwind -> bounded (no new
    // over/undershoot). Every existing scheme word (upwind/linear/blend) skips
    // this branch entirely and is assembled bit for bit as before.
    if (isLimitedScheme(scheme))
    {
        const reconstruction::Limiter limiter = reconstruction::parseLimiter(scheme);
        const std::string gradScheme = eqn.schemes().grad;
        const auto& cc = mesh.cellCentres();
        const auto& sf = mesh.faceSf();
        const auto& own = mesh.owner();
        const auto& nb = mesh.neighbour();
        const label nInt = mesh.nInternalFaces();
        eqn.markNonSymmetric();

        for (int comp = 0; comp < T.nComp; ++comp)
        {
            // cell values + a Gauss gradient of the current iterate for this comp
            Field<scalar> data(static_cast<std::size_t>(mesh.nCells()));
            for (label c = 0; c < mesh.nCells(); ++c)
                data[static_cast<std::size_t>(c)] = T.cell(c, comp);
            const auto faceVal = makeFaceValueFn(mesh, T, comp);
            const Field<Vector> grad =
                fvc::grad(mesh, data, faceVal, gradScheme);

            // implicit bounded base = first-order upwind (identical weights to the
            // alpha=0 branch of the linear scheme below)
            for (label f = 0; f < nInt; ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const label o = own[u], n = nb[u];
                const scalar p = phi[u];
                const scalar wPo = p >= 0 ? 1.0 : 0.0;
                const scalar wNo = 1.0 - wPo;
                const scalar fp = sign * p * wPo;
                const scalar fn = sign * p * wNo;
                eqn.addDiag(o, comp, fp);
                eqn.addOffDiag(o, n, comp, fn);
                eqn.addDiag(n, comp, -fn);
                eqn.addOffDiag(n, o, comp, -fp);

                // explicit anti-diffusive correction (deferred, from this iterate)
                const label U = p >= 0 ? o : n;
                const label D = p >= 0 ? n : o;
                const scalar jump = data[static_cast<std::size_t>(D)]
                                  - data[static_cast<std::size_t>(U)];
                if (jump == 0.0) continue;
                const Vector dUD = cc[static_cast<std::size_t>(D)]
                                 - cc[static_cast<std::size_t>(U)];
                const scalar gU = dot(grad[static_cast<std::size_t>(U)], dUD);
                const scalar r = gU / jump;
                const scalar theta = reconstruction::limiterPhi(r, limiter);
                const scalar corr = p * 0.5 * theta * jump;
                // the extra face flux moves from U to D, same direction as p; add to
                // RHS consistently with the implicit owner(+)/neighbour(-) divergence
                eqn.addRhs(o, comp, -sign * corr);
                eqn.addRhs(n, comp,  sign * corr);
            }
            // boundary faces: first-order upwind of the BC value (no reconstruction
            // beyond the domain); identical to the linear scheme's boundary term.
            for (label f = nInt; f < mesh.nFaces(); ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const label o = own[u];
                const scalar p = phi[u];
                scalar cB = 0, kB = 0;
                T.lin(f, comp, cB, kB);
                eqn.addDiag(o, comp, sign * p * cB);
                eqn.addRhs(o, comp, -sign * p * kB);
            }
        }
        return;
    }

    // 5.495: QUICK / NVD / WENO high-order convection as the same bounded
    // deferred correction: the implicit matrix keeps the first-order upwind
    // fluxes (an M-matrix, no new diagonals) and the anti-diffusive excess
    // p (T_f - T_U) of the reconstructed face value is added explicitly from
    // the current iterate. Boundary faces keep the first-order upwind of the
    // BC value, identical to the limited branch.
    const std::string divWord = reconstruction::canonicalDivScheme(scheme);
    if (divWord == "quick" || divWord == "nvd" || divWord == "weno")
    {
        const auto& own = mesh.owner();
        const auto& nb = mesh.neighbour();
        const label nInt = mesh.nInternalFaces();
        eqn.markNonSymmetric();
        for (int comp = 0; comp < T.nComp; ++comp)
        {
            Field<scalar> data(static_cast<std::size_t>(mesh.nCells()));
            for (label c = 0; c < mesh.nCells(); ++c)
                data[static_cast<std::size_t>(c)] = T.cell(c, comp);
            Field<scalar> faceData;
            if (divWord == "quick")
                faceData = reconstruction::quickFaceValues(mesh, data, phi);
            else if (divWord == "nvd")
                faceData = reconstruction::nvdFaceValues(mesh, data, phi);
            else
                faceData = reconstruction::wenoFaceValues(mesh, data, phi);

            for (label f = 0; f < nInt; ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const label o = own[u], n = nb[u];
                const scalar p = phi[u];
                const scalar wPo = p >= 0 ? 1.0 : 0.0;
                const scalar wNo = 1.0 - wPo;
                const scalar fp = sign * p * wPo;
                const scalar fn = sign * p * wNo;
                eqn.addDiag(o, comp, fp);
                eqn.addOffDiag(o, n, comp, fn);
                eqn.addDiag(n, comp, -fn);
                eqn.addOffDiag(n, o, comp, -fp);

                const label U = p >= 0 ? o : n;
                const scalar corr = p * (faceData[u] - data[static_cast<std::size_t>(U)]);
                if (corr == 0.0) continue;
                eqn.addRhs(o, comp, -sign * corr);
                eqn.addRhs(n, comp, sign * corr);
            }
            for (label f = nInt; f < mesh.nFaces(); ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const label o = own[u];
                const scalar p = phi[u];
                scalar cB = 0, kB = 0;
                T.lin(f, comp, cB, kB);
                eqn.addDiag(o, comp, sign * p * cB);
                eqn.addRhs(o, comp, -sign * p * kB);
            }
        }
        return;
    }

    Field<scalar> ow = makeInternalOwnerWeights(mesh);
    eqn.markNonSymmetric();

    const scalar alpha = scheme == "blend" ? eqn.schemes().blendCoeff : (scheme == "linear" ? 1.0 : 0.0);


    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = mesh.owner()[u];
        const scalar p = phi[u];

        if (f < mesh.nInternalFaces())
        {
            const label n = mesh.neighbour()[u];
            // upwind weights
            scalar wPo = 0.0, wNo = 0.0; // weights on T_owner / T_neighbour
            if (p >= 0) { wPo = 1.0; } else { wNo = 1.0; }
            if (alpha > 0)
            {
                // blend central + upwind (alpha = 1 pure central)
                const scalar c = ow[u];
                wPo = alpha * c + (1.0 - alpha) * wPo;
                wNo = alpha * (1.0 - c) + (1.0 - alpha) * wNo;
            }
            // owner equation: +flux; neighbour equation: -flux
            //   flux = p*(wPo*TP + wNo*TN)
            const scalar fp = sign * p * wPo; // coefficient on owner value
            const scalar fn = sign * p * wNo; // coefficient on neighbour value
            for (int comp = 0; comp < T.nComp; ++comp)
            {
                eqn.addDiag(o, comp, fp);
                eqn.addOffDiag(o, n, comp, fn);
                eqn.addDiag(n, comp, -fn);
                eqn.addOffDiag(n, o, comp, -fp);
            }
        }
        else if (mesh.cyclicPartner(f) >= 0)
        {
            // 5.643 (FL6): the cyclic cut is the ring seam, where the partner
            // owner's rotated vector is the neighbour state. Upwind/blend must
            // choose that state when the flux enters the sector; the old
            // boundary linearisation always mixed 0.5*owner+0.5*partner,
            // regardless of the flux sign, which is what left the 1.9e-3
            // theta spread on the Couette sector. Scalar equations close the
            // partner off-diagonal implicitly; vector equations carry the
            // rotated partner from the current iterate (cross-component block
            // explicit, exact at the fixed point).
            const label q = mesh.cyclicPartner(f);
            const label po = mesh.owner()[static_cast<std::size_t>(q)];
            scalar wPo = 0.0, wNo = 0.0;
            if (p >= 0) wPo = 1.0; else wNo = 1.0;
            if (alpha > 0)
            {
                const scalar c = mesh.cyclicWeight(f);
                wPo = alpha * c + (1.0 - alpha) * wPo;
                wNo = alpha * (1.0 - c) + (1.0 - alpha) * wNo;
            }
            const scalar fp = sign * p * wPo;
            const scalar fn = sign * p * wNo;
            Vector partner(Vector::zero());
            if (T.nComp == 3)
                partner = Vector{T.cell(po, 0), T.cell(po, 1), T.cell(po, 2)};
            const Vector rotated = T.nComp == 3
                ? mesh.cyclicImageVector(f, partner) : partner;
            for (int comp = 0; comp < T.nComp; ++comp)
            {
                eqn.addDiag(o, comp, fp);
                if (T.nComp == 1)
                    eqn.addOffDiag(o, po, comp, fn);
                else
                    eqn.addRhs(o, comp, -fn * rotated[comp]);
            }
        }
        else
        {
            for (int comp = 0; comp < T.nComp; ++comp)
            {
                scalar c = 0, k = 0;
                T.lin(f, comp, c, k);
                eqn.addDiag(o, comp, sign * p * c);
                eqn.addRhs(o, comp, -sign * p * k);
            }
        }
    }
}

void ddt(fvMatrix& eqn, const Field<scalar>& oldField, scalar dt, int sign)
{
    const polyMesh& mesh = eqn.mesh();
    if (dt <= 0) cfFatal("fvm::ddt: non-positive time step");
    if (eqn.unknown().nComp != 1) cfFatal("fvm::ddt: scalar old field on vector equation");
    const auto& vol = mesh.cellVolumes();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar a = sign * vol[u] / dt;
        eqn.addDiag(c, 0, a);
        eqn.addRhs(c, 0, a * oldField[u]);
    }
}

void ddt(fvMatrix& eqn, const Field<Vector>& oldField, scalar dt, int sign)
{
    const polyMesh& mesh = eqn.mesh();
    if (dt <= 0) cfFatal("fvm::ddt: non-positive time step");
    const auto& vol = mesh.cellVolumes();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar a = sign * vol[u] / dt;
        for (int comp = 0; comp < eqn.unknown().nComp; ++comp)
        {
            eqn.addDiag(c, comp, a);
            eqn.addRhs(c, comp, a * oldField[u][comp]);
        }
    }
}

namespace
{

/// The three BDF2 weights for a step `dt` behind the new time and `dtPrev`
/// behind the old one: the slope at t=0 of the quadratic through
/// (0,U), (-dt,Uold), (-dt-dtPrev,UoldOld). Derived by solving the two
/// difference equations for the fit's coefficients; a+b+c == 0 identically.
struct BdfWeights { scalar a, b, c; };

BdfWeights bdfWeights(scalar dt, scalar dtPrev)
{
    if (!(dt > 0.0)) cfFatal("fvm::ddtBackward: non-positive time step");
    if (!(dtPrev > 0.0))
    {
        // no history to fit: the caller should not have asked for backward
        cfFatal("fvm::ddtBackward: dtPrev must be positive; the first step of a"
                " run has no quadratic to fit and is taken with fvm::ddt");
    }
    const scalar r = dt / dtPrev;
    BdfWeights w;
    w.a = 1.0 / dt + r * (1.0 / dt - 1.0 / (dt + dtPrev));
    w.b = -(1.0 / dt) * (1.0 + r);
    w.c = r / (dt + dtPrev);
    return w;
}

} // namespace

void ddtBackward(fvMatrix& eqn, const Field<scalar>& oldField,
                 const Field<scalar>& oldOldField, scalar dt, scalar dtPrev,
                 int sign)
{
    const polyMesh& mesh = eqn.mesh();
    if (eqn.unknown().nComp != 1)
        cfFatal("fvm::ddtBackward: scalar old field on vector equation");
    if (oldField.size() != mesh.nCells() || oldOldField.size() != mesh.nCells())
        cfFatal("fvm::ddtBackward: history field size does not match the mesh");
    const BdfWeights w = bdfWeights(dt, dtPrev);
    const auto& vol = mesh.cellVolumes();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar a = sign * vol[u] * w.a;
        eqn.addDiag(c, 0, a);
        eqn.addRhs(c, 0, -a * (w.b / w.a) * oldField[u]
                           - a * (w.c / w.a) * oldOldField[u]);
    }
}

void ddtBackward(fvMatrix& eqn, const Field<Vector>& oldField,
                 const Field<Vector>& oldOldField, scalar dt, scalar dtPrev,
                 int sign)
{
    const polyMesh& mesh = eqn.mesh();
    if (oldField.size() != mesh.nCells() || oldOldField.size() != mesh.nCells())
        cfFatal("fvm::ddtBackward: history field size does not match the mesh");
    const BdfWeights w = bdfWeights(dt, dtPrev);
    const auto& vol = mesh.cellVolumes();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar a = sign * vol[u] * w.a;
        for (int comp = 0; comp < eqn.unknown().nComp; ++comp)
        {
            eqn.addDiag(c, comp, a);
            eqn.addRhs(c, comp, -a * (w.b / w.a) * oldField[u][comp]
                               - a * (w.c / w.a) * oldOldField[u][comp]);
        }
    }
}

void sp(fvMatrix& eqn, const Field<scalar>& Sp, int sign)
{
    const polyMesh& mesh = eqn.mesh();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        for (int comp = 0; comp < eqn.unknown().nComp; ++comp)
        {
            eqn.addDiag(c, comp, sign * Sp[static_cast<std::size_t>(c)]);
        }
    }
}

} // namespace fvm
} // namespace cf
