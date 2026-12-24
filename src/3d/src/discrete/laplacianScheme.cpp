#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/FvMatrix.h"

namespace cf
{
namespace
{

/// Face-transmissibility coefficient: (Sf . d)/|d|^2, d = owner->neighbour
/// (boundary: owner->face centre). Equals |Sf|/|d| on orthogonal meshes.
/// 5.643 (FL6): a paired cyclic boundary face is the seam of the ring, not a
/// wall: its partner owner's IMAGE is the neighbour across the cut, so d must
/// span owner -> image(partner owner), exactly as an internal face spans
/// owner -> neighbour. The old owner->face-centre d is only half the chord on
/// a curved mesh, which is the 1.3e-3 sector/ring fixed-point gap.
scalar orthoCoeff(const polyMesh& mesh, label face)
{
    const std::size_t u = static_cast<std::size_t>(face);
    Vector d = mesh.deltaCoeffVec()[u];
    if (face >= mesh.nInternalFaces() && mesh.cyclicPartner(face) >= 0)
    {
        const label q = mesh.cyclicPartner(face);
        const label po = mesh.owner()[static_cast<std::size_t>(q)];
        d = mesh.cyclicImage(face, mesh.cellCentres()[static_cast<std::size_t>(po)])
            - mesh.cellCentres()[static_cast<std::size_t>(mesh.owner()[u])];
    }
    const scalar d2 = dot(d, d);
    if (d2 <= 0) cfFatal("laplacian: zero face distance");
    return dot(mesh.faceSf()[u], d) / d2;
}

std::vector<scalar> faceOrthoCoeffs(const polyMesh& mesh)
{
    std::vector<scalar> c(static_cast<std::size_t>(mesh.nFaces()));
    for (label f = 0; f < mesh.nFaces(); ++f) c[static_cast<std::size_t>(f)] = orthoCoeff(mesh, f);
    return c;
}

/// Cell-face gamma for a possibly-uniform diffusion coefficient.
scalar cellGammaAt(const Field<scalar>& gammaCell, label cell)
{
    return gammaCell.size() == 1 ? gammaCell[0] : gammaCell[static_cast<std::size_t>(cell)];
}

} // namespace

Field<scalar> harmonicFaceGamma(const polyMesh& mesh, const Field<scalar>& gammaCell)
{
    Field<scalar> gammaFace(static_cast<std::size_t>(mesh.nFaces()));
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (f < mesh.nInternalFaces())
        {
            const scalar gp = cellGammaAt(gammaCell, mesh.owner()[u]);
            const scalar gn = cellGammaAt(gammaCell, mesh.neighbour()[u]);
            const Vector& cP = mesh.cellCentres()[static_cast<std::size_t>(mesh.owner()[u])];
            // 5.401 (N2): the harmonic face diffusion weighs the two half
            // distances; across a periodic connection the far centre must be
            // taken at its image, or the neighbour side of the face looks a
            // whole domain wide away and the face gamma collapses.
            // 5.414 (T11): same reason as the interpolator - the harmonic face
            // diffusion needs the neighbour's half-distance measured to its image,
            // which for a rotational connection is a turn, not a shift.
            const Vector cN = mesh.imageForward(f, mesh.cellCentres()[static_cast<std::size_t>(mesh.neighbour()[u])]);
            const Vector& cf = mesh.faceCentres()[u];
            const scalar dP = mag(cf - cP), dN = mag(cN - cf);
            const scalar tot = dP + dN;
            gammaFace[u] = (tot > 0 && gp > 0 && gn > 0)
                ? tot * gp * gn / (dN * gp + dP * gn)
                : 0.5 * (gp + gn);
        }
        else if (mesh.cyclicPartner(f) >= 0)
        {
            // 5.445: a paired cyclic face is one ring face cut in two halves.
            // Its diffusion weighs both halves - the owner's and the partner
            // owner's, the latter measured to the partner centre's IMAGE -
            // exactly as the internal face above does, so the boundary-side
            // coefficient (which carries the doubled owner->face transmissi-
            // bility against the BC's (1-w) split) equals the full-face value.
            const label q = mesh.cyclicPartner(f);
            const scalar gp = cellGammaAt(gammaCell, mesh.owner()[u]);
            const scalar gq = cellGammaAt(gammaCell, mesh.owner()[static_cast<std::size_t>(q)]);
            const Vector& cP = mesh.cellCentres()[static_cast<std::size_t>(mesh.owner()[u])];
            const Vector cQ = mesh.cyclicImage(f, mesh.cellCentres()[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(q)])]);
            const Vector& cf = mesh.faceCentres()[u];
            const scalar dP = mag(cf - cP), dQ = mag(cQ - cf);
            const scalar tot = dP + dQ;
            gammaFace[u] = (tot > 0 && gp > 0 && gq > 0)
                ? tot * gp * gq / (dQ * gp + dP * gq)
                : 0.5 * (gp + gq);
        }
        else
        {
            gammaFace[u] = cellGammaAt(gammaCell, mesh.owner()[u]);
        }
    }
    return gammaFace;
}

namespace
{

void assembleLaplacian(fvMatrix& eqn, std::vector<scalar> gammaFace, const std::string& scheme, int sign)
{
    const polyMesh& mesh = eqn.mesh();
    const FieldView& T = eqn.unknown();
    const bool corrected = scheme == "corrected";
    const std::vector<scalar> oc = faceOrthoCoeffs(mesh);
    Field<scalar> ow = makeInternalOwnerWeights(mesh);

    // static implicit part
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar coef = gammaFace[u] * oc[u];
        const label o = mesh.owner()[u];

        if (f < mesh.nInternalFaces())
        {
            const label n = mesh.neighbour()[u];
            for (int comp = 0; comp < T.nComp; ++comp)
            {
                eqn.addDiag(o, comp, -sign * coef);
                eqn.addOffDiag(o, n, comp, sign * coef);
                eqn.addDiag(n, comp, -sign * coef);
                eqn.addOffDiag(n, o, comp, sign * coef);
            }
        }
        else if (mesh.cyclicPartner(f) >= 0)
        {
            // 5.643 (FL6): the cyclic cut is the ring seam. Assemble it as the
            // internal face it stands for -- two-point flux between the owner
            // and the partner owner's rotated image -- instead of the old
            // boundary-face linearisation (owner->face half-distance plus a
            // 0.5 mix). Scalar equations put the partner off-diagonal straight
            // into the matrix; vector equations keep the full coefficient and
            // read the rotated partner from the current iterate (the
            // cross-component block is explicit here, exact at the fixed
            // point, while the scalar pressure equation closes implicitly).
            const label q = mesh.cyclicPartner(f);
            const label po = mesh.owner()[static_cast<std::size_t>(q)];
            Vector partner(Vector::zero());
            if (T.nComp == 3)
                partner = Vector{T.cell(po, 0), T.cell(po, 1), T.cell(po, 2)};
            const Vector rotated = T.nComp == 3
                ? mesh.cyclicImageVector(f, partner) : partner;
            for (int comp = 0; comp < T.nComp; ++comp)
            {
                eqn.addDiag(o, comp, -sign * coef);
                if (T.nComp == 1)
                    eqn.addOffDiag(o, po, comp, sign * coef);
                else
                    eqn.addRhs(o, comp, -sign * coef * rotated[comp]);
            }
        }
        else
        {
            for (int comp = 0; comp < T.nComp; ++comp)
            {
                scalar c = 0, k = 0;
                T.lin(f, comp, c, k);
                // flux = coef * (Tf - Tp) = coef*((c-1)Tp + k)
                eqn.addDiag(o, comp, sign * coef * (c - 1.0));
                eqn.addRhs(o, comp, -sign * coef * k);
            }
        }
    }

    if (!corrected) return;

    // non-orthogonal correction: corr_f = gamma * (Sf - (Sf.dhat)dhat) . gradTf
    const polyMesh* msh = &mesh;
    const FieldView view = T;
    eqn.registerCorrector(
        [msh, view, gf = std::move(gammaFace), ow = std::move(ow), sign](
            fvMatrix& eq, const std::vector<Field<scalar>>& x)
        {
            for (int comp = 0; comp < view.nComp; ++comp)
            {
                auto faceVal = makeFaceValueFn(*msh, view, comp);
                // the correction's face gradient follows the equation's
                // declared grad scheme (fvSchemes `grad`); on orthogonal faces
                // cfVec vanishes and the choice does not matter at all
                Field<Vector> gCell = fvc::grad(
                    *msh, x[static_cast<std::size_t>(comp)], faceVal, eq.schemes().grad);

                for (label f = 0; f < msh->nFaces(); ++f)
                {
                    const std::size_t u = static_cast<std::size_t>(f);
                    Vector d;
                    Vector gradFace;
                    if (f < msh->nInternalFaces())
                    {
                        const Vector gp = gCell[static_cast<std::size_t>(msh->owner()[u])];
                        const Vector gn = gCell[static_cast<std::size_t>(msh->neighbour()[u])];
                        gradFace = ow[u] * gp + (1.0 - ow[u]) * gn;
                        d = msh->deltaCoeffVec()[u];
                    }
                    else
                    {
                        gradFace = gCell[static_cast<std::size_t>(msh->owner()[u])];
                        d = msh->deltaCoeffVec()[u];
                    }
                    const scalar dm = mag(d);
                    if (dm <= 0) continue;
                    const Vector dh = d / dm;
                    const Vector sfv = msh->faceSf()[u];
                    const Vector cfVec = sfv - dh * dot(sfv, dh);
                    const scalar corr = gf[u] * dot(cfVec, gradFace);
                    eq.addCorrection(msh->owner()[u], comp, -sign * corr);
                    if (f < msh->nInternalFaces())
                    {
                        eq.addCorrection(msh->neighbour()[u], comp, sign * corr);
                    }
                }
            }
        });
}

} // namespace

namespace fvm
{

void laplacian(fvMatrix& eqn, scalar gammaUniform, const std::string& scheme, int sign)
{
    const Field<scalar> g(1, gammaUniform);
    laplacian(eqn, g, scheme, sign);
}

void laplacian(fvMatrix& eqn, const Field<scalar>& gammaCell, const std::string& scheme, int sign)
{
    assembleLaplacian(eqn, harmonicFaceGamma(eqn.mesh(), gammaCell), scheme, sign);
}

void laplacianFace(fvMatrix& eqn, const Field<scalar>& gammaFace, const std::string& scheme, int sign)
{
    if (static_cast<label>(gammaFace.size()) != eqn.mesh().nFaces())
    {
        cfFatal("fvm::laplacianFace: gamma size != nFaces");
    }
    assembleLaplacian(eqn, std::vector<scalar>(gammaFace.begin(), gammaFace.end()), scheme, sign);
}

} // namespace fvm
} // namespace cf
