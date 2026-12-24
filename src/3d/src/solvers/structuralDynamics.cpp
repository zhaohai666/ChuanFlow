#include "cf/fvm/StructuralDynamics.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

#include "cf/common/Error.h"

namespace cf
{
namespace
{
using Mat3 = std::array<std::array<scalar, 3>, 3>;
using Mat12 = std::array<scalar, 144>;

Mat3 inverse3(const Mat3& a)
{
    const scalar det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
                     - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                     + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if (std::abs(det) < 1e-30 || !std::isfinite(det))
        cfFatal("structuralDynamics: degenerate tetrahedron while inverting Jacobian");
    Mat3 inv{};
    inv[0][0] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det;
    inv[0][1] = (a[0][2] * a[2][1] - a[0][1] * a[2][2]) / det;
    inv[0][2] = (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / det;
    inv[1][0] = (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / det;
    inv[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / det;
    inv[1][2] = (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / det;
    inv[2][0] = (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / det;
    inv[2][1] = (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / det;
    inv[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / det;
    return inv;
}

scalar tetVolume(const std::array<Vector, 4>& p)
{
    return (p[1].x - p[0].x) * ((p[2].y - p[0].y) * (p[3].z - p[0].z)
                              - (p[2].z - p[0].z) * (p[3].y - p[0].y))
         - (p[1].y - p[0].y) * ((p[2].x - p[0].x) * (p[3].z - p[0].z)
                              - (p[2].z - p[0].z) * (p[3].x - p[0].x))
         + (p[1].z - p[0].z) * ((p[2].x - p[0].x) * (p[3].y - p[0].y)
                              - (p[2].y - p[0].y) * (p[3].x - p[0].x));
}

struct Tet
{
    std::array<label, 4> node{};
    scalar volume = 0;
    Mat12 ke{};
};

std::array<label, 2> faceKeyVertices(std::vector<label> v)
{
    std::sort(v.begin(), v.end());
    // face centre is always the last vertex in the tetra fan, but the key is
    // only used during tetrahedralisation (all keys are triples).
    v.erase(std::unique(v.begin(), v.end()), v.end());
    return {v.empty() ? -1 : v[0], v.size() < 2 ? -1 : v[1]};
}

std::string triKey(label a, label b, label c)
{
    std::array<label, 3> k{a, b, c};
    std::sort(k.begin(), k.end());
    return std::to_string(k[0]) + ":" + std::to_string(k[1]) + ":" + std::to_string(k[2]);
}

void buildTets(const polyMesh& mesh, std::vector<Tet>& tets,
               std::vector<Vector>& points, std::vector<label>& freeDof)
{
    Field<Vector> pts = mesh.points();
    points.assign(pts.begin(), pts.end());
    std::vector<label> faceCentre(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        faceCentre[static_cast<std::size_t>(f)] = static_cast<label>(points.size());
        points.push_back(mesh.faceCentres()[static_cast<std::size_t>(f)]);
    }
    // The face centres are shared by both adjacent cells, so the tetrahedra
    // from neighbouring polyhedra meet on identical face triangles.
    const auto& faces = mesh.faces();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const label cc = static_cast<label>(points.size());
        points.push_back(mesh.cellCentres()[static_cast<std::size_t>(c)]);
        for (label f : mesh.cells()[static_cast<std::size_t>(c)])
        {
            const auto& fv = faces[static_cast<std::size_t>(f)];
            const bool owner = mesh.owner()[static_cast<std::size_t>(f)] == c;
            const label fc = faceCentre[static_cast<std::size_t>(f)];
            for (std::size_t e = 0; e < fv.size(); ++e)
            {
                label a = fv[e];
                label b = fv[(e + 1) % fv.size()];
                if (!owner) std::swap(a, b);
                if (a == b) continue;
                Tet t;
                t.node = {cc, fc, a, b};
                std::array<Vector, 4> p{points[static_cast<std::size_t>(cc)],
                                        points[static_cast<std::size_t>(fc)],
                                        points[static_cast<std::size_t>(a)],
                                        points[static_cast<std::size_t>(b)]};
                scalar v = tetVolume(p) / 6.0;
                if (v < 0)
                {
                    std::swap(t.node[2], t.node[3]);
                    v = -v;
                }
                if (!(v > 1e-20) || !std::isfinite(v))
                    cfFatal("structuralDynamics: non-positive tetrahedron volume");
                t.volume = v;
                tets.push_back(t);
            }
        }
    }
    freeDof.assign(static_cast<std::size_t>(points.size() * 3), 1);
}

Mat12 tetStiffness(const std::array<Vector, 4>& p, scalar E, scalar nu)
{
    Mat3 J{};
    const Vector e1 = p[1] - p[0];
    const Vector e2 = p[2] - p[0];
    const Vector e3 = p[3] - p[0];
    J[0] = {e1.x, e1.y, e1.z};
    J[1] = {e2.x, e2.y, e2.z};
    J[2] = {e3.x, e3.y, e3.z};
    const Mat3 inv = inverse3(J);
    // Columns of inv are gradients of N1, N2, N3; N0 is minus their sum.
    std::array<Vector, 4> g{};
    g[1] = {inv[0][0], inv[1][0], inv[2][0]};
    g[2] = {inv[0][1], inv[1][1], inv[2][1]};
    g[3] = {inv[0][2], inv[1][2], inv[2][2]};
    g[0] = {-(g[1].x + g[2].x + g[3].x),
            -(g[1].y + g[2].y + g[3].y),
            -(g[1].z + g[2].z + g[3].z)};

    const scalar lam = E * nu / ((1 + nu) * (1 - 2 * nu));
    const scalar mu = E / (2 * (1 + nu));
    scalar D[6][6]{};
    D[0][0] = D[1][1] = D[2][2] = lam + 2 * mu;
    D[0][1] = D[0][2] = D[1][0] = D[1][2] = D[2][0] = D[2][1] = lam;
    D[3][3] = D[4][4] = D[5][5] = mu;

    scalar B[6][12]{};
    for (int i = 0; i < 4; ++i)
    {
        const int col = 3 * i;
        B[0][col + 0] = g[i].x;
        B[1][col + 1] = g[i].y;
        B[2][col + 2] = g[i].z;
        B[3][col + 0] = g[i].y; B[3][col + 1] = g[i].x;
        B[4][col + 1] = g[i].z; B[4][col + 2] = g[i].y;
        B[5][col + 0] = g[i].z; B[5][col + 2] = g[i].x;
    }
    Mat12 ke{};
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j < 12; ++j)
        {
            scalar s = 0;
            for (int r = 0; r < 6; ++r)
                for (int q = 0; q < 6; ++q)
                    s += B[r][i] * D[r][q] * B[q][j];
            ke[static_cast<std::size_t>(i * 12 + j)] = s;
        }
    return ke;
}

void applyK(const std::vector<Tet>& tets, const std::vector<label>& stride,
            const std::vector<scalar>& x, std::vector<scalar>& y,
            const std::vector<char>* freeMask)
{
    std::fill(y.begin(), y.end(), 0.0);
    for (const Tet& t : tets)
    {
        scalar xe[12];
        for (int i = 0; i < 4; ++i)
            for (int d = 0; d < 3; ++d)
                xe[3 * i + d] = x[static_cast<std::size_t>(3 * t.node[i] + d)];
        for (int i = 0; i < 4; ++i)
        {
            const std::size_t row = static_cast<std::size_t>(3 * t.node[i]);
            for (int d = 0; d < 3; ++d)
            {
                scalar s = 0;
                const int r = 3 * i + d;
                for (int j = 0; j < 12; ++j)
                    s += t.ke[static_cast<std::size_t>(r * 12 + j)] * xe[j];
                const std::size_t gi = row + static_cast<std::size_t>(d);
                if (!freeMask || (*freeMask)[gi]) y[gi] += s;
            }
        }
    }
    (void)stride;
}

} // namespace

StructuralControls StructuralDynamics::parse(const Dictionary& d)
{
    StructuralControls c;
    for (const auto& k : d.keys())
        if (k != "young" && k != "poisson" && k != "density" && k != "alphaM"
            && k != "betaK" && k != "bodyForce" && k != "fixedPatches"
            && k != "dt" && k != "steps" && k != "tol" && k != "maxCgIterations"
            && k != "traction" && k != "tractionPatches")
            cfFatal("structure: unknown key '" + k + "'");
    c.young = d.getScalarOr("young", c.young);
    c.poisson = d.getScalarOr("poisson", c.poisson);
    c.density = d.getScalarOr("density", c.density);
    c.alphaM = d.getScalarOr("alphaM", c.alphaM);
    c.betaK = d.getScalarOr("betaK", c.betaK);
    if (d.has("bodyForce"))
    {
        const auto v = d.getScalarList("bodyForce");
        if (v.size() != 3) cfFatal("structure: bodyForce needs 3 components");
        c.bodyForce = {v[0], v[1], v[2]};
    }
    if (d.has("fixedPatches")) c.fixedPatches = d.getWordList("fixedPatches");
    if (d.has("tractionPatches")) c.tractionPatches = d.getWordList("tractionPatches");
    c.dt = d.getScalarOr("dt", c.dt);
    c.steps = static_cast<int>(d.getScalarOr("steps", c.steps));
    c.tol = d.getScalarOr("tol", c.tol);
    c.maxCgIterations = static_cast<int>(d.getScalarOr("maxCgIterations", c.maxCgIterations));
    if (!(c.young > 0) || !std::isfinite(c.young)) cfFatal("structure: young must be > 0");
    if (!(c.poisson > -1 && c.poisson < 0.5)) cfFatal("structure: poisson must lie in (-1, 0.5)");
    if (!(c.density > 0)) cfFatal("structure: density must be > 0");
    if (!(c.dt > 0) || !std::isfinite(c.dt)) cfFatal("structure: dt must be > 0");
    if (c.steps < 1 || c.steps > 1000000) cfFatal("structure: steps must be a positive integer");
    if (c.alphaM < 0 || c.betaK < 0) cfFatal("structure: Rayleigh damping must be non-negative");
    return c;
}

StructuralReport StructuralDynamics::solve(const polyMesh& mesh,
                                           const StructuralControls& c,
                                           Field<Vector>* pointDisplacement,
                                           Field<Vector>* cellDisplacement)
{
    std::vector<Tet> tets;
    std::vector<Vector> points;
    std::vector<label> freeDof;
    buildTets(mesh, tets, points, freeDof);
    const label nNodes = static_cast<label>(points.size());
    const label nDof = nNodes * 3;

    // Fixed vertices: every vertex of a face on a named fixed patch.
    std::vector<char> fixedVertex(static_cast<std::size_t>(nNodes), 0);
    for (const std::string& name : c.fixedPatches)
    {
        const label pid = mesh.patchIdByName(name);
        if (pid < 0) cfFatal("structure: unknown fixed patch '" + name + "'");
        const auto& p = mesh.patches()[static_cast<std::size_t>(pid)];
        for (label f = p.start; f < p.start + p.size; ++f)
            for (label v : mesh.faces()[static_cast<std::size_t>(f)])
                fixedVertex[static_cast<std::size_t>(v)] = 1;
    }
    std::vector<scalar> mass(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> fExt(static_cast<std::size_t>(nDof), 0.0);
    scalar totalMass = 0;
    for (Tet& t : tets)
    {
        std::array<Vector, 4> p{points[static_cast<std::size_t>(t.node[0])],
                                points[static_cast<std::size_t>(t.node[1])],
                                points[static_cast<std::size_t>(t.node[2])],
                                points[static_cast<std::size_t>(t.node[3])]};
        t.ke = tetStiffness(p, c.young, c.poisson);
        const scalar lump = c.density * t.volume / 4.0;
        for (int i = 0; i < 4; ++i)
            for (int d = 0; d < 3; ++d)
                mass[static_cast<std::size_t>(3 * t.node[i] + d)] += lump;
        totalMass += c.density * t.volume;
    }
    for (label n = 0; n < nNodes; ++n)
        for (int d = 0; d < 3; ++d)
        {
            const std::size_t gi = static_cast<std::size_t>(3 * n + d);
            const scalar bf = d == 0 ? c.bodyForce.x : (d == 1 ? c.bodyForce.y : c.bodyForce.z);
            fExt[gi] = bf * mass[gi];
            if (fixedVertex[static_cast<std::size_t>(n)]) freeDof[gi] = 0;
        }
    // Uniform traction on named patches, lumped equally to face vertices.
    if (c.traction && !c.tractionPatches.empty())
    {
        for (const std::string& name : c.tractionPatches)
        {
            const label pid = mesh.patchIdByName(name);
            if (pid < 0) cfFatal("structure: unknown traction patch '" + name + "'");
            const auto& p = mesh.patches()[static_cast<std::size_t>(pid)];
            for (label f = p.start; f < p.start + p.size; ++f)
            {
                const auto& fv = mesh.faces()[static_cast<std::size_t>(f)];
                const scalar area = mesh.faceAreas()[static_cast<std::size_t>(f)];
                const Vector tv = c.tractionValue * (area / static_cast<scalar>(fv.size()));
                for (label v : fv)
                    for (int d = 0; d < 3; ++d)
                        fExt[static_cast<std::size_t>(3 * v + d)] += d == 0 ? tv.x : (d == 1 ? tv.y : tv.z);
            }
        }
    }

    // K diagonal for Jacobi preconditioning.
    std::vector<scalar> kDiag(static_cast<std::size_t>(nDof), 0.0);
    for (const Tet& t : tets)
        for (int i = 0; i < 4; ++i)
            for (int d = 0; d < 3; ++d)
                kDiag[static_cast<std::size_t>(3 * t.node[i] + d)]
                    += t.ke[static_cast<std::size_t>((3 * i + d) * 12 + (3 * i + d))];
    scalar kTrace = 0;
    for (scalar v : kDiag) kTrace += v;

    std::vector<scalar> u(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> v(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> a(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> uPred(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> vPred(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> rhs(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> kuPred(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> ku(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> kTmp(static_cast<std::size_t>(nDof), 0.0);
    std::vector<scalar> tmp(static_cast<std::size_t>(nDof), 0.0);
    std::vector<char> freeMask(static_cast<std::size_t>(nDof), 0);
    for (label i = 0; i < nDof; ++i) freeMask[static_cast<std::size_t>(i)] = freeDof[static_cast<std::size_t>(i)] ? 1 : 0;

    const scalar beta = 0.25;
    const scalar gamma = 0.5;
    const scalar cK = gamma * c.dt * c.betaK + beta * c.dt * c.dt;
    std::vector<scalar> diag(static_cast<std::size_t>(nDof), 0.0);
    for (label i = 0; i < nDof; ++i)
        diag[static_cast<std::size_t>(i)] = (1.0 + gamma * c.dt * c.alphaM)
            * mass[static_cast<std::size_t>(i)] + cK * kDiag[static_cast<std::size_t>(i)];

    applyK(tets, {}, u, ku, &freeMask);
    for (label i = 0; i < nDof; ++i)
    {
        const std::size_t gi = static_cast<std::size_t>(i);
        if (!freeMask[gi]) continue;
        // Initial acceleration from M a = f - K u (u = 0 here).
        a[gi] = (fExt[gi] - ku[gi]) / mass[gi];
    }

    label totalCg = 0;
    scalar lastRes = 0;
    bool converged = true;
    for (int step = 0; step < c.steps; ++step)
    {
        for (label i = 0; i < nDof; ++i)
        {
            const std::size_t gi = static_cast<std::size_t>(i);
            uPred[gi] = u[gi] + c.dt * v[gi] + c.dt * c.dt * (0.5 - beta) * a[gi];
            vPred[gi] = v[gi] + c.dt * (1.0 - gamma) * a[gi];
        }
        // K uPred and K vPred via one call on uPred + betaK vPred; then
        // C vPred = alphaM M vPred + betaK K vPred needs only K vPred, so
        // keep a separate call for clarity (small meshes).
        applyK(tets, {}, uPred, kuPred, &freeMask);
        for (label i = 0; i < nDof; ++i)
        {
            const std::size_t gi = static_cast<std::size_t>(i);
            tmp[gi] = c.betaK * vPred[gi];
        }
        applyK(tets, {}, tmp, kTmp, &freeMask);
        for (label i = 0; i < nDof; ++i)
        {
            const std::size_t gi = static_cast<std::size_t>(i);
            if (!freeMask[gi]) { rhs[gi] = 0; continue; }
            rhs[gi] = fExt[gi]
                - c.alphaM * mass[gi] * vPred[gi]
                - kuPred[gi] - kTmp[gi];
        }
        // Solve A x = rhs, x = a_new, using preconditioned CG.
        std::vector<scalar>& x = a;
        for (label i = 0; i < nDof; ++i)
        {
            const std::size_t gi = static_cast<std::size_t>(i);
            if (freeMask[gi]) x[gi] *= 0.0; // warm start from zero is deterministic
            else x[gi] = 0.0;
        }
        std::vector<scalar> r = rhs;
        std::vector<scalar> z(static_cast<std::size_t>(nDof), 0.0);
        std::vector<scalar> p(static_cast<std::size_t>(nDof), 0.0);
        std::vector<scalar> Ap(static_cast<std::size_t>(nDof), 0.0);
        scalar rz0 = 0;
        for (label i = 0; i < nDof; ++i)
        {
            const std::size_t gi = static_cast<std::size_t>(i);
            if (!freeMask[gi]) continue;
            z[gi] = r[gi] / diag[gi];
            p[gi] = z[gi];
            rz0 += r[gi] * z[gi];
        }
        scalar bnorm = 0;
        for (label i = 0; i < nDof; ++i)
            if (freeMask[static_cast<std::size_t>(i)]) bnorm += rhs[static_cast<std::size_t>(i)] * rhs[static_cast<std::size_t>(i)];
        bnorm = std::sqrt(bnorm);
        if (bnorm < 1e-30) bnorm = 1.0;
        scalar rz = rz0;
        label it = 0;
        for (; it < c.maxCgIterations; ++it)
        {
            applyK(tets, {}, p, ku, &freeMask);
            scalar pAp = 0;
            for (label i = 0; i < nDof; ++i)
            {
                const std::size_t gi = static_cast<std::size_t>(i);
                if (!freeMask[gi]) { Ap[gi] = 0; continue; }
                Ap[gi] = diag[gi] * p[gi] + cK * ku[gi];
                pAp += p[gi] * Ap[gi];
            }
            if (!(pAp > 0) || !std::isfinite(pAp))
            {
                converged = false;
                break;
            }
            const scalar alpha = rz / pAp;
            scalar rnorm = 0;
            for (label i = 0; i < nDof; ++i)
            {
                const std::size_t gi = static_cast<std::size_t>(i);
                if (!freeMask[gi]) continue;
                x[gi] += alpha * p[gi];
                r[gi] -= alpha * Ap[gi];
                rnorm += r[gi] * r[gi];
            }
            lastRes = std::sqrt(rnorm) / bnorm;
            if (lastRes < c.tol) { ++it; break; }
            scalar rzNew = 0;
            for (label i = 0; i < nDof; ++i)
            {
                const std::size_t gi = static_cast<std::size_t>(i);
                if (!freeMask[gi]) continue;
                z[gi] = r[gi] / diag[gi];
                rzNew += r[gi] * z[gi];
            }
            const scalar betaCg = rzNew / rz;
            for (label i = 0; i < nDof; ++i)
            {
                const std::size_t gi = static_cast<std::size_t>(i);
                if (freeMask[gi]) p[gi] = z[gi] + betaCg * p[gi];
            }
            rz = rzNew;
        }
        totalCg += it;
        if (it >= c.maxCgIterations && lastRes >= c.tol) converged = false;

        for (label i = 0; i < nDof; ++i)
        {
            const std::size_t gi = static_cast<std::size_t>(i);
            if (!freeMask[gi]) { a[gi] = 0; v[gi] = 0; u[gi] = 0; continue; }
            u[gi] = uPred[gi] + beta * c.dt * c.dt * a[gi];
            v[gi] = vPred[gi] + gamma * c.dt * a[gi];
        }
    }

    StructuralReport rep;
    rep.nodes = nNodes;
    rep.tets = static_cast<label>(tets.size());
    rep.totalMass = totalMass;
    rep.stiffnessTrace = kTrace;
    rep.cgIterations = totalCg;
    rep.linearResidual = lastRes;
    rep.converged = converged;
    for (label n = 0; n < nNodes; ++n)
    {
        const Vector d{u[static_cast<std::size_t>(3 * n)],
                       u[static_cast<std::size_t>(3 * n + 1)],
                       u[static_cast<std::size_t>(3 * n + 2)]};
        const Vector vel{v[static_cast<std::size_t>(3 * n)],
                         v[static_cast<std::size_t>(3 * n + 1)],
                         v[static_cast<std::size_t>(3 * n + 2)]};
        rep.maxDisplacement = std::max(rep.maxDisplacement, mag(d));
        rep.maxVelocity = std::max(rep.maxVelocity, mag(vel));
        for (int d3 = 0; d3 < 3; ++d3)
        {
            const std::size_t gi = static_cast<std::size_t>(3 * n + d3);
            rep.finalKineticEnergy += 0.5 * mass[gi] * v[gi] * v[gi];
        }
        if (pointDisplacement) pointDisplacement->push_back(d);
    }
    if (pointDisplacement) pointDisplacement->resize(static_cast<std::size_t>(mesh.nPoints()));

    applyK(tets, {}, u, ku, &freeMask);
    for (label i = 0; i < nDof; ++i)
        rep.finalStrainEnergy += 0.5 * u[static_cast<std::size_t>(i)] * ku[static_cast<std::size_t>(i)];

    if (cellDisplacement)
    {
        cellDisplacement->assign(static_cast<std::size_t>(mesh.nCells()), Vector::zero());
        // Cell average of its unique corner vertices (cell centre nodes are at
        // the end of points[]; exclude them from the physical displacement).
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            Vector sum = Vector::zero();
            label cnt = 0;
            for (label f : mesh.cells()[static_cast<std::size_t>(c)])
                for (label v : mesh.faces()[static_cast<std::size_t>(f)])
                {
                    const std::size_t gi = static_cast<std::size_t>(3 * v);
                    sum += Vector{u[gi], u[gi + 1], u[gi + 2]};
                    ++cnt;
                }
            if (cnt > 0) sum = sum / static_cast<scalar>(cnt);
            (*cellDisplacement)[static_cast<std::size_t>(c)] = sum;
        }
    }
    rep.freeDofs = 0;
    for (char m : freeMask) rep.freeDofs += m ? 1 : 0;
    rep.fixedDofs = nDof - rep.freeDofs;
    return rep;
}

} // namespace cf
