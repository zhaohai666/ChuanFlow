#include "cf/fvm/NonConformingSolver.h"
#include "cf/common/Error.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include <algorithm>
#include <cmath>

namespace cf
{
NonConformingResult solveNonConformingDiffusion(const NonConformingOptions& opt)
{
    if (opt.coarseCount < 1 || opt.fineCount != 2 * opt.coarseCount)
        cfFatal("nonConforming solver: fineCount must equal 2*coarseCount");
    if (!(opt.diffusivity > 0) || !(opt.tol > 0) || opt.maxIter < 1)
        cfFatal("nonConforming solver: diffusivity, tol and maxIter must be positive");
    BlockSides ls;
    ls.xmin = {"left", "wall"};
    ls.xmax = {"iface", "wall"};
    ls.ymin = {"leftBottom", "symmetry"};
    ls.ymax = {"leftTop", "symmetry"};
    ls.zmin = {"leftFront", "symmetry"};
    ls.zmax = {"leftBack", "symmetry"};
    BlockSides rs;
    rs.xmin = {"iface", "wall"};
    rs.xmax = {"right", "wall"};
    rs.ymin = {"rightBottom", "symmetry"};
    rs.ymax = {"rightTop", "symmetry"};
    rs.zmin = {"rightFront", "symmetry"};
    rs.zmax = {"rightBack", "symmetry"};
    polyMesh left = BlockMesh::create(Vector{0, 0, 0}, Vector{1, 1, 1},
                                      opt.coarseCount, 1, 1, ls);
    polyMesh right = BlockMesh::create(Vector{1, 0, 0}, Vector{2, 1, 1},
                                       opt.fineCount, 2, 1, rs);
    volScalarField Tl(left, "Tl", opt.leftValue);
    volScalarField Tr(right, "Tr", opt.rightValue);
    for (int i = 0; i < left.nCells(); ++i)
        Tl.internalField()[static_cast<std::size_t>(i)] =
            opt.leftValue + (opt.leftValue + opt.rightValue) * 0.0
            + (0.5 * (opt.rightValue - opt.leftValue))
                * ((i + 0.5) / opt.coarseCount);
    for (int i = 0; i < right.nCells(); ++i)
        Tr.internalField()[static_cast<std::size_t>(i)] =
            opt.leftValue + (opt.rightValue - opt.leftValue)
                * (0.5 + 0.5 * (i + 0.5) / opt.fineCount);

    auto sumArea = [](const polyMesh& m, const std::string& pname) {
        double s = 0;
        for (const auto& p : m.patches())
            if (p.name == pname)
                for (label f = p.start; f < p.start + p.size; ++f)
                    s += mag(m.faceSf()[static_cast<std::size_t>(f)]);
        return s;
    };
    const double areaL = sumArea(left, "iface");
    const double areaR = sumArea(right, "iface");
    if (!(areaL > 0) || std::abs(areaL - areaR) > 1e-9 * std::max(areaL, 1.0))
        cfFatal("nonConforming solver: interface areas do not match");

    auto setBoundary = [](volScalarField& T, const polyMesh& m,
                          const std::string& name, double v) {
        T.setPatchValue(m.patchIdByName(name), "fixedValue", v);
    };
    for (const auto& p : left.patches())
        if (p.name != "iface") Tl.setPatchValue(left.patchIdByName(p.name),
            p.name == "left" ? "fixedValue" : "zeroGradient",
            p.name == "left" ? opt.leftValue : 0.0);
    for (const auto& p : right.patches())
        if (p.name != "iface") Tr.setPatchValue(right.patchIdByName(p.name),
            p.name == "right" ? "fixedValue" : "zeroGradient",
            p.name == "right" ? opt.rightValue : 0.0);

    Schemes sc;
    sc.laplacian = "corrected";
    fvMatrix::Controls ctl;
    ctl.tol = 1e-12;
    ctl.maxIter = 5000;
    ctl.nonOrth = 2;
    NonConformingResult out;
    double tb = opt.leftValue;
    for (int it = 1; it <= opt.maxIter; ++it)
    {
        setBoundary(Tl, left, "iface", tb);
        setBoundary(Tr, right, "iface", tb);
        fvMatrix eqL(left, viewOf(Tl), "TlEqn");
        eqL.schemes() = sc;
        fvm::laplacian(eqL, opt.diffusivity, sc.laplacian, -1);
        const SolverReport rl = eqL.solve(ctl);
        if (!rl.converged) cfFatal("nonConforming solver: left diffusion did not converge");
        Tl.internalField() = eqL.solution()[0];
        fvMatrix eqR(right, viewOf(Tr), "TrEqn");
        eqR.schemes() = sc;
        fvm::laplacian(eqR, opt.diffusivity, sc.laplacian, -1);
        const SolverReport rr = eqR.solve(ctl);
        if (!rr.converged) cfFatal("nonConforming solver: right diffusion did not converge");
        Tr.internalField() = eqR.solution()[0];

        // Conservative coarse/fine flux coupling: evaluate the normal
        // diffusive flux on each side from the owner cell to its interface
        // face, then update the shared Dirichlet trace so the two fluxes match.
        auto patchFlux = [&](const polyMesh& m, const volScalarField& T,
                             const std::string& pname) {
            double flux = 0.0;
            for (const auto& p : m.patches())
                if (p.name == pname)
                    for (label f = p.start; f < p.start + p.size; ++f)
                    {
                        const std::size_t u = static_cast<std::size_t>(f);
                        const label c = m.owner()[u];
                        const Vector sf = m.faceSf()[u];
                        const double A = mag(sf);
                        const Vector n = A > 0 ? sf / A : Vector{1, 0, 0};
                        const double dist = std::max(
                            dot(m.faceCentres()[u]
                                - m.cellCentres()[static_cast<std::size_t>(c)], n), 1e-12);
                        flux += -opt.diffusivity * A
                                * (T.faceValue(f) - T.internalField()[static_cast<std::size_t>(c)])
                                / dist;
                    }
            return flux;
        };
        double fluxL = patchFlux(left, Tl, "iface");
        double fluxR = patchFlux(right, Tr, "iface");
        // Positive coarse x-flux enters the interface from the left; its
        // outward normal on the left patch points +x so fluxL>0 means flow
        // into the interface. On the right patch the outward normal points -x;
        // continuity means fluxL + fluxR = 0 for a positive normal convention.
        const double imbalance = fluxL + fluxR;
        const double scale = std::max({std::abs(fluxL), std::abs(fluxR), 1e-30});
        const double residual = std::abs(imbalance) / scale;
        double fineMean = 0.0, coarseMean = 0.0;
        for (const auto& p : left.patches())
            if (p.name == "iface")
                for (label f = p.start; f < p.start + p.size; ++f)
                    coarseMean += mag(left.faceSf()[static_cast<std::size_t>(f)]) * Tl.faceValue(f);
        coarseMean /= areaL;
        for (const auto& p : right.patches())
            if (p.name == "iface")
                for (label f = p.start; f < p.start + p.size; ++f)
                    fineMean += mag(right.faceSf()[static_cast<std::size_t>(f)]) * Tr.faceValue(f);
        fineMean /= areaR;
        out.iterations = it;
        out.interfaceJump = std::abs(coarseMean - fineMean);
        out.fluxLeft = fluxL;
        out.fluxRight = fluxR;
        out.fluxResidual = residual;
        if (residual <= opt.tol)
        {
            out.converged = true;
            break;
        }
        const double dxL = 1.0 / static_cast<double>(opt.coarseCount);
        const double dxR = 1.0 / static_cast<double>(opt.fineCount);
        const double G = opt.diffusivity * areaL * (1.0 / dxL + 1.0 / dxR);
        tb += imbalance / std::max(G, 1e-30);
    }
    const std::size_t nc = static_cast<std::size_t>(left.nCells());
    const std::size_t nf = static_cast<std::size_t>(right.nCells());
    out.coarse.assign(nc, 0.0);
    out.fine.assign(nf, 0.0);
    for (std::size_t i = 0; i < nc; ++i) out.coarse[i] = Tl.internalField()[i];
    for (std::size_t i = 0; i < nf; ++i) out.fine[i] = Tr.internalField()[i];
    return out;
}
} // namespace cf
