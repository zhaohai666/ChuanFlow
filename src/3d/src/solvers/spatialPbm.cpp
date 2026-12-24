#include "cf/fvm/SpatialPbm.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/FvMatrix.h"

namespace cf
{

SpatialPbmConfig spatialPbmFromCase(const Dictionary& caseDict)
{
    SpatialPbmConfig c;
    if (!caseDict.has("pbmTransport")) return c;
    c.enabled = true;
    const Dictionary& d = caseDict.getDict("pbmTransport");
    for (const std::string& k : d.keys())
        if (k != "diffusivity" && k != "d0" && k != "alpha0" && k != "J"
            && k != "breakage" && k != "nFrag" && k != "dt" && k != "steps"
            && k != "inletPatch" && k != "inletValue")
            cfFatal("pbmTransport: unknown key '" + k + "'");
    c.diffusivity = d.getScalarOr("diffusivity", c.diffusivity);
    c.d0 = d.getScalarOr("d0", c.d0);
    c.alpha0 = d.getScalarOr("alpha0", c.alpha0);
    c.J = d.getScalarOr("J", c.J);
    c.breakage = d.getScalarOr("breakage", c.breakage);
    c.nFrag = d.getScalarOr("nFrag", c.nFrag);
    c.dt = d.getScalarOr("dt", c.dt);
    c.steps = static_cast<int>(d.getScalarOr("steps", c.steps));
    if (d.has("inletPatch")) c.inletPatch = d.getWord("inletPatch");
    if (d.has("inletValue")) c.inletValue = d.getScalar("inletValue");
    if (!(c.diffusivity >= 0) || !(c.d0 > 0) || !(c.alpha0 >= 0 && c.alpha0 <= 1)
        || !(c.J >= 0) || !(c.breakage >= 0) || !(c.nFrag >= 1)
        || !(c.dt > 0) || c.steps < 1)
        cfFatal("pbmTransport: invalid constant (D>=0, d0>0, alpha0 in [0,1], "
                "J/b>=0, nFrag>=1, dt>0, steps>=1)");
    return c;
}

SpatialPbmResult solveSpatialPbm(const polyMesh& mesh,
                                 const surfaceScalarField& phi,
                                 const SpatialPbmConfig& cfg)
{
    SpatialPbmResult out;
    if (!cfg.enabled) return out;
    const scalar pi = 3.14159265358979323846;
    const scalar vp = pi * cfg.d0 * cfg.d0 * cfg.d0 / 6.0;
    const scalar f2 = 1.0 - 1.0 / cfg.nFrag;
    const scalar f3 = 1.0 - 1.0 / (cfg.nFrag * cfg.nFrag);
    const std::size_t nC = static_cast<std::size_t>(mesh.nCells());
    const std::vector<scalar> init = {cfg.alpha0 / vp, cfg.alpha0,
                                      cfg.alpha0 * vp, cfg.alpha0 * vp * vp};
    out.moments.clear();
    for (int k = 0; k < 4; ++k) out.moments.emplace_back(nC, init[static_cast<std::size_t>(k)]);
    auto setBc = [&](std::vector<volScalarField>& f)
    {
        for (int k = 0; k < 4; ++k)
        {
            f[static_cast<std::size_t>(k)].setPatchValue(0, "zeroGradient", 0.0);
            for (const auto& p : mesh.patches())
                f[static_cast<std::size_t>(k)].setPatchValue(
                    mesh.patchIdByName(p.name), "zeroGradient", 0.0);
        }
        if (!cfg.inletPatch.empty())
        {
            const label pid = mesh.patchIdByName(cfg.inletPatch);
            if (pid < 0) cfFatal("pbmTransport: inletPatch '" + cfg.inletPatch + "' not found");
            const scalar a = cfg.inletValue >= 0 ? std::min(cfg.inletValue, 1.0) : cfg.alpha0;
            const scalar vals[4] = {a / vp, a, a * vp, a * vp * vp};
            for (int k = 0; k < 4; ++k)
                f[static_cast<std::size_t>(k)].setPatchValue(pid, "fixedValue", vals[k]);
        }
    };
    std::vector<volScalarField> M;
    M.reserve(4);
    for (int k = 0; k < 4; ++k)
        M.emplace_back(mesh, "M" + std::to_string(k), init[static_cast<std::size_t>(k)]);
    setBc(M);
    const auto& vol = mesh.cellVolumes();
    auto integrate = [&](const volScalarField& f)
    {
        scalar s = 0;
        for (std::size_t c = 0; c < nC; ++c) s += f.internalField()[c] * vol[c];
        return s;
    };
    out.massInitial = integrate(M[1]);
    Schemes sc;
    sc.div = "upwind";
    sc.laplacian = "corrected";
    fvMatrix::Controls ctl;
    ctl.tol = 1e-10;
    ctl.maxIter = 2000;
    ctl.nonOrth = 2;

    for (int step = 0; step < cfg.steps; ++step)
    {
        std::vector<Field<scalar>> old(4);
        for (int k = 0; k < 4; ++k) old[static_cast<std::size_t>(k)] = M[static_cast<std::size_t>(k)].internalField();
        for (int k = 0; k < 4; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            fvMatrix eq(mesh, viewOf(M[ku]), "M" + std::to_string(k) + "Eqn");
            eq.schemes() = sc;
            fvm::ddt(eq, old[ku], cfg.dt);
            fvm::div(eq, phi.values(), "upwind");
            if (cfg.diffusivity > 0)
                fvm::laplacian(eq, cfg.diffusivity, "corrected", -1);
            // source from the closure, evaluated on the old moment level
            for (std::size_t c = 0; c < nC; ++c)
            {
                const scalar m0 = old[0][c];
                scalar src = 0;
                if (k == 0) src = cfg.J + (cfg.nFrag - 1.0) * cfg.breakage * m0;
                else if (k == 1) src = cfg.J * vp;
                else if (k == 2) src = cfg.J * vp * vp - f2 * cfg.breakage * vp * vp * m0;
                else src = cfg.J * vp * vp * vp - f3 * cfg.breakage * vp * vp * vp * m0;
                eq.addRhs(static_cast<label>(c), 0, src * vol[c] * cfg.dt);
            }
            const SolverReport rep = eq.solve(ctl);
            if (!rep.converged) cfFatal("pbmTransport: moment " + std::to_string(k) + " did not converge");
            M[ku].internalField() = eq.solution()[0];
        }
    }
    out.moments.resize(4);
    for (int k = 0; k < 4; ++k) out.moments[static_cast<std::size_t>(k)] = M[static_cast<std::size_t>(k)].internalField();
    out.volumeIntegralM0 = integrate(M[0]);
    out.volumeIntegralM1 = integrate(M[1]);
    out.massFinal = out.volumeIntegralM1;
    out.massError = std::abs(out.massFinal - out.massInitial);
    out.valid = std::isfinite(out.massFinal);
    return out;
}

} // namespace cf
