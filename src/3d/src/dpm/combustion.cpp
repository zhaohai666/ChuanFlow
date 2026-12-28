#include <cmath>
#include <limits>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/Combustion.h"

namespace cf
{

scalar arrheniusRate(scalar preExp, scalar activationE, scalar gasConstant, scalar T)
{
    if (!(T > 0) || !(gasConstant > 0))
        cfFatal("combustion: Arrhenius needs positive T and gas constant");
    if (activationE == 0) return preExp;
    return preExp * std::exp(-activationE / (gasConstant * T));
}

scalar CombustionConfig::rateConstant() const
{
    return arrheniusRate(preExp, activationE, gasConstant, temperature);
}

void CombustionThermalConfig::validate() const
{
    if (!enabled) return;
    if (!std::isfinite(rho) || !(rho > 0))
        cfFatal("combustion: thermal rho must be finite and positive (kg/m3)");
    if (!std::isfinite(cp) || !(cp > 0))
        cfFatal("combustion: thermal cp must be finite and positive (J/kg/K)");
    if (!std::isfinite(conductivity) || conductivity < 0)
        cfFatal("combustion: thermal conductivity must be finite and nonnegative (W/m/K)");
    if (!std::isfinite(heatRelease) || heatRelease < 0)
        cfFatal("combustion: thermal heatRelease must be finite and nonnegative (J/kg)");
}

void CombustionConfig::validate() const
{
    if (!std::isfinite(diffusivity) || !(diffusivity > 0))
        cfFatal("combustion: diffusivity must be finite and positive (m2/s)");
    if (!std::isfinite(preExp) || !(preExp > 0))
        cfFatal("combustion: preExp A must be finite and positive (1/s)");
    if (!std::isfinite(activationE) || activationE < 0)
        cfFatal("combustion: activationE Ea cannot be negative (J/mol)");
    if (!std::isfinite(gasConstant) || !(gasConstant > 0))
        cfFatal("combustion: gasConstant R must be finite and positive");
    if (!std::isfinite(temperature) || !(temperature > 0))
        cfFatal("combustion: temperature must be a finite positive field (K)");
    if (!std::isfinite(stoich) || !(stoich > 0))
        cfFatal("combustion: stoich s must be finite and positive");
    if (fixedOxidiser >= 0 && (!std::isfinite(fixedOxidiser) || fixedOxidiser > 1))
        cfFatal("combustion: fixedOxidiser must be in [0,1]");
    if (model != "steady" && model != "edc" && model != "flamelet" && model != "detailed")
        cfFatal("combustion: unknown model '" + model + "' (steady | edc | flamelet | detailed)");
    if (model == "edc")
    {
        if (!(edcCxi > 0) || !(edcCtau > 0) || !(edcK > 0) || !(edcEpsilon > 0)
            || !std::isfinite(edcCxi + edcCtau + edcK + edcEpsilon))
            cfFatal("combustion: edc needs positive finite Cxi, Ctau, edcK and edcEpsilon");
        if (thermal.enabled)
            cfFatal("combustion: edc model does not support thermal{} coupling");
    }
    if (model == "flamelet")
    {
        if (!(flameletWidth > 0) || !(flameletZVar > 0))
            cfFatal("combustion: flamelet needs positive zVar and width");
        if (flameletZSt >= 0 && (!(flameletZSt > 0) || !(flameletZSt < 1)))
            cfFatal("combustion: flamelet zSt must be in (0,1) or negative to derive");
        if (thermal.enabled)
            cfFatal("combustion: flamelet model does not support thermal{} coupling");
    }
    if (model == "detailed" && thermal.enabled)
        cfFatal("combustion: detailed model uses fixed temperature (thermal{} not supported)");
    if (!std::isfinite(fuelInlet) || fuelInlet < 0 || fuelInlet > 1)
        cfFatal("combustion: fuelInlet must be in [0,1]");
    if (!std::isfinite(oxInlet) || oxInlet < 0 || oxInlet > 1)
        cfFatal("combustion: oxInlet must be in [0,1]");
    thermal.validate();
}

CombustionConfig readCombustionConfig(const Dictionary& caseDict)
{
    CombustionConfig cfg;
    if (!caseDict.has("combustion")) return cfg;
    const Dictionary& cd = caseDict.getDict("combustion");
    cfg.enabled = true;
    cfg.diffusivity = cd.getScalarOr("diffusivity", 0.0);
    cfg.preExp = cd.getScalarOr("preExp", 0.0);
    cfg.activationE = cd.getScalarOr("activationE", 0.0);
    cfg.gasConstant = cd.getScalarOr("gasConstant", 8.314462618);
    cfg.temperature = cd.getScalarOr("temperature", 0.0);
    cfg.stoich = cd.getScalarOr("stoich", 1.0);
    cfg.fixedOxidiser = cd.getScalarOr("fixedOxidiser", -1.0);
    cfg.model = cd.getWordOr("model", cfg.model);
    cfg.fuelInlet = cd.getScalarOr("fuelInlet", 0.0);
    cfg.oxInlet = cd.getScalarOr("oxInlet", 0.0);
    cfg.edcCxi = cd.getScalarOr("edcCxi", cfg.edcCxi);
    cfg.edcCtau = cd.getScalarOr("edcCtau", cfg.edcCtau);
    cfg.edcK = cd.getScalarOr("edcK", cfg.edcK);
    cfg.edcEpsilon = cd.getScalarOr("edcEpsilon", cfg.edcEpsilon);
    cfg.flameletZSt = cd.getScalarOr("zSt", cfg.flameletZSt);
    cfg.flameletZVar = cd.getScalarOr("zVar", cfg.flameletZVar);
    cfg.flameletWidth = cd.getScalarOr("flameletWidth", cfg.flameletWidth);
    if (cd.has("thermal"))
    {
        const Dictionary& td = cd.getDict("thermal");
        for (const auto& key : td.keys())
            if (key != "rho" && key != "cp" && key != "conductivity"
                && key != "heatRelease")
                cfFatal("combustion: thermal declares unknown key '" + key + "'");
        cfg.thermal.enabled = true;
        cfg.thermal.rho = td.getScalarOr("rho", 0.0);
        cfg.thermal.cp = td.getScalarOr("cp", 0.0);
        cfg.thermal.conductivity = td.getScalarOr("conductivity", 0.0);
        cfg.thermal.heatRelease = td.getScalarOr("heatRelease", 0.0);
        if (!td.has("rho")) cfFatal("combustion: thermal needs rho");
        if (!td.has("cp")) cfFatal("combustion: thermal needs cp");
        if (!td.has("heatRelease")) cfFatal("combustion: thermal needs heatRelease");
    }
    cfg.validate();
    return cfg;
}

namespace
{

/// Assemble and solve one linear species equation:
///   div(phi Y) - div(D grad Y) + Sp Y = rhs_explicit   (all on lhs = 0 form).
/// `Sp` is per-cell reaction coefficient (already includes volume scaling),
/// `rhs` is the explicit part with volume. Returns the iteration count.
int solveSpecies(fvMatrix& eqn, const polyMesh& mesh, volScalarField& Y,
                 const surfaceScalarField& phi, const Schemes& schemes,
                 scalar D, const Field<scalar>& Sp,
                 const Field<scalar>& rhsExplicit)
{
    eqn.schemes() = schemes;
    eqn.schemes().relaxation = 1.0;
    fvm::div(eqn, phi.values(), schemes.div);
    fvm::laplacian(eqn, D, schemes.laplacian, -1);
    fvm::sp(eqn, Sp, +1);
    const label nC = mesh.nCells();
    for (label c = 0; c < nC; ++c)
        eqn.addRhs(c, 0, rhsExplicit[static_cast<std::size_t>(c)]);
    const SolverReport rep = eqn.solve(fvMatrix::Controls{1e-12, 20000, 2, "", nullptr});
    Y.internalField() = eqn.solution()[0];
    if (!rep.converged)
        cfFatal("combustion: species solve did not converge ("
                + std::to_string(rep.iterations) + " iters, residual "
                + std::to_string(rep.finalResidual) + ")");
    return rep.iterations;
}

} // namespace

namespace
{

CombustionResult solveCombustionWithK(const polyMesh& mesh,
                                      const surfaceScalarField& phi,
                                      volScalarField& Yf, volScalarField& Yo,
                                      const CombustionConfig& cfg,
                                      const Schemes& schemes, bool fixedOxidiser,
                                      const Field<scalar>& kField)
{
    cfg.validate();
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    const scalar D = cfg.diffusivity;
    const scalar s = cfg.stoich;

    CombustionResult out;
    out.Yf.assign(nC, 0.0);
    out.Yo.assign(nC, 0.0);
    out.reactionRate.assign(nC, 0.0);

    // Yf / Yo arrive with their patch BCs set by the app.
    const Field<scalar> zero(static_cast<std::size_t>(nC), 0.0);
    Field<scalar> spF(static_cast<std::size_t>(nC), 0.0);
    Field<scalar> rhsF(static_cast<std::size_t>(nC), 0.0);
    Field<scalar> spO(static_cast<std::size_t>(nC), 0.0);
    Field<scalar> rhsO(static_cast<std::size_t>(nC), 0.0);

    if (fixedOxidiser)
    {
        const scalar yo = cfg.fixedOxidiser;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            spF[u] = kField[u] * yo * vol[u];
        }
        fvMatrix eqnF(mesh, viewOf(Yf), "YfEqn");
        out.fuelIters = solveSpecies(eqnF, mesh, Yf, phi, schemes, D, spF, zero);
        out.Yf = Yf.internalField();
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            out.Yo[u] = yo;
            out.reactionRate[u] = kField[u] * out.Yf[u] * yo;
        }
    }
    else
    {
        // Picard: freeze Yo in the fuel equation and Yf in the oxidiser
        // equation, solving each linear system in turn until both settle.
        Field<scalar> yf(static_cast<std::size_t>(nC), 0.5 * cfg.fuelInlet);
        Field<scalar> yo(static_cast<std::size_t>(nC), 0.5 * cfg.oxInlet);
        scalar lastResidual = std::numeric_limits<scalar>::infinity();
        const int maxOuter = 100;
        int used = 0;
        for (int outer = 1; outer <= maxOuter; ++outer)
        {
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                spF[u] = kField[u] * yo[u] * vol[u];
                spO[u] = s * kField[u] * yf[u] * vol[u];
            }
            fvMatrix eqnF(mesh, viewOf(Yf), "YfEqn");
            fvMatrix eqnO(mesh, viewOf(Yo), "YoEqn");
            out.fuelIters = solveSpecies(eqnF, mesh, Yf, phi, schemes, D, spF, zero);
            out.oxIters = solveSpecies(eqnO, mesh, Yo, phi, schemes, D, spO, zero);
            const Field<scalar>& nf = Yf.internalField();
            const Field<scalar>& no = Yo.internalField();
            scalar delta = 0, scale = 0;
            for (std::size_t u = 0; u < nf.size(); ++u)
            {
                delta = std::max(delta, std::abs(nf[u] - yf[u]));
                delta = std::max(delta, std::abs(no[u] - yo[u]));
                scale = std::max(scale, std::abs(nf[u]));
                scale = std::max(scale, std::abs(no[u]));
            }
            lastResidual = delta / std::max(scale, 1e-30);
            yf = nf;
            yo = no;
            used = outer;
            if (lastResidual <= 1e-9) break;
        }
        if (used >= maxOuter)
            cfFatal("combustion: coupled species Picard did not converge in "
                    + std::to_string(maxOuter) + " sweeps (residual "
                    + std::to_string(lastResidual) + ")");
        out.Yf = yf;
        out.Yo = yo;
    }

    // Conservation diagnostic: integrate the reaction sink over the domain.
    out.fuelConsumed = 0;
    out.oxConsumed = 0;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        out.reactionRate[u] = kField[u] * out.Yf[u] * out.Yo[u];
        out.fuelConsumed += vol[u] * out.reactionRate[u];
        out.oxConsumed += s * vol[u] * out.reactionRate[u];
    }
    out.solved = true;
    return out;
}

} // namespace

CombustionResult solveCombustion(const polyMesh& mesh, const surfaceScalarField& phi,
                                 volScalarField& Yf, volScalarField& Yo,
                                 const CombustionConfig& cfg, const Schemes& schemes,
                                 bool fixedOxidiser)
{
    cfg.validate();
    const std::size_t nC = static_cast<std::size_t>(mesh.nCells());
    Field<scalar> kField(nC, cfg.rateConstant());
    CombustionResult out;
    if (cfg.model == "steady")
    {
        out = solveCombustionWithK(mesh, phi, Yf, Yo, cfg, schemes, fixedOxidiser, kField);
        return out;
    }
    if (cfg.model == "edc")
    {
        const scalar nu = 1.0; // kinematic EDC scaling consistent with the 0D kernel
        const scalar tauStar = cfg.edcCtau * std::sqrt(nu / cfg.edcEpsilon);
        const scalar gammaStar = cfg.edcCxi
            * std::pow(nu * cfg.edcEpsilon / (cfg.edcK * cfg.edcK), 0.25);
        const scalar gammaFine = gammaStar / (1.0 + gammaStar);
        (void)tauStar;
        for (std::size_t c = 0; c < nC; ++c)
            kField[c] = gammaFine * cfg.rateConstant();
        out = solveCombustionWithK(mesh, phi, Yf, Yo, cfg, schemes, fixedOxidiser, kField);
        out.edcGammaFine = gammaFine;
        return out;
    }
    if (cfg.model == "flamelet")
    {
        // Solve the mixture fraction Z, then weight the Arrhenius rate by the
        // beta-PDF value at the stoichiometric surface.
        volScalarField Z(mesh, "Z", 0.0);
        for (const polyMesh::Patch& pa : mesh.patches())
        {
            const label id = mesh.patchIdByName(pa.name);
            scalar zv = 0.0;
            std::string bc = "zeroGradient";
            if (Yf.patchBcType(id) == "fixedValue")
            {
                bc = "fixedValue";
                zv = Yf.patchValue(id) > 0.0 ? 1.0 : 0.0;
            }
            Z.setPatchValue(id, bc, zv);
        }
        Z.internalField().assign(nC, 0.0);
        const Field<scalar> zeroSp(nC, 0.0), zeroRhs(nC, 0.0);
        fvMatrix eqnZ(mesh, viewOf(Z), "ZEqn");
        const int zIters = solveSpecies(eqnZ, mesh, Z, phi, schemes, cfg.diffusivity,
                                        zeroSp, zeroRhs);
        const Field<scalar>& zf = Z.internalField();
        const scalar zSt = cfg.flameletZSt > 0 ? cfg.flameletZSt
                                               : cfg.stoich / (1.0 + cfg.stoich);
        Field<scalar> pdf(nC, 0.0);
        for (std::size_t c = 0; c < nC; ++c)
        {
            const scalar zm = std::min(std::max(zf[c], 1e-6), 1.0 - 1e-6);
            const scalar maxVar = zm * (1.0 - zm);
            const scalar zv = std::min(std::max(cfg.flameletZVar, 1e-8), 0.95 * maxVar);
            const scalar s = std::max(maxVar / zv - 1.0, 1.0);
            const scalar a = zm * s, b = (1.0 - zm) * s;
            const scalar logBeta = std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
            const scalar p = std::exp((a - 1.0) * std::log(zSt)
                                      + (b - 1.0) * std::log(1.0 - zSt) - logBeta);
            pdf[c] = std::isfinite(p) ? p : 0.0;
            kField[c] = cfg.rateConstant() * pdf[c] * cfg.flameletWidth;
        }
        out = solveCombustionWithK(mesh, phi, Yf, Yo, cfg, schemes, fixedOxidiser, kField);
        out.Z = zf;
        out.pdfAtSt = pdf;
        (void)zIters;
        return out;
    }
    cfFatal("combustion: model detailed must use solveCombustionDetailed3D");
    return out;
}

CombustionResult solveCombustionDetailed3D(const polyMesh& mesh,
                                           const surfaceScalarField& phi,
                                           volScalarField& Yf,
                                           volScalarField& Yr,
                                           const CombustionConfig& cfg,
                                           const DetailedChemistryConfig& detailed,
                                           const Schemes& schemes)
{
    cfg.validate();
    detailed.validate();
    if (!detailed.enabled)
        cfFatal("combustion: detailed model needs detailedChemistry{}");
    const label nC = mesh.nCells();
    const std::size_t n = static_cast<std::size_t>(nC);
    const auto& vol = mesh.cellVolumes();
    const scalar D = cfg.diffusivity;
    CombustionResult out;
    out.Yf.assign(n, 0.0);
    out.Yo.assign(n, 0.0);
    out.Yr.assign(n, std::max(detailed.Yr0, 1e-8));
    out.reactionRate.assign(n, 0.0);
    Yf.internalField().assign(n, 0.5 * cfg.fuelInlet);
    Yr.internalField().assign(n, std::max(detailed.Yr0, 1e-8));
    const Field<scalar> zero(n, 0.0);
    scalar last = 1.0;
    int used = 0;
    for (int outer = 1; outer <= 300; ++outer)
    {
        const Field<scalar> yfOld = Yf.internalField();
        const Field<scalar> yrOld = Yr.internalField();
        Field<scalar> spF(n, 0.0), rhsF(n, 0.0), spR(n, 0.0), rhsR(n, 0.0);
        for (std::size_t c = 0; c < n; ++c)
        {
            const scalar T = cfg.temperature;
            const scalar a1 = detailedArrhenius(detailed.A1, detailed.E1,
                                                detailed.gasConstant, T);
            const scalar a2 = detailedArrhenius(detailed.A2, detailed.E2,
                                                detailed.gasConstant, T);
            const scalar k1 = a1 * std::max(yfOld[c], 0.0);
            const scalar r1 = a1 * std::max(yfOld[c], 0.0) * std::max(yrOld[c], 0.0);
            spF[c] = vol[c] * a1 * std::max(yrOld[c], 0.0);
            spR[c] = vol[c] * a2;
            rhsR[c] = vol[c] * r1;
            (void)k1;
        }
        fvMatrix eqnF(mesh, viewOf(Yf), "YfEqn");
        fvMatrix eqnR(mesh, viewOf(Yr), "YrEqn");
        out.fuelIters = solveSpecies(eqnF, mesh, Yf, phi, schemes, D, spF, zero);
        out.oxIters = solveSpecies(eqnR, mesh, Yr, phi, schemes, D, spR, rhsR);
        const Field<scalar> yfRaw = Yf.internalField();
        const Field<scalar> yrRaw = Yr.internalField();
        scalar delta = 0, scale = 0;
        const scalar rl = 0.5;
        for (std::size_t c = 0; c < n; ++c)
        {
            const scalar yfNew = yfOld[c] + rl * (yfRaw[c] - yfOld[c]);
            const scalar yrNew = yrOld[c] + rl * (yrRaw[c] - yrOld[c]);
            Yf.internalField()[c] = std::min(std::max(yfNew, 0.0), 1.0);
            Yr.internalField()[c] = std::min(std::max(yrNew, 0.0), 1.0);
            delta = std::max(delta, std::abs(Yf.internalField()[c] - yfOld[c]));
            delta = std::max(delta, std::abs(Yr.internalField()[c] - yrOld[c]));
            scale = std::max(scale, std::max(std::abs(Yf.internalField()[c]),
                                             std::abs(Yr.internalField()[c])));
        }
        last = delta / std::max(scale, 1e-30);
        used = outer;
        if (used >= 30 && last <= 1e-5) break;
    }
    if (used >= 300 && last > 1e-5)
        cfFatal("combustion: detailed species Picard did not converge (residual "
                + std::to_string(last) + ")");
    out.Yf = Yf.internalField();
    out.Yr = Yr.internalField();
    for (std::size_t c = 0; c < n; ++c)
    {
        const scalar a1 = detailedArrhenius(detailed.A1, detailed.E1,
                                            detailed.gasConstant, cfg.temperature);
        const scalar a2 = detailedArrhenius(detailed.A2, detailed.E2,
                                            detailed.gasConstant, cfg.temperature);
        const scalar r1 = a1 * std::max(out.Yf[c], 0.0) * std::max(out.Yr[c], 0.0);
        const scalar r2 = a2 * std::max(out.Yr[c], 0.0);
        out.reactionRate[c] = r1;
        out.fuelConsumed += vol[c] * r1;
        out.oxConsumed += vol[c] * r2;
    }
    out.solved = true;
    return out;
}

CombustionResult solveCombustionThermal(const polyMesh& mesh,
                                        const surfaceScalarField& phi,
                                        volScalarField& Yf, volScalarField& Yo,
                                        volScalarField& T,
                                        const CombustionConfig& cfg,
                                        const Schemes& schemes, bool fixedOxidiser,
                                        CombustionThermalResult& thermalOut)
{
    cfg.validate();
    if (!cfg.thermal.enabled)
        cfFatal("combustion: solveCombustionThermal needs thermal{} enabled");
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    const scalar alpha = cfg.thermal.conductivity / (cfg.thermal.rho * cfg.thermal.cp);
    const scalar sourcePerRate = cfg.thermal.heatRelease / cfg.thermal.cp;

    Field<scalar> Twork = T.internalField();
    Field<scalar> kField(static_cast<std::size_t>(nC), 0.0);
    Field<scalar> source(static_cast<std::size_t>(nC), 0.0);
    Field<scalar> rhs(static_cast<std::size_t>(nC), 0.0);
    CombustionResult res;
    const int maxOuter = 200;
    scalar rel = std::numeric_limits<scalar>::infinity();
    int used = 0;
    for (int outer = 1; outer <= maxOuter; ++outer)
    {
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            kField[u] = arrheniusRate(cfg.preExp, cfg.activationE,
                                      cfg.gasConstant, Twork[u]);
        }
        res = solveCombustionWithK(mesh, phi, Yf, Yo, cfg, schemes,
                                   fixedOxidiser, kField);
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            source[u] = sourcePerRate * res.reactionRate[u];
            rhs[u] = source[u] * vol[u];
        }
        volScalarField Tsolve = T;
        Tsolve.internalField() = Twork;
        fvMatrix eqnT(mesh, viewOf(Tsolve), "TEqn");
        eqnT.schemes() = schemes;
        eqnT.schemes().relaxation = 1.0;
        fvm::div(eqnT, phi.values(), schemes.div);
        fvm::laplacian(eqnT, alpha, schemes.laplacian, -1);
        for (label c = 0; c < nC; ++c)
            eqnT.addRhs(c, 0, rhs[static_cast<std::size_t>(c)]);
        const SolverReport rep = eqnT.solve(fvMatrix::Controls{1e-12, 20000, 2, "", nullptr});
        if (!rep.converged)
            cfFatal("combustion: thermal energy solve did not converge ("
                    + std::to_string(rep.iterations) + " iters, residual "
                    + std::to_string(rep.finalResidual) + ")");
        const Field<scalar> Tnew = eqnT.solution()[0];
        scalar deltaT = 0, scaleT = 0;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            deltaT = std::max(deltaT, std::abs(Tnew[u] - Twork[u]));
            scaleT = std::max(scaleT, std::abs(Tnew[u]));
            // damped update; fixed point is unchanged
            Twork[u] = 0.5 * Twork[u] + 0.5 * Tnew[u];
        }
        rel = deltaT / std::max(scaleT, 1e-30);
        used = outer;
        if (rel <= 1e-9) break;
    }
    if (used >= maxOuter)
        cfFatal("combustion: thermal Picard did not converge in "
                + std::to_string(maxOuter) + " sweeps (residual "
                + std::to_string(rel) + ")");
    T.internalField() = Twork;
    // Final consistent evaluation at the converged T.
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        kField[u] = arrheniusRate(cfg.preExp, cfg.activationE,
                                  cfg.gasConstant, Twork[u]);
    }
    res = solveCombustionWithK(mesh, phi, Yf, Yo, cfg, schemes,
                               fixedOxidiser, kField);
    thermalOut = CombustionThermalResult();
    thermalOut.T = Twork;
    thermalOut.source.assign(static_cast<std::size_t>(nC), 0.0);
    thermalOut.alpha = alpha;
    thermalOut.iterations = used;
    thermalOut.converged = true;
    thermalOut.residual = rel;
    thermalOut.Tmin = thermalOut.Tmax = Twork[0];
    thermalOut.Tmean = 0;
    thermalOut.sourceTotal = 0;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        thermalOut.source[u] = sourcePerRate * res.reactionRate[u];
        thermalOut.Tmin = std::min(thermalOut.Tmin, thermalOut.T[u]);
        thermalOut.Tmax = std::max(thermalOut.Tmax, thermalOut.T[u]);
        thermalOut.Tmean += thermalOut.T[u] * vol[u];
        thermalOut.sourceTotal += thermalOut.source[u] * vol[u];
    }
    scalar totalV = 0;
    for (const scalar v : vol) totalV += v;
    thermalOut.Tmean /= totalV;
    return res;
}

} // namespace cf
