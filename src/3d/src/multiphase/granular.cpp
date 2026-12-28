// 5.665 (P1): the N-phase granular Euler-Euler kernel. See Granular.h for the
// physics derivation and the declared boundaries. Built entirely on the
// project's own FVM operator layer and the shared pressure-correction helpers,
// mirroring the two-fluid EulerEuler coupling generalized to N solid phases.
#include "cf/multiphase/Granular.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PressureCorrection.h"
#include "cf/multiphase/VoF.h"

namespace cf::granular
{

namespace
{
constexpr scalar kPi = 3.14159265358979323846;
constexpr scalar alphaFloor = 1e-12;
} // namespace

scalar sphereCd(scalar reynolds)
{
    if (!(reynolds > 0))
        cfFatal("granular: particle Reynolds number must be positive");
    if (reynolds <= 1000.0)
        return (24.0 / reynolds) * (1.0 + 0.15 * std::pow(reynolds, 0.687));
    return 0.44;
}

scalar gidaspowDrag(scalar alphaF, scalar alphaS, scalar rhoF, scalar muF,
                    scalar diameter, scalar slip)
{
    if (!(alphaS > 0) || !(slip > 0)) return 0.0;
    if (!(alphaF > 0))
        cfFatal("granular gidaspow: carrier fraction must be positive");
    if (alphaF >= 0.8)
    {
        // Wen-Yu dilute branch with the Richardson-Zaki voidage exponent.
        const scalar re = rhoF * alphaF * slip * diameter / muF;
        const scalar cd = sphereCd(re);
        return 0.75 * cd * rhoF * alphaS * slip / diameter
               * std::pow(alphaF, -2.65);
    }
    // Ergun dense branch.
    return 150.0 * alphaS * alphaS * muF / (alphaF * diameter * diameter)
           + 1.75 * alphaS * rhoF * slip / diameter;
}

scalar syamlalDrag(scalar alphaF, scalar alphaS, scalar rhoF, scalar muF,
                   scalar diameter, scalar slip)
{
    if (!(alphaS > 0) || !(slip > 0)) return 0.0;
    if (!(alphaF > 0))
        cfFatal("granular syamlal: carrier fraction must be positive");
    const scalar re = rhoF * slip * diameter / muF;
    const scalar A = std::pow(alphaF, 4.14);
    const scalar B = alphaF <= 0.85 ? 0.8 * std::pow(alphaF, 1.28)
                                    : std::pow(alphaF, 2.65);
    const scalar t = 0.06 * re;
    const scalar vr =
        0.5 * (A - t + std::sqrt(t * t + 0.12 * re * (2.0 * B - A) + A * A));
    if (!(vr > 0))
        cfFatal("granular syamlal: terminal-velocity ratio must be positive");
    const scalar reVr = re / vr;
    const scalar cd = std::pow(0.63 + 4.8 / std::sqrt(reVr), 2);
    return 0.75 * alphaS * rhoF * slip * cd / (diameter * vr * vr);
}

scalar radialDistribution(scalar alphaS)
{
    if (!(alphaS >= 0) || !(alphaS < 1))
        cfFatal("granular: solids fraction must lie in [0,1) for g0");
    const scalar om = 1.0 - alphaS;
    return (2.0 - alphaS) / (2.0 * om * om * om);
}

scalar solidsPressure(scalar alphaS, scalar rhoS, scalar theta,
                      scalar restitution, scalar g0)
{
    return alphaS * rhoS * theta
           * (1.0 + 2.0 * (1.0 + restitution) * alphaS * g0);
}

scalar solidsViscosity(scalar alphaS, scalar rhoS, scalar diameter,
                       scalar theta, scalar restitution, scalar g0)
{
    const scalar sqrtTheta = std::sqrt(std::max(theta, 0.0));
    const scalar opE = 1.0 + restitution;
    const scalar bracket = 1.0 + 0.8 * opE * alphaS * g0;
    const scalar muKin =
        (10.0 * rhoS * diameter * std::sqrt(kPi) * sqrtTheta)
        / (96.0 * opE * g0) * bracket * bracket;
    const scalar muCol =
        0.8 * alphaS * alphaS * rhoS * diameter * g0 * opE
        * sqrtTheta / std::sqrt(kPi);
    return muKin + muCol;
}

scalar granularDissipation(scalar alphaS, scalar rhoS, scalar diameter,
                           scalar theta, scalar restitution, scalar g0)
{
    const scalar sqrtTheta = std::sqrt(std::max(theta, 0.0));
    return 12.0 * (1.0 - restitution * restitution) * g0
           / (diameter * std::sqrt(kPi)) * rhoS * alphaS * alphaS
           * theta * sqrtTheta;
}

scalar granularTemperature(scalar alphaS, scalar rhoS, scalar diameter,
                           scalar restitution, scalar g0, scalar S2,
                           scalar thetaMin)
{
    if (!(S2 > 0) || !(alphaS > 0)) return thetaMin;
    // mu_s = A sqrt(Theta), gamma = B Theta^{3/2}; balance mu_s S2 = gamma
    // gives Theta = (A S2 / B). A = mu_s/sqrt(Theta), B = gamma/Theta^{3/2}.
    const scalar opE = 1.0 + restitution;
    const scalar bracket = 1.0 + 0.8 * opE * alphaS * g0;
    const scalar A =
        (10.0 * rhoS * diameter * std::sqrt(kPi)) / (96.0 * opE * g0)
            * bracket * bracket
        + 0.8 * alphaS * alphaS * rhoS * diameter * g0 * opE / std::sqrt(kPi);
    const scalar B =
        12.0 * (1.0 - restitution * restitution) * g0
        / (diameter * std::sqrt(kPi)) * rhoS * alphaS * alphaS;
    if (!(B > 0)) return thetaMin; // e = 1: no collisional dissipation
    const scalar theta = A * S2 / B;
    return std::max(theta, thetaMin);
}

void validateCase(const FluidProps& fluid, const std::vector<SolidPhase>& solids,
                  const DragModel& drag, const KtgfModel& ktgf,
                  int steps, scalar dt)
{
    if (!(fluid.rho > 0) || !std::isfinite(fluid.rho))
        cfFatal("granular: fluid rho must be finite and positive");
    if (!(fluid.mu > 0) || !std::isfinite(fluid.mu))
        cfFatal("granular: fluid mu must be finite and positive");
    if (solids.empty())
        cfFatal("granular: at least one solid phase is required");
    if (drag.model != "gidaspow" && drag.model != "syamlal")
        cfFatal("granular: drag model '" + drag.model
                + "' is unknown; the kernel owns 'gidaspow' and 'syamlal'");
    if (!(ktgf.thetaMin > 0) || !std::isfinite(ktgf.thetaMin))
        cfFatal("granular: ktgf thetaMin must be finite and positive");
    if (!(ktgf.alphaMax > 0) || !(ktgf.alphaMax < 1))
        cfFatal("granular: ktgf alphaMax must lie in (0,1)");
    scalar sum0 = 0;
    for (const SolidPhase& s : solids)
    {
        if (s.name.empty())
            cfFatal("granular: every solid phase needs a name");
        if (!(s.rho > 0) || !std::isfinite(s.rho))
            cfFatal("granular: solid '" + s.name + "' rho must be positive");
        if (!(s.diameter > 0) || !std::isfinite(s.diameter))
            cfFatal("granular: solid '" + s.name + "' diameter must be positive");
        if (!(s.restitution >= 0) || !(s.restitution <= 1))
            cfFatal("granular: solid '" + s.name
                    + "' restitution must lie in [0,1]");
        if (!(s.alpha0 >= 0) || !(s.alpha0 <= ktgf.alphaMax))
            cfFatal("granular: solid '" + s.name
                    + "' alpha0 must lie in [0, alphaMax]");
        sum0 += s.alpha0;
    }
    if (!(sum0 < 1))
        cfFatal("granular: the initial solids fractions must sum to less than 1");
    if (!(steps >= 1)) cfFatal("granular: run steps must be >= 1");
    if (!(dt > 0) || !std::isfinite(dt))
        cfFatal("granular: run dt must be finite and positive");
}

Fields::Fields(const polyMesh& mesh, const FluidProps& fluid,
               const std::vector<SolidPhase>& solids, const KtgfModel& ktgf)
    : p(mesh, "p")
{
    const std::size_t nPhase = solids.size() + 1;
    scalar sum0 = 0;
    for (const SolidPhase& s : solids) sum0 += s.alpha0;
    const scalar alphaF0 = 1.0 - sum0;
    U.reserve(nPhase);
    alpha.reserve(nPhase);
    U.emplace_back(mesh, "Ufluid");
    alpha.emplace_back(mesh, "alphaFluid", alphaF0);
    for (const SolidPhase& s : solids)
    {
        U.emplace_back(mesh, "U_" + s.name);
        alpha.emplace_back(mesh, "alpha_" + s.name, s.alpha0);
        theta.emplace_back(mesh, "theta_" + s.name, ktgf.thetaMin);
    }
    (void)fluid;
}

scalar phaseMass(const polyMesh& mesh, const Field<scalar>& alpha, scalar rho)
{
    const Field<scalar>& v = mesh.cellVolumes();
    scalar s = 0;
    for (std::size_t u = 0; u < static_cast<std::size_t>(mesh.nCells()); ++u)
        s += alpha[u] * rho * v[u];
    return s;
}

namespace
{

/// One phase's pressure-free momentum response, mirroring the two-fluid
/// solvePhaseMomentum: alpha-weighted backward-Euler mass, convection by the
/// phase flux, diffusion by gammaCell, gravity on the phase mass, plus an
/// optional explicit per-volume body force (the solids pressure gradient).
bool solvePhaseMomentum(polyMesh& mesh, volVectorField& U,
                        const Field<scalar>& alphaCell, scalar rho,
                        const Field<scalar>& gammaCell,
                        const Field<scalar>& alphaFace, const Vector& gravity,
                        const Schemes& schemes, scalar dt,
                        scalar linearTol, int maxIter, int nonOrth,
                        const Field<Vector>* bodyForce)
{
    const label nC = mesh.nCells();
    const Field<scalar>& vol = mesh.cellVolumes();
    const Field<Vector> old = U.internalField();

    fvMatrix eqn(mesh, viewOf(U), "UEqn");
    eqn.schemes() = schemes;
    eqn.schemes().relaxation = 1.0;

    std::vector<char> present(static_cast<std::size_t>(nC), 0);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        present[u] = alphaCell[u] > alphaFloor ? 1 : 0;
        const scalar a =
            present[u] ? alphaCell[u] * rho * vol[u] / dt : rho * vol[u] / dt;
        for (int comp = 0; comp < 3; ++comp)
        {
            eqn.addDiag(c, comp, a);
            eqn.addRhs(c, comp, a * old[u][comp]);
        }
    }

    surfaceScalarField phiVel(mesh, "phiVel", 0.0);
    updatePhiInternal(mesh, U, phiVel);
    phiVel.correctBoundaryFlux(U);
    Field<scalar> phasePhi(static_cast<std::size_t>(mesh.nFaces()));
    const Field<label>& owner = mesh.owner();
    const label nInt = mesh.nInternalFaces();
    for (std::size_t f = 0; f < phasePhi.size(); ++f)
    {
        char ok = present[static_cast<std::size_t>(owner[f])];
        if (static_cast<label>(f) < nInt)
            ok = ok && present[static_cast<std::size_t>(mesh.neighbour()[f])];
        phasePhi[f] = ok ? alphaFace[f] * phiVel.values()[f] : 0.0;
    }
    fvm::div(eqn, phasePhi, schemes.div);
    fvm::laplacian(eqn, gammaCell, schemes.laplacian, -1);

    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (!present[u]) continue;
        const Vector f = alphaCell[u] * rho * vol[u] * gravity;
        for (int comp = 0; comp < 3; ++comp)
            eqn.addRhs(c, comp, f[comp]);
    }
    if (bodyForce)
    {
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (!present[u]) continue;
            const Vector f = (*bodyForce)[u] * vol[u];
            for (int comp = 0; comp < 3; ++comp)
                eqn.addRhs(c, comp, f[comp]);
        }
    }

    const SolverReport rep =
        eqn.solve(fvMatrix::Controls{linearTol, maxIter, nonOrth, "", nullptr});
    for (int comp = 0; comp < 3; ++comp)
    {
        const Field<scalar>& x = eqn.solution()[static_cast<std::size_t>(comp)];
        for (std::size_t u = 0; u < static_cast<std::size_t>(nC); ++u)
            U.internalField()[u][comp] = x[u];
    }
    return rep.converged;
}

/// The solids strain-rate magnitude squared S2 = 2 S_ij S_ij from grad(U_s).
Field<scalar> solidsStrain2(polyMesh& mesh, volVectorField& U,
                            const Schemes& schemes)
{
    const label nC = mesh.nCells();
    const FieldView view = viewOf(U);
    Field<Vector> gradU[3];
    for (int comp = 0; comp < 3; ++comp)
    {
        Field<scalar> compField(static_cast<std::size_t>(nC));
        for (std::size_t u = 0; u < compField.size(); ++u)
            compField[u] = U.internalField()[u][comp];
        gradU[comp] = fvc::grad(mesh, compField,
                                makeFaceValueFn(mesh, view, comp), schemes.grad);
    }
    Field<scalar> S2(static_cast<std::size_t>(nC), 0.0);
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar g00 = gradU[0][u][0], g01 = gradU[0][u][1],
                     g02 = gradU[0][u][2];
        const scalar g10 = gradU[1][u][0], g11 = gradU[1][u][1],
                     g12 = gradU[1][u][2];
        const scalar g20 = gradU[2][u][0], g21 = gradU[2][u][1],
                     g22 = gradU[2][u][2];
        const scalar s01 = 0.5 * (g01 + g10);
        const scalar s02 = 0.5 * (g02 + g20);
        const scalar s12 = 0.5 * (g12 + g21);
        S2[u] = 2.0 * (g00 * g00 + g11 * g11 + g22 * g22
                       + 2.0 * (s01 * s01 + s02 * s02 + s12 * s12));
    }
    return S2;
}

} // namespace

StepReport advanceStep(polyMesh& mesh, Fields& f, const FluidProps& fluid,
                       const std::vector<SolidPhase>& solids,
                       const DragModel& drag, const KtgfModel& ktgf,
                       const Vector& gravity, const Vector& gradPImposed,
                       const Schemes& schemes, const Controls& ctl)
{
    const label nC = mesh.nCells();
    const std::size_t nC_u = static_cast<std::size_t>(nC);
    const std::size_t nSolid = solids.size();
    const std::size_t nPhase = nSolid + 1;
    bool converged = true;
    StepReport rep;
    rep.massSolid.assign(nSolid, 0.0);
    rep.thetaProbe.assign(nSolid, 0.0);
    rep.psProbe.assign(nSolid, 0.0);
    rep.musProbe.assign(nSolid, 0.0);
    rep.dragProbe.assign(nSolid, 0.0);
    rep.uSolidProbe.assign(nSolid, Vector::zero());

    // ---- 1. transport each solid fraction by its own velocity flux --------
    vof::Controls vc;
    vc.tol = ctl.linearTol;
    vc.maxIter = ctl.maxIter;
    for (std::size_t s = 0; s < nSolid; ++s)
    {
        const std::size_t k = s + 1;
        surfaceScalarField phiS(mesh, "phiS", 0.0);
        updatePhiInternal(mesh, f.U[k], phiS);
        phiS.correctBoundaryFlux(f.U[k]);
        converged = vof::advectAlpha(f.alpha[k], phiS.values(), ctl.dt,
                                     schemes, vc).converged && converged;
        // clamp to [0, alphaMax] (the M-matrix keeps [0,1]; the packing limit
        // is the granular physical ceiling).
        for (std::size_t u = 0; u < nC_u; ++u)
            f.alpha[k].internalField()[u] =
                std::min(ktgf.alphaMax,
                         std::max(0.0, f.alpha[k].internalField()[u]));
    }
    // fluid fraction is the remainder; renormalize solids if their sum exceeds
    // the packing ceiling so the phases still fill the cell (declared boundary).
    Field<scalar> aF(nC_u);
    for (std::size_t u = 0; u < nC_u; ++u)
    {
        scalar sum = 0;
        for (std::size_t s = 0; s < nSolid; ++s)
            sum += f.alpha[s + 1].internalField()[u];
        if (sum > ktgf.alphaMax)
        {
            const scalar scale = ktgf.alphaMax / sum;
            for (std::size_t s = 0; s < nSolid; ++s)
                f.alpha[s + 1].internalField()[u] *= scale;
            sum = ktgf.alphaMax;
        }
        aF[u] = std::max(alphaFloor, 1.0 - sum);
        f.alpha[0].internalField()[u] = aF[u];
    }

    // face fractions
    std::vector<Field<scalar>> aFace(nPhase);
    aFace[0] = fvc::interpolate(f.alpha[0]);
    for (std::size_t s = 0; s < nSolid; ++s)
        aFace[s + 1] = fvc::interpolate(f.alpha[s + 1]);

    // ---- 2. drag + KTGF closures at the new fractions / step-start U ------
    std::vector<Field<scalar>> K(nSolid, Field<scalar>(nC_u, 0.0));
    std::vector<Field<scalar>> g0(nSolid, Field<scalar>(nC_u, 1.0));
    std::vector<Field<scalar>> ps(nSolid, Field<scalar>(nC_u, 0.0));
    std::vector<Field<scalar>> mus(nSolid, Field<scalar>(nC_u, 0.0));
    for (std::size_t s = 0; s < nSolid; ++s)
    {
        const std::size_t k = s + 1;
        const SolidPhase& sp = solids[s];
        const Field<scalar>& aS = f.alpha[k].internalField();
        const Field<Vector>& uS = f.U[k].internalField();
        const Field<Vector>& uF = f.U[0].internalField();
        const Field<scalar> S2 = ktgf.enabled
            ? solidsStrain2(mesh, f.U[k], schemes)
            : Field<scalar>(nC_u, 0.0);
        for (std::size_t u = 0; u < nC_u; ++u)
        {
            const scalar slip = mag(uF[u] - uS[u]);
            K[s][u] = drag.model == "gidaspow"
                ? gidaspowDrag(aF[u], aS[u], fluid.rho, fluid.mu,
                               sp.diameter, slip)
                : syamlalDrag(aF[u], aS[u], fluid.rho, fluid.mu,
                              sp.diameter, slip);
            if (ktgf.enabled && aS[u] > alphaFloor)
            {
                g0[s][u] = radialDistribution(std::min(aS[u], 0.999));
                const scalar theta = granularTemperature(
                    aS[u], sp.rho, sp.diameter, sp.restitution, g0[s][u],
                    S2[u], ktgf.thetaMin);
                f.theta[s].internalField()[u] = theta;
                ps[s][u] = solidsPressure(aS[u], sp.rho, theta,
                                          sp.restitution, g0[s][u]);
                mus[s][u] = solidsViscosity(aS[u], sp.rho, sp.diameter,
                                            theta, sp.restitution, g0[s][u]);
            }
            else
            {
                f.theta[s].internalField()[u] = ktgf.thetaMin;
            }
        }
    }

    // ---- 3. pressure-free momentum response per phase ---------------------
    // solids pressure gradient as an explicit body force on the solid momentum
    std::vector<Field<Vector>> solidForce(nSolid, Field<Vector>(nC_u, Vector::zero()));
    if (ktgf.enabled)
        for (std::size_t s = 0; s < nSolid; ++s)
        {
            volScalarField psField(mesh, "ps", 0.0);
            psField.internalField() = ps[s];
            const Field<Vector> gradPs = fvc::grad(psField, schemes.grad);
            for (std::size_t u = 0; u < nC_u; ++u)
                solidForce[s][u] = gradPs[u] * (-1.0);
        }

    std::vector<Field<Vector>> HbyA(nPhase);
    // fluid
    {
        Field<scalar> gammaF(nC_u);
        for (std::size_t u = 0; u < nC_u; ++u)
            gammaF[u] = aF[u] * fluid.mu;
        converged = solvePhaseMomentum(mesh, f.U[0], aF, fluid.rho, gammaF,
                                       aFace[0], gravity, schemes, ctl.dt,
                                       ctl.linearTol, ctl.maxIter, ctl.nonOrth,
                                       nullptr) && converged;
        HbyA[0] = f.U[0].internalField();
    }
    for (std::size_t s = 0; s < nSolid; ++s)
    {
        const std::size_t k = s + 1;
        const Field<scalar>& aS = f.alpha[k].internalField();
        Field<scalar> gammaS(nC_u);
        for (std::size_t u = 0; u < nC_u; ++u)
            gammaS[u] = ktgf.enabled ? mus[s][u] : 0.0;
        converged = solvePhaseMomentum(mesh, f.U[k], aS, solids[s].rho, gammaS,
                                       aFace[k], gravity, schemes, ctl.dt,
                                       ctl.linearTol, ctl.maxIter, ctl.nonOrth,
                                       ktgf.enabled ? &solidForce[s] : nullptr)
                    && converged;
        HbyA[k] = f.U[k].internalField();
    }

    // ---- 4. correctors: N-phase drag + mixture-continuity Poisson ---------
    // face mobility gammaFace = sum_k alpha_k dt/rho_k
    std::vector<Field<scalar>> mobFace(nPhase);
    for (std::size_t k = 0; k < nPhase; ++k)
    {
        const scalar rho = k == 0 ? fluid.rho : solids[k - 1].rho;
        Field<scalar> mob(nC_u, ctl.dt / rho);
        mobFace[k] = interpolateToFaces(mesh, mob);
    }
    Field<scalar> gammaFace(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    for (std::size_t u = 0; u < gammaFace.size(); ++u)
        for (std::size_t k = 0; k < nPhase; ++k)
            gammaFace[u] += aFace[k][u] * mobFace[k][u];

    Field<Vector> gradP = fvc::grad(f.p, schemes.grad);
    for (Vector& g : gradP) g = g + gradPImposed;

    // the arrowhead drag solve + pressure response, per cell
    auto applyDrag = [&](const Field<Vector>& gradPNow)
    {
        for (std::size_t u = 0; u < nC_u; ++u)
        {
            const scalar aFv = aF[u];
            const scalar rhoF = fluid.rho;
            const bool fPresent = aFv > alphaFloor;
            const scalar aFmass = fPresent ? aFv * rhoF / ctl.dt : 0.0;
            const scalar pRespF = fPresent ? ctl.dt / rhoF : 0.0;
            // solid coefficients
            // We solve per component; precompute c_s, a_s mass, k_s.
            scalar denom = aFmass;
            std::vector<scalar> cs(nSolid, 0.0), asMass(nSolid, 0.0),
                ks(nSolid, 0.0), pRespS(nSolid, 0.0);
            std::vector<char> sPresent(nSolid, 0);
            for (std::size_t s = 0; s < nSolid; ++s)
            {
                const scalar aS = f.alpha[s + 1].internalField()[u];
                sPresent[s] = aS > alphaFloor ? 1 : 0;
                const scalar rhoS = solids[s].rho;
                asMass[s] = sPresent[s] ? aS * rhoS / ctl.dt : 0.0;
                ks[s] = K[s][u];
                pRespS[s] = sPresent[s] ? ctl.dt / rhoS : 0.0;
                cs[s] = (asMass[s] + ks[s]) > 0
                            ? ks[s] / (asMass[s] + ks[s]) : 0.0;
                if (sPresent[s]) denom += cs[s] * asMass[s];
            }
            for (int comp = 0; comp < 3; ++comp)
            {
                const scalar gRF =
                    HbyA[0][u][comp] - pRespF * gradPNow[u][comp];
                scalar num = fPresent ? aFmass * gRF : 0.0;
                for (std::size_t s = 0; s < nSolid; ++s)
                {
                    if (!sPresent[s]) continue;
                    const scalar gRS =
                        HbyA[s + 1][u][comp] - pRespS[s] * gradPNow[u][comp];
                    num += cs[s] * asMass[s] * gRS;
                }
                const scalar uFnew = denom > 0 ? num / denom : HbyA[0][u][comp];
                f.U[0].internalField()[u][comp] = fPresent ? uFnew : HbyA[0][u][comp];
                for (std::size_t s = 0; s < nSolid; ++s)
                {
                    const std::size_t k = s + 1;
                    if (!sPresent[s])
                    {
                        f.U[k].internalField()[u][comp] = HbyA[k][u][comp];
                        continue;
                    }
                    const scalar gRS =
                        HbyA[k][u][comp] - pRespS[s] * gradPNow[u][comp];
                    f.U[k].internalField()[u][comp] =
                        (1.0 - cs[s]) * gRS + cs[s] * uFnew;
                }
            }
        }
    };

    surfaceScalarField phiMix(mesh, "phiMix", 0.0);
    for (int corr = 0; corr < std::max(1, ctl.correctors); ++corr)
    {
        applyDrag(gradP);
        for (std::size_t u = 0; u < phiMix.values().size(); ++u)
            phiMix.values()[u] = 0.0;
        for (std::size_t k = 0; k < nPhase; ++k)
        {
            surfaceScalarField phiK(mesh, "phiK", 0.0);
            updatePhiInternal(mesh, f.U[k], phiK);
            phiK.correctBoundaryFlux(f.U[k]);
            for (std::size_t u = 0; u < phiMix.values().size(); ++u)
                phiMix.values()[u] += aFace[k][u] * phiK.values()[u];
        }
        const Field<scalar> divPhi = fvc::divPhi(mesh, phiMix.values());
        fvMatrix pEqn(mesh, viewOf(f.p), "pEqn");
        pEqn.schemes() = schemes;
        pEqn.schemes().relaxation = 1.0;
        pEqn.solution()[0] = f.p.internalField();
        fvm::laplacianFace(pEqn, gammaFace, schemes.laplacian, -1);
        for (label c = 0; c < nC; ++c)
            pEqn.addRhs(c, 0, -divPhi[static_cast<std::size_t>(c)]);
        const SolverReport pRep = pEqn.solve(
            fvMatrix::Controls{ctl.linearTol, ctl.maxIter, ctl.nonOrth, "", nullptr});
        converged = pRep.converged && converged;
        f.p.internalField() = pEqn.solution()[0];
        gradP = fvc::grad(f.p, schemes.grad);
        for (Vector& g : gradP) g = g + gradPImposed;
    }
    applyDrag(gradP);

    // ---- 5. report --------------------------------------------------------
    rep.alphaSumMax = 0;
    rep.alphaSumMin = std::numeric_limits<scalar>::max();
    rep.alphaSolidMax = 0;
    for (std::size_t u = 0; u < nC_u; ++u)
    {
        scalar sum = aF[u];
        for (std::size_t s = 0; s < nSolid; ++s)
        {
            const scalar a = f.alpha[s + 1].internalField()[u];
            sum += a;
            rep.alphaSolidMax = std::max(rep.alphaSolidMax, a);
        }
        rep.alphaSumMax = std::max(rep.alphaSumMax, sum);
        rep.alphaSumMin = std::min(rep.alphaSumMin, sum);
    }
    rep.massFluid = phaseMass(mesh, aF, fluid.rho);
    for (std::size_t s = 0; s < nSolid; ++s)
        rep.massSolid[s] =
            phaseMass(mesh, f.alpha[s + 1].internalField(), solids[s].rho);
    scalar vz = 0;
    for (const Vector& g : gradP) vz += g.z;
    rep.dpdz = vz / static_cast<scalar>(nC);
    const Vector centre = 0.5 * (mesh.minX() + mesh.maxX());
    label probe = 0;
    scalar best = std::numeric_limits<scalar>::max();
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar d = mag2(mesh.cellCentres()[u] - centre);
        if (d < best) { best = d; probe = c; }
    }
    const std::size_t pu = static_cast<std::size_t>(probe);
    rep.uFluidProbe = f.U[0].internalField()[pu];
    for (std::size_t s = 0; s < nSolid; ++s)
    {
        rep.uSolidProbe[s] = f.U[s + 1].internalField()[pu];
        rep.thetaProbe[s] = f.theta[s].internalField()[pu];
        rep.psProbe[s] = ps[s][pu];
        rep.musProbe[s] = mus[s][pu];
        rep.dragProbe[s] = K[s][pu];
    }
    rep.continuityError = continuityError(mesh, phiMix);
    rep.converged = converged;
    return rep;
}

} // namespace cf::granular