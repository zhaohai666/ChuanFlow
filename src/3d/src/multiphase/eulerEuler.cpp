#include "cf/multiphase/EulerEuler.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Error.h"
#include "cf/fvm/Dpm.h"
#include "cf/fvm/PressureCorrection.h"
#include "cf/multiphase/VoF.h"

namespace cf::eulerEuler
{

Fields::Fields(const polyMesh& mesh, scalar alphaG0)
    : alphaG(mesh, "alphaG", alphaG0), UG(mesh, "UG"), UL(mesh, "UL"),
      TG(mesh, "TG", 0.0), TL(mesh, "TL", 0.0), p(mesh, "p"),
      nSmall(mesh, "nSmall", 0.0), nLarge(mesh, "nLarge", 0.0),
      k(mesh, "k", 0.0), epsilon(mesh, "epsilon", 0.0)
{
}

scalar ranzMarshallNusselt(scalar reynolds, scalar prandtl)
{
    if (!(reynolds >= 0.0) || !std::isfinite(reynolds))
        cfFatal("eulerEuler: Ranz-Marshall Reynolds number must be finite and"
                " non-negative");
    if (!(prandtl > 0.0) || !std::isfinite(prandtl))
        cfFatal("eulerEuler: Ranz-Marshall Prandtl number must be finite and"
                " positive");
    return 2.0 + 0.6 * std::sqrt(reynolds) * std::cbrt(prandtl);
}

void validateCase(const FluidProps& fluid, const DragModel& drag,
                  const LiftModel& lift, const WallLubricationModel& wallLub,
                  const HeatTransferModel& heat,
                  scalar virtualMassCoeff, scalar alphaG0, int steps, scalar dt,
                  const InterfaceCompression* sharp,
                  const SizeGroupModel* groups,
                  const TurbulentDispersionModel* turbDisp,
                  const EeTurbulenceModel* turb)
{
    if (!(fluid.rhoG > 0) || !(fluid.rhoL > 0) || !std::isfinite(fluid.rhoG)
        || !std::isfinite(fluid.rhoL))
        cfFatal("eulerEuler: rhoG and rhoL must be finite and positive (kg/m3)");
    if (!(fluid.muG > 0) || !(fluid.muL > 0) || !std::isfinite(fluid.muG)
        || !std::isfinite(fluid.muL))
        cfFatal("eulerEuler: muG and muL must be finite and positive (Pa.s)");
    if (!(alphaG0 >= 0.0) || !(alphaG0 <= 1.0) || !std::isfinite(alphaG0))
        cfFatal("eulerEuler: alphaG0 must lie in [0, 1]");
    if (steps < 1)
        cfFatal("eulerEuler: run steps must be at least 1");
    if (!(dt > 0) || !std::isfinite(dt))
        cfFatal("eulerEuler: dt must be finite and positive (s)");
    if (drag.model == "constant")
    {
        if (!(drag.beta > 0) || !std::isfinite(drag.beta))
            cfFatal("eulerEuler: the constant drag needs a positive beta (kg/m3/s)");
    }
    else if (drag.model == "schillerNaumann")
    {
        // 5.558: with sizeGroups the two group diameters price the drag, so
        // the single `drag.diameter` is not required (ignored if present).
        if (!groups && (!(drag.diameter > 0) || !std::isfinite(drag.diameter)))
            cfFatal("eulerEuler: the schillerNaumann drag needs a declared positive"
                    " particle diameter (m)");
    }
    else
    {
        cfFatal("eulerEuler: drag model '" + drag.model
                + "' is unknown; the kernel owns 'constant' and 'schillerNaumann'");
    }
    // 5.492: optional lift and virtual mass closures. Unknown words are
    // refused loudly; the default (`none` / 0) is the standing kernel.
    if (lift.model != "none" && lift.model != "saffman" && lift.model != "saffmanMei")
        cfFatal("eulerEuler: lift model '" + lift.model
                + "' is unknown; the kernel owns 'none', 'saffman' and 'saffmanMei'");
    if (lift.model != "none"
        && (!(lift.diameter > 0) || !std::isfinite(lift.diameter)))
        cfFatal("eulerEuler: the " + lift.model
                + " lift needs a declared positive dispersed diameter (m)");
    if (!(virtualMassCoeff >= 0.0) || !std::isfinite(virtualMassCoeff))
        cfFatal("eulerEuler: virtualMass coefficient must be finite and"
                " non-negative");
    // 5.493: optional wall lubrication closure (Antal et al. 1991).
    if (wallLub.model != "none" && wallLub.model != "antal")
        cfFatal("eulerEuler: wallLubrication model '" + wallLub.model
                + "' is unknown; the kernel owns 'none' and 'antal'");
    if (wallLub.model == "antal")
    {
        if (!(wallLub.diameter > 0) || !std::isfinite(wallLub.diameter))
            cfFatal("eulerEuler: the antal wall lubrication needs a declared"
                    " positive dispersed diameter (m)");
        if (!std::isfinite(wallLub.Cw1) || !std::isfinite(wallLub.Cw2))
            cfFatal("eulerEuler: wallLubrication Cw1/Cw2 must be finite");
    }
    // 5.494: optional interphase heat transfer / thermal phase change.
    if (heat.model != "none" && heat.model != "ranzMarshall")
        cfFatal("eulerEuler: heatTransfer model '" + heat.model
                + "' is unknown; the kernel owns 'none' and 'ranzMarshall'");
    if (heat.phaseChange != "none" && heat.phaseChange != "thermal")
        cfFatal("eulerEuler: heatTransfer phaseChange '" + heat.phaseChange
                + "' is unknown; the kernel owns 'none' and 'thermal'");
    if (heat.model == "ranzMarshall")
    {
        if (!(heat.diameter > 0.0) || !std::isfinite(heat.diameter))
            cfFatal("eulerEuler: ranzMarshall heatTransfer needs a declared"
                    " positive dispersed diameter (m)");
        if (!(heat.cpG > 0.0) || !(heat.cpL > 0.0) || !std::isfinite(heat.cpG)
            || !std::isfinite(heat.cpL))
            cfFatal("eulerEuler: heatTransfer cpG/cpL must be finite and"
                    " positive (J/(kg K))");
        if (!(heat.kG > 0.0) || !(heat.kL > 0.0) || !std::isfinite(heat.kG)
            || !std::isfinite(heat.kL))
            cfFatal("eulerEuler: heatTransfer kG/kL must be finite and"
                    " positive (W/(m K))");
    }
    if (heat.phaseChange == "thermal")
    {
        if (heat.model == "none")
            cfFatal("eulerEuler: heatTransfer phaseChange 'thermal' needs a"
                    " declared heat transfer model (ranzMarshall)");
        if (!(heat.Tsat > 0.0) || !std::isfinite(heat.Tsat))
            cfFatal("eulerEuler: heatTransfer Tsat must be finite and positive"
                    " (K) for thermal phase change");
        if (!(heat.latentHeat > 0.0) || !std::isfinite(heat.latentHeat))
            cfFatal("eulerEuler: heatTransfer latentHeat must be finite and"
                    " positive (J/kg) for thermal phase change");
    }
    // 5.558: interface compression coefficient and the two size groups.
    if (sharp && (!(sharp->cAlpha >= 0.0) || !std::isfinite(sharp->cAlpha)))
        cfFatal("eulerEuler: interfaceSharpening cAlpha must be finite and"
                " non-negative");
    // 5.574: optional turbulent dispersion closure (gradient diffusion).
    if (turb && turb->enabled)
    {
        if (turb->model != "mixtureKEpsilon")
            cfFatal("eulerEuler: turbulence model '" + turb->model
                    + "' is unknown; the kernel owns 'mixtureKEpsilon'");
        if (!(turb->Cmu > 0.0) || !(turb->C1 > 0.0) || !(turb->C2 > 0.0)
            || !std::isfinite(turb->Cmu) || !std::isfinite(turb->C1)
            || !std::isfinite(turb->C2))
            cfFatal("eulerEuler: turbulence Cmu, C1 and C2 must be finite and"
                    " positive");
        if (!(turb->k0 > 0.0) || !(turb->eps0 > 0.0)
            || !std::isfinite(turb->k0) || !std::isfinite(turb->eps0))
            cfFatal("eulerEuler: turbulence k0 and eps0 must be finite and"
                    " positive");
        if (turb->bubbleInduced)
        {
            if (!(turb->bubbleCoefficient > 0.0)
                || !std::isfinite(turb->bubbleCoefficient))
                cfFatal("eulerEuler: turbulence bubbleCoefficient must be finite"
                        " and positive");
            if (!(turb->bubbleDiameter > 0.0)
                || !std::isfinite(turb->bubbleDiameter))
                cfFatal("eulerEuler: turbulence bubbleDiameter must be finite"
                        " and positive");
        }
        if (turb->transport)
        {
            if (!(turb->sigmaK > 0.0) || !std::isfinite(turb->sigmaK))
                cfFatal("eulerEuler: turbulence sigmaK must be finite and"
                        " positive");
            if (!(turb->sigmaEps > 0.0) || !std::isfinite(turb->sigmaEps))
                cfFatal("eulerEuler: turbulence sigmaEps must be finite and"
                        " positive");
        }
        if (turb->wallFunction)
        {
            if (!(turb->kappa > 0.0) || !std::isfinite(turb->kappa))
                cfFatal("eulerEuler: turbulence kappa must be finite and"
                        " positive");
            if (!(turb->E > 0.0) || !std::isfinite(turb->E))
                cfFatal("eulerEuler: turbulence E must be finite and"
                        " positive");
            if (!(turb->yPlusLam > 0.0) || !std::isfinite(turb->yPlusLam))
                cfFatal("eulerEuler: turbulence yPlusLam must be finite and"
                        " positive");
            if (!(turb->roughnessHeight >= 0.0)
                || !std::isfinite(turb->roughnessHeight))
                cfFatal("eulerEuler: turbulence roughnessHeight must be"
                        " finite and nonnegative");
            if (!(turb->roughnessConstant >= 0.0)
                || !std::isfinite(turb->roughnessConstant))
                cfFatal("eulerEuler: turbulence roughnessConstant must be"
                        " finite and nonnegative");
        }
    }
    if (turbDisp && turbDisp->model == "none" && turbDisp->fromTurbulence)
        cfFatal("eulerEuler: turbulentDispersion fromTurbulence needs model"
                " diffusion");
    if (turbDisp && turbDisp->model != "none")
    {
        if (turbDisp->model != "diffusion")
            cfFatal("eulerEuler: turbulentDispersion model '" + turbDisp->model
                    + "' is unknown; the kernel owns 'none' and 'diffusion'");
        if (turbDisp->fromTurbulence)
        {
            if (!(turb && turb->enabled))
                cfFatal("eulerEuler: turbulentDispersion fromTurbulence needs"
                        " an enabled turbulence{} block");
            if (turbDisp->turbulentViscosity != 0.0)
                cfFatal("eulerEuler: turbulentDispersion cannot give both"
                        " turbulentViscosity and fromTurbulence true");
        }
        else if (!(turbDisp->turbulentViscosity > 0.0)
                 || !std::isfinite(turbDisp->turbulentViscosity))
            cfFatal("eulerEuler: turbulentDispersion turbulentViscosity must be"
                    " finite and positive (m^2/s)");
        if (!(turbDisp->schmidtNumber > 0.0)
            || !std::isfinite(turbDisp->schmidtNumber))
            cfFatal("eulerEuler: turbulentDispersion schmidtNumber must be finite"
                    " and positive");
        if (!(turbDisp->coefficient >= 0.0)
            || !std::isfinite(turbDisp->coefficient))
            cfFatal("eulerEuler: turbulentDispersion coefficient must be finite"
                    " and non-negative");
    }
    if (groups)
    {
        if (!(groups->dSmall > 0.0) || !std::isfinite(groups->dSmall))
            cfFatal("eulerEuler: sizeGroups smallDiameter must be finite and"
                    " positive (m)");
        if (!(groups->dLarge > 0.0) || !std::isfinite(groups->dLarge))
            cfFatal("eulerEuler: sizeGroups largeDiameter must be finite and"
                    " positive (m)");
        if (groups->dLarge < groups->dSmall)
            cfFatal("eulerEuler: sizeGroups largeDiameter must not be smaller"
                    " than smallDiameter");
        if (!(groups->smallFraction >= 0.0) || !(groups->smallFraction <= 1.0)
            || !std::isfinite(groups->smallFraction))
            cfFatal("eulerEuler: sizeGroups smallFraction must lie in [0, 1]");
        if (!(groups->coalescence >= 0.0) || !std::isfinite(groups->coalescence))
            cfFatal("eulerEuler: sizeGroups coalescence must be finite and"
                    " non-negative (m^3/s)");
        if (!(groups->breakup >= 0.0) || !std::isfinite(groups->breakup))
            cfFatal("eulerEuler: sizeGroups breakup must be finite and"
                    " non-negative (1/s)");
        if (groups->pbm.enabled)
        {
            const SizeGroupPbm& sk = groups->pbm;
            if (!(sk.nucleationRate >= 0.0) || !std::isfinite(sk.nucleationRate))
                cfFatal("eulerEuler: pbm nucleationRate must be finite and"
                        " non-negative (1/(m3 s))");
            if (!(sk.diffusivity >= 0.0) || !std::isfinite(sk.diffusivity))
                cfFatal("eulerEuler: pbm diffusivity must be finite and"
                        " non-negative (m2/s)");
            if (sk.coalescenceKernel != "none"
                && sk.coalescenceKernel != "constant"
                && sk.coalescenceKernel != "turbulent")
                cfFatal("eulerEuler: pbm coalescenceKernel '" + sk.coalescenceKernel
                        + "' is unknown; expected none, constant or turbulent");
            if (sk.coalescenceKernel != "none")
            {
                if (!(sk.kernelCoefficient >= 0.0)
                    || !std::isfinite(sk.kernelCoefficient))
                    cfFatal("eulerEuler: pbm kernelCoefficient must be finite and"
                            " non-negative");
                if (sk.coalescenceKernel == "turbulent"
                    && (!(sk.dissipation > 0.0) || !std::isfinite(sk.dissipation)))
                    cfFatal("eulerEuler: pbm turbulent kernel needs finite"
                            " positive dissipation (m2/s3)");
                if (groups->coalescence > 0.0)
                    cfFatal("eulerEuler: sizeGroups coalescence and pbm"
                            " coalescenceKernel cannot both be active");
            }
        }
    }
}

Field<scalar> dragCoefficient(const Fields& f, const FluidProps& fluid,
                              const DragModel& drag, const SizeGroupModel* groups)
{
    const polyMesh& mesh = f.alphaG.mesh();
    const label nC = mesh.nCells();
    Field<scalar> K(static_cast<std::size_t>(nC), 0.0);
    if (drag.model == "constant")
    {
        std::fill(K.begin(), K.end(), drag.beta);
        return K;
    }
    const Field<Vector>& uG = f.UG.internalField();
    const Field<Vector>& uL = f.UL.internalField();
    // 5.558: two-group Schiller-Naumann. Group volume fractions come from
    // the number densities (alpha_k = n_k pi d_k^3/6), each group priced at
    // its own diameter and own Reynolds number; negative number densities
    // (round-off only) contribute nothing.
    if (groups)
    {
        constexpr scalar kPi = 3.14159265358979323846;
        const scalar dS = groups->dSmall;
        const scalar dL = groups->dLarge;
        const scalar vS = kPi / 6.0 * dS * dS * dS;
        const scalar vL = kPi / 6.0 * dL * dL * dL;
        const Field<scalar>& nS = f.nSmall.internalField();
        const Field<scalar>& nL = f.nLarge.internalField();
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar slip = mag(uG[u] - uL[u]);
            if (!(slip > 0)) continue;
            scalar k = 0;
            const scalar aS = std::max(0.0, nS[u] * vS);
            if (aS > 0)
            {
                const scalar re = fluid.rhoL * slip * dS / fluid.muL;
                k += 0.75 * sphereDragCoefficient(re) * fluid.rhoL * aS * slip / dS;
            }
            const scalar aL = std::max(0.0, nL[u] * vL);
            if (aL > 0)
            {
                const scalar re = fluid.rhoL * slip * dL / fluid.muL;
                k += 0.75 * sphereDragCoefficient(re) * fluid.rhoL * aL * slip / dL;
            }
            K[u] = k;
        }
        return K;
    }
    // Schiller-Naumann bubbles/drops: the published sphere law (Dpm.h) with
    // the number density alphaG/(pi dp^3/6) turns the single-particle force
    // into the per-volume exchange K |s| s, i.e. K = (3/4) Cd rhoL alphaG |s|/dp.
    const Field<scalar>& aG = f.alphaG.internalField();
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar slip = mag(uG[u] - uL[u]);
        if (!(slip > 0) || !(aG[u] > 0)) continue;
        const scalar re = fluid.rhoL * slip * drag.diameter / fluid.muL;
        const scalar cd = sphereDragCoefficient(re);
        K[u] = 0.75 * cd * fluid.rhoL * aG[u] * slip / drag.diameter;
    }
    return K;
}

Field<Vector> turbulentDispersionForce(Fields& f, const FluidProps& fluid,
                                        const TurbulentDispersionModel& turbDisp,
                                        const Schemes& schemes,
                                        const EeTurbulenceModel* turb)
{
    const polyMesh& mesh = f.alphaG.mesh();
    const label nC = mesh.nCells();
    Field<Vector> force(static_cast<std::size_t>(nC), Vector::zero());
    if (turbDisp.model != "diffusion" || !(turbDisp.coefficient > 0.0))
        return force;
    const Field<Vector> gradA = fvc::grad(f.alphaG, schemes.grad);
    if (turbDisp.fromTurbulence)
    {
        if (!(turb && turb->enabled))
            cfFatal("eulerEuler: turbulentDispersion fromTurbulence needs an"
                    " enabled turbulence{} block");
        const Field<scalar>& kk = f.k.internalField();
        const Field<scalar>& ee = f.epsilon.internalField();
        const scalar base = turbDisp.coefficient * fluid.rhoL
                            / turbDisp.schmidtNumber;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar kkf = std::max(kk[u], 1e-30);
            const scalar eef = std::max(ee[u], 1e-30);
            const scalar nut = turb->Cmu * kkf * kkf / eef;
            force[u] = gradA[u] * (-(base * nut));
        }
        return force;
    }
    const scalar prefactor = turbDisp.coefficient * fluid.rhoL
                             * turbDisp.turbulentViscosity
                             / turbDisp.schmidtNumber;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        force[u] = gradA[u] * (-prefactor);
    }
    return force;
}

Field<Vector> liftForce(Fields& f, const FluidProps& fluid,
                        const LiftModel& lift, const Schemes& schemes)
{
    const polyMesh& mesh = f.alphaG.mesh();
    const label nC = mesh.nCells();
    Field<Vector> force(static_cast<std::size_t>(nC), Vector::zero());
    if (lift.model == "none") return force;

    const Field<Vector>& uG = f.UG.internalField();
    const Field<Vector>& uL = f.UL.internalField();
    const Field<scalar>& aG = f.alphaG.internalField();

    // curl(UL) from the same Gauss gradient the kernel uses for grad(p); the
    // liquid field's own BC table gives the boundary face values.
    const FieldView view = viewOf(f.UL);
    Field<Vector> gradU[3];
    for (int comp = 0; comp < 3; ++comp)
    {
        Field<scalar> compField(static_cast<std::size_t>(nC));
        for (std::size_t u = 0; u < compField.size(); ++u)
            compField[u] = uL[u][comp];
        gradU[comp] = fvc::grad(mesh, compField,
                                makeFaceValueFn(mesh, view, comp), schemes.grad);
    }

    constexpr scalar kPi = 3.14159265358979323846;
    constexpr scalar kSaffman = 6.46; // Saffman (1968) low-Re lift constant
    const scalar rhoL = fluid.rhoL;
    const scalar nuL = fluid.muL / rhoL;
    const scalar diameter = lift.diameter;
    const scalar prefactor = (3.0 / (2.0 * kPi)) * kSaffman;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (!(aG[u] > 0)) continue;
        // gradU[c][s] = d U_c / d x_s; curl = (dw/dy - dv/dz, du/dz - dw/dx,
        // dv/dx - du/dy)
        const Vector omega{gradU[2][u][1] - gradU[1][u][2],
                           gradU[0][u][2] - gradU[2][u][0],
                           gradU[1][u][0] - gradU[0][u][1]};
        const scalar magOmega = mag(omega);
        const Vector slip = uL[u] - uG[u];
        const scalar magSlip = mag(slip);
        if (!(magOmega > 0) || !(magSlip > 0)) continue;

        // Saffman Cl in seconds; the per-volume force is Cl alpha rhoL
        // (slip x omega) -- see the EulerEuler.h derivation.
        scalar Cl = prefactor * std::sqrt(nuL / magOmega) / diameter;
        if (lift.model == "saffmanMei")
        {
            const scalar re = rhoL * magSlip * diameter / fluid.muL;
            const scalar sr = magOmega * diameter / magSlip;
            const scalar fCorr =
                re <= 40.0
                    ? (1.0 - 0.3314 * std::sqrt(sr)) * std::exp(-re / 10.0)
                          + 0.3314 * std::sqrt(sr)
                    : 0.0524 * std::sqrt(sr * re);
            Cl *= fCorr;
        }
        force[u] = (aG[u] * rhoL * Cl) * cross(slip, omega);
    }
    return force;
}

Field<Vector> wallLubricationForce(const Fields& f, const FluidProps& fluid,
                                   const WallLubricationModel& wallLub,
                                   const std::vector<label>& wallPatches)
{
    const polyMesh& mesh = f.alphaG.mesh();
    const label nC = mesh.nCells();
    Field<Vector> force(static_cast<std::size_t>(nC), Vector::zero());
    if (wallLub.model != "antal" || wallPatches.empty()) return force;

    std::vector<char> isWall(mesh.patches().size(), 0);
    for (label pid : wallPatches)
        if (pid >= 0 && pid < static_cast<label>(isWall.size()))
            isWall[static_cast<std::size_t>(pid)] = 1;

    // Boundary faces of the declared wall patches, with their inward normal
    // (boundary face Sf points out of the domain).
    struct WallFace
    {
        Vector centre;
        Vector inward;
    };
    std::vector<WallFace> walls;
    const Field<label>& patchOfFace = mesh.facePatchMap();
    const Field<Vector>& faceC = mesh.faceCentres();
    const Field<Vector>& faceS = mesh.faceSf();
    for (label fI = mesh.nInternalFaces(); fI < mesh.nFaces(); ++fI)
    {
        const std::size_t u = static_cast<std::size_t>(fI);
        const label pid = patchOfFace[u];
        if (pid < 0 || pid >= static_cast<label>(isWall.size())
            || !isWall[static_cast<std::size_t>(pid)])
            continue;
        const scalar am = mag(faceS[u]);
        if (!(am > 0)) continue;
        walls.push_back(WallFace{faceC[u], faceS[u] * (-1.0 / am)});
    }
    if (walls.empty()) return force;

    const Field<Vector>& cellC = mesh.cellCentres();
    const Field<scalar>& aG = f.alphaG.internalField();
    const Field<Vector>& uG = f.UG.internalField();
    const Field<Vector>& uL = f.UL.internalField();
    const scalar rhoL = fluid.rhoL;
    const scalar diameter = wallLub.diameter;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (!(aG[u] > 0)) continue;
        // nearest wall face PLANE: min inward plane distance over the wall
        // faces (the wall distance of near-wall closure at a flat wall).
        scalar best = std::numeric_limits<scalar>::max();
        Vector n = Vector::zero();
        for (const WallFace& w : walls)
        {
            const scalar d = dot(cellC[u] - w.centre, w.inward);
            if (d > 0 && d < best)
            {
                best = d;
                n = w.inward;
            }
        }
        if (!(best < std::numeric_limits<scalar>::max())) continue;
        const Vector slip = uL[u] - uG[u];
        const Vector slipPar = slip - n * dot(slip, n);
        const scalar par2 = mag2(slipPar);
        if (!(par2 > 0)) continue;
        // Antal et al. (1991): C_WL = max(0, Cw1 + Cw2 d / y_w), zero beyond
        // y_w = 5 d for the standard Cw1=-0.01, Cw2=0.05.
        const scalar cwl = wallLub.Cw1 + wallLub.Cw2 * diameter / best;
        if (!(cwl > 0)) continue;
        force[u] = n * (cwl * aG[u] * rhoL * par2 / diameter);
    }
    return force;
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

/// One phase's pressure-free momentum response:
///   [ddt(alpha rho) + div(alpha (U.Sf), U) - lap(alpha mu, U)] x = rhs
/// with rhs = alpha rho V/dt * U_old + alpha rho V * g. Writes the solved
/// field into `U` and reports convergence.
bool solvePhaseMomentum(polyMesh& mesh, volVectorField& U,
                        const Field<scalar>& alphaCell, scalar rho, scalar mu,
                        const Field<scalar>& alphaFace, const Vector& gravity,
                        const Schemes& schemes, scalar dt,
                        scalar linearTol, int maxIter, int nonOrth,
                        const Field<Vector>* bodyForce = nullptr)
{
    constexpr scalar alphaFloor = 1e-12;
    const label nC = mesh.nCells();
    const Field<scalar>& vol = mesh.cellVolumes();
    const Field<Vector> old = U.internalField();

    fvMatrix eqn(mesh, viewOf(U), "UEqn");
    eqn.schemes() = schemes;
    eqn.schemes().relaxation = 1.0;

    // 5.558: a cell where the phase is absent (alpha <= alphaFloor) has no
    // phase mass; its row is the frozen-velocity identity (diagonal rho V/dt,
    // rhs rho V/dt U_old), the same convention applyDragPair already uses for
    // an absent phase. Before this, the zero-diagonal row made the solve
    // unbounded as soon as an interface sharpened to a pure cell.
    std::vector<char> present(static_cast<std::size_t>(nC), 0);
    // alpha-weighted backward Euler: fvm::ddt is unit-mass, the phase mass
    // alpha_k rho_k rides on it explicitly.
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

    // convection by the PHASE flux alpha_k (Uk.Sf); 5.558: a face touching an
    // absent-phase cell carries no phase flux (no spurious phase transport
    // into or out of an empty phase cell)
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

    // diffusion of the phase: grad . (alpha_k mu_k grad Uk)
    Field<scalar> gammaCell(static_cast<std::size_t>(nC));
    for (std::size_t u = 0; u < static_cast<std::size_t>(nC); ++u)
        gammaCell[u] = present[u] ? alphaCell[u] * mu : 0.0;
    fvm::laplacian(eqn, gammaCell, schemes.laplacian, -1);

    // gravity on the phase mass
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (!present[u]) continue;
        const Vector f = alphaCell[u] * rho * vol[u] * gravity;
        for (int comp = 0; comp < 3; ++comp)
            eqn.addRhs(c, comp, f[comp]);
    }

    // 5.492: optional explicit per-volume body force (the opposite lift on
    // the two phases); null keeps the pre-5.492 assembly identical.
    if (bodyForce)
    {
        const Field<Vector>& bf = *bodyForce;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (!present[u]) continue;
            const Vector f = bf[u] * vol[u];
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

/// The coupled drag pair with the pressure response, closed form per cell:
///   alphaG rhoG V/dt (UG - HbyA_G) = K V (UL - UG) - alphaG V gradP
/// and mirrored for the liquid. The responses are the PHASE MASS
/// alpha_k rho_k V (the ddt diagonal), so each phase's implicit drag pairing
/// is exactly its declared time constant tau_k = alpha_k rho_k / K and its
/// pressure response is dt/rho_k. The impulses are equal and opposite on the
/// SAME velocity pair, which is what keeps the mixture momentum free of any
/// drag contribution. A phase absent from a cell (alpha below `alphaFloor`)
/// gets zero response: its velocity is frozen there.
///
/// 5.492: with virtual mass the same 2x2 pair carries the added mass M
/// (per-volume coefficient Cvm alphaG rhoL) as derived in EulerEuler.h:
///   A_k = m_k + K dt + M, B = K dt + M,
///   rhs_G = m_G gR_G - M S^n, rhs_L = m_L gR_L + M S^n,
///   UG = (A_L rhs_G + B rhs_L)/det, UL = (B rhs_G + A_G rhs_L)/det,
/// where S^n is the step-start slip. Cells with M = 0 (including every run
/// with the feature off, where `vmMass` is null) take the original
/// arithmetic verbatim, so the default path is bit-identical.
void applyDragPair(Fields& f, const Field<Vector>& hbyaG, const Field<Vector>& hbyaL,
                   const Field<scalar>& aG, const Field<scalar>& aL,
                   const Field<scalar>& K, const FluidProps& fluid,
                   scalar dt, const Field<Vector>& gradP,
                   const Field<scalar>* vmMass = nullptr,
                   const Field<Vector>* uGold = nullptr,
                   const Field<Vector>* uLold = nullptr)
{
    constexpr scalar alphaFloor = 1e-12;
    for (std::size_t u = 0; u < static_cast<std::size_t>(f.UG.internalField().size()); ++u)
    {
        const scalar respG = aG[u] > alphaFloor ? dt / (aG[u] * fluid.rhoG) : 0.0;
        const scalar respL = aL[u] > alphaFloor ? dt / (aL[u] * fluid.rhoL) : 0.0;
        const scalar dragG = K[u] * respG;             // dt / tau_G
        const scalar dragL = K[u] * respL;             // dt / tau_L
        const scalar denom = 1.0 + dragG + dragL;      // (1+a)(1+b) - ab
        const scalar pG = aG[u] > alphaFloor ? dt / fluid.rhoG : 0.0;
        const scalar pL = aL[u] > alphaFloor ? dt / fluid.rhoL : 0.0;
        const scalar Mv = vmMass ? (*vmMass)[u] : 0.0;
        if (Mv > 0.0 && uGold && uLold)
        {
            const scalar mG = aG[u] * fluid.rhoG;
            const scalar mL = aL[u] * fluid.rhoL;
            const scalar kdt = K[u] * dt;
            const scalar AG = mG + kdt + Mv;
            const scalar AL = mL + kdt + Mv;
            const scalar B = kdt + Mv;
            const scalar det = AG * AL - B * B;
            for (int comp = 0; comp < 3; ++comp)
            {
                const scalar gR = hbyaG[u][comp] - pG * gradP[u][comp];
                const scalar lR = hbyaL[u][comp] - pL * gradP[u][comp];
                const scalar S = (*uLold)[u][comp] - (*uGold)[u][comp];
                const scalar rhsG = mG * gR - Mv * S;
                const scalar rhsL = mL * lR + Mv * S;
                f.UG.internalField()[u][comp] = (AL * rhsG + B * rhsL) / det;
                f.UL.internalField()[u][comp] = (B * rhsG + AG * rhsL) / det;
            }
            continue;
        }
        for (int comp = 0; comp < 3; ++comp)
        {
            const scalar gR = hbyaG[u][comp] - pG * gradP[u][comp];
            const scalar lR = hbyaL[u][comp] - pL * gradP[u][comp];
            f.UG.internalField()[u][comp] =
                ((1.0 + dragL) * gR + dragG * lR) / denom;
            f.UL.internalField()[u][comp] =
                (dragL * gR + (1.0 + dragG) * lR) / denom;
        }
    }
}

} // namespace

StepReport advanceStep(polyMesh& mesh, Fields& f, const FluidProps& fluid,
                       const DragModel& drag, const LiftModel& lift,
                       const WallLubricationModel& wallLub,
                       const HeatTransferModel& heat,
                       scalar virtualMassCoeff, const Vector& gravity,
                       const Vector& gradPImposed,
                       const Schemes& schemes, const Controls& ctl,
                       const Field<scalar>* alphaOldOld, scalar dtPrev,
                       const InterfaceCompression* sharp,
                       const SizeGroupModel* groups,
                       const TurbulentDispersionModel* turbDisp,
                       const EeTurbulenceModel* turb)
{
    if (!(ctl.dt > 0)) cfFatal("eulerEuler: non-positive time step");
    const label nC = mesh.nCells();
    StepReport rep;

    // 5.492: the step-start velocities the explicit lift and the virtual
    // mass backward difference read (the momentum solves overwrite the
    // fields in place).
    const Field<Vector> UGstep = f.UG.internalField();
    const Field<Vector> ULstep = f.UL.internalField();

    // ---- 1. phase fraction: d(alphaG)/dt + div(alphaG UG) = 0 ------------
    // The gas is its own carrier: the same upwind M-matrix transport VOF
    // documents (VoF.h), driven by the gas velocity flux. alphaL = 1 - alphaG
    // is the identity and is never transported.
    surfaceScalarField phiG(mesh, "phiG", 0.0);
    updatePhiInternal(mesh, f.UG, phiG);
    phiG.correctBoundaryFlux(f.UG);
    vof::Controls vc;
    vc.tol = ctl.linearTol;
    vc.maxIter = ctl.maxIter;
    bool converged =
        vof::advectAlpha(f.alphaG, phiG.values(), ctl.dt, schemes, vc,
                         alphaOldOld, dtPrev).converged;

    // ---- 1a. 5.558: two size-group number densities (EEGROUP) ------------
    // Both groups ride the same gas flux as the phase fraction through the
    // same upwind backward-Euler operator (reused verbatim), so a zero
    // transfer keeps alpha_k = f_k alpha_G cell by cell. The inter-group
    // transfer is explicit per cell and volume conserving to round-off.
    if (groups)
    {
        constexpr scalar kPi = 3.14159265358979323846;
        const scalar dS = groups->dSmall;
        const scalar dL = groups->dLarge;
        const scalar vS = kPi / 6.0 * dS * dS * dS;
        const scalar vL = kPi / 6.0 * dL * dL * dL;
        const scalar ratio = vL / vS;
        converged = vof::advectAlpha(f.nSmall, phiG.values(), ctl.dt, schemes,
                                     vc).converged
                    && converged;
        converged = vof::advectAlpha(f.nLarge, phiG.values(), ctl.dt, schemes,
                                     vc).converged
                    && converged;
        // 5.575: when an online pbm coalescence kernel is active it owns the
        // small->large transfer after diffusion/nucleation; skip the
        // standing constant rate here to avoid double counting.
        const scalar Kc = (groups->pbm.enabled
                           && groups->pbm.coalescenceKernel != "none")
                              ? 0.0
                              : groups->coalescence;
        const scalar Kb = groups->breakup;
        if (Kc > 0.0 || Kb > 0.0)
        {
            Field<scalar>& nS = f.nSmall.internalField();
            Field<scalar>& nL = f.nLarge.internalField();
            const scalar dts = ctl.dt;
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                scalar n1 = std::max(0.0, nS[u]);
                scalar n2 = std::max(0.0, nL[u]);
                // breakup: Kb n2 even (m^-3 s^-1), each event makes `ratio`
                // small bubbles; lam_b keeps n2' >= 0
                if (Kb > 0.0 && n2 > 0.0)
                {
                    const scalar lb = std::min(1.0, 1.0 / (dts * Kb));
                    const scalar rb = lb * dts * Kb * n2;
                    n1 += ratio * rb;
                    n2 -= rb;
                }
                // coalescence: Kc n1^2 pairs (m^-3 s^-1), each consumes
                // `ratio` small bubbles into one large; lam_c keeps n1' >= 0
                if (Kc > 0.0 && n1 > 0.0)
                {
                    const scalar lc =
                        std::min(1.0, 1.0 / (dts * ratio * Kc * n1));
                    const scalar rc = lc * dts * Kc * n1 * n1;
                    n1 -= ratio * rc;
                    n2 += rc;
                }
                nS[u] = n1;
                nL[u] = n2;
            }
        }
    }

    // ---- 1b. 5.558: interface compression (EESHARP) -----------------------
    // Explicit conservative flux phi_c = U_r (n_f.S_f) a_f(1-a_f) on the
    // post-advection alpha, internal faces only (the sum over cells is
    // identically zero), limited by the Zalesak factor
    //   R_out = min(1, a V/dt / P), R_in = min(1, (1-a) V/dt / N)
    // so alpha stays in [0,1] without clipping and never gains volume.
    if (sharp && sharp->cAlpha > 0.0)
    {
        const label nF = mesh.nFaces();
        const label nInt = mesh.nInternalFaces();
        const Field<Vector>& sf = mesh.faceSf();
        const Field<label>& own = mesh.owner();
        const Field<label>& nbr = mesh.neighbour();
        const Field<scalar>& vol = mesh.cellVolumes();
        const Field<scalar> ow = makeInternalOwnerWeights(mesh);
        const Field<scalar>& phi = phiG.values();
        Field<scalar>& a = f.alphaG.internalField();

        // cell unit interface normal grad(alpha)/|grad(alpha)|; zero where
        // the gradient is numerically absent (half-filled/empty cells carry
        // no interface normal of their own)
        const Field<Vector> g = fvc::grad(f.alphaG, schemes.grad);
        Field<Vector> nCell(static_cast<std::size_t>(nC), Vector::zero());
        for (std::size_t u = 0; u < nCell.size(); ++u)
        {
            const scalar m = mag(g[u]);
            if (m > 1e-12) nCell[u] = g[u] * (1.0 / m);
        }
        // the Weller cap U_r = min(cAlpha |phi|/|S|, max_f |phi|/|S|)
        scalar maxU = 0.0;
        for (label fI = 0; fI < nF; ++fI)
        {
            const std::size_t u = static_cast<std::size_t>(fI);
            const scalar am = mag(sf[u]);
            if (am > 0.0) maxU = std::max(maxU, std::abs(phi[u]) / am);
        }

        Field<scalar> F(static_cast<std::size_t>(nF), 0.0);
        for (label fI = 0; fI < nInt; ++fI)
        {
            const std::size_t u = static_cast<std::size_t>(fI);
            const std::size_t o = static_cast<std::size_t>(own[u]);
            const std::size_t n = static_cast<std::size_t>(nbr[u]);
            const scalar w = ow[u];
            const Vector nf = w * nCell[o] + (1.0 - w) * nCell[n];
            const scalar am = mag(sf[u]);
            if (!(am > 0.0)) continue;
            const scalar ur =
                std::min(sharp->cAlpha * std::abs(phi[u]) / am, maxU);
            if (!(ur > 0.0)) continue;
            const scalar af = w * a[o] + (1.0 - w) * a[n];
            F[u] = ur * dot(nf, sf[u]) * af * (1.0 - af);
        }

        Field<scalar> P(static_cast<std::size_t>(nC), 0.0);
        Field<scalar> N(static_cast<std::size_t>(nC), 0.0);
        for (label fI = 0; fI < nInt; ++fI)
        {
            const std::size_t u = static_cast<std::size_t>(fI);
            const std::size_t o = static_cast<std::size_t>(own[u]);
            const std::size_t n = static_cast<std::size_t>(nbr[u]);
            const scalar Ff = F[u];
            if (Ff > 0.0)
            {
                P[o] += Ff;
                N[n] += Ff;
            }
            else if (Ff < 0.0)
            {
                P[n] -= Ff;
                N[o] -= Ff;
            }
        }
        Field<scalar> Rout(static_cast<std::size_t>(nC), 1.0);
        Field<scalar> Rin(static_cast<std::size_t>(nC), 1.0);
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (P[u] > 0.0)
                Rout[u] = std::max(
                    0.0, std::min(1.0, a[u] * vol[u] / ctl.dt / P[u]));
            if (N[u] > 0.0)
                Rin[u] = std::max(
                    0.0, std::min(1.0, (1.0 - a[u]) * vol[u] / ctl.dt / N[u]));
        }
        for (label fI = 0; fI < nInt; ++fI)
        {
            const std::size_t u = static_cast<std::size_t>(fI);
            const scalar Ff = F[u];
            if (Ff == 0.0) continue;
            const std::size_t o = static_cast<std::size_t>(own[u]);
            const std::size_t n = static_cast<std::size_t>(nbr[u]);
            const scalar lam = Ff > 0.0 ? std::min(Rout[o], Rin[n])
                                        : std::min(Rout[n], Rin[o]);
            const scalar fl = lam * Ff;
            a[o] -= ctl.dt / vol[o] * fl;
            a[n] += ctl.dt / vol[n] * fl;
        }
    }

    // ---- 1b. 5.494: interphase heat transfer / thermal phase change -------
    // Uses the post-advection phase fraction with the step-start velocities
    // and temperatures; updates TG/TL in place (and alphaG through the mass
    // source for thermal phase change) before the momentum responses. The
    // mixture volume source m_dot (1/rhoG - 1/rhoL) V enters the Poisson RHS.
    Field<scalar> volumeSource; // m3/s per cell (continuity RHS)
    const bool haveThermal = heat.model != "none";
    const bool havePhaseChange = haveThermal && heat.phaseChange == "thermal";
    const bool havePbmNuc = groups && groups->pbm.enabled
                            && groups->pbm.nucleationRate > 0.0;
    scalar totalMassSource = 0; // sum(m_dot V), kg/s
    if (havePhaseChange || havePbmNuc)
        volumeSource.assign(static_cast<std::size_t>(nC), 0.0);
    if (haveThermal)
    {
        const Field<scalar>& vol = mesh.cellVolumes();
        Field<scalar>& aG = f.alphaG.internalField();
        Field<scalar>& TG = f.TG.internalField();
        Field<scalar>& TL = f.TL.internalField();
        const scalar d = heat.diameter;
        const scalar rhoG = fluid.rhoG, rhoL = fluid.rhoL;
        const scalar prG = heat.cpG * fluid.muG / heat.kG;
        const scalar prL = heat.cpL * fluid.muL / heat.kL;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (!std::isfinite(TG[u]) || !std::isfinite(TL[u]))
                cfFatal("eulerEuler: heatTransfer temperatures must be finite");
            const scalar alphaGv = aG[u];
            const scalar alphaLv = 1.0 - alphaGv;
            if (!(alphaGv > 0.0) || !(alphaLv > 0.0)) continue;
            const scalar slip = mag(ULstep[u] - UGstep[u]);
            const scalar re = rhoL * slip * d / fluid.muL;
            const scalar nuL = ranzMarshallNusselt(re, prL);
            const scalar hL = nuL * heat.kL / d;
            const scalar HL = 6.0 * alphaGv * hL / d; // a_i h_L, W/(m3 K)
            if (!havePhaseChange)
            {
                // sensible exchange only: implicit conservative pair
                const scalar CG = alphaGv * rhoG * heat.cpG;
                const scalar CL = alphaLv * rhoL * heat.cpL;
                const scalar a = HL * ctl.dt / CG;
                const scalar b = HL * ctl.dt / CL;
                const scalar D = 1.0 + a + b;
                const scalar tg = TG[u], tl = TL[u];
                TG[u] = ((1.0 + b) * tg + a * tl) / D;
                TL[u] = (b * tg + (1.0 + a) * tl) / D;
                continue;
            }
            // thermal phase change: two-resistance interface at Tsat
            const scalar nuG = ranzMarshallNusselt(re, prG);
            const scalar hG = nuG * heat.kG / d;
            const scalar HG = 6.0 * alphaGv * hG / d; // a_i h_G, W/(m3 K)
            const scalar x = TL[u] - heat.Tsat;
            const scalar y = TG[u] - heat.Tsat;
            const scalar denom = heat.latentHeat - heat.cpL * x;
            if (!(denom > 0.0))
                cfFatal("eulerEuler: heatTransfer latentHeat must exceed the"
                        " liquid bulk enthalpy cpL (TL - Tsat)");
            const scalar qL = HL * x;
            const scalar qG = HG * y;
            const scalar mDot = (qL + qG) / denom; // kg/(m3 s), >0 evaporation
            const scalar MG = alphaGv * rhoG;
            const scalar ML = alphaLv * rhoL;
            const scalar MLnew = ML - ctl.dt * mDot;
            const scalar MGnew = MG + ctl.dt * mDot;
            if (!(MLnew > 0.0) || !(MGnew > 0.0))
                cfFatal("eulerEuler: thermal phase change exhausted a phase in"
                        " one step (reduce dt)");
            const scalar EL = ML * heat.cpL * x
                             - ctl.dt * (qL + mDot * heat.cpL * x);
            const scalar EG = MG * (heat.latentHeat + heat.cpG * y)
                              - ctl.dt * qG + ctl.dt * mDot * heat.latentHeat;
            TL[u] = heat.Tsat + EL / (MLnew * heat.cpL);
            TG[u] = heat.Tsat + (EG / MGnew - heat.latentHeat) / heat.cpG;
            aG[u] = alphaGv + ctl.dt * mDot / rhoG;
            volumeSource[u] = mDot * (1.0 / rhoG - 1.0 / rhoL) * vol[u];
            totalMassSource += mDot * vol[u];
        }
    }

    // ---- 1c. 5.575 (PBMEE): online PBM closure ---------------------------
    // Runs after the thermal/phase-change block on the post-advection group
    // fields: (1) conservative explicit Fickian diffusion of nSmall/nLarge;
    // (2) nucleation J into the small group with the matching gas volume and
    // mass transfer (liquid -> gas, continuity volume source); (3) optional
    // constant or Kolmogorov-turbulent coalescence kernel using the same
    // volume-conserving pair transfer as 5.558. No velocities are touched.
    scalar pbmNucRate = 0, pbmNucMass = 0, pbmCoal = 0, pbmDiff = 0;
    if (groups && groups->pbm.enabled)
    {
        const SizeGroupPbm& sk = groups->pbm;
        constexpr scalar kPi = 3.14159265358979323846;
        const scalar dS = groups->dSmall;
        const scalar dL = groups->dLarge;
        const scalar vS = kPi / 6.0 * dS * dS * dS;
        const scalar vL = kPi / 6.0 * dL * dL * dL;
        const scalar ratio = vL / vS;
        const scalar dts = ctl.dt;
        const Field<scalar>& vol = mesh.cellVolumes();
        Field<scalar>& nS = f.nSmall.internalField();
        Field<scalar>& nL = f.nLarge.internalField();
        Field<scalar>& aG = f.alphaG.internalField();
        const scalar rhoG = fluid.rhoG, rhoL = fluid.rhoL;

        // (1) group diffusion: explicit conservative internal-face flux
        if (sk.diffusivity > 0.0)
        {
            const label nInt = mesh.nInternalFaces();
            const Field<Vector>& cc = mesh.cellCentres();
            const Field<Vector>& sf = mesh.faceSf();
            const Field<label>& own = mesh.owner();
            const Field<label>& nbr = mesh.neighbour();
            auto diffuse = [&](Field<scalar>& n) {
                Field<scalar> delta(static_cast<std::size_t>(nC), 0.0);
                for (label fI = 0; fI < nInt; ++fI)
                {
                    const std::size_t f = static_cast<std::size_t>(fI);
                    const std::size_t o = static_cast<std::size_t>(own[f]);
                    const std::size_t nb = static_cast<std::size_t>(nbr[f]);
                    const scalar area = mag(sf[f]);
                    const scalar dist = mag(cc[nb] - cc[o]);
                    if (!(area > 0.0) || !(dist > 0.0)) continue;
                    const scalar rate = sk.diffusivity * area / dist
                                        * (n[nb] - n[o]); // number/s
                    pbmDiff += std::abs(rate);
                    delta[o] += dts * rate / vol[o];
                    delta[nb] -= dts * rate / vol[nb];
                }
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    n[u] += delta[u];
                    if (n[u] < 0.0) n[u] = 0.0;
                }
            };
            diffuse(nS);
            diffuse(nL);
        }

        // (2) nucleation: J new small bubbles per m3 per s; the gas volume
        // and liquid->gas mass transfer are consistent with alphaG.
        if (sk.nucleationRate > 0.0)
        {
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar room = 1.0 - aG[u];
                if (!(room > 0.0)) continue;
                scalar dn = dts * sk.nucleationRate; // 1/m3 per step
                const scalar maxDn = room / vS;
                if (dn > maxDn) dn = maxDn;
                nS[u] += dn;
                aG[u] += dn * vS;
                const scalar mDot = rhoG * dn * vS / dts; // kg/(m3 s)
                volumeSource[u] += mDot * (1.0 / rhoG - 1.0 / rhoL) * vol[u];
                pbmNucRate += (dn / dts) * vol[u];
                pbmNucMass += mDot * vol[u];
            }
        }

        // (3) coalescence kernel: small+small -> large, volume conserving
        if (sk.coalescenceKernel != "none" && sk.kernelCoefficient > 0.0)
        {
            scalar Kc = sk.kernelCoefficient;
            if (sk.coalescenceKernel == "turbulent")
                Kc *= std::pow(sk.dissipation, 1.0 / 3.0)
                      * std::pow(dS + dL, 7.0 / 3.0);
            if (Kc > 0.0)
            {
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar n1 = std::max(0.0, nS[u]);
                    const scalar n2 = std::max(0.0, nL[u]);
                    if (!(n1 > 0.0)) continue;
                    const scalar lc =
                        std::min(1.0, 1.0 / (dts * ratio * Kc * n1));
                    const scalar rc = lc * dts * Kc * n1 * n1;
                    nS[u] = n1 - ratio * rc;
                    nL[u] = n2 + rc;
                    pbmCoal += (rc / dts) * vol[u];
                }
            }
        }
    }

    const Field<scalar> aGCell = f.alphaG.internalField();
    Field<scalar> aLCell(static_cast<std::size_t>(nC));
    for (std::size_t u = 0; u < static_cast<std::size_t>(nC); ++u)
        aLCell[u] = 1.0 - aGCell[u];
    const Field<scalar> aGFace = fvc::interpolate(f.alphaG);
    Field<scalar> aLFace(static_cast<std::size_t>(mesh.nFaces()));
    for (std::size_t u = 0; u < aLFace.size(); ++u)
        aLFace[u] = 1.0 - aGFace[u];

    // ---- 1d. 5.577 (EEMTURB): local mixture k-epsilon source update ------
    // Evaluated before the momentum solve (step-start UL/UG and post-transport
    // alpha), committed after the correctors so this step's turbulent
    // dispersion still reads the step-start k/eps fields (first step: k0/eps0).
    Field<scalar> turbKNext, turbEpsNext, turbProdCell, turbBubbleCell;
    Field<Vector> wallShearForce; // 5.582 per-volume mixture wall shear
    if (turb && turb->enabled)
    {
        const FieldView viewL = viewOf(f.UL);
        Field<Vector> gradUL[3];
        for (int comp = 0; comp < 3; ++comp)
        {
            Field<scalar> compField(static_cast<std::size_t>(nC));
            for (std::size_t u = 0; u < compField.size(); ++u)
                compField[u] = ULstep[u][comp];
            gradUL[comp] = fvc::grad(mesh, compField,
                                     makeFaceValueFn(mesh, viewL, comp),
                                     schemes.grad);
        }
        turbKNext.assign(static_cast<std::size_t>(nC), 0.0);
        turbEpsNext.assign(static_cast<std::size_t>(nC), 0.0);
        turbProdCell.assign(static_cast<std::size_t>(nC), 0.0);
        turbBubbleCell.assign(static_cast<std::size_t>(nC), 0.0);
        Field<scalar> kBase = f.k.internalField();
        Field<scalar> epsBase = f.epsilon.internalField();
        if (turb->transport)
        {
            // 5.579: operator-split advection (implicit upwind M-matrix on
            // the gas flux) followed by explicit conservative diffusion. The
            // source step below then uses this transported (k, eps) base.
            const std::string ddtT = schemes.ddtFor("alpha");
            if (ddtT != "Euler" && ddtT != "CrankNicolson")
                cfFatal("eulerEuler: turbulence transport advects through"
                        " vof::advectAlpha, so schemes ddt for alpha must be"
                        " Euler or CrankNicolson (got '" + ddtT + "')");
            volScalarField kAdv(mesh, "kAdv", 0.0);
            volScalarField epsAdv(mesh, "epsAdv", 0.0);
            kAdv.internalField() = kBase;
            epsAdv.internalField() = epsBase;
            vof::Controls vcT;
            vcT.tol = ctl.linearTol;
            vcT.maxIter = ctl.maxIter;
            converged = vof::advectAlpha(kAdv, phiG.values(), ctl.dt,
                                         schemes, vcT).converged && converged;
            converged = vof::advectAlpha(epsAdv, phiG.values(), ctl.dt,
                                         schemes, vcT).converged && converged;
            kBase = kAdv.internalField();
            epsBase = epsAdv.internalField();
            Field<scalar> nutCell(static_cast<std::size_t>(nC), 0.0);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar kk = std::max(kBase[u], 1e-30);
                const scalar ee = std::max(epsBase[u], 1e-30);
                nutCell[u] = turb->Cmu * kk * kk / ee;
            }
            const label nInt = mesh.nInternalFaces();
            const Field<Vector>& cc = mesh.cellCentres();
            const Field<Vector>& sf = mesh.faceSf();
            const Field<label>& own = mesh.owner();
            const Field<label>& nbr = mesh.neighbour();
            const Field<scalar>& vol = mesh.cellVolumes();
            auto diffuse = [&](Field<scalar>& s, scalar sigma) {
                Field<scalar> delta(static_cast<std::size_t>(nC), 0.0);
                for (label fI = 0; fI < nInt; ++fI)
                {
                    const std::size_t f = static_cast<std::size_t>(fI);
                    const std::size_t o = static_cast<std::size_t>(own[f]);
                    const std::size_t nb = static_cast<std::size_t>(nbr[f]);
                    const scalar area = mag(sf[f]);
                    const scalar dist = mag(cc[nb] - cc[o]);
                    if (!(area > 0.0) || !(dist > 0.0)) continue;
                    const scalar dFace = 0.5 * (nutCell[o] + nutCell[nb])
                                         / sigma;
                    const scalar rate = dFace * area / dist * (s[nb] - s[o]);
                    delta[o] += ctl.dt * rate / vol[o];
                    delta[nb] -= ctl.dt * rate / vol[nb];
                }
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    s[u] = std::max(s[u] + delta[u], 1e-30);
                }
            };
            diffuse(kBase, turb->sigmaK);
            diffuse(epsBase, turb->sigmaEps);
        }
        const Field<scalar>& aGNow = f.alphaG.internalField();
        // 5.580 (EEWALLFUNC): algebraic equilibrium wall states for owner
        // cells of declared wall faces. The nearest wall face (smallest
        // positive plane distance) sets y and the wall normal.
        Field<scalar> wallK(static_cast<std::size_t>(nC), 1e-30);
        Field<scalar> wallEps(static_cast<std::size_t>(nC), 1e-30);
        Field<scalar> wallProd(static_cast<std::size_t>(nC), 0.0);
        Field<scalar> wallDist(static_cast<std::size_t>(nC),
                               std::numeric_limits<scalar>::max());
        std::vector<char> wallFlag(static_cast<std::size_t>(nC), 0);
        if (turb->wallFunction)
        {
            std::vector<char> isWall(mesh.patches().size(), 0);
            for (label pid : ctl.wallPatches)
                if (pid >= 0 && pid < static_cast<label>(isWall.size()))
                    isWall[static_cast<std::size_t>(pid)] = 1;
            const Field<label>& patchOfFace = mesh.facePatchMap();
            const Field<Vector>& faceC = mesh.faceCentres();
            const Field<Vector>& faceS = mesh.faceSf();
            const Field<Vector>& cc = mesh.cellCentres();
            const Field<label>& own = mesh.owner();
            std::vector<Vector> wallNormal(static_cast<std::size_t>(nC),
                                           Vector::zero());
            std::vector<scalar> wallArea(static_cast<std::size_t>(nC), 0.0);
            for (label fI = mesh.nInternalFaces(); fI < mesh.nFaces(); ++fI)
            {
                const std::size_t f = static_cast<std::size_t>(fI);
                const label pid = patchOfFace[f];
                if (pid < 0 || pid >= static_cast<label>(isWall.size())
                    || !isWall[static_cast<std::size_t>(pid)])
                    continue;
                const scalar am = mag(faceS[f]);
                if (!(am > 0.0)) continue;
                const Vector inward = faceS[f] * (-1.0 / am);
                const std::size_t o = static_cast<std::size_t>(own[f]);
                const scalar d = dot(cc[o] - faceC[f], inward);
                if (d > 0.0 && d < wallDist[o])
                {
                    wallDist[o] = d;
                    wallNormal[o] = inward;
                    wallArea[o] = am;
                    wallFlag[o] = 1;
                }
            }
            const scalar sqrtCmu = std::sqrt(turb->Cmu);
            if (turb->wallShear)
                wallShearForce.assign(static_cast<std::size_t>(nC),
                                      Vector::zero());
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                if (!wallFlag[u]) continue;
                const scalar a = std::min(1.0, std::max(0.0, aGNow[u]));
                const scalar rhoMix = a * fluid.rhoG + (1.0 - a) * fluid.rhoL;
                const scalar muMix = a * fluid.muG + (1.0 - a) * fluid.muL;
                if (!(rhoMix > 0.0) || !(muMix > 0.0)) continue;
                const scalar nu = muMix / rhoMix;
                const Vector uMix = (a * fluid.rhoG * UGstep[u]
                                     + (1.0 - a) * fluid.rhoL * ULstep[u])
                                    / rhoMix;
                const Vector& nW = wallNormal[u];
                const Vector uTan = uMix - nW * dot(uMix, nW);
                const scalar Ut = mag(uTan);
                const scalar y = wallDist[u];
                scalar uTau = 0.0;
                if (Ut > 0.0 && y > 0.0 && nu > 0.0)
                {
                    const scalar uLam = turb->yPlusLam * nu / y;
                    const scalar ks = turb->roughnessHeight;
                    const scalar Cs = turb->roughnessConstant;
                    const scalar roughLam =
                        1.0 + Cs * ks * uLam / nu;
                    const scalar uLogMin =
                        (uLam / turb->kappa)
                        * std::log(turb->E * turb->yPlusLam / roughLam);
                    if (Ut <= uLogMin)
                    {
                        // viscous (linear) sublayer branch
                        uTau = std::sqrt(Ut * nu / y);
                    }
                    else
                    {
                        // log law: g(u)=u/kappa*ln(E y u/nu
                        //                         /(1+Cs ks u/nu)) - Ut = 0
                        auto gLog = [&](scalar uu) {
                            const scalar rough =
                                1.0 + Cs * ks * uu / nu;
                            return (uu / turb->kappa)
                                       * std::log(turb->E * y * uu / nu
                                                  / rough) - Ut;
                        };
                        scalar lo = uLam;
                        scalar hi = std::max(2.0 * lo,
                                             std::sqrt(Ut * nu / y));
                        while (gLog(hi) <= 0.0 && hi < 1e12) hi *= 2.0;
                        for (int it = 0; it < 100; ++it)
                        {
                            const scalar mid = 0.5 * (lo + hi);
                            if (gLog(mid) > 0.0) hi = mid; else lo = mid;
                        }
                        uTau = 0.5 * (lo + hi);
                    }
                    const scalar kw = uTau * uTau / sqrtCmu;
                    const scalar ew = uTau * uTau * uTau / (turb->kappa * y);
                    wallK[u] = std::max(kw, 1e-30);
                    wallEps[u] = std::max(ew, 1e-30);
                    wallProd[u] = std::max(ew, 0.0);
                    if (turb->wallShear && wallArea[u] > 0.0
                        && Ut > 0.0 && wallDist[u] > 0.0)
                    {
                        const scalar volU = mesh.cellVolumes()[u];
                        if (volU > 0.0)
                            wallShearForce[u] =
                                uTan * (-rhoMix * uTau * uTau
                                        * wallArea[u] / (Ut * volU));
                    }
                }
                else
                {
                    wallK[u] = 1e-30;
                    wallEps[u] = 1e-30;
                    wallProd[u] = 0.0;
                }
            }
        }
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar g00 = gradUL[0][u][0], g01 = gradUL[0][u][1],
                         g02 = gradUL[0][u][2];
            const scalar g10 = gradUL[1][u][0], g11 = gradUL[1][u][1],
                         g12 = gradUL[1][u][2];
            const scalar g20 = gradUL[2][u][0], g21 = gradUL[2][u][1],
                         g22 = gradUL[2][u][2];
            const scalar s01 = 0.5 * (g01 + g10);
            const scalar s02 = 0.5 * (g02 + g20);
            const scalar s12 = 0.5 * (g12 + g21);
            const scalar S2 = 2.0 * (g00 * g00 + g11 * g11 + g22 * g22
                                     + 2.0 * (s01 * s01 + s02 * s02
                                              + s12 * s12));
            const scalar kOld = std::max(kBase[u], 1e-30);
            const scalar epsOld = std::max(epsBase[u], 1e-30);
            const scalar nut = turb->Cmu * kOld * kOld / epsOld;
            const scalar P = nut * S2;
            scalar Pb = 0.0;
            if (turb->bubbleInduced)
            {
                const scalar a = aGNow[u];
                const scalar slip = mag(ULstep[u] - UGstep[u]);
                Pb = turb->bubbleCoefficient * a * (1.0 - a)
                     * slip * slip * slip / turb->bubbleDiameter;
            }
            if (turb->wallFunction && wallFlag[u])
            {
                // 5.580: algebraic wall-function Dirichlet state overrides
                // the local source update in wall-adjacent owner cells.
                turbProdCell[u] = wallProd[u];
                turbBubbleCell[u] = Pb;
                turbKNext[u] = wallK[u];
                turbEpsNext[u] = wallEps[u];
            }
            else
            {
                turbProdCell[u] = P;
                turbBubbleCell[u] = Pb;
                const scalar Ptot = P + Pb;
                const scalar kNew = kOld + ctl.dt * (Ptot - epsOld);
                const scalar epsNew = epsOld
                    + ctl.dt * (turb->C1 * epsOld / kOld * Ptot
                                - turb->C2 * epsOld * epsOld / kOld);
                turbKNext[u] = std::max(kNew, 1e-30);
                turbEpsNext[u] = std::max(epsNew, 1e-30);
            }
        }
    }

    // ---- 2. pressure-free momentum response of each phase ----------------
    const Field<scalar> K = dragCoefficient(f, fluid, drag, groups);
    // 5.492/5.493: explicit non-drag interphase forces on the dispersed gas
    // (equal and opposite on the liquid): shear lift and Antal wall
    // lubrication, evaluated at the step-start velocities and the new phase
    // fraction; they enter both momentum responses, so HbyA carries them.
    Field<Vector> gasForce;
    Field<Vector> liqForce;
    const Field<Vector>* interphaseGas = nullptr;
    const Field<Vector>* interphaseLiq = nullptr;
    const bool haveLift = lift.model != "none";
    const bool haveWall = wallLub.model != "none";
    const bool haveTurb = turbDisp && turbDisp->model != "none"
                          && turbDisp->coefficient > 0.0;
    const bool haveWallShear = turb && turb->enabled && turb->wallFunction
                               && turb->wallShear
                               && !wallShearForce.empty();
    if (haveLift || haveWall || haveTurb || haveWallShear)
    {
        gasForce.assign(static_cast<std::size_t>(nC), Vector::zero());
        if (haveLift)
        {
            const Field<Vector> lf = liftForce(f, fluid, lift, schemes);
            for (std::size_t u = 0; u < gasForce.size(); ++u) gasForce[u] += lf[u];
        }
        if (haveWall)
        {
            const Field<Vector> wf =
                wallLubricationForce(f, fluid, wallLub, ctl.wallPatches);
            for (std::size_t u = 0; u < gasForce.size(); ++u) gasForce[u] += wf[u];
        }
        if (haveTurb)
        {
            const Field<Vector> tf =
                turbulentDispersionForce(f, fluid, *turbDisp, schemes, turb);
            for (std::size_t u = 0; u < gasForce.size(); ++u) gasForce[u] += tf[u];
        }
        liqForce.assign(static_cast<std::size_t>(nC), Vector::zero());
        for (std::size_t u = 0; u < liqForce.size(); ++u) liqForce[u] = -gasForce[u];
        if (haveWallShear)
        {
            // 5.582: add the mixture wall shear split by phase mass share so
            // both phases see the same acceleration F/rho_m and the total
            // force on the cell stays exactly F_wall.
            for (std::size_t u = 0; u < gasForce.size(); ++u)
            {
                const scalar a = std::min(1.0, std::max(0.0, aGCell[u]));
                const scalar rhoMix = a * fluid.rhoG
                                      + (1.0 - a) * fluid.rhoL;
                if (!(rhoMix > 0.0)) continue;
                const scalar wG = a * fluid.rhoG / rhoMix;
                gasForce[u] += wallShearForce[u] * wG;
                liqForce[u] += wallShearForce[u] * (1.0 - wG);
            }
        }
        interphaseGas = &gasForce;
        interphaseLiq = &liqForce;
    }
    converged = solvePhaseMomentum(mesh, f.UG, aGCell, fluid.rhoG, fluid.muG,
                                   aGFace, gravity, schemes, ctl.dt,
                                   ctl.linearTol, ctl.maxIter, ctl.nonOrth,
                                   interphaseGas)
                && converged;
    converged = solvePhaseMomentum(mesh, f.UL, aLCell, fluid.rhoL, fluid.muL,
                                   aLFace, gravity, schemes, ctl.dt,
                                   ctl.linearTol, ctl.maxIter, ctl.nonOrth,
                                   interphaseLiq)
                && converged;
    // 5.492: added-mass coefficient per volume M = Cvm alphaG rhoL; the
    // pointers stay null when the feature is off (bit-identical default).
    Field<scalar> vmMass;
    const Field<scalar>* vmPtr = nullptr;
    const Field<Vector>* vmOldG = nullptr;
    const Field<Vector>* vmOldL = nullptr;
    if (virtualMassCoeff > 0.0)
    {
        vmMass.resize(static_cast<std::size_t>(nC));
        for (std::size_t u = 0; u < vmMass.size(); ++u)
            vmMass[u] = virtualMassCoeff * aGCell[u] * fluid.rhoL;
        vmPtr = &vmMass;
        vmOldG = &UGstep;
        vmOldL = &ULstep;
    }
    const Field<Vector> HbyA_G = f.UG.internalField();
    const Field<Vector> HbyA_L = f.UL.internalField();

    // The Poisson's face mobility is the same phase-mass response the drag
    // pair applies to the velocities: alpha_k dt/rho_k, interpolated to faces.
    Field<scalar> mobG(static_cast<std::size_t>(nC), ctl.dt / fluid.rhoG);
    Field<scalar> mobL(static_cast<std::size_t>(nC), ctl.dt / fluid.rhoL);
    const Field<scalar> mobGf = interpolateToFaces(mesh, mobG);
    const Field<scalar> mobLf = interpolateToFaces(mesh, mobL);
    Field<scalar> gammaFace(static_cast<std::size_t>(mesh.nFaces()));
    for (std::size_t u = 0; u < gammaFace.size(); ++u)
        gammaFace[u] = aGFace[u] * mobGf[u] + aLFace[u] * mobLf[u];

    // ---- 3. correctors: coupled drag pair + mixture-continuity Poisson ---
    Field<Vector> gradP = fvc::grad(f.p, schemes.grad);
    for (Vector& g : gradP) g = g + gradPImposed;
    surfaceScalarField phiMix(mesh, "phiMix", 0.0);
    for (int corr = 0; corr < std::max(1, ctl.correctors); ++corr)
    {
        applyDragPair(f, HbyA_G, HbyA_L, aGCell, aLCell, K, fluid, ctl.dt, gradP,
                      vmPtr, vmOldG, vmOldL);

        surfaceScalarField phiGc(mesh, "phiGc", 0.0);
        updatePhiInternal(mesh, f.UG, phiGc);
        phiGc.correctBoundaryFlux(f.UG);
        surfaceScalarField phiLc(mesh, "phiLc", 0.0);
        updatePhiInternal(mesh, f.UL, phiLc);
        phiLc.correctBoundaryFlux(f.UL);
        for (std::size_t u = 0; u < phiMix.values().size(); ++u)
            phiMix.values()[u] = aGFace[u] * phiGc.values()[u]
                               + aLFace[u] * phiLc.values()[u];

        const Field<scalar> divPhi = fvc::divPhi(mesh, phiMix.values());
        fvMatrix pEqn(mesh, viewOf(f.p), "pEqn");
        pEqn.schemes() = schemes;
        pEqn.schemes().relaxation = 1.0;
        pEqn.solution()[0] = f.p.internalField();
        fvm::laplacianFace(pEqn, gammaFace, schemes.laplacian, -1);
        for (label c = 0; c < nC; ++c)
            pEqn.addRhs(c, 0, -divPhi[static_cast<std::size_t>(c)]);
        // 5.494/5.575: phase-change + PBM nucleation volume source
        // m_dot (1/rhoG - 1/rhoL) V
        if (havePhaseChange || havePbmNuc)
            for (label c = 0; c < nC; ++c)
                pEqn.addRhs(c, 0, volumeSource[static_cast<std::size_t>(c)]);
        const SolverReport pRep = pEqn.solve(
            fvMatrix::Controls{ctl.linearTol, ctl.maxIter, ctl.nonOrth, "", nullptr});
        converged = pRep.converged && converged;
        f.p.internalField() = pEqn.solution()[0];
        gradP = fvc::grad(f.p, schemes.grad);
        for (Vector& g : gradP) g = g + gradPImposed;
    }

    // the velocities the step ends on: the drag pair at the final grad(p),
    // so the reported state is the one the pressure was closed against
    applyDragPair(f, HbyA_G, HbyA_L, aGCell, aLCell, K, fluid, ctl.dt, gradP,
                  vmPtr, vmOldG, vmOldL);

    if (turb && turb->enabled)
    {
        f.k.internalField() = turbKNext;
        f.epsilon.internalField() = turbEpsNext;
    }

    // ---- 4. report --------------------------------------------------------
    rep.alphaMin = f.alphaG.min();
    rep.alphaMax = f.alphaG.max();
    rep.massG = phaseMass(mesh, f.alphaG.internalField(), fluid.rhoG);
    rep.massL = phaseMass(mesh, aLCell, fluid.rhoL);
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
    rep.UGz = f.UG.internalField()[static_cast<std::size_t>(probe)];
    rep.ULz = f.UL.internalField()[static_cast<std::size_t>(probe)];
    rep.UGprobe = rep.UGz;
    rep.ULprobe = rep.ULz;
    if (haveThermal)
    {
        rep.TGprobe = f.TG.internalField()[static_cast<std::size_t>(probe)];
        rep.TLprobe = f.TL.internalField()[static_cast<std::size_t>(probe)];
        rep.massSource = totalMassSource;
    }
    rep.pbmNucleationRate = pbmNucRate;
    rep.pbmNucleatedMass = pbmNucMass;
    rep.pbmCoalescence = pbmCoal;
    rep.pbmDiffusion = pbmDiff;
    if (groups && groups->pbm.enabled)
    {
        rep.pbmN1Probe = f.nSmall.internalField()[static_cast<std::size_t>(probe)];
        rep.pbmN2Probe = f.nLarge.internalField()[static_cast<std::size_t>(probe)];
    }
    if (turb && turb->enabled)
    {
        const std::size_t pu = static_cast<std::size_t>(probe);
        rep.kProbe = f.k.internalField()[pu];
        rep.epsProbe = f.epsilon.internalField()[pu];
        rep.nutProbe = turb->Cmu * rep.kProbe * rep.kProbe / rep.epsProbe;
        rep.turbProdProbe = turbProdCell[pu];
        rep.bubbleProdProbe = turbBubbleCell[pu];
    }
    rep.continuityError = continuityError(mesh, phiMix);
    rep.converged = converged;
    return rep;
}

} // namespace cf::eulerEuler
