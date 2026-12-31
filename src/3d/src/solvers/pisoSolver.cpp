#include "cf/fvm/PisoSolver.h"

#include <algorithm>
#include <array>
#include <cmath>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/Ale.h"
#include "cf/fvm/AmgPreconditioner.h"
#include "cf/fvm/OutletBackflow.h"
#include "cf/fvm/PressureCorrection.h"

namespace cf
{

namespace
{

// 5.678 (K3): Crank-Nicolson theta split helpers. The implicit half rides the
// ordinary fvm::div / fvm::laplacian on theta*phi and theta*nu; these two
// functions evaluate the SAME two-point convection and corrected diffusion
// operators on the old time level so the remaining (1-theta) weight can be
// added to the right-hand side. Byte gate: theta=1 must reproduce the Euler
// assembly bit for bit (oc == 0 skips both helpers entirely).
bool cnTwoPointDiv(const std::string& s)
{
    return s.empty() || s == "upwind" || s == "linear" || s == "blend";
}

Field<Vector> explicitDivOld(const polyMesh& mesh, volVectorField& U,
                             const Field<Vector>& Uold,
                             const Field<scalar>& phi, const std::string& scheme,
                             scalar blendCoeff)
{
    const label nC = mesh.nCells();
    Field<Vector> out(static_cast<std::size_t>(nC), Vector::zero());
    const scalar alpha = scheme == "blend" ? blendCoeff
                         : (scheme == "linear" ? 1.0 : 0.0);
    const Field<scalar> ow = makeInternalOwnerWeights(mesh);
    const auto& own = mesh.owner();
    const auto& nb = mesh.neighbour();
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar p = phi[u];
        const label o = own[u];
        if (f < mesh.nInternalFaces())
        {
            const label n = nb[u];
            scalar wPo = p >= 0 ? 1.0 : 0.0;
            scalar wNo = p >= 0 ? 0.0 : 1.0;
            if (alpha > 0.0)
            {
                const scalar c = ow[u];
                wPo = alpha * c + (1.0 - alpha) * wPo;
                wNo = alpha * (1.0 - c) + (1.0 - alpha) * wNo;
            }
            const Vector flux = p * (wPo * Uold[static_cast<std::size_t>(o)]
                                   + wNo * Uold[static_cast<std::size_t>(n)]);
            out[static_cast<std::size_t>(o)] += flux;
            out[static_cast<std::size_t>(n)] -= flux;
        }
        else
        {
            if (mesh.cyclicPartner(f) >= 0)
                cfFatal("PISO: CrankNicolson momentum does not carry the cyclic"
                        " boundary seam in the old-time convection operator");
            Vector faceU(Vector::zero());
            for (int comp = 0; comp < 3; ++comp)
            {
                scalar cB = 0, kB = 0;
                U.linearise(f, comp, cB, kB);
                faceU[comp] = cB * Uold[static_cast<std::size_t>(o)][comp] + kB;
            }
            out[static_cast<std::size_t>(o)] += p * faceU;
        }
    }
    return out;
}

Field<Vector> explicitLapNegOld(const polyMesh& mesh, volVectorField& U,
                                const Field<Vector>& Uold, scalar nu,
                                const std::string& lapScheme,
                                const std::string& gradScheme)
{
    const label nC = mesh.nCells();
    Field<Vector> out(static_cast<std::size_t>(nC), Vector::zero());
    if (lapScheme == "none" || nu == 0.0) return out;
    const bool corrected = lapScheme == "corrected";
    const std::size_t nc = static_cast<std::size_t>(nC);
    std::array<Field<Vector>, 3> g;
    if (corrected)
    {
        for (int comp = 0; comp < 3; ++comp)
        {
            Field<scalar> data(nc, 0.0);
            for (label c = 0; c < nC; ++c)
                data[static_cast<std::size_t>(c)] =
                    Uold[static_cast<std::size_t>(c)][comp];
            auto faceVal = makeFaceValueFn(mesh, viewOf(U), comp);
            g[static_cast<std::size_t>(comp)] =
                fvc::grad(mesh, data, faceVal, gradScheme);
        }
    }
    const Field<scalar> ow = makeInternalOwnerWeights(mesh);
    const auto& own = mesh.owner();
    const auto& nb = mesh.neighbour();
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const Vector d = mesh.deltaCoeffVec()[u];
        const scalar d2 = mag2(d);
        if (d2 <= 0.0) cfFatal("PISO: CrankNicolson diffusion hit a zero face distance");
        const scalar coef = nu * dot(mesh.faceSf()[u], d) / d2;
        const label o = own[u];
        const std::size_t uo = static_cast<std::size_t>(o);
        Vector flux(Vector::zero());
        if (f < mesh.nInternalFaces())
        {
            const label n = nb[u];
            const std::size_t un = static_cast<std::size_t>(n);
            for (int comp = 0; comp < 3; ++comp)
                flux[comp] = coef * (Uold[uo][comp] - Uold[un][comp]);
            if (corrected)
            {
                const scalar dm = mag(d);
                const Vector dh = d / dm;
                const Vector sfv = mesh.faceSf()[u];
                const Vector cfVec = sfv - dh * dot(sfv, dh);
                for (int comp = 0; comp < 3; ++comp)
                {
                    const auto& gc = g[static_cast<std::size_t>(comp)];
                    const Vector gradF = ow[u] * gc[uo] + (1.0 - ow[u]) * gc[un];
                    flux[comp] += nu * dot(cfVec, gradF);
                }
            }
            out[uo] += flux;
            out[un] -= flux;
        }
        else
        {
            if (mesh.cyclicPartner(f) >= 0)
                cfFatal("PISO: CrankNicolson momentum does not carry the cyclic"
                        " boundary seam in the old-time diffusion operator");
            Vector bc(Vector::zero());
            for (int comp = 0; comp < 3; ++comp)
            {
                scalar cB = 0, kB = 0;
                U.linearise(f, comp, cB, kB);
                bc[comp] = cB * Uold[uo][comp] + kB;
            }
            for (int comp = 0; comp < 3; ++comp)
                flux[comp] = coef * (Uold[uo][comp] - bc[comp]);
            if (corrected)
            {
                const scalar dm = mag(d);
                const Vector dh = d / dm;
                const Vector sfv = mesh.faceSf()[u];
                const Vector cfVec = sfv - dh * dot(sfv, dh);
                for (int comp = 0; comp < 3; ++comp)
                {
                    const Vector gradF = g[static_cast<std::size_t>(comp)][uo];
                    flux[comp] += nu * dot(cfVec, gradF);
                }
            }
            out[uo] += flux;
        }
    }
    return out;
}

} // namespace

void loadDualTime(const Dictionary& pisoBlock, PisoControls& ctl)
{
    if (!pisoBlock.has("dualTime")) return;      // the single-pass step, unchanged
    const Dictionary& d = pisoBlock.getDict("dualTime");
    ctl.dual.on = true;
    ctl.dual.innerTol = d.getScalarOr("innerTol", ctl.dual.innerTol);
    ctl.dual.maxInner = static_cast<int>(d.getScalarOr("maxInner",
                                                       static_cast<scalar>(
                                                           ctl.dual.maxInner)));
    ctl.dual.cfl = d.getScalarOr("cfl", ctl.dual.cfl);
    ctl.dual.localTimeScale = d.getWordOr("localTimeScale", "true") != "false";
    if (!(ctl.dual.innerTol > 0.0))
        cfFatal("piso dualTime innerTol must be positive: zero asks for an inner"
                " loop that can never end");
    if (ctl.dual.maxInner < 2)
        cfFatal("piso dualTime maxInner must be at least 2: one pass is not an"
                " iteration, it is the single-pass step that already happens"
                  " without this block");
    if (!(ctl.dual.cfl > 0.0))
        cfFatal("piso dualTime cfl must be positive: a non-positive CFL sets the"
                " pseudo-time step to zero, which is a stiff source, not a"
                  " relaxation");
    for (const std::string& k : d.keys())
    {
        if (k == "innerTol" || k == "maxInner" || k == "cfl"
            || k == "localTimeScale") continue;
        cfFatal("piso dualTime declares unknown key '" + k + "'");
    }
}

PisoStepResult solveTransientIncompressiblePiso(polyMesh& mesh,
                                                volVectorField& U,
                                                volScalarField& p,
                                                surfaceScalarField& phi,
                                                scalar nu,
                                                const Schemes& schemes,
                                                const PisoControls& ctl,
                                                IEddyViscosity* turb,
                                                IEnergyCoupling* energy)
{
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    PisoStepResult res;

    // 5.418 (W4): AMG setup cache -- the caller's when one is handed over
    // (reuse across steps), else local to this step (reuse across the
    // pressure correctors, whose matrix is the same operator).
    AmgSetupCache amgLocal;
    // FL2 (W4): a caller that brings no cache of its own still gets the
    // declared reuse ceiling; amgLocal is the default below.
    amgLocal.reuseTol = ctl.amgReuseTol;
    AmgSetupCache* amgCache = ctl.amgCache ? ctl.amgCache : &amgLocal;

    if (ctl.dt <= 0) cfFatal("PISO: non-positive time step");

    // 5.482 (VARDEN): variable-density momentum. Non-null densityEos switches
    // the step from the kinematic equation to the mass-based one:
    //   rho V dU/dt + div(rho_f phi, U) - div(mu grad U) = -V grad(p) + rho V f
    //   div(rho_f phi) = 0,  mu = rho nu,  p in Pa,  phi still volumetric;
    // with rho re-priced from the ABSOLUTE pressure at the start of the step
    // (one EOS lag; density frozen while this step's equations are solved).
    // Anything the mass-based assembly does not carry is refused here rather
    // than silently dropped; null leaves every existing step byte for byte.
    const bool varDen = ctl.densityEos != nullptr;
    if (varDen)
    {
        if (!ctl.props)
            cfFatal("PISO: variable-density momentum needs the properties"
                    " provider for rho and nu (IProperties); none was passed");
        if (ctl.dual.on)
            cfFatal("PISO: variable-density momentum does not carry dualTime:"
                    " the pseudo-time term is priced on V/dtau, not rho V/dtau,"
                    " so a converged inner loop would relax a different"
                    " equation; run without dualTime{}");
        if (ctl.compressibility)
            cfFatal("PISO: variable-density momentum and Wood compressibility"
                    " are two different pressure closures; pick one");
        if (ctl.porous || ctl.mrf || ctl.cellForce || ctl.continuitySource
            || ctl.cellInvRho || ctl.meshVertexVel || ctl.cellVolumesOld)
            cfFatal("PISO: variable-density momentum does not carry porous"
                    " zones, the rotating frame, an external cellForce, an"
                    " axisymmetric continuity source, cellInvRho or ALE mesh"
                    " motion; none has been priced with rho here and the step"
                    " refuses them instead of dropping them");
        if (ctl.backflowPatch >= 0)
            cfFatal("PISO: variable-density momentum does not carry the"
                    " backflow patch model: its prescribed backflow velocity"
                    " would enter continuity as a volumetric flux, not"
                    " rho*U.Sf");
        const std::string ddtU = schemes.ddtFor("U");
        if (ddtU != "Euler" && !ddtU.empty())
            cfFatal("PISO: variable-density momentum is implemented for the"
                    " Euler ddt only (got '" + ddtU + "'); a second-order rho"
                    " history would also need the density of the older levels");
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            scalar tp0 = 0;
            Vector tdir;
            const volScalarField* tpress = nullptr;
            if (U.totalPressureBc(patch, tp0, tdir, tpress))
                cfFatal("PISO: variable-density momentum does not carry total-"
                        "pressure patches: their flux law is volumetric while"
                        " the pressure Poisson closes on mass flux here");
        }
    }

    // 5.678 (K3): Crank-Nicolson theta method on the momentum equation.
    // Opt-in via schemes { ddt CrankNicolson; } (or ddtExceptions U=...).
    // Only the plain laminar fixed-mesh incompressible step carries the
    // theta split: the implicit half is fvm::div(theta*phi,U) and
    // fvm::laplacian(theta*nu,U), the explicit old half re-evaluates the
    // SAME two-point convection and corrected diffusion on UOld. Every
    // feature whose old-time operator or viscosity history this arm does
    // not price is refused loudly rather than dropped.
    const std::string ddtU = schemes.ddtFor("U");
    const bool cnMomentum = !varDen && ddtU == "CrankNicolson";
    if (cnMomentum)
    {
        if (!(ctl.cnTheta >= 0.5 && ctl.cnTheta <= 1.0))
            cfFatal("PISO: CrankNicolson cnTheta = " + std::to_string(ctl.cnTheta)
                    + " lies outside [0.5, 1.0]: theta < 0.5 is not A-stable"
                      " and theta = 1 is backward Euler");
        if (!cnTwoPointDiv(schemes.div))
            cfFatal("PISO: CrankNicolson momentum carries the two-point"
                    " convection words upwind/linear/blend only (got div '"
                    + schemes.div + "'); a deferred-correction scheme is"
                      " evaluated on the new iterate and has no old-time twin here");
        if (schemes.laplacian != "none" && schemes.laplacian != "corrected")
            cfFatal("PISO: CrankNicolson momentum carries laplacian none or"
                    " corrected (got '" + schemes.laplacian + "')");
        if (turb)
            cfFatal("PISO: CrankNicolson momentum does not carry turbulence:"
                    " the effective face viscosity changes in time and its old"
                    " time level is not retained");
        if (energy)
            cfFatal("PISO: CrankNicolson momentum does not carry the energy"
                    " coupling: buoyancy is re-priced inside the step and has"
                    " no old-time level here");
        if (ctl.dual.on)
            cfFatal("PISO: CrankNicolson momentum does not carry dualTime:"
                    " the pseudo-time iterate would re-evaluate the explicit"
                    " old-time operator on a field that is not the old level");
        if (ctl.porous || ctl.mrf || ctl.cellForce || ctl.continuitySource
            || ctl.cellInvRho || ctl.compressibility || ctl.meshVertexVel
            || ctl.cellVolumesOld || ctl.backflowPatch >= 0 || ctl.props)
            cfFatal("PISO: CrankNicolson momentum does not carry porous zones,"
                    " the rotating frame, an external cellForce, an axisymmetric"
                    " continuity source, cellInvRho, Wood compressibility, ALE"
                    " mesh motion, the backflow patch model or a property"
                    " provider: none has an old-time operator priced here");
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            const std::string& ptype = mesh.patches()[static_cast<std::size_t>(patch)].type;
            if (ptype == "totalPressure" || ptype == "cyclic")
                cfFatal("PISO: CrankNicolson momentum does not carry patch '"
                        + mesh.patches()[static_cast<std::size_t>(patch)].name
                        + "' of type '" + ptype + "': its old-time flux is not"
                          " reconstructed here");
        }
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
            if (mesh.cyclicPartner(f) >= 0)
                cfFatal("PISO: CrankNicolson momentum does not carry the cyclic"
                        " boundary seam");
    }

    // ---------------- 5.446 (A1/A2): ALE relative flux ----------------
    // The caller moves the mesh, hands the vertex velocity that moved it and
    // the volumes from before the move, and the step closes on the ALE
    // identities: every flux carries (U - U_m).Sf, the continuity target is
    // div(phi_rel) = -dV/dt, and the momentum history term is priced on the
    // old volume. The geometry is fixed inside a step, so all of it is built
    // once here; null meshVertexVel leaves every field below empty and the
    // step exactly as it was, bit for bit.
    Field<Vector> faceMeshVel;
    Field<scalar> dVdt;
    if (ctl.cellVolumesOld && !ctl.meshVertexVel)
        cfFatal("PISO: cellVolumesOld without meshVertexVel -- a volume change"
                " has no relative flux to close against unless the mesh"
                " velocity is declared");
    if (ctl.meshVertexVel)
    {
        faceMeshVel = faceMeshVelocity(mesh, *ctl.meshVertexVel);
        rejectAleIncompatibleBcs(mesh, U);
        if (ctl.cellVolumesOld)
        {
            if (ctl.cellVolumesOld->size() != static_cast<std::size_t>(nC))
                cfFatal("PISO: cellVolumesOld carries "
                        + std::to_string(ctl.cellVolumesOld->size())
                        + " entries for a mesh of " + std::to_string(nC) + " cells");
            if (schemes.ddtFor("U") == "backward" && ctl.uTimeOldOld
                && ctl.dtPrev > 0.0)
                cfFatal("PISO: a deforming mesh (cellVolumesOld) with a BDF2"
                        " history is not implemented: the quadratic levels would"
                        " need the volumes of BOTH older geometries and the caller"
                        " carries one; run Euler ddt on the moving mesh");
            dVdt = Field<scalar>(static_cast<std::size_t>(nC));
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                dVdt[u] = (vol[u] - (*ctl.cellVolumesOld)[u]) / ctl.dt;
            }
            const Field<scalar> gcl = gclResidual(mesh, *ctl.cellVolumesOld,
                                                  *ctl.meshVertexVel, ctl.dt);
            for (label c = 0; c < nC; ++c)
                res.gclResidualMax = std::max(res.gclResidualMax,
                                              std::abs(gcl[static_cast<std::size_t>(c)]));
            log::info("PISO: ALE gcl residual max ", res.gclResidualMax);
        }
    }
    if (ctl.compressibility && ctl.meshVertexVel)
        cfFatal("PISO: Wood compressibility storage is not coupled with ALE"
                " mesh motion");
    const Field<Vector>* fmvp = ctl.meshVertexVel ? &faceMeshVel : nullptr;

    if (turb) turb->correctTurbulence(ctl.dt);
    // 5.415 (W3): the provider is re-asked about the state this step starts
    // from, before the momentum equation is assembled, so a transient run's
    // viscosity follows its own pressure (and temperature, when supplied)
    // instead of the state the case was loaded with.
    if (varDen)
    {
        // Re-price rho from the absolute pressure this step starts from (the
        // state the previous step left). The provider interprets the field as
        // Pa; the kinematic p->Pa conversion of the online property hook is
        // not used here because p IS Pa in this mode.
        const label moved = ctl.densityEos->refreshDensity(
            p.internalField(),
            ctl.temperature ? *ctl.temperature : Field<scalar>(),
            ctl.propsTol);
        res.densityUpdates = 1;
        res.densityMoved = moved;
    }
    else if (ctl.props && ctl.propsOnline)
    {
        const label moved = ctl.props->update(
            p.internalField(),
            ctl.temperature ? *ctl.temperature : Field<scalar>(),
            ctl.propsTol);
        ++res.propsUpdates;
        res.propsMoved = moved;
    }
    const Field<scalar>* nuEffFace = turb ? &turb->nuEffFace() : nullptr;
    // 5.409 (T14): a properties provider takes the same slot the turbulence model
    // uses, because it is the same quantity -- the face viscosity of the momentum
    // diffusion. Two suppliers of one coefficient is not a model, so the case that
    // declares both is refused rather than summed.
    Field<scalar> nuPropFace;
    if (ctl.props)
    {
        if (turb)
            cfFatal("piso: a properties block and a turbulence model both supply"
                    " the face viscosity, and the turbulence field already carries"
                    " the laminar nu -- adding them would double the viscosity in"
                    " silence, so declare one of the two");
        // 5.482 (VARDEN): in variable-density mode the diffusion coefficient is
        // the dynamic viscosity mu = rho*nu, so the harmonically averaged nu
        // field is not the one the momentum laplacian reads.
        if (!varDen)
        {
            nuPropFace = nuFaceForMomentum(mesh, *ctl.props);
            nuEffFace = &nuPropFace;
        }
    }

    // 5.482 (VARDEN): per-cell rho, the face mass-density and the face dynamic
    // viscosity this step's mass-based assembly reads. Validated here so a
    // provider that returns a non-positive density or viscosity cannot reach
    // the matrix.
    const Field<scalar>* vdRho = nullptr;
    Field<scalar> vdRhoFace;
    Field<scalar> vdMuFace;
    // 5.482: per-cell EOS mass storage d(rho)/dp * V/dt [kg/(s Pa)] and the
    // step's starting absolute pressure [Pa], which the storage term relaxes
    // from in the pressure equation.
    Field<scalar> vdStorage;
    Field<scalar> pStart;
    if (varDen)
    {
        const Field<scalar>& rhoCell = ctl.props->rhoCell();
        const Field<scalar>& nuCell = ctl.props->nuCell();
        if (rhoCell.size() != static_cast<std::size_t>(nC)
            || nuCell.size() != static_cast<std::size_t>(nC))
            cfFatal("PISO: the variable-density provider carries "
                    + std::to_string(rhoCell.size()) + "/"
                    + std::to_string(nuCell.size()) + " rho/nu cells for a mesh"
                    " of " + std::to_string(nC));
        Field<scalar> muCell(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (!(rhoCell[u] > 0.0) || !std::isfinite(rhoCell[u])
                || !(nuCell[u] > 0.0) || !std::isfinite(nuCell[u]))
                cfFatal("PISO: variable-density cell " + std::to_string(c)
                        + " has rho " + std::to_string(rhoCell[u]) + " kg/m3,"
                        " nu " + std::to_string(nuCell[u]) + " m2/s; the EOS"
                        " must price a positive finite density and viscosity"
                        " at the state this step starts from");
            muCell[u] = rhoCell[u] * nuCell[u];
        }
        vdRho = &rhoCell;
        vdRhoFace = interpolateToFaces(mesh, rhoCell);
        vdMuFace = harmonicFaceGamma(mesh, muCell);
        // 5.482: the EOS density slope that closes mass conservation. The
        // pressure equation keeps the flux mass-based (rho_f*phi) and adds
        // d(rho)/dp * V/dt on the diagonal, so a pressure change prices the
        // density change the next step starts from instead of leaving it as an
        // explicit feedback through the lagged face density.
        const Field<scalar>& psiCell = ctl.densityEos->drhoDpCell();
        if (psiCell.size() != static_cast<std::size_t>(nC))
            cfFatal("PISO: the variable-density provider carries "
                    + std::to_string(psiCell.size()) + " d(rho)/dp cells for a"
                    " mesh of " + std::to_string(nC));
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (!(psiCell[u] >= 0.0) || !std::isfinite(psiCell[u]))
                cfFatal("PISO: variable-density cell " + std::to_string(c)
                        + " carries d(rho)/dp = " + std::to_string(psiCell[u])
                        + " kg/(m3 Pa); the EOS must price a finite non-negative"
                          " isothermal density slope for the mass-storage term");
        }
        vdStorage.resize(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            vdStorage[u] = psiCell[u] * vol[u] / ctl.dt;
        }
        pStart = p.internalField();
    }
    if (!varDen && ctl.compressibility && ctl.compressibility->size()
            != static_cast<std::size_t>(nC))
        cfFatal("PISO: compressibility field carries "
                + std::to_string(ctl.compressibility->size())
                + " cells for a mesh of " + std::to_string(nC));
    if (!varDen && ctl.compressibility) pStart = p.internalField();
    // the buoyancy of the temperature the previous step left behind; it rides
    // into HbyA with the other forces, so it reaches the flux the same way
    const Field<Vector>* buoy = energy ? energy->buoyancyForce() : nullptr;

    // The pressure keeps its own BCs; the correction equation is not needed
    // here because p is solved implicitly inside the step (see below).
    Field<Vector> gradP = fvc::grad(p, schemes.grad);
    // HbyA is rebuilt from the corrected velocity on every later corrector,
    // and that rebuild must use the pressure gradient the momentum equation
    // was ASSEMBLED with (p^n), not the p just solved. Keep a copy: gradP is
    // overwritten with the current p inside the corrector loop.
    const Field<Vector> gradPn = gradP;

    // 5.413 (T9): the physical time level is taken ONCE, outside the inner loop:
    // dual time iterates towards the solution of THIS step, it does not advance
    // time. `innerFrom` is the previous inner velocity, which is what the
    // pseudo-time term relaxes; the first pass has none and therefore assembles
    // the plain single-pass momentum, so a loop that never iterates is literally
    // the code that ran before.
    const Field<Vector> UOld = U.internalField();
    Field<Vector> innerFrom;
    Field<scalar> pInnerFrom;
    int innerUsed = 0;
    scalar innerDefect = 0.0;
    const int nInner = ctl.dual.on ? std::max(2, ctl.dual.maxInner) : 1;
    for (int inner = 1; inner <= nInner; ++inner)
    {
    ++innerUsed;
    if (inner > 1)
    {
        innerFrom = U.internalField();
        pInnerFrom = p.internalField();
    }

    // 5.413 (T9): the pseudo-time scale, refreshed from the flux the previous
    // corrector closed - the same field the convection is priced with. Capped by
    // the physical step: the pseudo term relaxes towards the physical one, and a
    // dtau larger than dt would make the relaxation weaker than the term it is
    // iterating on.
    Field<scalar> dtau(static_cast<std::size_t>(nC), 0.0);
    if (ctl.dual.on && inner > 1)
    {
        if (!ctl.dual.localTimeScale)
        {
            for (label c = 0; c < nC; ++c)
                dtau[static_cast<std::size_t>(c)] = ctl.dt;
        }
        else
        {
            Field<scalar> absPhi(static_cast<std::size_t>(nC), 0.0);
            const label nF = mesh.nFaces();
            const label nInt = mesh.nInternalFaces();
            const auto& own = mesh.owner();
            const auto& nei = mesh.neighbour();
            const auto& pf = phi.values();
            for (label f = 0; f < nF; ++f)
            {
                const std::size_t u = static_cast<std::size_t>(f);
                const scalar m = std::abs(pf[u]);
                absPhi[static_cast<std::size_t>(own[u])] += m;
                if (f < nInt) absPhi[static_cast<std::size_t>(nei[u])] += m;
            }
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar conv = absPhi[u] > 0.0
                    ? ctl.dual.cfl * vol[u] / absPhi[u] : ctl.dt;
                // A pseudo step finer than the physical step is not a safer step,
                // it is a different answer: the dual term lives in the momentum
                // only, so damping it below dt starves the pressure projection and
                // the coupled iterate settles elsewhere. Measured on the Forchheimer
                // case - cfl 0.02 stops after 200 passes at a defect of 1e-9 with a
                // peak pressure 0.87% off the dtau = dt value, and cfl 1e-6 leaves
                // the step with a continuity error of 1.1e3. Carrying ddt2 into the
                // pressure equation is the real fix; this build refuses the regime,
                // because a converged wrong number is the worst thing a solver can
                // print and the guard costs nothing once it is written.
                if (conv < ctl.dt * (1.0 - 1e-9))
                {
                    cfFatal("dualTime: the local pseudo step fell below the physical dt in cell " +
                            std::to_string(c) + " (cfl " + std::to_string(ctl.dual.cfl) +
                            " -> dtau " + std::to_string(conv) + " < dt " + std::to_string(ctl.dt) +
                            "). The pseudo-time term is not carried into the pressure equation, so a"
                            " pseudo step smaller than the physical step biases the coupled solution."
                            " Raise cfl until the convective bound never bites, or set localTimeScale"
                            " false to take dtau = dt everywhere");
                }
                dtau[u] = conv;
            }
        }
    }

    // ---------------- momentum (re-priced each inner pass, 5.413) ----------
    fvMatrix UEqn(mesh, viewOf(U), "UEqn");
    UEqn.schemes() = schemes;
    UEqn.schemes().relaxation = 1.0;
    // 5.401 (N1): the case's own time scheme. Anything other than the two the
    // transient step can honour is refused rather than silently downgraded --
    // a case that asked for `steady` and gets an unsteady solve is exactly the
    // kind of lie this kernel does not keep.
    // 5.412 (T12): addressed as "U", so ddtExceptions { U Euler; } can hold the
    // momentum at first order while the transported fields go quadratic (or the
    // other way round) - which is the only way to attribute a Richardson slope
    // to one equation instead of to the run.
    if (varDen)
    {
        // 5.482: rho V (U - U_old)/dt with the density the EOS priced at the
        // start of this step (Euler only; validated above). Non-conservative
        // in rho because the density time level is not predicted here; with
        // div(rho_f phi) = 0 this is the low-Mach equation pair.
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar a = (*vdRho)[u] * vol[u] / ctl.dt;
            for (int comp = 0; comp < 3; ++comp)
            {
                UEqn.addDiag(c, comp, a);
                UEqn.addRhs(c, comp, a * UOld[u][comp]);
            }
        }
    }
    else if (schemes.ddtFor("U") == "backward")
    {
        // A caller that has no third level yet -- the first step of the run --
        // arrives with a null history, and that is the start-up every
        // second-order scheme needs, not an error. The app reports how many
        // steps actually ran on three levels, so a caller that never carries the
        // history cannot pass for a second-order solve.
        if (ctl.uTimeOldOld && !(ctl.dtPrev > 0.0))
            cfFatal("piso: schemes ddt backward was given a third time level but"
                    " no step that separates it (dtPrev)");
        if (ctl.uTimeOldOld && ctl.dtPrev > 0.0)
            fvm::ddtBackward(UEqn, UOld, *ctl.uTimeOldOld, ctl.dt, ctl.dtPrev);
        else
            fvm::ddt(UEqn, UOld, ctl.dt); // first step: no third level exists yet
    }
    else if (cnMomentum)
    {
        // 5.678 (K3): d(U)/dt is the same backward-Euler difference; the
        // theta weighting lives on the spatial operator below.
        fvm::ddt(UEqn, UOld, ctl.dt);
    }
    else if (schemes.ddtFor("U") == "Euler" || schemes.ddtFor("U").empty())
    {
        fvm::ddt(UEqn, UOld, ctl.dt);
    }
    else
    {
        cfFatal("piso: schemes ddt '" + schemes.ddt + "' is not a transient"
                " scheme: the time step honours Euler, backward (BDF2) and"
                " CrankNicolson");
    }
    // 5.446 (A2): price the history term on the OLD volume. fvm::ddt assembled
    // V_new/dt * U_old; the conservative ALE derivative d(V U)/dt wants
    // V_old/dt * U_old, and the difference is exactly (dV/dt) U_old. At the
    // fixed point U = U_old this is what makes a rigidly translating fluid in a
    // deforming cavity an exact solution: the convection of the relative flux
    // carries the matching -dV/dt * U, and the two cancel.
    if (!dVdt.empty())
    {
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            for (int comp = 0; comp < 3; ++comp)
                UEqn.addRhs(c, comp, -dVdt[u] * UOld[u][comp]);
        }
    }
    if (varDen)
    {
        // 5.482: convection carries the face mass flux rho_f*phi and diffusion
        // the face dynamic viscosity mu = rho*nu (both with the same schemes
        // as the kinematic step).
        Field<scalar> massFlux(phi.values().size());
        for (std::size_t f = 0; f < massFlux.size(); ++f)
            massFlux[f] = vdRhoFace[f] * phi.values()[f];
        fvm::div(UEqn, massFlux, schemes.div);
        fvm::laplacianFace(UEqn, vdMuFace, schemes.laplacian, -1);
    }
    else if (cnMomentum)
    {
        const scalar theta = ctl.cnTheta;
        const scalar oc = 1.0 - theta;
        Field<scalar> thetaPhi(phi.values().size());
        for (std::size_t f = 0; f < thetaPhi.size(); ++f)
            thetaPhi[f] = theta * phi.values()[f];
        fvm::div(UEqn, thetaPhi, schemes.div);
        fvm::laplacian(UEqn, theta * nu, schemes.laplacian, -1);
        if (oc != 0.0)
        {
            const Field<Vector> divOld = explicitDivOld(mesh, U, UOld, phi.values(),
                                                        schemes.div, schemes.blendCoeff);
            const Field<Vector> lapOld = explicitLapNegOld(mesh, U, UOld, nu,
                                                           schemes.laplacian, schemes.grad);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                for (int comp = 0; comp < 3; ++comp)
                    UEqn.addRhs(c, comp, -oc * (divOld[u][comp] + lapOld[u][comp]));
            }
        }
    }
    else
    {
        fvm::div(UEqn, phi.values(), schemes.div);
        if (nuEffFace) fvm::laplacianFace(UEqn, *nuEffFace, schemes.laplacian, -1);
        else fvm::laplacian(UEqn, nu, schemes.laplacian, -1);
    }
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (varDen)
        {
            // 5.482: rho V (f - grad p), p in Pa, f an acceleration so the
            // body force is per mass and has to be multiplied by rho here.
            const Vector force = ctl.bodyForce + (buoy ? (*buoy)[u] : Vector::zero());
            const Vector rhs = vol[u] * ((*vdRho)[u] * force - gradPn[u]);
            for (int comp = 0; comp < 3; ++comp) UEqn.addRhs(c, comp, rhs[comp]);
            continue;
        }
        // 5.444 (M1): the rotating-frame acceleration, lagged on the velocity
        // of the pass being assembled (centrifugal is position-only; Coriolis
        // rides U the way the porous sink's quadratic term does).
        const Vector force =
            ctl.bodyForce + (ctl.cellForce ? (*ctl.cellForce)[u] : Vector::zero())
                          + (buoy ? (*buoy)[u] : Vector::zero())
                          + (ctl.mrf ? ctl.mrf->acceleration(c, U.internalField()[u])
                                     : Vector::zero());
        // 5.413 (T9): gradPn, not gradP. Inside one step gradP is overwritten by
        // the correctors, so a second inner pass that assembled against it would
        // be forcing the momentum with a pressure that belongs to no time level -
        // and dual time's whole claim is that its fixed point IS the single-pass
        // system. On the first pass the two are the same field, so this changes
        // nothing that is not already asking for an inner iteration.
        const Vector rhs = vol[u] * (force - gradPn[u]);
        // 5.407 (T7): the porous sink on the diagonal, the same one-sweep lag
        // SIMPLE uses (see simpleSolver.cpp).
        scalar pd = 0;
        if (ctl.porous)
        {
            scalar ik = 0, ic = 0;
            ctl.porous->resistance(c, ik, ic);
            if (ik != 0 || ic != 0)
                pd = nu * ik + ic * mag(U.internalField()[u]);
        }
        // 5.413 (T9): the pseudo-time term, on the same extensive footing as
        // fvm::ddt (a volume over a time on the diagonal). It ADDS to the physical
        // derivative and vanishes at the inner fixed point, which is what makes
        // dual time a converged solve of the same equations rather than a
        // different model. Zero on the first pass, where there is nothing to
        // relax from.
        scalar dualDiag = 0;
        // The empty check has to precede the indexing, not just the coefficient:
        // the first pass of a step (and every pass of a case that never asked for
        // dual time) has no inner iterate at all, and reading one is a segfault.
        Vector dualSrc = Vector::zero();
        if (!innerFrom.empty() && dtau[u] > 0.0)
        {
            dualDiag = vol[u] / dtau[u];
            dualSrc = dualDiag * innerFrom[u];
        }
        for (int comp = 0; comp < 3; ++comp)
        {
            UEqn.addRhs(c, comp, rhs[comp] + dualSrc[comp]);
            if (pd != 0) UEqn.addDiag(c, comp, vol[u] * pd);
            if (dualDiag != 0) UEqn.addDiag(c, comp, dualDiag);
        }
    }
    // 5.490 (NATGM): the GMRES words also cover the non-symmetric momentum
    // equation; `amg` / `diagonal` stay pressure-only, as before.
    fvMatrix::Controls uctl{ctl.linearTol, ctl.linearMaxIter, ctl.nonOrthCorrectors, "", nullptr};
    if (ctl.linearSolver == "gmres" || ctl.linearSolver == "gmresIlu")
        uctl.linearSolver = ctl.linearSolver;
    UEqn.solve(uctl);
    for (int comp = 0; comp < 3; ++comp)
    {
        const Field<scalar>& x = UEqn.solution()[static_cast<std::size_t>(comp)];
        for (label c = 0; c < nC; ++c)
        {
            U.internalField()[static_cast<std::size_t>(c)][comp] = x[static_cast<std::size_t>(c)];
        }
    }

    // rAU = V/aDiag is the physical momentum response. fvm::ddt puts V/dt on
    // the diagonal, so rAU <= dt bounds every correction and no
    // under-relaxation is needed (unlike steady SIMPLE).
    Field<scalar> rAU(static_cast<std::size_t>(nC));
    {
        const Field<scalar>& d = UEqn.aDiag(0);
        for (int comp = 1; comp < 3; ++comp)
        {
            // constant nu and a cell-local mass term make the components share
            // the diagonal; assert that rather than re-solving per component.
            const Field<scalar>& dc = UEqn.aDiag(comp);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                if (std::abs(d[u] - dc[u]) > 1e-10 * (std::abs(d[u]) + std::abs(dc[u]) + 1.0))
                    cfFatal("PISO: momentum diagonal differs between components");
            }
        }
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            rAU[u] = vol[u] / std::max(d[u], 1e-300);
            // F12 cavitation: the pressure correction sees the mixture
            // density through the response. Null for every other case.
            if (ctl.cellInvRho) rAU[u] *= (*ctl.cellInvRho)[u];
        }
    }

    // HbyA: the momentum response WITHOUT the pressure gradient. OpenFOAM's
    // UEqn.H()*rAU(). The pressure then enters the step only through the face
    // normal gradient in the flux and the cell gradient in U, which is what
    // keeps the collocated pressure-velocity coupling consistent: the flux
    // sees SnGrad(p) on the compact owner-neighbour stencil, the same operator
    // the pressure equation inverts. Interpolating the corrected velocity
    // instead would leave the pressure mode invisible to continuity, and the
    // accumulated p then grows it (verified on the start-up channel).
    volVectorField HbyA(mesh, "HbyA");
    // H(U) = rhs - A_off*U is extensive; rAU = V/aDiag puts it back on the
    // velocity. Pass the CURRENT velocity in: the first call uses the momentum
    // solution, the later calls (one per additional corrector) use the velocity
    // the previous corrector corrected. Rebuilding H from that field is the
    // standard PISO neighbour correction - the neighbours' just-corrected
    // velocities change this cell's pressure-free response, which is exactly
    // the coupling a second corrector is for. gradPn is p^n's gradient, the one
    // the momentum rhs was assembled with, so it must not be refreshed from
    // the p solved inside the loop.
    auto rebuildHbyA = [&](const Field<Vector>& uField)
    {
        Field<scalar> h(static_cast<std::size_t>(nC));
        Field<scalar> uComp(static_cast<std::size_t>(nC));
        for (int comp = 0; comp < 3; ++comp)
        {
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                uComp[u] = uField[u][comp];
            }
            UEqn.explicitOperator(uComp, comp, h);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                HbyA.internalField()[u][comp] =
                    rAU[u] * (h[u] + vol[u] * gradPn[u][comp]) / vol[u];
            }
        }
        // constrainHbyA: where the velocity is prescribed the response keeps
        // that normal flux, elsewhere it stays a zero-gradient field.
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            // 5.445: the response carries the Bernoulli law, not the cell's
            // own speed, at a total-pressure inlet (see simpleSolver.cpp).
            scalar tp0;
            Vector tdir;
            const volScalarField* tpress = nullptr;
            if (U.totalPressureBc(patch, tp0, tdir, tpress))
            {
                HbyA.setPatchTotalPressure(patch, tp0, tdir, p);
                continue;
            }
            const std::string utype = U.patchBcType(patch);
            // 5.540: the response carries the mass-flow law (simpleSolver.cpp).
            if (utype == "massFlowInlet")
            {
                scalar q = 0, a = 0;
                if (!U.massFlowBc(patch, q, a))
                    cfFatal("PISO: massFlowInlet patch lost its rate");
                HbyA.setPatchMassFlow(patch, q, a);
                continue;
            }
            // 5.540: a slip wall keeps its law on the response (simpleSolver).
            if (utype == "slip")
            {
                HbyA.setPatchValue(patch, "slip", Vector::zero());
                continue;
            }
            const bool fixed = utype == "fixedValue";
            // 5.445: the response couples across a cyclic cut like the velocity
            // itself (see simpleSolver.cpp).
            if (U.patchBcType(patch) == "cyclic")
            {
                HbyA.setPatchValue(patch, "cyclic", Vector::zero());
                continue;
            }
            HbyA.setPatchValue(patch, fixed ? "fixedValue" : "zeroGradient",
                               fixed ? U.patchValue(patch) : Vector::zero());
        }
        // Same faces as the velocity: a boundary prescribed as a profile, not
        // as one number, has to be prescribed that way to the response too.
        HbyA.adoptFaceValuesFrom(U);
    };
    rebuildHbyA(U.internalField());

    const Field<scalar> rAUf = interpolateToFaces(mesh, rAU);

    // ---------------- correctors ----------------
    // Every corrector re-predicts the pressure-free flux from the CURRENT
    // HbyA and solves the FULL p there (PisoSolver.h: solving p rather than
    // accumulating p' is the documented design). The closed flux is never
    // carried into the next full-p equation - ac1b343 tried that and made the
    // next solve invert L(p) = -div(phi_closed) ~ 0, collapsing p to the
    // gauge. What DOES change between correctors is HbyA: rebuilding H(U)
    // from the velocity the previous corrector corrected is the standard
    // PISO neighbour correction, so later correctors lower the time-splitting
    // error rather than re-solving the same fixed point. Non-orthogonal
    // correction work stays inside the Poisson solve (ctl.nonOrthCorrectors).
    // 5.482 (VARDEN): scratch mass-flux field (rho_f*phi); used only when the
    // mass-based projection is on.
    surfaceScalarField phiMass(mesh, "phiMass", 0.0);
    for (int corr = 1; corr <= ctl.correctors; ++corr)
    {
        if (corr > 1)
        {
            // neighbour correction: the previous corrector's U now carries
            // the neighbours' pressure corrections in the off-diagonal
            rebuildHbyA(U.internalField());
        }
        // predicted flux: momentum response, pressure not yet included
        updatePhiInternal(mesh, HbyA, phi, fmvp);
        phi.correctBoundaryFlux(HbyA, fmvp);
        res.backflowFaces = std::max(res.backflowFaces,
                                     applyOutletBackflow(mesh, U, phi,
                                                         ctl.backflowPatch,
                                                         ctl.backflowVelocity, fmvp));
        if (varDen)
        {
            for (std::size_t f = 0; f < phiMass.values().size(); ++f)
                phiMass.values()[f] = vdRhoFace[f] * phi.values()[f];
            res.predictedContinuityError = continuityError(mesh, phiMass);
        }
        else
        {
            res.predictedContinuityError = continuityError(
                mesh, phi, dVdt.empty() ? nullptr : &dVdt);
        }

        const Field<scalar> divPhi = varDen
            ? fvc::divPhi(mesh, phiMass.values())
            : fvc::divPhi(mesh, phi.values());

        fvMatrix pEqn(mesh, viewOf(p), "pEqn");
        pEqn.schemes() = schemes;
        pEqn.schemes().relaxation = 1.0;
        pEqn.solution()[0] = p.internalField(); // start from the previous iterate
        if (varDen)
        {
            // 5.482: mass-based projection coefficient rho_f * rAUf. With
            // constant rho this is the kinematic Poisson scaled by rho and the
            // pressure comes out in Pa directly.
            Field<scalar> rhoRauf(rAUf.size());
            for (std::size_t f = 0; f < rhoRauf.size(); ++f)
                rhoRauf[f] = vdRhoFace[f] * rAUf[f];
            fvm::laplacianFace(pEqn, rhoRauf, schemes.laplacian, -1);
            // 5.482: mass storage from the EOS slope. The row is
            //   L p + C (p - pStart) = -div(phiMass_pred),  C = d(rho)/dp V/dt,
            // i.e. div(rho_f phi) = -C (p - pStart) = -(rho(p) - rho(pStart)) V/dt
            // to first order: mass conservation with the density the EOS will
            // price from the pressure this solve leaves. C = 0 (constant
            // density) adds nothing and keeps the original equation bit for bit.
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                if (vdStorage[u] > 0.0)
                {
                    pEqn.addDiag(c, 0, vdStorage[u]);
                    pEqn.addRhs(c, 0, vdStorage[u] * pStart[u]);
                }
            }
        }
        else
        {
            fvm::laplacianFace(pEqn, rAUf, schemes.laplacian, -1);
            if (ctl.compressibility)
            {
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    const scalar C = (*ctl.compressibility)[u] * vol[u] / ctl.dt;
                    if (C > 0.0)
                    {
                        pEqn.addDiag(c, 0, C);
                        pEqn.addRhs(c, 0, C * pStart[u]);
                    }
                }
            }
        }
        for (label c = 0; c < nC; ++c)
        {
            scalar rhs = -divPhi[static_cast<std::size_t>(c)];
            // 5.415 (T11): the axisymmetric projection target div(u) = -u_r/r
            // arrives as an extensive cell source; null keeps the row as it was.
            if (ctl.continuitySource) rhs += (*ctl.continuitySource)[static_cast<std::size_t>(c)];
            // 5.446 (A2): the ALE closure -- the closed relative flux must
            // carry the volume the mesh swept out: div(phi_rel) = -dV/dt.
            if (!dVdt.empty()) rhs -= dVdt[static_cast<std::size_t>(c)];
            pEqn.addRhs(c, 0, rhs);
        }
        // 5.445: the total-pressure faces carry a flux that is a function of
        // this very unknown; without their response the Poisson closes the old
        // flux and the boundary then re-reads the new pressure, and the
        // invisible loop (p drops -> faster inflow -> p drops) grows.
        if (!varDen) coupleTotalPressureFlux(mesh, U, p.internalField(), pEqn);
        const Field<scalar> pBefore = p.internalField();
        // 5.418 (W4): opt-in linear solver on the pressure Poisson only.
        fvMatrix::Controls pctl{ctl.linearTol, ctl.linearMaxIter, ctl.nonOrthCorrectors, "", nullptr};
        pctl.linearSolver = ctl.linearSolver;
        if (ctl.linearSolver == "amg") pctl.amgCache = amgCache;
        const SolverReport pRep = pEqn.solve(pctl);
        if (!pRep.converged) log::warn("PISO: pressure solve did not converge");
        p.internalField() = pEqn.solution()[0];

        scalar pDeltaMax = 0;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            pDeltaMax = std::max(pDeltaMax, std::abs(p.internalField()[u] - pBefore[u]));
        }
        res.pressureCorrectionMax = pDeltaMax;

        gradP = fvc::grad(p, schemes.grad);
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            U.internalField()[u] = HbyA.internalField()[u] - rAU[u] * gradP[u];
        }

        // consistent flux: phi = HbyA & Sf - rAUf SnGrad(p)|Sf| (pEqn.flux())
        correctFluxes(mesh, p, gradP, rAUf, schemes, phi);
        // 5.445: the total-pressure faces are the boundary's law, not the
        // predictor's flux: re-read them from the solved pressure so the
        // closed flux is the one the boundary actually carries.
        if (!varDen) closeTotalPressureFlux(mesh, U, p.internalField(), phi);
        // the closed flux is what continuity is reported on, so the backflow
        // has to survive into it: the pressure correction may have turned an
        // outflowing face into an inflowing one.
        res.backflowFaces = std::max(res.backflowFaces,
                                     applyOutletBackflow(mesh, U, phi,
                                                         ctl.backflowPatch,
                                                         ctl.backflowVelocity, fmvp));

        res.correctorsUsed = corr;
        if (varDen)
        {
            for (std::size_t f = 0; f < phiMass.values().size(); ++f)
                phiMass.values()[f] = vdRhoFace[f] * phi.values()[f];
            // 5.482: the closed mass balance residual carries the storage term
            // too: div(rho_f phi) + C (p - pStart) is what the EOS mass
            // equation says is zero. Reporting div(phi) alone would call a
            // legitimate density change a continuity error.
            Field<scalar> storage(static_cast<std::size_t>(nC), 0.0);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                if (vdStorage[u] > 0.0)
                    storage[u] = vdStorage[u] * (p.internalField()[u] - pStart[u]);
            }
            res.continuityError = continuityError(mesh, phiMass, &storage);
        }
        else if (ctl.compressibility)
        {
            Field<scalar> storage(static_cast<std::size_t>(nC), 0.0);
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const scalar C = (*ctl.compressibility)[u] * vol[u] / ctl.dt;
                storage[u] = C * (p.internalField()[u] - pStart[u]);
            }
            res.continuityError = continuityError(mesh, phi, &storage);
        }
        else
        {
            res.continuityError = continuityError(mesh, phi, dVdt.empty() ? nullptr : &dVdt);
        }
        res.correctorResiduals.push_back(res.continuityError);
        if (!std::isfinite(res.continuityError) || !std::isfinite(pDeltaMax))
        {
            log::error("PISO: diverged in corrector ", corr);
            break;
        }
        if (res.continuityError < ctl.continuityTol)
        {
            res.converged = true;
            break;
        }
    }

    // 5.413 (T9): the inner defect, measured on the velocity because that is the
    // field the pseudo term relaxes. Relative, since "small" for a creeping
    // start-up and "small" for a jet are different numbers.
    if (!ctl.dual.on) break;
    if (innerFrom.empty()) continue;
    // Watching the velocity alone is not enough: a strongly damped pseudo step
    // stops moving U while the pressure is still creeping, and the loop then
    // "converges" onto a biased p. The defect is the larger of the two relative
    // changes, so the inner loop only stops when the coupled iterate is still.
    scalar dU = 0, uScale = 0, dP = 0, pScale = 0;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        dU = std::max(dU, mag(U.internalField()[u] - innerFrom[u]));
        uScale = std::max(uScale, mag(U.internalField()[u]));
        if (!pInnerFrom.empty())
        {
            dP = std::max(dP, std::abs(p.internalField()[u] - pInnerFrom[u]));
            pScale = std::max(pScale, std::abs(p.internalField()[u]));
        }
    }
    // The pressure scale has a floor, and it is the dynamic pressure: a case whose
    // physical pressure level is zero (a channel that needs no gradient to run) has
    // |p| at round-off, so a relative change in p is the change in noise and the
    // inner loop can never satisfy it. Measuring p against max(|p|, |U|^2) keeps the
    // criterion meaningful at both ends of the scale.
    const scalar pRef = std::max(pScale, uScale * uScale);
    innerDefect = std::max(dU / std::max(uScale, 1e-30), dP / std::max(pRef, 1e-30));
    if (innerDefect < ctl.dual.innerTol) break;
    }

    res.innerIterations = innerUsed;
    res.dualDefect = innerDefect;
    res.dualConverged = innerDefect < ctl.dual.innerTol;

    // The temperature rides the flux the step closed on, so the buoyancy the
    // next step is forced with is the one this step's motion produced.
    if (energy) energy->correctEnergy(ctl.dt);

    if (ctl.linearSolver == "amg")
        log::info("amg: step setups total ", amgCache->setups,
                  " reuses ", amgCache->reuses);

    return res;
}

} // namespace cf
