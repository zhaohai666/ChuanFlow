#include "cf/fvm/SimpleSolver.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Log.h"
#include "cf/fvm/Ale.h"
#include "cf/fvm/AmgPreconditioner.h"
#include "cf/fvm/OutletBackflow.h"
#include "cf/fvm/PressureCorrection.h"

namespace cf
{

namespace
{

/// A coupling can also fail by turning every field into NaN, which then makes
/// the residuals read as zero; only finite fields mean anything.
bool fieldsFinite(const volVectorField& U, const volScalarField& p)
{
    for (const Vector& u : U.internalField())
    {
        if (!std::isfinite(u.x) || !std::isfinite(u.y) || !std::isfinite(u.z)) return false;
    }
    for (const scalar v : p.internalField())
    {
        if (!std::isfinite(v)) return false;
    }
    return true;
}

} // namespace

SimpleResult solveIncompressibleSimple(polyMesh& mesh,
                                       volVectorField& U,
                                       volScalarField& p,
                                       surfaceScalarField& phi,
                                       scalar nu,
                                       const Schemes& schemes,
                                       const SimpleControls& ctl,
                                       IEddyViscosity* turb,
                                       IEnergyCoupling* energy)
{
    const label nC = mesh.nCells();
    const auto& vol = mesh.cellVolumes();
    SimpleResult result;

    scalar contLag1 = std::numeric_limits<scalar>::infinity();
    scalar contLag2 = std::numeric_limits<scalar>::infinity();

    // 5.409 (T14): a properties provider replaces the scalar `nu` with a cell
    // field, harmonically averaged onto faces -- the same rule the shear-thinning
    // model uses, so a case cannot get one face rule from turbulence and another
    // from the fluid. Built once per solve: the provider moves only when its
    // update() is called, which is the caller's schedule, not the sweep's.
    Field<scalar> nuFace;
    if (ctl.props)
    {
        if (turb)
            cfFatal("SIMPLE: a properties block and a turbulence model both supply"
                    " the face viscosity, and the turbulence field already carries"
                    " the laminar nu -- adding them would double the viscosity in"
                    " silence, so declare one of the two");
        nuFace = nuFaceForMomentum(mesh, *ctl.props);
    }

    // 5.418 (W4): one AMG setup cache for the whole sweep loop. The pressure
    // CSR of a constant-coefficient laminar run is bit-identical sweep to
    // sweep, so the hierarchy is built once and reused; any operator change
    // fails the entry-for-entry comparison and pays a fresh setup.
    AmgSetupCache amgCache;
    // FL2 (W4): the declared reuse ceiling reaches the cache here; zero (every
    // case up to and including every 5.418 anchor) leaves the bit-exact rule.
    amgCache.reuseTol = ctl.amgReuseTol;

    // 5.446 (A1): the ALE relative flux. The mesh does not move inside a steady
    // solve, so the face velocity is built once; the closures that read it
    // (predictor flux, boundary flux) then carry (U - U_m).Sf. A steady loop
    // cannot price a volume change, so the motion must be volume-preserving --
    // the documented boundary of this hook (SimpleSolver.h).
    Field<Vector> faceMeshVel;
    if (ctl.meshVertexVel)
    {
        faceMeshVel = faceMeshVelocity(mesh, *ctl.meshVertexVel);
        rejectAleIncompatibleBcs(mesh, U);
        log::info("SIMPLE: ALE relative flux on (mesh velocity ",
                  mesh.nPoints(), " vertices; volume-preserving motion only)");
    }
    const Field<Vector>* fmvp = ctl.meshVertexVel ? &faceMeshVel : nullptr;

    for (int iter = 1; iter <= ctl.maxIterations; ++iter)
    {
        // 5.415 (W3): the provider is re-asked at the state this sweep has
        // reached, so the diffusion coefficient of the sweep being assembled is
        // the viscosity the fluid has at the current pressure (and temperature,
        // when the case solves one). The face field is rebuilt only when a cell
        // actually moved past propsTol, which is also the honest count of how
        // strongly the flow feeds back on its own properties.
        if (ctl.props && ctl.propsOnline)
        {
            const label moved = ctl.props->update(
                p.internalField(),
                ctl.temperature ? *ctl.temperature : Field<scalar>(),
                ctl.propsTol);
            ++result.propsUpdates;
            result.propsMoved = moved;
            if (moved > 0) nuFace = nuFaceForMomentum(mesh, *ctl.props);
        }
        if (turb) turb->correctTurbulence(0);
        const Field<Vector>* buoy = energy ? energy->buoyancyForce() : nullptr;

        // ---------------- momentum ----------------
        // deferred pressure gradient: the solve carries -V grad(p^n) so x is
        // the physical response to the current pressure iterate, while the
        // matrix source stays pressure-free and the gradient is added back
        // into HbyA below -- the velocity update then only sees grad(p_new) -
        // grad(p^n) (OpenFOAM's solve(UEqn == -fvc::grad(p))). Both halves
        // are needed: with the gradient in neither, the fixed point has
        // x = U - (V/aDiag) grad(p), the predictor flux carries a permanent
        // div(interp(x)) and the pressure absorbs it at the slow-mode scale
        // (measured: predictor continuity frozen at 2.4e-2, p ~ 700x
        // physical); with it only in the solve the fixed point is
        // double-forced instead.
        const Field<Vector> gradPn = fvc::grad(p, schemes.grad);
        fvMatrix UEqn(mesh, viewOf(U), "UEqn");
        UEqn.schemes() = schemes;
        // relaxation is applied against the old field below, not against the
        // matrix' zero initial guess
        UEqn.schemes().relaxation = 1.0;
        // The region's own acceleration, against the field the caller left at
        // the previous time level. Every sweep of this iteration is the SAME
        // step, so they all see one history: the term is a fixed matrix entry
        // and only the pressure and the convective response move. With it the
        // fixed point of the loop below is one implicit-Euler step, and the
        // diagonal it adds (V/dt) is what bounds rAU -- and with it every
        // pressure correction -- by dt.
        if (ctl.dt > 0 || ctl.uTimeOld != nullptr)
        {
            if (!(ctl.dt > 0))
                cfFatal("SIMPLE: an old velocity was supplied with no time step");
            if (ctl.uTimeOld == nullptr)
                cfFatal("SIMPLE: a time step was supplied with no velocity at the"
                        " previous time level");
            const std::string ddtU = schemes.ddtFor("U");
            if (ddtU != "Euler" && ddtU != "CrankNicolson")
                cfFatal("SIMPLE: the momentum equation is asked to step in time"
                        " while schemes ddt for U is '" + ddtU
                        + "', not 'Euler' or 'CrankNicolson'");
            if (ctl.uTimeOld->size() != static_cast<std::size_t>(nC))
                cfFatal("SIMPLE: the old velocity carries "
                        + std::to_string(ctl.uTimeOld->size()) + " cells for a"
                          " mesh of " + std::to_string(nC));
            // 5.712 (K3-2): the theta split rides the same fvMatrix body as
            // every fvm::ddtScheme consumer: full-weight unsteady diagonal,
            // theta implicit / (1-theta) explicit old-time spatial operator.
            fvm::ddt(UEqn, *ctl.uTimeOld, ctl.dt);
            if (ddtU == "CrankNicolson")
                UEqn.beginCnSplit(*ctl.uTimeOld, schemes.cnTheta);
        }
        fvm::div(UEqn, phi.values(), schemes.div);
        if (!nuFace.empty()) fvm::laplacianFace(UEqn, nuFace, schemes.laplacian, -1);
        else if (turb) fvm::laplacianFace(UEqn, turb->nuEffFace(), schemes.laplacian, -1);
        else fvm::laplacian(UEqn, nu, schemes.laplacian, -1);
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            // the buoyancy of the previous sweep's temperature, so the force and
            // the field that produced it belong to the same sweep
            Vector force = ctl.bodyForce;
            if (ctl.cellForce) force = force + (*ctl.cellForce)[u];
            // 5.444 (M1): the rotating-frame pair. The centrifugal half is an
            // exact gradient, so the pressure equation absorbs it and the
            // velocity keeps the physical response; the Coriolis half depends
            // on the velocity being solved, so it sees the sweep being
            // assembled -- the same one-sweep lag the porous sink uses.
            if (ctl.mrf) force = force + ctl.mrf->acceleration(c, U.internalField()[u]);
            const Vector rhs =
                vol[u] * (force + (buoy ? (*buoy)[u] : Vector::zero()) - gradPn[u]);
            // 5.407 (T7): the porous sink, added to the diagonal the row is
            // about to be solved with. The coefficient uses the velocity of the
            // sweep being assembled -- the lag is one sweep, which is what keeps
            // the linear part implicit and the quadratic part monotone.
            scalar pd = 0;
            if (ctl.porous)
            {
                scalar ik = 0, ic = 0;
                ctl.porous->resistance(c, ik, ic);
                if (ik != 0 || ic != 0)
                    pd = nu * ik + ic * mag(U.internalField()[u]);
            }
            for (int comp = 0; comp < 3; ++comp)
            {
                UEqn.addRhs(c, comp, rhs[comp]);
                if (pd != 0) UEqn.addDiag(c, comp, vol[u] * pd);
            }
        }

        fvMatrix::Controls mctl{ctl.linearTol, ctl.linearMaxIter, ctl.nonOrthCorrectors, "", nullptr};
        // 5.490 (NATGM): GMRES handles the non-symmetric momentum equation,
        // so the two GMRES words are handed to the momentum solve as well;
        // `amg` / `diagonal` keep their original pressure-only scope.
        if (ctl.linearSolver == "gmres" || ctl.linearSolver == "gmresIlu")
            mctl.linearSolver = ctl.linearSolver;
        UEqn.solve(mctl);
        const Field<Vector> UOld = U.internalField();

        // Physical momentum response rAUr = V/aDiag: the velocity's response
        // to a pressure gradient. It sets the pressure-Poisson scale and the
        // velocity correction below; both the flux closure and the correction
        // then use the SAME operator the momentum solve defines, which is
        // what makes the fixed point the discrete momentum balance itself.
        Field<scalar> rAUr(static_cast<std::size_t>(nC));
        {
            const Field<scalar>& d = UEqn.aDiag(0);
            for (int comp = 1; comp < 3; ++comp)
            {
                // constant nu (or isotropic nu + nut) and a cell-local mass
                // term make the components share the diagonal; assert that
                // rather than re-solving per component.
                const Field<scalar>& dc = UEqn.aDiag(comp);
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    if (std::abs(d[u] - dc[u]) > 1e-10 * (std::abs(d[u]) + std::abs(dc[u]) + 1.0))
                        cfFatal("SIMPLE: momentum diagonal differs between components");
                }
            }
            for (label c = 0; c < nC; ++c)
            {
                rAUr[static_cast<std::size_t>(c)] =
                    vol[static_cast<std::size_t>(c)] / std::max(d[static_cast<std::size_t>(c)], 1e-300);
            }
        }

        // ---------------- HbyA ----------------
        // the pressure-free blend of the solved field. The momentum solve
        // carried -V grad(p^n) in its rhs, so on its solution the
        // pressure-free H operator is h_free = V bodyForce + (positive
        // couplings).x = aDiag x + V grad(p^n), and Hfree = (1-relaxU) UOld
        // + relaxU x is OpenFOAM's constrainHbyA(rAU*UEqn.H(), U, p) up to
        // the deferred split of the pressure term: the solved response to
        // grad(p^n) rides inside x and is removed again by the velocity
        // correction below, which reacts to grad(p_new) - grad(p^n). At the
        // fixed point UOld = x = U and the momentum balance
        // aDiag U - offdiag U = V bodyForce - V grad(p) holds exactly,
        // whatever relaxU is.
        volVectorField HbyA(mesh, "HbyA");
        Field<Vector> Hfree(static_cast<std::size_t>(nC));
        {
            for (int comp = 0; comp < 3; ++comp)
            {
                const Field<scalar>& x = UEqn.solution()[static_cast<std::size_t>(comp)];
                for (label c = 0; c < nC; ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    Hfree[u][comp] =
                        (1.0 - ctl.relaxU) * UOld[u][comp] + ctl.relaxU * x[u];
                    HbyA.internalField()[u][comp] = Hfree[u][comp];
                }
            }
        }
        // constrainHbyA: where the velocity is prescribed the response keeps
        // that normal flux, elsewhere it stays a zero-gradient field.
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            // 5.445: a total-pressure inlet prescribes its face speed from
            // the live pressure, and the response has to carry the same law
            // -- a zeroGradient response there would read the cell's own
            // velocity, not the Bernoulli face, at the flux the pressure
            // equation is balanced against.
            scalar tp0;
            Vector tdir;
            const volScalarField* tpress = nullptr;
            if (U.totalPressureBc(patch, tp0, tdir, tpress))
            {
                HbyA.setPatchTotalPressure(patch, tp0, tdir, p);
                continue;
            }
            const std::string utype = U.patchBcType(patch);
            // 5.540: the response field carries the same mass-flow law: its
            // predictor flux has to be the prescribed inward rate, not the
            // cell's own velocity (which would leave the inlet column out of
            // the pressure balance).
            if (utype == "massFlowInlet")
            {
                scalar q = 0, a = 0;
                if (!U.massFlowBc(patch, q, a))
                    cfFatal("SIMPLE: massFlowInlet patch lost its rate");
                HbyA.setPatchMassFlow(patch, q, a);
                continue;
            }
            // 5.540: a slip wall keeps its law on the response too, so the
            // predictor flux through the wall is the same zero it is on U.
            if (utype == "slip")
            {
                HbyA.setPatchValue(patch, "slip", Vector::zero());
                continue;
            }
            const bool fixed = utype == "fixedValue";
            // 5.445: a cyclic cut couples the response across the pairing too
            // -- zeroGradient there would read the cell's own velocity instead
            // of the partner's, breaking the flux cancellation the closed
            // domain depends on.
            if (U.patchBcType(patch) == "cyclic")
            {
                HbyA.setPatchValue(patch, "cyclic", Vector::zero());
                continue;
            }
            HbyA.setPatchValue(patch, fixed ? "fixedValue" : "zeroGradient",
                               fixed ? U.patchValue(patch) : Vector::zero());
        }
        // The prescription can be face-by-face -- an inlet carrying a profile
        // instead of one number spread over the whole patch -- and then the
        // response has to carry the same faces: the predictor flux is what the
        // pressure equation is balanced against, so a flat one over a shaped
        // boundary leaves an imbalance in the boundary column that no amount
        // of iterating removes.
        HbyA.adoptFaceValuesFrom(U);

        // ---------------- predictor flux ----------------
        // flux(HbyA) only, OpenFOAM's phiHbyA: no cell pressure gradient
        // enters the predictor. The pressure flux is carried exclusively by
        // the face-normal gradient of the pressure solve below, which is
        // what keeps the face velocity Rhie-Chow consistent -- a cell
        // gradient here would pair with the SnGrad closure into an
        // interpolate-vs-SnGrad mismatch that the pressure equation then
        // absorbs as a permanent forcing (measured: the outlet column of
        // the verification channel collapsed 27% in Ux under exactly that
        // forcing).
        if (ctl.pressureFreePredictor)
        {
            // 5.417 (W4): take the deferred pressure response back out of the
            // field the predictor flux is built from, so the only pressure
            // term left in the flux is the rAUf snGrad(p) that correctFluxes
            // subtracts. Internal cells only: a prescribed patch keeps its
            // own flux, which carries no pressure response to remove.
            for (label c = 0; c < nC; ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                HbyA.internalField()[u] =
                    Hfree[u] + ctl.relaxU * rAUr[u] * gradPn[u];
            }
        }
        updatePhiInternal(mesh, HbyA, phi, fmvp);
        phi.correctBoundaryFlux(HbyA, fmvp);
        // 5.561 (SIMPLEOUT): a pressure outlet whose predictor flux reversed
        // feeds back the declared backflow velocity on those faces -- the
        // steady twin of the transient corrector's closure. It is applied to
        // the predictor, BEFORE the pressure Poisson: the reversed faces carry
        // the backflow rate into the continuity balance and the pressure
        // equation closes the columns around it, so the reported flux stays
        // divergence-free (a clamp over the closed flux instead leaves a
        // residual leak the stop test cannot see, and the steady state with a
        // mismatch rate would still read as converged).
        if (ctl.backflowPatch >= 0)
            result.backflowFaces = std::max(
                result.backflowFaces,
                applyOutletBackflow(mesh, U, phi, ctl.backflowPatch,
                                    ctl.backflowVelocity, fmvp));

        // adjustPhi -- ONLY when the pressure has no fixed value anywhere
        // (OpenFOAM's p.needReference()): then the Poisson is null-mode
        // pinned by the global balance. With a pressure-Dirichlet patch the
        // boundary absorbs the imbalance physically, and a rescale here
        // would instead invert the free-boundary flux (measured on the
        // inlet-driven channel: outlet flux ~0 at startup, the rescale
        // factor (freeSum-netSum)/freeSum blew up and drove the outlet to
        // -Q, which the full-p Poisson turned into a 70x-physical pressure
        // and divergence).
        {
            const auto& patches = mesh.patches();
            bool needReference = true;
            for (label patch = 0; patch < mesh.nPatches(); ++patch)
            {
                if (p.patchBcType(patch) == "fixedValue") needReference = false;
            }
            if (needReference)
            {
                scalar netSum = 0, freeSum = 0;
                for (label patch = 0; patch < mesh.nPatches(); ++patch)
                {
                    const std::string ut = U.patchBcType(patch);
                    const bool fixedU = ut == "fixedValue" || ut == "massFlowInlet";
                    scalar s = 0;
                    for (label f = patches[patch].start;
                         f < patches[patch].start + patches[patch].size; ++f)
                    {
                        s += phi.values()[static_cast<std::size_t>(f)];
                    }
                    netSum += s;
                    if (!fixedU) freeSum += s;
                }
                if (std::abs(freeSum) > 1e-30)
                {
                    const scalar scale = (freeSum - netSum) / freeSum;
                    for (label patch = 0; patch < mesh.nPatches(); ++patch)
                    {
                        const std::string ut = U.patchBcType(patch);
                        if (ut == "fixedValue" || ut == "massFlowInlet") continue;
                        for (label f = patches[patch].start;
                             f < patches[patch].start + patches[patch].size; ++f)
                        {
                            phi.values()[static_cast<std::size_t>(f)] *= scale;
                        }
                    }
                }
            }
        }

        const scalar contErr = continuityError(mesh, phi);
        const Field<scalar> divPhi = fvc::divPhi(mesh, phi.values());

        // ---------------- pressure ----------------
        // OpenFOAM's full-p form: the Poisson solves for the WHOLE pressure
        // under the case's own p boundary conditions, not for a correction
        // pinned to 0 on pressure-fixed patches -- such a BC would freeze
        // whatever error p^n carries there, and the fixed point absorbs it
        // through the boundary cells. The rhs is the predictor imbalance, so
        // at the fixed point (pFull = p) the pressure satisfies exactly
        // L p = div(flux(U)) with the flux closed below divergence-free.
        volScalarField pFull(mesh, "pFull");
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            pFull.setPatchValue(patch, p.patchBcType(patch), p.patchValue(patch));
        }
        // The case's pressure boundary can be face-by-face (5.444: the walls
        // of a closed rotating box carry the centrifugal head, which varies
        // along them); the Poisson has to see the same prescription the case
        // declared, exactly like HbyA adopts the velocity's faces above.
        pFull.adoptFaceValuesFrom(p);
        const Field<scalar> rAUf = interpolateToFaces(mesh, rAUr);
        fvMatrix pEqn(mesh, viewOf(pFull), "pEqn");
        pEqn.schemes() = schemes;
        pEqn.schemes().relaxation = 1.0;
        fvm::laplacianFace(pEqn, rAUf, schemes.laplacian, -1);
        for (label c = 0; c < nC; ++c)
        {
            pEqn.addRhs(c, 0, -divPhi[static_cast<std::size_t>(c)]);
        }
        // 5.445: the total-pressure boundary's flux responds to this unknown
        // (the predicted faces were read at the case's p, which is the same
        // field the Poisson linearises around); see pisoSolver.cpp.
        coupleTotalPressureFlux(mesh, U, p.internalField(), pEqn);
        // 5.418 (W4): the opt-in linear solver reaches the PRESSURE Poisson
        // equation only; the momentum solve above keeps the native path.
        fvMatrix::Controls pctl = mctl;
        pctl.linearSolver = ctl.linearSolver;
        if (ctl.linearSolver == "amg") pctl.amgCache = &amgCache;
        const SolverReport pRep = pEqn.solve(pctl);
        if (!pRep.converged) log::warn("SIMPLE: pressure solve did not converge");
        const Field<scalar> pFullNew = pEqn.solution()[0];
        for (label c = 0; c < nC; ++c)
        {
            pFull.internalField()[static_cast<std::size_t>(c)] =
                pFullNew[static_cast<std::size_t>(c)];
        }

        // ---------------- correct ----------------
        // the flux closes with the UNRELAXED solved pressure so the reported
        // phi is divergence-free; p then relaxes toward the solved pressure
        // and the velocity reacts to the pressure CHANGE at the physical
        // response rAUr, completing the deferred split (x responded to
        // grad(p^n), the correction removes grad(p^n) and installs
        // grad(p_new)). Both halves use the SAME aP.
        //
        // aP adapts to the solved-pressure step: the sweep-1 Poisson closes
        // the raw startup imbalance at the local-response scale, K x the
        // physical pressure (K ~ 70 on the 100x20 channel, the elongation
        // ratio), and a step of that size fed back through grad(p) makes the
        // coupling oscillate with gain ~ K. Keeping the step under ~15% of
        // the field scale stays inside the loop's linear regime, where it is
        // a fixed-point 2-cycle with rate |1 - 2 aP| -- so as the step
        // shrinks the factor opens toward relaxP instead of crawling at the
        // startup-safe floor. pRelaxStart = 0 recovers the constant relaxP.
        const Field<Vector> gradPFull = fvc::grad(pFull, schemes.grad);
        correctFluxes(mesh, pFull, gradPFull, rAUf, schemes, phi);
        // 5.445: the total-pressure faces close on the solved pressure, the
        // same field the flux correction used (see pisoSolver.cpp).
        closeTotalPressureFlux(mesh, U, pFull.internalField(), phi);

        scalar pStep = 0, pScale = 0;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            pStep = std::max(pStep, std::abs(pFullNew[u] - p.internalField()[u]));
            pScale = std::max(pScale, std::abs(p.internalField()[u]));
        }
        const scalar aP = ctl.pRelaxStart > 0
            ? std::min(ctl.relaxP,
                       std::max(ctl.pRelaxStart, 0.15 * pScale / std::max(pStep, 1e-300)))
            : ctl.relaxP;

        scalar pDeltaMax = 0;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar dp = aP * (pFullNew[u] - p.internalField()[u]);
            pDeltaMax = std::max(pDeltaMax, std::abs(dp));
            p.internalField()[u] += dp;
            U.internalField()[u] = Hfree[u]
                                 - aP * rAUr[u] * (gradPFull[u] - gradPn[u]);
        }

        // Temperature is transported by the flux this sweep closed, so the
        // buoyancy the next sweep is forced with comes from the velocity field
        // that the current sweep produced.
        if (energy) energy->correctEnergy(0);

        const scalar errAfter = continuityError(mesh, phi);

        // The fixed-point change of the whole velocity update -- momentum
        // relaxation plus the pressure response. It is the only signal here
        // that speaks to the momentum balance: continuity can be satisfied by
        // a velocity field that has nothing to do with the forces, which a
        // streamwise-uniform case makes explicit -- every phi is zero, so
        // continuity reads 0 on iteration 1 and the wall shear is never felt.
        // Gating on it, a force-driven wall-function channel converges as a
        // steady problem in about 30 iterations.
        scalar uMax = 0, dUMax = 0;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            uMax = std::max(uMax, mag(U.internalField()[u]));
            dUMax = std::max(dUMax, mag(U.internalField()[u] - UOld[u]));
        }
        // 5.669: a floor on the velocity scale the change is relative to, so
        // that a field resting at round-off can still report settled
        // (default 0 keeps the historical ratio for every existing case).
        const scalar uScale = std::max(uMax, ctl.momentumFloor);
        const scalar uRes = dUMax / std::max(uScale, 1e-300);

        log::info("SIMPLE iter ", iter, ": continuity ", contErr,
                  " (corrected ", errAfter, ", dp ", pDeltaMax, ", dU ", uRes, ")");
        result.iterations = iter;
        result.finalContinuityError = contErr;
        result.finalMomentumResidual = uRes;
        if (!std::isfinite(contErr) || !std::isfinite(pDeltaMax) || !fieldsFinite(U, p))
        {
            log::error("SIMPLE: diverged at iteration ", iter);
            break;
        }
        // Outer convergence. The predictor flux is built from HbyA alone and
        // the pressure-flux half is only added by the correction below, so
        // the reported predictor continuity floors at the HbyA/pressure-flux
        // mismatch (it converges with the pressure, but to a finite level:
        // ~5e-3 on the verification channel) -- continuityTol stays reachable
        // only for cases where that level sits under it. The |dp| branch is
        // therefore the honest outer stop: the pressure step decays at the
        // 2-cycle rate |1 - 2 aP| and reading under pcorrTol with the
        // velocity settled means the fixed point is reached. It needs
        // continuity to have stopped growing and is only consulted once the
        // startup transient has passed.
        // momentumTol gates both branches on the velocity having settled.
        // "Stopped growing" is a statement about this sweep and the one two
        // cycles ago, not about the best the sweep ever saw: a block restarted
        // at a different rate begins below the floor the new problem settles
        // at (a profiled inlet moves that floor by a factor of twenty), and a
        // memory of that beginning refuses the stop for hundreds of sweeps
        // after the pressure has stopped moving. Two cycles is the loop's own
        // period, so the comparison is made phase against phase, and growth
        // still shows up as growth.
        const bool settled = contErr <= contLag2 * 1.01 + 1e-12;
        const bool momentumSettled = !(ctl.momentumTol > 0) || uRes <= ctl.momentumTol;
        if (momentumSettled &&
            (contErr < ctl.continuityTol ||
             (iter >= 5 && ctl.pcorrTol > 0 && pDeltaMax < ctl.pcorrTol && settled)))
        {
            result.converged = true;
            break;
        }
        contLag2 = contLag1;
        contLag1 = contErr;
    }

    if (ctl.linearSolver == "amg")
    {
        log::info("amg: setups total ", amgCache.setups,
                  " reuses ", amgCache.reuses);
        // FL2 (W4): the refresh count and the wall-clock split are what the
        // acceleration statement is made of, so the run reports them instead of
        // leaving them to an external stopwatch. Printed only when the reuse
        // ceiling was declared: every 5.418 anchor keeps its exact line set.
        if (amgCache.reuseTol > 0)
            log::info("amg: refreshes ", amgCache.refreshes, " tol ", amgCache.reuseTol,
                      " setupWall ", amgCache.setupSeconds, " solveWall ",
                      amgCache.cycleSeconds, " cgSolves ", amgCache.solves);
    }

    return result;
}

} // namespace cf
