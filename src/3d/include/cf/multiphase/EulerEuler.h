#pragma once

#include <string>
#include <vector>

#include "cf/fvm/FvMatrix.h"

namespace cf::eulerEuler
{

/// 5.232: the 3D Euler-Euler (two-fluid) kernel. Where VOF carries one
/// mixture velocity and an interface fraction, this model carries a velocity
/// field PER PHASE -- gas `UG`, liquid `UL` -- and a phase fraction `alphaG`
/// that is advected by its own phase's flux. The liquid fraction is the
/// identity `alphaL = 1 - alphaG`; it is never transported separately, so the
/// two phases can only ever fill the cell together.
///
/// Everything is built from the project's own FVM operator layer
/// (fvMatrix / fvm::div / fvm::laplacian / fvc::grad, see
/// src/3d/src/discrete), and the pressure-velocity coupling mirrors the
/// single-phase PISO step of src/3d/src/solvers/pisoSolver.cpp: a
/// pressure-free momentum response per phase, then a Poisson for the FULL p
/// on the MIXTURE continuity `div(alphaG*UG + alphaL*UL) = 0`, then the
/// alpha-weighted pressure response back into both phase velocities. Solving
/// full p (not accumulating p') is the same collocation argument PisoSolver.h
/// documents.
///
/// Phase momentum, per unit volume, phase k in {G, L}:
///
///   alpha_k rho_k (dUk/dt + (Uk.grad)Uk)
///       = -alpha_k grad p + alpha_k rho_k g + K (U_other - Uk)
///         + div(alpha_k mu_k grad Uk)
///
/// The convective term is carried by the PHASE flux `alpha_k (Uk.Sf)` (the
/// conservative `div(alpha_k Uk Uk)` reading of the same term), the diffusion
/// by `fvm::laplacian` with the cell-centred `alpha_k mu_k` (harmonic face
/// averaging), and the time term by an alpha-weighted backward Euler.
///
/// The interphase exchange `K (U_other - Uk)` is the 3D restatement of the
/// 1D two-fluid dynamic-slip closure (architecture.md 4.3, the
/// `sigma = C s|s|` interfacial drag of src/1d/include/cf/1d/TwoFluid.h):
/// a momentum exchange per unit volume that is equal and opposite on the two
/// phases, linearised as `K * slip` with the slip treated implicitly. The
/// two declared closures are
///
///   constant          K = beta (kg/m3/s), uniform, the linear Stokes-pair
///                     drag; tau_k = alpha_k rho_k / K is each phase's own
///                     response time to the other.
///   schillerNaumann   K = (3/4) Cd(Re) rhoL alphaG |UG-UL| / dp with
///                     Re = rhoL |UG-UL| dp / muL and Cd the published
///                     sphere law `cf::sphereDragCoefficient` (Dpm.h, the
///                     same law the DPM increment owns). The |slip| factor
///                     makes it exactly the 1D quadratic form: the exchange
///                     is C_eff |s| s with C_eff = (3/4) Cd rhoL alphaG / dp.
///
/// The drag is applied as a closed-form 2x2 pair solve per cell (both new
/// velocities implicit in each other's drag), so the impulses are equal and
/// opposite at the SAME velocity pair: the mixture momentum
/// `alphaG rhoG UG + alphaL rhoL UL` changes only by the body forces and the
/// boundary fluxes, never by the drag. Each phase's row of that pair is the
/// implicit pairing identity
///
///   (alpha_k rho_k V/dt)(Uk_new - gR_k) = K V (U_other_new - Uk_new),
///
/// with gR_k the pressure-corrected momentum response, so the per-phase time
/// constant tau_k = alpha_k rho_k / K enters exactly as the drag response
/// K dt/(alpha_k rho_k) = dt/tau_k (the phase mass, not the full operator
/// diagonal: convection and diffusion ride in gR_k).
///
/// The phase fraction transport reuses `vof::advectAlpha` verbatim: upwind
/// convection of alphaG by the gas flux. With a divergence-free gas flux and
/// alpha in [0,1] at the boundaries the M-matrix keeps alpha in [0,1] with no
/// clipping (VoF.h documents the property); the kernel's cases are built so
/// the statement holds, and the checker measures it every frame.
///
/// 5.492 (EELIFT): optional non-drag interphase forces on the same two-fluid
/// coupling. Both are written for the DISPERSED GAS phase in the liquid
/// carrier and applied equal-and-opposite to the liquid, so neither creates
/// mixture momentum (the pair's sum identity is preserved cell by cell and
/// the pressure Poisson sees only the volume-flux change):
///
///   lift (LiftModel)    F_G = Cl * alphaG * rhoL * ((UL - UG) x curl UL)
///                       F_L = -F_G. The shear-lift coefficient is the
///                       Saffman (1968) closed form for the per-volume force
///                       of spherical bubbles/drops of diameter d:
///                         Cl = (3/(2*pi)) * 6.46 * sqrt(nuL/|omega|) / d
///                       with omega = curl(UL), nuL = muL/rhoL, i.e.
///                       F = Cl alphaG rhoL (Uslip x omega) = 3.0845 alphaG
///                       rhoL sqrt(nuL/|omega|) (Uslip x omega)/d -- the
///                       force per unit volume of the published single-
///                       particle law 6.46 rhoL a^2 sqrt(nuL|omega|) Uslip x
///                       omega/|omega| times n = 3 alphaG/(4 pi a^3). The
///                       direction is toward the faster carrier side. `saffman`
///                       is that low-Re law; `saffmanMei` multiplies Cl by the
///                       Mei (1992) finite-Re correction
///                         f = (1 - 0.3314 sqrt(Sr)) exp(-Re/10) + 0.3314 sqrt(Sr)
///                           (Re <= 40)
///                         f = 0.0524 sqrt(Sr Re)     (Re > 40)
///                       with Re = rhoL |Uslip| d / muL and
///                       Sr = |omega| d / |Uslip|. Zero slip or zero
///                       vorticity gives zero force (no 0/0).
///
///   virtual mass       F_G = Cvm alphaG rhoL (DUL/Dt - DUG/Dt) = -F_L,
///                       M = Cvm alphaG rhoL. Discretised with the backward
///                       difference of the step's own momentum equations,
///                       (U' - U^n)/dt (convective part neglected, stated
///                       boundary), the added mass enters the SAME closed-form
///                       2x2 pair solve as the drag:
///                         A_k = m_k + K dt + M,  B = K dt + M,
///                         rhs_G = m_G gR_G - M S^n,  rhs_L = m_L gR_L + M S^n
///                       with S^n = UL^n - UG^n the step-start slip,
///                       det = A_G A_L - B^2 and
///                         UG' = (A_L rhs_G + B rhs_L)/det,
///                         UL' = (B rhs_G + A_G rhs_L)/det.
///                       Summing the two rows cancels M exactly, so the
///                       mixture momentum and the classic drag decay
///                       lambda = mu/(mu + K dt) (mu = m_G m_L/(m_G+m_L))
///                       become lambda_vm = (mu+M)/(mu+M+Kdt): virtual mass
///                       slows the slip transient and leaves the terminal
///                       slip F_body/K unchanged. M = 0 or model none takes
///                       the pre-5.492 arithmetic verbatim.

struct FluidProps
{
    scalar rhoG = 0; // kg/m3
    scalar rhoL = 0; // kg/m3
    scalar muG = 0;  // Pa.s
    scalar muL = 0;  // Pa.s
};

struct DragModel
{
    std::string model = "constant"; // constant | schillerNaumann
    scalar beta = 0;                // constant: kg/m3/s
    scalar diameter = 0;            // schillerNaumann: m
};

/// 5.492: optional lift closure on the dispersed gas phase. `none` (the
/// default) leaves the kernel byte-identical to its pre-5.492 path.
struct LiftModel
{
    std::string model = "none"; // none | saffman | saffmanMei
    scalar diameter = 0;        // m: dispersed bubble/drop diameter
};

/// 5.493 (EEWALL): optional Antal wall lubrication closure. The wall force
/// keeps the dispersed gas off the wall:
///   F_G = + C_WL(y_w) * alphaG * rhoL * |slip_parallel|^2 / d * n_hat
///   F_L = -F_G,
/// where n_hat is the inward unit normal of the nearest wall face plane
/// (pointing from the wall into the fluid), slip_parallel = slip - (slip.n_hat)
/// n_hat removes the normal component (only the wall-parallel slip drives the
/// lubrication), y_w is the inward plane distance min_f dot(C_cell - C_f,
/// n_hat_f) over the declared wall patches, and Antal et al. (1991),
/// C_WL(y_w) = max(0, Cw1 + Cw2 * d / y_w) with Cw1 = -0.01, Cw2 = 0.05, so
/// the force vanishes beyond y_w = 5 d. Cells with no wall (or C_WL = 0) get
/// zero force. `none` keeps the pre-5.493 default path untouched.
struct WallLubricationModel
{
    std::string model = "none"; // none | antal
    scalar diameter = 0;        // m: dispersed bubble/drop diameter
    scalar Cw1 = -0.01;         // Antal first coefficient
    scalar Cw2 = 0.05;          // Antal second coefficient
};

/// 5.494 (EETHERM): optional interphase heat transfer and thermal phase
/// change behind `heatTransfer{ model ranzMarshall; diameter; cpG; cpL;
/// kG; kL; phaseChange none|thermal; Tsat; latentHeat; }`. `none` (absent
/// block / model none) keeps the standing isothermal kernel byte-identical.
///
/// The dispersed gas is the sphere of diameter d in the continuous liquid
/// carrier (the drag/lift convention). Both phases carry temperatures TG, TL
/// with constant cp (J/(kg K)) and thermal conductivity k (W/(m K)). The
/// interfacial area per volume of spheres is a_i = 6 alphaG / d and the
/// Ranz & Marshall (1952) sphere Nusselt law is
///   Re  = rhoL |UL - UG| d / muL        (continuous liquid)
///   Pr_k = cp_k mu_k / k_k              (k = G, L)
///   Nu_k = 2 + 0.6 Re^(1/2) Pr_k^(1/3)
///   h_k  = Nu_k k_k / d,  H_k = a_i h_k = 6 alphaG Nu_k k_k / d^2
/// (W/(m3 K)). At zero slip Nu_k = 2 exactly (pure-conduction limit; no
/// 0/0).
///
/// Sensible exchange only (`phaseChange none`): one coefficient H_L on the
/// liquid side transfers heat Q = H_L (TG - TL); implicit backward-Euler
/// pair per cell, with C_k = alpha_k rho_k cp_k,
///   a = H_L dt / C_G, b = H_L dt / C_L, D = 1 + a + b,
///   TG' = ((1+b) TG + a TL)/D, TL' = (b TG + (1+a) TL)/D,
/// so C_G TG + C_L TL is conserved exactly.
///
/// Thermal phase change (`phaseChange thermal`): the interface sits at Tsat
/// with zero heat capacity and both resistances H_L (liquid side) and H_G
/// (gas side):
///   q_L = H_L (TL - Tsat), q_G = H_G (TG - Tsat)   (W/m3 into interface)
///   m_dot = (q_L + q_G) / (L - cpL (TL - Tsat))    (kg/(m3 s) > 0 evaporating)
/// where L = latentHeat (J/kg) and the denominator accounts for the liquid
/// bulk enthalpy cpL (TL - Tsat) carried by the evaporating mass (vapor
/// leaves the interface at saturation enthalpy L). The explicit cell update
/// (step-start temperatures, frozen masses over the source sub-step) is the
/// exact local two-phase enthalpy bookkeeping
///   M_L' = M_L - dt m_dot,  E_L' = M_L cpL x - dt (q_L + m_dot cpL x)
///   M_G' = M_G + dt m_dot,  E_G' = M_G (L + cpG y) - dt q_G + dt m_dot L
///   x' = E_L'/(M_L' cpL),   y' = (E_G'/M_G' - L)/cpG
/// (x = TL - Tsat, y = TG - Tsat, M_k = alpha_k rho_k) which conserves
/// E_L + E_G exactly within the sub-step, and the mass source changes the
/// gas fraction by alphaG' = alphaG + dt m_dot / rhoG. The mixture volume
/// expansion S_v = m_dot (1/rhoG - 1/rhoL) enters the continuity Poisson RHS
/// so both phase masses stay consistent with the phase-fraction transport.
/// Explicit in dt (no implicit phase-change Jacobian); declared boundary:
/// no enthalpy advection/diffusion and no momentum source from the mass
/// transfer.
struct HeatTransferModel
{
    std::string model = "none"; // none | ranzMarshall
    scalar diameter = 0;        // m: dispersed gas diameter
    scalar cpG = 0;             // J/(kg K)
    scalar cpL = 0;             // J/(kg K)
    scalar kG = 0;              // W/(m K)
    scalar kL = 0;              // W/(m K)
    std::string phaseChange = "none"; // none | thermal
    scalar Tsat = 0;            // K: saturation temperature (thermal)
    scalar latentHeat = 0;      // J/kg: L (thermal)
};

/// 5.558 (EESHARP): optional interface compression (Weller-style sharpening)
/// on the gas-fraction transport. The phase fraction is transported by
///   d(alpha)/dt + div(phi alpha) + div(phi_c) = 0
/// with the compensating face flux (internal faces only, zero on every
/// boundary face, so the global phase volume is conserved identically)
///   phi_c = U_r (n_f . S_f) alpha_f (1 - alpha_f),
///   U_r   = min(cAlpha |phi_f|/|S_f|, max_f |phi_f|/|S_f|),
/// where n_f is the owner-weighted interpolation of the cell unit normals
/// grad(alpha)/|grad(alpha)| (zero where the gradient vanishes) and alpha_f
/// the linear face interpolation. The flux is applied explicitly after the
/// upwind advection step and limited by a cell-wise Zalesak FCT factor
///   R_out = min(1, (alpha V/dt + N) / P),  R_in = min(1, ((1-alpha) V/dt + P)/N)
/// (P/N the raw outflow/inflow of phi_c per cell; face limiter
/// min(R_out(donor), R_in(receiver))), so alpha stays in [0,1] and the
/// compression never adds or removes phase volume. cAlpha = 0 (or an absent
/// block) leaves the step bit-identical to the standing kernel.
struct InterfaceCompression
{
    scalar cAlpha = 0; // dimensionless compression factor, >= 0; 0 = off
};

/// 5.558 (EEGROUP): two bubble-size groups (small / large) with their own
/// number-density transport and an optional volume-conserving inter-group
/// transfer.
///
/// Each group k owns a number density n_k (1/m^3, the `nSmall`/`nLarge`
/// fields), carried by the GAS flux `phi_G` (the same flux the phase
/// fraction uses) with the same upwind backward-Euler operator, so the
/// group volume fractions alpha_k = n_k v_k (v_k = pi d_k^3/6) stay in
/// [0,1] and, with a zero transfer coefficient, alpha_k = f_k alpha_G holds
/// cell by cell at every step (linearity of the shared advection operator).
///
/// Inter-group transfer (both terms volume conserving exactly, since
/// ratio = v_large/v_small and ratio*v_small = v_large):
///   coalescence  Re_c = Kc n_small^2      [1/(m^3 s)], Kc [m^3/s]:
///                n_small -= ratio Re_c,   n_large += Re_c
///   breakup      Re_b = Kb n_large        [1/(m^3 s)], Kb [1/s]:
///                n_small += ratio Re_b,   n_large -= Re_b
/// explicit per step with the positivity limiters
///   lambda_b = min(1, 1/(dt Kb)),  lambda_c = min(1, 1/(dt ratio Kc n_small))
/// so a step never consumes more bubbles than a cell holds (n >= 0) and
/// v_small n_small + v_large n_large is invariant to round-off.
///
/// The interfacial area concentration of group k is a_i,k = 6 alpha_k/d_k
/// (m^2/m^3, spheres), so the total a_i = sum_k 6 alpha_k/d_k and the
/// Schiller-Naumann drag is summed per group (each with its own diameter
/// and own Reynolds number), reducing exactly to the single-diameter law
/// when d_small = d_large and n_small v_small + n_large v_large = alpha_G.
/// 5.575 (PBMEE): optional online PBM closure nested inside sizeGroups{},
/// adding the three pieces missing from the 5.558 two-group transport:
///   nucleation:  J (1/(m3 s)) creates small-group bubbles at rate J per
///                cell volume, with gas volume dn*vS added to alphaG and the
///                matching mass transfer rhoG*J*vS moved from liquid to gas
///                (pressure continuity gets mDot (1/rhoG - 1/rhoL) V);
///   kernels:     coalescenceKernel constant -> Kc = C (m3/s);
///                turbulent -> Kc = C eps^(1/3) (dS + dL)^(7/3)
///                (Kolmogorov scaling, C dimensionless, eps in m2/s3);
///   group diffusion: Fickian explicit conservative diffusion of nSmall and
///                nLarge with diffusivity D (m2/s), zero-gradient at patches.
/// Absent pbm{} leaves 5.558 output byte-identical. pbm.coalescenceKernel and
/// the standing sizeGroups.coalescence may not both be active.
struct SizeGroupPbm
{
    bool enabled = false;
    scalar nucleationRate = 0; // J, 1/(m3 s), finite >= 0
    scalar diffusivity = 0;    // D, m2/s, finite >= 0
    std::string coalescenceKernel = "none"; // none | constant | turbulent
    scalar kernelCoefficient = 0; // constant: m3/s; turbulent: dimensionless
    scalar dissipation = 0;       // eps, m2/s3, required for turbulent
};

struct SizeGroupModel
{
    scalar dSmall = 0;        // m: small-bubble diameter
    scalar dLarge = 0;        // m: large-bubble diameter (>= dSmall)
    scalar smallFraction = 0; // gas volume fraction carried by the small
                              // group at t=0, read per cell from alpha_G(x)
    scalar coalescence = 0;   // Kc, m^3/s: small+small -> large
    scalar breakup = 0;       // Kb, 1/s: large -> small
    SizeGroupPbm pbm;         // 5.575: optional online PBM closure
};

/// 5.574 (EETURB): optional turbulent dispersion closure on the dispersed
/// gas phase. A gradient-diffusion (eddy-diffusivity) force
///   F_G = - C_TD * rhoL * (nu_t / sigma_t) * grad(alphaG)
///   F_L = -F_G
/// with the declared turbulent viscosity nu_t (m^2/s), turbulent Schmidt
/// number sigma_t and coefficient C_TD. The force is per unit mixture volume
/// (kg/(m^2 s^2)); it points down the gas-fraction gradient, i.e. from high
/// to low gas holdup, and is applied equal-and-opposite to the liquid so the
/// mixture momentum is unchanged. `none` (absent block / model none) leaves
/// the standing kernel byte-identical.
struct TurbulentDispersionModel
{
    std::string model = "none"; // none | diffusion
    scalar turbulentViscosity = 0; // m^2/s: nu_t
    scalar schmidtNumber = 0;      // dimensionless: sigma_t
    scalar coefficient = 0;        // C_TD, dimensionless, >= 0
    bool fromTurbulence = false;   // 5.577: nu_t = Cmu k^2/eps online
};

/// 5.577 (EEMTURB): local mixture k-epsilon source closure on the two-fluid
/// kernel. k and epsilon are uniform initial fields (k0, eps0); at each step
/// the mixture production is
///   P  = nu_t * 2 S_ij S_ij,                 nu_t = Cmu k^2 / eps
///   Pb = Cb * alphaG (1-alphaG) |UG-UL|^3 / db   (optional bubble-induced)
/// using the step-start liquid velocity gradient and slip, and the pair is
/// advanced by explicit Euler:
///   k   <- k   + dt (P + Pb - eps)
///   eps <- eps + dt (C1 eps/k (P + Pb) - C2 eps^2/k),
/// clipped at 1e-30. The updated nu_t = Cmu k^2/eps is what
/// turbulentDispersion{ fromTurbulence true; } uses on the following step.
struct EeTurbulenceModel
{
    bool enabled = false;
    std::string model = "none"; // mixtureKEpsilon
    scalar Cmu = 0.09;
    scalar C1 = 1.44;
    scalar C2 = 1.92;
    scalar k0 = 0;
    scalar eps0 = 0;
    bool bubbleInduced = false;
    scalar bubbleCoefficient = 0; // Cb, dimensionless
    scalar bubbleDiameter = 0;    // db, m
    // 5.579 (EETRANS): optional advection/diffusion of k and epsilon.
    // Advected with the gas volumetric flux (same upwind M-matrix as alpha),
    // then explicit conservative diffusion with nu_t/sigmaK, nu_t/sigmaEps.
    bool transport = false;
    scalar sigmaK = 1.0;
    scalar sigmaEps = 1.3;
    // 5.580 (EEWALLFUNC): algebraic equilibrium k-epsilon wall function on
    // the owner cells of boundary faces on ctl.wallPatches. Tangential
    // mixture velocity U_t sets u_tau through the linear sublayer law
    // u_tau=sqrt(U_t nu/y) when U_t <= uLogMin, else through the log law
    // U_t=(u_tau/kappa) ln(E y u_tau/nu); the wall cell receives
    // k=u_tau^2/sqrt(Cmu), eps=u_tau^3/(kappa y), P=eps (zero U_t -> floors).
    bool wallFunction = false;
    scalar kappa = 0.41;
    scalar E = 9.0;
    scalar yPlusLam = 11.225;
    // 5.581 (EEROUGH): sand-grain wall roughness inside the log law:
    //   U_t=(u_tau/kappa) ln(E y u_tau/nu / (1 + Cs ks u_tau/nu))
    // with roughness height ks (m, >=0) and constant Cs (>=0, default 0.5);
    // ks=0 recovers 5.580's smooth log law bit for bit.
    scalar roughnessHeight = 0.0;
    scalar roughnessConstant = 0.5;
    // 5.582 (EEWALLSHEAR): opt-in momentum wall shear using the same
    // algebraic wall law: F_wall = -rho_m u_tau^2 (A_wall/V) t_hat added to
    // the phase momentum RHS split by phase mass share.  Requires
    // wallFunction true; false keeps the 5.581 path bit for bit.
    bool wallShear = false;
};

struct Fields
{
    Fields(const polyMesh& mesh, scalar alphaG0);

    volScalarField alphaG; // gas volume fraction
    volVectorField UG;     // gas velocity
    volVectorField UL;     // liquid velocity
    volScalarField TG;     // 5.494: gas temperature (K), read only when thermal
    volScalarField TL;     // 5.494: liquid temperature (K), same
    volScalarField p;      // shared (cell-centred) pressure
    volScalarField nSmall; // 5.558: small-group bubble number density (1/m^3)
    volScalarField nLarge; // 5.558: large-group bubble number density (1/m^3)
    volScalarField k;       // 5.577: turbulent kinetic energy (m^2/s^2)
    volScalarField epsilon; // 5.577: turbulent dissipation rate (m^2/s^3)
};

struct Controls
{
    scalar dt = 0;
    int correctors = 2;        // pressure-velocity correctors per step
    scalar linearTol = 1e-10;
    int maxIter = 4000;
    int nonOrth = 2;
    /// 5.493: mesh patch ids the wall-lubrication closure measures its wall
    /// distance to (filled by the case loader from the bounds walls group;
    /// empty on runs without a wall closure, the pre-5.493 default).
    std::vector<label> wallPatches;
};

struct StepReport
{
    scalar alphaMin = 0;
    scalar alphaMax = 0;
    scalar massG = 0; // sum alphaG rhoG V
    scalar massL = 0; // sum alphaL rhoL V
    scalar dpdz = 0;  // volume-averaged grad(p).z
    Vector UGz = Vector::zero(); // probe cell (nearest the box centre)
    Vector ULz = Vector::zero();
    // 5.492: the probe's full velocity vectors (the lift arm moves the
    // transverse components; UGz/ULz stay the z components for the standing
    // report columns)
    Vector UGprobe = Vector::zero();
    Vector ULprobe = Vector::zero();
    // 5.494: thermal probe (same probe cell) and total phase-change mass
    // source rate sum(m_dot V) in kg/s (zero when heat transfer is off)
    scalar TGprobe = 0;
    scalar TLprobe = 0;
    scalar massSource = 0;
    // 5.575 (PBMEE): online PBM diagnostics (zero unless pbm{} is enabled)
    scalar pbmNucleationRate = 0; // sum J V, 1/s (applied after limiting)
    scalar pbmNucleatedMass = 0;  // sum rhoG J vS V, kg/s
    scalar pbmCoalescence = 0;    // sum rc V / dt, events/s
    scalar pbmDiffusion = 0;      // sum_faces |D A/d (n_n - n_o)|, 1/s
    scalar pbmN1Probe = 0;        // probe-cell nSmall after the PBM update
    scalar pbmN2Probe = 0;        // probe-cell nLarge after the PBM update
    // 5.577 (EEMTURB): probe-cell turbulence diagnostics after the update
    scalar kProbe = 0;
    scalar epsProbe = 0;
    scalar nutProbe = 0;
    scalar turbProdProbe = 0;
    scalar bubbleProdProbe = 0;
    scalar continuityError = 0;
    bool converged = false;
};

/// Loud validation of the declared case constants (the loader's gate).
/// 5.558: `sharp` (interface compression) and `groups` (two size groups) are
/// validated here when non-null: cAlpha finite and >= 0; 0 < dSmall <= dLarge,
/// 0 <= smallFraction <= 1, coalescence/breakup finite and >= 0.
void validateCase(const FluidProps& fluid, const DragModel& drag,
                  const LiftModel& lift, const WallLubricationModel& wallLub,
                  const HeatTransferModel& heat,
                  scalar virtualMassCoeff, scalar alphaG0, int steps, scalar dt,
                  const InterfaceCompression* sharp = nullptr,
                  const SizeGroupModel* groups = nullptr,
                  const TurbulentDispersionModel* turbDisp = nullptr,
                  const EeTurbulenceModel* turb = nullptr);

/// 5.494: Ranz & Marshall (1952) sphere Nusselt correlation
///   Nu = 2 + 0.6 Re^(1/2) Pr^(1/3),   Re >= 0, Pr > 0
/// (exactly 2 at zero Reynolds; negative Re or non-positive Pr refused).
scalar ranzMarshallNusselt(scalar reynolds, scalar prandtl);

/// Cell-centred drag coefficient K (kg/m3/s) from the declared closure and
/// the CURRENT slip. `constant` returns beta everywhere; `schillerNaumann`
/// returns (3/4) Cd(Re) rhoL alphaG |UG-UL| / dp, zero where the slip is zero.
/// 5.558: with non-null `groups` the Schiller-Naumann law is summed per size
/// group, K = sum_k (3/4) Cd(Re_k) rhoL alpha_k |UG-UL| / d_k with
/// alpha_k = n_k pi d_k^3/6 and Re_k = rhoL |UG-UL| d_k/muL (reduces to the
/// single-diameter value when d_small = d_large and sum_k alpha_k = alphaG);
/// `constant` drag is unaffected by the groups.
Field<scalar> dragCoefficient(const Fields& f, const FluidProps& fluid,
                              const DragModel& drag,
                              const SizeGroupModel* groups = nullptr);

/// 5.492: per-volume lift force on the dispersed gas phase at the CURRENT
/// fields (kg/m2/s2), zero where the model is `none`, the slip or the
/// carrier vorticity vanishes. `f` is read-only; it is passed non-const only
/// because the face-value helper wants the field's own boundary table.
Field<Vector> liftForce(Fields& f, const FluidProps& fluid, const LiftModel& lift,
                        const Schemes& schemes);

/// 5.493: per-volume wall-lubrication force on the dispersed gas phase at the
/// CURRENT fields (kg/m2/s2), zero where the model is `none`, the cell has
/// no measurable wall distance, the wall-parallel slip vanishes or the Antal
/// coefficient clamps to zero. `wallPatches` are the wall mesh patch ids.
Field<Vector> wallLubricationForce(const Fields& f, const FluidProps& fluid,
                                   const WallLubricationModel& wallLub,
                                   const std::vector<label>& wallPatches);

/// 5.574: per-volume turbulent dispersion force on the dispersed gas phase
/// at the CURRENT fields (kg/(m2 s2)), -C_TD rhoL nu_t/sigma_t grad(alphaG),
/// zero for model none or coefficient zero.
Field<Vector> turbulentDispersionForce(Fields& f, const FluidProps& fluid,
                                        const TurbulentDispersionModel& turbDisp,
                                        const Schemes& schemes,
                                        const EeTurbulenceModel* turb = nullptr);

/// One Euler step: advect alphaG with the gas flux, build each phase's
/// pressure-free momentum response, then `ctl.correctors` times the coupled
/// drag 2x2 + mixture-continuity Poisson for p, ending with the drag pair
/// evaluated at the final grad(p). `gradPImposed` is a DECLARED constant
/// pressure gradient added to the pressure response (the only way an open
/// column can hold its own mixture weight: `dpdz = -rho_mix g` supports the
/// phases so the buoyancy slip is the exact fixed point; the Poisson's p is
/// the deviation on top of it).
/// 5.492: optional `lift` (explicit source added to the gas/liquid momentum
/// responses equal-and-opposite) and `virtualMassCoeff` Cvm >= 0 (added mass
/// folded into the closed-form pair). 5.493: optional `wallLub` explicit
/// equal-and-opposite source on the same momentum responses, measured from
/// `ctl.wallPatches`. 5.494: optional `heat` interphase heat transfer /
/// thermal phase change (Ranz-Marshall, see HeatTransferModel): runs after
/// the phase-fraction transport, updates TG/TL (and alphaG via the mass
/// source when phaseChange is thermal) before the momentum responses, and
/// feeds the mixture volume source m_dot(1/rhoG - 1/rhoL) into the Poisson
/// RHS. Default none takes the pre-5.494 code paths verbatim.
/// 5.443 (batch-3d-gaps increment 1): the phase-fraction transport is the
/// only time-discretised equation here (the phase momenta carry their own
/// alpha-weighted backward-Euler mass by construction), so the optional
/// three-level history upgrades exactly alphaG to BDF2 through the same
/// ddtScheme gate as VOF: `schemes { ddt backward; }` with the caller
/// carrying `alphaOldOld`/`dtPrev` makes the quadratic step, a null history
/// (or `Euler`) is bit-identical to the pre-BDF2 transport.
/// 5.558: optional `sharp` (interface compression, see InterfaceCompression)
/// adds the limited explicit face flux phi_c after the upwind alpha transport,
/// and optional `groups` (see SizeGroupModel) transports the two group number
/// densities with the gas flux and applies the volume-conserving inter-group
/// transfer before the momentum responses (the drag coefficient then sums the
/// two Schiller-Naumann groups). Both null takes the standing path verbatim.
StepReport advanceStep(polyMesh& mesh, Fields& f, const FluidProps& fluid,
                      const DragModel& drag, const LiftModel& lift,
                      const WallLubricationModel& wallLub,
                      const HeatTransferModel& heat,
                      scalar virtualMassCoeff, const Vector& gravity,
                      const Vector& gradPImposed,
                      const Schemes& schemes, const Controls& ctl,
                      const Field<scalar>* alphaOldOld = nullptr,
                      scalar dtPrev = 0.0,
                      const InterfaceCompression* sharp = nullptr,
                      const SizeGroupModel* groups = nullptr,
                      const TurbulentDispersionModel* turbDisp = nullptr,
                      const EeTurbulenceModel* turb = nullptr);

/// sum(alpha * rho * V) over the cell field.
scalar phaseMass(const polyMesh& mesh, const Field<scalar>& alpha, scalar rho);

} // namespace cf::eulerEuler
