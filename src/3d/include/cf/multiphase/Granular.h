#pragma once

#include <string>
#include <vector>

#include "cf/fvm/FvMatrix.h"

namespace cf::granular
{

/// 5.665 (P1): the N-phase granular Euler-Euler kernel. Where the two-fluid
/// EulerEuler.h kernel carries exactly one gas and one liquid (alphaL = 1 -
/// alphaG), this model carries ONE carrier fluid (index 0) and N dispersed
/// SOLID phases (indices 1..N), each with its own velocity U_k, its own
/// transported volume fraction alpha_k, and a kinetic-theory-of-granular-flow
/// (KTGF) stress closure. The fluid fraction is the identity
///   alpha_f = 1 - sum_s alpha_s,
/// so the phases fill the cell together. This is the "three-phase + fluidized
/// bed / sand carrying" capability: a gas/liquid carrier plus one or more solid
/// species (e.g. sand + proppant), each priced at its own diameter and
/// restitution.
///
/// Interphase drag is fluid-solid only (solid-solid drag is a declared
/// boundary, zero here). Two published closures are owned:
///
///   gidaspow (Gidaspow 1994, the Ergun/Wen-Yu blend):
///     Re = rho_f alpha_f |slip| d / mu_f
///     alpha_f >= 0.8 (dilute, Wen-Yu):
///        K = (3/4) Cd(Re) rho_f alpha_s |slip| / d * alpha_f^{-2.65}
///     alpha_f <  0.8 (dense, Ergun):
///        K = 150 alpha_s^2 mu_f / (alpha_f d^2) + 1.75 alpha_s rho_f |slip| / d
///     Cd is the published sphere law (Schiller-Naumann, the same
///     cf::sphereDragCoefficient the DPM/EE kernels use).
///
///   syamlal (Syamlal-O'Brien 1989):
///     Re = rho_f |slip| d / mu_f
///     A = alpha_f^4.14,  B = alpha_f <= 0.85 ? 0.8 alpha_f^1.28 : alpha_f^2.65
///     Vr = 0.5 (A - 0.06 Re + sqrt((0.06 Re)^2 + 0.12 Re (2B - A) + A^2))
///     Cd = (0.63 + 4.8 / sqrt(Re/Vr))^2
///     K = (3/4) alpha_s rho_f |slip| Cd / (d Vr^2)
///
/// KTGF constitutive closure per solid (the analytic anchors the unit test
/// grades to round-off):
///   radial distribution (Carnahan-Starling / Lun):
///     g0 = (2 - alpha_s) / (2 (1 - alpha_s)^3)
///   solids pressure (Lun et al. 1984):
///     p_s = alpha_s rho_s Theta (1 + 2 (1+e) alpha_s g0)
///   solids shear viscosity (Syamlal-O'Brien, kinetic + collisional):
///     mu_kin = (10 rho_s d sqrt(pi Theta)) / (96 (1+e) g0)
///              * [1 + (4/5)(1+e) alpha_s g0]^2
///     mu_col = (4/5) alpha_s^2 rho_s d g0 (1+e) sqrt(Theta/pi)
///     mu_s   = mu_kin + mu_col
///   collisional granular-energy dissipation (Lun et al.):
///     gamma = 12 (1-e^2) g0 / (d sqrt(pi)) rho_s alpha_s^2 Theta^{3/2}
///   algebraic-equilibrium granular temperature: production mu_s S2 balances
///   dissipation gamma. Both mu_s and gamma scale as sqrt(Theta) and
///   Theta^{3/2} respectively, so the balance is the closed form
///     Theta = (mu_s / sqrt(Theta)) * S2 / (gamma / Theta^{3/2}),
///   with S2 = 2 S_ij S_ij the solids strain-rate magnitude squared. S2 <= 0
///   gives the declared floor ThetaMin (a quiescent granular gas carries no
///   shear production).
///
/// The pressure-velocity coupling mirrors the two-fluid kernel: a pressure-free
/// momentum response per phase, an N-phase implicit fluid-solid drag solve
/// (arrowhead system, equal-and-opposite impulses conserve mixture momentum),
/// then a Poisson for the full p on the mixture continuity
/// div(sum_k alpha_k U_k) = 0, then the alpha-weighted pressure response back
/// into every phase velocity. The solids stress enters the solid momentum as
/// an explicit -grad(p_s) source plus the KTGF shear viscosity in the diffusion
/// operator. Declared boundaries: no solid-solid drag, no bulk viscosity /
/// deviatoric trace correction, no granular-temperature transport equation
/// (algebraic equilibrium only), constant phase properties, isothermal.

struct FluidProps
{
    scalar rho = 0; // kg/m3 carrier density
    scalar mu = 0;  // Pa.s carrier molecular viscosity
};

struct SolidPhase
{
    std::string name;       // species label (report / output)
    scalar rho = 0;         // kg/m3 particle density
    scalar diameter = 0;    // m particle diameter
    scalar restitution = 0; // e in [0,1] normal restitution coefficient
    scalar alpha0 = 0;      // initial uniform volume fraction
};

struct DragModel
{
    std::string model = "gidaspow"; // gidaspow | syamlal
};

struct KtgfModel
{
    bool enabled = true;     // KTGF solids stress (pressure + viscosity)
    scalar thetaMin = 1e-8;  // m2/s2 granular-temperature floor (quiescent)
    scalar alphaMax = 0.63;  // packing limit the solids fraction is clamped to
};

struct Controls
{
    scalar dt = 0;
    int correctors = 2;
    scalar linearTol = 1e-10;
    int maxIter = 4000;
    int nonOrth = 2;
};

/// The phase fields: index 0 is the carrier fluid, 1..N the solids. alpha[0]
/// is the derived fluid fraction (1 - sum solids); alpha[1..N] are transported.
struct Fields
{
    Fields(const polyMesh& mesh, const FluidProps& fluid,
           const std::vector<SolidPhase>& solids, const KtgfModel& ktgf);

    std::vector<volVectorField> U;     // per-phase velocity
    std::vector<volScalarField> alpha; // per-phase volume fraction
    std::vector<volScalarField> theta; // per-solid granular temperature
    volScalarField p;                  // shared pressure
};

struct StepReport
{
    scalar alphaSumMax = 0;  // max cell sum_k alpha_k (should be 1)
    scalar alphaSumMin = 0;
    scalar alphaSolidMax = 0;
    scalar massFluid = 0;
    std::vector<scalar> massSolid;   // per-solid sum alpha_s rho_s V
    std::vector<scalar> thetaProbe;  // per-solid probe granular temperature
    std::vector<scalar> psProbe;     // per-solid probe solids pressure
    std::vector<scalar> musProbe;    // per-solid probe solids viscosity
    std::vector<scalar> dragProbe;   // per-solid probe drag K
    Vector uFluidProbe = Vector::zero();
    std::vector<Vector> uSolidProbe;
    scalar dpdz = 0;
    scalar continuityError = 0;
    bool converged = false;
};

// ---- analytic closures (independently graded by granularClosureTests) ------

/// Schiller-Naumann single-sphere drag coefficient (Re > 0).
scalar sphereCd(scalar reynolds);

/// Gidaspow (1994) fluid-solid drag coefficient K (kg/m3/s). slip = |Uf-Us|.
scalar gidaspowDrag(scalar alphaF, scalar alphaS, scalar rhoF, scalar muF,
                    scalar diameter, scalar slip);

/// Syamlal-O'Brien (1989) fluid-solid drag coefficient K (kg/m3/s).
scalar syamlalDrag(scalar alphaF, scalar alphaS, scalar rhoF, scalar muF,
                   scalar diameter, scalar slip);

/// Carnahan-Starling / Lun radial distribution at contact g0(alpha_s).
scalar radialDistribution(scalar alphaS);

/// Lun et al. (1984) solids pressure p_s (Pa).
scalar solidsPressure(scalar alphaS, scalar rhoS, scalar theta,
                      scalar restitution, scalar g0);

/// Syamlal-O'Brien solids shear viscosity mu_s (Pa.s), kinetic + collisional.
scalar solidsViscosity(scalar alphaS, scalar rhoS, scalar diameter,
                       scalar theta, scalar restitution, scalar g0);

/// Lun et al. collisional granular-energy dissipation gamma (kg/(m s3)).
scalar granularDissipation(scalar alphaS, scalar rhoS, scalar diameter,
                           scalar theta, scalar restitution, scalar g0);

/// Algebraic-equilibrium granular temperature Theta (m2/s2) from the solids
/// strain-rate magnitude squared S2 = 2 S_ij S_ij; floor thetaMin when S2<=0.
scalar granularTemperature(scalar alphaS, scalar rhoS, scalar diameter,
                           scalar restitution, scalar g0, scalar S2,
                           scalar thetaMin);

/// Loud validation of the declared case.
void validateCase(const FluidProps& fluid, const std::vector<SolidPhase>& solids,
                  const DragModel& drag, const KtgfModel& ktgf,
                  int steps, scalar dt);

/// One Euler step of the N-phase granular kernel.
StepReport advanceStep(polyMesh& mesh, Fields& f, const FluidProps& fluid,
                       const std::vector<SolidPhase>& solids,
                       const DragModel& drag, const KtgfModel& ktgf,
                       const Vector& gravity, const Vector& gradPImposed,
                       const Schemes& schemes, const Controls& ctl);

/// sum(alpha rho V) over the cell field.
scalar phaseMass(const polyMesh& mesh, const Field<scalar>& alpha, scalar rho);

} // namespace cf::granular