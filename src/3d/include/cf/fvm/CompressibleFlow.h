#pragma once

#include <functional>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Vector.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf::compressible
{

// Conserved state [rho, rho*U, rho*E]. Mirrors the closed-box Euler app's
// State/Flux exactly, so the library HLLC is bit-identical to the original.
struct State
{
    scalar rho = 0;
    Vector mom = Vector::zero();
    scalar rhoE = 0;
};

struct Flux
{
    scalar mass = 0;
    Vector mom = Vector::zero();
    scalar energy = 0;
};

/// 5.447 (increment 5): the EOS surface the solver consumes. Every closure the
/// compressible path reads goes through it: the pressure from the conserved
/// state, the sound speed for the Riemann solver and the CFL, and -- for the
/// real-gas arm -- the temperature and the specific internal energy the initial
/// state is seeded with. IdealGasEos is the closed form every standing gate was
/// built on; PengRobinsonEos prices the same conserved state with the
/// Peng-Robinson cubic, its kappa branch taken from src/pvt (single source).
struct EosModel
{
    virtual ~EosModel() = default;
    virtual scalar pressure(scalar rho, scalar rhoE, const Vector& mom) const = 0;
    virtual scalar soundSpeed(scalar rho, scalar p) const = 0;
    virtual scalar temperature(scalar p, scalar rho) const = 0;
    /// Specific INTERNAL energy (J/kg) of the (rho, p) state -- the seed the
    /// conserved energy is built from when the case declares (rho, p, u).
    virtual scalar internalEnergy(scalar rho, scalar p) const = 0;
};

/// Ideal-gas EOS: p = (gamma-1) * rho * e, a = sqrt(gamma*p/rho).
/// `temperature` needs a specific gas constant R (J/kg/K) declared by the
/// case; it is opt-in and never used by the inviscid path.
struct IdealGasEos : EosModel
{
    scalar gamma = 0;
    scalar R = 0; // 0 => temperature not available; only p/e/a are used

    IdealGasEos() = default;
    IdealGasEos(scalar g, scalar r) : gamma(g), R(r) {}

    static IdealGasEos fromCase(const Dictionary& caseDict);

    scalar pressure(scalar rho, scalar rhoE, const Vector& mom) const override;
    scalar soundSpeed(scalar rho, scalar p) const override;
    scalar temperature(scalar p, scalar rho) const override;
    scalar internalEnergy(scalar rho, scalar p) const override
    {
        return p / ((gamma - 1.0) * rho);
    }
};

/// 5.447 (increment 5): pure-component Peng-Robinson (1976) closure. Every
/// datum is declared by the case -- critical point, acentric factor, molar
/// mass and the linear ideal-gas molar heat capacity cp_ig = cpA + cpB*T
/// (J/mol/K) -- the library ships no tabulated component table here (the
/// pvt Components.h table serves the flashers; this EOS takes the numbers).
/// The alpha branch is the PR76/PR78 kappa, taken from pvt::prKappa so the
/// 3D kernel can never price a different alpha than the PVT side does.
///
/// The closures, per mole with v = M/rho, a(T) = a_c alpha(T),
/// den = v^2 + 2 b v - b^2:
///   p        = R T/(v-b) - a/den
///   u_dep    = (T a' - a)/(2 sqrt2 b) ln[(v+(1+sqrt2)b)/(v+(1-sqrt2)b)]
///   cv       = cp_ig - R + T a''/(2 sqrt2 b) ln[...]
///   cp - cv  = -T (dp/dT|v)^2 / (dp/dv|T)
///   c^2      = (cp/cv) (dp/drho)|T
/// The (rho, e) -> T inversion is Newton on e(T) with de/dT = cv; the
/// (rho, p) -> T inversion is Newton on p(T). Both refuse a non-converged or
/// non-physical root loudly (v <= b, cv <= 0, c^2 <= 0).
struct PengRobinsonEos : EosModel
{
    scalar Tc = 0;        // K
    scalar Pc = 0;        // Pa
    scalar omega = 0;     // -
    scalar molarMass = 0; // kg/mol
    scalar cpA = 0;       // J/(mol K)
    scalar cpB = 0;       // J/(mol K^2)

    void validate() const;
    static PengRobinsonEos fromCase(const Dictionary& eosDict);

    scalar pressure(scalar rho, scalar rhoE, const Vector& mom) const override;
    scalar soundSpeed(scalar rho, scalar p) const override;
    scalar temperature(scalar p, scalar rho) const override;
    scalar internalEnergy(scalar rho, scalar p) const override;
};

Flux physicalFlux(const State& u, scalar p, scalar un, const Vector& nHat);
scalar twoRarefactionPressure(scalar pL, scalar unL, scalar cL,
                              scalar pR, scalar unR, scalar cR, scalar gamma);
Flux hllc(const State& uL, scalar pL, const Vector& vL, scalar cL,
          const State& uR, scalar pR, const Vector& vR, scalar cR,
          const Vector& nHat, scalar gamma);

/// 5.447 (increment 5): the gamma-free HLLC. Same star-state skeleton as
/// hllc, but the isentropic exponent is CONSUMED from the acoustic data of
/// each side -- Gamma_K = rho_K c_K^2 / p_K, k_K = (Gamma_K-1)/(2 Gamma_K) --
/// instead of being declared. For an ideal gas Gamma_K == gamma and this
/// agrees with hllc to round-off (the standing twin, anchored); for a real
/// gas it prices each side's own rarefaction index and shock compression,
/// which is what the PR star region needs. Non-positive p, c or rho is a
/// broken state: refused loudly, not clamped.
Flux hllcAcoustic(const State& uL, scalar pL, const Vector& vL, scalar cL,
                  const State& uR, scalar pR, const Vector& vR, scalar cR,
                  const Vector& nHat);

/// Opt-in transport coefficients. Missing blocks leave viscosity/conductivity
/// at zero, which makes every function below a no-op.
struct TransportConfig
{
    scalar mu = 0;    // dynamic viscosity [Pa s], 0 => no viscous stress
    scalar kappa = 0; // thermal conductivity [W/m/K], 0 => no heat flux

    static TransportConfig fromCase(const Dictionary& caseDict);

    bool viscous() const { return mu > 0.0; }
    bool conducting() const { return kappa > 0.0; }
};

/// Newtonian viscous stress with Stokes' hypothesis:
///   tau_ij = mu (dU_i/dx_j + dU_j/dx_i) - (2/3) mu div(U) delta_ij
/// The face flux returned is tau . Sf (already oriented with the face normal).
/// gradU[comp][cell][dir] uses the same per-component Gauss gradients that
/// GeneralizedNewtonianViscosity::computeStrainRate already validates.
Vector viscousStressFaceFlux(const polyMesh& mesh,
                             const Field<Vector>* gradU,
                             scalar mu, label face);

/// Per-cell divergence of the viscous stress, sum_f tau.Sf / V, accumulated
/// with the same owner/neighbour scatter as the Euler faces.
Field<Vector> viscousStressDivergence(const polyMesh& mesh,
                                      const Field<Vector>* gradU,
                                      scalar mu);

/// Fourier heat flux through an internal face, q . Sf = -kappa (gradT . Sf).
/// gradT is the cell-centred Gauss gradient; the face value is the bounded
/// owner-weight interpolation used everywhere else in the FVM layer.
scalar heatFluxFace(const polyMesh& mesh, const Field<Vector>& gradT,
                    scalar kappa, label face);

/// Per-cell divergence of the heat flux (sum_f q.Sf / V).
Field<scalar> heatFluxDivergence(const polyMesh& mesh,
                                 const Field<Vector>& gradT,
                                 scalar kappa);

/// Per-component gradient of a cell field using the FVM Gauss scheme.
Field<Vector> cellGradient(const polyMesh& mesh, const Field<scalar>& data,
                           const std::string& gradScheme);

/// Per-component velocity gradient gradU[comp][cell][dir].
void velocityGradients(const polyMesh& mesh, const Field<Vector>& U,
                       const std::string& gradScheme, Field<Vector> gradU[3]);

/// Validate transport coefficients before use (mu/kappa must be finite and
/// non-negative; zero is allowed and means disabled). Throws cfFatal.
void validateTransport(const TransportConfig& cfg);

} // namespace cf::compressible
