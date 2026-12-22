#pragma once

#include <string>

#include "cf/fvm/Fields.h"

namespace cf::vof
{

/// 5.499 (VOFPHASE): vapour/liquid phase change on a VOF interface.
///
/// The phase fraction is the liquid (alpha = 1) fraction; a positive transfer
/// rate removes liquid and a negative one adds it. Three opt-in closures:
///
///   evaporation  interfacial heat transfer into the interface at Tsat:
///                mDot = max( h * |grad(alpha)| * (T - Tsat) / L, 0 )
///   condensation the same interface rate, keeping only the condensing side:
///                mDot = min( h * |grad(alpha)| * (T - Tsat) / L, 0 )
///   boiling      a prescribed wall heat flux q'' on `patch` heats the liquid
///                in the wall-adjacent cells:
///                mDot = alpha * q'' * A_wall / (V_cell * L)   (>= 0)
///
/// |grad(alpha)| is the interfacial area per unit volume (1/m), so
/// h * |grad(alpha)| is an interfacial conductance per unit volume (W/(m3 K))
/// and the rate is kg/(m3 s). `T` is the imposed temperature field (K), `L`
/// the latent heat (J/kg) and Tsat the saturation temperature (K).
///
/// The source is explicit: the rate is clamped so the update
///     alpha' = alpha - dt * rate / rhoLiquid
/// stays in [0, 1] (positive rates may not remove more liquid than the cell
/// holds; negative rates may not create more liquid than fits), and the clamped
/// rate is what both the update and the report use, so the reported transferred
/// mass is exactly the phase mass the field lost. The volume expansion
///     dV = dt * rate * V * (1/rhoVapour - 1/rhoLiquid)
/// is reported for bookkeeping but is NOT fed to the continuity equation:
/// this increment declares a one-way thermal source, not a compressible
/// interface expansion.
enum class PhaseChangeKind
{
    Evaporation,
    Condensation,
    Boiling,
};

/// 5.576 (VOFNUC): Hsu active-cavity criterion and Fritz/Zuber nucleate-boiling
/// latent heat flux on a saturated wall. A cavity of radius `cavityRadius` is
/// active when it lies in the Hsu band [rcMin, rcMax] at wall superheat
/// `wallSuperheat` with thermal boundary layer `thermalBoundaryLayer` and
/// contact angle `contactAngle` (degrees). When active, every declared site
/// (siteDensity per m2) leaves as a Fritz bubble of diameter Dd at the Zuber
/// frequency f, giving q'' = siteDensity * (pi/6) Dd^3 * rhoVapour * latentHeat * f.
struct NucleateBoilingModel
{
    bool enabled = false;
    scalar wallSuperheat = 0;        // K, > 0
    scalar contactAngle = 0;         // degrees, 0 < theta < 180
    scalar cavityRadius = 0;         // m, > 0
    scalar siteDensity = 0;          // 1/m2, > 0
    scalar thermalBoundaryLayer = 0; // m, > 0
    scalar surfaceTension = 0;       // N/m, > 0
    scalar gravity = 9.81;           // m/s2, > 0
};

struct NucleateBoilingResult
{
    bool active = false;
    scalar discriminant = 0;
    scalar rcMin = 0;
    scalar rcMax = 0;
    scalar departureDiameter = 0;
    scalar departureFrequency = 0;
    scalar heatFlux = 0; // W/m2 (0 when no active cavity)
};

struct PhaseChangeModel
{
    PhaseChangeKind kind = PhaseChangeKind::Evaporation;
    scalar latentHeat = 0;     // J/kg, > 0
    scalar Tsat = 0;           // K, > 0 (evaporation / condensation / nucleation)
    scalar heatTransfer = 0;   // W/(m2 K), > 0 (evaporation / condensation)
    scalar heatFlux = 0;       // W/m2, > 0 (boiling without nucleation)
    scalar rhoLiquid = 1;      // kg/m3, > 0
    scalar rhoVapour = 1;      // kg/m3, > 0
    label patch = -1;          // wall patch index (boiling)
    NucleateBoilingModel nucleation; // 5.576: optional active-cavity heat flux
};

/// 5.576: evaluate the Hsu band, Fritz departure diameter, Zuber frequency and
/// the resulting wall heat flux for a nucleate-boiling closure.
NucleateBoilingResult nucleateBoiling(const PhaseChangeModel& model);

/// The clamped per-cell rate for the current alpha and temperature.
/// `gradAlphaOut`, when given, receives grad(alpha) as the kernel read it
/// (zeros for boiling, which does not read alpha's gradient).
Field<scalar> phaseChangeRate(const polyMesh& mesh, const volScalarField& alpha,
                              const Field<scalar>& temperature,
                              const PhaseChangeModel& model,
                              const std::string& gradScheme,
                              Field<Vector>* gradAlphaOut = nullptr);

struct PhaseChangeStep
{
    int activeCells = 0;       ///< cells whose clamped rate is non-zero
    int limitedCells = 0;      ///< cells whose raw rate was clamped to [0,1]
    scalar totalRate = 0;      ///< sum(rate V), kg/s (> 0 evaporating)
    Field<scalar> rate;        ///< clamped rate, kg/(m3 s)
};

/// Apply one explicit phase-change step to alpha and return the applied field.
/// `temperature` must hold one value per cell.
PhaseChangeStep applyPhaseChange(const polyMesh& mesh, volScalarField& alpha,
                                 const PhaseChangeModel& model, scalar dt,
                                 const Field<scalar>& temperature,
                                 const std::string& gradScheme,
                                 Field<Vector>* gradAlphaOut = nullptr);

} // namespace cf::vof
