#pragma once

#include "cf/fvm/Fields.h"

namespace cf::vof
{

/// 5.499 (VOFFILM): laminar wall film on a declared wall patch.
///
/// The film is a thickness delta (m) on the boundary faces of one patch,
/// initialised in a band along `direction` and advanced by an explicit,
/// conservative, first-order upwind finite-volume sweep over the shared edges
/// of those faces. The film volume carried by a face is delta * A_face.
///
/// The mean velocity along the wall direction s (unit) is the Nusselt laminar
/// film plus a shear-driven Couette term:
///
///     g_t = gravity * (gravityDir . s)
///     u   = rho * g_t * delta^2 / (3 mu) + shear * delta / (2 mu)
///
/// which is positive along s for a positive tangential gravity component or a
/// positive wall shear. A negative velocity on a wet face is refused rather
/// than silently reversed: flip `direction` to point downstream.
///
/// The step sub-cycles internally so the convective Courant number stays at
/// or below 0.5; the flux across each edge is
///     q = u_donor * delta_donor * edgeLength * (s . t_fg)   (m3/s)
/// with the donor chosen by the sign of the direction along the edge, so
/// sum(delta A) is conserved to round-off. No mass exchange with the VOF
/// phase fraction or the wall is modelled here (see README section 5.499).
/// 5.572 (FILMEVAP): opt-in wall-heat-flux evaporation of the film.
/// A prescribed positive wall heat flux q'' is spent entirely on latent heat,
/// so the evaporative mass flux is m'' = q'' / L (kg/(m2 s)) and every wet
/// face loses thickness min(delta, dt q''/(rho L)) per step. A face that
/// reaches zero is dry and stops evaporating; the removed volume/mass is
/// reported by FilmStepResult and is a one-way sink (no gas phase is solved in
/// standalone film mode).
struct FilmEvaporation
{
    bool enabled = false;
    scalar heatFlux = 0;   // W/m2, > 0
    scalar latentHeat = 0; // J/kg, > 0
};

struct FilmControls
{
    label patch = -1;                    // wall patch index
    scalar rho = 1000;                   // kg/m3
    scalar mu = 1e-3;                    // Pa s
    scalar gravity = 9.81;               // m/s2
    Vector gravityDir{0.0, -1.0, 0.0};   // unit vector of gravity
    Vector direction{1.0, 0.0, 0.0};     // unit tangent flow direction
    scalar shear = 0;                    // Pa wall shear along direction
    FilmEvaporation evaporation;         // 5.572: optional phase-change sink
};

/// Mean film velocity (m/s) for thickness delta (m).
scalar filmVelocity(scalar delta, const FilmControls& c);

struct FilmStepResult
{
    int substeps = 0;
    int activeFaces = 0;
    scalar volume = 0;       // sum(delta A), m3
    scalar minDelta = 0;     // over patch faces
    scalar maxDelta = 0;
    scalar meanDelta = 0;    // volume / patch area
    scalar maxSpeed = 0;     // max velocity over wet faces, m/s
    scalar maxCourant = 0;   // max substep Courant actually taken
    scalar evaporatedVolume = 0; // 5.572: m3 removed this step
    scalar evaporatedMass = 0;   // 5.572: rho * evaporatedVolume, kg
    int dryFaces = 0;            // 5.572: faces that hit zero this step
};

/// Advance `delta` (one value per mesh face; non-patch entries are ignored and
/// stay as they are) by dt. Sub-cycles internally.
FilmStepResult stepFilm(const polyMesh& mesh, Field<scalar>& delta,
                        const FilmControls& c, scalar dt);

} // namespace cf::vof
