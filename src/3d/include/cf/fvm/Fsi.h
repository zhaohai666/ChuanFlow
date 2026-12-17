#pragma once

#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.501 (S3): partitioned two-way fluid-structure coupling between a steady
/// incompressible channel flow and an elastic wall strip modelled as a
/// clamped-clamped Euler-Bernoulli beam.
///
/// Structure: on the wall strip [x0, x0 + L] the transverse deflection w(x)
/// obeys EI w'''' = q(x), with w(0) = w(L) = 0 and w'(0) = w'(L) = 0. The
/// discretisation is the standard second-order five-point stencil on n+1 nodes
/// (spacing h = L/n):
///   (EI/h^4) (w_{i-2} - 4 w_{i-1} + 6 w_i - 4 w_{i+1} + w_{i+2}) = q_i,
/// with the clamped conditions applied through the ghost nodes w_{-1} = w_1
/// and w_{n+1} = w_{n-1}. The load q_i is the pressure load on the wall faces
/// lumped to the beam nodes with the hat functions N_i:
///   F_i = sum_faces (p_f - pRef) |Sf_f| N_i(x_f),   q_i = F_i / h.
/// Each wall face transfers its pressure force to the two nodes within one h
/// of its centre; the hat integral is computed exactly by face states.
///
/// Fluid: the mesh is morphed with the wall: vertices map by
///   y' = y + w(x) (y - yBottom) / (yTop - yBottom),
/// where w(x) is the piecewise-linear interpolant of the nodal deflections
/// (bottom fixed, top wall moves by w(x), straight lines in y). The deformed
/// mesh is handed to the caller's flow solver, whose wall pressure produces
/// the next beam load. Under-relaxed fixed-point iteration repeats until the
/// beam deflection stops changing.
///
/// Boundary of the model (stated, not hidden): pressure load only (no wall
/// shear contribution to the normal deflection), linear small-deflection beam,
/// no structural inertia/damping (quasi-static strong coupling), geometry
/// deformation confined to the declared y-direction morph.
struct FsiControls
{
    std::string wall = "top";
    int intervals = 12;      // beam elements; nodes = intervals + 1
    scalar rigidity = 1e-2;  // EI, N m^2 (> 0)
    scalar pRef = 0;         // reference pressure subtracted from wall p, Pa
    scalar relax = 0.5;      // under-relaxation of w (0 < relax <= 1)
    scalar tol = 1e-8;       // coupling stop: max |w_new - w_old|, m
    int maxIterations = 10;  // coupling iterations per run
};

std::vector<scalar> solveClampedBeam(int intervals, scalar length, scalar rigidity,
                                     const std::vector<scalar>& q);

std::vector<scalar> beamNodalLoad(const polyMesh& mesh, const Field<scalar>& pCells,
                                  label patch, int intervals, scalar x0, scalar length,
                                  scalar pRef);

Field<Vector> wallMorphedPoints(const Field<Vector>& basePoints,
                                const std::vector<scalar>& w, scalar x0, scalar length,
                                scalar yBottom, scalar yTop);

} // namespace cf
