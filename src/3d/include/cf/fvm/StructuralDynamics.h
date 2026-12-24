#pragma once

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Field.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.659 (P1-16): general 3D linear structural dynamics on an arbitrary
/// polyhedral mesh. Each polyhedron is tetrahedralised by joining its cell
/// centre to face-centre fans, then linear P1 tetrahedra are assembled into a
/// global stiffness matrix and lumped mass. The transient is integrated with
/// implicit Newmark-beta (gamma=1/2, beta=1/4) and Rayleigh damping using a
/// matrix-free preconditioned CG on the free DOFs. Fixed patches impose zero
/// displacement. The operator is independent of the fluid side, so it can be
/// driven on its own or from a partitioned FSI driver.
struct StructuralControls
{
    scalar young = 1e6;          // E, Pa
    scalar poisson = 0.3;        // nu, (-1, 0.5)
    scalar density = 1000;       // kg/m^3
    scalar alphaM = 0;           // mass-proportional Rayleigh damping, 1/s
    scalar betaK = 0;            // stiffness-proportional Rayleigh damping, s
    Vector bodyForce = {0, 0, 0}; // N/m^3
    std::vector<std::string> fixedPatches{"xmin"};
    scalar dt = 1e-3;
    int steps = 10;
    scalar tol = 1e-10;
    int maxCgIterations = 500;
    bool traction = false;
    Vector tractionValue = {0, 0, 0}; // N/m^2
    std::vector<std::string> tractionPatches;
};

struct StructuralReport
{
    label nodes = 0;
    label tets = 0;
    label freeDofs = 0;
    label fixedDofs = 0;
    scalar totalMass = 0;
    scalar stiffnessTrace = 0;
    scalar maxDisplacement = 0;
    scalar maxVelocity = 0;
    scalar finalKineticEnergy = 0;
    scalar finalStrainEnergy = 0;
    scalar linearResidual = 0;
    label cgIterations = 0;
    bool converged = true;
};

class StructuralDynamics
{
public:
    /// Build the tetrahedral model over a polyhedral mesh and integrate the
    /// Newmark transient. Optional `disp` returns the final nodal displacement
    /// (3 components per point, point order) and cell-average displacement.
    static StructuralReport solve(const polyMesh& mesh,
                                  const StructuralControls& controls,
                                  Field<Vector>* pointDisplacement = nullptr,
                                  Field<Vector>* cellDisplacement = nullptr);

    /// Parse a `structure{}` dictionary; throws on unknown keys or invalid
    /// material / time-step values.
    static StructuralControls parse(const Dictionary& dict);
};

} // namespace cf
