#pragma once
#include <vector>
namespace cf
{
/// 5.657 (P1-14): 1:2 non-conforming interface solved with two fvMatrix
/// diffusion systems and a conservative area-weighted coarse/fine coupling.
struct NonConformingOptions
{
    int coarseCount = 4;
    int fineCount = 8;
    double diffusivity = 1.0;
    double leftValue = 1.0;
    double rightValue = 0.0;
    double tol = 1e-10;
    int maxIter = 200;
    /// 5.659 (P1-14): assemble the interface Dirichlet-to-Neumann Schur
    /// complement over every coarse interface face and solve it monolithically
    /// instead of the alternating trace update. The fine face trace is the
    /// containing coarse face value (mortar projection by face centre).
    bool schur = false;
};
struct NonConformingResult
{
    int iterations = 0;
    bool converged = false;
    double fluxLeft = 0.0;
    double fluxRight = 0.0;
    double fluxResidual = 0.0;
    double interfaceJump = 0.0;
    std::vector<double> coarse;
    std::vector<double> fine;
};
NonConformingResult solveNonConformingDiffusion(const NonConformingOptions& opt);
} // namespace cf
