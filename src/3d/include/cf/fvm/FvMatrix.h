#pragma once

#include <functional>
#include <map>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Matrix.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// Read interface to the unknown field of an equation, so schemes can
/// treat scalar and vector matrices with one code path.
struct FieldView
{
    int nComp = 1;
    std::function<scalar(label cell, int comp)> cell;
    /// boundary linearisation at face (must be a boundary face):
    /// faceValue = coeff * cellValue(owner, comp) + konst
    std::function<void(label face, int comp, scalar& coeff, scalar& konst)> lin;
};

FieldView viewOf(volScalarField& f);
FieldView viewOf(volVectorField& f);

/// Schemes configuration, mirrors the role of OpenFOAM's fvSchemes file.
struct Schemes
{
    std::string ddt = "steady";       // steady | Euler | backward (5.401)
    std::string div = "upwind";       // upwind | linear | blend
    std::string laplacian = "corrected"; // none | corrected
    std::string grad = "corrected";   // linear | corrected | leastSquares
    scalar blendCoeff = 0.9;          // for div=blend (fraction of central)
    scalar relaxation = 1.0;          // under-relaxation applied after solve
    /// 5.712 (K3-2): theta weight of the unified Crank-Nicolson theta method,
    /// used by fvm::ddtScheme for every scalar/vector equation. [0.5, 1.0]:
    /// 0.5 is pure Crank-Nicolson (2nd order, A-stable), 1.0 is backward Euler.
    scalar cnTheta = 0.5;

    /// 5.412 (T12): per-field time-scheme exceptions. `ddt` is the run-wide
    /// default and this table overrides it for named fields, which is the role
    /// OpenFOAM's ddtSchemes table plays with its `default` entry plus per-term
    /// entries. The reason it exists is verification: a case that claims
    /// second order can only be checked field by field if it can also be run
    /// first order for one field while the others stay quadratic (otherwise a
    /// Richardson slope of -2 in the velocity says nothing about the energy
    /// equation, and the only way to see that is to make the two independent).
    std::map<std::string, std::string> ddtPerField;

    /// The scheme a field actually gets: its exception, else the run default.
    /// Empty/unset falls back to `ddt`, so an untouched Schemes behaves exactly
    /// as it did before this table existed.
    std::string ddtFor(const std::string& field) const
    {
        const auto it = ddtPerField.find(field);
        return it != ddtPerField.end() && !it->second.empty() ? it->second : ddt;
    }
};

/// 5.418 (W4): the single source of truth for the opt-in linear-solver
/// vocabulary (fvMatrix::Controls::linearSolver). Apps call this at parse
/// time so an unknown word is refused before any assembly; fvMatrix::solve
/// calls it again for callers that build Controls by hand.
inline void checkLinearSolverWord(const std::string& w, const std::string& where)
{
    if (!w.empty() && w != "amg" && w != "diagonal" && w != "gmres"
        && w != "gmresIlu" && w != "direct" && w != "gmg"
        && w != "geometricMultigrid")
        cfFatal(where + ": unknown linearSolver '" + w + "'"
                " (expected amg|diagonal|gmres|gmresIlu|direct|gmg)");
}

/// FL2 (W4): the AMG reuse ceiling is a fraction of the current matrix scale,
/// so a non-positive value means "reuse nothing new" (which is what leaving the
/// key out already does) and a value >= 1 would accept a matrix with nothing in
/// common with the cached one except its shape. Both are refused, and so is
/// declaring the key without `linearSolver amg`: it would change nothing, and a
/// control that silently does nothing is the failure mode this project has been
/// burned by before.
inline void checkAmgReuseTol(double tol, const std::string& solver, const std::string& where)
{
    if (tol == 0) return; // absent: the 5.418 bit-exact rule
    if (solver != "amg")
        cfFatal(where + ": amgReuseTol needs linearSolver amg (got '" +
                (solver.empty() ? "default" : solver) + "')");
    if (!(tol > 0) || tol >= 1)
        cfFatal(where + ": amgReuseTol must be in (0, 1), got " + std::to_string(tol));
}

/// 5.418 (W4): defined in AmgPreconditioner.h; a solver loop may hand one
/// to the pressure solves so an unchanged CSR reuses its AMG hierarchy.
struct AmgSetupCache;

/// Multi-component implicit matrix: A x = b assembled face by face.
/// The role of OpenFOAM's fvMatrix/lduMatrix, on a COO->CSR backend.
class fvMatrix
{
public:
    fvMatrix(const polyMesh& mesh, FieldView unknown, std::string name);

    const polyMesh& mesh() const { return mesh_; }
    const FieldView& unknown() const { return unknown_; }
    const std::string& name() const { return name_; }
    const Schemes& schemes() const { return schemes_; }
    Schemes& schemes() { return schemes_; }

    void addDiag(label cell, int comp, scalar v);
    void addRhs(label cell, int comp, scalar v);
    void addOffDiag(label row, label col, int comp, scalar v);

    /// Terms that break symmetry (e.g. convection) switch to BiCGStab.
    void markNonSymmetric() { preferCG_ = false; }

    /// Explicit contributions that are recomputed from the current solution
    /// between non-orthogonal correction iterations (e.g. snGrad correction).
    /// Correctors add into the rhs only; the static rhs is restored first.
    void registerCorrector(std::function<void(fvMatrix& m, const std::vector<Field<scalar>>& solution)> fn);

    /// Add to rhs without recording in the static base (used by correctors).
    void addCorrection(label cell, int comp, scalar v);

    struct Controls
    {
        scalar tol = 1e-7;
        int maxIter = 2000;
        int nonOrth = 2;
        /// 5.418 (W4): opt-in linear-solver vocabulary for the CG branch.
        /// Empty -- every case that has ever run -- is the silent native
        /// path, bit for bit. `diagonal` is the SAME native solve with the
        /// per-pass iteration report switched on (the reference arm);
        /// `amg` replaces the diagonal preconditioner with the aggregation
        /// AMG V-cycle (AmgPreconditioner.h) and reports setups/iterations.
        /// 5.490 (NATGM): `gmres` / `gmresIlu` instead solve the same system
        /// with the native restarted GMRES (right preconditioned, inverse
        /// diagonal or ILU(0)); they accept both the symmetric and the
        /// non-symmetric equations, so the solver loops also hand them to the
        /// momentum solve, whereas `amg` stays pressure-only. Unknown words
        /// are refused at parse time by the apps and again here, so a typo
        /// can never silently pick a solver.
        std::string linearSolver;
        /// 5.418 (W4): optional cross-sweep setup cache (scalar equations
        /// only). Null -- the default -- builds the hierarchy per solve()
        /// and still reuses it across the non-orthogonal passes.
        AmgSetupCache* amgCache = nullptr;
    };

    /// 5.712 (K3-2): mark a Crank-Nicolson theta split on this equation.
    /// Terms assembled BEFORE the mark (typically the implicit-Euler unsteady
    /// diagonal and rhs) keep full weight; terms assembled AFTER it form the
    /// spatial operator L(x) and get the theta split
    ///   A_u x - b_u + theta L(x) + (1-theta) L(xOld) = 0.
    /// L(xOld) is evaluated once at assemble() from the very same assembled
    /// terms and correctors, so every fvm::ddtScheme consumer shares one CN
    /// body. theta=1 leaves the system byte-identical to Euler.
    void beginCnSplit(const std::vector<std::vector<double>>& oldField, scalar theta);
    inline void beginCnSplit(const Field<scalar>& oldField, scalar theta)
    {
        beginCnSplit(std::vector<std::vector<double>>{
            std::vector<double>(oldField.begin(), oldField.end())}, theta);
    }
    inline void beginCnSplit(const Field<Vector>& oldField, scalar theta)
    {
        std::vector<std::vector<double>> v(3, std::vector<double>(oldField.size()));
        for (std::size_t u = 0; u < oldField.size(); ++u)
            for (int c = 0; c < 3; ++c) v[static_cast<std::size_t>(c)][u] = oldField[u][c];
        beginCnSplit(v, theta);
    }

    /// Build the CSR matrices from the accumulated terms without running a
    /// linear solve. Called by solve() and by applyOperator(); extracting it
    /// keeps the solving path byte-for-byte unchanged. Applies the deferred CN
    /// transform when beginCnSplit() was called.
    void assemble();

    /// Evaluate the assembled discrete operator A*xIn - rhs on an arbitrary
    /// field (correctors evaluated at xIn). With no unsteady or source terms
    /// added, this is exactly the spatial operator of the equation -- the
    /// old-time level L(xOld) a theta-split time scheme needs.
    void applyOperator(const std::vector<Field<scalar>>& xIn,
                       std::vector<Field<scalar>>& out);

    /// Assemble and solve; writes the result into `solution` (per comp) and
    /// returns the report of the last linear solve.
    SolverReport solve(const Controls&);

    std::vector<Field<scalar>>& solution() { return x_; }
    const std::vector<Field<scalar>>& solution() const { return x_; }

    /// Matrix diagonal (needed for SIMPLE: rAU = 1/A()).
    const Field<scalar>& aDiag(int comp) const { return diag_[static_cast<std::size_t>(comp)]; }

    /// 5.680 (K7): assembled CSR system and static rhs of the last solve
    /// (for discrete adjoints / sensitivity analysis).
    const SparseMatrix& matrix(int comp = 0) const { return matrices_[static_cast<std::size_t>(comp)]; }
    const Field<scalar>& baseRhs(int comp = 0) const { return baseRhs_[static_cast<std::size_t>(comp)]; }

    /// A x_off + rhs excluding the diagonal contribution: H(U) for SIMPLE.
    void explicitOperator(const Field<scalar>& xIn, int comp, Field<scalar>& h) const;

private:
    const polyMesh& mesh_;
    FieldView unknown_;
    std::string name_;
    Schemes schemes_;
    std::vector<SparseMatrix::Builder> builders_;
    std::vector<Field<scalar>> diag_;
    std::vector<Field<scalar>> rhs_;
    std::vector<SparseMatrix> matrices_;
    std::vector<Field<scalar>> x_;
    std::vector<Field<scalar>> baseRhs_;
    bool preferCG_ = true;
    std::vector<std::function<void(fvMatrix&, const std::vector<Field<scalar>>&)>> correctors_;
    scalar correctorScale_ = 1.0;

    struct CnSplit
    {
        bool active = false;
        scalar theta = 1.0;
        std::vector<std::vector<double>> oldField; // [comp][cell]
        std::vector<Field<scalar>> baseDiag;       // diagonal at the mark
        std::vector<Field<scalar>> baseRhs;        // rhs at the mark
        std::size_t nCorrectors = 0;               // correctors registered at the mark
    };
    CnSplit cn_;
};

// ------------------------------------------------------------------
// fvc: explicit (evaluated on the current field) operators
// ------------------------------------------------------------------

namespace fvc
{

/// Linear interpolation weights at internal faces: wOwner such that
/// Tf = wOwner*TP + (1-wOwner)*TN. Boundary faces use the BC directly.
void interpolate(const polyMesh& mesh, const Field<scalar>& cellData,
                 const std::function<scalar(label face)>& faceValueOf,
                 Field<scalar>& faceData);

Field<scalar> interpolate(const volScalarField& T);

/// Gauss gradient; "linear" uses the supplied face values, while "corrected"
/// reconstructs bounded internal face values and adds two grad_f dot skew_f
/// corrections. Boundary faces use the supplied callback in both Gauss schemes;
/// "leastSquares" is an opt-in gradient reconstruction from cell values.
Field<Vector> grad(const volScalarField& T, const std::string& scheme);
Field<Vector> grad(const polyMesh& mesh, const Field<scalar>& data,
                   const std::function<scalar(label face, const Field<scalar>&)>& faceValueOf,
                   const std::string& scheme);

/// Explicit divergence of a flux field: sum over faces of phi * Tf.
Field<scalar> div(const volScalarField& T, const Field<scalar>& phi);

/// Net face flux per cell (continuity residual): sum over faces of +/- phi.
Field<scalar> divPhi(const polyMesh& mesh, const Field<scalar>& phi);

} // namespace fvc

/// Per-face bounded linear weight of the owner cell (internal faces only).
Field<scalar> makeInternalOwnerWeights(const polyMesh& mesh);

/// Face centre minus the bounded owner-neighbour interpolation point; boundary
/// entries are zero. Shared by serial and decomposed corrected gradients.
Field<Vector> makeFaceSkewVectors(const polyMesh& mesh, const Field<scalar>& ownerWeights);

/// Face-transmissibility coefficient of a cell-centred diffusion coefficient:
/// harmonic mean across internal faces (the rule fvm::laplacian uses), owner
/// cell value at boundary faces. `gammaCell` may be a single entry, meaning
/// uniform. Models that prescribe their own wall-face value (turbulence wall
/// functions) interpolate here and overwrite the boundary faces afterwards.
Field<scalar> harmonicFaceGamma(const polyMesh& mesh, const Field<scalar>& gammaCell);

/// Face-value evaluator for an equation unknown: internal faces interpolate
/// the passed cell data, boundary faces apply the BC linearisation.
std::function<scalar(label face, const Field<scalar>&)> makeFaceValueFn(
    const polyMesh& mesh, const FieldView& view, int comp);

// ------------------------------------------------------------------
// fvm: implicit terms added into an fvMatrix. `sign` is the sign with
// which the term appears in the equation (all terms live on the lhs).
// ------------------------------------------------------------------

namespace fvm
{

void ddt(fvMatrix& eqn, const Field<scalar>& oldField, scalar dt, int sign = 1);
void ddt(fvMatrix& eqn, const Field<Vector>& oldField, scalar dt, int sign = 1);

/// 5.401 (N1): second-order backward differencing (OpenFOAM's `backward`,
/// Fluent's second-order implicit) for the unsteady term. Three levels are
/// fitted to a quadratic and the slope at the new time is taken implicitly:
///   dU/dt |^n = a U^n + b U^old + c U^oldOld
/// with, for a step dt behind the new time and a step dtPrev behind that,
///   a = 1/dt + (dt/dtPrev) (1/dt - 1/(dt+dtPrev))
///   b = -(1/dt) (1 + dt/dtPrev)
///   c = (dt/dtPrev) / (dt + dtPrev)
/// which reduces to the uniform (3/2, -2, 1/2)/dt when dtPrev == dt, and whose
/// three weights sum to zero (so a constant field has no unsteady term) and
/// reproduce a quadratic in t exactly. `dtPrev <= 0` or a missing `oldOld`
/// means this is the first step of the run: the quadratic cannot be fitted, so
/// the caller's history is not consulted and the step is first-order Euler --
/// the same start-up treatment every second-order transient scheme needs.
void ddtBackward(fvMatrix& eqn, const Field<scalar>& oldField,
                 const Field<scalar>& oldOldField, scalar dt, scalar dtPrev,
                 int sign = 1);
void ddtBackward(fvMatrix& eqn, const Field<Vector>& oldField,
                 const Field<Vector>& oldOldField, scalar dt, scalar dtPrev,
                 int sign = 1);

/// 5.412 (T12): the history one field carries for a three-level derivative.
/// `older` is the level BEFORE the field the caller passes to the equation, and
/// `dtPrev` the step that separated them. Both unset is the normal start-up of
/// any second-order scheme (there is no quadratic to fit yet); `older` set with
/// no `dtPrev` is a contradiction and the solvers refuse it.
template <class T>
struct TimeHistory
{
    const Field<T>* older = nullptr;
    scalar dtPrev = 0.0;
    bool live() const { return older != nullptr && dtPrev > 0.0; }
    bool inconsistent() const { return older != nullptr && !(dtPrev > 0.0); }
};

/// Rolls one field's history: the `old` snapshot and `dt` of the step just
/// taken become the third level and the separating step of the next one.
/// `quadraticStep` is what fvm::ddtScheme reported for this step, so the bank
/// can state how many steps actually ran on three levels - the number an app
/// has to publish, because a case that asks for `backward` and never carries
/// the history is a first-order run wearing a second-order name.
struct ScalarHistory
{
    Field<scalar> prevOld;
    scalar prevDt = 0.0;
    bool have = false;
    long quadratic = 0;
    long total = 0;

    TimeHistory<scalar> hist() const
    {
        TimeHistory<scalar> h;
        if (have) { h.older = &prevOld; h.dtPrev = prevDt; }
        return h;
    }
    void roll(const Field<scalar>& old, scalar dt, bool quadraticStep)
    {
        prevOld = old;
        prevDt = dt;
        have = true;
        ++total;
        if (quadraticStep) ++quadratic;
    }
};

/// The ddt term for one field, honouring Schemes::ddtFor(field). Returns true
/// when the step actually took the quadratic (three-level) form.
///
/// `backward` is treated specially: with a usable third level the equation gets
/// the quadratic (BDF2) derivative, without one it gets Euler, which is the
/// start-up every second-order scheme needs. `CrankNicolson` gets the shared
/// theta split (5.712): backward-Euler unsteady diagonal plus an implicit
/// theta / explicit (1-theta) split of the spatial terms assembled afterwards.
/// Every other word - including the `steady` default and any value these fields
/// have always been handed - keeps the first-order step they already took, so
/// installing this cannot change a case that does not ask for a higher scheme.
/// The momentum equation of pisoSolver additionally refuses unknown words
/// (5.401); these fields do not, because several apps reach them with `steady`
/// set while still marching in time.
template <class T>
inline bool ddtScheme(fvMatrix& eqn, const Field<T>& oldField, scalar dt,
                      const Schemes& schemes, const std::string& field,
                      const TimeHistory<T>& hist, const char* tag)
{
    const std::string scheme = schemes.ddtFor(field);
    if (scheme == "CrankNicolson")
    {
        // 5.712 (K3-2): the shared theta-split body lives in fvMatrix. The
        // unsteady diagonal implied by backward Euler enters at full weight
        // here; everything the caller assembles afterwards is the spatial
        // operator L and is split by beginCnSplit() at solve/assemble time.
        fvm::ddt(eqn, oldField, dt);
        eqn.beginCnSplit(oldField, schemes.cnTheta);
        return false;
    }
    if (scheme != "backward")
    {
        ddt(eqn, oldField, dt);
        return false;
    }
    if (hist.inconsistent())
        cfFatal(std::string(tag) + ": schemes ddt backward was given a third"
                " time level for '" + field + "' but no step that separates it"
                " (dtPrev)");
    if (hist.live())
    {
        ddtBackward(eqn, oldField, *hist.older, dt, hist.dtPrev);
        return true;
    }
    ddt(eqn, oldField, dt); // first step: no third level exists yet
    return false;
}

/// scheme: upwind | linear | blend (uses eqn.schemes().blendCoeff)
void div(fvMatrix& eqn, const Field<scalar>& phi, const std::string& scheme, int sign = 1);

/// Diffusion term grad·(gamma grad). gamma is a face-independent scalar
/// per cell; harmonic face averaging is used when gammaCell varies.
void laplacian(fvMatrix& eqn, scalar gammaUniform, const std::string& scheme, int sign = 1);
void laplacian(fvMatrix& eqn, const Field<scalar>& gammaCell, const std::string& scheme, int sign = 1);

/// Face-centred gamma (e.g. SIMPLE's interpolated rAUf): used verbatim,
/// no cell-to-face interpolation. gammaFace must have mesh.nFaces() entries.
void laplacianFace(fvMatrix& eqn, const Field<scalar>& gammaFace, const std::string& scheme, int sign = 1);

/// Implicit source linearisation: sign * Sp * T.
void sp(fvMatrix& eqn, const Field<scalar>& Sp, int sign = 1);

} // namespace fvm

/// Load scheme settings from a case dictionary block:
///   schemes { ddt steady; div upwind; laplacian corrected; grad corrected; }
Schemes loadSchemes(const Dictionary& caseDict);

} // namespace cf
