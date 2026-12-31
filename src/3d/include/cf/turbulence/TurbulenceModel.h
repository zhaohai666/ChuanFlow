#pragma once

#include <memory>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Field.h"
#include "cf/fvm/EddyViscosity.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/PolyMesh.h"
#include "cf/turbulence/WallFunction.h"

namespace cf
{

/// Numerical floors of the transport equations. k and the dissipation variable
/// are only ever produced in pairs, and both linearisations divide one by the
/// other, so both need a floor well below any physical value of the cases here
/// (1e-12 m2/s3 for epsilon corresponds to a friction velocity of 1e-4 m/s).
namespace turb
{
inline constexpr scalar kFloor = 1e-12;
inline constexpr scalar dissFloor = 1e-12;
/// The turbulence equations are inner iterations of the pressure-velocity
/// loop, so they carry their own linear-solver settings rather than the
/// case's. 1e-8 is far below the accuracy the models themselves have.
inline constexpr scalar linearTol = 1e-8;
inline constexpr int linearMaxIter = 2000;
} // namespace turb

/// Turbulence settings of a case:
///   turbulence
///   {
///       model        kOmegaSST;   // laminar | kEpsilon | kEpsilonRealizable
///                                   // | kEpsilonRNG | kOmegaSST | kOmega
///                                   // | kOmegaBSL | des | ddes | iddes
///                                   // | gammaTransition | gammaReTheta
///                                   // | spalartAllmaras
///       intensity    0.05;        // inlet turbulence intensity, u'/U
///       lengthScale  0.02;        // inlet turbulence length scale
///       relaxation   0.7;         // under-relaxation of k and of the
///                                 // dissipation variable
///   }
/// `lengthScale` <= 0 falls back to 7% of the mesh bounding box, the usual
/// hydraulic-diameter rule for a case that states no inlet condition.
/// The advanced models (F4) add their own keys to the same block; they are
/// read only by the models that use them, so an existing case that declares
/// none of them keeps its exact behaviour:
///   des:              C_DES 0.61
///   ddes / iddes:     C_DES 0.61 (shared with `des`)
///   gammaTransition:  reOnset <Re threshold>; onsetWidth (optional);
///                     gammaRate (optional, default 4)
///   gammaReTheta:     gammaInlet <0..1> (optional, default 1)
struct TurbulenceConfig
{
    std::string model = "laminar";
    scalar intensity = 0.05;
    scalar lengthScale = -1;
    scalar relaxation = 0.7;
    scalar cDES = 0.61;
    scalar reOnset = 0;
    scalar onsetWidth = -1;
    scalar gammaRate = 4.0;
    scalar gammaInlet = 1.0;
    /// 5.649 (P1-10) field-level dynamic Smagorinsky / WMLES parameters.
    scalar testRatio = 2.0;
    scalar wmlesCdes = 0.5;
    scalar wmlesAplus = 26.0;
    scalar wmlesKappa = 0.41;
    /// 5.652 (P1-10): opt-in wall-function layer toggle; true reproduces the
    /// established wall-function path, false leaves nut_wall=0 and skips the
    /// algebraic log-layer replacement so a wall-resolved mesh can be run.
    bool wallFunction = true;
    /// 5.659 (P1-10): wall-function family (standard | enhanced | scalable).
    std::string wallFunctionFamily = "standard";
    /// SAS (Scale-Adaptive Simulation) coefficient (default 0.11).
    scalar sasC = 0.11;
    /// v2-f elliptic relaxation constants.
    scalar v2fCmu = 0.22;
    scalar v2fC1 = 1.4;
    scalar v2fC2 = 0.3;
    scalar v2fCt = 6.0;
    scalar v2fCl = 0.23;

    /// A missing `turbulence` block means laminar.
    static TurbulenceConfig fromCase(const Dictionary& caseDict);

    /// Refuse a configuration the models cannot integrate with: a negative
    /// intensity seeds a negative k, and a relaxation factor outside (0, 1]
    /// either discards the equation (0) or amplifies every iterate (> 1).
    /// Called by fromCase() and by the factory, so a configuration built in
    /// code is checked the same way as one read from a case file.
    void validate() const;
};

/// Base of the two-equation RANS models. It owns what k-epsilon and k-omega
/// share - the turbulence-kinetic-energy transport, the wall layer, the eddy
/// viscosity and the face-wise effective viscosity the momentum equation is
/// assembled with - and leaves the dissipation-variable equation and the nut
/// formula to the subclasses.
///
/// Everything is kinematic (density 1), matching the incompressible solvers:
/// k and the dissipation variable are per unit mass and nut has the units of nu.
class RansModel : public IEddyViscosity
{
public:
    /// Factory over the case's turbulence{} block. The model keeps references
    /// to U and phi and reads them on every correctTurbulence(), so the caller
    /// only has to hand this object to the solver as the eddy-viscosity source.
    static std::unique_ptr<RansModel> create(const polyMesh& mesh,
                                             volVectorField& U,
                                             const surfaceScalarField& phi,
                                             scalar nu,
                                             const Schemes& schemes,
                                             const TurbulenceConfig& cfg);

    virtual ~RansModel() = default;

    /// Set the initial k and dissipation from the case's intensity and length
    /// scale. create() calls it, so an app that takes the factory does not have
    /// to; a test that wants a specific state calls it before it overwrites the
    /// fields.
    void init() { initializeFields(); }

    /// k0 and diss0 through the whole domain, prescribed at the inlet patches;
    /// walls keep k zeroGradient (its value follows from the wall layer) and get
    /// the dissipation Dirichlet per face, every other patch zeroGradient.
    /// initializeFields() uses it, and a test can seed an exact turbulence
    /// state with it.
    void initializeUniform(scalar k0, scalar diss0);

    void correctTurbulence(scalar dt) final;
    const Field<scalar>& nuEffFace() const final { return nuEffFace_; }

    virtual std::string name() const = 0;
    /// name of the dissipation variable, for reports and the vtu field
    virtual std::string dissipationName() const = 0;

    /// Optional model-specific per-cell field written to the vtu next to
    /// k/epsilon/nut (the DES shielded length, the transition intermittency).
    /// Null for the models that carry none.
    virtual const Field<scalar>* auxField() const { return nullptr; }
    virtual std::string auxFieldName() const { return ""; }
    /// 5.498: further optional per-cell fields (gamma-Re_theta writes both
    /// gamma as auxField and the transported Re_theta here). Empty by default.
    virtual std::vector<std::pair<std::string, const Field<scalar>*>> extraAuxFields() const
    {
        return {};
    }
    /// 5.498: false for the one-equation Spalart-Allmaras model, which
    /// transports nuTilda alone and has no k equation to solve or write.
    virtual bool transportsK() const { return true; }

    const polyMesh& mesh() const { return mesh_; }
    const Field<scalar>& nut() const { return nut_; }
    const Field<scalar>& k() const { return k_.internalField(); }
    const Field<scalar>& dissipation() const { return diss_.internalField(); }
    /// epsilon [m2/s3]: the rate turbulent kinetic energy is dissipated at,
    /// which is the heat the cascade deposits in the fluid. For k-epsilon this
    /// is the dissipation variable itself; SST transports omega and applies the
    /// conversion eps = betaStar k omega here; the laminar model reports zeros.
    /// Refreshed at the end of every correctTurbulence().
    const Field<scalar>& turbDissipation() const { return eps_; }
    const volScalarField& kField() const { return k_; }
    const volScalarField& dissipationField() const { return diss_; }
    /// 5.676 (K6): install the two transported fields from a checkpoint file.
    /// The derived nut/eps are refreshed by the next correctTurbulence(), which
    /// every PISO time step runs before the momentum equation.
    void restoreTransportedFields(const Field<scalar>& kIn,
                                  const Field<scalar>& dissIn,
                                  const Field<scalar>& nutIn)
    {
        if (kIn.size() != k_.internalField().size()
            || dissIn.size() != diss_.internalField().size()
            || nutIn.size() != nut_.size())
            cfFatal("turbulence: checkpoint field size does not match the mesh");
        k_.internalField() = kIn;
        diss_.internalField() = dissIn;
        // solveK prices its diffusion and production with the PREVIOUS step's
        // nut_, so it is state that must travel with the checkpoint.
        nut_ = nutIn;
    }
    /// §5.731 (MULTICKPT): install the inlet-patch Dirichlet values of the two
    /// transported fields alongside restoreTransportedFields(). initializeFields()
    /// seeds those values from the inlet speed the block carried when the model
    /// was created; a coupled restart creates the model at a later rate, so the
    /// checkpoint carries the values instead of re-deriving them from the rate
    /// the restart happens to see first.
    void restoreInletValues(scalar kInlet, scalar dissInlet);
    const Field<scalar>& nutField() const { return nut_; }
    /// |S| = sqrt(2 S:S) per cell, from the current velocity gradient
    const Field<scalar>& strainRate() const { return strain_; }
    /// P_k = nut |S|^2 per cell, before any model limiter
    const Field<scalar>& production() const { return prod_; }

    /// Wall faces in a fixed order: every boundary face of the patches whose
    /// mesh type is "wall". The arrays below share that order.
    const TurbulenceConfig& config() const { return cfg_; }
    const std::vector<label>& wallFaces() const { return wallFaces_; }
    const Field<scalar>& wallUTau() const { return uTau_; }
    const Field<scalar>& wallYPlus() const { return yPlus_; }
    const Field<scalar>& wallNut() const { return nutWall_; }
    const Field<scalar>& wallDistance() const { return wallDist_; }
    /// y+ over the wall faces, excluding faces with no shear
    scalar maxWallYPlus() const;
    scalar meanWallYPlus() const;
    /// bulk friction velocity: the area-weighted mean of u_tau over the walls
    scalar meanFrictionVelocity() const;

    /// Distance from every cell centre to the nearest wall. Solved as a
    /// shortest path over the cell graph seeded at the wall-adjacent cells:
    /// exact on an orthogonal mesh, an upper bound otherwise, and cheap enough
    /// for a blend function that only needs it to within a cell size.
    const Field<scalar>& cellWallDistance() const;

protected:
    RansModel(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
              scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg,
              std::string dissName);

    /// k = 1.5 (uRef*intensity)^2 at the inlet patches with the matching
    /// dissipation from lengthScale, and elsewhere a value scaled by the local
    /// |U| so a cold start does not begin with a uniform k.
    virtual void initializeFields() = 0;
    /// false for the laminar model, which has neither equation
    virtual bool hasDissipation() const { return true; }
    /// transport of epsilon or omega with the current k, nut and velocity
    virtual void solveDissipation(scalar dt) = 0;
    /// nut from k and the dissipation variable
    virtual void updateNut() = 0;
    /// refill eps_ from the current k and dissipation variable; called at the
    /// end of correctTurbulence, after the transports have run
    virtual void updateTurbDissipation() = 0;
    /// 5.649 (P1-10): field-level hook for models that replace the k/epsilon
    /// transport entirely (RSM LRR/SSG, dynamic Smagorinsky, WMLES). Runs after
    /// the strain rate and wall layer are evaluated; true means the subclass
    /// has already refreshed nut/nuEffFace/k/diss and the base transport is
    /// skipped.
    virtual bool fieldLevelUpdate(scalar dt) { (void)dt; return false; }
    /// 5.498 hook: advance model-specific transported fields that the k and
    /// dissipation equations read in the same iteration (gamma and Re_theta of
    /// the transition model). Runs after the wall layer and before solveK.
    virtual void preSolve(scalar dt) { (void)dt; }
    /// 5.498: false when the wall faces carry a Dirichlet transport value
    /// instead of the log-law wall-function viscosity (Spalart-Allmaras, whose
    /// nuTilda vanishes at the wall, so nut_wall = 0).
    virtual bool wallFunctionLayer() const { return true; }
    /// multiplier of nut in the k-equation diffusion coefficient
    /// nu + nut*kDiffusivity(): 1/sigma_eps for k-epsilon, sigma_k for SST
    virtual Field<scalar> kDiffusivity() const = 0;
    /// production of k as it enters the transport: the base uses the unlimited
    /// nut |S|^2, SST caps it (Menter's limiter)
    virtual Field<scalar> kProduction() const { return prod_; }
    /// volume-scaled, non-negative coefficient multiplying k on the lhs:
    /// the destruction term enters the equation as +sp(destructionSp())
    virtual Field<scalar> destructionSp() const = 0;
    /// Dirichlet value of the dissipation variable at a wall face
    virtual scalar wallDissipation(const WallState& ws, scalar kCell, scalar y) const = 0;

    /// Turbulence state the log layer is in when production and dissipation
    /// balance there: k = u_tau^2/sqrt(Cmu) with the matching dissipation.
    ///
    /// A wall-function mesh cannot reach that state by transport alone. The cell
    /// adjacent to the wall sees the boundary face value of U, so its strain
    /// rate is U_P/(dy/2) instead of the log-layer u_tau/(kappa y) -- a few
    /// times too big at y+ ~ 50 -- and its production nut |S|^2 then feeds back through
    /// nut = Cmu k^2/eps as a k^2 growth rate that the dissipation, which lags
    /// one iteration behind, cannot hold down. Models that use a wall function
    /// therefore replace the transported pair in that cell with the equilibrium
    /// one; the default replaces nothing, for a model that resolves the
    /// sublayer and needs no such closure.
    virtual void wallEquilibrium(const WallState&, scalar, scalar& kEq, scalar& dissEq) const
    {
        kEq = 0;
        dissEq = 0;
    }

    /// nu + nut*sigma at every face: harmonic mean across internal faces,
    /// owner-cell value at the other boundary faces, and at wall faces the
    /// wall-layer eddy viscosity. The momentum equation and both turbulence
    /// transports use this, so the diffusion out of the first cell always sees
    /// the shear the wall model prescribes instead of the cell's own nut.
    Field<scalar> diffusionFace(const Field<scalar>& gammaCell,
                                const Field<scalar>& sigmaCell) const;

    const polyMesh& mesh_;
    volVectorField& U_;
    const surfaceScalarField& phi_;
    scalar nu_;
    Schemes schemes_;
    TurbulenceConfig cfg_;

  public:
    /// 5.412 (T12): one three-level history per transported turbulence field,
    /// keyed by the name the ddt table uses ("k", "epsilon", "omega", "gamma",
    /// "R0"...), so `schemes { ddt backward; ddtExceptions { omega Euler; } }`
    /// addresses exactly the equation it names. The bank is kept here rather
    /// than in the app because the model owns the advance: an app cannot forget
    /// to roll it, and a model that is not advanced cannot invent steps.
    fvm::ScalarHistory& histFor(const std::string& field) { return hist_[field]; }
    const fvm::ScalarHistory* history(const std::string& field) const
    {
        const auto it = hist_.find(field);
        return it == hist_.end() ? nullptr : &it->second;
    }
    /// steps run on three levels / steps advanced, for the app's log line
    long quadraticSteps(const std::string& field) const
    {
        const fvm::ScalarHistory* h = history(field);
        return h ? h->quadratic : 0;
    }
    long advancedSteps(const std::string& field) const
    {
        const fvm::ScalarHistory* h = history(field);
        return h ? h->total : 0;
    }

  protected:
    std::map<std::string, fvm::ScalarHistory> hist_;

    volScalarField k_;
    volScalarField diss_;

    Field<scalar> nut_;
    Field<scalar> nutFace_;
    Field<scalar> nuEffFace_;
    Field<scalar> strain_;
    Field<scalar> prod_;
    Field<scalar> eps_;

    std::vector<label> wallFaces_;
    Field<scalar> uTau_, yPlus_, nutWall_, wallDist_;

    /// reference velocity for the intensity/length-scale initialisation: the
    /// prescribed |U| of the inlet patches, or the current maximum |U|
    scalar uReference() const;
    /// turbulence length scale: cfg.lengthScale, or 7% of the box diagonal
    scalar lengthScale() const;

    /// nut interpolated to faces (wall faces from the wall layer) and the
    /// resulting nu + nut the momentum equation is assembled with
    void refreshFaceNut();

    /// Replace k and the dissipation variable with wallEquilibrium() in every
    /// cell that touches a wall face, after the transport has run and before
    /// nut is rebuilt from it. The transport still assembles over those cells --
    /// it is what carries the shear into the outer layer -- but its value in the
    /// wall cell is discarded, which is what makes the cell algebraic. Where a
    /// cell touches two walls the stronger shear sets both values.
    void imposeWallEquilibrium();

    mutable bool cellDistCalculated_ = false;
    mutable Field<scalar> cellWallDist_;

private:
    void computeStrainRate();
    void computeWallLayer();
    void solveK(scalar dt);
};

/// No modelling: nut stays zero, so the momentum equation keeps the molecular
/// viscosity, but the wall layer is still evaluated and a case can report the
/// y+ its mesh produces.
class LaminarModel : public RansModel
{
public:
    LaminarModel(const polyMesh& mesh, volVectorField& U, const surfaceScalarField& phi,
                 scalar nu, const Schemes& schemes, const TurbulenceConfig& cfg);

    std::string name() const override { return "laminar"; }
    std::string dissipationName() const override { return "none"; }

protected:
    void initializeFields() override;
    bool hasDissipation() const override { return false; }
    void solveDissipation(scalar) override {}
    void updateTurbDissipation() override {}
    void updateNut() override;
    Field<scalar> kDiffusivity() const override;
    Field<scalar> destructionSp() const override;
    scalar wallDissipation(const WallState&, scalar, scalar) const override;
};

} // namespace cf
