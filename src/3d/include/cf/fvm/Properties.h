#pragma once

#include "cf/common/Field.h"
#include "cf/common/Labels.h"

#include <algorithm>
#include <string>

namespace cf
{

class polyMesh;

/// Increment 5.409 (T14, §11): fluid properties as a supplied service, so the
/// 3D kernels can take their density and viscosity from `cf_pvt` instead of from
/// a number typed into the case file.
///
/// The README has claimed a "unified PVT" since the library existed, and the
/// measurement behind §10's ④-d said how much of it was true: `pvt::` appears 24
/// times under `src/1d` and 4 times under `src/3d` + `src/coupling` (all four in
/// one VOF surface-tension hook). Every 3D case therefore ran on a constant
/// nu typed by hand, which is the kind of gap that shows up as a wrong answer
/// the moment the wellbore fluid is not the one the engineer assumed.
///
/// Like `IPorousResistance` (5.407), the interface is stated in the units the
/// solver already carries, and it is deliberately free of any fluid library:
/// `cf3d` must not link `cf_pvt`, the adapter lives in the application layer.
///     nuCell  - kinematic viscosity [m2/s] per cell, i.e. mu/rho. It enters the
///               momentum diffusion through `harmonicFaceGamma`, the face rule
///               already used by the shear-thinning model, because a diffusion
///               coefficient is harmonically averaged across a face: the layer
///               of low viscosity does not get to be as resistive as the
///               arithmetic mean pretends it is.
///     rhoCell - mass density [kg/m3] per cell. These solvers advance a
///               kinematic momentum equation, so `p` carries m2/s2 and density
///               cancels out of every force balance; what rho owes the user is
///               the scale that turns that reading into the Pascal drop a
///               pipeline engineer compares against a 1D network, which is what
///               the apps now report. A variable-density *momentum*
///               (d(rho U)/dt) is not this increment and is not claimed.
///
/// `update()` re-reads the state after a step. It returns the number of cells
/// whose nu changed by more than a relative `tol`, so an app can report how
/// strongly the flow feeds back on its own properties - the honest measure of
/// whether "constant nu" was ever a good assumption for this case.
class IProperties
{
public:
    virtual ~IProperties() = default;

    virtual const Field<scalar>& nuCell() const = 0;
    virtual const Field<scalar>& rhoCell() const = 0;

    /// Recompute from the given cell pressure [Pa] and temperature [K]; either
    /// may be empty when the case does not solve that field. Returns the count
    /// of cells whose kinematic viscosity moved by more than `tol` relative.
    virtual label update(const Field<scalar>& p, const Field<scalar>& T, scalar tol) = 0;

    /// Human-readable model name for the log line.
    virtual std::string modelName() const = 0;
};

/// The trivial provider: one constant pair, which is what every existing case
/// means. Present so the solver has exactly one code path for "where does nu
/// come from" instead of two, and so an app can hand a uniform state to the
/// same interface a live flash would serve.
class ConstantProperties : public IProperties
{
public:
    ConstantProperties(label nCells, scalar nu, scalar rho)
        : nu_(static_cast<std::size_t>(nCells), nu),
          rho_(static_cast<std::size_t>(nCells), rho)
    {
    }

    const Field<scalar>& nuCell() const override { return nu_; }
    const Field<scalar>& rhoCell() const override { return rho_; }
    label update(const Field<scalar>&, const Field<scalar>&, scalar) override { return 0; }
    std::string modelName() const override { return "constant"; }

    /// Overwrite the whole domain (the hook an app uses when a case declares a
    /// state once at load time rather than a model).
    void set(scalar nu, scalar rho)
    {
        std::fill(nu_.begin(), nu_.end(), nu);
        std::fill(rho_.begin(), rho_.end(), rho);
    }

private:
    Field<scalar> nu_;
    Field<scalar> rho_;
};

/// Face viscosity for the momentum laplacian: harmonic across the face, which
/// is the rule `GeneralizedNewtonian` already uses, so a case cannot get one
/// face rule from turbulence and another from the fluid model. Boundary faces
/// take the owner's cell value, exactly as `harmonicFaceGamma` does.
Field<scalar> nuFaceForMomentum(const polyMesh& mesh, const IProperties& props);

/// 5.482 (VARDEN): the EOS hook a provider implements when the variable-
/// density momentum step is to re-price its density from an ABSOLUTE pressure
/// field [Pa]. The provider keeps answering rho through `IProperties::rhoCell`
/// and dynamic viscosity through rho*nu (`rhoCell()*nuCell()`); this adds only
/// the pressure-density coupling the kinematic solvers never needed: at the
/// start of each step the step hands the absolute pressure [Pa] (and the
/// temperature field when the case solves one) to `refreshDensity`, which
/// returns how many cells' densities moved by more than `tol` relative. A
/// provider without an EOS (constant density) implements it as "no cell
/// moves" but still validates the pressure field so an unseeded absolute
/// pressure cannot pass as a state.
class IDensityFromPressure
{
public:
    virtual ~IDensityFromPressure() = default;

    virtual label refreshDensity(const Field<scalar>& pPa,
                                 const Field<scalar>& T, scalar tol) = 0;
    /// 5.482 (VARDEN): isothermal density slope d(rho)/dp [kg/(m3 Pa)] per
    /// cell as priced by the last `refreshDensity`. The pressure equation adds
    /// it as the storage term (d(rho)/dt = d(rho)/dp dp/dt) so the EOS density
    /// closes mass conservation instead of entering only through the lagged
    /// face flux: the lag-only form was measured unstable on a fine channel
    /// (80 cells, 3-4 MPa methane vapour) while a constant-density twin was
    /// exact. A constant-density provider returns a zero slope field and keeps
    /// the original divergence-free projection bit for bit.
    virtual const Field<scalar>& drhoDpCell() const = 0;
    virtual std::string densityName() const = 0;
};

/// 5.480 (PVT3D): the scalar thermodynamic set the 3D energy equation reads
/// when a case lets one `cf_pvt` state price both the flow and the heat
/// transport. Before this, a case that flashed its momentum viscosity still
/// typed `rho, cp, kappa` into `energy{}` by hand, so the equation that moves
/// the heat and the equation that moves the momentum were two unrelated fluid
/// models. The interface lives beside `IProperties` in the kernel and still
/// links no fluid library: the provider adapter is the app's.
struct EnergyFluidState
{
    scalar rho = 0;   // kg/m3
    scalar mu = 0;    // Pa s (reported; the kinematic energy equation uses nu from the flow side)
    scalar cp = 0;    // J/(kg K)
    scalar kappa = 0; // W/(m K)
    scalar beta = 0;  // 1/K, Boussinesq thermal expansion
    scalar T = 0;     // K, the state these numbers belong to
};

/// The energy equation's view of the fluid: the current state, and the hook
/// to re-ask it at the mean temperature the thermal solve has reached. The
/// numbers are uniform (single-state closure) because the energy equation is
/// assembled in its scalar-property form; a per-cell variable-property
/// assembly is not claimed here.
class IEnergyFluid
{
public:
    virtual ~IEnergyFluid() = default;

    /// The state the provider last answered (at load: the declared state).
    virtual EnergyFluidState fluidState() const = 0;

    /// Ask the fluid at temperature T [K], the volume-mean temperature of the
    /// thermal field being advanced. Returns true when a published number
    /// moved: the honest count of how strongly heat transport feeds back on
    /// the fluid's own heat capacity and conductivity.
    virtual bool refreshFluidState(scalar T) = 0;

    virtual std::string fluidName() const = 0;

    /// 5.668 (PVT3D-VD): the per-cell mass density [kg/m3] the provider flashed
    /// at each cell's own temperature, null when the provider carries no
    /// per-cell density. The variable-density buoyancy mode reads this to force
    /// the momentum with (rho_cell - rhoRef)/rhoRef * gravity instead of the
    /// linearised Boussinesq deviation -beta (T - tRef) gravity. The default
    /// null keeps every existing provider and the Boussinesq path unchanged.
    virtual const Field<scalar>* densityField() const { return nullptr; }

    /// 5.668: re-flash the per-cell density at the temperature field [K] the
    /// thermal solve has reached (one flash per cell at its own T). Returns true
    /// when a published density moved. The default no-op returns false, so a
    /// provider without a per-cell flash cannot drive the variable-density mode.
    virtual bool refreshDensityField(const Field<scalar>& T) { (void)T; return false; }

    /// 5.669 (P1-LOWMACH): per-cell heat capacity cp [J/(kg K)] and conductivity
    /// kappa [W/(m K)] at the temperature field handed to
    /// refreshPropertyFields. A provider that carries only a uniform state
    /// leaves both null; the energy equation then stays on the scalar-property
    /// form unless the case asks for `energy { variableProperties true; }`,
    /// which refuses a provider without all three fields.
    virtual const Field<scalar>* cpField() const { return nullptr; }
    virtual const Field<scalar>* kappaField() const { return nullptr; }

    /// 5.669: re-price every cell's rho/cp/kappa at its own temperature [K].
    /// Returns true when any published number moved. The default no-op returns
    /// false, so the scalar-property path is untouched.
    virtual bool refreshPropertyFields(const Field<scalar>& T)
    {
        (void)T;
        return false;
    }
};

/// The min/max of a cell field, formatted nowhere - the caller logs it. Used by
/// both apps so "did the properties move" reads the same way in either one.
void propertyRange(const Field<scalar>& v, scalar& lo, scalar& hi);

} // namespace cf
