#pragma once

#include "cf/common/Error.h"
#include "cf/fvm/Properties.h"

#include "cf/pvt/Components.h"
#include "cf/pvt/Enthalpy.h"
#include "cf/pvt/FlowProperties.h"
#include "cf/pvt/ThermalConductivity.h"

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace cf
{

class Dictionary;
class polyMesh;

/// 5.480 (PVT3D): the declarations a case makes when the same `cf_pvt` state
/// is to price the heat transport too. The ideal-gas heat capacities are
/// per-component linear coefficients cp_i(T) = cpA_i + cpB_i T (J/mol/K) and
/// the conductivity closure is named explicitly -- nothing tabulated, nothing
/// invented: `prandtl` takes a declared Pr and uses k = mu cp / Pr, `eucken`
/// uses the library's kinetic closure k = mu (cp + 5/4 R/M). `step` is the
/// declared temperature step of the two central differences (cp = dH/dT of the
/// library's TP-flash enthalpy, beta = -(1/rho) drho/dT of the flashed phase
/// density).
struct PvtThermoConfig
{
    std::vector<scalar> cpA;
    std::vector<scalar> cpB;
    scalar step = 0.01; // K
    std::string conductivity; // prandtl | eucken
    scalar prandtl = 0.0;     // declared Pr, prandtl arm only
};

/// 5.409 (T14, §11): the `cf_pvt` implementation of the property service. It
/// lives in the application layer on purpose: `cf3d` must not link a fluid
/// library (the same rule 5.407 kept for the porous zone and the apps kept for
/// MPI), so the kernel only ever sees `IProperties`.
///
/// Why a live flash and not a table: the numbers come from the same calls
/// `chflow-pvt` makes for a composition - `tpFlash` for the phase mass density,
/// `lbcViscosity` for the phase viscosity, with the molar volume taken as M/rho
/// of the flashed phase. Same composition, same T, same p, therefore the same
/// bits. That identity is the point of the increment: a 3D wellbore section and
/// the 1D network it hangs off must not disagree about what the fluid weighs,
/// because today the 3D case types `nu 1.0e-5;` and the 1D case flashes it.
class PvtProperties : public IProperties, public IEnergyFluid, public IDensityFromPressure
{
public:
    PvtProperties(label nCells, const cf::pvt::Mixture& feed, scalar T, scalar pRefPa,
                  bool vapour, const cf::pvt::FlashControls& fc, bool perCell)
        : nCells_(nCells),
          feed_(feed),
          T_(T),
          pRefPa_(pRefPa),
          vapour_(vapour),
          controls_(fc),
          perCell_(perCell),
          nuCell_(static_cast<std::size_t>(nCells), 0.0),
          rhoCell_(static_cast<std::size_t>(nCells), 0.0),
          drhoDpCell_(static_cast<std::size_t>(nCells), 0.0)
    {
        // one flash at the declared state, applied to every cell: the mesh is
        // born with properties, not with zeros it may never overwrite.
        flashCell(0, T_, pRefPa_);
        for (label c = 1; c < nCells_; ++c)
        {
            nuCell_[static_cast<std::size_t>(c)] = nuCell_[0];
            rhoCell_[static_cast<std::size_t>(c)] = rhoCell_[0];
        }
    }

    const Field<scalar>& nuCell() const override { return nuCell_; }
    const Field<scalar>& rhoCell() const override { return rhoCell_; }
    std::string modelName() const override { return vapour_ ? "liveFlashVapour" : "liveFlash"; }

    /// Re-flash. `pKin`/`T` empty -> the declared state for every cell. With a
    /// pressure field and `perCell`, the cell's Pa state is the declared
    /// reference plus the hydrodynamic deviation converted through that cell's
    /// own density (`pRefPa + rho * (p - mean(p))`): the perturbation the solve
    /// produced is what the fluid is asked about. Without `perCell` one flash is
    /// done at the mean and the whole domain takes it.
    label update(const Field<scalar>& pKin, const Field<scalar>& T, scalar tol) override
    {
        scalar pMean = 0.0;
        if (!pKin.empty())
        {
            for (std::size_t i = 0; i < pKin.size(); ++i) pMean += pKin[i];
            pMean /= static_cast<scalar>(pKin.size());
        }
        Field<scalar> nuOld = nuCell_;
        changed_ = 0;
        maxRel_ = 0.0;
        // One flash serves the whole mesh unless the case asked for the
        // cell-by-cell reading: 10^6 Rachford-Rice iterations for a uniform
        // answer is not accuracy, it is a waste of the user's afternoon.
        if (!perCell_)
        {
            flashCell(0, T_, pRefPa_);
            for (label c = 1; c < nCells_; ++c)
            {
                nuCell_[static_cast<std::size_t>(c)] = nuCell_[0];
                rhoCell_[static_cast<std::size_t>(c)] = rhoCell_[0];
            }
            const scalar base = nuOld[0] > 0.0 ? nuOld[0] : 1.0;
            maxRel_ = std::fabs(nuCell_[0] - base) / base;
            if (maxRel_ > tol) changed_ = nCells_;
            return changed_;
        }
        for (label c = 0; c < nCells_; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            scalar dP = 0.0;
            scalar Tc = T_;
            if (perCell_ && !pKin.empty() && u < pKin.size()) dP = rhoCell_[u] * (pKin[u] - pMean);
            if (!T.empty() && u < T.size()) Tc = T[u];
            flashCell(c, Tc, pRefPa_ + dP);
            const scalar old = nuOld[u] > 0.0 ? nuOld[u] : 1.0;
            const scalar rel = std::fabs(nuCell_[u] - old) / old;
            if (rel > tol) ++changed_;
            if (rel > maxRel_) maxRel_ = rel;
        }
        return changed_;
    }

    /// 5.482 (VARDEN): re-price the density from an ABSOLUTE pressure field
    /// [Pa] (optional per-cell temperature [K]) with the same
    /// flowPhaseProperties flash the momentum viscosity uses. The pressure is
    /// the solved p itself in variable-density mode, so each cell's (T, p) is
    /// flashed and the declared phase's density/viscosity replace the cell's
    /// pair. Returns the count of cells whose density moved by more than `tol`
    /// relative. A cell whose state loses the declared phase is refused by
    /// flashCell, exactly like a load-time state.
    label refreshDensity(const Field<scalar>& pPa, const Field<scalar>& T,
                         scalar tol) override
    {
        if (pPa.size() != static_cast<std::size_t>(nCells_))
            cfFatal("properties: refreshDensity needs one pressure per cell ("
                    + std::to_string(pPa.size()) + " given, "
                    + std::to_string(nCells_) + " expected)");
        if (!T.empty() && T.size() != static_cast<std::size_t>(nCells_))
            cfFatal("properties: refreshDensity temperature carries "
                    + std::to_string(T.size()) + " cells for a mesh of "
                    + std::to_string(nCells_));
        label moved = 0;
        scalar maxRel = 0.0;
        for (label c = 0; c < nCells_; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar p = pPa[u];
            if (!(p > 0.0) || !std::isfinite(p))
                cfFatal("properties: variable-density EOS needs an absolute"
                        " positive pressure [Pa]; cell " + std::to_string(c)
                        + " carries " + std::to_string(p) + " -- seed the"
                          " absolute pressure (initial { p ...; }) or fix a"
                          " pressure boundary in Pa");
            const scalar Tc = T.empty() ? T_ : T[u];
            if (!(Tc > 0.0) || !std::isfinite(Tc))
                cfFatal("properties: variable-density EOS temperature at cell "
                        + std::to_string(c) + " is " + std::to_string(Tc)
                        + " K; it must be positive and finite");
            const scalar old = rhoCell_[u] > 0.0 ? rhoCell_[u] : 1.0;
            flashCell(c, Tc, p);
            const scalar rel = std::fabs(rhoCell_[u] - old) / old;
            if (rel > tol) ++moved;
            if (rel > maxRel) maxRel = rel;
            // 5.482: isothermal density slope from the same flash, central
            // difference at p*(1 +/- 1e-6) on the declared phase. A flank that
            // leaves the phase (or fails to converge) falls back to the side
            // that answered; both gone is a refusal, not a zero slope.
            const scalar dp = std::max(1.0, std::fabs(p)) * 1.0e-6;
            const scalar rp = densityAt(Tc, p + dp);
            const scalar rm = densityAt(Tc, p - dp);
            const scalar rho0 = rhoCell_[u];
            scalar slope = 0.0;
            const bool okP = std::isfinite(rp);
            const bool okM = std::isfinite(rm);
            if (okP && okM)
                slope = (rp - rm) / (2.0 * dp);
            else if (okP)
                slope = (rp - rho0) / dp;
            else if (okM)
                slope = (rho0 - rm) / dp;
            else
                cfFatal("properties: the EOS density derivative at cell "
                        + std::to_string(c) + " (T " + std::to_string(Tc)
                        + " K, p " + std::to_string(p) + " Pa) cannot be"
                          " priced: neither the p+dp nor the p-dp flash"
                          " answered for the declared phase");
            if (!std::isfinite(slope) || slope < 0.0)
                cfFatal("properties: the EOS gives d(rho)/dp = "
                        + std::to_string(slope) + " kg/(m3 Pa) at cell "
                        + std::to_string(c) + " (T " + std::to_string(Tc)
                        + " K, p " + std::to_string(p) + " Pa); the pressure"
                          " equation needs a finite non-negative isothermal"
                          " density slope (a compression must not lighten the"
                          " fluid)");
            drhoDpCell_[u] = slope;
        }
        densityMoved_ = moved;
        densityMaxRel_ = maxRel;
        return moved;
    }
    const Field<scalar>& drhoDpCell() const override { return drhoDpCell_; }
    label densityMovedCount() const { return densityMoved_; }
    scalar densityMaxRelativeChange() const { return densityMaxRel_; }
    std::string densityName() const override { return "liveFlashEos"; }

    /// Cells whose last update() moved by more than the tolerance, and the worst
    /// relative change -- the reading that tells a user whether the constant-nu
    /// assumption this case replaces was ever safe.
    label changedCells() const { return changed_; }
    scalar maxRelativeChange() const { return maxRel_; }

    /// Densities of both phases at the declared state, for the log line the
    /// checker reads against `chflow-pvt`.
    void stateReading(scalar& rhoL, scalar& muL, scalar& rhoV, scalar& muV,
                      scalar& beta, bool& singlePhase) const
    {
        rhoL = lastRhoL_;
        muL = lastMuL_;
        rhoV = lastRhoV_;
        muV = lastMuV_;
        beta = lastBeta_;
        singlePhase = lastSingle_;
    }

private:
    /// 5.482: declared-phase density at (T, p) from the library flash, or NaN
    /// when the flank state is not the declared phase / did not converge. Used
    /// only for the derivative; leaves every stored cell field untouched.
    scalar densityAt(scalar T, scalar pPa) const
    {
        const cf::pvt::FlowPhaseProperties fp =
            cf::pvt::flowPhaseProperties(feed_, T, pPa, controls_, declaredVc_);
        if (!fp.converged) return std::numeric_limits<scalar>::quiet_NaN();
        if (fp.singlePhase)
        {
            if (vapour_ && !(fp.beta > 0.0)) return std::numeric_limits<scalar>::quiet_NaN();
            if (!vapour_ && fp.beta >= 1.0) return std::numeric_limits<scalar>::quiet_NaN();
        }
        const scalar r = vapour_ ? fp.rhoV : fp.rhoL;
        return (r > 0.0 && std::isfinite(r)) ? r : std::numeric_limits<scalar>::quiet_NaN();
    }

    /// One call into `cf_pvt`, one set of numbers. The library function is the
    /// same one a 1D case reaches, so the phase densities and viscosities this
    /// mesh is built on cannot drift from what `chflow-pvt` reports for the same
    /// composition, temperature and pressure.
    void flashCell(label c, scalar T, scalar pPa)
    {
        const cf::pvt::FlowPhaseProperties fp =
            cf::pvt::flowPhaseProperties(feed_, T, pPa, controls_, declaredVc_);
        lastRhoL_ = fp.rhoL;
        lastRhoV_ = fp.rhoV;
        lastMuL_ = fp.muL;
        lastMuV_ = fp.muV;
        lastBeta_ = fp.beta;
        lastSingle_ = fp.singlePhase;
        if (!fp.converged)
        {
            cfFatal("properties: the flash at T " + std::to_string(T) + " K, p "
                    + std::to_string(pPa) + " Pa did not converge (" + fp.message
                    + ") -- refusing to run a case on a state the fluid model"
                      " cannot answer");
        }
        // A one-phase state reports the same density on both lines (tpFlash
        // assigns the surviving root to each side), so `rho > 0` alone would let a
        // case model gas flow through a liquid. Ask for the phase that is not
        // there and the answer is a refusal that names the phase fraction.
        if (fp.singlePhase)
        {
            if (vapour_ && !(fp.beta > 0.0))
                cfFatal("properties: the state is single-phase LIQUID (beta "
                        + std::to_string(fp.beta) + "), so there is no vapour to take"
                          " properties from; model the liquid or move the state");
            if (!vapour_ && fp.beta >= 1.0)
                cfFatal("properties: the state is single-phase VAPOUR (beta "
                        + std::to_string(fp.beta) + "), so there is no liquid to take"
                          " properties from; model the vapour or move the state");
        }
        const scalar rho = vapour_ ? fp.rhoV : fp.rhoL;
        const scalar mu = vapour_ ? fp.muV : fp.muL;
        if (!(rho > 0.0))
        {
            cfFatal(std::string("properties: the requested phase '")
                    + (vapour_ ? "vapour" : "liquid") + "' has no density at T "
                    + std::to_string(T) + " K, p " + std::to_string(pPa)
                    + " Pa: this state is " + (vapour_ ? "not vapour-bearing" : "all vapour")
                    + ". Declare the phase the fluid is actually in, or move the"
                      " state; the kernel will not run on a zero-density fluid");
        }
        const std::size_t u = static_cast<std::size_t>(c);
        rhoCell_[u] = rho;
        // kinematicViscosity is the guard, not a division: a correlation that
        // returns mu = 0 here means the state is outside its range.
        nuCell_[u] = cf::pvt::kinematicViscosity(mu, rho,
                                                 vapour_ ? "vapour" : "liquid");
    }

public:
    /// Critical volumes (m3/mol, feed order); empty keeps the PR-Zc estimate,
    /// exactly as `chflow-pvt` does when the case declares none.
    void setCriticalVolumes(const std::vector<scalar>& vc) { declaredVc_ = vc; }
    scalar lastBeta() const { return lastBeta_; }

    /// 5.480 (PVT3D): turn on the thermodynamic arm of the same provider. The
    /// state at the declared (T, p) is computed at once so a declaration that
    /// cannot be priced fails at load rather than at the first sweep.
    void enableThermo(const PvtThermoConfig& cfg)
    {
        thermo_ = cfg;
        em_.cpA = cfg.cpA;
        em_.cpB = cfg.cpB;
        hasThermo_ = true;
        (void)refreshFluidState(T_);
    }
    bool hasThermo() const { return hasThermo_; }
    const PvtThermoConfig& thermoConfig() const { return thermo_; }

    /// IEnergyFluid: the state last answered (at load: the declared state).
    EnergyFluidState fluidState() const override
    {
        if (!hasThermo_)
            cfFatal("properties: the case declared no thermo{} block, so the"
                    " provider has no heat-transport state to report");
        return energyState_;
    }
    /// Re-ask the library at T [K] and the declared reference pressure:
    /// rho/mu of the declared phase, cp from the TP-flash enthalpy derivative,
    /// kappa from the declared closure, beta from the flashed density slope.
    /// Returns true when any published number changed.
    bool refreshFluidState(scalar T) override
    {
        if (!hasThermo_)
            cfFatal("properties: refreshFluidState called with no thermo{} block");
        const scalar p = pRefPa_;
        scalar rho = 0.0, mu = 0.0, M = 0.0;
        phaseAt(T, p, rho, mu, M);
        // The library's heat capacity is molar (J/mol/K); the energy equation
        // and both conductivity closures take the mass-basis cp [J/(kg K)].
        const scalar cpMolar = cf::pvt::mixtureHeatCapacity(feed_, T, p, em_,
                                                           thermo_.step, controls_);
        const scalar Mfeed = feed_.molarMass();
        if (!(Mfeed > 0.0))
            cfFatal("properties: thermo needs a positive feed molar mass");
        const scalar cp = cpMolar / Mfeed;
        scalar kappa = 0.0;
        if (thermo_.conductivity == "prandtl")
        {
            kappa = cf::pvt::thermalConductivityFromPr(mu, cp, thermo_.prandtl);
        }
        else if (thermo_.conductivity == "eucken")
        {
            kappa = cf::pvt::euckenThermalConductivity(mu, cp, M);
        }
        else
        {
            cfFatal("properties: thermo conductivity '" + thermo_.conductivity
                    + "' is not implemented (prandtl or eucken)");
        }
        const scalar h = thermo_.step;
        scalar rhoP = 0.0, muP = 0.0, MP = 0.0, rhoM = 0.0, muM = 0.0, MM = 0.0;
        phaseAt(T + h, p, rhoP, muP, MP);
        phaseAt(T - h, p, rhoM, muM, MM);
        const scalar beta = -(rhoP - rhoM) / (2.0 * h * rho);
        if (!std::isfinite(cp) || !(cp > 0.0) || !std::isfinite(kappa)
            || !(kappa > 0.0) || !std::isfinite(beta))
            cfFatal("properties: thermo at T " + std::to_string(T) + " K, p "
                    + std::to_string(p) + " Pa is not a physical state (cp "
                    + std::to_string(cp) + ", kappa " + std::to_string(kappa)
                    + ", beta " + std::to_string(beta) + ")");
        EnergyFluidState s;
        s.rho = rho;
        s.mu = mu;
        s.cp = cp;
        s.kappa = kappa;
        s.beta = beta;
        s.T = T;
        const bool moved = !(s.rho == energyState_.rho && s.mu == energyState_.mu
                             && s.cp == energyState_.cp
                             && s.kappa == energyState_.kappa
                             && s.beta == energyState_.beta
                             && s.T == energyState_.T);
        energyState_ = s;
        lastEnergyT_ = T;
        return moved;
    }
    std::string fluidName() const override { return "liveFlashThermo"; }
    scalar lastEnergyTemperature() const { return lastEnergyT_; }

    /// 5.668 (PVT3D-VD): the per-cell flashed density the variable-density
    /// buoyancy reads. Available whenever the provider carries a cell density
    /// (the momentum side already fills rhoCell_); the energy side refreshes it
    /// at the thermal field through refreshDensityField below.
    const Field<scalar>* densityField() const override { return &rhoCell_; }

    /// 5.668: re-flash every cell at its own temperature [K] and the declared
    /// reference pressure, so the buoyancy sees rho(T_cell) rather than a single
    /// mean-temperature state. Returns true when any cell density moved. Each
    /// flash carries the same convergence / phase-presence refusals flashCell
    /// has always thrown.
    bool refreshDensityField(const Field<scalar>& T) override
    {
        if (static_cast<label>(T.size()) != static_cast<label>(rhoCell_.size()))
            cfFatal("properties: refreshDensityField temperature size does not"
                    " match the cell density");
        bool moved = false;
        for (std::size_t u = 0; u < rhoCell_.size(); ++u)
        {
            const scalar old = rhoCell_[u];
            flashCell(static_cast<label>(u), T[u], pRefPa_);
            if (!(rhoCell_[u] == old)) moved = true;
        }
        return moved;
    }


private:
    /// The declared phase at (T, p) with the same convergence / phase-presence
    /// refusals the momentum refresh has always thrown, plus its molar mass.
    void phaseAt(scalar T, scalar pPa, scalar& rho, scalar& mu, scalar& M) const
    {
        const cf::pvt::FlowPhaseProperties fp =
            cf::pvt::flowPhaseProperties(feed_, T, pPa, controls_, declaredVc_);
        if (!fp.converged)
        {
            cfFatal("properties: the flash at T " + std::to_string(T) + " K, p "
                    + std::to_string(pPa) + " Pa did not converge (" + fp.message
                    + ") -- refusing to run a case on a state the fluid model"
                      " cannot answer");
        }
        if (fp.singlePhase)
        {
            if (vapour_ && !(fp.beta > 0.0))
                cfFatal("properties: the state is single-phase LIQUID (beta "
                        + std::to_string(fp.beta) + "), so there is no vapour to take"
                          " properties from; model the liquid or move the state");
            if (!vapour_ && fp.beta >= 1.0)
                cfFatal("properties: the state is single-phase VAPOUR (beta "
                        + std::to_string(fp.beta) + "), so there is no liquid to take"
                          " properties from; model the vapour or move the state");
        }
        rho = vapour_ ? fp.rhoV : fp.rhoL;
        mu = vapour_ ? fp.muV : fp.muL;
        M = vapour_ ? fp.molarMassV : fp.molarMassL;
        if (!(rho > 0.0))
        {
            cfFatal(std::string("properties: the requested phase '")
                    + (vapour_ ? "vapour" : "liquid") + "' has no density at T "
                    + std::to_string(T) + " K, p " + std::to_string(pPa)
                    + " Pa: this state is " + (vapour_ ? "not vapour-bearing" : "all vapour")
                    + ". Declare the phase the fluid is actually in, or move the"
                      " state; the kernel will not run on a zero-density fluid");
        }
    }

    label nCells_ = 0;
    cf::pvt::Mixture feed_;
    scalar T_ = 0.0;
    scalar pRefPa_ = 0.0;
    bool vapour_ = false;
    cf::pvt::FlashControls controls_;
    bool perCell_ = false;
    Field<scalar> nuCell_;
    Field<scalar> rhoCell_;
    Field<scalar> drhoDpCell_;

    std::vector<scalar> declaredVc_;

    bool hasThermo_ = false;
    PvtThermoConfig thermo_;
    cf::pvt::EnthalpyModel em_;
    EnergyFluidState energyState_;
    scalar lastEnergyT_ = 0.0;

    label changed_ = 0;
    scalar maxRel_ = 0.0;
    label densityMoved_ = 0;
    scalar densityMaxRel_ = 0.0;
    scalar lastRhoL_ = 0.0, lastMuL_ = 0.0, lastRhoV_ = 0.0, lastMuV_ = 0.0;
    scalar lastBeta_ = 0.0;
    bool lastSingle_ = false;
};

/// Read the case-level `properties { ... }` block, or return null when the case
/// declares none (every existing case, therefore every existing number).
///
///   properties
///   {
///       model         liveFlash;        // liveFlash | constant
///       composition   { methane 0.5; propane 0.5; };
///       temperature   300.0;            // K
///       pressure      4.0e6;            // Pa, the thermodynamic reference
///       phase         liquid;           // liquid | vapour
///       criticalVolumes (...);          // optional, m3/mol, feed order
///       perCell       yes;              // optional: flash every cell
///       nu            1.0e-5;           // model constant only
///       rho           1000.0;           // model constant only
///   }
std::unique_ptr<IProperties> loadProperties(const Dictionary& caseDict, label nCells);

/// 5.415 (W3): whether the `properties { ... }` block asks for the ONLINE loop
/// -- the provider re-asked about the state each sweep/step has reached instead
/// of once after the solve. Declared as `online yes | no` inside the block;
/// absent, a declared properties block is online, because a fluid model that
/// never hears about the flow it is serving is the gap this increment closes.
/// A case with no properties block has nothing to be online about.
bool propertiesOnline(const Dictionary& caseDict);

/// The log line both apps print, so the checker needs one parser:
///   properties: model liveFlash cells N rho lo .. hi nu lo .. hi
///               state T p beta rhoL rhoV muL muV
std::string propertiesReading(const IProperties& props, label cellsUpdated);

/// 5.480 (PVT3D): whether the provider carries the thermodynamic closure, and
/// its reading line printed beside the momentum line (a separate line, so a
/// case without `thermo{}` keeps every existing log byte for byte):
///   properties: thermo model liveFlashThermo T .. rho .. mu .. cp .. kappa ..
///               beta .. updates N moved M Tmean ..
bool propertiesHasThermo(const IProperties& props);
std::string propertiesThermoReading(const IProperties& props, long updates, long moved);

} // namespace cf
