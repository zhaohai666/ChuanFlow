#pragma once

#include "cf/common/Error.h"
#include "cf/fvm/Properties.h"

#include "cf/pvt/Components.h"
#include "cf/pvt/FlowProperties.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace cf
{

class Dictionary;
class polyMesh;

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
class PvtProperties : public IProperties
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
          rhoCell_(static_cast<std::size_t>(nCells), 0.0)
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


private:
    label nCells_ = 0;
    cf::pvt::Mixture feed_;
    scalar T_ = 0.0;
    scalar pRefPa_ = 0.0;
    bool vapour_ = false;
    cf::pvt::FlashControls controls_;
    bool perCell_ = false;
    Field<scalar> nuCell_;
    Field<scalar> rhoCell_;

    std::vector<scalar> declaredVc_;

    label changed_ = 0;
    scalar maxRel_ = 0.0;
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

} // namespace cf
