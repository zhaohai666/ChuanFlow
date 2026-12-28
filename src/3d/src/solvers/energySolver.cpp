#include "cf/fvm/EnergySolver.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/turbulence/WallFunction.h"

namespace cf
{

namespace
{

int axisIndex(const std::string& axis)
{
    if (axis == "x") return 0;
    if (axis == "y") return 1;
    if (axis == "z") return 2;
    cfFatal("energy: initialAxis must be x, y or z");
}

bool finiteAll(const EnergyProps& p)
{
    if (!std::isfinite(p.rho) || !std::isfinite(p.cp) || !std::isfinite(p.kappa)) return false;
    if (!std::isfinite(p.turbulentPrandtl) || !std::isfinite(p.volumetricSource)) return false;
    if (!std::isfinite(p.beta) || !std::isfinite(p.tRef) || !std::isfinite(p.relaxation)) return false;
    if (!std::isfinite(p.initialT) || !std::isfinite(p.initialAmplitude)) return false;
    return std::isfinite(p.gravity.x) && std::isfinite(p.gravity.y) && std::isfinite(p.gravity.z);
}

} // namespace

EnergyProps EnergyProps::fromCase(const Dictionary& caseDict)
{
    if (!caseDict.has("energy")) cfFatal("energy: case has no energy{} block");
    const Dictionary& e = caseDict.getDict("energy");

    EnergyProps p;
    p.rho = e.getScalarOr("rho", p.rho);
    p.cp = e.getScalarOr("cp", p.cp);
    p.kappa = e.getScalarOr("kappa", p.kappa);
    p.turbulentPrandtl = e.getScalarOr("turbulentPrandtl", p.turbulentPrandtl);
    p.volumetricSource = e.getScalarOr("volumetricSource", p.volumetricSource);
    p.viscousDissipation = e.has("viscousDissipation") ? e.getBool("viscousDissipation") : false;
    p.turbulentDissipation =
        e.has("turbulentDissipation") ? e.getBool("turbulentDissipation") : false;
    p.beta = e.getScalarOr("expansion", p.beta);
    p.tRef = e.getScalarOr("referenceT", p.tRef);
    if (e.has("gravity"))
    {
        const auto g = e.getScalarList("gravity");
        p.gravity = Vector{g[0], g[1], g[2]};
    }
    p.relaxation = e.getScalarOr("relaxation", p.relaxation);
    p.variableDensityBuoyancy =
        e.has("variableDensityBuoyancy") ? e.getBool("variableDensityBuoyancy") : false;
    p.rhoRef = e.getScalarOr("referenceRho", p.rhoRef);
    p.initialT = e.getScalarOr("initialT", p.initialT);
    p.initialMode = e.has("initialMode") ? e.getInt("initialMode") : 0;
    p.initialAmplitude = e.getScalarOr("initialAmplitude", p.initialAmplitude);
    p.initialAxis = e.getWordOr("initialAxis", p.initialAxis);
    if (e.has("phaseChange")) p.phase = EnergyProps::PhaseChange::fromCase(e.getDict("phaseChange"));
    p.validate();
    return p;
}

EnergyProps::PhaseChange EnergyProps::PhaseChange::fromCase(const Dictionary& d)
{
    PhaseChange p;
    p.enabled = true;
    p.latent = d.getScalarOr("latentHeat", p.latent);
    p.Tsolidus = d.getScalarOr("solidusT", p.Tsolidus);
    p.Tliquidus = d.getScalarOr("liquidusT", p.Tliquidus);
    p.mushyConstant = d.getScalarOr("mushyConstant", p.mushyConstant);
    p.mushyEpsilon = d.getScalarOr("mushyEpsilon", p.mushyEpsilon);
    p.validate();
    return p;
}

void EnergyProps::PhaseChange::validate() const
{
    if (!enabled) return;
    if (!(latent > 0)) cfFatal("energy phaseChange: latentHeat must be positive");
    if (!(Tliquidus > Tsolidus))
        cfFatal("energy phaseChange: liquidusT must exceed solidusT (the apparent "
                "capacity needs a mushy interval; take it narrow for near-isothermal)");
    if (!(mushyConstant > 0)) cfFatal("energy phaseChange: mushyConstant must be positive");
    if (!(mushyEpsilon > 0)) cfFatal("energy phaseChange: mushyEpsilon must be positive");
}

void EnergyProps::validate() const
{
    if (!finiteAll(*this)) cfFatal("energy: non-finite property");
    if (!(rho > 0) || !(cp > 0) || !(kappa > 0))
        cfFatal("energy: rho, cp and kappa must be positive");
    if (!(turbulentPrandtl > 0))
        cfFatal("energy: turbulentPrandtl must be positive");
    if (!(relaxation > 0 && relaxation <= 1))
        cfFatal("energy: relaxation must be in (0, 1]");
    if (initialMode < 0) cfFatal("energy: negative initialMode");
    if (variableDensityBuoyancy)
    {
        if (!(rhoRef > 0) || !std::isfinite(rhoRef))
            cfFatal("energy: variableDensityBuoyancy needs a positive referenceRho");
        if (!(mag2(gravity) > 0))
            cfFatal("energy: variableDensityBuoyancy needs a non-zero gravity");
    }
    phase.validate();
}

EnergyModel::EnergyModel(const polyMesh& mesh, const surfaceScalarField& phi,
                         const Schemes& schemes, const EnergyProps& props, scalar nu,
                         const Field<scalar>* nut, const Field<scalar>* strainRate,
                         const Field<scalar>* turbDiss, const EnergyWallLayer* wallLayer,
                         IEnergyFluid* fluid, bool fluidOnline)
    : mesh_(mesh), phi_(phi), schemes_(schemes), props_(props), nu_(nu), nut_(nut),
      strainRate_(strainRate), eps_(turbDiss), t_(mesh, "T", props.initialT),
      buoyancy_(static_cast<std::size_t>(mesh.nCells()), Vector::zero()),
      fl_(static_cast<std::size_t>(mesh.nCells()), 0.0)
{
    if (static_cast<label>(phi_.values().size()) != mesh_.nFaces())
        cfFatal("energy: flux size does not match the mesh");
    if (nut_ && static_cast<label>(nut_->size()) != mesh_.nCells())
        cfFatal("energy: eddy viscosity size does not match the mesh");
    if (strainRate_ && static_cast<label>(strainRate_->size()) != mesh_.nCells())
        cfFatal("energy: strain rate size does not match the mesh");
    if (props_.viscousDissipation && !strainRate_)
        cfFatal("energy: viscousDissipation needs the strain rate the turbulence "
                "layer evaluates; add turbulence { model laminar; }");
    if (eps_ && static_cast<label>(eps_->size()) != mesh_.nCells())
        cfFatal("energy: turbulent dissipation size does not match the mesh");
    if (props_.turbulentDissipation && !eps_)
        cfFatal("energy: turbulentDissipation needs the dissipation rate the "
                "turbulence layer evaluates; add turbulence { model kEpsilon; }");
    if (wallLayer) wallLayer_ = *wallLayer;
    fluid_ = fluid;
    fluidOnline_ = fluidOnline;
    if (fluid_) applyFluidState();

    if (props_.variableDensityBuoyancy)
    {
        if (!fluid_ || !fluid_->densityField())
            cfFatal("energy: variableDensityBuoyancy needs a fluid provider with a"
                    " per-cell density (densityField); attach a unified PVT state"
                    " flashed per cell, or use the Boussinesq expansion");
    }
    hasBuoyancy_ = (props_.beta != 0 || props_.variableDensityBuoyancy)
                   && mag2(props_.gravity) > 0;
    refreshBuoyancy();
    refreshLiquidFraction();
}

void EnergyModel::applyFluidState()
{
    const EnergyFluidState s = fluid_->fluidState();
    if (!std::isfinite(s.rho) || !std::isfinite(s.cp) || !std::isfinite(s.kappa)
        || !std::isfinite(s.beta) || !(s.rho > 0.0) || !(s.cp > 0.0)
        || !(s.kappa > 0.0))
        cfFatal("energy: the fluid provider '" + fluid_->fluidName()
                + "' returned a non-positive rho/cp/kappa or non-finite expansion"
                  " at T " + std::to_string(s.T) + " K; the energy equation"
                  " cannot be assembled on it");
    props_.rho = s.rho;
    props_.cp = s.cp;
    props_.kappa = s.kappa;
    props_.beta = s.beta;
    fluidState_ = s;
    hasBuoyancy_ = (props_.beta != 0 || props_.variableDensityBuoyancy)
                   && mag2(props_.gravity) > 0;
}

scalar EnergyModel::meanTemperature() const
{
    const auto& vol = mesh_.cellVolumes();
    const auto& t = t_.internalField();
    scalar sumV = 0.0, sumVT = 0.0;
    for (std::size_t u = 0; u < t.size(); ++u)
    {
        sumV += vol[u];
        sumVT += vol[u] * t[u];
    }
    if (!(sumV > 0.0)) cfFatal("energy: the mesh has zero volume");
    return sumVT / sumV;
}

void EnergyModel::initialize()
{
    const auto& cc = mesh_.cellCentres();
    const Vector lo = mesh_.minX();
    const Vector hi = mesh_.maxX();
    const int axis = axisIndex(props_.initialAxis);
    const scalar span = hi[axis] - lo[axis];
    if (props_.initialMode > 0 && !(span > 0))
        cfFatal("energy: initialAxis has no extent");

    auto& t = t_.internalField();
    for (label c = 0; c < mesh_.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        scalar v = props_.initialT;
        if (props_.initialMode > 0)
        {
            const scalar xi = (cc[u][axis] - lo[axis]) / span;
            v += props_.initialAmplitude * std::cos(props_.initialMode * M_PI * xi);
        }
        t[u] = v;
    }
    refreshBuoyancy();
}

Field<scalar> EnergyModel::alphaCell() const
{
    Field<scalar> a(static_cast<std::size_t>(mesh_.nCells()), props_.alphaMolecular());
    if (nut_)
    {
        const scalar invPr = 1.0 / props_.turbulentPrandtl;
        for (std::size_t u = 0; u < a.size(); ++u) a[u] += (*nut_)[u] * invPr;
    }
    return a;
}

Field<scalar> EnergyModel::sourceRate() const
{
    const std::size_t n = static_cast<std::size_t>(mesh_.nCells());
    Field<scalar> s(n, props_.volumetricSource / (props_.rho * props_.cp));
    if (props_.viscousDissipation)
    {
        // molecular stress only: the turbulent part of the effective stress
        // enters through the eps term below
        for (std::size_t u = 0; u < n; ++u)
        {
            const scalar g = (*strainRate_)[u];
            s[u] += nu_ * g * g / props_.cp;
        }
    }
    if (props_.turbulentDissipation)
    {
        // the cascade's release: eps is the k-equation's destruction, and in a
        // steady state eps = P_k, so molecular + eps is the effective-stress
        // dissipation (nu + nut) |S|^2 the momentum equation drains at
        for (std::size_t u = 0; u < n; ++u) s[u] += (*eps_)[u] / props_.cp;
    }
    return s;
}

Field<scalar> EnergyModel::faceGamma() const
{
    Field<scalar> g = harmonicFaceGamma(mesh_, alphaCell());
    if (!wallLayer_.faces) return g;

    // the wall function only owns faces whose patch prescribes the wall
    // temperature; a heatFlux or adiabatic wall keeps its own flux definition
    bool anyFixedValue = false;
    for (label f : *wallLayer_.faces)
    {
        if (t_.patchBcType(t_.patchIdOfFace(f)) == "fixedValue")
        {
            anyFixedValue = true;
            break;
        }
    }
    if (!anyFixedValue) return g;

    const scalar Pr = nu_ / props_.alphaMolecular();
    if (Pr < 0.5)
        cfFatal("energy: the thermal wall function needs a molecular Prandtl of "
                "at least 0.5 (got " + std::to_string(Pr) +
                "); a liquid-metal temperature law is a separate increment");
    const scalar yT = thermalSublayerYPlus(Pr, props_.turbulentPrandtl);

    for (std::size_t i = 0; i < wallLayer_.faces->size(); ++i)
    {
        const label f = (*wallLayer_.faces)[i];
        if (t_.patchBcType(t_.patchIdOfFace(f)) != "fixedValue") continue;
        const scalar tPlus = thermalTPlus((*wallLayer_.yPlus)[i], Pr,
                                          props_.turbulentPrandtl, yT);
        g[static_cast<std::size_t>(f)] = (*wallLayer_.uTau)[i]
                                       * (*wallLayer_.wallDist)[i] / tPlus;
    }
    return g;
}

void EnergyModel::correctEnergy(scalar dt)
{
    // 5.480 (PVT3D): with a unified PVT state attached, the fluid is asked at
    // the temperature the field has reached before the equation is assembled.
    // Online: one ask per call at the volume-mean temperature; offline: the
    // load-time state is kept, which is what lets a typed twin reproduce it.
    if (fluid_)
    {
        if (fluidOnline_)
        {
            ++fluidUpdates_;
            if (fluid_->refreshFluidState(meanTemperature())) ++fluidMoved_;
        }
        applyFluidState();
    }
    const label nC = mesh_.nCells();
    const auto& vol = mesh_.cellVolumes();
    const Field<scalar> oldT = t_.internalField();
    const Field<scalar> src = sourceRate();

    // F12 enthalpy projection (5.196). The latent heat is carried by the
    // ENTHALPY, not by a linearisation of it:
    //   H/cp = T + (L/cp) f_l(T),  f_l = clamp((T - Ts)/(Tl - Ts), 0, 1)
    // so the temperature equation is first solved on the SENSIBLE capacity
    // (cp V dT/dt, i.e. exactly the pre-5.196 matrix) and the result is read
    // back as an enthalpy increment:
    //   h = H(T_old)/cp + (T_solved - T_old)   (H/cp after the step)
    //   T_new = H^-1(h)
    // The inversion is closed form and monotone:
    //   h <= Ts                 -> T = h                (solid)
    //   h >= Tl + L/cp          -> T = h - L/cp         (liquid)
    //   in between              -> T = (h + (L/cp) Ts/dT) / (1 + (L/cp)/dT)
    // This is the Voller-Prakash statement applied exactly instead of
    // linearised, so a cell that starts OUTSIDE the interval and lands INSIDE
    // it (or crosses the whole interval in one step) pays its latent heat;
    // the old apparent-capacity diagonal only knew the cells whose old
    // temperature was already inside, and its one-shot fix only knew a FULL
    // crossing. Every case either lands here monotone, with no iteration to
    // oscillate (a Newton step on the clipped f_l does: it bounces between
    // the solid and liquid branches forever).
    fvMatrix eqn(mesh_, viewOf(t_), "TEqn");
    eqn.schemes() = schemes_;
    // the matrix' own relaxation would blend against its zero initial guess;
    // the steady blend below is against the field the equation started from
    eqn.schemes().relaxation = 1.0;
    if (dt > 0)
    {
        // 5.412 (T12): ddt schemes { ddt backward; } or the per-field exception
        // ddtExceptions { T backward; } buys the quadratic derivative once the
        // solver has two levels; every other word keeps the step this equation
        // has always taken.
        const bool quad = fvm::ddtScheme(eqn, oldT, dt, schemes_, "T",
                                         tHist_.hist(), "energy");
        tHist_.roll(oldT, dt, quad);
    }
    fvm::div(eqn, phi_.values(), schemes_.div);
    fvm::laplacianFace(eqn, faceGamma(), schemes_.laplacian, -1);
    for (label c = 0; c < nC; ++c)
    {
        eqn.addRhs(c, 0, vol[static_cast<std::size_t>(c)] * src[static_cast<std::size_t>(c)]);
    }
    const SolverReport rep = eqn.solve(fvMatrix::Controls{linearTol, linearMaxIter, 2, "", nullptr});
    if (!rep.converged)
    {
        log::warn("energy: temperature solve did not converge (", rep.iterations,
                  " iters, residual ", rep.finalResidual, ")");
    }

    Field<scalar> x = eqn.solution()[0];
    if (props_.phase.enabled && dt > 0)
    {
        const scalar ts = props_.phase.Tsolidus;
        const scalar tl = props_.phase.Tliquidus;
        const scalar dT = tl - ts;
        const scalar lc = props_.phase.latent / props_.cp; // K per unit f_l
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            // H/cp before the step, not T: a cell already inside the mushy
            // zone starts at T + (L/cp) f_l(T), so using T alone would cool
            // every such cell by its own latent content on the first step
            const scalar fl0 = std::min(std::max((oldT[u] - ts) / dT, 0.0), 1.0);
            const scalar h = oldT[u] + lc * fl0 + (x[u] - oldT[u]);
            if (h <= ts) x[u] = h;
            else if (h >= tl + lc) x[u] = h - lc;
            else x[u] = (h + lc * ts / dT) / (1.0 + lc / dT);
        }
    }
    const Field<scalar>& xDone = x;
    auto& t = t_.internalField();
    if (dt > 0)
    {
        // implicit Euler: the step is the solution, no relaxation
        t = xDone;
    }
    else
    {
        const scalar rl = props_.relaxation;
        for (std::size_t u = 0; u < t.size(); ++u) t[u] = oldT[u] + rl * (x[u] - oldT[u]);
    }
    refreshBuoyancy();
    refreshLiquidFraction();
}

void EnergyModel::refreshLiquidFraction()
{
    if (!props_.phase.enabled) return;
    const auto& t = t_.internalField();
    const scalar ts = props_.phase.Tsolidus;
    const scalar tl = props_.phase.Tliquidus;
    for (std::size_t u = 0; u < fl_.size(); ++u)
    {
        fl_[u] = std::min(std::max((t[u] - ts) / (tl - ts), 0.0), 1.0);
    }
}

scalar EnergyModel::totalEnthalpy() const
{
    const auto& vol = mesh_.cellVolumes();
    const auto& t = t_.internalField();
    scalar h = 0;
    for (std::size_t u = 0; u < fl_.size(); ++u)
    {
        h += vol[u] * props_.rho * (props_.cp * (t[u] - props_.tRef)
                                    + props_.phase.latent * fl_[u]);
    }
    return h;
}

const Field<Vector>* EnergyModel::buoyancyForce() const
{
    return hasBuoyancy_ ? &buoyancy_ : nullptr;
}

void EnergyModel::refreshBuoyancy()
{
    if (!hasBuoyancy_) return;
    const auto& t = t_.internalField();
    if (props_.variableDensityBuoyancy)
    {
        // 5.668 (PVT3D-VD): depart the Boussinesq linearisation. Re-flash the
        // provider's density at each cell's own temperature, then force with the
        // full density deviation (rho_cell - rhoRef)/rhoRef * gravity. For a
        // linear rho(T) = rhoRef (1 - beta (T - tRef)) this reproduces
        // -beta (T - tRef) gravity to round-off; for a nonlinear rho(T) it keeps
        // the curvature the Boussinesq deviation drops.
        fluid_->refreshDensityField(t);
        const Field<scalar>& rho = *fluid_->densityField();
        if (static_cast<label>(rho.size()) != mesh_.nCells())
            cfFatal("energy: variableDensityBuoyancy density field size mismatch");
        for (std::size_t u = 0; u < buoyancy_.size(); ++u)
            buoyancy_[u] = ((rho[u] - props_.rhoRef) / props_.rhoRef) * props_.gravity;
        return;
    }
    for (std::size_t u = 0; u < buoyancy_.size(); ++u)
    {
        buoyancy_[u] = -props_.beta * (t[u] - props_.tRef) * props_.gravity;
    }
}

scalar EnergyModel::patchHeatRate(label patch) const
{
    const std::size_t np = static_cast<std::size_t>(patch);
    if (patch < 0 || patch >= mesh_.nPatches())
        cfFatal("energy: no such patch for the heat rate");
    const Field<scalar> gamma = faceGamma();
    const auto& sf = mesh_.faceSf();
    const auto& d = mesh_.deltaCoeffVec();
    const auto& patches = mesh_.patches();
    const auto& t = t_.internalField();

    scalar rate = 0;
    for (label f = patches[np].start; f < patches[np].start + patches[np].size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar d2 = dot(d[u], d[u]);
        if (d2 <= 0) continue;
        const scalar coef = gamma[u] * dot(sf[u], d[u]) / d2;
        scalar c = 0, k = 0;
        t_.linearise(f, c, k);
        const scalar tp = t[static_cast<std::size_t>(mesh_.owner()[u])];
        // heat entering the fluid = rho cp * the diffusive flux the equation
        // carries, so a fixedGradient face reports its prescribed flux exactly
        rate += coef * (c * tp + k - tp);
    }
    return rate * props_.rho * props_.cp;
}

scalar EnergyModel::volumetricHeatRate() const
{
    const Field<scalar> src = sourceRate();
    const auto& vol = mesh_.cellVolumes();
    scalar rate = 0;
    for (std::size_t u = 0; u < src.size(); ++u) rate += vol[u] * src[u];
    return rate * props_.rho * props_.cp;
}

scalar EnergyModel::netEnthalpyRate() const
{
    const auto& ph = phi_.values();
    scalar out = 0;
    for (label f = mesh_.nInternalFaces(); f < mesh_.nFaces(); ++f)
    {
        out += ph[static_cast<std::size_t>(f)] * t_.faceValue(f);
    }
    return out * props_.rho * props_.cp;
}

EnergyModel::ThermalWallReport EnergyModel::wallLayerReport(label patch) const
{
    ThermalWallReport rep;
    if (patch < 0 || patch >= mesh_.nPatches() || !wallLayer_.faces) return rep;

    const auto& sf = mesh_.faceSf();
    const auto& patches = mesh_.patches();
    const auto& t = t_.internalField();
    const scalar Pr = nu_ / props_.alphaMolecular();
    const scalar yT = thermalSublayerYPlus(Pr, props_.turbulentPrandtl);

    scalar area = 0;
    for (std::size_t i = 0; i < wallLayer_.faces->size(); ++i)
    {
        const label f = (*wallLayer_.faces)[i];
        const std::size_t u = static_cast<std::size_t>(f);
        if (f < patches[static_cast<std::size_t>(patch)].start
            || f >= patches[static_cast<std::size_t>(patch)].start
                       + patches[static_cast<std::size_t>(patch)].size)
            continue;
        if (t_.patchBcType(patch) != "fixedValue") continue;
        const scalar a = mag(sf[u]);
        const scalar tPlus = thermalTPlus((*wallLayer_.yPlus)[i], Pr,
                                          props_.turbulentPrandtl, yT);
        rep.uTau += a * (*wallLayer_.uTau)[i];
        rep.yPlus += a * (*wallLayer_.yPlus)[i];
        rep.tPlus += a * tPlus;
        const scalar tw = t_.patchValue(patch);
        const scalar tp = t[static_cast<std::size_t>(mesh_.owner()[u])];
        // q = rho cp u_tau (T_w - T_p)/T+ into the fluid, per the same law the
        // face diffusivity came from
        rep.heatRate += props_.rho * props_.cp * (*wallLayer_.uTau)[i] / tPlus
                      * (tw - tp) * a;
        area += a;
    }
    if (area > 0)
    {
        rep.uTau /= area;
        rep.yPlus /= area;
        rep.tPlus /= area;
        rep.active = true;
    }
    return rep;
}

} // namespace cf
