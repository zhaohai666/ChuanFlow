#include "cf/multiphase/VofPhaseChange.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/FvMatrix.h"

namespace cf::vof
{

NucleateBoilingResult nucleateBoiling(const PhaseChangeModel& model)
{
    const NucleateBoilingModel& nb = model.nucleation;
    if (!nb.enabled)
        cfFatal("vof: nucleateBoiling needs an enabled nucleation model");
    if (!(model.latentHeat > 0) || !std::isfinite(model.latentHeat))
        cfFatal("vof: nucleation latentHeat must be finite and positive");
    if (!(model.Tsat > 0) || !std::isfinite(model.Tsat))
        cfFatal("vof: nucleation Tsat must be finite and positive");
    if (!(model.rhoLiquid > 0) || !std::isfinite(model.rhoLiquid))
        cfFatal("vof: nucleation rhoLiquid must be finite and positive");
    if (!(model.rhoVapour > 0) || !std::isfinite(model.rhoVapour))
        cfFatal("vof: nucleation rhoVapour must be finite and positive");
    if (!(model.rhoLiquid > model.rhoVapour))
        cfFatal("vof: nucleation needs rhoLiquid > rhoVapour");
    if (!(nb.wallSuperheat > 0) || !std::isfinite(nb.wallSuperheat))
        cfFatal("vof: nucleation wallSuperheat must be finite and positive");
    if (!(nb.contactAngle > 0 && nb.contactAngle < 180)
        || !std::isfinite(nb.contactAngle))
        cfFatal("vof: nucleation contactAngle must be in (0,180) degrees");
    if (!(nb.cavityRadius > 0) || !std::isfinite(nb.cavityRadius))
        cfFatal("vof: nucleation cavityRadius must be finite and positive");
    if (!(nb.siteDensity > 0) || !std::isfinite(nb.siteDensity))
        cfFatal("vof: nucleation siteDensity must be finite and positive");
    if (!(nb.thermalBoundaryLayer > 0) || !std::isfinite(nb.thermalBoundaryLayer))
        cfFatal("vof: nucleation thermalBoundaryLayer must be finite and positive");
    if (!(nb.surfaceTension > 0) || !std::isfinite(nb.surfaceTension))
        cfFatal("vof: nucleation surfaceTension must be finite and positive");
    if (!(nb.gravity > 0) || !std::isfinite(nb.gravity))
        cfFatal("vof: nucleation gravity must be finite and positive");

    const scalar pi = 3.14159265358979323846;
    const scalar theta = nb.contactAngle * pi / 180.0;
    const scalar c1 = 1.0 + std::cos(theta);
    const scalar disc =
        1.0 - 8.0 * nb.surfaceTension * model.Tsat * c1
                  / (nb.wallSuperheat * nb.thermalBoundaryLayer
                     * model.latentHeat * model.rhoVapour);

    NucleateBoilingResult res;
    res.discriminant = disc;
    // Fritz (1935) departure diameter (theta in degrees) and Zuber (1963)
    // departure frequency: f Dd = 0.59 [sigma g (rhoL-rhoV)/rhoL^2]^(1/4).
    const scalar drho = model.rhoLiquid - model.rhoVapour;
    res.departureDiameter = 0.0208 * nb.contactAngle
        * std::sqrt(nb.surfaceTension / (nb.gravity * drho));
    res.departureFrequency = 0.59
        * std::pow(nb.surfaceTension * nb.gravity * drho
                       / (model.rhoLiquid * model.rhoLiquid), 0.25)
        / res.departureDiameter;

    if (disc <= 0.0) return res;
    const scalar root = std::sqrt(disc);
    const scalar pref = nb.thermalBoundaryLayer * std::sin(theta) / (2.0 * c1);
    res.rcMin = pref * (1.0 - root);
    res.rcMax = pref * (1.0 + root);
    res.active = (nb.cavityRadius >= res.rcMin && nb.cavityRadius <= res.rcMax);
    if (!res.active) return res;

    const scalar bubbleVolume = pi * res.departureDiameter
        * res.departureDiameter * res.departureDiameter / 6.0;
    res.heatFlux = nb.siteDensity * bubbleVolume * model.rhoVapour
        * model.latentHeat * res.departureFrequency;
    return res;
}

Field<scalar> phaseChangeRate(const polyMesh& mesh, const volScalarField& alpha,
                              const Field<scalar>& temperature,
                              const PhaseChangeModel& model,
                              const std::string& gradScheme,
                              Field<Vector>* gradAlphaOut)
{
    if (!(model.latentHeat > 0) || !std::isfinite(model.latentHeat))
        cfFatal("vof: phaseChange latentHeat must be finite and positive");
    if (!(model.rhoLiquid > 0) || !std::isfinite(model.rhoLiquid))
        cfFatal("vof: phaseChange rhoLiquid must be finite and positive");
    if (!(model.rhoVapour > 0) || !std::isfinite(model.rhoVapour))
        cfFatal("vof: phaseChange rhoVapour must be finite and positive");

    const label nC = mesh.nCells();
    const Field<scalar>& a = alpha.internalField();
    if (static_cast<label>(a.size()) != nC)
        cfFatal("vof: phaseChange alpha has the wrong size");

    Field<scalar> rate(static_cast<std::size_t>(nC), 0.0);
    Field<Vector> gradAlpha(static_cast<std::size_t>(nC), Vector::zero());

    if (model.kind == PhaseChangeKind::Boiling)
    {
        if (model.patch < 0 || model.patch >= mesh.nPatches())
            cfFatal("vof: phaseChange boiling needs a valid wall patch");
        scalar heatFlux = model.heatFlux;
        if (model.nucleation.enabled)
        {
            heatFlux = nucleateBoiling(model).heatFlux;
        }
        else if (!(heatFlux > 0) || !std::isfinite(heatFlux))
            cfFatal("vof: phaseChange boiling heatFlux must be finite and positive");
        if (!(heatFlux >= 0) || !std::isfinite(heatFlux))
            cfFatal("vof: phaseChange boiling heatFlux must be finite and non-negative");
        const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(model.patch)];
        Field<scalar> wallArea(static_cast<std::size_t>(nC), 0.0);
        for (label f = p.start; f < p.start + p.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const label o = mesh.owner()[u];
            wallArea[static_cast<std::size_t>(o)] += mesh.faceAreas()[u];
        }
        const Field<scalar>& vol = mesh.cellVolumes();
        const scalar L = model.latentHeat;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (wallArea[u] <= 0) continue;
            // liquid only: alpha = 0 cells hold no liquid to evaporate
            rate[u] = heatFlux * wallArea[u] * a[u] / (vol[u] * L);
        }
    }
    else
    {
        if (!(model.Tsat > 0) || !std::isfinite(model.Tsat))
            cfFatal("vof: phaseChange Tsat must be finite and positive");
        if (!(model.heatTransfer > 0) || !std::isfinite(model.heatTransfer))
            cfFatal("vof: phaseChange heatTransfer must be finite and positive");
        if (static_cast<label>(temperature.size()) != nC)
            cfFatal("vof: phaseChange temperature must hold one value per cell");

        gradAlpha = fvc::grad(alpha, gradScheme);
        const scalar L = model.latentHeat;
        for (label c = 0; c < nC; ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar areaDensity = mag(gradAlpha[u]);
            if (areaDensity <= 0) continue;
            const scalar T = temperature[u];
            if (!std::isfinite(T))
                cfFatal("vof: phaseChange temperature is not finite");
            scalar r = model.heatTransfer * areaDensity * (T - model.Tsat) / L;
            if (model.kind == PhaseChangeKind::Evaporation) r = std::max(r, 0.0);
            else r = std::min(r, 0.0);
            rate[u] = r;
        }
    }

    if (gradAlphaOut) *gradAlphaOut = gradAlpha;
    return rate;
}

PhaseChangeStep applyPhaseChange(const polyMesh& mesh, volScalarField& alpha,
                                 const PhaseChangeModel& model, scalar dt,
                                 const Field<scalar>& temperature,
                                 const std::string& gradScheme,
                                 Field<Vector>* gradAlphaOut)
{
    if (!(dt > 0))
        cfFatal("vof: phaseChange dt must be positive");

    PhaseChangeStep st;
    st.rate = phaseChangeRate(mesh, alpha, temperature, model, gradScheme, gradAlphaOut);

    const label nC = mesh.nCells();
    Field<scalar>& a = alpha.internalField();
    const Field<scalar>& vol = mesh.cellVolumes();
    const scalar rhoL = model.rhoLiquid;
    const scalar cap = dt / rhoL;

    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        scalar r = st.rate[u];
        if (r == 0) continue;
        if (r > 0)
        {
            // positive: liquid -> vapour, cannot take more liquid than there is
            const scalar lim = std::max(a[u], 0.0) / cap;
            if (r > lim)
            {
                r = lim;
                ++st.limitedCells;
            }
        }
        else
        {
            const scalar lim = -std::max(1.0 - a[u], 0.0) / cap;
            if (r < lim)
            {
                r = lim;
                ++st.limitedCells;
            }
        }
        st.rate[u] = r;
        if (r != 0)
        {
            ++st.activeCells;
            st.totalRate += r * vol[u];
        }
        a[u] -= cap * r;
        if (a[u] < 0.0) a[u] = 0.0;
        if (a[u] > 1.0) a[u] = 1.0;
    }
    return st;
}

} // namespace cf::vof
