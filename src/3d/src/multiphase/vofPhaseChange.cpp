#include "cf/multiphase/VofPhaseChange.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/FvMatrix.h"

namespace cf::vof
{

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
        if (!(model.heatFlux > 0) || !std::isfinite(model.heatFlux))
            cfFatal("vof: phaseChange boiling heatFlux must be finite and positive");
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
            rate[u] = model.heatFlux * wallArea[u] * a[u] / (vol[u] * L);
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
