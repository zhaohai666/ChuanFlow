#pragma once

#include <memory>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/VtkWriter.h"
#include "cf/turbulence/TurbulenceModel.h"

namespace cf
{
namespace app
{

/// The turbulence{} block of a case, or nullptr when the case does not ask for
/// a model. The model holds references to U and phi, so the caller must keep it
/// alive for as long as the solver runs.
inline std::unique_ptr<RansModel> makeTurbulence(const Dictionary& caseDict,
                                                 const polyMesh& mesh,
                                                 volVectorField& U,
                                                 const surfaceScalarField& phi,
                                                 scalar nu,
                                                 const Schemes& schemes)
{
    if (!caseDict.has("turbulence")) return nullptr;
    const TurbulenceConfig cfg = TurbulenceConfig::fromCase(caseDict);
    std::unique_ptr<RansModel> model =
        RansModel::create(mesh, U, phi, nu, schemes, cfg);
    if (cfg.lengthScale > 0)
    {
        log::info("turbulence: ", model->name(), " intensity=", cfg.intensity,
                  " lengthScale=", cfg.lengthScale);
    }
    else
    {
        log::info("turbulence: ", model->name(), " intensity=", cfg.intensity,
                  " lengthScale=auto (7% of the box diagonal)");
    }
    return model;
}

/// u_tau and y+ of the wall layer the model last evaluated: the numbers that say
/// whether the mesh is in the wall-function band (30 < y+ < 300) or resolves the
/// sublayer (y+ ~ 1), and therefore whether the model is applicable.
inline void logWallReport(const RansModel& model)
{
    if (model.wallFaces().empty())
    {
        log::info("turbulence: no wall patch, y+ not reported");
        return;
    }
    log::info("turbulence: u_tau=", model.meanFrictionVelocity(),
              " y+ mean=", model.meanWallYPlus(), " max=", model.maxWallYPlus(),
              " wallFunctionFamily=", model.config().wallFunctionFamily);
}

/// 5.659 (P1-10): wall-function quantities as cell fields on the wall patch
/// owners: yPlus (max over adjacent wall faces) and kinematic wall shear
/// uTau^2 = tau_w/rho. Non-wall cells stay zero. Works for every family and
/// for wallFunction false (resolved y+ diagnostics still come from WallState).
/// VtkWriter references these fields, so the caller keeps the returned holder
/// alive until the writer's write() call (do not add temporaries directly).
struct WallFields
{
    Field<scalar> yPlus;
    Field<scalar> wallShear;
};

inline WallFields computeWallFields(const polyMesh& mesh, const RansModel& model)
{
    WallFields wf;
    wf.yPlus.assign(static_cast<std::size_t>(mesh.nCells()), 0.0);
    wf.wallShear.assign(static_cast<std::size_t>(mesh.nCells()), 0.0);
    const auto& yp = model.wallYPlus();
    const auto& ut = model.wallUTau();
    const auto& faces = model.wallFaces();
    for (std::size_t i = 0; i < faces.size(); ++i)
    {
        const label c = mesh.owner()[faces[i]];
        if (yp[i] > wf.yPlus[c]) wf.yPlus[c] = yp[i];
        const scalar tau = ut[i] * ut[i];
        if (tau > wf.wallShear[c]) wf.wallShear[c] = tau;
    }
    return wf;
}

/// k, the dissipation variable and nut, so a case can be inspected in ParaView
/// and a checker can read the near-wall profile out of the vtu.
template <class Writer>
inline void writeTurbulence(Writer& writer, const RansModel& model)
{
    writer.addCellScalar("nut", model.nut());
    if (model.dissipationName() == "none") return;
    // 5.498: Spalart-Allmaras transports nuTilda alone (no k field)
    if (model.transportsK()) writer.addCellScalar("k", model.k());
    writer.addCellScalar(model.dissipationName(), model.dissipation());
    if (model.auxField()) writer.addCellScalar(model.auxFieldName(), *model.auxField());
    for (const auto& extra : model.extraAuxFields())
    {
        writer.addCellScalar(extra.first, *extra.second);
    }
}

} // namespace app
} // namespace cf
