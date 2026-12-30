// chflow-3d-compressible: density-based Euler solver, first increment.
// First-order Godunov with the HLLC approximate Riemann flux (Toro) on the
// polyhedral mesh, ideal-gas EOS. Every boundary face is an impermeable slip
// wall (wall/symmetry patches alike), so only mass and total energy are
// conserved exactly -- the walls exchange momentum, which the app accumulates
// as an impulse time series the momentum balance needs.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/CompressibleFlow.h"
#include "cf/fvm/ImplicitSolver.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/Reconstruction.h"
#include "cf/fvm/VtkWriter.h"

#include "CompositionEos.h"
#include "RealGasEos.h"
#include "caseCheckpoint.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

/// Per-volume conserved state [rho, rho*u, rho*E]; E is the specific total
/// energy. Fluxes and star states are built from this triple.
struct State
{
    scalar rho = 0;
    Vector mom = Vector::zero();
    scalar rhoE = 0;
};

struct Flux
{
    scalar mass = 0;
    Vector mom = Vector::zero();
    scalar energy = 0;
};

/// Physical flux through a face with unit normal nHat, per unit area:
/// [rho*un, rho*un*u + p*nHat, (rhoE + p)*un].
Flux physicalFlux(const State& u, scalar p, scalar un, const Vector& nHat)
{
    return {u.rho * un, u.mom * un + p * nHat, (u.rhoE + p) * un};
}

/// Local Lax-Friedrichs (Rusanov) flux. HLLC itself is only defined for
/// positive densities and pressures; a vacuum or negative-pressure state
/// would otherwise reach the two-rarefaction solver and return NaN.
Flux rusanovFlux(const State& uL, scalar pL, const Vector& vL,
                 const State& uR, scalar pR, const Vector& vR,
                 const Vector& nHat, scalar gamma)
{
    const scalar rhoL = std::max(uL.rho, 1e-12);
    const scalar rhoR = std::max(uR.rho, 1e-12);
    const scalar ppL = std::max(pL, 1e-12);
    const scalar ppR = std::max(pR, 1e-12);
    const scalar cL = std::sqrt(gamma * ppL / rhoL);
    const scalar cR = std::sqrt(gamma * ppR / rhoR);
    const scalar unL = dot(vL, nHat);
    const scalar unR = dot(vR, nHat);
    const Flux fL = physicalFlux(uL, ppL, unL, nHat);
    const Flux fR = physicalFlux(uR, ppR, unR, nHat);
    const scalar sMax = std::max(std::abs(unL) + cL, std::abs(unR) + cR);
    return {0.5 * (fL.mass + fR.mass) - 0.5 * sMax * (uR.rho - uL.rho),
            0.5 * (fL.mom + fR.mom) - 0.5 * sMax * (uR.mom - uL.mom),
            0.5 * (fL.energy + fR.energy)
                - 0.5 * sMax * (uR.rhoE - uL.rhoE)};
}

static bool hllcStateValid(const State& u, scalar p)
{
    return std::isfinite(u.rho) && u.rho > 0.0 && std::isfinite(p) && p > 0.0;
}

/// The pressure the two-rarefaction Riemann solver would report: exact when
/// both sides release a rarefaction, and the star-pressure estimate that tells
/// the wave-speed formula below which side actually carries a shock.
scalar twoRarefactionPressure(scalar pL, scalar unL, scalar cL,
                              scalar pR, scalar unR, scalar cR, scalar gamma)
{
    const scalar k = (gamma - 1.0) / (2.0 * gamma);
    const scalar num = 0.5 * (gamma - 1.0) * (unL - unR) + cL + cR;
    const scalar den = cL * std::pow(pL, -k) + cR * std::pow(pR, -k);
    return std::pow(num / den, 1.0 / k);
}

/// HLLC approximate Riemann flux per unit area across a face whose unit
/// normal nHat points from the left (owner) to the right (neighbour) state.
Flux hllc(const State& uL, scalar pL, const Vector& vL, scalar cL,
          const State& uR, scalar pR, const Vector& vR, scalar cR,
          const Vector& nHat, scalar gamma)
{
    if (!hllcStateValid(uL, pL) || !hllcStateValid(uR, pR))
        return rusanovFlux(uL, pL, vL, uR, pR, vR, nHat, gamma);
    const scalar unL = dot(vL, nHat);
    const scalar unR = dot(vR, nHat);
    // Toro's shock-adaptive speeds. The acoustic bounds min(un - c) / max(un + c)
    // do not bracket a strong shock: at the Sod diaphragm the true shock runs at
    // 1.75 while they say 1.18, and a flux whose fan is narrower than the wave it
    // carries cannot preserve the Rankine-Hugoniot jump across it. q_K widens the
    // side the estimated star pressure compresses -- exactly the Rankine-Hugoniot
    // shock speed when p* is right, and 1 (the rarefaction head) when it does not.
    const scalar pStar = twoRarefactionPressure(pL, unL, cL, pR, unR, cR, gamma);
    const auto q = [pStar, gamma](scalar pK)
    {
        if (pStar <= pK) return scalar{1};
        return std::sqrt((gamma + 1.0) / (2.0 * gamma) * (pStar / pK)
                       + (gamma - 1.0) / (2.0 * gamma));
    };
    const scalar sL = unL - cL * q(pL);
    const scalar sR = unR + cR * q(pR);
    const scalar sM = (pR - pL + uL.rho * unL * (sL - unL) - uR.rho * unR * (sR - unR))
                    / (uL.rho * (sL - unL) - uR.rho * (sR - unR));

    const Flux fL = physicalFlux(uL, pL, unL, nHat);
    const Flux fR = physicalFlux(uR, pR, unR, nHat);

    // star states; the tangential velocity rides through the contact unchanged
    const Vector tL = vL - unL * nHat;
    const Vector tR = vR - unR * nHat;
    const scalar rhoLs = uL.rho * (sL - unL) / (sL - sM);
    const scalar rhoRs = uR.rho * (sR - unR) / (sR - sM);
    const State usL{rhoLs, rhoLs * (sM * nHat + tL),
                    rhoLs * (uL.rhoE / uL.rho + (sM - unL) * (sM + pL / (uL.rho * (sL - unL))))};
    const State usR{rhoRs, rhoRs * (sM * nHat + tR),
                    rhoRs * (uR.rhoE / uR.rho + (sM - unR) * (sM + pR / (uR.rho * (sR - unR))))};

    if (sL >= 0.0) return fL;
    if (sR <= 0.0) return fR;

    // flux* + s*(U* - U) on the supersonic side of the contact
    const State uSel = sM >= 0.0 ? usL : usR;
    const Flux fSel = sM >= 0.0 ? fL : fR;
    const scalar sSel = sM >= 0.0 ? sL : sR;
    const State uOwn = sM >= 0.0 ? uL : uR;
    return {fSel.mass + sSel * (uSel.rho - uOwn.rho),
            fSel.mom + sSel * (uSel.mom - uOwn.mom),
            fSel.energy + sSel * (uSel.rhoE - uOwn.rhoE)};
}

// 5.488 (IMPPC): dense 5x5 block algebra for the LU-SGS preconditioner.
// The implicit compressible arm's unknown is ordered per cell as
// [rho, rho*u, rho*v, rho*w, rho*E] scaled by D, so a block preconditioner
// needs 5x5 blocks; these helpers factor a diagonal block with partial
// pivoting and solve it. No third-party dependency is pulled in.
struct Dense5
{
    scalar a[25];
    Dense5() { std::fill(a, a + 25, 0.0); }
    scalar& operator()(int r, int c) { return a[r * 5 + c]; }
    scalar operator()(int r, int c) const { return a[r * 5 + c]; }
};

struct Lu5
{
    scalar lu[25];
    int piv[5];
};

bool factor5(const Dense5& m, Lu5& f)
{
    for (int i = 0; i < 25; ++i) f.lu[i] = m.a[i];
    for (int i = 0; i < 5; ++i) f.piv[i] = i;
    for (int c = 0; c < 5; ++c)
    {
        int p = c;
        scalar best = std::abs(f.lu[c * 5 + c]);
        for (int r = c + 1; r < 5; ++r)
        {
            const scalar v = std::abs(f.lu[r * 5 + c]);
            if (v > best) { best = v; p = r; }
        }
        if (!(best > 0.0) || !std::isfinite(best)) return false;
        if (p != c)
        {
            for (int k = 0; k < 5; ++k)
                std::swap(f.lu[c * 5 + k], f.lu[p * 5 + k]);
            std::swap(f.piv[c], f.piv[p]);
        }
        const scalar pivv = f.lu[c * 5 + c];
        for (int r = c + 1; r < 5; ++r)
        {
            const scalar lo = f.lu[r * 5 + c] / pivv;
            f.lu[r * 5 + c] = lo;
            for (int k = c + 1; k < 5; ++k) f.lu[r * 5 + k] -= lo * f.lu[c * 5 + k];
        }
    }
    return true;
}

void solve5(const Lu5& f, const scalar* b, scalar* x)
{
    scalar t[5];
    for (int i = 0; i < 5; ++i) t[i] = b[f.piv[i]];
    for (int i = 1; i < 5; ++i)
        for (int j = 0; j < i; ++j) t[i] -= f.lu[i * 5 + j] * t[j];
    for (int i = 4; i >= 0; --i)
    {
        scalar s = t[i];
        for (int j = i + 1; j < 5; ++j) s -= f.lu[i * 5 + j] * x[j];
        x[i] = s / f.lu[i * 5 + i];
    }
}


// 5.553 (STEADY): pseudo-time steady controls. Every control is required by
// the case (no defaults): the CFL schedule and the residual target are the
// promise the run makes about how it reaches the steady state.
struct SteadyControls
{
    int maxIter = 0;
    scalar residualTol = 0;
    scalar cfl0 = 0;
    scalar cflMin = 0;
    scalar cflMax = 0;
    scalar cflGrowth = 0;
    scalar cflBackoff = 0;
    bool localTimeStep = false;
    bool cflAdapt = false;
    int reportEvery = 1;
};

// 5.553 (STEADY): quasi-1D nozzle cross-section A(x) as a piecewise-linear
// table (x, A) with the end nodes clamped. Only used by the steady pseudo-time
// arm on a one-dimensional mesh: the axial face areas become A(x_f) and the
// cell volumes A(x_c) dx, with the p dA/dx momentum source closing the
// quasi-1D Euler system.
struct NozzleArea
{
    std::vector<scalar> x;
    std::vector<scalar> area;

    scalar value(scalar xx) const
    {
        if (xx <= x.front()) return area.front();
        if (xx >= x.back()) return area.back();
        for (std::size_t k = 0; k + 1 < x.size(); ++k)
            if (xx <= x[k + 1])
            {
                const scalar f = (xx - x[k]) / (x[k + 1] - x[k]);
                return area[k] + f * (area[k + 1] - area[k]);
            }
        return area.back();
    }
};

} // namespace

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        log::error("usage: chflow-3d-compressible <case.dict>");
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);

        // 5.447 (increment 5): EOS selection. Absent `eos{}` or
        // `eos{ type idealGas }` -- every existing case -- keeps the ideal
        // closures and the declared fluid{gamma} bit for bit. Declaring
        // `eos{ type pengRobinson; Tc; Pc; omega; M; cpA; cpB }` routes every
        // pressure, sound speed, temperature and energy seed through the
        // Peng-Robinson closure (src/3d CompressibleFlow.h) and feeds the
        // gamma-free HLLC star region; a pengRobinson case must NOT declare
        // fluid{gamma}, because the EOS prices p and c itself and a second,
        // unconsumed gamma would be a silent contradiction.
        // 5.555 (COMPMULTI): opt-in composition mixture. `mixture{}` declares
        // per-species EOS (idealGas or pengRobinson) carried as mass fractions
        // with an optional one-step reaction; it replaces the single-gas
        // `fluid{}`/`eos{}` pair and the whole single-gas path stays byte for
        // byte when the block is absent.
        const bool mixtureOn = caseDict.has("mixture");
        compressible::CompositionMixture compMix;
        if (mixtureOn)
        {
            if (caseDict.has("eos"))
                cfFatal("compressible: mixture{} declares its own per-species"
                        " EOS -- eos{} would be a second, unconsumed closure");
            if (caseDict.has("fluid"))
                cfFatal("compressible: mixture{} replaces fluid{gamma} with its"
                        " per-species EOS -- drop fluid{}");
            compMix = compressible::CompositionMixture::fromCase(caseDict);
        }
        const std::size_t nSpec = compMix.nSpecies();

        std::string eosType = "idealGas";
        if (caseDict.has("eos")) eosType = caseDict.getDict("eos").getWordOr("type", "idealGas");
        if (eosType != "idealGas" && eosType != "pengRobinson"
            && eosType != "pengRobinsonMixture")
            cfFatal("compressible: eos type '" + eosType + "' is not implemented"
                    " (idealGas | pengRobinson | pengRobinsonMixture) -- the case"
                    " would run on a closure it never declared");
        const bool pureRealGas = eosType == "pengRobinson";
        const bool mixtureRealGas = eosType == "pengRobinsonMixture";
        const bool realGas = pureRealGas || mixtureRealGas;
        scalar gamma = 0.0;
        if (!realGas && !mixtureOn)
            gamma = caseDict.getDict("fluid").getScalar("gamma");
        else if (!mixtureOn && caseDict.has("fluid")
                 && caseDict.getDict("fluid").has("gamma"))
            cfFatal("compressible: fluid{gamma} is an ideal-gas datum and is"
                    " not consumed by the pengRobinson EOS -- drop it");

        // opt-in compressible NS transport: absent blocks leave the original
        // inviscid Euler path byte-for-byte unchanged (check_euler.py is the
        // standing bit-level guard). eos{} is likewise opt-in and only adds
        // report lines / fields when a specific gas constant R is declared.
        const compressible::TransportConfig transport =
            compressible::TransportConfig::fromCase(caseDict);
        // 5.554 (REALTRANS): opt-in temperature/pressure-dependent transport
        // declared in a top-level transport{} block (LBC viscosity; Prandtl /
        // Eucken / modified-Eucken / Stiel-Thodos conductivity). Parsed on the
        // application side of gate F: the kernel only receives cell fields.
        const compressible::MixtureTransportModel rgTransport =
            compressible::MixtureTransportModel::fromCase(caseDict);
        if (rgTransport.declared
            && (caseDict.has("viscous") || caseDict.has("heatFlux")))
            cfFatal("compressible: transport{} conflicts with viscous{}/heatFlux{}"
                    " -- declare one transport model set, not both");
        const bool eosReport = caseDict.has("eos");
        std::unique_ptr<compressible::EosModel> eos;
        const compressible::IdealGasEos* ideal = nullptr;
        const compressible::PengRobinsonEos* pr = nullptr;
        const compressible::PengRobinsonMixtureEos* prMix = nullptr;
        if (!mixtureOn)
        {
            if (pureRealGas)
            {
                auto pe = std::make_unique<compressible::PengRobinsonEos>(
                    compressible::PengRobinsonEos::fromCase(caseDict.getDict("eos")));
                pr = pe.get();
                eos = std::move(pe);
            }
            else if (mixtureRealGas)
            {
                auto me = std::make_unique<compressible::PengRobinsonMixtureEos>(
                    compressible::PengRobinsonMixtureEos::fromCase(caseDict.getDict("eos")));
                prMix = me.get();
                eos = std::move(me);
            }
            else
            {
                auto ig = std::make_unique<compressible::IdealGasEos>(eosReport
                    ? compressible::IdealGasEos::fromCase(caseDict)
                    : compressible::IdealGasEos{gamma, 0.0});
                ideal = ig.get();
                eos = std::move(ig);
            }
        }
        if (rgTransport.declared && !mixtureRealGas)
            cfFatal("compressible: transport{} requires eos{ type"
                    " pengRobinsonMixture; ... } -- the declared property"
                    " closures (LBC / Eucken) consume the mixture composition,"
                    " its cp and its EOS molar volume");
        // 5.554 (REALTRANS): optional (p, h) flash probe routed through
        // pvt::phFlash with the case's own declared mixture (the phFlash
        // route of the real-gas arm; diagnostic only, it never drives the
        // march -- the 3D arm remains the single-phase gas branch).
        const bool probeOn = caseDict.has("thermoProbe");
        if (probeOn && !mixtureRealGas)
            cfFatal("compressible: thermoProbe{} requires eos{ type"
                    " pengRobinsonMixture; ... } -- the phFlash route consumes"
                    " the declared mixture composition, kij, alpha and cp");
        const bool anyTransport = transport.viscous() || transport.conducting()
                                  || rgTransport.declared;
        if (mixtureOn && anyTransport)
            cfFatal("compressible: mixture{} conflicts with viscous{}/heatFlux{}"
                    "/transport{} -- the mixture arm prices no viscous stress,"
                    " heat flux or species diffusion");

        // 5.553 (STEADY): opt-in pseudo-time steady march (`steady{}` replaces
        // the physical `time{}` block). The steady arm reuses the implicit
        // backward-Euler Newton-GMRES kernel with a per-cell pseudo time step
        // and an adaptive CFL schedule.
        const bool steadyOn = caseDict.has("steady");
        if (steadyOn && anyTransport)
            cfFatal("compressible: steady{} conflicts with viscous/heatFlux"
                    " transport: the steady pseudo-time arm prices the inviscid"
                    " operator only");

        // 5.553 (STEADY): opt-in quasi-1D nozzle area table. Requires steady{}
        // (the area weighting is wired into the pseudo-time steady arm), a
        // one-dimensional mesh along x, and no viscous/heat-flux transport.
        NozzleArea nozzle;
        bool nozzleOn = false;
        if (caseDict.has("nozzle"))
        {
            if (!steadyOn)
                cfFatal("compressible: nozzle{} requires steady{}: the quasi-1D"
                        " area weighting is wired into the pseudo-time steady"
                        " arm only");
            if (anyTransport)
                cfFatal("compressible: nozzle{} conflicts with viscous/heatFlux"
                        " transport: the quasi-1D area weighting does not price"
                        " the stress or heat flux");
            const Dictionary& nd = caseDict.getDict("nozzle");
            for (const std::string& k : nd.keys())
                if (k != "area")
                    cfFatal("compressible: unknown key '" + k + "' in nozzle{}");
            if (!nd.has("area"))
                cfFatal("compressible: nozzle{} needs an area (...) table");
            if (nd.find("area").kind != Dictionary::Kind::list)
                cfFatal("compressible: nozzle area must be a numeric list");
            const std::vector<scalar> pts = nd.getScalarList("area");
            if (pts.size() % 2 != 0 || pts.size() < 4)
                cfFatal("compressible: nozzle area needs at least two (x A) pairs");
            for (std::size_t k = 0; k + 1 < pts.size(); k += 2)
            {
                const scalar xx = pts[k], aa = pts[k + 1];
                if (!std::isfinite(xx) || !std::isfinite(aa))
                    cfFatal("compressible: nozzle area coordinates must be finite");
                if (k > 0 && !(xx > nozzle.x.back()))
                    cfFatal("compressible: nozzle area x values must strictly ascend");
                if (!(aa > 0.0))
                    cfFatal("compressible: nozzle area values must be positive");
                nozzle.x.push_back(xx);
                nozzle.area.push_back(aa);
            }
            const Field<Vector>& cc = mesh.cellCentres();
            const Field<Vector>& fc = mesh.faceCentres();
            const Field<Vector>& sfM = mesh.faceSf();
            const Field<scalar>& aM = mesh.faceAreas();
            scalar xMin = fc[0].x, xMax = fc[0].x;
            scalar yMin = fc[0].y, yMax = fc[0].y;
            scalar zMin = fc[0].z, zMax = fc[0].z;
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                xMin = std::min(xMin, fc[f].x);
                xMax = std::max(xMax, fc[f].x);
                yMin = std::min(yMin, fc[f].y);
                yMax = std::max(yMax, fc[f].y);
                zMin = std::min(zMin, fc[f].z);
                zMax = std::max(zMax, fc[f].z);
            }
            const scalar tol = 1e-9 * std::max(std::max(xMax - xMin, yMax - yMin),
                                               std::max(zMax - zMin, scalar{1.0}));
            for (label f = 0; f < mesh.nInternalFaces(); ++f)
            {
                const Vector nHat = sfM[f] / aM[f];
                if (std::abs(nHat.x) <= 0.999)
                    cfFatal("compressible: nozzle{} needs a one-dimensional mesh"
                            " along x (one cell across y and z)");
            }
            for (label i = 0; i < mesh.nCells(); ++i)
                if (std::abs(cc[i].y - 0.5 * (yMin + yMax)) > tol
                    || std::abs(cc[i].z - 0.5 * (zMin + zMax)) > tol)
                    cfFatal("compressible: nozzle{} needs a one-dimensional mesh"
                            " along x (one cell across y and z)");
            if (!(nozzle.x.front() <= xMin + tol && nozzle.x.back() >= xMax - tol))
                cfFatal("compressible: nozzle area table must span the mesh"
                        " x-range");
            nozzleOn = true;
        }

        const Dictionary& ini = caseDict.getDict("initial");
        const scalar xDiaphragm = ini.getScalar("diaphragm");
        const Dictionary& iniL = ini.getDict("left");
        const Dictionary& iniR = ini.getDict("right");
        const scalar rhoLi = iniL.getScalar("rho");
        const scalar pLi = iniL.getScalar("p");
        const scalar uLi = iniL.getScalar("u");
        const scalar rhoRi = iniR.getScalar("rho");
        const scalar pRi = iniR.getScalar("p");
        const scalar uRi = iniR.getScalar("u");

        // 5.555 (COMPMULTI): per-side species mass fractions and optional
        // initial regions (slab / circle overrides of the base left/right
        // state). Parsed only when the case declares mixture{}; the legacy
        // single-gas initial block reads none of this.
        std::vector<scalar> YL, YR;
        struct MixRegion
        {
            std::string name;
            bool circle = false;
            scalar x0 = 0, x1 = 0;
            Vector center = Vector::zero();
            scalar radius = 0;
            scalar rho = 0, p = 0;
            Vector u = Vector::zero();
            std::vector<scalar> Y;
        };
        std::vector<MixRegion> regions;
        if (mixtureOn)
        {
            auto readY = [&](const Dictionary& side, const std::string& where)
            {
                std::vector<scalar> Y(nSpec, 0.0);
                if (!side.has("Y"))
                    cfFatal(where + ": mixture{} needs a Y{...} block of species"
                            " mass fractions");
                const Dictionary& yd = side.getDict("Y");
                for (const std::string& k : yd.keys())
                {
                    bool found = false;
                    for (std::size_t s = 0; s < nSpec; ++s)
                        if (compMix.species[s].name == k)
                        {
                            Y[s] = yd.getScalar(k);
                            found = true;
                            break;
                        }
                    if (!found)
                        cfFatal(where + ": Y{} names unknown species '" + k + "'");
                }
                scalar sum = 0.0;
                for (std::size_t s = 0; s < nSpec; ++s)
                {
                    if (!yd.has(compMix.species[s].name))
                        cfFatal(where + ": Y{} must declare every species (missing '"
                                + compMix.species[s].name + "')");
                    if (!std::isfinite(Y[s]) || Y[s] < 0.0)
                        cfFatal(where + ": Y{} mass fraction for '"
                                + compMix.species[s].name
                                + "' must be finite and non-negative");
                    sum += Y[s];
                }
                if (std::abs(sum - 1.0) > 1e-9)
                    cfFatal(where + ": Y{} mass fractions must sum to 1");
                return Y;
            };
            YL = readY(iniL, "compressible: initial left");
            YR = readY(iniR, "compressible: initial right");
            if (ini.has("regions"))
            {
                const Dictionary& rgd = ini.getDict("regions");
                for (const std::string& rn : rgd.keys())
                {
                    const std::string where = "compressible: initial region '" + rn + "'";
                    if (rgd.find(rn).kind != Dictionary::Kind::block)
                        cfFatal(where + " must be a block");
                    const Dictionary& rd = rgd.getDict(rn);
                    MixRegion r;
                    r.name = rn;
                    if (!rd.has("type"))
                        cfFatal(where + " must declare 'type' (slab | circle)");
                    const std::string ty = rd.getWord("type");
                    if (ty != "slab" && ty != "circle")
                        cfFatal(where + " type '" + ty + "' is not implemented"
                                " (slab | circle)");
                    r.circle = ty == "circle";
                    for (const std::string& k : rd.keys())
                    {
                        const bool common = k == "type" || k == "rho" || k == "p"
                                          || k == "u" || k == "Y";
                        const bool geoKey = r.circle
                            ? (k == "center" || k == "radius")
                            : (k == "x0" || k == "x1");
                        if (!common && !geoKey)
                            cfFatal(where + ": unknown key '" + k + "' in " + ty
                                    + " region (allowed: "
                                    + (r.circle
                                           ? std::string("type, center, radius, rho, p, u, Y")
                                           : std::string("type, x0, x1, rho, p, u, Y"))
                                    + ")");
                    }
                    for (const char* k : {"rho", "p", "u"})
                        if (!rd.has(k))
                            cfFatal(where + " must declare '" + std::string(k) + "'");
                    if (r.circle)
                    {
                        for (const char* k : {"center", "radius"})
                            if (!rd.has(k))
                                cfFatal(where + " must declare '" + std::string(k) + "'");
                        const auto cl = rd.getScalarList("center");
                        if (cl.size() != 3)
                            cfFatal(where + " center needs three components");
                        r.center = Vector{cl[0], cl[1], cl[2]};
                        r.radius = rd.getScalar("radius");
                        if (!std::isfinite(r.radius) || !(r.radius > 0.0))
                            cfFatal(where + " radius must be finite and positive");
                        if (!std::isfinite(r.center.x) || !std::isfinite(r.center.y)
                            || !std::isfinite(r.center.z))
                            cfFatal(where + " center must be finite");
                    }
                    else
                    {
                        for (const char* k : {"x0", "x1"})
                            if (!rd.has(k))
                                cfFatal(where + " must declare '" + std::string(k) + "'");
                        r.x0 = rd.getScalar("x0");
                        r.x1 = rd.getScalar("x1");
                        if (!std::isfinite(r.x0) || !std::isfinite(r.x1) || !(r.x1 > r.x0))
                            cfFatal(where + " needs finite x0 < x1");
                    }
                    r.rho = rd.getScalar("rho");
                    r.p = rd.getScalar("p");
                    const scalar uu = rd.getScalar("u");
                    if (!std::isfinite(r.rho) || !(r.rho > 0.0))
                        cfFatal(where + " rho must be finite and positive");
                    if (!std::isfinite(r.p) || !(r.p > 0.0))
                        cfFatal(where + " p must be finite and positive");
                    if (!std::isfinite(uu))
                        cfFatal(where + " u must be finite");
                    r.u = Vector{uu, 0.0, 0.0};
                    r.Y = readY(rd, where);
                    regions.push_back(r);
                }
            }
        }

        // 5.553 (STEADY): steady{} replaces the physical time block; a deck
        // declares either time{} or steady{}, never both.
        if (steadyOn && caseDict.has("time"))
            cfFatal("compressible: steady{} replaces time{} -- declare one of"
                    " them, not both");
        scalar dt = 0.0;
        scalar endTime = 0.0;
        int reportEvery = 1;
        std::string timeScheme = "backwardEuler";
        bool rk2 = false;
        if (!steadyOn)
        {
            const Dictionary& timeD = caseDict.getDict("time");
            dt = timeD.getScalar("dt");
            endTime = timeD.getScalar("endTime");
            reportEvery = static_cast<int>(timeD.getScalar("reportEvery"));

            // 5.423 (T26): temporal order. `euler` (absent -> every existing case) is
            // the forward-Euler single-stage update the standing checkers mirror.
            // `rk2` is the SSP-RK2 (Shu-Osher) two-stage update, the second-order
            // companion to the first-order Godunov/MUSCL space scheme: it advances the
            // SAME semi-discrete operator L(q) = -div Phi(q) twice and combines the
            // stages as convex CFL-preserving averages, so mass/momentum/energy stay
            // exactly conserved (L conserves them at each stage) and the CFL<=1 guard
            // below still bounds stability (SSP coefficient of RK2 is 1).
            timeScheme = timeD.getWordOr("scheme", "euler");
            if (timeScheme != "euler" && timeScheme != "rk2" && timeScheme != "backwardEuler")
                cfFatal("compressible: time scheme must be euler, rk2 or backwardEuler, got '"
                        + timeScheme + "' -- a temporal scheme that is not implemented must"
                        " not be accepted, because the case would report a result it did"
                        " not solve");
            rk2 = timeScheme == "rk2";
        }

        // 5.479 (IMP3D): implicit backward Euler. Opt-in twice over: the time
        // scheme must name backwardEuler AND the implicit{} block must declare
        // every control. A missing control is refused rather than defaulted,
        // because the tolerances and the CFL ceiling are the promise the run
        // makes about how tightly it solved and how far it stepped; a hidden
        // default would let a case claim an implicit solve it never asked for.
        // 5.553: steady{} also requires implicit{} (the Newton-GMRES tolerances).
        const bool implicitBe = steadyOn || timeScheme == "backwardEuler";
        if (implicitBe != caseDict.has("implicit"))
            cfFatal(steadyOn
                    ? std::string("compressible: steady{} and implicit{} must be declared"
                                  " together -- steady without implicit{} has no tolerances"
                                  " to solve to")
                    : std::string("compressible: implicit{} and time{ scheme backwardEuler }"
                                  " must be declared together -- ")
                          + (implicitBe
                                 ? "time{ scheme backwardEuler } without implicit{} has no"
                                   " tolerances to solve to"
                                 : "implicit{} would be left unconsumed by scheme '"
                                       + timeScheme + "'"));
        // 5.555 (COMPMULTI): the mixture arm carries the species mass
        // fractions as extra conserved unknowns, which the 5-unknown
        // backward-Euler Newton kernel does not declare; the explicit time
        // arms (euler, rk2) are the declared scope.
        if (mixtureOn && implicitBe)
            cfFatal("compressible: mixture{} supports the explicit time arms"
                    " (time{ scheme euler | rk2 }) only -- implicit{}/steady{}"
                    " would need the species mass fractions inside the Newton"
                    " unknown");
        implicit::Controls impCtl;
        scalar impMaxCfl = 0.0;
        // 5.488 (IMPPC): the linear-solver preconditioner is an opt-in key.
        // Absent or `diagonal` keeps the 5.479 diagonal Jacobi path bit for
        // bit; `lusgs` swaps in the coupled block LU-SGS approximate inverse
        // built from the first-order flux Jacobians at each Newton iterate.
        std::string impPrecond = "diagonal";
        if (implicitBe)
        {
            const Dictionary& id = caseDict.getDict("implicit");
            for (const std::string& k : id.keys())
            {
                if (k == "newtonTol" || k == "maxNewton" || k == "gmresTol"
                    || k == "gmresRestart" || k == "gmresMax" || k == "lineSearchMax"
                    || k == "maxCfl" || k == "preconditioner")
                    continue;
                cfFatal("compressible: unknown key '" + k + "' in implicit{}");
            }
            if (id.has("preconditioner"))
            {
                impPrecond = id.getWord("preconditioner");
                if (impPrecond != "diagonal" && impPrecond != "lusgs")
                    cfFatal("compressible: implicit preconditioner must be diagonal"
                            " or lusgs, got '" + impPrecond + "'");
            }
            for (const char* k : {"newtonTol", "maxNewton", "gmresTol", "gmresRestart",
                                  "gmresMax", "lineSearchMax", "maxCfl"})
                if (!id.has(k))
                    cfFatal(std::string("compressible: implicit{} must declare '") + k
                            + "' -- no implicit control is defaulted");
            impCtl.newtonTol = id.getScalar("newtonTol");
            impCtl.maxNewton = static_cast<int>(id.getInt("maxNewton"));
            impCtl.gmresTol = id.getScalar("gmresTol");
            impCtl.gmresRestart = static_cast<int>(id.getInt("gmresRestart"));
            impCtl.gmresMax = static_cast<int>(id.getInt("gmresMax"));
            impCtl.lineSearchMax = static_cast<int>(id.getInt("lineSearchMax"));
            impMaxCfl = id.getScalar("maxCfl");
            if (!(impCtl.newtonTol > 0.0) || !std::isfinite(impCtl.newtonTol))
                cfFatal("compressible: implicit newtonTol must be positive and finite");
            if (!(impCtl.gmresTol > 0.0) || !std::isfinite(impCtl.gmresTol))
                cfFatal("compressible: implicit gmresTol must be positive and finite");
            if (impCtl.maxNewton < 1)
                cfFatal("compressible: implicit maxNewton must be at least 1");
            if (impCtl.gmresRestart < 1)
                cfFatal("compressible: implicit gmresRestart must be at least 1");
            if (impCtl.gmresMax < 1)
                cfFatal("compressible: implicit gmresMax must be at least 1");
            if (impCtl.lineSearchMax < 0)
                cfFatal("compressible: implicit lineSearchMax must be non-negative");
            if (!(impMaxCfl > 0.0) || !std::isfinite(impMaxCfl))
                cfFatal("compressible: implicit maxCfl must be positive and finite");
            // 5.486 (IMPOPEN): the characteristic open boundary is priced
            // inside computeRHS by the ideal-gas Riemann invariants (a ghost
            // built from the far field's incoming and the interior's outgoing
            // characteristics), so the implicit residual consumes the SAME
            // boundary operator the explicit arm uses, and the Newton FD
            // Jacobian-vector product sees the ghost's interior dependence.
            // The wall-only refusal of 5.479 is lifted; realGas +
            // characteristic is still refused below by the invariant gate.
        }

        // 5.553 (STEADY): steady pseudo-time controls. Every key is required
        // and validated; the steady CFL ceiling cannot exceed implicit maxCfl.
        SteadyControls steadyCtl;
        if (steadyOn)
        {
            const Dictionary& sd = caseDict.getDict("steady");
            for (const std::string& k : sd.keys())
            {
                if (k == "maxIter" || k == "residualTol" || k == "cfl0"
                    || k == "cflMin" || k == "cflMax" || k == "cflGrowth"
                    || k == "cflBackoff" || k == "localTimeStep"
                    || k == "cflAdapt" || k == "reportEvery")
                    continue;
                cfFatal("compressible: unknown key '" + k + "' in steady{}");
            }
            for (const char* k : {"maxIter", "residualTol", "cfl0", "cflMin",
                                  "cflMax", "cflGrowth", "cflBackoff",
                                  "localTimeStep", "cflAdapt", "reportEvery"})
                if (!sd.has(k))
                    cfFatal(std::string("compressible: steady{} must declare '") + k
                            + "' -- no steady control is defaulted");
            steadyCtl.maxIter = static_cast<int>(sd.getInt("maxIter"));
            steadyCtl.residualTol = sd.getScalar("residualTol");
            steadyCtl.cfl0 = sd.getScalar("cfl0");
            steadyCtl.cflMin = sd.getScalar("cflMin");
            steadyCtl.cflMax = sd.getScalar("cflMax");
            steadyCtl.cflGrowth = sd.getScalar("cflGrowth");
            steadyCtl.cflBackoff = sd.getScalar("cflBackoff");
            steadyCtl.reportEvery = static_cast<int>(sd.getInt("reportEvery"));
            auto steadyBool = [&](const char* key) -> bool
            {
                const std::string w = sd.getWord(key);
                if (w == "true") return true;
                if (w == "false") return false;
                cfFatal(std::string("compressible: steady ") + key
                        + " must be true or false, got '" + w + "'");
                return false;
            };
            steadyCtl.localTimeStep = steadyBool("localTimeStep");
            steadyCtl.cflAdapt = steadyBool("cflAdapt");
            if (steadyCtl.maxIter < 1)
                cfFatal("compressible: steady maxIter must be at least 1");
            if (steadyCtl.reportEvery < 1)
                cfFatal("compressible: steady reportEvery must be at least 1");
            if (!(steadyCtl.residualTol > 0.0)
                || !std::isfinite(steadyCtl.residualTol))
                cfFatal("compressible: steady residualTol must be positive and finite");
            if (!(steadyCtl.cfl0 > 0.0) || !std::isfinite(steadyCtl.cfl0))
                cfFatal("compressible: steady cfl0 must be positive and finite");
            if (!(steadyCtl.cflMin > 0.0) || !std::isfinite(steadyCtl.cflMin))
                cfFatal("compressible: steady cflMin must be positive and finite");
            if (!(steadyCtl.cflMax > 0.0) || !std::isfinite(steadyCtl.cflMax))
                cfFatal("compressible: steady cflMax must be positive and finite");
            if (!(steadyCtl.cflMin <= steadyCtl.cfl0
                  && steadyCtl.cfl0 <= steadyCtl.cflMax))
                cfFatal("compressible: steady needs cflMin <= cfl0 <= cflMax");
            if (!(steadyCtl.cflGrowth > 1.0) || !std::isfinite(steadyCtl.cflGrowth))
                cfFatal("compressible: steady cflGrowth must exceed 1");
            if (!(steadyCtl.cflBackoff > 0.0 && steadyCtl.cflBackoff < 1.0)
                || !std::isfinite(steadyCtl.cflBackoff))
                cfFatal("compressible: steady cflBackoff must lie in (0, 1)");
            if (steadyCtl.cflMax > impMaxCfl)
                cfFatal("compressible: steady cflMax exceeds implicit maxCfl");
        }

        // 5.416 (W4): second-order reconstruction, opt-in. Absent (every
        // existing case) the Riemann problem is fed the cell values, which is
        // the first-order Godunov path the standing checker mirrors cell by
        // cell. `scheme muscl` extrapolates both sides of every internal face
        // from the two cells that share it, through the kernel's own limited
        // slope (`reconstruction::musclFaceValues`), which clamps each face
        // value to the range of those two cells -- so the states the Riemann
        // solver sees can never leave the interval the cells already occupy,
        // and positivity is inherited rather than patched.
        const bool muscl = caseDict.has("reconstruction")
            && caseDict.getDict("reconstruction").getWordOr("scheme", "none") == "muscl";
        if (caseDict.has("reconstruction"))
        {
            const std::string sc = caseDict.getDict("reconstruction").getWordOr("scheme", "none");
            if (sc != "none" && sc != "muscl")
                cfFatal("compressible: reconstruction scheme must be none or muscl,"
                        " got '" + sc + "'");
        }
        if (mixtureOn && muscl)
            cfFatal("compressible: mixture{} conflicts with reconstruction scheme"
                    " muscl -- face reconstruction of the species mass fractions"
                    " is not priced");
        const reconstruction::Limiter limiter = muscl
            ? reconstruction::parseLimiter(
                  caseDict.getDict("reconstruction").getWordOr("limiter", "minmod"))
            : reconstruction::Limiter::Minmod;

        const std::string vtk = caseDict.has("output")
                                  ? caseDict.getDict("output").getWordOr("vtk", "")
                                  : "";

        // 5.445: characteristic (Riemann-invariant) open boundaries. Absent --
        // every existing case -- every boundary face stays the slip wall the
        // app has always used. Declared per patch with a far-field state, the
        // face solves the Riemann problem against a ghost built from the
        // invariants: the characteristics that LEAVE the domain carry the
        // interior state, the ones that ENTER carry the far field, so a wave
        // reaching the boundary goes out and nothing comes back.
        struct FarField
        {
            scalar rho = 0, p = 0, c = 0;
            Vector vel = Vector::zero();
        };
        std::vector<FarField> charPatch(static_cast<std::size_t>(mesh.nPatches()));
        std::vector<char> charOn(static_cast<std::size_t>(mesh.nPatches()), 0);
        if (caseDict.has("characteristic"))
        {
            if (mixtureOn)
                cfFatal("compressible: characteristic boundaries carry the"
                        " single-gas Riemann invariants un +- 2c/(gamma-1) --"
                        " the mixture arm does not price them");
            if (realGas)
                cfFatal("compressible: characteristic boundaries price the ideal-gas"
                        " Riemann invariants un +- 2c/(gamma-1); the real-gas arm does"
                        " not carry them -- refuse, do not half-honour");
            const Dictionary& cd = caseDict.getDict("characteristic");
            for (const auto& name : cd.keys())
            {
                const label pid = mesh.patchIdByName(name);
                if (pid < 0)
                    cfFatal("characteristic: no patch named '" + name + "'");
                const Dictionary& fd = cd.getDict(name);
                for (const std::string& k : fd.keys())
                {
                    if (k == "rho" || k == "p" || k == "velocity") continue;
                    cfFatal("characteristic: unknown key '" + k + "' in patch '"
                            + name + "'");
                }
                FarField ff;
                ff.rho = fd.getScalar("rho");
                ff.p = fd.getScalar("p");
                const auto vl = fd.getScalarList("velocity");
                if (vl.size() != 3)
                    cfFatal("characteristic: velocity needs three components");
                ff.vel = Vector{vl[0], vl[1], vl[2]};
                if (!(ff.rho > 0.0) || !(ff.p > 0.0))
                    cfFatal("characteristic: far field needs positive rho and p");
                ff.c = std::sqrt(gamma * ff.p / ff.rho);
                charPatch[static_cast<std::size_t>(pid)] = ff;
                charOn[static_cast<std::size_t>(pid)] = 1;
            }
        }
        std::vector<label> facePatch(static_cast<std::size_t>(mesh.nFaces()), -1);
        for (label patch = 0; patch < mesh.nPatches(); ++patch)
        {
            const polyMesh::Patch& pa = mesh.patches()[static_cast<std::size_t>(patch)];
            for (label f = pa.start; f < pa.start + pa.size; ++f)
                facePatch[static_cast<std::size_t>(f)] = patch;
        }

        const label n = mesh.nCells();
        const Field<scalar>& vol = mesh.cellVolumes();
        const Field<Vector>& sf = mesh.faceSf();
        const Field<scalar>& magSf = mesh.faceAreas();
        const Field<label>& owner = mesh.owner();
        const Field<label>& neighbour = mesh.neighbour();
        const label nInt = mesh.nInternalFaces();

        // 5.553 (STEADY): effective cell volumes, face areas and face area
        // vectors. Without nozzle{} they equal the mesh arrays (byte-identical
        // standing paths); with nozzle{} the axial faces carry A(x_f) and the
        // cell volume A(x_c) dx, and nozzleLeft/Right hold the two bounding
        // cross-sections for the quasi-1D p dA/dx momentum source.
        std::vector<scalar> volEff(vol.begin(), vol.end());
        std::vector<scalar> faceAreaEff(magSf.begin(), magSf.end());
        std::vector<Vector> sfEff(sf.begin(), sf.end());
        std::vector<scalar> nozzleLeft(static_cast<std::size_t>(n), 0.0);
        std::vector<scalar> nozzleRight(static_cast<std::size_t>(n), 0.0);
        if (nozzleOn)
        {
            scalar A0 = 0.0;
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                const Vector nHat = sf[f] / magSf[f];
                if (std::abs(nHat.x) <= 0.999) continue;
                if (A0 == 0.0) A0 = magSf[f];
                else if (std::abs(magSf[f] - A0) > 1e-9 * A0)
                    cfFatal("compressible: nozzle{} needs a uniform cross-section"
                            " block mesh along x");
            }
            if (!(A0 > 0.0))
                cfFatal("compressible: nozzle{} found no x-normal mesh face");
            const Field<Vector>& cc = mesh.cellCentres();
            const Field<Vector>& fc = mesh.faceCentres();
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                const Vector nHat = sf[f] / magSf[f];
                if (std::abs(nHat.x) <= 0.999) continue;
                const scalar aa = nozzle.value(fc[f].x);
                faceAreaEff[f] = aa;
                sfEff[f] = sf[f] * (aa / magSf[f]);
            }
            for (label i = 0; i < n; ++i)
            {
                const scalar dx = vol[i] / A0;
                const scalar aa = nozzle.value(cc[i].x);
                volEff[i] = vol[i] * (aa / A0);
                nozzleLeft[i] = nozzle.value(cc[i].x - 0.5 * dx);
                nozzleRight[i] = nozzle.value(cc[i].x + 0.5 * dx);
            }
        }

        // face-normal distances for the CFL guard: on a general polyhedral
        // mesh V/maxFaceArea is not the distance a wave has to cross, so the
        // guard reads the smallest normal centre-to-centre / centre-to-face
        // distance the flux actually sees.

        std::vector<scalar> massV(n), energyV(n);
        std::vector<Vector> momV(n);
        // 5.555 (COMPMULTI): extensive per-species masses mY_k (kg) carried
        // beside the total mass when mixture{} is declared; empty otherwise.
        std::vector<std::vector<scalar>> specMass;
        if (mixtureOn)
            specMass.assign(nSpec, std::vector<scalar>(static_cast<std::size_t>(n), 0.0));
        for (label i = 0; i < n; ++i)
        {
            const Vector& xc = mesh.cellCentres()[i];
            const bool leftSide = xc.x < xDiaphragm;
            const scalar rho0 = leftSide ? rhoLi : rhoRi;
            const scalar p0 = leftSide ? pLi : pRi;
            const scalar vx0 = leftSide ? uLi : uRi;
            if (mixtureOn)
            {
                scalar rho = rho0, p = p0, vx = vx0;
                std::vector<scalar> Y = leftSide ? YL : YR;
                int hit = -1;
                for (std::size_t r = 0; r < regions.size(); ++r)
                {
                    const MixRegion& g = regions[r];
                    const bool inside = g.circle
                        ? mag(xc - g.center) <= g.radius
                        : (xc.x >= g.x0 && xc.x < g.x1);
                    if (!inside) continue;
                    if (hit >= 0)
                        cfFatal("compressible: initial regions '"
                                + regions[static_cast<std::size_t>(hit)].name
                                + "' and '" + g.name + "' overlap in cell "
                                + std::to_string(static_cast<long long>(i)));
                    hit = static_cast<int>(r);
                    rho = g.rho;
                    p = g.p;
                    vx = g.u.x;
                    Y = g.Y;
                }
                const Vector u(vx, 0.0, 0.0);
                scalar T0 = 0.0, e0 = 0.0;
                compMix.seed(rho, p, Y, T0, e0);
                massV[i] = rho * volEff[i];
                momV[i] = rho * u * volEff[i];
                energyV[i] = rho * (e0 + 0.5 * dot(u, u)) * volEff[i];
                for (std::size_t k = 0; k < nSpec; ++k)
                    specMass[k][static_cast<std::size_t>(i)] = rho * Y[k] * volEff[i];
                continue;
            }
            const scalar rho = rho0;
            const scalar p = p0;
            const Vector u(vx0, 0.0, 0.0);
            massV[i] = rho * volEff[i];
            momV[i] = rho * u * volEff[i];
            energyV[i] = rho * (realGas ? eos->internalEnergy(rho, p)
                                        : p / ((gamma - 1.0) * rho)
                              + 0.5 * dot(u, u)) * volEff[i];
        }

        scalar mass0 = 0, energy0 = 0, mom0x = 0;
        for (label i = 0; i < n; ++i)
        {
            mass0 += massV[i];
            energy0 += energyV[i];
            mom0x += momV[i].x;
        }

        const int nSteps = steadyOn ? 0
            : static_cast<int>(std::lround(endTime / dt));
        if (mixtureOn)
            log::info("euler start: cells ", n, " mass ", num(mass0), " mom ", num(mom0x),
                      " energy ", num(energy0), " dt ", num(dt), " endTime ", num(endTime),
                      " mixture species ", static_cast<int>(nSpec));
        else if (prMix)
            log::info("euler start: cells ", n, " mass ", num(mass0), " mom ", num(mom0x),
                      " energy ", num(energy0), " dt ", num(dt), " endTime ", num(endTime),
                      " eos pengRobinsonMixture");
        else
            log::info("euler start: cells ", n, " mass ", num(mass0), " mom ", num(mom0x),
                      " energy ", num(energy0), " dt ", num(dt), " endTime ", num(endTime),
                      realGas ? " eos pengRobinson" : " gamma ", realGas ? "" : num(gamma));
        if (eosReport && !realGas)
            log::info("compressible eos: gamma ", num(ideal->gamma), " R ", num(ideal->R),
                      " transport mu ", num(transport.mu), " kappa ", num(transport.kappa));
        if (pureRealGas)
            log::info("compressible eos: pengRobinson Tc ", num(pr->Tc),
                      " Pc ", num(pr->Pc), " omega ", num(pr->omega),
                      " M ", num(pr->molarMass),
                      " transport mu ", num(transport.mu), " kappa ", num(transport.kappa));
        if (prMix)
            log::info("compressible eos: pengRobinsonMixture components ",
                      static_cast<int>(prMix->mix.size()),
                      " molarMass ", num(prMix->molarMass), " bMix ", num(prMix->bMix),
                      " cpA ", num(prMix->cpA), " cpB ", num(prMix->cpB),
                      " transport mu ", num(transport.mu), " kappa ", num(transport.kappa));
        if (rgTransport.declared)
            log::info("compressible transport: viscosity ",
                      rgTransport.hasViscosity ? "lbc" : "none",
                      " conductivity ", rgTransport.conductivityName());
        // 5.555 (COMPMULTI): echo the declared mixture: species EOS data,
        // the one-step reaction (when declared) and the initial regions.
        if (mixtureOn)
        {
            log::info("compressible mixture: species ", static_cast<int>(nSpec),
                      " ideal ", compMix.allIdeal() ? "true" : "false",
                      " reacting ", compMix.reacting ? "true" : "false");
            for (std::size_t k = 0; k < nSpec; ++k)
            {
                const compressible::CompositionMixture::Species& sp = compMix.species[k];
                if (!sp.real)
                    log::info("compressible mixture species: ", sp.name,
                              " eos idealGas gamma ", num(sp.gamma), " R ",
                              num(sp.gasConstant), " molarMass ", num(sp.molarMass));
                else
                    log::info("compressible mixture species: ", sp.name,
                              " eos pengRobinson Tc ", num(sp.pr.Tc), " Pc ",
                              num(sp.pr.Pc), " omega ", num(sp.pr.omega), " M ",
                              num(sp.pr.molarMass), " cpA ", num(sp.pr.cpA),
                              " cpB ", num(sp.pr.cpB));
            }
            if (compMix.reacting)
                log::info("compressible reaction: fuel ",
                          compMix.species[compMix.fuelIndex].name, " oxidiser ",
                          compMix.species[compMix.oxidiserIndex].name, " product ",
                          compMix.species[compMix.productIndex].name, " A ",
                          num(compMix.preExponential), " Ea ",
                          num(compMix.activationEnergy), " s ",
                          num(compMix.stoichiometry), " q ",
                          num(compMix.heatRelease));
            for (const MixRegion& g : regions)
            {
                if (g.circle)
                    log::info("compressible mixture region: ", g.name,
                              " circle center (", num(g.center.x), " ",
                              num(g.center.y), " ", num(g.center.z), ") radius ",
                              num(g.radius), " rho ", num(g.rho), " p ", num(g.p),
                              " u ", num(g.u.x));
                else
                    log::info("compressible mixture region: ", g.name, " slab x0 ",
                              num(g.x0), " x1 ", num(g.x1), " rho ", num(g.rho),
                              " p ", num(g.p), " u ", num(g.u.x));
            }
        }
        // 5.554 (REALTRANS): the phFlash route. The declared (p, h) probe is
        // flashed with the case's own mixture through pvt::phFlash (declared
        // cP coefficients, reference temperature and bracket, nothing
        // defaulted) and logged before the march; a non-converged flash is a
        // fatal error, never a silent fallback.
        if (probeOn)
        {
            const Dictionary& pd = caseDict.getDict("thermoProbe");
            for (const std::string& k : pd.keys())
                if (k != "p" && k != "h" && k != "Tmin" && k != "Tmax"
                    && k != "referenceT")
                    cfFatal("compressible: unknown key '" + k + "' in thermoProbe{}");
            for (const char* k : {"p", "h", "Tmin", "Tmax", "referenceT"})
                if (!pd.has(k))
                    cfFatal(std::string("compressible: thermoProbe{} must declare '")
                            + k + "' -- no flash control is defaulted");
            const scalar probeP = pd.getScalar("p");
            const scalar probeH = pd.getScalar("h");
            const scalar probeTmin = pd.getScalar("Tmin");
            const scalar probeTmax = pd.getScalar("Tmax");
            const scalar probeRefT = pd.getScalar("referenceT");
            if (!std::isfinite(probeP) || !(probeP > 0.0))
                cfFatal("compressible: thermoProbe p must be finite and positive");
            if (!std::isfinite(probeH))
                cfFatal("compressible: thermoProbe h must be finite");
            if (!std::isfinite(probeTmin) || !(probeTmin > 0.0)
                || !std::isfinite(probeTmax) || !(probeTmax > probeTmin))
                cfFatal("compressible: thermoProbe needs finite 0 < Tmin < Tmax");
            if (!std::isfinite(probeRefT) || !(probeRefT > 0.0))
                cfFatal("compressible: thermoProbe referenceT must be finite and"
                        " positive");
            pvt::EnthalpyModel em;
            em.referenceT = probeRefT;
            em.cpA = prMix->componentCpA;
            em.cpB = prMix->componentCpB;
            const pvt::PhResult ph = pvt::phFlash(prMix->mix, probeP, probeH, em,
                                                  probeTmin, probeTmax);
            if (!ph.converged)
                cfFatal("compressible: thermoProbe phFlash did not converge: "
                        + ph.message);
            log::info("compressible thermoProbe: phFlash T ", num(ph.T), " p ",
                      num(probeP), " hTarget ", num(probeH), " enthalpy ",
                      num(ph.enthalpy), " residual ", num(ph.residual),
                      " iterations ", ph.iterations, " vaporFraction ",
                      num(ph.flash.vaporFraction), " singlePhase ",
                      ph.flash.singlePhase ? "true" : "false");
        }
        if (implicitBe)
            log::info("implicit: scheme backwardEuler newtonTol ", num(impCtl.newtonTol),
                      " maxNewton ", impCtl.maxNewton, " gmresTol ", num(impCtl.gmresTol),
                      " gmresRestart ", impCtl.gmresRestart, " gmresMax ", impCtl.gmresMax,
                      " lineSearchMax ", impCtl.lineSearchMax, " maxCfl ", num(impMaxCfl));
        if (implicitBe && impPrecond == "lusgs")
            log::info("implicit preconditioner: lusgs");
        if (steadyOn)
            log::info("steady: maxIter ", steadyCtl.maxIter, " residualTol ",
                      num(steadyCtl.residualTol), " cfl0 ", num(steadyCtl.cfl0),
                      " cflMin ", num(steadyCtl.cflMin), " cflMax ",
                      num(steadyCtl.cflMax), " cflGrowth ", num(steadyCtl.cflGrowth),
                      " cflBackoff ", num(steadyCtl.cflBackoff),
                      " localTimeStep ", steadyCtl.localTimeStep ? "true" : "false",
                      " cflAdapt ", steadyCtl.cflAdapt ? "true" : "false",
                      " reportEvery ", steadyCtl.reportEvery);
        if (nozzleOn)
        {
            scalar aMin = nozzle.area.front(), aMax = nozzle.area.front();
            for (const scalar aa : nozzle.area)
            {
                aMin = std::min(aMin, aa);
                aMax = std::max(aMax, aa);
            }
            log::info("nozzle: quasi-1D area table points ", nozzle.x.size(),
                      " x ", num(nozzle.x.front()), " to ", num(nozzle.x.back()),
                      " area ", num(aMin), " to ", num(aMax));
        }

        std::vector<scalar> rho(n), p(n), c(n);
        std::vector<Vector> vel(n);
        // 5.555 (COMPMULTI): cell temperature of the mixture closure (written
        // by primitives() only when mixture{} is declared).
        std::vector<scalar> Tcell(static_cast<std::size_t>(n), 0.0);

        auto primitives = [&]()
        {
            for (label i = 0; i < n; ++i)
            {
                rho[i] = massV[i] / volEff[i];
                vel[i] = momV[i] / massV[i];
                const scalar e = energyV[i] / massV[i] - 0.5 * dot(vel[i], vel[i]);
                if (mixtureOn)
                {
                    std::vector<scalar> Y(nSpec);
                    for (std::size_t k = 0; k < nSpec; ++k)
                        Y[k] = specMass[k][static_cast<std::size_t>(i)] / massV[i];
                    compMix.state(rho[i], e, Y, Tcell[i], p[i], c[i]);
                    continue;
                }
                // 5.447: the ideal arm keeps the closed forms with their exact
                // operation order (bit-identical to the standing checkers); the
                // PR arm inverts its own conserved state per cell -- once per
                // cell per stage, the budget the EOS is defined for.
                p[i] = realGas ? eos->pressure(rho[i], energyV[i] / volEff[i],
                                               momV[i] / volEff[i])
                               : (gamma - 1.0) * rho[i] * e;
                c[i] = realGas ? eos->soundSpeed(rho[i], p[i])
                               : std::sqrt(gamma * p[i] / rho[i]);
            }
        };

        // The semi-discrete right-hand side L(q) = -div Phi(q), evaluated on an
        // arbitrary conservative state (m, mom, e). For `euler` this is called on
        // the real state once per step -- the identical arithmetic the pre-5.423
        // loop ran inline, so the first-order arm stays byte for byte. For `rk2` it
        // is called on two stages of the SSP average. Increments dm/dmom/dE are the
        // cell totals dU/dt (no dt applied); wallRaw is sum (p Sf).x (no dt).
        // 5.555: the optional mY/dmY pair carries the extensive species masses
        // and their rate through the same operator when mixture{} is declared.
        auto computeRHS = [&](const std::vector<scalar>& m, const std::vector<Vector>& mom,
                              const std::vector<scalar>& e,
                              std::vector<scalar>& rhoT, std::vector<scalar>& pT,
                              std::vector<scalar>& cT, std::vector<Vector>& velT,
                              std::vector<scalar>& dm, std::vector<Vector>& dmom,
                              std::vector<scalar>& dE, scalar& wallRaw,
                              scalar& amax, scalar& cflMax, bool enforceCfl,
                              const std::vector<signed char>* charBranch = nullptr,
                              const std::vector<std::vector<scalar>>* mY = nullptr,
                              std::vector<std::vector<scalar>>* dmY = nullptr) -> bool
        {
            std::vector<scalar> TT;
            if (mixtureOn)
            {
                TT.assign(static_cast<std::size_t>(n), 0.0);
                for (label i = 0; i < n; ++i)
                {
                    rhoT[i] = m[i] / volEff[i];
                    velT[i] = mom[i] / m[i];
                    const scalar ee = e[i] / m[i] - 0.5 * dot(velT[i], velT[i]);
                    std::vector<scalar> Y(nSpec);
                    for (std::size_t k = 0; k < nSpec; ++k)
                        Y[k] = (*mY)[k][static_cast<std::size_t>(i)] / m[i];
                    compMix.state(rhoT[i], ee, Y, TT[static_cast<std::size_t>(i)],
                                  pT[i], cT[i]);
                }
            }
            else
            {
                for (label i = 0; i < n; ++i)
                {
                    rhoT[i] = m[i] / volEff[i];
                    velT[i] = mom[i] / m[i];
                    const scalar ee = e[i] / m[i] - 0.5 * dot(velT[i], velT[i]);
                    pT[i] = realGas ? eos->pressure(rhoT[i], e[i] / volEff[i],
                                                    mom[i] / volEff[i])
                                    : (gamma - 1.0) * rhoT[i] * ee;
                    cT[i] = realGas ? eos->soundSpeed(rhoT[i], pT[i])
                                    : std::sqrt(gamma * pT[i] / rhoT[i]);
                }
            }
            amax = 0;
            for (label i = 0; i < n; ++i) amax = std::max(amax, mag(velT[i]) + cT[i]);
            if (!std::isfinite(amax) || amax <= 0) return false;
            cflMax = 0;
            const Field<Vector>& distVec = mesh.deltaCoeffVec();
            for (label f = 0; f < mesh.nFaces(); ++f)
            {
                const label o = owner[f];
                const Vector nHat = sf[f] / magSf[f];
                const scalar dn = std::abs(dot(distVec[f], nHat));
                if (!(dn > 0.0)) continue;
                const scalar aO = std::abs(dot(velT[o], nHat)) + cT[o];
                scalar aFace = aO;
                if (f < nInt)
                {
                    const label nn = neighbour[f];
                    aFace = std::max(aFace, std::abs(dot(velT[nn], nHat)) + cT[nn]);
                }
                cflMax = std::max(cflMax, aFace * dt / dn);
            }
            // 5.479: the explicit arms keep their stability guard; the implicit
            // arm evaluates the same flux operator at any CFL and enforces its
            // own declared maxCfl outside instead.
            if (enforceCfl && cflMax > 1.0 + 1e-12) return false;

            // 5.416 (W4): the face states the Riemann solver is fed. First order
            // takes the cell values; MUSCL extrapolates the upwind side with `phi`
            // and the other side with `-phi`. The mass flux picking the upwind side
            // is the first-order one, so the two arms agree on upwinding and differ
            // only in the reconstruction.
            Field<scalar> rL, rR, pL, pR, uxL, uxR, uyL, uyR, uzL, uzR;
            if (muscl)
            {
                Field<scalar> phiFace(static_cast<std::size_t>(mesh.nFaces()), 0.0);
                for (label f = 0; f < nInt; ++f)
                {
                    const label o = owner[f], nn = neighbour[f];
                    const Vector nHat = sf[f] / magSf[f];
                    phiFace[static_cast<std::size_t>(f)] =
                        0.5 * (rhoT[o] * dot(velT[o], nHat) + rhoT[nn] * dot(velT[nn], nHat))
                        * faceAreaEff[f];
                }
                Field<scalar> rhoF(rhoT.begin(), rhoT.end());
                Field<scalar> pF(pT.begin(), pT.end());
                Field<scalar> uxF(static_cast<std::size_t>(n)), uyF(static_cast<std::size_t>(n)),
                            uzF(static_cast<std::size_t>(n));
                for (label i = 0; i < n; ++i)
                {
                    uxF[static_cast<std::size_t>(i)] = velT[i].x;
                    uyF[static_cast<std::size_t>(i)] = velT[i].y;
                    uzF[static_cast<std::size_t>(i)] = velT[i].z;
                }
                Field<scalar> phiNeg(phiFace.size(), 0.0);
                for (std::size_t i = 0; i < phiFace.size(); ++i) phiNeg[i] = -phiFace[i];
                const Field<scalar> rhoUp = reconstruction::musclFaceValues(mesh, rhoF, phiFace, limiter);
                const Field<scalar> rhoDn = reconstruction::musclFaceValues(mesh, rhoF, phiNeg, limiter);
                const Field<scalar> pUp = reconstruction::musclFaceValues(mesh, pF, phiFace, limiter);
                const Field<scalar> pDn = reconstruction::musclFaceValues(mesh, pF, phiNeg, limiter);
                const Field<scalar> uxUp = reconstruction::musclFaceValues(mesh, uxF, phiFace, limiter);
                const Field<scalar> uxDn = reconstruction::musclFaceValues(mesh, uxF, phiNeg, limiter);
                const Field<scalar> uyUp = reconstruction::musclFaceValues(mesh, uyF, phiFace, limiter);
                const Field<scalar> uyDn = reconstruction::musclFaceValues(mesh, uyF, phiNeg, limiter);
                const Field<scalar> uzUp = reconstruction::musclFaceValues(mesh, uzF, phiFace, limiter);
                const Field<scalar> uzDn = reconstruction::musclFaceValues(mesh, uzF, phiNeg, limiter);
                rL = rhoUp; rR = rhoDn; pL = pUp; pR = pDn;
                uxL = uxUp; uxR = uxDn; uyL = uyUp; uyR = uyDn; uzL = uzUp; uzR = uzDn;
            }

            for (label f = 0; f < nInt; ++f)
            {
                const label o = owner[f], nn = neighbour[f];
                const Vector nHat = sf[f] / magSf[f];
                Flux phi;
                if (!muscl)
                {
                    if (mixtureOn || realGas)
                    {
                        // 5.447: the gamma-free star region consumes each
                        // side's own acoustic data; the library State/Flux
                        // mirror the app-local ones field for field. 5.555: the
                        // mixture arm feeds it the per-cell composition sound
                        // speed and pressure of the HEM closure (Gamma_K =
                        // rho c^2/p = gamma_mix for an ideal mixture).
                        const compressible::Flux g = compressible::hllcAcoustic(
                            {rhoT[o], rhoT[o] * velT[o], e[o] / volEff[o]}, pT[o], velT[o], cT[o],
                            {rhoT[nn], rhoT[nn] * velT[nn], e[nn] / volEff[nn]}, pT[nn], velT[nn], cT[nn],
                            nHat);
                        phi = {g.mass, g.mom, g.energy};
                    }
                    else
                    {
                        phi = hllc({rhoT[o], rhoT[o] * velT[o], e[o] / volEff[o]},
                                   pT[o], velT[o], cT[o],
                                   {rhoT[nn], rhoT[nn] * velT[nn], e[nn] / volEff[nn]},
                                   pT[nn], velT[nn], cT[nn], nHat, gamma);
                    }
                }
                else
                {
                    const std::size_t u = static_cast<std::size_t>(f);
                    const bool ownerUp =
                        0.5 * (rhoT[o] * dot(velT[o], nHat) + rhoT[nn] * dot(velT[nn], nHat))
                        >= 0.0;
                    const scalar ra = ownerUp ? rL[u] : rR[u];
                    const scalar rb = ownerUp ? rR[u] : rL[u];
                    const scalar pa = ownerUp ? pL[u] : pR[u];
                    const scalar pb = ownerUp ? pR[u] : pL[u];
                    const Vector va(ownerUp ? uxL[u] : uxR[u], ownerUp ? uyL[u] : uyR[u],
                                    ownerUp ? uzL[u] : uzR[u]);
                    const Vector vb(ownerUp ? uxR[u] : uxL[u], ownerUp ? uyR[u] : uyL[u],
                                    ownerUp ? uzR[u] : uzL[u]);
                    // 5.447: on the PR arm the reconstructed face states get
                    // their own sound speed and energy seed from the EOS (the
                    // per-cell p/c budget above is already paid; these are the
                    // face evaluations the reconstruction created).
                    const scalar ca = realGas ? eos->soundSpeed(ra, pa)
                                              : std::sqrt(gamma * pa / ra);
                    const scalar cb = realGas ? eos->soundSpeed(rb, pb)
                                              : std::sqrt(gamma * pb / rb);
                    const scalar ea = realGas ? ra * eos->internalEnergy(ra, pa)
                                              : pa / (gamma - 1.0);
                    const scalar eb = realGas ? rb * eos->internalEnergy(rb, pb)
                                              : pb / (gamma - 1.0);
                    const State sa{ra, ra * va, ea + 0.5 * ra * dot(va, va)};
                    const State sb{rb, rb * vb, eb + 0.5 * rb * dot(vb, vb)};
                    if (realGas)
                    {
                        const compressible::Flux g = compressible::hllcAcoustic(
                            {sa.rho, sa.mom, sa.rhoE}, pa, va, ca,
                            {sb.rho, sb.mom, sb.rhoE}, pb, vb, cb, nHat);
                        phi = {g.mass, g.mom, g.energy};
                    }
                    else
                    {
                        phi = hllc(sa, pa, va, ca, sb, pb, vb, cb, nHat, gamma);
                    }
                }
                const Flux face{phi.mass * faceAreaEff[f], phi.mom * faceAreaEff[f],
                                 phi.energy * faceAreaEff[f]};
                dm[o] -= face.mass;
                dmom[o] -= face.mom;
                dE[o] -= face.energy;
                dm[nn] += face.mass;
                dmom[nn] += face.mom;
                dE[nn] += face.energy;
                // 5.555 (COMPMULTI): species mass fractions ride the SAME
                // HLLC mass flux, upwinded by its sign, so an interface at a
                // stationary contact carries zero species flux and the phase
                // masses stay bounded whenever the mass update is.
                if (mixtureOn && dmY)
                {
                    const scalar fm = face.mass;
                    const label up = fm > 0.0 ? o : (fm < 0.0 ? nn : -1);
                    if (up >= 0)
                    {
                        const scalar mUp = m[up];
                        for (std::size_t k = 0; k < nSpec; ++k)
                        {
                            const scalar fk = fm
                                * ((*mY)[k][static_cast<std::size_t>(up)] / mUp);
                            (*dmY)[k][static_cast<std::size_t>(o)] -= fk;
                            (*dmY)[k][static_cast<std::size_t>(nn)] += fk;
                        }
                    }
                }
            }
            for (label f = nInt; f < mesh.nFaces(); ++f)
            {
                const label o = owner[f];
                const label pid = facePatch[static_cast<std::size_t>(f)];
                if (pid < 0 || !charOn[static_cast<std::size_t>(pid)])
                {
                    dmom[o] -= pT[o] * sfEff[f];
                    wallRaw += (pT[o] * sfEff[f]).x;
                    continue;
                }
                // 5.445: the ghost state carries the far field's incoming
                // characteristics and the interior's outgoing ones. With
                // J+ = un + 2c/(gamma-1) leaving and J- = un - 2c/(gamma-1)
                // entering at a subsonic face, the face's speed and sound
                // speed follow from the pair; entropy and tangential velocity
                // follow the flow direction (interior out, far field in).
                const FarField& ff = charPatch[static_cast<std::size_t>(pid)];
                const Vector nHat = sf[f] / magSf[f];
                const Vector vi = velT[o];
                const scalar un = dot(vi, nHat);
                const scalar unG = dot(ff.vel, nHat);
                scalar rhoF, pF, cF;
                Vector vF;
                // 5.486 (IMPOPEN): the implicit Newton freezes the boundary
                // BRANCH (1 supersonic outflow, 2 supersonic inflow,
                // 3 subsonic outflow, 4 subsonic inflow) at the step start;
                // the branch-free residual (explicit arms, null pointer) keeps
                // the original inline choice bit for bit. Within a branch the
                // ghost still rides the live interior invariants, so the
                // residual is smooth for the FD Jacobian.
                const int br = charBranch
                    ? static_cast<int>((*charBranch)[static_cast<std::size_t>(f)]) : 0;
                const bool supOut = br != 0 ? br == 1 : un >= cT[o];
                const bool supIn = br != 0 ? br == 2 : un <= -ff.c;
                if (supOut)                 // supersonic outflow: all interior
                {
                    rhoF = rhoT[o]; pF = pT[o]; cF = cT[o]; vF = vi;
                }
                else if (supIn)             // supersonic inflow: all far field
                {
                    rhoF = ff.rho; pF = ff.p; cF = ff.c; vF = ff.vel;
                }
                else
                {
                    const scalar Jp = un + 2.0 * cT[o] / (gamma - 1.0);
                    const scalar Jm = unG - 2.0 * ff.c / (gamma - 1.0);
                    const scalar uF = 0.5 * (Jp + Jm);
                    cF = 0.25 * (gamma - 1.0) * (Jp - Jm);
                    if (!(cF > 0.0))
                        cfFatal("characteristic: the invariant pair gave a"
                                " non-positive sound speed -- the far field and"
                                  " the interior state cannot be joined by a"
                                    " subsonic boundary");
                    const bool subOut = br != 0 ? br == 3 : un > 0.0;
                    if (subOut)     // subsonic outflow: interior entropy/tangent
                    {
                        rhoF = rhoT[o] * std::pow(cF / cT[o], 2.0 / (gamma - 1.0));
                        vF = (vi - nHat * un) + nHat * uF;
                    }
                    else            // subsonic inflow: far-field entropy/tangent
                    {
                        rhoF = ff.rho * std::pow(cF / ff.c, 2.0 / (gamma - 1.0));
                        vF = (ff.vel - nHat * unG) + nHat * uF;
                    }
                    pF = rhoF * cF * cF / gamma;
                }
                const State sG{rhoF, rhoF * vF,
                               pF / (gamma - 1.0) + 0.5 * rhoF * dot(vF, vF)};
                const Flux phi = hllc({rhoT[o], rhoT[o] * vi, e[o] / volEff[o]},
                                       pT[o], vi, cT[o],
                                       sG, pF, vF, cF, nHat, gamma);
                dm[o] -= phi.mass * faceAreaEff[f];
                dmom[o] -= phi.mom * faceAreaEff[f];
                dE[o] -= phi.energy * faceAreaEff[f];
            }

            // 5.553 (STEADY): quasi-1D pressure source on the axial momentum
            // p (A_right - A_left); absent nozzle{} it is not even evaluated.
            if (nozzleOn)
            {
                for (label i = 0; i < n; ++i)
                    dmom[i].x += pT[i] * (nozzleRight[i] - nozzleLeft[i]);
            }

            if (transport.viscous() || transport.conducting())
            {
                if (transport.viscous())
                {
                    Field<Vector> velField(static_cast<std::size_t>(n));
                    for (label i = 0; i < n; ++i)
                        velField[static_cast<std::size_t>(i)] = velT[i];
                    Field<Vector> gradU[3];
                    compressible::velocityGradients(mesh, velField, "corrected", gradU);
                    const Field<Vector> divTau =
                        compressible::viscousStressDivergence(mesh, gradU, transport.mu);
                    for (label i = 0; i < n; ++i)
                    {
                        dmom[i] += divTau[i] * volEff[i];
                        dE[i] += dot(velT[i], divTau[i]) * volEff[i];
                    }
                }
                if (transport.conducting())
                {
                    if (!realGas && !(ideal->R > 0.0))
                        cfFatal("compressible: heatFlux requires eos{ R ... }");
                    Field<scalar> T(static_cast<std::size_t>(n));
                    for (label i = 0; i < n; ++i)
                        T[static_cast<std::size_t>(i)] = eos->temperature(pT[i], rhoT[i]);
                    const Field<Vector> gradT = compressible::cellGradient(mesh, T, "corrected");
                    const Field<scalar> divQ =
                        compressible::heatFluxDivergence(mesh, gradT, transport.kappa);
                    for (label i = 0; i < n; ++i)
                        dE[i] += divQ[i] * volEff[i];
                }
            }
            // 5.554 (REALTRANS): temperature/pressure-dependent transport.
            // Every cell's mu and kappa come from the declared transport{}
            // model at that cell's own (rho, p) state; the field kernels read
            // the owner cell's coefficient on each internal face.
            if (rgTransport.declared)
            {
                Field<scalar> muF(static_cast<std::size_t>(n), 0.0);
                Field<scalar> kF(static_cast<std::size_t>(n), 0.0);
                for (label i = 0; i < n; ++i)
                {
                    scalar mu = 0.0, kap = 0.0;
                    prMix->transportAt(rhoT[i], pT[i], rgTransport, mu, kap);
                    muF[static_cast<std::size_t>(i)] = mu;
                    kF[static_cast<std::size_t>(i)] = kap;
                }
                if (rgTransport.hasViscosity)
                {
                    Field<Vector> velField(static_cast<std::size_t>(n));
                    for (label i = 0; i < n; ++i)
                        velField[static_cast<std::size_t>(i)] = velT[i];
                    Field<Vector> gradU[3];
                    compressible::velocityGradients(mesh, velField, "corrected", gradU);
                    const Field<Vector> divTau =
                        compressible::viscousStressDivergence(mesh, gradU, muF);
                    for (label i = 0; i < n; ++i)
                    {
                        dmom[i] += divTau[i] * volEff[i];
                        dE[i] += dot(velT[i], divTau[i]) * volEff[i];
                    }
                }
                if (rgTransport.conducting())
                {
                    Field<scalar> T(static_cast<std::size_t>(n));
                    for (label i = 0; i < n; ++i)
                        T[static_cast<std::size_t>(i)] = eos->temperature(pT[i], rhoT[i]);
                    const Field<Vector> gradT = compressible::cellGradient(mesh, T, "corrected");
                    const Field<scalar> divQ =
                        compressible::heatFluxDivergence(mesh, gradT, kF);
                    for (label i = 0; i < n; ++i)
                        dE[i] += divQ[i] * volEff[i];
                }
            }
            // 5.555 (COMPMULTI): one-step reaction source. omega is the kg of
            // fuel burnt per m^3 per s; the fuel and oxidiser masses fall by
            // omega V and s omega V, the product rises by (1 + s) omega V and
            // the sensible energy receives q omega V, so E + q m_fuel and the
            // total mass are conserved by the source exactly.
            if (mixtureOn && compMix.reacting && dmY)
            {
                for (label i = 0; i < n; ++i)
                {
                    const std::size_t ui = static_cast<std::size_t>(i);
                    const scalar Yf = (*mY)[compMix.fuelIndex][ui] / m[i];
                    const scalar Yo = (*mY)[compMix.oxidiserIndex][ui] / m[i];
                    const scalar omega = compMix.rate(rhoT[i], Yf, Yo, TT[ui]);
                    if (!(omega > 0.0)) continue;
                    const scalar src = omega * volEff[i];
                    (*dmY)[compMix.fuelIndex][ui] -= src;
                    (*dmY)[compMix.oxidiserIndex][ui] -= compMix.stoichiometry * src;
                    (*dmY)[compMix.productIndex][ui] += (1.0 + compMix.stoichiometry) * src;
                    dE[i] += compMix.heatRelease * src;
                }
            }
            return true;
        };

        bool ok = true;
        scalar t = 0;
        scalar impulseX = 0;
        scalar cfl = 0;

        // §5.717 (P1-5): checkpoint/restart of the conserved state. The
        // primitive arrays rho/p/c/vel are derived from massV/momV/energyV by
        // primitives(), so only the conserved extensive arrays, the species
        // masses and the accumulated wall impulse need saving.
        const app::CheckpointConfig cpCfg = app::CheckpointConfig::parse(caseDict, "compressible");
        long long stepBase = 0;
        if (cpCfg.on && steadyOn)
            cfFatal("compressible checkpoint: a steady run has no transient step"
                    " to restart; drop checkpoint or use a time arm");
        const std::string cpApp = std::string("compressible-")
                                + (implicitBe ? "implicit" : (rk2 ? "rk2" : "explicit"));
        if (!cpCfg.restartFrom.empty())
        {
            const Checkpoint cp = Checkpoint::read(cpCfg.restartFrom);
            app::checkpointValidate(cp, mesh, cpApp, "compressible");
            if (cp.metaStringOr("mixture", "off") != (mixtureOn ? "on" : "off")
                || cp.integerOr("nSpec", 0) != static_cast<long long>(nSpec))
                cfFatal("compressible checkpoint: mixture/species mismatch");
            if (cp.numberOr("dt", -1.0) != dt || cp.numberOr("endTime", -1.0) != endTime)
                cfFatal("compressible checkpoint: dt/endTime mismatch");
            massV = app::cpScalarArray(cp, "massV", static_cast<std::size_t>(n), "compressible");
            momV = app::cpVectorArray(cp, "momV", static_cast<std::size_t>(n), "compressible");
            energyV = app::cpScalarArray(cp, "energyV", static_cast<std::size_t>(n), "compressible");
            if (mixtureOn)
                for (std::size_t k = 0; k < nSpec; ++k)
                    specMass[k] = app::cpScalarArray(
                        cp, "specMass_" + std::to_string(k),
                        static_cast<std::size_t>(n), "compressible");
            t = cp.number("time");
            impulseX = cp.numberOr("impulseX", 0.0);
            cfl = cp.numberOr("cfl", 0.0);
            stepBase = cp.integer("step");
            if (stepBase < 0 || !(t >= 0.0))
                cfFatal("compressible checkpoint: invalid time/step in restart file");
            primitives();
            log::info("compressible: restarted from ", cpCfg.restartFrom,
                      " at step ", stepBase, " t ", num(t));
        }
        const auto writeCheckpoint = [&](long long stepNo)
        {
            if (cpCfg.prefix.empty()) return;
            Checkpoint cp;
            app::checkpointHeader(cp, mesh, cpApp);
            cp.setInteger("step", stepNo);
            cp.setNumber("time", t);
            cp.setNumber("dt", dt);
            cp.setNumber("endTime", endTime);
            cp.setNumber("impulseX", impulseX);
            cp.setNumber("cfl", cfl);
            cp.setMeta("mixture", mixtureOn ? "on" : "off");
            cp.setInteger("nSpec", static_cast<long long>(nSpec));
            cp.addScalar("massV", massV);
            cp.addVector("momV", momV);
            cp.addScalar("energyV", energyV);
            if (mixtureOn)
                for (std::size_t k = 0; k < nSpec; ++k)
                    cp.addScalar("specMass_" + std::to_string(k), specMass[k]);
            const std::string name = app::checkpointFileName(cpCfg.prefix, stepNo);
            cp.write(name);
            log::info("compressible: checkpoint wrote ", name, " step ", stepNo,
                      " t ", num(t));
        };

        // Report lambda shared by both arms: the exact wording of the standing
        // frame line, with implicit diagnostics appended only on the implicit
        // arm, so every existing explicit byte stays where it was.
        auto reportStep = [&](scalar tNow, const implicit::Report* rep) -> bool
        {
            primitives();
            scalar pmin = p[0], pmax = p[0];
            for (label i = 0; i < n; ++i)
            {
                pmin = std::min(pmin, p[i]);
                pmax = std::max(pmax, p[i]);
            }
            scalar mass = 0, energy = 0, momx = 0;
            for (label i = 0; i < n; ++i)
            {
                mass += massV[i];
                energy += energyV[i];
                momx += momV[i].x;
            }
            if (rep)
                log::info("euler t ", num(tNow), " mass ", num(mass), " mom ", num(momx),
                          " energy ", num(energy), " impulse ", num(impulseX),
                          " pmin ", num(pmin), " pmax ", num(pmax), " cfl ", num(cfl),
                          " newton ", rep->newtonIters, " gmres ", rep->gmresIters,
                          " res ", num(rep->finalResidual));
            else
                log::info("euler t ", num(tNow), " mass ", num(mass), " mom ", num(momx),
                          " energy ", num(energy), " impulse ", num(impulseX),
                          " pmin ", num(pmin), " pmax ", num(pmax), " cfl ", num(cfl));
            // 5.555 (COMPMULTI): per-frame composition line (only when a
            // mixture is declared): temperature bounds, mass fraction bounds and
            // the extensive mass of every species (kg), so a checker can grade
            // phase conservation, boundedness and the reaction stoichiometry
            // frame by frame.
            if (mixtureOn)
            {
                scalar Tmin = Tcell[0], Tmax = Tcell[0], Tsum = 0.0;
                scalar Ymin = 1.0, Ymax = 0.0;
                std::vector<scalar> tot(nSpec, 0.0);
                for (label i = 0; i < n; ++i)
                {
                    Tmin = std::min(Tmin, Tcell[static_cast<std::size_t>(i)]);
                    Tmax = std::max(Tmax, Tcell[static_cast<std::size_t>(i)]);
                    Tsum += Tcell[static_cast<std::size_t>(i)];
                    for (std::size_t k = 0; k < nSpec; ++k)
                    {
                        tot[k] += specMass[k][static_cast<std::size_t>(i)];
                        Ymin = std::min(Ymin, specMass[k][static_cast<std::size_t>(i)]
                                                  / massV[i]);
                        Ymax = std::max(Ymax, specMass[k][static_cast<std::size_t>(i)]
                                                  / massV[i]);
                    }
                }
                std::string line = "mixture t " + num(tNow) + " Tmin " + num(Tmin)
                    + " Tmax " + num(Tmax) + " Tmean "
                    + num(Tsum / static_cast<scalar>(n)) + " Ymin " + num(Ymin)
                    + " Ymax " + num(Ymax) + " mY";
                for (std::size_t k = 0; k < nSpec; ++k)
                    line += " " + compMix.species[k].name + " " + num(tot[k]);
                log::info(line);
            }
            return std::isfinite(mass) && std::isfinite(energy)
                && std::isfinite(pmin) && std::isfinite(pmax);
        };

        // 5.553 (STEADY): per pseudo-time iteration report line. It prints on
        // its own `steady iter` prefix so the `euler t` parser of the time
        // arms never mistakes a steady line for a time frame.
        auto reportSteady = [&](int iter, scalar res, const implicit::Report* rep) -> bool
        {
            primitives();
            scalar pmin = p[0], pmax = p[0];
            for (label i = 0; i < n; ++i)
            {
                pmin = std::min(pmin, p[i]);
                pmax = std::max(pmax, p[i]);
            }
            scalar mass = 0;
            for (label i = 0; i < n; ++i) mass += massV[i];
            log::info("steady iter ", iter, " res ", num(res), " cfl ", num(cfl),
                      " newton ", rep ? rep->newtonIters : 0,
                      " gmres ", rep ? rep->gmresIters : 0,
                      " pmin ", num(pmin), " pmax ", num(pmax),
                      " mass ", num(mass));
            return std::isfinite(mass) && std::isfinite(pmin)
                && std::isfinite(pmax) && std::isfinite(res);
        };

        if (!implicitBe)
        for (int step = static_cast<int>(stepBase) + 1; step <= nSteps && ok; ++step)
        {
            std::vector<scalar> dm(n, 0.0), dE(n, 0.0);
            std::vector<Vector> dmom(n, Vector::zero());
            // 5.555 (COMPMULTI): species mass increments (empty unless mixture).
            std::vector<std::vector<scalar>> dmY;
            if (mixtureOn) dmY.assign(nSpec, std::vector<scalar>(static_cast<std::size_t>(n), 0.0));
            scalar wallRaw = 0, amax = 0, cflMax = 0;
            const bool v1 = computeRHS(massV, momV, energyV, rho, p, c, vel,
                                       dm, dmom, dE, wallRaw, amax, cflMax, true, nullptr,
                                       mixtureOn ? &specMass : nullptr,
                                       mixtureOn ? &dmY : nullptr);
            if (!v1)
            {
                if (!std::isfinite(amax) || amax <= 0)
                    log::error("euler: non-finite state at step ", step);
                else
                    log::error("euler: CFL violated (dt * maxFaceWave / dn = ",
                               num(cflMax), ")");
                ok = false;
                break;
            }
            cfl = cflMax;

            if (!rk2)
            {
                // the totals are extensive: dU/dt = -div Phi, so dt * flux
                for (label i = 0; i < n; ++i)
                {
                    massV[i] += dt * dm[i];
                    momV[i] += dt * dmom[i];
                    energyV[i] += dt * dE[i];
                }
                if (mixtureOn)
                    for (std::size_t k = 0; k < nSpec; ++k)
                        for (label i = 0; i < n; ++i)
                            specMass[k][static_cast<std::size_t>(i)]
                                += dt * dmY[k][static_cast<std::size_t>(i)];
                impulseX += dt * wallRaw;
            }
            else
            {
                // SSP-RK2 (Shu-Osher): q1 = q^n + dt L(q^n); q^{n+1} = 0.5 q^n +
                // 0.5 (q1 + dt L(q1)). A convex combination of forward-Euler steps,
                // so conservation holds at every stage and the CFL<=1 guard above is
                // the stability bound (SSP coefficient 1).
                std::vector<scalar> m1(n), e1(n);
                std::vector<Vector> mom1(n);
                for (label i = 0; i < n; ++i)
                {
                    m1[i] = massV[i] + dt * dm[i];
                    mom1[i] = momV[i] + dt * dmom[i];
                    e1[i] = energyV[i] + dt * dE[i];
                }
                std::vector<std::vector<scalar>> mY1, dmY2;
                if (mixtureOn)
                {
                    mY1.assign(nSpec, std::vector<scalar>(static_cast<std::size_t>(n), 0.0));
                    dmY2.assign(nSpec, std::vector<scalar>(static_cast<std::size_t>(n), 0.0));
                    for (std::size_t k = 0; k < nSpec; ++k)
                        for (label i = 0; i < n; ++i)
                            mY1[k][static_cast<std::size_t>(i)]
                                = specMass[k][static_cast<std::size_t>(i)]
                                  + dt * dmY[k][static_cast<std::size_t>(i)];
                }
                std::vector<scalar> rho2(n), p2(n), c2(n), dm2(n, 0.0), dE2(n, 0.0);
                std::vector<Vector> vel2(n), dmom2(n, Vector::zero());
                scalar wallRaw2 = 0, amax2 = 0, cfl2 = 0;
                if (!computeRHS(m1, mom1, e1, rho2, p2, c2, vel2,
                                dm2, dmom2, dE2, wallRaw2, amax2, cfl2, true, nullptr,
                                mixtureOn ? &mY1 : nullptr,
                                mixtureOn ? &dmY2 : nullptr))
                {
                    log::error("euler: rk2 stage 2 diverged at step ", step);
                    ok = false;
                    break;
                }
                for (label i = 0; i < n; ++i)
                {
                    massV[i] = 0.5 * massV[i] + 0.5 * (m1[i] + dt * dm2[i]);
                    momV[i] = Vector(0.5 * momV[i].x + 0.5 * (mom1[i].x + dt * dmom2[i].x),
                                     0.5 * momV[i].y + 0.5 * (mom1[i].y + dt * dmom2[i].y),
                                     0.5 * momV[i].z + 0.5 * (mom1[i].z + dt * dmom2[i].z));
                    energyV[i] = 0.5 * energyV[i] + 0.5 * (e1[i] + dt * dE2[i]);
                }
                if (mixtureOn)
                    for (std::size_t k = 0; k < nSpec; ++k)
                        for (label i = 0; i < n; ++i)
                        {
                            const std::size_t ui = static_cast<std::size_t>(i);
                            specMass[k][ui] = 0.5 * specMass[k][ui]
                                + 0.5 * (mY1[k][ui] + dt * dmY2[k][ui]);
                        }
                impulseX += 0.5 * dt * (wallRaw + wallRaw2);
            }
            t += dt;
            if (cpCfg.on && (step % cpCfg.every == 0 || step == nSteps))
                writeCheckpoint(step);

            if (step % reportEvery != 0 && step != nSteps) continue;
            if (!reportStep(t, nullptr))
            {
                log::error("euler: non-finite field at step ", step);
                ok = false;
                break;
            }
        }
        else
        {
            // 5.479 (IMP3D): implicit backward Euler. Per step solve
            //   R(U) = U - U^n - dt L(U) = 0
            // in the scaled unknown w with U = U^n + D w (D is the cell's own
            // mass / momentum / energy scale), using the Newton-GMRES kernel
            // cf::implicit::solve. L is the same computeRHS the explicit arms
            // call with its CFL<=1 guard switched off, so the fixed point is
            // the implicit equation itself, not a pseudo-time relaxation. The
            // declared maxCfl is checked on the converged state each step.
            const std::size_t nU = static_cast<std::size_t>(n) * 5;
            std::vector<scalar> Ubase(nU), D(nU), w(nU);
            // primitives scratch written by computeRHS for each trial state
            std::vector<scalar> rhoT(n), pT(n), cT(n);
            std::vector<Vector> velT(n);
            // 5.486 (IMPOPEN): frozen characteristic boundary branches per
            // boundary face (0 = wall / non-characteristic). The implicit
            // residual uses the same 5.445 Riemann-invariant ghost, but the
            // discrete branch choice (1 supersonic outflow, 2 supersonic
            // inflow, 3 subsonic outflow, 4 subsonic inflow) is held fixed
            // inside one Newton solve and re-checked at the converged state;
            // if a face switched branch, the step is re-solved warm-started on
            // the new branch set, so the converged state satisfies the exact
            // branch-consistent residual without differentiating across the
            // boundary's discontinuity.
            std::vector<signed char> charBranch(
                static_cast<std::size_t>(mesh.nFaces()), 0);
            auto setCharBranches = [&](const std::vector<scalar>& rr,
                                       const std::vector<scalar>& pp,
                                       const std::vector<scalar>& cc,
                                       const std::vector<Vector>& vv,
                                       std::vector<signed char>& out)
            {
                std::fill(out.begin(), out.end(), static_cast<signed char>(0));
                for (label f = nInt; f < mesh.nFaces(); ++f)
                {
                    const label pid = facePatch[static_cast<std::size_t>(f)];
                    if (pid < 0 || !charOn[static_cast<std::size_t>(pid)]) continue;
                    const label o = owner[f];
                    const FarField& ff = charPatch[static_cast<std::size_t>(pid)];
                    const Vector nHat = sf[f] / magSf[f];
                    const scalar un = dot(vv[o], nHat);
                    const scalar cb = cc[o];
                    signed char b = 4;
                    if (un >= cb) b = 1;
                    else if (un <= -ff.c) b = 2;
                    else if (un > 0.0) b = 3;
                    out[static_cast<std::size_t>(f)] = b;
                }
            };
            // 5.553 (STEADY): the implicit time-step loop doubles as the
            // pseudo-time steady iteration. In steady mode `step` is the
            // iteration index, dtCell carries a per-cell backward-Euler step
            // (local time stepping) or a common global step, and a Newton
            // solve that fails with cflAdapt on backs the CFL off and retries
            // the same iteration from the unchanged state.
            const int impSteps = steadyOn ? steadyCtl.maxIter : nSteps;
            std::vector<scalar> dtCell(static_cast<std::size_t>(n), dt);
            scalar steadyCfl = steadyOn ? steadyCtl.cfl0 : 0.0;
            bool steadyConverged = false;
            bool steadyDone = false;
            int steadyAttempts = 0;
            const int steadyAttemptCap
                = steadyOn ? std::max(steadyCtl.maxIter * 64, 64) : 0;
            for (int step = static_cast<int>(stepBase) + 1; step <= impSteps && ok && !steadyDone; ++step)
            {
                bool stepSolved = false;
                while (!stepSolved && ok)
                {
                    if (steadyOn && ++steadyAttempts > steadyAttemptCap)
                    {
                        log::error("steady: too many CFL retries at iteration ", step);
                        ok = false;
                        break;
                    }
                for (label i = 0; i < n; ++i)
                {
                    const std::size_t u = static_cast<std::size_t>(i);
                    const scalar m0 = massV[u];
                    if (!(m0 > 0.0) || !std::isfinite(m0))
                    {
                        log::error("euler: non-positive mass at step ", step);
                        ok = false;
                        break;
                    }
                    const scalar rho0 = m0 / volEff[u];
                    const Vector v0 = momV[u] / m0;
                    const scalar eint0 = energyV[u] / m0 - 0.5 * dot(v0, v0);
                    scalar p0 = 0, c0 = 0;
                    try
                    {
                        p0 = realGas
                                 ? eos->pressure(rho0, energyV[u] / volEff[u], momV[u] / volEff[u])
                                 : (gamma - 1.0) * rho0 * eint0;
                        c0 = realGas ? eos->soundSpeed(rho0, p0)
                                     : std::sqrt(gamma * p0 / rho0);
                    }
                    catch (const std::exception& e)
                    {
                        log::error("euler: implicit scaling state refused at step ", step,
                                   ": ", e.what());
                        ok = false;
                        break;
                    }
                    if (!(p0 > 0.0) || !(c0 > 0.0) || !std::isfinite(c0))
                    {
                        log::error("euler: non-physical state at step ", step);
                        ok = false;
                        break;
                    }
                    const std::size_t b = 5 * u;
                    Ubase[b + 0] = massV[u];
                    Ubase[b + 1] = momV[u].x;
                    Ubase[b + 2] = momV[u].y;
                    Ubase[b + 3] = momV[u].z;
                    Ubase[b + 4] = energyV[u];
                    D[b + 0] = m0;
                    D[b + 1] = m0 * c0;
                    D[b + 2] = m0 * c0;
                    D[b + 3] = m0 * c0;
                    D[b + 4] = m0 * c0 * c0;
                }
                if (!ok) break;
                w.assign(nU, 0.0);
                // freeze the characteristic branches at the step-start state
                primitives();
                setCharBranches(rho, p, c, vel, charBranch);

                // 5.553 (STEADY): the pseudo-time step from the current state.
                // The cell rate is the largest face spectral radius
                // aFace = max(|u_n| + c) over the normal centre-to-centre
                // distance dn; local time stepping gives each cell
                // dt_i = cfl / rate_i, the global step uses the single
                // largest rate so every cell carries dt = cfl / maxRate.
                if (steadyOn)
                {
                    const Field<Vector>& distVec = mesh.deltaCoeffVec();
                    std::vector<scalar> cellRate(static_cast<std::size_t>(n), 0.0);
                    scalar maxRate = 0.0;
                    for (label f = 0; f < mesh.nFaces(); ++f)
                    {
                        const label o = owner[f];
                        const Vector nHat = sf[f] / magSf[f];
                        const scalar dn = std::abs(dot(distVec[f], nHat));
                        if (!(dn > 0.0)) continue;
                        scalar aFace = std::abs(dot(vel[o], nHat)) + c[o];
                        if (f < nInt)
                        {
                            const label nn = neighbour[f];
                            aFace = std::max(aFace,
                                             std::abs(dot(vel[nn], nHat)) + c[nn]);
                        }
                        const scalar rate = aFace / dn;
                        if (!(rate > 0.0) || !std::isfinite(rate))
                        {
                            log::error("steady: non-finite wave rate at iteration ", step);
                            ok = false;
                            break;
                        }
                        maxRate = std::max(maxRate, rate);
                        cellRate[static_cast<std::size_t>(o)]
                            = std::max(cellRate[static_cast<std::size_t>(o)], rate);
                        if (f < nInt)
                            cellRate[static_cast<std::size_t>(neighbour[f])]
                                = std::max(cellRate[static_cast<std::size_t>(neighbour[f])],
                                           rate);
                    }
                    if (!ok) break;
                    if (!(maxRate > 0.0) || !std::isfinite(maxRate))
                    {
                        log::error("steady: no positive wave rate at iteration ", step);
                        ok = false;
                        break;
                    }
                    if (steadyCtl.localTimeStep)
                    {
                        for (label i = 0; i < n; ++i)
                        {
                            const scalar r = cellRate[static_cast<std::size_t>(i)];
                            if (!(r > 0.0) || !std::isfinite(r))
                            {
                                log::error("steady: cell ", i,
                                           " has no positive wave rate");
                                ok = false;
                                break;
                            }
                            dtCell[static_cast<std::size_t>(i)] = steadyCfl / r;
                        }
                        if (!ok) break;
                    }
                    else
                    {
                        const scalar dtG = steadyCfl / maxRate;
                        std::fill(dtCell.begin(), dtCell.end(), dtG);
                    }
                }

                // Scratch for one residual evaluation. A non-physical trial
                // state (non-positive mass, a pressure the EOS refuses, a
                // throw from the real-gas closure) returns false, so the line
                // search backtracks instead of committing it.
                scalar lastWallRaw = 0, lastCfl = 0;
                auto evalResidual = [&](const std::vector<scalar>& wv,
                                        std::vector<scalar>& f) -> bool
                {
                    std::vector<scalar> m(n), e(n), dm(n, 0.0), dE(n, 0.0);
                    std::vector<Vector> mom(n), dmom(n, Vector::zero());
                    for (label i = 0; i < n; ++i)
                    {
                        const std::size_t b = 5 * static_cast<std::size_t>(i);
                        m[i] = Ubase[b + 0] + D[b + 0] * wv[b + 0];
                        mom[i] = Vector(Ubase[b + 1] + D[b + 1] * wv[b + 1],
                                        Ubase[b + 2] + D[b + 2] * wv[b + 2],
                                        Ubase[b + 3] + D[b + 3] * wv[b + 3]);
                        e[i] = Ubase[b + 4] + D[b + 4] * wv[b + 4];
                        if (!(m[i] > 0.0) || !std::isfinite(m[i]) || !std::isfinite(e[i]))
                            return false;
                    }
                    scalar wallRaw = 0, amax = 0, cflMax = 0;
                    bool okr = false;
                    try
                    {
                        okr = computeRHS(m, mom, e, rhoT, pT, cT, velT, dm, dmom, dE,
                                         wallRaw, amax, cflMax, false, &charBranch);
                    }
                    catch (const std::exception&)
                    {
                        return false;
                    }
                    if (!okr) return false;
                    for (label i = 0; i < n; ++i)
                        if (!(pT[i] > 0.0) || !std::isfinite(pT[i]) || !(rhoT[i] > 0.0))
                            return false;
                    lastWallRaw = wallRaw;
                    lastCfl = cflMax;
                    f.resize(nU);
                    for (label i = 0; i < n; ++i)
                    {
                        const std::size_t b = 5 * static_cast<std::size_t>(i);
                        const scalar dti = dtCell[static_cast<std::size_t>(i)];
                        const scalar fm = (m[i] - Ubase[b + 0] - dti * dm[i]) / D[b + 0];
                        const scalar fx = (mom[i].x - Ubase[b + 1] - dti * dmom[i].x) / D[b + 1];
                        const scalar fy = (mom[i].y - Ubase[b + 2] - dti * dmom[i].y) / D[b + 2];
                        const scalar fz = (mom[i].z - Ubase[b + 3] - dti * dmom[i].z) / D[b + 3];
                        const scalar fe = (e[i] - Ubase[b + 4] - dti * dE[i]) / D[b + 4];
                        if (!std::isfinite(fm) || !std::isfinite(fx) || !std::isfinite(fy)
                            || !std::isfinite(fz) || !std::isfinite(fe))
                            return false;
                        f[b + 0] = fm;
                        f[b + 1] = fx;
                        f[b + 2] = fy;
                        f[b + 3] = fz;
                        f[b + 4] = fe;
                    }
                    return true;
                };

                // Diagonal Jacobi preconditioner: 1 + dt * sum_f (|u_n|+c) A/V
                // at the current iterate -- the local wave conductance scaled
                // by dt, since the residual is already dimensionless.
                auto evalPrecond = [&](const std::vector<scalar>& wv,
                                       std::vector<scalar>& diag) -> bool
                {
                    std::vector<scalar> m(n), e(n), dm(n, 0.0), dE(n, 0.0);
                    std::vector<Vector> mom(n), dmom(n, Vector::zero());
                    for (label i = 0; i < n; ++i)
                    {
                        const std::size_t b = 5 * static_cast<std::size_t>(i);
                        m[i] = Ubase[b + 0] + D[b + 0] * wv[b + 0];
                        mom[i] = Vector(Ubase[b + 1] + D[b + 1] * wv[b + 1],
                                        Ubase[b + 2] + D[b + 2] * wv[b + 2],
                                        Ubase[b + 3] + D[b + 3] * wv[b + 3]);
                        e[i] = Ubase[b + 4] + D[b + 4] * wv[b + 4];
                    }
                    scalar wallRaw = 0, amax = 0, cflMax = 0;
                    bool okr = false;
                    try
                    {
                        okr = computeRHS(m, mom, e, rhoT, pT, cT, velT, dm, dmom, dE,
                                         wallRaw, amax, cflMax, false, &charBranch);
                    }
                    catch (const std::exception&)
                    {
                        return false;
                    }
                    if (!okr) return false;
                    std::vector<scalar> sigma(n, 0.0);
                    for (label f = 0; f < mesh.nFaces(); ++f)
                    {
                        const std::size_t u = static_cast<std::size_t>(f);
                        const Vector nHat = sf[u] / magSf[u];
                        scalar lam = std::abs(dot(velT[owner[u]], nHat)) + cT[owner[u]];
                        if (f < nInt)
                        {
                            const label nn = neighbour[u];
                            lam = std::max(lam, std::abs(dot(velT[nn], nHat)) + cT[nn]);
                        }
                        if (!(lam > 0.0) || !std::isfinite(lam)) return false;
                        sigma[static_cast<std::size_t>(owner[u])]
                            += lam * faceAreaEff[u] / volEff[owner[u]];
                        if (f < nInt)
                            sigma[static_cast<std::size_t>(neighbour[u])]
                                += lam * faceAreaEff[u] / volEff[neighbour[u]];
                    }
                    diag.resize(nU);
                    for (label i = 0; i < n; ++i)
                    {
                        const scalar d = 1.0
                            + dtCell[static_cast<std::size_t>(i)]
                                  * sigma[static_cast<std::size_t>(i)];
                        if (!(d > 0.0) || !std::isfinite(d)) return false;
                        for (int k = 0; k < 5; ++k)
                            diag[5 * static_cast<std::size_t>(i) + k] = d;
                    }
                    return true;
                };

                // 5.488 (IMPPC): LU-SGS block preconditioner. Built once per
                // Newton iteration from the current iterate: per face the
                // first-order flux Jacobians are approximated by a Rusanov
                // split (physical flux Jacobian of each side plus/minus the
                // frozen spectral radius), walls contribute -Sf dp/dU and
                // characteristic faces the interior physical flux Jacobian.
                // The approximate Jacobian M is factored as (D + L) D^-1 (D + U)
                // (symmetric Gauss-Seidel forward/backward sweeps over the
                // cell ordering, owner < neighbour for every internal face),
                // which couples the 5 unknowns inside a cell AND the
                // pressure-velocity jumps between neighbouring cells -- the
                // acoustic coupling the diagonal Jacobi misses.
                std::vector<Lu5> lsLu;
                std::vector<std::vector<std::pair<label, Dense5>>> lsLower, lsUpper;
                std::vector<scalar> lsY, lsZ;

                auto lsPressure = [&](const scalar u[5]) -> scalar
                {
                    const scalar rho = u[0];
                    if (!(rho > 0.0)) return -1.0;
                    if (realGas)
                    {
                        try
                        {
                            return eos->pressure(rho, u[4], Vector(u[1], u[2], u[3]));
                        }
                        catch (...)
                        {
                            return -1.0;
                        }
                    }
                    return (gamma - 1.0)
                         * (u[4] - 0.5 * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]) / rho);
                };
                auto lsFlux = [&](const scalar u[5], const Vector& nHat,
                                  scalar out[5]) -> bool
                {
                    const scalar p = lsPressure(u);
                    if (!(p > 0.0) || !std::isfinite(p)) return false;
                    const scalar rho = u[0];
                    const Vector v(u[1] / rho, u[2] / rho, u[3] / rho);
                    const Flux f = physicalFlux({rho, Vector(u[1], u[2], u[3]), u[4]},
                                                p, dot(v, nHat), nHat);
                    out[0] = f.mass;
                    out[1] = f.mom.x;
                    out[2] = f.mom.y;
                    out[3] = f.mom.z;
                    out[4] = f.energy;
                    return true;
                };
                auto lsFluxJac = [&](const scalar u[5], const Vector& nHat,
                                     Dense5& A) -> bool
                {
                    scalar umax = 0.0;
                    for (int k = 0; k < 5; ++k) umax = std::max(umax, std::abs(u[k]));
                    if (!(umax > 0.0)) return false;
                    for (int j = 0; j < 5; ++j)
                    {
                        const scalar eps = 1e-7 * std::max(std::abs(u[j]), 1e-4 * umax);
                        scalar up[5], um[5], fp[5], fm[5];
                        for (int k = 0; k < 5; ++k) up[k] = um[k] = u[k];
                        up[j] += eps;
                        um[j] -= eps;
                        if (!lsFlux(up, nHat, fp) || !lsFlux(um, nHat, fm))
                            return false;
                        for (int r = 0; r < 5; ++r)
                            A(r, j) = (fp[r] - fm[r]) / (2.0 * eps);
                    }
                    return true;
                };
                auto buildPrecondLuSgs = [&](const std::vector<scalar>& wv) -> bool
                {
                    if (wv.size() != nU) return false;
                    std::vector<scalar> uvol(5 * static_cast<std::size_t>(n));
                    std::vector<scalar> pv(static_cast<std::size_t>(n));
                    std::vector<scalar> cv(static_cast<std::size_t>(n));
                    std::vector<Vector> vv(static_cast<std::size_t>(n));
                    for (label i = 0; i < n; ++i)
                    {
                        const std::size_t b = 5 * static_cast<std::size_t>(i);
                        for (int k = 0; k < 5; ++k)
                            uvol[b + k] = (Ubase[b + k] + D[b + k] * wv[b + k]) / volEff[i];
                        const scalar* u = &uvol[b];
                        const scalar p = lsPressure(u);
                        if (!(p > 0.0) || !(u[0] > 0.0)) return false;
                        pv[static_cast<std::size_t>(i)] = p;
                        vv[static_cast<std::size_t>(i)] =
                            Vector(u[1], u[2], u[3]) / u[0];
                        scalar c = 0.0;
                        if (realGas)
                        {
                            try
                            {
                                c = eos->soundSpeed(u[0], p);
                            }
                            catch (...)
                            {
                                return false;
                            }
                        }
                        else
                            c = std::sqrt(gamma * p / u[0]);
                        if (!(c > 0.0) || !std::isfinite(c)) return false;
                        cv[static_cast<std::size_t>(i)] = c;
                    }
                    std::vector<Dense5> gdiag(static_cast<std::size_t>(n));
                    std::vector<std::vector<std::pair<label, Dense5>>> lower(
                        static_cast<std::size_t>(n)), upper(
                        static_cast<std::size_t>(n));
                    auto scaleBlock = [&](const Dense5& g, label ri, label cj,
                                          Dense5& m)
                    {
                        const std::size_t bi = 5 * static_cast<std::size_t>(ri);
                        const std::size_t bj = 5 * static_cast<std::size_t>(cj);
                        for (int r = 0; r < 5; ++r)
                            for (int c = 0; c < 5; ++c)
                                m(r, c) = -dtCell[static_cast<std::size_t>(ri)]
                                        * g(r, c) * D[bj + c]
                                        / (D[bi + r] * volEff[cj]);
                    };
                    for (label f = 0; f < mesh.nFaces(); ++f)
                    {
                        const label o = owner[f];
                        const Vector nHat = sf[f] / magSf[f];
                        if (f < nInt)
                        {
                            const label nn = neighbour[f];
                            Dense5 AL, AR;
                            if (!lsFluxJac(&uvol[5 * static_cast<std::size_t>(o)],
                                           nHat, AL)
                                || !lsFluxJac(&uvol[5 * static_cast<std::size_t>(nn)],
                                              nHat, AR))
                                return false;
                            const scalar lam
                                = std::max(std::abs(dot(vv[static_cast<std::size_t>(o)], nHat))
                                               + cv[static_cast<std::size_t>(o)],
                                           std::abs(dot(vv[static_cast<std::size_t>(nn)], nHat))
                                               + cv[static_cast<std::size_t>(nn)]);
                            Dense5 GL, GR;
                            for (int r = 0; r < 5; ++r)
                                for (int c = 0; c < 5; ++c)
                                {
                                    GL(r, c) = 0.5
                                        * (AL(r, c) + (r == c ? lam : 0.0));
                                    GR(r, c) = 0.5
                                        * (AR(r, c) - (r == c ? lam : 0.0));
                                }
                            const scalar A = faceAreaEff[f];
                            for (int r = 0; r < 5; ++r)
                                for (int c = 0; c < 5; ++c)
                                {
                                    gdiag[static_cast<std::size_t>(o)](r, c)
                                        -= A * GL(r, c);
                                    gdiag[static_cast<std::size_t>(nn)](r, c)
                                        += A * GR(r, c);
                                }
                            Dense5 gON, gNO, mON, mNO;
                            for (int r = 0; r < 5; ++r)
                                for (int c = 0; c < 5; ++c)
                                {
                                    gON(r, c) = -A * GR(r, c);
                                    gNO(r, c) = A * GL(r, c);
                                }
                            scaleBlock(gON, o, nn, mON);
                            scaleBlock(gNO, nn, o, mNO);
                            upper[static_cast<std::size_t>(o)].emplace_back(nn, mON);
                            lower[static_cast<std::size_t>(nn)].emplace_back(o, mNO);
                        }
                        else
                        {
                            const label pid = facePatch[static_cast<std::size_t>(f)];
                            if (pid >= 0 && charOn[static_cast<std::size_t>(pid)])
                            {
                                Dense5 An;
                                if (!lsFluxJac(&uvol[5 * static_cast<std::size_t>(o)],
                                               nHat, An))
                                    return false;
                                const scalar A = faceAreaEff[f];
                                for (int r = 0; r < 5; ++r)
                                    for (int c = 0; c < 5; ++c)
                                        gdiag[static_cast<std::size_t>(o)](r, c)
                                            -= A * An(r, c);
                            }
                            else
                            {
                                const scalar* u = &uvol[5 * static_cast<std::size_t>(o)];
                                scalar umax = 0.0;
                                for (int k = 0; k < 5; ++k)
                                    umax = std::max(umax, std::abs(u[k]));
                                scalar dpdu[5];
                                for (int j = 0; j < 5; ++j)
                                {
                                    const scalar eps
                                        = 1e-7 * std::max(std::abs(u[j]), 1e-4 * umax);
                                    scalar up[5], um[5];
                                    for (int k = 0; k < 5; ++k) up[k] = um[k] = u[k];
                                    up[j] += eps;
                                    um[j] -= eps;
                                    const scalar pp = lsPressure(up);
                                    const scalar pm = lsPressure(um);
                                    if (!(pp > 0.0) || !(pm > 0.0)) return false;
                                    dpdu[j] = (pp - pm) / (2.0 * eps);
                                }
                                const Vector& sfv = sfEff[f];
                                for (int r = 1; r < 4; ++r)
                                {
                                    const scalar comp = r == 1 ? sfv.x
                                                      : (r == 2 ? sfv.y : sfv.z);
                                    for (int c = 0; c < 5; ++c)
                                        gdiag[static_cast<std::size_t>(o)](r, c)
                                            -= comp * dpdu[c];
                                }
                            }
                        }
                    }
                    lsLu.assign(static_cast<std::size_t>(n), Lu5{});
                    for (label i = 0; i < n; ++i)
                    {
                        const std::size_t ii = static_cast<std::size_t>(i);
                        Dense5 mii;
                        const std::size_t b = 5 * ii;
                        for (int r = 0; r < 5; ++r)
                            for (int c = 0; c < 5; ++c)
                                mii(r, c) = (r == c ? 1.0 : 0.0)
                                          - dtCell[ii] * gdiag[ii](r, c) * D[b + c]
                                                / (D[b + r] * volEff[i]);
                        bool okf = factor5(mii, lsLu[ii]);
                        for (scalar shift = 1e-8; !okf && shift <= 1e-4; shift *= 10.0)
                        {
                            Dense5 m2 = mii;
                            for (int k = 0; k < 5; ++k) m2(k, k) += shift;
                            okf = factor5(m2, lsLu[ii]);
                        }
                        if (!okf) return false;
                    }
                    lsLower.swap(lower);
                    lsUpper.swap(upper);
                    if (lsY.size() != nU) lsY.assign(nU, 0.0);
                    if (lsZ.size() != nU) lsZ.assign(nU, 0.0);
                    return true;
                };
                auto applyPrecondLuSgs = [&](const std::vector<scalar>& r,
                                             std::vector<scalar>& z) -> bool
                {
                    if (r.size() != nU
                        || lsLu.size() != static_cast<std::size_t>(n))
                        return false;
                    if (lsY.size() != nU) lsY.assign(nU, 0.0);
                    for (label i = 0; i < n; ++i)
                    {
                        const std::size_t ii = static_cast<std::size_t>(i);
                        const std::size_t b = 5 * ii;
                        scalar rhs[5];
                        for (int k = 0; k < 5; ++k) rhs[k] = r[b + k];
                        for (const auto& pr : lsLower[ii])
                        {
                            const std::size_t jb
                                = 5 * static_cast<std::size_t>(pr.first);
                            scalar v[5];
                            for (int k = 0; k < 5; ++k) v[k] = lsY[jb + k];
                            for (int row = 0; row < 5; ++row)
                            {
                                scalar s = 0.0;
                                for (int c = 0; c < 5; ++c)
                                    s += pr.second(row, c) * v[c];
                                rhs[row] -= s;
                            }
                        }
                        scalar sol[5];
                        solve5(lsLu[ii], rhs, sol);
                        for (int k = 0; k < 5; ++k) lsY[b + k] = sol[k];
                    }
                    z.assign(nU, 0.0);
                    for (label ii = n - 1; ii >= 0; --ii)
                    {
                        const std::size_t i = static_cast<std::size_t>(ii);
                        scalar acc[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                        for (const auto& pr : lsUpper[i])
                        {
                            const std::size_t jb
                                = 5 * static_cast<std::size_t>(pr.first);
                            scalar v[5];
                            for (int k = 0; k < 5; ++k) v[k] = z[jb + k];
                            for (int row = 0; row < 5; ++row)
                            {
                                scalar s = 0.0;
                                for (int c = 0; c < 5; ++c)
                                    s += pr.second(row, c) * v[c];
                                acc[row] += s;
                            }
                        }
                        scalar corr[5];
                        solve5(lsLu[i], acc, corr);
                        const std::size_t b = 5 * i;
                        for (int k = 0; k < 5; ++k) z[b + k] = lsY[b + k] - corr[k];
                    }
                    for (const scalar a : z)
                        if (!std::isfinite(a)) return false;
                    return true;
                };

                // 5.486 (IMPOPEN): solve on the frozen branch set, verify the
                // converged state's branch set and re-solve warm-started when a
                // characteristic face switched (branch continuation).
                implicit::Report rep;
                bool settled = false;
                for (int bIt = 0; bIt < 8; ++bIt)
                {
                    const implicit::Report r =
                        impPrecond == "lusgs"
                            ? implicit::solve(
                                  impCtl, evalResidual,
                                  [&](const std::vector<scalar>& wv) -> bool
                                  { return buildPrecondLuSgs(wv); },
                                  [&](const std::vector<scalar>& rv,
                                      std::vector<scalar>& zv) -> bool
                                  { return applyPrecondLuSgs(rv, zv); },
                                  w)
                            : implicit::solve(impCtl, evalResidual, evalPrecond, w);
                    rep.newtonIters += r.newtonIters;
                    rep.gmresIters += r.gmresIters;
                    if (bIt == 0) rep.initialResidual = r.initialResidual;
                    rep.finalResidual = r.finalResidual;
                    rep.converged = r.converged;
                    if (!r.converged)
                    {
                        rep.failure = r.failure;
                        break;
                    }
                    std::vector<scalar> fcheck;
                    if (!evalResidual(w, fcheck))
                    {
                        rep.converged = false;
                        rep.failure = "converged state failed evaluation";
                        break;
                    }
                    std::vector<signed char> nb(
                        static_cast<std::size_t>(mesh.nFaces()), 0);
                    setCharBranches(rhoT, pT, cT, velT, nb);
                    bool same = true;
                    for (std::size_t k = 0; k < nb.size(); ++k)
                        if (nb[k] != charBranch[k]) { same = false; break; }
                    if (same) { settled = true; break; }
                    charBranch.swap(nb);
                }
                if (!rep.converged || !settled)
                {
                    if (steadyOn)
                    {
                        // 5.553: adaptive CFL schedule backs off on a failed
                        // pseudo-time Newton solve and retries the same
                        // iteration from the previous (unchanged) state.
                        if (steadyCtl.cflAdapt
                            && steadyCfl > steadyCtl.cflMin * (1.0 + 1e-12))
                        {
                            steadyCfl = std::max(steadyCfl * steadyCtl.cflBackoff,
                                                 steadyCtl.cflMin);
                            log::info("steady: iteration ", step, " CFL backoff to ",
                                      num(steadyCfl),
                                      rep.converged ? " (characteristic branch not settled)"
                                                    : " (Newton failure)");
                            continue;
                        }
                        log::error("steady: pseudo-time Newton did not converge at iteration ",
                                   step, " (",
                                   rep.converged ? "characteristic branch did not settle"
                                                 : rep.failure,
                                   ") newton ", rep.newtonIters, " gmres ",
                                   rep.gmresIters, " res ", num(rep.finalResidual));
                        ok = false;
                        break;
                    }
                    if (!rep.converged)
                    {
                        log::error("euler: implicit Newton did not converge at step ", step,
                                   " (", rep.failure, ") newton ", rep.newtonIters,
                                   " gmres ", rep.gmresIters, " res ", num(rep.finalResidual));
                        ok = false;
                        break;
                    }
                    log::error("euler: characteristic boundary branch did not settle"
                               " within 8 re-solves at step ", step);
                    ok = false;
                    break;
                }
                if (!steadyOn && !(lastCfl <= impMaxCfl))
                {
                    log::error("euler: implicit CFL ", num(lastCfl),
                               " exceeds declared maxCfl ", num(impMaxCfl), " at step ", step);
                    ok = false;
                    break;
                }
                cfl = lastCfl;
                if (steadyOn) cfl = steadyCfl;
                for (label i = 0; i < n; ++i)
                {
                    const std::size_t b = 5 * static_cast<std::size_t>(i);
                    massV[i] = Ubase[b + 0] + D[b + 0] * w[b + 0];
                    momV[i] = Vector(Ubase[b + 1] + D[b + 1] * w[b + 1],
                                     Ubase[b + 2] + D[b + 2] * w[b + 2],
                                     Ubase[b + 3] + D[b + 3] * w[b + 3]);
                    energyV[i] = Ubase[b + 4] + D[b + 4] * w[b + 4];
                }
                if (steadyOn)
                {
                    // 5.553 (STEADY): the scaled Newton update norm
                    // ||w||_2 / sqrt(nU) is the dimensionless state change per
                    // pseudo-time iteration; residualTol is the stop target.
                    scalar wn2 = 0.0;
                    for (const scalar wk : w) wn2 += wk * wk;
                    const scalar res = std::sqrt(wn2 / static_cast<scalar>(nU));
                    const bool last = step == impSteps;
                    const bool hitTol = res <= steadyCtl.residualTol;
                    if (step % steadyCtl.reportEvery == 0 || hitTol || last)
                    {
                        if (!reportSteady(step, res, &rep))
                        {
                            log::error("steady: non-finite field at iteration ", step);
                            ok = false;
                            break;
                        }
                    }
                    if (hitTol)
                    {
                        steadyConverged = true;
                        steadyDone = true;
                        stepSolved = true;
                        break;
                    }
                    if (!last && steadyCtl.cflAdapt)
                        steadyCfl = std::min(steadyCfl * steadyCtl.cflGrowth,
                                             steadyCtl.cflMax);
                    stepSolved = true;
                    break;
                }
                impulseX += dt * lastWallRaw;
                t += dt;
                stepSolved = true;
                if (cpCfg.on && (step % cpCfg.every == 0 || step == nSteps))
                    writeCheckpoint(step);
                if (step % reportEvery != 0 && step != nSteps) break;
                if (!reportStep(t, &rep))
                {
                    log::error("euler: non-finite field at step ", step);
                    ok = false;
                    break;
                }
                }
            }
            if (steadyOn && ok)
            {
                if (steadyConverged)
                    log::info("steady: converged residualTol ", num(steadyCtl.residualTol));
                else
                    log::warn("steady: stopped at maxIter ", steadyCtl.maxIter,
                              " without meeting residualTol ", num(steadyCtl.residualTol));
            }
        }

        if (ok && !vtk.empty())
        {
            Field<scalar> rhoF(n), pF(n), TF(n), cF(n), muF(n), kapF(n);
            Field<Vector> uF(n);
            primitives();
            for (label i = 0; i < n; ++i)
            {
                rhoF[i] = rho[i];
                pF[i] = p[i];
                uF[i] = vel[i];
            }
            VtkWriter w(mesh);
            w.addCellScalar("rho", rhoF);
            w.addCellScalar("p", pF);
            w.addCellVector("U", uF);
            if (eosReport)
            {
                for (label i = 0; i < n; ++i)
                {
                    TF[i] = eos->temperature(p[i], rho[i]);
                    cF[i] = eos->soundSpeed(rho[i], p[i]);
                }
                w.addCellScalar("T", TF);
                w.addCellScalar("c", cF);
            }
            // 5.554 (REALTRANS): the cell-field transport coefficients are
            // written when (and only when) transport{} declares them, so a
            // checker can re-derive each cell's LBC mu and conductivity from
            // (rho, p) and grade the closure end to end. Absent transport{}
            // the VTU keeps exactly the pre-5.554 field set.
            if (rgTransport.declared)
            {
                for (label i = 0; i < n; ++i)
                {
                    scalar mu = 0.0, kap = 0.0;
                    prMix->transportAt(rho[i], p[i], rgTransport, mu, kap);
                    muF[i] = mu;
                    kapF[i] = kap;
                }
                if (rgTransport.hasViscosity) w.addCellScalar("mu", muF);
                if (rgTransport.conducting()) w.addCellScalar("kappa", kapF);
            }
            // 5.555 (COMPMULTI): composition fields -- temperature, sound speed
            // and the species mass fractions Y_<name>. The Y fields are kept in
            // a reserved vector at this scope so their addresses outlive the
            // addCellScalar calls until write() (the writer stores pointers).
            std::vector<Field<scalar>> yFields;
            if (mixtureOn)
            {
                for (label i = 0; i < n; ++i)
                {
                    TF[i] = Tcell[static_cast<std::size_t>(i)];
                    cF[i] = c[i];
                }
                w.addCellScalar("T", TF);
                w.addCellScalar("c", cF);
                yFields.reserve(nSpec);
                for (std::size_t k = 0; k < nSpec; ++k)
                {
                    yFields.emplace_back(n);
                    for (label i = 0; i < n; ++i)
                        yFields[k][static_cast<std::size_t>(i)]
                            = specMass[k][static_cast<std::size_t>(i)] / massV[i];
                    w.addCellScalar("Y_" + compMix.species[k].name, yFields[k]);
                }
            }
            w.write(vtk);
        }

        return ok ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("euler: ", e.what());
        return 1;
    }
}
