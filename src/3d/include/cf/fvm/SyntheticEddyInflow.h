// 5.664 (P1): synthetic-eddy LES inflow turbulence (Taylor-hypothesis SEM).
//
// LES needs a turbulent inlet, not a plug: a laminar inlet stays laminar for a
// long fetch and the resolved turbulence the model is meant to carry never
// appears. This header generates a divergence-shaped synthetic fluctuation on
// the inlet patch by superposing Gaussian eddies with random signs, convected
// past the inlet at the mean velocity (Taylor's frozen-turbulence hypothesis),
// and rescaled every step to a DECLARED turbulent intensity and length scale.
//
// Opt-in `inflowTurbulence{ model syntheticEddy; referenceVelocity (..);
// intensity; lengthScale; seed; eddyCount; }` inside the case. Absent, the inlet
// keeps the plug the patches declared and every step is byte-identical.
//
// The fluctuation is deterministic (a seeded LCG, no global RNG): the k-th eddy
// and the rescaling are reproducible, so a checker rebuilds the inlet RMS from
// the printed face values. The rescaling pins mean(|u'|^2) = 3 (I Uref)^2 exactly
// (isotropic target per-component RMS = I Uref) and subtracts the mean so the
// fluctuation carries no net momentum. This is a synthetic inlet generator, not
// a resolved precursor simulation; the eddies are Gaussian, not a divergence-free
// Fourier modes, and the Reynolds stress is isotropic by construction.
#ifndef CF_FVM_SYNTHETIC_EDDY_INFLOW_H
#define CF_FVM_SYNTHETIC_EDDY_INFLOW_H

#include <cmath>
#include <cstdint>
#include <vector>

#include "cf/common/Error.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

class SyntheticEddyInflow
{
public:
    struct Config
    {
        bool enabled = false;
        Vector referenceVelocity = Vector::zero();
        scalar intensity = 0;     // I = u_rms / Uref, > 0
        scalar lengthScale = 0;   // eddy Gaussian sigma, m, > 0
        int seed = 1;
        int eddyCount = 200;
    };

    SyntheticEddyInflow(const polyMesh& mesh, label inletPatch, const Config& cfg)
        : mesh_(mesh), inletPatch_(inletPatch), cfg_(cfg)
    {
        const scalar uref = mag(cfg_.referenceVelocity);
        if (!(uref > 0))
            cfFatal("inflowTurbulence: referenceVelocity must be non-zero");
        if (!(cfg_.intensity > 0) || !std::isfinite(cfg_.intensity))
            cfFatal("inflowTurbulence: intensity must be finite and positive");
        if (!(cfg_.lengthScale > 0) || !std::isfinite(cfg_.lengthScale))
            cfFatal("inflowTurbulence: lengthScale must be finite and positive");
        if (cfg_.eddyCount < 1)
            cfFatal("inflowTurbulence: eddyCount must be >= 1");
        dir_ = cfg_.referenceVelocity * (1.0 / uref);
        uref_ = uref;
        sigma_ = cfg_.lengthScale;

        const polyMesh::Patch& pa = mesh_.patches()[static_cast<std::size_t>(inletPatch_)];
        const auto& fc = mesh_.faceCentres();
        for (label j = 0; j < pa.size; ++j)
        {
            faces_.push_back(pa.start + j);
            centres_.push_back(fc[static_cast<std::size_t>(pa.start + j)]);
        }
        if (faces_.empty())
            cfFatal("inflowTurbulence: the inlet patch has no faces");

        // Inlet-plane bounding box, extended streamwise so convected eddies
        // recycle over the whole run.
        Vector lo = centres_[0], hi = centres_[0];
        for (const Vector& x : centres_)
            for (int k = 0; k < 3; ++k)
            {
                lo[k] = std::min(lo[k], x[k]);
                hi[k] = std::max(hi[k], x[k]);
            }
        const scalar ext = 4.0 * sigma_;
        // Eddy centers fill the plane bbox, extended along the flow direction.
        std::uint64_t state = static_cast<std::uint64_t>(cfg_.seed) * 2654435761u + 1;
        auto rnd = [&]() {
            state = state * 6364136223846793005ull + 1442695040888963407ull;
            return static_cast<scalar>(state >> 11) / 9007199254740992.0;
        };
        for (int e = 0; e < cfg_.eddyCount; ++e)
        {
            Eddy ed;
            for (int k = 0; k < 3; ++k)
                ed.centre[k] = lo[k] - ext + rnd() * (hi[k] - lo[k] + 2.0 * ext);
            // random unit-ish sign vector (isotropic components)
            Vector s{rnd() - 0.5, rnd() - 0.5, rnd() - 0.5};
            const scalar m = mag(s);
            ed.sign = (m > 1e-12) ? s * (1.0 / m) : Vector{1, 0, 0};
            eddies_.push_back(ed);
        }
        // Streamwise wrap length so the frozen field is periodic along the flow.
        wrapLen_ = (hi.x - lo.x) + 2.0 * ext;
        if (std::abs(dir_.x) > 0.5) wrapAxis_ = 0;
        else if (std::abs(dir_.y) > 0.5) wrapAxis_ = 1;
        else wrapAxis_ = 2;
        wrapLo_ = lo[wrapAxis_] - ext;
    }

    /// Write meanU + fluctuation onto the inlet faces at time t. The fluctuation
    /// is rescaled to mean(|u'|^2) = 3 (I Uref)^2 and zero-mean.
    void apply(volVectorField& U, scalar t)
    {
        const std::size_t n = faces_.size();
        std::vector<Vector> raw(n, Vector::zero());
        const scalar shift = uref_ * t;
        for (std::size_t i = 0; i < n; ++i)
        {
            // Sample the frozen eddy field at x - dir*Uref*t (Taylor hypothesis).
            Vector xs = centres_[i] - dir_ * shift;
            // wrap the streamwise coordinate so eddies recycle
            scalar& w = xs[wrapAxis_];
            w = wrapLo_ + std::fmod(w - wrapLo_, wrapLen_);
            if (w < wrapLo_) w += wrapLen_;
            Vector r = Vector::zero();
            for (const Eddy& ed : eddies_)
            {
                Vector d = xs - ed.centre;
                // wrap the streamwise separation too
                scalar& dw = d[wrapAxis_];
                dw = std::fmod(dw, wrapLen_);
                if (dw > 0.5 * wrapLen_) dw -= wrapLen_;
                if (dw < -0.5 * wrapLen_) dw += wrapLen_;
                const scalar g = std::exp(-mag2(d) / (2.0 * sigma_ * sigma_));
                r = r + ed.sign * g;
            }
            raw[i] = r;
        }
        // zero mean
        Vector mean = Vector::zero();
        for (const Vector& r : raw) mean = mean + r;
        mean = mean * (1.0 / static_cast<scalar>(n));
        scalar ms = 0;
        for (Vector& r : raw) { r = r - mean; ms += mag2(r); }
        ms /= static_cast<scalar>(n);
        const scalar target = 3.0 * (cfg_.intensity * uref_) * (cfg_.intensity * uref_);
        const scalar scale = (ms > 1e-30) ? std::sqrt(target / ms) : 0.0;
        for (std::size_t i = 0; i < n; ++i)
            U.setFaceValue(faces_[i], cfg_.referenceVelocity + raw[i] * scale);
        lastRms_ = std::sqrt(ms) * scale;   // magnitude RMS after scaling
        lastMean_ = mean * scale;
    }

    scalar magnitudeRms() const { return lastRms_; }
    scalar targetMagnitudeRms() const
    {
        return std::sqrt(3.0) * cfg_.intensity * uref_;
    }
    label faceCount() const { return static_cast<label>(faces_.size()); }

private:
    struct Eddy { Vector centre = Vector::zero(); Vector sign = Vector::zero(); };
    const polyMesh& mesh_;
    label inletPatch_;
    Config cfg_;
    Vector dir_ = Vector::zero();
    scalar uref_ = 0, sigma_ = 0, wrapLen_ = 0, wrapLo_ = 0;
    int wrapAxis_ = 0;
    std::vector<label> faces_;
    std::vector<Vector> centres_;
    std::vector<Eddy> eddies_;
    scalar lastRms_ = 0;
    Vector lastMean_ = Vector::zero();
};

} // namespace cf

#endif