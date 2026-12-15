#pragma once

#include <string>
#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// Universal gas constant, J/(mol K).
inline constexpr scalar kGasConstant = 8.314462618;

/// One component of a hydrocarbon / acid-gas mixture.
/// Critical constants, acentric factor and molar mass are the standard
/// tabulated values for natural gas and condensate systems.
struct Component
{
    std::string name;
    scalar molarMass = 0; // kg/mol
    scalar Tc = 0;        // K
    scalar Pc = 0;        // Pa
    scalar acentric = 0;  // -
    // Experimental critical compressibility factor Zc_exp = Pc·Vc_exp/(R·Tc).
    // 0 == undeclared, so every existing component is bit-identical. Declared
    // only for the Zudkevitch-Joffe (1970) volume-translation c_i, which
    // closes the translation from (Tc, Pc, omega, Zc_exp) alone.
    scalar zc = 0;
    // Mathias-Copeman (1983) alpha coefficients (c1, c2, c3). Empty == the
    // PR76/PR78 kappa branch, so every undeclared component is bit-identical
    // to the historical kernel. Multiflash carries exactly this extrapolation
    // (cubiceos::MathiasCopemanpGenericExtrapolation,the vendor PVT model).
    std::vector<scalar> mcAlpha;
    // Twu (1995) three-parameter alpha coefficients (L, M, K). Empty == the
    // Soave-type arm (PR76/PR78 kappa for PR, Soave m for SRK), so every
    // undeclared component is bit-identical to the historical kernel. The
    // published form is ln alpha = L(1-Tr) + M(1-Tr^2) + K(1-Tr^3); it is
    // shared by the PR and the SRK family (Twu, Coon & Cunningham, Fluid
    // Phase Equilibria 105 (1995) 49). Mutually exclusive with mcAlpha.
    std::vector<scalar> twuAlpha;
    // Peneloux-type volume translation shift c_i (m3/mol), applied to the
    // READ-OUT molar volume only: v' = v - sum_i x_i c_i. The EOS pressure,
    // fugacities and flash stay untouched, so the translation cannot move
    // the VLE solution (Peneloux et al., Fluid Phase Equilibria 13 (1982)
    // 99). 0 == undeclared, bit-identical to before. Declared directly, or
    // derived from zra below; the two are mutually exclusive.
    scalar shiftC = 0;
    // Rackett compressibility Z_RA for the Peneloux (1982) estimate
    // c_i = 0.40768 (R Tc_i / Pc_i) (0.29441 - Z_RA,i). 0 == undeclared;
    // when present it replaces shiftC at parse time.
    scalar zra = 0;
};

Component methane();
Component ethane();
Component propane();
Component iButane();
Component nButane();
Component nPentane();
Component nHexane();
Component carbonDioxide();
Component hydrogenSulphide();
Component nitrogen();
Component water();

/// Lookup by the dictionary name (case sensitive, e.g. "nButane").
/// Returns the component and sets found; use the throwing variant in
/// user-facing paths so a typo in a case file is a fatal error.
Component componentByName(const std::string& name, bool& found);
Component requireComponent(const std::string& name);

/// Feed composition: components + mole fractions (kept normalised by the
/// caller through Mixture::normalise()).
class Mixture
{
public:
    Mixture() = default;
    explicit Mixture(std::vector<Component> comps) : comps_(std::move(comps)) {}

    const std::vector<Component>& components() const { return comps_; }
    std::size_t size() const { return comps_.size(); }

    void add(const Component& c, scalar moleFraction);
    /// Append a component with an explicit fraction and return its index.
    std::size_t index(const std::string& name) const;

    std::vector<scalar>& fractions() { return z_; }
    const std::vector<scalar>& fractions() const { return z_; }
    void setFractions(std::vector<scalar> z);
    void normalise();

    scalar molarMass() const; // kg/mol of the mixture
    scalar massFraction(std::size_t i) const;

    /// Declared binary-interaction parameter for the PR van der Waals one-fluid
    /// mixing rule a_ij = sqrt(a_i a_j)(1 - kij). Symmetric with a zero diagonal,
    /// and zero everywhere until setBinaryInteraction is called, so a mixture
    /// that declares none is bit-identical to the kij = 0 rule.
    void setBinaryInteraction(std::size_t i, std::size_t j, scalar kij);
    scalar binaryInteraction(std::size_t i, std::size_t j) const;

    /// 5.471 (PVT): optional per-pair temperature slope of the binary
    /// interaction, on the published Stryjek linear arm
    ///   kij(T) = kij0 + kT_ij * (T - 273.15)
    /// (Privat & Jaubert, Fluid Phase Equilibria 567 (2023) 113697, Eq. (33),
    /// restating Stryjek's correlation; the same linear-in-T arm appears as the
    /// D*T term of the DECHEMA/Knapp et al. (1982) kij(T) polynomial as
    /// tabulated in EN ISO 18453:2005). Symmetric, zero diagonal, absent ==
    /// every existing case bit-identical: binaryInteractionAt(i, j, T) returns
    /// binaryInteraction(i, j) exactly when no slope is declared (0 * (T -
    /// 273.15) == 0.0 and kij0 + 0.0 == kij0 in IEEE arithmetic).
    void setBinaryInteractionSlope(std::size_t i, std::size_t j, scalar kT);
    scalar binaryInteractionSlope(std::size_t i, std::size_t j) const;
    scalar binaryInteractionAt(std::size_t i, std::size_t j, scalar T) const;

    std::string describe() const; // "methane 0.500000 ethane ..."

private:
    std::vector<Component> comps_;
    std::vector<scalar> z_;
    std::vector<std::vector<scalar>> kij_; // empty == all zero
    std::vector<std::vector<scalar>> kijSlope_; // 5.471: empty == all zero
};

/// 5.471 (PVT): Chueh & Prausnitz (1967) binary interaction parameter from
/// the London-theory critical-volume rule,
///   kij = 1 - [ 2 (Vc_i Vc_j)^{1/6} / (Vc_i^{1/3} + Vc_j^{1/3}) ]^3,
/// i.e. the geometric-mean deviation implied by their 1-2 cross-coefficient
/// rule. Verified sources: Privat & Jaubert, Fluid Phase Equilibria 567
/// (2023) 113697, Eq. (28) (open access, "Chueh and Prausnitz derived a
/// semitheoretical expression for the constant kij from London's theory");
/// the same 1-2 construction (pseudo-critical cross volume
/// Vc_ij = (1/8)(Vc_i^{1/3} + Vc_j^{1/3})^3 with Tc_ij = sqrt(Tc_i Tc_j)
/// (1 - kij)) is restated independently in arXiv:2408.05947v1, Eq. (11)-(15),
/// citing Chueh & Prausnitz, AIChE J. 13 (1967) 109. Both components must
/// declare criticalCompressibility (Vc = Zc R Tc / Pc); a missing one is a
/// fatal error, never a silent fallback. Symmetric; zero for i == j.
scalar chuehPrausnitzKij(const Component& ci, const Component& cj);

} // namespace cf::pvt
