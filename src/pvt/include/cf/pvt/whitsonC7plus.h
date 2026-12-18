#pragma once

#include <string>
#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.260 (D7): Whitson (1983) C7+ characterisation by the continuous gamma
/// molar distribution. The number distribution over molecular weight is
///
///   p(M) dM = (M-eta)^(alpha-1) exp(-(M-eta)/beta) / (beta^alpha Gamma(alpha)) dM
///             on M in [eta, infinity)
///
/// (Whitson & Brule, SPE Monograph 20, Eq. 2.178; eta is the MW of the cut,
/// alpha the shape, beta the scale — all declared by the caller, the kernel
/// holds no tables). The C7+ is split into N pseudocomponents of EQUAL MOLE
/// FRACTION: the boundaries M_i solve the regularised lower incomplete gamma
///   P(alpha, (M_i - eta)/beta) = i/N,
/// and pseudocomponent i carries number-average MW
///   MW_i = eta + alpha beta N [P(alpha+1, x_i) - P(alpha+1, x_{i-1})],
///   x_i = (M_i - eta)/beta,  P(a, infinity) = 1.
/// (5.471: the alpha factor was missing in the original 5.260 transcription;
/// the N = 1 limit must return E[M] = eta + alpha beta, and the checker now
/// pins that limit and an independent quadrature of every cut mean.)
///
/// Consequences the checker pins at 1e-12: the cut mole fractions sum exactly
/// to the declared C7+ fraction (cut sum = total), and the gamma distribution
/// is normalised (the interval CDF differences are exactly 1/N).
struct WhitsonC7plusSplit
{
    scalar alpha = 0;
    scalar beta = 0;
    scalar eta = 0;       // MW of the cut boundary (first lower bound)
    std::vector<scalar> lowerMWs; // N cut boundaries, finite
    std::vector<scalar> upperMWs; // N cut tops; the last is +infinity
    std::vector<scalar> moleFractions; // N pseudocomponent feed fractions
    std::vector<scalar> numberAverageMWs; // N pseudocomponent MWs
};

/// Regularised lower incomplete gamma P(a, x) = gamma(a, x)/Gamma(a),
/// a > 0, x >= 0. Series for x < a+1, Lentz continued fraction otherwise
/// (Numerical Recipes algorithm; the checker mirrors it independently).
scalar regularizedGammaP(scalar a, scalar x);

/// Split zC7plus of C7+ into N equal-mole-fraction pseudocomponents.
/// Requires 0 < zC7plus <= 1, N >= 1, alpha > 0, beta > 0, eta >= 0.
WhitsonC7plusSplit whitsonC7plusGammaSplit(scalar zC7plus, scalar eta,
                                           scalar alpha, scalar beta,
                                           std::size_t N);

/// 5.471 (PVT): n/C/S three-family splitting of the C7+ (PIPESIM enumeration
/// "n/C/S three-family splitting"; Whitson & Brule, SPE Monograph 20, ch. 3,
/// describe the C7+ as a superposition of paraffinic, naphthenic and aromatic
/// gamma number distributions). HONEST SUBSET: the family mole fractions are
/// DECLARED inputs (the published inverse problem — recovering the three
/// fractions from the moments of a single overall distribution — is not
/// verifiable from two independent public sources and is NOT implemented;
/// recorded as a boundary). Each family f carries fraction F_f of the C7+ on
/// its OWN shifted gamma distribution [eta_f, infinity) with declared
/// (alpha_f, beta_f), and is split by the verified 5.260 equal-mole kernel, so
/// every family's cut table is bit-identical to splitting that family alone.
/// The family number- and weight-average MWs are the closed shifted-gamma
/// moments Mn = eta + alpha beta, Mw = (eta^2 + 2 eta alpha beta + alpha
/// (alpha + 1) beta^2) / (eta + alpha beta) (the checker re-derives both by
/// independent quadrature).
struct WhitsonC7plusFamilySpec
{
    std::string name;      // "n" | "C" | "S" (caller-labelled)
    scalar fraction = 0;   // family mole fraction WITHIN the C7+ (sum = 1)
    scalar alpha = 0;      // shape of the family number distribution
    scalar beta = 0;       // scale of the family number distribution
    scalar eta = 0;        // MW of the family's first member (cut offset)
    std::size_t components = 0; // pseudocomponent count for the family
};

struct WhitsonC7plusFamilyEntry
{
    std::string name;
    scalar fraction = 0;
    scalar numberAverageMW = 0; // eta + alpha beta (closed form)
    scalar weightAverageMW = 0; // E[M^2]/E[M] (closed form)
    WhitsonC7plusSplit split;   // the family's equal-mole cuts
};

struct WhitsonC7plusFamilySplit
{
    std::vector<WhitsonC7plusFamilyEntry> families;
};

/// Requires exactly three families, each fraction in (0, 1], the fractions
/// summing to 1 within 1e-12, and 0 < zC7plus <= 1.
WhitsonC7plusFamilySplit whitsonC7plusGammaSplitFamilies(
    scalar zC7plus, const std::vector<WhitsonC7plusFamilySpec>& families);

/// 5.542 (PVTWINV): moment-inverse of the three-family split. When the family
/// shapes (alpha, beta, eta, components) are declared and the fractions are
/// unknown, the overall C7+ moments Mn (number-average MW) and Mw
/// (weight-average MW) fix the three fractions by the mixture identities
///   sum F_f = 1,
///   Mn       = sum F_f Mn_f,
///   Mn * Mw  = sum F_f Mn_f Mw_f
/// (mole-fraction weighted moments of a superposition of number
/// distributions; Whitson & Brule, SPE Monograph 20), which is a 3x3 linear
/// system with the closed shifted-gamma family moments. Returns the split at
/// the recovered fractions; refuses a singular system (shapes whose moment
/// rows coincide), a non-physical Mw <= Mn, or a solution with any fraction
/// outside (0, 1]. The family fractions in `families` are ignored (the caller
/// must not declare them in this mode). The general nonlinear inverse where
/// alpha/beta/eta are also unknown remains a recorded boundary.
WhitsonC7plusFamilySplit whitsonC7plusGammaSplitFamiliesFromMoments(
    scalar zC7plus, scalar Mn, scalar Mw,
    const std::vector<WhitsonC7plusFamilySpec>& families);

} // namespace cf::pvt
