#pragma once

#include <functional>
#include <vector>

#include "cf/pvt/BlackOil.h"
#include "cf/common/Rheology.h"
#include "cf/1d/UserCorrelation.h"

namespace cf
{

/// Beggs & Brill (1973) two-phase pressure-gradient correlation, implemented
/// from the published defining equations and cross-checked coefficient set:
///   - flow-pattern map with the L1..L4 boundaries (regimes: segregated,
///     transition, intermittent, distributed),
///   - horizontal liquid holdup HL(0) = a lambda^b / Nfr^c per regime
///     (segregated 0.98/0.4846/0.0868, intermittent 0.845/0.5351/0.0173,
///     distributed 1.065/0.5824/0.0609); the transition regime blends the
///     two NEIGHBOURING regimes' complete branch gradients with weight
///     w = (L3 - Nfr)/(L3 - L2) -- each branch its own holdup, inclination
///     set, friction multiplier and Ek -- and reports the blend of the
///     branch holdups, so the L2 / L3 boundaries stay continuous,
///   - inclination correction psi = 1 + C(sin 1.8th - sin^3 1.8th / 3),
///     C = (1-lambda) ln(d lambda^e Nlv^f Nfr^h) with the published
///     uphill/downhill coefficient sets (distributed uphill: C = 0),
///   - two-phase friction factor f_tp = f_ns exp(S) on y = lambda/HL^2 with
///     the S polynomial and the 1 < y < 1.2 logarithmic branch,
///   - pressure gradient (rho_s g sin(th) + f_tp rho_m vm^2 / 2D)
///     / (1 - Ek), Ek = vsg vm rho_m / p (acceleration): the elevation head
///     uses the slip / in-situ density rho_s, while BOTH the friction term
///     and the acceleration correction Ek use the NO-SLIP density rho_m
///     (Standard Handbook Eq. 4.52-4.54; Brill & Beggs 1991). Using rho_s
///     in Ek is a common secondary simplification, not the published law.
/// The correlation operates on in-situ superficial velocities; the caller
/// derives them from the black-oil stream (cf/pvt/BlackOil.h).
struct BeggsBrillIn
{
    double rhoL = 0;         // kg/m3
    double rhoG = 0;         // kg/m3
    double muL = 0;          // Pa s
    double muG = 0;          // Pa s
    double sigma = 0.03;     // N/m
    double vsl = 0;          // m/s superficial liquid
    double vsg = 0;          // m/s superficial gas
    double pPa = 0;          // absolute pressure (acceleration term)
    double diameter = 0;     // m
    double roughness = 0;    // m
    double angleDeg = 0;     // from horizontal, positive = uphill
    // 5.76 (A5 increment 2): the LIQUID phase's generalized-Newtonian law.
    // Only the liquid's share of the no-slip mixture viscosity is repriced
    // (on the mixture wall rate gdot = 8 vm / D, with the Rabinowitsch K'),
    // leaving the published holdup, flow-pattern and inclination
    // correlations -- none of which reads a viscosity -- exactly as they
    // are. The default is the undeclared fluid, bit for bit.
    Rheology liquidRheology;
    // 5.88 (D4 increment 2): the WRITABLE side of the flow-pattern dispatch
    // surface. The map in beggsBrillPattern is the single source of truth and
    // is ALWAYS evaluated -- its four boundaries and its own verdict stay
    // readable on the output -- but a non-negative value here selects which
    // regime's holdup law and inclination coefficients the gradient actually
    // uses (0 segregated, 1 transition, 2 intermittent, 3 distributed).
    // Beggs-Brill is a correlation, and field observation routinely knows the
    // pattern better than the map does, which is why the simulators expose this
    // override. -1 (the default) means "ask the map", and in that case every
    // number below is exactly what 5.85 produced, bit for bit.
    int forcedRegime = -1;
    // PIPESIM-style orthogonal axis: WHICH flow-pattern map produced the
    // regime the holdup law dispatches on. -1 / 0 = Beggs-Brill's published
    // (lambda, Nfr) map (the only pre-existing path); 1 = Taitel-Dukler's
    // horizontal map; 2 = Duns-Ros L1/L2 regions; 3 = Orkiszewski vertical
    // L_B/L_S/L_M boundaries; 4 = Eaton's horizontal velocity lines. Every
    // non-BB map is a published criterion already present inside its own
    // holdup family, lifted to a standalone surface and relabelled into the
    // BB regime set at the dispatch boundary; the raw verdict stays in
    // BeggsBrillOut::mapRegime. Independent of `correlation`: PIPESIM's BBOTD
    // is correlation == 0 together with flowPatternMap == 1.
    int flowPatternMap = -1;
    // 5.143 (G4): WHICH published holdup law prices the liquid content. The
    // correlation family is a second dispatch surface, orthogonal to the
    // flow-pattern map above: 0 (the default) is Beggs-Brill's own horizontal
    // + inclination holdup, exactly what 5.85 priced, bit for bit. 1 selects
    // the Hagedorn-Brown holdup as restated by Whitson, Brule & Stephenson
    // (JPT 2017, Appendix E), 2 the Duns-Ros (API DL Bulletin 34) holdup
    // region skeleton and 3 (5.155) the OLGAS-steady public mechanistic
    // skeleton, a Taitel-Dukler regime-dispatched steady holdup; ALL replace
    // ONLY the horizontal + inclination holdup block in beggsBrillDpDs,
    // leaving the flow-pattern map, the friction multiplier S(y), the
    // elevation and acceleration terms and the march itself untouched. A
    // non-zero value therefore moves the holdup and, through it, the
    // slippage density in the elevation and Ek terms and the friction
    // multiplier on y = lambda/HL^2, but nothing else. See beggsBrill.cpp
    // for the laws and the Duns-Ros / OLGAS-steady provenance caveats.
    //
    // 5.241 (P0): two more published families ride the same dispatch surface.
    //   4 = mukherjeeBrill: the Mukherjee & Brill (1983/1985) inclined-pipe
    //       holdup H_L = exp[(C1 + C2 sin t + C3 sin^2 t + C4 N_mu^2)
    //       (N_gv^C5 / N_lv^C6)] with the three coefficient sets of the
    //       published table (Table E-2, Nodal Analysis of Oil and Gas
    //       Production Systems); it replaces ONLY the holdup block exactly
    //       as laws 1..3 do (the friction multiplier stays Beggs-Brill's,
    //       stated as a boundary -- MB also publishes its own two-phase
    //       friction factor, not adopted here).
    //   5 = lockhartMartinelli: the horizontal Lockhart-Martinelli /
    //       Chisholm two-phase FRICTION multiplier phi_L^2 = 1 + C/X + 1/X^2
    //       on the liquid-alone gradient, with the published four C values.
    //       LM is a friction method, not a holdup law: its holdup is the
    //       no-slip content lambda (declared), and this family prices the
    //       FRICTION term itself instead of Beggs-Brill's S(y) multiplier.
    //   6 = orkiszewski: the Orkiszewski (1967) VERTICAL-pipe flow-regime
    //       holdup, transcribed along the published TEXTBOOK FORMULA path:
    //       the L_B/L_S/L_M regime boundaries, Griffith-Wallis bubble holdup,
    //       the two-branch slug slip velocity formula, the transition
    //       interpolation and the mist no-slip content. PROVENANCE WARNING:
    //       the original method reads C1/C2 off two charts; this kernel uses
    //       the textbook's declared FORMULA substitution for the slug slip
    //       velocity and a declared linear blend across the 3000 < N_Re < 8000
    //       band where the published version is a chart trial-and-error. It
    //       has NOT been checked against the paper's 148-well data, and the
    //       friction term stays Beggs-Brill's S(y) (Orkiszewski's own
    //       continuous-phase friction factor is not adopted). Treat the
    //       numbers as engineering estimates, exactly as Duns-Ros declares.
    //   7 = gray: the Gray (1978, API 14B App. B; cited as Gray 1974)
    //       VERTICAL wet-gas skeleton, again along the published formula
    //       path: the Aziz-Govier-Fogarasi (1972) bubble/slug content that
    //       Gray adopted verbatim, his own closed-form mist liquid fraction
    //       E_L, and the published froth-to-mist terminal velocity as the
    //       pivot. PROVENANCE WARNING: the underlying Govier-Radford-Dunn
    //       map is a CHART and is not reproduced; the friction term stays
    //       Beggs-Brill's S(y); the answer has NOT been checked against
    //       API 14B's 108-well set. Vertical upflow only.
    //   8 = ansari: the Ansari, Sylvester, Sarica, Shoham & Brill (1994)
    //       upstream MECHANISTIC skeleton. Bubble band: the drift-flux
    //       content H_L = 1 - v_sg/(1.2 v_m + v_b) with Harmathy's bubble
    //       drift v_b = 1.53[sigma g drho/rhoL^2]^(1/4); above alpha = 0.25
    //       (Taitel's critical gas fraction) it hands over to the slug
    //       unit cell E_L = [E_s V_t + V_gdb(1-E_s) - v_sg]/V_t, with
    //       Gregory's E_s = 1/[1+(v_m/8.66)^1.39] bounded to [0.48,1],
    //       Bendiksen's vertical Taylor drift 0.35 sqrt(gD drho/rhoL) and
    //       Ansari's dispersed-bubble velocity V_gdb = 1.2 v_m + v_b E_s^0.1.
    //       PROVENANCE WARNING: the ANNULAR branch is declared OUT OF SCOPE
    //       this increment -- the paper's film-thickness / entrainment
    //       triangle is not transcribed, so annular (above the published
    //       3.1[sigma g drho/rhoG^2]^0.25 cut) falls back to the no-slip
    //       content, as Duns-Ros Region III and Orkiszewski's mist already
    //       do. The four-regime map is therefore a composite of published
    //       pieces, the friction term stays Beggs-Brill's S(y), the result
    //       has NOT been checked against the paper's well data bank, and it
    //       is vertical upflow only.
    //
    // 5.263..5.271 (batch I3): nine more published families ride the same
    // dispatch surface. Every one of them replaces ONLY the holdup block
    // (or, for the friction families noted below, the friction term) exactly
    // as 5.143 / 5.241 / 5.242 / 5.245 / 5.247 do; each carries its own
    // PROVENANCE caveat in beggsBrill.cpp.
    //   9  = zhangEtAl: Zhang, Wang, Sarica & Brill (2003) unified model,
    //      the Taitel-Dukler map (10) dispatching a stratified/wavy level,
    //      a slug-body content, a bubbly drift-flux content and a declared
    //      no-slip annular fallback.
    //   10 = taitelDukler: Taitel & Dukler (1976) horizontal regime map as a
    //      public dispatch surface (taitelDuklerPattern) plus its stratified
    //      equilibrium level as the holdup; the map curves are transcribed
    //      closed forms, NOT traced from the paper's chart.
    //   11 = govierAziz: Govier & Aziz (1972) vertical slug unit cell,
    //      H_L = 1 - v_sg/(0.5 sqrt(g D drho/rhoL) + 1.2 v_m), clamped to
    //      [lambda, 1]; vertical upflow only, else no-slip.
    //   12 = oliemans / 13 = baxendellThompson: horizontal Lockhart-
    //      Martinelli-FAMILY FRICTION methods (the code-5 architecture):
    //      holdup is the declared no-slip content and the friction term is
    //      phi_L^2 (dp/ds)_L with phi_L^2 = (1 + 0.28 X^-0.71)^2 (Oliemans)
    //      or 1 + 0.28 X^-0.71 (Baxendell-Thompson).
    //   14 = duklerKagan: Dukler & Kagan (1972) vertical annular film: the
    //      film thickness solves the declared interface-drag / film-weight
    //      balance (Wallis-form f_i = 0.005 + 0.015/delta*); outside the
    //      annular cut the content falls back to no-slip.
    //   15 = fanBrill: the Fan & Brill (1990) LINEAGE drift-flux asymptotic
    //      H_L = 1 - v_sg/(1.2 v_m + 0.35 sqrt(g D drho/rhoL)) clamped to
    //      [lambda, 1], vertical upflow only (declared transcription of the
    //      asymptotic form, not the paper's full coefficient table).
    //   16 = shippen / 19 = noslip: the no-slip friction methods (Shippen &
    //      Tracy's simplified line): H_L = lambda, f_tp = f_ns, the whole
    //      gradient on the no-slip density; 19 is the same declared law as
    //      the family's own entry, cross-anchored to 16.
    //   17 = salama: Salama (2021) inclined Taylor-bubble content: the
    //      Govier-Aziz cell with the buoyancy scaled by sqrt(cos theta).
    //   18 = eaton: Eaton (1972) velocity-line horizontal map (ft/s): the
    //      five published lines price the regime; plug/slug carry the
    //      Griffith-Wallis bubble content, stratified/transition/annular
    //      the no-slip content.
    //   20 = griffithWallis: the Griffith & Wallis (1961) bubble / slug /
    //      mist vertical composite: the same bubble branch the hbGriffith
    //      arm uses, the 0.5 sqrt(g D drho/rhoL) + 1.2 v_m slug cell, and
    //      the published froth-to-mist terminal velocity as the mist cut.
    //   100+N (N = 1..40) = userN: a USER correlation loaded from the pipe's
    //      `correlationLibrary "path";` (5.270, cf/1d/UserCorrelation.h). The
    //      library's cfUserHoldup prices the holdup block and nothing else.
    //   21 = tuffpSteady (batch-olga-driftflux, P3 port): the Tait-Duckler
    //      unified two-fluid steady closure on the Nicklin drift-flux form
    //      HL = 1 - lambda/(C0 + Vgj/vm): vertical transitions on the
    //      published loci (bubbly -> slug at vsg > 0.2 (g sigma drho/rhoL^2)
    //      ^(1/4), slug -> annular-mist at the flooding point vsg (rhoG /
    //      (g sigma drho))^(1/4) >= 3.1), horizontal/deviated bands on the
    //      mixture Froude number (stratified < 0.3, intermittent < 1,
    //      dispersed above). PROVENANCE: engineering restatement of the
    //      TUFFP family's published loci transcribed for steady marching;
    //      the friction term stays Beggs-Brill's S(y).
    //   22 = xiao (batch-pipesim-gap 3, PIPESIM XIAO): the TULSA X-model
    //      mechanistic model, re-derived function-by-function from the
    //      published Xiao description. Unlike
    //      every family above it is NOT a holdup law riding the S(y)
    //      architecture: it carries its own regime map and prices the
    //      holdup AND the friction / elevation / acceleration gradients
    //      from its own force balances, so it returns the full gradient and
    //      leaves the Beggs-Brill friction multiplier untouched. Domain:
    //      near-horizontal (the +/-15 deg effective band, a warning beyond);
    //      g = 9.81 inside as the vendor uses it. The vendor's own regime
    //      verdict is reported in BeggsBrillOut::xiaoRegime.
    //   23 = dukler (batch-pipesim-gap 4, PIPESIM TDUK / DUKHL): the Dukler
    //      (AGA) liquid holdup, re-derived VERBATIM from the published
    //      DUKHL fixed-point iteration over the digitized chart
    //      (11 G breakpoints, 10 lambdaL->HL curves + the no-slip
    //      identity, group G = 1488 VM Qtot bracket / rho_ns, the >= lambdaL
    //      clamp, the 0.01 relative tolerance). Like the
    //      holdup-only families it replaces ONLY the holdup block: the
    //      vendor's own the vendor friction routine friction / elevation assembly (a runtime-built
    //      Flanigan table) is NOT adopted, so the S(y) friction multiplier, the
    //      in-situ elevation and the Ek correction stay Beggs-Brill's.
    int correlation = 0;
    // 5.269 (batch I3): the declared VARIANT of a family, 0 (the default)
    // being every existing number bit for bit. Non-zero is legal ONLY on the
    // family it belongs to (addPipe refuses anything else):
    //   1 = rhoSInEk (beggsBrill): the acceleration correction Ek prices the
    //       SLIP density rho_s instead of the no-slip rho_m - the common
    //       secondary simplification the header's main comment names;
    //   2 = noFloor (hagedornBrown): drop the >= lambda lower bound of the
    //       Whitson restatement's chart answer (the bound is the kernel's
    //       declared clamp, not the paper's);
    //   3 = noRl1 (dunsRos): Region I prices the bare no-slip content instead
    //       of the 1 + 0.3 (v_sl + v_sg) multiplier skeleton.
    int variant = 0;
    // 5.270 (batch I3): the resolved plug-in for correlation >= 100, loaded
    // by the network parser from the pipe's correlationLibrary. Null with a
    // userN code is a parse-time refusal, never a silent fallback.
    CfUserHoldupFn userHoldup = nullptr;
    // 2026-11-25: with correlation hagedornBrown, switch on the Griffith
    // bubble / mist holdup branches of the classic vertical method (the
    // Whitson 2017 restatement in this kernel carries only the middle chart).
    // False keeps every existing Hagedorn-Brown number bit-for-bit.
    bool griffithBranches = false;
};

struct BeggsBrillOut
{
    double dpPerMeter = 0; // Pa/m pressure DROP along the flow direction
    double holdup = 0;     // liquid volume fraction HL
    int regime = 0;        // the regime the gradient was priced with: the
                           // forced one when forcedRegime >= 0, else
                           // regimeFromMap below
    double lambdaL = 0;    // no-slip liquid content
    double fNs = 0;        // no-slip Darcy friction factor
    double fTp = 0;        // two-phase Darcy friction factor
    // 5.85 (D4 increment 1): the flow-pattern dispatch surface read out at
    // this segment -- the four L boundaries at the segment's lambda and the
    // transition blend weight (nonzero only in regime 1). The gradient
    // dispatches its holdup through beggsBrillPattern, so these are the
    // numbers that selected the holdup, not a second evaluation.
    double l1 = 0, l2 = 0, l3 = 0, l4 = 0;
    double transitionWeight = 0;
    // 5.88 (D4 increment 2): the map's OWN verdict at this segment, kept
    // whether or not a forced regime overrode it. The pair (regime,
    // regimeFromMap) is how a caller sees the disagreement it just asked for;
    // `transitionWeight` is the blend weight actually used, which for a forced
    // transition is the published (L3 - Nfr)/(L3 - L2) held to [0, 1] so a
    // forced blend stays convex outside the band the map draws it in.
    int regimeFromMap = 0;
    // The selected map's OWN regime number before any translation into the
    // Beggs-Brill regime set. Equal to regimeFromMap on the BB map (0..3);
    // on the TD map it is 0 stratified, 1 wavy, 2 intermittent, 3 dispersed,
    // 4 annular-mist. Pure readout: hydraulic numbers use `regime`.
    int mapRegime = 0;
    // PIPESIM batch 3 (correlation 22 = xiao): the X-model's OWN regime
    // verdict — 1 LIQ, 2 GAS, 3 stratified smooth, 4 stratified wavy,
    // 5 intermittent, 6 annular, 7 dispersed bubble (0 when the family is
    // not in force). The gradient and holdup above are priced on it.
    int xiaoRegime = 0;
};

/// 5.85 (D4 increment 1): the Beggs-Brill flow-pattern map as a standalone
/// dispatch surface. Given the no-slip liquid content lambda and the Froude
/// number Nfr = vm^2/(g D), returns the regime (0 segregated, 1 transition,
/// 2 intermittent, 3 distributed), the four published boundaries
///   L1 = 316 lambda^0.302,      L2 = 0.0009252 lambda^-2.4684,
///   L3 = 0.1 lambda^-1.4516,    L4 = 0.5 lambda^-6.738,
/// and the transition blend weight w = (L3 - Nfr)/(L3 - L2) (regime 1 only).
/// beggsBrillDpDs dispatches through this function -- it is the single source
/// of truth for the map, queryable independently of any flow solve.
struct BeggsBrillPattern
{
    int regime = 0;
    double l1 = 0, l2 = 0, l3 = 0, l4 = 0;
    double transitionWeight = 0;
};

BeggsBrillPattern beggsBrillPattern(double lambda, double nfr);

/// 5.264 (batch I3): the Taitel & Dukler (1976) horizontal flow-regime map as
/// a standalone dispatch surface, queryable independently of any gradient.
/// SI inputs (the map's own coordinates are dimensionless; the inclination
/// enters through cos(theta) on the buoyancy). The coordinates are the
/// published Martinelli parameter X^2 = (dp/dx)_LS / (dp/dx)_GS and
/// Y^2 = (dp/dx)_GS / (g (rhoL - rhoG) cos(theta)), each single-phase gradient
/// a Darcy-Colebrook friction at the phase's OWN superficial velocity; the
/// stratified equilibrium level h*/D solves the published liquid force balance
///   tau_i S_i = (dp/dx)_LS [ (D/4) S_L - A_L ]
/// by bisection (closed-form segment geometry), and the declared curve set is
///   A: F^2 = 4 (Kelvin-Helmholtz, F^2 = rhoG v_sg^2/(g D drho (1-h*)^2))
///   B: h* = 0.5 (X = 1.6 on the published chart)
///   D: F^2 h*(1-h*) = 1 (transition to dispersed)
///   mist: sqrt(rhoG) v_sg >= 15 in published field units (Wallis flooding
///   form, the annular-mist cut).
/// PROVENANCE: the curves are transcribed CLOSED FORMS of the published
/// criteria, not points traced from the paper's chart; regime numbering is
/// 0 stratified, 1 wavy, 2 intermittent, 3 dispersed, 4 annular-mist.
struct TaitelDuklerMap
{
    int regime = 0;
    double x = 0;      // the Martinelli parameter X
    double y2 = 0;     // Y^2
    double hOverD = 0; // the stratified equilibrium level h*/D
    double f2 = 0;     // the Kelvin-Helmholtz F^2 at h*
};

TaitelDuklerMap taitelDuklerPattern(double rhoL, double rhoG, double muL,
                                    double muG, double vsl, double vsg,
                                    double d, double roughness,
                                    double sinTheta);

/// The independent flow-pattern-map axis. BB is the shipped default; the
/// other values are the published criteria already present inside the
/// corresponding holdup families, lifted to standalone surfaces so a map can
/// be combined with ANY holdup law (PIPESIM's orthogonal design).
enum FlowPatternMapCode
{
    FLOW_MAP_BB = 0,
    FLOW_MAP_TD = 1,
    FLOW_MAP_DR = 2,
    FLOW_MAP_ORK = 3,
    FLOW_MAP_EATON = 4,
    FLOW_MAP_MB = 5,
    FLOW_MAP_GA = 6,
};

/// Govier & Aziz (1972) vertical flow-pattern chart as used by Aziz, Govier &
/// Fogarasi, re-derived from the published branch
/// structure and transition equations. The two velocity numbers
/// are field-unit (ft/s, lb/ft3, dyn/cm) and dimensionless:
///   N_y = v_sl (1.154 rho_l/sigma)^1/4
///   N_x = v_sg (rho_g/0.0764)^0.33 (1.154 rho_l/sigma)^1/4
/// field units (ft/s, lb/ft3, dyn/cm); 0.33 / 1.154 are the exact constants
///the vendor model uses (the paper prints 1/3 and 72/62.4).
/// boundaries:
///   N_1 = 0.51 (100 N_y)^0.172     bubble / slug
///   N_2 = 8.6 + 3.8 N_y            slug / transition (froth)
///   N_3 = 70 (100 N_y)^-0.152      transition / annular-mist
/// with the chart's vertical cut N_y >= 4 taking slug straight to mist at
/// N_x = 26.5. The four boundaries are exposed on the struct so a checker
/// can read them without re-deriving the chart.
/// regime 0 bubble, 1 slug, 2 transition (froth), 3 annular-mist.
struct GovierAzizPattern
{
    int regime = 0;
    double nlv = 0, ngv = 0, n1 = 0, n2 = 0, n3 = 0;
};

GovierAzizPattern govierAzizPattern(double vsl, double vsg, double rhoL,
                                    double rhoG, double sigma);

/// Mukherjee & Brill (1985, Int. J. Multiphase Flow 11(3); restated in Brill &
/// Mukherjee 1999 as Eqs. 4.128 / 4.130 / 4.131 / 4.133) inclined flow-pattern
/// map on the Duns-Ros velocity / viscosity numbers, all SI-consistent and
/// dimensionless: N_lv = v_sl (rhoL/(g sigma))^1/4, N_gv likewise on v_sg,
/// N_L = muL (g/(rhoL sigma^3))^1/4. The four published transitions are kept
/// on the struct so a checker can read them. theta is radians from horizontal,
/// positive = uphill.
/// regime 0 stratified, 1 annular (mist), 2 slug, 3 bubble.
struct MukherjeeBrillPattern
{
    int regime = 2;
    double nlv = 0, ngv = 0, nl = 0;
    double ngvSm = 0;    // slug / annular-mist boundary   (Eq. 4.130)
    double nlvBsUp = 0;  // upflow bubble / slug boundary  (Eq. 4.128)
    double ngvBs = 0;    // downflow bubble / slug boundary (Eq. 4.131)
    double nlvSt = 0;    // downflow stratified boundary  (Eq. 4.133)
};

MukherjeeBrillPattern mukherjeeBrillPattern(double vsl, double vsg, double rhoL,
                                            double sigma, double muL,
                                            double theta);

/// Duns-Ros (API Bulletin 34) region boundaries, in published field units.
/// regime 0 region I (below L1), 1 region II (L1..L2), 2 region III (above L2).
struct DunsRosPattern
{
    int regime = 0;
    double l1 = 0, l2 = 0, vslFt = 0, vsgFt = 0;
};

DunsRosPattern dunsRosPattern(double vsl, double vsg, double lambda,
                              double rhoL, double muL, double sigma, double d);

/// Orkiszewski (1967) vertical regime boundaries (field-unit velocity groups).
/// regime 0 bubble, 1 slug, 2 transition blend, 3 mist.
struct OrkiszewskiPattern
{
    int regime = 0;
    double lb = 0, ls = 0, lm = 0, ngv = 0;
    double vslFt = 0, vsgFt = 0, vmFt = 0, dFt = 0;
};

OrkiszewskiPattern orkiszewskiPattern(double vsl, double vsg, double d,
                                      double rhoL, double muL, double sigma,
                                      double sinTheta);

/// Eaton (1972) horizontal velocity-line map, in ft/s.
/// regime 0 stratified, 1 transition, 2 plug, 3 slug, 4 annular.
struct EatonPattern
{
    int regime = 0;
    double vslFt = 0, vsgFt = 0;
};

EatonPattern eatonPattern(double vsl, double vsg);

/// The map's raw regime number, translated into the Beggs-Brill regime set a
/// regime-consuming holdup law dispatches on. `mapRegime` keeps the raw value.
int flowPatternMapToBeggsBrillRegime(int map, int rawRegime);

/// The map-specific name of a raw regime, for reports and checkers.
const char* flowPatternMapRegimeName(int map, int rawRegime);

/// Translate a Taitel-Dukler regime (0 stratified, 1 wavy, 2 intermittent,
/// 3 dispersed, 4 annular-mist) into the Beggs-Brill regime set a holdup law
/// dispatches on: stratified/wavy -> segregated (0), intermittent -> (2),
/// dispersed/annular-mist -> distributed (3). The translation is the bridge
/// between the two orthogonal axes, never a second holdup law; the map's raw
/// verdict stays readable in BeggsBrillOut::mapRegime.
int taitelDuklerToBeggsBrillRegime(int tdRegime);

BeggsBrillOut beggsBrillDpDs(const BeggsBrillIn& in);

/// March a black-oil stream through one pipe: the stream's PVT state and
/// therefore the in-situ velocities evolve along the pipe, so the Beggs-Brill
/// gradient is evaluated per segment at the segment inlet pressure and the
/// march steps p - dpPerMeter ds from the upstream (higher-pressure) end.
/// sinTheta is the signed elevation ratio of the flow direction; a zero rate
/// degenerates to the static column on the local no-slip mixture density.
struct BeggsBrillMarchOut
{
    double pOutlet = 0;      // Pa
    double dpTotal = 0;      // Pa, pIn - pOutlet
    double massRate = 0;     // kg/s, invariant along the march
    double holdupMax = 0;    // largest HL encountered
    double holdupOutlet = 0;
    double lambdaOutlet = 0;
    double vmOutlet = 0;     // m/s, in-situ mixture velocity of the last
                             // segment
    double fTpOutlet = 0;    // two-phase Darcy friction of the last segment
    int regimeMin = 9;
    int regimeMax = -1;
    // 5.85 (D4 increment 1): the dispatch surface at the OUTLET segment --
    // its regime, no-slip content, Froude number and the four L boundaries.
    // regimeMin/Max stay the along-pipe envelope; these describe the last
    // segment alone, so a caller can read the map where the march ended.
    int regimeOutlet = 0;
    double nfrOutlet = 0;
    double l1Outlet = 0, l2Outlet = 0, l3Outlet = 0, l4Outlet = 0;
    // 5.459 (K1): the properties the black-oil march ACTUALLY priced each segment
    // with, one entry per segment, filled ONLY when SteadyThermal asks for
    // temperature-priced properties. Empty otherwise, so an undeclared case reports
    // and allocates exactly as before - and where they are filled, a checker can
    // recompute Standing/Vazquez-Beggs/Beggs-Robinson in Python from the segment's own
    // (p, T) and demand the same numbers, instead of trusting the march.
    std::vector<double> segRhoL, segMuL, segRs, segBo;
    // 5.88 (D4 increment 2): what the map itself said at the outlet segment.
    // Equal to regimeOutlet unless a forced regime overrode it, in which case
    // the difference is the override's footprint on the readout.
    int regimeMapOutlet = 0;
    // The selected map's untranslated regime at the outlet segment, so a TD
    // map can be read as wavy / annular-mist rather than only as its BB
    // dispatch equivalent. Equal to regimeMapOutlet on the BB map.
    int mapRegimeOutlet = 0;
    bool ok = false;         // false when the march hit the pressure floor
    // 5.144 (G6): the outlet temperature (K) of the PASSIVE thermal march.
    // 0 when no SteadyThermal was handed to the march - every existing
    // caller reads nothing here and gets the isothermal march, bit for bit.
    double temperature = 0;
    // 5.158 (P18) / 5.159 (P22): the per-segment march profile, pushed for
    // every segment the march actually ran (fewer than `segments` entries
    // when the pressure floor stopped it early). The slug-start and risk
    // reports read these; the hydraulics never do, so they are a pure
    // readout that cannot move any pressure, rate or holdup number.
    std::vector<double> segPressure;    // Pa, the segment's inlet pressure
    std::vector<double> segHoldup;      // liquid volume fraction HL
    std::vector<double> segLambda;      // no-slip liquid content
    std::vector<double> segVm;          // m/s, in-situ mixture velocity
    std::vector<double> segRhoM;        // kg/m3, no-slip mixture density
    std::vector<int> segRegime;         // the regime the gradient priced with
    std::vector<double> segTemperature; // K at the segment inlet; 0 entries
                                        // when no thermal march was declared
    // 5.188 (G6b): the same points' absolute distance from the pipe inlet
    // (i * ds), pushed only on a thermal march. Empty on the isothermal path,
    // so no existing reader sees a new number.
    std::vector<double> segX;
};

/// 5.144 (G6): the passive temperature march of a steady pipe. The whole
/// point is PASSIVITY: the pressure solution above never reads T, so the
/// Joule-Thomson and wall terms price the outlet temperature along the
/// pressure profile the hydraulics already produced and cannot move a
/// single pressure, rate or holdup number. Per march segment, with ds the
/// segment length and pOld/pNew the segment's inlet/outlet pressures:
///   T <- T + mu(T, pOld) * (pNew - pOld)
/// where mu is the declared constant, or the fluid's own EOS value when
/// jtOfState is set (5.189); then, where the segment's overall
/// then, where the segment's overall coefficient per unit length U > 0
/// (the segmentU list when present, else wallHeatTransfer),
///   T <- T_wall + (T - T_wall) * exp(-U ds / (massRate * heatCapacity)),
/// the exact solution of the steady convective balance
///   m c_p dT/ds = U (T_wall - T)
/// over the segment. T_wall is the constant wallTemperature, or the
/// geothermal profile surfaceTemperature + geothermalGradient * depth with
/// depth measured DOWNWARD from the inlet datum (the march has no surface
/// datum of its own; the profile is anchored where the march starts). A
/// dead line carries no convective law, so the wall term is skipped when
/// the mass rate is zero. All-zero / null is the undeclared isothermal
/// march.
/// 5.299 (G6e): one HEATEXCHANGER duty on the steady thermal march. The
/// segment index is resolved by the caller (network.cpp knows the pipe length
/// and the march's segment count); this step applies the duty at that segment
/// only. controlled=true books the fixed duty=capacity (signed); controlled=
/// false drives the stream toward `setpoint` with the duty capped by capacity
/// (capacity>0 heats only, capacity<0 cools only, capacity==0 unbounded). The
/// temperature change is duty / (massRate * heatCapacity), the same c_p the
/// wall relaxation divides by; a zero mass rate carries no convective duty.
struct HeatExchangerSpec
{
    int segment = -1;      // march segment the duty acts on (0-based)
    double capacity = 0;   // W, signed: +heating / -cooling limit
    double setpoint = 0;   // K, target temperature (setpoint mode)
    bool controlled = false;
};

struct SteadyThermal
{
    double temperatureIn = 0;      // K at the march inlet
    double jouleThomson = 0;       // K/Pa, signed: dT = jt * dp along the march
    double wallHeatTransfer = 0;   // W/(m K) per unit length, 0 = insulated
    const std::vector<double>* segmentU = nullptr; // per-segment U, size == segments
    int wallModel = 0;             // 0 constant wallTemperature, 1 geothermal
    double wallTemperature = 0;    // K (constant model)
    double surfaceTemperature = 0; // K (geothermal at the inlet datum)
    double geothermalGradient = 0; // K/m of true vertical depth below the inlet
    double heatCapacity = 0;       // J/(kg K), the stream's c_p
    // 5.189: the EOS-derived Joule-Thomson. When non-null the coefficient at
    // each segment is evaluated from the fluid's own equation of state at
    // that segment's inlet (T, p) instead of the constant above, so the march
    // follows the curve a real gas would instead of one declared number. The
    // march stays explicit and one-way: the callback sees only the state the
    // march has already reached, and it can never feed back into pressure.
    const std::function<double(double T, double p)>* jtOfState = nullptr;
    // 5.299 (G6e): the heat exchangers on this pipe, segment-resolved. Null /
    // empty is the 5.144 march bit for bit.
    const std::vector<HeatExchangerSpec>* exchangers = nullptr;
    // 5.476 (OLGA-keys / WALL group): electric wall heating per unit length
    // (W/m). Distributed along the segment: after the wall relaxation the
    // stream gains powerPerLength * ds / (massRate * heatCapacity) K, the
    // same m c_p dT = Q booking the exchanger uses. Zero is the 5.144 march
    // bit for bit.
    double powerPerLength = 0;
    // 5.459 (K1): black-oil ONLY. With this on, each march segment prices its
    // Vazquez-Beggs / Standing / Beggs-Robinson / Lee / DAK state at the
    // temperature the march has REACHED instead of at the stream's single declared
    // temperature, so a pipe that cools along its length also thickens and densifies
    // its oil and the profile it reports is the one its own thermal history produced.
    // False (the default, and the only possibility before this increment) leaves every
    // number bit for bit: the march keeps evaluating the undeclared copy of `fluid`.
    bool propertiesFromTemperature = false;
};

/// 5.144 (G6): one thermal segment step, shared by the black-oil and the
/// pvt-table marches so the two paths cannot drift apart. Returns the
/// segment-outlet temperature.
double steadyThermalAdvance(const SteadyThermal& th, double t,
                            double pOld, double pNew, int segment,
                            double ds, double sinTheta, double massRate);

/// 5.193 (G9): segSin, when given, carries sin(theta) per march segment --
/// one entry per segment, in the march's own order along the pipe. Absent, the
/// scalar sinTheta prices every segment, which is the pre-survey path bit for
/// bit. It exists because a directional well's inclination changes along the
/// measured depth, and the Beggs-Brill gradient reads the inclination TWICE:
/// in the elevation term and in the published holdup / pattern branches.
BeggsBrillMarchOut marchBeggsBrillPipe(const pvt::BlackOilFluid& fluid,
                                       double qoStd, double pInPa,
                                       double length, double diameter,
                                       double roughness, double sinTheta,
                                       int segments = 24,
                                       const Rheology& liquidRheology = {},
                                       int forcedRegime = -1,
                                       const std::function<double(double)>* sigmaOfP = nullptr,
                                       int correlation = 0,
                                       const SteadyThermal* thermal = nullptr,
                                       bool griffithBranches = false,
                                       const std::vector<double>* segSin = nullptr,
                                       int variant = 0,
                                       CfUserHoldupFn userHoldup = nullptr,
                                       int flowPatternMap = -1);

} // namespace cf
