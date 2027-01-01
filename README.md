# ChuanFlow · 川流

**An open, integrated multiphase-flow simulator: 1D steady-state production networks, 1D transient flow assurance, general-purpose 3D multiphase CFD, and native 1D ↔ 3D co-simulation — one case deck, one property library.**

[![License](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue)]()
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)]()
[![CI](https://github.com/zhaohai666/ChuanFlow/actions/workflows/ci.yml/badge.svg)](https://github.com/zhaohai666/ChuanFlow/actions/workflows/ci.yml)
[![Tests](https://img.shields.io/badge/regression-620%2F620-brightgreen)](CHANGELOG.md)

🌐 **English** · [简体中文](README.zh-CN.md) · [Development log (§5.x index, zh-CN)](CHANGELOG.md)

**Positioning.** ChuanFlow integrates four scopes in one code base: a 1D steady-state
network / production-system solver (capability target: Pipesim), a 1D transient multiphase
flow-assurance solver (capability target: OLGA — slugging, hydrates, shut-in/start-up
transients), a general 3D multiphase CFD solver (unstructured finite volume + VOF/PLIC +
Euler–Euler + a complete k-ε / SST / LES / DES / RSM turbulence family; capability target:
Fluent), and native 1D ↔ 3D co-simulation — for oil & gas gathering, wellbore production and
energy-equipment multiphase flows. Module completeness is stated as measured in the
repository, not as a marketing claim.

> **Status — please read before relying on it.** ChuanFlow is a research / pilot-project
> grade simulator maintained by a single core developer, at version `0.1.0`. It is **not** a
> drop-in replacement for Pipesim, OLGA or Fluent: there is no case-format compatibility with
> them, and almost none of the models have been back-validated against published experimental
> data (the repository ships exactly one external measured dataset — see
> [Verification status](#verification-status)). Every claim below is either reproducible by a
> shipped test or explicitly listed under [Known gaps](#known-gaps).

---

## Table of contents

- [Why this project exists](#why-this-project-exists)
- [Capabilities](#capabilities)
- [Architecture](#architecture)
- [Build](#build)
- [Quick start](#quick-start)
- [Case deck format](#case-deck-format)
- [Interfaces: CLI, Python, GUI](#interfaces-cli-python-gui)
- [Testing and engineering discipline](#testing-and-engineering-discipline)
- [Performance ledger](#performance-ledger)
- [Verification status](#verification-status)
- [Known gaps](#known-gaps)
- [Repository layout](#repository-layout)
- [Contributing](#contributing)
- [Documentation map](#documentation-map)
- [Disclaimer, license, citation](#disclaimer-license-citation)

---

## Why this project exists

Multiphase-flow capability is mostly locked inside closed commercial suites, and the open
alternatives are either 1D-only, 3D-only, or a framework you have to turn into a product
yourself. ChuanFlow takes the opposite bet:

1. **One solver family, four scopes.** A gathering network, a wellbore transient, a 3D
   separator and a hybrid 1D/3D model are the same executable family reading the same
   declarative case deck — no format juggling between products.
2. **One source of truth for fluid physics.** Flashes, EOS routes and correlations live in
   `src/pvt`; the 1D, 3D and coupling paths consume them instead of re-implementing them.
3. **Verifiable increments, not feature counts.** Every capability ships behind an opt-in
   key, keeps the default output byte-identical, and lands with a checker that **re-derives**
   the physics rather than diffing last month's numbers.
4. **Refuse loudly.** Outside its validated domain (bad Reynolds range, unsupported phase
   count, non-conforming interface, missing closure) the kernel aborts with a named reason
   instead of returning a plausible wrong number. Refusal paths are tested assertions.

---

## Capabilities

### 1D steady-state network

Network-level pressure–temperature solution of wells, flowlines, risers and surface
facilities, with nodal analysis.

- **Hydraulics** — Churchill friction (smooth/rough) with 24 published holdup-law families
  selectable per pipe (`beggsBrill`, `hagedornBrown`, `dunsRos`, `orkiszewski`, `gray`,
  `ansari`, `mukherjeeBrill`, `lockhartMartinelli`, `taitelDukler`, `govierAziz`, `eaton`,
  `petalasAziz`, `holappa`, `singh`, `noSlip`, `olgasSteady`, `tuffpSteady`, …), plus an
  **orthogonal flow-pattern map axis** (7 maps) and a manual `flowPattern` lock.
- **Geometry** — round pipe, concentric and **eccentric** annulus, rectangular duct, inclined
  multi-segment profiles, survey-based well trajectories (`survey{ md; inclination; }`).
- **Rheology** — Metzner–Reed generalised Newtonian, power-law, Bingham and Herschel–Bulkley
  with exact Buckingham / profile-integrated laminar solutions, turbulent re-pricing
  (Wilson–Thomas), yield-locus static latch, gel strength and sub-yield creep.
- **Equipment** — centrifugal / ESP / multiphase pump curves (speed, stages, viscosity and
  density corrections), progressive-cavity pumps, compressors, turbines, coolers/heaters, JT
  valves, chokes (**Perkins** and **Sachdeva** with real phase splits), gas-lift valves
  (bellows force balance + isentropic nozzle, MAP tables, physical valve dynamics), jet pumps,
  plunger gas lift, rod pumps with downhole dynamometer cards, separators / vessels / demisters,
  downhole safety valves, subsurface relief.
- **Nodal analysis** — IPR (linear / Vogel / Jones / Fetkovich / composite) × VLP over steady or
  transient tubing, degassing and natural-flow solvers, kick / lost-circulation well-control
  states, gas-lift operating maps and lift allocation, choke-plate and FGR optimisation.
- **Network tools** — ring/rake topology analysis with Kirchhoff identities, transient material
  balance and line-pack ledgers, network reconciliation, decline analysis and production
  forecasting with economics, design optimisation and automatic history matching using analytic
  adjoint gradients.
- **Flow assurance (steady)** — wax / asphaltenes / scale / sand profiles, pigging reports,
  erosion and hydrate risk lines, leak inventory and tracers.

### 1D transient flow assurance

Distributed two-fluid dynamics for start-up, shut-in and slugging studies.

- **Models** — drift-flux and two-fluid closures, optional **independent water momentum**
  (`waterPhase{}`, three-phase six-equation route), transient black-oil and multi-component
  compositional flash paths with pressure↔temperature two-way coupling, log-density
  (Compressible-OLGA-like) transients, nonlinear pressure-wave and acoustic modes with
  distributed momentum / acoustic feedback.
- **Slugging** — mechanistic transfer velocity with stratification and plug migration,
  terrain-driven slug initiation / release (`terrain{}`), hydrodynamic slug trackers, slug
  **catcher sizing**, riser and topside routing.
- **Deposition** — hydrate kinetics with optional **blockage feedback** on hydraulics
  (`blockage{}`), wax that travels with the liquid and reduces the effective diameter
  (`d_eff = D√(1−w)`), asphaltene onset, CaCO₃ scale, API RP 14E erosion, solids transport,
  pig tracking that does not write back into the holdup field.
- **Operations** — relief / vent / fill / displacement schedules, pump trip with motor inertia,
  station dynamics, loop and multi-branch networks with per-edge implicit treatment, a
  controller family (pipe-controller kinds `pid · esd · psv · cascade · selector · scaler ·
  switch · algebraic`, with inhibitor dosing, VSD pump frequency, deadband / rate-limit
  semantics and the OLGA-style `MODE / SETPOINT / SATURATED / RATELIMITED / ACTIVATED` output
  surface), leak detection and location, shut-in / slush / condensate-film states,
  **shut-in → restart** cycles.
- **Pipe valves on the two-fluid row (§5.736)** — a concentrated form loss
  `K(t)·ρ·|q|q/(2A²)` riding the same mixture momentum row the serial and the branch-network
  Newton solve, priced by the shared schedule evaluators (`valveClose/valveOpen` ramps, the
  multi-segment `valveSchedule` event table, `shutIn/startup` aliases byte-identical to the
  raw keys, `valveJournal` phase events + per-frame `valveOut kv/valvdp`); rate-boundaries,
  sealed lines and the six-equation route refuse a valve loudly. The laminar anchor replays
  every frame in closed form (`verify.twoFluidValve`, 35 checks).
- **Two-phase physics on the distributed loop (§5.737)** — the `loopDyn` general-loop
  distributed transient (one fully-implicit Newton over per-face flows, cell pressures and
  node pressures) now carries a declarative two-phase mixture opt-in:
  `loopDyn{ twoFluid{ rhoL; rhoG; muL; muG; alpha0; } }` with node `alpha` / pipe `alpha0`
  holdup keys (∈ [0, 1], default inherit). The Newton rows are untouched; every face prices
  the linear mixture `rho_m/mu_m` frozen at its upwind cell's committed holdup (operator
  splitting), and after each hydraulic commit the per-cell holdups march by an implicit
  upwind transport on the newly committed face flows (boundary influx takes the node's
  declared alpha). Two-fluid cases print a per-frame 17-digit `loopAlpha` row; single-phase
  cases are byte-for-byte. The checker replays the whole march independently in closed form
  (laminar series recursion + upwind shift, single pipe and a fixed-pressure split series;
  `verify.transientLoopTwoPhase`, 28 checks).
- **Risk readouts** — per-frame `riskReport{}`: erosion velocity ratio, hydrate sub-cooling
  grading, CO₂/H₂S acidity grading — strictly read-only, never mutates the solution.

### 3D multiphase CFD

Unstructured polyhedral finite-volume core in C++20 with no runtime dependencies by default.

- **Discretisation** — `fvMatrix` with Gauss-linear / least-squares gradients and limiters,
  convection `upwind | linear | central` in `fvm::div` plus the limited TVD family;
  `QUICK / NVD(SMART) / WENO` exist as deferred-correction paths wired in the
  reconstruction / compressible apps (not in the default `fvm::div` whitelist);
  transient `Euler | backward | BDF2` (opt-in unified Crank–Nicolson theta split
  via `schemes { ddt CrankNicolson; cnTheta; }` in `fvm::ddtScheme` /
  `fvMatrix::beginCnSplit`, shared by turbulence transport, VOF algebraic alpha,
  cavitation alpha, Euler–Euler alpha/turbulence transport and SIMPLE transient
  momentum `simple { dt; }`; the energy equation has its own CN theta split via
  `energy { cnTheta; }`, and PISO momentum keeps its independent `piso { cnTheta; }`;
  VOF geometric PLIC rejects CN with `cnTheta < 1`; `ddtExceptions` accepts
  `CrankNicolson`), dual-time (RBNS) implicit Euler, residual / linear-solver /
  CFL / ddt diagnostics, error-based local refinement sensors (phase fraction, vorticity,
  tracer, shear stress, residual).
- **Phase-thermal two-temperature inside the six-row coupled block (§5.734)** —
  `thermal { phaseThermal {...} }` combined with `sixEquation { implicitPV true; fullyCoupled true; }`
  widens the block Newton to six unknowns `[uG, uL, alpha, gasMass, Tl, Tg]` (the W=5 path is
  byte-identical): R4/R5 phase-energy rows with own capacities, holdup-weighted wall conductances
  `a·kw / (1−a)·kw`, implicit interphase exchange and receive-capacity phase-enthalpy advection
  (no latent source — the wall phase change rides the holdup/gas-mass rows through the frozen
  linearisation `gam = g0 + g1·alpha` priced at the step-start cell EOS pressures), the pressure
  law rides the capacity-weighted mixture temperature with split `dpdTl/dpdTg` columns, and
  `formation {}` combines on both the block and split paths with an exactly closing ledger
  (`intake = storage + far + latent`, `qWall = −intake`). Loud refusals for composition /
  blackOil / massTransfer / hydrate / wax / freezeout / momentum / volumeSource on the block arm.
  `verify.twoFluidPhaseCoupled` (64 checks) replays the Tm identity, `qpc = L·gam·A`, the frozen
  gam, the exact one-step mass-row map, the full LF holdup conservation, per-step phase-energy
  residuals and the formation ledger from the printed cells alone.
- **AMG setup reuse with a tolerance (§5.738)** — `simple { linearSolver amg; amgReuseTol <tol>; }` /
  `piso` same key keeps one aggregation hierarchy across pressure solves whose sparse pattern is
  bit-identical and whose numeric drift stays within `tol` (relative inf-norm), re-deriving smoothing
  diagonals, Galerkin values and the coarsest factor from the current matrix via `refreshValues`
  (never a stale operator); the ledger line `amg: refreshes N tol T setupWall S solveWall C cgSolves K`
  appears only when `tol` is declared, and the default 0 keeps the §5.418 bit-exact reuse
  byte-for-byte. Merged from the parked `wip-amg` branch with the `csrDiagSlot`/`csrFold` fast
  primitives folded into the shared `AmgKernel.h` (scatter accumulation order identical to a fresh
  Galerkin build).
- **Industrial-scale multiphysics registered case (§5.750)** — `tests/cases/industrialMultiphysicsDuct/case.dict`
  runs a 1,000,000-cell (200×100×50) heated duct for 2 PISO steps coupling k-epsilon RANS,
  buoyant thermal energy and wall heat flux. `verify.industrialMultiphysics` (52 checks) re-derives
  k0/eps0, wall-law y+, heat-patch conservation, energy balance and buoyancy asymmetry from stdout;
  measured timings and field anchors are logged in `tests/benchmarks/industrialMultiphysics.tsv`.
- **B-rep STEP assembly placement (§5.749)** — `chflow-3d-brep-import` now resolves the AP214/AP210
  product-structure chain `NEXT_ASSEMBLY_USAGE_OCCURRENCE` → `PRODUCT_DEFINITION_SHAPE` →
  `SHAPE_DEFINITION_REPRESENTATION` → `ADVANCED_BREP_SHAPE_REPRESENTATION`, with
  `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` / `ITEM_DEFINED_TRANSFORMATION` carrying the
  parent/child `AXIS2_PLACEMENT_3D` frames. Per-solid rigid placements (including nested
  subassemblies) compose along the hierarchy and apply to `CARTESIAN_POINT`/`DIRECTION`; files
  without a NAUO stay bit-exact. Additive line `brepImport: assembly placedSolids N`
  (`verify.brepImport`, 350 checks: three shared-topology box instances and a two-level nested
  assembly matching an independent Python mirror and `stl-repair` watertightness, 10 new rejections).
- **B-rep trimmed B-spline surface patches (§5.748)** — `chflow-3d-brep-import` now reads
  bound-carrying B-spline / rational B-spline faces via `SURFACE_CURVE` + `PCURVE` parameter
  loops: axis-aligned rectangular outer bounds with optional inner rectangular holes aligned to
  the surface knot breaks, sharing global adaptive subdivisions so stitched patch seams weld.
  Additive line `brepImport: spline trimmedFaces N` alongside `splineSurfaces N`
  (`verify.brepImport`, 328 checks: a 2x2 patch decomposition and a holed patch plus four
  hole-filling patches, both matching the independent Python mirror and `stl-repair`
  watertightness, 9 new rejections).
- **B-rep pole-closed B-spline / NURBS surfaces (§5.747)** — `chflow-3d-brep-import` now reads
  bound-free B-spline and rational B-spline surfaces that are periodic in u and clamped at both
  ends of v with coincident pole control columns (sphere/ellipsoid/dome topology). The same
  tensor-product de Boor evaluation and 5-point flatness adaptive grid are used, emitting one
  triangle per pole cell and two per interior cell, with the 16384-point cap and additive line
  `brepImport: spline splineSurfaces N` (`verify.brepImport`, 303 checks: an exact rational unit
  sphere and a non-rational pole-closed surface against an independent Python mirror including
  tolerance-welded point counts plus `stl-repair` watertightness, 8 new rejections).
- **B-rep revolved B-spline / NURBS generators (§5.746)** — `chflow-3d-brep-import` now accepts a
  `SURFACE_OF_REVOLUTION` whose `swept_curve` is a non-rational `B_SPLINE_CURVE_WITH_KNOTS` or a
  rational `RATIONAL_B_SPLINE_CURVE` complex entity lying in an axial half-plane. The meridian must
  be radially positive and monotone along the axis, bounded by two full coaxial `CIRCLE` edges at its
  endpoints and two seam B-spline copies matching its sampled stations; the meridian radius may not
  exceed the endpoint circle radii. Reuses the additive lines `brepImport: swept ... revolvedFaces N`
  and `brepImport: spline splineEdges N` (`verify.brepImport`, 279 checks: quadratic and weighted
  rational meridians against an independent Python mirror plus `stl-repair` watertightness, 5 new
  rejections for off-plane, axis collapse, radius bulge, non-monotone axial coordinate and seam drift).
- **B-rep rational (NURBS) surfaces (§5.745)** — `chflow-3d-brep-import` now reads the STEP complex
  entity instance `( BOUNDED_SURFACE() B_SPLINE_SURFACE(...) B_SPLINE_SURFACE_WITH_KNOTS(...)
  GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((...))) REPRESENTATION_ITEM('')
  SURFACE() )` for bound-free closed rational tensor-product surfaces and evaluates them by
  homogeneous de Boor (weight grid must match the control net, finite and positive; seam control
  rows/columns and weights must coincide). Same additive line `brepImport: spline splineSurfaces N`
  and 16384-point cap as §5.744; bounded/trimmed panels and pole closures stay refused
  (`verify.brepImport`, 258 checks: an exact rational torus and a non-square 7x9 weighted net
  against an independent Python mirror plus `stl-repair` watertightness, 4 new rejections).
- **B-rep closed B-spline surfaces (§5.744)** — `chflow-3d-brep-import` now reads the simple entity
  `B_SPLINE_SURFACE_WITH_KNOTS` on a bound-free `ADVANCED_FACE` that is closed in both parameter
  directions with coincident seam control rows/columns (torus topology). Tensor-product de Boor
  evaluation on a uniform per-knot-span grid doubled until a 5-point cell flatness test passes
  `tol/2` (loud 16384-point cap), wrapped in both directions and oriented by positive signed
  volume. Additive line `brepImport: spline splineSurfaces N`; bounded/trimmed patches, pole
  closures and rational surfaces stay refused loudly (`verify.brepImport`, 238 checks: a 9x9
  quadratic tube and a 7x9 non-square net matched against an independent Python mirror plus
  `stl-repair` watertightness, 8 new rejections).
- **B-rep rational B-spline (NURBS) curves (§5.743)** — `chflow-3d-brep-import` now reads the STEP
  complex entity instance `( BOUNDED_CURVE() B_SPLINE_CURVE(...) B_SPLINE_CURVE_WITH_KNOTS(...)
  CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((w...)) REPRESENTATION_ITEM('') )`
  and synthesises a weighted `RATIONAL_B_SPLINE_CURVE` evaluated by homogeneous de Boor (weights
  must be finite and positive, count equal to the control points). Rational curves share both the
  `PLANE` loop-edge path and the `SURFACE_OF_LINEAR_EXTRUSION` profile path (translated boundary
  weights must match the swept profile within 1e-12 relative); any other complex entity instance
  stays refused loudly. `verify.brepImport`, 214 checks: exact unit-circle NURBS and a rational
  quadratic arch against an independent Python homogeneous sampler plus `stl-repair`
  watertightness, 4 new rejections (weight count, zero weight, boundary weight mismatch, partial
  complex instance).
- **B-rep non-rational B-spline edges and profiles (§5.742)** — `chflow-3d-brep-import` now reads
  the simple entity `B_SPLINE_CURVE_WITH_KNOTS` (optional leading name, degree, control points,
  knot multiplicities, knots, knot spec; de Boor evaluation with adaptive chord-height sampling
  `<= tol/2`, depth cap 24 and a loud 4096-point cap) both as a general curve edge on `PLANE`
  loops and as a `SURFACE_OF_LINEAR_EXTRUSION` profile (the profile must lie in a plane
  perpendicular to the extrusion vector; its two translated B-spline bounds must agree in degree,
  knots and control-point translation; seam LINEs must land on the profile endpoints). The
  additive line `brepImport: spline splineEdges N` appears only when a B-spline edge is read;
  rational B-splines, `B_SPLINE_CURVE` and B-spline surfaces stay refused loudly
  (`verify.brepImport`, 194 checks: quadratic arch, cubic with an interior knot and a closed
  quadratic lens profile matched against an independent Python sampler plus `stl-repair`
  watertightness, 5 new rejections).
- **B-rep offset surfaces at import (§5.741)** — `chflow-3d-brep-import` now resolves
  `OFFSET_SURFACE` over the five analytic bases into the equivalent analytic surface (PLANE
  shifted along its normal by `d`, CYLINDRICAL/SPHERICAL radius `+ d`, CONICAL base radius
  `+ d/cos(semi-angle)`, TOROIDAL minor radius `+ d`) and tessellates it with the existing
  branch checks (circular bounds on the surface, shared angular interval, coaxiality). A
  non-analytic basis (swept/B-spline), a nested offset, a non-numeric/non-finite distance or an
  offset collapsing a basis radius to `<= 0` is refused loudly. The additive line
  `brepImport: offset offsetFaces N` appears only when an offset face is present
  (`verify.brepImport`, 165 checks: offset cylinder/cone/plane/sphere/torus match their plain
  twins and `stl-repair` watertightness, 4 new rejections).
- **B-rep swept surfaces at import (§5.740)** — `chflow-3d-brep-import` now accepts two swept
  analytic surfaces that used to be refused outright: `SURFACE_OF_LINEAR_EXTRUSION` (a `CIRCLE`
  profile swept along its own axis) and `SURFACE_OF_REVOLUTION` (a `LINE` generator in an axial
  half-plane revolved about an `AXIS1_PLACEMENT` axis; the radius is interpolated linearly along the
  generator so cone frusta work). Both check the profile/generator type, circle centres and radii on
  the surface, coaxial circular bounds sharing one angular interval, seam lines parallel to the
  sweep/generator (and seam midpoints on revolved faces), a non-degenerate axial extent and a
  non-collapsing radius; malformed geometry is refused loudly. The additive line
  `brepImport: swept extrudedFaces N revolvedFaces M` is printed only when a swept face is present
  (`verify.brepImport`, 126 checks, including an extruded cylinder and a revolved frustum matched
  against closed-form volumes/areas and `stl-repair` watertightness).
- **Fluent `.cas` → polyMesh build (§5.739)** — `chflow-3d-fluent-cas` now constructs a solver-grade
  `polyMesh` from the retained connectivity (`FluentCasMesh::toPolyMesh`): internal faces first in
  file order, boundary faces grouped per zone; interior faces written with `c0 > c1` are swapped with
  their vertex ring reversed (the owner→neighbour normal stays with the ring); patches come from the
  boundary zones (name from `(45)` or `zone_<id>`, type from a `patches{}` override else the bc map
  4/10/20/9→inlet, 5/36→outlet, 7→symmetry, else wall) and cell zones become cell regions.
  `mesh { format fluent-cas; }` joins gmsh as a solver-side mesh format. Periodic-shadow pairs and
  interface/porous-jump/parent bc types are refused loudly (AMI semantics and periodic translation
  vectors are not priced), as are faces without the owner/neighbour contract. The 5.735 report lines
  are unchanged — the polyMesh block is additive (`verify.fluentCasMesh`, 18 checks).
- **Fluent legacy ASCII `.cas` grid reader skeleton (§5.735)** — `chflow-3d-fluent-cas` parses
  Fluent legacy ASCII case files (format audited against three sources: ANSYS Appendix B legacy
  formats, TGrid Appendix B, STAR-CCM+ importer): a quote-aware bracket-tree scanner, hexadecimal
  section indices (only the `ND` dimension is decimal), the three count declarations, per-zone
  seamless interval coverage, face-body widths (tri/quad/mixed per-face prefixes), the bc-type
  whitelist, and `(45)` zone names backfilled on the separate cell/face zone-id namespaces;
  binary sections, 2D grids, out-of-range connectivity and top-level garbage are refused loudly,
  while unknown sections skip+record (forward compatibility). The report carries nodes/cells/faces,
  bbox, per-zone first/last/bc/face-type/name and periodic pairs. Boundary: connectivity is
  validated then discarded — no polyMesh construction or solver-side mesh conversion yet.
- **Two-fluid structured result document (§5.733)** — `output { json <path>; }` in
  `chflow-1d-twofluid` writes one JSON document (`kind: chuanflow-twofluid-result`, version 1)
  recorded from the same readout accessors the per-frame lines print from: `meta` (kernel, SI,
  mode network|serial, pipes, sections, junctions, dt, endTime, reportEvery, adaptive), `status`
  (frames, steps, finalTime, completed) and long-format `series` tables (first column `t`, the
  frame clock; the 5.730 `chuanflow-results-table` envelope). Always present: `frames` and the
  network core `junction` / `pipe` / `pnode` / `pcell`, or the serial core `node` / 69-column
  `cell` (67 gated columns: slip, zone, pA/pT/rhoA/aA, hydrate/wax/freezeout/blockage/plug,
  asphaltene/scale, entrainment/inhibitor/equilibrium, emulsion rheology, sand/bed, wallT,
  six-equation velocities, deposition layers, water-phase/momentum/three-phase holdups and
  phase-thermal columns; a gated column the line did not print is null). Cell companions
  `cellComposition` / `pcellComposition` (comp, three-phase bO..bcl, z*, eos rG/rL/y*,
  gasComposition gY*), `cellBlackOil` / `pcellBlackOil`, `cellTabPvt`; optional flow-assurance
  families (`staticHold`, `waterMom`, `gasLift`, `plug`, `zoneTracking`, `zoneTrackingZone`,
  `threePhase`, `plugTravel`, `plugLump`, `stratified`, `htcMap`, `satFlash`, `fcp`, `aunode`,
  `face`, `fcpface`, `face3`, `sandclamp`, `titration`, `slugstat`, `sandprod`, `sandprodP`,
  `riskErosion`, `riskHydrate`, `riskCorrosion`, `slugCount`, `slugbody`, `slugtrackCount`,
  `slugtrack`, `slugStats`, `slugcap`, `slugcapStats`, `purge`, `pig`, `terrainCount`,
  `terrainDip`, `terrainDeposits`, `terrainSlug`, `thermal`, `phaseThermal`, `formation`,
  `formationE1`, `form`); event journals (`slugtrackEvent`, `slugcapEvent`, `purgeEvent`,
  `pigArrivals`) in an `events` object only when a journal printed. File-only: stdout stays
  byte-identical to a run without the block; unknown keys and an unopenable path are refused
  loud. `verify.twoFluidResultJson` (1664 criteria) holds every table row against the printed
  lines on 47 arms (network + serial cores, composition / black-oil / real-EOS / gas-composition,
  three-phase, fully-coupled, acoustics, risk, zone PVT, water momentum, adaptive, plugs, slug
  tracking/capture, purge, pigging, terrain, formation and the deposition / rheology / sand
  families) plus the gating / determinism contract.
- **Transient structured result document (§5.732)** — `output { json <path>; }` in
  `chflow-1d-transient` writes one JSON document (`kind: chuanflow-transient-result`, version 1)
  recorded from the same readout structs the per-frame lines print from: `meta` (kernel, SI, node/pipe
  counts, dt, endTime, startTime, reportEvery, adaptive, energy), `status` (frames, steps,
  finalTime, completed) and long-format `series` tables (first column `t`, the frame clock, then one
  row per entity; the 5.730 `chuanflow-results-table` envelope): always-present `nodes` (p, alpha,
  hydrate, T — null without `energy{}`), `pipes` (q plus optional dpConv / staticHold / sssvK /
  sssvSealed / chokeK / espSpeed / espHead, null when the pipe carries none), `volumes`,
  `branches`, `global`; optional families only when the case declares them: `reservoir`,
  `reservoirDep`, `station`, `stationMach`, `annulus`, `bop`, `pig`, `pigOut`, `tracerAge`,
  `tracerOut`, `ctrl`, `ctrlOut`, `valveOut`, `leakOut`, `pumpOut`, `wellOut`, `nodeOut`,
  `sourceOut`, `netControl`; and an `events` object (`pigArrivals`, `shutIn`) only when a journal
  recorded something. File-only: stdout stays byte-identical to a run without the block; unknown
  keys, an unopenable path and a `loopDyn{}` case declaring json are refused loud.
  `verify.transientResultJson` (534 criteria) holds every table row against the printed lines on 13
  arms (core, adaptive, energy/tracers/leak and ten device families) plus the gating / determinism
  contract.
- **Coupled multi-physics checkpoint (§5.731)** — the 1D↔3D transient coupled block checkpoint no
  longer refuses turbulence / energy / phases / compressible blocks: `DetailBlock::saveState` writes
  the physics declaration meta (`Turbulence`, `Energy`, `Phases`, `Compressible`), the turbulence
  fields `k` / `diss` / `nut` plus the two inlet Dirichlet values the model was seeded with, the
  energy temperature `T` and the transported liquid fraction `alpha`; `restoreState` checks the meta
  exactly first, then restores the fields (turbulence waits for the lazily created `RansModel` and is
  installed through `restoreTransportedFields` + `restoreInletValues`; energy calls
  `refreshAfterRestore()` to rebuild buoyancy/liquid fraction; phases go through
  `PhaseField::restoreAlpha`). Only turbulence models with auxiliary transported/stress fields
  (transition, RSM, DES/IDDES, SAS, v2f, dynamic Smagorinsky/WMLES) stay refused loud; the
  compressible duct is a stateless algebraic march guarded by meta only. `verify.coupledCheckpointPhysics`
  (88 criteria) holds whole / save / restart runs to byte-identical VTU fields and step logs on four
  arms (k-Omega SST, steady thermal, transported alpha, compressible), shows perturbed `k` / `alpha`
  move the restarted trajectory, and asserts loud refusal for truncated `T`, meta mismatches and a
  `v2f` checkpoint.
- **Unified structured result document (§5.730)** — `output { json <path>; }` in
  `chflow-1d-steady` writes one JSON document (`kind: chuanflow-steady-result`, version 1) built
  from the same in-memory result structs the stdout lines print from: `meta` (kernel, SI,
  5.729 mode and fluid class, counts), `status` (converged, iterations, residual,
  relativeResidual, newtonSolver, jacobianNnz), `tables.nodes` / `tables.pipes` in one table
  envelope (`kind: chuanflow-results-table`, columns with key/label/SI unit, rows) and optional
  sections only when that result exists: `thermal` (5.400), `tracers` (5.424, boundary nodes
  null), `composition` (5.507, one `mole:<component>` column per component), `conservation`
  (5.728 report) and `compatibility` (5.729 report). Non-finite numbers become JSON null;
  numbers carry 17 significant digits; no timestamp, so two runs write byte-identical files.
  File-only: stdout stays byte-identical to a run without the block; an unopenable path is
  refused loud. `verify.steadyResultJson` (84 criteria) parses strictly (no NaN tokens) and
  holds envelope, tables and every optional section against the printed text lines, plus the
  gating / determinism contract.
- **Model compatibility matrix (§5.729)** — the steady network's `mode x model-feature` verdicts are
  one data table in `cf/1d/ModelCompatibility.h`: 4 solver modes (`steady`, `thermal-picard`,
  `thermal-implicit`, `thermal-monolithic`) x 10 features (`constant-fluid`, `pvt-table`,
  `live-flash`, `black-oil`, `tracer`, `stream-tracking`, `composition-tracking`,
  `separator-row`, `leak-orifice`, `flow-assurance`), each cell Supported or Refused with the
  canonical refusal substring. Query it without a case via `chflow-1d-steady --compat-matrix`
  (`compat matrix modes 4 features 10 cells 40` + `compat cell <mode> <feature> supported|refused
  "<reason>"`); or opt in per case with `compatibilityReport { enable true; }`, which prints
  `compatibility matrix mode <mode> features 10` and one `compatibility feature <name> declared
  yes|no cell supported|refused "<reason>"` row before the solve (absent / `enable false`: no
  output, every other byte unchanged; unknown keys and non-boolean `enable` are refused loud).
  `steady` supports all ten; the three thermal modes agree on these ten (constant-fluid,
  stream-tracking, composition-tracking, leak-orifice and flow-assurance refused, the rest
  supported).   A `leak{}` block on a black-oil/PVT network is now refused loud instead of being
  silently ignored. `verify.modelCompatibility` (133 criteria): matrix data self-check, one
  canonical probe deck per cell (Supported solves / Refused fails with its own reason), per-probe
  `compatibilityReport` declared-set and cell agreement, byte-identical gating.
- **Unified steady conservation report (§5.728)** — opt-in `conservationReport { enable true; }`
  prints one ledger for the converged steady network: a header line (`nodes / pipes /
  boundaryNodes / species / energy`) followed by like-shaped rows `inflow / source / outflow /
  residual / relative` with `residual = inflow + source - outflow` and `relative = |residual| /
  max(inflow + outflow + |source|, tiny)`. Control volume: fixed-pressure nodes are the boundary;
  free nodes plus declared injections (`nodeExternalRate`, `pressureSources`, `sources{}`) are the
  interior. Mass takes each pipe's own law flux (black-oil `fr.massRate`, PVT inlet density times
  `|q|`, single-phase `rho*q`); species are one row per tracer (`tracer:<name>`) and per component
  (`component:<name>`, molar rate times mole fraction, node injection/withdrawal priced through
  `buildCompositionZoneFluid`); energy is printed only with thermal coupling on and is re-derived
  from the coupling report's `pipeMassRate / pipeHeatCapacity / pipeInlet / pipeOutlet`. Absent or
  `enable false` prints nothing and moves no other byte. Loud refusals: fixed-pressure node with an
  external rate or PGL source, separator rows, leak orifices, non-boolean `enable`, unknown keys.
  `verify.steadyConservationReport` (98 criteria + 5 refusals): mass and tracer rows re-derived
  from printed pipe rates, byte-identical gating, boundary-supply twin, black-oil thermal coupling
  (mass 2.08e-16; mixed-cp energy residual −9796.9887 W, relative 0.0051286910454173395, exactly
  `T_MIX*(W_in−W_out)`, uniform-cp twin closes to 1.82e-16), component rows sharing one relative gap
  0.0050640265.
- **Black-oil / live-flash / separator thermal-hydraulic coupling (§5.727)** — the monolithic
  steady (p, T) Newton keeps its certified analytic domain bit for bit (single-phase table, no
  live flash / separator / EOS-JT; same 15 evaluations and (p+T)^2 audit, no new ledger line) and
  now accepts the rest of the domain (black-oil networks, live-flash fluids, separator rows,
  EOS-derived Joule-Thomson rows) on a measured cross-block path: `J_pp` stays the shared
  single-pass law verbatim, while `J_pt` / `J_tp` / `J_tt` are central differences of the same
  combined `eval(p,T)` residual, column by column, reported as `monolithicJacobian measured`
  (`measuredColumns = p+T`, `ppSelfDiff`). A nonzero `J_pt` (black-oil `temperatureFeedback`,
  live flash) is priced into the matrix instead of refusing. All three coupling modes share
  `separatorEnthalpySplit`: a separator row splits the feed enthalpy between its liquid (`to`) and
  gas (`sepGasNode`) derived outlets at the stage temperature (declared `separator.temperature`,
  otherwise the arriving feed node's temperature), with the flash's own liquid/gas mass split;
  the stage flash temperature reads the coupled feed temperature too, closing the node T → flash →
  split → outlet mix → node T loop. `verify.thermalCoupledDomain` (32 criteria + 3 refusals) pins
  the untouched analytic ledger, cross-mode fixed-point agreement (ΔT ≤ 1.2e-7 K on every new
  class), dpMoved/`ptProbe` on the coupled classes and re-derives the mixed outlet temperature
  from the reported split masses; `verify.thermalMonolithic` and `verify.steadyThermalCoupled`
  updated accordingly.
- **Unified GUI/kernel model schema (§5.726)** — `gui/frontend/dist/modelSchema.js` is the single
  table mapping every editor-model field to its kernel dictionary destination (flat pipe key,
  nested block + key, or name-valued `tracerInjection`), and `verify.guiModelSchema` checks every
  destination against `network.cpp` / `transient.cpp` / `pointElementsApp.cpp` plus the real
  serializer output (point-element fields no longer leak into `pipes{}` as unknown flat keys;
  extraction backfills the point-element blocks from the same schema).
- **External validation database & GUI robustness (§5.722–§5.725)** — `tests/external/manifest.tsv`
  registers each public experimental / field truth dataset in 10 tab columns (id, kind, path, rows,
  columns, delim, checker, sha256, source, license); `verify.externalDatabase` guards manifest syntax,
  dataset sha256 / row / column integrity, a provenance comment block with an access route
  (URL/DOI/hdl/CORE/SOAR), ctest registration and refuses 11 mutated manifests (unknown kind,
  duplicate id, missing file, sha256 tamper, row/column mismatch, unregistered checker, empty
  source, field count, missing provenance, placeholder word). GUI slice contours stop at the blank
  domain (coverage gate in `rasterizeSliceField`, §5.724) and parameter sweeps reject empty tokens,
  non-numeric tokens and out-of-domain values before any engine process is launched (§5.725).
- **Frozen-flow adjoint & UQ (§5.720)** — `chflow-simple-foam` opt-in `objective { cells; component; }`
  + `adjoint { }` transposes the CONVERGED SIMPLE momentum row (`div(phi,U) − lap(ν,U) = −V grad(p)`,
  exact at the fixed point; solveUError ledger 1.2e-5) for `dJ/dν = λᵀ(b_lap − A_lap·U)`, anchored
  against the frozen system's own central difference to 8.3e-7 relative; `uq { samples;
  relativeStddev | stddev; seed; reportSamples; }` Monte-Carlo re-solves the frozen system per
  viscosity sample (deterministic per seed, type-7 percentiles, stddev matches |dJ/dν|·σ_ν inside
  the MC band). Turbulence / energy / properties / porous / rotating-frame / body-force /
  transient-dt arms refuse loudly; the full-SIMPLE re-converged derivative collapses (fixed-flux
  channel) and is reported as a distinct quantity, never claimed equal.
- **Pressure–velocity** — pressure-based **SIMPLE**, transient **PISO** (geometric conservation
  law on moving meshes), density-based explicit compressible route with **HLLC**, low-Mach
  variable-density PISO (still a kinematic projection, not a low-Mach compressible
  pressure equation), geometric multigrid, Krylov / Eigen / PETSc linear backends,
  checkpoint / restart (1D transient, 3D Euler–Euler, PISO, the VOF surface-tension momentum branch, the compressible march (§5.717, split restart bit-identical), and the 1D<->3D transient coupling interface (§5.717, carrying the interface resistance history and the 3D block warm-start fields; turbulence/energy/phase/compressible blocks and the accelerate secant history refuse loudly).
  SIMPLE (one-step transient arm only), combustion, CHT, DPM and radiation are steady converged answers with no trajectory, so checkpointing does not apply).
- **Turbulence (full family)** — laminar; k-ε standard / realizable / RNG; k-ω SST / BSL;
  Spalart–Allmaras; γ–Reθ transition; **DES / DDES / IDDES**; **LES** (Smagorinsky, WALE,
  dynamic, wall-modelled LES); full second-moment closure (**LRR-IP, SSG**), SAS and v²-f;
  y⁺/y* reporting with standard / enhanced / scalable wall functions.
- **Multiphase** — **VOF with PLIC** reconstruction, interface sharpening, contact angle,
  thin liquid films and droplet impingement; phase change (evaporation / condensation, melting,
  Marangoni); **Euler–Euler** two-fluid with bimodal size groups, drag / lift / virtual-mass /
  history closures, turbulent dispersion, interface compression; **DPM** one-way and momentum
  two-way with TAB breakup, coalescence and soft-sphere DEM; QMOM / PBM population balances;
  compressible-VOF speed-of-sound closure; Zwart–Gerber–Bernard transport cavitation; the VOF
  surface-tension momentum branch carries the full `makeTurbulence` RANS family through the same
  PisoSolver as pisoFoam (§5.721, byte-level twin on a uniform-alpha deck).
- **Heat, combustion, radiation** — conjugate heat transfer, shell conduction, species /
  enthalpy transport, single-step, detailed-chemistry, **EDC** and **flamelet** combustion with
  ignition/extinction limits and pollutants as post-processing point models, P1 / discrete
  ordinates / surface-to-surface (SEPGRADE) radiation, porous media (Darcy–Forchheimer),
  natural-convection and Boussinesq buoyancy.
- **Moving and deforming domains** — ALE with GCL, **sliding mesh**, **overset/chimera**,
  6-DOF rigid body with hydrostatic restoring, small-deformation **FSI** with a structural
  dynamics solver, mesh-motion + VOF, conformal polyhedral AMR with load redistribution,
  rotating machinery and MRF.
- **Acoustics** — probe / observer time sampling inside PISO, FWH surfaces, compact quadrupole,
  broadband spectra.
- **Parallel** — in-house recursive-coordinate-bisection decomposition plus explicit
  per-domain counts, distributed linear solvers and reductions, MPI halo transport for
  α / T / k / ε, MPI sliding mesh, MPI non-conforming interface (2 ranks), MPI single-phase
  SIMPLE / PISO, distributed AMR marking with work-weighted load migration and partitioned
  refinement aggregation (`chflow-3d-mpi-amr`; the refine kernel itself runs on rank 0).
  No third-party graph partitioner (scotch / metis) is used.
- **I/O** — VTU / VTK (ascii / binary, PVD series), EnSight, CGNS, Plot3D, Gmsh `.msh` (ASCII)
  and OpenFOAM ASCII `polyMesh` **import**, Fluent legacy ASCII mesh export, CSV / JSON /
  MessagePack / optional HDF5.

### 1D ↔ 3D co-simulation

A distinguishing feature: one or several edges of a 1D network can be *replaced* by a 3D
detailed region, and the interface negotiates `pressure drop ↔ flow rate` (plus heat and
distributed inlet profiles) until both sides agree.

- Steady **and** transient, single-edge **and** multi-edge simultaneously, Aitken / IQN-R
  interface acceleration.
- Per-edge ownership of region inertia (`inertiaFrom`), convective flux (`convectiveToRow`),
  `ddt` scheme (`ddtFrom`) and inlet shape (`flat | parabolic | power1/7`) with the momentum-flux
  factor β read back from the block's own face.
- Solver dependency graph with cycle detection and topology-sorted execution; energy / mass /
  momentum / entropy ledgers printed and asserted; conservative non-matching interface mapping
  (`ConservativeSurfaceMap`) for 3D ↔ 3D block exchange; SystemC-style component harness.
- Companion blocks support laminar / RANS, frozen two-phase fields, isothermal compressible
  ducts and provider-backed fluid properties.
- The transported alpha closes the loop BOTH ways (§5.719): the block can declare a Wallis
  drift-flux slip (`phases { slipVelocity u; }` — `j_l = α·u + u_s·α(1−α)`, the steady holdup
  is the root of `α·u + u_s·α(1−α) = α_in·u`, monotonicity refused loudly beyond 0.9× the
  plug speed, inner loop accepted on the discrete balance residual), and `couple { feedback {
  alpha yes; } }` prices the block's holdup back onto the 1D row's gravity head
  (`ρ_mix·g·elevation` with ownership split: the row owns the holdup head, the partner owns
  everything else — a gravity-declaring partner or the transient interface refuses loudly).

### Shared PVT / thermodynamics

`src/pvt` (96 files) is the single source of truth: Peng–Robinson (with volume translation),
SRK, PSRK, CPA, GERG-2008, IAPWS-95, LLE / VLLE, UNIFAC, black-oil correlations (Standing,
Vazquez–Beggs, Marhoun, DAK, Beal, Petrosky–Ford, Fetkovich, trace-gas), live / dead oil and
water, brine and CO₂/H₂S corrosion chemistry, hydrate and wax phase equilibrium,
Lohrenz–Bray–Clark compositional viscosity, Weinaug–Katz surface tension, TP / PH / TV / T-S
flashes, separator cascades, and sour-corrosion rate models (Norske Skog, Nyborg–Smith,
de Waard).

---

## Architecture

```
ChuanFlow/
├── src/common/     # cf_common  : dict parser, logging, sparse CG/BiCGStab, units, table I/O
├── src/pvt/        # cf_pvt     : EOS, flash, black oil, brine, corrosion, hydrate/wax
├── src/1d/         # cf1d       : steady network, transient two-fluid, nodal, point elements, optimisation
├── src/3d/         # cf3d       : polyMesh, fvMatrix, SIMPLE/PISO/compressible, turbulence, VOF/EE/DPM, MPI
├── src/coupling/   # cf_coupling: 1D↔3D and 3D↔3D interface negotiation, conservation mapping
├── src/bindings/   # pybind11 module surface (chflow_core)
├── cli/            # Rust `chflow` launcher — dispatch only, no physics
├── gui/            # Tauri 2 desktop app (Rust host + zero-npm ES-module frontend)
├── python/         # chflow package + adjoint / history-matching tools
└── tests/          # 561 case decks, verify.* checkers, unit tests, benchmark ledgers
```

**Dependency rules, enforced by the build and asserted by tests** (measured, not aspirational):

- `cf3d` and `cf_common` are MPI-free — 0 occurrences of `MPI_*`; only app-layer `*-mpi-*`
  executables talk to MPI, and the serial default output is byte-identical.
- `cf3d` does **not** depend on `cf_pvt`; property adapters live in the app layer
  (`src/3d/apps/*.h`). This is a deliberate architectural gate, and also the reason the 3D
  real-gas paths are narrower than the 1D ones (see [Known gaps](#known-gaps)).
- `cf1d → cf_pvt → cf_common` is the only legal chain for the 1D libraries.
- The GUI frontend imports nothing from the kernel directories; it launches executables.

**Scale at `dd45808`:** ≈155 k lines of C++ (`cf1d` 66 k, `cf3d` 61 k, `cf_pvt` 14 k,
`cf_coupling` 6.3 k, bindings 4.8 k, `cf_common` 3.4 k), 3.9 k lines of Rust (CLI 0.43 k +
GUI host 3.5 k), 38.25 k lines of JS/HTML/CSS in the frontend, **103** solver/tool executables, **563** case decks, **530**
`tests/check_*.py` checker scripts, **644** registered tests (MPI-enabled configuration).

---

## Build

Requirements: **CMake ≥ 3.24** and a C++20 compiler. The code base builds on macOS
(AppleClang, where the development happens), Linux (GCC) and Windows (MSVC); GitHub Actions
currently runs `linux-gcc`, `windows-msvc`, `linux-no-mpi` (full regression with MPI
hard-disabled), `macos-clang` (AppleClang, full regression), `kokkos-serial` and
`kokkos-cuda-compile` (six jobs as of 5.660).
Optional: MPI toolchain, Python 3 (+ pybind11), Rust (CLI and GUI), Node (GUI tests), PETSc,
Eigen, Kokkos, OpenMP.

```bash
git clone https://github.com/zhaohai666/ChuanFlow.git
cd ChuanFlow
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build -j6         # 620 tests; ~20 min on an 8-core laptop
```

### Configure options

| Option | Default | Notes |
| --- | --- | --- |
| `CHFLOW_WITH_PYTHON` | `ON` | pybind11 bindings via `FetchContent` (v2.13.6); needs Python 3 dev headers, otherwise configure prints "Python development headers not found" and **silently skips** the bindings and the `python.*` tests |
| `CHFLOW_WITH_EIGEN` | `OFF` | Eigen ILU-BiCGSTAB linear backend (vendored `third_party/eigen`) |
| `CHFLOW_WITH_PETSC` | `OFF` | PETSc GMRES + ILU backend |
| `CHFLOW_WITH_OPENMP` | `OFF` | OpenMP parallel backend |
| `CHFLOW_WITH_KOKKOS` | `OFF` | Kokkos backend — see `scripts/gpu/README.md` |
| `CHFLOW_SANITIZE` | `OFF` | `-fsanitize=address,undefined` build used by CI |
| `CHFLOW_GUI_NODE` | auto-detected | Node binary used by the frontend / DOM tests |
| `BUILD_TESTING` | `ON` | standard CTest option; `OFF` skips the tests subdirectory entirely (5.660) |

### MPI is optional at configure time

The default build configures, builds and passes its regression **without any MPI toolchain**
(fixed in 5.660; before that, one unguarded `$<TARGET_FILE:chflow-3d-mpi-physics>` registration
made configure fail on MPI-less machines). MPI-gated suites register only when a compiler and
launcher are found; `verify.p1StructurePolyAmr` keeps its serial legs registered either way.
`-DBUILD_TESTING=OFF` now genuinely skips the tests subdirectory (standard `include(CTest)`).

To enable the distributed suites, point CMake at an MPI installation:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/openmpi
```

Runtime MPI use stays opt-in, and no serial result changes because MPI is present.

---

## Quick start

Every solver is a small executable that takes exactly one case deck. All four commands below
were run against a fresh build of `dd45808`; the printed lines are actual output.

```bash
# 1 · Steady network with an eccentric annulus (5 nodes, 12 pipes)
./build/src/1d/apps/chflow-1d-steady tests/cases/steadyAnnulus/case.dict
# [chflow] network: 5 nodes, 12 pipes
# [chflow] pipe AnnLam Q 0.000262512537755 v 0.167120672029 Re 56.82102849001636 f 1.68492556143 dp 10000

# 2 · Compositional TP flash (water + methane + propane + n-hexane, PR + LBC viscosity)
./build/src/pvt/apps/chflow-pvt tests/cases/pvtThreePhase/case.dict
# [chflow] pvt: 4 components, feed water=0.120000 methane=0.400000 propane=0.280000 nHexane=0.200000
# [chflow] pvt flash T 300 p 200000 beta 0.839470613965 single 0 iterations 18 converged 1 residual 8.68e-13

# 3 · Transient 3D PISO over a porous bed (80 cells)
./build/src/3d/apps/chflow-piso-foam tests/cases/fvm3dPisoPorous/case.dict
# [chflow] mesh: 80 cells, 401 faces (79 internal, 0 periodic), 6 patches, volume 0.01
# [chflow] t 2 uMax 0.120787539909 cont 2.79421646411e-10 correctors 1

# 4 · 1D network with two edges replaced by 3D detail blocks
./build/src/coupling/apps/chflow-coupled-1d3d tests/cases/coupled1d3dMulti/case.dict
# [chflow] network+block: X1 block has 1000 cells and 6 patches; nu 0.000125; turbulence laminar
# [chflow] network+block: X2 block has 4800 cells and 6 patches; nu 0.000125; turbulence laminar
```

Pick an entry point:

| Task | Executable |
| --- | --- |
| Steady network, nodal / IPR–VLP, flow assurance, scaling, optimisation | `chflow-1d-steady`, `chflow-1d-nodal` |
| Transient distributed two-fluid (hydrate, wax, pigging, terrain) | `chflow-1d-twofluid` |
| Transient lumped network, controllers, stations | `chflow-1d-transient` |
| Point elements: chokes, separators, slug catchers, demisters | `chflow-1d-point-elements`, `chflow-separator` |
| Automatic history matching | `chflow-1d-historymatch` |
| EOS / flash / PVT tables | `chflow-pvt` |
| 3D steady / transient / interface-tracking | `chflow-simple-foam`, `chflow-piso-foam`, `chflow-vof` |
| 3D turbulence / multiphase / dispersed population | `chflow-3d-les`, `chflow-3d-wmles`, `chflow-3d-rsm`, `chflow-3d-ssg-rsm`, `chflow-3d-euler-euler`, `chflow-3d-dpm`, `chflow-3d-qmom`, `chflow-3d-mixture-pbm` |
| 1D↔3D steady / transient / multi-edge | `chflow-coupled-1d3d`, `chflow-coupled-1d3d-transient-multi` |
| Parallel (MPI) runs | `chflow-3d-mpi-flow`, `chflow-3d-mpi-piso`, `chflow-3d-mpi-physics`, `chflow-3d-parallel` |
| Mesh / IO utilities | `chflow-openfoam-mesh`, `chflow-3d-poly-mesh`, `chflow-3d-mesh-quality`, `chflow-3d-stl-repair`, `chflow-reconstruction` |

There is **no dedicated `chflow-benchmark-wasp`, `chflow-1d-optimize`, `chflow-1d-corrosion` or
`chflow-1d-flowloop` binary**: the WASP field benchmark is driven through `chflow-1d-twofluid`
plus a checker script, while network optimisation, corrosion/erosion and IPR/VLP loops are
declarations inside `chflow-1d-steady` / `chflow-1d-nodal` decks. `ctest -R benchmark` is the
reproducible entry.

---

## Case deck format

A case is a declarative text file: `key value;`, `block { … }`, `#` or `//` comments,
**SI units only** (the GUI converts on display). Unknown keys are fatal, so a typo can never
silently become a wrong answer.

```text
fluid {
  blackOil {
    density        850;
    bubblePressure 5000000;
    volumeFactors ( table (5000000 1.12) (10000000 1.08) );
  }
}

network {
  nodes { n1 0 0 0;  n2 1000 0 -50; }        # name x y z (elevation, m)
  pipes {
    p1 { from n1; to n2; diameter 0.1; length 1000; roughness 1e-5;
         correlation   beggsBrill; flowPatternMap taitelDukler; }
  }
  sources  { n1 0.05; }                      # m3/s
  boundary { n2 pressure 3000000; }
}
```

561 ready-to-read decks live in `tests/cases/<name>/case.dict`, indexed by the tests that
consume them (`steady*`, `transient*`, `twoFluid*`, `hydrate*`, `slug*`, `fvm3d*`, `mpi*`,
`coupled*`, `optimize*`, `acoustics*`, …).

---

## Interfaces: CLI, Python, GUI

**CLI (Rust).**

```bash
cargo build --release --manifest-path cli/Cargo.toml
cli/target/release/chuanflow version
CHUANFLOW_BIN_DIR=build/src/1d/apps \
  cli/target/release/chuanflow run steady tests/cases/steadyAnnulus/case.dict
# [chflow] network: 5 nodes, 12 pipes   (same output as calling the engine directly)
```

The front-end binary is named `chuanflow` and exposes exactly three commands — `version`,
`help`, and `run <engine> <case.dict>` — over a **registry of 35 engine keys**
(`steady · transient · nodal · twofluid · pvt · 3d-{scalar-transport,simple,piso,vof,compressible,
dpm,p1,combustion,combustion-detailed,qmom,mixture-pbm,cht,ale,les,rsm,melting,cavitation,
radiation-do,reconstruction,parallel,dynamic-mesh,adaptive-refine,mesh,backend,mpi-linear-solver,
petsc-distributed} · coupled{,-transient,-multi,-transient-multi}`).

It contains **no physics**: it maps an engine key to the C++ binary name, resolves
`$CHUANFLOW_BIN_DIR/<exe>` (a single directory) or falls back to a `PATH` lookup, hands the case
deck through verbatim, and propagates the exit status. An unknown engine key prints the accepted
set and exits `2`; an unresolvable binary exits `127`. Because the CMake build places binaries in
per-module directories (`build/src/1d/apps`, `build/src/3d/apps`, …), point `CHUANFLOW_BIN_DIR` at
the directory of the engine you want, or put those directories on `PATH`.

**Python** (built by default with `CHFLOW_WITH_PYTHON=ON`; module `chflow_core`, re-exported by
the `python/chflow` package):

```python
import sys; sys.path[:0] = ["python", "build/src/bindings"]   # as CTest does
from chflow import (load_network, load_steady_controls, solve_steady_network,
                    load_flash_case, tp_flash, run_transient, load_transient_case)

# Steady network straight from a case deck (same parser as the CLI binary)
deck = "tests/cases/steadyAnnulus/case.dict"
net  = load_network(deck)
res  = solve_steady_network(net, load_steady_controls(deck))

# Compositional TP flash on the same deck family (PR + LBC + kij)
case = load_flash_case("tests/cases/pvtThreePhase/case.dict")
flash = tp_flash(case.feed, case.temperature, case.pressures[0])
print(flash.vapor_fraction, flash.liquid_mass_density, flash.converged)

# Lumped transient march
series = run_transient(load_transient_case("tests/cases/transientPigging/case.dict"),
                       dt=0.1, end_time=12.0, report_every=1)
```

The package currently re-exports **61 symbols**: 36 types (`Mixture`, `FlashCase`,
`FlashResult`, `OneDNetwork`, `NetworkPipe`, `TransientNetwork`, `TransientSeries`,
`Mesh3d`, `ScalarField3d`, `VectorField3d`, `NodalCase`, `CoupledCase`, `P1Result`, …)
and 25 functions (`tp_flash`, `bubble_pressure`, `peng_robinson_state`, `liquid_density_table`,
`vapour_fraction_table`, `load_flash_case`, `load_network`, `load_transient_case`,
`solve_steady_network`, `run_transient`, `solve_nodal_analysis`, `solve_coupled_case`,
`solve_p1_case`, `churchill_friction`, `beggs_brill_pattern`, `hydrate_kinetics_step`,
`vlp_bottom_hole_pressure`, `wilson_k`, …). Additional app-level bindings exist for the 3D
solvers (`solve_vof_case`, `solve_les_case`, `solve_rsm_case`, `solve_dpm_case`,
`solve_qmom_case`, `solve_mixture_pbm_case`, `solve_combustion_case`, `solve_melting_case`,
`solve_radiation_case`, `solve_scalar_transport_case`, `solve_ale_case`, `solve_dynmesh_case`,
`solve_simple_ns_case`, `solve_piso_ns_case`, `solve_transient_coupled_case`, …).

Note the binding surface is **much narrower than the kernel**: the 103 executables expose
hundreds of blocks and keys, while only the paths above are callable from Python — point
elements (chokes, slug catchers, gas-lift optimisation), optimisation/history matching and
most flow-assurance models are driven by case decks or by `python/` tooling instead
(`history_match.py`, `gradient_match.py`, `transient_adjoint.py`, `twofluid_adjoint.py`).

**GUI (Tauri 2).** A four-pane CAE workbench: project tree · tabbed viewport (network topology
with 1D line contours, 3D field view that colour-renders the kernel's own `.vtu`, 1D↔3D coupling
view, case dictionary) · property panel · bottom console / curves / convergence tab. SI ↔ field
unit switching on the fly, background jobs that can be cancelled mid-run, live solver-output
parsing (convergence, Courant, residuals, ledgers), 21 case templates, 18 3D engines, result
export (CSV / PNG), a flow-assurance risk dashboard and an OLGA-style keyword search over
parameters, templates and case decks.

```bash
cd gui && cargo tauri dev           # development shell
bash gui/package_app.sh             # build a distributable macOS .app bundle
```

---

## Testing and engineering discipline

Single entry point: `ctest --test-dir build`.

| Group | Count | What it asserts |
| --- | --- | --- |
| `verify.*` | 576 | End-to-end physics ledgers driven from a case deck |
| `<module>.unit` | 21 | Library-level unit tests (`kernel`, `linear`, `network`, `transient`, `twoFluid`, `nodal`, `pvt`, `piso`, `mrf`, `cyclic`, `aleSolver`, `realGas`, `gmshMesh`, `turbulence`, `gradient`, `vof`, `plic`, `coupling`, …) |
| `cli.*` | 4 | Dispatch, output pass-through, missing-kernel errors |
| `gui.*` | 5 | Rust unit/build, frontend logic, DOM smoke, real-kernel GUI tests |
| **total** | **644** | as registered by this configuration: MPI found, GUI tests enabled, `CHFLOW_WITH_PYTHON=OFF` |

On a machine without MPI the four distributed suites (`verify.mpiLinearSolver`,
`verify.mpiFlowSolver`, `verify.mpiPisoSolver`, `verify.mpiScalingSmoke`) do not register and
the same tree runs **599/599**; `verify.p1StructurePolyAmr` keeps its serial legs in both.

With Python bindings enabled the `python.*` family is registered on top of the 644 (it is not
part of the number quoted in the badge above), so always quote the configure flags together
with a test count.

A `verify.*` test is **not** a golden-file diff. Each checker re-derives the physics from the
case deck itself — closed-form solutions, an independent Python/`Fraction` implementation,
discrete conservation identities (`f·Re = 64`, `Σα·dx` invariants, Kirchhoff node continuity,
area-weighted flux conservation to machine precision, `∫S + ∮q·n = 0`) — and asserts the
**refusal** paths for out-of-domain declarations. The ledgers are carried by 527
`tests/check_*.py` scripts: 519 of them assert a refusal path (an out-of-domain declaration must
exit non-zero rather than silently fall back), and 257 re-derive a conservation identity or a
closed-form result inside the checker.

House rules that make the 620 tests meaningful:

- new behaviour is **opt-in**; with no declaration the output stays **byte-identical**
  (verified by twin-arm runs);
- the kernel must not read back a number from the report it printed — ledgers close against
  the case deck, not against the previous output;
- a model is "supported" only where it is measured; otherwise it is refused or written into
  [Known gaps](#known-gaps);
- the GUI is verified by driving the real desktop app (keyboard and pointer, real window
  screenshots, real kernel subprocesses), not by headless substitutes.

---

## Performance ledger

Honest numbers from `tests/benchmarks/scaling3d.tsv` (Intel i7-8750H macOS, 6 cores /
12 threads, 16 GB; single process for the serial ladder, no GUI):

| Cells | s / step | ns / cell / step |
| --- | --- | --- |
| 1 · 10⁴ | 0.147 | 1.47 · 10⁴ |
| 1 · 10⁵ | 2.561 | 2.56 · 10⁴ |
| 4 · 10⁵ | 12.656 | 3.16 · 10⁴ |
| 1 · 10⁶ | 26.727 | 2.67 · 10⁴ |

Measured scaling exponent **1.13** (band 1.0–1.4 expected for O(N) work with O(N^⅓) CG
iterations). Decomposition bookkeeping scales as designed with rank count (halo fraction
2.0 % → 4.2 % from 2 to 16 ranks; perfectly balanced spread = 0).

**Real multi-rank wall clock (5.660).** `mpiexec -n {1,2,4,8} chflow-3d-mpi-piso` on a fixed
128,000-cell channel; per-step time from 1-step vs 10-step runs so the mesh build cancels
(OpenMPI 5.0.6, quiet machine, `--bind-to none --use-hwthread-cpus`):

| Ranks | s / step | Speedup | Efficiency |
| --- | --- | --- | --- |
| 1 | 1.311 | 1.00 | 100 % |
| 2 | 1.369 | 0.96 | 48 % |
| 4 | 1.138 | 1.15 | 29 % |
| 8 | 1.102 | 1.19 | 15 % |

The driver **asserts** cross-rank physics agreement on every leg (converged, `contErr < 1e-8`
— measured ≈ 2.1 · 10⁻¹¹ on all ranks — and real halo traffic on multi-rank legs); timings are
recorded, never asserted. Read them honestly: at this size the distributed PISO is
communication-bound on this 6-core laptop — 2 ranks are *slower* than 1, and the best speedup
is 1.19× at 8 ranks (which ride SMT threads). Profiling the halo / Gauss–Seidel-sweep traffic
is an open task, not a hidden one. The `decomp` / `weak` rows remain single-process bookkeeping
of the decomposition machinery.

**Still not measured:** full-physics 3D at production cell counts, distributed
turbulence/multiphase, and any head-to-head runtime against commercial codes.

---

## Verification status

What "verified" means here, stated plainly:

- **Analytical anchors — strong.** Exact laminar solutions (Poiseuille, Buckingham,
  Rabinowitsch, Fredrickson–Bird, rectangular Fourier series), published worked examples
  reproduced to 1e-12 (Lohrenz–Bray–Clark, Wilson–Thomas Eqs. 15/16, Guo–Lyons–Ghalambor valve
  balance, Thornhcser jet pump), and conservation identities enforced to machine precision.
- **Independent numerical re-derivation — strong.** Checkers recompute quantities by a second
  method: adaptive Simpson quadrature, 2-D finite-difference Poisson with Richardson
  extrapolation, tangent-linear and central-difference gradients, profile integration.
- **Published experimental / field data — still the weak spot, but no longer empty.** Two
  datasets ship: 5 pressure-drop points from the WASP 18.5 km field line (single pressure,
  single geometry), and `tests/external/nikuradse1933/nikuradse1933.csv` — 362 line-by-line
  traceable rows from NACA TM 1292 tables 2–8 (US Government work) via PMLB `nikuradse_1`;
  `verify.externalNikuradse1933` drives the steady network at each measured drop and lands on
  the data point (worst f deviation +3.4%, mean +0.85% on the fully-rough plateau — the known
  Churchill k/3.7D vs Nikuradse 2log(r/k)+1.74 offset, recorded not fitted — plus exact
  laminar 64/Re anchors). Hydrate, wax and slug numbers remain physically calibrated,
  not measured; some transcriptions (Duns–Ros, Orkiszewski, Gray, Ansari, Taitel–Dukler,
  Bell–Delaware, Pedersen C7+ α) were never re-checked against their source examples and are
  labelled "engineering estimate" in the development log.
- **Vendor comparison — none.** No Pipesim, OLGA or Fluent case has been run against ChuanFlow.

If you need a decision-grade study, budget for your own validation against field data — and
please file an issue with the result so it can become a public `external` benchmark.

---

## Known gaps

Verified against the code on 2026-12-28 (`grep` over `src/`), not copied from a wish list.

**3D core vs. Fluent-class expectations**

- Only ~34 of the 91 `src/3d/apps` executables advance fields on a real mesh; the rest are 0-D
  point elements or tooling. A capability that exists only as a point app is not yet a solver
  feature.
- Crank–Nicolson is opt-in: a unified theta split in `fvm::ddtScheme` /
  `fvMatrix::beginCnSplit` (`schemes { cnTheta; }`) drives turbulence, VOF algebraic
  alpha, cavitation alpha, Euler–Euler alpha/turbulence transport and SIMPLE
  transient momentum (`simple { dt; }`); energy has its own `energy { cnTheta; }`
  split and PISO momentum keeps `piso { cnTheta; }`. VOF geometric PLIC rejects
  CN with `cnTheta < 1`, and SIMPLE `dt` refuses coupled turbulence/energy;
  no 3rd-order time scheme anywhere.
- Absent from the whole 3D tree (0 hits): soot; NOx reachable from a field solver; spray
  injection size distribution (`Rosin-Rammler` / `lognormal`) and cone angle; LES inflow
  turbulence synthesis; granular kinetic theory (Gidaspow / Syamlal / KTGF), so fluidised beds
  are out; Euler–Euler is hard-limited to two phases (`alphaL = 1 − alphaG`); non-equilibrium
  wall functions; 3D flow-solver adjoint, optimisation and UQ beyond the frozen-momentum-row
  opt-in (`chflow-simple-foam` prices dJ/dν on the laminar constant-nu frozen row only;
  turbulence, energy, properties, porous, rotating-frame and body-force arms refuse;
  the steady linear scalar-transport app and the frozen SIMPLE momentum row are the only
  two `objective`/`adjoint`/`uq` surfaces).
- The energy equation is opt-in variable density and opt-in per-cell variable properties
  (conservative enthalpy with capacity flux `phi·(rho cp)_up`, harmonic face kappa, implicit
  Euler only), and `energy { pRgh true; }` carries the stratified hydrostatic head outside the
  solved pressure; pressure-velocity coupling is still an incompressible projection (no
  low-Mach pressure equation). Real-gas / mixture physics reaches 3D only through app-layer
  adapters because of the `cf3d ↛ cf_pvt` gate.
- MPI covers laminar single-phase incompressible SIMPLE / PISO and scalar halo transport. The
  distributed PISO pressure Poisson has an opt-in domain-local AMG block-Jacobi preconditioner
  (`piso { pressurePreconditioner amg; }`, `verify.mpiPisoAmg`, np=1/2/4, 5/25/65 vs 179 diag CG
  iterations on the 128-cell started channel): per-rank aggregation AMG on the owned principal
  submatrix with same-pattern refresh across steps, inside the distributed outer CG. A second
  opt-in `piso { pressurePreconditioner gamg; }` (§5.715, `verify.mpiPisoGamg`) builds ONE
  global aggregation hierarchy from the rank-0-gathered fine CSR with interface-first seeding
  so finest aggregates span rank boundaries (32 cross-rank aggregates at np=2/4), restricts by
  MPI_Allreduce, smooths coarse levels distributed over contiguous global aggregate ranges with
  a replicated coarse operator, and solves the GLOBAL coarsest level directly (dense Cholesky):
  on the 1024-cell channel, CG iterations stay 116/120/123 at np=1/2/4 (ratio 1.06) versus
  100/185/205 for domain-local amg and ~494 for diagonal CG. §5.718 (P0-1b) unblocked the opt-in
  distributed `turbulence { model kEpsilon; }` arm (the serial correctTurbulence order reproduced
  on the decomposition: Gauss-linear strain rate, per-owned-wall law-of-the-wall layer, implicit
  k/eps transport, wall equilibrium, per-face harmonic nutFace; the momentum diffusion reads the
  per-face nu + harmonic(nut), and the default laminar path stays byte-identical): gathered
  p/U/k/eps/nut agree across np=1/2/4 to <= 2.5e-9, the per-cell nut = kappa*uTau*y identity
  holds to 5.1e-14, and halo slots match their owners bit for bit (`verify.mpiPisoTurbulence`,
  26 checks; the rest of the turbulence family, wallFunction false and energy+turbulence refuse
  loudly). §5.716 (P0-1) added the scalar-property `energy{}` arm with Boussinesq buoyancy
  (`verify.mpiPisoEnergy`, 77 checks). There is still no porous distributed physics, no GPU build
  on real hardware, and coarse operators are
  replicated (not distributed-CSR coarse levels) with rank-0 hierarchy construction. Distributed
  AMR decision/migration exists (`chflow-3d-mpi-amr`), but its refinement kernel still runs on
  rank 0. The serial aggregation AMG has a measured
  wall-clock ledger (`tests/data/amg_speedup_ledger.tsv`, `verify.amgSpeedup`): 1.05–1.13× on
  61k–128k-cell PISO channel runs, iteration count ~0.11–0.17× the native diagonal solve.
- Pre-processing: Gmsh ASCII and OpenFOAM ASCII import, plus a planar-facet STEP B-rep
  subset (`chflow-3d-brep-import`: PLANE + LINE `MANIFOLD_SOLID_BREP` → ear-clipped ASCII
  STL; curved surfaces, holes and non-linear edges are refused); non-conforming interfaces
  limited to a single planar 1:2 patch (Schur complement); prisms need triangulated input.
- No industrial-scale case with physics is shipped — the largest mesh file in `tests/meshes` is
  7.5 KB, and GUI measurements were taken on 100–1000-cell blocks.

**1D vs. Pipesim / OLGA**

- The fully coupled block-Newton transient path accepts ideal-gas single-pipe cases; 14
  declarations are refused inside the block (`phaseThermal`, `htc`, `formation`, `hydrate`,
  `wax`, real gas, black oil, non-implicit mass transfer, saddle point).
- Liquid holdup transport is explicit-CFL limited; there is no fully implicit adaptive stiff
  integrator for the distributed model.
- The steady thermal–hydraulic monolithic solve covers a sub-domain (wall / JT / heat-exchanger
  rows are refused), so temperature feedback is still largely sequential.
- Gas-lift valve bellows dynamics, intermittent-slug actuation and volumetric-pump stroke
  asymmetry remain documented limitations.

**Coupling**

- The 3D partner block cannot yet be a VOF or Euler–Euler region (0 hits in `src/coupling`);
  interface heat transfer is one-sided lumped; neither side can be MPI-distributed.

**Product / GUI**

- The GUI references 28 of the 103 executables by name; the other 75 have no panel, and none
  of the `*-mpi-*` targets nor
  `chflow-3d-parallel` is among them, so parallel runs must be launched from the command line.
  The mesh pane writes a `decompose{}` block but the frontend never calls `mpiexec`, i.e. the
  partition is only declarable, not runnable, from the interface.
- About 29 % of the 1D kernel's declarative keys (81 of 284 sampled) have no panel and are
  editable only in the dictionary view — among them `slugCatcher`, `monolithic`, `sachdeva`,
  `checkpoint`, `demisters`, `heaters`, `expanders`, `vessel`, `multiCase`.
- No import of Pipesim / OLGA cases; Fluent legacy ASCII `.cas` has a validated reader skeleton
  (§5.735 `chflow-3d-fluent-cas` reports the grid summary) but no solver-side mesh conversion yet;
  no batch /
  sensitivity UI; packaging is macOS-only and ad-hoc signed (not notarised), with no
  Windows/Linux installer.
- Documentation in English is limited to this README; the kernel notes and the whole §5.x log are
  Chinese.

---

## Repository layout

```
src/{common,pvt,1d,3d,coupling,bindings}   C++20 kernel libraries and app executables
cli/                                       Rust launcher (cargo)
gui/                                       Tauri 2 app: Rust host + frontend/dist ES modules
python/                                    chflow package + adjoint / matching tools
tests/cases/<name>/case.dict               561 case decks
tests/checkers/verify.<name>.py            independent physics re-derivations
tests/benchmarks/*.tsv                     scale, property, GUI and MPI ledgers
scripts/{ci,gpu,archive}                   coverage, ASan, sanitizer, Kokkos, batch tooling
docs/                                      does not exist yet — kernel design notes live in
                                           source comments and CHANGELOG.md
```

---

## Contributing

Issues, discussions and pull requests are welcome. The scarcest inputs right now are
**measured datasets you are allowed to publish** and **real-geometry mesh/CAD ingestion
reports** — those move the project further than another model family would.

Workflow expectations:

1. `cmake -S . -B build && cmake --build build -j && ctest --test-dir build -j6` must be green.
2. New behaviour needs an opt-in key, a byte-identical twin arm, loud refusal paths, and a
   checker that re-derives the result from the case deck.
3. Append a `§5.xxx` entry to [`CHANGELOG.md`](CHANGELOG.md): one paragraph covering the
   problem, the key, the law it enforces, the refusal discipline and the measured numbers.
4. Commit subject format: `5.NNN (<batch>): <summary>`, with a 3–5 paragraph English body.
5. One writer per working tree; never mix unrelated changes into an increment.

Good first tasks: extract an English user guide from the Chinese capability notes, contribute
an external benchmark case, or profile the distributed PISO halo/GS-sweep traffic (the real-rank
ladder in `tests/benchmarks/scaling3d.tsv` shows where the parallel efficiency goes).

## Documentation map

| Document | Language | Contents |
| --- | --- | --- |
| `README.md` (this file) | en | entry point: build, usage, honest status, gaps |
| [`README.zh-CN.md`](README.zh-CN.md) | zh | Chinese entry point |
| [`CHANGELOG.md`](CHANGELOG.md) | zh | §5.1 – §5.659 increment log: physics, keys, measured anchors |
| [`DEV_PLAN_P0_P1.md`](DEV_PLAN_P0_P1.md) | zh | P0 / P1 task cards with acceptance criteria |
| [`GAP_AUDIT_2026-12-16.md`](GAP_AUDIT_2026-12-16.md) | zh | code-level gap audit; still-open table |
| [`产品定位符合性排查.md`](产品定位符合性排查.md) | zh | product-positioning conformity audit + GUI test list |
| [`scripts/gpu/README.md`](scripts/gpu/README.md) | zh | Kokkos / GPU roadmap and local build notes |

## Disclaimer, license, citation

- ChuanFlow **borrows architectural ideas** from the OpenFOAM finite-volume framework (mesh /
  field / discretisation organisation). It **contains no OpenFOAM source code** and is not
  derived from OpenFOAM. OpenFOAM® is a trademark of the OpenFOAM Foundation; this project is
  not affiliated with the OpenFOAM Foundation or ESI Group. Pipesim, OLGA and Fluent are
  trademarks of their respective owners and are named here only as capability benchmarks.
- **License:** Apache-2.0 — see [LICENSE](LICENSE).
- **Version:** `0.1.0`, pre-release. Case-deck keys and APIs may change; the
  byte-identical-default-output rule is the compatibility guarantee we do keep.

```bibtex
@software{chuanflow,
  title  = {ChuanFlow: an integrated 1D/3D multiphase flow simulator},
  author = {{ChuanFlow contributors}},
  year   = {2026},
  url    = {https://github.com/zhaohai666/ChuanFlow},
  note   = {v0.1.0, Apache-2.0}
}
```
