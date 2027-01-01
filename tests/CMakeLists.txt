find_package(Python3 COMPONENTS Interpreter REQUIRED)

# ---- C++ unit tests ----
add_executable(kernel_tests unit/kernelTests.cpp)
target_link_libraries(kernel_tests PRIVATE cf3d)
add_test(NAME kernel.unit COMMAND kernel_tests)

# 5.490 (NATGM): the native GMRES(m) solver and ILU(0) preconditioner in
# cf_common. Small matrices with known solutions: exact 2x2 ILU factors,
# GMRES/ILU vs diagonal GMRES vs BiCGStab/CG on non-symmetric convection-
# diffusion and SPD Poisson, zero-pivot fallback, iteration cap / restart=1,
# and the tol=0 exact-start edge.
add_executable(linear_solver_tests unit/linearSolverTests.cpp)
target_link_libraries(linear_solver_tests PRIVATE cf_common)
add_test(NAME linear.unit COMMAND linear_solver_tests)

# 5.712 (K3-2): unified Crank-Nicolson theta split in fvMatrix /
# fvm::ddtScheme (shared by turbulence, VOF, cavitation and SIMPLE momentum)
add_executable(cn_unified_tests unit/cnUnifiedTests.cpp)
target_link_libraries(cn_unified_tests PRIVATE cf3d)
add_test(NAME cnUnified.unit COMMAND cn_unified_tests)

add_test(
    NAME verify.cnUnifiedApps
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_cn_apps.py
        ${CMAKE_CURRENT_BINARY_DIR}/../src/3d/apps
        ${CMAKE_CURRENT_SOURCE_DIR}/cases)

# 5.714 (K3-3): app-level transient SIMPLE momentum arm (`simple{ dt }`)
# sharing the unified CN theta split; steady default stays byte-identical.
add_test(
    NAME verify.simpleTransientCn
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_simple_cn.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/simpleBoundaries/case.dict)

add_executable(network_tests unit/networkTests.cpp)
target_link_libraries(network_tests PRIVATE cf1d)
target_compile_definitions(network_tests PRIVATE
    CF_CASE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
add_test(NAME network.unit COMMAND network_tests)

add_executable(transient_tests unit/transientTests.cpp)
target_link_libraries(transient_tests PRIVATE cf1d)
target_compile_definitions(transient_tests PRIVATE
    CF_CASE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
add_test(NAME transient.unit COMMAND transient_tests)

# 5.433 (T35 increment A): the fully-implicit [uG,uL,alpha,mG] block-
# tridiagonal assembly - analytic Jacobian re-derived by central differences
# of the residual at the frozen coefficient state, structural zeros of the
# continuity rows, and pivotable degenerate single-phase replacement rows.
add_executable(twofluid_tests unit/twoFluidTests.cpp)
target_link_libraries(twofluid_tests PRIVATE cf1d)
target_compile_definitions(twofluid_tests PRIVATE
    CF_CASE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
add_test(NAME twoFluid.unit COMMAND twofluid_tests)

add_executable(nodal_tests unit/nodalTests.cpp)
target_link_libraries(nodal_tests PRIVATE cf1d)
target_compile_definitions(nodal_tests PRIVATE
    CF_CASE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
add_test(NAME nodal.unit COMMAND nodal_tests)

# nodal analysis: a Vogel inflow curve crossed with the Beggs-Brill lift curve;
# the living gas well, its dead-oil twin (gas lifts the well) and the dead well
add_test(
    NAME verify.nodalAnalysis
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nodal.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalVogel/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalDeadOil/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalDeadWell/case.dict)

# 5.430 (T32): non-isothermal nodal VLP. Honours well{ geothermalGradient;
# surfaceTemperature; segments } as a depth-varying T profile marched through the
# Beggs-Brill column; absent keys keep the isothermal whole-column march bit-exact.
add_test(
    NAME verify.thermalNodal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_thermal_nodal.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalVogel/case.dict)

# 5.157 (P5): lateral multi-branch bores. Two-, three- and heterogeneous-IPR
# completions and a dead branch; the checker re-derives the main VLP, every
# lateral IPR x VLP crossing at the junction pressure and the junction fixed
# point in Python, asserts sum(q_i) == Q, the allocation response, the flow
# pattern verdicts, the golden totals and eight loud refusals
add_test(
    NAME verify.nodalLateral
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nodal_lateral.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalLateral/case2.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalLateral/case3.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalLateral/caseHetero.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalLateral/caseDead.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalVogel/case.dict)

# 5.271 (batch 6): the Jones three-term and transient IPR forms. The checker
# recomputes both closed forms in Python from the case dicts, asserts the AOF
# identity (1e-11, the print's 12 digits), the operating-point identity
# (1e-5), the goldens, the
# A = B = 0 collapse onto the linear PI, the 1/ln(t_D) time response and
# five loud refusals
add_test(
    NAME verify.nodalIprBatch6
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nodal_ipr_batch6.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalJones3/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalTransient/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalVogel/case.dict)

# 5.271 extension (batch 16): the Joshi horizontal and Cinco-Ley fractured IPR
# forms, published as the Joshi-Babu horizontal and the Cinco-Ley fractured
# variants in the vendor's nodal-analysis documentation. The checker recomputes both
# closed forms in Python from the case dicts, asserts the AOF identity (1e-11),
# the operating-point identity (2e-5), the goldens, the isotropic horizontal
# collapse onto k_h, the finite-conductivity fracture resistance, and six loud
# refusals
add_test(
    NAME verify.nodalIprBatch16
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nodal_ipr_batch16.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalHorizontal/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalFractured/case.dict)

# 5.469 (IPR): the HVOGEL combined PI/Vogel IPR (the vendor WellMdl's Vogel-
# composite form; src/1d/src/nodal.cpp parseIpR). 泡点以上 Darcy 线、泡点以下
# 过 (p_b, q_b) 且与线相切的 Vogel 抛物线, AOF = q_b + J p_b / 1.8 独立重推
# (1e-11);抛物线/直线两支工作点恒等式(1e-5)、p_b=p_res 退化为纯 Vogel 孪生
# (1e-11)、p_b->0 退化为线性 (1e-9)、p_res=34 p_b/9 处 AOF=1.2 q_b 闭式锚、
# 单调性与泡点连续恒等;bubblePressure 越界/非正、PI 非正、未知 form 词响亮拒收。
add_test(
    NAME verify.nodalHvogel
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nodal_hvogel.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalHvogel/case.dict)

# 5.281 extension (batch 17): the two-phase critical-flow choke family. The
# vendor's choke model holds the published Gilbert-family table verbatim.
# The checker recomputes every
# rate in Python from the field-unit form q_L = p_up s^n / (C GLR^m), asserts
# the SI->field conversions, the bore/GLR/pressure scaling (2^1.89, 2^0.546,
# linear), five golden anchors, and four loud refusals
add_test(
    NAME verify.twoPhaseChokes
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_phase_choke_batch17.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoPhaseChokes/case.dict)

# 5.281 extension (batch 17b): the API choke theories. The vendor's
# default discharge coefficients are 0.90/0.85/0.67, and the API11V2
# critical-ratio guard handles the k->1 limit.
# The checker re-derives the 879 and 8074 field constants
# from first principles, anchors Guo example 5.1 (12,743 Mscf/d, 0.5%),
# asserts the api14b gas arm equals the 5.281 SI nozzle mass flow (1e-9),
# the scaling and regime directions, and nine loud refusals
add_test(
    NAME verify.apiChokes
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_api_choke_batch17b.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/apiChokes/case.dict)

# 5.466 (CH): strict two-phase choke flow -- Perkins 1993 (SPE-20633-PA) and
# Sachdeva 1986 (SPE 15657-MS). Both are homogeneous, no-slip, frozen-flow
# models with an implicit critical pressure ratio (fixed point) and a mass rate
# priced from the upstream state AND the downstream pressure; the checker
# recomputes W/yc/n/rhoThroat independently from the public equations, anchors
# the x->1 gas arm to the 5.281 isentropic nozzle and the x->0 liquid arm to
# Bernoulli, checks yc monotonicity, the choked plateau, subcritical
# continuity and the area/pressure directions, and exercises the refusals.
add_test(
    NAME verify.strictChokes
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_strict_choke.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/strictChokes/case.dict)

# 5.281 family (batch 18): the Framo multiphase pump map. The vendor's
# pump model maps duty (FQ/DP/POW) on a GVF x FN grid; the reproducible
# mechanism is the bilinear table read with edge clamping and the gas-lock
# boundary. The checker recomputes every duty point independently.
add_test(
    NAME verify.multiphasePumpMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_multiphase_pump_map_batch18.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/multiphasePumpMap/case.dict)

add_executable(pvt_tests unit/pvtTests.cpp)
target_link_libraries(pvt_tests PRIVATE cf_pvt)
target_compile_definitions(pvt_tests PRIVATE
    CF_CASE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
add_test(NAME pvt.unit COMMAND pvt_tests)

# 5.189: the SRK cubic and the EOS-derived Joule-Thomson coefficient. The test
# anchors the EOS's own Zc, the ideal-gas limit, and cross-checks the analytic
# dZ/dT and mu = R T^2/(p c_p) dZ/dT against finite differences of the state
# function itself (pure and mixture).
add_executable(srk_tests unit/srkTests.cpp)
target_link_libraries(srk_tests PRIVATE cf_pvt)
add_test(NAME pvt.srkUnit COMMAND srk_tests)

add_executable(piso_tests unit/pisoTests.cpp)
target_link_libraries(piso_tests PRIVATE cf3d)
add_test(NAME piso.unit COMMAND piso_tests)

# 5.444 (M1): the rotating frame. A1 solid-body rotation (centrifugal is an
# exact gradient: U stays at rest, p - head is constant to solver tolerance)
# and A2 the rotating duct (Coriolis on a plug flow tilts the cross-channel
# dp/dy by exactly -2 omega U0, sign and factor), plus the zone refusals.
add_executable(mrf_tests unit/mrfTests.cpp)
target_link_libraries(mrf_tests PRIVATE cf3d)
add_test(NAME mrf.unit COMMAND mrf_tests)

# 5.665 (P1): the N-phase granular kernel's analytic closures (Gidaspow /
# Syamlal-O'Brien drag, KTGF g0 / solids pressure / viscosity / dissipation /
# algebraic granular temperature) re-derived independently to round-off.
add_executable(granular_closure_tests unit/granularClosureTests.cpp)
target_link_libraries(granular_closure_tests PRIVATE cf3d)
add_test(NAME granularClosure.unit COMMAND granular_closure_tests)

# 5.668 (PVT3D-VD): variable-density buoyancy departing Boussinesq. A synthetic
# provider with closed-form rho(T)=rhoRef(1-a dT-b dT^2): linear rho reproduces
# Boussinesq to round-off, nonlinear keeps the curvature, default unchanged, four
# loud refusals.
add_executable(energy_variable_density_tests unit/energyVariableDensityTests.cpp)
target_link_libraries(energy_variable_density_tests PRIVATE cf3d)
add_test(NAME energyVariableDensity.unit COMMAND energy_variable_density_tests)

# 5.669 (P1-LOWMACH): per-cell variable-property low-Mach energy equation and
# stratified-column p_rgh. Synthetic provider rho(T)/cp(T)/kappa(T) closed forms:
# A1/A5 twins against the scalar path, A2 flux continuity with kappa(T), A3
# closed-box enthalpy conservation, A4 inflow settles on T_in, B1/B3 head ==
# independent integral of the force, deviatoric at round-off, loud refusals.
add_executable(energy_lowmach_tests unit/energyLowMachTests.cpp)
target_link_libraries(energy_lowmach_tests PRIVATE cf3d)
add_test(NAME energyLowMach.unit COMMAND energy_lowmach_tests)

# 5.665 (P1): the integrated N-phase granular witness -- an equal-density
# three-phase plug flow (fluid + sand + proppant) preserves the plug, conserves
# each phase mass, keeps sum=1 and closes continuity; the KTGF ledger and the
# Syamlal/Gidaspow drag are re-derived; a two-phase Gidaspow variant and seven
# loud refusals are probed.
add_test(
    NAME verify.granularBed
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_granular_bed.py
        $<TARGET_FILE:chflow-3d-granular>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/granularBed/case.dict)
set_tests_properties(verify.granularBed PROPERTIES TIMEOUT 300)

# 5.445: the total-pressure boundary. The refusals (zero direction, a partner
# on another mesh, a partner never handed over) and the Bernoulli face value
# itself -- sqrt(2 (p0 - p)) along the direction with the backflow clamp, and
# p0 - |U|^2/2 on the pressure side, each read live from the partner.
add_executable(total_pressure_tests unit/totalPressureTests.cpp)
target_link_libraries(total_pressure_tests PRIVATE cf3d)
add_test(NAME totalPressure.unit COMMAND total_pressure_tests)

# 5.445 (part 3): the patch-level rotational cyclic. Taylor-Couette on a 90
# degree sector with the cuts joined by the turn against the full ring built
# from four rotated copies: the profiles must agree to the solver tolerance
# (rotation-equivariant operators on a rotation-symmetric mesh), the cut flux
# must close, and every pairing that is not a rigid bijection is refused.
add_executable(cyclic_tests unit/cyclicTests.cpp)
target_link_libraries(cyclic_tests PRIVATE cf3d)
add_test(NAME cyclic.unit COMMAND cyclic_tests)

# 5.446 (increment 4): the ALE relative flux inside SIMPLE/PISO. The uniform
# flow on a rigidly translating mesh is a round-off fixed point (and the plain
# twin's flux differs by exactly U_m.Sf), the piston cavity matches A*L(t)
# with a GCL-exact motion and a flat pressure (the no-closure twin ramps), and
# uniform expansion shows the first-order-in-dt GCL truncation. Plus the
# refusals: wrong-length fields, volume change without mesh velocity, BDF2 on
# a deforming mesh, total-pressure and cyclic boundaries under ALE.
add_executable(ale_solver_tests unit/aleSolverTests.cpp)
target_link_libraries(ale_solver_tests PRIVATE cf3d)
add_test(NAME aleSolver.unit COMMAND ale_solver_tests)

# 5.447 (increment 5): the Peng-Robinson EOS and the gamma-free HLLC. The
# library is graded against the test's own PR arithmetic (published constants),
# the sound speed additionally against an RK4-integrated isentrope, the ideal
# limit against the closed ideal forms, and hllcAcoustic against the standing
# hllc on ideal states. Plus the loud refusals.
add_executable(real_gas_tests unit/realGasTests.cpp)
target_link_libraries(real_gas_tests PRIVATE cf3d cf_pvt)
target_include_directories(real_gas_tests PRIVATE ${CMAKE_SOURCE_DIR}/src/3d/apps)
add_test(NAME realGas.unit COMMAND real_gas_tests)

# 5.447 (increment 5): the CO2 shock tube on the Peng-Robinson arm. The
# checker re-derives the exact real-gas Riemann solution with its own PR
# arithmetic (isentrope-integrated rarefaction, Rankine-Hugoniot shock), holds
# mass/energy exact and p,rho positive, meets the ideal-gas arm at a
# thousandfold-deeper driver, and checks the loud refusals.
add_test(
    NAME verify.realGasShockTube
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_realgas.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/realGasShockTube/case.dict)
set_tests_properties(verify.realGasShockTube PROPERTIES TIMEOUT 600)

# 5.554 (REALTRANS): multi-component PR real gas (declared composition, kij,
# per-component cp and Mathias-Copeman/Twu alpha arms) with temperature/
# pressure-dependent transport (LBC mu + Prandtl/Eucken/modified-Eucken/
# Stiel-Thodos kappa on per-cell kernels) and the pvt::phFlash (p, h) probe.
# The checker restates the mixture with its own PR arithmetic and finite-
# difference-checks the closed-form alpha second derivative, grades every VTU
# cell's T/c/mu/kappa, holds conservation exact, proves the gated EOS-only twin
# is inviscid with no new fields, exercises pure alpha arms on both MC
# branches, verifies the phFlash probe against its own enthalpy bisection, and
# checks the refusal list.
add_test(
    NAME verify.realGasTransport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_real_gas_transport.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/realGasTransport/case.dict)
set_tests_properties(verify.realGasTransport PROPERTIES TIMEOUT 600)

# 5.445: the total-pressure inlet end to end. A free-slip channel with p0 on
# the inlet and p = 0 on the outlet has the exact plug-flow answer mdot =
# A sqrt(2 p0); the arms witness its value, its sqrt scaling, the backflow
# clamp (outlet above p0: rest, no NaN) and the app's refusals.
add_test(
    NAME verify.totalPressureInlet
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_total_pressure.py
        $<TARGET_FILE:chflow-piso-foam>)
set_tests_properties(verify.totalPressureInlet PROPERTIES TIMEOUT 600)

# 5.445: the characteristic open boundary of the compressible app. A uniform
# subsonic state with its own far field is frozen to machine precision; a Sod
# diaphragm between open ends drains and rests at the far field while the wall
# twin conserves mass and keeps the trapped wave; the refusals.
add_test(
    NAME verify.compressibleCharacteristic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_characteristic.py
        $<TARGET_FILE:chflow-3d-compressible>)
set_tests_properties(verify.compressibleCharacteristic PROPERTIES TIMEOUT 600)

add_executable(gmsh_mesh_tests unit/gmshMeshTests.cpp)
target_link_libraries(gmsh_mesh_tests PRIVATE cf3d)
target_compile_definitions(gmsh_mesh_tests PRIVATE
    CF_MESH_DIR="${CMAKE_CURRENT_SOURCE_DIR}/meshes")
add_test(NAME gmshMesh.unit COMMAND gmsh_mesh_tests)

add_executable(turbulence_tests unit/turbulenceTests.cpp)
target_link_libraries(turbulence_tests PRIVATE cf3d)
add_test(NAME turbulence.unit COMMAND turbulence_tests)

# Corrected Gauss face-value skew correction and the opt-in leastSquares
# alternative: production interpolation on skewed tets, exact degeneration on hexes
add_executable(gradient_tests unit/gradientTests.cpp)
target_link_libraries(gradient_tests PRIVATE cf3d)
target_compile_definitions(gradient_tests PRIVATE
    CF_MESH_DIR="${CMAKE_CURRENT_SOURCE_DIR}/meshes")
add_test(NAME gradient.leastSquares COMMAND gradient_tests)

add_executable(vof_tests unit/vofTests.cpp)
target_link_libraries(vof_tests PRIVATE cf3d)
add_test(NAME vof.unit COMMAND vof_tests)

add_executable(plic_tests unit/plicTests.cpp)
target_link_libraries(plic_tests PRIVATE cf3d)
target_compile_definitions(plic_tests PRIVATE
    CF_MESH_DIR="${CMAKE_CURRENT_SOURCE_DIR}/meshes")
add_test(NAME plic.unit COMMAND plic_tests)

# the partitioned 1D<->3D interface loop against analytic partner models: the
# linear case must need one coefficient refresh, the nonlinear one must land on
# the exact root of dp(Q) = dp_network(Q), and every number a caller reads must
# describe one state (rate the partner was asked for == rate reported)
add_executable(coupling_tests unit/couplingTests.cpp)
target_link_libraries(coupling_tests PRIVATE cfcoupling)
add_test(NAME coupling.unit COMMAND coupling_tests)

# ---- analytic verification cases ----
add_test(
    NAME verify.advectionDiffusion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_scalar_profile.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/advectionDiffusion/case.dict
        advection 5e-2)

# 5.427 (T30): second-order limited (TVD) convection family on the implicit Gauss div,
# as a bounded deferred correction. Proves the two-point default is bit-identical, the
# limiter family reaches ~2nd order with no overshoot, and an unknown scheme is refused.
add_test(
    NAME verify.limitedScheme
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_limitedScheme.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/advectionDiffusion/case.dict)
set_tests_properties(verify.limitedScheme PROPERTIES TIMEOUT 300)

# 5.667 (P2): Crank-Nicolson theta-method time order on the scalar transport app.
# dt/2 ladder on a closed-box cosine mode: offCentering 0.5 ~2nd order, 0 ~1st,
# Richardson limits agree, CN closer to analytic at the same dt, five refusals.
add_test(
    NAME verify.crankNicolson
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_crank_nicolson.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/crankNicolson/case.dict)
set_tests_properties(verify.crankNicolson PROPERTIES TIMEOUT 300)

add_test(
    NAME verify.pureDiffusion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_scalar_profile.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pureDiffusion/case.dict
        linearZ 1e-8)

add_test(
    NAME verify.gmshDiffusion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_scalar_profile.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/gmshDiffusion/case.dict
        linearZ 1e-10 out_gmsh_poisson.vtu)

add_test(
    NAME verify.poiseuille
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_poiseuille.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleChannel/case.dict)

# D8 increment 2: one-way Lagrangian spheres in a solved duct. The checker
# rebuilds Schiller-Naumann drag, the explicit-Euler update and the carrier
# checksum from the case dict; no particle writes back to the flow.
add_test(
    NAME verify.dpmChannel
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_channel.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmChannel/case.dict)

# 5.663 (P1): spray injection. Opt-in per-stream `sizeDistribution{ rosinRammler;
# meanDiameter; spread; minDiameter; maxDiameter; }` samples each particle's
# diameter by the deterministic stratified inverse Rosin-Rammler CDF, and
# `coneAngle` (full apex, deg) spreads the launch direction over a cone by a
# golden-ratio spiral at preserved speed. Multi-stream injection already existed.
# The checker re-derives every diameter and launch direction per particle, proves
# the no-upgrade stream is bit-identical, witnesses three streams / contiguous
# ids, and probes seven loud refusals.
add_test(
    NAME verify.dpmSpray
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_spray.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmSpray/case.dict)

# D8 increment 3: the same particles now give their drag impulse back to the
# steady carrier. The checker rebuilds the total impulse from the printed end
# states and the per-cell acceleration from the case geometry, and requires an
# explicit `twoWay no` twin to be byte-identical to the one-way case.
add_test(
    NAME verify.dpmTwoWay
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_two_way.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmTwoWay/case.dict)

# 5.500: Ranz-Marshall particle heat transfer and heat-limited droplet
# evaporation. The checker re-derives every printed sample from the case
# constants (Tg gradient, Pr, Nu, h, Qdot, mDot, diameter from mass), steps the
# mass/T recurrences, needs an exact exponential heating twin and a
# heatTransfer-free legacy twin with no `dpm heat` logs; malformed blocks fail.
add_test(
    NAME verify.dpmHeat
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_heat.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmHeat/case.dict)

# 5.585 (DPMSPECIES): multi-component DPM evaporation.  Constant relative
# volatility split Z_i = Y_i alpha_i/sum(Y_j alpha_j), L_mix = sum Z_i L_i,
# heat-limited mDot, capped redistribution when one species runs out;
# full-exhaustion, equal-volatility and single-component twins plus refusals.
add_test(
    NAME verify.dpmSpecies
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_species.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmSpecies/case.dict)


# 5.501 (S1): transient sliding mesh -- rotating annular rotor zone moving
# rigidly, GCL after each turn, azimuthal-overlap interface weights and
# conservative scalar transfer, plus refusal of malformed zone declarations.
add_test(
    NAME verify.slidingMesh
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_sliding_mesh.py
        $<TARGET_FILE:chflow-3d-sliding-mesh>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/slidingMesh/case.dict)

# 5.590 (PATCHMAP): exact area-overlap mapping between two planar patches.
# The checker clips projected quads independently, rebuilds both directional
# maps, checks partition of unity/integral conservation and 11 refusals.
add_test(
    NAME verify.patchMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_patch_map.py
        $<TARGET_FILE:chflow-3d-patch-map>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/patchMap/case.dict)

add_test(
    NAME verify.stlRepair
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_stl_repair.py
        $<TARGET_FILE:chflow-3d-stl-repair>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/stlRepair/case.dict)

# 5.670 (BRAPSTEP): planar-facet STEP B-rep import -> triangulated ASCII STL.
# Fixtures with closed-form answers: unit cube, translated box, concave L-prism
# (ear-clipped hexagon caps), flipped PLANE convention; their STL output is fed
# to chflow-3d-stl-repair and must come out closed/watertight with the same
# volume; 12 unsupported/malformed inputs are refused loudly.
add_test(
    NAME verify.brepImport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_brep_import.py
        $<TARGET_FILE:chflow-3d-brep-import>
        $<TARGET_FILE:chflow-3d-stl-repair>)

# 5.735 (CASREAD): Fluent legacy ASCII .cas grid reader skeleton. Generated
# structured hex grids replay every report line from the generator's own
# corner bookkeeping; covers lower-case hex, multi-zone nodes, mixed
# face-type zones, quoted/parenthesised comments, the forward-compatible
# skip contract, three-run byte determinism and 20 loud refusals.
add_test(
    NAME verify.fluentCasReader
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fluent_cas_reader.py
        $<TARGET_FILE:chflow-3d-fluent-cas>)
set_tests_properties(verify.fluentCasReader PROPERTIES TIMEOUT 120)

# 5.739 (CASMESH): the Fluent .cas -> polyMesh build. Generated structured
# hex grids replay every polyMesh summary line from the checker's own
# corner bookkeeping (counts, exact volume, patch name/type/start/size,
# cell regions); covers the interior (c0, c1) swap-and-reverse contract,
# degenerate slabs, the single-cell grid, the committed hex2cells fixture,
# three-run byte determinism and 7 loud refusals.
add_test(
    NAME verify.fluentCasMesh
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fluent_cas_mesh.py
        $<TARGET_FILE:chflow-3d-fluent-cas>)
set_tests_properties(verify.fluentCasMesh PROPERTIES TIMEOUT 120)

# 5.736 (TFVALVE): the two-fluid pipe valve. The laminar Wallis-slip-0
# anchor replays every frame in closed form from the checker's own
# implicit-Euler step of I du/dt + K u + kv rho |u|u/2 = dp; covers the
# shutIn/startup aliases (byte-identical to the raw keys), the
# multi-segment event table, close-then-reopen against the no-valve
# steady state, the network span valve and 13 loud refusals.
add_test(
    NAME verify.twoFluidValve
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_valve.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidValve)
set_tests_properties(verify.twoFluidValve PROPERTIES TIMEOUT 120)

add_test(
    NAME verify.sparseDirect
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_sparse_direct.py
        $<TARGET_FILE:chflow-3d-sparse-direct>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/sparseDirect/case.dict)

add_test(
    NAME verify.geometricMultigrid
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_geometric_multigrid.py
        $<TARGET_FILE:chflow-3d-geometric-multigrid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/geometricMultigrid/case.dict)

add_test(
    NAME verify.demContact
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dem_contact.py
        $<TARGET_FILE:chflow-3d-dem>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/demContact/case.dict)

add_test(
    NAME verify.dpmPopulation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_population.py
        $<TARGET_FILE:chflow-3d-dpm-pop>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmPopulation/case.dict)

add_test(
    NAME verify.dpmTab
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_tab.py
        $<TARGET_FILE:chflow-3d-dpm-tab>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmTab/case.dict)

# 5.501 (S2): overset hole cutting (background box hole) and fringe trilinear
# donor interpolation of a rotating annular component; linear field exact,
# quadratic field matches the trilinear prediction with nonzero exact error.
add_test(
    NAME verify.overset
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_overset.py
        $<TARGET_FILE:chflow-3d-overset>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/overset/case.dict)

# 5.501 (S3): two-way partitioned elastic-wall FSI -- steady incompressible
# channel flow coupled to a clamped Euler-Bernoulli wall via mesh morphing;
# the checker rebuilds the nodal load, solves the beam and verifies volume
# change, convergence history and a stiff-wall twin.
add_test(
    NAME verify.fsi
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fsi.py
        $<TARGET_FILE:chflow-3d-fsi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fsi/case.dict)

# 5.502 (SURFDEEP): surface-facility point elements -- multi-stage compressor
# with interstage cooling, anti-surge recycle control, turboexpander, fired
# heater, UA-rated cooler and three-phase separator sizing rating. The
# checker re-derives every printed line from the case declarations alone
# (including the Standing/VB/DAK flash and circular-segment geometry for the
# three-phase vessel) and pins every out-of-envelope refusal.
add_test(
    NAME verify.surfaceFacilities
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_surface_facilities.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/surfaceFacilities/case.dict)

# 5.503 (TEMARATE): TEMA E-shell shell-and-tube heat exchanger rating --
# tube-side Gnielinski + Colebrook, shell-side Kern (equivalent diameter by
# layout, cross-flow area, film coefficient and pressure drop), wall and
# fouling resistances on the outer area, TEMA 1-shell-pass F_T correction and
# the bracketed LMTD duty root. The checker re-derives every printed value
# from the case geometry/streams and pins every out-of-envelope refusal.
add_test(
    NAME verify.temaExchanger
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_tema_exchanger.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/temaExchanger/case.dict)

# 5.504 (ESPADV): advanced ESP point-element arms, all opt-in on the 5.279
# BEP-anchored curve: rotary gas separator at the intake, ANSI/HI 9.6.7
# viscosity correction (B parameter, C_Q / C_H / C_eta, B>40 refusal, B<=1
# identity), and the motor-cable electro-thermal check (motor input, line
# current, temperature-dependent copper loss, steady-state conductor and
# motor temperatures against limits, thermal-runaway refusal). The checker
# re-derives every printed key from the case declarations alone and pins
# the byte-identical baseline and every malformed declaration.
add_test(
    NAME verify.espAdvanced
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_esp_advanced.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/espAdvanced/case.dict)

# 5.505 (ESPTRANS): advanced ESP transient lifting on the 5.457 law-affinity
# rotor -- rotary gas separator feeding the stages and the gas-lock latch,
# ANSI/HI 9.6.7 viscosity derating solved by the bracketed bisection on the
# system curve, and lumped conductor/motor temperatures integrated in one
# three-state RK4 with temperature-dependent copper loss. The checker
# re-integrates every arm in Python from the deck and compares all frames,
# pins the separator preventing the trip, the derating direction, the
# thermal identities/OVER flag, and refuses malformed declarations.
add_test(
    NAME verify.espTransient
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_esp_transient.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/espTransient/case.dict)

# D8 increment 4: steady P1 radiative transfer in a grey participating slab.
# The checker rebuilds the double-exponential closed form, the black-wall
# G=4sigmaT^4 condition, the exact discrete energy balance and the flux/source
# laws from the case constants alone; four refusals must be loud.
add_test(
    NAME verify.radiationP1Slab
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_p1_slab.py
        $<TARGET_FILE:chflow-3d-p1>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/radiationP1Slab/case.dict)

# 5.687 (P2): non-grey spectral P1 -- two bands, each the closed-form 1D P1 slab
# scaled by its blackbody fraction, summed and checked with band-fraction refusals.
add_test(
    NAME verify.radiationP1Spectral
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_p1_spectral.py
        $<TARGET_FILE:chflow-3d-p1>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/radiationP1Spectral/case.dict)

# D8 increment 5: steady species transport with one-step Arrhenius chemistry.
# Checker rebuilds k(T) with its own math.exp, the sinh closed form of the
# pinned-oxidiser fuel equation, the rate law and the sharp fuel balance.
add_test(
    NAME verify.combustionFixedOxidiser
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_combustion.py
        $<TARGET_FILE:chflow-3d-combustion>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/combustionFixedOxidiser/case.dict)

# 5.589 (COMBTEMP): steady combustion coupled to energy transport. Per-cell
# k(T), rate and source are replayed from printed T/Yf, both 5-point steady
# residuals are checked, and the zero-heat/legacy twins plus 10 refusals pinned.
add_test(
    NAME verify.combustionThermal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_combustion_thermal.py
        $<TARGET_FILE:chflow-3d-combustion>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/combustionThermal/case.dict)

# 5.662 (P1): field-level thermal-NO post-processing. An opt-in `nox{}`
# integrates the quasi-steady extended Zeldovich kernel (the SAME analytic
# formula as the chflow-3d-nox point app, shared NoxKernel.h) cell by cell over
# the SOLVED combustion temperature field, with a declared radical pool and
# residence time. The checker re-derives every cell's NO from the printed T with
# an independent math.exp, rebuilds NOMax/NOMean/NOIntegral from the mesh,
# cross-checks the hottest cell against the point kernel, proves the nox-free
# twin is bit-identical on the combustion lines, and probes five loud refusals.
add_test(
    NAME verify.combustionNox
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_combustion_nox.py
        $<TARGET_FILE:chflow-3d-combustion>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/combustionNox/case.dict
        $<TARGET_FILE:chflow-3d-nox>)

# D8 increment 6: two-node QMOM for constant-kernel coagulation. Checker
# replays the Smoluchowski moment ODEs, checks the closed form, verifies the
# two-node quadrature reproduces all four moments and mass is conserved.
add_test(
    NAME verify.qmomCoagulation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_qmom.py
        $<TARGET_FILE:chflow-3d-qmom>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/qmomCoagulation/case.dict)

# D8 increment 7: two-region conjugate heat transfer. Checker rebuilds the
# 1D two-layer series-resistance closed form (interface T, flux, both linear
# profiles) and requires flux continuity across the coupled interface.
add_test(
    NAME verify.chtTwoLayer
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_cht.py
        $<TARGET_FILE:chflow-3d-cht>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/chtTwoLayer/case.dict)

# D8 increment 8: moving-mesh geometry (polyMesh::movePoints) and the
# Geometric Conservation Law. Checker verifies rigid-translation GCL at
# roundoff, the expansion volume law, and first-order GCL error vs dt.
add_test(
    NAME verify.aleMovingMesh
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_ale.py
        $<TARGET_FILE:chflow-3d-ale>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/aleTranslation/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/aleExpansion/case.dict)

add_test(
    NAME verify.startedChannel
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_piso.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/startedChannel/case.dict)

add_test(
    NAME verify.turbulentChannel
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_turbulent_channel.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/turbulentChannel/case.dict)

# the same friction physics through the steady coupling; the case carries both a
# simple{} and a piso{} block and each app reads its own
add_test(
    NAME verify.turbulentChannelSimple
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_turbulent_channel.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/turbulentChannel/case.dict)

# the thermal wall function, on the same force-driven column with 310 K / 300 K
# walls: the checker restates the discrete conduction problem (harmonic
# diffusivity inside, the two-branch T+ law at the walls) in Python and compares
# the field and the reported fluxes against it, for both turbulence models
add_test(
    NAME verify.thermalWallChannel
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_thermal_wall.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/thermalWallChannel/case.dict)

add_test(
    NAME verify.vofTranslation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofTranslation/case.dict)

# the interface geometry the transport has to preserve: solid rotation is rigid,
# so the droplet keeps its radius, its centre turns at omega, and its interface
# keeps reading -1/R
add_test(
    NAME verify.vofRotation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofRotation/case.dict)

add_test(
    NAME verify.vofDroplet
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofDroplet/case.dict)

# the same droplet, cell-sharp, with the surface force reading its curvature from
# the reconstructed planes: the jump the pressure solves to is still sigma/(rho R),
# on a field whose own slope cannot say what the curvature is
add_test(
    NAME verify.vofDropletPlic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofDropletPlic/case.dict)

# README M6 / A11 (5.120): per-cell Weinaug-Katz surface tension. The case
# declares a pressure field; the app computes WK sigma at each cell from the
# real cf_pvt library and feeds a per-cell sigma field to the CSF force. The
# checker independently recomputes sigma(p_cell), checks the cell-wise force,
# the scalar twin (zero declaration) and the refusal gates.
add_test(
    NAME verify.vofSigmaField
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_sigma_field.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofSigmaField/case.dict)

# 5.481 (PVTMP): unified PVT prices the 3D multiphase apps' phase properties.
# A case-level properties{} block flashes the feed once and feeds both phases
# to VOF (sigma via Weinaug-Katz, rhoL, nuL = muL/rhoL) and Euler-Euler
# (rhoG=rhoV, rhoL, muG=muV, muL). The checker re-derives the state in pure
# Python (PR flash + LBC residual viscosity + WK), repeats chflow-pvt, replays
# the drag and Schiller-Naumann arms in closed form with the independent
# numbers, compares typed twins, and covers 28 loud refusals.
add_test(
    NAME verify.multiphasePvtProperties
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_multiphase_pvt_properties.py
        $<TARGET_FILE:chflow-vof>
        $<TARGET_FILE:chflow-3d-euler-euler>
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofPvtDroplet/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerPvt/case.dict)
set_tests_properties(verify.multiphasePvtProperties PROPERTIES TIMEOUT 300)

# 5.482 (VARDEN): variable-density 3D momentum coupled to a real-gas EOS.
# `piso{ variableDensity yes; }` re-prices rho from the absolute pressure
# field [Pa] every step through the provider's IDensityFromPressure hook,
# solves the mass-based momentum and mass-flux pressure projection with the
# d(rho)/dp storage diagonal, and writes rho/mu. The checker re-derives the
# methane channel in pure Python (PR76 + LBC + central-difference slope),
# pins the one-step EOS lag with a 4/5-step pair, proves the constant-density
# twin is the kinematic step scaled by rho (U bit-identical), and covers the
# 16 loud refusals of unsupported options.
add_test(
    NAME verify.vardenEos3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_varden_eos3d.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dVardenEos/case.dict)
set_tests_properties(verify.vardenEos3d PROPERTIES TIMEOUT 300)

# the two-way loop: the solved flux carries alpha and the force is rebuilt from
# the shape it leaves, so an ellipse oscillates about the circle; the crossing
# clock decides the density-matched Lamb period against the free-drop one
add_test(
    NAME verify.vofOscillating
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofOscillating/case.dict)

# 5.232: the 3D Euler-Euler (two-fluid) kernel. The checker derives the
# uniform / drag / buoyancy-slip / Schiller-Naumann arms from the case in its
# tmp directory and re-derives every one in closed form: the implicit drag
# pair per step (tau_k = alpha_k rho_k / K) with the mixture-momentum
# invariant, the terminal slip alphaG alphaL drho g / K with the hydrostatic
# dp/dz, alpha bounded and phase masses conserved every frame, and the
# loader refusals.
add_test(
    NAME verify.eulerEuler3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEuler/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEuler3d_tmp)

# the same droplet cell-sharp, with the interface reconstructed as a plane in every
# band cell: the band, the fraction each plane reads back, the area of a one-cell
# band and the volume of the exact filling all have closed forms
add_test(
    NAME verify.vofPlic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofPlic/case.dict)

# the same droplet carried by its own planes instead of by a flux of alpha: the
# phase volume is conserved by construction, the front stays one cell thick over a
# full turn, and the field is compared cell by cell with the analytic rotated disk
add_test(
    NAME verify.vofZalesak
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofZalesak/case.dict)

# the same turn and the same planes, with each cell's plane found by the least-squares
# fit of its neighbourhood: the direction converges with the mesh, and the turn leaves a
# narrower band, a shorter interface and a shape nearer the disk than the cell-local one
add_test(
    NAME verify.vofFit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofFit/case.dict)

# 5.499 (VOFPHASE/VOFANGLE/VOFFILM): opt-in VOF phase change (interfacial
# evaporation/condensation heat transfer and wall-flux boiling), wall contact
# angle normal condition and standalone laminar wall film. The checker
# re-derives every arm in pure Python from the cases and the written .vtu
# (per-cell clamped rates/updates, discrete curvature from the written normals,
# conservative film sweep, shear twin, legacy twins and loud refusals).
add_test(
    NAME verify.vofPhaseChange
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_phase.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofPhaseEvap/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofPhaseBoil/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofContactAngle/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofFilm/case.dict)

# 5.576 (VOFNUC): Hsu active-cavity nucleate boiling on a saturated wall.
# The checker re-derives the Hsu band, Fritz departure diameter, Zuber
# frequency and wall heat flux in Python, then holds the wall mDot/alpha update,
# log bookkeeping, site-density/contact-angle/superheat twins, inactive-cavity
# and negative-discriminant zero-flux arms, the legacy prescribed-heatFlux twin
# and 14 loud refusals.
add_test(
    NAME verify.vofNucleation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_nucleation.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofPhaseNucleation/case.dict)

# density-based Euler, first increment: the Sod shock tube on the polyhedral
# kernel. The checker re-runs the HLLC recursion cell by cell (1e-9), holds the
# mass/energy totals and the wall-impulse momentum balance exact, and compares
# the plateaus with the exact Riemann solution whose star state it solves itself
add_test(
    NAME verify.sodShockTube
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_euler.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/sodShockTube/case.dict)

# 5.423 (T26): second-order time (SSP-RK2), opt-in `time{ scheme euler|rk2 }`.
# Holds `scheme euler` byte-identical to the standing Sod run, mass/energy exact
# conservation for both arms, a clean 1st-vs-2nd order temporal signal on a weak
# acoustic tube, and refusal of an unimplemented scheme.
add_test(
    NAME verify.compressibleRk2
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_rk2.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/sodShockTube/case.dict)
# the four-arm checker measured 438 s serial (2026-12-11); 600 s did not hold
# under the -j8 gate's load
set_tests_properties(verify.compressibleRk2 PROPERTIES TIMEOUT 1200)

# 5.416 (W4): second-order reconstruction on the same density-based kernel. The
# first-order arm is held bit-identical to the standing Sod run, and the MUSCL
# arm is graded against the exact Riemann solution: conservation and positivity
# inherited from the two-cell clamp, a strictly smaller whole-field L1 on the
# same mesh, a higher observed order under mesh doubling, the whole limiter
# family, and two loud refusals.
add_test(
    NAME verify.compressibleMuscl
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_muscl.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/sodShockTube/case.dict)
set_tests_properties(verify.compressibleMuscl PROPERTIES TIMEOUT 900)

# 5.479 (IMP3D): implicit backward Euler on the density-based compressible
# kernel, opt-in `time{ scheme backwardEuler; }` + `implicit{ ... }`. The
# checker holds the explicit arms refusing the case dt (face CFL ~4.73), the
# implicit arm converging at that dt with mass/energy/momentum conservation
# exact, tolerances and the maxCfl guard behaving as pure convergence controls,
# first-order temporal convergence against an explicit reference, and the same
# implicit solve on the Peng-Robinson EOS priced independently in Python.
add_test(
    NAME verify.compressibleImplicit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_implicit.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitSod/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitPr/case.dict)
set_tests_properties(verify.compressibleImplicit PROPERTIES TIMEOUT 600)

# 5.486 (IMPOPEN): characteristic open boundaries in the implicit compressible
# arm (the 5.479 wall-only restriction lifted). Uniform subsonic and
# supersonic fixed points through the Riemann-invariant ghost at CFL > 1, the
# open-end Sod tube draining with first-order temporal convergence against an
# explicit reference, the wall twin conserving mass, and the refusals (explicit
# CFL guard, real-gas + characteristic invariant gate).
add_test(
    NAME verify.compressibleImplicitOpen
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_implicit_open.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitOpen/caseUniform.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitOpen/caseSod.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitOpen/caseSupersonic.dict)
set_tests_properties(verify.compressibleImplicitOpen PROPERTIES TIMEOUT 300)

# 5.488 (IMPPC): opt-in LU-SGS block preconditioner for the 3D implicit
# compressible Newton-GMRES arm (`implicit { preconditioner lusgs; }`). The
# checker holds the diagonal default byte-identical to the key-absent run,
# the lusgs arm reaching the same backward-Euler fixed point as diagonal on
# open Sod / wall Sod / Peng-Robinson decks with fewer GMRES iterations, and
# the parse/failure refusals.
add_test(
    NAME verify.compressibleImplicitPrecond
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_implicit_precond.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitPrecond/caseOpen.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitPrecond/caseWall.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitPrecond/casePr.dict)
set_tests_properties(verify.compressibleImplicitPrecond PROPERTIES TIMEOUT 300)

# 5.553 (STEADY): opt-in pseudo-time steady acceleration (`steady{}` with
# local/global time steps and an adaptive CFL schedule) plus the quasi-1D
# nozzle area table (`nozzle{}`) on the density-based compressible arm. The
# checker re-derives the isentropic area-Mach solution, choked mass flow and
# total pressure in Python, and holds: transonic nozzle convergence and throat
# crossing, same fixed point for local vs global time stepping at fewer
# local iterations, adaptive CFL converging where fixed cfl0 stalls inside
# the same maxIter cap, first-order halving under 40 -> 80 cell refinement,
# steady + LU-SGS agreeing with diagonal, the legacy implicit Sod deck
# untouched, and the steady/nozzle refusal list.
add_test(
    NAME verify.compressibleTransonic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_transonic.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleSteady/caseNozzle.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleImplicitSod/case.dict)
set_tests_properties(verify.compressibleTransonic PROPERTIES TIMEOUT 600)

# 5.480 (PVT3D): unified PVT prices the 3D energy equation. The momentum
# liveFlash provider's thermo{} block supplies rho/cp/kappa/beta from the same
# cf_pvt TP flash; the checker pins the state against chflow-pvt and an
# independent analytic PR mixture derivation, the offline/typed-twin and online
# wiring, the steady SIMPLE path against Tw + S L^2/(8 kappa), the Eucken
# closure, and 20 loud refusals.
add_test(
    NAME verify.pvtEnergy3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_energy3d.py
        $<TARGET_FILE:chflow-piso-foam>
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtEnergyTransient/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtEnergySteady/case.dict
        ${CMAKE_SOURCE_DIR})
set_tests_properties(verify.pvtEnergy3d PROPERTIES TIMEOUT 420)

# Compressible Navier-Stokes (5.129): opt-in Newtonian viscous stress (Stokes)
# and Fourier heat flux on the HLLC kernel. The checker holds mass/momentum
# conservation exact, re-derives T=p/(rho R) and c=sqrt(gamma p/rho) from the
# VTU fields, proves dissipation grows with mu and kappa, confirms the gated
# Euler twin has no new fields, and checks four loud refusals. The standing
# check_euler.py bit-mirror guards the zero-declaration path.
add_test(
    NAME verify.compressibleNs
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_ns.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleNsSod/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/sodShockTube/case.dict)

# MUSCL limited reconstruction (5.130): the checker re-derives the analytical
# profiles and the limiter functions independently (not copied from the C++),
# checks every face value against the closed form, proves the linear field is
# reproduced exactly and the sine case converges at second order, and uses an
# unconstrained-extrapolation probe to show the step case stays TVD.
add_test(
    NAME verify.reconstructionLinear
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_reconstruction.py
        $<TARGET_FILE:chflow-reconstruction>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/reconstructionLinear/case.dict)
add_test(
    NAME verify.reconstructionSine
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_reconstruction.py
        $<TARGET_FILE:chflow-reconstruction>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/reconstructionSine/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/reconstructionSineFine/case.dict)
add_test(
    NAME verify.reconstructionStep
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_reconstruction.py
        $<TARGET_FILE:chflow-reconstruction>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/reconstructionStep/case.dict)

# 3D domain decomposition, first increment: the partition, the halo exchange and
# the global reductions, verified with no MPI in sight. The checker re-derives
# the coordinate-median ordering and every domain's halo/face classes from the
# mesh geometry in the .vtu, holds the assembled gradient and net out-flux to the
# serial operators exactly, and requires the written fields to be identical for
# 1, 2, 3, 5, 7, 8 and 16 domains (hex) and 1, 3, 7 and 13 (tets).
add_test(
    NAME verify.parallelDecomposition
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_parallel.py
        $<TARGET_FILE:chflow-3d-parallel>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/parallelDecomposition/case.dict)

add_test(
    NAME verify.parallelDecompositionTet
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_parallel.py
        $<TARGET_FILE:chflow-3d-parallel>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/parallelDecomposition/caseTet.dict)

# 3D energy equation. The three conduction cases have no flow at all, so they
# isolate the diffusion operator, the temperature conditions (fixedValue,
# heatFlux, adiabatic) and the heat-balance report; the decay case runs the same
# physics through the transient coupling against a discrete eigenmode; the rest
# case is the Boussinesq force a uniform temperature offset implies, and the
# channel case is where convection, wall flux and the continuity flux have to
# agree - its Nusselt number is the number the kernel is not given.
add_test(
    NAME verify.energyConductionFixed
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyConductionFixed/case.dict
        fixed)

add_test(
    NAME verify.energyConductionFlux
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyConductionFlux/case.dict
        flux)

add_test(
    NAME verify.energyConductionSource
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyConductionSource/case.dict
        source)

add_test(
    NAME verify.energyDecay
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyDecay/case.dict
        decay)

# 5.711 (K3): Crank-Nicolson theta split on the energy equation via
# ddtExceptions { T CrankNicolson; } + energy { cnTheta; }
add_test(
    NAME verify.energyCrankNicolson
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy_cn.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyDecay/case.dict)

add_test(
    NAME verify.energyBuoyantRest
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyBuoyantRest/case.dict
        rest)

# closed box + uniform gravity: the patch-uniform p BCs cannot hold the linear
# hydrostatic field (the same box without pRgh creeps to uMax 1.83 m/s and
# grows); p_rgh absorbs the force exactly and the box stays at rest
add_test(
    NAME verify.pRghClosedBox
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_prgh.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/closedBoxGravity/case.dict)

# 5.669 (P1-LOWMACH): energy pRgh on a stratified column. The head is carried
# outside the solved pressure: p_rgh is flat, the column is at rest and
# p = p_rgh + pHead is the analytic hydrostatic deviation profile. The checker
# also runs the same case without the pRgh line: it stalls NOT converged with a
# spurious circulation |U| ~ 9e-4 and a structured pressure.
add_test(
    NAME verify.energyStratifiedColumn
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy_stratified.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyStratifiedColumn/case.dict)

add_test(
    NAME verify.energyChannelFlux
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_energy.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/energyChannelFlux/case.dict
        channel)

add_test(
    NAME verify.steadyNetwork
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetwork/case.dict)

# 5.424 (T27): steady stream-property (tracer) transport -- the flow-following,
# junction flow-weighted mixing pass on the converged steady solution (post-Newton,
# so a no-tracers case is byte-identical). The checker re-derives the manifold mix
# from the reported pipe rates, proves no in-pipe drift, injection override, the
# boundary node, tracer conservation, and the gated zero-declaration path.
add_test(
    NAME verify.steadyTracer
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_tracer.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyTracerTrack/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetwork/case.dict)

# 5.728 (CONSREP): unified steady mass / species / energy conservation report.
# Opt-in `conservationReport { enable true; }` block; absent or disabled prints
# nothing and moves no other byte. The checker independently re-derives the mass
# and tracer rows from the printed pipe rates, checks the boundary-supply twin,
# the black-oil thermal coupling (energy closes to machine precision with a
# uniform cp, and the mixed-cp model gap is measured not hidden), the component
# rows through compositionRow, and five loud refusals.
add_test(
    NAME verify.steadyConservationReport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_conservation_report.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyConservationReport/case.dict)
set_tests_properties(verify.steadyConservationReport PROPERTIES TIMEOUT 300)

# 5.729 (MODCOMPAT): the steady-network model compatibility matrix. The matrix
# lives as data in src/1d/include/cf/1d/ModelCompatibility.h and is queryable
# with `chflow-1d-steady --compat-matrix` (4 modes x 10 features = 40 cells).
# The checker holds the binary to the table: each Supported cell gets a
# canonical probe deck that must solve, each Refused cell must fail with the
# cell's own reason substring, and the opt-in `compatibilityReport{}` block is
# checked on every probe (declared set, cell status, byte-identical gating).
add_test(
    NAME verify.modelCompatibility
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_model_compatibility.py
        $<TARGET_FILE:chflow-1d-steady>)
set_tests_properties(verify.modelCompatibility PROPERTIES TIMEOUT 900)

# 5.730 (STDRES): the unified structured result document written by
# `output { json <path>; }` (ResultJson.h). The checker parses the document
# with strict JSON (no NaN tokens) and holds envelope, status, node/pipe
# tables and the optional thermal / tracer / conservation / compatibility
# sections against the printed text lines; gating: stdout byte-identical,
# deterministic files, no file without the block, loud refusal on an
# unopenable path.
add_test(
    NAME verify.steadyResultJson
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_result_json.py
        $<TARGET_FILE:chflow-1d-steady>)
set_tests_properties(verify.steadyResultJson PROPERTIES TIMEOUT 300)

# 5.732 (TRJSON) transient structured result document: `output { json <path>; }`
# in chflow-1d-transient writes kind chuanflow-transient-result from the same
# readout structs the per-frame lines print from. The checker holds the five
# always-present series (nodes / pipes / volumes / branches / global) and every
# optional readout family (reservoir, station, stationMach, annulus, bop, pig,
# pigOut, tracers, ctrl, valveOut, leakOut, pumpOut, wellOut, nodeOut,
# sourceOut, netControl, events) against the printed lines on 13 arms, plus the
# contract: stdout byte-identical, deterministic JSON, no file without the
# block, loud refusal of bad path / unknown key / loopDyn json. 534 checks.
add_test(
    NAME verify.transientResultJson
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_result_json.py
        $<TARGET_FILE:chflow-1d-transient>)
set_tests_properties(verify.transientResultJson PROPERTIES TIMEOUT 300)

# 5.733 (TFJSON) two-fluid structured result document: `output { json <path>; }`
# in chflow-1d-twofluid writes kind chuanflow-twofluid-result from the same
# readout accessors the per-frame lines print from. The checker holds the
# network core (frames / junction / pipe / pnode / pcell), the serial core
# (frames / node / 69-column cell), the composition / black-oil / tabulated
# PVT companions and every optional flow-assurance family plus the event
# journals (slugtrackEvent / slugcapEvent / purgeEvent / pigArrivals) against
# the printed token lines on 47 arms (55 series + 4 event tables), plus the contract: stdout
# byte-identical, deterministic JSON, no file without the block, loud refusal
# of bad path / unknown key, strict JSON. 1664 checks.
add_test(
    NAME verify.twoFluidResultJson
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_result_json.py
        $<TARGET_FILE:chflow-1d-twofluid>)
set_tests_properties(verify.twoFluidResultJson PROPERTIES TIMEOUT 300)

# inline equipment on laminar single-phase pipes: the pipe law reduces to an
# explicit quadratic (valve loss K, quadratic pump curve), so the checker
# never iterates; the network mode is also a pump-head sign test
foreach(tcase steadyEquipmentValve steadyEquipmentPump steadyEquipmentNetwork)
    string(REGEX REPLACE "^steadyEquipment" "" mode ${tcase})
    string(TOLOWER ${mode} mode)
    add_test(
        NAME verify.${tcase}
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_equipment.py
            $<TARGET_FILE:chflow-1d-steady>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/${tcase}/case.dict
            ${mode})
endforeach()

# 5.81 / D1 increment 1: the multi-stage ESP and the affinity laws on the
# existing pump hook. Rate-fed arms read the curve pointwise at a fixed flow
# (stage ladder exactly 1:2:3, speed arms isolate the s^2 shutoff scaling),
# closed loops put the operating point at the quadratic root, and the
# constant-head arm gives N s^2 h0 exactly. stages 1 / speed 1 is the 5.33
# pump law bit for bit -- the standing steadyEquipmentPump case is the witness.
add_test(
    NAME verify.steadyEquipmentEsp
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_esp.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyEquipmentEsp/case.dict)

# D1 increment 2 (5.86): ESP gas interference -- the published Turpin (1986)
# two-phase head-degradation multiplier exp(-a1 qG/qL), a1 = 346430/p_i^2 qG/qL
# - 410/p_i (psia), read through the shared pumpHeadOf so it degrades the whole
# 5.81 curve. Rate-fed laminar arms hold dpPump to the checker's own re-derived
# multiplier; g absent/0 is bit-identical to the single-phase head, and the
# multiplier is independent of stages.
add_test(
    NAME verify.steadyEquipmentEspGas
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_esp_gas.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyEquipmentEspGas/case.dict)

# non-Newtonian pipe friction, one substitution deep: the Metzner-Reed
# generalized Reynolds number goes where rho*u*d/mu used to go, and because the
# fluid is then a power law the laminar branch of the same Churchill call stops
# being a correlation and becomes the exact discharge
# Q = (pi d^3/32) [n dp d/((3n+1) K L)]^(1/n). Nine pipes with both ends fixed
# therefore assert against closed forms -- the dp exponent 1/n, the bore
# exponent (3n+1)/n, an unmoved length exponent, the wall stress that no K
# changes, the bit-identity of the declared-but-Newtonian pair, and the two
# parse-time refusals (a flow index without a consistency, a rheology on a
# coupled element)
add_test(
    NAME verify.steadyPowerLawRheology
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_power_law_rheology.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyPowerLawRheology/case.dict)

# 5.46 Bingham yield stress in the steady network. The drop no longer vanishes
# with the rate -- at q = 0 the wall holds dpStatic = 4 tau_0 L / d -- so this is
# not another substitution into Re: the rate law needs an explicit dead branch
# before the Illinois bracket, and the flow side is Buckingham's 1921 laminar
# solution inverted for the wall stress by a monotone bracket. The checker
# therefore asserts the closed form at a known dp (eight fixed-end pipes) and at
# a known Q (case_driven, where the drop is the unknown), the exact static
# threshold (Q, v, Re and f all print 0 and dp stays at the asked drop), the
# identity f Re g(xi) = 64 that proves the reported factor is the solution rather
# than a Churchill number, Q/Q_Hagen-Poiseuille == g(xi), the wall stress that no
# tau_0 moves, the dead branch through the network Newton (a yielded series pair
# lands the free node exactly on its symmetric pressure, a stuck one empties the
# line), and the parse-time refusals -- of which the one that refused a yield
# stress together with a flow index is lifted again by 5.47, and is now asserted
# as a solved state rather than a refusal
add_test(
    NAME verify.steadyBinghamYield
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_bingham_yield.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyBinghamYield/case.dict)

# 5.64 / B6: close the "every edge below its own threshold" cell of 5.49. Zero
# kernel changes -- two checked-in dicts (5 pipes / 4 pipes) plus four arms
# derived in a temp dir. Thresholds 4 tau0 L/d, offered drops, the free-node
# initial guess (mean of fixed pressures) and Buckingham's Q are all re-derived
# from the dict by the checker: iterations=0 residual=0 converged on the dead
# network; p(A) shifted moves E 25000 -> 25500; dp == dpStatic still gives Q=0;
# one released parallel pipe flows at Buckingham's exact Q while iterations is
# STILL 0 (the zero is the free node's residual, not a dead-network shortcut);
# a 1e-6 source at the free node forces Newton to run 19 steps and raises E to
# p(B) + dp, where dp is Buckingham's inverse at that rate -- the HP cap on a
# dead branch is what keeps the Jacobian invertible there.
add_test(
    NAME verify.steadyAllBelowThreshold
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_all_below_threshold.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyAllBelowThreshold/case.dict)

# 5.47 Herschel-Bulkley in the same network -- tau = tau_0 + K gdot^n, the branch
# 5.46 refused. One closed form is the laminar profile integral,
# Q = pi R^3 tw^-3 K^(-1/n) n D^(1+1/n) [tau0^2/(n+1) + 2 tau0 D/(2n+1) +
# D^2/(3n+1)] with D = tw - tau0, which is Buckingham at n = 1 and the exact
# power law of 5.45 at tau0 = 0. That second limit is also what fixes 5.45's
# laminar constant: it carried the turbulent-collapse K (3n+1)/(4n) where the
# profile needs K ((3n+1)/(4n))^n, 25% of rate at n = 0.5 and exactly nothing at
# n = 1, which is why its own PowN1-vs-Newt control never saw it. The checker
# reads the closed form at two drops and on a series pair, re-derives it by
# quadrature rather than term by term, checks both limits against the branches
# that shipped them, keeps the threshold geometric (dp_static does not know n),
# and accounts for the 1e-9 slack on the two softest landings as the solver's own
# rate bracket rather than as a looser law
add_test(
    NAME verify.steadyHerschelBulkley
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_herschel_bulkley.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyHerschelBulkley/case.dict)

# black-oil Beggs-Brill gathering network: balance, holdup/regime sanity and
# a dry-oil GOR sensitivity twin
add_test(
    NAME verify.steadyNetworkMultiphase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_multiphase.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkMultiphase/case.dict)

# tabulated-property single-phase law (fluid { pvt ... }): the checker
# re-parses the case table and re-marches both pipes from the reported
# pressures — compressibility closure + expansion + dp visibility
add_test(
    NAME verify.steadyPvtColumn
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_pvt.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyPvtColumn/case.dict)

# 5.110 (compositional properties into 1D, increment A): opt-in generation of
# the PVT table from a declared composition (PR76 stable-root density + LBC
# residual viscosity) with the march untouched. Checker re-derives the table
# from first principles, replays the march, gates against an explicit-table
# twin and checks four loud refusals.
add_test(
    NAME verify.steadyPvtCompositional
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_pvt_compositional.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyPvtCompositional/case.dict)

# 5.76 / A5 increment 2: the black-oil and PVT rows no longer refuse a wall
# law. The LIQUID share of the BB no-slip mixture viscosity and the PVT
# table's Newtonian baseline are repriced on the mixture wall rate
# gdot = 8 vm / D with Rabinowitsch's K' and Papanastasiou's regularised
# yield share; the published holdup, flow-pattern and inclination
# correlations read no viscosity and stay exactly as they were. Zero
# declaration is bit-identical, which the standing multiphase / PVT suites
# witness. The PVT arm uses a FLAT table and two fixed nodes so tau_w =
# dp d/(4L) is geometric and every one of five arms is an independent
# closed-form inversion; the black-oil arm is dead oil and horizontal, so
# lambda = HL = 1, exp(S) = 1, Ek = 0 and the checker re-marches the whole
# 24-segment chain (the only drift left is Bo(p) in vm). Both checkers also
# assert the declared-but-Newtonian identity, the K'-not-K rate, the four
# parse-time refusals, and that a declaration moves no holdup or regime.
add_test(
    NAME verify.steadyPvtRheology
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_pvt_rheology.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyPvtRheology/case.dict)
add_test(
    NAME verify.steadyBlackOilRheology
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_blackoil_rheology.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyBlackOilRheology/case.dict)

# 5.85 (D4 increment 1): the Beggs-Brill flow-pattern map as a dispatch surface.
# Five horizontal pipes, one per regime; the checker re-derives the black-oil
# PVT + 24-segment march and the published map independently and asserts the
# reported outlet regime / lambda / Nfr / L1..L4 are exactly the standalone map
# at that outlet state (plus a high-GOR lambda<0.01 twin).
add_test(
    NAME verify.steadyFlowPatternMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_flow_pattern_map.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyFlowPatternMap/case.dict)

# 5.88 (D4 increment 2): the same surface, writable. Twelve pipes on the 5.85
# fluid and terminal: four auto arms (which must reproduce 5.85), forced twins
# on the same geometry, and uphill arms where the declared regime also switches
# the published inclination coefficient set. The checker re-derives the law
# actually used - including the >= lambda clamp, the transition blend and which
# coefficient set prices which regime - and asserts an override that agrees with
# the map is BYTE-IDENTICAL to its auto twin, that a disagreeing one carries
# `mapRegime <map> FORCED` and only moves the holdup and the drop, and that
# flowPattern 1 / out of range / fractional / single-phase / the transient,
# two-fluid and nodal rows are all refused.
add_test(
    NAME verify.steadyFlowPatternForced
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_flow_pattern_forced.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyFlowPatternForced/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-twofluid>
        $<TARGET_FILE:chflow-1d-nodal>)

# PIPESIM-style orthogonal composition (BBOTD = Beggs-Brill Original holdup
# + Taitel-Dukler map). `flowPatternMap` is a third axis beside `correlation`
# and the manual `flowPattern`; the checker drives all three through the real
# steady kernel, asserts the default path emits no new token, that TD reprices
# only regime-consuming families, and that unknown / out-of-scope maps are
# refused loudly.
add_test(
    NAME verify.steadyOrthogonalFlowMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_orthogonal_flow_map.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyFlowPatternMap/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-twofluid>
        $<TARGET_FILE:chflow-1d-nodal>)

# 5.143 (G4): the correlation family. The declared `correlation beggsBrill;`
# twin of the standing multiphase case is byte-identical to it; on a
# horizontal anchor each alternative holdup law (Hagedorn-Brown per Whitson
# et al. 2017, Duns-Ros per the API Bulletin 34 skeleton) is re-derived
# segment by segment against the kernel's own march, with the flow-pattern
# map still evaluated and reported; unknown words, the single-phase scope
# and the transient / nodal rows are refused. flowPattern no longer clashes:
# it is a manual regime on the now-orthogonal map axis.
add_test(
    NAME verify.steadyCorrelations
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_correlations.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkMultiphase/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-nodal>)

# 5.246 (P0): the control-valve family. fcv / blockValve / checkValve state
# their duty as a RATE, so the edge is a constant demand on the node rows
# and the drop is an output; each duty is pinned against a valve-free twin,
# the loader's refusals are exercised, and a no-source valve network proves
# the residual scale falls back to the lines themselves.
add_test(
    NAME verify.steadyValves
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_valves.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkMultiphase/case.dict)

# Increment 5: the controller family (PID / ESD / PSV). The steady march
# IGNORES the controllers{} block (a steady case with a controller is
# bit-identical to the valve-free twin); the transient march reads it every
# step and folds the actuator opening into the pipe's local loss. The checker
# pins both behaviours and the loader refusals.
add_test(
    NAME verify.kernelControllers
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_controllers.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 6: the leak orifice. A hole to atmosphere whose rate is
# Q = Cd * A * sqrt(2 rho dp); the steady march books it on the node mass
# balance, the transient accumulates the discharged mass. The checker pins
# the steady effect against a leak-free twin, the transient convergence, and
# the loader refusals.
add_test(
    NAME verify.kernelLeak
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_leak.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 7: tracer transport. A case declares a tracer set at the top level
# and a pipe injects per-species concentrations; the transient march advects
# each species upwind, the steady solver reads none of it. The checker pins
# the transient convergence, the steady pass-through, and the loader refusals.
add_test(
    NAME verify.kernelTracer
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_tracer.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# 5.155 (G4 family): the OLGAS-steady mechanistic skeleton. The undeclared
# twin of the standing olgasSteady case is byte-identical to the shipped
# multiphase anchor; each marched pipe's outlet state is re-derived segment
# by segment against the kernel's own march, and single-pipe anchors put the
# map's verdict in every regime so each branch of the law is exercised and
# cross-checked in closed form; the flow-pattern map stays evaluated and
# reported; unknown words, the single-phase scope and the transient / nodal
# rows are refused. flowPattern + olgasSteady compose on the orthogonal map
# axis and the forced regime is checked to reprice this consuming family.
add_test(
    NAME verify.steadyOlga
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_olgas.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyOlga/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-nodal>)

# ---- 5.263..5.271 (batch I3): the nine new correlation families ----
# 5.270: the two demo plug-in libraries. The demo exports cfUserHoldup
# (clamp(1.05*lambda, lambda, 1)); the broken one does not, so the checker can
# prove a wrong-signature library is refused at parse time, not silently
# skipped. Both are MODULE (loadable) objects.
add_library(cfUserCorrDemo MODULE usercorr/demoCorrelation.cpp)
set_target_properties(cfUserCorrDemo PROPERTIES PREFIX "" SUFFIX ".so")
add_library(cfUserCorrBroken MODULE usercorr/brokenCorrelation.cpp)
set_target_properties(cfUserCorrBroken PROPERTIES PREFIX "" SUFFIX ".so")

# 5.263: Zhang et al. (2003) unified model on the TD map.
add_test(
    NAME verify.steadyZhang
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_zhang.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyZhang/case.dict)

# PIPESIM batch 3: XIAO mechanistic family (correlation
# 22). The regime map, the stratified level (scan + secant), the slug unit
# cell, the annular film and the drift bisection are re-derived in Python
# from the published Xiao model description (sections 3 and 6);
# the closed-form anchors pin 1e-12, the re-march lands on the solver's
# outlet at 1e-8, stripping the word moves off the Beggs-Brill twin, and the
# single-phase / variant / unknown-word refusals stay loud.
add_test(
    NAME verify.pipesimXiao
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pipesim_xiao.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pipesimXiao/case.dict)

# PIPESIM batch 4: Dukler (AGA) DUKHL holdup (correlation 23). The 11 G
# breakpoints, the 10 lambdaL->HL curves + the no-slip identity, the group
# constant 1488, the 0.01 tolerance and the >= lambdaL clamp are re-derived in
# Python from the published Dukler (AGA) holdup chart; the
# kernel's S(y) friction / in-situ elevation / Ek assembly is re-derived bit for
# bit from the holdup the fixed point prices. The closed-form anchors pin 1e-12,
# the re-march lands on the solver's outlet at 1e-6, stripping the word moves
# off the Beggs-Brill twin, and the single-phase / variant / unknown-word
# refusals stay loud.
add_test(
    NAME verify.pipesimDukler
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pipesim_dukler.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pipesimDukler/case.dict)

# 5.264: Taitel-Dukler (1976) map + stratified level.
add_test(
    NAME verify.steadyTaitelDukler
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_taitel_dukler.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyTaitelDukler/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-nodal>)

# 5.265: Govier-Aziz (1972) vertical slug unit cell.
add_test(
    NAME verify.steadyGovierAziz
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_govier_aziz.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyGovierAziz/case.dict)

# 5.266: Oliemans / Baxendell-Thompson LM-family friction.
add_test(
    NAME verify.steadyOliemans
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_oliemans.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyOliemans/case.dict)

# 5.267: Dukler-Kagan annular film + Fan-Brill drift-flux.
add_test(
    NAME verify.steadyDuklerKagan
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_dukler_kagan.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyDuklerKagan/case.dict)

# 5.268: Shippen / Salama / Eaton.
add_test(
    NAME verify.steadyShippen
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_shippen.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyShippen/case.dict)

# 5.269: the noslip law + the three declared variants.
add_test(
    NAME verify.steadyNoslip
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_noslip.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNoslip/case.dict)

# 5.270: the user correlation plug-in surface.
add_test(
    NAME verify.steadyUser
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_user.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyUser/case.dict
        $<TARGET_FILE:cfUserCorrDemo>
        $<TARGET_FILE:cfUserCorrBroken>)

# ---- the USER device plug-in surface ----
# Three demo shared objects, all compiled as pure C against the one public
# ABI header: the working pump (quadratic lift, gas-lock refusal), a library
# that reports a foreign ABI version, and a library whose ABI is incomplete
# (no cf_device_evaluate). The kernel must load the first and refuse the
# other two at parse time, loudly.
enable_language(C)
add_library(cfDemoPumpDemo MODULE plugins/demoPump.c)
target_include_directories(cfDemoPumpDemo PRIVATE
    ${CMAKE_SOURCE_DIR}/src/1d/include)
set_target_properties(cfDemoPumpDemo PROPERTIES PREFIX "" SUFFIX ".so")
add_library(cfDemoPumpBadAbi MODULE plugins/demoPumpBadAbi.c)
set_target_properties(cfDemoPumpBadAbi PROPERTIES PREFIX "" SUFFIX ".so")
add_library(cfDemoPumpBroken MODULE plugins/demoPumpBroken.c)
target_include_directories(cfDemoPumpBroken PRIVATE
    ${CMAKE_SOURCE_DIR}/src/1d/include)
set_target_properties(cfDemoPumpBroken PROPERTIES PREFIX "" SUFFIX ".so")
# 5.425 (T29): a back-pressure-sensitive device whose d(dpDrop)/d(pOut) is nonzero,
# so freezing it across the conductance probe leaves the Newton walking a slope the
# row+device law does not have. Used by verify.deviceJacobian.
add_library(cfDemoChokeP MODULE plugins/demoChokeP.c)
target_include_directories(cfDemoChokeP PRIVATE
    ${CMAKE_SOURCE_DIR}/src/1d/include)
set_target_properties(cfDemoChokeP PROPERTIES PREFIX "" SUFFIX ".so")

add_test(
    NAME verify.userDevice
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_user_device.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/userDevice/case.dict
        $<TARGET_FILE:cfDemoPumpDemo>
        $<TARGET_FILE:cfDemoPumpBadAbi>
        $<TARGET_FILE:cfDemoPumpBroken>)

# 5.425 (T29): a back-pressure-sensitive user device on a free node. Proves the
# marched row conductance now carries d(dpDevice)/dp (device priced at the solved pJ,
# pressure Newton converges, the kP=0 twin moves the split, undeclared prints no token).
add_test(
    NAME verify.deviceJacobian
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_device_jacobian.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/deviceJacobian/case.dict
        $<TARGET_FILE:cfDemoChokeP>)

# 5.271: Griffith-Wallis (1961) bubble / slug / mist composite.
add_test(
    NAME verify.steadyGriffithWallis
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_griffith_wallis.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyGriffithWallis/case.dict)

# 5.144 (G6): the passive steady thermal march. A Joule-Thomson or wall
# declaration appends a ` T <K>` token and moves no other byte on the
# standing case; the token is re-derived segment by segment on the
# black-oil march (constant wall) and on the pvt-table march (geothermal
# from the inlet datum); inert shapes (wrong list size, missing c_p, wall
# keys on a pure JT march), the constant-property scope, the pvt fluid
# without a temperature and the transient / nodal rows are refused.
add_test(
    NAME verify.steadyThermal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_thermal.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkMultiphase/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-nodal>)

# 5.188 (G6b): the layered wall (insulation{} -> U by series conductance) and
# the per-segment P/T profile printed off the march itself. The checker
# re-derives U from the radii/k/film, replays the wall law on the printed
# pressures and holds the outlet to the march's own exit point; the isothermal
# twin is byte-identical once the thermal readout is stripped, and six inert
# or impossible layer declarations are refused.
add_test(
    NAME verify.steadyThermalProfile
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_thermal_profile.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyThermalProfile/case.dict)

# 5.189: `jouleThomson eos` / `jouleThomson eosSrk` - the coefficient from the
# fluid's own EOS. Anchors the march's drop as the integral of the printed mu,
# re-derives every SRK station from the published constants, and pins the four
# refusals (no composition, no c_p, unknown word, word on a plain table).
add_test(
    NAME verify.steadyJtEos
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_jt_eos.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyJtEos/case.dict)

# 5.158 (P18) + 5.159 (P22): the slug-start forecast and the erosion /
# hydrate / corrosion risk report. Both are pure readouts of the march's
# per-segment profile: stripping the slugPrediction{}/riskReport{} blocks
# from the declared case leaves every other byte exact; the dip pooling and
# verdict, the API RP 14E limit, the Clausius-Clapeyron hydrate line and
# the CO2/H2S bands are re-derived independently from the case text, and
# the thermal variant moves the hydrate subcooling on the march temperature
# alone. Seventeen inert or impossible declaration shapes are refused.
add_test(
    NAME verify.steadyRiskSlug
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_risk_slug.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyRiskSlug/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyRiskSlug/caseThermal.dict)

# 5.465 (SC): the slug-catcher volume design. The checker re-derives the
# black-oil outlet state and the whole design law in Python - residence
# V_ret=Q_L.t_res, the JPT 2014 surge recurrence peak x f_s beside the
# simplified inventory, and the Souders-Brown gas capacity v_max/A_gas - and
# pins the governing verdict and vessel/finger geometry to that independent
# recomputation. Three scenarios put surge, residence and gas each in control;
# the recurrence-vs-simple difference, monotonicity, the block-removal byte
# identity and seventeen inert/impossible declaration shapes are checked.
add_test(
    NAME verify.slugCatcherDesign
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_slug_catcher.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadySlugCatcher/case.dict)

# 5.468 (HM): multi-parameter history match / constrained local design. The
# checker independently re-derives the normal-equation spectrum, posterior
# sigma, condition number and correlation from the dumped residual and Jacobian
# in pure Python (hand-written elimination + Jacobi eigen), replays the LM
# iterate from the same start and damping law, and grades the identifiability
# verdict, the seeded Monte-Carlo self-consistency, the step-size robustness,
# the enumeration cross-check, the block-removal byte identity and the refusal
# set.
add_test(
    NAME verify.historyMatch
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_history_match.py
        $<TARGET_FILE:chflow-1d-historymatch>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/historyMatch/case.dict)

# 5.330 (gap close-out): the steady SCALE_DEPOSIT profile (scaleReport{}).
# The checker re-derives omega/delta/gm-per-m/lb-per-ft from the printed
# segment pressure and the declared chemistry, pins the equilibrium twin
# (IAP == Ksp, flat kp) to exactly zero, proves the undeclared twin
# byte-identical and grades the refusals.
add_test(
    NAME verify.steadyScaleProfile
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_scale_profile.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyScaleProfile)

# Steady flow assurance (T1): the wax{} deposition profile, the sand{}
# equilibrium bed and the network pigging{} block. The checker re-derives the
# linear precipitation ramp and the plated-annulus mass from the printed
# temperature, inverts the circular-segment bed area by bisection and
# self-proves A_free * vc = u * A_eff, prices both pig modes from the printed
# state, closes dpTotal = dpFriction + dpPig on the row, grades the feedback
# direction twins and the refusals.
add_test(
    NAME verify.steadyNetworkFlowAssurance
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_flow_assurance.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkFlowAssurance)

# 5.160 (P21): the steady diameter optimization and the gas-lift budget
# allocation. Both blocks are pure app-layer reports: the diameter search
# re-runs the network solve per combination (the checker re-runs it too and
# re-picks the ranking, the tie-by-enumeration-order and the cost), the
# allocation samples the nodal gas/GOR fixed point per grid step and solves
# the multiple-choice knapsack (the checker restates the whole nodal chain
# and the DP in Python). Stripping either block leaves every base byte
# exact. Twenty-nine inert or impossible declaration shapes are refused.
add_test(
    NAME verify.steadyOptimize
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_optimize.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyOptimize/diameter.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyOptimize/gasLift.dict)

# 5.467 (GL): physics-based continuous gas-lift response and constrained
# allocation. The per-well q(g) curve is the two-leg VLP chain (no declared
# response law); the valve arm prices the gas that passes the IPO nozzle; the
# group allocation solves the box-constrained equal-marginal problem. The
# checker re-derives the two-leg chain, the nozzle limits and the independent
# equal-marginal / knapsack re-solve in Python, and exercises the refusal
# set and the block-removal byte identity.
add_test(
    NAME verify.gasLiftPhysical
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_gas_lift_physical.py
        $<TARGET_FILE:chflow-1d-nodal>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nodalGasLift/case.dict)
set_tests_properties(verify.gasLiftPhysical PROPERTIES TIMEOUT 600)

# partitioned steady 1D<->3D coupling: the same duct solved in 3D replaces the
# analytic law of edge X, so the checker compares the interface against the
# closed-form network (branch split, pressure chain), the block against planar
# Poiseuille, and the fixed point against three independent starting coefficients
add_test(
    NAME verify.coupled1d3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_1d3d.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupled1d3d/case.dict)

# a coupled edge declares the fluid of its 3D partner region. Five arms of one
# case (undeclared / declared-Newtonian / shear-thinning / shear-thickening /
# yielded) check the per-face apparent viscosity against K*gdot^(n-1)+tau0/gdot,
# the plane-channel closed form of the same law, the interface residual, and a
# bit-identical Newtonian limit; a sixth arm forwards it through the transient
# app. The 1D row's Re and parallel drop must not move at all.
add_test(
    NAME verify.coupledRheology
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_rheology.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledRheology/case.dict
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupled1d3d/case.dict)
# the transient arm alone runs 60 time steps of the coupled block; the
# default 1500 s ctest budget cannot cover it plus the five steady arms
set_tests_properties(verify.coupledRheology PROPERTIES TIMEOUT 2400)

# the partner block carries TWO fluids: a frozen alpha field along the flow
# axis blends rho_m and mu_m cell by cell, so the FVM body force is
# g*rho_m/rho_ref and, once the kinematic p is scaled back, the measured head
# is -L_meas <rho_m> g_flow on top of Poiseuille. A single-path network pins q
# for every derived arm; the checker prices the printed seed against a
# dict-only closed form, the head against its analytic value, gravity's linear
# scaling, the band-priced wall law, a bit-identical zero-declaration twin,
# and seven loud refusals. viscosityMix may not share the per-face hook with a
# non-Newtonian/RANS partner.
add_test(
    NAME verify.coupledMultiphase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_multiphase.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledMultiphase/case.dict)

# 5.661 (P0): the partner block goes from a FROZEN alpha snapshot to a
# TRANSPORTED VOF-style field. `phases { transport yes; alphaInlet ...; }`
# solves a steady advection(-diffusion) equation for the liquid fraction inside
# every SIMPLE sweep against the flux the momentum just produced: the momentum
# advects alpha and alpha prices the momentum back through the mixed-density
# body force and (viscosityMix) the face viscosity -- the field-level two-way
# exchange. The checker re-derives the filled-duct fraction, the discrete
# alpha-flux conservation, the transported head and wall law from the dict
# alone, proves the frozen twin is bit-identical, and probes seven loud
# refusals (bands+transport, out-of-range alphaInlet, negative diffusivity,
# inlet/diffusion without transport, unknown word, transport on an unsteady
# region).
add_test(
    NAME verify.coupledVofTransport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_vof_transport.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledVofTransport/case.dict)

# 5.719 (P0): the transported alpha closes the loop BOTH ways. Part A: the
# partner block declares `phases { slipVelocity u; }` and the phase flux
# becomes the Wallis drift j_l = alpha*u + u_s*alpha*(1-alpha) -- a negative
# slip holds liquid, a positive slip sheds it, the steady holdup is the root
# of alpha*u + u_s*alpha*(1-alpha) = alphaInlet*u, and the root moves with q.
# The drift enters the upwind transport Newton-linearized with forward-flux
# damping, accepted on the discrete balance residual. Part B: `couple {
# feedback { alpha yes; } }` prices the block's holdup back onto the 1D row's
# gravity head (rhoMix*g*elevation), ownership split -- row owns the head,
# partner owns the rest, the residual closes as (dpTotal - head - dpBlock).
# The checker anchors alphaOutlet on the dict-only bisection root for both
# slip directions and the doubled rate, proves the ordering, the flux
# conservation, the feedback ledger closure, that slipVelocity 0 is a
# bit-identical twin, and six loud refusals (monotonicity bound, slip on a
# frozen field, feedback over a gravity partner or a frozen partner, unknown
# feedback key, feedback on the transient interface).
add_test(
    NAME verify.coupledAlphaFeedback
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_alpha_feedback.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledAlphaFeedback/case.dict
        $<TARGET_FILE:chflow-coupled-1d3d-transient>)

# the partner block goes COMPRESSIBLE: detail{ compressible{ pRef; RsT; mu; } }
# marches an isothermal ideal gas along the mesh's own cross-sections, so
# rho=p/(RsT), the mass rate is conserved and p_in^2-p_out^2 is linear in q_in.
# lossAt(q) is unchanged; qMag is the INLET volume rate and the outlet rate is
# a result. A single-path network pins q for every derived arm; the checker
# prices the printed state and all five stations against a dict-only closed
# form, proves dp/q is nonlinear, that RsT cancels out of dp, that a top-level
# (non-detail) declaration is a bit-identical zero-declaration twin, and eight
# loud refusals (including a choked duct and the phases/non-Newtonian/RANS/
# unsteady exclusions).
add_test(
    NAME verify.coupledCompressible
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_compressible.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledCompressible/case.dict)

# the same duct and the same network, put in motion: the interface is iterated
# inside every time step, so the checker closes each step's momentum row against
# the block's own drop, and regresses the ramp the two solvers produce together
# against the discrete closed form built from the region's inertance
add_test(
    NAME verify.transientCoupled1d3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_1d3d.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupled1d3d/case.dict)

# D8 increment 1: the same hydraulic region now closes an energy pass with the
# 1D side. The checker rebuilds the 1D lumped implicit-Euler recurrence and the
# 3D wall/enthalpy balance, and asserts the undeclared twin is byte-identical.
add_test(
    NAME verify.coupledThermal1d3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_thermal_1d3d.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledThermal1d3d/case.dict)
# four coupled transients of ~320 s each (measured 2026-12-10) do not fit
# the default 1500 s budget
set_tests_properties(verify.coupledThermal1d3d PROPERTIES TIMEOUT 3600)

# two detailed regions on one network: a parallel duct whose rate the split
# decides and a series duct whose rate topology pins, so the checker reads the
# interface per edge, the network laws off the 1D side alone, each block's field
# against its own duct, and the whole thing against a series-parallel closed form
add_test(
    NAME verify.coupled1d3dMulti
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_1d3d_multi.py
        $<TARGET_FILE:chflow-coupled-1d3d-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupled1d3dMulti/case.dict)

# the same two regions again, but the interface now hands each inlet a SHAPE:
# the checker integrates the profile it asked for, reads the momentum-flux factor
# back off the boundary faces, follows it down the region to the plateau, and
# prices the plug inlet against the Poiseuille one -- three shapes, two edges,
# one run where they differ
add_test(
    NAME verify.coupled1d3dProfileMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_1d3d_profile_map.py
        $<TARGET_FILE:chflow-coupled-1d3d-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupled1d3dProfileMap/case.dict)

# the same interface against a partner that is not a duct law: two kOmegaSST
# wall-function ducts, so the checker can watch the region develop to its OWN
# momentum-flux factor rather than the continuum 6/5, read the sign of
# (beta_in - beta_out) off the pressure stations, and price each shape against
# the wall balance 2*rho*u_tau^2/H instead of against Poiseuille
add_test(
    NAME verify.coupled1d3dTurbulentProfile
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_1d3d_turbulent_profile.py
        $<TARGET_FILE:chflow-coupled-1d3d-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupled1d3dTurbulentProfile/case.dict)

# per-edge starting resistances (5.213): the steady coupled app now accepts a
# starts{} table quoting one own coefficient per coupled edge, next to the
# legacy scalar seeds() list that keeps broadcasting one number to every edge.
# The checker pins the three things that make this more than a syntax addition:
# the two arms really start from different coefficients (42x apart here), each
# arm settles on the fixed point its OWN single-edge run reaches, the residual
# band stays identical to the scalar-seed path, and a starts table that misses
# or invents an edge is rejected with that edge named.
add_test(
    NAME verify.coupledPerEdgeStarts
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_start_peredge.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledPerEdgeStarts)

# writer fidelity (5.214): the VTU a run leaves behind must carry exactly the
# fields that solver really built -- no zero placeholders for a laminar nut --
# and the values must be the ones the text report already printed. Also covers
# the 1D steady network, which had no VTU writer at all before this increment:
# one vertex per pipe centre, x/p/T/alpha/regimeIndex, emitted only when the
# case declares output{vtk}.
add_test(
    NAME verify.vtuFields
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vtu_fields.py
        $<TARGET_FILE:chflow-piso-foam>
        $<TARGET_FILE:chflow-1d-steady>)

# the last of the three axes put together: a SHAPE handed across the interface, a
# wall-function partner that answers with its own beta, and a time level. The
# steady sign law -- beta_in above beta_out means the entry region GIVES back
# static pressure -- is now required at every accepted level, so the recovery is a
# curve in time (pRisePa per level) and not only a station list; and the shape is
# charged against the ramp itself, where a parabolic inlet doubles the inertial
# time constant while the laminar partner of the previous case moved it by 3%
add_test(
    NAME verify.transientCoupledMultiTurbulentProfile
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_profile.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentProfile/case.dict)

# the 2x2 the previous case leaves open: the same shaped inlet, but now the block
# itself answers du/dt (schemes{ ddt Euler; } honoured inside the region). What is
# settled here is which half of the interface a shape lives in -- the measured
# inertia is the same to 0.4 pp for plug, parabola and 1/7 while the same three
# shapes move the friction half by 15-51%, so the row's inertance claim is blind to
# the shape and the chord it negotiates is not
add_test(
    NAME verify.transientCoupledMultiTurbulentProfileUnsteady
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_profile_unsteady.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentProfileUnsteady/case.dict)

# the boundary the previous case's own per-arm table leaves open: `ddts` answers
# for every coupled edge at once, so within one run both edges are asked to step
# or to be quasi-steady together. A per-edge table crosses the formulation axis
# against the edge - one time level holds two different interface readings, one
# edge's resistance charged with a friction half and the other's with its whole
# drop - and the two mirror arms say which edge the mix acts on. What is settled
# here is separability: the edge left alone is the control's computation to
# exactly 0.0 (flat and shaped alike) and the ramp follows its free edge, while
# what the mix changes is only which half the interface stops on, where the
# double count lives, and the price the negotiation ends on
add_test(
    NAME verify.transientCoupledMultiTurbulentEdgeDdt
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_edge_ddt.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentEdgeDdt/case.dict)

# the same two regions with BOTH per-edge tables declared at once, on bores typed
# short of their sections so the three inertance sources are three different
# numbers: the row's error then splits into the chord gap the interface never
# iterates plus the bill for whose inertance was installed, edge by edge, and the
# crossing says which of the two the source can remove -- and the grade cannot see
# the second bracket at all on a quasi edge, where it is paid anyway
add_test(
    NAME verify.transientCoupledMultiTurbulentEdgeDdtInertia
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_edge_ddt_inertia.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentEdgeDdtInertia/case.dict)

# those two brackets again, now crossed with the inlet shape the interface writes
# on the partner's faces: the bill is arithmetic in the installed M and in dq/dt,
# so a shaped inlet reaches it only through the trajectory -- on the pinned edge,
# where topology gives dq, shaping moves the bill 0.02% and the block's own half
# 21%, while on the free edge the bill and the rate move together by 5% -- and the
# one bracket shape does move is the chord, which stays tolerance-sized either way
add_test(
    NAME verify.transientCoupledMultiTurbulentProfileInertia
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_profile_inertia.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentProfileInertia/case.dict)

# the same two regions, inside every time step: the parallel edge ramps on the
# inertial split while the series edge is pinned by topology and only ever
# negotiates its drop, so the checker closes each edge's momentum row with that
# edge's own inertance, counts the block solves against passes times edges, and
# reads the discrete ramp back out of the parallel branch
add_test(
    NAME verify.transientCoupledMulti1d3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMulti1d3d/case.dict)

# the shape question again, now that it is asked inside a time level: five arms
# hand the two edges the same rate in a different shape, and the checker counts
# 60 levels x 2 edges of shape statements, separates what the inlet was given
# from what the region's own planes read, and shows the destination the parallel
# branch relaxes to -- and the tau it relaxes with -- both move with the shape
add_test(
    NAME verify.transientCoupledProfileMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_profile_map.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledProfileMap/case.dict)

# the same network and the same two blocks, with only the source of the region's
# inertia switched: one arm pays rho*L/A from the proxy bore, the other the
# rho*V/Area^2 the block measures on its own mesh. The two edges are mis-stated
# by different amounts, so the checker closes each edge's momentum row with that
# arm's number, shows the interface coefficient is unchanged by the attribution,
# and reads the different first-step split and tau back out of the parallel branch
add_test(
    NAME verify.transientCoupledMultiInertia
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_inertia.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiInertia/case.dict)

# both edges handed to a nonlinear partner at once, on the schedule that stops on
# the worst of them, one arm plain Gauss-Seidel and the next quasi-Newton. The
# proxy bores are the regions' exact equivalent sections, so §5.26's attribution
# degree of freedom cancels and the only thing left to measure is partner
# nonlinearity: the checker closes each edge's momentum row with that edge's own
# chord and inertance, shows the chord identity survives a RANS partner on both
# edges, and reads the ramp's restoring term off the partners' SLOPES, not chords
add_test(
    NAME verify.transientCoupledMultiTurbulent1d3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulent1d3d/case.dict)

# the same two RANS edges, with the attribution degree of freedom the case above
# neutralised put back on the table: both proxy bores are mis-stated, by
# different amounts, so the bore arm and the region arm install genuinely
# different inertances under a partner whose resistance moves with the rate. The
# checker keeps the two accounts apart - the interface stays a chord at either
# inertance, the ramp's time constant is (M_X1+M_By) over the sum of SLOPES so M
# moves tau without touching m, the resistive destination holds no M at all, and
# the pinned series edge is bit-identical across arms while its first-step kick
# is that arm's M*Q/dt
add_test(
    NAME verify.transientCoupledMultiTurbulentInertia
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_inertia.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentInertia/case.dict)

# the same two RANS edges and the same two mis-stated bores, with the choice of
# inertance source moved from the interface to the edge: `couple.inertiaFrom`
# gives one arm X1 from its block's mesh and X2 from its drawing's bore inside a
# single run. The checker requires that decision to be exactly separable - the
# mixed arm's X1 states are bit-identical to the region arm's and its X2 pays the
# bore arm's first-step kick - so a per-edge table is a sum of two whole-interface
# runs, not a third reading of the interface
add_test(
    NAME verify.transientCoupledMultiMixedInertia
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_mixed_inertia.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiMixedInertia/case.dict)

# the two accounts this chain has kept separate - where a region's inertia comes
# from, and which operator negotiates the interface - crossed: a complete 2x2 of
# arms on one topology, both partners RANS, both bores mis-stated. The checker
# requires the axes to be independent in both directions: the operator never
# enters the inertance table, the chord identity and the momentum rows survive
# quasi-Newton unchanged, and within a source pair both operators land on one
# rate, one asymptote and one time constant - so what acceleration buys is the
# schedule, not the physics
add_test(
    NAME verify.transientCoupledMultiTurbulentInertiaNewton
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_inertia_newton.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentInertiaNewton/case.dict)

# the second half of that account: the region's changing profile stops being a
# number the block reports and becomes a term the 1D row solves for. The case
# declares it per edge and per arm, so the same run holds the control (nothing
# charged, which must reproduce 5.41's p_net state for state and pass for pass),
# the relabeling control (charged on the pinned edge, where the rate cannot move
# and only the split of one bill changes), and the real statement (charged on the
# free edge, where the row now carries a term quadratic in the rate). The chord
# gives up exactly what the row takes on, so the interface's own residual moves
# with the declaration - the check that nothing is billed twice.
add_test(
    NAME verify.transientCoupledMultiTurbulentConvectiveRow
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_convective_row.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentConvectiveRow/case.dict)

# both who-pays tables at once, on one edge: 5.43 moved the region's changing
# profile out of the block's chord and into the row, and recorded that the row's
# other debt - the inertial bill 5.40 decomposed out - was still unpaid because
# the attribution table was held at the drawing everywhere. Here the two tables
# cross on the pinned edge, three rungs by two placements, with the free edge held
# at the drawing and reporting in every arm. Two of the six cells are 5.43's own
# arms, so the factorial is anchored to shipped numbers, and the question is
# whether the two levers have different addresses: the charge must not bend the
# attribution staircase, the rung must not bend the shape account, and the row's
# error must fall by both halves at once only when both are declared.
add_test(
    NAME verify.transientCoupledMultiTurbulentShapeAndInertiaSplit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_shape_and_inertia_split.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentShapeAndInertiaSplit/case.dict)

# A10 / 5.72: the double charge becomes a criterion. Same case as the split
# factorial above, zero kernel changes -- what is new is the policy read off
# the rowError identity: the bill is (M_row - M_dyn)*dq/dt with M_dyn a
# property of the block (all three rungs read the same 2.1435e6 kg/m4), the
# level-1 ladder is a per-rung bound (0.6635 / 0.5602 / 0.0046, strictly
# ordered), the rung is bit-invisible where dq = 0 (levels 2..7 spread 0.0),
# the collapse schedule is ONE settling level above the floor (level 2 =
# 1.07e-2, the block's own dpInertia) and then the tolerance floor itself
# (max 8.07e-4 < 1e-3 from level 3 on), and the free edge closes its identity
# to 2.3e-13 Pa with a positive, capped bill.
add_test(
    NAME verify.transientRowErrorCriterion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_row_error_criterion.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentShapeAndInertiaSplit/case.dict)

# the three degrees of freedom this chain kept separate, all three present at once:
# where each edge's region inertia comes from (per arm AND per edge) crossed with
# which operator negotiates the interface - four tables x two maps, eight arms on
# one topology, and the separation measured rather than inferred
add_test(
    NAME verify.transientCoupledMultiThreeAxis
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_three_axis.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiThreeAxis/case.dict)

# the topology every earlier coupled run (architecture.md 5.25 through 5.31)
# could not put two negotiating rates into: both coupled edges sit between the
# same node pair, so the interface has no passenger.
# The worst-residual index hands over between them, one node drop has to close
# against two momentum rows carrying two different inertances, and the four
# attribution tables now set the ramp itself - a strictly ordered ladder of four
# time constants whose ratios are the sums M_X1 + M_X2
add_test(
    NAME verify.transientCoupledMultiBothParallel
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_both_parallel.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiBothParallel/case.dict)

# 5.71 / A9 the opposite corner of 5.32's topology: BOTH coupled edges in the
# SERIES position (A -> X1 -> J1 -> X2 -> Snk, one free node, no third
# branch). The network carries ONE rate -- q_X1 == q_X2 bit for bit in all six
# arms x 12 levels -- the rows ADD into a weight-free numerator (rowDrop ==
# R*q + M*dq/dt bit for bit, the free node closes both rows, the merged row is
# the plain sum), the constant inertial total splits EXACTLY as M1/(M1+M2) and
# moves the middle node without touching the rate, the four tables give four
# slopes inversely proportional to their M sums (the linear part of the
# relaxation, tau ~ 0.52 s against dt 5e-5), quasi-Newton keeps the rung, and
# both edges lead the residual schedule.
add_test(
    NAME verify.transientCoupledMultiBothSeries
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_both_series.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiBothSeries/case.dict)

# the one axis every coupled run in architecture.md 5.25 through 5.32 left in the
# 1D row: here the partner solves du/dt on its own mesh inside the time level, so
# the drop it reports is no longer a function of the rate alone. The interface
# still iterates on the friction part of it - refreshing on the whole drop is the
# a - c/R map that loses its crossing when dt < M/R - and grades the
# acceleration against the inertance the row installed, which is the first
# measurable error an attribution choice can carry
add_test(
    NAME verify.transientCoupledUnsteadyPartner
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_unsteady_partner.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledUnsteadyPartner/case.dict)

# the same partitioned interface with a nonlinear partner: edge X is a RANS
# channel, so its drop-per-rate is a function of the rate the interface is
# hunting for. One seed runs under both operators, which is what lets the
# checker read the saving as passes rather than as luck
add_test(
    NAME verify.coupledTurbulent
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_turbulent.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledTurbulent/case.dict)

# one region, two sources for its inertia: the same case runs once with the
# coupled pipe's own rho*L/A and once with the rho*V/A^2 the block measures on
# the region's mesh, so the checker closes every momentum row against the
# inertance that arm installed and reads the bore's shape error back out of the
# ramp the two arms produce
add_test(
    NAME verify.transientCoupledInertia
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_inertia.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledInertia/case.dict)

# the RANS partner inside a time-stepping network: every time level agrees the
# interface again, and the checker reads the ramp back out of the series - the
# restoring term is the two partners' slopes, so the chord formula that closes
# the laminar case misreads this one by the exponents it never had to carry
add_test(
    NAME verify.transientCoupledTurbulent
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_turbulent.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledTurbulent/case.dict)

foreach(tmode "blowdown;BLOWDOWN" "rlc;RLC" "slug;Slug" "valve;Valve")
    list(GET tmode 0 mode)
    list(GET tmode 1 Mode)
    add_test(
        NAME verify.transient${Mode}
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_transient.py
            $<TARGET_FILE:chflow-1d-transient>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/transient${Mode}/case.dict
            ${mode})
endforeach()

# 5.48 the wall law of 5.45 - 5.47 in the transient momentum row. The row used to
# build `rho u d / mu` itself, so a declared `flowIndex` in a transient case was
# not refused but ignored: it ran Newtonian friction and printed a Newtonian
# rate. Both ends fixed-pressure makes each pipe one row,
# rho L/A dQ/dt = dp - dp_wall(Q), so the checker solves that recursion itself
# with the law written out from the case file and walks all 2001 reported states:
# the terminal rate must be the profile integral 5.47 corrected 5.45 with (one
# law, two kernels), the printed slope of the approach must be the law's own
# n dp/Q rather than the chord dp/Q or the Newtonian floor, n = 1 with K = mu
# must change no string, the odd continuation must show up as exactly one turn
# around from a negative start. Its ninth family used to end in a threshold
# refusal; 5.49 below turns that refusal into a solved case, so the refusal
# file is now `case_yieldNowSolves.dict` and the checker measures the yielded
# terminal rates instead
add_test(
    NAME verify.transientPowerLawRheology
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_power_law.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientPowerLawRheology/case.dict)

# 5.49 the static branch: a yielded wall in the transient momentum row. The odd
# continuation 5.48 leans on has no root where |drive| <= dp_static = 4 tau_0 L/d,
# so a marching row there would chatter around zero with amplitude
# (dp_static - drive) dt / (rho L/A) instead of standing still. The row now
# latches at step entry (the committed rate is zero and the wall can hold the
# drive), clamps the crossing inside the solve, and reads an excess secant rather
# than a chord, because the yielded law's slope at rest is infinite. Verified by
# walking all 2001 states of 10 pipes against that recursion including `Q = 0`,
# by the four exactly-zero pipes each zero for a different reason (threshold,
# HB above its own threshold, gravity in the drive, a drive under the wall), by
# the stop happening *through* zero at a step the recursion also predicts, by the
# node storage balance closing to the solver's own exit residual when the pipe
# feeding it is held, and by the released pair ending on the rate the *steady*
# kernel of 5.46 computes for the same topology
add_test(
    NAME verify.transientYieldStaticHold
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_static_hold.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldStaticHold/case.dict)

# 5.50 the yield wall and the local loss on the same row: the cell 5.46 and 5.49
# each put in their own boundary list. The wall still asks for 4 tau_0 L/d at zero
# rate while the valve asks for nothing there, so the latch's drive contains no K
# (three Stuck pipes five decades apart in K print one shared trace, and the
# steady kernel reports no dpValve field for a pipe at rest), while every pipe the
# wall is *not* holding lands on the root of both losses together -- asserted
# against the checker's own bisection in both kernels, monotone in K across one
# threshold, and met between the kernels at t = 4. The stop is the row's
# arithmetic rather than the latch's: the same 2000 Pa margin under a K of 5e3
# stops at the same step as no valve (where the valve is worth 4.7e-02 Pa) and at
# step 5 under a K of 1e8 (worth 1.7e10 Pa at the starting rate), and the
# recursion with both terms reproduces all three traces and all three steps
add_test(
    NAME verify.transientYieldValve
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_valve.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldValve/case.dict)

# 5.65 / C2 (gap_analysis): the missing cell of the (valve, schedule, index)
# table -- the HB wall (5.47's flowIndex + consistency + yieldStress) and the
# BARE valve K (no schedule, 5.50's other half) on one row. Zero kernel changes:
# the parser has taken all four keys on one pipe since 5.50; nothing was refused,
# it was only never asked. What the index adds is that the valve's share of the
# asked drop is set by the wall law: the checker re-derives all 2001 states of
# all 16 pipes from the HB profile integral + K rho|Q|Q/2A^2 (worst 4.3e-10),
# asserts five decades of K on a held wall print one trace, one tau_0 prints one
# threshold at n = 0.5 and n = 1.5, the four-K family lands on its own roots
# monotone in K, the same K = 500 takes 2.33 Pa of the n = 0.5 pipe's drop but
# 308.76 Pa of the n = 1.5 pipe's (133x), the three stop paths are reproduced
# step for step, and the steady kernel meets the marched row on the same
# two-term root with the printed split read back through the inversion
add_test(
    NAME verify.transientYieldIndexValveK
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_index_valve_k.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldIndexValveK/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldIndexValveK/case_steady.dict)

# 5.66 endTime and reportEvery are decoupled: the loop takes
# ceil(endTime/dt - 1e-9) steps whose last one is clamped to the remainder and
# always reports the final state, so a case whose endTime is NOT a multiple of
# dt (0.1 with dt 0.03 -> 0.03/0.03/0.03/0.01) lands on endTime exactly, a
# near-multiple endTime (0.12/0.03 = 4.000000000000001) is not miscounted, and
# a multiple-of-dt case prints the same sample set the old fixed-step loop did.
# Every reported state is re-derived from the implicit-Euler row with the
# per-step h -- closed form for the Newtonian pipes, bisection in wall-stress
# space for the yielded one.
add_test(
    NAME verify.transientTimeDecoupled
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_time_decoupled.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientTimeDecoupled/case.dict)

# B5 the full coupling grammar in ONE case: ddtFrom + inertiaFrom +
# convectiveToRow and the per-edge profile have never met in a single file
# before (5.40/5.41 carried two tables + profile, 5.43/5.44 the other two).
# Five arms on 5.41's topology, meshes, dt and seeds; the new cell is
# mix_charge -- quasi AND slab AND charged on one edge at once -- whose row
# pays M*dq/dt with the slab's number and hands back dpConv exactly where the
# charge table says. The base arm reproduces 5.41's published p_net states and
# pass sequence field for field, the row closes with zero slack in all 80
# states, the charge moves exactly one term of one row (the neighbour is
# bit-identical), and the chord stays inside the interface tolerance.
add_test(
    NAME verify.transientCoupledMultiTurbulentTripleTable
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_coupled_multi_turbulent_triple_table.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient-multi>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledMultiTurbulentTripleTable/case.dict)

# 5.68 / D5 CFL-adaptive time stepping: `cfl` in time{} switches the loop to
# dt_next = clamp(cfl * min_k(L_k A_k / |q_k|), dtMin, dtMax) read off the
# flows the step just committed -- first step is the case's dt, a resting
# network takes dtMax, t accumulates, the last step is clamped to the
# remainder and t snaps to endTime. The case's schedule visits every regime
# (initial / ceiling / rule / floor / remainder) and stays laminar so every
# state re-derives in closed form. The checker re-derives the whole schedule
# from the states -- the schedule is a property of the physics, not a
# remembered list -- plus the fixed march (cfl absent) untouched and three
# refusals.
add_test(
    NAME verify.transientAdaptiveCfl
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_adaptive_cfl.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientAdaptiveCfl/case.dict)

# 5.303 the OLGA TUNING/DTCONTROL rate criteria as time-step budgets on the
# lumped network: the next dt is clamp(min(active budgets), dtMin, dtMax)
# where a budget is the Courant rule (5.68), the node pressure-change budget
# preFactor * dpMax / max|dp/dt| (OLGA PRESSURE/GRADPRESSURE + PREFACTOR) and
# the relative liquid-inventory budget massFactor * min(V_L/|dV_L/dt|) (OLGA
# MASS + MASSFACTOR), the rates commitStep recorded from the step just
# committed. Five variants (no criterion / cfl only / pressure only / mass
# only / all three) each re-derived end to end from the implicit-Euler rows,
# plus four refusals; a cfl-only case takes exactly what 5.68's cflStep took.
add_test(
    NAME verify.transientAdaptiveRates
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_adaptive_rates.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientAdaptiveRates/case.dict)

# 5.305 OLGA TUNING's RUNTIMESTEPAGAIN as the second stage of the adaptive
# march: 5.303 predicts the next dt from the last step's rates; this batch
# CHECKS the first-stage solution against the same budgets (|dp| <= pressure,
# h*|q|/(L A) <= cfl, |dV_L| <= massFactor*V_L) and, if unsatisfactory,
# RECOMPUTES the step at dt*stepAgainShrink (floored at dtMin) up to
# stepAgainMax times, committing the last attempt either way. The acceptance
# test reads the pending solve, so a satisfied step commits bit for bit what
# the unarmed march did. Variants: pressure (the case, dt above the budget),
# cfl (the ceiling overshoots the Courant fit every step), mass (a thin slug);
# plus the no-key baseline, the fits-armed bit-identity and four refusals.
add_test(
    NAME verify.transientStepAgain
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_step_again.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientStepAgain/case.dict)

# 5.306 OLGA INTEGRATION's MAXDT+MAXTIME / MINDT+MINTIME: the adaptive clamp
# as a time table. time{} gains dtMaxSchedule{}/dtMinSchedule{} (house event
# tables, read at the START clock of the step they govern); the next dt is
# clamp(min(budgets), lo(t), hi(t)) with the ceiling never below the floor,
# and stepAgain shrinks against the table floor. Absent, the march is 5.303's
# bit for bit. Variants: ceiling table (the case -- the dt sequence IS the
# table), floor table moving past the budget, crossing tables (floor wins),
# the keyless twin, stepAgain floored by the table; plus seven refusals.
add_test(
    NAME verify.transientDtSchedule
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_dt_schedule.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientDtSchedule/case.dict)

# 5.307: OLGA INTEGRATION's STARTTIME -- the march clock starts on a declared
# time; the span is endTime - startTime, every schedule reads the absolute
# clock, the pig's elapsed readouts measure from startTime. The offset twin,
# the absolute-clock valve table, the 5.306 clamp table on the shifted clock,
# the pig origin; plus three refusals.
add_test(
    NAME verify.transientStartTime
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_starttime.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientStartTime/case.dict)

# 5.313: OLGA INTEGRATION's ENDCONTROLLER -- the named pipe's controller
# opening is read after every committed step; when it equals 0 the march
# stops at that clock. The keyless twin, the ESD trip with the firing
# frame's opening 0, the unreachable-setpoint twin, and two refusals.
add_test(
    NAME verify.transientEndController
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_endcontroller.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientEndController/case.dict)

# 5.69 / A7 the solver exit-gate policy as a published contract: the five
# named constants in SolverGates.h equal the documented values, the
# architecture document states each gate by name AND value, the call sites
# reference the constants (no second source), and the gates' measured
# footprints hold -- steadyBinghamYield within 1e-11 of Buckingham's exact
# solution (bracket gate far below its nominal 1e-9 width), tol 1e-16
# bit-identical to the default (inner gates are floors), maxIter 0 fails
# loudly, and the transient march reproduces the exact implicit row with a
# real nonzero drift under 1e-9 (the Newton exits ON its gate, not on a
# fixed point).
add_test(
    NAME verify.solverGates
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_solver_gates.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyBinghamYield/case.dict)

# 5.73 / A6 the annulus cross-section: FB 1958 laminar anchor (f.Re = C(kappa)
# closed to 1e-9, Q to 1e-9), a monotone kappa ladder falling to the circular
# 64, the power-law FB profile (lambda by wall matching) with its own C_pl
# ladder toward 64((3n+1)/4n)^n, Dh-consistent reports at 1e-9 on every tier,
# and loud rejections outside the declaration scope. The circular branch is
# bit-still: the whole pre-existing suite is the witness.
add_test(
    NAME verify.steadyAnnulus
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_annulus.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyAnnulus/case.dict)

# 5.80 / C3 the rectangular duct: the self-derived Fourier-series laminar
# anchor (f.Re = C_rect to 1e-9, Q to 1e-9), a monotone aspect ladder from the
# parallel-plate 96 to the square 56.91, a series-free 2D FD Poisson
# cross-check (Richardson to 1e-5), a symmetric rotated twin, Dh-consistent
# reports at 1e-9 on every tier, and loud rejections outside the declaration
# scope. The circular branch is bit-still: the whole pre-existing suite is the
# witness.
add_test(
    NAME verify.steadyRectDuct
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_rect_duct.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyRectDuct/case.dict)

# 5.87 / C3 increment 2 the eccentric annulus: the bipolar-coordinate section
# solve as the laminar anchor (f.Re = 2 Dh^2 A/K_geom against an independent
# spectral re-solve to 5e-6, Q = dp K_geom/(mu L) to 5e-6, and the two read back
# as ONE K_geom at 1e-9), Fredrickson-Bird as its strict e -> 0 member, a
# domain-monotonicity bracket from two concentric closed forms around every arm,
# an invariant area and Dh on every tier, the turbulent Churchill member
# recorded as shape-blind, and loud rejections outside the declaration scope --
# including the transient and two-fluid rows refusing the same key. The
# concentric and circular branches are bit-still: the whole pre-existing suite
# is the witness.
add_test(
    NAME verify.steadyEccentricAnnulus
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_eccentric_annulus.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyEccentricAnnulus/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-twofluid>)

# 5.89 / D1 increment 3 the IPO gas-lift valve: the bellows force balance
# re-derived from the case's own dome, area ratio and spring at each arm's
# solved tubing pressure (Pvo, Pvc, spread, PPE and the test-rack opening to
# 1e-9), the isentropic nozzle re-integrated off the table's own density with
# its throat ratio located by searching the flux maximum rather than quoting it
# (1e-9 on every passing rate), and the identity that makes the exponent a
# tested number: 1/(k-1) instead of k/(k-1) still gives a smooth, still-flat
# flux, and moves the mis-priced choked arms by 1.6%. Ten arms give all three
# dispositions and both throat states; the choked trio is bit-identical across a
# megapascal of back pressure; R moves the thresholds and cancels out of the
# throughput; one spring knob walks open -> in-spread -> shut with Pvc rising by
# exactly St(1-R); a shut arm holds its tubing at the shoe; and the marching
# arms and the manifold close on the printed rows. Untouched paths are bit-still
# -- the standing suite is the witness.
add_test(
    NAME verify.steadyGasLiftValve
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_gas_lift_valve.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyGasLiftValve/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-twofluid>
        $<TARGET_FILE:chflow-1d-nodal>)

# 5.90 / D1 increment 4 the subsurface rod pump: the four statements -- the
# string's buoyed weight, Fo = A_p dp on the differential the network itself
# solved, Hooke's df = Fo L/(A_r E) and Seff = S - df -- re-derived from the
# case's own geometry, densities and port pressures on ten arms (all 17 printed
# fields to 3.7e-11 relative), the card drawn as the parallelogram its four
# printed numbers fix and its shoelace area closed on the printed work, the
# downhole card squared into the 0..Fo rectangle, the counterbalance at its
# mid-height and the whole load re-summed term by term from the annulus level,
# both static heads and both column frictions. The three dispositions are all
# there (8 full / 1 stalled / 1 no-load); one compliance L/E walks two string
# gauges; a rod-density change moves only the datum; an imposed feed finds its
# own differential; and every marched column re-integrates to its printed dp.
# A pump row is a point element and refuses geometry, a wall law, every other
# element's keys and all three other solvers. Untouched paths are bit-still --
# the standing suite is the witness.
add_test(
    NAME verify.steadyRodPumpCard
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_rod_pump_card.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyRodPumpCard/case.dict
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-twofluid>
        $<TARGET_FILE:chflow-1d-nodal>)

# 5.140 / G9 the three new point elements on their own closed forms: the jet
# pump's constant-area mixing momentum balance (the perfect square plus the
# friction line) recomputed to 1e-9 in both solve modes, the PCP's kinematic
# displacement minus its declared slip line with power = q dp, and the
# plunger gas lift's batch schedule -- integral equals the declared volume,
# window equals (t mod T) < w, thresholds and nozzle cap are the 5.89 laws
# at depth. Negative areas, rpm 0, negative slip, oversized windows and
# out-of-envelope rates are refused loudly.
add_test(
    NAME verify.g9PointElements
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_g9_point_elements.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/g9PointElements/case.dict)

# 5.331 (gap close-out): the pump design-diagnostic layer. The rod-pump
# ratings (pumpDesign{} in the steady network) and the ESP motor rating
# (motorPower in the point-element esp{}) are pure arithmetic on the cards /
# BEP solutions the base solve already reports; the checker re-derives every
# ratio and flag from the same run, ties the RP_FLOOD stress to the declared
# rodDiameter and grades the refusals and the byte identity.
add_test(
    NAME verify.pumpDesign
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pump_design.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyRodPumpCard/case.dict)

# 5.156 / P10 the separator and the compressor as steady equipment: the
# separator's flash allocation is re-derived from the shipped Standing/VB/
# DAK restatement with the per-component mass balance and entrainment, the
# compressor's two catalog modes are checked against the closed anchor
# W = m Z R_spec T1 (k/(k-1)) (PR^((k-1)/k) - 1) with the eta=1 vs eta=0.9
# direction, and the network pipe key's boost rides inside the same 24-segment
# Churchill march the checker re-runs itself. Every out-of-envelope
# declaration on both grammars is refused loudly.
add_test(
    NAME verify.steadyEquipment2
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_equipment2.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyEquipment2/point.dict
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyEquipment2/network.dict)

# 5.278 the beam pump: swept displacement Q_th = A_p S N with three
# independent efficiency arms -- Hooke's rod stretch, the polytropic gas
# interference factor, the Stokes slip line -- re-derived to 1e-9 on six
# arms including NO-LOAD and STALLED dispositions; out-of-envelope
# declarations refused.
add_test(
    NAME verify.steadyBeamPump
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_beam_pump.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyBeamPump/case.dict)

# 5.279 the ESP: the BEP-anchored quadratic curve mapped by the affinity
# laws (q' = r q, H' = r^2 H, P' = r^3 P) with the homogeneous mixture
# density pricing the head; the triple and the shutoff anchor are locked
# directionally; out-of-envelope declarations refused.
add_test(
    NAME verify.steadyEspPump
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_esp_pump.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyEspPump/case.dict)

# 5.280 the reciprocating compressor: swept volume as kinematics, the
# clearance volumetric efficiency eta_v = 1 - C (PR^(1/n) - 1), the
# isothermal n = 1 limit, the NO-DELIVERY disposition and the enthalpy
# integral power -- all closed forms, refused out of envelope.
add_test(
    NAME verify.steadyRecipCompressor
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_recip_compressor.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyRecipCompressor/case.dict)

# 5.281 the choke family: the isentropic nozzle pinned at its own bracket
# maximum r* = (2/(k+1))^(k/(k-1)) and the flashing liquid pinned at
# p* = p_vap -- both transition points closed forms; the choked arms are
# identical across a megapascal of back pressure; refusals loud.
add_test(
    NAME verify.steadyChokes
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_chokes.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyChokes/case.dict)

# 5.282 the ICD/AICD and the perforation set: dp = a q + b q^2 superposed
# and inverted in closed form (the positive quadratic root) with the
# round trip printed and closed; the AICD gas arm moves one coefficient;
# the perforation is Bernoulli over the open-hole area; refusals loud.
add_test(
    NAME verify.steadyIcdPerforation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_icd_perforation.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyIcdPerforation/case.dict)

# 5.283 the DP flow meter and the gas-lift valve: Bernoulli through the
# bore with the velocity-of-approach factor and the ISO 5167-2
# expansibility, beta outside (0,1) refused loudly; the IPO bellows
# balance and the isentropic port re-derived on the same driver.
add_test(
    NAME verify.steadyFlowMeter
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_flow_meter.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyFlowMeter/case.dict)

# 5.463 (D1): completion devices (ICD / perforation / DP meter) brought onto
# the steady network row; closed-form conductance audited against a device-only
# finite difference, tangent-vs-secant pinned on the ICD quadratic, and the
# out-of-range declarations refused loud.
add_test(
    NAME verify.deviceNetwork
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_device_network.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/deviceNetwork/case.dict)

# 5.464 (D2): closed-form device slopes for the registered steady machine
# families (centrifugal pump / PCP / jet pump / valve loss, plus the
# compressor ratio law formula-side), each audited against a device-only
# finite difference with tangent-vs-secant pinned on the pump quadratic. The
# row friction / march slope stays on the retained conductance probe; this
# audit grades the device contribution only.
add_test(
    NAME verify.deviceAnalyticDeriv
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_device_analytic_deriv.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/deviceAnalytic/case.dict)

# 5.645 (G1): MAP pump map and PGL pressure source on the steady network
# (monotone table gate, segment slope as analytic conductance / source Jacobian).
add_test(
    NAME verify.networkMapPgl
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_map_pgl.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkMapPgl/case.dict)

# 5.646 (G2/G3): friction-leg boundary, probe-free parity and L1 refusal.
add_test(
    NAME verify.networkG2G3
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_g2_g3_evidence.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/deviceAnalytic/case.dict)

# 5.74 / A2 gel strength and sub-threshold creep in the transient row: the
# gel arm opens exactly on the latch recursion's predicted layer (22 layers
# after the plain twin -- the restart pressure as calendar), the creep arms
# answer pi d^4 drive / (128 mu_eff L) at every step of the 600-step march
# and stay linear at 1.25x, the never-opening wall stays 5.49's Q = 0, the
# opened walls park on 5.46's Buckingham law, and the five declaration
# scope violations are refused loudly. A zero declaration is the old row
# bit for bit -- the standing suite is the witness.
add_test(
    NAME verify.transientGelCreep
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_gel_creep.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientGelCreep/case.dict)

# 5.70 / A3 the momentum-flux factors betaIn/betaOut, declarable on a
# non-coupled transient pipe: the row charges rho*(betaOut - betaIn)/A^2 *
# q|q| -- the same account a coupled interface installs (5.43), now owned by
# the case. Three geometrically identical pipes separate by the declaration
# alone (billed slower, refunded faster, every state on the implicit row's
# quadratic in closed form), the term flips sign with q|q| (driven backwards
# bit-identical in |q|), yield + beta share one row (bisection in wall
# stress), a held pipe reports NO account (Q = 0 kills it, 5.50's statement),
# and a factor below 1 or a coupled pipe declaring beta is refused. No
# declaration means the old row bit for bit.
add_test(
    NAME verify.transientBetaMomentum
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_beta_momentum.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientBetaMomentum/case.dict)


# 5.51 the published laminar-turbulent locus of a yielded pipe, read off the
# pipe's own wall law. The turbulent-yield FRICTION closure could not be
# transcribed with its constants intact, so nothing is re-priced here: what
# lands is He, Re_B, the three published bands of Re_B,t(He), and the one number
# that is the pipe's own physics -- the drop dp_t its 5.46/5.47 law asks for at
# the locus rate. Asserted as geometry + fluid rather than state (twins at
# different drops bit-identical), against the bands' own fits, through the
# identity Trel = Re_B,t / He^0.5 (which forces Trel = 25 across the He^0.5
# band and 80 He^-0.10 in the mid band), and inert on the answer (every rate
# still the exact root of the asked drop, f Re_B g = 64 past the locus, the
# tau_0 -> 0 pipe on its Newtonian twin times the bracket's own factor). The two
# band joins are measured, not smoothed: 1e5 steps down 1.17%, 1700 steps down
# 25.3% because the paper's bridging Eq (17) is unread
add_test(
    NAME verify.steadyYieldTransition
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_yield_transition.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyYieldTransition/case.dict)

# 5.52 the valve *timetable* on the same row as the yield wall's static branch --
# which is the cell 5.50 put in its own boundary 3 and 4. The two switches on
# that row are read from different places: the latch compares the drive (which
# carries no K) with 4 tau_0 L/d, while the schedule only prices the term the
# moving row pays. So a closing valve can move the stop step (54 / 72 / 184 for a
# ramp ending at 0.15 / 0.6 / never, and monotone in it) but cannot cause it, a
# ramp that arrives after the wall already stopped the pipe is invisible in all
# 2001 printed tokens and in all 2001 latch flags, no schedule wakes what the
# wall holds while its Newtonian twin returns to its own rate, and a pipe already
# held at rest prints the schedule-free trace string for string. Above the
# threshold the valve is a discount and not a refusal: K = 1e6 is worth 9.8x the
# whole drive there and still holds nothing. Sampling convention is settled the
# cheap way -- the app stops on the t + dt step, the t variant is still moving one
# step later, and for a ramp that never overlaps motion the two are one trace
# (0.000e+00 apart). All 12 x 2001 states reproduce this file's own recursion of
# both laws to 2.14e-09 relative on the moving states and 2.67e-15 m3/s in
# absolute units, and the settled row meets the steady kernel with every valve
# frozen at its end-of-schedule K (2e-9), with no dpValve field on a pipe
# reporting Q 0
add_test(
    NAME verify.transientYieldValveSchedule
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_valve_schedule.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldValveSchedule/case.dict)

# E3: multi-segment valve/source event tables. The checker reverse-solves the
# implicit momentum row for K(t+dt) and the node continuity row for rate(t+dt)
# across the marched trace, verifies the equal-time STEP, the closed-window
# choke, the trailing holds, and thirteen loud rejections. Zero-declaration
# invariance is witnessed by the transient family regressions above.
add_test(
    NAME verify.transientMultiSchedule
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_multi_schedule.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientMultiSchedule/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientMultiSchedule)

# E7a (§5.177): transient wellbore equipment -- SSSV seal / choke orifice /
# ESP affinity+lag, opt-in and reverse-solved from the marched trace by the
# checker (the printed element lines are re-derived from the case text, never
# trusted). Zero-declaration twin + 11 loud rejections.
add_test(
    NAME verify.transientWellboreEquipment
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_wellbore_equipment.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientWellboreEquipment/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientWellboreEquipment)

# 5.53 the free node between them: the yield wall's static branch, a valve
# timetable and a node pressure the solve has to find -- the cell 5.50 put in its
# boundary 4 and 5.52 in its own boundary 2, which needed no kernel change, only
# a case file that stops pinning both ends. Nine pairs, each a held yielded pipe
# into a floating node and a Newtonian bleed out of it. The drive the latch
# compares against is now whatever the network says, so a *neighbour's* schedule
# owns the release: the step goes 253 / 299 / 1830 for K = 0 / 5e3 / 1e6 on the
# bleed and a 1e8 valve pushes it past the end of the run, a ramp that lands
# before the drain gets there cancels it and one that lands after is invisible
# until the sampled t + dt steps inside it, and a neighbour that seals and then
# reopens wakes the wall at step 1290 -- 0.578 s after the schedule first moved
# anything, because the network, not the valve, is what reaches the node. On the
# held pipe's own row the same two prescriptions release on K0's step with an
# identical node history and cost rate only from the first moving state. The wall
# answers one number: all 7 releases happen at 21990.9 - 21999.2 Pa against
# pA - 4 tau_0 L/d = 22000 Pa across three decades of K and two schedules, and
# none re-latches -- the three pairs whose neighbour seals after the release peak
# at 21980.9 - 21983.0 Pa and the steady kernel settles those same nodes at
# 20450.6 - 21634.2 Pa, all below it. All 9 x 2001
# states of the 4 s run and both pairs of a 30 s run (15000 marched steps)
# reproduce this file's own copy of the two rows, the node row and the sampled K
# (worst 1.51e-09 relative, 1.10e-16 absolute), and every floating node closes to
# the solver's own 1e-11 exit criterion -- a held pipe enters continuity as the
# forced zero it prints. Against the steady kernel the nine settled rates are this
# file's bisection to 2.0e-8 with dp_h + dp_b = 1e4 Pa to 4e-9, dpValve = K rho
# Q^2/(2 A^2) to 2.4e-12, the three all-open placements on one rate and the four
# placements of one 1e8 on another within 1.1e-8 -- while the node the valve sits
# opposite splits by exactly that valve's 1603.08 Pa drop. Held for 4 s is the
# calendar: the same pairs trickle at 6.1015e-08 m3/s with no latch in the way,
# the 30 s march hands R1 back at t = 24.25 s (entry drive 7999.48 over 8000) and
# K8 is still 304.35 Pa short at 30 s with its node falling monotonically at
# 102.55 Pa/s, which is that drain's own rate over the node's compliance
add_test(
    NAME verify.transientYieldValveNodeRelease
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_valve_node_release.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldValveNodeRelease/case.dict)

# 5.54 the branching node under the latch: two yielded walls on ONE free node, a
# scheduled drain, and the two cells 5.53 had to declare unreachable -- its
# boundary 2 (a node with more than one pair) and its boundary 6 (a latch that
# closes again after it opened). Seven arms, 13 yielded walls, 8 Newtonian pipes,
# 9 nodes, and no kernel change: the node row was already degree-generic, the
# entry latch was already a test on Q_prev == 0, and the in-step clamp was
# already there. The second wall gives the node something the first never had, a
# ceiling: while the weaker wall flows the limit is *that* wall's release
# pressure, so every stronger wall crosses it from below and can be put back to
# sleep. The latch reads one number in both directions -- 14 release events on 11
# walls caught 1.00 - 16.54 Pa over 4 tau_0 L/d and 3 re-latches 3.10 - 3.55 Pa
# under the same number, 17 flips in the file, so there is no hysteresis to fit.
# Who re-latches is an ordering, not a
# calendar: Sa 8000 under Wa 6000, Wt/Ws 6000 under Ts/Tt 4000, and arm `i`'s two
# identical 8000 walls re-latch neither, as arm `u`'s single wall re-latches
# nothing. The inequality predicts two walls the file refuses, each for its own
# reason: arm `t`'s 8000 wall is never asked (its node bottoms at 22593.53 Pa,
# 593.53 Pa high) and arm `e`'s never comes back under (the largest node after
# its release is 21979.46 Pa, 20.54 Pa short of 22000, and its steady destination
# 620.27 Pa short). The ceiling is a wall pressure only when the weakest inflow is
# a wall: arm `p`'s Newtonian neighbour makes it pA, and its wall gets no closer
# to the drive it needs than 5101.52 Pa of 8000. The held row is silent in the
# strongest sense the print allows -- arm `t` is arm `s` plus a wall that never
# wakes, and the two agree to 0.0 Pa on the node and token for token on every
# flowing pipe, in the transient and in the steady kernel (Ft = Fs = 22657.9280).
# 23000 states of the 4 s and 18 s runs reproduce this file's own three rows, node
# row and sampled K (1.36e-09 relative on rates, 7.83e-12 on pressures, no latch
# flag differs), all 19658 held states print the single token 0, and the node
# balance closes to 4.951e-14 m3/s on the printed tokens alone. The calendar buys
# 7001 steps of seal: arm `a`'s weak wall is 1048.65 Pa under its release pressure
# after 2 s and still 394.36 Pa under it after 14 s, the per-thousand-step shrink
# fallen to 0.99392, while the same window hands the strong wall 7295 steps of
# sleep -- `not yet` and `not ever` are the same asymptote read at two times
add_test(
    NAME verify.transientYieldValveBranchRelease
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_valve_branch_release.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldValveBranchRelease/case.dict)

# the same latch seen from the OTHER side of the node: 7 arms, 14 yielded walls
# and 19 pipes marched 2001 + 9001 states, where a drain wall's drive is
# `pF - pB` and the free node is the upstream end. 8 flips (5 wakes, 3
# re-latches) and the re-latching law is measured, not assumed -- Sa by Wa
# (8000 by 6000, inflow side), Wz by Tz and Wb by the NEWTONIAN drain Db (both
# outflow side): a wall is re-latched iff a row on the same side of its node has
# a strictly smaller threshold, and the 11 walls with no such carrier never
# re-latch. The floors are approached and never reached: Ff 303.12 Pa above
# pB + 6000 at 4 s and still 82.54 Pa at 18 s, Fz 292.22 -> 60.44 Pa, arm z's
# per-thousand-step shrink 0.43708 -> 0.73507. The dead band is a fixed point of
# the WHOLE solve -- Fd prints 27000.0 in all 2001 states -- and steady says the
# same arm has an EXACT solution (iterations=0 residual=0, converged) at four
# nodes that are the solver's own guess 25000; the seven rows and four nodes are
# token-identical in the 7-arm and 3-arm files, so what keeps Newton from
# converging there (iterations=200, residual 0.0321364485 = arm a's node
# imbalance at the sources' 6e-5 scale) is the two arms that flow, and at
# maxIter 50000 Fa creeps to 21379.7317 Pa with residual 2.6336e-11 -- a rate,
# not a refusal. Every node row closes on the printed tokens alone to
# 4.961e-14 m3/s, under one unit of the last printed pressure digit
add_test(
    NAME verify.transientYieldValveSplitRelease
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_valve_split_release.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldValveSplitRelease/case.dict)

# the dead band itself, swept from the inside: 12 arms, 24 yielded walls, the
# free node's OWN initial pressure walked across [pA - 4 tau_0 L/d, pB + 4 tau_0
# L/d] = [22000, 28000] with the kernel untouched.  6 arms parked (both edges
# included -- `<=`, not `<`: Fd prints 22000.0 in all 2001 states and Fh 28000.0)
# and 6 sliding (3 below, 3 above, mirrored token-for-token: Fa + Fk = 50000 Pa
# at every one of 2001 states, max 0 Pa off, identical rates).  Boundary bracketed
# to 1 Pa on each side: Fc 21999 -> 21999.00196 moves, Fd 22000 (drive 8000 =
# threshold 8000) holds; Fi 28001 moves, Fh holds.  Nothing overshoots -- 20001
# states put the closest slider 0.9807 Pa above its floor.  The approach is a 1/t
# tail whose coefficient comes out of the documented Bingham near-threshold
# quadratic (both the constant and linear terms of 1 - 4t/3 + t^4/3 cancel at
# t=1), k_Q = 4.9087e-13 m3/(s Pa2) so 1/gap gains 4.9087e-4 Pa-1 per second:
# measured slopes land within 1.45%, the integrated 40 s arrival within 3.62%,
# d ln Q / d ln gap = 1.9647 - 1.9974, and the per-2 s shrink climbs 0.22988 ->
# 0.89994 toward 1 without ever reaching it.  A wall that woke never re-arms
# (smallest printed waking rate 4.78156e-13 m3/s), the calendar cannot park a
# slider (arm m == arm f token-for-token while K hits 1e8), and the band is local:
# a 3-arm file reproduces the parked arm's tokens exactly and the sliders to one
# printed quantum.  Steady pays zero on all 22 rows and leaves every swept node at
# the solver's own guess 25000 Pa -- which is the band centre by arithmetic,
# (pA - thr + pB + thr)/2 = (pA + pB)/2, so the blind default is always parked
add_test(
    NAME verify.transientYieldParkingBand
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_parking_band.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldParkingBand/case.dict)


# 5.57: does the dead band know the flow index?  Herschel-Bulkley walls
# (yieldStress 2 Pa with flowIndex / consistency set per pipe) parked at the
# same 8000 Pa threshold for n = 0.5, 1, 2: yieldThresholdPa is 4 tau0 L/d and
# reads no rheology, so the desk -- 25000 / 22000 / 28000, one token each over
# 2001 and 20001 states, and arms b/c HELD at i=1 with drive exactly 8000 -- is
# index-blind while everything downstream of the latch is not.  The HB section
# integral reproduces the tokens from the FIRST decided step on every sliding
# arm (1312 sampled rates per index, worst relative error 4.698e-07 / 3.612e-07 /
# 2.874e-07) and at n=1 the general bracket is 5.56's Bingham bracket to 6.3e-16.
# The first row is the ramp: inertia takes 539.5 / 1635.8 / 1821.0 Pa of the
# 8000 Pa drive (6.7 / 20.4 / 22.8%), monotone in n, so the wall starts at
# 2.365 / 2.091 / 2.045 instead of the rest-state 2.500.  The decay is a
# geography, not a number: the bracket's own d ln Q / d ln gap reads 3.000 /
# 2.000 / 1.500 one nanoPa above yield -- exactly (n+1)/n -- and 2.000 / 1.000 /
# 0.500 five thousand yield stresses above it -- exactly 1/n -- while the real
# trajectories only ever cross between, with 18/26/34 chords strictly inside
# (1/n, m) and each one within 0.027% / 3.922% / 2.023% of the bracket's own
# chord over the same two gaps.  The near-edge arms read m off their own kernel:
# 1.99976-1.99983 at n=1, 1.49985-1.49995 at n=2 (0.012% / 0.010% of m), and at
# n=0.5 they contribute NO chord at all because a 1 Pa start moves less than one
# printed quantum in 40 s.  The straight line moves from 1/gap to gap^(-1/n):
# measured slopes 1.66666e-08 / 4.90772e-04 / 1.46335e-02 per Pa per second
# (1.859% / 0.021% / 0.011% off the leading term A_n/n, and at n=1 that is 5.56's
# 4.9087e-04) -- the (n, K) pair moves that rate by 2.9e4 from n=0.5 to n=1 and
# by another 30 to n=2 while the band does not move at all.  Same 1 Pa start, 40
# s later: gap 1.000 / 0.981 / 0.398 Pa.  Mirror arms d/f and e/g are
# token-for-token identical (pressures sum to 50000 within 0.0e+00), the latch
# never re-arms (smallest waking rate 8.18e-18 / 4.72e-13 / 7.35e-12 m3/s), all
# 14 static-hold flags at t=0 read 0 (the scan must start at i=1), and the
# steady kernel is as index-blind as the transient one: six rows print Q 0, three
# nodes print 25000, iterations=0
add_test(
    NAME verify.transientYieldIndexParkingBand
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_index_parking_band.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldIndexParkingBand/case_5.dict)


# 5.58: once the band is index-blind, what can a calendar touch?  Ten HB arms per
# index (n = 0.5 / 1 / 2) share one 4 s clock carrying valveClose(0.5 -> 1.0,
# closedK 1e8) + valveOpen(2.0 -> 2.5) on some of their rows.  The desk and the
# latch never see the calendar: 25000 / 25000 / 22000 / 28000 each hold ONE token
# over 2001 states at every index, arm h (schedule on BOTH rows) is arm a
# token-for-token in 2001 node + 2001+2001 rate tokens because a held row becomes
# Q = 0 before kv is read, and arm b is still HELD at i = 1 with drive exactly
# 8000 while K(t) sweeps to 1e8 behind it.  The armed row's own arithmetic closes
# only with the valve term: the HB section integral reproduces its printed rate
# from the FIRST decided step to 3.757e-10 / 1.001e-09 / 8.235e-10 with
# K(t)rho|Q|Q/2A^2 moved off the drive and to 6.4e-01 / 1.4e+01 / 1.9e+01 without
# it.  One calendar, three latencies: armed and unarmed rows agree through steps
# 0-250 (K = 0 there, `valve 0`), the far slider leaves its twin at step 251 --
# the first sample past closeStart, K = 4.000e+05 -- at every index, while the
# 1 Pa armed arm leaves it at step None / 757 / 268 (n = 0.5 / 1 / 2).  What the
# closed valve costs, per index: the rate at t = 1.5 s is throttled 1.59x / 7.22x
# / 8.20x and the approach loses 24.1797 / 279.2209 / 253.1707 Pa of 167.8146 /
# 1540.2417 / 1822.4064 Pa (14.4% / 18.1% / 13.9% -- the fraction is the
# calendar's, the distance is the index's), and the money is real: the valve term
# peaks at 323.0 / 2483.1 / 3701.8 Pa, i.e. 4.0% / 31.0% / 46.3% of the 8000 Pa
# threshold the latch reads, monotone in n, while the wall stress the armed row
# implies stays within 3.1822% / 10.2906% / 11.1758% of its unarmed twin's.  With
# K back to exactly 0 the debt is repaid, strictly and monotonically, at an
# index-dependent rate -- 8.3% / 59.6% / 70.2% by t = 4 s -- and in every one of
# the 750 post-open states the armed arm flows FASTER than its twin (1.03..1.04 /
# 1.59..3.57 / 1.93..5.31x) because the same law is handed more drive.  The band
# itself does not move at any index: no arm reaches 22000 or 28000 (nearest
# 0.89252 Pa at n = 2, a full 1.00000 Pa at n = 0.5) and no throttled row ever
# re-arms -- smallest rate 8.1797e-18 / 4.8957e-13 / 2.6280e-11 m3/s.  Mirror e/f
# is token-for-token exact (nodes sum to 50000 within 0.0e+00, 2001/2001 rates
# identical) because |Q|Q is odd, all 20 t = 0 flags read 0, and every node row
# closes on the printed tokens alone to 4.9163e-14 / 4.9640e-14 / 4.9382e-14 m3/s.
add_test(
    NAME verify.transientYieldIndexValveBand
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_index_valve_band.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldIndexValveBand/case_5.dict)


# 5.59: the re-latch moved onto an HB wall -- 5.54's two-way latch rewritten with
# (n, K) = (0.5, 1.0) / (1.0, 0.1) / (2.0, 0.02), 4 arms x 10 pipes x 6 nodes,
# 2001 states, and NO kernel change (threshold :28-:31, holdsStatic :40-:43,
# in-step clamp :353-:355, degree-generic node row :395-:416).  The desk is as
# index-blind as 5.57 said: Wa's flag changes at 1 and 180, arm u's lone wall at
# 1 and 318, arm p's at 1 only -- the same three integers in all three tiers --
# and Fa / Fu print ONE token for their first 180 / 318 states in all three files.
# The arrival is not: arm a's 8000 Pa wall wakes at step 318 / 333 / 343
# (0.636 / 0.666 / 0.686 s, a 25-step spread) on entry drives 8001.7883 /
# 8006.1182 / 8000.6927 Pa, each the first above the threshold and each within
# 80 Pa of a number no tier can see the inside of.  A sleep needs BOTH halves of
# :340-:360, and the coast between them is the law's: at n = 1 the drive falls
# under 8000 at step 507 and the flag flips there (lag 0); at n = 2 the drive is
# already under at 465 while the row still prints 7.28766e-09 m3/s and the flip
# only comes 7 steps (1.4e-02 s) later.  At n = 0.5 the desk is never asked -- the
# smallest entry drive after the wake is 8001.7883, and the sealed window's best
# node is 21400.49321 Pa against the 22000 Pa release pressure, 599.507 Pa short,
# while n = 1 / n = 2 overshoot by 1192.446 / 1544.178 Pa.  The race is supply
# vs leak at the first sealed state: 1.30083e-07 / 1.83744e-06 / 2.0945e-06 m3/s
# against 5.43469e-08 / 6.73837e-08 / 7.0236e-08, ratio 2.394 / 27.268 / 29.821,
# and the node climbs 108.2611 / 1210.4094 / 1391.8863 Pa before the reopened
# drain takes over.  Every unheld step with a root closes on the HB section
# integral (worst 1.957e-08 / 4.561e-07 / 4.429e-08 relative on Sa) and in the
# whole run EXACTLY ONE unheld step implies a sub-yield stress -- step 506 / 471,
# one before the clamp -- so holding is a lost root, not a residual.  n = 1 with
# K = mu is 5.54's wall written twice: identical flags, ladders [1, 333, 507, 1530]
# and [1, 318] in both files, nodes within 1.0e-07 Pa, and bit-identical tokens on
# the arm whose wall never wakes.  87 judgments, three case files, 0 kernel lines
add_test(
    NAME verify.transientYieldIndexValveRelatch
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_index_valve_relatch.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldIndexValveRelatch/case_5.dict)

# 5.60: the tau_0 x flowIndex cross 5.57 and 5.59 both left empty -- 4 arms x 3
# tiers = 12 cells, strong wall tau_0 = 1.75 / 2.0 / 2.25 / 2.5 against a 1.5
# neighbour, 12 pipes / 6 nodes / 2001 states per file, NO kernel change
# (threshold :28-:31, desk :40-:43, clamp :353-:355, node row :395-:416).
# The desk is blind to BOTH axes: all twelve weak walls release at step 180 in
# all three tiers, and the four arms of a tier are the same strings until the
# earliest strong wake (239 / 240 / 241).  The re-latch is a WINDOW in tau_0, not
# a half-line: the census is 4 SLEPT (n = 1 / 2 at tau_0 1.75 and 2.0), 2 AWAKE
# never asked (n = 0.5 at 1.75 / 2.0, smallest entry drive 7005.6287 / 8001.7883),
# 1 LATE (n = 0.5 at 2.25 wakes at 1479, 129 steps AFTER the seal broke) and
# 5 NEVER (tau_0 2.25 / 2.5 at n = 1 / 2, 2.5 at n = 0.5).  The two axes buy
# different things: tau_0 moves the release pressure 3000 Pa and the sealed
# window's best node only 51.36260 / 45.20672 / 44.18058 Pa, while n moves the
# best node 2138.60589 / 2143.68512 / 2145.78792 / 2145.78792 Pa at fixed release
# -- a ratio of 41.6, and the four n-spreads agree within 7.18202 Pa.  A positive
# margin is NOT a sleep: n = 0.5 arm c tops out 397.040 Pa ABOVE its release
# pressure and still never sleeps, because it was held for all 851 sealed states.
# The coast is the law's AND the threshold's: lag 0 / 0 at n = 1, 5 / 7 at n = 2.
# Every unheld step with a root is the HB section integral (worst 1.876e-06
# relative, n = 1 arm a at 961) and the only sub-yield unheld step in a sleeping
# cell is the one before the clamp (962 / 506 / 708 / 471).  Arm b is 5.59's arm a
# in a new file: identical flags and ladders, nodes within 1.0e-07 Pa, rates worst
# 1.780e-08 relative; all 12 node rows close on printed tokens alone to
# 4.9661e-14 m3/s, all 24 t = 0 flags read 0, smallest decision gap 129 steps.
# 146 judgments, three case files, 0 kernel lines
add_test(
    NAME verify.transientYieldTauIndexRelatch
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_tau_index_relatch.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientYieldTauIndexRelatch/case_5.dict)

# 5.61 -- source schedule x HB yield wall x drain valve. New kernel hook:
# `sources{ <name> { node N; schedule { openRate; close { start; end; }
# open { start; end; } } } }`, mirror of valveClose / valveOpen on a pipe,
# evaluated at the same implicit new time level t + dt (transient.cpp:125-:145
# shared ramp helper, sourceRateAt; :329-:337 per-step reset+sum into
# nd.source; :400 node balance; :480 liquid inventory with the per-entry
# fraction sum nd.sourceLiquid = sum q_i * f_i).
# Parser rejects `sources` entries with neither `rate` nor `schedule`. The
# desk (transient.cpp:40-:43) and clamp (:353-:355) are schedule-blind, so
# the release step (318) is identical in case_off and case_on; the schedule
# only moves the re-latch and re-release steps.
# case_off transitions: [1, 318] (events(), 2 entries).
# case_on  transitions: [1, 318, 531, 1466] (events(), 4 entries).
# Release drive 8006.59 Pa > threshold 8000, one step earlier 7999.38 Pa.
# HB section integral worst 1.4e-8 rel, node closure worst 1.2e-7 Pa/step,
# 600-state prefix bit-for-bit identical across the two files.
# 6423 judgments, two case files, 0 kernel lines (counted at the next hook).
add_test(
    NAME verify.transientSourceYieldWake
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_source_yield_wake.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientSourceYieldWake/case_off.dict)

# 5.62 -- band edge: pB lowered from 20000 to 19500 so arm d (n=0.5, tau_0=2.5)
# wakes for the first time. Zero kernel change -- the same holdsStatic, in-step
# clamp, and degree-generic node row as 5.49/5.54/5.60. The only move is the
# sink pressure, which lets the node drop below the release floor pA - 4 tau_0
# L/d = 20000 Pa that was asymptotically unreachable at pB = 20000.
# pB scan at n=0.5: 19800->NEVER, 19780->4 states, 19760->61, 19740->103,
# 19720->136, 19700->163, 19500->313 flowing states out of 2000.
# Arm c in n=0.5 now has re-latch cycle: release 388, re-latch 929, re-release
# 1390 (was release 1479, no re-latch in 5.60).
# Node Fd at step 2000: 19752.84 Pa (below 20000 threshold floor, only possible
# because pB = 19500 < 20000).
# Weak walls release at same step [1,1,1,1] across all tiers -- the desk is
# blind to the far-end boundary.
# 84 judgments, three case files, 0 kernel lines
add_test(
    NAME verify.transientYieldTauIndexBandEdge
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_yield_tau_index_band_edge.py
        $<TARGET_FILE:chflow-1d-transient>)


# drift-flux holdup (Wallis and Zuber closures), sealed-pipe gravity
# segregation, laminar pressure-driven start-up, dynamic-slip segregation
# and holdup (transported slip state + interfacial drag), liquid wall
# rheology (5.75) and the distributed static-wall latch (5.77)
foreach(tcase twoFluidFront twoFluidSteadyHoldupWallis
              twoFluidSteadyHoldupZuber twoFluidSettling
              twoFluidPressureLaminar twoFluidDynamicSlipSettling
              twoFluidDynamicSlipHoldup twoFluidCompressibleHoldup
              twoFluidWellChain twoFluidHydrateSealed twoFluidHydrateFlow
              twoFluidJunction twoFluidNetworkSpan
              twoFluidEntrained twoFluidFullMomentum
              twoFluidSlugPulse twoFluidPressureFull
              twoFluidRheology twoFluidPressureYield twoFluidTerrain
              twoFluidTerrainSlug)
    string(REGEX REPLACE "^twoFluid" "" mode ${tcase})
    string(TOLOWER ${mode} mode)
    add_test(
        NAME verify.${tcase}
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid.py
            $<TARGET_FILE:chflow-1d-twofluid>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/${tcase}/case.dict
            ${mode})
endforeach()

# 5.489 (NETLOOP): general loop/ring topology in the distributed two-fluid
# branch network. A junction inherits its pressure reference through the
# span-pipe graph (each connected component needs one fixed-pressure far
# end), non-local junctions are warm-started from the steady laminar
# conductance solution, and a span branch declared opposite to the flow is
# supplied through its outlet with orientation-signed phase rates. The
# checker solves the coupled laminar ring transient independently, anchors
# the nodal steady state, and holds the closed-ring no-reference refusal.
add_test(
    NAME verify.twoFluidNetworkLoop
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_network_loop.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidNetworkLoop/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidNetworkLoop/caseClosedRefused.dict)
set_tests_properties(verify.twoFluidNetworkLoop PROPERTIES TIMEOUT 120)

# G8 emulsion mixing viscosity + G5 thermodynamic hydrate inhibition
# (benchmark_alignment gap list): the mixing law on the transported water
# cut, the Hammerschmidt-offset equilibrium line, the dry-line identity and
# the loud rejections.
add_test(
    NAME verify.twoFluidEmulsionInhibitor
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_emulsion_inhibitor.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidEmulsion/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidInhibitor/case.dict)

# EMULINV (5.526): emulsion phase inversion (dispersed-phase type switch at
# the declared water cut) and the Krieger-Dougherty law with declared
# packingLimit/intrinsicViscosity. The checker pins the reported muEff
# against an independent evaluation of the formula, the exact >= threshold
# switch, the richardson symmetry, the inversion-off byte identity with the
# pre-5.526 report and the loud rejections.
add_test(
    NAME verify.twoFluidEmulsionInversion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_emulsion_inversion.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidEmulsionInversion/case.dict)

# 5.527 (GLTRANS): transient gas lift on a serial two-fluid wellbore: one
# IPO valve fed by a lumped isothermal casing volume (implicit Euler mass
# balance + opening/closing hysteresis, isentropic port flow with choking and
# the one-way check). The checker re-solves the casing pressure root and the
# hysteresis state frame by frame from the published valve relations, pins the
# four arms (open, close/seating, choked, shut), the byte-identical
# gasLift-off twin, the injection effect on the solve and the loud refusals.
add_test(
    NAME verify.twoFluidGasLift
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_gas_lift.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasLift/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasLift/caseClose.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasLift/caseChoked.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasLift/caseShut.dict)

# G10 sand / cuttings transport: the suspended fraction riding the liquid
# upwind, the settling/erosion bed exchange, the thin-layer feedback bore
# and the loud rejections.
add_test(
    NAME verify.twoFluidSandTransport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sand_transport.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSandTransport/case.dict)

# 5.195 (G10 fix): the sand bookkeeping when a cell drains. The transport step
# used to write sand/aCap with a 0 fallback for a holdup below kTol, dropping
# every grain the cell still held; the fix deposits it into the bed and prints
# `sandclamp vol`. The case drains the bore (no liquid inflow, gas only, so the
# sand cannot leave through the outlet) until the holdup crosses kTol = 1e-9;
# the checker pins the dry step (deposit appears where there was none), the
# bounded deposit, the frozen inventory of the drained cell, and the readout
# equalling the sum of the beds.
add_test(
    NAME verify.twoFluidSandClamp
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sand_clamp.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSandClamp/case.dict)

# G2 gas-cap feedback on the terrain slug travel velocity: the algebraic
# ejection law re-derived from the reported p profile every frame, the
# clamp, the terrain-dependent travel, the exact kinematic twin and the
# loud rejections.
add_test(
    NAME verify.twoFluidTerrainDynamicUs
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_terrain_dynamic_us.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTerrainDynamicUs/case.dict)

# 5.455 (J7): mechanistic terrain-slug migration velocity (u_s = C0 u_M + u_j,
# Drexler-Kordyban drift, Williams viscosity retardation, Nickens/Song sigma
# clamp) plus the front sweep / rear shed exchange budget. The checker re-derives
# every term from the deck and the reported cell rows, closes the travel and
# volume ledgers frame by frame, proves the undeclared twin byte-identical and
# the seven rejections loud.
add_test(
    NAME verify.terrainSlugMechanistic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_terrain_slug_mechanistic.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/terrainSlugMechanistic/case.dict)

# 5.456 (J8): hydrate plug PROPAGATION along the line. The checker releases the
# 5.411 piston from the cell that made it, re-derives the mobilisation balance
# dp_mob = 4 criticalShear V / D and the drive dp off the reported pressure profile,
# the MOBILE/STALLED verdict from those two, the extrusion speed off the front cell's
# vsl + vsg, and closes the occlusion ledger with the geometric gather identity
# sum(g) == dx * phi * ((1 - gatherRate*dt)^-N - 1), frame by frame and to the last
# printed digit. It pins the travel headline against the per-frame advances, the two
# degenerate legs, the release depth that gates the arm, and six refusals.
add_test(
    NAME verify.plugPropagation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_plug_propagation.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/plugPropagation/case.dict)

# 5.457 (J9): the TRANSIENT multiphase pump. The checker parses the declared tables
# out of the case dict, integrates I dw/dt = tauDrive - tauLoad - idle sign(w) a SECOND
# time in Python (same bilinear read, same RK4) and reconciles w/q/dp/pow/gvf/taud
# frame by frame, proves the plateau IS the 5.281 map read (twice - before the surge
# and after the latch releases), that the latch stays shut inside the hysteresis band
# where no function of GVF can, that the locked burn is lockedTorque*w, that the
# power-limited driver bounds the overspeed, and that the affinity arm's duty sits on
# its own analytic pump/system intersection - including the reverse-flow closed form
# once the drive trips with the check valve open. Thirteen verbatim refusals.
add_test(
    NAME verify.multiphasePumpTransient
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_multiphase_pump_transient.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/multiphasePumpTransient/case.dict)

# C1 (5.458): the pvt-layer sequential VLE-then-LLE primitive. The checker recomputes
# the NRTL gammas in Python, re-derives the compound phase amounts from the two legs'
# own balances, and pins five degenerate twins - among them that an undeclared
# activityModels block returns the two-phase answer bit for bit, cross-checked against
# the app's own two-phase report, and that 20 MPa really does collapse to two liquids.
add_test(
    NAME verify.pvtThreePhase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_three_phase.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtThreePhase/case.dict)

# C1 (5.458): the same decomposition inside the transient compositional solver. Three
# runs of one line (no keys / keys without an activity model / full deck) prove the
# opt-in is byte-neutral when off and exact when it degenerates, then the water row is
# closed independently here from the reported phase amounts and compositions alone. The
# along-line aqueous spread is pinned rising with the pressure wave and collapsing to
# reporting precision as the line relaxes, and the last pair of judgments shows the
# resolved water actually reaches the momentum equations.
add_test(
    NAME verify.threePhaseComposition
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_three_phase_composition.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/threePhaseComposition/case.dict)

# K1 (5.459): a black-oil row stops being isothermal in practice. The checker re-derives
# the entire priced state - Standing bubble point, Vazquez-Beggs Rs and Bo with its
# published co(p), Beggs-Robinson dead/live oil viscosity, DAK Z on Standing
# pseudo-criticals with the same bracket and iteration count - in Python from the (p, T)
# the report publishes, and demands the same digits at all 24 stations of all 3 rows.
# Then it proves the direction actually reversed: the rate solve moves, dpMoved flips to
# yes (structurally impossible on black oil before), the standard-state accounting m/Q
# does not move, a colder wall moves the outlet monotonically, the junction mixes the
# arriving m*cp-weighted temperature that the next row pays its first segment with, and
# the two refusals left behind refuse an unread declaration rather than the physics.
add_test(
    NAME verify.blackOilTemperatureFeedback
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_blackoil_temperature_feedback.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/blackOilTemperatureFeedback/case.dict)

# K2 (5.460): a stream's composition travels with the stream and reprices the row it is
# solved with. The checker re-derives the junction field from the reported per-row pair and
# rate (sum the three phase surface rates, form the ratios), proves it is NOT the mean of
# arriving ratios, proves each row draws the pair of the node it leaves from, checks liquid
# conservation at the junctions and the units a sources{} rate is booked in, and shows the
# mixed composition reaches the accounting: m/Q equals blackOilMassPerOilSm3() at the MIXED
# pair. Geometry of the fixed point, relaxation freedom, an honestly-reported `repriced no`
# on a mix-free topology and six refusals complete it.
add_test(
    NAME verify.streamPropertyTracking
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_stream_property_tracking.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/streamPropertyTracking/case.dict)

# NETCOMP (5.507): network-level multicomponent composition tracking with per-pipe fluid
# zones over a compositional steady network. The checker independently re-derives PR76
# lowest-Gibbs density and LBC viscosity for every base and zone table, re-books each
# row's molar rate from its printed entry density and molar mass, re-derives the junction
# composition by molar-flow conservation (and pins the volumetric- and mass-weighted
# readings as wrong), checks the volumetric balance, the base-composition byte-identity
# gate against the plain twin, that the tracked case actually moves R3 dp / p_J1, the
# maxPasses-1 honesty, the relaxation fixed point, and 16 refusals.
add_test(
    NAME verify.networkCompositionTracking
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_composition_tracking.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkCompositionTracking/case.dict)

# NETLIVEFLASH (5.556): compositionTracking{} on a liveFlash compositional
# fluid. Each zoned row carries its own live-flash state at the composition it
# is priced with and flashes every march station (PR tpFlash + LBC + WK sigma)
# instead of a regenerated table. The checker re-derives all 48 station
# properties independently, checks the molar junction mix, the budget-limited
# 3-pass state, the generated-table twin gate, and 10 refusals.
add_test(
    NAME verify.networkCompositionLiveFlash
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_composition_live_flash.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkCompositionLiveFlash/case.dict)
set_tests_properties(verify.networkCompositionLiveFlash PROPERTIES TIMEOUT 900)

# PVTZONE (5.525): static multi-fluid PVT zones across separate PVT files. The
# opt-in fluidZones{} block assigns each listed pipe its own file's fluid pvt
# table (tabulated or generated PR76+LBC); unzoned rows keep the case fluid.
# The checker independently rebuilds the base and zone tables, verifies every
# flowZoneTable/fluidZone row against them, checks volumetric conservation and
# pressure continuity at the zone-boundary node, the unzoned twin (no fluidZone
# token), the identical-fluid zone byte identity on node/pipe/steady lines, and
# 13 loud refusals (a liveFlash zone file is accepted since 5.557 PVTZONELF and
# is covered by verify.networkFluidZoneLiveFlash).
add_test(
    NAME verify.networkFluidZones
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_fluid_zones.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkFluidZones/case.dict)

# PVTZONELF (5.557): a fluidZones{} zone file may declare `liveFlash true`.
# That zone's pipes are priced at each march station by the zone file's own
# PR76 tpFlash + LBC (+ optional WK sigma) instead of a rho/mu table; the
# report announces fluidZoneLiveFlash <zone> path tpFlash (no fluidZoneTable
# rows for that zone) plus the pipe's flashStation / sigmaOutlet readout, and
# unzoned rows keep the base tabulated fluid. The checker independently
# re-derives all 24 station properties and both endpoint rho/mu, verifies the
# volumetric conservation and pressure continuity, holds the generated-table
# zone twin (independent stable-PR/LBC grid table, no flashStation) and the
# no-fluidZones twin against the live-flash path, and requires 14 loud
# load-time refusals.
add_test(
    NAME verify.networkFluidZoneLiveFlash
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_fluid_zone_live_flash.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkFluidZoneLiveFlash/case.dict)
set_tests_properties(verify.networkFluidZoneLiveFlash PROPERTIES TIMEOUT 600)

# O2 (5.161): Lagrangian slug tracking with a full leading edge. The checker
# re-derives the whole advance/retire/merge/generate cycle in Python from the
# reported holdup field, reconciles every GEN against the slug{} scan, checks
# the merge inventory, the outflow accounting and the event journal, proves
# the undeclared and disabled twins byte-identical and the loud rejections.
add_test(
    NAME verify.transientSlugTracking
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_slugtracking.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientSlugTracking)

# E7b (5.182): slug mechanics - the Bendiksen (1984) front closure
# (frontClosure bendiksen) plus the SLUG/FILM cell partition (zoning).
# The checker re-derives every front velocity from the reported mixture
# velocity and the case geometry (the drift term on the inclined
# variant), replays the whole advance/retire/merge/generate cycle, and
# re-derives the zone partition from both the replayed spans and the
# reported slugtrack lines; proves the no-block and disabled twins
# byte-identical, the legacy constant law intact and the 8 loud
# rejections (mutual exclusions, coefficient ranges, word values).
add_test(
    NAME verify.transientSlugMechanics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_slug_mechanics.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientSlugMechanics)

# O3 (5.162): distributed riser purge (blowdown) wave. The checker
# re-derives the trigger inequality, the implicit-Euler gas-cap relaxation,
# the front integration in both constant and closed modes, the drained
# holdup footprint, the self-sustaining cycle period against an independent
# wallis fill-shock model and the out accounting, proves the undeclared and
# disabled twins byte-identical and the loud rejections.
add_test(
    NAME verify.transientPurgeWave
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_purgewave.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientPurgeWave)

# E6 (5.176): reduced 1D pigging (scraper) tracking. The checker re-derives
# the pig position/velocity/piled-front inventory independently from the
# reported holdup field, checks the ARRIVE release conservation, proves the
# undeclared and disabled twins byte-identical, exercises the blockage-0
# one-knob arm and the loud rejections.
add_test(
    NAME verify.transientPigging
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_pigging.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientPigging)

# E6b (5.190): the reduced pig on the 1D NETWORK transient row. The case runs
# dt == reportEvery, so every frame is one step and the checker re-derives
# x / v / front / out frame by frame; the strong invariant is that the
# undeclared twin prints byte-identical output once the pig lines are stripped.
add_test(
    NAME verify.transientNetworkPigging
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_network_pigging.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientNetworkPigging/case.dict)

# E6c (5.235): the DYNAMIC pig (mass > 0). The checker re-derives the implicit
# Euler momentum ODE m dv/dt = driveFraction (p_from-p_to) A - f0 - f1 v - kSlug H A
# frame by frame from the node pressures the frame itself reports, with the front
# slug growing by the pig's swept distance and feeding back as resistance; it
# checks arrival/freeze, the no-write-back twin, a stalled-pig arm and refusals.
add_test(
    NAME verify.transientNetworkPigDynamic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_network_pig_dynamic.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientNetworkPigDynamic/case.dict)

# G7 (5.191): the positive-displacement machine as a steady NETWORK row. The
# checker re-derives q* = nV/(1 + R C) against the laminar wall, asserts
# dpPcp == -(nV - q)/C, the exact linearity in n, the rho(p)-fill arm where
# density cancels out of the head, the machine-less twin (no token, no rate)
# and the seven parse-time refusals.
add_test(
    NAME verify.steadyNetworkPcp
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_pcp.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkPcp/case.dict)

# G8 (5.192): the jet pump as a steady NETWORK row -- the two-stream slot.
# The checker re-solves R q = H(q) by bisection from the case text, asserts
# the printed q/r/qs/qn/m/vn/supply against it, cross-checks the rise against
# jetPumpSolve's own card (`cardRise` + `resid` printed by the app), walks the
# wall L 10 -> 5 -> 0.01 for monotonicity inside the free-jet ceiling, reads
# the NO-SUCTION clamp (r = 0, negative qs) and the nine refusals.
add_test(
    NAME verify.steadyNetworkJetPump
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_jet_pump.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkJetPump/case.dict)

# G9 (5.193): the well-trajectory SURVEY -- inclination against measured depth
# instead of one slope per pipe. The checker integrates the declared arc in
# closed form (dz = sum (cos th_i - cos th_{i+1})/(th_{i+1}-th_i) ds), re-derives
# sin(theta) at every march segment midpoint and every printed surveypt, restates
# the whole 24-segment pvt march from the case's own rho/mu table + Churchill
# friction and bisects the rate onto the fixed low-side pressure (printed Q to
# 1e-9), then asserts the two twin pairs (single-slope survey == declared
# elevation, to 1e-12, on both the pvt and the black-oil march), the reversed-arc
# asymmetry (same dz to 1e-15, rates differ ~2.4%), the downhill mirror (dz
# exactly negated, fastest arc) and ten named refusals.
add_test(
    NAME verify.steadyNetworkSurvey
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_survey.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkSurvey/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkSurvey/caseBlackOil.dict)

# G6d (5.194): the temperature that the march has already reached reprices
# rho and mu inside the march, so the mass flux is booked at the entry state
# and the rate itself moves. The checker re-derives every printed station
# rho (PR gas root) and mu (LBC) at that station's own (p, T) from the case's
# own component table, restates the whole 24-segment march from those printed
# (p, T) pairs plus Churchill friction (floor and early return included) and
# bisects the rate onto the fixed low-side pressure (printed Q to 1e-9, both
# the coupled line and the snapshot twin), asserts m = rhoIn Q, the outlet
# closure rho v A = m, the outlet Reynolds self-consistency, the frozen twin
# pair (temperatureFeedback false == the block absent, every token to 1e-15)
# and the four loud rejections (non-boolean word, no live flash, no heat at
# all, black oil).
add_test(
    NAME verify.steadyNetworkPvtFeedback
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_pvt_feedback.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkPvtFeedback/case.dict)

# G6f (5.400): the steady network solves pressure AND temperature together.
# A thermalCoupling{} block makes the solver iterate: each sweep hands every
# pipe the temperature of the node its flow enters (a live flash prices both
# ends, so the direction the flow finally takes picks which one), the hydraulic
# Newton re-prices rho/mu on that state, and every free node closes a
# stream-weighted energy balance. Graded against the run's own numbers: the
# printed field must equal the mixing of the printed arrivals to twice maxMove,
# a pipe with no thermal physics must transport identity, the single-temperature
# twin printed inside the coupled run must be TOKEN-IDENTICAL to the same case
# without the block, the live flash must move its free node by 2.88% (measured)
# while a black-oil network moves nothing and says dpMoved no with a
# bit-identical pressure field under a non-trivial temperature field,
# under-relaxation must land on the same field on a longer path, a one-sweep
# budget must report converged no, 12 malformed declarations must refuse and a
# separator row must converge (§5.727: its feed enthalpy splits at the stage).
add_test(
    NAME verify.steadyThermalCoupled
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_thermal_coupled.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyThermalCoupled/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyThermalCoupledBo/case.dict)
# the checker measured 548 s serial (2026-12-11) -- 91 % of the old 600 s cap,
# which the -j8 gate load pushed over
set_tests_properties(verify.steadyThermalCoupled PROPERTIES TIMEOUT 1200)

# 5.426 (T28): the fully-implicit steady T-P solve (reduced-space Newton on the
# energy residual, pressure implicit inside each evaluation). Proves it reaches the
# SAME coupled fixed point as the 5.400 Picard in fewer outer steps, that the default
# stays Picard, and that an unknown mode is refused.
add_test(
    NAME verify.thermalImplicit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_thermal_implicit.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyThermalCoupledBo/case.dict)
set_tests_properties(verify.thermalImplicit PROPERTIES TIMEOUT 300)

# 5.461 (K3): the analytic implicit T-P Jacobian on a single-phase tabulated
# network. The checker re-derives every affine row T_out = a_k T_up + b_k in
# Python (entry-state density mass rate, not the downstream mixing rate),
# assembles the 4x4 case matrix and the 9x9 chain matrix, builds its own
# finite-difference Jacobian of the Python residual, and compares against the
# kernel audit. It proves the analytic block is the matrix actually stepped
# (audit run and pure analytic run share the bit-identical maxMove), that it
# spends zero pressure solves on the matrix versus one whole network Newton per
# unknown per fd step, that both paths land on the same fixed point, that the
# undeclared deck is byte-identical to the fd reference, and pins eleven
# refusals (unknown key/word, audit-on-fd, analytic under Picard, disabled
# coupling, black-oil, no pvt fluid, live flash, pressure-floor march,
# non-affine setpoint clamp, EOS Joule-Thomson) plus two clamped duties that
# stay inside the saturated branch and are accepted.
add_test(
    NAME verify.thermalJacobianAnalytic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_thermal_jacobian_analytic.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/thermalJacobianAnalytic/case.dict)
set_tests_properties(verify.thermalJacobianAnalytic PROPERTIES TIMEOUT 300)

# 5.462 (L1): the monolithic steady thermal-hydraulic Newton. Pressure and
# temperature unknowns are solved in one augmented dense system with zero nested
# pressure Newtons; the checker re-derives the energy mixing rule and its own FD
# Jacobian, pins the kernel's augmented audit to the floor, proves the same fixed
# point as the Picard and fd paths, and exercises the loud refusals (no pvt, pure
# JT, controlled HX over-cooling); §5.727 black oil / live flash / EOS JT are
# accepted on the measured path and match Picard.
add_test(
    NAME verify.thermalMonolithic
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_thermal_monolithic.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/thermalMonolithic/case.dict)
set_tests_properties(verify.thermalMonolithic PROPERTIES TIMEOUT 300)

# 5.727 (SEPTH): the coupled thermal-hydraulic domain the solvers used to refuse.
# Black-oil / live-flash / EOS Joule-Thomson rows run in the monolithic Newton on
# the measured cross-block path; separator rows split the feed enthalpy across
# their derived outlets in all three coupling modes. The checker pins the
# untouched analytic ledger, cross-mode fixed-point agreement, the re-derived
# outlet mixing balance and the refusals that stay loud.
add_test(
    NAME verify.thermalCoupledDomain
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_thermal_coupled_domain.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/thermalMonolithic/case.dict)
set_tests_properties(verify.thermalCoupledDomain PROPERTIES TIMEOUT 900)

# E7c (5.183): linear along-the-line EOS acoustics - the depressurization
# pressure-wave transient. The checker re-derives the wave speed
# (a^2 = gasR T, the exact density derivative of the kernel's own gas law),
# the stability bound a dt/dx <= cfl, the wave-front positions, the
# reflection period (hard-wall gauge transitions spaced 2L/a) and the
# acoustic energy budget from the report alone; exercises the declared
# soundSpeed override arm; proves the undeclared and disabled twins
# byte-identical (stripped pA/aunode columns) and the 8 loud rejections
# (cfl window, enable word, non-positive declarations, missing EOS, and a
# dt violating the stability bound at runtime).
add_test(
    NAME verify.transientEosAcoustics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_eos_acoustics.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientEosAcoustics)

# 5.432 (T34): implicit-in-time acoustic pressure (CFL-free implicit midpoint).
# Separate checker: it toggles implicit/dt to prove the flag is behaviour-null,
# the explicit arm is refused at the coarse dt, the implicit arm runs that dt
# bounded, the wave still reflects, and implicit agrees with explicit at fine dt.
add_test(
    NAME verify.acousticImplicit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_acoustic_implicit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/acousticImplicit/case.dict)

# 5.454 (J6): the FINITE-AMPLITUDE pressure wave (acoustics nonlinear true). The
# arm advances the same staggered field as the barotropic isentropic system, so
# each level travels at its own c(p)+u(p): the checker re-derives the closure
# from the declared properties, verifies the reported (rhoA, pT, aA) triples on
# it, times four amplitude levels against the simple-wave characteristic
# distance, witnesses the compression/rarefaction asymmetry (and its SIGN), the
# exact conservation of the cavity's acoustic mass, the linear limit at 0.1%
# amplitude, and 7 loud refusals (the nonlinear+implicit pair is accepted since
# 5.524 and checked to run).
add_test(
    NAME verify.acousticNonlinear
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_acoustic_nonlinear.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/acousticNonlinear/case.dict)

# 5.524: nonlinear acoustics on the implicit midpoint rule. acoustics{
# nonlinear true; implicit true; } advances the staggered (u, rho) barotropic
# system X_new = X_old + dt R(0.5(X_old+X_new)) by a damped block-Newton on
# 2x2 block-tridiagonal Jacobians (live pressure/inertia at the midpoint), with
# NO acoustic CFL cap. The checker re-derives the barotropic closure and solves
# the midpoint system with an independent pure-Python block-Newton on three
# decks: sealed at a live CFL of 0.947 (explicit twin refused) including a 20 ms
# coarse run at live CFL ~4.7, Wood closure with C1 > 0, and an openEnd outlet
# vent with real outflow; it replays every reported frame to ~1e-12, checks
# mass invariance on the sealed cavity, finite-amplitude crest speed and
# asymmetry, the 0.1% linear limit, the O(dt) rms gap to the explicit arm,
# byte-identical implicit=false/deleted-key output, and loud refusals.
add_test(
    NAME verify.acousticNonlinearImplicit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_acoustic_nonlinear_implicit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/acousticNonlinearImplicit/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/acousticNonlinearImplicit/caseWood.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/acousticNonlinearImplicit/caseVent.dict)

# O4 (5.163): rigorous inhibitor phase equilibrium. The checker replicates
# the activity-root recursion (aW = 1/(1 + activityK w) on the declared
# curve) cell by cell on the sealed geothermal line - including the spatial
# dTsub sign flip, the implicit latent thermal step and the stoichiometric
# gas sink - re-derives the reported Teq/dTsub columns from the reported
# p/inh/T, replicates the full coupled transport + kinetics + enthalpy step
# on the inhibitor-front flow case, proves the disabled and pure twins,
# the K monotonicity, the basis-water clamp sibling and the loud
# rejections.
add_test(
    NAME verify.transientInhibitorEq
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_inhibitoreq.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientInhibitorEq/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientInhibitorEq/caseBase.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientInhibitorEq/caseDisabled.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientInhibitorEq/casePure.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientInhibitorEq/caseFlow.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientInhibitorEq/caseReject.dict)

# G1 (5.143): transient composition transport + per-cell PR flash
# diagnostics. The checker replicates the upwind z recursion from the
# reported vm, applies the Wilson-K single-phase clamps independently,
# witnesses beta monotone in p across the compression/flash front, proves
# the dry twin bit-identical and the loud feed rejections.
add_test(
    NAME verify.twoFluidComposition
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_composition.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidComposition/case.dict)

# 5.431 (T35): composition flash fed into the equations as the no-slip
# homogeneous mixture density (liveFlash recipe). Separate checker because it
# witnesses the feedback is behaviour-null off, moves the converged answer,
# stays finite/steady (unlike the naive density override), and is a fixed point.
add_test(
    NAME verify.compositionFlashFeedback
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_composition_flash_feedback.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compositionFlashFeedback/case.dict)

# 5.483 (REALEOS): transient Peng-Robinson EOS closure for the two-fluid
# composition path (composition{ eos pengRobinson; }). Independent PR replay
# of the sealed closed loop (p, alpha, beta, z, rG, rL, y every frame), the
# flowing line state law + one-step flash lag + gas-mass transport with PR
# upwind/ghost densities, the vapour-only rhoL fallback, the six-equation
# implicit PR saddle point at acoustic CFL > 1, the eos ideal twin, and five
# loud refusals.
add_test(
    NAME verify.twoFluidRealEos
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_real_eos.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRealEos/caseSealed.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRealEos/caseLine.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRealEos/caseSingle.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRealEos/caseImplicit.dict)
set_tests_properties(verify.twoFluidRealEos PROPERTIES TIMEOUT 120)

# 5.484 (REALAC): Peng-Robinson real-gas wave speed in the two-fluid linear
# acoustic layer. Independent replay of the implicit midpoint / explicit
# leapfrog acoustic steps from the reported frame medium (gas PR isothermal
# derivative + flash liquid density in Wood's compliance), eos ideal twins,
# aModel wood / eos / soundSpeed override variants, and the nonlinear-arm
# refusal.
add_test(
    NAME verify.twoFluidRealAcoustics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_real_acoustics.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRealAcoustics/caseGas.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRealAcoustics/caseBubble.dict)
set_tests_properties(verify.twoFluidRealAcoustics PROPERTIES TIMEOUT 120)

# D2 increment 1 (5.96): wax precipitation / dissolution. Separate checker
# (check_two_fluid_wax.py) because the van't Hoff recoil is re-derived from a
# per-frame temperature recursion rather than a single steady state.
add_test(
    NAME verify.twoFluidWaxPrecipitation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_wax.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaxPrecipitation/case.dict)

# D2 increment 2 (5.97): deposited-wax transport. The same checker runs in
# transport mode: it re-derives the linear upwind flux + implicit reaction
# recursion frame by frame, checks the one-cell-per-step causal front against a
# sealed pure-reaction twin, and verifies the inlet cell's closed-form
# advection/reaction steady state.
add_test(
    NAME verify.twoFluidWaxTransport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_wax.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaxTransport/case.dict
        transport)

# D2 increment 3 (5.98): thin-layer deposit feedback on wall shear. The
# checker re-derives d_eff = D sqrt(1-w) and the laminar closed-form pressure
# loss of both the feedback case and its no-feedback twin, and checks that
# deposit roughness is observable in the turbulent branch.
add_test(
    NAME verify.twoFluidDepositFeedback
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_deposit_feedback.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidDepositFeedback/case.dict)

# D2 increment 4 (5.99): asphaltene onset (declared AOP against the hydraulic
# pressure profile) and CaCO3 scale (declared Omega = IAP/Ksp). One checker,
# two modes, both re-deriving the implicit-Euler relaxation and the declared
# equilibrium from case constants only.
add_test(
    NAME verify.twoFluidAsphalteneOnset
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_deposition.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidAsphalteneOnset/case.dict
        asphaltene)
add_test(
    NAME verify.twoFluidScaleSaturation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_deposition.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidScaleSaturation/case.dict
        scale)

# 5.515 (CALCITEKIN): calcite kinetics scale model. scale{} model pwp
# replaces the declared-Omega relaxation with the Plummer-Wigley-Parkhurst
# (1978) rate law and the Plummer & Busenberg (1982) Ksp(T); the same
# checker re-derives SI, the rate, the deposit recursion and the
# areaFactor/molarVolume scaling from the case constants alone.
add_test(
    NAME verify.twoFluidCalciteKinetics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_calcite_kinetics.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidCalciteKinetics/case.dict)

# 5.516 (FLUIDZONE): opt-in initial fluid zones along a transient two-fluid
# line (composition{ zones { name { from; to; <comp> frac; } } }). The
# checker replays the zoned compZ_ upwind transport and per-cell PR flash
# independently, pins the static three-zone contrast and the REALEOS
# composition seed, checks the degenerate twins and the loud refusals.
add_test(
    NAME verify.twoFluidFluidZones
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_fluid_zones.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFluidZones/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFluidZones/caseStatic.dict)

# 5.517 (EOSCPL): opt-in coupled flash-pressure fixed point on the transient
# two-fluid composition path (composition{ eos pengRobinson; coupledFlash
# true; }). The checker solves p = PR(rhoG, T, y), flash(z, T, p) -> y
# independently and compares every reported column on the sealed, line,
# vapour-only and implicit-saddle decks, plus the twins and loud refusals.
add_test(
    NAME verify.twoFluidCoupledFlash
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_coupled_flash.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidCoupledFlash/caseSealed.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidCoupledFlash/caseLine.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidCoupledFlash/caseSingle.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidCoupledFlash/caseImplicit.dict)

# 5.518 (BLACKOIL): opt-in transient black-oil closure for the two-fluid path
# (top-level blackOil{} block: Standing/Vazquez-Beggs/Beggs-Robinson/Lee/DAK
# priced per cell, gas EOS inversion for the pressure closure, solution-gas
# point exchange with blackOil{ relaxation }). The checker re-derives every
# correlation, the inversion, the exchange replay and the transport closure
# independently, plus the twins and loud refusals.
add_test(
    NAME verify.twoFluidBlackOil
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_black_oil.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackOil/caseSealed.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackOil/caseExchange.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackOil/caseLine.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackOil/caseImplicit.dict)

# 5.519 (DISTFEED): opt-in distributed feed sources along the two-fluid line
# (top-level feed{} block: metric windows split by section length and nominal
# bore area, injecting liquid holdup with water cut and composition/z, gas
# inventory mass, after the transport / implicit-content pass). The checker
# replays the source mixing, closes the flowing-line liquid and gas balances
# with the reported face fluxes, replays the black-oil feed + exchange and the
# implicitPV path independently, plus the zero-rate/twin identities and loud
# refusals.
add_test(
    NAME verify.twoFluidDistFeed
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_dist_feed.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidDistFeed/caseSealed.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidDistFeed/caseLine.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidDistFeed/caseBlackOil.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidDistFeed/caseImplicit.dict)

# 5.520 (BLACKVISC): opt-in feedback of the black-oil cell viscosities into
# the wall friction / stratified layer / interfacial drag closures
# (`blackOil { viscosityFeedback true; }`). The checker re-derives the
# black-oil correlation state, Churchill law, separated-layer layer solve,
# explicit six-equation phase rows and dynamic-slip relaxation from the
# published relations, reconciles the reported pressure drop / phase
# velocities / slip frame by frame, checks the declared-viscosity twin stays
# byte-identical (`false` equals the deleted key) and pins the loud refusals.
add_test(
    NAME verify.twoFluidBlackVisc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_black_visc.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackVisc/caseRate.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackVisc/caseStratified.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackVisc/caseSixEq.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackVisc/caseDynamic.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidBlackVisc/caseFlow.dict)

# 5.521 (HTC): opt-in thermal htc{} flow-regime wall film coefficient:
# replays the implicit energy step (laminar 3.66, Gnielinski turbulent and the
# 2300-3000 bridge) in series with wallHeatTransfer, checks the formation
# intake balance, the byte-identical disabled/bare twins and the refusals.
add_test(
    NAME verify.twoFluidHtc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_htc.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtc/caseTurb.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtc/caseLaminar.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtc/caseBridge.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtc/caseFormation.dict)

# 5.528 (HTFILM): opt-in flow-pattern wall film models inside thermal htc{}:
# `pattern stratified` (liquid in the circular bottom segment, conduction
# across the layer plus gas convection on the dry wall) and `pattern annular`
# (uniform liquid film with radial conduction in series with the gas core).
# The checker re-derives both films from the holdup/velocities and replays the
# implicit energy step and qWall, pins `pattern mixed` and the disabled twin
# byte-identical, the alpha=0/1 limits and the loud rejections.
add_test(
    NAME verify.twoFluidHtcFilm
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_htc_film.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcFilm/caseStrat.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcFilm/caseAnn.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtc/caseTurb.dict)

# 5.562 (HTCPHASE): phase-change wall films inside thermal htc{}:
# `pattern boiling` (Rohsenow nucleate boiling, q'' ~ [c_l dT/(C_sf h_fg Pr^n)]^3,
# holdup-weighted h = alpha h_b + (1-alpha) h_G) and `pattern condensation`
# (Nusselt laminar film on a horizontal tube, h_fg' = h_fg + 0.68 c_l dT,
# h = (1-alpha) h_c + alpha h_L). Re-derives htc per cell/frame, replays the
# implicit energy step and qWall, checks the dT^2 x4 scaling and the subcooling
# drop, the alpha=0/1 limits, the disabled twin, and the loud refusals.
add_test(
    NAME verify.twoFluidHtcPhase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_htc_phase.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcPhase/caseBoil.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcPhase/caseCond.dict)
set_tests_properties(verify.twoFluidHtcPhase PROPERTIES TIMEOUT 120)

# 5.563 (TSATPRES): pressure-dependent saturation temperature inside
# thermal{ phaseThermal{ saturationCurve{ pressure; temperature; } } }:
# Tsat(p) piecewise linear in the cell pressure of nodePressure(), clamped
# outside; the checker replays gam/qpc/alpha cell by cell from the reported
# node pressures (hydrostatic column: 2 condensing + 3 boiling cells), a
# shifted table, both clamps, the flat-curve twin and 11 refusals.
add_test(
    NAME verify.twoFluidTsatCurve
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_tsat_curve.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTsatCurve/caseCurve.dict)
set_tests_properties(verify.twoFluidTsatCurve PROPERTIES TIMEOUT 120)

# 5.522 (SIXEQCONV): phase-velocity self-advection in the explicit
# six-equation momentum rows: frame-by-frame replay of the upwind u^2/2 flux
# gradient in both flow directions, the byte-identical disabled twin and the
# loud refusals of enable false / malformed declarations (implicitPV is
# accepted and checked by verify.twoFluidSixEqConvImplicit, 5.523).
add_test(
    NAME verify.twoFluidSixEqConv
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sixeq_conv.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqConv/caseConv.dict)

# 5.523 (SIXEQCONVC): the same upwind u^2/2 flux assembled into the implicitPV
# block-Newton rows: independent four-row residual replay on the fine, reverse
# flow, coarse CFL-free and saddle-point arms, per-frame conservation, the
# byte-identical convection-false twin and the loud refusals.
add_test(
    NAME verify.twoFluidSixEqConvImplicit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sixeq_conv_implicit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqConvImplicit/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqConvImplicit/caseCoarse.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqConvImplicit/caseSaddle.dict)

# 5.543 (P0-1): opt-in MUSCL/TVD limiter on the explicit six-equation holdup
# faces and phase-velocity self-advection: per-frame independent replay under
# the first-order branch and each of minmod/vanLeer/MC/superbee, byte-identical
# key-deleted twin, bounds/TVD, holdup-only arm and the loud refusals.
add_test(
    NAME verify.twoFluidSixEqLimiter
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sixeq_limiter.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqLimiter/caseLimiter.dict)

# 5.544 (P0-1): the same MUSCL/TVD limiter on the implicitPV block-Newton arm:
# per-frame limited four-row residual replay, each limiter branch, byte-identical
# limiter-none twin, saddle arm, coarse CFL-free arm with conservation and the
# loud refusals.
add_test(
    NAME verify.twoFluidSixEqLimiterImplicit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sixeq_limiter_implicit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqLimiterImplicit/caseLimiterImplicit.dict)

# 5.547 (P0-1): the limiter reaches the boundary faces and the implicitPV
# frozen gas-mass upwind side selector fFaceC: explicit-arm boundary replay,
# implicitPV boundary-off / momentum-boundary-off / first-order-fFaceC
# negative controls, side-flip count, byte-identical twin.
add_test(
    NAME verify.twoFluidSixEqLimiterBoundary
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sixeq_limiter_boundary.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqLimiterBoundary/caseBoundary.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEqLimiterBoundary/caseSide.dict)

# 5.548 (P0-1): the five-row fully-coupled block Newton [uG, uL, alpha, mG, T]:
# five-row residual replay + global ledgers on a closed multiphase/heat/
# transfer deck, coarse acoustic+convective CFL transient, first-order dt
# convergence, live-pressure step and latent-heat feedback, byte-identical
# split/explicit twins, and the loud refusal list.
add_test(
    NAME verify.twoFluidFullyCoupled
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_fully_coupled.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFullyCoupled/caseClosed.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFullyCoupled/caseBigDt.dict)

# 5.549 (TFLZONE): transient fluid zones loaded from compositional PVT
# dictionary files (fluidZones{}), per-zone coupled/lagged flash routing,
# upwind zone-interface mixing with the global component ledger, twins with
# composition{ zones{} } (5.516) and the loud refusals.
add_test(
    NAME verify.twoFluidTransientFluidZones
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_transient_fluid_zones.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTransientFluidZones/caseZones.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTransientFluidZones/caseTwin.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTransientFluidZones/caseGlobal.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTransientFluidZones/caseCompZones.dict)

# 5.550 (GASCOMP): independent gas-phase composition tracer (gasComposition
# true): gY mass-fraction upwind transport on the gas mass flux, EOS pressure
# priced on massToMole(gY), byte-identical key-removed twin, ideal-gas passive
# arm and the loud refusals.
add_test(
    NAME verify.twoFluidGasComposition
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_gas_composition.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasComposition/caseGas.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasComposition/caseNoGas.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidGasComposition/caseGasIdeal.dict)

# 5.551 (FEEDSRC): opt-in distributed feed momentum/energy sources: pressure-
# shift equivalence of the liquid momentum source, momentum residual replay
# on the gasR>0 fed line, closed-form feed-temperature update on the sealed
# thermal line and the loud refusals.
add_test(
    NAME verify.twoFluidFeedSource
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_feed_source.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFeedSource/caseMom.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFeedSource/caseGasMom.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFeedSource/caseHeat.dict)

# 5.552 (ZONEPVT): transient fluid zones with tabulated two-phase PVT tables:
# table inversion/interpolation at t=0, step-by-step alpha/mG/pressure and
# momentum replay on the reported frames, end-node clamping on a sealed line,
# the compositional-only twin without tables and the loud refusals.
add_test(
    NAME verify.twoFluidZonePvtTable
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_zone_pvt_table.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidZonePvtTable/caseMixed.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidZonePvtTable/caseClamp.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidZonePvtTable/caseAllComp.dict)

# temperature equation: lumped-capacity relaxation onto the discrete closed
# form, the steady heat-exchanger recurrence + wall/stream enthalpy identity,
# and a shut-in well relaxing onto the geothermal line
foreach(tcase twoFluidThermalRelax twoFluidThermalExchanger
              twoFluidThermalGeothermal)
    string(REGEX REPLACE "^twoFluidThermal" "" mode ${tcase})
    string(TOLOWER ${mode} mode)
    add_test(
        NAME verify.${tcase}
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_thermal.py
            $<TARGET_FILE:chflow-1d-twofluid>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/${tcase}/case.dict
            ${mode})
endforeach()

# E2E shut-in defect fix (closure gravitySlip): the minimal horizontal
# shut-in whose spurious algebraic-drift countercurrent used to pile liquid
# at the closed end (unbounded EOS pressure) and break the thermal max
# principle (383 K against a 277 K wall). The checker holds every fixed-run
# temperature inside the physical bound, the post-shutdown velocities at
# exactly zero, the liquid inventory frozen and the pressure relaxing; a
# witness run without the key reproduces the bug, and the key beside a
# dynamic/full closure is a loud refusal.
add_test(
    NAME verify.twoFluidShutInGravitySlip
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_shutin.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidShutInGravitySlip/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidShutIn_tmp)

# D3 increment 1: a radial formation conduction grid coupled to the two-fluid
# temperature equation. The checker asserts the steady series-resistance
# exchanger recurrence, the exact logarithmic rock profile (linear in the
# geometric node index), and the per-frame formation energy balance.
add_test(
    NAME verify.twoFluidFormationRadial
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_formation.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFormationRadial/case.dict)

# The PVT case sweeps a pressure envelope through the flash; the checker
# asserts thermodynamic identities (material balance, fugacity equality,
# envelope collapse, table vs direct EOS) rather than stored numbers.
add_test(
    NAME verify.pvtFlash
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtFlash/case.dict)

# D7 increment 1 (5.93): LBC compositional viscosity. The checker validates the
# formula against the published Whitson-Brule example and re-derives each phase
# viscosity from the reported PR state, independent of the C++ kernel.
add_test(
    NAME verify.pvtLbc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_lbc.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLbc/case.dict)

# LBC critical volumes: a declared TABULATED list must replace the historical
# PR-Zc back-calculation; the PR-Zc twin and malformed declarations guard both
# paths. Independent checker, not a mirror of the C++ kernel.
add_test(
    NAME verify.pvtLbcCriticalVolumes
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_lbc_vc.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLbcVc/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLbc/case.dict)

# 5.506 (BWRS): Starling (1973) eleven-constant EOS + Starling mixing rules
# behind the opt-in `bwrs{}` block of chflow-pvt. The checker keeps the
# Starling table in its original imperial units, re-derives the conversion,
# the mixing rules (kij=0 and declared), and the damped-Newton density solve
# independently, pins NIST methane/nitrogen anchors and the Wu & Chen
# CH4/CO2 370.8 K / 17.48 MPa golden, keeps the recorded non-convergence
# boundary arms loud, and checks the gated twin + 14 malformed declarations.
add_test(
    NAME verify.pvtBwrs
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_bwrs.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBwrs/case.dict)

# Classic Hagedorn-Brown Griffith bubble / mist holdup branches (2026-11-25).
# The checker re-derives the bubble slip relation from the printed v/lambda
# and verifies the mist no-slip floor, twin byte-identity and loud refusals.
add_test(
    NAME verify.steadyHbGriffith
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_hb_griffith.py
        $<TARGET_FILE:chflow-1d-steady>)

# D7 increment 2 (5.94): Weinaug-Katz compositional surface tension. The checker
# validates the equation against the published chemicals worked examples and
# re-derives sigma from the declared parachors and the reported PR phase state,
# independent of the C++ kernel.
add_test(
    NAME verify.pvtSurfaceTension
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_surface_tension.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtSurfaceTension/case.dict)

# D7 increment 3 (5.95): declared PR binary interaction kij + water component.
# The checker re-derives the whole PR phase state (a_ij = sqrt(a_i a_j)(1-kij),
# cubic roots, ln phi) independently in Python from the reported composition and
# the kij parsed from the case; a kij=0 twin must match and the declared kij must
# differ from it.
add_test(
    NAME verify.pvtBinaryInteraction
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_binary_interaction.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBinaryInteraction/case.dict)

# D9 increment 2 (5.104): analytic-gradient steady-network calibration. The
# checker ties the implicit-function-theorem gradient to an independent
# Hagen-Poiseuille closed form, central finite differences and the real C++
# kernel, then confirms one analytic gradient costs one forward solve.
add_test(
    NAME verify.gradientMatch
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_gradient_match.py
        $<TARGET_FILE:chflow-1d-steady>)
set_tests_properties(verify.gradientMatch PROPERTIES
    ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python")

# D9 increment 3 (5.117): discrete stepwise adjoint of the transient tank-and-
# pipe march with checkpointing. The checker ties the diameter gradient to a
# forward tangent-linear sensitivity, central finite differences and the real
# C++ transient kernel, and proves checkpointed sweeps reproduce store-all.
add_test(
    NAME verify.transientAdjoint
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_adjoint.py
        $<TARGET_FILE:chflow-1d-transient>)
set_tests_properties(verify.transientAdjoint PROPERTIES
    ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python")

# D9 increment 4 (5.118): discrete stepwise adjoint of the two-fluid sealed
# dynamic-slip settling march (coupled alpha + slip) with checkpointing. The
# checker ties the interfacial-drag gradient to the active-branch Godunov
# Riemann Jacobian, a forward tangent-linear sensitivity, central finite
# differences and the real C++ two-fluid kernel, and proves checkpointed sweeps
# reproduce store-all.
add_test(
    NAME verify.twoFluidAdjoint
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_adjoint.py
        $<TARGET_FILE:chflow-1d-twofluid>)
set_tests_properties(verify.twoFluidAdjoint PROPERTIES
    ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python")

# README M6 / A11: selectable sparse linear solver backends. The native
# BiCGStab path is always verified against the analytic solution; when
# CHFLOW_WITH_EIGEN=ON the checker additionally cross-checks Eigen's ILU-
# preconditioned BiCGSTAB against the native result.
add_test(
    NAME verify.solverBackend
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_solver_backend.py
        $<TARGET_FILE:chflow-solver-backend>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/solverBackend/case.dict)

# README D10/D7 (5.121): per-station live PR flash + Weinaug-Katz sigma fed
# into the steady 1D march. Checker re-derives rho/mu/sigma independently and
# checks the zero-declaration gate against the precomputed-table path.
add_test(
    NAME verify.steadyPvtFlash
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_pvt_flash.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyPvtFlash/case.dict)

# 5.314 (TABLETOLERANCE): the OLGA OPTIONS guard on the PVT table's own
# pressure limits. absent/on = clamp (bit-identical); off = a converged
# pipe-end pressure outside the table is refused. 7 criteria.
add_test(
    NAME verify.steadyPvtTolerance
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_pvt_tolerance.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyPvtTolerance/case.dict)

# README M3 / A11 (5.122): real MPI distributed linear solve, one domain per
# rank. The checker runs ranks 1/2/4 and requires the distributed CSR CG
# solution to match both the analytic solution and the serial solveCG on the
# same global CSR. Registered only when an MPI compiler/launcher was found.
find_package(MPI QUIET COMPONENTS CXX)
if(MPI_CXX_FOUND AND TARGET chflow-mpi-linear-solver)
    add_test(
        NAME verify.mpiLinearSolver
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_linear_solver.py
            ${MPIEXEC_EXECUTABLE}
            $<TARGET_FILE:chflow-mpi-linear-solver>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiLinearSolver/case.dict)
else()
    if(NOT MPI_CXX_FOUND)
        message(STATUS "tests: verify.mpiLinearSolver skipped: no MPI CXX "
                       "toolchain found (install OpenMPI/MPICH or set MPI_PREFIX); "
                       "the distributed CSR CG test is registered only in MPI-enabled builds")
    else()
        message(STATUS "tests: verify.mpiLinearSolver skipped: the "
                       "chflow-mpi-linear-solver target was not built")
    endif()
endif()

# 5.233 / G7: the full SIMPLE pressure-velocity coupling distributed over
# coordinate-median domains. The checker runs the same channel case at
# np = 1/2/4, compares the gathered p/U fields cell by cell (1e-8 relative,
# the documented reduction/sweep-order tolerance), re-derives div(phi) from
# the per-rank flux dumps, requires the per-rank halo dumps and checksums to
# be exact, and grades two loud refusals (np != declared domains, domains >
# mesh segments). Registered only when an MPI compiler/launcher was found.
if(MPI_CXX_FOUND AND MPIEXEC_EXECUTABLE AND TARGET chflow-3d-mpi-flow)
    add_test(
        NAME verify.mpiFlowSolver
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_flow_solver.py
            $<TARGET_FILE:chflow-3d-mpi-flow>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiFlowSolver/case.dict
            ${MPIEXEC_EXECUTABLE})
    set_tests_properties(verify.mpiFlowSolver PROPERTIES TIMEOUT 900)
endif()

# 5.448: the transient PISO step distributed over the same coordinate-median
# domains and the shared solveDistCG. The checker runs the same started-channel
# case at np = 1/2/4, compares the gathered p/U fields cell by cell (1e-8
# relative, the documented reduction/sweep-order tolerance), re-derives
# div(phi) from the per-rank flux dumps, requires the per-rank halo dumps and
# checksums to be exact, anchors the developing profile physically, and grades
# five loud refusals (np mismatch, domains > cells, a dropped model block,
# an unimplemented ddt, no pressure reference). Registered only when an MPI
# compiler/launcher and the target were found.
if(MPI_CXX_FOUND AND MPIEXEC_EXECUTABLE AND TARGET chflow-3d-mpi-piso)
    add_test(
        NAME verify.mpiPisoSolver
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_piso.py
            $<TARGET_FILE:chflow-3d-mpi-piso>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoSolver/case.dict
            ${MPIEXEC_EXECUTABLE})
    set_tests_properties(verify.mpiPisoSolver PROPERTIES TIMEOUT 900)

    # 5.684 (K5): domain-local AMG block-Jacobi preconditioner inside the
    # distributed PISO pressure CG + same-pattern hierarchy refresh.
    add_test(
        NAME verify.mpiPisoAmg
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_piso_amg.py
            $<TARGET_FILE:chflow-3d-mpi-piso>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoSolver/case.dict
            ${MPIEXEC_EXECUTABLE})
    set_tests_properties(verify.mpiPisoAmg PROPERTIES TIMEOUT 900)

    # 5.713 (K5): opt-in per-phase wall-clock timing (momentum / poisson /
    # cg / halo / wall) for distributed PISO, with per-rank SUM/MAX ledger.
    add_test(
        NAME verify.mpiPisoTiming
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_piso_timing.py
            $<TARGET_FILE:chflow-3d-mpi-piso>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoSolver/case.dict
            ${MPIEXEC_EXECUTABLE})
    set_tests_properties(verify.mpiPisoTiming PROPERTIES TIMEOUT 900)

    # 5.715 (K5): global cross-rank aggregation AMG with a global coarse level.
    add_test(
        NAME verify.mpiPisoGamg
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_piso_gamg.py
            $<TARGET_FILE:chflow-3d-mpi-piso>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoGamg/case.dict
            ${MPIEXEC_EXECUTABLE})
    set_tests_properties(verify.mpiPisoGamg PROPERTIES TIMEOUT 900)

    # §5.716 (P0-1): distributed scalar-property energy + Boussinesq buoyancy,
    # analytic cosine decay replay, np invariance, loud refusals.
    add_test(
        NAME verify.mpiPisoEnergy
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_piso_energy.py
            $<TARGET_FILE:chflow-3d-mpi-piso>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoEnergy/caseDecay.dict
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoEnergy/caseChannel.dict
            ${MPIEXEC_EXECUTABLE}
            --ledger ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/mpiPisoEnergy.tsv)
    set_tests_properties(verify.mpiPisoEnergy PROPERTIES TIMEOUT 900)

    # §5.718 (P0-1b): opt-in distributed k-epsilon with the law-of-the-wall
    # layer, per-face harmonic nut into the momentum diffusion, np invariance
    # of the gathered p/U/k/eps/nut, halo-slot bit-identity, and the loud
    # refusals (model family, wallFunction false, energy+turbulence, unknown
    # keys, still-refused physics).
    add_test(
        NAME verify.mpiPisoTurbulence
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_piso_turbulence.py
            $<TARGET_FILE:chflow-3d-mpi-piso>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/mpiPisoTurb/caseChannel.dict
            ${MPIEXEC_EXECUTABLE}
            --ledger ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/mpiPisoTurbulence.tsv)
    set_tests_properties(verify.mpiPisoTurbulence PROPERTIES TIMEOUT 900)
endif()

# 5.672 (P2 / P1-16): distributed AMR decision, work-weighted migration and
# rebalance, and partitioned aggregation of the refined mesh. The checker
# runs chflow-3d-mpi-amr at np = 1/2/4 on an 8x8x8 block with the refine box on
# the x <= 0.5 half, compares the refined block with the serial
# chflow-3d-poly-amr reference, grades the load imbalance drop (24 -> <= 1.05)
# and the weight/mark conservation, and checks the loud refusals.
if(MPI_CXX_FOUND AND MPIEXEC_EXECUTABLE AND TARGET chflow-3d-mpi-amr AND TARGET chflow-3d-poly-amr)
    add_test(
        NAME verify.mpiAmr
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_amr.py
            $<TARGET_FILE:chflow-3d-mpi-amr>
            ${MPIEXEC_EXECUTABLE}
            $<TARGET_FILE:chflow-3d-poly-amr>)
    set_tests_properties(verify.mpiAmr PROPERTIES TIMEOUT 900)
endif()

# 5.660: real multi-rank wall-clock smoke for the scale ledger. Runs the
# scaling3d.py driver in --quick --mpi-quick mode: serial 1e4 rung + the REAL
# mpiexec ladder (1.6e4 cells, ranks 1/2/4, chflow-3d-mpi-piso). The driver
# asserts converged=1, contErr<1e-8, matching rank counts and halo traffic on
# every multi-rank leg; timings are recorded, never asserted (machine
# relative). Registered only with a launcher and the MPI PISO target.
if(MPI_CXX_FOUND AND MPIEXEC_EXECUTABLE AND TARGET chflow-3d-mpi-piso)
    add_test(
        NAME verify.mpiScalingSmoke
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/scaling3d.py
            $<TARGET_FILE:chflow-piso-foam> $<TARGET_FILE:chflow-3d-parallel>
            ${CMAKE_CURRENT_BINARY_DIR}/scaling_smoke.tsv
            --quick --mpi-quick
            --mpiexec ${MPIEXEC_EXECUTABLE}
            --mpi-piso $<TARGET_FILE:chflow-3d-mpi-piso>)
    set_tests_properties(verify.mpiScalingSmoke PROPERTIES TIMEOUT 300)
endif()

# A11 / §5.133 cross-check: PETSc's own MPI machinery (MatCreateAIJ + KSPCG,
# PETSc's contiguous-block partition) against the homegrown distributed CSR CG
# (coordinate-median partition) on the same 16384-cell graph-Laplacian system.
# The checker runs BOTH apps at ranks 1/2/4, re-derives the analytic solution
# from the case polynomial and the per-cell dump centres, and additionally
# requires the two distributed solutions to agree cell by cell. Registered
# only when both MPI targets exist (i.e. a real PETSc was found and built).
if(MPI_CXX_FOUND
        AND TARGET chflow-3d-petsc-distributed
        AND TARGET chflow-mpi-linear-solver)
    add_test(
        NAME verify.petscDistributed
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_petsc_distributed.py
            ${MPIEXEC_EXECUTABLE}
            $<TARGET_FILE:chflow-3d-petsc-distributed>
            $<TARGET_FILE:chflow-mpi-linear-solver>
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/petscDistributed/case.dict)
else()
    set(_petsc_skip_reasons "")
    if(NOT MPI_CXX_FOUND)
        set(_petsc_skip_reasons "${_petsc_skip_reasons}no MPI CXX toolchain found; ")
    endif()
    if(NOT TARGET chflow-3d-petsc-distributed)
        set(_petsc_skip_reasons "${_petsc_skip_reasons}PETSc distributed target not built (needs CHFLOW_WITH_PETSC=ON and a real PETSc installation); ")
    endif()
    if(NOT TARGET chflow-mpi-linear-solver)
        set(_petsc_skip_reasons "${_petsc_skip_reasons}MPI linear-solver target not built; ")
    endif()
    message(STATUS "tests: verify.petscDistributed skipped: ${_petsc_skip_reasons}"
                   "the PETSc cross-check is registered only in MPI+PETSc enabled builds")
endif()

if(CHFLOW_PYTHON_BINDINGS)
    add_test(
        NAME python.bindings
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings.py)
    # path separator is ':' on POSIX, ';' on Windows. ENVIRONMENT is itself a
    # CMake list, so a raw ';' (even from $<SEMICOLON>) splits it into two
    # entries and drops the second path. '\;' is an escaped semicolon: it stays
    # inside one list element and reaches the process as a literal ';'.
    if(WIN32)
        set(cf_path_sep "\;")
    else()
        set(cf_path_sep ":")
    endif()
    set_tests_properties(python.bindings PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    add_test(
        NAME python.history_match
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_history_match.py)
    set_tests_properties(python.history_match PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Coupling family: 1D<->3D steady interface solve, structured per-edge result.
    add_test(
        NAME python.coupling
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_coupling.py)
    set_tests_properties(python.coupling PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Transient coupling family: per-step 1D<->3D interface series, single and
    # multi edge, structured per-step result.
    add_test(
        NAME python.coupling_transient
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_coupling_transient.py)
    set_tests_properties(python.coupling_transient PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # P1-17 (2) / §5.570: transient coupled binding honours detail.phases.pvt.
    add_test(
        NAME python.coupling_transient_pvt
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_bind_pvt.py
            ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledPvtPhases/case.dict)
    set_tests_properties(python.coupling_transient_pvt PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Scalar transport family: advection-diffusion / pure diffusion closed-form
    # reconciliation against the checker's own analytic profiles.
    add_test(
        NAME python.scalar_transport
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_scalar.py)
    set_tests_properties(python.scalar_transport PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Melting / phase-change family: enthalpy inversion latent-step closed
    # forms, front balance, Darcy separation and loud refusals.
    add_test(
        NAME python.melting
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_melting.py)
    set_tests_properties(python.melting PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Combustion family: Arrhenius rate, sinh closed-form fuel profile, rate
    # law, pinned oxidiser, discrete fuel balance and loud refusals.
    add_test(
        NAME python.combustion
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_combustion.py)
    set_tests_properties(python.combustion PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # VOF family: plane-translation conservation/boundedness, PLIC band/planes/
    # area/curvature read-out against the cell-sharp disk closed form.
    add_test(
        NAME python.vof
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_vof.py)
    set_tests_properties(python.vof PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # DPM family: one-way frozen-carrier trajectory (SN drag / explicit Euler)
    # and two-way Picard feedback; per-cell drag impulse reconciled to the
    # particle drag integral.
    add_test(
        NAME python.dpm
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_dpm.py)
    set_tests_properties(python.dpm PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Mixture PBM family: monodisperse moment balance + drift-flux slip, Euler
    # replay, closed forms, no-growth twin and loud refusals.
    add_test(
        NAME python.pbm
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_pbm.py)
    set_tests_properties(python.pbm PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # QMOM family: two-node Gaussian quadrature, constant-kernel Smoluchowski
    # moment replay, closed forms, quadrature identity and loud refusals.
    add_test(
        NAME python.qmom
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_qmom.py)
    set_tests_properties(python.qmom PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # LES family: algebraic Smagorinsky/WALE SGS viscosity on the seeded shear,
    # analytic filter width, strain and kinetic-energy anchors, refusals.
    add_test(
        NAME python.les
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_les.py)
    set_tests_properties(python.les PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # RSM family: six Reynolds-stress components, epsilon/k/nut/production,
    # isotropic-start and realizability invariants, validation refusals.
    add_test(
        NAME python.rsm
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_rsm.py)
    set_tests_properties(python.rsm PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Radiation DO/S2S/P1 family: analytic exponential slab, closed-form wall
    # fluxes and discrete balance, S2S view-factor limit, P1 trend, refusals.
    add_test(
        NAME python.radiation_do
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_radiation_do.py)
    set_tests_properties(python.radiation_do PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # ALE family: rigid translation / expansion vertex motion, GCL residual and
    # mesh-volume/length laws, first-order-in-dt GCL convergence, refusals.
    add_test(
        NAME python.ale
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_ale.py)
    set_tests_properties(python.ale PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Dynamic-mesh 6DoF: GCL-corrected relative-flux scalar transport, closed-form
    # translation/rotation body ODEs, static twin, validation refusals.
    add_test(
        NAME python.dynmesh
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_dynmesh.py)
    set_tests_properties(python.dynmesh PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # Incompressible NS: laminar transient PISO start-up series and steady SIMPLE
    # Poiseuille profile/flux conservation, BC defaults, missing-block refusals.
    add_test(
        NAME python.ns
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_ns.py)
    set_tests_properties(python.ns PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
    # 3D family: mesh -> field -> built-in P1 solve -> NumPy arrays.
    add_test(
        NAME python.solver3d
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/python/test_bindings_3d.py)
    set_tests_properties(python.solver3d PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python${cf_path_sep}$<TARGET_FILE_DIR:chflow_core>")
endif()

# ---- CLI (Rust) ----
find_program(CARGO_EXECUTABLE cargo)
if(CARGO_EXECUTABLE)
    add_test(NAME cli.unit
        COMMAND ${CARGO_EXECUTABLE} test --offline --quiet
            --manifest-path ${PROJECT_SOURCE_DIR}/cli/Cargo.toml
            --target-dir ${CMAKE_BINARY_DIR}/cli)
    add_test(NAME cli.runSteady
        COMMAND ${CARGO_EXECUTABLE} run --offline --quiet
            --manifest-path ${PROJECT_SOURCE_DIR}/cli/Cargo.toml
            --target-dir ${CMAKE_BINARY_DIR}/cli
            -- run steady ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetwork/case.dict)
    set_tests_properties(cli.runSteady PROPERTIES
        ENVIRONMENT "CHUANFLOW_BIN_DIR=$<TARGET_FILE_DIR:chflow-1d-steady>")
    add_test(NAME cli.runTransient
        COMMAND ${CARGO_EXECUTABLE} run --offline --quiet
            --manifest-path ${PROJECT_SOURCE_DIR}/cli/Cargo.toml
            --target-dir ${CMAKE_BINARY_DIR}/cli
            -- run transient ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientBlowdown/case.dict)
    set_tests_properties(cli.runTransient PROPERTIES
        ENVIRONMENT "CHUANFLOW_BIN_DIR=$<TARGET_FILE_DIR:chflow-1d-transient>")
    add_test(NAME cli.runPvt
        COMMAND ${CARGO_EXECUTABLE} run --offline --quiet
            --manifest-path ${PROJECT_SOURCE_DIR}/cli/Cargo.toml
            --target-dir ${CMAKE_BINARY_DIR}/cli
            -- run pvt ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtFlash/case.dict)
    set_tests_properties(cli.runPvt PROPERTIES
        ENVIRONMENT "CHUANFLOW_BIN_DIR=$<TARGET_FILE_DIR:chflow-pvt>")
    # All four share --target-dir ${CMAKE_BINARY_DIR}/cli. Under `ctest -j`,
    # `cargo run` could exec the just-built binary while a sibling `cargo test`
    # relinked it (delete+recreate), yielding a spurious
    # "could not execute process ... No such file or directory". Serialise them
    # on the target directory so the gate is deterministic; assertions unchanged.
    set_tests_properties(cli.unit cli.runSteady cli.runTransient cli.runPvt
        PROPERTIES RESOURCE_LOCK cli_cargo_target)
endif()

# 5.110 increment D: opt-in built-in Weinaug-Katz (1943) parachor table. The
# checker transcribes the published values independently, re-derives sigma
# from the reported PR phase state, and holds an explicit-declaration twin
# byte-identical; `fromTable` with a table-absent component fails loudly.
add_test(
    NAME verify.pvtBuiltinTables
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_builtin_tables.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBuiltinTables/case.dict)

# README IO: OpenFOAM ASCII polyMesh import. The checker re-parses the same
# polyMesh files in Python, re-derives volumes by the divergence theorem and
# holds gated twins / refusals.
add_test(
    NAME verify.openfoamMesh
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_openfoam_mesh.py
        $<TARGET_FILE:chflow-openfoam-mesh>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/openfoamBox/case.dict)

# README M6: cf::backend CPU parallel-for abstraction. The checker restates
# both closed-form checksums and requires active/serial/analytic to agree bit
# for bit.
add_test(
    NAME verify.backendCpu
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_backend.py
        $<TARGET_FILE:chflow-3d-backend>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/backendCpu/case.dict)

# README M6: black-oil separator cascade (Standing / Vazquez-Beggs / DAK
# re-derived independently; per-stage mass closure; gated twin refused).
add_test(
    NAME verify.pvtSeparator
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_separator.py
        $<TARGET_FILE:chflow-separator>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtSeparator/case.dict)

# D13 increment 4: Prandtl thermal conductivity + hydrate Clausius–Clapeyron
# (declared-input pvt closures; checker restates both closed forms in Python,
# six loud rejections, and a zero-declaration byte-identical twin).
add_test(
    NAME verify.pvtThermalHydrate
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_thermal_hydrate.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtThermalHydrate/case.dict)

# E8: simplified van der Waals - Platteeuw hydrate equilibrium (declared-input
# Langmuir constants + linearised Delta_mu_w). Checker re-derives PR flash and
# the vW-P occupancy/bisection independently in Python (125 checks), with CC
# slope bound, single-guest closed form, Langmuir->0 twin and nine rejections.
add_test(
    NAME verify.pvtHydratePWHc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_hydrate_pwhc.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtHydratePWHc/case.dict)

# D13 increment 5: non-isothermal (PH) flash with declared cp(T) + PR da/dT
# departure enthalpy. Checker independently transcribes PR76 and re-derives
# H(T) at each sample, verifies phFlash solves back, five rejections, twin.
add_test(
    NAME verify.pvtNonIsothermal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_non_isothermal.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtNonIsothermal/case.dict)

# Gas-flux consistency (gvol = vM - flux): the checker re-derives the
# model's defining identity F + G = vM from the reported per-face flux
# rows alone, asserts the EOS gas-pressure front invariance p == rhoG
# gasR T on the rate-driven and fixedPressure front translations (every
# criterion (a)/(b)/(c)), closes the gas volume balance injected -
# discharged == inventory change per step, verifies the Wood
# homogeneous-mixture sound-speed option rides the re-derived a_wood and
# the undeclared twin rides the EOS speed, and proves the zero-declaration
# uniform twin clean plus 7 loud rejections (wood without a declared
# liquid sound speed, mutual exclusions, unknown words, non-positive aL,
# EOS off, contradictory disabled declarations).
add_test(
    NAME verify.transientGasFluxConsistency
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_gas_flux_consistency.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientGasFluxConsistency)

# 5.185 (W-class): the well-control reservoir inflow of the 1D transient
# kernel. A gas kick taken underbalanced is shut in (exact first-order pressure
# build and influx decay), a continuous underbalanced arm holds the PI law and
# the steady balance q == Q_pipe, and an overbalanced arm must charge exactly
# nothing and reproduce the undeclared twin byte for byte; seven loud refusals.
add_test(
    NAME verify.transientWellControl
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_well_control.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientWellControl/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/transientWellControl_tmp)

# 5.226 (W-class): distributed well control. A gas kick migrates up a marched
# segmented annulus (graded drift-flux slip, pV=const expansion, distributed
# Darcy-Weisbach friction) under a BOP ram that closes on a declared Kv
# schedule; the friction arm re-derives the closed-form segment sum, the
# passive twin proves the column is byte-inert, and eight refusals are loud.
add_test(
    NAME verify.transientWellControlDistributed
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_well_control_distributed.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientWellControlDistributed/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/transientWellControlDistributed_tmp)

# 5.186 (F-class): hydrate as a NON-BLOCKING flow-assurance field. In the
# growing arm h moves while d_eff stays D sqrt(1 - wax) and the liquid
# viscosity stays muL (1 + 2.5 water cut) on every section of every frame; the
# passive twins (frozen h at 0.1 against 0.5) must print identical hydraulic
# lines, i.e. h is read by no equation that carries flow.
add_test(
    NAME verify.twoFluidHydrateNonBlocking
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_hydrate_nonblocking.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHydrateNonBlocking/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/hydrateNonBlocking_tmp)

# 5.187 (F-class): the transient flow-assurance risk report -- API RP 14E
# erosion at the worst section, the non-blocking hydrate subcooling bands and
# the CO2/H2S partials, every frame, byte-inert against the undeclared twin.
add_test(
    NAME verify.twoFluidRiskReport
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_risk_report.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidRiskReport/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidRisk_tmp)

# 5.227 (F-class): hydrate blockage - the opt-in counterpart of the 5.186
# non-blocking reading. The deposition arm re-derives the implicit layer
# balance and dEff == D - 2*delta on every section of every frame; the
# bridging arm holds vm == 0 exactly on every frame whose h reaches the
# packing limit; the passive twin (blockage undeclared) prints no column and
# the inert declaration is byte-identical to it; loud refusals.
add_test(
    NAME verify.twoFluidHydrateBlockage
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_hydrate_blockage.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHydrateBlockage/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidBlockage_tmp)

# 5.228 (F-class): erosion / corrosion hydraulic feedback - the opt-in
# counterpart of the 5.187 read-only risk report. The erosion arm grows the
# bore by exactly erosionRate*dt on every frame above the section's own API
# RP 14E limit; the corrosion arm grows it by corrosionRate*dt while the
# 0.5 psia sour line holds; the passive twin prints no dEff column; loud
# refusals.
add_test(
    NAME verify.twoFluidErosionCorrosionFeedback
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_erosion_corrosion_feedback.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidErosionCorrosionFeedback/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidFeedback_tmp)

# 5.230 (F-class): time-varying ambient temperature. The schedule arm's
# reported wallT column matches the piecewise-linear interpolation of the
# declared (times, ambientT) closed form, and the temperature field marches
# the implicit-Euler relaxation onto the moving wall; the passive twin (no
# ambientSchedule) keeps the 5.144 constant-wall answer byte-identical; a
# constant schedule reproduces it exactly; loud refusals.
add_test(
    NAME verify.twoFluidAmbientSchedule
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_ambient_schedule.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidAmbientSchedule/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidSchedule_tmp)

# 5.229 (H1b): six-equation distributed phase momentum. The checker re-derives
# the exact 2x2 per-phase implicit-Euler recursion (Churchill wall friction
# per phase, dynamic-closure drag K = C|uG-uL| semi-implicit through the
# origin secant, EOS pressure gradient face-centred) frame by frame from the
# reported alpha/p/uG/uL columns; the uniform arm witnesses the dp/dx = 0
# slip relaxation onto its lagged terminal value; the write-back arm adds the
# acoustic face-velocity superposition from the reported aunode lines; the
# passive twin and the enable-false variant stay byte-identical to the
# undeclared path; loud refusals.
add_test(
    NAME verify.twoFluidSixEquation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_six_equation.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSixEquation/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidSixEquation_tmp)

# 5.689: opt-in explicit Godunov CFL-adaptive time step (time cfl/dtMin/dtMax)
add_test(
    NAME verify.twoFluidAdaptiveCfl
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_adaptive_cfl.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidAdaptiveCfl_tmp)

# 5.433 (T35 increment B): the fully-implicit main pressure-velocity
# (-holdup-mass) block Newton. Byte-identical default, a coarse arm the
# explicit CFL guard refuses, fine-dt agreement with the explicit arm,
# per-frame conservation re-derived from the reported columns, a loud
# non-convergence refusal, and the rejected combinations.
add_test(
    NAME verify.twoFluidImplicitPV
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_implicit_pv.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidImplicitPV/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidImplicitPV_tmp)

# 5.485 (LIVECL): live wall-friction and interfacial-drag closures inside the
# six-equation implicit Newton. Opt-in default byte-identical, the live and
# frozen momentum residuals re-derived per frame from the reported columns
# (each satisfies only its own closure rows), the Schiller-Naumann drag arm,
# the O(dt) live/frozen gap shrinkage, the lagged-pressure combination and
# the loud refusals.
add_test(
    NAME verify.twoFluidLiveClosures
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_live_closures.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidLiveClosures/caseSaddle.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidLiveClosures_tmp)
set_tests_properties(verify.twoFluidLiveClosures PROPERTIES TIMEOUT 120)

# 5.450 (J2): the large-dt accuracy anchors. Bit-identical freeze of the
# exact discrete fixed points (uniform and slug holdup) on both implicit
# arms, the closed first-moment balances re-derived per frame from the
# reported columns on the acoustic-CFL-375 coarse arms, the narrowed
# force-free relaxation witness (bounded ringing, reservoir-clamped mean,
# envelope decay, and the lagged arm loudly refused where the saddle arm
# runs), and the fills-gas refusal.
add_test(
    NAME verify.twoFluidAccuracy
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_accuracy.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidAccuracy/caseFrozen.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidAccuracy_tmp)

# 5.451 (J3): the flash -> holdup / interphase mass transfer closure. The
# sealed resting line with an all-liquid feed condenses along the exact
# discrete geometric decay of Gamma = -mG/tau at any dt (mass invariant,
# beta 0), the methane feed crosses the bubble point and settles on the
# closed-loop fixed point, the undeclared twin never transfers, and the
# refusals (tau <= 0, unknown key, no composition, no gasR) are loud.
add_test(
    NAME verify.massTransfer
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_mass_transfer.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/massTransfer/caseCondense.dict
        ${CMAKE_CURRENT_BINARY_DIR}/massTransfer_tmp)

# 5.487 (MTFULL): the complete interphase mass-transfer closure. Each opt-in
# key is byte-identical by default; the sealed condensation line keeps the
# exact discrete decay and books the latent heat in the section capacity; on
# the coupled six-equation deck every Newton row (R1-R4) and the thermal row
# are re-derived per frame with the transfer, momentum-exchange and latent
# sources (dropping any source breaks its row); implicit vs fractional split,
# momentum on/off and first-order dt convergence close the mechanisms, and
# the nine declaration refusals are loud.
add_test(
    NAME verify.twoFluidMassTransferFull
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_mass_transfer_full.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidMassTransferFull/caseImplicit.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidMassTransferFull_tmp)
set_tests_properties(verify.twoFluidMassTransferFull PROPERTIES TIMEOUT 120)

# 5.545 (INTERMOM, P0-1): cross-phase momentum flux of the interphase mass
# transfer on both six-equation momentum arms: explicit 2x2 row replay with
# the source (fails without it / with the wrong donor), implicit four-row
# residual replay with the source (fails without it), trajectory identity
# with the 5.487 massTransfer momentum key, byte-identical key-off twin and
# the six loud refusals.
add_test(
    NAME verify.twoFluidInterphaseMomentum
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_interphase_momentum.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidInterphaseMomentum/caseExplicit.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidInterphaseMomentum/caseImplicit.dict)

# 5.546 (PTHMOM, P0-1): phaseThermal wall boiling/condensation mass flux gam
# coupled to the two-fluid slip closure (dynamic reduced slip ODE and full
# vM-fixed gas-momentum arm): frame-by-frame independent slip-row replay from
# the reported superficial velocities, source-removed / wrong-receiver /
# swapped-density controls, one-step lag pinned to frame 1, slip damping,
# false/deleted-key byte-identical twins, a condensation variant (gam < 0) and
# the loud refusals.
add_test(
    NAME verify.twoFluidPhaseMomentum
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_phase_momentum.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseMomentum/caseDynamic.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseMomentum/caseFull.dict)

# 5.452 (J4): the transient node network energy equation. The mixing arm's
# whole temperature trajectory is replayed frame by frame from the reported
# committed rates (the implicit Euler balance to machine precision), the
# fixed point is the flow-weighted mix, the relaxation time is the residence
# time, the no-energy twin's hydraulics are byte-identical (the block is
# passive), the resting heater node ramps along the exact closed form, and
# five refusals (missing cp / missing ambient / cp <= 0 / unknown key / a
# free node without a volume) are loud.
add_test(
    NAME verify.transientEnergy
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_energy.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientEnergy/caseMix.dict
        ${CMAKE_CURRENT_BINARY_DIR}/transientEnergy_tmp)

# 5.453 (J5): the flow-sign diagram on the partitioned 1D<->3D interface. The
# steady forward twin is byte-identical to the shipped coupled1d3d lines once
# the " s 1" column is stripped; the mirror arm (the coupled edge drawn against
# its flow) converges under the diagram to the forward arm's q and dpBlock with
# s -1 on every interface line, and stays pinned at residual ~2 / NOT converged
# without it; the transient reversal latches the sign level by level, reports
# the crossing level's full |q| + |qPrev| swing, keeps the residual bounded,
# and its unflagged twin is byte-identical; flowSign with a thermal block
# exchange is refused loudly.
add_test(
    NAME verify.coupledFlowSign
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_flow_sign.py
        $<TARGET_FILE:chflow-coupled-1d3d>
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledFlowSign
        ${CMAKE_CURRENT_BINARY_DIR}/coupledFlowSign_tmp)
# four steady arms and two ~60-step transient series with a partner block
# behind every interface pass
set_tests_properties(verify.coupledFlowSign PROPERTIES TIMEOUT 3600)

# 5.429 (T31): Re/morphology-dependent interfacial drag (Schiller-Naumann) on the
# dynamic slip closure. Proves the constant-C default is bit-exact, the law reaches
# the momentum equation, is monotone in droplet diameter (area concentration), brackets
# the constant across Re regimes, responds to continuous-phase viscosity, and refuses
# an unknown law / a missing diameter.
add_test(
    NAME verify.dragLaw
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_drag_law.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidDragLaw/case.dict)
set_tests_properties(verify.dragLaw PROPERTIES TIMEOUT 600)

# README M5: Tauri GUI (command-layer Rust unit tests, offline build, and the
# DOM-free frontend pure-function tests). Only registered when cargo / node
# exist, so a bare environment keeps every CTest green.
find_program(CHFLOW_GUI_CARGO cargo)
find_program(CHFLOW_GUI_NODE node)
# CI workers start with an empty Cargo registry; a hard-coded --offline makes
# gui.unit/gui.build fail there with "failed to select a version ... (locked to
# ...)" even though Cargo.lock is complete. Networked --locked is the default
# (cache is still reused); pass -DCHFLOW_GUI_CARGO_OFFLINE=ON on an air-gapped
# machine to restore the old behaviour.
option(CHFLOW_GUI_CARGO_OFFLINE "Run the GUI cargo tests with --offline" OFF)
if(CHFLOW_GUI_CARGO_OFFLINE)
    set(_chflow_gui_cargo_offline --offline)
else()
    set(_chflow_gui_cargo_offline)
endif()
if(CHFLOW_GUI_CARGO AND CHFLOW_GUI_NODE)
    add_test(NAME gui.unit
        COMMAND ${CHFLOW_GUI_CARGO} test --locked ${_chflow_gui_cargo_offline} --quiet
            --manifest-path ${PROJECT_SOURCE_DIR}/gui/Cargo.toml
            --target-dir ${CMAKE_BINARY_DIR}/gui)
    add_test(NAME gui.build
        COMMAND ${CHFLOW_GUI_CARGO} build --locked ${_chflow_gui_cargo_offline} --quiet
            --manifest-path ${PROJECT_SOURCE_DIR}/gui/Cargo.toml
            --target-dir ${CMAKE_BINARY_DIR}/gui)
    add_test(NAME gui.frontend
        COMMAND ${CHFLOW_GUI_NODE} --test
            ${PROJECT_SOURCE_DIR}/gui/tests/frontend.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/dictBlocks.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/olgaSearch.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/pipeSubBlocks.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/resultsExport.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/dictCoverage.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/enginePanel.test.mjs)
    # first offline resolution walks the full cached dependency tree
    set_tests_properties(gui.unit gui.build PROPERTIES TIMEOUT 900)

    # 零依赖浏览器 DOM 冒烟层：node --test 驱动系统 Chrome（CDP），托管
    # gui/frontend/dist 并注入 __TAURI_INTERNALS__.invoke mock，跑
    # GUI 测试清单的 25 条 A 级冒烟用例。不需要 npm 包，
    # 也不需要内核二进制。机器上没有 Chrome 时测试自身全部 skip 并 exit 0，
    # 不会让 CI 变红（可用 CHFLOW_CHROME 指定可执行文件）。
    add_test(NAME gui.dom
        COMMAND ${CHFLOW_GUI_NODE} --test
            ${PROJECT_SOURCE_DIR}/gui/tests/dom/domSmoke.test.mjs
            ${PROJECT_SOURCE_DIR}/gui/tests/dom/domDevices.test.mjs)
    set_tests_properties(gui.dom PROPERTIES TIMEOUT 300)

    # B 级真内核回归层：同一 DOM 层经 CDP Runtime.addBinding 把 invoke 转发
    # 到 Node，child_process 真跑 build2 下的 chflow-1d-steady /
    # chflow-1d-point-elements（可用 CHFLOW_KERNEL_DIR 指定）。机器上没有
    # Chrome 或没有内核二进制时，测试自身全部 skip 并 exit 0，不让 CI 变红。
    add_test(NAME gui.domKernel
        COMMAND ${CHFLOW_GUI_NODE} --test
            ${PROJECT_SOURCE_DIR}/gui/tests/dom/domKernel.test.mjs)
    set_tests_properties(gui.domKernel PROPERTIES TIMEOUT 300)
endif()

# 5.673: GUI dictionary coverage audit (dataset drift check + self-consistency).
# Re-extracts the 1D kernel case-level top blocks from src/1d/src/*.cpp,
# re-scans gui/frontend/dist/*.js (excluding the generated dataset itself) and
# requires gui/frontend/dist/dictCoverage.js to equal a fresh regeneration.
if(Python3_EXECUTABLE)
    add_test(
        NAME gui.dictCoverage
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_gui_dict_coverage.py
            ${PROJECT_SOURCE_DIR} --check)
endif()

# 5.726 (MSCHEMA): GUI model <-> kernel dictionary unified schema guard.
# modelSchema.js is the single mapping from editor model fields to kernel
# destinations; the checker drives the real serializer (node) and verifies
# every destination key/block against network.cpp / transient.cpp /
# pointElementsApp.cpp, plus mutation refusals.
if(Python3_EXECUTABLE AND CHFLOW_GUI_NODE)
    add_test(
        NAME verify.guiModelSchema
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_gui_model_schema.py
            ${CHFLOW_GUI_NODE}
            ${PROJECT_SOURCE_DIR})
    set_tests_properties(verify.guiModelSchema PROPERTIES TIMEOUT 120)
endif()

# 5.231 (H3): the separator AS a network row. The row clamps both outlet node
# pressures to the inlet minus dP (derived unknowns, exact), the lines take
# their demand there, and the arriving feed is flashed by the Separator.h
# allocation function. Checker re-derives the mass closure (1e-10), the edge
# volume sum, the dP statement from the node pressures, and the twin case
# against the independent chflow-separator app on rs/bo/bg/gasLiberated
# (1e-9); efficiency out of [0,1], negative dP, a non-positive declared
# feedRate, an unknown gasNode and a converged row with no feed are refused.
add_test(
    NAME verify.networkSeparatorRow
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_separator_row.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkSeparatorRow/case.dict
        $<TARGET_FILE:chflow-separator>)

# 5.234 (H3): the 5.107 two-point QMOM as a pipe block on the steady network.
# Each of the march's 24 segments advances M0..M3 by its residence time
# against the constant-kernel Smoluchowski source, and past dThreshold the
# segment pays Brinkman mu (1 + 2.5 phi). Checker replays the whole moment
# and friction march in Python from the case text and the solved rate
# (M1 conserved to 1e-10, M0 monotonically down), checks the no-flow arm
# freezes the population, the threshold gate and the phi slope on muEff, an
# undeclared twin with no qmom line, and the five loader rejections.
add_test(
    NAME verify.networkQmom
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_qmom.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkQmom/case.dict)

# 5.284 (I6): IPR family (Vogel/Jones/Fetkovich/composite). Checker re-derives
# each form's closed-form q(p) in Python, verifies rateMax at p=0, and
# monotonicity across the test-pressure sweep.
add_test(
    NAME verify.networkIprFamily
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_ipr_family.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkIprFamily/case.dict)

# 5.285 (I6): hard-ring network solve. Checker replays the Laplacian + source
# RHS in Python, verifies mass conservation at every free node, and checks
# the fixed-pressure boundary arm.
add_test(
    NAME verify.networkRingSolve
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_ring_solve.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkRingSolve/case.dict)

# 5.286 (I6): Reconcile meter balancing (weighted least squares). Checker
# re-derives the projection onto the conservation subspace and verifies the
# residual is orthogonal to the constraint rows.
add_test(
    NAME verify.networkReconcile
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_reconcile.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkReconcile/case.dict)

# 5.332 (gap close-out): the reconcile -> re-solve loop. The checker re-derives
# the same WLS projection in pure Python, ties the applied meter values and
# the re-solved pipe rates to it (the network carries x1, x2 and x1+x2 == x3),
# proves the 5.286 report and the loop print the SAME x bitwise, proves the
# undeclared twin byte-identical and grades the refusals.
add_test(
    NAME verify.networkReconcileLoop
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_reconcile_loop.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkReconcileLoop)

# 5.287 (I6): MBAL material-balance tank. Checker verifies produced volume
# equals the underground withdrawal (1e-12) and the pressure-volume
# trajectory is monotonic.
add_test(
    NAME verify.networkMbal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_mbal.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkMbal/case.dict)

# 5.288 (I6): water-injection network. Checker verifies injection allocation
# matches the conductance-analogy closed form.
add_test(
    NAME verify.networkWaterInjection
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_water_injection.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkWaterInjection/case.dict)

# 5.289 (I6): gas-lift optimization. Checker verifies total liquid production
# is monotone and bounded in the gas-injection sweep.
add_test(
    NAME verify.networkGasLiftOpt
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_network_gas_lift_opt.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/networkGasLiftOpt/case.dict)

# 5.238 (H3): the PR1978 alpha branch. kappa switches at omega = 0.491 from
# the PR76 quadratic to the PR78 cubic, in ONE prKappa function shared by
# a(T) and prDaDT. Checker re-derives both closed forms in Python: the
# omega = 0.4 arm bitwise (the pre-5.238 kernel, operation order included),
# the omega = 0.5 arm at 1e-14, dadT on the same branch, and the
# flash/enthalpy twin continuity across the switch; custom components with a
# non-positive Tc or fraction are refused.
add_test(
    NAME verify.pvtPr78
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_pr78.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtPr78/case.dict)

# I1 (5.290): UNIFAC / modified-Dortmund activity coefficients. The checker
# re-derives the published combinatorial and residual arms in Python from the
# case-declared group tables at 1e-12, pins pure-component gamma == 1
# bitwise, proves the b = c = 0 Dortmund residual arm is bitwise the original
# UNIFAC residual (temperature-correction twin) while the combinatorial arm
# differs, and grades the negative-temperature / undeclared-subgroup /
# negative-count refusals plus the zero-declaration byte-identity.
add_test(
    NAME verify.pvtUnifac
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_unifac.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtUnifac/case.dict)

# batch-olga-pvt (Multiflash correlation coverage):
# Mathias-Copeman alpha arm -- single source prAlphaDerivative shared by
# a(T), prDaDT and the echo; undeclared components stay bitwise PR76/PR78,
# the supercritical MC arm is alpha == 1 / dadT == 0 exactly, bad
# declarations are refused.
add_test(
    NAME verify.pvtMcAlpha
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_mc_alpha.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtMcAlpha/case.dict)

# Section 11 (medium gap): Twu (1995) three-parameter alpha for the PR and
# the SRK family (one shared twuAlpha1995 source; undeclared components stay
# bitwise on the Soave-type arm), plus declarative per-component volume
# translation (shiftC, or the Peneloux zra estimate) applied at the density
# read-out with the flash VLE lines proven bitwise invariant. alpha(Tr=1)==1
# bitwise, the Thern-L deviation direction, and bad declarations refused.
add_test(
    NAME verify.pvtTwuAlpha
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_twu_alpha.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtTwuAlpha/case.dict)

# Sutton (1985) pseudo-criticals + Wichert-Aziz (1972) sour correction +
# Lee-Gonzalez-Eakin (1966) gas viscosity; sweet twin is the identity,
# zero-gravity and A+B>1 refusals.
add_test(
    NAME verify.pvtGasPvt
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_gas_pvt.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtGasPvt/case.dict)

# COSTALD (Hankinson-Thomson 1979) saturated volume, pure + published
# corresponding-states mixture rules; the one-component limit must equal
# the pure arm, out-of-band Tr refused.
add_test(
    NAME verify.pvtCostald
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_costald.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtCostald/case.dict)

# Antoine (NIST mmHg/degC) + Wagner 2.5-5 (IAPWS-92 water set) vapour
# pressures with external anchors (100 degC ~ 1 atm; 373.1243 K = 101325 Pa)
# and the above-Tc zero arm.
add_test(
    NAME verify.pvtPsatCorr
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_psat_corr.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtPsatCorr/case.dict)

# I1 (5.291): Lee-Kesler / mBWR corresponding states. The checker solves both
# reduced-BWR equations independently (published 1975 constants, damped
# Newton), ties Z0/Z1/Z and the reduced volumes at 1e-10, requires the echoed
# residuals below 1e-12, proves omega = 0 collapses Z to Z0 bitwise and the
# low-pressure limit Z -> 1, and grades the negative-Tr / zero-Pr refusals.
add_test(
    NAME verify.pvtLeeKesler
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_leekesler.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLeeKesler/case.dict)

# I1 (5.292): GERG-2008 subset (Helmholtz engine). The checker re-derives the
# pure p(T, rho) closed form from the declared (n d t l) residual terms at
# 1e-10, re-solves the mixture density Newton from the echoed state, checks
# the ideal-gas limit Z -> 1 and the declared deviation direction of the
# mixture p against the PR one-fluid pressure, and grades the non-positive
# temperature/density refusals.
add_test(
    NAME verify.pvtGerg
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_gerg.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtGerg/case.dict)

# I1 (5.293): CPA (SRK + Wertheim 1A association). The checker re-derives the
# monomer fraction X from the mass-action closed form at 1e-12, reproduces
# the full CPA pressure from the echoed v, pins the SRK-degeneracy twin
# (a1 = 0: X == 1 bitwise and v equals the SRK cubic root at 1e-10), and
# grades the negative-association-strength refusal.
add_test(
    NAME verify.pvtCpa
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_cpa.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtCpa/case.dict)

# I1 (5.294): truncated virial EOS. The checker re-derives the Tsonopoulos
# B0/B1/B closed form at 1e-12, B' = B/(RT), the pressure-series Z at 1e-12,
# the Z -> 1 low-pressure limit and the v -> infinity (B/V) behaviour, and
# grades the negative-temperature refusal.
add_test(
    NAME verify.pvtVirial
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_virial.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtVirial/case.dict)

# 5.470 (EoS): BWR 1940 eight-constant pure form (src/pvt/src/bwr.cpp). 密度
# Newton 在发表单位制 (p kPa, rho kmol/m3) 里逐组分独立重推 (1e-9); 甲烷密度
# 对账 NIST webbook (Setzmann-Wagner, 300 K, 0.1/5.05/10 MPa, 0.5 % 内),
# 方程本体对账教材算例 (N2, 175 K, v=0.10505 m3/kmol -> 10,009 kPa);
# in-case coefficients 覆盖臂与内置行逐位一致; Z->1 / Z<1 / rho 单调;
# 正丁烷高压液相根 (van der Waals 环后) 的 100 步不收敛如实响亮报出
# (converged==0, |residual|>1e6 Pa); 剥掉 bwr 块其余输出逐字节不变;
# 负温度、零压力、无表组分 (water)、7 值系数、表外组分名响亮拒收。
add_test(
    NAME verify.pvtBwr
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_bwr.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBwr/case.dict)

# I1 (5.295): PSRK (SRK + UNIFAC g^E, Michelsen simplified HV, lambda =
# -0.91). The checker re-derives aVdw/bMix/gE_RT (full UNIFAC in Python) and
# the bracket at 1e-12, pins the single-component SRK degeneracy (aMix ==
# aVdw bitwise) and the zero-declaration byte-identity, and grades the
# missing-unifac-arm refusal.
add_test(
    NAME verify.pvtPsrk
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_psrk.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtPsrk/case.dict)

# I1 (5.296): LCVM (linear combination of the HV and MHV1 arms). The checker
# re-derives both arms and the combination at 1e-12, pins the endpoint
# twins (weight 0 == PSRK/MHV1 arm bitwise, weight 1 == HV arm bitwise), and
# grades the out-of-range weight refusal.
add_test(
    NAME verify.pvtLcvm
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_lcvm.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLcvm/case.dict)

# I1 (5.297): Peneloux volume translation on the PR state + IAPWS-95
# Helmholtz engine. The translation checker reproduces lnPhi - c p/(RT)
# bitwise, proves the liquid/vapour lnPhi difference (the K exponent) is
# unchanged to 1e-12 (VLE invariance) and the shifted density closed form;
# the IAPWS-95 checker re-derives p = rho R T (1 + delta alpha_delta) from
# the declared coefficients at 1e-10, pins the delta -> 0 ideal limit at
# 1e-8 and the Newton residual, and grades the negative-temperature and
# mismatched-declaration refusals.
add_test(
    NAME verify.pvtVolumeShift
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_volume_shift.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtVolumeShift/case.dict)
add_test(
    NAME verify.pvtIapws95
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_iapws95.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtIapws95/case.dict)

# Batch-5 (I1): Zudkevitch-Joffe volume translation. The checker re-derives
# c_i = (Omega_c - Zc_exp_i) R Tc_i / Pc_i bitwise from the declared
# criticalCompressibility (PR 0.3074 / SRK 1/3 arms), pins the method arm
# against the same explicit-c run line-for-line, and grades the five loud
# rejections plus the byte-identical opt-in gate.
add_test(
    NAME verify.pvtZudkevitchJoffe
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_zj.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtZudkevitchJoffe/case.dict)

# Batch-7 (methanol dosage): inverse Hammerschmidt w = 100 M dT / (KH + M dT)
# + aqueous mass rate, pinned bitwise against the public closed forms, with
# round-trip / monotonicity / rejection arms and the legacy-gate witness.
add_test(
    NAME verify.pvtMethanolDosage
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_methanol_batch7.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtMethanolDosage/case.dict)

# Batch-8: SENSITIVITY / MULTICASE workflow scheduling. The checker re-derives
# every sweep point / case against the solver itself (override edited into the
# network block, workflow block stripped, base solve re-run), pins the response
# summaries and deltas, proves the byte-identity gate and grades the grammar
# refusals.
add_test(
    NAME verify.steadyWorkflow
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_workflow.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadySensitivity/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyMultiCase/case.dict)

# Section 11 batch-run gap close-out: multiCase failure isolation + the
# cross-case comparison table. The checker re-derives every case against the
# solver itself, proves the NONCONVERGED case neither aborts the batch nor
# pollutes the table, pins the sensitivity -> multiCase degenerate identity
# token-for-token, and grades the case-name / override-path refusals.
add_test(
    NAME verify.steadyNetworkMulticase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_network_multicase.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyNetworkMulticase/case.dict)

# Batch-9 (LLE): the isoactivity two-liquid split. The checker verifies the
# converged state by the defining equations (equal x_i gamma_i across phases,
# feed balance, closure) and pins the NRTL gamma with an independent Python
# re-derivation, plus the four grammar refusals and the byte-identity gate.
add_test(
    NAME verify.pvtLle
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_lle.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLle/case.dict)

# Batch-10 (low priority): de Waard & Milliams (1975) CO2 corrosion rate. The
# checker re-derives the published closed form (7.28 / 1720 K / 0.62) at 1e-12,
# pins the declared velocity-correction arm, checks monotonicity in pCO2 and
# velocity, and grades the four refusals + the byte-identity gate.
add_test(
    NAME verify.pvtCorrosionDeWaard
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_corrosion_batch10.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtCorrosionDeWaard/case.dict)

# Per-batch verification hooks (parallel development); missing hooks are no-ops.
include(${CMAKE_CURRENT_SOURCE_DIR}/verify_1dsteady.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/verify_1dtransient.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/verify_3dturb.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/verify_3dphys.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/verify_3dmesh.cmake OPTIONAL)

# 5.236 (H6): 3D 6DOF 流体应力积分。checker 独立推导封闭面上的柯西合力:
# 静水压力闭包给出精确浮力 Fp = -rho g V (0,0,98.1)、零粘性力(无梯度声明)、
# 力矩 M = r_c(t) x Fp 随网格平移、散度定理体积 == 0.01;应力载荷替换
# bodyForce/drag 后 x=v=0 而转动 DOF 保持阻尼振荡闭式;GCL 质量平衡与均匀标量
# 不回归;剥掉 fluidStress 块后与 F11 基线 stdout 逐字节相同;耦合臂
# (gravity 沿 x、固体闭包清零)验证 x=F/(2m)t^2 与 theta=Mz/(2I)t^2;剪切臂
# (常梯度)合力合力矩为零;开放面 / 负密度 / 未知 patch 名响亮拒收。
# 5.583 (DOFADDED): constant diagonal added mass / added inertia on the 6DOF
# rigid body, `dynamicMesh { addedMass; addedInertia; }` (>=0, default 0).
# Both the declarative and fluidStress body advances use m+addedMass and
# I+addedInertia; zero/absent is stdout byte-identical to the pre-5.583 path.
# Checker replays RK4 and closed forms, twins zero vs absent, larger added
# mass/inertia slowing, fluidStress gravity-x arm driving F_x and M_z, scalar
# invariance/GCL, log line only when nonzero, and negative-value refusals.
add_test(
    NAME verify.dynamicMeshAddedMass
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dynamic_mesh_added_mass.py
        $<TARGET_FILE:chflow-3d-dynamic-mesh>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dDynamicMeshAddedMass/case.dict)
set_tests_properties(verify.dynamicMeshAddedMass PROPERTIES TIMEOUT 120)

# 5.584 (DOFCOUPLING): symmetric x-theta_z added-inertia coupling on the 6DOF
# rigid body, `dynamicMesh { addedCoupling c; }` (kg m, default 0).  The 2x2
# effective mass matrix [[m+addedMass, c],[c, I+addedInertia]] must be positive
# definite; both declarative and fluidStress advances solve the coupled 2x2
# system, c=0 bits back to 5.583.  Checker replays coupled RK4 + 20x-substep
# convergence; twins cover sign flip, near-definite c=1.9, zero/absent byte
# equality to 5.583, fluidStress gravity-x arm, scalar/GCL and det<=0 refusals.
add_test(
    NAME verify.dynamicMeshAddedCoupling
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dynamic_mesh_added_coupling.py
        $<TARGET_FILE:chflow-3d-dynamic-mesh>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dDynamicMeshAddedCoupling/case.dict)
set_tests_properties(verify.dynamicMeshAddedCoupling PROPERTIES TIMEOUT 120)

add_test(
    NAME verify.3dDynamicMesh6DofStress
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_dynamicMesh6DofStress.py
        $<TARGET_FILE:chflow-3d-dynamic-mesh>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dDynamicMesh6DofStress/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dynamicMesh6Dof/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dDynamicMesh6DofStress/caseReject.dict)

# 5.237 (H6): AMR 粗化 + 场量迁移 + remeshing 循环。checker 用 Python 完整镜像
# 循环(显式保守扩散 -> 逐轴 slab 指示子 -> 箱交集体积加权迁移 -> 均匀守恒
# 平移),逐 cycle 对比 AMR_CELL 集合、AMR_CYCLE 计数与 AMR_DONE 质量;判据:
# cycle1 细化 bins3,4,5 至 88 cell 且子格体积和==父格(1e-14)、同父两子 phi
# 相等=父种子 phi(shift<1e-12);cycle2 扩散抹平后粗化回 64 cell 且父 phi==
# 两子体积加权平均(1e-10);cycle3 惰性;mass 恒等于精确积分 0.045、
# massError<=1e-10;剥掉 amr 块的 caseTwin 逐字节不变;coarsen>=refine、
# 负 refineThreshold、cycles/every<1 响亮拒收。
add_test(
    NAME verify.3dAmrRemesh
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_amrRemesh.py
        $<TARGET_FILE:chflow-3d-adaptive-refine>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dAmrRemesh/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dAmrRemesh/caseRefine.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dAmrRemesh/caseCoarsen.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dAmrRemesh/caseTwin.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dAmrRemesh/caseReject.dict)

# 5.255 (D7): LBC viscosity liquid/gas density power law (src/pvt/src/lbcViscosity.cpp)
# 声明输入闭包:residual=(poly^4-1e-4)/xi 逐 rr 重推(1e-12)、稀释极限=组分
# Stiel-Thodos+Herning-Zipperer 闭式(1e-12)、rr 单调增;剥掉 lbcViscosity/
# lbcDiluteGas 块的 caseTwin 逐字节不变;负 rr、xi<=0、mu0<=0 响亮拒收。
add_test(
    NAME verify.pvtLbcVisc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_lbc_visc.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLbcVisc/case.dict)

# 5.256 (D7): thermal-conductivity family (src/pvt/src/thermalConductivity.cpp)
# 声明系数 Stiel-Thodos 低压气体 Tr 幂律 k0=c Tr^m/Xi、Eucken k=mu(cp+5/4 R/M)、
# 修正 Eucken(对照 chemicals Eucken_modified 范例 1e-11)三成员逐式重推(1e-12)、
# Tr 标度翻倍、单原子因子 3.75;剥掉 thermalConductivityFamily 块的 caseTwin
# 逐字节不变;Tc<=0、c<=0、molarMass<=0 响亮拒收。
add_test(
    NAME verify.pvtThermalCondFamily
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_thermal_cond_family.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtThermalCondFamily/case.dict)

# 5.257 (D7): Macleod-Sugden parachor surface tension (src/pvt/src/surfaceTension.cpp)
# cgs 制 sigma=(sum P_i(x_i rhoL-y_i rhoV))^4 逐式重推(1e-12)、sigma^(1/4)
# 线性可加、纯组分极限 (P rho)^4、SI Weinaug-Katz 转写交叉锚(1e-11);剥掉
# surfaceTensionMS 块的 caseTwin 逐字节不变;汽相更重、数组不等长、parachor<=0
# 响亮拒收。
add_test(
    NAME verify.pvtSurfaceTensionMS
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_surface_tension_ms.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtSurfaceTensionMS/case.dict)

# 5.258 (D7): black-oil table generation 1 (src/pvt/src/blackOilGen1.cpp)
# Beal(1946) 死油黏度、Glaso(1980) Rs/泡点、Vazquez-Beggs Rs/Bo、Beggs-Robinson
# 死/活油黏度全表逐格独立重推(1e-12);Rs(p) 单调不减、活油低于死油;剥掉
# blackOilGen1 块的 caseTwin 逐字节不变;非正压力/API 响亮拒收。
add_test(
    NAME verify.pvtBlackOilGen1
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_blackoil_gen1.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBlackOilGen1/case.dict)

# 5.259 (D7): black-oil table generation 2 (src/pvt/src/blackOilGen2.cpp)
# Chew-Connally(1959) 饱和油黏度、Petrosky-Farshad(1993) Rs/泡点、Al-Marhoun
# (1988) Rs/泡点全表逐格独立重推(1e-12);PF 互反往返 1e-5、Rs(p) 单调不减、
# 活油低于死油;剥掉 blackOilGen2 块的 caseTwin 逐字节不变;rsBubble<=0、
# TR<=0 响亮拒收。
add_test(
    NAME verify.pvtBlackOilGen2
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_blackoil_gen2.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBlackOilGen2/case.dict)

# 5.315 (D7): black-oil table generation 3 (src/pvt/src/blackOilGen3.cpp)
# ElSharkawy(1994/2001 族) Rs/泡点/Bob/死油/饱和黏度、Hossain 死油/饱和/三项
# 活油黏度、Bergman 活油黏度、Kartoatmodjo 死油黏度、Egbogah 死油黏度、
# Labedi 泡点/死油黏度、Vazquez-Beggs 泡点、Beggs-Robinson 死油/饱和黏度、
# Khan 活油黏度、Kouzel 活油黏度、De Ghetto(Joghetti) 活油黏度全表逐格独立
# 重推(1e-12);Rs<->pb 精确互反往返 1e-9、VB Rs<->pb 发表精度互反 1e-3、
# Kouzel 发表算例锚点 1.57473、Rs(p) 单调不减、饱和黏度低于死油、活油黏度
# 不低于饱和值;剥掉 blackOilGen3 块的 caseTwin 逐字节不变;非正压力、
# rsBubble<=0、API<=1 响亮拒收。
add_test(
    NAME verify.pvtBlackOilGen3
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_blackoil_gen3.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBlackOilGen3/case.dict)

# 5.315 追加: API 28 中质油 case, 覆盖 ElSharkawy/Vazquez-Beggs 的 API<=30
# 分支与 De Ghetto(Joghetti) 22.3<API<=31.1 活跃带, 同一 checker。
add_test(
    NAME verify.pvtBlackOilGen3Medium
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_blackoil_gen3.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBlackOilGen3Medium/case.dict)

# 5.469 (D8): black-oil table generation 4 — the De Ghetto (Joghetti) heavy-
# oil Rs/pb pair (SPE-30316, 1995; src/pvt/src/blackOilGen4.cpp). 分离压力修正
# γg(p_sp)、修正 VB 形式 Rs 与精确互反泡点逐格独立重推(1e-12);Rs<->pb 往返
# 1e-9、p_sp=114.7 无修正恒等式(1e-15)、VB 起始模型结构锚(1/56.434≈0.0178)、
# 分离器修正方向、Rs(p) 单调、泡点以上钳制;剥掉 blackOilGen4 块的 caseTwin
# 逐字节不变;非正压力、rsBubble<=0、API<=0、separatorPressure<=0、
# gasGravity<=0 响亮拒收。
add_test(
    NAME verify.pvtBlackOilGen4
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_blackoil_gen4.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBlackOilGen4/case.dict)

# 5.316 (批2): NRTL/UNIQUAC/WILSON 活度系数族 (src/pvt/src/activityModels.cpp)
# 三模型逐点 lnGammaC/lnGammaR/lnGamma/gamma 按公开定义式独立重推(1e-12)、
# gE_RT=sum(x lnGamma);纯组分极限 ln g_i(e_i)==0 精确、二元路径 Gibbs-Duhem
# 中点残差 <2e-3(h=0.1 离散误差)、NRTL/Wilson 组合项恒为零;剥掉 activityModels 块的 caseTwin
# 逐字节不变;非正温度、点数不符、未声明组分、非法 tau 列表、非正摩尔体积/
# r 响亮拒收。
add_test(
    NAME verify.pvtActivityModels
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_activity_models.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtActivityModels/case.dict)

# 5.472 (批2 活度族余项): FLORYFV/ENTROPICFV 自由体积组合熵 (Elbro 形式,
# FOV 完整残差两源核实失败记边界)、FH Flory-Huggins 聚合物臂、REGULAR
# Scatchard-Hildebrand 通用入口、电解质 DH/Born/低电解质极限。逐点
# lnGammaC/lnGammaR/lnGamma/gamma 与电解质 lnGammaDH/lnGammaBorn 按公开定义式
# 独立重推 (1e-12);金锚: 纯组分极限逐位零、ln t+1-t<=0、regular 正偏差与
# 无限稀释闭式、FH 等 r 无扰极限与二元经典闭式、DH 极限律斜率 -A z^2、
# 25C A/ln10=0.509 与 B=0.3281/A、1.8246e6/50.29e8 转录一致、eps_ref==eps_r
# Born 逐位零、零浓度 gamma==1 逐位;Gibbs-Duhem 2e-3;剥块孪生逐字节、
# 仅剥新块时批2 nrtl 行逐位不变;13 类响亮拒收。
add_test(
    NAME verify.pvtActivityExtra
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_activity_extra.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtActivityExtra/case.dict)

# 5.473 (Regress): LBCFIT 加权最小二乘回归（src/pvt/src/lbcFit.cpp + regression.cpp）。
# 前向=LBC SPE-915 四次式 + Kay 混合 + Stiel-Thodos/Herning-Zipperer 稀气项，
# 参数化 vcScale(逐组分)/xiScale/mu0Scale 全部声明式、零内置表；解析链式雅可比
# 对照 Python 解析(1e-8)与中心差分(1e-6)，后验 sigma 对照 inv(J^T J)(1e-5)；
# 合成真值恢复 ≤1e-6、单调迭代史、秩/条件数判定、FD 梯度孪生、箱约束饱和
# activeBound、剥块孪生逐字节、17 类响亮拒收。
add_test(
    NAME verify.pvtLbcFit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_lbc_fit.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtLbcFit/case.dict)

# 5.473 (Regress): PVTi 流体模型回归框架（参数化 + 目标函数 + LM/伴随梯度 + 收敛
# 报告）。参数 bic(kij)/shiftC(平移量)；观测 molarVolume/density 走隐函数伴随梯度
# （对照 Python 解析 1e-8 / 中心差分 1e-6），bubblePressure/vaporFraction 走有限差分
# （两趟合成生成）；合成真值恢复 ≤1e-6、FD 孪生、后验 sigma 对照 inv(J^T J)、
# 箱约束饱和 activeBound、剥块孪生逐字节、21 类响亮拒收。
add_test(
    NAME verify.pvtiRegress
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvti_regress.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtiRegress/case.dict)

# 5.260 (D7): Whitson C7+ gamma-distribution characterisation (src/pvt/src/whitsonC7plus.cpp)
# 正则化不完全 gamma(checker 独立级数+连分式重推)、等摩尔切割边界、伪组分
# 数均 MW=eta+beta N(P(a+1,x_i)-P(a+1,x_{i-1})) 逐格 1e-12;分布归一=1、
# 切割和=声明 C7+ 总量;剥掉 whitsonC7plus 块的 caseTwin 逐字节不变;
# alpha<=0、components=0、fraction>1 响亮拒收。
add_test(
    NAME verify.pvtWhitsonC7plus
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_whitson_c7plus.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtWhitsonC7plus/case.dict)

# 5.261 (D7): hydrate equilibrium quadratic line + inhibitor depression (src/pvt/src/hydrateEquilibrium.cpp)
# Palliser 型 log10 p=A+B/T+C/T^2 声明系数线穿过三个公开纯 CH4 平衡点
# (273.17 K/2.52 MPa、275.50 K/3.23 MPa、277.26 K/3.89 MPa,1e-9)、正逆往返
# 1e-12、dp/dT>0;Hammerschmidt dT=KH w/(M(100-w)) 甲醇/MEG 逐点重推 1e-12、
# 方向(正、增、凸)与幅值(甲醇更强);剥掉两块的 caseTwin 逐字节不变;
# w>=100、线最低点以下压力响亮拒收。
add_test(
    NAME verify.pvtHydrateEquilibriumQ
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_hydrate_eq_q.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtHydrateEquilibriumQ/case.dict)

# 5.262 (D7): brine properties (src/pvt/src/brine.cpp)
# McCain(1991) 密度/黏度 + Osif(1988) 压缩系数逐盐度重推(1e-12);S=0 行
# 精确退化为纯水孪生(62.368 lb/ft3、109.574 T^-1.12166 cp、1/(7.033p-537T+
# 403300) 1/psi);密度/黏度随盐度单调增;剥掉 brine 块的 caseTwin 逐字节
# 不变;S>20 wt%(Osif 域)、T<=0、负盐度响亮拒收。
add_test(
    NAME verify.pvtBrine
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_brine.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBrine/case.dict)
# 5.272 (F-class): hydrate KINETICS DEPOSITION - the subcooling-driven
# counterpart of the 5.227 fraction-driven blockage layer. The deposition arm
# re-derives the exact exponential saturating growth frame by frame from the
# reported subcooling column and ties the bore to dEff == D - 2*delta; the
# closed form deltaMax(1 - exp(-sum k dt/deltaMax)) is witnessed at 1e-12;
# the passive twin prints no dEff/hdep/kdtsub column and the inert
# declaration (growthRate 0) is byte-identical to it; loud refusals.
add_test(
    NAME verify.twoFluidHydrateDeposit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_hydrate_deposit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHydrateDeposit/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidHydrateDeposit_tmp)

# 5.273 (F-class): wax BULK-PRECIPITATION (BP) DEPOSITION PROFILE. The
# deposition arm re-derives the implicit-Euler relaxation frame by frame from
# the reported drive column and ties the bore to dEff == D - 2*delta; the
# profile is monotonic along the cooling line; the passive twin prints no
# dEff/wdep/wdrv/wT column and the no-wax-source arm (Tf below every section
# temperature, drive exactly 0) is byte-identical to it; loud refusals.
add_test(
    NAME verify.twoFluidWaxDeposit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_wax_deposit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaxDeposit/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidWaxDeposit_tmp)

# 5.274 (F-class): asphaltene AFT TITRATION DEPOSITION. The kernel integrates
# the declared titrant rate on its own clock and prices the deposited fraction
# on the declared two-knee curve; both knees are closed forms. The checker
# re-derives V by replicating the kernel's accumulation (same IEEE 754
# sequence, bit-exact) and ties w to the closed-form ramp at 1e-12; the knee
# positions are witnessed at the exact step indices; the passive twin prints
# no `titration` line and the inert declaration (rate 0) keeps V and w at
# zero; loud refusals.
add_test(
    NAME verify.twoFluidAsphalteneTitration
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_asphaltene_titration.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidAsphalteneTitration/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidAsphalteneTitration_tmp)

# 5.275 (F-class): scale DEPOSITION PROFILE - the spatial counterpart of the
# uniform 5.99 scale{} relaxation. The checker re-derives the implicit-Euler
# relaxation frame by frame from the reported ratio and section pressure
# columns, ties the bore to dEff == D - 2*delta, and witnesses the
# EQUILIBRIUM arm (IAP == Ksp with a flat coefficient, every Omega exactly 1,
# zero net deposition) as byte-identical to the passive twin; loud refusals.
add_test(
    NAME verify.twoFluidScaleDeposit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_scale_deposit.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidScaleDeposit/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidScaleDeposit_tmp)

# 5.276 (F-class): sand TRANSPORT CRITERION. The checker ties vcrit to the
# closed-form incipient-suspension velocity at 1e-12, the suspension decay to
# the closed form at 1e-12, and conservation S + B to machine precision; the
# TRANSPORTED arm (flow above the threshold, exchange silent) is byte-
# identical to the passive twin; loud refusals.
add_test(
    NAME verify.twoFluidSandCriterion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sand_criterion.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSandCriterion/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidSandCriterion_tmp)

# 5.277 (F-class): slug STATISTICS on a SYNTHETIC PERIODIC train. The checker
# replicates the kernel's detection on its own accumulated clock (same IEEE
# 754 sequence, bit-exact) and ties every reported statistic to its analytical
# value at 1e-12; the declared hydraulics are byte-identical to the passive
# twin once the `slugstat` line is stripped; loud refusals.
add_test(
    NAME verify.twoFluidSlugStats
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_slug_stats.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSlugStats/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidSlugStats_tmp)

# 5.278 (F-class): sand PRODUCTION RATE - the 1D productivity face. The
# checker re-derives the declared drawdown law frame by frame from the
# reported 17-digit section pressures (the rate sum, the argmax section,
# the explicit-Euler cumulative mass) at 1e-12, witnesses the undeclared
# twin byte-identical (pure readout), the coexistence with sand{}, and
# the loud refusals.
add_test(
    NAME verify.twoFluidSandProduction
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_sand_production.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSandProduction/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/twoFluidSandProduction_tmp)

# GUI 序列化器 × 内核的跨语言接缝：热学键（§5.144 / §5.188）。
# 前端 node --test 只能证明「我写的东西我自己读得回来」——两侧是同一个解析器，
# 它证明不了字典语法对。第一版把列表写成 `{ 0.03 0.02 }`，前端全绿而内核把
# `{}` 当空 block（列表是圆括号），这条测试就是为那次翻车写的。
# 判据：层叠绝缘的 U 与解析值一致且 rout = 内半径 + 层厚之和；地温 + 24 段
# 分段 U 接受且收敛；纯焦汤与定壁温单值 U 接受；四类注入被内核明确拒绝。
add_test(
    NAME verify.guiThermal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_gui_thermal_case.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_SOURCE_DIR}/gui)

# GUI 序列化器 × 内核的跨语言接缝：controller / leak / tracer（OLGA 增量 5/6/7）。
# 内核只认嵌套块 `controllers{}` / `leak{}` / `tracerInjection{}` + case 级
# `tracers{}`；平铺键会被解析但无人读取——前端测试全绿也发现不了。这条测试
# 用 node 真跑序列化器，把产物喂给稳态与瞬态内核，钉住：泄漏改稳态平衡、
# 稳态忽略控制器、ESD 瞬态关断、tracer 被接受、无直径 leak 被拒。
add_test(
    NAME verify.guiDevices
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_gui_devices.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_SOURCE_DIR}/gui
        ${CHFLOW_GUI_NODE})

# Coutinho activity-coefficient wax solubility (regular solution /
# Scatchard-Hildebrand) on the transient wax{} block: the checker re-derives
# x_sat = exp[-(dHf/R)(1/T - 1/Tf)] / gamma with ln gamma = vW (dw - do)^2 /
# (R T) from the reported T, witnesses gamma > 1 (x_sat below the ideal
# line), collapses the delta-equal twin bit-for-bit onto the old ideal path
# and proves the no-activity twin keeps the old report verbatim.
add_test(
    NAME verify.pvtCoutinhoWax
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_coutinho.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtCoutinhoWax/case.dict)

# Increment 5b: the remaining five controllers (cascade / selector / scaler /
# switch / algebraic). The steady march keeps ignoring the block (the five are
# bit-identical to the controller-free twin); the transient march runs the
# laws: the cascade setpoint terminal (one per PID, the OLGA anchor), the
# selector branch switching, the exact scaler linear map, the comparator and
# the algebraic operator list. The checker pins all five and the loader
# refusals.
add_test(
    NAME verify.kernelCtrl5
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_ctrl5.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c (G6e): the HEAT EXCHANGER, a passive point duty on the steady
# thermal march. A controlled card books capacity / (m c_p); a setpoint card
# drives toward the target (C -> K) capped by the signed capacity; the duty
# re-derives exactly on both the wall and the mid-pipe profile, and the march
# stays passive (only a T token is appended). The checker pins the arithmetic
# and the loader refusals (no c_p, zero-capacity controlled, setpoint with no
# temperature, a time series on a time-less march, an out-of-pipe position, the
# transient row).
add_test(
    NAME verify.kernelHx
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_hx.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c: PMCAS, the trailing moving average of the controller's primary
# variable (the OLGA PMCAS terminal). The cascade controller is the open-loop
# probe (it sends a setpoint, it does not actuate its own pipe, so on a
# fixed-pressure network its rate is controller-independent). Window 1 is the
# identity, window N reproduces the trailing mean of the identity signal, and a
# degenerate window is refused.
add_test(
    NAME verify.kernelPmcas
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_pmcas.py
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c: the last six controllers (override / asc / manual / table /
# std / linearcombination). The steady march keeps ignoring the block (the six
# are bit-identical to the controller-free twin); the transient march runs the
# laws: the pure extremum arbitration (no latched branch), the AMP1/AMP2
# dual-slope proportional, the RANGECHECK clamp exemption, the (x,y) table
# interpolation with end clamping, the standard-condition flow conversion
# (rho/rhoSurface x output unit) and the weighted sum. The checker pins all six
# and the loader refusals.
add_test(
    NAME verify.kernelCtrl6
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_ctrl6.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-2 (ctrlout): the controller output surface -- the OLGA
# Controller group's eleven readout variables (ACTIVATED / CONTR / ERRVAR /
# INTGVAR / MEASVAR / MODE / PMCAS / RATELIMITED / SATURATED / SETPOINT /
# SETPVAR). The march latches the eight new witnesses at step entry and
# commitStep advances them; the app prints one `ctrlOut <name> ...` line per
# modern controller per sample -- a distinct first word, so every pre-existing
# ctrl line and every existing parser stays byte-identical. The checker pins
# the PID error/integral/saturation/stroke identities, the ESD/PSV activation
# conditions, the cascade setpoint, the manual-mode silence, the PMCAS window
# average, the signal-family bits and the no-controller regression.
add_test(
    NAME verify.kernelCtrlOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_ctrlout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-3 (pigout): the OLGA Pig group's honest single-phase subset --
# ZPIG / ZZPIG / UPIG / UPIG_AVRG / REMDIST / REMTIME_AVRG / TSINCELAUNCH /
# PIGSTA / PIGM / DPPIG, derived at report time from the live pig state. The
# app prints one `pigOut <name> ...` line per declared pig per sample -- a
# distinct first word, so the pre-existing `pig` state line and the `pigEvent`
# journal stay byte-identical. The checker pins the launch frame, the
# zpig/zzpig/remdist/upigavrg/remtime identities, the status ladder 1->2->3,
# the monotone travel, the kinematic dp 0 dyn 0 boundary, the dynamic
# dp = pFrom - pTo witness and the no-pig / steady regression.
add_test(
    NAME verify.kernelPigOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_pigout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-4 (tracerout): the OLGA Tracer age group's honest single-phase
# subset -- AGETRACER / CONCTRACER / MTRACER / GTTRACER, read from the state
# the march already carries. The app prints one `tracerOut <pipe> <slot>
# <name> ...` line per species per sample -- a distinct first word, so the
# pre-existing `tracerAge` line stays byte-identical. The checker pins the
# launch frame, the age mirror, the mass/rate identities against the frame's
# own Q line, the passive range and the no-tracer / steady regression.
add_test(
    NAME verify.kernelTracerOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_tracerout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-5 (valveout): the OLGA Valve group's honest single-phase subset
# -- the effective K(t) the committed row used, GVALVE / VALVDP / UVALVE /
# PVALVE / ARCH, read from the state the march already carries (the implicit
# new time level is exactly the report time, so no new latch). The app prints
# one `valveOut <pipe> kv ... ...` line per valved pipe per sample -- a
# distinct first word, so every pre-existing line stays byte-identical. The
# checker pins the launch frame, the K(t) ramp schedule, the event-table step
# (after value at the instant), the gvalve/uvalve/valvdp/pvalve identities
# against the frame's own Q and node lines, the closed-window choke and the
# no-valve / steady regression.
add_test(
    NAME verify.kernelValveOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_valveout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-6 (leakout): the OLGA Leak group's honest single-phase subset
# -- LMLEAK / GTLEAK / QTLKEX / PTLEAK / WLLEAK, the increment-6 orifice law
# re-read on the committed state (no new latch). The app prints one
# `leakOut <pipe> lmlkg ... ...` line per leaking pipe per sample -- a
# distinct first word, so every pre-existing line stays byte-identical. The
# checker pins the orifice identities against the frame's own node line, the
# exact GTLEAK*dt accumulation on a fixed downstream, the monotone total on a
# floating node, the sub-atmospheric zero and the no-leak / steady regression.
add_test(
    NAME verify.kernelLeakOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_leakout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-7 (pumpout): the OLGA Pump group's honest single-phase subset
# -- PUMPSPEED / PUMPHEAD / PUMPDP / PUMPQT / PUMPGT / PUMPHP, read off the
# ESP state the march already latched (no new latch). The app prints one
# `pumpOut <pipe> pumpspeed ... pumphp` line per ESP pipe per sample -- a
# distinct first word, so every pre-existing line stays byte-identical. The
# checker pins the rho*g*H / rho*Q / DP*Q identities against the frame's own
# Q line, the affinity curve re-derived from the printed speed and rate, the
# closed-form first-order speed law under a lagged command, the zero-floor of
# the curve at a flooded rate and the no-esp / steady regression.
add_test(
    NAME verify.kernelPumpOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_pumpout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-8 (wellout): the OLGA Well group's honest single-phase subset
# -- PTRES / GTWELL / CGGWELL / GLWELL, the 5.185 one-sided PI law re-read on
# the committed node pressure (no new latch; the gas split is the declared
# sandface fraction). The app prints one `wellOut <res> node <n> ptres ...
# glwell` line per reservoir per sample -- a distinct first word, so every
# pre-existing line stays byte-identical. The checker pins the PI law against
# the frame's own node line, the identity against the same frame's reservoir
# q line, the declared-fraction split, the overbalanced zero and the
# no-reservoir / steady regression.
add_test(
    NAME verify.kernelWellOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_wellout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-9 (nodeout): the OLGA Node group's honest single-phase subset
# -- PTBOU / GTBOU / GGBOU / GLTHLBOU on the committed reservoir influx (the
# same numbers the `reservoir`/`wellOut` lines print) plus the PI law's own
# derivative family DGGDPB / DGLTHLDPB and their exact reciprocals DPBDGG /
# DPBDGLTHL (no new latch; the slope is closed-form from J and the declared
# gas fraction). The app prints one `nodeOut <res> node <n> ptbou ...
# dpbdglthl` line per reservoir per sample -- a distinct first word, so every
# pre-existing line stays byte-identical. The checker pins PTBOU against the
# frame's own node line, the flow quad against the law, the derivative
# products to 1, the overbalanced zero, the gasFraction-0 no-inverse case and
# the no-reservoir / steady regression.
add_test(
    NAME verify.kernelNodeOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_nodeout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-10 (branchout): the OLGA Branch group's honest single-phase
# subset -- DPBR / DPFBR / DPGBR / DPABR, the committed momentum row's own
# terms re-read at the report clock (wall law on the committed rate, static
# head, the pipe's valve + convective charges), plus MEANPTBRCT / TOTRHO /
# TOTMASS (no new latch). The app prints one `branchOut <pipe> dpbr ...
# totmass` line per pipe per sample -- a distinct first word, so every
# pre-existing line stays byte-identical. The checker pins each term against
# the frame's own node/pipe lines and an outside Churchill formula, closes
# the row identity per frame with the inertance re-derived from consecutive
# frames' rates, and checks the ramp schedule re-read and the near-shutoff
# anchor.
add_test(
    NAME verify.kernelBranchOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_branchout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-11 (volumeout): the OLGA Volume group's honest single-phase
# subset -- VOLUME / HOL / BEHYD / AL, the committed per-node inventory the
# march already books (no new latch). The app prints one `volumeOut <node>
# volume ... al ...` line per node per sample -- a distinct first word, so
# every pre-existing line stays byte-identical. The checker pins HOL against
# the frame's own node-line alpha, closes HOL+BEHYD+AL=1, re-derives the
# inventory change from the same frames' pipe Q / node alpha / reservoir q
# lines plus the declared source (the volume-conservation identity), and
# checks the isolated node's exact exp(-k t) kinetics decay.
add_test(
    NAME verify.kernelVolumeOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_volumeout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# Increment 5c-12 (sourceout): the OLGA Source group's honest single-phase
# subset -- the committed schedule re-read at the report clock (no new latch):
# q / GTSOUR / GLSOUR / CGGSOUR / PTSOUR. The app prints one `sourceOut <name>
# node <n> q ... ptsour ...` line per declared source per sample -- a distinct
# first word, and no line at all when the case declares no sources, so every
# pre-existing trace stays byte-identical. The checker closes the mass
# identity GTSOUR = GLSOUR + CGGSOUR, re-derives q(t) from external mirrors
# of both schedule kinds (ramp and event table, step included), pins PTSOUR
# against the frame's own node-line p, and closes the node inventory change
# against the printed glsour values plus the same frames' upwind pipe Q.
add_test(
    NAME verify.kernelSourceOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_sourceout.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# 5.302 (source-fraction): the liquid share of a node's sources is booked
# PER ENTRY (sum q_i * f_i), not the summed rate through one node-level
# fraction (the last declaration used to win). Pins per-entry GLSOUR, the
# inventory closure against external schedule mirrors, a positive control
# that the old formula no longer closes, and the equal-fraction identity
# (pair == merged source) that keeps every pre-existing case byte-identical.
add_test(
    NAME verify.transientSourceFraction
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_source_fraction.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>)

# batch-olga-driftflux (P3 port): the TUFFP-steady drift-flux family on the
# 5.143 correlation dispatch surface (correlation 21). The checker re-derives
# the whole discrete march in Python -- black-oil PVT, the Tait-Duckler
# classification loci, the Nicklin closure HL = 1 - lambda/(C0 + Vgj/vm)
# clamped to [1-lambda, 1] -- pins every anchor pipe and three band probes
# against it, proves the family-swap moves the physics while the Beggs-Brill
# map verdict survives, and refuses the out-of-scope declarations.
add_test(
    NAME verify.steadyTuffp
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_steady_tuffp.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/steadyTuffp/case.dict)

# batch-3dnumerics (5.401, N1/N2/N3): the 3D solver's missing numerical options
# -- a second-order time scheme, a translational periodic direction and a
# pressure outlet with a backflow condition. The checker counts the periodic
# mesh's faces and patches from the block definition, demands the two z-layers
# be bit-identical and the symmetry twin reproduce the field, runs a closed
# periodic ring against u = force * t (exact, continuity zero), refines dt on one
# mesh to grade BDF2 at order 2 and Euler at order 1 against their own refined
# solution and the analytic start-up series, holds a pressure outlet to its
# pressure while the channel decides its rate, makes the same outlet swallow an
# imposed plug when the flow reverses, and refuses eight declarations it cannot
# honour.
add_test(
    NAME verify.fvm3dNumerics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fvm3d_numerics.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPeriodicChannel/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPeriodicRing/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPressureOutlet/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPressureBackflow/case.dict)
set_tests_properties(verify.fvm3dNumerics PROPERTIES TIMEOUT 300)

# 5.402 (P2-OLGA): the free water phase of its own. Two runs grade the increment:
# a sealed dipping column that nobody pumps (so only internal redistribution is
# possible) segregates water to the toe against a drag-limited slip while the
# sealed inventory stays exact, and a horizontal flowing line holds water back -
# the delivered cut falls below the fed cut, which the passive-cut model cannot
# do at all. Both twins without the block, the equal-density twin (which must be
# inert token for token), a 50x coarser step (the drift flux is limited, so the
# Courant number cannot create or destroy water) and eight malformed declarations
# are graded from the published report.
add_test(
    NAME verify.waterPhase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_water_phase.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaterPhase/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaterPhaseLag/case.dict)
set_tests_properties(verify.waterPhase PROPERTIES TIMEOUT 240)

# 5.530 (THCONS): the opt-in oil/water/gas independent phase-volume conservation
# (`waterPhase{ threePhaseConservation true; }`). Two runs grade it: a
# horizontal flowing line whose drier initial column is flooded by a wetter
# phaseRates feed (water front, fixed-pressure outlet), and a sealed inclined
# wallis column (constant slip, stratified off) where the three inventories must
# stay invariant while gas/oil/water centroids segregate monotonically. Both
# runs publish 17-digit aO/aW/aG cell columns and Fo/Fw/Fg/vm face3 rows, so the
# checker replays every per-phase update, the boundary budget and the flux rule
# itself from the report alone; `false` must equal deleting the key byte for
# byte, the block-free twin prints none of the new tokens, and the new mode must
# differ from the default 5.402 split twin.
add_test(
    NAME verify.twoFluidThreePhase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_three_phase.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidThreePhase/caseLine.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidThreePhase/caseSealed.dict)
set_tests_properties(verify.twoFluidThreePhase PROPERTIES TIMEOUT 240)

# 5.531 (EMULRHEO): the opt-in emulsion constitutive closure
# (`emulsion{ rheology{ yieldStress/yieldThreshold/yieldExponent,
# elasticModulus/relaxationTime, solids{...} } }`). Two runs grade it:
# a pressure-driven horizontal line with the percolating yield stress and the
# Maxwell viscoelastic wall stress (momentum residual replayed on the frozen
# tau_e and old holdup), and a sealed cooling thermal line where the
# temperature-driven solid fraction joins the dispersed fraction in the
# Krieger-Dougherty viscosity and the yield law. The checker also replays the
# sub-model / parameter / inversion variants, the held-column latch, the
# `enable false` byte-identical twin and 23 loud refusals.
add_test(
    NAME verify.twoFluidEmulsionRheology
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_emulsion_rheology.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidEmulsionRheology/caseYield.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidEmulsionRheology/caseSolids.dict)
set_tests_properties(verify.twoFluidEmulsionRheology PROPERTIES TIMEOUT 240)

# 5.532 (WATMOMP): the opt-in independent water-phase momentum
# (`waterPhase{ waterMomentum true; muWater ...; }`). Two runs grade it:
# a pressure-driven horizontal line where the water's own velocity state and
# wall friction (Churchill on muWater) are replayed cell by cell from the
# 17-digit vwm/wdp/wfw/wvl columns and the waterMom frame line, and a sealed
# dipping column that conserves its water inventory while the centroid sinks
# down-dip. The checker also grades the muWater variant, the 2x coarser step,
# the threePhaseConservation combination, the byte-identical false/key-removed
# twin, the differing 5.402 reduced-slip twin and six loud refusals.
add_test(
    NAME verify.twoFluidWaterMomentum
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_water_momentum.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaterMomentum/caseFlow.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidWaterMomentum/caseDip.dict)
set_tests_properties(verify.twoFluidWaterMomentum PROPERTIES TIMEOUT 240)

# 5.533 (SLUGCAP): the read-only sub-cell slug capture layer
# (`slugCapture{ enable true; alphaThreshold ...; minLength ...; }`). A body
# is a maximal run of cells at or above the holdup threshold whose span
# reaches minLength; its faces sit on the linear threshold crossings between
# neighbouring cell centres (domain ends extrapolate/clip), the inventory is
# the field integral over the span, and a ledger of INIT/MERGE/OUT/DISSOLVE
# lives tracks emergent face speeds, the swept capture/shed budget and the
# outlet liquid discharge. The checker re-scans every reported holdup frame
# and replays the whole ledger from the field alone on three decks (one slug
# INIT -> OUT with the outlet pin, two bodies merging with the lowest id
# surviving, a marginal body dissolving), grades threshold/minLength/dt
# variants and a slug{} coexist run, proves the opt-in read-only twins are
# byte-identical and refuses six malformed or serial-row declarations.
add_test(
    NAME verify.twoFluidSlugCapture
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_slug_capture.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSlugCapture/caseFront.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSlugCapture/casePair.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSlugCapture/caseDecay.dict)
set_tests_properties(verify.twoFluidSlugCapture PROPERTIES TIMEOUT 240)

# 5.534 (THPHASE): opt-in phase thermal non-equilibrium + wall boiling /
# condensation inside thermal{ phaseThermal{ ... } }. Two phase temperatures
# with own capacities, upwind phase-flux enthalpy advection, holdup-weighted
# wall conductance shares and implicit interphase exchange
# K = interphaseHtc * 6 alpha(1-alpha)/d * A dx; wall boiling (Tw > Tsat) and
# condensation (Tw < Tsat) drive the declared heat-transfer coefficients into
# a mass flux gam = q/(L A), holdup update alpha -= gam dt/(rhoL dx) and
# signed latent wall heat q_pc = L gam A. Three decks grade an insulated
# non-equilibrium relaxation, boiling, and condensation with a checker that
# replays the whole update, both implicit rows, mixture identity and scheme
# energy from the 17-digit reported cells alone, adds closed-form geometric
# holdup laws, variants (wall split, doubled interphase Htc, default initial
# temperatures, half step, cap-limited condensation), byte-identical
# enable-false twins and thirteen refusals.
add_test(
    NAME verify.twoFluidPhaseThermal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_phase_thermal.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseThermal/caseNonEq.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseThermal/caseBoil.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseThermal/caseCond.dict)
set_tests_properties(verify.twoFluidPhaseThermal PROPERTIES TIMEOUT 240)

# 5.734 (PTCPL): the six-row fullyCoupled block's phaseThermal arm. The
# checker never trusts the kernel: it replays the capacity-weighted Tm
# identity (the block's own m-carrier gas density), qpc = L gam A, the
# frozen-linearisation gam (constant and curve-driven tsat priced at the
# step-start cell pressures), the exact one-step holdup/gas-mass source map
# on uniform lines, the FULL holdup-row LF drift-flux conservation, the
# per-step phase-energy residuals with the split wall conductances and the
# implicit interphase exchange, the wall-heat report, the formation ledger
# on BOTH paths, block-vs-split physics agreement, three-run byte
# determinism and five loud refusals.
add_test(
    NAME verify.twoFluidPhaseCoupled
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_phase_coupled.py
        $<TARGET_FILE:chflow-1d-twofluid>)
set_tests_properties(verify.twoFluidPhaseCoupled PROPERTIES TIMEOUT 240)

# 5.404 (P3-external): the first comparison against measurements nobody here
# took. The data are the WASP loop (Imperial College, 37 m x 0.07792 m,
# horizontal, 10 bar(g) air-water), five runs transcribed line by line from the
# thesis into tests/benchmarks/wasp10bar.tsv together with the paper's own
# fluid properties, so the checker never re-infers a density. The kernel is
# driven through boundaries inlet { phaseRates } with the two measured
# superficial velocities and the report's own pipe-integrated dp. Anchors:
# transcription self-checks (monotonicity, holdup above the no-slip fraction,
# the thesis's stated Re and velocity ranges, the density-ratio envelope),
# solver fidelity (vsl/vsg echoed bit for bit, alpha uniform along the line),
# initial-condition independence (three different initial alphas, one answer),
# then the ledger itself: the rough-interface end lands inside the band the
# published correlations achieve on the same data, the smooth-interface end and
# the whole holdup column are REGISTERED AS OUT OF BAND (gap G-5-1) together
# with the mechanism that causes it - the default closure gives strictly zero
# axial slip in a horizontal pipe, and dividing the interfacial drag by 100
# still cannot reach the measured holdup, so the gap is structural, not a
# tuning accident.
add_test(
    NAME verify.benchmarkWasp
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_benchmark_wasp.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/wasp10bar.tsv)
set_tests_properties(verify.benchmarkWasp PROPERTIES TIMEOUT 900)

# 5.405 (T5, §11): the named shut-in / start-up primitives on the transient
# engine (line valve and source) and on the two-phase imposed inlet. The
# primitive writes the same schedule fields the raw keys write, so four alias/twin
# pairs must report identical numbers with the alias run's `event` journal as the
# only difference; the journal's phase order, the choked/reopened line, the drained
# inventory, twelve malformed declarations and the silence of an untouched case are
# all graded.
add_test(
    NAME verify.shutInPrimitives
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_shutin_primitives.py
        $<TARGET_FILE:chflow-1d-transient>
        $<TARGET_FILE:chflow-1d-twofluid>)
set_tests_properties(verify.shutInPrimitives PROPERTIES TIMEOUT 300)

# 5.406 / 5.407 (T6 + T7, §11): body sets and the Darcy-Forchheimer law. The mesh
# can now name a body (a gmsh dim-3 physical group reaches every cell), a zone can
# be named by box / id list / region and must mean the same cells each time, and
# the sink is graded against the closed form nu*L*u/K and C*L*u^2 on the transient
# path -- plus the resolution trend, the u^2 law, and fourteen ways a zone cannot
# be declared. The steady path is pinned at its stall, not praised.
# 5.409 (T14, §11): cf_pvt on the 3D and the coupled main paths. The provenance
# anchor compares the digits the 3D app prints against chflow-pvt for the same TP
# state; the plumbing anchor requires a constant provider to be bit-identical to
# typing the same nu; the coupling anchor requires the 1D<->3D interface to move
# when its phases come from the flash instead of the case text. ~36 anchors over
# 30 short runs.
add_test(
    NAME verify.pvtProperties3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_properties.py
        $<TARGET_FILE:chflow-piso-foam>
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-pvt>
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPvtDuct/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPvtChannel/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPvtNu/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPvtPerCell/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledPvtPhases/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledMultiphase/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPorousDarcy/case.dict
        ${CMAKE_SOURCE_DIR})
set_tests_properties(verify.pvtProperties3d PROPERTIES TIMEOUT 420)

# 5.419 (T22): the coupled 3D block's OWN SIMPLE solve served by the unified PVT
# provider. One live block, its typed twin, a constant arm that must reproduce it
# bit for bit, an online re-ask, six refusals, and the pvt-free library check.
add_test(
    NAME verify.pvtBlockProperties
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_block_properties.py
        $<TARGET_FILE:chflow-coupled-1d3d-multi>
        $<TARGET_FILE:chflow-coupled-1d3d>
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledPvtBlock3d/case.dict
        ${CMAKE_SOURCE_DIR})
set_tests_properties(verify.pvtBlockProperties PROPERTIES TIMEOUT 420)

# 5.471 (PVT): Whitson n/C/S three-family splitting of the C7+ (opt-in
# `whitsonC7plusFamilies {}`). Honest subset: the three family fractions are
# DECLARED (sum = 1 enforced), each family is split on its own shifted gamma
# by the verified 5.260 equal-mole kernel (the kernel's number-average lost a
# missing alpha factor in this batch; the checker now pins the N=1 limit
# E[M]=eta+alpha*beta and an independent quadrature of every cut mean).
# Judgements: per-family cut table (boundaries/z/MW) independent re-derivation
# 1e-12; family Mn/Mw closed forms vs quadrature; each family alone through
# the 5.260 block is BITWISE the family in the split; Mw>Mn, cuts increasing;
# fractions not summing to 1 / non-positive fraction / unknown key / fewer
# than three families loudly refused; stripped case byte-identical.
add_test(
    NAME verify.pvtWhitsonNCS
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_whitson_ncs.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtWhitsonNCS/case.dict)

# 5.471 (PVT): temperature-dependent volume translation VSHIFT(T) on the PR
# state (opt-in `volumeShift { method linearT | tableT; }`). Linear arm
# c_i(T)=c0_i+c1_i(T-tRef) per Ungerer & Batut, RIFP 52(6):609 (1997) eqs.
# (6)-(7); table-driven piecewise-linear arm per the PSRK/VTPR c(T) data
# convention (DDBST Regression Pure section 10). Judgements: c_i(T)/cMix/
# vShifted/rhoShifted/lnPhi shift re-derived bitwise; declared c1 equals the
# published (0.023-0.00056 MW) slope transcription; c1=0 twin BITWISE the
# constant `c` arm; table node hit bitwise, midpoint blend 1e-12, out-of-range
# refused; VLE invariance lnPhiDiff==lnPhiDiffShifted 1e-12; positive slope
# raises cMix and rhoShifted; stripped case byte-identical; negative tRef,
# missing tRef, length mismatch, unknown method, ghost cTable name, unsorted
# temperatures loudly refused.
add_test(
    NAME verify.pvtVshiftT
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_vshift_t.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtVshiftT/case.dict)

# 5.471 (PVT): temperature-dependent binary interaction parameters (opt-in
# `binaryInteractionT {}`). Linear arm kij(T)=k0+kT(T-273.15) per Stryjek as
# listed in Privat & Jaubert, FPE 567 (2023) 113697 Eq. (33) (and the D*T arm
# of the DECHEMA/Knapp polynomial tabulated in EN ISO 18453:2005); constant
# arm derivable with `method chuehPrausnitz;` from the declared critical
# volumes per Chueh & Prausnitz, AIChE J. 13 (1967) 109 (Privat & Jaubert
# Eq. (28); arXiv:2408.05947v1 Eq. (11)-(15)). Judgements: per-pair echo
# k0/kT/kijT re-derived 1e-12 at three temperatures; independent PR phase
# check (density/Z/M/fugacity equality) at kij(T); identical Vc gives
# kij==0.0 bitwise; kT=0 twin BITWISE the historical constant
# `binaryInteraction {}` block; self-pair, unknown method/key, k0+method
# clash, ghost pair, chuehPrausnitz without criticalCompressibility, empty
# pair block loudly refused; stripped case observable.
add_test(
    NAME verify.pvtBicT
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_bic_t.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtBicT/case.dict)

add_test(
    NAME verify.porousCellZone
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_porous_cellzone.py
        $<TARGET_FILE:chflow-piso-foam>
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPisoPorous/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPorousForchheimer/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPorousCells/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPorousRegion/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fvm3dPorousDarcy/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/meshes/prismChannel_22.msh)
set_tests_properties(verify.porousCellZone PROPERTIES TIMEOUT 420)

# 5.411 (T4, §11): plug-level hydrate blockage mechanics - the four-stage
# sequence blockage / pressure build-up / shear failure / re-flow that the
# 5.227 binary latch cannot express. The plug is an area occlusion that narrows
# the bore (d_eff = D sqrt(1-phi)), borrows its volume from the slurry term in
# one subtraction (so plug + alpha*hydrate is invariant), feels a one-step-lagged
# throat shear, and fails with a depth band so it re-solidifies instead of
# parking at the marginal size. Graded on: zero intrusion when the block is
# absent or barely grows, bitwise budget invariance with sealed ends (no
# advection), the four stages plus >=3 cycles in one trace, maxFraction as both a
# geometric cap and a drag lever, releaseFraction as a quantitative switch, and
# ten malformed declarations.
add_test(
    NAME verify.hydratePlug
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_hydrate_plug.py
        $<TARGET_FILE:chflow-1d-twofluid>)
set_tests_properties(verify.hydratePlug PROPERTIES TIMEOUT 900)

# 5.412 (T12, §11): BDF2 on every equation the 3D kernel time-marches, plus the
# per-field fallback that lets one equation be held at first order inside a
# second-order run. Graded on a measured time-order ladder (energy 0.998 vs
# 2.003, interface centroid 0.999 vs 2.000, with both arms extrapolating to the
# same dt->0 value), on the honesty of the quadratic-step counts, on
# bit-identical zero intrusion when nothing is declared, and on four malformed
# declarations. The RSM stress ladder is registered as a boundary: its observed
# order is 0.85 in both arms even though 5.443 AB2-extrapolates the production
# on quadratic steps, because the eps equation and the stress relaxation are
# still split, so that case measures the splitting rather than ddt. 5.443 adds
# section H: the eulerEuler phase fraction rides the same ddtScheme gate, with
# the exception arm bit-identical to Euler (alphaG is the only scheme-driven
# field there) and a front-phase ladder of order 0.97 (Euler) vs 1.68
# (backward) at CFL 0.4, the gap to 2.0 being the first-order momentum.
add_test(
    NAME verify.bdf2Fields
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_bdf2_fields.py
        $<TARGET_FILE:chflow-piso-foam>
        $<TARGET_FILE:chflow-vof>
        $<TARGET_FILE:chflow-3d-rsm>
        $<TARGET_FILE:chflow-3d-cavitation>
        $<TARGET_FILE:chflow-3d-melting>
        $<TARGET_FILE:chflow-3d-les>
        $<TARGET_FILE:chflow-3d-euler-euler>)
set_tests_properties(verify.bdf2Fields PROPERTIES TIMEOUT 900)

# 5.413 (T9) - dual time: inner iteration convergence, dtau family, corrector
# invariance, agreement with the plain dt ladder, and the two refused regimes.
add_test(
    NAME verify.dualTime
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dual_time.py
        $<TARGET_FILE:chflow-piso-foam>)
set_tests_properties(verify.dualTime PROPERTIES TIMEOUT 900)

# 5.415 (T11) - axisymmetric wedge source: the unit test grades the case-block
# parsing, the prism wedge geometry through the gmsh reader, and the per-cell
# assembly against closed forms that are exact on solid-body rotation, a free
# vortex's radial balance, uniform swirl, and linear/quadratic scalars. The two
# verify cases grade the solvers: the thin-sector loop must reach the
# Hagen-Poiseuille pipe parabola (its source-off twin stays on the plane-channel
# profile, a factor 2 away) on a monotone refinement ladder, and the annular
# wedge must reach the cylindrical log-law of diffusion (its source-off twins
# stay on the linear ramp) — the ladder on orthogonal cells, the prism wedge
# cells graded on the on/off gap.
add_executable(wedge_source_tests unit/wedgeSourceTests.cpp)
target_link_libraries(wedge_source_tests PRIVATE cf3d)
target_compile_definitions(wedge_source_tests PRIVATE
    CF_MESH_DIR="${CMAKE_CURRENT_SOURCE_DIR}/meshes")
add_test(NAME wedgeSource.unit COMMAND wedge_source_tests)

add_test(
    NAME verify.wedgePoiseuille
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_wedge_poiseuille.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgePoiseuilleN8/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgePoiseuilleN16/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgePoiseuilleN32/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgePoiseuilleOffN16/case.dict)
set_tests_properties(verify.wedgePoiseuille PROPERTIES TIMEOUT 900)

add_test(
    NAME verify.wedgeDiffusion
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_wedge_diffusion.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgeBlockDiffusionN8/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgeBlockDiffusionN16/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgeBlockDiffusionN32/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgeBlockDiffusionOffN16/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgePrismDiffusionN16/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wedgePrismDiffusionOffN16/case.dict)
set_tests_properties(verify.wedgeDiffusion PROPERTIES TIMEOUT 300)

# 5.418 (W4, §11): the opt-in aggregation AMG on the pressure Poisson. The
# undeclared path is pinned to main by a stdout sha256; a declared `diagonal`
# is the native solve with reports on (byte-identical once the report lines
# are stripped); the AMG arm must reach the same solution with significantly
# fewer iterations on a 15360-cell channel (a single PISO projection to 1e-8,
# a steady SIMPLE run to the outer-tolerance floor), reuse one setup across
# the non-orthogonal passes, refuse unknown words at parse time, and report a
# capped fallback with both real iteration counts.
add_test(
    NAME verify.linearAmg
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_linear_amg.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleChannel/case.dict)
# the checker measured 670 s with every anchor passing (2026-12-11, the C/D
# 15360-cell arms dominate) -- the old 600 s cap lost even the serial rerun
set_tests_properties(verify.linearAmg PROPERTIES TIMEOUT 1800)

# 5.671 (P2-AMG): wall-clock speed-up ledger for the aggregation AMG. The
# ledger tests/data/amg_speedup_ledger.tsv comes from
# run_amg_speedup_ledger.py (same case, arms differ only in linearSolver
# amg|diagonal, one process at a time). The checker grades the ledger (iter
# ratio <= 0.25 per group, recorded wall speed-up >= 1.0, >= 1.1 on the 5-step
# 128000-cell group, honest setup counters) and re-runs the 15360-cell case
# live, asserting the iteration ratio and that both arms reach the same field.
add_test(
    NAME verify.amgSpeedup
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_amg_speedup.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/data/amg_speedup_ledger.tsv)

# 5.647 (P1-15): native CSR sparse-LU `linearSolver direct` on the field
# pressure equation (SIMPLE and PISO), one factor+solve per non-orth pass,
# matches the diagonal Krylov twin, and unknown words stay refused.
add_test(
    NAME verify.linearDirect
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_linear_direct.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleDirect/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/startedChannel/case.dict)

# 5.648 (P1-15): geometric multigrid V-cycle as an opt-in fvMatrix pressure
# preconditioner; diagonal default stays untouched.
add_test(
    NAME verify.linearGmg
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_linear_gmg.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleDirect/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/startedChannel/case.dict)
set_tests_properties(verify.linearGmg PROPERTIES TIMEOUT 120)

# 5.490 (NATGM): the native restarted GMRES(m) + ILU(0) stack behind
# `linearSolver gmres|gmresIlu`. The undeclared path stays pinned to main by a
# stdout sha256; a declared `diagonal` is byte-identical once the report lines
# are stripped; gmresIlu reaches the same fields as the diagonal arm on a
# 15360-cell PISO projection and on the steady channel with <= half the
# iterations, reports one ILU(0) factorisation per component per solve, covers
# the non-symmetric momentum equation, refuses unknown words, and reports a
# capped fallback with both real counts.
add_test(
    NAME verify.linearGmres
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_linear_gmres.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleChannel/case.dict)
# measured ~65 s serial with every anchor passing (2026-12-16; the two
# shipped-mesh SIMPLE arms dominate)
set_tests_properties(verify.linearGmres PROPERTIES TIMEOUT 600)

# 5.474 (F1): SLUGCALC statistics output surface on the slugTracking event
# ledger (GEN/MERGE/OUT -> per-frame slugStats line: Mean Slug Volume/
# Length/Frequency). Opt-in via slugTracking{ statsOut true; }; the keyless
# twin is byte-identical once the slugStats lines are stripped; independent
# replay from event lines; malformed declarations refused.
add_test(
    NAME verify.twoFluidSlugStatsOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_slug_stats_out.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidSlugStatsOut/case.dict)

# 5.474 (F2): NETCONTROL network-level control preset (measure a node
# pressure or pipe flow, drive one actuator pipe's valve opening through the
# existing PID law with conditional integration). Independent frame-by-frame
# PID replay from the printed measurement/opening, setpoint tracking, the
# pipeFlow arm, the undeclared twin (no netControl line), and every loud
# refusal.
add_test(
    NAME verify.transientNetControl
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_netcontrol.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientNetControl/case.dict)

# 5.474 (F3): generic freezeout / ice precipitation primitive (solubility ->
# supersaturation -> deposition, the wax 5.96-5.98 generalization with
# declared species constants; water-ice defaults). Independent per-frame
# implicit-Euler recursion from published T/frz, x_sat and S = z/x_sat, the
# two arms and the x_sat=z boundary T*, latent-heat twin, no-block twin
# (temperature bit-identical), feedback dEff = D sqrt(1-w), all refusals.
add_test(
    NAME verify.twoFluidFreezeout
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_freezeout.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFreezeout/case.dict)

# 5.475 (G1): OLGA "Jet pump" output group honest single-phase subset --
# GPOWER/GSUCTION/GDIFFUSER/PPOWERIN/PPOWEROUT/PDIFFUSEROUT/DPPOWER/DPMIXTUBE/
# UTHROAT/USUCTIONIN/flowRatio/headRatio/efficiency/ICPOWER/ICSUCTION on its
# own `jetPumpOut` line. The checker re-derives every reading from the
# existing `jet` / `jetPump` lines and the declared geometry, checks the no-jet
# twin prints none, and pins the loud refusal of a zero nozzle area.
add_test(
    NAME verify.kernelJetPumpOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_jet_pump_out.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelJetPumpOut/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelJetPumpOut/point.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelJetPumpOut/plain.dict)

# 5.475 (G2): OLGA Global group honest single-phase subset --
# RMLGT/RMTOT0/RMDEL/ABSMASSERR/RELMASSERR/NINTGR/VOLGBL/HT on one `globalOut`
# line per frame. The checker closes RMLGT against the frame's volumeOut
# lines, checks the mass ledger and step counters, and pins the blowdown decay.
add_test(
    NAME verify.kernelGlobalOut
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_global_out.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelGlobalOut/case.dict)

# 5.476 (OLGA-keys): SINGLEOPTIONS simulation-level pressure guard +
# OPTIONS steadyState / masseqScheme. The steady and transient guards refuse a
# crossed node pressure loudly and are byte-identical pure checks inside
# bounds; the steady kernel refuses options{}; steadyState ON initialises the
# transient at the steady hydraulic rate dp/R and holds it (OFF is a byte
# twin); masseqScheme accepts the implemented 1STORDER as a twin and refuses
# higher order; every malformed block or unsupported pre-processor declaration
# is refused.
add_test(
    NAME verify.kernelSingleOptions
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_single_options.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelSingleOptions/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelSingleOptions/plain.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelSingleOptions/transient.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelSingleOptions/transient_plain.dict)

# 5.476 (OLGA-keys): WALL group honest subset (THICKNESS/MATERIAL multi-layer
# stack from the case-level materials{} table, KAPPA/ELASTIC thin-wall
# flexibility driving A(p) in the steady hydraulics, POWER/POWERCONTROL
# distributed electric wall source). The checker re-derives U, kappa,
# areaScale, the elastic hydraulic closure and all 25 thermal profile points,
# shows the ELASTIC OFF twin equals the explicit wallHeatTransfer trace on
# pipe/thermal lines, and pins every refusal (unknown material, missing emod,
# non-circular wall, kappa without elastic, POWERCONTROL ON, power without
# heatCapacity, transient wall, ...).
add_test(
    NAME verify.kernelWall
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_wall.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelWall/case.dict)

# 5.477/5.478 (HX2P): the two-pass (tube/shell) heat exchanger across two
# streams through the effectiveness-NTU law. Steady: booked at the last march
# segment of each pvt thermal march under thermalCoupling (counterflow /
# parallel closed forms, equal and unequal capacity rates, ua->inf limits,
# declared effectiveness, zero ua identity, hydraulic passivity, conserved
# duty). Transient: implicit coupling of the two J4 outlet nodes on the
# upstream temperatures (frame-by-frame replay, conservation, ua->inf
# convergence to the mixed mean / opposite inlets, reversal, zero flow and
# zero ua byte-identical twins, grammar and subset refusals).
add_test(
    NAME verify.kernelHxTwoPass
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_kernel_hx_two_pass.py
        $<TARGET_FILE:chflow-1d-steady>
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/kernelHxTwoPass/case.dict)

# 5.491 (KEEPS): the k-epsilon variants -- realizable (Shih-Zhu-Lumley
# variable C_mu from strain/rotation invariants) and RNG (fixed C_mu 0.0845
# with the eta^3 production/destruction correction) -- on the force-driven
# turbulent channel column. Rewrites the model word and re-derives from the
# vtu: wall-cell log-layer pair, cell-wise nut closure (exact Cmu formula /
# CmuRNG k^2/eps), the discrete interior epsilon balance under each closure
# (and the large residual of the standard closure on the same fields),
# transient/steady couplings, and the turbulent-dissipation heat balance.
add_test(
    NAME verify.turbulenceVariants
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_turbulence_variants.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/turbulenceVariants/case.dict)

# 5.492 (EELIFT): the Euler-Euler non-drag interphase forces -- virtual mass
# folded into the closed-form drag pair (A_k = m_k + K dt + M, terminal slip
# unchanged, lambda_vm = (mu+M)/(mu+M+Kdt)) and shear lift (Saffman and
# Saffman-Mei in both Re branches). The checker derives every arm from the two
# declared cases: uniform pair replay per step, momentum invariant, terminal
# buoyancy slip, byte-identical default/absent block, linear-shear lift probe
# replay with p = 0 and conserved mixture momentum, combined lift+added-mass
# pair, uniform/zero-shear identities, and loud refusals.
add_test(
    NAME verify.eulerEulerForces
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_forces.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerForces/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerLift/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEulerForces_tmp)

# 5.493 (EEWALL): the Euler-Euler wall lubrication force (Antal et al. 1991):
# F_G = +C_WL(y_w) alpha_G rho_L |slip_parallel|^2 / d * n_inward,
# C_WL = max(0, Cw1 + Cw2 d / y_w), Cw1 = -0.01, Cw2 = 0.05 (zero at y_w = 5d),
# y_w the nearest declared wall-plane distance. Explicit equal-and-opposite
# source folded into the same two-phase momentum RHS as the lift. The checker
# derives every arm from the declared case: closed-form 2x2 replay of the
# probe cell at y_w = d, Cw1 = 0 scaling, clamp beyond 5d, single-cell plane
# distance, default constants byte-identical to explicit ones, absent/none
# block identical with no report suffix, and loud refusals.
add_test(
    NAME verify.eulerEulerWall
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_wall.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerWall/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEulerWall_tmp)

# 5.494 (EETHERM): the Euler-Euler interphase heat transfer (Ranz-Marshall
# Nu = 2 + 0.6 Re^(1/2) Pr^(1/3), spherical interface area 6 alphaG / d) and
# thermal phase change (two-resistance interface at Tsat with evaporation /
# condensation mass source, latent heat and phase-fraction + continuity
# volume sources). The checker derives every arm from the declared case:
# closed-form implicit sensible-pair replay over all frames, nonzero-slip
# Re arm, equal-density enthalpy-conserving evaporation/condensation and
# superheated-gas arms, realistic-density source replay, volume-source flow
# sign in a top-outlet box, byte-identical default/absent block, and loud
# refusals.
add_test(
    NAME verify.eulerEulerThermal
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_thermal.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerThermal/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEulerThermal_tmp)

# 5.558 (EESHARP + EGROUP): the Euler-Euler interface compression (Weller /
# Zalesak explicit sharpening flux cAlpha U_r n_f.S_f alpha_f(1-alpha_f) with
# the U_r <= max |U| cap and per-cell in/out limiters) and the two bubble-size
# groups (small/large number densities riding the gas flux, explicit volume-
# conserving breakup/coalescence with positivity limiters, per-group
# Schiller-Naumann drag). The checker derives every arm from the two declared
# cases: tanh band invariant and centroid translation, cAlpha 0 / absent
# identity, thickness evolution and cap, transfer ODE replay, limiters, drag
# replay and equal-diameter reduction, group transport invariant and loud
# refusals.
add_test(
    NAME verify.eulerEulerInterface
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_interface.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerSharp/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerGroups/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEulerInterface_tmp)

# 5.495: the QUICK / NVD / WENO high-order convection family on the implicit
# Gauss div, assembled as the same deferred correction as the limited family
# (implicit upwind matrix + explicit anti-diffusive face excess). Proves the
# PDE convergence/boundedness of QUICK/NVD/WENO and their upper-case aliases
# on the steady 1D advection-diffusion case, the deferred loop running, direct
# face-value exactness/step/refinement arms through the reconstruction app,
# and loud refusals of unknown div words.
add_test(
    NAME verify.highOrderSchemes
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_highOrderSchemes.py
        $<TARGET_FILE:chflow-scalar-transport>
        $<TARGET_FILE:chflow-reconstruction>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/advectionDiffusion/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/highOrderSchemes_tmp)
set_tests_properties(verify.highOrderSchemes PROPERTIES TIMEOUT 300)

# 5.496 (RSTCHK): the shared 3D/1D transient restart/checkpoint format. The
# checker proves round-trip-exact snapshots through the Euler-Euler app (Euler,
# backward-scheme history and thermal fields) and the 1D transient app (plain
# blowdown, node energy, tracers and CFL-adaptive stepping), byte-identical
# resumed frames and re-derived checkpoints, opt-in silence without a block,
# and loud refusals of malformed/mismatched files and unsupported extensions.
add_test(
    NAME verify.checkpoint
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_checkpoint.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEuler/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerThermal/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientBlowdown/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientEnergy/caseHeater.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientAdaptiveCfl/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/checkpoint_tmp)
set_tests_properties(verify.checkpoint PROPERTIES TIMEOUT 300)

# 5.497 (POSTFMT): CGNS (ADF binary, pure C++), EnSight Gold ASCII and Fluent
# legacy ASCII post-processing writers wired opt-in into the scalar-transport,
# piso-foam and Euler-Euler apps via output { cgns / ensight / fluent }. The
# checker parses every container independently (ADF node tree, EnSight Gold
# geometry/variable files, Fluent .cas/.dat sections), verifies coordinates,
# volumes, orientation, topology and field values against the same run's VTU,
# cross-checks EnSight vs Fluent polyhedra, proves the VTU is unchanged by the
# extra keys and checks loud failures on unwritable destinations.
add_test(
    NAME verify.postFormats
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_postFormats.py
        $<TARGET_FILE:chflow-scalar-transport>
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/advectionDiffusion/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEuler/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/postFormats_tmp)
set_tests_properties(verify.postFormats PROPERTIES TIMEOUT 300)

# 5.498 (TURBFAM): Spalart-Allmaras, Wilcox kOmega, Menter BSL kOmega,
# Langtry-Menter gamma-Re_theta and the SST-based DDES / IDDES hybrids. The
# checker re-derives each closure (nut relation, wall-cell equilibrium, discrete
# k / omega / ReThetat / gamma / nuTilda transport residuals, DDES/IDDES
# blending lengths and F_DES, gamma-Re_theta correlation and transition trends
# on a coarse flat plate) from the vtu fields, distinguishes the model closures
# by their bulk velocities, runs a short PISO transient of gammaReTheta and
# checks refusal of unknown models, bad gammaInlet and non-positive C_DES.
add_test(
    NAME verify.turbulenceFamily
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_turbulent_family.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/turbulentFamily
        ${CMAKE_CURRENT_BINARY_DIR}/turbulentFamily_tmp)
set_tests_properties(verify.turbulenceFamily PROPERTIES TIMEOUT 300)

# 5.508 (API EoS): API SRK -- API Technical Data Book Procedure 8D1.1
# (Graboski & Daubert 1978/1979) in src/pvt/src/apiSrk.cpp. The checker
# re-derives alpha (generalized S1(omega), declared s1/s2 overrides, hydrogen
# 1.202 exp(-0.30288 Tr)), a/b, d(a)/dT (analytic + central difference), the
# (1-kij) one-fluid mixing rule, cubic roots, Gibbs root selection and ln phi
# independently; pins methane alpha == 1 at Tr = 1 and the H2 special alpha at
# Tr = 1; low-T variant witnesses the dense-root Gibbs pick; stripping the
# apiSrk block leaves all other output byte-identical; seven loud refusals
# (negative temperature, zero pressure, s1/s2/hydrogen names outside the
# composition, hydrogen + s1 conflict, unknown block entry).
add_test(
    NAME verify.pvtApiSrk
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_api_srk.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtApiSrk/case.dict)
set_tests_properties(verify.pvtApiSrk PROPERTIES TIMEOUT 300)

# 5.509 (DCLARPS): Arps (1945) decline-curve production forecast --
# exponential / harmonic / hyperbolic rate and cumulative closed forms,
# nominal-effective decline conversion, modified-hyperbolic terminal decline
# switch, ultimate recovery (divergent for b >= 1 without terminal), and the
# economic-limit time/cumulative on both the Arps and terminal arms. The
# checker re-derives every printed value, re-integrates the cumulative by
# Simpson quadrature, checks -q'/q against the printed nominal decline,
# exponential log-linearity / harmonic 1/q linearity, switch continuity,
# the remaining-reserve identity, the gated twin and twenty loud refusals.
add_test(
    NAME verify.declineForecast
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_decline_forecast.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/declineForecast/case.dict)
set_tests_properties(verify.declineForecast PROPERTIES TIMEOUT 300)

# 5.529 (GPACK): gravel-pack completion hydraulics -- Ergun (1952) packed-bed
# pressure drop and Kozeny-Carman permeability over a linear packed section
# or a radial gravel-filled annulus. The checker re-derives every entry from
# the published relations, pins the bed identities and monotonicities, the
# block-absent twin byte-for-byte and the loud refusals.
add_test(
    NAME verify.gravelPack
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_gravel_pack.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/gravelPack/case.dict)
set_tests_properties(verify.gravelPack PROPERTIES TIMEOUT 300)

# 5.510 (DRPSET): droplet free-settling velocity and gravity separation --
# Schiller-Naumann / Newton drag pair solved by bracketed bisection, Stokes
# reference and ratio, horizontal gas-space separation (u_g, t_res, u_set,
# cut diameter, grade efficiency and weighted overall efficiency). The
# checker re-derives every printed value (independent Newton drag solve,
# log-bisection cut diameter, drag-balance residual), pins the Newton-branch
# closed form, monotonicity, the separation-off zeros, the gated twin and
# twenty loud refusals.
add_test(
    NAME verify.dropletSettling
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_droplet_settling.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dropletSettling/case.dict)
set_tests_properties(verify.dropletSettling PROPERTIES TIMEOUT 300)

# 5.512 (FIREDHEAT): fired-heater combustion and tube wall temperature --
# ultimate-analysis stoichiometry (O2 demand, air mass, wet/dry flue gas and
# dry mole fractions), NIST Shomate sensible enthalpy bookkeeping with the
# combustion-air credit, absorbed duty and efficiency, adiabatic flame
# temperature root (no dissociation), and tube-side Gnielinski / Colebrook
# inside film plus cylindrical wall drop to the inner and outer wall
# temperatures. The checker re-derives every printed value from embedded
# Shomate tables (pinned against NIST Cp and JANAF increments), solves T_ad
# independently by Newton on the analytic mixture Cp, verifies the Colebrook
# residual directly, pins the arm contrasts (air preheat, radiation, sulfur),
# the gated twin and twenty-nine loud refusals.
add_test(
    NAME verify.firedHeater
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fired_heater.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/firedHeater/case.dict)
set_tests_properties(verify.firedHeater PROPERTIES TIMEOUT 300)

# 5.513 (DEMISTER): wire-mesh demister pad internals -- gas-side pressure drop
# on the HG/T 21586 / handbook geometric form (f = 5.3 Re_w^-0.32 default,
# constant f = 1.5 for metal pads, sulfuric-plant fit f = 2.3 - 0.16 V_g) and
# per-droplet inertial capture (Landahl-Hermann target eta_I on the
# Kleinschmidt 1 - exp(-4 alpha H eta/(pi D(1-alpha))) penetration law) with
# fraction-weighted overall efficiency. The checker re-derives every printed
# value independently, pins the three friction laws, the rationalised and
# direct eta_I forms, monotonicity in droplet diameter, the arm contrasts,
# the gated twin and twenty-one loud refusals.
add_test(
    NAME verify.demister
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_demister.py
        $<TARGET_FILE:chflow-1d-point-elements>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/demister/case.dict)
set_tests_properties(verify.demister PROPERTIES TIMEOUT 300)

# 5.535 (STATIONVES): transient station vessels on the lumped transient
# network -- a separator (proportional level-controlled liquid outlet plus a
# back-pressure gas outlet) and a slug catcher (deadband drain, liquid
# capacity with carry-over, latched high-level trip sealing the gas outlet)
# attached to free nodes (the node shell is the vessel, its mobile liquid is
# the holdup). The checker replays the whole march from the printed 17-digit
# station rows and the node/pipe rows -- both outlet laws, the holdup
# transport (upwind fluxes + sources), the off-take cap, the capacity
# carry-over, every cumulative integrator, the trip latch, and the node
# pressure row's storage-vs-flux balance -- and exercises the trip arm, the
# deadband on/off arm, the cap arm, the absent-outlet arms, the undeclared
# twin and every loud refusal.
add_test(
    NAME verify.transientStations
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_stations.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientStation/case.dict)
set_tests_properties(verify.transientStations PROPERTIES TIMEOUT 300)

# 5.536 (WELLCOUP): reservoir-wellbore-surface coupling on the transient
# network -- opt-in dynamic material-balance depletion on a reservoir{}
# entry (`reservoirVolume` + `compressibility`: p_res -= dt*q/(V*ct), with a
# 17-digit reservoirDep line), exercised in one coupled chain: depleting
# reservoir -> bottomhole node -> ESP wellbore pipe -> wellhead station
# separator vessel (level dump + back-pressure gas outlet) -> outlet pipe ->
# fixed sales pressure. The checker replays the reservoir pressure ODE and
# produced volume, the ESP speed lag and affinity head, the pipe momentum
# rows from branchOut, both free-node pressure rows, and the separator
# holdup/off-take/vent/cumulative identities; arms: larger pore volume,
# instant ESP step, the no-depletion twin (constant pressure, no
# reservoirDep line), the no-station twin and the loud refusals.
add_test(
    NAME verify.transientWellCoupling
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_well_coupling.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientWellCoup/case.dict)
set_tests_properties(verify.transientWellCoupling PROPERTIES TIMEOUT 300)

# 5.537 (STMACH): transient station fluid machinery (pump / compressor) on
# the transient network -- opt-in `stationMach{}` elements on pipes (one
# wellbore element per pipe) charging a speed-lagged quadratic pump or
# compressor rise along the flow direction, running units from `running` or
# a runTime/runUnits table, compressor antisurge recycle latched at step
# entry, and a check-valve seal latch when the shutoff drive <= 0. The
# checker replays the whole march from the 17-digit stationMach rows and the
# 12-digit node/pipe/branchOut rows (speed, units, curve rise, recycle, surge
# and seal flags, pipe momentum rows with the machine rise charged, free-node
# pressure rows); arms: series pump, run table with a seal/reopen cycle,
# recycle clamp, surge-off, sealed pump, undeclared twin and every loud
# refusal.
add_test(
    NAME verify.transientStationMach
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_station_mach.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientStationMach/case.dict)
set_tests_properties(verify.transientStationMach PROPERTIES TIMEOUT 300)

# 5.538 (LOOPDYN): opt-in general-loop fully-distributed transient solver on
# the case's nodes/pipes graph -- every pipe split into `sections` control
# volumes (per-pipe `sections`/`bulkModulus` or the loopDyn defaults), N+1
# face momentum rows and N cell continuity rows plus free-node lumped storage,
# one fully implicit Euler Newton step over all face flows, cell pressures and
# free node pressures. The checker replays every discrete row and the declared
# initial state from the 17-digit loopNode / loopPipe rows; arms: the
# multibranch loop mesh (parallel B->C paths plus the reverse-flow C->A ring),
# sections=1, the loopDyn-default inheritance arm, a completely closed loop
# (no fixed-pressure node: global storage invariant), the undeclared twin on
# the old lumped march and every loud refusal.
add_test(
    NAME verify.transientLoopDyn
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_loop_dyn.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientLoopDyn/case.dict)
set_tests_properties(verify.transientLoopDyn PROPERTIES TIMEOUT 300)

# 5.737 (LOOP2P): the declarative two-phase mixture on the distributed loop
# (loopDyn { twoFluid { rhoL rhoG muL muG alpha0 } } with node alpha / pipe
# alpha0 overrides). The checker replays every printed frame from stdout
# alone: the closed laminar face-flow recursion (bulkModulus 1e14 pins the
# pipe's face flows together; Re < 660 keeps Churchill at 64/Re) and the
# implicit-upwind holdup shift, on a single pipe and on a fixed-pressure
# split series, plus determinism, the moving-front sanity checks and the
# loader refusals (whitelist, positive properties, holdup range, holdup keys
# outside loopDyn twoFluid).
add_test(
    NAME verify.transientLoopTwoPhase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_loop_two_phase.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientLoopTwoPhase)
set_tests_properties(verify.transientLoopTwoPhase PROPERTIES TIMEOUT 300)

# 5.539 (LOOPDRV): distributed-loop steady hydraulic pre-heat plus scheduled
# boundary pressure on fixed nodes and signed injection on free nodes.
# `loopDyn { steadyInit true; pressureSchedule {...} injectionSchedule {...} }`
# is opt-in: steadyInit solves the inertia/storage-free steady rows on the
# same grid (dense Newton; needs a fixed-pressure datum), pressure tables set
# fixed-node boundaries at the implicit new time and injection tables enter
# the free-node continuity balance (signed m3/s, duplicate times = a step).
# The checker replays every row with the event tables, checks boundaries and
# steady residuals from the printed rows, compares t=0 against an independent
# reduced steady solver, proves the explicit-off twin byte-identical and runs
# the arms: steady-only fixed point, plain 5.538 twin, pressure-only,
# injection-only, constant injection at t=0, duplicate-time step and refusals.
add_test(
    NAME verify.transientLoopDrive
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_transient_loop_drive.py
        $<TARGET_FILE:chflow-1d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientLoopDrive/case.dict)
set_tests_properties(verify.transientLoopDrive PROPERTIES TIMEOUT 300)

# 5.540 (BCFAM): opt-in 3D boundary families in the `patches{}` block --
# `UType slip` (inviscid slip wall: zero tangential shear, zero normal velocity
# carried on the boundary flux so the momentum diagonal stays isotropic),
# `UType movingWall; wallVelocity (vx vy vz)` (tangential wall Dirichlet,
# normal component refused) and `UType massFlowInlet; massFlow [kg/s]; [rho]`
# (uniform inward flux normal to each face, total rate = massFlow/rho).
# Checker: massFlowInlet (rho 850) reproduces the Poiseuille parabola/flux and
# its VTU is byte-identical to the fixedValue U=(0.1 0 0) twin; slip gives the
# exact shear-free plug against the parabolic base; movingWall gives the exact
# Couette line; pisoFoam carries massFlowInlet + slip through four transient
# steps to ~1e-17 continuity; 17 simple + 3 piso refusals.
add_test(
    NAME verify.simpleBoundaries
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_simple_boundaries.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/simpleBoundaries/case.dict)
set_tests_properties(verify.simpleBoundaries PROPERTIES TIMEOUT 300)

# 5.541 (PROFBC): general profile inlet in the `patches{}` block --
# `UType profile; profile { coord x|y|z; positions (...); u (...); [v]; [w]; }`
# writes a piecewise-linear velocity vector of the face-centre coordinate as
# the fixedValue boundary plus per-face values (adopted onto HbyA by the
# existing solver path). The checker holds the inlet to the analytic developed
# Poiseuille parabola from the first cell column (5.3x closer than a uniform
# inlet), verifies the constant-profile twin is byte-identical to the
# fixedValue VTU, checks piso on a seeded plug channel, and refuses 14 simple
# + 2 piso malformed declarations.
add_test(
    NAME verify.simpleProfile
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_simple_profile.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/simpleProfile/case.dict)
set_tests_properties(verify.simpleProfile PROPERTIES TIMEOUT 300)

# 5.542 (PVTWINV): Whitson three-family moment inverse in the Pipesim PVT
# driver. `whitsonC7plusFamilies {}` with the family shapes (alpha, beta, eta,
# components) and the overall C7+ moments Mn/Mw but WITHOUT per-family
# `fraction` entries recovers the three fractions from the 3x3 mixed-moment
# system  sum F = 1, sum F Mn_f = Mn, sum F Mn_f Mw_f = Mn Mw  (shifted-gamma
# closed moments Mn = eta + alpha*beta, E[M^2] = eta^2 + 2 eta alpha beta +
# alpha(alpha+1) beta^2, Mw = E[M^2]/Mn), then splits each family with the
# verified equal-mole kernel. Judgements: independent gamma P(a,x) and 3x3
# solve pin the fractions at 1e-12, momentFit Mn/Mw and residuals ~0
# (1e-10), every family's cut table (boundaries via independent quantiles,
# z = F*zC/N, MW from P(a+1,.)) at 1e-12, cut sums = F*zC and total = C7+
# fraction; a second moment target and the round trip back into declared-
# fraction mode (same cuts at 1e-12); refusals for only Mn / only Mw, both
# moments and a family fraction, missing fractions in declared mode, unknown
# top-level / family keys, Mw <= Mn, non-positive Mn/Mw, identical shapes
# (singular 3x3), moments with no positive split, two families, zero
# components, non-positive alpha; stripped block prints no family lines.
add_test(
    NAME verify.pvtWhitsonMoment
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pvt_whitson_moment.py
        $<TARGET_FILE:chflow-pvt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/pvtWhitsonMoment/case.dict)
set_tests_properties(verify.pvtWhitsonMoment PROPERTIES TIMEOUT 300)

# 5.555 (COMPMULTI): opt-in composition mixture (`mixture{}`: per-species
# idealGas / pengRobinson EOS as conserved mass fractions, optional one-step
# Arrhenius reaction fuel + s oxidiser -> (1+s) product with heat release q)
# and the circular/slab initial regions on top of the density-based
# compressible HLLC kernel. The checker (stdlib, independent arithmetic)
# solves the exact two-gas Riemann problem, re-derives the all-ideal and
# PR-HEM closures per cell (its own PR cubic root, departure energy, damped
# (v,e)->(T,p) Newton and central-difference sound speed), compares the
# mixture arm against the standing `eos{ pengRobinson }` twin, integrates
# the ignition ODE with its own RK4 (and checks the rk2 dt-halving order),
# solves the CJ detonation and measures the reaction-shock front speed,
# counts the circle/slab geometry for exact initial species masses, holds
# frame-by-frame mass/momentum-with-impulse/energy/E+q m_fuel/stoichiometric
# invariants, checks the legacy no-mixture Sod path stays extra-field free
# against the exact Sod solution, and exercises 41 loud refusals (cross-gates
# vs eos/fluid/viscous/heatFlux/transport/implicit/steady/muscl/
# characteristic; mixture/species/reaction keys and bounds; Y{} completeness
# and sum; region declarations and overlap).
add_test(
    NAME verify.compressibleMultiphase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_compressible_multiphase.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleMultiphase/case.dict)
set_tests_properties(verify.compressibleMultiphase PROPERTIES TIMEOUT 300)

# 5.717 (P1-5) checkpoint split-restart: the compressible march and the
# partitioned 1D<->3D transient interface. Three runs per app (whole / save /
# restart from the mid-march checkpoint) must land on bit-identical final
# fields, checkpointing must not perturb the trajectory, the checkpoint files
# must carry every piece of state the restart consumes (1D committed state,
# interface resistance, signs, thermal node, block warm-start fields), and the
# bad grammars (unknown keys, every without prefix, accelerate+checkpoint,
# missing restart file, the multi-network app's couple{ checkpoint }) refuse.
add_test(
    NAME verify.checkpointSplit
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_checkpoint_split.py
        $<TARGET_FILE:chflow-3d-compressible>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/compressibleMultiphase/caseLegacySod.dict
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupled1d3d/case.dict)
set_tests_properties(verify.checkpointSplit PROPERTIES TIMEOUT 900)

# 5.731 (MULTICKPT) coupled multi-physics checkpoint: turbulence (k/diss/nut
# plus the inlet values), steady energy (T), transported phases (alpha) and
# the stateless compressible duct are carried by the block checkpoint. Whole /
# save / restart runs must land on bit-identical fields; the stored field must
# equal the printed VTU (within print precision); poisoned k/alpha must move
# the restarted trajectory; truncated T and physics meta mismatches must
# refuse loudly, as must an auxiliary-field turbulence model (v2f).
add_test(
    NAME verify.coupledCheckpointPhysics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_coupled_checkpoint_physics.py
        $<TARGET_FILE:chflow-coupled-1d3d-transient>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupled1d3d/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledTurbulent/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupledThermal1d3d/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledPhaseTransport/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/transientCoupledCompressible/case.dict)
set_tests_properties(verify.coupledCheckpointPhysics PROPERTIES TIMEOUT 900)

# 5.559 (FWH): stationary-surface Ffowcs Williams-Hawkings acoustics
# (Farassat Formulation 1A, M = 0) in `chflow-3d-fwh`: a declared sphere
# carries normal-velocity (`radialVelocity`) and pressure (`pressure`) time
# tables shaped by angular mode 0 (uniform) / 1 (cos theta), retarded-time
# integration across sphere panels, 4th-order time derivative. The checker
# builds the exact exterior spherical-wave surface data (l=0 monopole
# A e^{ikr}/r, l=1 dipole A h_1^(1)(kr) cos theta), takes its own DFT at the
# drive frequency and compares with the closed-form field at R=2.5/5/20 (k a
# = 1), the 1/r law, the cos(theta) directivity and pi/2 null, panel
# refinement (12x24 -> 48x96), the compact monopole thickness law and compact
# Curle dipole loading law (k a = 0.02), two-arm superposition (1e-12), the
# registered zero smoke deck, and 19 loud refusals including a retarded time
# outside the surface table.
add_test(
    NAME verify.fwhAcoustics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fwh_acoustics.py
        $<TARGET_FILE:chflow-3d-fwh>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/fwhAcoustics/case.dict)
set_tests_properties(verify.fwhAcoustics PROPERTIES TIMEOUT 300)

# 5.560 (PROFTIME): time-modulated profile inlet (`UType profile` + `profile{
# time{ t (...); factor (...); } }`) in `chflow-piso-foam`: U_face(t) =
# spatial(coord) * factor(t), piecewise linear in t, constant past both ends,
# re-written on the patch faces at every new time level. The checker pins the
# logged factor and the closed patch flux against its own interpolation on the
# registered ramp deck and on an arbitrary non-uniform table under Euler and
# BDF2, gates the unit-factor and factor-2 runs bit for bit against the static
# profile / doubled-spatial decks, carries the Poiseuille parabola times the
# ramp, and 14 loud refusals (malformed time blocks, time{} on the steady
# SIMPLE solver, time{} hidden under a non-profile UType).
add_test(
    NAME verify.profileTime
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_profile_time.py
        $<TARGET_FILE:chflow-piso-foam>
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/timeProfile/case.dict)
set_tests_properties(verify.profileTime PROPERTIES TIMEOUT 300)

# 5.561 (SIMPLEOUT): steady pressure outlet in `chflow-simple-foam` -- the
# 5.401 (N3) transient `type pressureOutlet` wired into SIMPLE: p level held,
# velocity extrapolated, `backflow (vx vy vz)` fed back through the reversed
# faces at the predictor stage (OutletBackflow.h, shared with the piso
# correctors) so the pressure Poisson closes the field around it. The checker
# gates a forward duct bit for bit against the plain-outlet twin (iterations,
# done line, VTU), closes a reversing outlet divergence-free at 3e-9 with 8/8
# faces reversed and -0.003 m3/s ingested, shows the declared vector moving
# the outlet pressure level and column velocity monotonically (three arms),
# and 14 loud refusals plus piso parity for UType profile / zeroGradient.
add_test(
    NAME verify.simplePressureOutlet
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_simple_outlet.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/simplePressureOutlet/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/simplePressureBackflow/case.dict)
set_tests_properties(verify.simplePressureOutlet PROPERTIES TIMEOUT 300)

# 5.564 (ENTRAINWAVE): droplet entrainment law in `entrainment{}`: the
# Ishii-Mishima correlation E_eq = tanh(7.25e-7 We^1.25 Re_L^0.25) with the
# optional Kelvin-Helmholtz wave-inception gate (E_eq = 0 unless the phase
# relative speed exceeds U_KH = (4 g sigma (rhoL-rhoG)/rhoG^2)^(1/4)).
# `law linear` (default) keeps the pre-5.564 ramp byte for byte. The
# checker replays the Godunov film/droplet transport + relaxation cell by
# cell on the open-gate deck (E_eq = 0.42667), the shut-gate arm (slip 0.3
# < U_KH), the gate twin, the sigma scaling and the default-law twin, and
# 9 malformed declarations are refused.
add_test(
    NAME verify.twoFluidEntrainWave
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_entrain_wave.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidEntrainWave/case.dict)
set_tests_properties(verify.twoFluidEntrainWave PROPERTIES TIMEOUT 120)

# 5.565 (PHASEVOL): wall phase-change volume source in the linear acoustic
# pressure equation (`thermal phaseThermal{ volumeSource true; }` + linear
# `acoustics{}` with a declared soundSpeed; the EOS wave speed path needs
# fluid gasR that phaseThermal forbids). Boiling/condensation mass flux
# gam enters continuity as qV = gam/dx (1/rhoG - 1/rhoL) -> pressure source
# rho a^2 qV on the explicit leapfrog and implicit-midpoint arms alike.
# The checker replays gamma/alpha/qpc/pA frame by frame on the sealed
# boiling and condensing cavities, compares the two acoustic arms, the
# source-off twin and 7 loud refusals.
add_test(
    NAME verify.twoFluidPhaseVolume
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_phase_volume.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseVolume/case.dict)
set_tests_properties(verify.twoFluidPhaseVolume PROPERTIES TIMEOUT 120)

# 5.566 (TSATEOS): saturation temperature from the pure-component
# Peng-Robinson fugacity equality inside `thermal phaseThermal`:
#   saturationEos { criticalTemperature Tc; criticalPressure Pc;
#                   acentricFactor omega; }
# Tsat(p) inverts p_sat(T) = cell pressure of nodePressure() by bisection on
# the monotone PR p_sat(T) (cf::pvt::pureVaporPressure); a cell pressure
# >= Pc is refused loudly. The checker reimplements the PR cubic + ln phi +
# Wilson-start Newton in stdlib, pins it on water/CO2 PR anchors, replays
# gam/qpc/alpha cell by cell on the 5-section vertical column (cells 0,1
# condense / 2,3,4 boil at wall 474.1 K), flips all five to condensation
# under +0.3 MPa, checks the runtime Pc refusal and 10 parse/constructor
# refusals.
add_test(
    NAME verify.twoFluidTsatEos
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_tsat_eos.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidTsatEos/caseEos.dict)
set_tests_properties(verify.twoFluidTsatEos PROPERTIES TIMEOUT 180)

# 5.567 (HTCREG): `pattern map` in thermal htc{} -- per-cell Mukherjee &
# Brill (1983) flow-pattern map dispatching to the standing film laws
# (stratified -> stratified, annular -> annular, slug/bubble -> mixed) with
# the required surfaceTension. Four uniform-holdout arms (alpha 0.5,
# wallis slip 2 (vsg - vsl)) hit all four MB regimes; the checker re-derives
# the map from reported vsl/vsg, replays each selected film law from the
# reported state, matches fixed-pattern twins token for token, keeps
# `enabled no` inert and refuses 10 malformed declarations.
add_test(
    NAME verify.twoFluidHtcMap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_htc_map.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcMap/caseStrat.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcMap/caseSlug.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcMap/caseAnn.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidHtcMap/caseBubble.dict)
set_tests_properties(verify.twoFluidHtcMap PROPERTIES TIMEOUT 180)

# 5.568 (PHASEFLASH): multicomponent wall phase-change thresholds from the
# 5.517 PR flash route -- thermal phaseThermal{ saturationFlash true; }
# requires composition{ eos pengRobinson; } and a fixedPressure anchor; per
# cell/step the checker re-solves T_bubble/T_dew from cf::pvt::tpFlash and
# replays boiling/condensation gam/qpc/alpha to 1e-8; constant-Tsat twin
# differs, saturationFlash false inert, 8 malformed declarations refused.
add_test(
    NAME verify.twoFluidPhaseFlash
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_phase_flash.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseFlash/caseBoil.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidPhaseFlash/caseCond.dict)
set_tests_properties(verify.twoFluidPhaseFlash PROPERTIES TIMEOUT 180)

# 5.569 (CHTCONTACT): CHT solid-fluid interface thermal contact resistance
# `cht { contactResistance Rc; }` (m2 K/W, finite >= 0). Series resistance
# Ls/ks + Lf/kf + Rc with a temperature jump Ts - Tf = q Rc; checker rebuilds
# Ts/Tf/q and both linear profiles for Rc 0.25/0.5, checks flux continuity,
# keeps Rc 0/absent byte-identical to perfect contact, and refuses negative
# or non-finite Rc.
add_test(
    NAME verify.chtContact
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_cht_contact.py
        $<TARGET_FILE:chflow-3d-cht>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/chtContact/case.dict)
set_tests_properties(verify.chtContact PROPERTIES TIMEOUT 120)

# 5.586 (CHTSHELL): thin shell-conduction layers at the CHT interface.
# shellConduction{ layer0{ thickness; k; } ... } adds R_shell=sum t_i/k_i in
# series with solid/fluid/contact, reports layer-node temperatures, and keeps
# the no-shell path byte-identical to 5.569.
add_test(
    NAME verify.chtShell
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_cht_shell.py
        $<TARGET_FILE:chflow-3d-cht>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/chtShell/case.dict)
set_tests_properties(verify.chtShell PROPERTIES TIMEOUT 120)

# 5.571 (DPMRAD): optional DPM particle grey-body radiation
# `dpm { heatTransfer { radiation { emissivity eps; ambientT Ta; } } }`.
# Qrad = eps sigma A (Ta^4 - Tp^4), total Qdot = conv + Qrad, temperature
# update is the implicit-Euler root in T' (bisection), and evaporation at Tsat
# uses conv + radiable heat; radiation-free decks keep the 5.500 closed-form
# exponential path byte-identically. Checker replays Qrad/Qdot/T'/mDot/m'/d'
# and 10 malformed declarations.
add_test(
    NAME verify.dpmRadiation
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_radiation.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmRadiation/caseHeat.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmRadiation/caseEvap.dict)
set_tests_properties(verify.dpmRadiation PROPERTIES TIMEOUT 120)

# 5.572 (FILMEVAP): opt-in evaporation of the standalone wall film
# `film { evaporation { heatFlux q; latentHeat L; } }`.  Wall heat flux is
# spent on latent heat (m''=q/L), each wet face loses min(delta, dt q/(rho L))
# per step after advection, dry faces stop evaporating, and removed volume/mass
# are logged. Checker replays exact stationary dry-out, advected mass balance,
# evaporation-free twins and 10 malformed declarations.
add_test(
    NAME verify.vofFilmEvap
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_film_evap.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofFilmEvap/caseStill.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofFilmEvap/caseDrain.dict)
set_tests_properties(verify.vofFilmEvap PROPERTIES TIMEOUT 120)

# 5.573 (DPMWALL): opt-in DPM wall interaction
# `dpm { wallInteraction { restitution e; criticalVelocity vc;
#                          erosion { coefficient C; exponent n; } } }`.
# v_N = max(0,-u.n_in); below vc deposits; otherwise yield=C v_N^n erodes
# min(m,m*yield); e>0 rebounds, e==0 sticks; zero mass is status eroded.
# Checker replays rebound/erosion/deposition, mass chains, full-erode and
# zero-restitution twins, legacy wall path and 13 malformed declarations.
add_test(
    NAME verify.dpmWall
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_wall.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmWall/case.dict)
set_tests_properties(verify.dpmWall PROPERTIES TIMEOUT 120)

# 5.578 (DPMECRC): opt-in E/CRC impact-angle DPM wall erosion
# `wallInteraction { erosion { model eCrc; hardness BH; shapeFactor Fs;
#                             [coefficient C; exponent n;] } }`.
# theta=atan2(vN,sqrt(Vp^2-vN^2)), F(theta)=5.40t-10.11t^2+10.93t^3-
# 6.33t^4+1.42t^5, yield=C*BH^-0.59*Fs*Vp^n*F(theta); default normal model
# keeps C*vN^n and omits angle/speed from impact lines. Checker replays the
# yield from logged speed/angle, mass chains, hardness/shape/C/n twins,
# grazing/normal impacts, legacy normal twin and 11 malformed declarations.
add_test(
    NAME verify.dpmECrc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_ecrc.py
        $<TARGET_FILE:chflow-3d-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/dpmECrc/case.dict)
set_tests_properties(verify.dpmECrc PROPERTIES TIMEOUT 120)

# 5.574 (EETURB): opt-in Euler-Euler turbulent dispersion
# `turbulentDispersion { model diffusion; turbulentViscosity nu_t;
#                        schmidtNumber sigma_t; coefficient C_TD; }`.
# Gradient-diffusion force F_G = -C_TD rhoL (nu_t/sigma_t) grad(alphaG),
# equal-and-opposite on the liquid. Checker replays the analytic tanh alpha
# profile, central gradient and drag-pair response; checks dispersion
# smoothing, coefficient/nu/sigma linearity twins, reversed-gradient sign
# flip, zero/absent byte twins and 12 malformed declarations.
add_test(
    NAME verify.eulerEulerTurbDisp
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_turb.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerTurbDisp/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEulerTurbDisp_tmp)
set_tests_properties(verify.eulerEulerTurbDisp PROPERTIES TIMEOUT 120)

# 5.575 (PBMEE): online PBM closure nested in sizeGroups
# `sizeGroups { ... pbm { nucleationRate J; diffusivity D;
#    coalescenceKernel none|constant|turbulent; kernelCoefficient C;
#    dissipation eps; } }`. Nucleation adds small-group number, alphaG gas
# volume and liquid->gas mass with the continuity volume source; constant
# Kc=C and Kolmogorov Kc=C eps^(1/3) (dS+dL)^(7/3) coalescence reuse the
# volume-conserving pair transfer; group diffusion is conservative explicit
# Fick flux. Checker replays all three kernels, room/limiter twins, 2x D
# scaling, combined ordering, absent twin and 12 malformed declarations.
add_test(
    NAME verify.eulerEulerPbm
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_pbm.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerPbm/case.dict
        ${CMAKE_CURRENT_BINARY_DIR}/eulerEulerPbm_tmp)
set_tests_properties(verify.eulerEulerPbm PROPERTIES TIMEOUT 120)

# 5.577 (EEMTURB): local mixture k-epsilon source closure on Euler-Euler.
# The checker re-derives nu_t/P/Pb/k1/eps1/nut1 from the seeded linear shear in
# Python, verifies t=0/t=1 report frames, log line, VTK k/epsilon fields,
# doubled-shear / doubled-bubble / no-bubble / no-turbulence / checkpoint
# restart twins and the turbulentDispersion{ fromTurbulence true } arm against
# a constant-turbulentViscosity twin at two k0 values, plus loud refusals.
add_test(
    NAME verify.eulerEulerTurbulence
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_keps.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerTurb/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerTurbDisp/case.dict)
set_tests_properties(verify.eulerEulerTurbulence PROPERTIES TIMEOUT 120)

# 5.579 (EETRANS): opt-in k/epsilon advection + explicit diffusion transport
# `turbulence { transport true|false; [sigmaK; sigmaEps;] }` plus optional
# `fields { kProfile/epsProfile { plane{point;normal;} thickness; low; high; } }`.
# Advection uses the gas flux in the same implicit upwind M-matrix as alpha,
# then conservative explicit diffusion with 0.5(nu_t,o+nu_t,n)/sigma and
# nu_t=Cmu k^2/eps from the advected fields, then the local source step.
# Checker replays every cell on the 10-cell column and 2-step restart; twins
# cover zero velocity, sigmaK/sigmaEps, CFL=2, transport false/absent, uniform
# seeds; 16 malformed declarations refused.
add_test(
    NAME verify.eulerEulerTrans
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_trans.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerTrans/case.dict)
set_tests_properties(verify.eulerEulerTrans PROPERTIES TIMEOUT 120)

# 5.580 (EEWALLFUNC): algebraic equilibrium k-epsilon wall function
# `turbulence { wallFunction true|false; [kappa 0.41; E 9.0; yPlusLam 11.225;] }`
# on owner cells of boundary faces on declared bounds walls. Tangential mixture
# speed U_t sets u_tau through the linear sublayer law (U_t <= uLogMin) or the
# log law U_t=(u_tau/kappa)ln(E y u_tau/nu); wall cells receive
# k=u_tau^2/sqrt(Cmu), eps=u_tau^3/(kappa y), P=eps (zero U_t -> 1e-30 floors),
# overriding the local source; non-wall cells keep the normal source update.
# Checker replays report/VTK plus kappa/E/yPlusLam/velocity/branch twins,
# wallFunction false/absent equality, 1x2x1 non-wall cell, 2-step checkpoint
# restart and 7 malformed declarations.
add_test(
    NAME verify.eulerEulerWallFunction
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_wallfunc.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerWallFunc/case.dict)
set_tests_properties(verify.eulerEulerWallFunction PROPERTIES TIMEOUT 120)

# 5.581 (EEROUGH): sand-grain rough-wall k-epsilon wall function
# `turbulence { wallFunction true; [roughnessHeight ks; roughnessConstant Cs;] }`
# adds ln(1+Cs ks u_tau/nu) in the log-law denominator; ks=0 recovers 5.580.
# Checker replays rough log-law bisection and k/eps/P; twins cover ks=0
# explicit/absent equality, ks 0.1mm/1mm monotonicity, Cs 0.25, viscous
# low-speed branch, zero-speed floors, 2-step checkpoint restart and roughness
# metadata mismatch; 4 malformed declarations refused.
add_test(
    NAME verify.eulerEulerWallRoughness
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_rough.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerWallRough/case.dict)
set_tests_properties(verify.eulerEulerWallRoughness PROPERTIES TIMEOUT 120)

# 5.582 (EEWALLSHEAR): opt-in momentum wall shear on the same algebraic
# wall-function cells: `turbulence { wallFunction true; wallShear true; }`
# adds F_wall=-rho_m u_tau^2 (A_wall/V) t_hat to the phase momentum RHS,
# split by phase mass share so both phases shift by dt*F_wall/rho_m.
# Checker replays rough/smooth u_tau, the momentum shift and the coupled drag
# pair; twins cover wallShear false/absent equality, viscous/zero speed,
# alpha=0.8 equality, diagonal tangential direction, unequal velocities+drag,
# 2-step checkpoint restart and wallShear meta mismatch; 3 declarations refused.
add_test(
    NAME verify.eulerEulerWallShear
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_euler_euler_shear.py
        $<TARGET_FILE:chflow-3d-euler-euler>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEulerWallShear/case.dict)
set_tests_properties(verify.eulerEulerWallShear PROPERTIES TIMEOUT 120)
# 5.597 IGNITION: 0D homogeneous constant-volume single-step Arrhenius ignition.
# Independent checker integrates the same ODEs in Python at half dt, validates
# energy/stoichiometric invariants, dt convergence and T0/A/stoich responses,
# and covers 19 malformed declarations.
add_test(
    NAME verify.ignitionDelay
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_ignition_delay.py
        $<TARGET_FILE:chflow-3d-ignition>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/ignitionDelay/case.dict)
set_tests_properties(verify.ignitionDelay PROPERTIES TIMEOUT 120)
# 5.598 VOFDPM: 0D two-way momentum coupling between a VOF gas cell and one
# DPM droplet (Schiller-Naumann drag). Checker validates mass/area, momentum
# conservation, dt convergence, independent Python RK4, mirror/high-Re arms
# and 17 malformed declarations.
add_test(
    NAME verify.vofDpmCoupling
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_dpm_coupling.py
        $<TARGET_FILE:chflow-3d-vof-dpm>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofDpm/case.dict)
set_tests_properties(verify.vofDpmCoupling PROPERTIES TIMEOUT 180)
# 5.599 NOX: quasi-steady extended Zeldovich thermal-NO point kernel.
# Checker validates Arrhenius rates, steady-N algebra, closed-form transient,
# T/O/N2/NO0 responses, O2/OH branch split and 18 refused declarations.
add_test(
    NAME verify.nox
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nox.py
        $<TARGET_FILE:chflow-3d-nox>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/nox/case.dict)
set_tests_properties(verify.nox PROPERTIES TIMEOUT 60)

add_test(
    NAME verify.soot
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_soot.py
        $<TARGET_FILE:chflow-3d-soot>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/soot/case.dict)
set_tests_properties(verify.soot PROPERTIES TIMEOUT 60)

add_test(
    NAME verify.combustionSoot
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_combustion_soot.py
        $<TARGET_FILE:chflow-3d-combustion>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/combustionSoot/case.dict
        $<TARGET_FILE:chflow-3d-soot>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/combustionFixedOxidiser/case.dict)
set_tests_properties(verify.combustionSoot PROPERTIES TIMEOUT 60)

# 5.703 (P1): registered industrial-scale case - 1,000,000-cell duct, 1 PISO step.
add_test(
    NAME verify.industrialDuct
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_industrial_duct.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/industrialDuct/case.dict)
set_tests_properties(verify.industrialDuct PROPERTIES TIMEOUT 300)

# 5.750 (P1): registered industrial-scale multiphysics case - 1,000,000-cell
# heated duct, 2 PISO steps with k-epsilon RANS + buoyant thermal energy.
add_test(
    NAME verify.industrialMultiphysics
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_industrial_multiphysics.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/industrialMultiphysicsDuct/case.dict)
set_tests_properties(verify.industrialMultiphysics PROPERTIES TIMEOUT 600)

# 5.600 MESHDEFORM: structured 2D weighted-Jacobi Laplace mesh deformation with
# quad quality metrics. Checker compares independent Python Jacobi, analytic
# shear/translate fields, boundary area, negative/zero amplitude arms and 19
# malformed declarations.
add_test(
    NAME verify.meshDeform
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_mesh_deform.py
        $<TARGET_FILE:chflow-3d-mesh-deform>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/meshDeform/case.dict)
set_tests_properties(verify.meshDeform PROPERTIES TIMEOUT 120)
# 5.601 QUADRUPOLE: far-field compact Lighthill quadrupole point source.
# Checker validates retarded harmonic analytic solution, directivity/nodal
# planes, 1/r amplitude, qyy/qxy components, linear superposition, and 23
# refused declarations.
add_test(
    NAME verify.quadrupole
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_quadrupole.py
        $<TARGET_FILE:chflow-3d-quadrupole>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/quadrupole/case.dict)
set_tests_properties(verify.quadrupole PROPERTIES TIMEOUT 120)
# 5.602 BROADBAND: radix-2 FFT one-sided acoustic PSD, OASPL and centroid.
# Checker validates analytic two-tone spectrum, DC removal, reference scaling,
# Nyquist convention, fs scaling, naive-DFT cross-check and 11 refusals.
add_test(
    NAME verify.broadband
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_broadband.py
        $<TARGET_FILE:chflow-3d-broadband>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/broadband/case.dict)
set_tests_properties(verify.broadband PROPERTIES TIMEOUT 60)
# 5.603 PREOS: Peng-Robinson EOS Z/Hres/Sres/lnPhi point kernel.
# Checker validates independent scan-bisection roots, critical/low-p/3-root
# branches, temperature sweep, scaling and 18 refused declarations.
add_test(
    NAME verify.prEos
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pr_eos.py
        $<TARGET_FILE:chflow-3d-pr-eos>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/prEos/case.dict)
set_tests_properties(verify.prEos PROPERTIES TIMEOUT 60)
# 5.604 MOVINGMONO: moving compact monopole retarded-time/Doppler kernel.
# Checker validates static/linear analytic solutions, circular acceleration
# term, symmetry/linearity and 23 refused declarations.
add_test(
    NAME verify.movingSource
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_moving_source.py
        $<TARGET_FILE:chflow-3d-moving-source>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/movingSource/case.dict)
set_tests_properties(verify.movingSource PROPERTIES TIMEOUT 60)
# 5.605 MASS6: full 6x6 ellipsoid added-mass matrix with offset coupling.
# Checker validates Lamb integrals, sphere/spheroid analytic limits, rotation
# and offset blocks, frame equivariance, scaling and 18 refusals.
add_test(
    NAME verify.addedMass6
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_added_mass6.py
        $<TARGET_FILE:chflow-3d-added-mass6>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/addedMass6/case.dict)
set_tests_properties(verify.addedMass6 PROPERTIES TIMEOUT 120)
# 5.606 EDC: Magnussen fine-structure scales + 0D partially stirred reactor.
# Checker validates closed-form scales, scaling laws, mixing-only analytic
# relaxation, stoichiometric invariant, dt convergence and 30 refusals.
add_test(
    NAME verify.edc
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_edc.py
        $<TARGET_FILE:chflow-3d-edc>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/edc/case.dict)
set_tests_properties(verify.edc PROPERTIES TIMEOUT 90)
# 5.607 BOILING: Rohsenow/Zuber/Bromley/Nusselt boiling-condensation kernel.
# Checker validates independent formulas, default twin, deltaT/Csf/Pr/L
# scaling laws, state recompute and 31 refusals.
add_test(
    NAME verify.boiling
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_boiling.py
        $<TARGET_FILE:chflow-3d-boiling>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/boiling/case.dict)
set_tests_properties(verify.boiling PROPERTIES TIMEOUT 60)
# 5.608 PRMIX: Peng-Robinson mixture EOS with kij and fugacity coefficients.
add_test(
    NAME verify.prMix
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_pr_mix.py
        $<TARGET_FILE:chflow-3d-pr-mix>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/prMix/case.dict)
set_tests_properties(verify.prMix PROPERTIES TIMEOUT 60)
# 5.609 WELLINDEX: Peaceman anisotropic well-index kernel.
add_test(
    NAME verify.wellIndex
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_well_index.py
        $<TARGET_FILE:chflow-3d-well-index>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/wellIndex/case.dict)
set_tests_properties(verify.wellIndex PROPERTIES TIMEOUT 60)
# 5.610 ADAPDT: embedded Euler/Heun adaptive time-step kernel.
add_test(
    NAME verify.adaptDt
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_adapt_dt.py
        $<TARGET_FILE:chflow-3d-adapt-dt>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/adaptDt/case.dict)
set_tests_properties(verify.adaptDt PROPERTIES TIMEOUT 60)
# 5.611 DEMISTER: inertial demister grade efficiency.
add_test(NAME verify.demisterGrade COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_demister_grade.py $<TARGET_FILE:chflow-3d-demister> ${CMAKE_CURRENT_SOURCE_DIR}/cases/demisterGrade/case.dict)
set_tests_properties(verify.demisterGrade PROPERTIES TIMEOUT 60)
# 5.612 THREEPHASE: water-cut oil-water-gas closure.
add_test(NAME verify.threePhaseClosure COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_three_phase_closure.py $<TARGET_FILE:chflow-3d-three-phase> ${CMAKE_CURRENT_SOURCE_DIR}/cases/threePhaseClosure/case.dict)
set_tests_properties(verify.threePhaseClosure PROPERTIES TIMEOUT 60)
# 5.613 SLUGCATCH: transient slug catcher level/trip kernel.
add_test(NAME verify.slugCatcherTank COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_slug_catcher_tank.py $<TARGET_FILE:chflow-3d-slug-catcher> ${CMAKE_CURRENT_SOURCE_DIR}/cases/slugCatcherTank/case.dict)
set_tests_properties(verify.slugCatcherTank PROPERTIES TIMEOUT 60)
# 5.614 COUPLING: Aitken-accelerated bidirectional heat coupling.
add_test(NAME verify.couplingAitken COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_coupling_aitken.py $<TARGET_FILE:chflow-3d-coupling> ${CMAKE_CURRENT_SOURCE_DIR}/cases/coupling/case.dict)
set_tests_properties(verify.couplingAitken PROPERTIES TIMEOUT 60)
# 5.615 WALLFN: Spalding wall-law inversion.
add_test(NAME verify.wallFunctionSpalding COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_wall_function_spalding.py $<TARGET_FILE:chflow-3d-wall-function> ${CMAKE_CURRENT_SOURCE_DIR}/cases/wallFunction/case.dict)
set_tests_properties(verify.wallFunctionSpalding PROPERTIES TIMEOUT 60)
# 5.616 WETGAS: wet-gas compressor power closure.
add_test(NAME verify.wetGasCompression COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_wet_gas_compression.py $<TARGET_FILE:chflow-3d-wet-gas-compression> ${CMAKE_CURRENT_SOURCE_DIR}/cases/wetGasCompression/case.dict)
set_tests_properties(verify.wetGasCompression PROPERTIES TIMEOUT 60)
# 5.617 SULFATE: sulfate scale Ksp + kinetics.
add_test(NAME verify.sulfateScale COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_sulfate_scale.py $<TARGET_FILE:chflow-3d-sulfate-scale> ${CMAKE_CURRENT_SOURCE_DIR}/cases/sulfateScale/case.dict)
set_tests_properties(verify.sulfateScale PROPERTIES TIMEOUT 60)
# 5.618 RELPERM: Brooks-Corey relative permeability.
add_test(NAME verify.brooksCorey COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_brooks_corey.py $<TARGET_FILE:chflow-3d-rel-perm> ${CMAKE_CURRENT_SOURCE_DIR}/cases/relPerm/case.dict)
set_tests_properties(verify.brooksCorey PROPERTIES TIMEOUT 60)
# 5.619 VOFCOMP: compressible VOF Wood sound speed.
add_test(NAME verify.vofCompressible COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_compressible.py $<TARGET_FILE:chflow-3d-vof-comp> ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofComp/case.dict)
set_tests_properties(verify.vofCompressible PROPERTIES TIMEOUT 60)
# 5.620 FLASH: Rachford-Rice isothermal flash.
add_test(NAME verify.flashRR COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_flash_rr.py $<TARGET_FILE:chflow-3d-flash-rr> ${CMAKE_CURRENT_SOURCE_DIR}/cases/flashRR/case.dict)
set_tests_properties(verify.flashRR PROPERTIES TIMEOUT 60)
# 5.621 PRISM: boundary-layer prism stack.
add_test(NAME verify.prismLayer COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_prism_layer.py $<TARGET_FILE:chflow-3d-prism-layer> ${CMAKE_CURRENT_SOURCE_DIR}/cases/prismLayer/case.dict)
set_tests_properties(verify.prismLayer PROPERTIES TIMEOUT 60)
# 5.622 FLAMESPD: Metghalchi-Keck laminar flame speed.
add_test(NAME verify.flameSpeed COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_flame_speed.py $<TARGET_FILE:chflow-3d-flame-speed> ${CMAKE_CURRENT_SOURCE_DIR}/cases/flameSpeed/case.dict)
set_tests_properties(verify.flameSpeed PROPERTIES TIMEOUT 60)
# 5.623 AMRBALANCE: dyadic AMR 2:1 balance.
add_test(NAME verify.amrBalance COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_amr_balance.py $<TARGET_FILE:chflow-3d-amr-balance> ${CMAKE_CURRENT_SOURCE_DIR}/cases/amrBalance/case.dict)
set_tests_properties(verify.amrBalance PROPERTIES TIMEOUT 60)
# 5.624 MESHQUAL: triangle quality and edge-flip repair.
add_test(NAME verify.meshQuality COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mesh_quality.py $<TARGET_FILE:chflow-3d-mesh-quality> ${CMAKE_CURRENT_SOURCE_DIR}/cases/meshQuality/case.dict)
set_tests_properties(verify.meshQuality PROPERTIES TIMEOUT 60)
# 5.625 FRACCOND: hydraulic fracture conductivity and Prats radius.
add_test(NAME verify.fracCond COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_frac_cond.py $<TARGET_FILE:chflow-3d-frac-cond> ${CMAKE_CURRENT_SOURCE_DIR}/cases/fracCond/case.dict)
set_tests_properties(verify.fracCond PROPERTIES TIMEOUT 60)
# 5.626 LOADBAL: recursive coordinate bisection load partition.
add_test(NAME verify.loadBalance COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_load_balance.py $<TARGET_FILE:chflow-3d-load-balance> ${CMAKE_CURRENT_SOURCE_DIR}/cases/loadBalance/case.dict)
set_tests_properties(verify.loadBalance PROPERTIES TIMEOUT 60)
# 5.627 ALPHA: Mathias-Copeman / Twu alpha functions.
add_test(NAME verify.alphaFn COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_alpha_fn.py $<TARGET_FILE:chflow-3d-alpha-fn> ${CMAKE_CURRENT_SOURCE_DIR}/cases/alphaFnMC/case.dict ${CMAKE_CURRENT_SOURCE_DIR}/cases/alphaFnTwu/case.dict)
set_tests_properties(verify.alphaFn PROPERTIES TIMEOUT 60)
# 5.628 BETAPDF: presumed beta PDF moments.
add_test(NAME verify.betaPdf COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_beta_pdf.py $<TARGET_FILE:chflow-3d-beta-pdf> ${CMAKE_CURRENT_SOURCE_DIR}/cases/betaPdf/case.dict)
set_tests_properties(verify.betaPdf PROPERTIES TIMEOUT 60)
# 5.629 DYNSMAG: dynamic Smagorinsky coefficient.
add_test(NAME verify.dynamicSmag COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_dynamic_smag.py $<TARGET_FILE:chflow-3d-dynamic-smag> ${CMAKE_CURRENT_SOURCE_DIR}/cases/dynamicSmag/case.dict)
set_tests_properties(verify.dynamicSmag PROPERTIES TIMEOUT 60)
# 5.630 SLUGROUTE: branch junction holdup/slug-rate conservation.
add_test(NAME verify.slugRoute COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_slug_route.py $<TARGET_FILE:chflow-3d-slug-route> ${CMAKE_CURRENT_SOURCE_DIR}/cases/slugRoute/case.dict)
set_tests_properties(verify.slugRoute PROPERTIES TIMEOUT 60)
# 5.631 NONCONF: 2:1 coarse/fine interface conservative transfer.
add_test(NAME verify.nonConforming COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_nonconforming.py $<TARGET_FILE:chflow-3d-nonconforming> ${CMAKE_CURRENT_SOURCE_DIR}/cases/nonConforming/case.dict)
set_tests_properties(verify.nonConforming PROPERTIES TIMEOUT 60)
# 5.632 FLAMELETCHI: tanh mixing layer scalar dissipation and beta-PDF weight.
add_test(NAME verify.flameletChi COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_flamelet_chi.py $<TARGET_FILE:chflow-3d-flamelet-chi> ${CMAKE_CURRENT_SOURCE_DIR}/cases/flameletChi/case.dict)
set_tests_properties(verify.flameletChi PROPERTIES TIMEOUT 60)
# 5.633 WMLES: hybrid RANS-LES wall-model length scale with van Driest damping.
add_test(NAME verify.wmles COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_wmles.py $<TARGET_FILE:chflow-3d-wmles> ${CMAKE_CURRENT_SOURCE_DIR}/cases/wmles/case.dict)
set_tests_properties(verify.wmles PROPERTIES TIMEOUT 60)
# 5.664 (P1): LES synthetic-eddy turbulent inlet. Opt-in `inflowTurbulence{
# model syntheticEddy; referenceVelocity; intensity; lengthScale; seed; eddyCount; }`
# superposes Gaussian eddies convected past the inlet at the reference velocity
# (Taylor hypothesis), rescaled every step to mean(|u'|^2)=3(I Uref)^2 and zero
# mean. The checker rebuilds the inlet RMS/mean from the printed face values,
# witnesses a turbulent non-plug inlet, proves the no-inflow twin is untouched,
# and probes seven loud refusals.
add_test(
    NAME verify.lesInflow
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_les_inflow.py
        $<TARGET_FILE:chflow-3d-les>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/lesInflow/case.dict)
# 5.634 BATTTHERM: lumped Bernardi battery heat and closed-form temperature.
add_test(NAME verify.batteryThermal COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_battery_thermal.py $<TARGET_FILE:chflow-3d-battery-thermal> ${CMAKE_CURRENT_SOURCE_DIR}/cases/batteryThermal/case.dict)
set_tests_properties(verify.batteryThermal PROPERTIES TIMEOUT 60)
# 5.635 ERGUNBED: Ergun packed-bed / coalescer pressure drop.
add_test(NAME verify.ergunBed COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_ergun_bed.py $<TARGET_FILE:chflow-3d-ergun-bed> ${CMAKE_CURRENT_SOURCE_DIR}/cases/ergunBed/case.dict)
set_tests_properties(verify.ergunBed PROPERTIES TIMEOUT 60)
# 5.636 SSG: Speziale-Sarkar-Gatski pressure-strain tensor.
add_test(NAME verify.ssgRsm COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_ssg_rsm.py $<TARGET_FILE:chflow-3d-ssg-rsm> ${CMAKE_CURRENT_SOURCE_DIR}/cases/ssg/case.dict)
set_tests_properties(verify.ssgRsm PROPERTIES TIMEOUT 60)
# 5.637 RADSURF: gray diffuse surface radiation network.
add_test(NAME verify.radSurface COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_rad_surface.py $<TARGET_FILE:chflow-3d-rad-surface> ${CMAKE_CURRENT_SOURCE_DIR}/cases/radSurface/case.dict)
set_tests_properties(verify.radSurface PROPERTIES TIMEOUT 60)
# 5.638 PLASMAION: quasineutral plasma Debye/frequency/Bohm point kernel.
add_test(NAME verify.plasmaIon COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_plasma_ion.py $<TARGET_FILE:chflow-3d-plasma-ion> ${CMAKE_CURRENT_SOURCE_DIR}/cases/plasmaIon/case.dict)
set_tests_properties(verify.plasmaIon PROPERTIES TIMEOUT 60)
# 5.639 POLYVOL: closed triangulated polyhedron volume/centroid/area.
add_test(NAME verify.polyMesh COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_poly_mesh.py $<TARGET_FILE:chflow-3d-poly-mesh> ${CMAKE_CURRENT_SOURCE_DIR}/cases/polyMesh/case.dict)
set_tests_properties(verify.polyMesh PROPERTIES TIMEOUT 60)
# 5.640 PRMIXALPHA: PR mixture with classic/Mathias-Copeman/Twu alpha.
add_test(NAME verify.prMixAlpha COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_pr_mix_alpha.py $<TARGET_FILE:chflow-3d-pr-mix-alpha> ${CMAKE_CURRENT_SOURCE_DIR}/cases/prMixAlpha/case.dict)
set_tests_properties(verify.prMixAlpha PROPERTIES TIMEOUT 60)
# 5.641 SEPGRADE: separator logistic grade efficiency and carryover.
add_test(NAME verify.sepGrade COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_sep_grade.py $<TARGET_FILE:chflow-3d-sep-grade> ${CMAKE_CURRENT_SOURCE_DIR}/cases/sepGrade/case.dict)
set_tests_properties(verify.sepGrade PROPERTIES TIMEOUT 60)
# 5.642 HALODIFF: 1D periodic halo-exchange diffusion parity anchor.
add_test(NAME verify.haloDiffusion COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_halo_diffusion.py $<TARGET_FILE:chflow-3d-halo-diffusion> ${CMAKE_CURRENT_SOURCE_DIR}/cases/haloDiffusion/case.dict)
set_tests_properties(verify.haloDiffusion PROPERTIES TIMEOUT 60)
# 5.644 FL7: feasibility dossier for implicit holdup block-saddle (size/sparsity/dense/CFL).
add_test(NAME verify.fl7Feasibility COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_fl7_feasibility.py)
set_tests_properties(verify.fl7Feasibility PROPERTIES TIMEOUT 120)
# 5.649 FIELD-TURB: LRR/SSG RSM, dynamic Smagorinsky and WMLES promoted to
# main-solver field-level turbulence models.
add_test(NAME verify.fieldTurbulence COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_field_turbulence.py $<TARGET_FILE:chflow-simple-foam> ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleDirect/case.dict)
set_tests_properties(verify.fieldTurbulence PROPERTIES TIMEOUT 120)
# 5.650 VOF-FIELD: field-level VOF-DPM drag source and Wood compressible
# pressure storage in chflow-vof.
add_test(NAME verify.vofFieldCoupling COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_field_coupling.py $<TARGET_FILE:chflow-vof> ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofDroplet/case.dict)
set_tests_properties(verify.vofFieldCoupling PROPERTIES TIMEOUT 120)

# 5.653 P1-12: 3D combustion field closures (EDC, beta-PDF flamelet, detailed).
add_test(NAME verify.combustionField COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_combustion_field.py $<TARGET_FILE:chflow-3d-combustion> ${CMAKE_CURRENT_SOURCE_DIR}/cases/combustionFixedOxidiser/case.dict)
set_tests_properties(verify.combustionField PROPERTIES TIMEOUT 120)
# 5.654 P1-11: field-level DPM breakup/coalescence/DEM/PBM moments.
add_test(NAME verify.dpmFieldPopulation COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_dpm_field_population.py $<TARGET_FILE:chflow-3d-dpm>)
set_tests_properties(verify.dpmFieldPopulation PROPERTIES TIMEOUT 120)
# 5.655 P1-1: transient multi-zone composition tracking readout.
add_test(NAME verify.zoneTracking COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_zone_tracking.py $<TARGET_FILE:chflow-1d-twofluid> ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFluidZones/case.dict ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidComposition/case.dict)
set_tests_properties(verify.zoneTracking PROPERTIES TIMEOUT 120)
# 5.656-5.657 P1-14: prism-layer mesh generation + nonconforming fvMatrix solve.
add_test(NAME verify.meshFrontEnd COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mesh_front_end.py $<TARGET_FILE:chflow-3d-prism-layer> $<TARGET_FILE:chflow-3d-nonconforming> $<TARGET_FILE:chflow-simple-foam>)
set_tests_properties(verify.meshFrontEnd PROPERTIES TIMEOUT 120)

# 5.658 GUI 3D geometry/mesh generation (frontend helpers -> real 3D SIMPLE).
if(CHFLOW_GUI_NODE)
    add_test(NAME verify.guiMeshFrontend COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_gui_mesh_gen.py ${CHFLOW_GUI_NODE} ${PROJECT_SOURCE_DIR}/gui/frontend/dist/mesh3d.js $<TARGET_FILE:chflow-simple-foam>)
    set_tests_properties(verify.guiMeshFrontend PROPERTIES TIMEOUT 120)
endif()

# 5.659 P1-9/10/11/14/18: solver diagnostics, wall-function family, mesh-quality
# gate, field PBM transport and acoustic time sampling in SIMPLE/PISO.
add_test(NAME verify.p1DiagnosticsAcoustics COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/check_p1_diag_acoustics_659.py
    $<TARGET_FILE:chflow-simple-foam> $<TARGET_FILE:chflow-piso-foam>
    ${CMAKE_CURRENT_SOURCE_DIR}/cases/poiseuilleDirect/case.dict
    ${CMAKE_CURRENT_SOURCE_DIR}/cases/startedChannel/case.dict)
set_tests_properties(verify.p1DiagnosticsAcoustics PROPERTIES TIMEOUT 180)

# 5.659 P1-11/14/17: DPM continuous daughters + multi-step DEM, Peng-Robinson
# phase arms, curved-surface prism layers and monolithic non-conforming Schur.
add_test(NAME verify.p1PrDpmMesh COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/check_p1_pr_dpm_mesh_659.py
    $<TARGET_FILE:chflow-vof> $<TARGET_FILE:chflow-3d-vof-comp>
    $<TARGET_FILE:chflow-3d-euler-euler> $<TARGET_FILE:chflow-3d-dpm>
    $<TARGET_FILE:chflow-3d-prism-layer> $<TARGET_FILE:chflow-3d-nonconforming>
    ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofDroplet/case.dict
    ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dEulerEuler/case.dict)
set_tests_properties(verify.p1PrDpmMesh PROPERTIES TIMEOUT 180)

# 5.659 P1-16: general 3D structural dynamics + mixed-interface polyhedral AMR.
# The serial legs (structure, poly-amr) are always registered; the distributed
# legs (mpi-nonconforming, mpi-physics) are appended only when the MPI targets
# exist, so a no-MPI configure no longer fails at generate time on
# $<TARGET_FILE:chflow-3d-mpi-physics> (5.660).
if(TARGET chflow-3d-structure AND TARGET chflow-3d-poly-amr)
    set(_p1_struct_659_args
        $<TARGET_FILE:chflow-3d-structure> $<TARGET_FILE:chflow-3d-poly-amr>)
    if(MPIEXEC_EXECUTABLE
            AND TARGET chflow-3d-mpi-nonconforming
            AND TARGET chflow-3d-mpi-physics)
        list(APPEND _p1_struct_659_args
            $<TARGET_FILE:chflow-3d-mpi-nonconforming>
            $<TARGET_FILE:chflow-3d-mpi-physics>
            ${MPIEXEC_EXECUTABLE})
    else()
        message(STATUS "tests: verify.p1StructurePolyAmr runs serial legs only "
                       "(MPI targets or mpiexec not available)")
    endif()
    add_test(NAME verify.p1StructurePolyAmr COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_p1_struct_mpi_659.py
        ${_p1_struct_659_args})
    set_tests_properties(verify.p1StructurePolyAmr PROPERTIES TIMEOUT 240)
endif()

# 5.674 (K2): 1D steady sparse Newton. Dense (default) and `solve {
# sparseNewton true; }` must share the exact stdout (bit-identical node
# pressures/flows), the sparse ledger must publish the structural nnz, the
# 1200-node chain must stay O(N) in stored Jacobian entries, and a malformed
# `sparseNewton maybe` must be refused loudly.
add_test(
    NAME verify.steadySparseNewton
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_sparse_newton.py
        $<TARGET_FILE:chflow-1d-steady>)
set_tests_properties(verify.steadySparseNewton PROPERTIES TIMEOUT 600)

# 5.675 (K1): the cf_pvt-backed property provider lives in cf3d_pvt; the app
# copies and the coupled block's duplicate adapter are gone, and both sides
# still report the same chflow-pvt state digit for digit.
add_test(
    NAME verify.propertySink
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_property_sink.py
        $<TARGET_FILE:chflow-simple-foam>
        $<TARGET_FILE:chflow-coupled-1d3d>
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}/cases)
set_tests_properties(verify.propertySink PROPERTIES TIMEOUT 300)

# 5.676 (K6): PISO checkpoint/restart. Plain, RANS-turbulence and energy
# cases: split run (checkpoint at step 100 + restart) must match the
# continuous run on every physical output line; malformed/mismatched
# declarations are refused loudly.
add_test(
    NAME verify.pisoCheckpoint
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_piso_checkpoint.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases)
set_tests_properties(verify.pisoCheckpoint PROPERTIES TIMEOUT 600)

# 5.678 (K3): PISO Crank-Nicolson theta momentum arm. Byte gate cnTheta=1
# vs Euler, dt/2 order ladder (CN ~2, Euler ~1), analytic accuracy, and
# loud refusals of unsupported features.
add_test(
    NAME verify.pisoCrankNicolson
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_piso_crank_nicolson.py
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases)
set_tests_properties(verify.pisoCrankNicolson PROPERTIES TIMEOUT 600)

# 5.679 (K4): distributed feed temperature source on the five-row
# fully-coupled block Newton (feed conductance on R5 with its exact T
# diagonal column; independent replay, temperature twins, preserved refusals).
add_test(
    NAME verify.twoFluidFeedCoupled
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_feed_coupled.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFeedCoupled/caseFeed.dict)
set_tests_properties(verify.twoFluidFeedCoupled PROPERTIES TIMEOUT 300)

# 5.680 (K7): 3D discrete-adjoint diffusivity sensitivity and minimal Monte
# Carlo UQ on the scalar-transport equation (transpose solve vs central FD,
# sample replay/statistics, zero opt-in footprint, loud refusals).
add_test(
    NAME verify.scalarAdjointUq
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_scalar_adjoint_uq.py
        $<TARGET_FILE:chflow-scalar-transport>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/scalarAdjointUq/case.dict)
set_tests_properties(verify.scalarAdjointUq PROPERTIES TIMEOUT 300)

# 5.720 (K7-2): frozen-flow adjoint + Monte Carlo UQ on the CONVERGED SIMPLE
# momentum row (transpose vs the app's own frozen central FD, full-SIMPLE
# collapse honesty check, sample replay/statistics, opt-in zero footprint,
# loud refusals).
add_test(
    NAME verify.simpleAdjointUq
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_simple_adjoint_uq.py
        $<TARGET_FILE:chflow-simple-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/simpleAdjointUq/case.dict)
set_tests_properties(verify.simpleAdjointUq PROPERTIES TIMEOUT 300)

# 5.720 (K7-2) external truth: the steady network's Churchill friction against
# the Nikuradse (1933) sand-roughness experiments (NACA TM 1292 tables 2-8 via
# PMLB nikuradse_1, provenance in the data file header; no synthetic data).
# Fully-rough plateau points driven at the measured drop, plus laminar 64/Re
# anchors.
add_test(
    NAME verify.externalNikuradse1933
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_external_nikuradse.py
        $<TARGET_FILE:chflow-1d-steady>
        ${CMAKE_CURRENT_SOURCE_DIR}/external/nikuradse1933/nikuradse1933.csv)
set_tests_properties(verify.externalNikuradse1933 PROPERTIES TIMEOUT 300)

# 5.722 (VALIDB) external validation database guard: manifest syntax, dataset
# sha256/row/column integrity, provenance comment block with access route,
# ctest registration and refusal of mutated manifests.
add_test(
    NAME verify.externalDatabase
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_external_database.py)
set_tests_properties(verify.externalDatabase PROPERTIES TIMEOUT 120)

# 5.682 (K6): VOF momentum-branch checkpoint/restart. Split run at step 10
# (prefix/every/restartFrom) must reproduce the continuous run's report lines
# byte-for-byte for Euler and backward-alpha histories; mismatch refusals.
add_test(
    NAME verify.vofCheckpoint
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_checkpoint.py
        $<TARGET_FILE:chflow-vof>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofCheckpoint/case.dict)
set_tests_properties(verify.vofCheckpoint PROPERTIES TIMEOUT 300)

# 5.721 (VOFTURB): makeTurbulence on the VOF surface-tension momentum branch.
# The case's alpha plane sits outside the domain so the CSF force is exactly
# zero and the vofApp momentum branch is the same solveTransientIncompressible
# Piso pisoFoamApp drives: turbulent and laminar twins must be byte-identical
# on U/p/phi/k/dissipation/nut, the still box gives the uRef = 0 trivial
# solution, split/continuous restarts agree byte-for-byte behind the
# turbulence meta guard, and transport/film/RSM-aux/CrankNicolson decks are
# refused loudly.
add_test(
    NAME verify.vofTurbulence
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_vof_turbulence.py
        $<TARGET_FILE:chflow-vof>
        $<TARGET_FILE:chflow-piso-foam>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/vofTurbulence/case.dict)
set_tests_properties(verify.vofTurbulence PROPERTIES TIMEOUT 300)

# 5.683 (K4): Peng-Robinson pressure in the five-row fully-coupled block
# Newton (independent Python PR replay, heated PR temperature feedback,
# default/split/ideal twins, blackOil/coupledFlash/fluidZones refusals).
add_test(
    NAME verify.twoFluidFullyCoupledRealGas
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_two_fluid_fully_coupled_realgas.py
        $<TARGET_FILE:chflow-1d-twofluid>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/twoFluidFullyCoupledRealGas/case.dict)
set_tests_properties(verify.twoFluidFullyCoupledRealGas PROPERTIES TIMEOUT 300)

set_tests_properties(verify.coupledAlphaFeedback PROPERTIES TIMEOUT 900)
# FL2 (W4): the AMG setup-reuse ceiling (amgReuseTol). Graded against references
# the refresh path does not share: an exact power-of-two rescaling (which cannot
# move the aggregation, so a refreshed level must reproduce the sort-based fresh
# setup bit for bit), the closed-form 1D Poisson profile, the test's own dense
# elimination with partial pivoting on a 2D operator whose values moved at
# identical sparsity, and the key refusals. Appended last so that every existing
# ctest id keeps its number.
add_executable(amg_reuse_tests unit/amgReuseTests.cpp)
target_link_libraries(amg_reuse_tests PRIVATE cf3d)
add_test(NAME amgReuse.unit COMMAND amg_reuse_tests)
set_tests_properties(amgReuse.unit PROPERTIES TIMEOUT 120)
