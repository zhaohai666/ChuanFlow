add_executable(chflow-scalar-transport scalarTransportApp.cpp)
target_link_libraries(chflow-scalar-transport PRIVATE cf3d)

add_executable(chflow-simple-foam simpleFoamApp.cpp)
target_link_libraries(chflow-simple-foam PRIVATE cf3d_pvt cf3d cf_pvt)

add_executable(chflow-3d-dpm dpmApp.cpp)
target_link_libraries(chflow-3d-dpm PRIVATE cf3d)

add_executable(chflow-3d-p1 p1App.cpp)
target_link_libraries(chflow-3d-p1 PRIVATE cf3d)

add_executable(chflow-3d-combustion combustionApp.cpp)
target_link_libraries(chflow-3d-combustion PRIVATE cf3d)

add_executable(chflow-3d-qmom qmomApp.cpp)
target_link_libraries(chflow-3d-qmom PRIVATE cf3d)

add_executable(chflow-3d-cht chtApp.cpp)
target_link_libraries(chflow-3d-cht PRIVATE cf3d)

add_executable(chflow-3d-ale aleApp.cpp)
target_link_libraries(chflow-3d-ale PRIVATE cf3d)

add_executable(chflow-3d-sliding-mesh slidingMeshApp.cpp)
target_link_libraries(chflow-3d-sliding-mesh PRIVATE cf3d)

add_executable(chflow-3d-patch-map patchMapApp.cpp)
target_link_libraries(chflow-3d-patch-map PRIVATE cf3d)

add_executable(chflow-3d-stl-repair stlRepairApp.cpp)
target_link_libraries(chflow-3d-stl-repair PRIVATE cf3d)

# 5.670 (BRAPSTEP): ISO 10303-21 planar-facet B-rep import -> ASCII STL.
add_executable(chflow-3d-brep-import brepImportApp.cpp)
target_link_libraries(chflow-3d-brep-import PRIVATE cf3d)

add_executable(chflow-3d-fluent-cas fluentCasApp.cpp)
target_link_libraries(chflow-3d-fluent-cas PRIVATE cf3d)

add_executable(chflow-3d-sparse-direct sparseDirectApp.cpp)
target_link_libraries(chflow-3d-sparse-direct PRIVATE cf3d)

add_executable(chflow-3d-geometric-multigrid geometricMultigridApp.cpp)
target_link_libraries(chflow-3d-geometric-multigrid PRIVATE cf3d)

add_executable(chflow-3d-dem demContactApp.cpp)
target_link_libraries(chflow-3d-dem PRIVATE cf3d)

add_executable(chflow-3d-overset oversetApp.cpp)
target_link_libraries(chflow-3d-overset PRIVATE cf3d)

add_executable(chflow-3d-fsi fsiApp.cpp)
target_link_libraries(chflow-3d-fsi PRIVATE cf3d)

add_executable(chflow-piso-foam pisoFoamApp.cpp)
target_link_libraries(chflow-piso-foam PRIVATE cf3d_pvt cf3d cf_pvt)

add_executable(chflow-vof vofApp.cpp multiphaseProperties.cpp)
target_link_libraries(chflow-vof PRIVATE cf3d cf_pvt)

# 5.232: the two-fluid Euler-Euler kernel (per-phase velocities, shared
# pressure, interphase drag) and its case-driven app.
add_executable(chflow-3d-euler-euler eulerEulerApp.cpp multiphaseProperties.cpp)
target_link_libraries(chflow-3d-euler-euler PRIVATE cf3d cf_pvt)

# 5.665 (P1): the N-phase granular Euler-Euler solver (carrier fluid + N solid
# species, Gidaspow/Syamlal drag, kinetic-theory solids stress).
add_executable(chflow-3d-granular granularApp.cpp)
target_link_libraries(chflow-3d-granular PRIVATE cf3d)

add_executable(chflow-3d-compressible compressibleApp.cpp)
# 5.447: the real-gas arm (apps/RealGasEos.h) takes its kappa branch and gas
# constant from the single source in src/pvt; the dependency sits on the
# application side of the §5.409 gate F, never on cf3d itself.
target_link_libraries(chflow-3d-compressible PRIVATE cf3d cf_pvt)

# MUSCL limited reconstruction standalone verifier (5.130): replays the
# reconstruction operator face by face on analytical profiles so the checker
# can compare against closed forms and the limiter functions independently.
add_executable(chflow-reconstruction reconstructionApp.cpp)
target_link_libraries(chflow-reconstruction PRIVATE cf3d)

add_executable(chflow-3d-parallel parallelApp.cpp)
target_link_libraries(chflow-3d-parallel PRIVATE cf3d)


add_executable(chflow-openfoam-mesh openFoamMeshApp.cpp)
target_link_libraries(chflow-openfoam-mesh PRIVATE cf3d)

add_executable(chflow-3d-backend backendApp.cpp)
target_link_libraries(chflow-3d-backend PRIVATE cf3d)

# Per-batch app hooks (parallel development); missing hooks are no-ops.
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake_apps_3dturb.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake_apps_3dphys.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake_apps_3dmesh.cmake OPTIONAL)

# README M3 / A11: real MPI distributed linear solve (halo transport + CSR
# CG with Allreduce dot products). Built only when an MPI C++ toolchain is
# available; cf3d / cf_common stay MPI-free and the default (serial) build is
# unchanged. The test runs ranks 1/2/4 and compares the distributed solution
# with the serial solveCG on the same global CSR.
find_package(MPI QUIET COMPONENTS CXX)
if(MPI_CXX_FOUND)
    add_executable(chflow-mpi-linear-solver mpiLinearSolverApp.cpp)
    target_compile_definitions(chflow-mpi-linear-solver PRIVATE CF_HAVE_MPI)
    target_include_directories(chflow-mpi-linear-solver PRIVATE
        ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(chflow-mpi-linear-solver PRIVATE cf3d cf_common MPI::MPI_CXX)

    # 5.233: the full SIMPLE pressure-velocity coupling on Decomposition-split
    # domains -- rank-local per-domain stencils, Sendrecv halos before every
    # stencil application, Allreduce collectives for the global reductions.
    add_executable(chflow-3d-mpi-flow mpiFlowSolverApp.cpp)
    target_compile_definitions(chflow-3d-mpi-flow PRIVATE CF_HAVE_MPI)
    target_include_directories(chflow-3d-mpi-flow PRIVATE
        ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(chflow-3d-mpi-flow PRIVATE cf3d cf_common MPI::MPI_CXX)

    # 5.448: the transient PISO step on the same distributed machinery --
    # rank-local momentum/HbyA stencils, Sendrecv halos, and the full-p
    # Poisson on the shared solveDistCG of mpiDistCG.h.
    add_executable(chflow-3d-mpi-physics mpiPhysicsApp.cpp)
    target_compile_definitions(chflow-3d-mpi-physics PRIVATE CF_HAVE_MPI)
    target_include_directories(chflow-3d-mpi-physics PRIVATE
        ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(chflow-3d-mpi-physics PRIVATE cf3d cf_common MPI::MPI_CXX)

    add_executable(chflow-3d-mpi-nonconforming mpiNonConformingApp.cpp)
    target_compile_definitions(chflow-3d-mpi-nonconforming PRIVATE CF_HAVE_MPI)
    target_include_directories(chflow-3d-mpi-nonconforming PRIVATE
        ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(chflow-3d-mpi-nonconforming PRIVATE cf3d cf_common MPI::MPI_CXX)

    add_executable(chflow-3d-mpi-piso mpiPisoSolverApp.cpp)
    target_compile_definitions(chflow-3d-mpi-piso PRIVATE CF_HAVE_MPI)
    target_include_directories(chflow-3d-mpi-piso PRIVATE
        ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(chflow-3d-mpi-piso PRIVATE cf3d cf_common MPI::MPI_CXX)

    # 5.672 (P2/P1-16): distributed AMR decision, work-weighted migration and
    # rebalance, partitioned aggregation of the refined mesh.
    add_executable(chflow-3d-mpi-amr mpiAmrApp.cpp)
    target_compile_definitions(chflow-3d-mpi-amr PRIVATE CF_HAVE_MPI)
    target_include_directories(chflow-3d-mpi-amr PRIVATE
        ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(chflow-3d-mpi-amr PRIVATE cf3d cf_common MPI::MPI_CXX)

    # A11 cross-check: the SAME graph-Laplacian system solved by PETSc's own
    # MPI machinery (MatCreateAIJ + KSPCG) under a deliberately different
    # partition, dumped in the same six-column format so one checker compares
    # both distributed solvers. Only built when a real PETSc was found.
    if(CHFLOW_WITH_PETSC AND PETSc_LIBRARIES)
        add_executable(chflow-3d-petsc-distributed petscDistributedApp.cpp)
        target_compile_definitions(chflow-3d-petsc-distributed PRIVATE CF_HAVE_MPI)
        target_include_directories(chflow-3d-petsc-distributed PRIVATE
            ${MPI_CXX_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
        if(PETSc_INCLUDE_DIRS)
            target_include_directories(chflow-3d-petsc-distributed PRIVATE ${PETSc_INCLUDE_DIRS})
        elseif(PETSC_INCLUDE_DIRS)
            target_include_directories(chflow-3d-petsc-distributed PRIVATE ${PETSC_INCLUDE_DIRS})
        endif()
        target_link_libraries(chflow-3d-petsc-distributed PRIVATE
            cf3d cf_common MPI::MPI_CXX ${PETSc_LIBRARIES})
    endif()
endif()

# 5.559 (FWH): far-field Ffowcs Williams-Hawkings analogy (Farassat 1A,
# stationary data surface) on a declared sphere with thickness and loading
# surface time tables; self-contained, no cf3d dependency needed.
add_executable(chflow-3d-fwh fwhApp.cpp)
target_link_libraries(chflow-3d-fwh PRIVATE cf_common)

# 5.595 (DPMPOP): 0D DPM droplet coalescence population balance (constant kernel).
add_executable(chflow-3d-dpm-pop dpmPopulationApp.cpp)
target_link_libraries(chflow-3d-dpm-pop PRIVATE cf_common)

# 5.596 (DPMTAB): TAB droplet deformation / breakup ODE point kernel.
add_executable(chflow-3d-dpm-tab dpmTabApp.cpp)
target_link_libraries(chflow-3d-dpm-tab PRIVATE cf_common)

# 5.597 (IGNITION): 0D homogeneous constant-volume Arrhenius ignition delay.
add_executable(chflow-3d-ignition ignitionDelayApp.cpp)
target_link_libraries(chflow-3d-ignition PRIVATE cf_common)

# 5.598 (VOFDPM): 0D VOF cell <-> DPM droplet two-way drag coupling.
add_executable(chflow-3d-vof-dpm vofDpmCouplingApp.cpp)
target_link_libraries(chflow-3d-vof-dpm PRIVATE cf_common)

# 5.599 (NOX): quasi-steady extended Zeldovich thermal-NO point kernel.
add_executable(chflow-3d-nox noxApp.cpp)
target_link_libraries(chflow-3d-nox PRIVATE cf_common)

# 5.700 (P1 soot): acetylene-based two-equation soot point kernel.
add_executable(chflow-3d-soot sootApp.cpp)
target_link_libraries(chflow-3d-soot PRIVATE cf3d)

# 5.600 (MESHDEFORM): structured 2D Laplace mesh deformation + quad quality.
add_executable(chflow-3d-mesh-deform meshDeformApp.cpp)
target_link_libraries(chflow-3d-mesh-deform PRIVATE cf_common)

# 5.601 (QUADRUPOLE): far-field compact Lighthill quadrupole point source.
add_executable(chflow-3d-quadrupole quadrupoleApp.cpp)
target_link_libraries(chflow-3d-quadrupole PRIVATE cf_common)

# 5.602 (BROADBAND): radix-2 FFT one-sided acoustic PSD / OASPL / centroid.
add_executable(chflow-3d-broadband broadbandNoiseApp.cpp)
target_link_libraries(chflow-3d-broadband PRIVATE cf_common)

# 5.603 (PREOS): Peng-Robinson real-gas EOS point kernel (Z, Hres, Sres, lnPhi).
add_executable(chflow-3d-pr-eos prEosApp.cpp)
target_link_libraries(chflow-3d-pr-eos PRIVATE cf_common)

# 5.604 (MOVINGMONO): moving compact monopole retarded-time / Doppler kernel.
add_executable(chflow-3d-moving-source movingSourceApp.cpp)
target_link_libraries(chflow-3d-moving-source PRIVATE cf_common)

# 5.605 (MASS6): full 6x6 ellipsoid added-mass matrix with offset coupling.
add_executable(chflow-3d-added-mass6 addedMass6App.cpp)
target_link_libraries(chflow-3d-added-mass6 PRIVATE cf_common)

# 5.606 (EDC): Magnussen fine-structure scales + 0D partially stirred reactor.
add_executable(chflow-3d-edc edcApp.cpp)
target_link_libraries(chflow-3d-edc PRIVATE cf_common)

# 5.607 (BOILING): Rohsenow/Zuber/Bromley/Nusselt boiling-condensation kernel.
add_executable(chflow-3d-boiling boilingApp.cpp)
target_link_libraries(chflow-3d-boiling PRIVATE cf_common)

# 5.608 (PRMIX): Peng-Robinson mixture EOS with kij and fugacity coefficients.
add_executable(chflow-3d-pr-mix prMixApp.cpp)
target_link_libraries(chflow-3d-pr-mix PRIVATE cf_common)

# 5.609 (WELLINDEX): Peaceman well-block equivalent radius / well index kernel.
add_executable(chflow-3d-well-index wellIndexApp.cpp)
target_link_libraries(chflow-3d-well-index PRIVATE cf_common)

# 5.610 (ADAPDT): embedded Euler/Heun adaptive time-step controller kernel.
add_executable(chflow-3d-adapt-dt adaptiveDtApp.cpp)
target_link_libraries(chflow-3d-adapt-dt PRIVATE cf_common)

# 5.611 (DEMISTER): inertial demister grade efficiency kernel.
add_executable(chflow-3d-demister demisterApp.cpp)
target_link_libraries(chflow-3d-demister PRIVATE cf_common)

# 5.612 (THREEPHASE): oil-water-gas water-cut closure kernel.
add_executable(chflow-3d-three-phase threePhaseApp.cpp)
target_link_libraries(chflow-3d-three-phase PRIVATE cf_common)

# 5.613 (SLUGCATCH): transient slug catcher level/trip kernel.
add_executable(chflow-3d-slug-catcher slugCatcherApp.cpp)
target_link_libraries(chflow-3d-slug-catcher PRIVATE cf_common)

add_executable(chflow-3d-coupling couplingApp.cpp)
target_link_libraries(chflow-3d-coupling PRIVATE cf_common)
add_executable(chflow-3d-wall-function wallFunctionApp.cpp)
target_link_libraries(chflow-3d-wall-function PRIVATE cf_common)

add_executable(chflow-3d-wet-gas-compression wetGasCompressionApp.cpp)
target_link_libraries(chflow-3d-wet-gas-compression PRIVATE cf_common)

add_executable(chflow-3d-sulfate-scale sulfateScaleApp.cpp)
target_link_libraries(chflow-3d-sulfate-scale PRIVATE cf_common)

add_executable(chflow-3d-rel-perm relPermApp.cpp)
target_link_libraries(chflow-3d-rel-perm PRIVATE cf_common)

add_executable(chflow-3d-structure structuralDynamicsApp.cpp)
target_link_libraries(chflow-3d-structure PRIVATE cf3d cf_common)

add_executable(chflow-3d-poly-amr polyhedralAmrApp.cpp)
target_link_libraries(chflow-3d-poly-amr PRIVATE cf3d cf_common)

add_executable(chflow-3d-vof-comp vofCompApp.cpp)
target_link_libraries(chflow-3d-vof-comp PRIVATE cf3d cf_pvt cf_common)

add_executable(chflow-3d-flash-rr flashRRApp.cpp)
target_link_libraries(chflow-3d-flash-rr PRIVATE cf_common)

add_executable(chflow-3d-prism-layer prismLayerApp.cpp)
target_link_libraries(chflow-3d-prism-layer PRIVATE cf3d cf_common)

add_executable(chflow-3d-flame-speed flameSpeedApp.cpp)
target_link_libraries(chflow-3d-flame-speed PRIVATE cf_common)

add_executable(chflow-3d-amr-balance amrBalanceApp.cpp)
target_link_libraries(chflow-3d-amr-balance PRIVATE cf_common)

add_executable(chflow-3d-mesh-quality meshQualityApp.cpp)
target_link_libraries(chflow-3d-mesh-quality PRIVATE cf_common)

add_executable(chflow-3d-frac-cond fracCondApp.cpp)
target_link_libraries(chflow-3d-frac-cond PRIVATE cf_common)

add_executable(chflow-3d-load-balance loadBalanceApp.cpp)
target_link_libraries(chflow-3d-load-balance PRIVATE cf_common)

add_executable(chflow-3d-alpha-fn alphaFnApp.cpp)
target_link_libraries(chflow-3d-alpha-fn PRIVATE cf_common)

add_executable(chflow-3d-beta-pdf betaPdfApp.cpp)
target_link_libraries(chflow-3d-beta-pdf PRIVATE cf_common)

add_executable(chflow-3d-dynamic-smag dynamicSmagApp.cpp)
target_link_libraries(chflow-3d-dynamic-smag PRIVATE cf_common)

add_executable(chflow-3d-slug-route slugRouteApp.cpp)
target_link_libraries(chflow-3d-slug-route PRIVATE cf_common)

add_executable(chflow-3d-nonconforming nonConformingApp.cpp)
target_link_libraries(chflow-3d-nonconforming PRIVATE cf3d cf_common)

add_executable(chflow-3d-flamelet-chi flameletChiApp.cpp)
target_link_libraries(chflow-3d-flamelet-chi PRIVATE cf_common)

add_executable(chflow-3d-wmles wmlesApp.cpp)
target_link_libraries(chflow-3d-wmles PRIVATE cf_common)

add_executable(chflow-3d-battery-thermal batteryThermalApp.cpp)
target_link_libraries(chflow-3d-battery-thermal PRIVATE cf_common)

add_executable(chflow-3d-ergun-bed ergunBedApp.cpp)
target_link_libraries(chflow-3d-ergun-bed PRIVATE cf_common)

add_executable(chflow-3d-ssg-rsm ssgRsmApp.cpp)
target_link_libraries(chflow-3d-ssg-rsm PRIVATE cf_common)

add_executable(chflow-3d-rad-surface radSurfaceApp.cpp)
target_link_libraries(chflow-3d-rad-surface PRIVATE cf_common)

add_executable(chflow-3d-plasma-ion plasmaIonApp.cpp)
target_link_libraries(chflow-3d-plasma-ion PRIVATE cf_common)

add_executable(chflow-3d-poly-mesh polyMeshApp.cpp)
target_link_libraries(chflow-3d-poly-mesh PRIVATE cf_common)

add_executable(chflow-3d-pr-mix-alpha prMixAlphaApp.cpp)
target_link_libraries(chflow-3d-pr-mix-alpha PRIVATE cf_common)

add_executable(chflow-3d-sep-grade sepGradeApp.cpp)
target_link_libraries(chflow-3d-sep-grade PRIVATE cf_common)

add_executable(chflow-3d-halo-diffusion haloDiffusionApp.cpp)
target_link_libraries(chflow-3d-halo-diffusion PRIVATE cf_common)
