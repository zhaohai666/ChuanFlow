cmake_minimum_required(VERSION 3.24)

project(ChuanFlow
    VERSION 0.1.0
    DESCRIPTION "ChuanFlow: integrated multiphase flow simulation platform (1D network + 1D transient + 3D FVM)"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT MSVC)
    add_compile_options(-Wall -Wextra -Wno-unused-parameter)
    # GCC defaults to -ffp-contract=fast, which folds a*b+c into an FMA even
    # across source statements. Eight checksum checkers compare shipped
    # reference numbers with 1e-12/1e-9 absolute tolerances; on ubuntu-latest
    # the contraction drifts those numbers by ~1e-8 relative and CI goes red
    # while the same tree is green under MSVC (which does not contract here).
    # Keep the IEEE evaluation order used to produce the reference numbers.
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        add_compile_options(-ffp-contract=off)
    endif()
endif()

# AddressSanitizer build (W1: the polyMesh/blockMesh memory defect). OFF by
# default, so every shipped number stays bit-identical. A sanitizer build is a
# separate tree (build-asan): on macOS an ASan-instrumented shared module cannot
# be loaded by an uninstrumented interpreter unless the runtime is inserted
# first, and SIP strips DYLD_* from protected shells -- so the python.* binding
# tests are expected to be excluded there, and the coverage comes from the
# apps and the unit/verify binaries, which carry the runtime in their own image.
option(CHFLOW_SANITIZE "Build with AddressSanitizer (and frame pointers)" OFF)
if(CHFLOW_SANITIZE)
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer -g)
    add_link_options(-fsanitize=address)
endif()

# CTest integration: include(CTest) declares the standard BUILD_TESTING option
# (default ON) and calls enable_testing(), so -DBUILD_TESTING=OFF now genuinely
# skips the tests subdirectory instead of being ignored.
include(CTest)

# Eigen sparse linear solver backend (README M6 / A11). Eigen is header-only
# and vendored under third_party/eigen (3.4.0), so no system package is needed.
# Declared before src/common so cf_common sees the option and include dir.
# Default OFF: the default build keeps the project's own CG/BiCGStab and every
# checker stays bit-identical. Turn ON to dispatch solveWithBackend(...,Eigen)
# to Eigen's ILU-preconditioned BiCGSTAB.
option(CHFLOW_WITH_EIGEN "Use the vendored Eigen sparse solver backend" OFF)
if(CHFLOW_WITH_EIGEN)
    set(CF_EIGEN_DIR "${PROJECT_SOURCE_DIR}/third_party/eigen")
    if(NOT EXISTS "${CF_EIGEN_DIR}/Eigen/Dense")
        message(WARNING "CHFLOW_WITH_EIGEN=ON but third_party/eigen is missing; "
                        "keeping the native solver backend")
        set(CHFLOW_WITH_EIGEN OFF)
    endif()
endif()

# PETSc sparse linear solver backend (README M6 / A11). PETSc is a compiled
# library; discovered via find_package and only enabled when found. A missing
# library downgrades to the native solver with a warning (same QUIET philosophy
# as HDF5 / Kokkos). This keeps the default build free of heavy MPI deps.
option(CHFLOW_WITH_PETSC "Use the PETSc sparse solver backend when available" OFF)
if(CHFLOW_WITH_PETSC)
    # PETSc's `make install` places PETScConfig.cmake under
    # <prefix>/lib/petsc/cmake, which CMake's default config-mode search does
    # not visit; pass the install prefix as PETSC_DIR and use it as a HINT.
    # Without PETSC_DIR the search is unchanged (system prefixes only).
    find_package(PETSc CONFIG QUIET
        HINTS ${PETSC_DIR}/lib/petsc/cmake ${PETSC_DIR})
    if(NOT PETSc_FOUND AND PETSC_DIR)
        # PETSc 3.23+ installs petscvariables/pkg-config rather than a CMake
        # package config; discover a prefix directly when the user provides
        # PETSC_DIR (include/petsc.h + lib/libpetsc.*).
        if(EXISTS "${PETSC_DIR}/include/petsc.h")
            set(PETSc_FOUND ON)
            set(PETSc_INCLUDE_DIRS "${PETSC_DIR}/include")
            # libpetsc.a references BLAS/LAPACK (configure used the Accelerate
            # framework on this host); static linking must supply them.
            set(PETSc_LIBRARIES "${PETSC_DIR}/lib/libpetsc.a;-framework Accelerate")
            set(PETSc_VERSION "manual-prefix")
            # An MPI-enabled PETSc keeps its MPI toolchain in
            # lib/petsc/conf/petscvariables (MPI_INCLUDE / MPICC_SHOW). PETSc's
            # own headers include <mpi.h> and the archive references MPI_*
            # symbols, so consumers need the MPI include dir and link flags as
            # well; a serial build (--with-mpi=0) leaves both empty and this
            # block is then a no-op.
            set(_cf_petsc_vars "${PETSC_DIR}/lib/petsc/conf/petscvariables")
            if(EXISTS "${_cf_petsc_vars}")
                file(STRINGS "${_cf_petsc_vars}" _cf_mpi_inc
                    REGEX "^MPI_INCLUDE[ ]*=")
                if(_cf_mpi_inc)
                    string(REGEX REPLACE "^MPI_INCLUDE[ ]*=[ ]*" ""
                        _cf_mpi_inc "${_cf_mpi_inc}")
                    string(STRIP "${_cf_mpi_inc}" _cf_mpi_inc)
                    if(_cf_mpi_inc)
                        # petscvariables stores flag form ("-I<dir>"); the
                        # include directories themselves are needed here.
                        string(REGEX REPLACE "^-I" "" _cf_mpi_inc "${_cf_mpi_inc}")
                        list(APPEND PETSc_INCLUDE_DIRS "${_cf_mpi_inc}")
                    endif()
                endif()
                file(STRINGS "${_cf_petsc_vars}" _cf_mpi_show
                    REGEX "^MPICC_SHOW[ ]*=")
                if(_cf_mpi_show)
                    string(REGEX REPLACE "^MPICC_SHOW[ ]*=[ ]*" ""
                        _cf_mpi_show "${_cf_mpi_show}")
                    string(STRIP "${_cf_mpi_show}" _cf_mpi_show)
                    separate_arguments(_cf_mpi_show UNIX_COMMAND "${_cf_mpi_show}")
                    foreach(_f ${_cf_mpi_show})
                        if(_f MATCHES "^-L" OR _f MATCHES "^-l")
                            list(APPEND PETSc_LIBRARIES "${_f}")
                        endif()
                    endforeach()
                endif()
                unset(_cf_mpi_inc)
                unset(_cf_mpi_show)
            endif()
        endif()
    endif()
    if(PETSc_FOUND)
        message(STATUS "PETSc found: ${PETSc_VERSION}")
    else()
        message(WARNING "CHFLOW_WITH_PETSC=ON but no PETSc library found; "
                        "keeping the native solver backend")
        set(CHFLOW_WITH_PETSC OFF)
    endif()
endif()

add_subdirectory(src/common)
add_subdirectory(src/pvt)
# Optional parallel backends (README M6). Both default OFF: the default build
# is the serial CPU backend, which every checker requires to be bit-identical.
# A requested backend that cannot be found downgrades to CPU with a warning
# (same QUIET philosophy as the optional MPI / Python-bindings blocks).
option(CHFLOW_WITH_OPENMP "Use OpenMP in the cf::backend parallelFor" OFF)
option(CHFLOW_WITH_KOKKOS "Use a Kokkos backend (needs the Kokkos SDK)" OFF)
if(CHFLOW_WITH_KOKKOS)
    find_package(Kokkos CONFIG QUIET)
    if(Kokkos_FOUND)
        set(CF_BACKEND_KOKKOS ON)
    else()
        message(WARNING "CHFLOW_WITH_KOKKOS=ON but no Kokkos SDK found; keeping the CPU backend")
    endif()
elseif(CHFLOW_WITH_OPENMP)
    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        set(CF_BACKEND_OPENMP ON)
    else()
        message(WARNING "CHFLOW_WITH_OPENMP=ON but no OpenMP found; keeping the CPU backend")
    endif()
endif()

add_subdirectory(src/1d)
add_subdirectory(src/3d)
add_subdirectory(src/coupling)

# Python bindings (README M1): pybind11 via FetchContent. Skipped when no
# interpreter development headers are available so the C++ build never breaks.
option(CHFLOW_WITH_PYTHON "Build the pybind11 Python bindings" ON)
if(CHFLOW_WITH_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development.Module QUIET)
    if(Python3_FOUND)
        # use the modern FindPython3 result above (the same interpreter the
        # tests run) instead of pybind11's classic FindPythonLibs fallback,
        # which can resolve a different Python and build an ABI-mismatched .pyd
        set(PYBIND11_FINDPYTHON ON CACHE BOOL "" FORCE)
        set(PYTHON_EXECUTABLE "${Python3_EXECUTABLE}" CACHE FILEPATH "" FORCE)
        set(Python3_EXECUTABLE "${Python3_EXECUTABLE}" CACHE FILEPATH "" FORCE)
        include(FetchContent)
        FetchContent_Declare(pybind11
            GIT_REPOSITORY https://github.com/pybind/pybind11
            GIT_TAG v2.13.6
            GIT_SHALLOW TRUE)
        FetchContent_MakeAvailable(pybind11)
        add_subdirectory(src/bindings)
        set(CHFLOW_PYTHON_BINDINGS ON)
    else()
        message(STATUS "ChuanFlow: Python development headers not found - skipping bindings")
    endif()
endif()

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
