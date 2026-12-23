# F9 fragment: included by verify_3dphys.cmake. The checker rebuilds the
# analytic S_N slab solution (cell-averaged exponential attenuation, closed
# form wall flux), the exact discrete balance, the S2S view-factor limit, the
# P1/DO trend and five loud refusals from the case constants alone.
add_test(
    NAME verify.radiationDoS2s
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_radiation_do.py
        $<TARGET_FILE:chflow-3d-radiation-do>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/radiationDo/case.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/radiationDo/caseP1.dict
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/radiationDo/caseReject.dict)

# 5.235: the 3D level-symmetric arm of the same binary (geometry box). The
# checker rebuilds the 1D slab recursion for the degenerate box, the
# Rosseland diffusion closed form, the exact isothermal-cavity source
# balance and six loud refusals from the case constants alone.
add_test(
    NAME verify.radiationDo3d
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_3d_radiation_do.py
        $<TARGET_FILE:chflow-3d-radiation-do>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/3dRadiationDo/case.dict)

# 5.587: multi-zone S2S radiation (`radiation{ zones{...} }`). The checker
# rebuilds grey two-surface gap fluxes and zone net absorptions, grades a
# two-zone black twin against the legacy no-zone S2S path, and pins 7 refusals.
add_test(
    NAME verify.radiationZones
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_radiation_zones.py
        $<TARGET_FILE:chflow-3d-radiation-do>
        ${CMAKE_CURRENT_SOURCE_DIR}/cases/radiationZones/case.dict)
