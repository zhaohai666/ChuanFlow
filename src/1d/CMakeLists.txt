# Per-batch source hooks (parallel development): each hook may set its own
# <NAME>_SRCS list; missing hooks are no-ops.
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake_src_1dsteady.cmake OPTIONAL)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake_src_1dtransient.cmake OPTIONAL)

add_library(cf1d STATIC
    src/network.cpp
    src/transient.cpp
    src/beggsBrill.cpp
    src/xiaoHorizontal.cpp
    src/gasLiftValve.cpp
    src/rodPump.cpp
    src/jetPump.cpp
    src/progressiveCavityPump.cpp
    src/plungerGasLift.cpp
    src/separator.cpp
    src/surfaceFacilities.cpp
    src/temaExchanger.cpp
    src/declineCurve.cpp
    src/gravelPack.cpp
    src/dropletSettling.cpp
    src/firedHeater.cpp
    src/demister.cpp
    src/slugCatcher.cpp
    src/gasLiftPhysical.cpp
    src/compressor.cpp
    src/beamPump.cpp
    src/espPump.cpp
    src/chokeValve.cpp
    src/strictChoke.cpp
    src/multiphasePumpMap.cpp
    src/multiphasePumpTransient.cpp
    src/icdPerforation.cpp
    src/flowMeter.cpp
    src/twoFluid.cpp
    src/nodal.cpp
    src/userCorrelation.cpp
    src/userDevice.cpp
    src/nodeAnalysis.cpp
    src/historyMatch.cpp
    ${CF1D_STEADY_SRCS}
    ${CF1D_TRANSIENT_SRCS}
)

target_include_directories(cf1d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
# 5.270: the user correlation plug-in surface dlopen()s a declared library.
target_link_libraries(cf1d PUBLIC cf_common cf_pvt ${CMAKE_DL_LIBS})

add_subdirectory(apps)
