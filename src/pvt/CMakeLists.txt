add_library(cf_pvt STATIC
    src/flowProperties.cpp
    src/components.cpp
    src/componentData.cpp
    src/pengRobinson.cpp
    src/srk.cpp
    src/apiSrk.cpp
    src/flash.cpp
    src/pvtTable.cpp
    src/pvtCase.cpp
    src/blackOil.cpp
    src/separator.cpp
    src/viscosity.cpp
    src/lbcViscosity.cpp
    src/surfaceTension.cpp
    src/blackOilGen1.cpp
    src/blackOilGen2.cpp
    src/blackOilGen3.cpp
    src/blackOilGen4.cpp
    src/activityModels.cpp
    src/lle.cpp
    src/threePhase.cpp
    src/whitsonC7plus.cpp
    src/brine.cpp
    src/waxSolubility.cpp
    src/waxCoutinho.cpp
    src/thermalConductivity.cpp
    src/hydrateEquilibrium.cpp
    src/corrosionDeWaard.cpp
    src/hydratePWHc.cpp
    src/enthalpy.cpp
    src/unifac.cpp
    src/psrk.cpp
    src/lcvm.cpp
    src/leeKesler.cpp
    src/bwr.cpp
    src/bwrs.cpp
    src/gerg.cpp
    src/virial.cpp
    src/cpa.cpp
    src/volumeShift.cpp
    src/iapws95.cpp
    src/gasPvtCorr.cpp
    src/costald.cpp
    src/psatCorrelations.cpp
    src/regression.cpp
    src/lbcFit.cpp
    src/pvtiRegress.cpp
)

target_include_directories(cf_pvt PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cf_pvt PUBLIC cf_common)

add_subdirectory(apps)
