# Backend agnostic traccc algorithms. They only use the traccc device
# algorithm interfaces, the backend specific implementations are provided by
# the backend libraries below.
acts_add_library(
    ExamplesTraccc
    src/ActsMeasToTracccAlg.cpp
    src/TracccDetector.cpp
    src/TracccMagneticField.cpp
    src/TracccDeviceMeasurementSortingAlg.cpp
    src/TracccDeviceSpacepointFormationAlg.cpp
    src/TracccDeviceTripletSeedingAlg.cpp
    src/TracccDeviceGbtsSeedingAlg.cpp
    src/TracccDeviceTrackParamEstimationAlg.cpp
    src/TracccDeviceTrackFindingAlg.cpp
    src/TracccTrackToActsAlg.cpp
)

target_include_directories(
    ActsExamplesTraccc
    PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_link_libraries(
    ActsExamplesTraccc
    PUBLIC
        Acts::Core
        Acts::ExamplesFramework
        Acts::PluginDetray
        Acts::PluginJson
        Acts::PluginTraccc
        traccc::core
        traccc::device_common
        vecmem::core
)

acts_compile_headers(ExamplesTraccc GLOB "include/**/*.hpp")

# CUDA backend
if(ACTS_ENABLE_CUDA)
    acts_add_library(ExamplesTracccCuda Cuda/src/CudaTracccBackend.cpp)

    target_include_directories(
        ActsExamplesTracccCuda
        PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Cuda/include>
    )

    target_link_libraries(
        ActsExamplesTracccCuda
        PUBLIC Acts::ExamplesTraccc
        PRIVATE traccc::cuda vecmem::cuda
    )
endif()

# HIP backend, for AMD or NVIDIA devices depending on CMAKE_HIP_PLATFORM
if(ACTS_TRACCC_BUILD_HIP)
    acts_add_library(ExamplesTracccHip Hip/src/HipTracccBackend.cpp)

    target_include_directories(
        ActsExamplesTracccHip
        PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Hip/include>
    )

    target_link_libraries(
        ActsExamplesTracccHip
        PUBLIC Acts::ExamplesTraccc
        PRIVATE traccc::hip vecmem::hip
    )
endif()
