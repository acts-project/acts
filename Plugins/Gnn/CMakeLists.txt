acts_add_library(
    PluginGnn
    src/CudaUnavailable.cpp
    src/GnnPipeline.cpp
    src/Stages.cpp
    src/Tensor.cpp
    src/BoostTrackBuilding.cpp
    src/TruthGraphMetricsHook.cpp
    src/GraphStoreHook.cpp
    ACTS_INCLUDE_FOLDER include/ActsPlugins
)

acts_compile_headers(PluginGnn GLOB include/**/*.hpp)

target_link_libraries(ActsPluginGnn PUBLIC vecmem::core)

if(ACTS_GNN_ENABLE_MODULEMAP)
    target_compile_definitions(ActsPluginGnn PUBLIC ACTS_GNN_WITH_MODULEMAP)

    target_link_libraries(
        ActsPluginGnn
        PRIVATE ModuleMapGraph::CPU ModuleMapGraph::GPU
    )
    # EdgeLayerConnector.cu is included in ModuleMapGraph.cu because of ODR violations in ModuleMapGraph
    target_sources(
        ActsPluginGnn
        PRIVATE src/ModuleMapCuda.cu src/ModuleMapCudaMixedPrecision.cu
    )
    # The single-precision cuts of ModuleMapCudaMixedPrecision need IEEE
    # division and no flush-to-zero. nvcc defines no macro for
    # --use_fast_math, so it cannot be detected in the code: force both here,
    # they take precedence over --use_fast_math.
    set_source_files_properties(
        src/ModuleMapCudaMixedPrecision.cu
        PROPERTIES COMPILE_OPTIONS "-prec-div=true;-ftz=false"
    )
endif()

if(ACTS_GNN_ENABLE_ONNX)
    target_sources(ActsPluginGnn PRIVATE src/OnnxEdgeClassifier.cpp)
    target_link_libraries(ActsPluginGnn PRIVATE onnxruntime::onnxruntime)
    target_compile_definitions(ActsPluginGnn PUBLIC ACTS_GNN_ONNX_BACKEND)
endif()

if(ACTS_GNN_ENABLE_TORCH)
    target_sources(
        ActsPluginGnn
        PRIVATE
            src/TorchDevice.cpp
            src/TorchEdgeClassifier.cpp
            src/TorchMetricLearning.cpp
            src/buildEdges.cpp
    )
    # FRNN edge building is CUDA-only. One of the two definitions of
    # detail::buildEdgesFRNN is always linked, so buildEdges.cpp can call it
    # unconditionally.
    if(ACTS_ENABLE_CUDA)
        target_sources(ActsPluginGnn PRIVATE src/buildEdgesFRNN.cpp)
    else()
        target_sources(ActsPluginGnn PRIVATE src/buildEdgesFRNNNoCuda.cpp)
    endif()
endif()

if(ACTS_GNN_ENABLE_TENSORRT)
    find_package(TensorRT REQUIRED)
    message(STATUS "Found TensorRT ${TensorRT_VERSION}")
    target_link_libraries(
        ActsPluginGnn
        PRIVATE trt::nvinfer trt::nvinfer_plugin
    )
    target_sources(ActsPluginGnn PRIVATE src/TensorRTEdgeClassifier.cpp)
    target_compile_definitions(ActsPluginGnn PUBLIC ACTS_GNN_WITH_TENSORRT)
endif()

target_include_directories(
    ActsPluginGnn
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(ActsPluginGnn PUBLIC Acts::Core Boost::boost)

if(ACTS_ENABLE_CUDA)
    target_compile_definitions(
        ActsPluginGnn
        PUBLIC
            ACTS_GNN_WITH_CUDA
            ACTS_GNN_NVTX
            # TODO: CUDA_API_PER_THREAD_DEFAULT_STREAM must be consistent across
            # all TUs in a binary (both .cu and .cpp that include cuda_runtime_api.h).
            # This should be moved to add_compile_definitions() in the top-level
            # CMakeLists.txt to guarantee that, rather than relying on the link graph.
            CUDA_API_PER_THREAD_DEFAULT_STREAM
    )
    set_target_properties(
        ActsPluginGnn
        PROPERTIES CUDA_SEPARABLE_COMPILATION OFF
    )
    target_link_libraries(
        ActsPluginGnn
        PRIVATE CUDA::cudart CUDA::nvtx3 vecmem::cuda
    )
    target_sources(
        ActsPluginGnn
        PRIVATE
            src/CudaInteractionGnnEdgeClassifier.cu
            src/CudaTrackBuilding.cu
            src/DWalkTrackBuilding.cu
            src/JunctionRemoval.cu
            src/Tensor.cu
            src/Stages.cu
    )
else()
    # The other half of DeviceOps.hpp: every device entry point, defined to
    # throw. Host code calls them unconditionally and dispatches on the runtime
    # device, so nothing above needs a preprocessor branch.
    target_sources(ActsPluginGnn PRIVATE src/DeviceOpsNoCuda.cpp)
endif()

if(ACTS_GNN_ENABLE_TORCH)
    target_compile_definitions(ActsPluginGnn PUBLIC ACTS_GNN_TORCH_BACKEND)
    target_link_libraries(ActsPluginGnn PRIVATE ${TORCH_LIBRARIES})
    if(ACTS_ENABLE_CUDA)
        target_link_libraries(ActsPluginGnn PRIVATE frnn)
    endif()
    find_package(TorchScatter QUIET)
    if(NOT TARGET TorchScatter::TorchScatter)
        message(
            WARNING
            "Torch scatter not found, models that rely on torch-scatter will not work"
        )
    else()
        target_link_libraries(ActsPluginGnn PRIVATE TorchScatter::TorchScatter)
        # Should not discard TorchScatter even if its not needed at this point
        # since we need the scatter_max operation in the torch script later.
        # --no-as-needed is a GNU ld option that Apple's linker rejects; it
        # keeps every library on its command line anyway, so nothing is needed
        # there.
        target_link_options(
            ActsPluginGnn
            PUBLIC "$<$<NOT:$<PLATFORM_ID:Darwin>>:-Wl,-no-as-needed>"
        )
    endif()
endif()

add_component_dependencies(PluginGnn vecmem)
