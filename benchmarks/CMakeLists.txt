set(BENCHMARKS benchmark_taylor_remainder benchmark_taylor_bernstein_range benchmark_approximation_bernstein_range benchmark_native_model_restriction benchmark_native_model_accuracy benchmark_native_model_degree_control benchmark_native_model_input_bounding benchmark_native_model_kernel_profile benchmark_native_model_derivative benchmark_native_model_derivative_interval benchmark_native_model_accuracy_frontier benchmark_native_model_accuracy_frontier_interval benchmark_polynomial_regime_bounding benchmark_nonsmooth_model_accuracy benchmark_residual_certificate benchmark_residual_certificate_cost)

if(NOT TARGET benchmarks)
    add_custom_target(benchmarks)
endif()

# Function's standalone library bundles the Function and its functional dependencies
# object targets. Benchmarking is an INTERFACE target in consumer builds;
# its Logging implementations are not otherwise linked into the
# executable. Include only their object targets not already bundled by
# ariadne-function to avoid duplicate definitions, especially on Windows.
get_target_property(_benchmark_logging_objects
    logging ARIADNE_PROJECT_OBJECT_TARGETS)
get_target_property(_function_objects
    function ARIADNE_PROJECT_OBJECT_TARGETS)
if(NOT _benchmark_logging_objects OR NOT _function_objects)
    message(FATAL_ERROR "Benchmarking requires registered Function/Logging objects")
endif()
foreach(_object IN LISTS _function_objects)
    list(REMOVE_ITEM _benchmark_logging_objects "${_object}")
endforeach()

foreach(BENCHMARK IN LISTS BENCHMARKS)
    add_executable(${BENCHMARK} ${BENCHMARK}.cpp)
    target_link_libraries(${BENCHMARK} PRIVATE
        ariadne-function function ariadne-benchmarking)
    foreach(_object IN LISTS _benchmark_logging_objects)
        target_sources(${BENCHMARK} PRIVATE
            $<TARGET_OBJECTS:${_object}>)
    endforeach()
endforeach()

add_dependencies(benchmarks ${BENCHMARKS})
