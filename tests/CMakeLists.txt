include(CTest)

set(UNIT_TESTS
    test_affine
    test_affine_model
    test_function_operations
    test_box_function
    test_bernstein_model
    test_chebyshev_model
    test_chebyshev_model_contract
    test_chebyshev_function_contract
    test_bernstein_function_contract
    test_function_dispatch
    test_function_interface
    test_function_models
    test_symbolic_function
    test_function_names
    test_function_patch_operations
    test_projection
    test_domain_scaling
    test_polynomial_approximation
    test_independent_physical_derivative
    test_explicit_model_bounding
    test_normalized_model_sweeping
    test_function
    test_formula
    test_measurable_function
    test_multifunction
    test_procedure
    test_scaled_function_patch
    test_taylor_remainder_policy
    test_taylor_function
    test_taylor_model
)
foreach(TEST IN LISTS UNIT_TESTS)
    add_executable(${TEST} ${TEST}.cpp)
    target_link_libraries(${TEST} PRIVATE ariadne-function function ariadne-testing)
    add_test(NAME ${TEST} COMMAND $<TARGET_FILE:${TEST}> --concise)
    set_property(TEST ${TEST} PROPERTY LABELS "function")
    if(WIN32)
        set_tests_properties(${TEST} PROPERTIES
            ENVIRONMENT_MODIFICATION
                "PATH=path_list_prepend:$<TARGET_FILE_DIR:ariadne-function>"
        )
    endif()
endforeach()
add_custom_target(tests)
add_dependencies(tests ${UNIT_TESTS})

# Opt-in instantiation probes. They are intentionally excluded from the default
# build and from the tests target: unsupported model variants must not break CI.
foreach(variant IN ITEMS approximate upper_interval)
    foreach(precision IN ITEMS dp mp)
        foreach(shape IN ITEMS scalar vector)
            set(probe probe_taylor_patch_${variant}_${precision}_${shape})
            add_executable(${probe} EXCLUDE_FROM_ALL probe_taylor_patch_instantiation.cpp)
            target_link_libraries(${probe} PRIVATE ariadne-function function)
            if(variant STREQUAL "approximate")
                target_compile_definitions(${probe} PRIVATE ARIADNE_PATCH_PROBE_APPROXIMATE)
            endif()
            if(precision STREQUAL "mp")
                target_compile_definitions(${probe} PRIVATE ARIADNE_PATCH_PROBE_MP)
            endif()
            if(shape STREQUAL "vector")
                target_compile_definitions(${probe} PRIVATE ARIADNE_PATCH_PROBE_VECTOR)
            endif()
        endforeach()
    endforeach()
endforeach()
