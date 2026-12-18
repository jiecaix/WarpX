# Add tests (alphabetical order) ##############################################
#

# A bindings-only build still runs each PICMI case and its physics checks.
# In a combined build, compare every diagnostic row with the executable.
set(_tdr_checksum OFF)
if(WarpX_APP)
    set(_tdr_checksum "analysis_picmi.py")
    if(WarpX_PRECISION STREQUAL "SINGLE" OR WarpX_PARTICLE_PRECISION STREQUAL "SINGLE")
        string(APPEND _tdr_checksum " --single")
    endif()
endif()

add_warpx_test(
    test_3d_time_domain_radiation  # name
    3  # dims
    1  # nprocs
    inputs_test_3d_time_domain_radiation  # inputs
    "analysis_time_domain_radiation.py"  # analysis
    OFF  # checksum
    OFF  # dependency
)

add_warpx_test(
    test_3d_time_domain_radiation_picmi  # name
    3  # dims
    1  # nprocs
    inputs_test_3d_time_domain_radiation_picmi.py  # inputs
    "analysis_time_domain_radiation.py"  # analysis
    "${_tdr_checksum}"  # checksum
    OFF  # dependency
)

# The discrete Boris reference resolves a half-step phase shift and the
# contribution from half of each edge step, using double precision throughout.
if(WarpX_PRECISION STREQUAL "DOUBLE" AND WarpX_PARTICLE_PRECISION STREQUAL "DOUBLE")
    add_warpx_test(
        test_3d_time_domain_radiation_cyclotron_minus  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_cyclotron_minus  # inputs
        "analysis_cyclotron.py minus"  # analysis
        OFF  # checksum
        OFF  # dependency
    )

    add_warpx_test(
        test_3d_time_domain_radiation_cyclotron_minus_picmi  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_cyclotron_minus_picmi.py  # inputs
        "analysis_cyclotron.py minus"  # analysis
        "${_tdr_checksum}"  # checksum
        OFF  # dependency
    )

    add_warpx_test(
        test_3d_time_domain_radiation_cyclotron_plus  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_cyclotron_plus  # inputs
        "analysis_cyclotron.py plus"  # analysis
        OFF  # checksum
        OFF  # dependency
    )

    add_warpx_test(
        test_3d_time_domain_radiation_cyclotron_plus_picmi  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_cyclotron_plus_picmi.py  # inputs
        "analysis_cyclotron.py plus"  # analysis
        "${_tdr_checksum}"  # checksum
        OFF  # dependency
    )

    # Absolute equatorial field, dark axis and angular Stokes winding.
    add_warpx_test(
        test_3d_time_domain_radiation_radial  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_radial  # inputs
        "analysis_radial.py"  # analysis
        OFF  # checksum
        OFF  # dependency
    )

    add_warpx_test(
        test_3d_time_domain_radiation_radial_picmi  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_radial_picmi.py  # inputs
        "analysis_radial.py"  # analysis
        "${_tdr_checksum}"  # checksum
        OFF  # dependency
    )
endif()

add_warpx_test(
    test_3d_time_domain_radiation_undulator  # name
    3  # dims
    1  # nprocs
    inputs_test_3d_time_domain_radiation_undulator  # inputs
    "analysis_time_domain_radiation.py"  # analysis
    OFF  # checksum
    OFF  # dependency
)

add_warpx_test(
    test_3d_time_domain_radiation_undulator_picmi  # name
    3  # dims
    1  # nprocs
    inputs_test_3d_time_domain_radiation_undulator_picmi.py  # inputs
    "analysis_time_domain_radiation.py"  # analysis
    "${_tdr_checksum}"  # checksum
    OFF  # dependency
)

# A CTest filter such as -R _picmi must regenerate the matching reference.
# Keep both output directories until the comparison finishes, including in CI.
foreach(_case IN ITEMS
    test_3d_time_domain_radiation
    test_3d_time_domain_radiation_cyclotron_minus
    test_3d_time_domain_radiation_cyclotron_plus
    test_3d_time_domain_radiation_radial
    test_3d_time_domain_radiation_undulator
)
    if(TEST ${_case}_picmi.checksum)
        set_tests_properties(
            ${_case}.run ${_case}.analysis ${_case}_picmi.run ${_case}_picmi.analysis
            PROPERTIES FIXTURES_SETUP ${_case}_outputs
        )
        set_tests_properties(${_case}_picmi.checksum
            PROPERTIES FIXTURES_REQUIRED ${_case}_outputs
        )
        if(WarpX_TEST_CLEANUP)
            set_tests_properties(${_case}.cleanup ${_case}_picmi.cleanup
                PROPERTIES FIXTURES_CLEANUP ${_case}_outputs
            )
        endif()
    endif()
endforeach()

# Optional analytic checks on CPU. Build with the same AMReX and physical
# constants as WarpX. The module is excluded from normal builds and installs.
if(TARGET app_3d AND WarpX_PRECISION STREQUAL "DOUBLE" AND
   (WarpX_COMPUTE STREQUAL "OMP" OR WarpX_COMPUTE STREQUAL "NOACC"))
    if(NOT Python_EXECUTABLE)
        find_package(Python COMPONENTS Interpreter REQUIRED)
    endif()
    add_library(time_domain_radiation_cpu MODULE EXCLUDE_FROM_ALL bench/bridge.cpp)
    target_link_libraries(time_domain_radiation_cpu PRIVATE WarpX::thirdparty::amrex_3d)
    target_include_directories(time_domain_radiation_cpu PRIVATE "${WarpX_SOURCE_DIR}/Source")
    set_target_properties(time_domain_radiation_cpu PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        WINDOWS_EXPORT_ALL_SYMBOLS ON
    )
    add_custom_target(check_time_domain_radiation
        COMMAND ${CMAKE_COMMAND} -E env
            "PYTHONPATH=${WarpX_SOURCE_DIR}/Tools/PostProcessing"
            "WARPX_TDR_LIBRARY=$<TARGET_FILE:time_domain_radiation_cpu>"
            "${Python_EXECUTABLE}" -m unittest discover -s "${CMAKE_CURRENT_SOURCE_DIR}" -v
        DEPENDS time_domain_radiation_cpu
        VERBATIM
    )
endif()
