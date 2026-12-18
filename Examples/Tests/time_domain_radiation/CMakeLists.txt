# Add tests (alphabetical order) ##############################################
#

add_warpx_test(
    test_3d_time_domain_radiation  # name
    3  # dims
    1  # nprocs
    inputs_test_3d_time_domain_radiation  # inputs
    "analysis_time_domain_radiation.py"  # analysis
    OFF  # checksum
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
        test_3d_time_domain_radiation_cyclotron_plus  # name
        3  # dims
        1  # nprocs
        inputs_test_3d_time_domain_radiation_cyclotron_plus  # inputs
        "analysis_cyclotron.py plus"  # analysis
        OFF  # checksum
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
