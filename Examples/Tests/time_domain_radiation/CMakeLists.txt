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
