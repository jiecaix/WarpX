.. _developers-diagnostics:

Diagnostics
===========

Regular Diagnostics (plotfiles)
-------------------------------

.. note::

   Section empty!

Back-Transformed Diagnostics
----------------------------

.. note::

   Section empty!


.. _developers-time-domain-radiation:

Time-domain radiation
---------------------

The ``TimeDomainRadiation`` reduced diagnostic needs both ends of each particle trajectory segment.
It accumulates fields during the particle push, even on steps without diagnostic output.
See :ref:`theory-time-domain-radiation` for the radiation model and :ref:`dataanalysis-vector-thz`
for the Python reader and polarization analysis.

Particle push and screen ownership
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``TimeDomainRadiation`` in ``Source/Diagnostics`` owns one observer grid per MPI rank.
  It reads the diagnostic parameters, prepares the filter parser and angular tables, and
  passes a non-owning ``TimeDomainRadiationDeviceData`` view to the kernels.
  Keep screen allocation and particle history storage conditional on enabling the diagnostic.
* ``PhysicalParticleContainer::PushPX`` saves the initial position and momentum for the selected species.
  After each explicit full push, ``AccumulateTimeDomainRadiation`` processes the corresponding
  particle range exactly once. Preserve the offsets when a tile is split into separate gather ranges.
  Both the filtered and unfiltered paths pass signed macroparticle charge :math:`q w` and momentum
  normalized by :math:`m c`. The filter acts on the final state. Subsampling does not rescale weights.
* ``accumulate_particle`` in ``TimeDomainRadiation_K.H`` receives the end time :math:`t^{n+1}`.
  The positions are at integer steps while the momenta span
  :math:`n-1/2` to :math:`n+1/2`. The kernel reconstructs positions at these half steps before computing
  arrival times. The resulting positions and velocities are synchronous at each endpoint.
  ``accumulate_segment`` uses these pairs for the radiation calculation and angular loop.
  A half-step timing error can preserve the spectral peak while changing the absolute phase.

The reconstruction assumes a continuous trajectory, constant time step and fixed species charge.
Before extending it to variable steps, particle creation, periodic crossings or changes of refinement
level, check that consecutive segments share an endpoint in the same frame.
The charge passed to the kernel does not account for a particle's ionization level.

Deposition and output
~~~~~~~~~~~~~~~~~~~~~

``deposit_segment`` clips the arrival interval to the screen bounds before computing a bin index.
Each bin receives the signed field vector multiplied by its overlap duration in observer time.
For example, a constant field spanning two bins and half of a third contributes two full
bin integrals and one half integral, even when the remainder falls outside the screen.
Splitting a constant segment must preserve the field integral in every bin.
The constructor checks that successive edge times are distinct in the selected precision.
The last edge uses the specified upper limit for both clipping and output.
The overlap already accounts for the change from emission time to observer time.

* For ``N = n_time * n_theta * n_phi``, the offset of component ``c`` is
  ``c*N + (it*n_theta + ith)*n_phi + iph``. The reduction count ``3*N`` must fit in an ``int``.
  Each double-precision field buffer occupies ``24*N`` bytes. Budget for both the accumulator
  and its host copy, plus the particle history and filter scratch space.
* Every selected particle visits every angular direction. Several tiles can update the same bin.
  Keep ``amrex::HostDevice::Atomic::Add`` for OpenMP and GPU execution and preserve the lifetime
  of asynchronous selection buffers until their last kernel has finished.
* ``TimeDomainRadiationDiag::ComputeDiags`` checks the output interval at ``step+1``.
  ``AddToHostVector`` copies the integrals to the host, sums them across MPI ranks and divides by
  the bin width once. With ``reset_after_output = 1``, the accumulator is then cleared.
  Sum the resulting field increments on the same observer grid before computing spectra.
  With cumulative output, use the last complete snapshot. Checkpoint continuity of the
  accumulator is not guaranteed.
* ``WriteToFile`` writes the zero-based step, simulation time, time index, observer time,
  angles and three Cartesian field components. The first ``n_time - 1`` planes give bin means
  at their left-edge labels. The last plane is zero and records the right edge.
  Keep the reader in ``Tools/PostProcessing/vthz`` consistent with this format.
  It discards the last plane and assigns the means to bin centers.

Regression tests
~~~~~~~~~~~~~~~~

Build with double precision for fields and particles to enable all five tests in
``Examples/Tests/time_domain_radiation``. The following example uses OpenMP and a single
process. It assumes a C++ compiler, CMake, a Python interpreter with NumPy and Matplotlib,
and an MPI launcher for CTest. Use the same Python environment at configure time and test time.

.. code-block:: bash

   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
       -DWarpX_DIMS=3 -DWarpX_COMPUTE=OMP -DWarpX_MPI=OFF \
       -DWarpX_PRECISION=DOUBLE -DWarpX_PARTICLE_PRECISION=DOUBLE \
       -DWarpX_EB=OFF -DWarpX_OPENPMD=OFF -DWarpX_QED=OFF \
       -DWarpX_PYTHON=OFF -DWarpX_FFT=OFF -DBUILD_TESTING=ON \
       -DMPIEXEC_EXECUTABLE="$(command -v mpiexec)" -DMPIEXEC_NUMPROC_FLAG=-n
   cmake --build build --parallel 6
   OMP_NUM_THREADS=1 ctest --test-dir build -R '^test_3d_time_domain_radiation' --output-on-failure

For an existing AMReX source tree add ``-DWarpX_amrex_src=/path/to/amrex`` at configure time.
The single-process drivers in :ref:`dataanalysis-vector-thz` can also run directly without a launcher.

The basic and undulator cases check for finite, nonzero output and a zero final plane.
The other cases use the local analysis scripts and import ``vthz`` through the test environment.

* ``analysis_cyclotron.py`` compares both signs of the axial magnetic field with discrete Boris
  motion. Covering 1024 bins requires 1025 pushes because the first and last segments contribute
  half steps. Relative to the reference amplitude, the maximum discrete error must stay below
  :math:`2 \times 10^{-7}` and the continuum RMS error below :math:`1.5 \times 10^{-3}`.
  For observation along :math:`+z` the expected :math:`S_3/S_0` is :math:`-1` for positive :math:`B_z` and
  :math:`+1` for negative :math:`B_z` under the Fourier convention used by ``vthz``.
* ``analysis_radial.py`` checks the dark axis, the equatorial field averaged over each bin
  (maximum error below :math:`10^{-3}` of the peak) and a total solid angle of :math:`2\pi`.
  Away from the axis the normalized Stokes vector must follow
  :math:`(\cos 2\phi, \sin 2\phi, 0)`.

For a separate window-boundary check, repeat the radial case with 321 edges from 0 to 5 ps.
Keep the trajectory and bin width fixed. Remove 32 bins at each end of the wider result and
compare all field vectors with the original 0.5 to 4.5 ps run, including both boundary bins.
In double precision the maximum norm of the difference should be below :math:`10^{-10}` of the peak field.

When changing parallel accumulation, compare one tile with multiple tiles and MPI ranks.
For example, place four in-phase particles of weights 1, 2, 3 and 4 at equal projected positions
along the observation direction. The field should be ten times the unit-weight result.
Select only weights 2 and 4 and verify that the sum of incremental outputs yields six times that
result. Scale the error by the global peak field to avoid division by zero in dark bins.

PICMI interface and paired tests
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``TimeDomainRadiation`` branch of ``pywarpx.picmi.ReducedDiagnostic`` translates
the screen parameters into the existing reduced diagnostic input group.
``_handle_time_domain_radiation`` stores species references until the simulation
assigns names. It also maps Python filter keywords to the dotted WarpX keys.
Only constants referenced by the filter expression enter ``my_constants``.
The normal expression handling resolves name collisions with other inputs.
No Python callback is required during particle pushes.

To run both front ends, enable the executable and bindings in the same double-precision
3D build. Starting from the OpenMP configuration above, install the Python dependencies
in the active environment before configuring the build.

.. code-block:: bash

   python -m pip install -r requirements.txt matplotlib
   cmake -S . -B build -DWarpX_APP=ON -DWarpX_PYTHON=ON \
       -DPython_EXECUTABLE="$(command -v python)"
   cmake --build build --parallel 4
   ctest --test-dir build -R '^test_3d_time_domain_radiation' --output-on-failure

The five Python inputs call ``sim.step()`` directly. Each runs the same physics
analysis as the corresponding text input. In a combined build, ``analysis_picmi.py``
also runs as the ``.checksum`` step for each pair. It compares all snapshots in
writer order, including the initial output when present and the terminal planes.
The first six columns must match exactly. The largest absolute error across the
three signed field components must not exceed :math:`10^{-12}` times the largest
absolute reference component in double precision, or :math:`10^{-5}` in single
or mixed precision. This normalization remains defined on dark directions.

The complete double-precision suite contains ten runs, ten physics analyses
and five comparisons. Selecting only the comparison steps also schedules their
prerequisites through CTest fixtures, which keep the output directories until
the comparisons finish. With just one front end enabled, its simulations and
physics analyses run independently. The two cyclotron cases and the radial case
require double precision for fields and particles.

.. code-block:: bash

   ctest --test-dir build -R '^test_3d_time_domain_radiation.*_picmi\.checksum$' -V

For a failed comparison, check the proper velocity units, boundary conditions,
particle shape and interval expression first. Inspect the values of analytic field
constants in ``warpx_used_inputs`` if the phase differs. Export a PICMI simulation
with ``sim.write_input_file("inputs")`` to isolate input translation from execution.

Analytic kernel tests
~~~~~~~~~~~~~~~~~~~~~

The optional ``check_time_domain_radiation`` target uses the 3D double-precision CPU
configuration above. It builds a test module from ``bench/bridge.cpp`` with WarpX headers
and the configured AMReX dependency. The module is excluded from the default build.
It exposes the same deposition routines to Python for exact orbits, signed charges and
randomized intervals without running a field solver.

.. code-block:: bash

   cmake --build build --target check_time_domain_radiation

The target sets ``WARPX_TDR_LIBRARY`` to the compiled module and runs the tests in
``Examples/Tests/time_domain_radiation``. For a detailed convergence report on Linux with
a single-configuration generator, run the following commands from the repository root.

.. code-block:: bash

   case_dir=Examples/Tests/time_domain_radiation
   export PYTHONPATH="$PWD/Tools/PostProcessing:$PWD/$case_dir${PYTHONPATH:+:$PYTHONPATH}"
   export WARPX_TDR_LIBRARY="$PWD/build/$case_dir/libtime_domain_radiation_cpu.so"
   (
       cd "build/$case_dir"
       python -m bench.run
       python -m bench.boris > results/boris.json
       python -m vthz results/rad_demo.txt --shape 257 3 9 --radius 1 \
           --keep-time --band-thz 0 5 -o results/demo.npz
       python -m bench.figures
   )

* ``results/bench.json`` reports the largest absolute error over 1000 random
  interval intersections. To diagnose an edge failure, first inspect the per-bin
  contributions of a segment crossing both ends of the window. Check the zero final
  plane separately.
* The off-axis test holds the observer grid fixed while refining the source trajectory.
  The full-sphere test refines both grids and compares the integrated energy with the
  analytic orbit. The two tests probe different sources of discretization error.
* ``bench.boris`` replays a magnetic orbit and tests whether the analysis detects
  deliberately damaged fields. For an optional comparison with the old implementation
  that discarded crossing segments, set ``WARPX_TDR_BASELINE`` to a compatible
  test library exposing ``segment`` and ``track``. Normal tests need no historical checkout.
* When changing the output layout, update ``vthz/io.py`` and ``test_io.py`` together.
  For new polarization quantities, use known fields in ``test_optics.py`` and specify
  the basis, units, Fourier sign and masks for undefined values.

Parallel checks
~~~~~~~~~~~~~~~

To check the MPI reduction, first run the cyclotron example with ``--tiles``.
Use a separate build configured with ``-DWarpX_MPI=ON`` for the two-rank runs.
From the repository root, repeat both output modes in fresh directories.

.. code-block:: bash

   export PYTHONPATH="$PWD/Tools/PostProcessing${PYTHONPATH:+:$PYTHONPATH}"
   export OMP_NUM_THREADS=1
   exe="$PWD/build-mpi/bin/warpx.3d"
   for mode in cumulative increments; do
       input="$PWD/build/e2e/$mode/inputs"
       mkdir "build/mpi-$mode" || exit 1
       (cd "build/mpi-$mode" && mpiexec -n 2 "$exe" "$input" >run.log 2>&1) || exit 1
   done

Compare the saved fields and output steps. Parallel sums can differ by roundoff.

.. code-block:: python

   import numpy as np
   from vthz import read_screen

   for mode in ("cumulative", "increments"):
       def load(directory):
           return read_screen(directory + "/diags/reducedfiles/rad.txt",
                              mode=mode, shape=(1025, 1, 1))

       serial = load("build/e2e/" + mode)
       parallel = load("build/mpi-" + mode)
       assert serial.steps == parallel.steps == (204, 409, 614, 819, 1024)
       error = np.max(abs(serial.E - parallel.E)) / np.max(abs(serial.E))
       assert error < 1e-12

The four-particle input checks accumulation and selection. Use a larger workload to measure scaling.
For a V100 build, first confirm that ``nvcc --list-gpu-code`` includes ``sm_70``.
Use a separate build directory with ``-DWarpX_COMPUTE=CUDA -DCMAKE_CUDA_ARCHITECTURES=70``
and double precision. Run the same CTest cases and compare the GPU outputs with the CPU
reference, including the filtered incremental case. The CPU test module exercises only host code.
