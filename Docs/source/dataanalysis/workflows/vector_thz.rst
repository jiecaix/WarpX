.. _dataanalysis-vector-thz:

Vector THz radiation
====================

Use the ``TimeDomainRadiation`` reduced diagnostic to record the coherent electric field
radiated by selected species in a 3D explicit simulation. The ``vthz`` Python tools
convert the three signed field components into frequency spectra, polarization
ellipses and radiated energy over a collection aperture.

The examples below test the absolute field, polarization and contributions that cross
an observation window boundary. See :ref:`theory-time-domain-radiation` for the model
and :ref:`developers-time-domain-radiation` for implementation details and regression tests.

Run the single-electron examples
--------------------------------

Use a 3D executable built with double precision for both fields and particles.
The analysis requires NumPy 1.24 or later and the plots require Matplotlib 3.7 or later.
Run the commands from the repository root in the same shell, using a new output directory for each run.

.. code-block:: bash

   export PYTHONPATH="$PWD/Tools/PostProcessing${PYTHONPATH:+:$PYTHONPATH}"
   case_dir=Examples/Tests/time_domain_radiation
   python "$case_dir/run_cyclotron.py" build/bin/warpx.3d build/e2e --angular --tiles
   python "$case_dir/run_radial.py" build/bin/warpx.3d build/radial

Each driver saves the inputs, WarpX log and ``diags/reducedfiles/rad.txt`` in each case
directory and writes a summary to ``validation.json`` in its output directory.

Cyclotron emission and handedness
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first driver runs the following input and a second case with the magnetic field reversed.
The electron stays inside the simulation box. Disabling current deposition and grid field
gather isolates its response to the prescribed magnetic field.

.. literalinclude:: ../../../../Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_cyclotron_plus
   :language: text

For :math:`B_z=s B_0` with :math:`s=\pm 1` and :math:`B_0=35.902042585837` T,
the initial momentum :math:`p_x/(m_e c)=0.1` gives :math:`\gamma=\sqrt{1+0.1^2}`.
The cyclotron frequency is :math:`\omega/(2\pi)=eB_0/(2\pi\gamma m_e)=1` THz.
Along :math:`+z` the source and screen times coincide after subtracting the common delay :math:`R/c`.
At :math:`R=1` m the expected field is

.. math::

   \mathbf E(t)=E_0(-\sin\omega t,s\cos\omega t,0),\qquad
   E_0=\frac{e\omega(0.1/\gamma)}{4\pi\epsilon_0 cR}
      \simeq 3.003\,\mu\mathrm{V/m}.

With the Fourier kernel :math:`\exp(-2\pi i f t)` the two transverse amplitudes
satisfy :math:`A:B=i:s` at the fundamental. The expected :math:`S_3/S_0` is
:math:`-1` for a positive magnetic field and :math:`+1` for a negative field.

The step and bin width are both :math:`h=3.90625` fs. Each of the 1024 bins receives half
of two consecutive pushes, so the simulation takes 1025 steps. Dropping a segment that
crosses either window boundary would remove about half the corresponding edge field.
The driver compares every vector with the discrete Boris solution

.. math::

   \overline{\mathbf E}_j=E_0\frac{\sin\alpha}{\omega h}
   (-\sin\psi_j,s\cos\psi_j,0),\qquad
   \alpha=2\arctan(\omega h/2),\qquad
   \psi_j=(j+1)\alpha-2\arctan(\omega h/4).

The last term in :math:`\psi_j` accounts for the initial half push backwards.
The phase slope gives about 0.99995 THz, even though the nearest FFT bin is at 1 THz.
Inspect ``edge_error_over_E0`` and ``continuum_rms_over_E0`` in ``build/e2e/validation.json``
to distinguish agreement with the discrete orbit from convergence to the continuous one.

* ``plus`` and ``minus`` hold the two axial cases. With ``--angular``, ``plus_cone`` and
  ``minus_cone`` add nine polar angles up to 0.4 rad and 17 azimuths spanning a full turn.
  ``plus.npz`` and ``minus.npz`` then contain the cone spectra. Off-axis delays can move
  part of the signal outside this four-cycle window.
* ``--tiles`` adds four in-phase particles in separate grid boxes with weights 1, 2, 3 and 4.
  The last of five snapshots in ``cumulative`` gives ten times the single-electron field.
  The ``increments`` case selects :math:`x>0` and resets the accumulator after each output.
  Adding the five fields gives six times the single-electron field.

Radial polarization and window boundaries
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The second driver starts one electron at rest in a prescribed axial field
:math:`E_z^{\rm ext}=E_d\cos(\omega t)` with :math:`E_d=10^9` V/m and :math:`\omega/(2\pi)=1` THz.
The forward hemisphere has seven polar angles and 17 azimuths at a radius of 1 m.
At the equator, arrival time equals source time. With :math:`q=-e`,
:math:`u_z=qE_d\sin(\omega t)/(m_e c\omega)` and :math:`\beta_z=u_z/\sqrt{1+u_z^2}`,
the exact mean field in a bin with edges :math:`t_j,t_{j+1}` follows directly from the applied drive.

.. math::

   \overline E_{\theta,j}=-\overline E_{z,j}=
   \frac{q}{4\pi\epsilon_0 cR}
   \frac{\beta_z(t_{j+1})-\beta_z(t_j)}{t_{j+1}-t_j}.

.. figure:: radial.png
   :alt: Radial polarization axes across a hemisphere, equatorial Stokes parameters and an analytic waveform comparison.

   The short lines mark the measured linear polarization axes at 1 THz.
   The center is dark. The angular map uses coordinates :math:`\theta\cos\phi` and
   :math:`\theta\sin\phi`, so integrate energy using solid angles.

In the default ``transport`` frame the normalized Stokes vector is
:math:`(\cos 2\phi,\sin 2\phi,0)` away from the dark axis. The polarization axis
rotates once around the ring while the Stokes vector makes two turns.
The spatial and polarization modes have classical concurrence :math:`C=1` and Schmidt
number :math:`K=2` over this aperture. In the ``spherical`` frame the same field has only
a meridional component and gives :math:`C=0` and :math:`K=1`. Report the frame and aperture
alongside these quantities.

Both runs use the same 641 pushes and 15.625 fs bin width. The narrow window
covers 0.5 to 4.5 ps with 257 edges. The wide window covers 0 to 5 ps with 321 edges.
After dropping 32 bins from each end of the wide result, the driver compares the
Cartesian fields at matching physical times. The two FFT grids have different spacings.

Open ``build/radial/radial.png`` and ``build/radial/validation.json``.
The maximum difference over all bins, ``nested_max_error_over_peak``, should be less
than :math:`10^{-10}` of the narrow-window peak. The same comparison restricted to the
first and last bins gives ``nested_edge_error_over_peak``.
Agreement tests the clipping of individual segments. To recover contributions discarded by
an older executable, rerun the simulation with the corrected diagnostic. For a finite pulse, also measure
the energy in the added tails to determine whether the original window captured the signal.

Run a PICMI input
-----------------

Each text input in ``Examples/Tests/time_domain_radiation`` has a standalone Python
counterpart with the same name and the suffix ``_picmi.py``. Run each script in its own
directory so that a new simulation does not overwrite a previous ``rad.txt``.
Use the Python bindings built from this source tree with ``WarpX_PYTHON=ON`` and
``WarpX_DIMS=3``. See :ref:`developers-time-domain-radiation` for build and test commands.

For example, run the positive-field cyclotron case from the repository root.
The following commands use the default Linux build location for the Python modules.
Omit the ``build/lib/site-packages`` entry if the matching package is already installed.

.. code-block:: bash

   export PYTHONPATH="$PWD/build/lib/site-packages:$PWD/Tools/PostProcessing${PYTHONPATH:+:$PYTHONPATH}"
   cases="$PWD/Examples/Tests/time_domain_radiation"
   mkdir -p build/picmi-plus
   (
       cd build/picmi-plus
       python "$cases/inputs_test_3d_time_domain_radiation_cyclotron_plus_picmi.py"
       python "$cases/analysis_cyclotron.py" plus
   )

The script calls ``sim.step()`` through the Python bindings. To inspect the generated WarpX
parameters instead, replace this call with ``sim.write_input_file("inputs")``.
Writing an input file alone does not advance the particles. Run the exported file with
the matching WarpX executable in a separate directory to compare results.
Both front ends use the same C++ radiation kernel, units, columns and terminal plane.

.. literalinclude:: ../../../../Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_cyclotron_plus_picmi.py
   :language: python

To adapt the case, keep the following conventions in mind.

* ``picmi.ParticleListDistribution`` takes proper velocity in m/s.
  For the normalized x momentum 0.1 in the text input, pass
  ``ux=0.1 * picmi.constants.c``. The macroparticle weight is unchanged.
* ``species`` accepts one PICMI species, a species name, or a sequence of these.
  Register the species with ``sim.add_species``. The simulation resolves automatically
  assigned names before setting up the diagnostic. Use a single screen for a coherent sum.
* ``period`` maps to ``rad.intervals``. An integer interval can include an initial
  snapshot at simulation time zero. An explicit range such as ``"1025:1025"``
  selects the final step alone. Use ``precision=17`` to retain double-precision
  timestamps in the ASCII output.
* ``filter_random_fraction``, ``filter_unistride`` and ``filter_function`` map to
  ``filter.random_fraction``, ``filter.unistride`` and ``filter.function(t,x,y,z,ux,uy,uz)``.
  The filter sees normalized momentum. For example, pass ``filter_function="uz > u_cut"``
  and ``u_cut=0.5`` to the diagnostic to select forward particles above a threshold.
  Reducing the particle sample changes the coherent field.
* ``far_field_approx`` defaults to ``True``. The default ``reset_after_output=False``
  retains the accumulated field. Keep the same grid and use the appropriate read mode
  described below if several outputs share one file.

The basic example exercises a short screen with a negative start time.
The two cyclotron inputs test opposite signs of ``Bz``. The radial example supplies a
time-dependent electric field with ``picmi.AnalyticAppliedField``, and the undulator
example combines a spatially varying magnetic field with a particle filter.
The latter evaluates the undulator wavenumber in the WarpX parser, as in the text input.

Add a screen to an existing simulation
--------------------------------------

Merge the following fragment into your input, preserving other reduced diagnostic names.
It assumes an ``electron`` species, 25001 steps of 1 fs and a source near the origin.
Adapt the species list, time range and final output iteration to the run.
One screen can add contributions from several species coherently.

.. literalinclude:: ../../../../Examples/Tests/time_domain_radiation/rad_20ps.in
   :language: text

* ``time_min`` and ``time_max`` are arrival times in seconds after subtracting :math:`R/c`.
  Include the geometric delays of the entire source and extra steps on both sides of the pulse.
  ``n_time`` counts edges. Here 2001 edges yield 2000 bins of 10 fs, a frequency
  spacing of 0.05 THz and a Nyquist frequency of 50 THz. A 5 THz sinusoid is attenuated
  by a factor of about 0.9959 by bin averaging. A high-frequency driver can still alias
  into the THz band. Refine the particle step and screen spacing independently.
* The polar angle starts at :math:`+z` and the azimuth increases from :math:`+x` towards :math:`+y`.
  Both angles use radians. Use increasing grids including both endpoints.
  A single sample uses the lower limit. Set ``radius`` in metres and retain
  ``far_field_approx = 1`` for the far-field energy analysis.
* For absolute calibration use fixed-charge species and continuous trajectories in the
  laboratory frame. The default filters retain all particles. The optional
  ``filter.function(t,x,y,z,ux,uy,uz)`` selects the post-push state.
  Subsampling changes the coherent sum without adjusting particle weights.

Read the output
---------------

Each output contains ``n_time * n_theta * n_phi`` rows with azimuth varying fastest.
The nine columns give the zero-based step, simulation time (s), edge index,
screen time (s), polar angle (rad), azimuth (rad), and three Cartesian electric
field components (V/m). Time labels mark left edges. The reader checks that
the final plane is zero, removes it and returns the bin means at their centers.
Pass the writer dimensions to ``--shape`` to detect truncated files.
Supply the original ``--radius`` because the text file omits it.

.. list-table:: Choose the read mode for a single uninterrupted run.
   :header-rows: 1

   * - Output history
     - Option
     - Field used for analysis
   * - One complete output
     - ``--mode single`` (default)
     - The only snapshot
   * - Multiple outputs, ``reset_after_output = 0``
     - ``--mode cumulative``
     - The last snapshot
   * - Multiple outputs, ``reset_after_output = 1``
     - ``--mode increments``
     - Sum of all increments on the same arrival-time grid

The diagnostic accumulates every explicit full push. Include the final push in the
output schedule. Check that every source interval is represented exactly once
before combining increments, particularly across restarts.

Analyze a frequency band
------------------------

The following commands use the positive-field cone from the first example.

.. code-block:: bash

   python -m vthz build/e2e/plus_cone/diags/reducedfiles/rad.txt \
       --shape 1025 9 17 --radius 1 --band-thz 0 5 --keep-time -o build/screen.npz
   python -m vthz.plot build/screen.npz --thz 1 -o build/screen.png

For the 20 ps fragment, use the corresponding dimensions and output path.

.. code-block:: bash

   python -m vthz diags/reducedfiles/rad.txt --shape 2001 17 33 --radius 1 \
       --frame transport --window rect --band-thz 0.1 5 --block 64 -o build/field.npz

``--block`` limits the number of directions per FFT batch. ``--keep-time`` saves
``t_s`` and ``E_V_per_m`` in addition to the spectra. The reader requires at least
three edges. Use at least four edges for an oscillating polarization bin and at
least five edges with ``--window hann``. The Hann window changes the measured energy.

The spectral arrays are indexed by ``f_Hz``, ``theta_rad`` and ``phi_rad``.
The complex transverse amplitudes ``A`` and ``B`` have units of V s/m.
The following example reads the axial handedness and computes the energy in the saved band.

.. code-block:: python

   import numpy as np

   with np.load("build/screen.npz", allow_pickle=False) as data:
       k = int(np.argmin(abs(data["f_Hz"] - 1e12)))
       index = (k, 0, 0)
       assert data["valid"][index]
       print("S3/S0", data["S3"][index] / data["S0"][index])
       print("J/sr on axis", data["dW_dOmega_band"][0, 0])
       print("J in aperture", data["df_Hz"] * data["dW_df"].sum())

Use the following checks when interpreting a spectrum.

* ``valid`` excludes DC, the Nyquist bin for an even number of samples and dark points.
  ``--floor`` sets a relative power threshold against the peak over the full spectrum
  (default ``1e-12``). Use ``valid`` for normalized Stokes values and ellipticity
  ``chi_rad``, ``phase_valid`` for ``phase_rad`` when both components are resolved,
  and ``psi_valid`` for the major-axis orientation ``psi_rad`` away from circular polarization.
* ``dW_df_dOmega`` is in J/(Hz sr). A single direction or angular cut gives
  directional spectra only. Aperture integrals and mode statistics are then undefined
  and returned as ``NaN``. The validity masks leave the raw spectra and energies intact.
* ``parseval_rel`` compares the full spectral and time-domain energies.
  ``radial_fraction`` measures longitudinal leakage along the propagation direction.
  ``edge_peak_ratio`` compares the largest field magnitude in either edge bin with the
  global peak. It can be large for the periodic examples even with correct deposition.

The same analysis is available from Python. Supply frequencies in Hz and an array
of real fields with shape ``(time, theta, phi, 3)``.

.. code-block:: python

   from vthz import analyze, read_screen

   screen = read_screen("build/e2e/plus_cone/diags/reducedfiles/rad.txt",
                        shape=(1025, 9, 17))
   spectra = analyze(screen.t, screen.theta, screen.phi, screen.E, radius=1.0,
                     fmin=0.1e12, fmax=5e12, frame="transport")

Compare opposite magnetic fields
--------------------------------

Use runs with identical geometry, time origin, driver phase, particle loading,
observation grid and analysis options. The following command reproduces the driver's parity analysis.

.. code-block:: bash

   python -m vthz.reversal build/e2e/plus.npz build/e2e/minus.npz -o build/parity.npz

For :math:`\mathbf U=(A,B)^T`, the even and odd fields are
:math:`\mathbf U_e=(\mathbf U_++\mathbf U_-)/2` and
:math:`\mathbf U_o=(\mathbf U_+-\mathbf U_-)/2`.
``odd_fraction`` is the fraction of their combined power in the odd field.
``intensity_contrast`` gives :math:`(S_{0+}-S_{0-})/(S_{0+}+S_{0-})`.
``normalized_S3_odd`` takes the half-difference of the two normalized Stokes values.
In the cyclotron example it approaches :math:`-1` on axis at 1 THz.

A relative time shift alone can generate an odd field. In a magnetized plasma study,
include a zero-field control and check convergence with grid size, particle count at fixed
charge, observation window and angular spacing. Compare the complex outgoing field with
an independent measurement of tangential electric and magnetic fields outside the plasma.
The particle diagnostic estimates free-space radiation from the selected charges.
An incident wave, material propagation or scattering can change the measured total field.

Measure differential group delay
--------------------------------

For transmission studies, use the total transmitted field and a vacuum reference
projected onto the same two polarization channels. If the medium couples these
channels, identify and track its eigenpolarizations before interpreting a modal delay.
The following function accepts uniform sample times in seconds and two real arrays
of shape ``(N, 2)``. It uses the on-axis basis for a plane probe. Only spectral phase
and its derivative are meaningful here as propagation measurements.

.. code-block:: python

   import numpy as np
   from vthz import analyze
   from vthz.delay import relative_delay

   def probe_delay(t, transmitted, reference):
       def spectrum(xy):
           field = np.zeros((len(t), 1, 1, 3))
           field[:, 0, 0, :2] = xy
           return analyze(t, [0.0], [0.0], field, radius=1.0,
                          fmin=0.1e12, fmax=5e12)

       return relative_delay(spectrum(transmitted), spectrum(reference))

   # Delay channel B of a broadband reference pulse by 75 samples of 2 fs each.
   t = (np.arange(1024) - 512) * 2e-15
   pulse = np.exp(-0.5 * (t / 22e-15) ** 2)
   reference = np.column_stack((pulse, 0.7 * pulse))
   transmitted = reference.copy()
   transmitted[:, 1] = np.roll(reference[:, 1], 75)
   result = probe_delay(t, transmitted, reference)
   delay = result["delay_B_minus_A_s"][result["delay_valid"]]
   np.testing.assert_allclose(np.median(delay), 150e-15, rtol=1e-9)

For two matching spectral files use the command-line interface.

.. code-block:: bash

   python -m vthz.delay transmitted.npz reference.npz -o build/delay.npz

``retardance_rad`` gives the relative phase :math:`\delta=\arg(A^*B)_{\rm signal}
-\arg(A^*B)_{\rm reference}` wrapped to one turn.
``delay_B_minus_A_s`` gives :math:`-(2\pi)^{-1}d\delta/df`, positive when channel B arrives later.
Apply ``delay_valid`` to exclude endpoints, weak channels and phase increments near :math:`\pi`.
The centered derivative requires three consecutive valid frequencies and a smooth spectrum.
Verify that the true phase change between adjacent frequencies is below :math:`\pi` by
extending the measured duration. Avoid estimating a delay at a spectral zero or from a single line.
