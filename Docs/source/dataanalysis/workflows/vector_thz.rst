.. _dataanalysis-vector-thz:

Vector THz radiation
====================

Use the ``TimeDomainRadiation`` reduced diagnostic to record the coherent
electric radiation field of selected species in an explicit, 3D simulation.
The solver accumulates signed contributions during full particle pushes.
Frequency selection, polarization and aperture integration happen after the run.
For quantitative work use double precision, fixed charges, constant time steps
and continuous particle trajectories in the laboratory frame.

A complete single-electron example
----------------------------------

The following test isolates the radiation of an electron in a prescribed magnetic
field. It runs 1025 steps and records four cycles in 1024 time bins on the positive
:math:`z` axis. The electron stays inside the domain throughout the test.

.. literalinclude:: ../../../../Examples/Tests/time_domain_radiation/inputs_test_3d_time_domain_radiation_cyclotron_plus
   :language: text

From the repository root, with a double-precision 3D executable in ``build/bin``,
run the two field polarities and optionally two screens with angular resolution.
The output directory must be new.

.. code-block:: bash

   cd Tools/VectorTHz
   python -m pip install -r requirements.txt
   python -m examples.cyclotron.run ../../build/bin/warpx.3d results/e2e --angular
   python -m vthz results/e2e/plus_cone/diags/reducedfiles/rad.txt \
       --shape 1025 9 17 --radius 1 --band-thz 0 5 --keep-time -o results/screen.npz
   python -m vthz.plot results/screen.npz --thz 1 -o results/screen.png

Read ``results/e2e/validation.json`` to check the discrete Boris trajectory, the first
and last bins, the phase and the absolute field scale. The on-axis FFT peak is at
1 THz. With the Fourier convention below, positive and negative magnetic fields
give :math:`S_3/S_0` near -1 and +1 respectively. The additional ``--tiles`` option
checks four weighted particles, particle selection and repeated output.

Check a radially polarized field
--------------------------------

With the same executable, run the axial oscillator from ``Tools/VectorTHz``:

.. code-block:: bash

   python -m examples.radial ../../build/bin/warpx.3d results/radial

The oscillator radiates a meridional field over the forward hemisphere.
In the transported basis the normalized Stokes vector at 1 THz is
:math:`(\cos(2\phi),\sin(2\phi),0)` off the dark axis.
Inspect ``results/radial/radial.png`` for the measured polarization axes
and a comparison with the analytic equatorial waveform.

The driver runs two screens over 0.5 to 4.5 ps and 0 to 5 ps at the same
15.625 fs bin width. It matches the overlapping time bins before comparing
the Cartesian vector fields. In ``validation.json`` the quantity
``nested_edge_error_over_peak`` compares the narrow screen's first and last
bins with the corresponding interior bins of the wide screen. A small
difference validates numerical clipping. For a finite pulse, also check
the energy outside the original window before deciding it was long enough.

Time, geometry and units
------------------------

For direction :math:`\mathbf n=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)`,
the screen time omits the common vacuum delay :math:`R/c`.
The radiation term of a macroparticle with charge :math:`wq` in the far field is

.. math::

   u=t-\mathbf n\cdot\mathbf x/c,\qquad
   \mathbf E=\frac{wq}{4\pi\epsilon_0 cR}
   \frac{\mathbf n\times[(\mathbf n-\boldsymbol\beta)\times\dot{\boldsymbol\beta}]}
        {(1-\mathbf n\cdot\boldsymbol\beta)^3}.

The explicit leapfrog update provides momenta half a step before and after the
position time. The diagnostic aligns the two arrival times with those momenta.
Each field estimate contributes to every bin it overlaps. For bin edges
:math:`u_j` and segment endpoints :math:`a,b`, the weight before division by
the bin width is :math:`\max(0,\min(b,u_{j+1})-\max(a,u_j))`.
A segment crossing either end of the screen retains its in-window part.
Allow enough time before and after the signal to cover the delays of the entire source.

* ``n_time`` counts edges, including both limits. The width is
  :math:`(\mathrm{time\_max}-\mathrm{time\_min})/(\mathrm{n\_time}-1)`.
  Angular grids include both limits, with a singleton at the lower limit.
* The default ``far_field_approx = 1`` is required for the far-field energy analysis.
  Setting it to zero uses finite distances for the acceleration field only.
  The velocity field and material propagation are absent.
* The default ``filter.random_fraction = 1`` and ``filter.unistride = 1``
  keep all particles. Optional ``filter.function(t,x,y,z,ux,uy,uz)`` selects
  particles using post-push coordinates. Sampling does not rescale the charge.
  Filtering can change both the amplitude and the phase of the coherent sum.

Read the output
---------------

The default ``diags/reducedfiles/rad.txt`` has nine columns in this order:
zero-based step, simulation time (s), edge index, screen time (s), polar angle
(rad), azimuth (rad), and Cartesian electric field components (V/m).
Azimuth varies fastest. The final plane marks the upper edge and must be zero.
Use bin centers and discard that plane before the Fourier transform.
The radius is absent from the file. Supply the same value in metres to ``--radius``.

For one output use ``--mode single``. If several outputs share this file,
use ``--mode cumulative`` with ``reset_after_output = 0`` to read the last snapshot.
With ``reset_after_output = 1``, include all disjoint source-step intervals and use
``--mode increments`` to sum the fields on the same screen before computing spectra.
Include the last push in the output schedule. Do not concatenate the time axes.

For transverse Fourier amplitudes :math:`A,B` in V s/m with kernel
:math:`\exp(-2\pi i f u)`, the tool uses :math:`S_3=2\,\mathrm{Im}(A^*B)` and
:math:`S_0=|A|^2+|B|^2`. The one-sided energy density is
:math:`\epsilon_0 c R^2 g_k S_0` in J/(Hz sr), with :math:`g_k=2` except at DC
and the Nyquist bin of an even-length transform. Use the validity masks at dark
points. A single direction gives energy per steradian only.
The ``Tools/VectorTHz`` guide in the source tree describes the transported basis,
ellipticity, magnetic-field reversal and independent analytic tests.
