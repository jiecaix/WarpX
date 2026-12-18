.. _theory-time-domain-radiation:

Time-domain radiation
=====================

The ``TimeDomainRadiation`` diagnostic reconstructs the electric field radiated by selected particle trajectories in vacuum.
Summing signed fields preserves interference and the relative phase of the two transverse components.
This allows a single simulation to predict the waveform, spectrum and polarization across a terahertz (THz) collection aperture.
See :ref:`dataanalysis-vector-thz` for the analysis workflow and :ref:`developers-time-domain-radiation` for implementation details.

From source time to arrival time
--------------------------------

Consider an observer at :math:`R\mathbf n`, with :math:`\mathbf n=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)`.
For a particle at :math:`\mathbf x(t)`, subtract the common propagation time :math:`R/c` from the arrival time.
In the far field,

.. math::

   u(t) = t + \frac{|R\mathbf n-\mathbf x(t)|-R}{c}
   \simeq t-\frac{\mathbf n\cdot\mathbf x(t)}{c},
   \qquad \frac{du}{dt} = 1-\mathbf n\cdot\boldsymbol\beta \equiv \kappa > 0.

Here :math:`\boldsymbol\beta=\mathbf v/c=\mathbf p/(mc\gamma)`, where :math:`\gamma=\sqrt{1+|\mathbf p/(mc)|^2}`.
WarpX stores momentum per unit mass, so dividing the stored value by :math:`c` gives :math:`\gamma\boldsymbol\beta`.
For signed species charge :math:`q` and macroparticle weight :math:`w`, the radiation term of the
`Lienard-Wiechert field <https://galileoandeinstein.phys.virginia.edu/Elec_Mag/2022_Lectures/EM_67_Lienard_Weichert.html>`__ in SI units is

.. math::

   \mathbf E(u) = \frac{qw}{4\pi\epsilon_0 cR}
   \frac{\mathbf n\times[(\mathbf n-\boldsymbol\beta)\times\dot{\boldsymbol\beta}]}{\kappa^3}.

The dot denotes a derivative with respect to source time :math:`t`.
The interval in arrival time already includes the Jacobian :math:`du=\kappa\,dt`.
Multiplying the field by another factor of :math:`\kappa` during deposition would distort its angular dependence.

For a source of extent :math:`D` about the origin, check :math:`R\gg D` and :math:`\pi D^2/(\lambda_{\min}R)\ll 1` at the shortest wavelength of interest.
With ``far_field_approx = 0`` the diagnostic evaluates the path difference as

.. math::

   |R\mathbf n-\mathbf x|-R =
   \frac{|\mathbf x|^2-2R\mathbf n\cdot\mathbf x}{|R\mathbf n-\mathbf x|+R}

to reduce cancellation, and uses the direction and distance from the segment midpoint to the observer for the field.
This still omits the velocity field proportional to inverse distance squared.
For near-field flux or propagation through matter, use the actual electric and magnetic fields to evaluate the Poynting vector.

Leapfrog timing and time bins
-----------------------------

During an explicit push from :math:`t_n` to :math:`t_{n+1}=t_n+h`, the positions are at integer steps and the momenta at :math:`t_L=t_n-h/2` and :math:`t_R=t_n+h/2`.
To evaluate arrival times at the momentum endpoints, reconstruct

.. math::

   \mathbf x_L=\mathbf x^n-\tfrac12 ch\boldsymbol\beta_L,\qquad
   \mathbf x_R=\tfrac12(\mathbf x^n+\mathbf x^{n+1}).

Evaluate one field :math:`\mathbf E_m` per segment using :math:`\boldsymbol\beta_m=(\boldsymbol\beta_L+\boldsymbol\beta_R)/2` and :math:`\dot{\boldsymbol\beta}_m=(\boldsymbol\beta_R-\boldsymbol\beta_L)/h`.
Synchronous analytic trajectories require no half-step adjustment.
For a continuous fixed-step orbit, adjacent segments share endpoints.
The first and last momentum times both precede the corresponding position times by half a step.
Allow extra source steps at both ends of the pulse.
Check continuity separately for variable steps, particle creation, collisions, periodic wrapping or changes of refinement level.
The following estimates assume laboratory-frame coordinates.

Set ``n_time`` to :math:`N+1` for :math:`N` bins in the observation window :math:`[L,H]`.
The bin edges are :math:`u_j=L+j\Delta u` with :math:`\Delta u=(H-L)/N`.
For a segment arriving from :math:`a=u(t_L)` to :math:`b=u(t_R)`, accumulate its overlap with every intersected bin.
Writing :math:`[s]_+=\max(0,s)`, the contribution is

.. math::

   \Delta\mathbf I_j = \mathbf E_m
   [\min(b,u_{j+1})-\max(a,u_j)]_+,\qquad 0\leq j<N.

Even when the segment crosses one or both window boundaries, its total contribution is :math:`\sum_j\Delta\mathbf I_j=\mathbf E_m[\min(b,H)-\max(a,L)]_+`.
After summing over particles and MPI ranks, the diagnostic divides the integrals by :math:`\Delta u` once.
The resulting :math:`\overline{\mathbf E}_j` is in V/m.
Use bin centers :math:`u_j+\Delta u/2` for analysis and discard the final zero row marking the right edge.
The overlap rule preserves the field integral for each constant segment.
Squaring a bin average can underestimate the mean squared field, so energy requires a separate convergence check.

Choosing the observation window
-------------------------------

Let :math:`[t_a,t_b]` cover the radiating portion of the trajectories.
Bound :math:`\mathbf n\cdot\mathbf x` over all selected particles and directions by :math:`d_{\min}` and :math:`d_{\max}`.
A sufficient far-field window satisfies

.. math::

   L\le t_a-d_{\max}/c,\qquad H\ge t_b-d_{\min}/c.

For a source within :math:`60\,\mu\mathrm{m}` of the origin radiating from 2 to 22 ps, the delay can reach 0.20014 ps in either direction.
At 10 fs per bin, add 21 bins on each side, giving 1.79 to 22.21 ps and ``n_time = 2043``.

Repeat the calculation for the same trajectories with each edge extended by an integer number of bins.
Compare all three signed components on the common bins, scaling errors by the peak field to avoid division by a dark fringe.
Then check the energy in the added tails.
Agreement on the overlap tests deposition, while the tails reveal whether the original window captured the pulse.
If the source is still radiating at the end of the run, extend the simulation itself.

Coherence and particle sampling
-------------------------------

The field sum assumes that each macroparticle represents a charge distribution coherent at the wavelengths of interest.
Check spatial phase resolution and the noise floor by increasing particle count at fixed total charge and varying the loading seed.
High-frequency macroparticle noise can obscure a physical signal.

For independent Bernoulli selections :math:`Z_i` with probability :math:`p` and complex amplitudes :math:`a_i`, even rescaling the sampled field gives

.. math::

   \mathbb E\left|\sum_i Z_i a_i/p\right|^2
   = \left|\sum_i a_i\right|^2+\frac{1-p}{p}\sum_i |a_i|^2.

The diagnostic applies no sampling compensation.
For absolute calibration use all particles of the selected species without phase-space gates or subsampling.
Use fixed-charge species because the diagnostic does not include a per-particle ionization level in :math:`qw`.

Transverse fields and spectral energy
-------------------------------------

The spherical frame uses :math:`\mathbf e_\theta=(\cos\theta\cos\phi,\cos\theta\sin\phi,-\sin\theta)` and :math:`\mathbf e_\phi=(-\sin\phi,\cos\phi,0)`.
The default ``transport`` frame carries the Cartesian axes at :math:`+z` along each meridian,

.. math::

   \mathbf e_1=\cos\phi\,\mathbf e_\theta-\sin\phi\,\mathbf e_\phi,\qquad
   \mathbf e_2=\sin\phi\,\mathbf e_\theta+\cos\phi\,\mathbf e_\phi.

These axes coincide with :math:`x,y` at the north pole and depend on the chosen meridian at the south pole.
Account separately for the polarization response of the collection optics.
The fraction of the windowed squared field along the radial direction should be small for a far-field screen.
The analysis reports this transversality check as

.. math::

   \mathtt{radial\_fraction} =
   \frac{\sum_{j,a} w_a h_j^2 |\mathbf n_a\cdot\overline{\mathbf E}_{j,a}|^2}
        {\sum_{j,a} w_a h_j^2 |\overline{\mathbf E}_{j,a}|^2}.

The weights :math:`w_a` are solid angles or, for scans without an aperture, equal weights. The factors :math:`h_j` specify the time window.

Let :math:`x_j,y_j` be the projections of :math:`\overline{\mathbf E}_j` onto the chosen axes.
For frequencies :math:`f_k=k\Delta f` with :math:`\Delta f=1/(N\Delta u)`, the complex field in V s/m is

.. math::

   (A_k,B_k)=\Delta u\sum_{j=0}^{N-1} h_j(x_j,y_j)
   \exp[-2\pi i f_k(u_j+\Delta u/2)].

Restoring the propagation time multiplies both amplitudes by :math:`\exp(-2\pi i f_k R/c)`.
Use a rectangular window (:math:`h_j=1`) covering the entire pulse for energy measurements.
A Hann window gives the energy of the tapered signal.
Bin averaging attenuates a harmonic by :math:`\sin(\pi f\Delta u)/(\pi f\Delta u)`.
The analysis leaves this response in place.
Refine source and observer time steps independently to check attenuation and aliasing.
Resolving 0.1 THz frequency intervals requires at least 10 ps of data, regardless of zero padding.

For real waveforms use :math:`0\le k\le\lfloor N/2\rfloor`, with :math:`g_k=1` at DC and at Nyquist for even :math:`N`, and :math:`g_k=2` elsewhere.
The outgoing vacuum flux and discrete Parseval identity give

.. math::

   D_k=\frac{d^2 W}{df\,d\Omega}(f_k)=\epsilon_0 c R^2 g_k(|A_k|^2+|B_k|^2),
   \qquad
   \Delta f\sum_k D_k = \epsilon_0 c R^2\Delta u\sum_j h_j^2(x_j^2+y_j^2).

Apply the one-sided weights only to energy and sum frequency bins without further endpoint factors.
For aperture integrals use trapezoidal weights :math:`w_a` in :math:`-\cos\theta` and :math:`\phi`.
Sample both endpoints of a full :math:`2\pi` azimuthal range, each with half weight.
A single ray, a single angular cut or a signed polar scan yields directional spectra only.

Polarization and spatial modes
------------------------------

For one frequency and direction the spectral Stokes parameters are

.. math::

   S_0=|A|^2+|B|^2,\quad S_1=|A|^2-|B|^2,\quad
   S_2=2\operatorname{Re}(A^*B),\quad S_3=2\operatorname{Im}(A^*B).

The relative phase is :math:`\arg(A^*B)`.
The major-axis angle is :math:`\psi=\tfrac12\operatorname{atan2}(S_2,S_1)` modulo :math:`\pi`, and the ellipticity angle is :math:`\chi=\tfrac12\operatorname{atan2}(S_3,\sqrt{S_1^2+S_2^2})`.
The minor-to-major axis ratio is :math:`|\tan\chi|`.
With this Fourier convention, :math:`(\cos\omega u,\sin\omega u)` gives :math:`S_3/S_0=-1` at positive frequency.
Exclude DC, Nyquist and dark samples when interpreting polarization.
Relative phase requires both components, and circular polarization has no unique major axis.
A deterministic nonzero Jones vector has unit degree of polarization.
For independent shots, average Stokes parameters before normalizing.

For one coherent field at a fixed frequency let :math:`\mathbf U_a=(A_a,B_a)^T` in direction :math:`a`.
The eigenvalues :math:`\lambda_1,\lambda_2` of the normalized polarization matrix determine the classical concurrence :math:`C` and Schmidt number :math:`K`,

.. math::

   G=\frac{\sum_a w_a\mathbf U_a\mathbf U_a^\dagger}
           {\sum_a w_a\mathbf U_a^\dagger\mathbf U_a},\qquad
   C=2\sqrt{\lambda_1\lambda_2},\qquad K=(\lambda_1^2+\lambda_2^2)^{-1}.

A fixed Jones vector times a scalar field gives :math:`C=0,K=1`.
A radially polarized ring with uniform azimuthal intensity has transported components proportional to :math:`(\cos\phi,\sin\phi)`.
Its normalized Stokes vector is :math:`(\cos 2\phi,\sin 2\phi,0)` and a complete ring gives :math:`C=1,K=2`.
In the spherical frame the same field has only a polar component, giving :math:`C=0,K=1`.
Report the aperture and frame because direction-dependent basis changes affect this decomposition.
These classical mode measures cannot establish quantum entanglement.

Analytic checks
---------------

**Field, sign and interference.**
For an electron with :math:`q=-e`, :math:`w=1` and :math:`\boldsymbol\beta=b(\sin\omega t,-r\cos\omega t,0)` in the plane :math:`z=0`, the observer on :math:`+z` sees

.. math::

   \mathbf E(u)=\frac{eb\omega}{4\pi\epsilon_0 cR}
   (\cos\omega u,r\sin\omega u,0),\qquad
   \frac{(S_1,S_2,S_3)}{S_0}=\frac{(1-r^2,0,-2r)}{1+r^2}.

For :math:`b=0.35`, :math:`f=\omega/(2\pi)=1` THz and :math:`R=1` m, compare 256 aligned bins over one period to the center values times :math:`\sin(\pi/256)/(\pi/256)`.
Translating a second identical electron along :math:`+z` by :math:`\Delta z` advances its signal by :math:`\Delta z/c`.
Over a common full period the two-source fluence relative to one electron is :math:`2+2\cos(2\pi\Delta z/\lambda)`, giving 4, 2 and 0 at offsets of zero, a quarter wavelength and a half wavelength.

**Off-axis arrival times.**
For fixed :math:`\mathbf n`, differentiating :math:`\mathbf F=\mathbf n\times(\mathbf n\times\boldsymbol\beta)/\kappa` with respect to :math:`t` gives an independent integral for each bin,

.. math::

   \int_{u_j}^{u_{j+1}}\mathbf E\,du
   =\frac{qw}{4\pi\epsilon_0 cR}[\mathbf F]_{t_j}^{t_{j+1}},
   \qquad u(t_j)=u_j.

For axial motion :math:`\beta_z=b\sin\omega t`, :math:`z=bc(1-\cos\omega t)/\omega`, solve :math:`u_j=t_j-z(t_j)\cos\theta/c` by bisection.
Then :math:`E_\phi=0` and

.. math::

   \overline E_{\theta,j}=\frac{qw\sin\theta}{4\pi\epsilon_0 cR\Delta u}
   \left[\frac{\beta_z}{1-\beta_z\cos\theta}\right]_{t_j}^{t_{j+1}}.

Keep 128 observer bins fixed at :math:`\theta=0.78` rad and halve the source step.
The relative :math:`L^2` errors give the observed order :math:`\log_2(e_h/e_{h/2})`.

**Total radiated energy.**
For the circular orbit above with :math:`r=1`, begin and end at the origin after a period :math:`T=1/f`.
Every direction then covers a full period.
Compare the Lienard energy with the numerical flux,

.. math::

   W_{\rm ref}=\frac{e^2(b\omega)^2T}{6\pi\epsilon_0 c(1-b^2)^2},
   \qquad
   W_{\rm num}=\epsilon_0 cR^2\Delta u\sum_{j,a}w_a|\overline{\mathbf E}_{j,a}|^2.

An independent full-sphere test uses 24 Gauss-Legendre points in :math:`\cos\theta` and 48 uniformly spaced, distinct azimuths.
Refine from 64 to 512 bins with twice as many source steps and check that the energy error decreases.
This tests radiation from a prescribed trajectory and leaves radiation reaction and the self-consistent PIC energy balance untested.
