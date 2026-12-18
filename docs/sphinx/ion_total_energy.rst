.. _sec-ion_total_energy:

.. _sec-evolve_vorticity_ion_energy:

Total ion energy formulation
============================

Evolves vorticity ``Vort`` and total ion energy density ``Eion`` together,
including ion thermal energy and parallel and perpendicular kinetic
energy. All charged ion species share a common temperature ``Tion``;
their pressures are calculated from their densities and this temperature.
The perpendicular kinetic energy includes the ion diamagnetic drift, so
recovering temperature also requires recovering the electrostatic
potential ``phi``.

Configuration
-------------

Use :ref:`sec-evolve_density` and :ref:`sec-evolve_momentum` for each ion
species, and :ref:`sec-evolve_pressure` for electrons. Ion pressure is
supplied by this component, so omit independent ion pressure evolution.
For a tokamak with a physical core wall, the recommended settings impose zero
net current and zero summed work through that wall, as described in
:ref:`subsec-ion-energy-core-boundary-work`. They also close radial E×B and
diamagnetic particle/energy advection. Local toroidally averaged currents and
polarisation-carried thermal and parallel kinetic energy can remain; this
configuration does not guarantee zero total core power.

For example, a deuterium--helium mixture with evolved electron momentum
can be configured as follows. The advection settings below close all radial
walls, including the private-flux and outer boundaries:

.. code-block:: ini

   [hermes]
   components = (e, d+, he++, evolve_vorticity_ion_energy,
                 polarisation_drift, diamagnetic_drift)

   [e]
   type = quasineutral, evolve_pressure, evolve_momentum
   charge = -1
   AA = 1 / 1836
   bndry_flux = false # Close radial E×B particle, momentum and energy advection.
   poloidal_flows = false # Match the ion-energy setting below.

   [d+]
   type = evolve_density, evolve_momentum
   charge = 1
   AA = 2
   bndry_flux = false
   poloidal_flows = false

   [he++]
   type = evolve_density, evolve_momentum
   charge = 2
   AA = 4
   bndry_flux = false
   poloidal_flows = false

   [evolve_vorticity_ion_energy]
   average_atomic_mass = 2.0
   phi_solver = fv
   poloidal_flows = false
   # Cancel the integrated current through the core boundary
   radial_boundary = no_slip_core_zero_current
   # Positive wall-relaxation speed in m/s; example value.
   phi_boundary_velocity = 1000
   # Make the toroidal mean of psi uniform over the core wall.
   core_psi_wall = surface_mean_dc
   # Use core-surface mean pressures for the diamagnetic wall current.
   core_diamagnetic_face = surface_mean
   # Remove toroidal variations of Reynolds current through the core wall.
   core_reynolds_ac = closed
   # Independent target treatment: close diamagnetic current at Y targets.
   diamagnetic_target_current = closed

   [polarisation_drift]
   implementation = conservative
   chi_solver = fv
   polarisation_ac_boundary = neumann # Default; enforced for common-core walls.

   [diamagnetic_drift]
   form = divergence
   radial_boundary = closed # Close diamagnetic particle/energy advection.

The three options ``core_psi_wall``, ``core_diamagnetic_face`` and
``core_reynolds_ac`` must be set as shown together to close the toroidally
varying normal chi current. ``diamagnetic_target_current`` controls Y targets
and does not close the core face. These recommended values are opt-in; the
solver's option defaults are unchanged.

Select ``polarisation_drift:implementation = conservative`` with exactly one
ion-energy component; ``legacy`` remains the default for ``vorticity``.
The ``zero_current`` electron closure has no kinetic equation or parallel
force balance. Its unpaired work can vanish in Y-invariant benchmarks;
use evolved electron momentum for a general closed-energy model.

Set ``poloidal_flows`` consistently in every charged species section and in
``[evolve_vorticity_ion_energy]``. The example disables it everywhere; enable
it everywhere to include poloidal transport. Enabling density and momentum
transport without its ion-energy counterpart removes particles without their
poloidal total-energy transport.

Equations and energy recovery
-----------------------------

The equations below use normalised quantities, with ion atomic mass
:math:`A_s`, charge number :math:`Z_s`, and a fixed Boussinesq reference
mass :math:`\overline{A}` set by ``average_atomic_mass``. Sums over
:math:`s` include charged ions only; electrons and neutral species are
excluded from the common-temperature ion mixture. Define

.. math::

   \begin{aligned}
   p_s &= n_s T_i, & P_i &= \sum_s p_s, \\
   K_{\parallel s} &= \frac{1}{2} A_s n_s V_{\parallel s}^2,
      & K_\parallel &= \sum_s K_{\parallel s}, \\
   \psi &= \frac{1}{\overline{A}}\sum_s\frac{A_s}{Z_s}p_s,
      & \Phi &= \phi + \psi, \\
   c &= \frac{\overline{A}}{B^2},
      & \mathcal{L}(f) &= \nabla\cdot(c\nabla_\perp f).
   \end{aligned}

The evolved quantities and temperature recovery are

.. math::

   \begin{aligned}
   \Omega &= \mathcal{L}(\Phi), \\
   E_i &= \frac{3}{2}P_i + K_\parallel + K_\perp,
      & K_\perp &= \frac{1}{2}c|\nabla_\perp\Phi|^2, \\
   T_i &= \frac{2(E_i-K_\parallel-K_\perp)}{3\sum_s n_s}.
   \end{aligned}

Perpendicular energy includes the combined E×B and diamagnetic flow.
Recovery clips thermal pressure to nonnegative values and soft-floors total
ion density using ``density_floor``; significant floors can change the sum
of assigned species pressures. The convergence tests and iteration-cap
controls are described in :ref:`subsec-ion-energy-iteration-controls`.

The forward operator and perpendicular energy share finite-volume X-Z
faces, including cross metric g13, and obey integration by parts with wall
work. Wall gradients belong to kinetic energy even when transport faces
are closed. Kinetic energy can be reconstructed from ordinary fields using the
same finite-volume stencil, as described in :ref:`subsec-ion-energy-balances`.

The time evolution is

.. math::

   \begin{aligned}
   \frac{\partial\Omega}{\partial t}
      &= -\nabla\cdot\boldsymbol{\Gamma}
         + \nabla\cdot(\mathbf{J}_{\mathrm{dia},i}
                       +\mathbf{J}_{\mathrm{dia},e}+\mathbf{J}_\nu
                       +\mathbf{J}_{\parallel,i}+\mathbf{J}_{\parallel,e})
         +D_{\mathrm{extra}}+D_{\mathrm{col}}+S_\phi, \\
   \frac{\partial E_i}{\partial t}
      &= -\nabla\cdot(\mathbf{Q}_{E\times B}
                     +\mathbf{Q}_{\mathrm{electric}}+\mathbf{Q}_\parallel
                     +\mathbf{Q}_{\mathrm{pol}})
         -\phi\nabla\cdot\mathbf{J}_e - H_{\nu,e} + S_i + Q_{\mathrm{ext}}.
   \end{aligned}

Here :math:`-\boldsymbol{\Gamma}` is the skew-symmetric Reynolds current,
with :math:`\Phi=\phi+\psi` and :math:`c=\overline{A}/B^2`:

.. math::

   \boldsymbol{\Gamma}
      = c(\mathbf{v}_E\cdot\nabla)\nabla_\perp\Phi
        +\frac{1}{2}\nabla_\perp\Phi\nabla\cdot(c\mathbf{v}_E).

Metric compatibility gives

.. math::

   \boldsymbol{\Gamma}\cdot\nabla\Phi
     = \nabla\cdot(K_\perp\mathbf{v}_E).

The discrete current uses limited full-vorticity advection and a central
covariant remainder. X-Z current faces are shared with transport and work;
optional poloidal flows add the existing X-Y advection. Limiting can reduce
local convergence orders near extrema. The independent continuum Reynolds
reference and the 3D MMS check this discretisation.

With unmodified polarisation particle flux, the energy fluxes are

.. math::

   \begin{aligned}
   \mathbf{Q}_{E\times B}
      &= E_i\mathbf{v}_{E\times B}, \\
   \mathbf{Q}_{\mathrm{electric}}
      &= \phi(\mathbf{J}_{\mathrm{dia},i}+\mathbf{J}_{\parallel,i}), \\
   \mathbf{Q}_\parallel
      &= \mathbf{b}\sum_s\left(\frac{5}{2}p_s+K_{\parallel s}\right)V_{\parallel s}, \\
   \mathbf{Q}_{\mathrm{pol}} &= E_{\mathrm{adv}}\mathbf{J}_{\mathrm{pol}}, \\
   E_{\mathrm{adv}}
      &= \phi+\psi+\sum_s\frac{A_s}{Z_s\rho}
                     \left(\frac{3}{2}p_s+K_{\parallel s}\right),
      & \rho &= \sum_s A_s n_s.
   \end{aligned}

Here :math:`Q_{\mathrm{ext}}` is the configured external ion heating.
Currents and parallel enthalpy use completed species momentum and sheath
guards. Electron diamagnetic work is paired with its thermal equation;
parallel electrical work belongs to the electron momentum equation.

Polarisation transport uses an auxiliary potential :math:`\chi` obtained
from an approximate solution of :math:`\mathcal{L}(\chi)=S_\chi`, where

.. math::

   S_\chi=-\nabla\cdot\boldsymbol{\Gamma}
          +\nabla\cdot(\mathbf{J}_{\mathrm{dia},i}+\mathbf{J}_{\mathrm{dia},e})
          +\nabla\cdot(\mathbf{J}_{\parallel,i}+\mathbf{J}_{\parallel,e})
          +D_{\mathrm{extra}}+D_{\mathrm{col}}.

Periodic planes reject an unsolvable mean RHS instead of projecting it out.
Chi excludes viscosity and numerical potential damping. Its current is
:math:`\mathbf{J}_{\rm pol}=-c\nabla_\perp\chi-\boldsymbol{\Gamma}`.
Each species carries particles with weight :math:`A_s n_s/(Z_s\rho)` and
momentum with that weight times :math:`A_s V_{\parallel s}`. Work uses the
local wall midpoint
:math:`\Phi_w=\phi_b+\psi_w(z)`. Complete Reynolds and chi wall currents
are retained, so polarisation can carry signed radial particle and energy
flux even with Neumann chi AC. Weight choices and low-density limiting are
described in :ref:`subsec-ion-energy-polarisation-transport`.

All species ``energy_source`` fields supply thermal energy. Ion particle
and momentum sources also change parallel kinetic energy, giving

.. math::

   S_i = \sum_s\left(S_{E,s}+V_{\parallel s}S_{M,s}
                     -\frac{1}{2}A_s V_{\parallel s}^2 S_{n,s}\right).

Here :math:`S_{M,s}` is the source of momentum
:math:`A_s n_s V_{\parallel s}`. The internal polarisation transport
sources are excluded from this conversion because their energy flux is
already included in :math:`\mathbf{Q}_{\mathrm{pol}}`.

Viscosity adds :math:`\mathbf{J}_\nu=\nu\nabla_\perp\Omega` to vorticity.
Polarisation transport already carries its work and enthalpy; do not subtract
``DivEviscous`` again from ion energy. Lost ion kinetic energy is recovered
as heat. Electrons receive mass fraction
:math:`A_e n_e/(\rho+A_e n_e)` of the discrete viscous heating, with the
same amount subtracted from Eion. Current, work and heating share faces.

``phi_dissipation = true`` adds numerical parallel damping using completed
``sound_speed``. Include that component when enabling damping. It changes
physical vorticity, with no explicit total-energy source; recovery changes
the thermal/kinetic partition. Both viscosity and damping remain outside chi.

.. _subsec-ion-energy-floor-recovery:

Experimental floor recovery sources
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The optional recovery experiment adds local sources to variables whose
solver values have fallen below small floors. Enable it with

.. code-block:: ini

   [hermes]
   floor_recovery = true          # Default false: opt in to artificial sources.
   floor_recovery_time = 10       # Relaxation time in units of 1/Omega_ci.
   floor_recovery_temperature = 0.1 # eV; defines pressure and thermal thresholds.

Each evolved species uses its configured ``density_floor`` for particles
and that density times the recovery temperature for pressure. Ion-energy
recovery protects the thermal reserve
:math:`H_{\min}=\tfrac32 n_{\min}T_{\rm recovery}`, using
``evolve_vorticity_ion_energy:density_floor``. Its total-energy threshold
includes the recovered kinetic energy:
:math:`E_{\min}=K_{\parallel i}+K_{\perp i}+H_{\min}`.
In normalised units the sources are

.. math::

   S_n=\frac{\max(n_{\min}-n_{\rm solver},0)}{\tau},\qquad
   Q_p=\frac{3}{2}\frac{\max(p_{\min}-p_{\rm solver},0)}{\tau},\qquad
   Q_E=\frac{\max(K_{\parallel i}+K_{\perp i}+H_{\min}-E_{\rm solver},0)}{\tau}.

Sources act only in physical cells and use the solver values before
flooring. Density and pressure retain their existing nonnegative physics
states. During ion potential/pressure recovery, the common pressure is
bounded below by :math:`n_{\min}T_{\rm recovery}`. The energy source uses
both kinetic contributions from that converged recovery, and total-energy
transport uses at least :math:`E_{\min}`. Thus positive total energy that is
smaller than the kinetic energy also activates recovery.
The saved evolving density, pressure and Eion
fields retain the unfloored solver values, including any remaining deficits.
Reconstructed temperatures use the physics state. Direct density/pressure
evolution is required; logarithmic evolution is not supported by this
experiment. These finite-time sources relax solver deficits; they do not
instantly project the stored solver state onto the floor. The reconstructed
ion thermal energy is positive while recovery is enabled. Because the
thermal reserve uses ``density_floor`` rather than the local ion density,
``floor_recovery_temperature`` is not a local temperature floor.

Recovery particles enter with zero momentum and zero total energy. In a
pressure equation, velocity dilution contributes mixing heat
:math:`\tfrac12 A_s V_s^2 S_n`. In total ion energy the particle contribution
is zero: the kinetic loss becomes recovered heat. Quasineutral electrons
inherit the charge-weighted particle source and receive their corresponding
mixing heat. This conversion is not additional external heating.

Two globally reduced scalars are saved even with ``diagnose = false``:

* ``balance_ion_energy_particles_floor_recovery_source`` [s\ :sup:`-1`]
  sums the recovery particle additions, including inferred quasineutral
  particles.
* ``balance_ion_energy_energy_floor_recovery_source`` [W] sums direct Eion
  and pressure recovery heating. Mixing heat is excluded because it cancels
  the associated kinetic-energy loss.

Per-species ``floor_recovery`` balance terms report the individual additions;
pressure ``floor_recovery_mixing`` terms report heat converted from kinetic
energy. Recovery heat is included in the normal source ledgers and remains
separate from prescribed input heating. All powers cover the simulated domain.
The unfloored ion thermal-margin diagnostics continue to expose deficits.

A finite relaxation source does not prove positivity or eliminate continuing
losses. The Eion threshold includes the kinetic-energy contributions and
therefore responds to thermal deficits even when Eion is positive.
Existing low-density momentum projections retain their separate role.

.. _subsec-ion-parallel-cooling:

Suppressing parallel cooling at low pressure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An independent optional experiment adds heat to reduce the combined net
parallel advection and pressure-work cooling:

.. code-block:: ini

   [e]
   parallel_cooling_epsilon = 0.1  # Pa; default 0 disables the source.

   [evolve_vorticity_ion_energy]
   parallel_cooling_epsilon = 0.1  # Pa; applies to the total ion pressure.

The two settings independently control electrons and ions. They do not
require ``floor_recovery=true``. Values must be finite and nonnegative.
For nonnegative pressure :math:`P` and signed unlimited thermal rate
:math:`R_\parallel`, the added source and modified rate are

.. math::

   Q_{\rm parallel\ cooling}
     &= \frac{\epsilon}{P+\epsilon}\max(-R_\parallel,0),\\
   R_\parallel^{\rm modified}
     &= \max(R_\parallel,0)
       +\frac{P}{P+\epsilon}\min(R_\parallel,0).

The factor is applied to the combined rate, so cancelling advection and
work terms do not create additional heat. Heating remains unchanged.
Pressure is clamped to zero for the factor if it is negative.

For ions, let :math:`D_E` be the existing FV divergence of the total parallel
energy flux and :math:`D_K` the same FV divergence applied to parallel
kinetic energy alone. The thermal rate used for this experiment is

.. math::

   R_{\parallel i} = -D_E+D_K
       +\sum_s v_{\parallel s}\operatorname{Grad}_\parallel P_s.

Both divergences are summed over ions. Their difference isolates thermal
advection from the actual total-energy face flux, including the FV
limiter. Parallel kinetic-energy advection is excluded from the suppression.
The common pressure is :math:`P=\sum_s P_s`, including stationary ions.

The positive source is added to Eion and recorded as
``Eion_source_parallel_cooling`` and
``balance_ion_energy_ion_energy_parallel_cooling``. With diagnostics enabled,
``ion_parallel_thermal_rate`` records the unlimited rate. Electron pressure
has the corresponding source and balance diagnostics described in
:ref:`sec-evolve_pressure`.

This source acts only in physical cells. The original face fluxes,
momentum equations and pressure-work terms are retained, so the added
heat must be included when interpreting the energy balance. It does not
suppress other cooling processes or prove positivity of the complete
thermal-energy evolution.

.. _subsec-ion-energy-potential-solves:

Potential solves
----------------

``[evolve_vorticity_ion_energy] phi_solver = fv`` and
``[polarisation_drift] chi_solver = fv`` select direct finite-volume X-Z
inverses. Both options default to ``spectral``. The recommended configuration
above selects FV for both. Spectral inverses are approximate; defect corrections
use the same FV forward operator as the perpendicular kinetic energy.

The direct inverse requires Z-independent finite coefficients and geometry,
uniform spacing along each Z line, complete local Z lines, and at least two
interior X cells with adjacent guards per rank. At startup, the inverse is
checked against the forward operator; a relative residual above ``1e-10`` is
an error. Periodic X or two Neumann DC walls require a zero volume-integrated
source on every Y slice. For that constant null mode, the inverse pins one DC
cell and then subtracts the arithmetic X mean to fix the potential gauge.
Defect refinement allows compatibility roundoff at the original source scale.

Finite-volume stencil
~~~~~~~~~~~~~~~~~~~~~

Recovery and conservative polarisation use ``Div_a_Grad_perp_XZ`` with
``a = average_atomic_mass / Bxy^2``. Both retain physical radial face currents.
Let ``x`` and ``z`` subscripts denote the upper neighbors of cell ``i``.
The diagonal area-integrated face fluxes are

.. code-block:: text

   Fx = (a_i+a_x)/2 * (J_i*g11_i*dz_i+J_x*g11_x*dz_x)
        / (dx_i+dx_x) * dy_i * (f_x-f_i)
   Fz = (a_i+a_z)/2 * (J_i*g33_i*dx_i+J_z*g33_z*dx_z)
        / (dz_i+dz_z) * dy_i * (f_z-f_i).

At each upper X-Z corner, ``q = mean(a) * mean(J*g13)``. The cross contributions
are ``q/2 * (f_z-f_i+f_xz-f_x)`` towards X and
``q/2 * (f_x-f_i+f_xz-f_z)`` towards Z. Each face averages its two neighboring
corner contributions and multiplies by ``dy_i``. The forward operator is
``(Fx_i-Fx_xm+Fz_i-Fz_zm)/(J*dx*dy*dz)_i``.

Only adjacent X guards enter this stencil. Interprocessor guards must be
communicated; physical guards encode the wall conditions described in
:ref:`sec-radial_wall_boundary`. Recovery uses ``Phi = phi + psi`` and
``phi_guard = 2*phi_wall-phi_interior``. At fixed psi, a homogeneous Phi
correction has ``delta_guard = -delta_interior`` in every Z mode. Chi DC
uses midpoint Dirichlet data at the wall rate; its AC condition is selected
by ``polarisation_ac_boundary`` and the core current settings.

.. _subsec-ion-energy-iteration-controls:

Iteration controls
~~~~~~~~~~~~~~~~~~

Recovery holds interior Phi fixed while updating pressure. Its convergence
criteria are phi and psi updates smaller than
``phi_rtol * (abs(f) + phi_atol)``, and a forward-vorticity residual smaller than
``vort_atol + phi_rtol*max(abs(Vort))``. ``phi_atol`` is a potential scale in eV.
With adaptive recovery, the raw pressure defect is also checked; see
:ref:`subsec-ion-energy-adaptive-recovery`. The normalized errors are reduced
with a fused nonblocking maximum and used one iteration later, so a converged
call takes at least two iterations.

At ``phi_max_iterations`` (default 100), errors up to ``phi_accept_factor``
(default 100) are accepted. Larger errors raise ``BoutRhsFail``, which CVODE
handles as a recoverable RHS failure. ``phi_accept_factor = 1`` requires errors
within tolerance at the cap; ``inf`` always accepts the cap.

Spectral chi uses the same delayed convergence decision. Its FV residual
tolerance is ``chi_atol + chi_rtol*max(abs(current_rhs - DivJReynolds))``, with
defaults ``chi_atol = 1e-10`` and ``chi_rtol = 1e-8``.
``polarisation_corrections`` limits refinements after the initial chi solve;
it defaults to 10 for spectral and zero for FV. FV refinements use the direct
inverse. ``chi_accept_factor`` has the same cap-acceptance meaning and default
of 100. Both chi solvers start from zero interior chi on every RHS call.

The remaining chi residual measures auxiliary approximation accuracy; it is
not a global energy defect. User overrides of radial inverse flags and chi
DC-removal flags are rejected because the wall model determines these data.

.. _subsec-ion-energy-polarisation-transport:

Polarisation transport options
------------------------------

These options belong in ``[polarisation_drift]`` and apply to
``implementation = conservative`` with ``evolve_vorticity_ion_energy``.
For example, to limit low-density particle transport:

.. code-block:: ini

   [polarisation_drift]
   implementation = conservative
   polarisation_density_threshold = 0.02 # In units of Nnorm; default 0.
   polarisation_transport_weights = central # Default; alternative: upwind.

The threshold defaults to zero, disabling the limiter. For a positive threshold,
the particle flux is the polarisation current multiplied by

.. math::

   s = \frac{\max(\rho,0)}
            {\operatorname{softFloor}(\rho,\overline{A}\,n_{\mathrm{threshold}})},
   \qquad \rho=\sum_s A_s n_s,

using the actual ion mass density before flooring. The factor approaches zero
at low density and one at high density. Each X-Z face uses the current's upwind
donor; a physical wall uses its adjacent physical cell. The donor changes at
zero current, so the limited flux remains continuous.

Density, parallel momentum, thermal energy and parallel kinetic energy follow
the limited particle flux. Current and work flux ``(phi + psi)*Jpol`` retain
their full values, preserving the perpendicular-energy exchange. Particle
charge transport can therefore differ from the polarisation current. Optional
poloidal transport scales cell-centered particle weights by the limiter and
leaves the work weight unscaled.

``polarisation_transport_weights = central`` uses arithmetic weights between
physical cells. ``upwind`` uses the same donor for composition and per-particle
thermal energy and momentum. At physical radial walls, both modes use species
mass fractions from the adjacent physical cell because density guards need not
be valid. These fractions are shared by particle, momentum and transported-energy
fluxes and their wall ledgers. Central temperature and velocity weights use
wall midpoints. Wall work always uses the local potential midpoint.

Four scalars are saved with either value of ``diagnose``:

.. list-table:: Polarisation charge and limiter diagnostics
   :header-rows: 1

   * - Output
     - Meaning
   * - ``polarisation_charge_mismatch_l2``
     - Volume-weighted RMS of ``DivJpol + sum(Z_s*polarisation_density_source_s)``,
       in A m\ :sup:`-3` after conversion.
   * - ``polarisation_charge_mismatch_linf``
     - Maximum absolute mismatch, in A m\ :sup:`-3` after conversion.
   * - ``polarisation_charge_mismatch_rel``
     - RMS mismatch divided by RMS ``DivJpol``; zero when both vanish, infinity
       for nonzero mismatch and zero ``DivJpol``.
   * - ``polarisation_limiter_volume_fraction``
     - Physical volume fraction where ``s < 0.5``.

With ``diagnose = true``, ``polarisation_charge_mismatch`` saves the corresponding
3D field. Reductions use physical cells and run only at output times.
``polarisation_wall_energy_weight`` includes the density-limited thermal and
parallel kinetic weights, so multiplying it by ``polarisation_flux_x``
reconstructs X-Z wall power, with the face orientation and SI conversions applied.
``polarisation_wall_work_weight`` retains the full local potential midpoint;
``polarisation_wall_thermal_weight`` contains the limited transported weight.
Saved X-Z faces exclude optional poloidal X-Y transport.

The signed energy-flux divergences saved with ``diagnose = true`` are
``DivEpol_work`` for the full-current work flux and ``DivEpol_transport`` for
thermal and parallel kinetic energy carried by the particle flux.
``DivEpol_phi_work`` and ``DivEpol_psi_work`` separate the work contributions.
Each includes physical-wall corrections and any optional poloidal contribution.
Positive divergence removes ion energy, and the identities are

.. code-block:: text

   DivEpol = DivEpol_work + DivEpol_transport
   DivEpol_work = DivEpol_phi_work + DivEpol_psi_work

up to roundoff. Psi work is already included in ``DivEpol_work``. These
outputs retain the arithmetic used in the evolved energy equation. See
:ref:`subsec-ion-energy-source-diagnostics` for source and momentum attribution,
and :ref:`subsec-ion-energy-balances` for radial particle and energy ledgers.

.. _sec-radial_wall_boundary:

Radial wall treatments
----------------------

Nonperiodic X requires two radial guards and complete periodic Z lines on
each rank. Electrostatic guards reflect about the Z-uniform midpoint
:math:`\phi_b`; pressure and pressure potential have Neumann guards by default.
Normal E×B energy advection is closed in all modes:

.. list-table::
   :header-rows: 1

   * - ``radial_boundary``
     - Wall midpoint
     - Physical vorticity / viscous flux
     - Chi DC midpoint
   * - ``fixed``
     - Initial value
     - Neumann / closed
     - Zero
   * - ``free_slip``
     - Initial value
     - Zero midpoint / open
     - Zero
   * - ``no_slip``
     - Evolving
     - Neumann / closed
     - :math:`d\phi_b/dt`
   * - ``no_slip_core_average``
     - Evolving; one core-surface value
     - Neumann / closed
     - Area-weighted mean no-slip rate
   * - ``no_slip_core_zero_current``
     - Evolving; one core-surface value
     - Neumann / closed
     - Rate giving zero net core current

The two common-core modes use ordinary ``no_slip`` treatment at private-flux
and outer walls. See :ref:`subsec-ion-energy-core-wall-controls` for their
requirements. The optional :ref:`subsec-ion-energy-core-boundary-work` settings
modify the core faces of either common-core mode.

All no-slip modes require finite, positive ``phi_boundary_velocity`` in m/s.
For ordinary ``no_slip``, with inward normal n, the wall law is

.. math::

   \frac{d\phi_b}{dt}=\kappa\partial_n\langle\phi\rangle_Z.

The discrete derivative uses the reflected first guard/interior pair and
interior spacing, scaled by the normal metric. Closed core surfaces use
face-J-dy-weighted Y averages of midpoint and rate. Wall state is integrated
in solver Vort guards and preserved in restarts; normal output Vort remains
physical vorticity. Explicitly disabling ``Vort:evolve_bndry`` is an error.
Periodic X skips wall storage and retains its potential gauge.

Chi AC is Neumann by default. Zero-midpoint Dirichlet is available for ``fixed``,
``free_slip`` and ``no_slip``; the common-core modes require Neumann. Its DC
midpoint approximates the wall rate by neglecting :math:`\partial_t\psi_w`.
These potential conditions do not imply a zero normal current: DC and
cross-metric contributions can remain. The same full current must be used
in continuity and boundary energy transport.

.. _subsec-ion-energy-adaptive-recovery:

Adaptive wall pressure recovery
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The coupled ion-energy/potential recovery uses ``phi_relaxation = adaptive`` by
default in ``[evolve_vorticity_ion_energy]``. It relaxes pressure updates in cells
adjacent to physical radial walls, while interior cells take the full recovered
update. Convergence includes the raw pressure defect, so a small relaxation
factor cannot conceal a failure to reach the recovered fixed point.

``phi_relaxation_min`` bounds the factor from below and defaults to ``0.2``. Explicit
``phi_relaxation = none`` selects the original unrelaxed recovery. Recovery
tolerances, iteration caps and recoverable-error behavior retain their existing
meaning. ``ion_phi_relaxation_alpha``, ``ion_phi_relaxation_lambda`` and
``ion_phi_relaxation_alpha_min`` report the last factor, estimated defect ratio
and minimum factor since the previous output, respectively.

Adaptive recovery improves convergence; it does not repair a negative unfloored
thermal-energy margin. Use ``ion_thermal_margin_min`` and ``ion_thermal_deficit``
alongside the recovery convergence diagnostics.

.. _subsec-ion-energy-core-wall-controls:

Core wall controls
~~~~~~~~~~~~~~~~~~

Two optional ``radial_boundary`` modes use one area-weighted core wall potential:

- ``no_slip_core_average`` evolves it with the area-weighted mean of the ordinary
  no-slip wall rates.
- ``no_slip_core_zero_current`` evolves it so the integrated core wall current is
  zero, including polarisation, Reynolds and diamagnetic contributions. Viscous
  radial faces are closed by the no-slip condition.

Both modes project the core potential on initialisation and restart and use
``polarisation_ac_boundary = neumann`` in ``[polarisation_drift]``. This is the
default when the option is omitted. An explicit ``dirichlet`` setting is rejected
at initialisation when a core wall is present. Zero-current mode also requires
``chi_solver = fv``. With no core wall, either mode falls back to
ordinary ``no_slip``. Private-flux and outer walls retain ordinary no-slip rates.
The radial boundary default remains ``fixed``.
All no-slip modes require ``phi_boundary_velocity``, specified in m/s.

``ion_core_wall_potential_spread``, ``ion_core_wall_projection_change`` and
``ion_core_wall_rate`` report the potential spread, maximum projection change and
mean rate in V, V and V/s. They are available with full diagnostics disabled.
Core collectives include only first-X ranks with closed Y surfaces; the unit
chi response spans the full X domain and is broadcast along the core X rows.

.. _subsec-ion-energy-core-boundary-work:

Core boundary work
~~~~~~~~~~~~~~~~~~

The pressure-potential boundary value and diamagnetic/Reynolds currents through
the core face are controlled by ``core_psi_wall``, ``core_diamagnetic_face`` and
``core_reynolds_ac``. Their defaults are
``core_psi_wall = neumann``, ``core_diamagnetic_face = open`` and
``core_reynolds_ac = open``. Changing any of these settings requires
``radial_boundary = no_slip_core_average`` or
``radial_boundary = no_slip_core_zero_current``.

The following settings impose zero net current and zero summed work through
the core wall. Here DC denotes the toroidal (Z) mean, and AC denotes its
toroidally varying part:

.. code-block:: ini

   [evolve_vorticity_ion_energy]
   # Use a common core wall potential with zero net core current.
   radial_boundary = no_slip_core_zero_current
   # Wall potential relaxation speed in m/s.
   phi_boundary_velocity = 1000
   # Set the DC psi wall value to the core surface mean; retain its AC part.
   core_psi_wall = surface_mean_dc       # Default: neumann
   # Use surface-mean pressures in the diamagnetic core face current.
   core_diamagnetic_face = surface_mean # Default: open
   # Close the AC Reynolds core face current; retain its DC current.
   core_reynolds_ac = closed            # Default: open

   [polarisation_drift]
   # Use conservative polarisation transport.
   implementation = conservative
   # FV chi is required to close the toroidally varying normal current.
   chi_solver = fv
   # Default; enforced when a core wall is present.
   polarisation_ac_boundary = neumann

``core_psi_wall = surface_mean_dc`` changes only the DC wall value of psi:

.. math::

   \psi_g(y,z) = \psi_b(y,z)
       +2\left(\langle\psi_b\rangle_w-\overline{\psi_b}^{\,Z}(y)\right).

The weights are the physical core face areas. The surface mean is recomputed
after every recovered pressure update, including adaptive relaxation. The psi
face retains the boundary cell's AC part, so the added wall-normal jump depends
on the Y variation of its DC part. Ion pressure guards retain their Neumann
condition. Chi DC data still use the phi wall rate, omitting the time derivative
of the surface-mean psi.

``core_diamagnetic_face = surface_mean`` uses separate area-weighted means of
electron and total ion pressure in the core face current. The numerical core
curvature flux must sum to zero within relative tolerance ``1e-10``; this is
checked and logged at initialisation. Each group then has zero net core current
and zero AC core current.

``core_reynolds_ac = closed`` replaces each core Reynolds face current by its
Z mean before current divergence, chi recovery, transport or work uses it.
Its DC current is retained.

Setting ``core_psi_wall = surface_mean_dc``,
``core_diamagnetic_face = surface_mean`` and ``core_reynolds_ac = closed``
together also imposes zero normal AC chi current, including the cross-metric
``g13`` term. The FV inverse and its ghost values use the same Fourier boundary
relation. These settings require ``chi_solver = fv`` even with the average-rate
wall control.

With these three settings and ``radial_boundary = no_slip_core_zero_current``,
the *summed* work through the core boundary is zero.
Individual chi and Reynolds DC powers can be nonzero and cancel. Particle-carried
thermal and kinetic energy transport is a separate contribution to total power.

The constraint applies to surface-integrated current and work. The
surface-mean diamagnetic face current can vary with Y through the curvature,
and DC polarisation current can balance it.
Its particle fluxes are weighted by local species mass fractions; its transported
energy is also weighted by local temperatures and parallel velocities.
Zero integrated current therefore does not guarantee zero integrated particle
flux or transported energy. No existing setting guarantees that all local core
currents and total core energy flux vanish.

Use ``balance_polarisation_drift_ion_energy_radial_polarisation_core`` to check
the remaining total polarisation power through the core. It includes work and
particle-carried energy; the ``wall_power_core_*`` work breakdown alone does not
measure the complete core power balance.

Additional scalars report ``ion_core_psi_surface_mean``,
``ion_core_psi_wall_dc_spread``, ``ion_core_pressure_mean_e``,
``ion_core_pressure_mean_i`` and ``ion_core_wall_KE_perp``. The last quantity is
the core boundary cell's X-face share of perpendicular kinetic energy,
one quarter of face flux times the potential jump. Restored
``wall_current_{core,pf,outer}_{chi,reynolds,viscous,other}_{net,ac}`` and
``wall_power_{core,pf,outer}_{chi,reynolds,viscous,other}_{phi,psi_dc,psi_ac}``
scalars separate the current and work channels. Psi work uses the actual wall
midpoint, including the DC modification. These are breakdowns of the existing
transport accounting and must not be added again to total output power.

Diamagnetic boundary work
~~~~~~~~~~~~~~~~~~~~~~~~~

Centered ``Div(J)`` differentiates the contravariant products ``J_metric*J^d``;
``Grad(p)`` supplies covariant centered derivatives. For C2 differences, let
``a`` be the current product including transverse cell widths, and let
``F = (a_b+a_g)/2``. The outward boundary term of the paired operators is

.. math::

   B = s\left[p_b F + \frac{a_b}{2}(p_g-p_b)\right],

where ``s`` is the outward orientation. A modified face uses current ``F_new``
and midpoint ``p_f = (p_b+p_g)/2``. Explicit boundary-cell corrections replace
the divergence flux by ``F_new`` and the gradient contribution by
``F_new*(p_f-p_b)``, giving ``B = s*p_f*F_new``. The centered product divergence
``Div(p*J)`` has a different original face flux,
``(p_b*a_b+p_g*a_g)/2``; its correction replaces that flux by ``p_f*F_new``.
All corrections use one face table per electron/ion group.

Normal ``dx`` or ``dy`` cancels against cell volume in this identity, so it
allows nonuniform spacing in the differentiated direction. Modified faces
require C2 X/Y derivatives, Z-independent metrics, ``dy*dz`` constant along X,
and ``dx*dz`` constant along Y. Identity and shifted parallel transforms are
supported; Y corrections use the aligned neighbors of the centered derivative.

For groups ``e`` and ``i`` and potentials ``phi``, ``psi`` and ``Phi``,
``diamagnetic_sbp_residual_<group>_<potential>`` saves the paired volume integral
minus its boundary work. ``diamagnetic_sbp_scale_<group>_<potential>`` saves the
absolute volume and boundary work used to assess roundoff. Both have units W
after conversion. They use the pressure-recovery potentials and guards that
formed the diamagnetic work, before subsequent sheath guard updates, and are
computed only at output times.

Diamagnetic target current
~~~~~~~~~~~~~~~~~~~~~~~~~~

The diamagnetic current at nonperiodic Y boundaries is open by default. Close
it to match the existing closed diamagnetic particle drift with

.. code-block:: ini

   [evolve_vorticity_ion_energy]
   diamagnetic_target_current = closed

The ``open`` setting preserves the existing equations. With ``closed``, both
electron and ion current face fluxes are zero. The same face table corrects
the current divergence, electron gradient work and ion/electron electrical
transport, using aligned Y neighbors. A radial wall and a target at a corner
receive independent corrections. This requires the centered-derivative and
geometry conditions described above. PF and outer radial diamagnetic currents
retain their existing treatment.

Always-saved ``target_current_<channel>_<target>`` scalars use channels
``diamagnetic_open``, ``diamagnetic_effective`` and ``parallel`` and targets
``lower_y``, ``upper_y``, ``lower_y_inner`` and ``upper_y_inner``. These are
outward-positive currents in A after conversion. The open reconstruction is
saved even when closure is enabled. Parallel current uses the completed
sheath density and velocity midpoints for all charged species, with the
same midpoint area as the sheath component.

With ``diagnose = true``, ``target_face_<channel>_{lower,upper}`` saves the
corresponding face currents in adjacent physical cells in mesh coordinates.
``target_face_area_{lower,upper}`` supplies their target mask and area.
``target_face_phi_{lower,upper}`` saves sheath midpoint potentials in
**field-aligned Z coordinates**, where the sheath saturation condition is
applied. The area is Z independent for supported modified boundaries. With
``[diamagnetic_drift] diagnose = true`` and ``form = divergence``,
``target_face_diamagnetic_particles_<species>_{lower,upper}`` saves the
particle flux used by the centered Y part of the production drift operator.

Options and outputs
-------------------

Other ion-energy options include ``average_atomic_mass`` (2), ``density_floor``
(1e-7), ``viscosity`` (0 m²/s), ``poloidal_flows`` and ``phi_dissipation``
(both false), ``phi_atol`` (1 eV), ``phi_rtol`` (1e-3), ``vort_atol`` (1e-10),
and ``laplacian`` options. ``external_heating`` is an expression in W/m³;
``source_only_in_core`` restricts it to closed field lines, like electron
pressure sources. Potential-solver and refinement controls are described in
:ref:`subsec-ion-energy-potential-solves`.

Default state outputs include Eion, Tion, Vort, phi and ion_chi. Recovery uses
guesses saved at outputs and holds them fixed between outputs. Version-1 model
tags identify the current wall/transport convention. With ``diagnose = true``,
saved fields include ion_KE_parallel, ion_KE_perp, ion_pressure_potential,
current and flux divergences, RHS rates, viscous heating and wall work.
``ion_chi`` and ``ddt(Phi)`` save the same approximate auxiliary potential,
rather than the exact time derivative of phi+psi.

.. _subsec-ion-energy-solver-diagnostics:

Solver and thermal-margin diagnostics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``ion_phi_iterations`` and ``ion_chi_iterations`` record the last recovery and
chi solve. ``ion_phi_iterations_max`` and, for spectral chi,
``ion_chi_iterations_max`` record maxima over RHS calls since output.
The corresponding ``ion_phi_cap_hits``, ``ion_chi_cap_hits``,
``ion_phi_rhs_fails`` and ``ion_chi_rhs_fails`` count accepted caps and
recoverable failures over that interval. These counters reset at output.
``ion_phi_cap_error_max`` is the worst normalized recovery cap error.
``ion_chi_residual`` is the last absolute FV residual in simulation units;
``ion_chi_residual_max`` is its largest value since output.

The unfloored thermal margin is ``H = Eion - Kparallel - Kperp``.
``ion_thermal_margin_min`` records its minimum over physical cells and recovery
calls since output. ``ion_thermal_margin_min_x``, ``_y`` and ``_z`` identify the
cell using the mesh's global indices, including boundary cells in the indexing.
Equal minima select the lowest MPI rank.
``ion_thermal_negative_volume_fraction`` records the largest negative-H volume
fraction over that interval. ``ion_thermal_deficit`` records the largest volume
integral of ``max(-H,0)``; it is energy in J after conversion, not a source rate,
and is excluded from the balance ledgers. These diagnostics reset at output
and never modify the RHS.

With ``diagnose = true``, ``ion_thermal_margin`` and ``ion_auxiliary_residual``
save the last recovery H and chi residual fields. Interval extrema can include
intermediate or rejected RHS states. Use the accepted-output fields, or
``Eion - ion_KE_parallel - ion_KE_perp``, when measuring the accepted state.

.. _subsec-ion-energy-source-diagnostics:

Component source attribution
----------------------------

Enable attribution of ion density, momentum and thermal-energy sources with
``[hermes] diagnose_component_sources = true`` (default false). For a diagnostic
window, also enable the equation and momentum outputs needed for a full budget:

.. code-block:: ini

   [hermes]
   diagnose_component_sources = true

   [evolve_vorticity_ion_energy]
   diagnose = true

   [polarisation_drift]
   diagnose = true

   [d+]
   diagnose = true # Repeat for each ion species.

   [e]
   diagnose = true

The scheduler records each component's changes to ion ``density_source``,
``momentum_source`` and thermal ``energy_source`` immediately before and after
its transform. This attributes additive and replacing writes correctly. Values
present before the first component belong to ``initial_state``. Attribution
does not alter sources or time derivatives. Extra full-field storage and copying
occur only when enabled. This option covers declared ions, excluding electrons.

For component C and ion S, ``component_source_C_S_<quantity>`` outputs are:

.. list-table:: Component source increments
   :header-rows: 1

   * - Quantity
     - Meaning
     - SI units after conversion
   * - ``density``
     - Particle source increment :math:`S_n`.
     - m\ :sup:`-3` s\ :sup:`-1`
   * - ``momentum``
     - Parallel momentum source increment :math:`F`.
     - kg m\ :sup:`-2` s\ :sup:`-2`
   * - ``thermal_energy``
     - Thermal-energy source increment :math:`Q`.
     - W m\ :sup:`-3`
   * - ``momentum_work``
     - :math:`V_\parallel F`, using completed velocity.
     - W m\ :sup:`-3`
   * - ``density_kinetic_work``
     - :math:`-\tfrac12 A V_\parallel^2 S_n`.
     - W m\ :sup:`-3`

C is the component type when the instance has the same name, otherwise
``<type>_<instance>``. For example, friction uses ``braginskii_friction`` and
an ion momentum component uses ``evolve_momentum_d+``. Transform source increments
are recorded; intrinsic derivative terms calculated in ``finally()`` have
separate outputs.

``Eion_source_C`` sums the component's ion energy contributions
:math:`Q_C+V_\parallel F_C-\tfrac12 A V_\parallel^2 S_{n,C}` over species,
using completed, boundary-conditioned velocities. Conservative polarisation
already carries parallel kinetic energy in its flux. The separate
``Eion_source_polarisation_conversion_correction`` removes that source
conversion. Sum all ``Eion_source_*`` channels, including the correction and
``initial_state``, to recover ``Eion_src`` to roundoff.

For each diagnosed momentum species S, ``momentum_<term>_S`` saves signed force
density and ``momentum_work_<term>_S`` saves completed velocity times that force.
Terms are ``exb``, ``electric``, ``parallel_advection``, ``pressure``, ``sources``
and ``other``. Their force-density sum is ``ddt(NVS)``; ``other`` contains
remaining numerical, electromagnetic and derivative-scaling contributions.
``sources`` is the aggregate external source; component increments are separate.
Parallel momentum is signed, so its E×B advection allows negative reconstructed
face values.

.. _subsec-ion-energy-local-budgets:

Local energy budgets
~~~~~~~~~~~~~~~~~~~~

The diagnosed ion energy rate is

.. code-block:: text

   ddt(Eion) = ion_external_heating + Eion_src
               - DivEExB - DivEelectric - DivEparallel
               - DivEpol_work - DivEpol_transport
               - phi_Div_Je - electron_viscous_heating

The divergence outputs, ``ion_external_heating``, ``Eion_src``, ``phi_Div_Je``
and viscous heating fields supply this budget. The work/transport decomposition
is defined in :ref:`subsec-ion-energy-polarisation-transport`; do not add psi
work a second time. Use Eion and the saved kinetic-energy fields to evaluate
the thermal margin described in :ref:`subsec-ion-energy-solver-diagnostics`.

For a local parallel thermal-energy budget, reconstruct the particle rate from
the area-integrated ``pf<species>_tot_ylow`` flux, for example ``pfd+_tot_ylow``:

.. code-block:: text

   SN_parallel = -(flow[y+1] - flow[y]) / (J*dx*dy*dz)
   dKparallel_dt = momentum_work_parallel_advection_d+
                   - 1/2*A*V^2*SN_parallel

Include ``momentum_work_pressure_d+`` in this kinetic rate when comparing it
with ``-DivEparallel``. Subtracting the parallel kinetic rate from the total
parallel energy rate gives its contribution to recovered thermal energy.
This includes numerical particle, momentum and energy fluxes; a conservative
total-energy flux need not preserve positive thermal energy. Other transport
and current work also enter the full thermal budget.

On a shifted mesh, take the face difference in field-aligned coordinates and
transform the rate back, or map the upper face into the cell's field-line frame.
Subtracting unaligned neighbor faces at the same stored Z index is valid only
for the Z integral or a Z-uniform state.

Force work must be combined with particle kinetic conversion and energy fluxes.
Pressure-force work is paired with enthalpy transport. Electric work enters
through ion electrical transport and electron current work, together with the
perpendicular exchange. Adding another velocity-times-force energy source for
those terms would count work twice. For friction or particle exchange, thermal
source plus the momentum-work and density-kinetic-work terms gives the
component's total ion energy contribution.

Apply each output's ``conversion`` metadata before comparing SI budgets.
Volume-weighted Z-line integrals are local diagnostics; rank-zero fields alone
are not full-domain integrals. RHS rate fields describe the latest evaluation,
so closely spaced outputs are needed to compare their time integral with the
evolved energy. The ``balance_*`` scalars described below already include MPI
reductions over the simulated domain.

.. _subsec-ion-energy-balances:

Power and particle balances
---------------------------

Lean scalar equation-term integrals are always written by transport and
source components. Outputs carry ``balance_quantity`` and ``balance_term``
attributes; additional terms and RHS rates are saved with diagnostics.
This supports power and particle accounting without storing every 3D flux
or reproducing production operators in Python.

Use xhermes on its ``total-energy`` branch. After running the
``examples/tokamak-3D/turbulence-ion-energy`` example, supply its mesh and run
directory to the analysis script:

.. code-block:: console

   python -m pip install -e external/xhermes
   python examples/tokamak-3D/turbulence-ion-energy/analyse.py \
       --mesh /path/to/grid.nc --data /path/to/run

The run directory needs ``BOUT.inp`` and ``BOUT.dmp.*.nc``; ``BOUT.settings``
is optional. The script reads ``BOUT.inp`` explicitly. Output goes into
``RUN/balance``, or the directory supplied with ``--output``. It writes three
figures:

* ``power-history.pdf``: signed external input, summed Y target power, core
  power, outer (PF + SOL) power, energy accumulation ``-dE/dt``, and imbalance.
  Time is in milliseconds and power in kW; zero is centered on the vertical axis.
* ``power-average.pdf``: duration-weighted means of the same six channels,
  labelled in kW, with colored segments described below. Heating is
  positive/right and cooling negative/left.
* ``energy-history.pdf``: electron thermal and unfloored ion thermal energy in
  J, with ion parallel and perpendicular kinetic energies on a separate J axis.

The mean-power bars retain the six channel totals and use these default segments:

.. list-table:: Mean-power segments
   :header-rows: 1

   * - Channel
     - Segments
   * - External input
     - Ion heating; electron heating
   * - Divertor targets
     - Ion energy; electron energy; electrical work
   * - Core boundary
     - Polarisation power
   * - Outer boundaries (PF + SOL)
     - PF polarisation; SOL polarisation; perpendicular electrical work
   * - Energy accumulation
     - Stored ion energy; electron energy
   * - Imbalance
     - Residual

Electron energy combines thermal and parallel kinetic contributions; electron
kinetic energy remains included without a separate segment. Ion target energy
combines advected enthalpy and parallel kinetic energy with additional ion sheath
heat. Electron target energy includes advected thermal energy, kinetic export
and additional electron sheath heat. Electrical work is counted separately.

Use ``--target-breakdown location`` to color the divertor bar by each physical
target: inner/outer for single-null, or inner/outer lower/upper for double-null.
The mapping follows mesh topology, including reversed inner/outer Y endpoints
in upper-single-null meshes. The native ``_inner`` target suffix denotes an
interior Y cut rather than the inner divertor.
``--target-breakdown process`` instead separates ion advection, electron
advection including kinetic export, additional ion/electron sheath heat, and
electrical work. The default is ``--target-breakdown species``.

Positive and negative segments stack separately from zero, so a row can show
both influx and losses. A short black vertical line marks its signed net power,
with the signed kW value next to the line. All rows use the same symmetric scale,
sized to include the complete stacks. Tiny segments retain their numerical
values even when they cannot be distinguished visually; the script prints
nonzero component means alongside the channel totals.

``xhermes.power_balance_parts(ds, energy, target_breakdown="species")`` returns
the signed mean components as a ``channel``-by-``component`` DataArray in W.
Pass the energy inventory returned by ``xhermes.power_balance``. The helper reads
only scalar ledgers in its additional pass; storage uses endpoint changes in
stored ion energy and combined electron energy. Component sums must reproduce
the existing six mean powers, including their imbalance and any target-export
discrepancy.

The current scalar diagnostics do not separate ion target enthalpy from its
kinetic flux, or perpendicular electrical power between PF and SOL. Radial
``wall_power_*`` diagnostics measure current work with different wall weights
and are not substitutes for the full polarisation or electrical power ledgers.

All ``diagnose`` flags, including ``diagnose_component_sources``, can remain
false. The required ordinary fields are ``Eion``, ``Pe``, ``phi``, ``Tion``,
species densities and parallel momenta (or velocities). Source, target and
regional power scalars are always saved. The loader converts to SI and the
analysis processes one output at a time, excluding physical guards from
domain integrals. Results cover the actual simulated toroidal sector;
they are not multiplied by ``zperiod``.

The helper ``xhermes.power_balance(ds)`` returns interval power histories,
weighted means and energy histories. It supports the example's single ion,
evolved electron pressure/momentum, electrostatic model with conservative
FV polarisation. Use ``phi_solver = fv``, ``chi_solver = fv`` and the
recommended core settings in :ref:`sec-ion_total_energy`: common-core zero
current, surface-mean DC psi and diamagnetic pressures, closed Reynolds AC
current and closed diamagnetic target current. Set each species'
``bndry_flux = false`` and match its ``poloidal_flows`` to the ion-energy
component. Diamagnetic transport must use ``form = divergence`` with
``radial_boundary = closed`` or ``closed_average``; electron pressure uses
the default ``p_div_v = false``. The example's collisions, classical
low-density enhancement, conduction, viscosity and potential damping are
supported. Additional source/transport components and nonzero unclassified
boundary powers are rejected.

For closed-domain ExB transport, a saved ``out_exb`` above the numerical
tolerance ``1e-6 + 1e-10*max(1, |input|, |target power|)`` in W produces a
warning. Analysis aborts if the magnitude exceeds 1000 W for either ion or
electron power, or their sum, at any saved output. The cap applies before
time averaging and to the simulated toroidal sector, so opposite species
contributions or transient peaks cannot
hide an above-threshold individual power. Missing or nonfinite ExB ledgers
remain errors.

The ExB conservation residual stays in the imbalance through the measured
domain-energy change. It is not subtracted again as an accounted physical
boundary loss, and no additional bar is introduced. The script reports the
signed duration-weighted mean and peak magnitude of the summed ExB power;
``xhermes.power_balance`` returns these in ``exb_mean_W`` and
``exb_total_max_W`` attributes, with individual peak magnitudes in
``exb_ion_max_W`` and ``exb_electron_max_W``. Positive ``out_exb`` is an
energy-loss contribution to the otherwise unexplained imbalance. A warning
does not establish that it is a physical boundary flux; for example, a
nonlinear flux evaluated independently on Fourier-shifted grids at a core
twist-shift connection can produce an internal conservation defect.

Stored domain energy is the integral of ``Eion + 1.5*Pe`` plus electron
parallel kinetic energy. Between adjacent outputs, native powers are averaged
and storage is the negative secant energy derivative, at the interval midpoint.
Target, core and outer outward powers enter with minus signs. The imbalance
is the sum of these five signed terms. Means use interval durations, so mean
storage equals the negative endpoint energy change divided by elapsed time.
Two or four targets are identified by their saved mesh-presence ledgers.
Targets include advection, sheath heat, signed electrical work and electron
kinetic corrections, each counted once. Core power is the saved core
polarisation power; outer power is PF plus SOL polarisation and perpendicular
electrical transport under the required closures. Zero summed core work does
not guarantee zero particle-carried core energy transport.

``xhermes.inventory(ds, split_ions=True)`` reconstructs parallel kinetic
energy using the density-floor velocity convention. Perpendicular energy uses
the production X-Z face stencil, including arithmetic metric/coefficient
averages, ``g13`` corner terms, periodic Z and physical wall gradients.
Keep X guards and remove Y guards when loading. The pressure potential psi is
reconstructed from ``Tion`` and densities, with area-weighted core-surface
mean DC guards. ``xhermes.perpendicular_energy(ds, ds.phi)`` instead evaluates
the ExB energy for comparison with pressure/vorticity; the default potential
``phi + psi`` matches total ion energy. Both return SI energy density.
The reference mass defaults to ``average_atomic_mass`` in the ion-energy or
vorticity component, or can be supplied explicitly to the primitive.

The plotted ion thermal energy is the signed remainder of stored ``Eion``
after subtracting independently reconstructed kinetic energies. It is not
clipped to zero. The inventory also returns ``ion_pressure_thermal`` from
recovered pressures, ``ion_reassembled`` from pressure plus kinetic energies,
and ``ion_reconstruction_error`` relative to stored ``Eion``. This exposes
pressure-flooring differences without replacing the conserved storage energy.
Enable ``evolve_vorticity_ion_energy:diagnose = true`` only when a comparison
with the native kinetic fields is wanted.

Pressure-form outputs without ``Eion`` are also supported by
``xhermes.inventory(ds, split_ions=True)``. Ion energy is then assembled from
recovered thermal and reconstructed kinetic energies. The pressure potential
uses ion pressure only, with Neumann guards in the slab case. Saved species
temperatures are used when present; otherwise recovered pressure is calculated
from ordinary saved pressure and density using the production floors.
``ion_pressure_recovery_error`` reports recovered minus raw thermal energy
when raw ion pressures are available. The :ref:`subsec-2d-energy-comparison`
example uses this support to compare the two formulations with a common
``phi + psi`` kinetic diagnostic.

The script reports the discrepancy between summed target advection and
domain-integrated parallel transport. Older outputs missing an upper-Y face
can still be plotted: the missing export remains visible as a large imbalance.
No missing target flux is substituted or assigned to the outer wall.
The general ``xhermes.balance`` and ``xhermes.table`` interfaces retain
particle balances, equation-term diagnostics and optional saved RHS rates.

Bulk terms describe integrated equation sources and exchanges; they must
be checked for cancellation, rather than labelled boundary flux solely to
close a balance. Parallel electrical boundary accounting uses the discrete
centered force/current work identity, whose boundary cross-products differ
from midpoint-potential times midpoint-current at sheaths. The saved
accounting follows the force/current operators actually used in evolution.
Unpaired numerical viscous heating and omitted reservoirs can appear as
power imbalance. Enable electron parallel numerical viscous heating for
a consistent total-energy budget; ion kinetic dissipation is recovered as
heat through Eion.

Radial energy and species particle losses are saved as
``balance_polarisation_drift_<quantity>_radial_polarisation_<region>``, with
``quantity = ion_energy`` or ``particles_<species>`` and
``region = core``, ``pf`` or ``outer``. Inner-X faces are core where their
field line is periodic in Y, and PF otherwise. Positive values denote outward
losses. All three region entries are present, including zeros for absent walls.
Energy entries include boundary work and transported energy. They remain
available with ``diagnose = false``, alongside source, transport, sheath and
electron energy ledgers; no separate wall-channel suite is required.

Apply each field's ``conversion`` attribute when reading normalized outputs.
Use output differences for energy-content rates; instantaneous saved RHS rates
require ``diagnose = true``. Rate fields are local until volume-integrated;
the scalar ledgers are already MPI reductions over the simulated domain.

Analysis tools must recognise the ``core``, ``pf``, ``outer`` radial ledger names.
For tools that report a single inner-wall term, sum ``core + pf``. This is a
reporting split of the existing total transport, not an additional power loss.

Validation
----------

The integrated ``ion-energy`` test uses ``hermes-3`` to check closed conservation,
recovery sources and wall/target boundaries. Its wall cases cover core,
private-flux and outer-wall regions, nonorthogonal and shifted geometry,
MPI decompositions and checkpoint restart. Checks include energy and particle
ledgers, kinetic-energy reconstruction, shifted parallel target export,
diamagnetic summation by parts and summed wall work.

See :ref:`subsec-ion-energy-tests` for property and continuum coverage.
