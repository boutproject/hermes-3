.. _sec-boundary_conditions:

Boundary conditions
-------------------

Boundary conditions in Hermes-3 are applied at several levels:

Fundamental boundary conditions
   These are implemented in BOUT++ and typically default to dirichlet(0)
   with some exceptions.

Component-set boundary conditions
  Individual components, such as ``sheath_boundary``, will override
  the fundamental BCs, for example to set a Bohm condition and
  extrapolate to the wall.

Generally speaking, it shouldn't be necessary to change any fundamental
boundary conditions, as they are handled by the components. A notable
exception to this is at the radial boundaries, which default to ``Neumann``
(zero gradient), preventing any cross-field transport. This can be
set to ``dirichlet(value)`` to set a constant value for a particular quantity.
The outer radial boundary can be set to ``decaylength(value)`` to allow
losses according to a far-SOL decay length, see below for details.
Eventually, a component will be added to handle this at a higher level.

Fundamental boundary conditions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

BOUT++ provides a number of fundamental boundary conditions including:

- dirichlet(x): boundary set to constant value of `x`
- neumann: boundary set to zero gradient
- free_o2: boundary set by linear extrapolation (using 2 points)
- free_o3: boundary set by quadratic extrapolation (using 3 points)

These can be set on different parts of the domain using the keywords
`core`, `sol`, `pf`, `lower_target`, `upper_target`, `xin`, `xout`, `yup`, `ydown` and `bndry_all`.

The boundary conditions can also be applied over a finite width as well as relaxed over a specified timescale.

These boundary conditions are implemented in BOUT++, and therefore have no access to
the normalisations within Hermes-3 and so must be used in normalised units.
Please see the `BOUT++ documentation
<https://bout-dev.readthedocs.io/en/latest/user_docs/boundary_options.html>`__ for more detail,
including the full list of boundary conditions and more guidance on their use.
In case the documentation is incomplete or insufficient, please refer to the
`BOUT++ boundary condition code
<https://github.com/boutproject/BOUT-dev/blob/cbd197e78f7d52721188badfd7c38a0a540a82bd/src/mesh/boundary_standard.cxx>`__
.


Currently, there is only one additional simple boundary condition implemented in Hermes-3.
:code:`decaylength(x)` sets the boundary according to a user-set radial decay length.
This is a commonly used setting for plasma density and pressure in the tokamak SOL boundary in 2D and 3D but is not applicable in 1D.
Note that this must be provided in normalised units just like the BOUT++ simple boundary conditions.

The below example for a 2D tokamak simulation sets the electron density to a constant value of :math:`1e20^{-3}` in the core and
sets a decay length of 3mm in the SOL and PFR regions, while setting the remaining boundaries to ``neumann``.
Example settings of the fundamental normalisation factors and the calculation of the derived ones is provided
in the ``hermes`` component which can be accessed by using the ``hermes:`` prefix in any other component in the input file.

.. code-block:: ini

   [hermes]
   Nnorm = 1e17  # Reference density [m^-3]
   Bnorm = 1   # Reference magnetic field [T]
   Tnorm = 100   # Reference temperature [eV]
   qe = 1.60218e-19   # Electron charge
   Mp = 1.67262e-27   # Proton mass
   Cs0 = sqrt(qe * Tnorm / Mp)   # Reference speed [m/s]
   Omega_ci = qe * Bnorm / Mp   # Reference frequency [1/s]
   rho_s0 = Cs0 / Omega_ci   # Refence length [m]

   [Ne]
   bndry_core = dirichlet(1e20 / hermes:Nnorm)
   bndry_sol = decaylength(0.003 / hermes:rho_s0)
   bndry_pf = decaylength(0.003 / hermes:rho_s0)
   bndry_all = neumann()

.. _sec-radial_boundary_fluxes:

Radial boundaries and ExB advection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The radial boundary conditions on the density set the diffusive flux
through the radial (X) boundaries, for example in ``anomalous_diffusion``
(see :ref:`sec-anomalous_diffusion`). The :math:`E\times B` advection
of density, momentum and energy through these boundaries also depends
on the boundary condition on the potential.
This applies with the default ``bndry_flux = true``. The components
that include :math:`E\times B` advection (``evolve_density``,
``evolve_momentum``, ``evolve_pressure``, ``evolve_energy``,
``vorticity`` and ``relax_potential``) each have this option; with
``bndry_flux = false`` the component omits the :math:`E\times B` flux
through the X boundaries, regardless of the boundary condition on the
potential.

The radial :math:`E\times B` velocity on an X cell face is calculated
from the difference in Z of the potential at the two corners of the
face, where each corner value is the average over the four cells that
share that corner. On a radial boundary face these are the last cells
inside the domain and the guard cells. If the potential on the boundary
face (the average of the guard cell and the last interior cell) is the
same at all Z, the radial :math:`E\times B` velocity on that face is
zero to rounding error: the Z component of the electric field vanishes
on the boundary, as at a conducting wall. The X-Z part of the
:math:`E\times B` advection then carries no particles, momentum or
energy through the boundary, whatever boundary condition is set on the
density.

This is the case with ``vorticity:phi_boundary_relax = true``, which at
each Y sets the boundary value of the potential to the same value at all
Z, relaxing towards the Z average of the potential in the cells next to
the boundary, and with any other boundary condition that fixes the
potential on the boundary face to a value that does not depend on Z.
When ``diamagnetic_polarisation`` is enabled (the default), the
``vorticity`` component solves for :math:`\phi + \hat{p}/\overline{n}`
(see :ref:`sec-vorticity`), so a Dirichlet boundary condition of its
Laplacian solver applies to this sum, not to :math:`\phi` alone.

If ``poloidal_flows`` is enabled (the default), the X-Y part of the
:math:`E\times B` advection also has a radial component. It is
proportional to the Y derivative of the potential and to
:math:`g^{xx}g^{yz}`, so it is zero where :math:`g^{yz} = 0`.

With such a potential boundary condition, radial particle losses must
come from other cross-field fluxes, for example the diffusive flux of
``anomalous_diffusion``, set on each species that should be lost,
together with a density boundary condition that gives a density
gradient across the boundary face (for example ``dirichlet`` or
``decaylength``; ``neumann`` gives zero diffusive flux). The sheath
boundary components (``sheath_boundary``, ``sheath_boundary_simple``,
``sheath_boundary_insulating``) only set the Y boundaries.

Recycling at the SOL and PFR edges (``sol_recycle`` and ``pfr_recycle``
of the ``recycling`` component, see :ref:`sec-recycling`) is calculated
from ``particle_flow_xlow`` of the recycled species. This flow is
currently set only by ``anomalous_diffusion``; it does not include the
:math:`E\times B` flux.


Sheath
~~~~~~~~~~~~~~~
Hermes-3 includes additional boundary conditions whose complexity requires their implementation
as components. They may overwrite simple boundary conditions and must be set in the same way as other components.

.. _sec-sheath_boundary_simple:

sheath_boundary_simple
^^^^^^^^^^^^^^^^^^^^^^

This is a top-level component which determines the conditions and sources at the divertor target.
First, density, temperature and pressure are extrapolated into the target boundary.
The extrapolation method for each can be user set, e.g. `density_boundary_mode`. At the moment,
the available modes are:

- 0: LimitFree
   An exponential extrapolation for decreasing quantities and a Neumann boundary for increasing
   quantities. It is inconsistent between increasing and decreasing values and is not recommended
   unless you have a reason to use it - it's legacy behaviour.

- 1: ExponentialFree
   An exponential extrapolation. It is more consistent than LimitFree and has the advantage of
   inherently preventing negative values at the target. This is the default and is recommended for most cases.
   It is defined as :math:`guard = (last)^2 / previous`

- 2: LinearFree
   A linear extrapolation. It can lead to negative values at the target. However, it is the most
   consistent (the linear extrapolation is what second order differencing reduces to at the wall) and has been shown to
   reduce "zigzags" or "squiggles" near the target which are common in cell centered codes. Use only
   if you have a particular reason to care about this.
   It's defined as :math:`guard = 2 * last - previous`.

In the above definitions, `last`, `previous` and `guard` refer to the final domain cell, the penultimate
domain cell and the guard cell respectively. The value at the target is defined to be
an interpolation between the last and guard cells, i.e:

.. math::
   \begin{aligned}
   target = (last + guard)/2
   \end{aligned}

After the initial extrapolation, the sheath velocity is set to greater or equal to Bohm speed as according
to Stangeby, eq. 2.55b, with temperature in eV:

.. math::
   \begin{aligned}
   v_{i}^{sheath} \geq [(e T_{e} + \gamma e T_{i})/m_{i}]^{1/2}
   \end{aligned}

where :math:`\gamma` is the ion polytropic coefficient, which is set to 1 by default as per SOLPS-ITER.
The electron velocity is calculated from the potential:

.. math::
   \begin{aligned}
   \phi^{sheath} &= T_{e} \  ln \biggl[ \sqrt{ T_{e} / (2 \pi m_e) \cdot (1 - G_{e}) \cdot n_{e} / \Gamma_{i}^{tot}} \biggr]   \\
   v_{e}^{sheath} &= -\sqrt{ T_{e} / 2 \pi m_e} \cdot (1-G_{e}) \cdot e^{(- \frac{\phi_{sheath} - \phi_{wall}} {T_{e}})}
   \end{aligned}

Where :math:`\Gamma_{i}^{tot}` is the total ion particle flux across all species, :math:`G_{e}` is the electron secondary
emission coefficient (default 1) and :math:`\phi_{wall}` is the wall potential (default 0). Both can be user-set through the
options `secondary_electron_coef` and `wall_potential`, respectively.


Hermes-3 allows the pressure and momentum equations to advect internal and
kinetic energy out of the sheath, but disables the conduction term, so before applying any sheath boundary condition,
the "underlying" sheath heat flux is:

.. math::
   \begin{aligned}
   q_{i}^{sheath} &= n_{i} v_{i} (\frac{5}{2} e T_{i}n_{i} + \frac{1}{2} m_i v_{i}^{2})

   q_{e}^{sheath} &= n_{e} v_{e} (\frac{5}{2} e T_{e}n_{e} + \frac{1}{2} m_e v_{e}^{2})
   \end{aligned}

With both of the above definitions following Stangeby (eqns. 9.61 and 9.63) with the addition of electron kinetic
energy, and where each variable is evaluated at the sheath (target). Continuing from Stangeby (eqs. 2.89 and 2.94),
the above can be represented as the internal energy multiplied by the sheath heat transfer coefficient:

.. math::
   \begin{aligned}
   q_{i}^{sheath} &= n_{i} v_{i} \gamma_{i} (e T_{i}n_{i})
   q_{e}^{sheath} &= n_{e} v_{e} \gamma_{e} (e T_{e}n_{e})
   \end{aligned}

Where :math:`\gamma_{i}` and :math:`\gamma_{e}` are the **total** ion and electron sheath heat transfer coefficients
and are user set through the options `gamma_i` and `gamma_e`. The easiest way to calculate the sheath heat flux leaving the model
is to use this form of the equations.

Assuming :math:`T_e = T_i`, the "underlying" heat flux corresponds to :math:`\gamma_{i} = 3.5` and :math:`\gamma_{e} = 3.5`.
In order to facilitate a user-set total gamma, `sheath_boundary_simple` creates a heat sink (or source)
based on the difference between the required and "underlying" coefficient:

.. math::
   \begin{aligned}
   q_{i}^{additional} &= \gamma_i T_i n_i v_i - (2.5 T_{i} + \frac{1}{2} m_i v_{i}^{2}) n_{i} v_{i}

   q_{e}^{additional} &= \gamma_e T_e n_e v_e - (2.5 T_{e} + \frac{1}{2} m_e v_{e}^{2}) n_{e} v_{e}
   \end{aligned}

The sheath ion particle flux is facilitated through the underlying density equation advecting density out of the domain:

.. math::
   \begin{aligned}
   \Gamma_{i}^{sheath}&= n_{i} v_{i}
   \end{aligned}

If recycling is enabled, a corresponding recycled neutral particle source is set up in the `recycling` component.

**Usage and other options**

To enable the boundary condition, add `sheath_boundary_simple` to the list of components. The settings are
accessed through the component header. Use the `lower_y` and `upper_y` flags to enable the boundary on each
end of the domain, where `lower` and `upper` refer to the start and end of the poloidal index space, respectively:

.. code-block:: ini

   [hermes]
   components = d+, sheath_boundary_simple

   [d+]
   type = noflow_boundary

   noflow_lower_y = true   # This is the default
   noflow_upper_y = false  # Turn off no-flow at upper y for d+ species

   [sheath_boundary_simple]
   lower_y = false         # Turn off sheath lower boundary for all species
   upper_y = true

It can be useful to run the code without neutrals/recycling in order to simplify the physics, e.g. for debugging.
However, just disabling ``recycling`` would result in mach flows throughout the whole domain due to the lack of the
neutral source. To avoid this, you can set ``no_flow = true`` under ``sheath_boundary_simple``. This will set the ion
velocity to zero for the particle flux but will keep it at the :math:`v_i \geq c_{bohm}` condition for the heat flux.

By default, the Bohm condition is imposed on the target by the Lax flux. This allows the code to have a small amount
of slack, resulting in a not-perfectly-exact setting but a smoother and more stable solution. For debugging, you can
disable this behaviour and fix the Bohm condition explicitly. This can be done by setting ``fix_momentum_boundary_flux``
to ``true`` in the `evolve_pressure` component. Note that this has been observed to increase numerical oscillations near
the boundary and is not recommended.

.. _sheath_boundary:

sheath_boundary
^^^^^^^^^^^^^^^

This component is required to calculate correct sheath heat transfer coefficients considering multiple main ions
based on Tskhakaya 2005. As this component is more complex, the development may lag behind `sheath_boundary_simple`.

In addition to a constant effective electron secondary emission coefficient :math:`G_e` (set by
``secondary_electron_coef``), ``sheath_boundary`` optionally supports **ion-induced secondary electron emission**
(IISEE) through an energy-dependent yield model.

Ion-induced secondary electron emission
""""""""""""""""""""""""""""""""""""""

When IISEE is enabled (``ion_ee_gamma_max > 0``), the floating/sheath potential at the target is computed
*self-consistently* by iterating the sheath drop :math:`\Delta\phi = \phi - \phi_{wall}` because the IISEE yield
depends on the ion impact energy, which itself depends on :math:`\Delta\phi`.

The iteration solves the (local) current balance in the form

.. math::
   (1 - G_e)\,v_{te}\,\exp(-\Delta\phi/T_e)
   = \sum_i Z_i \Gamma_i/n_e + \sum_i \gamma_i(E_i)\,\Gamma_i/n_e

where :math:`v_{te}=\sqrt{T_e/(2\pi m_e)}` and the ion impact energy is taken as

.. math::
   E_i = \tfrac{1}{2}\left(T_i + m_i v_i^2\right) + Z_i\,\Delta\phi

with all quantities in Hermes-3 normalised units (eV-normalised temperatures and potentials).

The IISEE yield curve used is the same one applied later to modify the electron particle flux at the wall:
it smoothly turns on around a threshold energy, rises towards a maximum, then rolls over at high energy.

Notes and limitations:

- The electron-induced emission coefficient ``secondary_electron_coef`` (:math:`G_e`) is a constant effective value.
- Extremely strong emission regimes where an inverse sheath would form are not explicitly modelled; the behaviour is
  also affected by ``floor_potential`` (used elsewhere in the component when computing sheath values at the wall).

IISEE options
"""""""""""""

Enable IISEE and control the yield curve with:

- ``ion_ee_gamma_max``: maximum ion-induced secondary electron emission coefficient. Default ``-1`` (disabled).
- ``ion_ee_E_th``: threshold energy [eV] for IISEE. Default ``50``.
- ``ion_ee_E_max``: energy [eV] of maximum IISEE yield. Default ``5000``.
- ``ion_ee_p``: shape factor controlling the rise/rollover. Default ``1``.

The yield as a function of the ion impact energy :math:`E_i` is

.. math::
   \gamma_i(E_i) =
   \frac{1}{2}\left[1 + \tanh\left(\frac{E_i - E_{th}}{0.3\,E_{th}}\right)\right]
   \gamma_{max}
   \left(\frac{E_i}{E_{max}}\right)^{p}
   \exp\left(p\left[1 - \frac{E_i}{E_{max}}\right]\right)

where :math:`\gamma_{max}` is set by ``ion_ee_gamma_max``, :math:`E_{th}` by ``ion_ee_E_th``,
:math:`E_{max}` by ``ion_ee_E_max``, and :math:`p` by ``ion_ee_p``.


Bohm condition smoothing
""""""""""""""""""""""""
The Bohm condition is applied to the ion velocity at the sheath, allowing for supersonic flow via

.. math::
   v_{\parallel,i}^{sheath} = \max\left(C_s, v_{\parallel,i}\right)

where :math:`C_s` is the sound speed and :math:`v_{\parallel,i}>0` here results in flow into the sheath. This function
is non-smooth at :math:`v_{\parallel_i}^{sheath} = C_s`, which can pose problems for the implicit solver
(e.g. in 3D turbulence simulations), resulting in slow convergence. The solution is to smooth the transition to
supersonic flow using a modified Bohm condition,

.. math::
   v_{\parallel,i}^{sheath} = \frac{1}{2}\left(C_s + v_{\parallel,i} + \sqrt{(C_s - v_{\parallel,i})^2 + (\delta C_s)^2 } \right)

where :math:`\delta` is a smoothing factor. For :math:`\delta=0` (the default), no smoothing is applied. For :math:`\delta>0`,
this function does result in higher fluxes into the sheath for :math:`v_{\parallel_i}^{sheath}` close to the threshold by a
maximum factor of :math:`\delta/2`. In practice only very moderate smoothing is required, :math:`\delta \sim 0.005`

This setting is controlled in the input file using `bohm_smoothing`:


.. code-block:: ini

   [sheath_boundary]
   bohm_smoothing = 0.005


.. _sec-sheath_boundary_insulating:

sheath_boundary_insulating
^^^^^^^^^^^^^^^^^^^^^^^^^^

WIP



.. _sec-recycling:

Recycling
~~~~~~~~~

This component calculates the flux of a species into a boundary
due to recycling of flow out of the boundary of another species.

The boundary fluxes might be set by sheath boundary conditions,
which potentially depend on the density and temperature of all species.
Recycling therefore can't be calculated until all species boundary conditions
have been set. It is therefore expected that this component is a top-level
component (i.e. in the `Hermes` section).

Recycling has been implemented at the target, the SOL edge and the PFR edge.
Each is off by default and must be activated with a separate flag. Each can be
assigned a separate recycle multiplier and recycle energy.

.. warning::
   For recycling and pumping to work, there must be some incident particle flow on the wall.
   Example setups where there is no flow to the boundary include the use of `noflow_boundary` for the
   targets, and `Neumann` boundary conditions for the radial boundaries.
   At the SOL and PFR edges, the incident flow is taken from
   ``particle_flow_xlow``, which does not include the :math:`E\times B`
   flux (see :ref:`sec-radial_boundary_fluxes`).


Configuring thermal recycling
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A simple and commonly used way to model recycling is to assume it is fully thermal,
i.e. that every incident ion recombines into a neutral molecule and thermalises with the surface
before becoming re-emitted. Hermes-3 does not yet have a hydrogenic molecule model, and so
the molecules are assumed to instantly dissociate at the Franck-Condon dissociation temperature of 3.5eV.

In order to set this up, the chosen species must feature an outflow through the boundary - any cells
with an inflow have their recycling source set to zero. If a sheath boundary condition
is enabled, then this is automatically satisfied at the target through the Bohm condition.
If it is not enabled, then the target boundary must be set to `free_o2`, `free_o3` or `decaylength` to
allow an outflow.

The recycling component has a `species` option, that is a list of species
to recycle. For each of the species in that list, `recycling` will look in
the corresponding section for the options `recycle_as`, `recycle_multiplier`
and `recycle_energy` for each of the three implemented boundaries. Note that
the resulting recycling source is a simple
multiplication of the outgoing species flow and the multiplier factor.
This means that recycling ``d+`` ions into ``d2`` molecules would require a multiplier
of 0.5 to maintain a particle balance in the simulation.

For example, recycling ``d+`` ions into ``d`` atoms with a recycling fraction
of 0.95 at the target and 1.0 at the SOL and PFR edges.
Each returning atom has an energy of 3.5eV:

.. code-block:: ini

   [hermes]
   components = d+, d, sheath_boundary, recycling

   [recycling]
   species = d+   # Comma-separated list of species to recycle

   [d+]
   recycle_as = d         # Species to recycle as

   target_recycle = true
   target_recycle_multiplier = 0.95 # Recycling fraction
   target_recycle_energy = 3.5   # Energy of recycled particles [eV]

   sol_recycle = true
   sol_recycle_multiplier = 1 # Recycling fraction
   sol_recycle_energy = 3.5   # Energy of recycled particles [eV]

   pfr_recycle = true
   pfr_recycle_multiplier = 1 # Recycling fraction
   pfr_recycle_energy = 3.5   # Energy of recycled particles [eV]

Allowing for fast recycling
^^^^^^^^^^^^^^^^^^^^^^^^^^^

In reality, a fraction of incident ions will undergo specular reflection off the surface and
preserve a fraction of their energy. In the popular Monte-Carlo neutral code EIRENE, the
fast recycling fraction and the energy reflection factor are provided by the `TRIM database <https://www.eirene.de/old_eirene/html/surface_data.html>`_
as a function of incident angle, surface material and incident particle energy.
Studies found that sheath acceleration can make the ion angle relatively consistent, e.g. 60 degrees; in (`Jae-Sun Park et al 2021 Nucl. Fusion 61 016021 <https://iopscience.iop.org/article/10.1088/1741-4326/abc1ce>`_).

The recycled heat flux is:

.. math::

   \begin{aligned}
   \Gamma_{E_{n}} &= R \times (R_{f} \alpha_{E} \Gamma_{E_{i}}^{sheath}  + (1 - R_{f}) T_{R} \Gamma_{N_{i}})) \\
   \end{aligned}

Where :math:`R` is the recycle multiplier, :math:`R_{f}` is the fast reflection fraction, :math:`\alpha_{E}` is the energy reflection factor,
:math:`\Gamma_{E_{i}}^{sheath}` is the incident heat flux from the sheath boundary condition, :math:`T_{R}` is the recycle energy and :math:`\Gamma_{N_{i}}` is the incident ion flux.

.. warning::
   Fast recycling is currently only compatible with `sheath_boundary_simple` and not `sheath_boundary`
   or `sheath_boundary_insulating`. This is due to `sheath_boundary` and `sheath_boundary_insulating`
   not featuring a sheath ion heat transmission coefficient setting, which is necessary to recalculate
   the sheath incident ion heat flux for fast recycling.
   This will be resolved in the near-term when all three sheath boundary conditions are merged and feature
   a consistent user options set.

:math:`R_{f}` and :math:`\alpha_{E}` can be set as in the below example. They can also be set to different values for the SOL and PFR by replacing
the word "target" with either "sol" or "pfr".

.. code-block:: ini

   [d+]
   recycle_as = d         # Species to recycle as

   target_recycle = true
   target_recycle_multiplier = 0.95 # Recycling fraction
   target_recycle_energy = 3.5   # Energy of recycled particles [eV]
   target_fast_recycle_energy_factor = 0.70
   target_fast_recycle_fraction = 0.80

Neutral pump
^^^^^^^^^^^^^^^

The recycling component also features a neutral pump which has now been implemented for the SOL, PFR
as well as the target. The pump represents a solid surface which can absorb both plasma and neutrals,
and so cannot be set up without recycling being enabled on the host boundary. When the pump is enabled,
on a recycling surface:

- The recycling fraction in the pump region is set to the pump multiplier
- In addition to recycling, there is now an additional sink of neutrals

.. warning::
   The pump requires recycling to be enabled on the relevant boundary region.

The additional neutral sink due to the pump :math:`\Gamma_{N_{n}}^{loss}`
is calculated by multiplying the incident neutral flux :math:`\Gamma_{N_{n}}^{incident}` by the fraction
of neutrals which are not reflected :math:`(1-M_{p})`. The pump multiplier also affects the ions
by overriding the ion recycle multiplier on that surface.

.. math::

   \begin{aligned}
   \Gamma_{N_{n}}^{loss} &= (1 - M_{p}) \times \Gamma_{N_{n}}^{incident} \\
   \Gamma_{N_{n}}^{incident} &= N_{n} v_{th} = N_{n} \frac{1}{4} \sqrt{\frac{8 T_{n}}{\pi m_{n}}} \\
   \end{aligned}

The thermal velocity formulation is for a static maxwellian in 1D (see Stangeby p.64, eqns 2.21, 2.24)
and the temperature is in `eV`.

The heat loss rate :math:`\Gamma_{E_{n}}` is calculated as:

.. math::

   \begin{aligned}
   \Gamma_{E_{n}}^{loss} &= (1 - M_{p}) \times \Gamma_{E_{n}}^{incident} \\
   \Gamma_{E_{n}}^{incident} &= \gamma T_{n} N_{n} v_{th} = 2 T_{n} N_{n} \frac{1}{4} \sqrt{\frac{8 T_{n}}{\pi m_{n}}} \\
   \end{aligned}

Where the incident heat flux is for a static maxwellian in 1D (see Stangeby p.69, eqn 2.30).

A cell must satisfy the following conditions to be considered part of the pump:
 1. Is the final domain cell before the guard cells
 2. Is on the SOL or PFR edge
 3. Has a `is_pump` value of 1

The field `is_pump` must be created by the user and added to the grid file as a `Field2D`.

Diagnostic variables and settings
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. note::
   All recycling settings are in the ion header (e.g. ``[d+]``), including pump settings.

Diagnostic variables for the recycled particle and energy fluxes are provided separately for the targets, and the
SOL/PFR region (grouped together as `wall`, e.g. `Sd_wall_recycle`). The pump diagnostics are provided in the form
of neutral particle and energy losses due to the pump, e.g. `Sd_pump` and `Ed_pump`, which correspond to
:math:`\Gamma_{N_{n}}^{loss}` and :math:`\Gamma_{E_{n}}^{loss}` respectively. The pump recycle multiplier is
set by the `pump_multiplier` option, and recycling coefficients by `target_recycle_multiplier`, etc.
The pump and recycling surfaces can be enabled or disabled using `target_recycle`, `sol_recycle`, `pfr_recycle`
and `neutral_pump` flags.



.. doxygenstruct:: Recycling
   :members:

.. _sec-neutral_bc:

Neutrals
~~~~~~~~~~~~~~~

.. _sec-1d_neutral_bc:

1D boundary conditions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
In 1D, neutral density, pressure and momentum equations are implemented through the same components as plasma, i.e. `evolve_density`,
`evolve_pressure` and `evolve_momentum`.
The optional `neutral_parallel_diffusion` component is responsible
for emulating cross-field diffusion. Boundary conditions on the evolved variables are set by the `noflow_boundary` component (see
:ref:`sec-noflow_boundary`).
Note that sources related to recycling and neutral wall reflection are calculated in the same way across all dimensionalities
in the `recycling` and `neutral_boundary` components, respectively.

.. _sec-neutral_mixed_bc:

2D/3D boundary conditions (neutral_mixed)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

`neutral_mixed` allows user-settable boundary conditions for neutral density, pressure, temperature, velocity and momentum
as well as the cross-field diffusion coefficients `Dnn`, `kappa_n` and `eta_n`. On Y boundaries with the sheath present
(i.e. if `sheath_ydown` or `sheath_yup` are true), these are overridden with hardcoded sheath boundary conditions which
are currently not user-settable.

By default, `neutral_mixed` does not allow any losses of density, pressure or momentum through boundaries.
Note that neutral reflection losses are handled as sources by the `neutral_boundary` component, while recycling sources
are implemented in the `recycling` component.

The default settings are:

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 60

   * - Field
     - Default
     - Default (sheath)
     - Notes
   * - ``Dnn``, ``kappa_n``, ``eta_n``
     - ``neumann``
     - ``dirichlet(0)``
     - ``kappa_n`` and ``eta_n`` inherit ``Dnn`` setting by default, but ``kappa_n`` and ``eta_n`` are additionally zeroed at the sheath by default.
   * - ``N``
     - ``neumann``
     - ``free_o2``
     - The density is additionally floored to 0 at the sheath.
   * - ``P``, ``T``
     - ``neumann``
     - ``neumann``
     - Disables conduction and pressure advection across all boundaries.
   * - ``V``, ``NV``
     - ``neumann``
     - ``dirichlet(0)``
     - Disables viscosity through radial boundaries. Disables advection of N, P and NV through target.

Allowing conduction and viscosity through the sheath boundary (defined by whether ``sheath_ydown`` or ``sheath_yup`` is set)
is controlled using the ``zero_sheath_conductivity`` and ``zero_sheath_viscosity`` settings, both defaulting to ``true``.


The transport of particles, energy or momentum through the core,
SOL or PFR boundaries can be enabled by changing the radial boundary conditions.

Since radial advective transport is driven by pressure diffusion, enabling radial boundary fluxes requires:

- A positive diffusion coefficient at the boundary (met by default thanks to the `neumann` on the coefficients)
- A non-zero pressure gradient through the boundary (unmet by default thanks to the `neumann` on evolved variables)

A non-zero gradient at the boundary can be achieved with several boundary conditions, including `dirichlet`, `free_o2` or `decaylength`.
Care must be taken to ensure consistent behaviour across all evolved equations; a non-zero pressure gradient
will allow the advection of density, pressure and momentum irrespective of the density and momentum boundary conditions.
Separately from this, conduction and viscosity through the boundary can be enabled through a non-zero boundary condition
in the temperature and velocity, respectively.


.. _sec-neutral_boundary:

neutral_boundary
^^^^^^^^^^^^^^^^

Sets Y (sheath/target) boundary conditions on neutral particle
density, temperature and pressure. A no-flow boundary condition
is set on parallel velocity and momentum. It is a species-specific
component and so goes in the list of components for the species
that the boundary condition should be applied to.

Just like ions can undergo fast and thermal recycling, neutrals can undergo fast or thermal
reflection at the wall. In edge codes using the kinetic neutral code EIRENE, this is typically
controlled by the `TRIM database <https://www.eirene.de/old_eirene/html/surface_data.html>`_.
Hermes-3 features a simpler implementation for a constant, user-set fast reflection fraction :math:`R_{f}`
and energy reflection coefficient :math:`\alpha_{n}` based on the approach in the thesis of D.Power 2023.

The two types of reflection are as follows:

- Fast reflection, where a neutral atom hits the wall and reflects having lost some energy,
- Thermal reflection, where a neutral atom hits the wall, recombines into a molecule, and then
  is assumed to immediately dissociate at the Franck Condon dissociation temperature
  (3eV by default).

They are both implemented as a neutral energy sink calculated
from the cooling heat flux :math:`Q_{cool}`:

.. math::
   \begin{aligned}
   Q_{cool} &= Q_{inc} - Q_{fast_refl} - Q_{th_refl}  \\
   Q_{incident} &= 2n_{n} T_{n} v_{th}^{x}  \\
   Q_{fast} &= 2n_{n} T_{n} v_{th}^{x} (R_{f} \alpha_{n}) \\
   Q_{thermal} &= T_{FC} n_{n} v_{th}^{x} (1 - R_{f}) \\
   v_{th}^{x} &= \frac{1}{4}\sqrt{\frac{8k_{B}T_{n}}{\pi m_{n}}}
   \end{aligned}

Where :math:`Q_{incident}` is the neutral heat flux incident on the wall, :math:`Q_{fast}` is the
returning heat flux from fast reflection, :math:`Q_{thermal}` is the returning heat flux from thermal reflection
and :math:`T_{FC}` is the Franck-Condon dissociation temperature, set in eV with the option
``thermal_refl_temperature`` (default 3eV). The same value is used at all walls (target, SOL and PFR).
Note that the fast and incident heat flux are both of a Maxwellian distribution, and so their
formula corresponds to the 1 dimensional static Maxwellian heat flux and :math:`v_{th}^{x}` the
corresponding 1D static Maxwellian thermal velocity (Stangeby p.69).
The thermal heat flux represents a monoenergetic distribution at :math:`T_{n}=T_{FC}` and
is therefore calculated with a simpler formula.


Since different regions of the tokamak feature different incidence angles and may feature
different materials, the energy reflection coefficient and the fast reflection fraction
can be set individually for the target, PFR and SOL walls. The default values are 0.75
for :math:`\alpha_{n}` and 0.8 for :math:`R_{r}` and correspond to approximate values for
tungsten for incidence angles seen at the target. (Power, 2023)

Here are the options set to their defaults. Note that the SOL and PFR are set to have no
reflection by default so that it is compatible with a model of any dimensionality which has a target.

.. code-block:: ini

   [hermes]
   components = d

   [d]
   type = ... , neutral_boundary

   neutral_boundary_sol = true
   neutral_boundary_pfr = true
   neutral_boundary_upper_y = true
   neutral_boundary_lower_y = true

   target_energy_refl_factor = 0.75
   sol_energy_refl_factor = 0.75
   pfr_energy_refl_factor = 0.75

   target_fast_refl_fraction = 0.80
   sol_fast_refl_fraction = 0.80
   pfr_fast_refl_fraction = 0.80

   thermal_refl_temperature = 3.0  # Franck-Condon temperature [eV]

.. doxygenstruct:: NeutralBoundary
   :members:


Others
~~~~~~~~~~~~~~~
.. _sec-noflow_boundary:

noflow_boundary
^^^^^^^^^^^^^^^

This is a species component which imposes a no-flow boundary condition
on y (parallel) boundaries.

- Zero-gradient boundary conditions are applied to `density`,
  `temperature` and `pressure` fields, if they are set.
- Zero-value boundary conditions are applied to `velocity` and
  `momentum` if they are set.

By default both yup and ydown boundaries are set, but can be turned
off by setting `noflow_lower_y` or `noflow_upper_y` to ``false``.

Example: To set no-flow boundary condition on an ion ``d+`` at the lower
y boundary, with a sheath boundary at the upper y boundary:

.. code-block:: ini

   [hermes]
   components = d+, sheath_boundary

   [d+]
   type = noflow_boundary

   noflow_lower_y = true   # This is the default
   noflow_upper_y = false  # Turn off no-flow at upper y for d+ species

   [sheath_boundary]
   lower_y = false         # Turn off sheath lower boundary for all species
   upper_y = true

Note that currently `noflow_boundary` is set per-species, whereas
`sheath_boundary` is applied to all species. This is because sheath
boundary conditions couple all charged species together, and doesn't
affect neutral species.

The implementation is in `NoFlowBoundary`:

.. doxygenstruct:: NoFlowBoundary
   :members:


Sources
-------------------

Applying sources using the input file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The simplest way to implement a source in one of the Hermes-3 equations is through the input file.
This is done by defining an array representing values of the source across the entire domain
using the BOUT++ input file syntax (see `BOUT++ documentation
<https://bout-dev.readthedocs.io/en/latest/user_docs/bout_options.html>`__).

Sources are available for the density, pressure and momentum equations, and are prescribed under
a header corresponding to the chosen equation and species.

For example, this is how a pressure source is prescribed in the 1D-recycling example. First the domain and grid
are defined using input file functions. This creates a 400 element 1D grid with a length of 30m and an X-point at the 10m mark.
The grid increases in resolution towards the target, with a minimum grid spacing of 0.1 times the average grid spacing:

.. code-block:: ini

   [mesh]
   # 1D simulation, use "y" as the dimension along the fieldline
   nx = 1
   ny = 400   # Resolution along field-line
   nz = 1
   length = 30           # Length of the domain in meters
   length_xpt = 10   # Length from midplane to X-point [m] (i.e. this is where the source ends)

   dymin = 0.1  # Minimum grid spacing near target, as fraction of average. Must be > 0 and < 1

   # Parallel grid spacing — grid refinement near the divertor target (which is where the interesting
   # stuff happens)
   dz = 1
   dy = (length / ny) * (1 + (1-dymin)*(1-y/pi))

   # Calculate where the source ends in grid index (i.e. at the X-point)
   source = length_xpt / length
   y_xpt = pi * ( 2 - dymin - sqrt( (2-dymin)^2 - 4*(1-dymin)*source ) ) / (1 - dymin)

And here is how the calculated geometric information is used to prepare a pressure source. The user
inputs a parallel heatflux in :math:`W/m^2`, or Watts per cross-sectional flux tube area.
This is converted to a pressure flux in :math:`Pa/{m^2s}` by the :math:`2/3` factor, and then
converted to a pressure source in :math:`Pa/{m^3s}` by dividing by the length of the heating region ``mesh:length_xpt``.
Note that this assumes a constant cross-sectional area, i.e. :math:`dx = dz = J = 1` due to the fact this
is a 1D simulation. Note that ``dz`` is actually :math:`2 \pi` by default, and must be set to 1 in the input file for
this particular expression to work.
If you are imposing a full B-field profile in your 1D simulation, you will need to account for the fact that :math:`J` is no longer constant.
In order to limit the pressure source to just the region above the X-point, it is multiplied by a Heaviside
function which returns 1 upstream of :math:`y=mesh:y\_xpt` and 0 downstream of it.

.. code-block:: ini

   [Pd+]

   # Initial condition for ion pressure (in terms of hermes:Nnorm * hermes:Tnorm)
   function = 1

   # Input power flux to ions in W/m^2
   powerflux = 2.5e7

   source = (powerflux*2/3 / (mesh:length_xpt))*H(mesh:y_xpt - y)  # Input power as function of y

   [Pe]

   function = `Pd+:function`  # Same as ion pressure initially

   # Input power flux to electrons in W/m^2
   source = `Pd+:source`  # Same as ion pressure source

Applying sources using the grid file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The input file has limitations, and sometimes it is useful to prepare an arbitrary profile outside of BOUT++
and import it through the grid file. In 2D, this can be done by adding an appropriate Field3D or Field2D to the
grid netCDF file with the sources in the appropriate units.

Time-dependent sources
~~~~~~~~~~~~~~~~~~~~~~
Any source can be made time-dependent by adding a flag and providing a prefactor function in the input file.
The already defined source will be multiplied by the prefactor, which is defined by a time-dependent input file function.

Here is the implementation in the 1D-time-dependent-sources example, where the electrons and ions are set to receive 8MW
of mean power flux each with a +/-10% sinusoidal fluctuation of a period of 50us. The density source has a mean of zero and
oscillates between :math:`-1\times10^{22}` and :math:`1\times10^{22}`, also with a period of 50us.

Note that if you have the density controller enabled, it will work to counteract the imposed density source oscillation.

.. code-block:: ini

   [Nd+]
   function = 5e19 / hermes:Nnorm # Initial conditions
   source_time_dependent = true
   source = 1e22 * H(mesh:y_xpt - y)
   source_prefactor = sin((2/50)*pi*1e6*t)   #  Oscillation between -1 and 1, period 50us

   [Pe]
   function = 0.01
   powerflux = 16e6  # Input power flux in W/m^2
   source = 0.5 * (powerflux*2/3 / (mesh:length_xpt))*H(mesh:y_xpt - y)  # Input power as function of y
   source_time_dependent = true
   source_prefactor = 1 + 0.1 * sin((2/50)*pi*1e6*t)   #  10% fluctuation on on  top of background source, period 50us

   [Pd+]
   function = 0.01
   source = Pe:source
   source_time_dependent = true
   source_prefactor = Pe:source_prefactor
