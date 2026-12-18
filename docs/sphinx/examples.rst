.. _sec-examples:

Examples
========

Hermes-3 contains a large number of example simulations, with only a selection
shown here. Please refer to the ``examples`` directory for more.

As the development of the code has progressed rapidly, it has been difficult
to keep all of the examples up to date and not all are guaranteed to represent
the most optimal setup.

A review is currently in process to select a few of the most useful examples
and keep them up to date regularly, with the remaining examples being updated
in the future.

So far, only 1D example cases received this treatment, resulting in a new,
updated example ``1D-threshold`` and the remaining 1D cases moved to ``examples/1D-tokamak/extra``.
Note that many will likely work with no modifications.

1D Field line
-----------------------

In 1D, Hermes-3 follows a single flux tube, typically from midplane to target.
The code inherits a lot of capability and convention from the code `SD1D
<https://github.com/boutproject/SD1D/>`_ - see `Dudson 2019
<https://iopscience.iop.org/article/10.1088/1361-6587/ab1321/meta>`_. for a good description
of the equations and capabilities. Note that SD1D features a "plasma" pressure equation,
combining the ion and electron pressures, which are separate in Hermes-3.

There is an `xHermes 1D post-processing example
<https://github.com/boutproject/xhermes/blob/main/examples/1d-postprocessing.ipynb>`_
to guide you through results analysis.

For published Hermes-1D applications, see `Body 2024
<https://www.sciencedirect.com/science/article/pii/S2352179124002424>`_
and `Holt 2024 <https://iopscience.iop.org/article/10.1088/1741-4326/ad4f9e/meta>`_.





.. _sec-1D-threshold:

1D-threshold
~~~~~~~~~~~~

This simulates a similar setup to the `SD1D
<https://github.com/boutproject/SD1D/>`_ code: A 1D domain, with a
source of heat and particles on one side, and a sheath boundary on the
other. Ions recycle into neutrals, which charge exchange and are
ionised.  A difference is that separate ion and electron temperatures
are evolved here.

.. figure:: figs/1d_threshold.*
   :name: 1d_threshold_fig
   :alt:
   :width: 60%

   Evolution of ion and neutral density (blue); ion, electron and
   neutral temperature (red), starting from flat profiles.

Due to the short length-scales near the sheath, the grid is packed
close to the target, by setting the grid spacing to be a linear
function of index:

.. code-block:: ini

   [mesh]
   dy = (length / ny) * (1 + (1-dymin)*(1-y/pi))

where `dymin` is 0.1 here, and sets the smallest grid spacing (at the
target) as a fraction of the average grid spacing.

The components are ion species ``d+``, atoms ``d``, electrons ``e``:

.. code-block:: ini

   [hermes]
   components = (d+, d, e,
                 sheath_boundary_simple, braginskii_collisions,
                 braginskii_friction, braginskii_heat_exchange,
                 recycling, reactions, electron_force_balance,
                 neutral_parallel_diffusion, braginskii_conduction)

The electron velocity is set to the ion by specifying :ref:`sec-zero_current`;
A sheath boundary is included; Collisions are needed to be able to calculate
heat conduction, as well as neutral diffusion rates; Recycling at the targets
provides a source of atoms; :ref:`sec-neutral_parallel_diffusion` simulates cross-field
diffusion in a 1D system. The electron force balance links electron pressure gradient
with the ion momentum equation. Please see the relevant documentation pages about these
components for further information.

The sheath boundary is only imposed on the upper Y boundary:

.. code-block:: ini

   [sheath_boundary_simple]

   lower_y = false
   upper_y = true

The reactions component is a group, which lists the reactions included:

.. code-block:: ini

   [reactions]
   type = (
           d + e -> d+ + 2e,   # Deuterium ionisation
           d+ + e -> d,          # Deuterium recombination
           d + d+ -> d+ + d,   # Charge exchange
          )


..
   1D-te-ti
   ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

   A fluid is evolved in 1D, imposing quasineutrality and zero net current.
   Both electron and ion pressures are evolved, but there is no exchange
   of energy between them, or heat conduction.

   .. figure:: figs/1d_te_ti.*
      :name: 1d_te_ti
      :alt:
      :width: 60%

      Evolution of pressure, starting from a top hat. Input in ``examples/1D-te-ti``.

   To run this example:

   .. code-block:: bash

      ./hermes-3 -d examples/1D-te-ti

   Which takes a few seconds to run on a single core. Then in the
   ``examples/1D-te-ti`` directory run the analysis script

   .. code-block:: bash

      python3 makeplot.py

   That should generate png files and an animated gif if ImageMagick is
   installed (the ``convert`` program). If an error like
   ``ModuleNotFoundError: No module named 'boutdata'`` occurs, then
   install the ``boutdata`` package with ``python3 -m pip install
   boutdata``.

   The model components are ions (i) and electrons (e), and a component
   which uses the force on the electrons to calculate the parallel electric field,
   which transfers the force to the ions.

   .. code-block:: ini

      [hermes]
      components = i, e, electron_force_balance


   The ion density, pressure and momentum equations are evolved:

   .. code-block:: ini

      [i]  # Ions
      type = evolve_density, evolve_pressure, evolve_momentum

   which solves the equations

   .. math::

      \begin{aligned}
      \frac{\partial n_i}{\partial t} =& -\nabla\cdot\left(n_i\mathbf{b}v_{||i}\right) \\
      \frac{\partial p_i}{\partial t} =& -\nabla\cdot\left(p_i\mathbf{b}v_{||i}\right) - \frac{2}{3}p_i\nabla\cdot\left(\mathbf{b}v_{||i}\right) \\
      \frac{\partial}{\partial t}\left(n_iv_{||i}\right) =& -\nabla\cdot\left(n_iv_{||i} \mathbf{b}v_{||i}\right) - \partial_{||}p_i + E
      \end{aligned}

   The electron density is set to the ion density by quasineutrality, the
   parallel velocity is set by a zero current condition, and only the
   electron pressure is evolved.

   .. code-block:: ini

      [e] # Electrons
      type = quasineutral, zero_current, evolve_pressure

   which adds the equations:

   .. math::

      \begin{aligned}
      n_e =& n_i \\
      \frac{\partial p_e}{\partial t} =& -\nabla\cdot\left(p_e\mathbf{b}v_{||e}\right) - \frac{2}{3}p_e\nabla\cdot\left(\mathbf{b}v_{||e}\right)
      \end{aligned}

   The :ref:`zero_current` component sets:

   .. math::

      \begin{aligned}
      E =& -\partial_{||}p_e \\
      v_{||e} =& v_{||i}
      \end{aligned}


2D Drift-plane
--------------

Simulations where the dynamics along the magnetic field is not
included, or only included in a parameterised way as sources or
sinks. The field line direction is then "into the page", and the
domain represents a slice somewhere along the field line, e.g.
at the midplane.
These are useful for the study of the basic physics of plasma
"blobs" / filaments, and tokamak edge turbulence.

.. _sec-Blob2d:

Blob2d
~~~~~~

A seeded plasma filament in 2D. This version is isothermal and cold ion,
so only the electron density and vorticity are evolved. A sheath-connected
closure is used for the parallel current.

.. figure:: figs/blob2d.png
   :name: fig-blob2d
   :alt:
   :scale: 50

   Electron density Ne at three times, showing propagation to the right

The model components are

.. code-block:: ini

   [hermes]
   components = e, vorticity, sheath_closure

The electron component consists of two types:

.. code-block:: ini

   [e]  # Electrons
   type = evolve_density, isothermal


The :ref:`sec-evolve_density` component type evolves the electron density `Ne`. This component
has several options, which are set in the same section e.g.

.. code-block:: ini

   poloidal_flows = false  # Y flows due to ExB

and so solves the equation:

.. math::

   \begin{aligned}
   \frac{\partial n_e}{\partial t} =& - \nabla\cdot\left(n_e\mathbf{v}_{E\times B}\right) + \nabla\cdot{\frac{1}{e}\mathbf{j}_{sh}}
   \end{aligned}

The :ref:`sec-isothermal` component type sets the temperature to be a constant, and using
the density then sets the pressure. The constant temperature is also
set in this ``[e]`` section:

.. code-block:: ini

   temperature = 5  # Temperature in eV

so that the equation solved is

.. math::

   \begin{aligned}
   p_e =& e n_e T_e
   \end{aligned}

where :math:`T_e` is the fixed electron temperature (5eV).

The :ref:`sec-vorticity` component uses the pressure to calculate the
diamagnetic current. This component then calculates the potential.
Options to control the vorticity component are set in the
``[vorticity]`` section.

.. math::

   \begin{aligned}
   \frac{\partial \omega}{\partial t} =& - \nabla\cdot\left(\omega\mathbf{v}_{E\times B}\right) + \nabla\left(p_e\nabla\times\frac{\mathbf{b}}{B}\right) + \nabla\cdot\mathbf{j}_{sh} \\
   \nabla\cdot\left(\frac{1}{B^2}\nabla_\perp\phi\right) = \omega
   \end{aligned}

The `sheath_closure` component uses the potential. Options are also set as

.. code-block:: ini

   [sheath_closure]
   connection_length = 10 # meters

This adds the equation

.. math::

   \begin{aligned}
   \nabla\cdot{\mathbf{j}_{sh}} = \frac{n_e\phi}{L_{||}}
   \end{aligned}

where :math:`L_{||}` is the connection length.

.. _sec-Blob2d-Te-Ti:

Blob2D-Te-Ti
~~~~~~~~~~~~

A seeded plasma filament in 2D. This version evolves both electron and
ion temperatures. A sheath-connected closure is used for the parallel
current.

.. figure:: figs/blob2d-te-ti.png
   :name: fig-blob2d-te-ti
   :alt:
   :scale: 50

   Electron density Ne at three times, showing propagation to the right and downwards

The model components are

.. code-block:: ini

   [hermes]
   components = e, h+, vorticity, sheath_closure


The electron component evolves density (saved as `Ne`) and pressure
(`Pe`), and from these the temperature is calculated.

.. code-block:: ini

   [e]
   type = evolve_density, evolve_pressure


The ion component sets the ion density from the electron density, by
using the quasineutrality of the plasma; the ion pressure (``Ph+``) is evolved.

.. code-block:: ini

   [h+]
   type = quasineutral, evolve_pressure

The equations this solves are similar to the previous :ref:`sec-Blob2d` case, except
now there are pressure equations for both ions and electrons:

.. math::

   \begin{aligned}
   \frac{\partial n_e}{\partial t} =& - \nabla\cdot\left(n_e\mathbf{v}_{E\times B}\right) + \nabla\cdot{\frac{1}{e}\mathbf{j}_{sh}} \\
   \frac{\partial p_e}{\partial t} =& - \nabla\cdot\left(p_e\mathbf{v}_{E\times B}\right) - \gamma_e p_e c_s \\
   n_{h+} =& n_e \\
   \frac{\partial p_{h+}}{\partial t} =& - \nabla\cdot\left(p_{h+}\mathbf{v}_{E\times B}\right) \\
   \frac{\partial \omega}{\partial t} =& - \nabla\cdot\left(\omega\mathbf{v}_{E\times B}\right) + \nabla\left[\left(p_e + p_{h+}\right)\nabla\times\frac{\mathbf{b}}{B}\right] + \nabla\cdot\mathbf{j}_{sh} \\
   \nabla\cdot\left[\frac{1}{B^2}\nabla_\perp\left(\phi + p_{h+}\right)\right] =& \omega \\
   \nabla\cdot{\mathbf{j}_{sh}} =& \frac{n_e\phi}{L_{||}}
   \end{aligned}

.. _subsec-2d-drift-plane-turbulence-te-ti:

2D-drift-plane-turbulence-te-ti
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A 2D turbulence simulation, similar to the :ref:`sec-Blob2d-Te-Ti` case, but with
extra source and sink terms, so that a statistical steady state of
source-driven turbulence can be reached.

The model components are

.. code-block:: ini

   [hermes]
   components = e, h+, vorticity, sheath_closure


The electron component evolves density (saved as `Ne`) and pressure
(`Pe`), and from these the temperature is calculated.

.. code-block:: ini

   [e]
   type = evolve_density, evolve_pressure


The ion component sets the ion density from the electron density, by
using the quasineutrality of the plasma; the ion pressure (``Ph+``) is evolved.

.. code-block:: ini

   [h+]
   type = quasineutral, evolve_pressure

The sheath closure now specifies that additional sink terms should be added

.. code-block:: ini

    [sheath_closure]
    connection_length = 50 # meters
    potential_offset = 0.0  # Potential at which sheath current is zero
    sinks = true

and radially localised sources are added in the ``[Ne]``, ``[Pe]``, and ``[Ph+]``
sections.

The equations this solves are the same as the previous
:ref:`sec-Blob2d-Te-Ti` case, except wih extra source and sink terms. In
SI units (except temperatures in eV) the equations are:

.. math::

   \begin{aligned}
   p_\mathrm{total} =& \sum_a e n_a T_a \\
   \rho_\mathrm{total} =& \sum_a A_a m_p n_a \\
   c_s =& \sqrt{\frac{p_\mathrm{total}}{\rho_\mathrm{total}}} \\
   \frac{\partial n_e}{\partial t} =& - \nabla\cdot\left(n_e\mathbf{v}_{E\times B}\right) + \nabla\cdot{\frac{1}{e}\mathbf{j}_{sh}} - \frac{n_e c_s}{L_{||}} + S_n \\
   \frac{\partial p_e}{\partial t} =& - \nabla\cdot\left(p_e\mathbf{v}_{E\times B}\right) - \frac{\gamma_e p_e c_s}{L_{||}} + S_{p_e} \\
   n_{h+} =& n_e \\
   \frac{\partial p_{h+}}{\partial t} =& - \nabla\cdot\left(p_{h+}\mathbf{v}_{E\times B}\right) - \frac{\gamma_i p_{h+} c_s}{L_{||}} + S_{p_{h+}} \\
   \frac{\partial \omega}{\partial t} =& - \nabla\cdot\left(\omega\mathbf{v}_{E\times B}\right) + \nabla\cdot\left[\left(p_e + p_{h+}\right)\nabla\times\frac{\mathbf{b}}{B}\right] + \nabla\cdot\mathbf{j}_{sh} \\
   \nabla\cdot\left[\frac{\overline{A}m_p}{B^2}\left(\overline{n}\nabla_\perp\phi + \nabla_\perp p_{h+}\right)\right] =& \omega \\
   \nabla\cdot{\mathbf{j}_{sh}} =& \frac{e n_e \overline{c_s} \phi}{\overline{T} L_{||}} \\
   \mathbf{v}_{E\times B} =& \frac{\mathbf{B}\times\nabla\phi}{B^2}
   \end{aligned}

Where :math:`\overline{T}` and :math:`\overline{n}` are the reference
temperature (units of eV) and density (in units of :math:`m^{-3}`)
used for normalisation. :math:`\overline{c_s} = \sqrt{e\overline{T} /
m_p}` is the reference sound speed, where :math:`m_p` is the proton
mass. The mean ion atomic mass :math:`\overline{A}` is set to 1 here.

These reference values enter into the sheath current
:math:`\mathbf{j}_{sh}` because that is a simplified, linearised form
of the full expression. Likewise the vorticity (:math:`\omega`)
equation used the Boussinesq approximation to simplify the
polarisation current term, leading to constant reference values being
used.

The sheath heat transmission coefficients default to :math:`\gamma_e = 6.5` and
:math:`\gamma_i = 2.0` (:math:`\gamma_i` as suggested in Stangeby's textbook
between equations (2.92) and (2.93)). Note the sinks in may not be correct or
the best choices, especially for cases with multiple ion species; they were
chosen as being simple to implement by John Omotani in May 2022.


2D Axisymmetric SOL
-----------------------

These are transport simulations, where the cross-field transport is given
by diffusion, and fluid-like equations are used for the parallel dynamics
(as in the 1D flux tube cases).

The input settings (in BOUT.inp) are set to read the grid from a file :file:`tokamak.nc`.
This is linked to a default file :file:`compass-36x48.grd.nc`, a COMPASS-like lower single
null tokamak equilibrium. Due to the way that BOUT++ uses communications between
processors to implement branch cuts, these simulations require a multiple of 6 processors.
You don't usually need 6 physical cores to run these cases, if MPI over-subscription
is enabled.

heat-transport
~~~~~~~~~~~~~~

In :file:`examples/tokamak/heat-transport`, this evolves only electron pressure with
a fixed density. It combines cross-field diffusion with parallel heat conduction
and a sheath boundary condition.

To run this simulation with the default inputs requires (at least)
6 processors because it is a single-null tokamak grid.
From the build directory:

.. code-block:: bash

   cd examples/tokamak
   mpirun -np 6 ../../hermes-3 -d heat-transport

That will read the grid from :file:`tokamak.nc`, which by default links to
the :file:`compass-36x48.grd.nc` file.

The components of the model are given in :file:`heat-transport/BOUT.inp`:

.. code-block:: ini

   [hermes]
   components = (e, h+,
                 braginskii_collisions, braginskii_friction, braginskii_heat_exchange,
                 sheath_boundary_simple, braginskii_conduction)

We have two species, electrons and hydrogen ions, and add collisions
between them and a simple sheath boundary condition.

The electrons have the following components to fix the density,
evolve the pressure, and include anomalous cross-field diffusion:

.. code-block:: ini

   [e]
   type = fixed_density, evolve_pressure, anomalous_diffusion

The `fixed_density` takes these options:

.. code-block:: ini

   AA = 1/1836
   charge = -1
   density = 1e18 # Fixed density [m^-3]

so in this simulation the electron density is a uniform and constant value.
If desired, that density can be made a function of space (`x` and `y` coordinates).

The `evolve_pressure` component has thermal conduction enabled, and outputs
extra diagnostics i.e. the temperature `Te`:

.. code-block:: ini

   thermal_conduction = true   # Spitzer parallel heat conduction
   diagnose = true   # Output additional diagnostics

There are other options that can be set to modify the behavior,
such as setting `kappa_limit_alpha` to a value between 0 and 1 to impose
a free-streaming heat flux limit.

Since we're evolving the electron pressure we should set initial and
boundary conditions on `Pe`:

.. code-block:: ini

   [Pe]
   function = 1
   bndry_core = dirichlet(1.0)  # Core boundary high pressure
   bndry_all = neumann

That sets the pressure initially uniform, to a normalised value of 1,
and fixes the pressure at the core boundary. Other boundaries are set
to zero-gradient (neumann) so there is no cross-field diffusion of heat out of
the outer (SOL or PF) boundaries. Flow of heat through the sheath is
governed by the `sheath_boundary_simple` top-level component.

The hydrogen ions need a density and temperature in order to calculate
the collision frequencies. If the ion temperature is fixed to be the same
as the electron temperature then there is no transfer of energy between
ions and electrons:

.. code-block:: ini

   [h+]
   type = quasineutral, set_temperature

The `quasineutral` component sets the ion density so that there is no net charge
in each cell. In this case that means the hydrogen ion density is set equal to
the electron density. To perform this calculation the component requires that the
ion atomic mass and charge are specified:

.. code-block:: ini

   AA = 1
   charge = 1

The `set_temperature` component sets the ion temperature to the temperature of another
species. The name of that species is given by the `temperature_from` option:

.. code-block:: ini

   temperature_from = e  # Set Th+ = Te

The `braginskii_collisions` component is described in the manual, and
calculates both electron-electron and electron-ion collisions. These
can be disabled if desired, using individual options.  There are also
ion-ion, electron-neutral, ion-neutral and neutral-neutral collisions
that are not used here.

The `sheath_boundary_simple` component is a simplified Bohm-Chodura sheath boundary
condition, that allows the sheath heat transmission coefficient to be specified for
electrons and (where relevant) for ions.

The equations solved by this example are:

.. math::

   \begin{aligned}
   \frac{3}{2} \frac{\partial P_e}{\partial t} =& \nabla\cdot\left(\kappa_{e||}\mathbf{b}\mathbf{b}\cdot\nabla T_e\right) + \nabla\cdot\left(n_e\chi\nabla_\perp T_e\right) \\
   \kappa_{e||} =& 3.16 P_e \tau_e / m_e \\
   \tau_e =& 1 / \left(\nu_{ee} + \nu_{ei}\right) \\
   \nu_{ee} =& \frac{2 e^4 n_e \ln\Lambda_{ee}}{3\epsilon_0^2 m_e^2 \left(4\pi e T_e / m_e\right)^{3/2}} \\
   \ln\Lambda_{ee} =& 30.4 - \frac{1}{2}\ln n_e + \frac{5}{4}\ln T_e - \sqrt{10^{-5} + \left(\ln T_e - 2\right)^2 / 16} \\
   \nu_{ei} =& \frac{e^4 n_e \ln\Lambda_{ei}\left(1 + m_e / m_i\right)}{3\epsilon_0^2 m_e^2 \left(2\pi T_e (1/m_e + 1/m_i)\right)^{3/2}} \\
   \ln\Lambda_{ei} =& 31 - \frac{1}{2}\ln n_e + \ln T_e
   \end{aligned}

The calculation of the Coulomb logarithms follows the NRL formulary,
and the above expression is used for temperatures above 10eV. See the
`braginskii_collisions` manual section for the expressions used in
other regimes.

recycling-dthene
~~~~~~~~~~~~~~~~

Warning
   Impurity transport can be notoriously computationally expensive to run.
   If you are interested in 2D transport simulations, consider starting
   with the much simpler ``recycling`` example (not yet in documentation)

The ``recycling-dthene`` example includes cross-field diffusion,
parallel flow and heat conduction, collisions between species, sheath
boundary conditions and recycling. It simulates the density, parallel
flow and pressure of the electrons; ion species D+, T+, He+, Ne+; and
neutral species D, T, He, Ne.

.. figure:: figs/pe_nvt_nne_2d.png
   :name: recycling-dthene
   :alt:
   :width: 100%

   Electron pressure, parallel tritium flux, and neon atom density. Simulation
   evolves D, T, He, Ne and electron species, including ions and neutral atoms.

The model components are a list of species, and then collective components
which couple multiple species.

.. code-block:: ini

   [hermes]
   components = (d+, d, t+, t, he+, he, ne+, ne, e, braginskii_collisions,
                 braginskii_friction, braginskii_heat_exchange, sheath_boundary,
                 recycling, reactions, braginskii_conduction)

Note that long lists like this can be split across multiple lines by
using parentheses.

Each ion species has a set of components, to evolve the density,
momentum and pressure. Anomalous diffusion adds diffusion of
particles, momentum and energy. For example deuterium ions contain:

.. code-block:: ini

   [d+]
   type = evolve_density, evolve_momentum, evolve_pressure, anomalous_diffusion
   AA = 2
   charge = 1

Atomic reactions are specified as a list:

.. code-block:: ini

   [reactions]
   type = (
        d + e -> d+ + 2e,   # Deuterium ionisation
        t + e -> t+ + 2e,   # Tritium ionisation
        he + e -> he+ + 2e, # Helium ionisation
        he+ + e -> he,      # Helium+ recombination
        ne + e -> ne+ + 2e, # Neon ionisation
        ne+ + e -> ne,      # Neon+ recombination
       )


3D Turbulence
-------------

turbulence
~~~~~~~~~~~~

In this example, Hermes-3 is configured to solve an electrostatic 6-field model for vorticity,
electron density, electron and ion parallel velocity, electron and ion
pressure.

The input file is in the Hermes-3 repository under
``examples/tokamak-2D/turbulence``.

The lines that define the components to include in the model are:

.. code-block:: ini

   [hermes]
   components = (e, d+, sound_speed, vorticity,
                 sheath_boundary, braginskii_collisions, braginskii_friction,
                 braginskii_heat_exchange, diamagnetic_drift, classical_diffusion,
                 polarisation_drift, braginskii_conduction
                )

   [e]
   type = evolve_density, evolve_pressure, evolve_momentum

   [d+]
   type = quasineutral, evolve_pressure, evolve_momentum

We define two species: electrons ``e`` and deuterium ions ``d+``.
Electron density is evolved, and ion density is set to electron
density by quasineutrality.  The electron fluid equations for density
:math:`n_e`, parallel momentum :math:`m_en_ev_{||e}`, and pressure
:math:`p_e = en_eT_e` are:

.. math::

   \begin{aligned}
   \frac{\partial n_e}{\partial t} =& -\nabla\cdot\left[n_e \left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||e} + \mathbf{v}_{de}\right)\right] + S_n \\
   \frac{\partial}{\partial t}\left(m_en_ev_{||e}\right) =& -\nabla\cdot\left[m_en_ev_{||e} \left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||e} + \mathbf{v}_{de}\right)\right] - \mathbf{b}\cdot\nabla p_e \nonumber \\
   &- en_eE_{||} + F_{ei} \\
   \frac{\partial}{\partial t}\left(\frac{3}{2}p_e\right) =& -\nabla\cdot\left[\frac{3}{2}p_e \left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||e}\right) + \frac{5}{2}p_e\mathbf{v}_{de}\right] - p_e\nabla\cdot\left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||e}\right) \nonumber \\
   & + \nabla\cdot\left(\kappa_{||e}\mathbf{b}\mathbf{b}\cdot\nabla T_e\right) + S_{Ee} + W_{ei}
   \end{aligned}

Here the electrostatic approximation is made, so :math:`E_{||} = -\mathbf{b}\cdot\nabla\phi`.

The ion fluid equations assume quasineutrality so :math:`n_i = n_e`,
and evolve the ion parallel momentum :math:`m_in_iv_{||i}` and
pressure :math:`p_i`:

.. math::

   \begin{aligned}
   \frac{\partial}{\partial t}\left(m_in_iv_{||i}\right) =& -\nabla\cdot\left[m_in_iv_{||i} \left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||i} + \mathbf{v}_{di}\right)\right] - \mathbf{b}\cdot\nabla p_i \nonumber \\
   &+ Z_ien_iE_{||} - F_{ei} \\
   \frac{\partial}{\partial t}\left(\frac{3}{2}p_i\right) =& -\nabla\cdot\left[\frac{3}{2}p_i \left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||i}\right) + \frac{5}{2}p_i\mathbf{v}_{di}\right] - p_i\nabla\cdot\left(\mathbf{v}_{E\times B} + \mathbf{b}v_{||i}\right) \nonumber \\
   & + \nabla\cdot\left(\kappa_{||i}\mathbf{b}\mathbf{b}\cdot\nabla T_i\right) + S_{Ei} + S_n\frac{1}{2}m_in_iv_{||i}^2 - W_{ei} \nonumber \\
   & + \frac{p_i}{en_0}\nabla\cdot\left(\mathbf{J}_{||} + \mathbf{J}_d\right)
   \end{aligned}

The vorticity :math:`\omega` is

.. math::

   \omega = \nabla\cdot\left[\frac{m_in_0}{B^2}\nabla_\perp\left(\phi + \frac{p_i}{n_0}\right)\right]

whose evolution is given by the current continuity equation:

.. math::

   \begin{aligned}
   \frac{\partial \omega}{\partial t} =& -\nabla\cdot\left[\frac{m_i}{2B^2}\nabla_\perp\left(\mathbf{v}_E \cdot\nabla p_i\right) + \frac{\omega}{2}\mathbf{v}_E + \frac{m_in_0}{2B^2}\nabla_\perp^2\phi\left(\mathbf{v}_E + \frac{\mathbf{b}}{n_0B}\times\nabla p_i\right)\right] \nonumber \\
   &+ \nabla\cdot\left(\mathbf{J}_{||} + \mathbf{J}_d + \mathbf{J}_{ci}\right)
   \end{aligned}

where the Boussinesq approximation is made, replacing the density in
the polarisation current with a constant :math:`\overline{n}`.  The
divergence of the diamagnetic current is written as

.. math::

   \nabla\cdot\mathbf{J}_d = \nabla\cdot\left[\left(p_e + p_i\right)\nabla\times\frac{\mathbf{b}}{B}\right]



The input file sets the number of output steps to take and the time
between outputs in units of reference ion cyclotron time:

.. code-block:: ini

   nout = 10      # Number of output steps
   timestep = 10  # Output timestep, normalised ion cyclotron times [1/Omega_ci]

With the normalisations in the input that reference time is about 1e-8
seconds, so taking 10 steps of 10 reference cyclotron times each
advances the simulation by around 1 microsecond in total.

The first few steps are likely to be slow, but the simulation should
speed up considerably by the end of these 10 steps. This is largely
due to rapid transients as the electric field is set up by the sheath
and parallel electron flows.


**Note**: When starting a new simulation, it is important to calibrate
the input sources, to ensure that the particle and power fluxes are
what you intend.

The inputs are electron density source, electron and ion heating power.
The particle source is set in the electron density section ``[Ne]``:

.. code-block:: ini

   [Ne]
   flux = 3e21 # /s
   shape_factor = 1.0061015504152746

   source = flux * shape_factor * exp(-((x - 0.05)/0.05)^2)
   source_only_in_core = true

The inputs read by Hermes-3/BOUT++ are ``source`` and
``source_only_in_core``. The ``flux`` and ``shape_factor`` values are
just convenient ways to calculate the source (New variables can be
defined and used, and their order in the input file doesn't matter).


A turbulence simulation typically takes many days of running, to reach
(quasi-)steady state then gather statistics for analysis.  To continue
a simulation, the simulation state is loaded from restart files
(BOUT.restart.*) and the simulation continues running. The "nout" and
"timestep" set the number of *new* steps to take. To do this, copy
the BOUT.inp (options) file and BOUT.restart.* files into a new directory.
For example, if the first simulation was in a directory "01":

.. code-block:: bash

   $ mkdir 02
   $ cp 01/BOUT.inp 02/
   $ cp 01/BOUT.restart.* 02/

We now have a new input file (02/BOUT.inp) that we can edit to update
settings. I recommend increasing the output ``timestep`` from 10 to 100,
and the number of outputs ``nout`` from 10 to 100. You can also adjust
particle and power sources, or make other changes to the settings. Once
ready, restart the simulation:

.. code-block:: bash

   $ mpirun -np 64 ./hermes-3 -d 02 restart

Note the ``restart`` argument.

TCV-X21
~~~~~~~~~~~~

An example based on the TCV validation in `Oliveira, Body et al. 2022
<https://iopscience.iop.org/article/10.1088/1741-4326/ac4cde/meta>`_,
located in located in ``examples\tcv-x21``.

2D drift plane
--------------

.. _subsec-2d-energy-comparison:

2D-energy (pressure and total-energy comparison)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``examples/tokamak-2D-driftplane/2D-energy`` compares ion pressure evolution
with :ref:`sec-evolve_vorticity_ion_energy`. A buffered pressure perturbation
relaxes in a 5 cm X-Z slab with magnetic field 0.35 T, curvature radius 1.5 m,
viscosity 1 m²/s and classical diffusivity 0.1 m²/s. Both inputs use the same
geometry, initial density and pressure profile, and output schedule. Radial
transport is closed and the radial potential is fixed. The pressure form uses
legacy polarisation and the energy form uses conservative polarisation; their
different discretisations are retained.

Install xhermes on its ``total-energy`` branch, then run and analyse separately:

.. code-block:: console

   python -m pip install -e external/xhermes
   python examples/tokamak-2D-driftplane/2D-energy/run_scan.py SCAN_DIR \
       --exe build/hermes-3 --levels 3 --nproc 1
   python examples/tokamak-2D-driftplane/2D-energy/analyse_scan.py SCAN_DIR

The runner creates a fresh ``SCAN_DIR``, copies ``ion-pressure/BOUT.inp`` or
``ion-energy/BOUT.inp`` into each run directory, and calls ``launch_safe``.
Only ``mesh:nx`` and ``mesh:nz`` are overridden. The base physical mesh is
16×16 (``nx=20`` includes two guards on each X side, ``nz=16``); each level
doubles X and Z. Runs are stored as ``SCAN_DIR/ion-pressure/16x16``,
``SCAN_DIR/ion-energy/16x16``, and so on. Set physical parameters and the
duration in the source inputs, keeping shared settings equal. The supplied
inputs write 200 outputs separated by 100 normalized cyclotron times.
All diagnostic flags can remain false.

The analyser discovers populated resolution directories from their input and
dump files and validates sizes against the saved mesh. Each formulation can
have a different set of available resolutions. Analysis reads saved data only,
so plotting can be adjusted and repeated independently of simulation launches.
It processes one output at a time and writes seven PDFs to ``SCAN_DIR/plots``:

* ``electron-thermal-change.pdf``: change in integrated ``1.5*Pe``.
* ``ion-thermal-change.pdf``: change in recovered ion thermal energy,
  ``1.5*q_e*N*T``. ``Tion`` is used for total energy. For pressure evolution,
  temperature is reconstructed from saved ion pressure and density using the
  production pressure and soft density floors; diagnosed temperature is optional.
* ``ion-perpendicular-change.pdf``: absolute perpendicular kinetic energy
  reconstructed with the same finite-volume stencil and ``phi + psi`` in both
  formulations, including ion diamagnetic motion.
* ``total-energy-change.pdf``: change in stored ``Eion + 1.5*Pe`` for ion
  energy, and electron thermal plus ion thermal plus reconstructed perpendicular
  kinetic energy for ion pressure. Neither input evolves parallel momentum.
* ``ion-thermal-endpoint-change.pdf``: signed ion thermal energy change from
  the first output to the shared comparison time, against physical radial
  cell spacing on a logarithmic axis.
* ``phi-l2-convergence.pdf`` and ``phi-linf-convergence.pdf``: RMS and maximum
  potential differences at the saved output near 0.101414 ms relative to each
  formulation's own finest available run.

Energy plots use µJ and time in ms. Thermal and total energies are changes
relative to each run's first output; perpendicular kinetic energy is shown
without subtracting its initial value. Blue denotes ion pressure and orange
ion energy. Resolution line styles are shared between formulations and figures,
with a solid line for the finest available grid, then dashed, dash-dot and
dotted lines for progressively coarser grids. The endpoint comparison uses
the smallest last-output time across the discovered runs,
which must be present in every run; this time is shown on the plots. Complete
runs therefore compare at the configured final time. The histories retain all
available outputs even when some runs are shorter.
Potential convergence instead selects the saved output at 0.101414 ms, allowing
for rounding of that time to six decimal places. Every included run must
contain that output; no time interpolation is performed.
Comparison titles show time to three decimal places. The endpoint plot and
both convergence plots label their spacing ticks as ``L/64``, ``L/32``,
``L/16``, etc., where ``L`` is the radial domain width and the denominator is
``nz`` (equal to the physical X size in these square meshes). The axes omit a
unit suffix when using these symbolic spacing labels.

The perpendicular kinetic plot shows absolute energy because the initial
pressure-form dump can still contain the unrecovered constructor value
``phi=0`` with nonuniform pressure. The total-energy form recovers its
potential before the initial output. Subtracting these different initial
diagnostic states can create an apparent offset in the kinetic-energy change.

``xhermes.inventory(ds, split_ions=True)`` supplies these energy inventories,
retaining X guards until after kinetic reconstruction and excluding physical
guards from integrals. Psi contains ion pressure only. The legacy vorticity
solver includes a small electron mass-weighted pressure term in its inversion
potential; that term is excluded from the common ion kinetic diagnostic.
The energy-form inventory also retains the difference between stored and
pressure-reassembled ion energy. If pressure floors are active, the stored
total-energy change need not equal the sum of the three component histories.
See :ref:`subsec-ion-energy-balances` for reconstruction details.

``xhermes.field_errors`` interpolates the finest potential to the coarser
physical cell centres using cubic X interpolation and periodic cubic Z
interpolation. It supports uniform orthogonal slabs with the identity transform,
BOUT's default cell-centred X coordinate and default Z origin. The potential
gauge is retained. With cell volumes :math:`V_j` and potential differences
:math:`\delta\phi_j`, errors are

.. math::

   e_2 = \sqrt{\frac{\sum_j V_j (\delta\phi_j)^2}{\sum_j V_j}},
   \qquad e_\infty = \max_j |\delta\phi_j|.

Both are in V and are plotted against radial cell spacing on
log-log axes. Spacing is calculated from the SI metric as
``100*dx/sqrt(g11)``; the saved ``dx`` is a flux-coordinate width. The finest
reference's zero error is omitted. With at least three
resolutions, ``xhermes.convergence_order`` fits the two finest non-reference
ion-energy errors with :math:`e=C (\Delta x)^p`. A dashed black line identifies
the ion-energy observed order :math:`p`; ion-pressure errors are shown without
a fit. For three levels, errors at 16×16 and 32×32 are fitted
against a 64×64 reference. Two levels give one error point without an order fit;
zero errors do not produce a fitted order. Orders are relative to a finite
reference, and the energy recovery tolerances can limit convergence on fine
meshes (the supplied ``phi_atol=1e-3`` and ``phi_rtol=1e-5``).
