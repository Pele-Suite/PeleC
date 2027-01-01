
 .. role:: cpp(code)
    :language: c++


.. _BCs:

Boundary Conditions
-------------------

PeleC manages boundary conditions in a form consistent with many AMReX codes. Ghost cell data are updated over an AMR level during a ``FillPatch`` operation and fluxes are then computed over the entire box without specifically recognizing boundary cells. A generic boundary filler function fills standard boundary condition types that do not require user input, including:

* *Interior* - Copy-in-intersect in index space (same as periodic boundary conditions). Periodic boundaries are set in the PeleC inputs file
* *Symmetry* - All conserved quantities and the tangential momentum component are reflected from interior cells without
  sign change (REFLECT_EVEN) while the normal component is reflected with a sign change (REFLECT_ODD)
* *NoSlipWall* - REFLECT_EVEN is applied to all conserved quantities except for both tangential and normal momentum components which are updated
  using REFLECT_ODD
* *SlipWall*  - SlipWall is identical to Symmetry
* *FOExtrap* - First-order extrapolation: the value in the ghost-cells are a copy of the last interior cell.

More complex boundary conditions require user input that is prescribed explicitly. Boundaries identified as ``UserBC`` or ``Hard`` in the inputs will be tagged as ``EXT_DIR`` in ``pc_hypfill``.  Users will then fill the boundary values, by calling the helper function, ``bcnormal``. The ``bcnormal`` function fills an exterior (ghost) cell based on the value of the outermost interior cell. Its arguments include a problem-specific data structure, the location, direction, and orientation of the boundary being filled, and potentially fluctuating turbulent velocities from the `TurbInflow <https://Pele-Suite.github.io/PelePhysics/Utility.html#turbulent-inflows>`_ utility in PelePhysics. See the ``Exec/RegTests/EB-ConvergingNozzle`` case for an example of how to use the TurbInflow utility. This gives the user flexibility to specify a variety of boundary conditions, including faces that contain both walls and inflow regions. Note that the external state ``s_ext`` is prepopulated with the same values as are used for the ``NoSlipWall`` condition, so the default if the ``bcnormal`` function does nothing is to specify a ``NoSlipWall``.

.. note::
   To ensure conservation, when Godunov schemes are used the order of accuracy is reduced at boundaries specified using ``bcnormal``; PLM is used and the predictor step is omitted when computing fluxes through these boundaries. This does not affect any other boundary types or simulations using MOL.

Special care should be taken when prescribing subsonic ``Inflow`` or an ``Outflow`` boundary conditions. It might be tempting to directly impose target values in the boundary filler function (for ``Inflow``), or to perform a simple extrapolation (for ``Outflow``).  However, this approach would fail to correctly respect the flow of information along solution characteristics - the system would be ill-posed and would lead to unphysical behavior. In particular, at a subsonic inflow boundary, at a subsonic inlet there is one outgoing characteristic, so one flow variable must be specified using information from inside the domain. Similarly, there is one incoming characteristic at outflow boundaries. The :ref:`NSCBC method <NSCBC>` described below is the preferred way to account for this. A simpler alternative, adequate when the boundary is far from any acoustic source of interest, is:

* Subsonic Inflows: Specify the desired temperature, velocity, and composition (if relevant) in the ghost cells. Take the pressure from the domain interior. Based on these values, compute the density, internal energy, and total energy for the ghost cells.

* Subsonic Outflows: Specify the desired outlet pressure and extrapolate the other flow quantities. In particular, we recommend following the simple characteristic-based extrapolation proposed by Whitfield and Janus (`Three-Dimensional Unsteady Euler Equations Solution Using Flux Vector Splitting. AIAA Paper 84-1552, 1984. <https://arc.aiaa.org/doi/abs/10.2514/6.1984-1552>`_) and described in Ch. 8 of Blazek's textbook (`Computational Fluid Dunamics - Principles and Applications <https://www.sciencedirect.com/book/9780080445069/computational-fluid-dynamics-principles-and-applications>`_). Implementations of this method can be found in the ``bcnormal`` function in ``prob.H`` for various test cases, including EB-C10 and EB-ConvergingNozzle.

A detailed analysis comparing various boundary condition strategies and demonstrating their implementation is available for the :ref:`EB-ConvergingNozzle` case.

Isothermal Walls
~~~~~~~~~~~~~~~~

By default, the boundaries specified as ``NoSlipWall`` and ``SlipWall`` are adiabatic. For isothermal wall boundaries, energy fluxes through the isothermal wall are computed separately, rather than being based on values populated in the ghost cells. To activate computation of isothermal wallfluxes, use the input file option ``pelec.do_isothermal_walls = 1`` and then specify the desired wall temperatures using, for example, ``pelec.domlo_isothermal_temp = -1 -1 300.0`` and ``pelec.domhi_isothermal_temp = -1 -1 400.0``, which would leave the x and y boundaries as adiabatic, make the lower z boundary isothermal at 300 K, and make the upper z boundary isothermal at 400 K. Any boundary with a negative (or zero) value for the specified temperature is treated as adiabatic; boundaries that are not ``NoSlipWall``, ``SlipWall``, ``UserBC``, or ``Hard`` must always have a negative value specified.

.. _NSCBC:

Navier-Stokes Characteristic Boundary Conditions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Directly imposing a target state at a subsonic inflow, or extrapolating at a subsonic outflow, does not respect the
flow of information along the solution characteristics: the resulting problem is ill-posed and acoustic waves reflect
off the boundary back into the domain. The remedy is to decompose the boundary state into characteristic waves, take
the outgoing ones from the interior, and model only the incoming ones. This is the Navier-Stokes Characteristic
Boundary Condition (NSCBC) strategy of `Poinsot and Lele (1992) JCP
<https://www.sciencedirect.com/science/article/pii/0021999192900462>`_, implemented as a pure ghost-cell fill. The
ghost-cell *setting* follows `Motheau et al. (2017) AIAA Journal
<https://ccse.lbl.gov/people/motheau/Manuscripts_website/2017_AIAA_CFD_Motheau.pdf>`_, but the scheme is not their
NSCBC-GC: the ghosts here carry extrapolated characteristic *invariants*, with the relaxation applied as a gradient
increment, rather than imposing LODI derivative targets. On conventions: :math:`\sigma` here is the classical
Poinsot--Lele one; Daviller et al. (2019) define theirs with a factor-2 difference in the wave amplitude, so their
recommended values are *half* of the equivalent setting here.

Enable it with::

    pelec.bc_nscbc = 1

and provide a ``bcnormal_nscbc`` hook in the problem's ``prob.H`` (see below). The switch alone does nothing: the
treatment is applied only at boundary *points* for which that hook returns a live target, so a problem with a
``Hard``/``UserBC`` face that does not provide it is unaffected (a problem with no such face is rejected, below). The hook must be a static member function of the struct that the problem's ``prob.H``
aliases to ``ProblemSpecificFunctions`` (derived from ``DefaultProblemSpecificFunctions``); a free function of the
same name is never called. It is consulted only on ``Hard``/``UserBC`` faces, so an outlet left ``FOExtrap`` stays
first-order extrapolation. The run log names each face the treatment has reached, and warns if it reaches none.

Some combinations are rejected at startup rather than run incorrectly:

* ``bc_nscbc = 1`` with no ``Hard`` or ``UserBC`` face (fully periodic, or only walls and ``FOExtrap``): there is
  nothing for the treatment to act on;
* the rotating frame (``pelec.do_rf = 1``): the characteristic ghost does not carry the centrifugal energy term;
* ``pelec.state_nghost > 0``: chemistry would be integrated in the ghost cells the boundary writes;
* :math:`\beta_s < 1` without ``pelec.do_react = 1``, with ``pelec.chem_integrator = ReactorNull`` (which integrates
  no rate), or with the GammaLaw EOS, which has no reaction rate;
* ``bc_nscbc_extrap_material = 1`` with :math:`\sigma = 0` (unless ``bc_nscbc_pin_farfield = 1``);
* ``bc_nscbc_nri`` or ``bc_nscbc_ndnr`` without ``bc_nscbc = 1``, and ``bc_nscbc_ndnr`` with
  ``bc_nscbc_pin_farfield``.

The ghost-cell NSCBC of the old Fortran implementation has been removed, together with the ``pelec.nscbc_adv`` and
``pelec.nscbc_diff`` inputs that controlled it: PeleC aborts if either is set to 1 in an inputs file, and warns and
ignores it if set to 0. Its sign conventions (``relax_T`` negative, ``sigma_out`` negative for a local Mach number)
do not carry over.

.. note::

   By default (``bc_nscbc_beta = bc_nscbc_beta_s = 1``) the implementation is the **1-D-normal LODI limit**: the
   modelled incoming waves carry neither transverse nor reaction terms. Setting :math:`\beta < 1` enables the
   transverse terms and is worth a factor of a few whenever the boundary is met obliquely — see *Transverse terms*
   below. :math:`\beta_s < 1` enables the reaction source. There is deliberately no **viscous** contribution to the
   modelled incoming wave, and that is a measured decision rather than a gap: in the ghost-cell form the diffusion
   operator reads these same ghost cells, so a correct ghost closure (``bc_nscbc_extrap_temperature``, gated
   statically by C8 and dynamically by C12 in ``Verification/NSCBC1D``) already carries the diffusive physics — an
   amplitude-side diffusion term was built, verified exact, measured to double-count (1-D: 104 → −911 dyn/cm²;
   PeleC flame-outflow: +1200 → +1771), and removed. Place an outflow away from flames regardless: see *What a front
   crossing the outflow actually costs*, which makes that advice quantitative rather than folkloric.

Transverse terms
""""""""""""""""""""

The 1-D characteristic decomposition assumes the wave meets the boundary head-on. When it does not, the
decomposition attributes part of a purely *outgoing* wave to the incoming characteristic, and the boundary then
reflects it. The transverse terms correct for that:

.. math::

   L_{\rm in} = K (\phi - \phi_{\rm target}) - (1 - \beta) \, T_{\rm transverse}

For a plane wave at angle :math:`\theta` to the boundary normal the correction that exactly cancels the
obliqueness error works out to :math:`(1-\beta) = \cos\theta / (1 + \cos\theta)`, so

.. math::

   \beta_{\rm opt} = 1 - \frac{\cos\theta}{1 + \cos\theta}

which is **0.5 at normal incidence** and rises toward 1 as the wave becomes grazing (0.67 at 60°, 0.79 at 75°).
The derivation assumes a plane acoustic wave in gas at rest. The circular-pulse optimum measured in
``Exec/RegTests/NSCBC-COVO`` (0.8) is consistent with mostly oblique incidence; a convected vortex is outside
the derivation's assumptions, and its optimum (0.5) is empirical.

.. table::

   ==========================  ==========================  =============================
   :math:`\beta`               convected vortex, rms        circular pulse, front
                               residual vs no-boundary      amplitude spread
   ==========================  ==========================  =============================
   hard boundary               14.3×                        21.4%
   1.0 (transverse off)        10.3×                        0.90%
   0.8                         7.5×                         **0.066%**
   0.5                         **3.9×**                     1.08%
   0.2                         7.1×                         2.21%
   0.0 (full)                  unstable (772×)              2.95%
   < 0 (normal Mach)           16.6×                        —
   ==========================  ==========================  =============================

Note the shape of that curve: too little correction costs a factor of a few, **too much is catastrophic** —
:math:`\beta = 0` goes unstable on the vortex. That asymmetry is why the default is 1 rather than the optimum: a wrong
:math:`\beta` is far more dangerous than an absent one. Start at 0.5 and raise it toward 1 if the boundary is
mostly met at grazing incidence.

A negative :math:`\beta` sets :math:`\beta`, point by point, to the outward-normal Mach number
:math:`\min(|u_n|/c, 1)` (the legacy Fortran used the velocity magnitude :math:`|u|/c`; this is not that). The
measurements do not support it — not because the value lands wrong (a constant 0.2 is better than :math:`\beta = 1`) but because
the convention varies the correction point-by-point with whatever structure is crossing the boundary, and that
wobble measures worse than no transverse terms at all.

With :math:`\beta < 1` and a periodic direction along the face, the tangential difference does not cross the
periodic seam: it is one-sided in the row on either side. AMReX's periodic corner fix-up recomputes the corner ghost
cells beyond both the face and the seam on a strip that ends at the seam, and with this stencil they equal their
periodic images, so the seam-face fluxes that read both stay conservative. A box's outermost ghost row (and the
strip's far row) loses a tangential neighbour, so with :math:`\beta < 1` the advance carries and fills one ghost
layer more than the solver reads, which keeps that row out of every flux at seams and interior box boundaries
alike (the LES models pad their own fills the same way). On levels 2 and above the wider fill can need a larger
``amr.blocking_factor`` (for example 16 with EB and MOL at refinement ratio 2); PeleC checks this at startup and
aborts naming the value needed. The cost is that the transverse difference is first order in the two
seam rows, so the fill there is not exactly invariant under moving the seam. The periodic-seam check printed at
startup (only when :math:`\beta < 1`) reports the corner mismatch, expected 0, skips EB-covered boundary cells, and aborts on a non-finite ghost.

The reaction source term
""""""""""""""""""""""""

A flame near an outflow raises the pressure in the boundary cell at a rate the 1-D relaxation has no model for, so
:math:`\sigma` has to absorb it and the mean pressure sits off target. ``pelec.bc_nscbc_beta_s`` adds the missing
term, with the same convention as :math:`\beta`.

It is worth knowing what this quantity is *not*. Chemistry conserves mass, and PeleC's constant-volume reactor
conserves total internal energy because the formation enthalpies are carried inside :math:`e` — so the reaction
contributes neither a density source nor a total-energy source, and ``srcq(QPRES)`` (which is built only from those
two) is essentially zero for pure chemistry. The entire effect is compositional:

.. math::

   \left.\frac{\partial p}{\partial t}\right|_{\rm react}
   = \sum_k \left.\frac{\partial p}{\partial Y_k}\right|_{\rho,e} \frac{\dot\omega_k}{\rho}
   = R_u T \sum_k \frac{\dot\omega_k}{W_k} \;-\; \frac{p}{\rho T c_v}\sum_k e_k \dot\omega_k

a mole-change term plus the familiar heat-release term. That closed form is exact for an ideal-gas mixture. For a
real-gas EOS there is no such one-liner, so a directional finite difference along the reaction path is used instead;
because :math:`\sum_k \dot\omega_k = 0` the perturbation already preserves :math:`\sum_k Y_k = 1`, so this costs a
single extra :math:`(\rho, e, Y) \rightarrow T` solve rather than one per species. The two agree to eight
significant figures (check C7 in ``Verification/NSCBC1D``).

The correct first response to heat release at an outflow is still to **move the boundary**; this term, with
``bc_nscbc_extrap_temperature``, is for when that is not possible. What the pair buys is the subject of the next
section.

What a front crossing the outflow actually costs
""""""""""""""""""""""""""""""""""""""""""""""""

``Exec/RegTests/NSCBC-FlameOutflow`` parks a wrinkled H\ :sub:`2`/air flame sheet on the outflow plane so that half
the boundary lies behind the sheet, half ahead of it, and the reaction zone lies in the boundary cells at the two
crossings (the sheet is the table's X = 3.0, on the preheat side, so by temperature 26 of the 64 boundary cells start
burnt). Errors
below are against a reference whose outflow is 2.4 cm further downstream, outside the domain of dependence of the
comparison region, so the difference is the outflow's own error. :math:`R` is the acoustic reflection at the same
:math:`\sigma` from ``Verification/NSCBC1D``; ``eT`` is ``bc_nscbc_extrap_temperature``; all rows
:math:`\beta = 0.5`, order 2. (Full matrix and protocol: the case README.)

.. table::

   ==============================  ==============  ======  ================  =====================  =============
   Outflow                         :math:`\sigma`  ``eT``  :math:`\beta_s`   mean :math:`\Delta p`  :math:`R` [%]
   ==============================  ==============  ======  ================  =====================  =============
   hard ``p = p_amb``              --              --      --                --527                  --
   characteristic                  0.25            0       1                 +2752                  0.76
   characteristic                  0.25            1       0                 **--507**              0.76
   characteristic                  1               0       1                 +2377                  2.56
   characteristic                  1               1       0                 --522                  2.56
   characteristic                  16              0       1                 **+39**                28.1
   characteristic                  16              1       0                 --511                  28.1
   ==============================  ==============  ======  ================  =====================  =============

in dyn/cm\ :sup:`2`, against :math:`p_{\rm amb} = 1.013\times10^6`. What the table says:

**The closures, together, remove the** :math:`\sigma` **-dependence.** With ``extrap_temperature = 1`` and
:math:`\beta_s = 0` the error sits at the hard-outflow level at *every* :math:`\sigma` measured — so the boundary
can be run nearly transparent (:math:`\sigma = 0.25`, R = 0.76%) and still anchor as well as a hard Dirichlet. The
ghosts carry the diffusive dp/dt (``eT``) and the incoming wave carries the chemical one (:math:`\beta_s = 0`), and
what remains no longer scales with the relaxation.

**With the closures off,** :math:`\sigma` **is the only defence,** and behaves as the ghost-pressure-bias formula
predicts. Per ghost layer :math:`\ell`,

.. math::

   p_g - p_N = \underbrace{\tfrac{1}{2}\rho c\, \ell\, \delta R_+}_{\rm extrapolation}
             - \underbrace{\frac{\ell\,\sigma}{2 n_x}\,(p_N - p_\infty)}_{\rm anchoring} ,

whose balance gives :math:`\Delta p \approx \rho c L_{\rm ref} (\partial u_{\rm out}/\partial n)_b / \sigma`: a
**normal velocity gradient** at the boundary biases the ghost pressure, the offset is grid-converged rather than
refining away (:math:`n_x` = 48, 96, 192 give +531, +409, +371), and roughly half of it exists with chemistry off
entirely — it is dilatational, not acoustic, and LODI cannot tell the two apart.

**Do not stack full relaxation and the full source.** At :math:`\sigma = 16` the relaxation already absorbs the
chemical offset and :math:`\beta_s = 0` overshoots past the mark; :math:`\sigma = 16` with :math:`\beta_s = 1`
remains the best absolute error, at the known 28% reflection.

``order = 2`` **is load-bearing, not a refinement.** First order drops the outgoing invariant's slope and gives an
error several times larger, with the opposite sign: extrapolating :math:`R_+` is what lets the front's structure
leave.

What is specified, and what is not
""""""""""""""""""""""""""""""""""

In an outward-normal frame the wave speeds are :math:`u_n - c`, :math:`u_n` (with multiplicity
:math:`D - 1 + N_{\rm spec} + \ldots`) and :math:`u_n + c`. At a subsonic boundary :math:`u_n + c` always leaves and
:math:`u_n - c` always enters; the :math:`u_n` family leaves at an outflow and enters at an inflow. Hence:

* **Subsonic outflow** has exactly one incoming characteristic, so exactly one quantity may be specified: the
  pressure. Density, temperature, velocity, mass fractions and passive scalars are all *extrapolated*. In particular
  **composition must not be imposed at an outflow** — doing so over-specifies the problem and plants a spurious
  composition front on the boundary.
* **Subsonic inflow** has :math:`D + N_{\rm spec} + 1` incoming characteristics: velocity, temperature and
  composition are specified, and only the outgoing acoustic comes from the interior.
* **Supersonic outflow** needs nothing; a zero-gradient copy is exact.
* **Supersonic inflow** is a full Dirichlet condition.

The implementation dispatches on the boundary-normal Mach number and handles all of these, including transient flow reversal
through a face, without any user intervention. A reversed outflow (transient backflow, as in a chamber ringing
down through its vent) runs through the *same* closure as forward outflow — the relaxation is restoring in both
pressure and velocity on both sides of :math:`u = 0` — with the material (:math:`\lambda_0`) slopes upwinded off
during the reversal, so the ghost keeps the interior's material values while the acoustics keep venting. For a
face held in *sustained* recirculation, ``bc_nscbc_backflow_material = 1`` additionally ramps the entering
material content to the reservoir state the problem's outflow Target supplies (T, Y, tangential u), over an
outward-Mach band :math:`[10^{-3}, 10^{-2}]`; without it the domain draws on its own exhaust (driver check C14,
the flush test). With it on, the outflow Target must also carry T and Y, and the passive scalars if the problem has
any: a missing T or Y is counted (``target incomplete``) and the frozen interior value kept, unset passives are
counted (``passives unset``), and an unset tangential velocity is a reservoir at rest. Breathing reversals never leave the frozen closure either way. A supersonic *inflow* whose
Target carries no pressure is counted (``target incomplete``) rather than silently completed from the interior,
as is an outflow Target without a pressure and an inflow Target without a temperature or a composition.
A reversed *inflow* (a chamber pushing back out through its inlet) is handled the same way, mirrored: the
velocity relaxation keeps acting on both sides of :math:`u = 0`, and the material content of the ghost hands
over from the Target's to the interior's values across a narrow band of outward Mach number (:math:`10^{-3}`)
instead of switching (driver check C15).

The diagnostic counters are reported with the integrated quantities when those are printed, at least every 100
coarse steps whatever ``pelec.sum_interval`` and ``pelec.v`` say, and once more at the end of the run. The report
prints only when something counted (or ``pelec.v > 1``), so healthy runs stay quiet, but a boundary counting
reversals can never look identical to one counting none.

Controls
""""""""

There are three physical dials, and for the commonest case — one non-reflecting subsonic outflow — none of them
needs to be changed.

.. table::

   =====================================  =========  ============================================================
   Parameter                              Default    Meaning
   =====================================  =========  ============================================================
   ``pelec.bc_nscbc``                     0          Master switch.
   ``pelec.bc_nscbc_sigma``               0.25       Outflow pressure relaxation (Poinsot-Lele :math:`\sigma`).
   ``pelec.bc_nscbc_relax_u``             2.0        Inflow normal-velocity relaxation; measured curve below.
   ``pelec.bc_nscbc_relax_t``             0.2        Inflow temperature and tangential-velocity relaxation.
   ``pelec.bc_nscbc_beta``                1.0        Transverse-term weight. 1 = off; **try 0.5**.
   ``pelec.bc_nscbc_beta_s``              1.0        Reaction-source weight. 1 = off.
   ``pelec.bc_nscbc_order``               2          Extrapolation order, 1 or 2. Verification knob only.
   ``pelec.bc_nscbc_pin_farfield``        0          Pin the incoming acoustic instead of relaxing it.
   ``pelec.bc_nscbc_extrap_temperature``  0          Give the outflow face a controlled conductive flux.
   ``pelec.bc_nscbc_extrap_material``     0          Continue material structure through the outflow.
   ``pelec.bc_nscbc_backflow_material``   0          Sustained backflow enters with the Target's reservoir state.
   ``pelec.bc_nscbc_nri``                 0          Inlet register: relaxation ignores the outgoing wave.
   ``pelec.bc_nscbc_ndnr``                0          Outlet register: relaxation ignores the outgoing wave.
   =====================================  =========  ============================================================

**The relaxation coefficients are non-negative.** The legacy Fortran implementation required ``relax_T`` to be
negative and its documentation and its code disagreed about the sign of ``sigma_out``; every internal sign is now
handled by the kernel. A negative or non-finite :math:`\sigma`, ``relax_u`` or ``relax_t`` is fatal; :math:`\beta`
must be finite and at most 1 (negative is allowed, see above), and :math:`\beta_s` must lie in :math:`[0, 1]`.

There is deliberately **no relaxation coefficient for composition**. At an inflow every species characteristic is
incoming, so hard imposition is well posed and needs no dial; at an outflow every species characteristic is
outgoing, so composition is extrapolated and there is nothing to relax.

There is also no separate reference-length parameter. The relaxation *rate* is

.. math::

   K = \sigma \, (1 - M^2) \, c / L , \qquad \tau_{\rm relax} = 1/K ,

with :math:`L` the domain extent along the boundary normal. Only the ratio :math:`\sigma/L` is physical, so exposing
both would be two dials for one degree of freedom. Dividing through by the acoustic transit time :math:`L/c` gives
the number that actually matters:

.. math::

   \frac{\tau_{\rm relax}}{\tau_{\rm acoustic}} = \frac{1}{\sigma (1 - M^2)} ,

so :math:`\sigma = 0.25` at low Mach means *the boundary pressure is pulled back to the target over about four
acoustic transit times*. That is the whole content of "0.25 is a good default", and it gives two conditions to
check: :math:`\tau_{\rm relax}` must be much larger than the acoustic transit time, so that outgoing waves leave
before the pressure is pulled back, and much smaller than the run time, so that the mean pressure does not drift.
PeleC prints the first ratio at startup (``outflow pressure relaxes over 1/sigma acoustic transit times``) together
with a reminder of both conditions; the second is for the user to check against the planned run time. Rudy and
Strikwerda (*JCP* **36**, 55, 1980) find :math:`\sigma \approx 0.27` optimal for a 1-D pulse; the usual band is 0.15-0.3.
:math:`\sigma = 0` is *perfectly* non-reflecting and leaves the mean pressure entirely unanchored.

``bc_nscbc_relax_u`` has a measured acoustic meaning, not just a stability band. A pulse riding a mean inflow and
reflecting off the inlet gives (``Verification/NSCBC1D``, C4):

.. table::

   ============  =====  ====  ====  ====
   ``relax_u``   0.5    2.0   10    50
   R             2.3%   4.8%  19%   57%
   ============  =====  ====  ====  ====

Soft inlets swallow acoustics and hold their target loosely; stiff ones hold the target and reflect like walls. The
default 2.0 reflects under 5%. Choose from this curve: if acoustics must die at the inlet, stay at or below 2; if the
mass flux must be held tightly against a noisy chamber, go toward 10 and accept the reflection.

``bc_nscbc_pin_farfield`` replaces the relaxation by a hard pin of the incoming invariant to its far-field value. A
value pin has no slot for a rate term, so on an outflow it ignores :math:`\sigma`, :math:`\beta` and :math:`\beta_s`.

``bc_nscbc_extrap_temperature`` addresses something the characteristic algebra does not: PeleC's diffusion operator forms
the conductive and species fluxes at a physical boundary face from the NSCBC ghost cells, so whatever normal temperature
gradient the ghost carries *is* the heat flux leaving the domain. By default the outflow closes its :math:`\lambda_0`
family on the linearised entropy invariant, and the ghost temperature is then whatever the EOS returns from the
extrapolated density and the acoustically-set pressure — chosen by nothing that has a heat flux in mind. Check C8 in
``Verification/NSCBC1D`` measures the consequence on a flame-like ramp: the face temperature gradient is overstated by
**40%**. Setting this to 1 extrapolates the temperature on the same limited slope as everything else and derives the
density from the EOS, so the face gradient is the interior one exactly, at no cost on the hyperbolic side (a uniform
state is still reproduced to round-off).

It is off by default because it changes every outflow result. Turn it on when a thermal or compositional structure
is near the boundary: it is one half of the closure pair (with :math:`\beta_s = 0`) that holds a flame-loaded
outflow at hard-Dirichlet accuracy at any :math:`\sigma`, and it is the flag that lets a flame *survive* crossing
the outflow at all — see the flame table above and the exit section below.

``bc_nscbc_extrap_material`` attacks the ghost-pressure bias itself rather than out-relaxing it. The default outflow
extrapolates the outgoing invariant :math:`R_+` with its full interior slope while the incoming :math:`R_-` carries only
the relaxation increment, so across a dilatational velocity gradient the ghost picks up the
:math:`\tfrac{1}{2}\rho c\,\ell\, \delta u` bias of check C9(a) — the dominant error at a front-crossing outflow. The
material part of the :math:`R_-` slope cannot be measured from :math:`R_-` directly (its gradient also contains every
incoming wave, including the one the relaxation itself launches — extrapolating that is positive feedback), so it is
bounded through the *entropy* family, which is outgoing at an outflow and carries no acoustic content: steady continuity
turns :math:`dS = d\rho - dp/c^2` into :math:`du_{\rm mat} = -u\, dS / (\rho\,(1 - M^2))`, and the applied slope is
``minmod`` of the measured :math:`R_-` slope and that bound. Across a flame the two agree and the ghost continues the
interior's :math:`u` and :math:`p` slopes exactly, killing the bias at *any* :math:`\sigma`; for pure acoustics the
entropy bound vanishes and nothing changes (reflection, anchoring and the relaxation rate are unmoved in
``Verification/NSCBC1D``). Check C11 gates it on a manufactured flame — a sustained velocity/density ramp with an exact
steady solution straddling the outflow: in 0.7 relaxation times the entropy closure drifts by
:math:`22358\ {\rm dyn/cm^2}` and lets :math:`\partial u/\partial n` at the face fall to 78% of its exact value (348
against 449); with this flag the drift is :math:`3175` and the face gradient 98% (440), beside the 438 that a ghost
fill of the *exact* continuation gives.

Measured in ``Exec/RegTests/NSCBC-FlameOutflow`` (quasi-frozen front on the outflow, :math:`\sigma = 1`): a few
percent alone — the extrapolation bias is real and exactly reproducible, but it is not what dominates a reacting
front-crossing outflow — and substantially more combined with ``bc_nscbc_extrap_temperature``, with which it makes
the ghost a fully consistent material continuation (numbers in the case README).

Its sharp edge is a front that *leaves*. The continuation is a quasi-steady model, and during a fast transit at small
:math:`\sigma` it turns the crossing into a runaway (see *A structure leaving through the outflow* below): use it for
fronts that sit near the boundary, keep :math:`\sigma > 0` always — the relaxation increment is still the only
anchoring — and prefer it off, or paired with a large :math:`\sigma`, when structures actually cross.

A structure leaving through the outflow
"""""""""""""""""""""""""""""""""""""""

``Exec/RegTests/NSCBC-FlameOutflow`` (``nscbc-flameexit.inp``) measures a wrinkled flame sheet *actually leaving*
at U = 40 :math:`S_L`, with the passage complete inside the run and the post-exit truth known exactly (a uniform
fresh stream). What crosses is a dilatational event — mass and enthalpy at low Mach, with the reaction zone in the
boundary cells — and the closures are what carry it:

* **With** ``extrap_temperature = 1`` **and** :math:`\beta_s = 0` **the front crosses on schedule at every**
  :math:`\sigma` **measured** (0.25, 1, 16), and the transit disturbance falls 7–10× against :math:`\beta_s = 1` at
  the same :math:`\sigma`. At :math:`\sigma = 16` the characteristic boundary is quieter during the crossing than
  the hard Dirichlet.
* ``extrap_temperature`` carries the transit and :math:`\beta_s` the source: without ``eT`` the physics is
  destroyed with either :math:`\beta_s` (the boundary's diffusive fluxes are wrong through the whole transit — the
  front is pushed backwards or its remnant re-anchors at the boundary); with ``eT`` but :math:`\beta_s = 1` at
  :math:`\sigma = 0.25` the pressure ramp stalls the front and pushes it back upstream. The runs themselves no
  longer die: the old NaNs were the hard outflow-reversal pin, since replaced by the soft :math:`\sigma`-rated
  reversal closure described above.
* **Post-exit residuals are** :math:`\sigma` **'s alone** (+133 at :math:`\sigma = 1`, +8.5 at 16, −253 recovering
  at 0.25, dyn/cm²): once the flame is gone there is no chemistry at the boundary for :math:`\beta_s` to model, and
  the emptied domain returns to ambient at the relaxation rate.
* **A front without heat release is a different case.** With the chemistry off, the same profile leaving at
  :math:`\sigma = 0.25` builds a +2.0%-of-ambient excursion with the bare closure, and over-vents to −7.7% with
  ``extrap_temperature = 1`` alone — the stream triples and the front is dragged out early. At :math:`\sigma = 16`
  either closure stays within a few thousand dyn/cm², and a hard outflow does best (−192). The flame recipe is a
  property of the pair on a *burning* front; for a front that does not burn, :math:`\sigma` is the control.
* ``extrap_material`` is for fronts that *sit*, not fronts that leave: its quasi-steady continuation over-vents a
  transit. ``pin_farfield`` anchors a through-flow duct to :math:`p + \rho c u` — the operating point shifts and
  stays shifted; reservoir boundaries only.

Inlets: passive scalars, turbulence and forcing
"""""""""""""""""""""""""""""""""""""""""""""""

Every :math:`\lambda_0` characteristic enters at a subsonic inflow, so everything carried by the stream must be
specified there, not only :math:`u`, :math:`T` and :math:`Y`:

* **Passive scalars.** In a build with advected, auxiliary or linear (soot) scalars, set ``t.passives = true``
  and fill ``t.adv`` (per unit mass), ``t.aux`` and ``t.lin`` (as stored). Left unset, the ghost keeps the
  interior values, so nothing about them enters, and the fill counts it (``passives unset``).
* **Turbulent inflow.** With PelePhysics' TurbInflow configured on the face, ``bcnormal_nscbc`` receives the
  fluctuating velocities in ``turb_fluc``, exactly as ``bcnormal`` does; add them to ``t.u`` (or use them as the
  total velocity). Across a periodic tangential direction the fill reads them at the periodic image, so the
  inflow stays periodic. The normal component is then imposed through ``relax_u`` and the tangential ones
  through ``relax_t``, both of which low-pass filter the injected spectrum (see *Diagnosing*). Do not enable
  ``bc_nscbc_nri`` on a turbulent inlet: the register reads each convected eddy as an outgoing wave and
  amplifies the fluctuation (PeleC warns).
* **Acoustic forcing.** A relaxation holds a mean; it does not inject a signal faithfully. For a harmonically
  forced inlet, also return the analytic rate of the normal-velocity target in ``t.dudt``: it enters the
  incoming wave directly (as :math:`2\rho c\,\partial u^t/\partial t`) and leaves the relaxation to hold the
  mean. With ``bc_nscbc_nri = 1`` beside it the injected amplitude is right at any ``relax_u`` and frequency,
  duct resonances included (``Exec/RegTests/NSCBC-Acoustic``, duct mode).

Boundary registers
""""""""""""""""""

Two opt-in, per-point registers remove what a stateless relaxation cannot. Each keeps an exponential moving
average of the outgoing characteristic at the boundary point (time constant three acoustic round trips, from
the domain length normal to the face), and the relaxation then ignores the wave currently leaving:

* ``bc_nscbc_nri = 1`` (inlets): the velocity relaxation ignores the outgoing wave's velocity, so an inlet
  stops reflecting the domain's acoustics back at it. Pair it with ``t.dudt`` for forced inlets. It is for
  acoustic signals only: with TurbInflow it takes convected eddies for outgoing waves and amplifies the
  turbulence (1.4× on the streamwise intensity of a 5% inlet). It adds nothing at a supersonic inflow
  point, where the inflow is fully specified.
* ``bc_nscbc_ndnr = 1`` (outlets): the pressure relaxation ignores the outgoing wave's pressure. A strong
  anchor then no longer reflects: at :math:`\sigma = 16` the planar-pulse reflection falls from 30% to 0.9%,
  and at :math:`\sigma = 0.25` from 0.75% to 0.06%, while the mean still settles on the target. The register
  forms the outgoing wave from the deviations of :math:`u` and :math:`p` alone, so a front crossing the outlet
  does not register as a wave: the flame of *A structure leaving through the outflow*, at :math:`\sigma = 16`
  with the flame closures, reads −1,062 dyn/cm² with NDNR against −432 without.

Registers live on level 0 only: a refined level touching a characteristic face fills it without them (PeleC's
fine-face warning says so; keep refinement off characteristic faces anyway). They ride in checkpoints, and the
whole store is replicated on every rank, so every fill reads the same registers whatever the decomposition
(measured bit-identical n1 vs n4 and n6, and across a restart on a different rank count; manual checks, not CI).
The price is a store of the characteristic (``Hard``/``UserBC``, inlets and outlets alike) faces' level-0 skin on every rank, seven
doubles per face point (29 MB per rank for two 512² faces), and one face-sized reduction per advance; periodic,
wall and ``FOExtrap`` faces hold none. That does not scale without limit (see
``Docs/NSCBC-boundary-registers-design.md``). The registers update once
per coarse step, after the finer levels have averaged down, and are kept in double precision in every
build (the checkpoint records this; a register file of another layout re-seeds). A band point whose state is
unusable keeps its register, counted (``register frozen``); EB-covered band points are skipped. Their reference means need a few register time
constants to form, so judge a register-enabled run over many acoustic transits, not one.

Providing a target
""""""""""""""""""

Override ``bcnormal_nscbc`` in the problem's ``ProblemSpecificFunctions``. The decision is made per boundary
*point*, so a single face may mix an inflow, an outflow and a wall::

    struct MyProblemSpecificFunctions : public DefaultProblemSpecificFunctions
    {
      AMREX_GPU_DEVICE
      AMREX_FORCE_INLINE
      static pc_nscbc::Target bcnormal_nscbc(
        const amrex::Real* x,
        const amrex::Real* /*s_int*/,
        const int idir,
        const int sgn,
        const amrex::Real /*time*/,
        amrex::GeometryData const& /*geomdata*/,
        ProbParmDevice const& prob_parm,
        const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& turb_fluc)
      {
        pc_nscbc::Target t;
        if (idir == 0 && sgn == -1) {          // x-hi: non-reflecting outflow
          t.type = pc_nscbc::Type::outflow;
          t.p = prob_parm.p_amb;               // the ONLY thing specified
        } else if (idir == 0 && sgn == +1) {   // x-lo: jet inlet in a wall
          if (std::abs(x[1]) < prob_parm.jet_radius) {
            t.type = pc_nscbc::Type::inflow;
            for (int d = 0; d < AMREX_SPACEDIM; d++) {
              t.u[d] = turb_fluc[d];            // zero without TurbInflow
            }
            t.u[0] += prob_parm.u_jet;
            t.T = prob_parm.T_jet;
            for (int n = 0; n < NUM_SPECIES; n++) {
              t.Y[n] = prob_parm.Y_jet[n];
            }
          }
          // outside the jet, t.type stays `off` and the point falls through
          // to the ordinary bcnormal(), which can make it a wall
        }
        return t;
      }
    };
    using ProblemSpecificFunctions = MyProblemSpecificFunctions;

``x`` is the location on the boundary *plane*, not the ghost-cell centre: the target is a property of the boundary
point and must not vary with the ghost layer. Returning the default-constructed ``Target`` (type ``off``) leaves the
point to the ordinary ``bcnormal`` path.

The ``prob_parm`` members in the example (``p_amb``, ``jet_radius``, ``u_jet``, ``T_jet``, ``Y_jet``) stand for the
problem's own ``ProbParmDevice`` fields; add whatever the hook needs there. The hook is called only on faces declared
``Hard`` or ``UserBC`` in ``pelec.lo_bc``/``pelec.hi_bc``, so to make an ``FOExtrap`` outlet characteristic, change
that face to ``Hard`` and keep a ``bcnormal`` for it: ``bcnormal`` still fills every point the hook leaves ``off``.

Where to put the boundary
"""""""""""""""""""""""""

The quality of a characteristic boundary condition is set more by where the boundary is than by the dials.

* Put a subsonic outflow at least one acoustic wavelength of the lowest frequency of interest, and roughly ten
  flame thicknesses, downstream of any reaction zone. When that is impossible, turn on the flame closures
  (``extrap_temperature = 1``, :math:`\beta_s = 0`) — measured above, they hold the boundary at hard-outflow
  accuracy without giving up transparency.
* Avoid placing an outflow across a strong shear layer, a vortex core or a composition front. The acoustic impedance
  :math:`\rho c` is frozen at the boundary cell, and that linearisation is weakest exactly there. More to the point,
  the mean-pressure error scales as :math:`\rho c L_{\rm ref} (\partial u_{\rm out}/\partial n) / \sigma` and does
  not refine away — see *What a front crossing the outflow actually costs* above. Anything that puts a normal
  velocity gradient on the boundary is expensive, and a flame is the most expensive of them.
* Do not refine an AMR level at an outflow face. The residual reflection is :math:`O(\Delta x^p)` and the
  extrapolation stencil is level-local, so a fine patch on the boundary introduces a level-dependent artefact.
  PeleC warns once per face when a refined level touches a Hard/UserBC face with ``bc_nscbc = 1``; measured on
  ``nscbc-acoustic-amr.inp`` the artefact is small at normal incidence, and refinement kept away from the face is
  clean to the last digit.
* With EB geometry the fill finds covered stencil cells from the EB geometry, not from the data (PeleC's default
  body state is a sampled *fluid* state no test on the data could tell from interior data), so no body-state
  setting is needed. A boundary cell that is itself covered is left to the ordinary ``bcnormal`` fill; covered
  cells deeper in the stencil shorten it (counted, ``EB covered stencil``). A body cutting the domain face plane
  itself also runs, under the characteristic and the hard boundary alike (the CTU low-order boundary flux skips
  covered cells and zero-area faces, as the main EB loop does). See ``nscbc-acoustic-eb.inp``.
* If a sponge or artificial-viscosity ramp is currently needed at an outflow, removing it is the acceptance test for
  the boundary condition, not something to keep for safety.

Diagnosing
""""""""""

Every fallback path in the kernel is counted, and the counts are reported as described under *What is specified,
and what is not* (at least every 100 coarse steps, and at the end of the run, independent of ``pelec.v``). A silent
fallback is a bug that will not be found.

.. table::

   ===============================================  ==========================================================
   Symptom                                          Action
   ===============================================  ==========================================================
   Outgoing pulse visibly reflects                  Reduce :math:`\sigma` toward 0.15; confirm ``order = 2``.
   Mean pressure drifts over a long run             Increase :math:`\sigma` so :math:`\tau_{\rm relax}` is
                                                    well below the run time; or move the outflow away from
                                                    the flame.
   Reflects *and* drifts                            The boundary is sitting on a flame or shear layer.
                                                    Move it if you can; otherwise, for a flame, set
                                                    ``extrap_temperature = 1`` and ``beta_s = 0``, which
                                                    hold hard-outflow accuracy at any :math:`\sigma`.
   A flame must pass OUT through the outflow        Set ``extrap_temperature = 1`` and ``beta_s = 0``
                                                    before it arrives (any :math:`\sigma` then survives);
                                                    keep ``extrap_material`` off during the transit. See
                                                    *A structure leaving through the outflow*.
   A front without heat release must pass OUT       Raise :math:`\sigma` toward 16, or use a hard outflow if
   (hot gas, a composition front)                   no sound must leave. Do not set
                                                    ``extrap_temperature = 1`` alone: at low :math:`\sigma`
                                                    it over-vents an inert front (−7.7% of ambient).
   Reflection persists at any :math:`\sigma`, 2-D    Missing transverse terms. Move the boundary further out.
   Inflow never reaches the target velocity         Increase ``relax_u``.
   Inflow oscillates or goes unstable               Reduce ``relax_u``; a value much above 10 is a hard
                                                    Dirichlet condition in disguise, which is ill-posed for
                                                    the number of incoming characteristics.
   Inlet temperature sags below target              Increase ``relax_t``.
   Turbulent inlet :math:`u'` below the prescribed   ``relax_u`` (normal) and ``relax_t`` (tangential)
   intensity                                        low-pass filter the injected spectrum. Increase them,
                                                    or rescale the prescribed intensity to hit the realised
                                                    one. No :math:`u'` at all: the hook is not adding
                                                    ``turb_fluc`` to its Target.
   ``passives unset`` count above zero              An inflow Target (or, with ``backflow_material``, a
                                                    backflowing outflow Target) leaves the passive scalars
                                                    unset; set ``t.passives`` and their values in the hook.
   ``target incomplete`` count above zero           The Target lacks a field the boundary type needs (an
                                                    outflow's ``p``, an inflow's ``T`` or ``Y``, a supersonic
                                                    inflow's ``p``); the interior value stood in. Set it.
   ``flow reversal`` count sustained above zero     The outflow is misplaced, or the face should be an
                                                    inflow. Transient counts are benign.
   ``material structure`` advisory printed          A front, flame or density gradient is sitting in the
                                                    outflow boundary cells (:math:`|dS|` > 5% of ρ per cell). A
                                                    flame: turn on the flame closures (``extrap_temperature = 1``,
                                                    ``beta_s = 0``) below :math:`\sigma` = 16; at
                                                    :math:`\sigma \ge 16` a flame sitting on the outflow keeps
                                                    ``beta_s = 1`` (``beta_s = 0`` is for a front crossing
                                                    it). A front without heat release: raise
                                                    :math:`\sigma` instead. Keep ``extrap_material`` off if it
                                                    is about to cross.
   ``EB covered stencil`` count above zero          Covered cells are in the boundary stencil; the stencil
                                                    order was degraded to avoid them.
   ``short stencil`` count above zero               A FAB held fewer interior cells along the normal than the
                                                    extrapolation wants (a coarse patch under a fine grid on
                                                    the face): the order dropped, and the ghost depends on
                                                    the box layout. Keep refinement off the face.
   ``transverse dropped`` / ``source dropped``      A transverse derivative or the reaction source could not
                                                    be evaluated, so that term was left out: the dial is
                                                    silently doing nothing at those points.
   ``EOS failure`` / ``floored``                    The ghost state hit the EOS or a positivity floor; look
                                                    at the boundary state, not the dials.
   ``register frozen`` count above zero             A register band cell's state was unusable; that
                                                    register kept its previous value for the advance.
   ===============================================  ==========================================================

Verification
""""""""""""

``Verification/NSCBC1D`` compiles the production kernel unmodified against a minimal 1-D solver and asserts uniform-
state consistency, relaxation direction, species handling, acoustic reflection, grid-independence of the relaxation
rate, and every fallback path. It also produces the reference :math:`\sigma` sweep. Run it before trusting a change
to ``Source/NSCBC.H``.

