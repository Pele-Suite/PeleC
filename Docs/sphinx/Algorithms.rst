
 .. role:: cpp(code)
    :language: c++

 
.. _Algorithms:


Numerical Treatment and Algorithms
==================================

PeleC Time-stepping
-------------------

PeleC supports two options for time-stepping: a second-order explicit method-of-lines approach (MOL), and an iterative scheme base on a spectral deferred correction approach (SDC). Both time-steppers share a considerable amount of code.


Standard Time Advance
~~~~~~~~~~~~~~~~~~~~~

The MOL time stepper is a standard second order predictor-corrector approach with (optional) fixed point iteration to tightly couple the reaction and transport. The advection :math:`(A)` and diffusion :math:`(D)` terms are computed using a time-explicit finite-volume formulation; reaction terms are either computed explicitly or integrated (using DVODE or CVODE via SUNDIALS), with a forcing term that incorporates the (pointwise) influence of advection and diffusion (:math:`F_{AD}`).  The update is as follows:

.. math::
   S^n &= AD(u^n) \hspace{2em} {\small \text{(stencils require grow-cell data at }t^{n}\text{)}}

   u^* &= u^n + \Delta t(S^n +I_R)

   S^{n+1} &= AD(u^*) \hspace{2em} {\small \text{(stencils require grow-cell data at }t^{n+1}\text{)}}

   u^{**} &= \frac{1}{2}(u^n+u^*) + \frac{1}{2}\left(S^{n+1}+I_R\right){\Delta t}

   F_{AD} &= \frac{1}{\Delta t} (u^{**} -u^n) - I_R

   I_R &= I_R(u^n, F_{AD})

   u^{n+1} &= u^n + \Delta t(F_{AD} +I_R)\text{.}

On initialization, the reaction term :math:`(I_R)` is evaluated with :math:`(F_{AD} = 0)`; for subsequent time steps, the initial value of :math:`(I_R)` is taken from the previous time step.  The advection and diffusion terms (evaluated above at :math:`t^n` and :math:`t^{n+1}`) require grow cells to be filled at the appropriate solution time.  The filling operation is orchestrated by the AMReX software framework via the `FillPatch` operation.  Grow cells from neighboring mesh patches (and through periodic/re-entrant boundaries) are copied on intersection in index space.  User-specified functions provide data at the physical boundaries as a function of space and time.  Cells along the coarse-fine boundary are interpolated in space and time from available coarse data (note that this requires that the fine data be "properly nested" in the coarser levels).  Also, because :math:`(A)` and :math:`(D)` are both time-explicit, they are computed together using grow cells filled by the same `FillPatch` operation.

With time-implicit reactions, the final update is iterated:

.. math::
   S^{n+1,k} &= AD(u^{n+1,k})

   F_{AD}^{k} &= \frac{1}{2}(S^n+S^{n+1,k})

   I_R^{k} &= I_R(u^n, F_{AD}^{k})

   u^{n+1,k+1} &= u^n + \Delta t(F_{AD}^{k} +I_R^{k})\text{.}


Hyperbolics
-----------

Two hyperbolic treatments are available: an unsplit Godunov method with piecewise linear or piecewise parabolic reconstruction (``do_mol = 0``, the default), and the Method of Lines (``do_mol = 1``).

Piecewise Parabolic Method (PPM)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The unsplit piecewise parabolic method is used for regular
geometries. Currently in PeleC, there are 2 variants that can be
chosen through the ``ppm_type`` flag:

* ``ppm_type = 0`` (default) uses a piecewise linear interpolation to reconstruct values at face. This is denoted PLM in the source code.
* ``ppm_type = 1`` is the original PPM method presented in Colella and Woodward [JCP 1984].


For ``ppm_type = 0``, one can control the order of the construction of the slopes with the ``plm_iorder`` flag:

* ``plm_iorder = 1`` sets the slopes to zero;
* ``plm_iorder = 2`` uses the :math:`i-1`, :math:`i`, and :math:`i+1` cells to form a slope;
* ``plm_iorder = 4`` (default) uses the :math:`i-2`, :math:`i-1`, :math:`i`, :math:`i+1`, and :math:`i+2` cells to form a slope.

Any other value of ``ppm_type`` stops the run with an error, and with
embedded boundaries only ``ppm_type = 0`` is accepted. The former Fortran
source had two further variants, an "extrema preserving" PPM
(``ppm_type = 2``) and a PPM/WENO hybrid (``ppm_type = 3``). Neither
value exists in the current source; the hybrid is available through
``use_hybrid_weno``, described next.

With ``ppm_type = 1`` and ``use_hybrid_weno = true``, the PPM
interpolation and slope limiting are replaced by a WENO reconstruction,
following `Motheau and Wakefield, Investigation of finite-volume methods
to capture shocks and turbulence spectra in compressible flows [CAMCOS
2020]`. The WENO scheme is selected with ``weno_scheme``:

* ``weno_scheme = 0`` is the classical 5th order WENO-JS of Jiang and Shu [JCP 1996].
* ``weno_scheme = 1`` is the 5th order WENO-Z method of Borges et al. [JCP 2008].
* ``weno_scheme = 2`` is the 7th order WENO-Z.
* ``weno_scheme = 3`` is the 3rd order WENO-Z.

By default, ``weno_scheme = 1`` is selected and ``use_hybrid_weno = false``.

The rest of this section describes ``ppm_type = 1`` as implemented in
``Source/PPM.H`` (reconstruction and parabola integrals),
``Source/PPM.cpp`` (characteristic tracing) and ``flatten`` in
``Source/Godunov.H``. It follows the presentation of Motheau and
Wakefield and is given in 1D for simplicity; the same steps are applied
in each direction.


System of primitive variables
#############################


First, the system of primitive variables is recast in the following generic form:

.. math::
  
    \frac{\partial \mathbf{Q}}{\partial t} + \mathbf{A} \frac{\partial \mathbf{Q}}{\partial x} = \mathbf{S}_{\mathbf{Q}}. \label{eqn:prim_var_eq}
  

Here :math:`\mathbf{Q}` is the primitive state vector, :math:`\mathbf{A}=\partial \mathbf{F}/\partial \mathbf{Q}` and :math:`\mathbf{S}_{\mathbf{Q}}`
are the viscous source terms reformulated in terms of the primitive variables.

In one dimension, this comes:

.. math::
  
  \left(\begin{array}{c}
  \rho \\
  u \\
  p \\
  \rho e
  \end{array}\right)_t 
  +
  \left(\begin{array}{cccc}
  u & \rho &  0 & 0  \\
  0 & u &  \frac{1}{\rho} & 0  \\
  0 & \rho c^2 & u & 0 \\
  0 & \rho e + p & 0 & u 
  \end{array}\right)
  \left(\begin{array}{c}
  \rho \\
  u \\
  p \\
  \rho e 
  \end{array}\right)_x
  =
  \mathbf{S}_{\mathbf{Q}}
  

Note that here, the system of primitive variables has been extended to include an additional equation for the internal energy,
denoted :math:`e`. The implementation reconstructs :math:`\rho e` with the other variables but does not use its traced value: after the tracing,
:math:`\rho e` at the edge is recomputed from the equation of state with the traced density, pressure and mass fractions.
The mass fractions and the transverse velocities are carried by the :math:`u` wave alone.

The eigenvalues of the matrix :math:`\mathbf{A}_x` are given by:

.. math::
   \mathbf{\Lambda}\left(\mathbf{A}_x\right) = \{u-c,u,u,u+c\}.
  
The right column eigenvectors are:

.. math::
   :label: matrix_lx
  
   \mathbf{r}_x =
   \left(\begin{array}{ccccc}
   1 & 1 &  0  & 1 \\
   -\frac{c}{\rho} &  0 & 0 & \frac{c}{\rho} \\
   c^2 & 0  & 0 & c^2 \\
   h & 0 &  1  & h
   \end{array}\right).
  
The left row eigenvectors, normalized so that :math:`\mathbf{l}_x\cdot\mathbf{r}_x = \mathbf{I}` are:

.. math::
   :label: matrix_rx

   \mathbf{l}_x =
   \left(\begin{array}{ccccc}
   0 & -\frac{\rho}{2c} &  \frac{1}{2c^2}  & 0 \\
   1 & 0  & -\frac{1}{c^2}  & 0 \\
   0 & 0 &  -\frac{h}{c^2}  & 1 \\
   0 & \frac{\rho}{2c} & \frac{1}{2c^2}  & 0
   \end{array}\right).

Note that here, :math:`c` and :math:`h = e + p/\rho` are the sound speed and the specific enthalpy, respectively.

Edge state prediction
#####################

The fluxes are reconstructed from time-centered edge state values. Thus, the primitive variables are first interpolated in space with the PPM method,
then a characteristic tracing operation is performed to extrapolate in time their values at :math:`n+1/2`.


* Interpolation and slope limiting


Basically the goal of the algorithm is to compute a left and a right state of the primitive variables at each edge in order to provide inputs for the Riemann problem to solve. 

First, the average cross-cell difference is computed for each primitive variable with a quadratic interpolation as follows:

.. math::
   \delta q_i = \frac{1}{2} \left(q_{i+1} - q_{i-1}\right).
  
In order to enforce monotonicity, :math:`\delta q_i` is limited with the van Leer [1979] method:

.. math::
  \delta q_i^* = \begin{cases}
  \min \left(|\delta q_i|,2|q_{i+1}-q_i|,2|q_i - q_{i-1}|\right)\text{sgn}\left(\delta q_i\right), & \text{if}\; \left(q_{i+1}-q_i\right)\left(q_i - q_{i-1}\right) > 0, \\
  0, & \text{otherwise},
  \end{cases}

and the interpolation of the primitive values to the cell face :math:`q_{i+\frac{1}{2}}` is estimated with:
 
.. math::
  q_{i+\frac{1}{2}} = q_i + \frac{1}{2}\left(q_{i+1}-q_i \right)-\frac{1}{6}\left(\delta q_{i+1}^* - \delta q_i^* \right).

In order to enforce that :math:`q_{i+\frac{1}{2}}` lies between the adjacent cell averages, the following constraint is imposed:

.. math::
  \min\left(q_i,q_{i+1} \right) \leqslant q_{i+\frac{1}{2}} \leqslant \max\left(q_i,q_{i+1} \right).

The next step is to set the values of :math:`q_{R,i-\frac{1}{2}}` and :math:`q_{L,i+\frac{1}{2}}`, which are the right and left state at the edges bounding a computational cell.
Two limiters are applied, in this order: a flattening of the profile near strong shocks, and then a limiter that enforces
that the interpolated parabolic profile is monotone. The second is the form given by Colella and Sekora [2008], which differs slightly from
the original one of Colella and Woodward [1984].

First, the edge state values are defined as:

.. math::
  q_{L,i+\frac{1}{2}} = q_{i+\frac{1}{2}},

  q_{R,i-\frac{1}{2}} = q_{i-\frac{1}{2}}.

Then the flattening limiter is imposed as follows:

.. math::
  q_{L,i+\frac{1}{2}} \leftarrow \chi_i q_{L,i+\frac{1}{2}} + \left(1-\chi_i\right) q_i,

  q_{R,i-\frac{1}{2}} \leftarrow \chi_i q_{R,i-\frac{1}{2}} + \left(1-\chi_i\right) q_i,
  

where :math:`\chi_i` is a flattening coefficient computed from the local pressure and velocity: :math:`\chi_i = 1` leaves the profile unchanged and
:math:`\chi_i = 0` reduces it to the cell average. With ``use_flattening = 0``, :math:`\chi_i = 1` everywhere. Its evaluation is presented below.

A non-dimensional shock resolution parameter :math:`\beta_{x,i}` is constructed in cell :math:`i` (the indices :math:`j,k` are omitted) as

.. math::

  \beta_{x,i} = \frac{|P_{i+1} - P_{i-1}|}{|P_{i+2}-P_{i-2}|}.

If :math:`\beta_{x,i}` is 0.5 the pressure :math:`P` is linear across the stencil; values near 1 indicate a jump confined to two cells.
It is turned into a ramp with two parameters :math:`a_0 = 0.75` and :math:`a_1 = 0.85`,

.. math::
	z_{x,i} = \max\left(0,\min\left(1,\frac{\beta_{x,i}-a_0}{a_1-a_0}\right)\right),

which is applied only where the cell is in a shock, that is, where the pressure jump is strong and the flow is compressive:

.. math::
	\hat\chi_{x,i} =\begin{cases}
    1, & \text{if}\; \dfrac{|P_{i+1} - P_{i-1}|}{\min\left(P_{i+1},P_{i-1}\right)} > 0.33 \;\text{and}\; u_{i-1} - u_{i+1} \geqslant 0,\\
    0, & \text{otherwise}.
  \end{cases}

The coefficient in direction :math:`x` takes the stronger of the values in the cell and in its neighbour :math:`i_s` on the low-pressure side
(:math:`i_s = i-1` if :math:`P_{i+1} > P_{i-1}`, and :math:`i_s = i+1` otherwise):

.. math::
	\tilde \chi_{x,i} = 1 - \max\left(\hat\chi_{x,i}\, z_{x,i},\; \hat\chi_{x,i_s}\, z_{x,i_s}\right).

The flattening coefficient of the cell is the smallest over the directions,

.. math::
	\chi_{ijk} = \min\left(\tilde \chi_{x,ijk},\tilde \chi_{y,ijk},\tilde \chi_{z,ijk}\right),

and the same :math:`\chi_{ijk}` is used for the reconstruction in every direction. Where the stencil of three cells on either side is not
available, :math:`\tilde\chi = 1`.

Finally, the monotonization is performed with the following procedure:

.. math::
   q_{L,i+\frac{1}{2}} = q_{R,i-\frac{1}{2}} = q_i \hspace{0.8cm} &\text{if}  \hspace{0.2cm}   \left(q_{L,i+\frac{1}{2}} - q_i \right)\left(q_i - q_{R,i-\frac{1}{2}}\right) \leqslant 0, \\
  q_{L,i+\frac{1}{2}} = 3 q_i - 2 q_{R,i-\frac{1}{2}} \hspace{0.8cm} &\text{otherwise, if}  \hspace{0.2cm} |q_{L,i+\frac{1}{2}}-q_i| \geqslant 2|q_{R,i-\frac{1}{2}}-q_i|, \\ 
  q_{R,i-\frac{1}{2}} = 3 q_i - 2 q_{L,i+\frac{1}{2}} \hspace{0.8cm} &\text{otherwise, if}  \hspace{0.2cm} |q_{R,i-\frac{1}{2}}-q_i| \geqslant 2|q_{L,i+\frac{1}{2}}-q_i|.

With ``use_hybrid_weno = true`` the two edge values come from the WENO reconstruction instead, and neither the flattening nor this
limiter is applied to them; the steps below are unchanged.
  



* Piecewise Parabolic Reconstruction


Once the limited values :math:`q_{R,i-\frac{1}{2}}` and :math:`q_{L,i+\frac{1}{2}}` are known, the limited piecewise parabolic reconstruction
in each cell is done by computing the average value swept out by parabola profile across a face, assuming that it moves at the speed of a
characteristic wave :math:`\lambda_k`. The average is defined by the following integrals:


.. math::
  :label: int_parab_2

    \mathcal{I}^{(k)}_{+} \left(q_i \right) &= \frac{1}{\sigma_k \Delta x}\int^{(i+1/2)\Delta x}_{((i+1/2)-\sigma_k)\Delta x} q_i^I\left(x\right){\rm d}x,

    \mathcal{I}^{(k)}_{-} \left(q_i \right) &= \frac{1}{\sigma_k \Delta x}\int^{((i-1/2)+\sigma_k)\Delta x}_{(i-1/2)\Delta x} q_i^I\left(x\right){\rm d}x,

with :math:`\sigma_k = |\lambda_k|\Delta t / \Delta x`, where :math:`\lambda_k=\{u-c,u,u,u+c\}` is evaluated at the cell centre, while :math:`\Delta t` and :math:`\Delta x` are the discretization
step in time and space, respectively, with the assumption that :math:`\Delta x` is constant in the computational domain.

The parabolic profile is defined by

.. math::
    q_i^I \left(x\right) = q_{R,i-\frac{1}{2}} + \xi\left(x\right)\left[q_{L,i+\frac{1}{2}} - q_{R,i-\frac{1}{2}} + q_{i,6}\left(1-\xi\left(x\right)\right)\right]
  
with 

.. math::
   :label: parabolic_profile

   q_{i,6} = 6 q_i - 3\left(q_{R,i-\frac{1}{2}} + q_{L,i+\frac{1}{2}} \right).   

and

.. math::
  \xi \left(x\right) = \frac{x-x_{i-\frac{1}{2}}}{\Delta x}, \hspace{0.8cm} x_{i-\frac{1}{2}} \leqslant x \leqslant x_{i+\frac{1}{2}}

Substituting :eq:`parabolic_profile` in :eq:`int_parab_2` leads to the following explicit formulations:

.. math::
    \mathcal{I}^{(k)}_{+} \left(q_i \right) &= q_{L,i+\frac{1}{2}} - \frac{\sigma_k}{2}\left[q_{L,i+\frac{1}{2}} - q_{R,i-\frac{1}{2}} - \left(1-\frac{2}{3}\sigma_k \right) q_{i,6} \right],

  \mathcal{I}^{(k)}_{-} \left(q_i \right) &= q_{R,i-\frac{1}{2}} + \frac{\sigma_k}{2}\left[q_{L,i+\frac{1}{2}} - q_{R,i-\frac{1}{2}} + \left(1-\frac{2}{3}\sigma_k \right) q_{i,6} \right].

These hold for a wave that moves toward the face concerned (:math:`\lambda_k > 0` for :math:`\mathcal{I}_{+}`, :math:`\lambda_k < 0` for
:math:`\mathcal{I}_{-}`). For a wave that moves away from it the edge value itself is used:
:math:`\mathcal{I}^{(k)}_{+} = q_{L,i+\frac{1}{2}}` and :math:`\mathcal{I}^{(k)}_{-} = q_{R,i-\frac{1}{2}}`.


* Characteristic tracing and flux reconstruction

The next step is to extrapolate in time the integrals :math:`\mathcal{I}^{(k)}_{\pm}` to get the left and right edge states at time :math:`n+1/2`.
This procedure is complex, especially in multi-dimensions where transverse terms are taken into account; the complete detailed procedure can be found in Miller[2002].
In 1D, the left and right edge states are computed as follows:

.. math::
  q_{L,i+\frac{1}{2}}^{n+\frac{1}{2}} &= \mathcal{I}^{(k=u+c)}_{+} - \sum_{k:\lambda_k > 0} \mathbf{l}_k \cdot \left[\mathcal{I}^{(k=u+c)}_{+}-\mathcal{I}^{(k)}_{+}  \right] \mathbf{r}_k,

  q_{R,i-\frac{1}{2}}^{n+\frac{1}{2}} &= \mathcal{I}^{(k=u-c)}_{-} - \sum_{k:\lambda_k \leqslant 0} \mathbf{l}_k \cdot \left[\mathcal{I}^{(k=u-c)}_{-}-\mathcal{I}^{(k)}_{-}  \right] \mathbf{r}_k,

where :math:`\mathbf{l}_k` and :math:`\mathbf{r}_k` are the left row and right column of the matrices defined at :eq:`matrix_rx` and :eq:`matrix_lx` for each eigenvalue :math:`k`.
The first term is the reference state, the average under the fastest wave moving toward the face, and the sums add the jumps
carried by the waves that reach it. The eigenvectors are evaluated at the reference state, and the waves are selected with the
cell-centred :math:`u` and :math:`c`.

Three points of the implementation differ from the general form of the method:

* Source terms are not included in this step. They are added to the edge states together with the transverse corrections
  (``pc_transd`` and related functions in ``Source/Godunov.H``).
* Only :math:`\rho`, the normal velocity and :math:`p` are obtained from the characteristic projection. The transverse velocities and the mass
  fractions are :math:`\mathcal{I}^{(k=u)}_{\pm}`, and :math:`\rho e` is recomputed from the equation of state.
* The traced density and pressure are kept positive by a floor at the smallest representable number.

 
Finally, the time-centered fluxes are computed using an approximate Riemann problem solver. At the end of this procedure the primitive variables are centered in time at :math:`n+1/2`,
and in space at the edges of a cell. This is the so-called `Godunov state` and the convective fluxes can be computed to create the advective source term. 
 
 


Method of Lines with Characteristic Extrapolation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.. _MOL: 

An alternative formulation well suited to Embedded Boundary geometry treatment and also available for regular grids is available and based on a method of lines approach. For each direction, characteristic extrapolation is used to compute left and right states at the cell faces:

.. math::
  {u^l_\perp} = u^- + \frac{1}{2\rho^-}\left( \alpha^-_2 - \alpha^-_1\right)

  {p^l} = p^- + \frac{c}{2}\left( \alpha^-_2 +\alpha^-_1\right)

  u^l_{\parallel, 1} = v^- + \frac{1}{2} \alpha^-_3

  u^l_{\parallel, 2} = w^- + \frac{1}{2} \alpha^-_4

  \rho^l Y_k^l = Y_k^-\rho^- + \frac{1}{2c}\left[\alpha^-_{4+k} + Y_k^-\left(\alpha^-_1 + \alpha^-_2\right)\right]

  \rho^l = \sum{\rho^lY_k^l}

  Y_k^l = \frac{\rho^l Y_k^l}{\rho^l}

The right states are computed as:

.. math::
  {u^r_\perp} = u^+ - \frac{1}{2\rho^+}\left( \alpha^+_2 - \alpha^+_1\right)

  {p^r} = p^+ - \frac{c}{2}\left( \alpha^+_2 +\alpha^+_1\right)

  u^r_{\parallel, 1} = v^- - \frac{1}{2} \alpha^-_3

  u^r_{\parallel, 2} = w^- - \frac{1}{2} \alpha^-_4

  \rho^r Y_k^r = Y_k^+\rho^+ - \frac{1}{2c}\left[\alpha^+_{4+k} + Y_k^+\left(\alpha^+_1 + \alpha^+_2\right)\right]

  \rho^r = \sum{\rho^rY_k^r}

  Y_k^r = \frac{\rho^r Y_k^r}{\rho^r}

The computations in the y- and z- direction are analogous; the flux on an EB face to apply a no-slip boundary condition at a wall is somewhat different. In that case, the left and right states are taken as the state at the cell center, except for the velocity is reflected across the EB face. That is:

.. math:: 
  u^l_\perp = - u \cdot \vec{n}

  u^l_{\parallel, 1} = u^l_{\parallel_2} = 0.0

  p^l = p

  Y_k^l = Y_k

  \rho^l = \rho

and, as noted the right state is identical except for:

.. math::
  u^r_\perp = - u^l_\perp

Once the left and right states are computed, a Riemann solver (in this case one preserving the physical constraints on the intermediate state) is used to compute fluxes that are assembled into a conservative and non-conservative update for the regular and cut cells.

The characteristic extrapolation requires (slope limited) fluxes, which computes the slope routines compute (limited) slopes as:

.. math::
  \Delta_1^- = 0.5\frac{1}{c}\left(p-p^-\right) - 0.5 \rho \left( u - u^-\right)  

  \Delta_2^- = 0.5\frac{1}{c}\left(p-p^-\right) + 0.5 \rho \left( u - u^-\right)  

  \Delta_3^- = v - v^-

  \Delta_4^- = w - w^-

  \Delta^-_{k=5..nspecies} = \rho Y_k - \rho^- Y_k^- - \frac{1}{c^2}Y_k \left(p-p^-\right)

If cell is irregular, or neighbor to left is irregular, :math:`\Delta^- = 0.0`.

.. math::
  \Delta_1^+ = 0.5\frac{1}{c}\left(p^+ - p\right) - 0.5\rho\left(u^+ - u\right)

  \Delta_2^+ = 0.5\frac{1}{c}\left(p^+ - p\right) + 0.5\rho\left(u^+ - u\right)

  \Delta_3^+ = v^+ - v

  \Delta_4^+ = w^+ - w

  \Delta_{5...nspc}^+ = \rho^+ Y_k^+ - \rho Y_k - \frac{Y_k}{c^2}\left(p^+ - p \right)

Again, if cell is irregular, or neighbor to right is irregular, :math:`\Delta^+ = 0.0`. Finally, the slopes are limited according to:

.. math::
  \Delta_i = \frac{1}{2}\left(\Delta_i^- + \Delta_i^+\right)


  \alpha_i^{\mathrm{lim}} = \mathrm{sign}\left\{\Delta_i \right\} \cdot \min\left\{ \Delta^{lim}_i, \left|\Delta_i \right|\right\}

where:

.. math::
  \Delta^{lim} = \left\{ \begin{aligned} {} 2 \min\left\{ |\Delta^-|,|\Delta^+|\right\} \quad& \mathrm{if} \Delta^- \cdot \Delta^+ \ge 0 \\ 0 & \quad \mathrm{otherwise}\end{aligned}\right.

The formulation of the y- and z-directions is analogous to the x-direction. One can control the order of the construction of the slopes with the ``mol_iorder`` flag:

* ``mol_iorder = 1`` sets the slopes to zero;
* ``mol_iorder = 2`` uses the procedure described above.


Comparison of PPM and MOL for the decay of homogeneous isotropic turbulence
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Comparison of PPM and MOL were performed using the decay of
homogeneous isotropic turbulence. Initial conditions for the velocity
fields were provided by an incompressible spectral simulation. The
comparisons were performed at :math:`N=128^3` and :math:`512^3`. While
generally exhibiting similar results, the MOL is more dissipative that
the PPM, as shown in the figure below. For the MOL at :math:`N =
512^3`, the maximum relative error in kinetic energy is :math:`0.9\%`
and :math:`k_{90}= 3 k_{\lambda_0}` at :math:`t=5\tau`, for the PPM,
these numbers are :math:`0.5\%` and :math:`4 k_{\lambda_0}`. The
dissipation rate is under-predicted for the MOL. The energy spectra at
high wave-numbers for the MOL are lower than those for the
PPM. Finally, the MOL has a more restrictive CFL condition (CFL=0.3),
and, therefore, MOL simulations were approximately three times slower
than PPM simulations.

.. figure:: /images/KE_mol_ppm.png
   :align: center
   :figwidth: 40%

   Kinetic energy as a function of time. Solid red: PPM at :math:`N=128^3`; dashed green: MOL at :math:`N=128^3`; dot-dashed  blue: PPM at :math:`N=512^3`; dotted orange: MOL at :math:`N=512^3`; dashed black: spectral code.

.. figure:: /images/dissipation_mol_ppm.png
   :align: center
   :figwidth: 40%

   Dissipation as a function of time. Solid red: PPM at :math:`N=128^3`; dashed green: MOL at :math:`N=128^3`; dot-dashed  blue: PPM at :math:`N=512^3`; dotted orange: MOL at :math:`N=512^3`; dashed black: spectral code.

.. figure:: /images/E3D_mol_ppm.png
   :align: center
   :figwidth: 40%

   Three dimensional energy spectrum at :math:`t = 5\tau`. Solid red: PPM at :math:`N=128^3`; dashed green: MOL at :math:`N=128^3`; dot-dashed  blue: PPM at :math:`N=512^3`; dotted orange: MOL at :math:`N=512^3`; dashed black: spectral code.


Advection schemes and EB
~~~~~~~~~~~~~~~~~~~~~~~~

The two main advection schemes (PLM and MOL) described above support the use of complex geometry in the domain (as implemented using the :ref:`Embedded Boundary (EB) formulation <EB>`). While the PLM advection scheme is preferred numerically (less dissipative scheme), the PLM implementation with EB is a recent addition and has not had the same extensive testing as the MOL scheme with EB. Both PLM and MOL may also have issues when the EB intersects the boundary at an angle (this remains to be solved).


Diffusion
---------

One of two diffusion models is selected during the compilation of PeleC, based on the choice of the equation-of-state: a simple model for ideal gases, and a more involved model when real gases are employed.  In both cases, the associated derivatives are discretized in space with a straightforward centered finite-volume approach.  Transport coefficients (discussed below) are computed at cell centers from the evolving state data, and are arithmetically averaged to cell faces where they are needed to evaluate the transport fluxes.  The time discretization for the transport terms is fully explicit and second-order.  Although formally this approach leads to a maximum :math:`\Delta t` restriction for time evolution that scales as :math:`\Delta x^2`, it is well known that for resolved flows the CFL constraint will provide the most restrictive time step limitation (ignoring chemical times). Note that when subgrid models are employed for advection, or stiff reactions are incorporated with an explicit treatment of chemistry, the maximum achievable :math:`\Delta t` may be considerably smaller than the CFL limit, and other integration approaches might perform significantly better.

Ideal Gas Diffusion
~~~~~~~~~~~~~~~~~~~

To close the system for a mixture of ideal gases, we adopt the definition for internal energy used in the CHEMKIN standard,

.. math::

    e=\sum_m Y_m e_m(T)

where :math:`e_m` is the species :math:`m` internal energy, as specified in the thermodynamics database for the mixture. For ideal gases, the transport fluxes can be written as:

.. math::

    &&\boldsymbol{\mathcal{F}}_{m} = \rho Y_m \boldsymbol{V_m} = - \rho D_{m,mix} \nabla X_m

    &&\Pi_{i,j} = \frac{2}{3} \mu \delta_{i,j} \frac{\partial {u_k}}{\partial x_k} - \mu \Big(
    \frac{\partial  u_i}{\partial x_j} + \frac{\partial  u_j}{\partial x_i}\Big)
   
    &&\boldsymbol{\mathcal{Q}} =  \sum_m h_m \boldsymbol{\mathcal{F}}_{m}  - \lambda \nabla T

The mixture-averaged transport coefficients discussed above (:math:`\mu`, :math:`\lambda` and :math:`D_{m,mix}`) can be evaluated from transport properties of the pure species. We follow the treatment used in the EGLib library, based on the theory/approximations developed by Ern and Givangigli (however, `PeleC` uses a recoded version of these routines that are thread safe and vectorize well on suitable processors).


The following choices are currently implemented in `PeleC`

* The viscosity, :math:`\mu`, is estimated based on an empirical mixture formula (with :math:`\alpha = 6`):

.. math::

    \mu = \Big( \sum_m X_m (\mu_m)^{\alpha} \Big)^{1/\alpha}
    
* The conductivity, :math:`\lambda`, is also calculated using a similar formula as that :math:`\mu` but with :math:`\alpha = 1/4`:

.. math::

    \lambda = \Big( \sum_m X_m (\lambda_m)^{\alpha} \Big)^{1/\alpha}

* The diffusion flux is approximated using the diagonal matrix :math:`diag(\widetilde{ \Upsilon})`, where:

.. math::

    \widetilde{ \Upsilon}_m =  D_{m,mix}, \;\;\;\mbox{where} \;\;\;
    D_{m,mix} = \frac{1-Y_m}{ \sum_{j \neq m} X_j / \mathcal{D}_{m,j}}

This leads to a mixture-averaged approximation that is similar to that of Hirschfelder-Curtiss:

.. math::

    \rho Y_m \boldsymbol{V_m} = - \rho D_{m,mix} \nabla X_m 

Note that with these definitions, there is no guarantee that :math:`\sum \boldsymbol{\mathcal{F}}_{m} = 0`, as required for mass conservation. An arbitrary *correction flux,* consistent with the mixture-averaged diffusion approximation, is added in PeleC to enforce conservation.

The pure species and mixture transport properties are evaluated with (thread-safe, vectorized) EGLib functions, which require as input polynomial fits of the logarithm of each quantity versus the logarithm of the temperature.

.. math::

    ln(q_m) = \sum_{n=1}^4 a_{q,m,n} ln(T)^{(n-1)} 

:math:`q_m` represents :math:`\eta_m`, :math:`\lambda_m` or :math:`D_{m,j}`. These fits are generated as part of a preprocessing step managed by the tool `FUEGO` based on the formula (and input data) discussed above. The role of `FUEGO` to preprocess the model parameters for transport as well as chemical kinetics and thermodynamics, is discussed in some detail in <Section FuegoDescr>.


Multicomponent Diffusion
~~~~~~~~~~~~~~~~~~~~~~~~

As an option for ideal gases, `PeleC` can replace the mixture-averaged species diffusion model by the full multicomponent model of Ern and Giovangigli, using the capabilities of the `Simple` transport model of `PelePhysics` (see the PelePhysics transport documentation). It is enabled at run time with ``pelec.use_multicomponent_diffusion = 1`` and requires the Fuego equation of state with `Simple` transport, no sprays and no soot, and explicit species and energy diffusion (``pelec.diffuse_spec = 1``, ``pelec.diffuse_enth = 1``, ``pelec.diffuse_temp = 1``). The species fluxes are then

.. math::

    \boldsymbol{\mathcal{F}}_{k} = - \sum_j \rho \widetilde{D}_{kj} \left( \boldsymbol{d}_j + \chi_j \frac{\nabla T}{T} \right), \qquad
    \boldsymbol{d}_j = \nabla X_j + (X_j - Y_j) \frac{\nabla p}{p},

where :math:`\rho \widetilde{D}_{kj} = \rho Y_k D_{kj}` is the multicomponent flux diffusion matrix (symmetric :math:`D_{kj}`, columns of :math:`\rho \widetilde{D}` summing to zero) and :math:`\chi_j = X_j \tilde{\chi}_j` are the thermal diffusion ratios. Because the columns of the matrix sum to zero, :math:`\sum_k \boldsymbol{\mathcal{F}}_{k} = 0` holds exactly and no correction flux is applied. The matrix and the thermal diffusion ratios are evaluated at cell centers by `PelePhysics` (``transport.matrix_diffusion_niter`` projected iterations for the matrix, default 2) and averaged arithmetically to the faces (the harmonic averaging selected by ``pelec.transport_harmonic_mean`` still applies to :math:`\mu`, :math:`\xi` and :math:`\lambda`). The heat flux becomes

.. math::

    \boldsymbol{\mathcal{Q}} = \sum_k h_k \boldsymbol{\mathcal{F}}_{k} - \lambda \nabla T + p \sum_k \chi_k \boldsymbol{V}_k ,

where the last (Dufour) term is added when ``pelec.use_dufour = 1``. The thermal diffusion (Soret) term in :math:`\boldsymbol{\mathcal{F}}_{k}` is added when ``pelec.use_soret = 1``; it requires one of the multicomponent conductivity models of `PelePhysics`, ``transport.conductivity_model = lct1`` or ``lct3``, which then also provides :math:`\lambda` (for all PeleC diffusion fluxes, including isothermal walls) instead of the empirical mixture rule above. The sign convention of :math:`\tilde{\chi}` is that of EGlib: light species have :math:`\chi_k < 0` and drift towards hot regions. ``pelec.use_dufour`` requires ``pelec.use_soret``. The LCT models are opt-in in `PelePhysics`: build with ``USE_LCT_TRANSPORT=TRUE`` (GNU make) or ``PELE_PHYSICS_ENABLE_LCT_TRANSPORT=ON`` (CMake); without it ``pelec.use_soret`` aborts at setup. Note that selecting an LCT model changes the conductivity everywhere, not only where the Soret term matters: over flame compositions :math:`\lambda_{LCT}` differs from the mixture rule by -25 % to +7 % (hydrogen and methane mechanisms), and the isothermal-wall heat flux uses the same :math:`\lambda`. On the LiDryer premixed-flame regression case the conductivity model accounts for most of the temperature difference between the multicomponent and the mixture-averaged results (0.9 K of 1.2 K after 200 steps), the Soret term for most of the change in the H-atom profile (4 %).

Note that the PelePhysics mixture-averaged Soret option ``transport.use_soret`` remains unsupported in `PeleC`. The multicomponent path stores :math:`N^2 + N + 1` additional transport coefficients per cell, ghost cells included (91 doubles per cell for the 9-species LiDryer mechanism, 2863 doubles or 23 KB per cell for 53 species), and its flux evaluation is :math:`\mathcal{O}(N^2)` per face, so it is intended for small to moderate mechanisms. In this mode ``problem_modify_transport_coeffs`` can modify :math:`\mu`, :math:`\xi` and :math:`\lambda` but not the species diffusivities. With this option a species diffusion time-step limit, based on a Gershgorin bound of the spectral radius of the diffusion matrix, is added to the explicit diffusion stability constraints (the mixture-averaged model relies on the thermal diffusion limit alone); the bound is evaluated together with the diffusion coefficients and reused by the time-step estimate of the following step, so it costs no additional transport evaluation (the matrix is evaluated directly only for the first estimate on a level, after initialization, restart or regridding). The regression test inputs ``Exec/RegTests/PMF/pmf-lidryer-multicomp.inp`` and ``pmf-lidryer-matrixdiff.inp`` show the option on a premixed hydrogen flame.

Reaction
--------

A chemical reaction network is evaluated to determine the reaction source term.  The reaction network is selected at build time by setting the `CHEMISTRY_MODEL` flag in the makefile, where the value refers to one of the models available in `PelePhysics`. New models can be generated using `Fuego`, currently not part of `PelePhysics` but slated for inclusion in the near future.


Equation of State
-----------------

Several equation of state models are available based on ideal gas, gamma law gas or non-ideal equation of state.  These are implemented through the `PelePhysics` module. 
