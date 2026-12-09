# NSCBC-Acoustic

A right-running isentropic acoustic pulse in a quiescent gas, launched toward a
subsonic outflow at `x-hi`. `x-lo` is a wall and `y` is periodic, so the only
thing that can absorb the pulse is the outflow boundary. This is the AMReX-side
counterpart of check C4 in `Verification/NSCBC1D`: the same physical problem,
solved by a completely different code path, as a cross-check that the boundary
condition survives contact with the framework.

## Running it

```sh
./PeleC2d.<comp>.ex nscbc-acoustic.inp                      # characteristic
./PeleC2d.<comp>.ex nscbc-acoustic.inp pelec.bc_nscbc=0     # hard boundary
```

`<comp>` is the GNU make build's compiler suffix (`gnu`, `llvm`, ...); build
with `make -j TPL && make -j` here. A CMake build names the executable
`PeleC-NSCBC-Acoustic` instead.

With `bc_nscbc = 0` the problem's `bcnormal` imposes the ambient pressure
directly in the ghost cells — deliberately crude, so the comparison is stark.
With `bc_nscbc = 1` the `bcnormal_nscbc` hook in `prob.H` returns an outflow
target and the characteristic treatment takes over. Note how little the hook
has to say: for a pure non-reflecting outflow the target pressure is the only
quantity that may be specified, so it is the only quantity it sets.

## Results

`L = 10 cm`, `c = 34719 cm/s`, so one acoustic transit is `2.88e-4 s`. Run to
`t = 4.6e-4 s` (1.6 transit times), by which point the pulse has crossed the
outflow. `R` is the peak residual pressure disturbance in the upstream half,
measured from that half's median (so the σ-driven anchoring adjustment is not
miscounted as a reflected wave, and a strong reflected pulse does not drag the
baseline), divided by the incident amplitude. The sections below measure
against the instantaneous domain mean instead, as the 1-D driver does; on that
measure σ = 0.25 reads 0.752%.

| boundary treatment | R [%] | mean p at end [dyn/cm²] |
|---|---|---|
| hard: ambient p imposed in the ghost cells | **97.3** | 1013178.3 |
| NSCBC, σ = 0.25 | **0.81** | 1013241.8 |

Target pressure is 1013250.0. The hard boundary reflects essentially the whole
pulse; the characteristic treatment reduces the reflection by a factor of 120
and holds the mean pressure to 8 parts per million of the target.

To reproduce the table, run each case into its own directory and measure
the final plotfile with `Verification/NSCBCFields` (its `fielddump`, and the
`load` helper in `metrics.py`; see `../NSCBC-COVO/README.md` for the build).
Both measures are printed:

```sh
mkdir nscbc hard
(cd nscbc && ../PeleC2d.<comp>.ex ../nscbc-acoustic.inp)
(cd hard && ../PeleC2d.<comp>.ex ../nscbc-acoustic.inp pelec.bc_nscbc=0)
V=../../../Verification/NSCBCFields
for d in nscbc hard; do
  $V/fielddump.<comp>.ex $(ls -d $d/plt* | tail -n 1) pressure $d.dat
done
```

```python
import sys, numpy as np
sys.path.insert(0, "../../../Verification/NSCBCFields")
from metrics import load
amp = 1.0e-3 * 1.01325e6                    # prob.amp * p_amb
for d in ("nscbc", "hard"):
    x, y, a, t = load(d + ".dat")
    p = a.mean(axis=0)                      # y is periodic and uniform
    up = p[x < 0.5 * (x[0] + x[-1])]        # upstream half
    R_med = np.abs(up - np.median(up)).max() / amp
    R_mean = np.abs(p - p.mean()).max() / amp
    print(d, f"R = {100*R_med:.2f}%  (domain mean: {100*R_mean:.3f}%)  mean p = {p.mean():.1f}")
```

**Cross-check.** The standalone 1-D driver predicts `R = 0.758%` at σ = 0.25
(`Verification/NSCBC1D/README.md`), measured against the domain mean. PeleC's
2-D Godunov solve gives 0.752% on the same measure. Two independent solvers,
two independent implementations of the surrounding machinery, agreeing to 1%
on a quantity that spans two orders of magnitude between the good and bad
boundary conditions. That agreement is the point of
having both.

## Things worth trying

* `pelec.bc_nscbc_sigma = 0` — perfectly non-reflecting; R drops further, and
  the mean pressure is then unanchored and free to drift over a long run.
* `pelec.bc_nscbc_sigma = 2.0` — over-relaxed; the reflection grows roughly
  linearly in σ.
* `pelec.bc_nscbc_order = 1` — zeroth-order extrapolation of the outgoing
  invariant instead of minmod-limited linear.
* `pelec.bc_nscbc_pin_farfield = 1` — the value-pin formulation, which is both
  non-reflecting and anchored but does not converge under mesh refinement.
* Refine `amr.n_cell` and confirm R does not grow: the relaxation is a rate,
  not a per-cell value blend, so it is grid-converged.

## Three dimensions

The same sources build in 1-D, 2-D and 3-D — `AMREX_SPACEDIM`, `AMREX_D_DECL`,
`AMREX_D_TERM` and `AMREX_D_EXPR` throughout — so only the inputs file changes.
The 2-D planar result is unmoved: mean pressure at the end is 1013178.3 with a
hard boundary and 1013241.8 with the characteristic one, the same to the last
printed digit as before the conversion.

| inputs | what it is |
|---|---|
| `nscbc-acoustic.inp` | 2-D planar; the historical regression |
| `nscbc-acoustic-corner.inp` | 2-D planar with y WALLS: the wall/NSCBC corner seam |
| `nscbc-acoustic-3d.inp` | 3-D planar; confirms the kernel builds and runs in 3-D |
| `nscbc-acoustic-3d-radial.inp` | 3-D radial, **all six faces characteristic** |
| `nscbc-acoustic-duct.inp` | forced duct: the PeleC half of driver t3/t5 (below) |

### The wall/NSCBC corner (`nscbc-acoustic-corner.inp`)

The planar pulse again, but with `NoSlipWall` above and below instead of
periodic — so the characteristic outflow at x-hi meets a wall at two
corners, and the fill mirrors its tangential stencil rows across the walls
(reflect_odd components negated).
The pulse is uniform in y and carries no v, so the exact solution stays
y-uniform through the crossing: any y-structure in the residual, and any v
anywhere, is corner-manufactured, with no reference solution needed.
Measured (2026-08-25, unified reversal closure; re-measured 2026-12-01 with
the wall rows mirrored, unchanged): upstream-half residual
R = 0.752% — identical to the periodic-y baseline to the third digit — with
y-structure 0.0000% of the incident amplitude and max|v| 0.000% of the
incident velocity. The corner is invisible.

### Why the radial case exists

A planar pulse loads one face at normal incidence, which is what the 2-D run
already tests. It says nothing about a ghost cell that lies outside the domain
in two or three directions at once — and that is the part of `BCfill.cpp` with
no 1-D analogue, so the standalone driver cannot reach it either.

A radial pulse reaches the six faces at normal incidence, the twelve edges at
45°, and the eight corners along the body diagonal, in one run. Because the
initial condition is exactly isotropic about the box centre, **any** departure
from sphericity in the departing front is boundary-generated; no reference
solution is needed to say so.

`metrics.py sphericity` reports the spread in the front radius over ~4000
directions, binned by χ, the angle to the nearest face normal: χ = 0 is a face
centre, 45° an edge, 54.7° a corner. Rays whose front has already left are
dropped, so as time goes on the surviving rays are exactly the oblique ones.

### What it measures

`c = 34719 cm/s`, box 5 cm, 96³. The front reaches the faces at 7.2×10⁻⁵ s, the
edges at 1.02×10⁻⁴ and the corners at 1.25×10⁻⁴.

| t [s] | rays | χ range | radius spread % | amplitude spread % |
|---|---|---|---|---|
| | | | NSCBC / hard | NSCBC / hard |
| 3.0×10⁻⁵ | 4000 | all | 7.355 / 7.355 | 1.782 / 1.782 |
| 6.0×10⁻⁵ | 4000 | all | 2.891 / 2.891 | 5.158 / 5.157 |
| 7.5×10⁻⁵ | 2260 | edges + corners | 1.964 / 2.452 | **4.70 / 7.34** |
| 9.0×10⁻⁵ | 555 | corners | 1.291 / 1.612 | **7.69 / 40.29** |
| 1.05×10⁻⁴ | 25 | corners | 0.600 / 0.523 | **2.25 / 22.14** |

Read the first two rows first: before the front reaches any face the two runs
are **identical to six figures**, as they must be, since nothing has touched the
boundary yet. That is the metric's own sanity check, and it is why the later
rows can be believed.

After the face crossing they separate, and the discriminator is the **amplitude**
spread, not the radius: the front arrives at the right time either way, but a
hard boundary corrupts its strength. At 9×10⁻⁵ s — corner-bound rays only, the
face and edge parts of the wave already gone — the amplitude around the
surviving arc varies by 40% with a hard boundary and 7.7% with the
characteristic one.

So corner and edge ownership works. The `apply()` algebra is dimension-agnostic
by construction, and this says the plumbing around it is too.

## AMR and EB variants

`nscbc-acoustic-amr.inp` runs the planar pulse from inside a 2× refined patch
kept away from the outflow: mean pressure and upstream residual match the
single-level run (1013241.8 / 0.751% vs 0.752%). PeleC now warns — once per
face — when a refined level touches a Hard/UserBC face with `bc_nscbc = 1`,
because the fill's stencil is level-local and a fine patch on a
characteristic face makes the boundary condition level-dependent. Measured
here the on-face artefact is small (0.744%, +0.1 dyn/cm²); nothing
guarantees that at higher ratios or oblique incidence.

`nscbc-acoustic-eb.inp` seats an EB solid inside the fill's stencil at the
outflow. PeleC's *default* body state is a sampled fluid state that no test
on the data could tell from interior data, so the fill finds covered stencil
cells from the EB geometry instead; `pelec.eb_zero_body_state` plays no part
(the fluid solution is bit-identical with it on or off). The run counts
179312 covered-stencil degradations (`EB covered stencil` in the fill
report) and completes cleanly. A body cutting the domain face itself
(`eb2.box_hi = 10.5 0.40`) runs to `stop_time` under the characteristic
and the hard boundary alike: the CTU path's low-order boundary flux used to
build traces in covered cells and fluxes on zero-area faces, which NaN'd on
the first step, and now skips both as the main EB loop does.

### Two things this case turned up

**The flow-reversal path is not hypothetical.** The fill report (printed at
least every 100 coarse steps and at the end of the run, whatever
`pelec.sum_interval` says) reads zero everywhere until the pulse leaves and
then reported `flow reversal 11456` in a 40-step window. That is
correct physics, not a bug: the rarefaction behind an outgoing spherical wave
pulls the pressure below ambient and draws gas back in through faces configured
as outflows. Under the unified reversal closure (no dedicated branch:
counted, then the same restoring relaxation as forward flow with the
material slopes upwinded off — `NSCBC-Chamber/README.md`,
driver gate C13) the run is stable through it. Before this case, that path
had only ever been exercised by a synthetic state in check C6.

**Under the unified closure the reversal no longer caps the benefit.** The
pin-era closure made every reversed cell effectively a pressure Dirichlet,
and the residual advantage over a hard boundary collapsed to ~1.5×.
Re-measured 2026-08-25 with the unified closure (`metrics.py residual`,
t = 1.35×10⁻⁴): NSCBC max|dp| 0.0118 / L2 0.00060 of the incident amplitude
against the hard boundary's 0.0627 / 0.0147 — 5× and 24×, with the mean
pressure held to 0.3 ppm of target (1013249.7 vs 1013250). The boundary
keeps venting *through* the reversal instead of walling it, and it does so
while sustaining the full physical re-entry: 15.8 million reversal fills
over the run (the pin-era report of ~11k per window was the pin choking the
breathing off early, not less reversal happening). The sphericity table
above is bit-identical under the closure change — re-measured, every row to
the digit, both variants — because the front rays it tracks are causally
ahead of anything the reversed faces emit. The residual is still not purely
boundary error here (the imploding half of the split pulse is in the box at
the final time), and for flows that hold an outflow in *sustained*
recirculation the local-inflow treatment of work-queue item 2 remains the
right escalation.

## Duct mode — the PeleC half of driver t3/t5 (`nscbc-acoustic-duct.inp`)

```sh
./PeleC2d.<comp>.ex nscbc-acoustic-duct.inp \
    pelec.bc_nscbc_relax_u=<K> prob.force_freq=<f> \
    stop_time=<6 t_a + 4/f> amr.plot_per=<1/(24 f)>
./duct_metrics.py <rundir> --freq <f>
```

`pulse_type = 2`: a uniform stream enters through a characteristic INFLOW at
x-lo whose velocity target carries a harmonic forcing (the `time` argument of
`bcnormal_nscbc`, finally consumed), and x-hi falls back to the case's
hard-pressure `bcnormal` — the fully reflecting far end. This is the same
duct as the driver's `t1`/`t3`/`t5` modes (`Verification/NSCBC1D/README.md`:
what the value-relaxation inlet does to injected signals), solved by PeleC's
Godunov machinery instead of the mini solver. The banner prints the
Doppler-corrected quarter-wave `f0` (865.1 Hz here); the matrix is relax_u ∈
{0, 0.5, 2, 5} × f ∈ {0.8, 1.0, 1.2} f0. `duct_metrics.py` fits a linear
trend jointly with the forcing-frequency sinusoid — with relax_u small the mean
is weakly anchored, and its wander otherwise leaks into a finite-window Fourier
projection as a spurious amplitude (measured: the leak read as I_u up to 0.73
without the trend, on runs whose P_RMS field is zero). The fit must be joint:
removing the line first absorbs the part of the sinusoid that is odd about the
window centre, which read I_u up to 4% low.

Measured I_u (achieved u′ amplitude at the inlet over the target amplitude),
PeleC against driver:

| relax_u | f/f0 | PeleC | driver |
|---|---|---|---|
| 0 | 0.8 / 1.0 / 1.2 | 0.000 / 0.000 / 0.000 | 0.000 / 0.000 / 0.000 |
| 0.5 | 0.8 / 1.0 / 1.2 | 0.140 / 0.001 / 0.075 | 0.140 / 0.001 / 0.075 |
| 2 | 0.8 / 1.0 / 1.2 | 0.948 / 0.008 / 0.248 | 0.949 / 0.010 / 0.245 |
| 5 | 0.8 / 1.0 / 1.2 | 2.719 / 0.140 / 0.453 | 2.702 / 0.140 / 0.456 |

And the t5 antinode amplitudes at relax_u = 2: P_RMS = 2823.6 / 1264.4 /
813.4 dyn/cm² against the driver's 2819 / 1260 / 812 — 0.1–0.3%
agreement, with the standing-wave envelope correlation at 1.000 in every
forced run. Two independent solvers and two independent implementations of
the surrounding machinery agree to about 1% on the deterioration index
(several entries to the third digit; the on-resonance values, ~0.01, to 0.002
absolute) and to a few tenths of a percent on the
standing-wave amplitudes. Every driver conclusion survives the plumbing:
relax_u = 0 injects nothing, off-resonance injection is monotone in relax_u
but faithful nowhere (2.7× overshoot at relax_u = 5), and on resonance the
injection collapses at any stiffness because a velocity relaxation cannot
drive the velocity node it is aimed at. The deterioration is a property of
the formulation, not of either code.

## Boundary registers (NRI and NDNR) — the PeleC half of driver t3-register/ndnr

The stateful repairs from `Docs/NSCBC-boundary-registers-design.md`, wired
into PeleC (`pelec.bc_nscbc_nri=1` for inlets, `pelec.bc_nscbc_ndnr=1` for
outlets; registers update once per coarse step, from `post_timestep` on
level 0, in `PeleC::nscbc_update_registers`, and `BCfill` composes the effective target —
the kernel stays a pure function).

**NRI** (inlet reflection cancellation), duct point relax_u = 2, f = 0.8 f0,
with the hook's feed-forward (`prob.force_feedforward=1`). NRI is for
acoustic signals: with a turbulent inflow it reads each convected eddy as an
outgoing wave and amplifies the streamwise fluctuation (1.4× for a 5%
TurbInflow inlet), so PeleC warns when both are on.

| treatment | I_in | I_u | driver |
|---|---|---|---|
| feed-forward alone | 2.419 | 1.493 | 2.365 / 1.508 |
| feed-forward + register (`bc_nscbc_nri=1`) | **0.996** | 0.611 | 0.986 / 0.611 |

**NDNR** (outgoing-wave-excluded relaxation at outlets), the planar pulse of
the main table, with R measured against the instantaneous domain mean as in
the driver:

| treatment | R [%] | mean p at end |
|---|---|---|
| σ = 0.25, classical | 0.75 | 1013241.8 |
| σ = 0.25 + `bc_nscbc_ndnr=1` | **0.062** | 1013249.4 |
| σ = 16, classical | 30.10 | 1013178.2 |
| σ = 16 + `bc_nscbc_ndnr=1` | **0.90** | 1013240.8 |

The register strips the outgoing wave,
`p'_+ = ½[(p − p̄) + ρc_ref (u_out − ū_out)]`, from the relaxation's
deviation, so σ never acts on the pulse leaving the domain (a 33× reduction
at σ = 16) while the mean and the incoming wave are still relaxed without
lag. The mean is held to 9 ppm of the 1013250 target at σ = 16 (classical:
71 ppm), and it settles: run on to 40 L/c (`stop_time=0.0116
max_step=1000000`), the σ = 16 NDNR mean stays within 2e-9 of ambient after
20 L/c, where the classical σ = 16 boundary is still ringing at ±7e-5.

**Relax on the outgoing wave, not on a filtered pressure.** The first NDNR
form relaxed on `p − EMA(p)`, i.e. on the EMA-lagged mean pressure. That is a
lagged integral loop around the domain's pressure, and this vented duct (wall
at x-lo) is exactly the configuration that exposes it: at σ = 16 the mean grew
from the pulse's 7e-5 to +15% at 35 L/c and −72% at 40 L/c, and σ = 4 grew too.
It passed every short test because they stop at 1.6 L/c, where it read 37 ppm.
Any NDNR gate has to run for many register time constants (τ = 6 L/c).

**A measured implementation lesson.** The register must never carry
`p/(ρc)` itself: its mean is ~10⁴ cm/s, so any change of the impedance
multiplies into a spurious wave. Forming the invariant with the
instantaneous local impedance aliased the coherent 0.1% impedance
oscillation in at signal amplitude — measured identically in both codes,
I_in 0.99 → 1.55 (driver, `NSCBC1D_LOCAL_RC=1`) and 1.59 (PeleC). A slow-EMA
reference `ρc` cured that but not the principle: a flame leaving through an
NDNR outlet halves `ρc` at the face, and the single-EMA invariant read it as
a 14% pressure wave (NSCBC-FlameOutflow, `nscbc-flameexit.inp` at σ = 16
with the flame closures: −145,000 dyn/cm² against −432 without NDNR). The
store therefore keeps EMAs of `u_out` and `p` separately and combines only
their deviations, scaled by the slow-EMA `ρc`; for a fixed impedance that is
the single-EMA invariant exactly. The same crossing now reads −1,062, the
inert front +568 (σ = 16, NDNR; +451 without), and the tables above
improved with it (single-EMA invariant: I_in 0.970, NDNR 0.087% / 1.24%,
40 L/c settle 1.2e-7). The kernel's per-fill frozen `rho_c` never had this
problem because it differences across the stencil at one instant; the
register differences across time.

**Determinism** (re-measured 2026-12-01 with the whole register store
replicated). Straight-through vs checkpoint+restart (σ = 16 NDNR, 400×64,
split at step 400 of 800) is bit-identical, restarting on the same rank
count (n4) and on a different one (n4 → n3, which moves band-cell
ownership); the registers ride in the checkpoint as `NSCBCRegisters`. Decomposition: n1 vs n6 of the same MPI binary is
bit-identical on every state field, including a 400×64 grid whose
`max_grid_size=32` splits the register faces tangentially across ranks, and
so is a 2-D radial pulse on 16 boxes with every face characteristic (n1 vs
n4, inviscid and viscous) — the case that exposed the cross-rank register
reads described in the design note. These are manual checks: CI runs no
restart or rank-count comparison, and its only register test
(`nscbc-pulse2d-registers`) checks that a 10-step NDNR run with a signal on
the faces completes.
(Note the case GNUmakefile defaults to `USE_MPI=FALSE`; build with
`USE_MPI=TRUE` before believing any `mpiexec` result, and compare
plotfiles field-by-field — a multi-rank run shards `Cell_D`.)
