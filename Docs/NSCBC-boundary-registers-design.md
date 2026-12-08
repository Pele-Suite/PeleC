# NSCBC boundary registers — design note (2026-08-25)

**Status: design with a measured prototype; the stateless half is already
in the kernel.** This is work-queue item 4: the design that must exist
before any per-point boundary state enters PeleC. It was written the way
this branch writes everything — the central claims were measured first, in
the driver, and one of them failed in an instructive way.

## Why registers, ranked by measured need

1. **Inlet injection fidelity.** Driver t3 (and its PeleC twin in
   `NSCBC-Acoustic`, agreeing to about 1%) measured what the value-relaxation
   inlet does to an injected signal: nothing at `relax_u = 0`, an
   unfaithful K-dependent fraction off resonance (0.14 / 0.95 / 2.7 of
   target at relax_u 0.5 / 2 / 5), and collapse on a duct resonance at any
   stiffness — a velocity relaxation cannot drive a velocity node. Anyone
   doing forced-response or thermoacoustic work through `bc_nscbc` hits
   this (design doc II.2: classical-NSCBC excited duct modes hard enough
   to pollute a flame-transfer-function measurement).
2. **Outlet reflection where σ = 16 is still chosen.** The flame closures
   removed the σ-ramp for fronts (eT = 1, β_s = 0 at any σ), but where
   strong anchoring is genuinely wanted the 28% reflection price stands.
   NDNR (Dupuy 2026) removes it with one EMA register per boundary point
   (τ∞ ≈ 3 t_a) that strips acoustics from the relaxation's deviation
   before σ acts.
3. **Trend gates.** C11x's source-consistency closure wants a transit/decay
   gate; C14's transient-vs-sustained backflow classification is provably
   unavailable from an instantaneous snapshot (the sit-vs-transit
   discussion in the FlameOutflow README). A slow per-face trend register
   is the stateful escape both name.

## The architectural invariants (non-negotiable)

* The fill remains a **pure function of (interior state, Params, Target,
  registers)**. No state lives in or is written by the fill. FillPatch and
  SDC re-fills stay idempotent because the registers are frozen during an
  advance.
* Registers update **exactly once per level advance**, after the new-time
  state exists, outside any fill path. The update is per-point local, and
  the store is then replicated on every rank (see *Determinism* below), so
  every fill reads the same register values whatever the decomposition.
* Registers are **checkpointed**; restart is bit-identical (checked by
  hand, see the Acoustic README; no CI job runs a restart).
* **CLR is the registers-off limit**: every register consumer is additive
  and off by default; the entire measured suite is unchanged with
  registers absent.

## The prototype, and what it measured

The driver's t3 duct (NSCBC inflow, hard-p reflecting far end, harmonic
forcing at 0.8 / 1.0 / 1.2 × the quarter-wave f₀) ran four inlet models.
The register lives in the *driver loop* — updated once per step from the
completed state, read frozen by the stages — which is precisely the
architecture proposed for PeleC; the kernel stayed pure throughout.
`I_in` is the incoming-invariant amplitude over the ideal injector's
(Daviller's index); `I_u` is the total velocity response over the target.

| inlet model | I_in over the 9-point matrix (3 K × 3 f) |
|---|---|
| classical value relaxation | 0.12 – 4.7, K- and f-dependent, resonance-wild |
| NRI register alone | 0.13 – 0.92 |
| `dudt` feed-forward alone | 0.86 – 5.24 (overshoots with K) |
| **register + feed-forward** | **0.94 – 1.03, including on resonance** |

Three findings:

* **A register-only NRI transplant fails, structurally.** Daviller's
  I ≡ 1 belongs to the flux form, where injection has its own amplitude
  slot (−2ρc ∂u_a^t/∂t) and NRI merely stops the relaxation from fighting
  the outgoing wave. Our value form has no slot (design doc I.3e);
  subtracting the outgoing wave from the deviation only exposes the bare
  injection bandwidth limit (measured: I_u *worse* than classical at
  K = 2–5 off resonance).
* **The amplitude slot is stateless, and it is now in the kernel.**
  `Target::dudt` — the analytic time derivative of the normal-velocity
  target, supplied by the problem hook, entering the incoming amplitude as
  `L_in += 2 ρc n_sgn dudt` (the 2 is u = (R₊+R₋)/2: imposing a velocity
  rate through one invariant needs twice it). Zero recovers the classical
  inlet identically.
* **The register's true job is the reference mean.** The outgoing-wave
  velocity u₋ = ½(R₋ − R̄₋) is algebraic *given a reference* R̄₋ — but an
  inlet has no pressure target, so the reference must be **learned**: an
  EMA of R₋ = u − p/ρc at the boundary cell, τ = 3 t_a. With it, the
  relaxation's deviation excludes the returning wave; with `dudt` beside
  it, injection is exact. Together: I_in within ~10% of unity at every
  stiffness and every frequency measured, and the residual I_u pattern
  equals the duct's own standing response `|1 + e^{iθ}|/2` to three digits
  — the boundary has stopped being part of the acoustics.

## Proposed PeleC design

**Storage.** One face-band `MultiFab` per characteristic face (the
boundary-adjacent cell layer), components:
`{ema_Rm}` now; `{ema_pplus, trend_dS}` reserved for phases B/C. Defined
only on levels whose grids touch the face (the AMR warning already
constrains characteristic faces to be level-consistent).

**Update.** At the end of `PeleC::advance` on the owning level, after the
new-time state: `R̄ ← R̄ + (Δt/(τ+Δt))(R − R̄)` per boundary-adjacent
cell, τ = 3 t_a with t_a = 2 L_ref/c estimated from the register row
itself. One kernel launch per face per step; GPU-clean; no
communication.

**Read.** `BCfill` — not the kernel — composes the effective target:
`u_tgt_eff = u_tgt + ½(R₋ − R̄₋)` for a registered inlet, and passes
`Target` to the unchanged pure fill. The problem hook opts in per face
(`Target` flag or a `pelec.bc_nscbc_nri` list); `dudt` is orthogonal and
already available to any hook today.

**Checkpoint.** The register MultiFab is written and read with the
checkpoint (PeleC's derived-MF machinery); a restart-bit-identity gate
joins the determinism suite.

*As built (2026-12-04 review):* the store is a replicated flat array kept
in `double` whatever `amrex::Real` is (a float EMA of an absolute pressure
stalls ~100 ulp short of its input and freezes a bias into `dp_ac`); the
checkpoint file `NSCBCRegisters` records the element size, count,
registered-face mask and component-layout version (`reg::layout_version`,
bumped whenever the components change), and a file of another layout
re-seeds rather than
being reinterpreted. Only characteristic faces hold registers. The update
runs from `post_timestep` on level 0, after the finer levels' reflux and
average-down, so under AMR every level's fills during a coarse step read
the same registers. NRI adds nothing at a supersonic inflow point (the
fill also drops the correction, `Target::du_nri`, where the live state it
fills from is supersonic), and
EB-covered band cells are skipped (never read by the fill).

**Gates.** Driver: the t3 mode rows become gated (I_in ∈ [0.85, 1.15]
across the matrix for register+FF; the classical rows stay as the
baseline). PeleC: the `NSCBC-Acoustic` duct mode re-runs with `dudt` and
the register — the cross-check standard is the ~1% driver agreement the
classical table already achieved. C1 (uniform state) and the full
existing suite must be untouched with registers off — structurally
guaranteed, still gated.

**Phasing.**
* **A (inlet NRI)** — the register MF + update + BCfill composition +
  gates above. `dudt` is already usable without any of it.
* **B (NDNR outlets)** — same storage, `ema_pplus`; the relaxation acts on
  the EMA-high-passed deviation; measured against the σ sweep (target:
  σ = 16-class anchoring at ≪ 28% reflection; Dupuy's broad-band claim).
* **C (trend gates)** — a slow `|dS|`-trend component for C11x's
  transit/decay gate and C14's sustained-backflow classification;
  advisory first, closure-coupled only after measurement.

## Implementation record (phases A–C landed)

What shipped deviates from the proposal in one structural way: the store is
a flat `Gpu::DeviceVector<double>` (`reg::real_t`, whatever `amrex::Real`
is) indexed by `(face, flattened tangential
index, component)` — not a face-band MultiFab. The band is a 2-D skin of
the domain; a MultiFab would buy distributed ownership at the price of
FillPatch-adjacent machinery, and the skin is small enough (≲1 MB at
chamber resolution) to replicate. That does not scale without limit: every
rank holds the whole store, 7 doubles per boundary point of every
characteristic (`Hard`/`UserBC`, inlets and outlets alike) face — periodic,
wall and `FOExtrap` faces get none — and the update sums each such face's store across ranks once per
advance: about 235 MB per 2048² face (1.4 GB per rank for a 2048³ box with
every face characteristic). Components:
`{ema_u, ema_p, u_minus, dp_ac, trend_dS, ema_rhoc, init}`. One pair of EMAs
serves both consumers: with `ΔR = (u_out − ū_out) + (p − p̄)/ρc_ref` the
outgoing invariant's departure from its mean, NRI's `u_minus = ½ΔR` and
NDNR's `dp_ac = ½ρc_ref ΔR` are the velocity and pressure of the same
outgoing wave, so phase B needed no `ema_pplus` of its own.

Three lessons were paid for in measurement:

* **Form the invariant's departure from deviations, never from `p/(ρc)`
  itself.** The mean `p/(ρc)` is ~10⁴ cm/s, so `R_out = u_out + p/(ρc)`
  formed whole turns any change of the impedance into a spurious wave. It
  was paid for twice. With the instantaneous local `ρc`, the coherent 0.1%
  impedance oscillation aliased in at signal amplitude (driver with
  `NSCBC1D_LOCAL_RC=1`: I_in 0.99 → 1.55; PeleC 1.59); referencing a
  slow-EMA `ρc` (`ema_rhoc`) cured that (0.970) but kept the product on the
  EMA's drift and on any genuine change of the impedance — a flame leaving
  through an NDNR outlet halves `ρc` at the face, which read as a 14%
  pressure wave (−145,000 dyn/cm², NSCBC-FlameOutflow exit test at σ = 16).
  The store now keeps EMAs of `u_out` and `p` separately and combines only
  their deviations, scaled by `ema_rhoc`: for a fixed impedance that is the
  single-EMA invariant exactly, and with no mean `p/(ρc)` left in it the
  crossing reads −1,062 (−432 without NDNR) while every acoustic gate
  improves (below). The kernel's per-fill frozen `rho_c` is immune
  throughout (stencil difference at one instant); a register differences
  across time and is not.
* **`amrex::DefaultGeometry().Domain()` is not a reliable level test** in
  the fill path: the comparison silently failed, the fill never took the
  register pointer, and the composition was a no-op (I_in bit-identical to
  feed-forward-only). The store now records the domain it was sized for
  and `nscbc_registers_peek(dom)` returns null for any other box — the
  level test and the staleness test are the same comparison.
* **NDNR must exclude the outgoing wave, not low-pass the pressure.** The
  first phase-B form composed `dp_ac = p − EMA(p)`, so the relaxation acted
  on `K(p̄ − p_t)` with p̄ lagging by τ = 6 L/c. That is a lagged integral
  loop around the domain's pressure, and it is unstable: in the vented
  NSCBC-Acoustic duct at σ = 16 the mean pressure grew from 7e-5 to −72% of
  ambient by 40 L/c (σ = 4 grew as well; the driver shows the same for
  σ ≥ 1 with a wall or a characteristic inflow at the far end). Every gate
  had stopped at 1.6 L/c, a quarter of one register time constant, where it
  looked better than classical. Subtracting only `p'_+` keeps the relaxation
  proportional on everything but the departing wave, which is Dupuy's
  formulation and the `ema_pplus` this note had proposed.

Gates, all green: driver t3 register+FF I_in ∈ [0.85, 1.15] across the
matrix; PeleC duct NRI point I_in = 0.996 (driver 0.986); PeleC planar
σ = 16 NDNR 30.10% → 0.90% with the mean held to 9 ppm, and settled to
1.9e-9 of ambient over 40 L/c (1.24%, 12 ppm and 1.2e-7 with the single-EMA
invariant); restart bit-identity with `NSCBCRegisters` in the checkpoint,
on the same or a different rank count. Measured tables: `Exec/RegTests/NSCBC-Acoustic/README.md`.

Determinism, measured not assumed. An ownership invariant (EMA state on
the owning rank, zero elsewhere) was not enough on its own: a fill does read
band points another rank owns -- the tangential rows beyond a periodic seam
and the FAB's tangential ghost cells (and coarse-patch and corner-strip FABs
are built away from the owner) -- and a zeroed register there silently made
that ghost classical. A planar, face-uniform case cannot see it (n1 vs n6 bit-identical
on a 400×64 grid with `max_grid_size=32`); a 2-D radial pulse on 16 boxes with
NDNR on differed n1 vs n4 by 1.4% at a box seam on the boundary. Replicating
just the two corrections the fill reads fixed that, but left the EMA state
owner-only, so a change of level-0 ownership (regrid, load balance,
`regrid_on_restart`) re-seeded it at the new owner and kept a stale copy at
the old one. The store now replicates the whole state on every rank after
each update, one sum per characteristic face (exact: one rank contributes
each entry); the checkpoint is the IOProcessor's copy, and a restart on any
decomposition takes it whole. The
radial case is bit-identical n1 vs n4, inviscid and viscous, and a restart
on a different rank count (n4 → n3) is bit-identical to the straight run
(re-measured 2026-12-01). (Two earlier "failures" of this test were
artifacts worth remembering: the case's GNUmakefile builds `USE_MPI=FALSE`
by default, so `mpiexec -n 6` launched six serial clones racing over one
plotfile; and a multi-rank plotfile shards `Cell_D` across files, so
file-level `cmp` against a serial run is meaningless — compare fields, not
files.)

## Known limitation: NRI and a turbulent inlet

The NRI register takes the outgoing wave's velocity from `u + p/ρc` at the
boundary cell, which is exact for acoustics but cannot tell a convected
eddy from an outgoing wave: an eddy's velocity fluctuation at the inlet, with
no pressure of its own, reads as half an outgoing wave, and half of it is fed
back into the target. Measured on a 5% TurbInflow inlet (3-D duct,
`relax_u = relax_t = 20`): the streamwise intensity at the inlet rises from
0.93 to 1.40 of the prescribed value. NRI is therefore for injecting acoustic
signals; PeleC warns when it is enabled together with TurbInflow. Separating
the two would need the transverse terms in the outgoing-wave estimate.

## Not proposed

Raw time integrals without EMA (unbounded state, drift); any state inside
the fill or written during FillPatch; register-driven changes to the
outflow flame closures (eT/β_s solved that problem without state, and the
chamber killed three reversal branches that tried to be clever —
statefulness enters only where statelessness measurably cannot go).
