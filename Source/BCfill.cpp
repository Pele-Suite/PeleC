#include <utility>
#include <limits>
#include <string>
#include <memory>
#include <cmath>

#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PhysBCFunct.H>
#include <AMReX_Reduce.H>
#include <AMReX_Loop.H>
#ifdef AMREX_USE_EB
#include <AMReX_EB2.H>
#include <AMReX_FillPatchUtil.H>
#endif

#include "PeleC.H"
#include "prob.H"
#include "NSCBC.H"

namespace {
// Device-resident fallback counters for the characteristic boundary
// treatment.  Created once, host-side, by PeleC::nscbc_init_diagnostics()
// from read_params (before any boundary fill can run); reduced and reported
// by PeleC::nscbc_report_diagnostics().  Not created lazily from the fill:
// the fill runs inside the OpenMP-parallel MFIter loop of
// StateDataPhysBCFunct, where a first-use allocation would race.
//
// Held as a heap pointer released through amrex::ExecOnFinalize rather than as
// a function-local static object.  A static Gpu::DeviceVector destructs at
// program exit, which is AFTER amrex::Finalize() has torn down the arena it
// allocated from -- harmless on a CPU build and a use-after-free of the device
// allocator on a GPU one.
amrex::Gpu::DeviceVector<amrex::Long>* nscbc_diag_p = nullptr;

// Counter layout: the pc_nscbc::Diag fallbacks, then one count of
// characteristic fills per domain face (2*dir + side).
constexpr int nscbc_ncounters = pc_nscbc::Diag::count + 2 * AMREX_SPACEDIM;

// Host bookkeeping for the report (host-only, touched from the report alone).
amrex::Long nscbc_face_fills_total[2 * AMREX_SPACEDIM] = {0};
bool nscbc_face_announced[2 * AMREX_SPACEDIM] = {false};
bool nscbc_none_warned = false;
int nscbc_last_report_step = 0;

// EB-covered masks of the boundary bands, one set per AMR level, keyed by
// the level's domain box (each level has its own).  Geometry-only, so built
// once per level (PeleC::nscbc_init_eb_mask) and kept for the run; released
// through ExecOnFinalize like the counters.
struct NSCBCCoveredMask
{
  amrex::Box domain;
  amrex::Box band[2 * AMREX_SPACEDIM];
  amrex::Gpu::DeviceVector<char> mask[2 * AMREX_SPACEDIM];
};
amrex::Vector<std::unique_ptr<NSCBCCoveredMask>>* nscbc_masks_p = nullptr;

NSCBCCoveredMask const*
nscbc_find_mask(const amrex::Box& domain)
{
  if (nscbc_masks_p == nullptr) {
    return nullptr;
  }
  for (const auto& m : *nscbc_masks_p) {
    if (m->domain == domain) {
      return m.get();
    }
  }
  return nullptr;
}

amrex::Gpu::DeviceVector<amrex::Long>&
nscbc_diag()
{
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    nscbc_diag_p != nullptr,
    "NSCBC counters used before PeleC::nscbc_init_diagnostics()");
  return *nscbc_diag_p;
}

// ---------------------------------------------------------------------------
//  Boundary registers (Docs/NSCBC-boundary-registers-design.md).
//
//  Per-point state on the LEVEL-0 boundary-adjacent band of every
//  characteristic (Inflow/UserBC) domain face: the learned reference mean (an
//  EMA of the outgoing acoustic invariant, tau = 3 t_a) and the ready-to-add
//  composition terms derived from it once per advance.  The band of a face is a
//  structured (SPACEDIM-1)-dimensional strip over the domain's tangential
//  extent, so the whole store is one flat device array indexed by face and
//  flattened tangential index -- no MultiFab.  Its size is reg::ncomp doubles
//  per level-0 face point of the registered faces, held on EVERY rank (plus a
//  host copy at checkpoint and restart): e.g. two 512 x 512 faces take 2 x
//  512^2 x 7 x 8 B = 29 MB per rank.  Each entry is updated by the one rank
//  that owns its band cell, and the WHOLE store is then REPLICATED on every
//  rank (one sum per characteristic face per advance; exactly one rank
//  contributes each entry, so the sum is exact).  Replication is what the fill
//  needs -- it reads band points other ranks own (the tangential rows beyond a
//  periodic seam and the FAB's tangential ghost cells, and coarse-patch and
//  corner-strip FABs are built away from the owner), and a zero there would
//  silently make the boundary classical at that point and the answer
//  decomposition-dependent
//  -- and it is what keeps the EMA state when level-0 ownership changes
//  (regrid, load balance, regrid_on_restart): the new owner already holds
//  it.  The price is a store and a face-sized allreduce on every rank.
//
//  The fill reads the registers frozen (they change once per advance,
//  outside every fill path), and the kernel in NSCBC.H never sees them at
//  all: BCfill composes the effective Target -- u += u_minus at a
//  registered inflow (NRI), p += dp_ac at a registered outflow (NDNR) --
//  and hands the same pure function the same pure arguments.
// ---------------------------------------------------------------------------
namespace reg {
// The registers are kept in double whatever amrex::Real is: an EMA of an
// absolute pressure (~1e6) with weight ~CFL/(6N) stalls in single precision
// once |p - ema_p| falls below ~100 ulp(p), freezing a bias into dp_ac.
// Double also gives the checkpoint one layout for every build.
using real_t = double;
enum : int {
  ema_u = 0, // EMA of the outward normal velocity u_out
  ema_p,     // EMA of the pressure.  The outgoing invariant's departure
             // from its mean, R_out - mean = (u_out - ema_u)
             // + (p - ema_p) / rho_c_ref, is formed from these two
             // deviations -- never from p / rho c itself, whose mean
             // (~1e4 cm/s) turns ANY change of the impedance into a
             // spurious wave: a flame leaving through an NDNR outlet
             // halves rho c there, which read as a 14% pressure wave
             // (NSCBC-FlameOutflow, nscbc-flameexit.inp).  For a fixed
             // impedance this is the single-EMA invariant exactly.
  u_minus,   // ready-to-add LAB-frame velocity correction (NRI inflow)
  dp_ac,     // ready-to-add pressure correction (NDNR outflow)
  trend_dS,  // EMA of |dS|/rho: the slow material-structure trend
             // (phase C, advisory: kept and checkpointed, not yet read)
  ema_rhoc,  // slowly-EMA'd reference impedance, scaling the two
             // deviations.  (Forming R_out = u_out + p / rho c with the
             // local impedance was the first instance of the aliasing
             // above: a coherent 0.1% impedance oscillation times the
             // mean p / rho c degraded I_in from 1.03 to 1.6, in the
             // driver and identically in PeleC.)
  init,      // 1 once this entry has been seeded
  ncomp
};
// The component layout, recorded in the checkpoint: bump it whenever the
// components above change meaning or order, so that an older file re-seeds
// rather than being reinterpreted.
constexpr long layout_version = 1;
} // namespace reg

amrex::Gpu::DeviceVector<reg::real_t>* nscbc_reg_p = nullptr;
amrex::Box nscbc_reg_dom; // the domain the store was sized for
int nscbc_reg_faces = 0;  // and its faces (PeleC::nscbc_register_faces)

long
nscbc_reg_total(const amrex::Box& dom, const int faces)
{
  long total = 0;
  for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
    long ext = 1;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      if (d != idir) {
        ext *= dom.length(d);
      }
    }
    for (int side = 0; side < 2; ++side) {
      if (((faces >> (2 * idir + side)) & 1) != 0) {
        total += ext;
      }
    }
  }
  return total;
}

// Allocation happens ONLY where the domain is authoritative -- the update
// and the restart, which pass the level-0 geometry's Domain().  Everything
// else peeks: a null peek simply means "no update has run yet", and the
// pre-update registers are all-zero classical behaviour anyway.
amrex::Gpu::DeviceVector<reg::real_t>&
nscbc_registers(const amrex::Box& dom)
{
  const int faces = PeleC::nscbc_register_faces();
  const long want = nscbc_reg_total(dom, faces) * reg::ncomp;
  if (nscbc_reg_p == nullptr) {
    nscbc_reg_p = new amrex::Gpu::DeviceVector<reg::real_t>(want, 0.0);
    amrex::ExecOnFinalize([]() {
      delete nscbc_reg_p;
      nscbc_reg_p = nullptr;
    });
  } else if (std::cmp_not_equal(nscbc_reg_p->size(), want)) {
    nscbc_reg_p->clear();
    nscbc_reg_p->resize(want, 0.0);
  }
  nscbc_reg_dom = dom;
  nscbc_reg_faces = faces;
  return *nscbc_reg_p;
}

// The peek doubles as the level test: only the geometry the store was
// sized for -- level 0, recorded at update/restart time -- gets a pointer.
// (amrex::DefaultGeometry() proved unreliable for this comparison, which
// is how both the zero-size allocation and a silently-classical fill
// happened; matching the recorded domain is self-consistent.)
const reg::real_t*
nscbc_registers_peek(const amrex::Box& dom)
{
  return ((nscbc_reg_p != nullptr) && !nscbc_reg_p->empty() &&
          (dom == nscbc_reg_dom))
           ? nscbc_reg_p->data()
           : nullptr;
}

// Offset of face (idir, side) into the flat register array (registered
// faces only, in the order of their bits), and the flattened tangential
// index of a band cell.  Both host- and device-safe, domain and face mask
// passed explicitly so the device never touches globals.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE long
nscbc_reg_face_offset(
  const int idir, const int side, const amrex::Box& dom, const int faces)
{
  long off = 0;
  for (int fd = 0; fd < AMREX_SPACEDIM; ++fd) {
    long ext = 1;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      if (d != fd) {
        ext *= dom.length(d);
      }
    }
    for (int s = 0; s < 2; ++s) {
      if ((fd == idir) && (s == side)) {
        return off;
      }
      if (((faces >> (2 * fd + s)) & 1) != 0) {
        off += ext;
      }
    }
  }
  return off; // unreachable
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE long
nscbc_reg_index(
  const int idir,
  const int side,
  const amrex::IntVect& iv,
  const amrex::Box& dom,
  const int faces)
{
  long idx = nscbc_reg_face_offset(idir, side, dom, faces);
  long stride = 1;
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    if (d != idir) {
      idx += (iv[d] - dom.smallEnd(d)) * stride;
      stride *= dom.length(d);
    }
  }
  return idx * reg::ncomp;
}
} // namespace

struct PCHypFillExtDir
{
  ProbParmDevice const* lprobparm;
  bool m_do_turb_inflow{false};
  bool m_nscbc{false};
  amrex::GpuArray<pc_nscbc::Params, AMREX_SPACEDIM> m_nscbc_prm;
  amrex::Long* m_nscbc_diag{nullptr};
  // Boundary registers: null when neither NRI nor NDNR is enabled; the
  // mode bits say which composition applies (1 = NRI inflow, 2 = NDNR
  // outflow).  Level-0 only -- see the register banner in this file.
  const reg::real_t* m_nscbc_reg{nullptr};
  int m_reg_mode{0};
  int m_reg_faces{0}; // faces holding registers, bit 2*dir + side
  // TurbInflow fluctuations for the characteristic fill: a copy of the
  // layer-1 ghost velocities add_turb wrote, taken before the launch (the
  // fill overwrites those cells while other threads still need them).  One
  // band per domain face, indexed 2*dir + side (0 = lo, 1 = hi); empty on a
  // face that is not ext_dir or that this FAB does not touch.
  amrex::GpuArray<amrex::Array4<const amrex::Real>, 2 * AMREX_SPACEDIM>
    m_turb{};
  bool m_has_turb{false};
  // EB-covered mask of the depth-3 boundary band of each domain face at this
  // level (nonzero = covered), indexed 2*dir + side; empty without EB or on a
  // face that is not ext_dir.  See PeleC::nscbc_init_eb_mask().
  amrex::GpuArray<amrex::Array4<const char>, 2 * AMREX_SPACEDIM> m_covered{};

  AMREX_GPU_HOST
  explicit PCHypFillExtDir(
    const ProbParmDevice* d_prob_parm,
    const bool do_turb_inflow,
    const bool nscbc,
    const amrex::GpuArray<pc_nscbc::Params, AMREX_SPACEDIM>& nscbc_prm,
    amrex::Long* nscbc_diag,
    const reg::real_t* nscbc_reg = nullptr,
    const int reg_mode = 0,
    const int reg_faces = 0,
    amrex::GpuArray<amrex::Array4<const amrex::Real>, 2 * AMREX_SPACEDIM> const&
      turb = {},
    const bool has_turb = false,
    amrex::GpuArray<amrex::Array4<const char>, 2 * AMREX_SPACEDIM> const&
      covered = {})
    : lprobparm(d_prob_parm),
      m_do_turb_inflow(do_turb_inflow),
      m_nscbc(nscbc),
      m_nscbc_prm(nscbc_prm),
      m_nscbc_diag(nscbc_diag),
      m_nscbc_reg(nscbc_reg),
      m_reg_mode(reg_mode),
      m_reg_faces(reg_faces),
      m_turb(turb),
      m_has_turb(has_turb),
      m_covered(covered)
  {
  }

  // -------------------------------------------------------------------------
  //  Characteristic (NSCBC) fill for one ghost cell.
  //
  //  Returns true if this ghost cell was filled here, in which case the
  //  ordinary bcnormal() path below is skipped for it entirely.
  //
  //  Corner ownership.  A ghost cell may lie outside the domain in more than
  //  one direction.  Such a cell is owned by the LOWEST idir in which it is
  //  outside on an ext_dir face whose problem hook returns a live target
  //  and whose boundary cell holds fluid (not EB-covered); the state is
  //  written exactly once.  With the tangential stencil row chosen below,
  //  the fill is a pure function of data present before the launch, hence
  //  independent of the order in which ghost cells are visited and identical
  //  on CPU and GPU.
  //
  //  (The legacy bcnormal() path further down does NOT have this property:
  //  at a corner it reads dest() at a tangential index that is itself a
  //  ghost cell, filled by the face pass that AMReX runs before its edge and
  //  corner passes, so its corner value depends on that pass order rather
  //  than on interior data alone.  There is no race; that pre-existing
  //  behaviour is left untouched so that no existing result moves.)
  // -------------------------------------------------------------------------
  AMREX_GPU_DEVICE
  AMREX_FORCE_INLINE
  bool nscbc_fill(
    const amrex::IntVect& iv,
    amrex::Array4<amrex::Real> const& dest,
    amrex::GeometryData const& geom,
    const amrex::Real time,
    const amrex::BCRec* bcr) const
  {
    const int* bc = bcr[URHO].data();
    const int* domlo = geom.Domain().loVect();
    const int* domhi = geom.Domain().hiVect();
    const amrex::Real* prob_lo = geom.ProbLo();
    const amrex::Real* dx = geom.CellSize();

    const amrex::Dim3 lo3 = amrex::lbound(dest);
    const amrex::Dim3 hi3 = amrex::ubound(dest);
    const int fab_lo[3] = {lo3.x, lo3.y, lo3.z};
    const int fab_hi[3] = {hi3.x, hi3.y, hi3.z};

    // Index of a cell's periodic image inside the domain (identity in a
    // non-periodic direction).
    auto wrap = [&](const int d, const int i) {
      if (geom.isPeriodic(d) == 0) {
        return i;
      }
      const int n_d = domhi[d] - domlo[d] + 1;
      return domlo[d] + (((i - domlo[d]) % n_d) + n_d) % n_d;
    };

    for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
      int sgn = 0;
      if ((bc[idir] == amrex::BCType::ext_dir) && (iv[idir] < domlo[idir])) {
        sgn = +1;
      } else if (
        (bc[idir + AMREX_SPACEDIM] == amrex::BCType::ext_dir) &&
        (iv[idir] > domhi[idir])) {
        sgn = -1;
      } else {
        continue;
      }
      const int face = 2 * idir + ((sgn > 0) ? 0 : 1);

      const int N_pos = (sgn > 0) ? domlo[idir] : domhi[idir];
      const int layer = sgn * (N_pos - iv[idir]); // 1 = nearest the domain

      // The tangential row the stencil walks along.  Per tangential
      // direction d:
      //
      //  * PERIODIC: the row is read in place.  FillPatch has already filled
      //    this FAB's cells beyond the seam with their periodic images
      //    (ParallelCopy / FillBoundary run before the physical BC fill), so
      //    in place IS the image.  With beta = 1 the result agrees bit for
      //    bit with the one AMReX's corner fix-up computes for the same cell
      //    on its shifted strip FAB; with transverse terms (beta < 1) that
      //    holds because the tangential stencil does not cross the seam
      //    (see the transverse gather below).  (A clamp to the boundary row
      //    here left the corners outside in two periodic directions -- which
      //    the strip fix-up never revisits -- built from the wrong row.)
      //
      //  * WALL or SYMMETRY (reflect_even scalars): the row is the mirror
      //    image of iv across that face, and the reflect_odd components are
      //    negated after the fill, so a corner ghost is the exact wall image
      //    of the characteristic ghost at the mirrored row.
      //
      //  * anything else (FOExtrap, another Hard face, which owns the corner
      //    only when it has the lower idir): clamped to the boundary row.
      //
      // Clamps are into the domain AND the FAB, so only valid cells are read.
      // A FAB lying wholly beyond the domain in a non-periodic tangential
      // direction has no valid row at all; it is left to the legacy path.
      amrex::IntVect base(AMREX_D_DECL(iv[0], iv[1], iv[2]));
      int mirror[AMREX_SPACEDIM] = {0}; // 0 none, 1 lo face, 2 hi face
      bool usable = true;
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if ((d == idir) || (geom.isPeriodic(d) != 0)) {
          continue;
        }
        const int lo_in = amrex::max<int>(domlo[d], fab_lo[d]);
        const int hi_in = amrex::min<int>(domhi[d], fab_hi[d]);
        if (lo_in > hi_in) {
          usable = false;
          break;
        }
        int b = iv[d];
        if ((iv[d] < domlo[d]) && (bc[d] == amrex::BCType::reflect_even)) {
          b = 2 * domlo[d] - 1 - iv[d];
          mirror[d] = 1;
        } else if (
          (iv[d] > domhi[d]) &&
          (bc[d + AMREX_SPACEDIM] == amrex::BCType::reflect_even)) {
          b = 2 * domhi[d] + 1 - iv[d];
          mirror[d] = 2;
        }
        base[d] = amrex::min<int>(amrex::max<int>(b, lo_in), hi_in);
      }
      if (!usable) {
        continue;
      }

      // How deep a normal stencil is available, in the domain and in the FAB.
      const int depth_domain = domhi[idir] - domlo[idir] + 1;
      const int depth_fab =
        (sgn > 0) ? (fab_hi[idir] - N_pos + 1) : (N_pos - fab_lo[idir] + 1);
      int n_stencil =
        amrex::min<int>(3, amrex::min<int>(depth_domain, depth_fab));
      if (n_stencil < 1) {
        continue;
      }

      auto stencil_iv = [&](const int step) {
        amrex::IntVect r = base;
        r[idir] = N_pos + sgn * amrex::min<int>(step, n_stencil - 1);
        return r;
      };

      // EB: covered stencil cells are identified from the EB geometry (a
      // per-level mask of the boundary band, built at level construction),
      // not from the data -- PeleC's default body state is a sampled fluid
      // state that no test on the data can tell from interior data.
      auto covered = [&](const amrex::IntVect& c) {
        const auto& m = m_covered[face];
        if (!m) {
          return false;
        }
        amrex::IntVect w = c;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
          w[d] = wrap(d, c[d]);
        }
        const amrex::Dim3 w3 = w.dim3();
        return m.contains(w3.x, w3.y, w3.z) && (m(w) != 0);
      };

      // A covered boundary cell is wall, not a characteristic boundary
      // point: the legacy path fills it, as it would without bc_nscbc.
      const amrex::IntVect ivN = stencil_iv(0);
      if (covered(ivN)) {
        continue;
      }
      amrex::Real s_N[NVAR], s_Nm1[NVAR], s_Nm2[NVAR];
      for (int n = 0; n < NVAR; n++) {
        s_N[n] = dest(ivN, n);
      }

      // Query the problem for this boundary POINT.  x is the location on the
      // boundary plane, not the ghost cell centre: the target is a property
      // of the boundary point and must not vary with the ghost layer, or the
      // relaxation would be applied to a different target in each layer.
      // Across a periodic direction it is the image's location.
      amrex::Real x[AMREX_SPACEDIM];
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        x[d] = prob_lo[d] +
               (static_cast<amrex::Real>(wrap(d, base[d])) + 0.5) * dx[d];
      }
      x[idir] = prob_lo[idir] + static_cast<amrex::Real>(
                                  (sgn > 0) ? domlo[idir] : (domhi[idir] + 1)) *
                                  dx[idir];

      // TurbInflow fluctuations at this boundary point, as bcnormal gets
      // them; the hook decides how they enter its Target (added to the mean,
      // or as the total velocity).
      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> turb_fluc{0.0};
      const auto& turb = m_turb[face];
      if (m_has_turb && turb) {
        amrex::IntVect ivt = base;
        ivt[idir] = N_pos - sgn; // the layer-1 ghost, where add_turb wrote
        // add_turb wrote only within the domain's tangential extent: across
        // a periodic direction read the image (the turbulence is periodic
        // too), and clamp into the band this FAB holds.
        const amrex::Dim3 lb = amrex::lbound(turb);
        const amrex::Dim3 ub = amrex::ubound(turb);
        const int t_lo[3] = {lb.x, lb.y, lb.z};
        const int t_hi[3] = {ub.x, ub.y, ub.z};
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
          if (d != idir) {
            ivt[d] = amrex::min<int>(
              amrex::max<int>(wrap(d, base[d]), t_lo[d]), t_hi[d]);
          }
        }
        for (int n = 0; n < AMREX_SPACEDIM; n++) {
          turb_fluc[n] = turb(ivt, n);
        }
      }

      pc_nscbc::Target tgt = ProblemSpecificFunctions::bcnormal_nscbc(
        x, s_N, idir, sgn, time, geom, *lprobparm, turb_fluc);
      if (tgt.type == pc_nscbc::Type::off) {
        continue; // this face is not characteristic here; try the next
      }

      // Boundary-register composition (level 0 only; the registers change
      // once per advance and are read frozen here).  The kernel below sees
      // only the composed Target -- it stays a pure function.  The register
      // is indexed at the boundary point's in-domain image: across a
      // periodic direction base is left in place, beyond the seam.  An
      // outflow Target without a pressure is left without one, so the kernel
      // still counts it (target_incomplete) instead of relaxing toward a
      // near-vacuum dp_ac.
      const int reg_side = (sgn > 0) ? 0 : 1;
      if (
        (m_nscbc_reg != nullptr) &&
        (((m_reg_faces >> (2 * idir + reg_side)) & 1) != 0)) {
        const int side = reg_side;
        amrex::IntVect base_in = base;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
          base_in[d] = wrap(d, base[d]);
        }
        const long ridx =
          nscbc_reg_index(idir, side, base_in, geom.Domain(), m_reg_faces);
        if ((tgt.type == pc_nscbc::Type::inflow) && ((m_reg_mode & 1) != 0)) {
          // Recorded in du_nri too: the kernel removes it again where the
          // live state is supersonic inflow (the register's own guard
          // is evaluated once, on the post-step state).
          tgt.du_nri =
            static_cast<amrex::Real>(m_nscbc_reg[ridx + reg::u_minus]);
          tgt.u[idir] += tgt.du_nri;
        }
        if (
          (tgt.type == pc_nscbc::Type::outflow) && ((m_reg_mode & 2) != 0) &&
          (tgt.p > 0.0)) {
          tgt.p += static_cast<amrex::Real>(m_nscbc_reg[ridx + reg::dp_ac]);
        }
      }

      // Covered cells deeper in the stencil shorten it (counted).
      auto bump = [&](const int which) {
        if (m_nscbc_diag != nullptr) {
          amrex::HostDevice::Atomic::Add(&m_nscbc_diag[which], amrex::Long(1));
        }
      };
      const int n_full = n_stencil;
      if ((n_stencil > 2) && covered(stencil_iv(2))) {
        n_stencil = 2;
        bump(pc_nscbc::Diag::body_state);
      }
      if ((n_stencil > 1) && covered(stencil_iv(1))) {
        n_stencil = 1;
        bump(pc_nscbc::Diag::body_state);
      }

      // The rest of the stencil, now that this point is characteristic.
      const amrex::IntVect ivNm1 = stencil_iv(1);
      const amrex::IntVect ivNm2 = stencil_iv(2);
      for (int n = 0; n < NVAR; n++) {
        s_Nm1[n] = dest(ivNm1, n);
        s_Nm2[n] = dest(ivNm2, n);
      }

      // Tangential neighbours of the boundary cell, for the transverse terms.
      // Across a periodic direction they are read in place, as the row is:
      // the FAB's cells beyond the seam already hold the periodic images.
      // The stencil does not cross the seam, though: AmrLevel's corner
      // fix-up recomputes the ghosts beyond the domain in both the normal and
      // a periodic direction on a strip that ends at the seam, and a
      // difference across the seam there would read past the strip.
      // One-sided in the row on each side of the seam, judged on the cell's
      // image, the corner ghosts equal their images (face ghosts) exactly,
      // so the seam-face fluxes that read both -- diffusion, CTU transverse
      // and flattening, artificial viscosity -- stay conservative.  The
      // price: the transverse difference in those two rows is one-sided, so
      // the fill near the seam is not exactly invariant under moving the
      // seam (first order there instead of second).  The FAB's outermost
      // ghost row in a tangential direction (the strip's far row, or the row
      // a neighbouring box fills centred) is clamped to the FAB and so loses
      // a neighbour; Sborder carries and fills one layer more than the
      // solver reads (PeleC::nscbc_border_pad), so that row reaches no flux
      // (see nscbc_check_periodic_wrap).  In a non-periodic direction the
      // neighbours are clamped into the domain and the FAB: at a corner the
      // clamp collapses the stencil and inv_dt falls to a one-sided spacing, or
      // to zero if both neighbours land on the same cell. Against a tangential
      // wall or symmetry face the missing neighbour is known exactly -- it is
      // the wall image of the boundary cell itself -- so the centred difference
      // is kept there and the fill stays mirror-symmetric about the wall. An
      // EB-covered neighbour is not fluid data: the difference falls back to
      // one-sided against the boundary cell, and both sides covered leaves
      // nothing to difference.  That is geometry, expected wherever a wall
      // meets the face, so it is not counted (as a covered boundary cell is
      // not).  A neighbour the mask calls fluid but whose state is zero or
      // non-finite is bad data: same fallback, counted as body_state.
      //
      // Only pressure and velocity of each neighbour reach the kernel, so
      // the neighbour states pass through one scratch array: holding them
      // all at once roughly doubled the stack frame of every boundary-fill
      // kernel, used or not.  A pinned outflow ignores beta, so it gathers
      // nothing.
      pc_nscbc::Transverse tr;
      if (
        (m_nscbc_prm[idir].beta < 1.0) &&
        ((tgt.type != pc_nscbc::Type::outflow) ||
         !m_nscbc_prm[idir].pin_farfield)) {
        amrex::Real s_nb[NVAR];
        bool body = false;
        // Primitives of side sd (0 = minus, 1 = plus) of direction d.
        auto store = [&](const int d, const int sd, const amrex::Real* st) {
          const pc_nscbc::CellPrim q = pc_nscbc::cell_primitives(st);
          amrex::Real* u = (sd == 0) ? tr.um[d] : tr.up[d];
          ((sd == 0) ? tr.pm : tr.pp)[d] = q.p;
          for (int m = 0; m < 3; ++m) {
            u[m] = q.u[m];
          }
          return q.ok;
        };
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
          if (d == idir) {
            continue;
          }
          // Periodic: the stencil never crosses the seam -- it is one-sided
          // in the row next to it, judged on the cell's periodic image.  A
          // corner ghost beyond the face and the seam is recomputed by
          // AMReX's corner fix-up on a strip FAB that stops at the seam, so
          // only a stencil that does not reach across it gives the corner
          // and its image (a face ghost) the same value, and the seam fluxes
          // that read both stay conservative.
          const bool per = (geom.isPeriodic(d) != 0);
          const int w_d = wrap(d, ivN[d]);
          const int dlo = per ? ((w_d == domlo[d]) ? ivN[d] : fab_lo[d])
                              : amrex::max<int>(domlo[d], fab_lo[d]);
          const int dhi = per ? ((w_d == domhi[d]) ? ivN[d] : fab_hi[d])
                              : amrex::min<int>(domhi[d], fab_hi[d]);
          int j[2] = {
            amrex::max<int>(ivN[d] - 1, dlo), amrex::min<int>(ivN[d] + 1, dhi)};
          bool ok = true;
          for (int sd = 0; sd < 2; ++sd) {
            const bool wall =
              (ivN[d] == ((sd == 0) ? domlo[d] : domhi[d])) &&
              (bc[d + sd * AMREX_SPACEDIM] == amrex::BCType::reflect_even);
            amrex::IntVect ivt(ivN);
            ivt[d] = j[sd];
            if (wall) {
              j[sd] = ivN[d] + ((sd == 0) ? -1 : 1);
              for (int n = 0; n < NVAR; n++) {
                const int t = (sd == 0) ? bcr[n].lo(d) : bcr[n].hi(d);
                s_nb[n] = (t == amrex::BCType::reflect_odd) ? -s_N[n] : s_N[n];
              }
            } else if (j[sd] != ivN[d]) {
              for (int n = 0; n < NVAR; n++) {
                s_nb[n] = dest(ivt, n);
              }
              if (covered(ivt)) {
                j[sd] = ivN[d];
              } else if (pc_nscbc::is_body_state(s_nb)) {
                body = true;
                j[sd] = ivN[d];
              }
            }
            // A side clamped or fallen back onto the boundary cell
            // differences against the boundary cell itself.
            ok = store(d, sd, (j[sd] == ivN[d]) ? s_N : s_nb) && ok;
          }
          if (j[1] == j[0]) {
            continue;
          }
          if (!ok) {
            tr.dropped = true;
            continue;
          }
          tr.inv_dt[d] = 1.0 / (static_cast<amrex::Real>(j[1] - j[0]) * dx[d]);
          tr.valid = true;
        }
        if (body) {
          bump(pc_nscbc::Diag::body_state);
        }
      }

      amrex::Real s_ghost[NVAR];
      if (!pc_nscbc::apply(
            s_N, s_Nm1, s_Nm2, n_stencil, dx[idir], idir, sgn, layer, tgt,
            m_nscbc_prm[idir], s_ghost, m_nscbc_diag, &tr)) {
        // The boundary cell's data is not fluid (zero EB body state): there
        // is nothing to build a characteristic state from, so this face
        // does not own the cell.  Another direction may; otherwise the
        // ordinary bcnormal() path below fills it exactly as it would
        // without the characteristic treatment.
        continue;
      }
      // A FAB holding fewer interior cells along the normal than the
      // extrapolation wants (the coarse patch of a two-level fill under a
      // fine grid on this face, say) dropped the order to what fits.
      // Counted, because the ghost then depends on the box layout; counted
      // only once the fill is known to be this face's.
      if (n_full < amrex::min<int>(3, depth_domain)) {
        bump(pc_nscbc::Diag::stencil_short);
      }
      // Per-face count of characteristic fills, so the report can say which
      // faces the treatment actually reached.
      bump(pc_nscbc::Diag::count + face);

      // Wall/symmetry image across a tangential face (see base above).  All
      // three momentum components: UMZ is carried in 2-D too, and is odd at a
      // no-slip wall there.
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (mirror[d] != 0) {
          for (int n = UMX; n <= UMZ; ++n) {
            const int t = (mirror[d] == 1) ? bcr[n].lo(d) : bcr[n].hi(d);
            if (t == amrex::BCType::reflect_odd) {
              s_ghost[n] = -s_ghost[n];
            }
          }
        }
      }

      for (int n = 0; n < NVAR; n++) {
        dest(iv, n) = s_ghost[n];
      }
      return true;
    }
    return false;
  }

  AMREX_GPU_DEVICE
  void operator()(
    const amrex::IntVect& iv,
    amrex::Array4<amrex::Real> const& dest,
    const int dcomp,
    const int numcomp,
    amrex::GeometryData const& geom,
    const amrex::Real time,
    const amrex::BCRec* bcr,
    const int /*bcomp*/,
    const int /*orig_comp*/) const
  {
    // The external Dirichlet and characteristic fills below work on the
    // whole state. A fill of some components only (the tagging fill) is
    // legal where this functor has nothing to do: no face of the domain is
    // external Dirichlet, so AMReX's own extrapolation and reflection have
    // already filled the cell.
    if (dcomp != 0 || numcomp != NVAR) {
      for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
        AMREX_ALWAYS_ASSERT(
          (bcr->lo(idir) != amrex::BCType::ext_dir) &&
          (bcr->hi(idir) != amrex::BCType::ext_dir));
      }
      return;
    }

    const int* domlo = geom.Domain().loVect();
    const int* domhi = geom.Domain().hiVect();
    const amrex::Real* prob_lo = geom.ProbLo();
    const amrex::Real* dx = geom.CellSize();
    const amrex::Real x[AMREX_SPACEDIM] = {AMREX_D_DECL(
      prob_lo[0] + static_cast<amrex::Real>(iv[0] + 0.5) * dx[0],
      prob_lo[1] + static_cast<amrex::Real>(iv[1] + 0.5) * dx[1],
      prob_lo[2] + static_cast<amrex::Real>(iv[2] + 0.5) * dx[2])};

    const int* bc = bcr->data();

    // Characteristic boundary treatment, where the problem asks for it.
    if (m_nscbc && nscbc_fill(iv, dest, geom, time, bcr)) {
      return;
    }

    amrex::Real s_int[NVAR] = {0.0};
    amrex::Real s_ext[NVAR] = {0.0};
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> turb_fluc{0.0};

    // Fill external boundaries:
    // bcnormal populates s_ext based on s_int (the state in the 1st domain
    // cell) s_ext is initialized to a reflection (odd for velocity, even for
    // all others) of the interior state, such that if bcnormal does nothing the
    // boundary is equivalent to an adiabatic NoSlipWall. The user can provide
    // any arbitrary bcnormal in the prob.H for each case to define custom
    // combinations of inflows, outflows, and walls on the boundary face.

    // boundary conditions in x, y, [z if 3D]
    for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
      if ((bc[idir] == amrex::BCType::ext_dir) && (iv[idir] < domlo[idir])) {
        // xlo, ylo, [zlo if 3D]

        // interior state at edge of domain
        amrex::IntVect loc_e{iv};
        loc_e[idir] = domlo[idir];
        for (int n = 0; n < NVAR; n++) {
          s_int[n] = dest(loc_e, n);
        }

        // interior reflected position state (odd for velocity to make
        // NoSlipWall)
        amrex::IntVect loc_r{iv};
        loc_r[idir] = domlo[idir] + (domlo[idir] - iv[idir] - 1);
        for (int n = 0; n < NVAR; n++) {
          s_ext[n] = dest(loc_r, n);
        }
        for (int n = UMX; n < UMX + AMREX_SPACEDIM; n++) {
          s_ext[n] *= -1.0;
        }

        // turbulent fluctuations
        if (m_do_turb_inflow && (iv[idir] == domlo[idir] - 1)) {
          for (int n = 0; n < AMREX_SPACEDIM; n++) {
            turb_fluc[n] = dest(iv, UMX + n);
          }
        }

        // Compute and populate ghost cells
        bcnormal(x, s_int, s_ext, idir, +1, time, geom, *lprobparm, turb_fluc);
        for (int n = 0; n < NVAR; n++) {
          dest(iv, n) = s_ext[n];
        }

      } else if (
        (bc[idir + AMREX_SPACEDIM] == amrex::BCType::ext_dir) &&
        (iv[idir] > domhi[idir])) {
        // xhi, yhi, [zhi if 3D]

        // interior state at edge of domain
        amrex::IntVect loc_e{iv};
        loc_e[idir] = domhi[idir];
        for (int n = 0; n < NVAR; n++) {
          s_int[n] = dest(loc_e, n);
        }

        // interior reflected position state (odd for velocity to make
        // NoSlipWall)
        amrex::IntVect loc_r{iv};
        loc_r[idir] = domhi[idir] - (iv[idir] - domhi[idir] - 1);
        for (int n = 0; n < NVAR; n++) {
          s_ext[n] = dest(loc_r, n);
        }
        for (int n = UMX; n < UMX + AMREX_SPACEDIM; n++) {
          s_ext[n] *= -1.0;
        }

        // turbulent fluctuations
        if (m_do_turb_inflow && (iv[idir] == domhi[idir] + 1)) {
          for (int n = 0; n < AMREX_SPACEDIM; n++) {
            turb_fluc[n] = dest(iv, UMX + n);
          }
        }

        // Compute and populate ghost cells
        bcnormal(x, s_int, s_ext, idir, -1, time, geom, *lprobparm, turb_fluc);
        for (int n = 0; n < NVAR; n++) {
          dest(iv, n) = s_ext[n];
        }
      }
    }
  }
};

struct PCReactFillExtDir
{
  AMREX_GPU_DEVICE
  void operator()(
    const amrex::IntVect& /*iv*/,
    amrex::Array4<amrex::Real> const& /*dest*/,
    const int /*dcomp*/,
    const int /*numcomp*/,
    amrex::GeometryData const& /*geom*/,
    const amrex::Real /*time*/,
    const amrex::BCRec* /*bcr*/,
    const int /*bcomp*/,
    const int /*orig_comp*/) const
  {
  }
};

void
pc_bcfill_hyp(
  amrex::Box const& bx,
  amrex::FArrayBox& data,
  const int dcomp,
  const int numcomp,
  amrex::Geometry const& geom,
  const amrex::Real time,
  const amrex::Vector<amrex::BCRec>& bcr,
  const int bcomp,
  const int scomp)
{

  if (PeleC::turb_inflow.is_initialized()) {
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
      auto bndryBoxLO = amrex::Box(amrex::adjCellLo(geom.Domain(), dir) & bx);
      if (bcr[1].lo()[dir] == amrex::BCType::ext_dir && bndryBoxLO.ok()) {
        // Zero the band over the fill box's whole tangential extent: with
        // the NSCBC pad (or an LES filter) the fill reaches beyond
        // numGrow(), and the legacy bcnormal reads every band cell as
        // turb_fluc.
        amrex::IntVect growVect(bx.length().max());
        growVect[dir] = 0;
        const amrex::Box modDom = amrex::grow(geom.Domain(), growVect);
        const auto bndryBoxLO_ghost =
          amrex::Box(amrex::adjCellLo(modDom, dir) & bx);
        data.setVal<amrex::RunOn::Device>(
          0.0, bndryBoxLO_ghost, UMX, AMREX_SPACEDIM);

        PeleC::turb_inflow.add_turb(
          bndryBoxLO, data, UMX, geom, time, dir, amrex::Orientation::low);
      }

      auto bndryBoxHI = amrex::Box(amrex::adjCellHi(geom.Domain(), dir) & bx);
      if (bcr[1].hi()[dir] == amrex::BCType::ext_dir && bndryBoxHI.ok()) {
        // Zero the band over the fill box's whole tangential extent: with
        // the NSCBC pad (or an LES filter) the fill reaches beyond
        // numGrow(), and the legacy bcnormal reads every band cell as
        // turb_fluc.
        amrex::IntVect growVect(bx.length().max());
        growVect[dir] = 0;
        const amrex::Box modDom = amrex::grow(geom.Domain(), growVect);
        const auto bndryBoxHI_ghost =
          amrex::Box(amrex::adjCellHi(modDom, dir) & bx);
        data.setVal<amrex::RunOn::Device>(
          0.0, bndryBoxHI_ghost, UMX, AMREX_SPACEDIM);

        PeleC::turb_inflow.add_turb(
          bndryBoxHI, data, UMX, geom, time, dir, amrex::Orientation::high);
      }
    }
  }

  const ProbParmDevice* lprobparm = PeleC::d_prob_parm_device;

  // Capture the NSCBC parameters HOST-side (a device kernel must
  // never touch ParmParse or a class static).
  const bool nscbc = PeleC::nscbc_active();
  amrex::GpuArray<pc_nscbc::Params, AMREX_SPACEDIM> nscbc_prm;
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    nscbc_prm[d] = PeleC::nscbc_params(d);
  }
  amrex::Long* diag = nscbc ? nscbc_diag().data() : nullptr;

  amrex::GpuArray<amrex::Array4<const char>, 2 * AMREX_SPACEDIM> covered{};
  if (nscbc) {
    if (NSCBCCoveredMask const* m = nscbc_find_mask(geom.Domain())) {
      for (int f = 0; f < 2 * AMREX_SPACEDIM; ++f) {
        if (!m->mask[f].empty()) {
          covered[f] =
            amrex::makeArray4<const char>(m->mask[f].data(), m->band[f], 1);
        }
      }
    } else {
      // Every level of an EB run registers its mask at construction; a
      // fill at a geometry without one would read covered cells as fluid.
      AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !PeleC::nscbc_needs_eb_mask(),
        "NSCBC: no EB covered-cell mask for this level's domain");
    }
  }

  // Boundary registers: the peek returns a pointer only for the geometry
  // the store was sized for (level 0, recorded at update time), and only
  // when a register consumer is enabled.
  const reg::real_t* reg_ptr = nullptr;
  int reg_mode = 0;
  int reg_faces = 0;
  if (nscbc) {
    reg_mode = PeleC::nscbc_register_mode();
    if (reg_mode != 0) {
      reg_ptr = nscbc_registers_peek(geom.Domain());
      reg_faces = nscbc_reg_faces;
    }
  }

  // The characteristic fill reads the TurbInflow fluctuations from a copy
  // (see PCHypFillExtDir::m_turb): only the one-cell band add_turb wrote on
  // each ext_dir face, not the whole FAB.  Async arena: freed in stream
  // order.
  amrex::Array<amrex::FArrayBox, 2 * AMREX_SPACEDIM> turb_copy;
  amrex::GpuArray<amrex::Array4<const amrex::Real>, 2 * AMREX_SPACEDIM>
    turb_arr{};
  const bool has_turb = nscbc && PeleC::turb_inflow.is_initialized();
  if (has_turb) {
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
      for (int side = 0; side < 2; ++side) {
        const bool ext_dir = (side == 0)
                               ? (bcr[1].lo()[dir] == amrex::BCType::ext_dir)
                               : (bcr[1].hi()[dir] == amrex::BCType::ext_dir);
        const amrex::Box band =
          ((side == 0) ? amrex::adjCellLo(geom.Domain(), dir)
                       : amrex::adjCellHi(geom.Domain(), dir)) &
          data.box();
        if (ext_dir && band.ok()) {
          auto& fab = turb_copy[2 * dir + side];
          fab.resize(band, AMREX_SPACEDIM, amrex::The_Async_Arena());
          fab.copy<amrex::RunOn::Device>(
            data, band, UMX, band, 0, AMREX_SPACEDIM);
          turb_arr[2 * dir + side] = fab.const_array();
        }
      }
    }
  }

  amrex::GpuBndryFuncFab<PCHypFillExtDir> hyp_bndry_func(
    PCHypFillExtDir{
      lprobparm, PeleC::turb_inflow.is_initialized(), nscbc, nscbc_prm, diag,
      reg_ptr, reg_mode, reg_faces, turb_arr, has_turb, covered});
  hyp_bndry_func(bx, data, dcomp, numcomp, geom, time, bcr, bcomp, scomp);
}

void
pc_reactfill_hyp(
  amrex::Box const& bx,
  amrex::FArrayBox& data,
  const int dcomp,
  const int numcomp,
  amrex::Geometry const& geom,
  const amrex::Real time,
  const amrex::Vector<amrex::BCRec>& bcr,
  const int bcomp,
  const int scomp)
{
  amrex::GpuBndryFuncFab<PCReactFillExtDir> react_bndry_func(
    PCReactFillExtDir{});
  react_bndry_func(bx, data, dcomp, numcomp, geom, time, bcr, bcomp, scomp);
}

void
pc_nullfill(
  amrex::Box const& /*bx*/,
  amrex::FArrayBox& /*data*/,
  const int /*dcomp*/,
  const int /*numcomp*/,
  amrex::Geometry const& /*geom*/,
  const amrex::Real /*time*/,
  const amrex::Vector<amrex::BCRec>& /*bcr*/,
  const int /*bcomp*/,
  const int /*scomp*/)
{
}

void
PeleC::nscbc_check_nesting() const
{
  const int pad = nscbc_border_pad();
  if ((pad == 0) || (level != 0)) {
    return;
  }
  // The advance (and the LES models) fill through FillPatch, which aborts on
  // levels above 1 unless the coarse data under the whole fill width lies
  // inside the next-coarser level.  The pad widens those fills by one layer,
  // so a blocking factor that suffices without transverse terms may not
  // suffice with them.  Proper nesting depends only on the refinement ratio,
  // the blocking factor, the fill width and the interpolater, so every level
  // up to amr.max_level is checked here, from level 0, at startup and
  // restart: not at the regrid, possibly hours in, that first builds it.
  const amrex::StateDescriptor& desc = desc_lst[State_Type];
  const amrex::IndexType ixt = amrex::IndexType::TheCellType();
  for (int lev = 2; lev <= parent->maxLevel(); ++lev) {
    const amrex::IntVect& ratio = parent->refRatio(lev - 1);
    // Widest fill on this level (unpadded): the advance's numGrow(), plus
    // nGrowF as init_filters sets it when the advance fills that border
    // (MOL always, CTU with do_hydro; Advance.cpp), and the dynamic
    // Smagorinsky model's fill (les_dynamic_fill_width).
    const Filter les_filter_lev(
      les_filter_type,
      static_cast<int>(les_filter_fgr * std::pow(ratio[0], lev)));
    const int ngf =
      (do_mol || do_hydro) ? les_filter_lev.get_filter_ngrow() : 0;
    const int ng0 = amrex::max<int>(numGrow() + ngf, les_dynamic_fill_width());
    const int ng = ng0 + pad;
    const amrex::IntVect& bf0 = parent->blockingFactor(lev);
    if (amrex::ProperlyNested(ratio, bf0, ng, ixt, desc.interp(0))) {
      continue;
    }
    // bc_nscbc_beta = 1 drops the pad, which helps only if the unpadded
    // fill nests; otherwise AMReX aborts on it at the level's first advance.
    const bool unpadded_nests =
      amrex::ProperlyNested(ratio, bf0, ng0, ixt, desc.interp(0));
    // As AmrLevel::ProperBlockingFactor, for a level that may not exist yet.
    amrex::IntVect bf = bf0;
    for (int j = 0; j < 10; ++j) {
      bf *= 2;
      if (amrex::ProperlyNested(ratio, bf, ng, ixt, desc.interp(0))) {
        break;
      }
    }
    amrex::Abort(
      "NSCBC: with pelec.bc_nscbc_beta < 1 the advance fills one extra ghost "
      "layer (" +
      std::to_string(ng) + " in all), and level " + std::to_string(lev) +
      " would then not be properly nested in level " + std::to_string(lev - 1) +
      ".  Increase amr.blocking_factor (for that level) to at least " +
      std::to_string(bf.max()) +
      (unpadded_nests ? ", reduce amr.max_level, or use bc_nscbc_beta = 1."
                      : " or reduce amr.max_level (the unpadded fill of " +
                          std::to_string(ng0) +
                          " layers does not nest either, so "
                          "bc_nscbc_beta = 1 would not help)."));
  }
}

void
PeleC::nscbc_check_fine_faces() const
{
  nscbc_check_nesting();
  if (!bc_nscbc || level == 0) {
    return;
  }
  const amrex::Box& dom = geom.Domain();
  for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
    for (int side = 0; side < 2; ++side) {
      const int t = (side == 0) ? phys_bc.lo(dir) : phys_bc.hi(dir);
      if ((t != PCPhysBCType::inflow) && (t != PCPhysBCType::user_bc)) {
        continue; // not a face the characteristic treatment can reach
      }
      const int face = (side == 0) ? dom.smallEnd(dir) : dom.bigEnd(dir);
      // A box touches when its FILLED region reaches the face, not only its
      // valid region: a box ending a few cells short still has its ghost
      // band crossing the face, and the characteristic fill then builds
      // those ghosts from coarse-interpolated stencil cells.
      const int ng = nscbc_fill_depth();
      bool touches = false;
      for (int i = 0; i < grids.size(); ++i) {
        const amrex::Box b = amrex::grow(grids[i], dir, ng);
        if (
          ((side == 0) && (b.smallEnd(dir) <= face)) ||
          ((side == 1) && (b.bigEnd(dir) >= face))) {
          touches = true;
          break;
        }
      }
      // Once per face per run: regridding can recur every few steps, and a
      // warning repeated 1600 times is a warning nobody reads.
      static bool warned[AMREX_SPACEDIM][2] = {};
      if (
        touches && !warned[dir][side] &&
        amrex::ParallelDescriptor::IOProcessor()) {
        warned[dir][side] = true;
        // A warning rather than an abort: the problem hook decides per
        // boundary POINT whether a face is characteristic, and the host
        // cannot know what it will return.  But if any point of this face
        // is characteristic, the fill's extrapolation stencil is
        // level-local, so the fine patch imposes a DIFFERENT boundary
        // condition than the coarse level does on the same face -- a
        // level-dependent artefact that refining cannot remove.
        amrex::Warning(
          "NSCBC: level " + std::to_string(level) +
          " grids (with their ghost cells) reach the domain " +
          (side == 0 ? "lo" : "hi") + " face in direction " +
          std::to_string(dir) +
          ", which is a Hard/UserBC face with pelec.bc_nscbc = 1. The "
          "characteristic fill's stencil is level-local, so a refined patch "
          "on a characteristic face makes the boundary condition "
          "level-dependent. Keep refinement away from characteristic faces "
          "(see Source/NSCBC.H)." +
          ((bc_nscbc_nri || bc_nscbc_ndnr)
             ? std::string(
                 " The boundary registers (pelec.bc_nscbc_nri / _ndnr) act "
                 "on level 0 only: this level fills the face without them.")
             : std::string()) +
          " (This warning is printed once per face.)");
      }
    }
  }
}

// ---------------------------------------------------------------------------
//  Periodic-seam report.  Measures how far the characteristic fill is from
//  periodic where the domain is: the worst relative mismatch between ghost
//  cells and their images one period away.  The pairs it can see are corner
//  ghosts (beyond the domain in the normal and the periodic direction, on
//  both sides of the seam), which AmrLevel's periodic corner fix-up
//  recomputes on a strip as wide as the FAB's ghost band.  With transverse
//  terms on (beta < 1) the tangential stencil does not cross the seam, so
//  these ghosts equal their images exactly and the expected value is 0 --
//  in the cells the solver reads.  The FAB's (and strip's) outermost ghost
//  row loses a tangential neighbour; the advance pads Sborder by one layer
//  so that row is never read (PeleC::nscbc_border_pad), and the check fills
//  the same way and compares only pairs within numGrow() of their box:
//  numGrow() rows beyond the seam, inside the domain in any other periodic
//  direction (corners beyond two seams are the legacy fill's), and not over
//  an EB-covered boundary cell (the legacy fill's too).  It REPORTS the
//  worst mismatch, flags a nonzero one, and aborts on a non-finite pair:
//  with those exclusions only a broken fill leaves one in cells the solver
//  reads.
//  With beta = 1 the fill is exactly periodic and the check does not run.
//  Whether the solution is periodic is a question for a translation test
//  (the same run with the seam moved), not for this check.  The report
//  guards its own blind spots: beside the mismatch it prints the largest
//  cell-to-cell variation of the boundary row near the seam, on the same
//  per-component scales over uncovered cells (a small mismatch where that
//  row is uniform says nothing), and a decomposition with no image pair in
//  one FAB, or a periodic direction shorter than the ghost width, says NOT
//  CHECKED instead of passing.  The check's own FillPatch runs the
//  characteristic fill, so the fallback counters are saved around it: the
//  run's NSCBC report must count only the simulation's fills.
// ---------------------------------------------------------------------------
void
PeleC::nscbc_check_periodic_wrap()
{
  if (!bc_nscbc || (level != 0) || !(bc_nscbc_beta < 1.0)) {
    return;
  }
  static bool done = false;
  if (done) {
    return;
  }

  const amrex::Box& dom = geom.Domain();
  auto characteristic = [&](const int dir, const int side) {
    const int t = (side == 0) ? phys_bc.lo(dir) : phys_bc.hi(dir);
    return (t == PCPhysBCType::inflow) || (t == PCPhysBCType::user_bc);
  };

  bool relevant = false;
  for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      relevant =
        relevant || ((characteristic(idir, 0) || characteristic(idir, 1)) &&
                     (d != idir) && geom.isPeriodic(d));
    }
  }
  if (!relevant) {
    return;
  }
  done = true;

  // ng: what the solver reads; ngf: what the advance fills (see
  // nscbc_border_pad).
  const int ng = numGrow();
  const int ngf = ng + nscbc_border_pad();
  amrex::MultiFab S(grids, dmap, NVAR, ngf, amrex::MFInfo(), Factory());
  amrex::Vector<amrex::Long> saved_diag;
  if (nscbc_diag_p != nullptr) {
    saved_diag.resize(nscbc_diag().size());
    amrex::Gpu::copy(
      amrex::Gpu::deviceToHost, nscbc_diag().begin(), nscbc_diag().end(),
      saved_diag.begin());
    amrex::Gpu::streamSynchronize();
  }
  FillPatch(*this, S, ngf, state[State_Type].curTime(), State_Type, 0, NVAR);
  if (nscbc_diag_p != nullptr) {
    amrex::Gpu::copy(
      amrex::Gpu::hostToDevice, saved_diag.begin(), saved_diag.end(),
      nscbc_diag().begin());
    amrex::Gpu::streamSynchronize();
  }

  const amrex::Real tiny = std::numeric_limits<amrex::Real>::min();

  // One scale per component, taken over the whole field rather than
  // pointwise: a component that is legitimately near zero at the seam (normal
  // momentum where u_n ~ 0) would otherwise turn an O(1e-3) absolute residual
  // into an O(1) relative one.  Momentum components share the momentum-vector
  // scale and species densities share the density scale, so a trace species or
  // a stagnant velocity component is measured against the flow it sits in.
  // All three momentum components are grouped (UMZ is carried in 2-D too, and
  // is zero there).  A component that is zero over the whole field (an
  // unused passive, say) has no scale of its own: it is measured against
  // the density, since every passive is stored as rho * phi.  Without that,
  // its scale fell to DBL_MIN and any roundoff in it failed the check.
  amrex::Vector<amrex::Real> h_scale(NVAR);
  for (int n = 0; n < NVAR; n++) {
    h_scale[n] = S.norminf(n, ng);
  }
  amrex::Real mom_scale = 0.0;
  for (int n = UMX; n <= UMZ; n++) {
    mom_scale = amrex::max<amrex::Real>(mom_scale, h_scale[n]);
  }
  const amrex::Real rho_scale = amrex::max<amrex::Real>(h_scale[URHO], tiny);
  for (int n = UMX; n <= UMZ; n++) {
    h_scale[n] = mom_scale;
  }
  for (int n = UFS; n < UFS + NUM_SPECIES; n++) {
    h_scale[n] = rho_scale;
  }
  for (int n = 0; n < NVAR; n++) {
    if (!(h_scale[n] > 0.0)) {
      h_scale[n] = rho_scale;
    }
  }
  amrex::Gpu::DeviceVector<amrex::Real> d_scale(NVAR);
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, h_scale.begin(), h_scale.end(), d_scale.begin());
  const amrex::Real* scale = d_scale.data();

  // The fill decides "covered -> legacy" at its base cell: beyond a wall in a
  // non-periodic tangential direction that is the mirrored cell
  // (reflect_even) or the clamped one (anything else), within the domain
  // and the FAB (nscbc_fill).  The EB exclusion below uses the same rule.
  amrex::GpuArray<int, AMREX_SPACEDIM> refl_lo{};
  amrex::GpuArray<int, AMREX_SPACEDIM> refl_hi{};
  amrex::GpuArray<int, AMREX_SPACEDIM> is_per{};
  {
    const amrex::BCRec& bc_rho = desc_lst[State_Type].getBC(URHO);
    for (int e = 0; e < AMREX_SPACEDIM; ++e) {
      refl_lo[e] =
        static_cast<int>(bc_rho.lo(e) == amrex::BCType::reflect_even);
      refl_hi[e] =
        static_cast<int>(bc_rho.hi(e) == amrex::BCType::reflect_even);
      is_per[e] = static_cast<int>(geom.isPeriodic(e));
    }
  }
  const auto dlo = amrex::lbound(dom);
  const auto dhi = amrex::ubound(dom);

  // Below this the boundary row near the seam is uniform to roundoff.
  const amrex::Real uniform_tol =
    100.0 * std::numeric_limits<amrex::Real>::epsilon();

  for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
    for (int side = 0; side < 2; ++side) {
      if (!characteristic(idir, side)) {
        continue;
      }
      const int N_pos = (side == 0) ? dom.smallEnd(idir) : dom.bigEnd(idir);

      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if ((d == idir) || (!geom.isPeriodic(d))) {
          continue;
        }
        amrex::Print() << "  NSCBC periodic-seam check: dir " << idir
                       << (side == 0 ? " lo" : " hi")
                       << ", periodic tangential dir " << d << " -- ";
        const int n_d = dom.length(d);
        if (n_d < ng) {
          // The image slab would fold over itself.
          amrex::Print() << "NOT CHECKED: the domain is " << n_d
                         << " cells across in direction " << d
                         << ", fewer than the " << ng << " ghost cells.\n";
          continue;
        }

        // The ghost cells of this face beyond the domain in d, above the
        // seam (image n_d cells below) and below it (image n_d cells above).
        // Both are ghosts of this face, and AMReX's fix-up fills each side
        // from its own strip.
        amrex::Box reg[2];
        amrex::IntVect img[2];
        for (auto& r : reg) {
          r = amrex::grow(dom, ng);
          if (side == 0) {
            r.setBig(idir, dom.smallEnd(idir) - 1);
          } else {
            r.setSmall(idir, dom.bigEnd(idir) + 1);
          }
        }
        // Corners beyond the domain in another periodic direction as well
        // are filled by the legacy path (the strip fix-up never reaches
        // them): not this check's business.
        for (auto& r : reg) {
          for (int e = 0; e < AMREX_SPACEDIM; ++e) {
            if ((e != idir) && (e != d) && geom.isPeriodic(e)) {
              r.setSmall(e, dom.smallEnd(e));
              r.setBig(e, dom.bigEnd(e));
            }
          }
        }
        reg[0].setSmall(d, dom.bigEnd(d) + 1);
        reg[0].setBig(d, dom.bigEnd(d) + ng);
        img[0] = -n_d * amrex::IntVect::TheDimensionVector(d);
        reg[1].setSmall(d, dom.smallEnd(d) - ng);
        reg[1].setBig(d, dom.smallEnd(d) - 1);
        img[1] = n_d * amrex::IntVect::TheDimensionVector(d);

        // The boundary row near the seam, each cell paired with its
        // neighbour one up in d: ng cells in from either end of the domain.
        amrex::Box seam_row[2];
        for (auto& r : seam_row) {
          r = dom;
          r.setSmall(idir, N_pos);
          r.setBig(idir, N_pos);
        }
        seam_row[0].setSmall(d, dom.bigEnd(d) - ng);
        seam_row[0].setBig(d, dom.bigEnd(d) - 1);
        seam_row[1].setSmall(d, dom.smallEnd(d));
        seam_row[1].setBig(d, dom.smallEnd(d) + ng - 1);
        const amrex::IntVect ed = amrex::IntVect::TheDimensionVector(d);

        amrex::ReduceOps<
          amrex::ReduceOpMax, amrex::ReduceOpSum, amrex::ReduceOpMax,
          amrex::ReduceOpSum, amrex::ReduceOpSum>
          op;
        amrex::ReduceData<
          amrex::Real, amrex::Long, amrex::Real, amrex::Long, amrex::Long>
          rd(op);
        using RT = typename decltype(rd)::Type;

        for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
          auto const& a = S.const_array(mfi);
          auto const& vf = vfrac.const_array(mfi);
          const amrex::Box& fbx = mfi.fabbox();
          const amrex::Box& vbx = mfi.validbox();
          const amrex::IntVect fab_lo = fbx.smallEnd();
          const amrex::IntVect fab_hi = fbx.bigEnd();

          for (int h = 0; h < 2; ++h) {
            // The image pairs this FAB holds both halves of, within the
            // band the solver reads (numGrow() of the box; the padded
            // outer row loses a tangential neighbour by design).
            const amrex::IntVect im = img[h];
            const amrex::Box gb = amrex::grow(vbx, ng) & fbx;
            amrex::Box sh(gb);
            sh.shift(-im);
            const amrex::Box pbx = gb & reg[h] & sh;
            if (!pbx.isEmpty()) {
              op.eval(pbx, rd, [=] AMREX_GPU_DEVICE(int i, int j, int k) -> RT {
                amrex::ignore_unused(k); // 2-D: AMREX_D_DECL drops it
                const amrex::IntVect iv(AMREX_D_DECL(i, j, k));
                const amrex::IntVect iw = iv + im;
                // Over an EB-covered boundary cell the legacy fill owns the
                // ghost (and may give it the zero body state's NaN).  That
                // cell is the fill's base: mirrored or clamped into the
                // domain and the FAB in non-periodic tangential directions.
                amrex::IntVect bw = iw;
                bw[idir] = N_pos;
                bool legacy = false; // no valid row in the FAB: legacy owns
                {
                  const amrex::IntVect dl(AMREX_D_DECL(dlo.x, dlo.y, dlo.z));
                  const amrex::IntVect dh(AMREX_D_DECL(dhi.x, dhi.y, dhi.z));
                  for (int e = 0; e < AMREX_SPACEDIM; ++e) {
                    if ((e == idir) || (is_per[e] != 0)) {
                      continue;
                    }
                    int b = bw[e];
                    if ((b < dl[e]) && (refl_lo[e] != 0)) {
                      b = 2 * dl[e] - 1 - b;
                    } else if ((b > dh[e]) && (refl_hi[e] != 0)) {
                      b = 2 * dh[e] + 1 - b;
                    }
                    const int lo_in = amrex::max<int>(dl[e], fab_lo[e]);
                    const int hi_in = amrex::min<int>(dh[e], fab_hi[e]);
                    legacy = legacy || (lo_in > hi_in);
                    bw[e] = amrex::min<int>(amrex::max<int>(b, lo_in), hi_in);
                  }
                }
                const amrex::Dim3 b3 = bw.dim3();
                if (
                  legacy ||
                  (vf.contains(b3.x, b3.y, b3.z) && !(vf(bw) > 0.0))) {
                  return {
                    0.0, amrex::Long(0), 0.0, amrex::Long(0), amrex::Long(1)};
                }
                amrex::Real e = 0.0;
                for (int n = 0; n < NVAR; n++) {
                  const amrex::Real u = a(iv, n);
                  const amrex::Real v = a(iw, n);
                  // Counted, not folded into max(e, NaN) == e.
                  if (!amrex::Math::isfinite(u) || !amrex::Math::isfinite(v)) {
                    return {
                      0.0, amrex::Long(0), 0.0, amrex::Long(1), amrex::Long(0)};
                  }
                  e = amrex::max<amrex::Real>(
                    e, amrex::Math::abs(u - v) / scale[n]);
                }
                return {e, amrex::Long(1), 0.0, amrex::Long(0), amrex::Long(0)};
              });
            }

            // Valid, uncovered data: whether the check above could have
            // failed.
            amrex::Box row = seam_row[h] & vbx;
            row.setBig(d, amrex::min<int>(row.bigEnd(d), vbx.bigEnd(d) - 1));
            if (row.ok()) {
              op.eval(row, rd, [=] AMREX_GPU_DEVICE(int i, int j, int k) -> RT {
                amrex::ignore_unused(k);
                const amrex::IntVect iv(AMREX_D_DECL(i, j, k));
                const amrex::IntVect iw = iv + ed;
                amrex::Real e = 0.0;
                if ((vf(iv) > 0.0) && (vf(iw) > 0.0)) {
                  for (int n = 0; n < NVAR; n++) {
                    e = amrex::max<amrex::Real>(
                      e, amrex::Math::abs(a(iw, n) - a(iv, n)) / scale[n]);
                  }
                }
                return {0.0, amrex::Long(0), e, amrex::Long(0), amrex::Long(0)};
              });
            }
          }
        }

        auto hv = rd.value(op);
        amrex::Real worst = amrex::get<0>(hv);
        amrex::Long npairs = amrex::get<1>(hv);
        amrex::Real variation = amrex::get<2>(hv);
        amrex::Long nbad = amrex::get<3>(hv);
        amrex::Long ncov = amrex::get<4>(hv);
        amrex::ParallelDescriptor::ReduceRealMax(worst);
        amrex::ParallelDescriptor::ReduceLongSum(npairs);
        amrex::ParallelDescriptor::ReduceRealMax(variation);
        amrex::ParallelDescriptor::ReduceLongSum(nbad);
        amrex::ParallelDescriptor::ReduceLongSum(ncov);

        // Relative to each component's field scale (see h_scale above).
        if (nbad > 0) {
          // The covered-cell and two-seam exclusions remove every source
          // the legacy fill has; a non-finite ghost left here is a broken
          // fill in cells the solver reads.
          amrex::Print() << nbad << " pairs hold a non-finite ghost.\n";
          amrex::Abort(
            "NSCBC periodic-seam check FAILED: " + std::to_string(nbad) +
            " corner ghost pair(s) beside the periodic seam (characteristic "
            "dir " +
            std::to_string(idir) + ", periodic dir " + std::to_string(d) +
            ") hold a non-finite value; check bcnormal / bcnormal_nscbc on "
            "this face.");
        } else if ((npairs == 0) && (ncov > 0)) {
          amrex::Print() << "NOT CHECKED: every pair near the seam lies over "
                            "an EB-covered boundary cell\n"
                         << "    (" << ncov << " pairs).\n";
        } else if (npairs == 0) {
          amrex::Print()
            << "NOT CHECKED: no box holds a ghost cell and its image "
               "together.  Raise amr.max_grid_size in direction "
            << d << " to span the domain if you want this measured.\n";
        } else {
          amrex::Print() << npairs
                         << " corner image pairs, worst relative mismatch "
                         << worst
                         << " (largest boundary-row cell-to-cell variation "
                            "near the seam "
                         << variation << ")\n";
          if (variation <= uniform_tol) {
            amrex::Print()
              << "    (the boundary row is uniform near the seam, so this "
                 "measurement says nothing.)\n";
          }
          if (worst > 0.0) {
            amrex::Print()
              << "    (expected 0: these corner ghosts should equal their "
                 "images, and the seam fluxes\n"
              << "    are not conservative while they do not.)\n";
          }
        }
      }
    }
  }
}

// The once-per-advance register update (design note, phase A/B/C).  Runs on
// level 0 after the new-time state exists, on the faces the characteristic
// treatment can reach (Hard/UserBC).  Each entry is advanced by the rank
// owning its band cell, then the face's whole state is replicated by one
// sum, so every rank holds -- and every fill reads -- the same values.
void
PeleC::nscbc_update_registers(const amrex::Real dt)
{
  if (
    (level != 0) || !bc_nscbc || !(bc_nscbc_nri || bc_nscbc_ndnr) ||
    (dt <= 0.0)) {
    return;
  }
  // One-time announce: silent stateful machinery is unverifiable (the
  // counters lesson) -- say once that the registers are live and for whom.
  static bool announced = false;
  if (!announced && amrex::ParallelDescriptor::IOProcessor()) {
    announced = true;
    amrex::Print() << "NSCBC boundary registers active (NRI=" << bc_nscbc_nri
                   << ", NDNR=" << bc_nscbc_ndnr << ")\n";
    if (bc_nscbc_nri && turb_inflow.is_initialized()) {
      // The register takes the outgoing wave from u + p/(rho c) at the
      // inlet, and a convected eddy's velocity looks like one to it: half
      // of each eddy is fed back into the target.
      amrex::Warning(
        "NSCBC: pelec.bc_nscbc_nri = 1 with a TurbInflow inlet. NRI is for "
        "injecting acoustic signals; it reads convected velocity "
        "fluctuations as outgoing waves and amplifies them (measured: the "
        "streamwise intensity of a 5% turbulent inflow by 1.4x). Turn it off "
        "for a turbulent inlet.");
    }
  }
  const amrex::Box dom = geom.Domain();
  const amrex::MultiFab& S = get_new_data(State_Type);
  reg::real_t* rp = nscbc_registers(dom).data();
  const int faces = nscbc_reg_faces;

  for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
    const amrex::Real L_ref = geom.ProbHi(idir) - geom.ProbLo(idir);
    for (int side = 0; side < 2; ++side) {
      const int bct = (side == 0) ? phys_bc.lo(idir) : phys_bc.hi(idir);
      if ((bct != PCPhysBCType::inflow) && (bct != PCPhysBCType::user_bc)) {
        continue; // never read: the fill only reaches ext_dir faces
      }
      // This face's whole register state, written here by the owner of
      // each band cell (zero elsewhere) and replicated by the sum below.
      const long off = nscbc_reg_face_offset(idir, side, dom, faces);
      long npts = 1;
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (d != idir) {
          npts *= dom.length(d);
        }
      }
      amrex::Gpu::DeviceVector<reg::real_t> cmp(reg::ncomp * npts, 0.0);
      reg::real_t* cp = cmp.data();
      amrex::Long* diag = nscbc_diag().data();

      amrex::Box band = dom;
      if (side == 0) {
        band.setBig(idir, dom.smallEnd(idir));
      } else {
        band.setSmall(idir, dom.bigEnd(idir));
      }
      const int sgn = (side == 0) ? +1 : -1;
      const auto n_sgn = static_cast<amrex::Real>(-sgn);
      const int e_int = sgn; // step toward the interior along idir

      for (amrex::MFIter mfi(S, false); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.validbox() & band;
        if (!b.ok()) {
          continue;
        }
        auto const& s = S.const_array(mfi);
        auto const& vf = vfrac.const_array(mfi);
        const amrex::Box sbox = mfi.validbox();
        amrex::ParallelFor(
          b, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            amrex::ignore_unused(k); // 2-D: AMREX_D_DECL drops it
            auto eos = pele::physics::PhysicsType::eos();
            const amrex::IntVect iv(AMREX_D_DECL(i, j, k));
            auto prims = [&](
                           const amrex::IntVect& p_iv, amrex::Real& rho,
                           amrex::Real& u_n, amrex::Real& p, amrex::Real& c) {
              rho = s(p_iv, URHO);
              if (!(rho > 0.0)) {
                // Not a usable state (the caller's guard counts it).
                u_n = p = c = std::numeric_limits<amrex::Real>::quiet_NaN();
                return;
              }
              u_n = s(p_iv, UMX + idir) / rho;
              const amrex::Real T = s(p_iv, UTEMP);
              amrex::Real Y[NUM_SPECIES];
              for (int n = 0; n < NUM_SPECIES; ++n) {
                Y[n] = s(p_iv, UFS + n) / rho;
              }
              eos.RTY2P(rho, T, Y, p);
              eos.RTY2Cs(rho, T, Y, c);
            };
            const long ridx = nscbc_reg_index(idir, side, iv, dom, faces);
            const long t = ridx / reg::ncomp - off;
            // Hand this entry's state to the replication sum.
            auto publish = [&]() {
              for (int n = 0; n < reg::ncomp; ++n) {
                cp[reg::ncomp * t + n] = rp[ridx + n];
              }
            };
            if (!(vf(iv) > 0.0)) {
              // EB-covered band cell: the fill never reads this entry (it
              // owns no boundary point), so it is left as it is, uncounted.
              publish();
              return;
            }
            amrex::Real rho = 0.0, u_n = 0.0, p = 0.0, c = 0.0;
            prims(iv, rho, u_n, p, c);
            if (
              !amrex::Math::isfinite(p) || !amrex::Math::isfinite(c) ||
              !(c > 0.0) || !(rho > 0.0)) {
              // Not a usable state: keep the register as it was, counted.
              amrex::HostDevice::Atomic::Add(
                &diag[pc_nscbc::Diag::register_frozen], amrex::Long(1));
              publish();
              return;
            }
            const amrex::Real rhoc = rho * c;
            const reg::real_t rc_ref =
              (rp[ridx + reg::init] == 0.0) ? rhoc : rp[ridx + reg::ema_rhoc];
            const amrex::Real u_out = n_sgn * u_n;

            const amrex::Real tau = 6.0 * L_ref / c; // 3 t_a = 6 L/c
            const amrex::Real w = dt / (tau + dt);

            // Phase C's advisory trend: the entropy-family slope at the
            // band cell, frozen impedance, same limiter as the kernel.
            amrex::Real dS_abs = 0.0;
            {
              amrex::IntVect iv1 = iv, iv2 = iv;
              iv1[idir] += e_int;
              iv2[idir] += 2 * e_int;
              if (
                sbox.contains(iv1) && sbox.contains(iv2) && (vf(iv1) > 0.0) &&
                (vf(iv2) > 0.0)) {
                const amrex::Real inv_c2 = 1.0 / (c * c);
                amrex::Real r1, u1, p1, c1, r2, u2, p2, c2;
                prims(iv1, r1, u1, p1, c1);
                prims(iv2, r2, u2, p2, c2);
                const amrex::Real S0 = rho - p * inv_c2;
                const amrex::Real S1 = r1 - p1 * inv_c2;
                const amrex::Real S2 = r2 - p2 * inv_c2;
                const amrex::Real dS =
                  std::abs(pc_nscbc::minmod(S0 - S1, S1 - S2)) / rho;
                if (amrex::Math::isfinite(dS)) {
                  dS_abs = dS;
                }
              }
            }

            if (rp[ridx + reg::init] == 0.0) {
              rp[ridx + reg::ema_u] = u_out;
              rp[ridx + reg::ema_p] = p;
              rp[ridx + reg::trend_dS] = dS_abs;
              rp[ridx + reg::ema_rhoc] = rhoc;
              rp[ridx + reg::init] = 1.0;
            } else {
              rp[ridx + reg::ema_u] += w * (u_out - rp[ridx + reg::ema_u]);
              rp[ridx + reg::ema_p] += w * (p - rp[ridx + reg::ema_p]);
              rp[ridx + reg::trend_dS] +=
                w * (dS_abs - rp[ridx + reg::trend_dS]);
              rp[ridx + reg::ema_rhoc] += w * (rhoc - rp[ridx + reg::ema_rhoc]);
            }
            // The outgoing invariant's departure from its mean, from the
            // two deviations (see reg::ema_p).
            const reg::real_t dR_out = (u_out - rp[ridx + reg::ema_u]) +
                                       (p - rp[ridx + reg::ema_p]) / rc_ref;
            // NRI: none at a supersonic inflow point, where apply() packs
            // the Target velocity straight into the ghost (no outgoing
            // wave exists there to cancel; adding one feeds the boundary
            // cell's own fluctuation back into a fully specified inflow).
            // This guard sees the post-step state only; a later fill that
            // finds the point supersonic drops the correction itself
            // (Target::du_nri).
            rp[ridx + reg::u_minus] =
              (u_out <= -c) ? 0.0 : n_sgn * 0.5 * dR_out;
            // NDNR: the outgoing-wave pressure p'_+ = 1/2 rho c (R_out - mean),
            // so the relaxation K (p - p_tgt - p'_+) ignores the waves leaving
            // the domain but still acts, unlagged, on the mean and on the
            // incoming wave.  Relaxing on the EMA of p itself instead is a
            // lagged integral loop around the domain's pressure: it grew
            // without bound in a vented duct (NSCBC-Acoustic, sigma >= 4).
            rp[ridx + reg::dp_ac] = 0.5 * rc_ref * dR_out;
            publish();
          });
      }

      // Replicate: exactly one rank contributes each entry, so the sum is
      // exact and every rank ends with the owner's values.
      amrex::Gpu::synchronize();
      std::vector<reg::real_t> h(cmp.size());
      amrex::Gpu::copy(
        amrex::Gpu::deviceToHost, cmp.begin(), cmp.end(), h.begin());
      amrex::ParallelDescriptor::ReduceRealSum(
        h.data(), static_cast<int>(h.size()));
      amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, h.begin(), h.end(), cmp.begin());
      amrex::ParallelFor(
        reg::ncomp * npts, [=] AMREX_GPU_DEVICE(long e) noexcept {
          rp[off * reg::ncomp + e] = cp[e];
        });
      amrex::Gpu::streamSynchronize(); // before cmp is freed
    }
  }
}

// Checkpoint the registers: the store is replicated, so the IOProcessor's
// copy is the whole state.
void
PeleC::nscbc_registers_checkpoint(const std::string& dir)
{
  if (!bc_nscbc || !(bc_nscbc_nri || bc_nscbc_ndnr)) {
    return;
  }
  if ((nscbc_reg_p == nullptr) || nscbc_reg_p->empty()) {
    return; // no update has run yet; nothing to checkpoint
  }
  auto& regs = *nscbc_reg_p;
  std::vector<reg::real_t> h(regs.size());
  amrex::Gpu::copy(
    amrex::Gpu::deviceToHost, regs.begin(), regs.end(), h.begin());
  if (amrex::ParallelDescriptor::IOProcessor()) {
    // Header: the element size (always sizeof(double), see reg::real_t; a
    // file without it, or with another size, is not restored), the count,
    // the registered-face mask, and the component layout version.
    std::ofstream f(dir + "/NSCBCRegisters", std::ios::binary);
    const long esize = static_cast<long>(sizeof(reg::real_t));
    const long n = static_cast<long>(h.size());
    const long faces = nscbc_reg_faces;
    f.write(reinterpret_cast<const char*>(&esize), sizeof(esize));
    f.write(reinterpret_cast<const char*>(&n), sizeof(n));
    f.write(reinterpret_cast<const char*>(&faces), sizeof(faces));
    f.write(
      reinterpret_cast<const char*>(&reg::layout_version),
      sizeof(reg::layout_version));
    f.write(
      reinterpret_cast<const char*>(h.data()),
      static_cast<std::streamsize>(n * sizeof(reg::real_t)));
    f.close();
    if (!f) {
      amrex::Abort(
        "NSCBC: could not write the boundary registers to " + dir +
        "/NSCBCRegisters");
    }
  }
}

// Restore the registers: read on the IOProcessor and broadcast.  The store
// is replicated, so every rank takes the whole state, whatever the restart
// decomposition.  A checkpoint without the file (pre-register, or registers
// then disabled) restarts with cold registers, which re-seed on the first
// advance; a file sized for a different domain is said so, and also
// re-seeds.
void
PeleC::nscbc_registers_restart(const std::string& dir)
{
  if (!bc_nscbc || !(bc_nscbc_nri || bc_nscbc_ndnr) || (level != 0)) {
    return;
  }
  auto& regs = nscbc_registers(geom.Domain());
  std::vector<reg::real_t> h(regs.size(), 0.0);
  // 1 = restored, 0 = no file, -1 = file for a different register size
  int have = 0;
  long n_file = 0;
  if (amrex::ParallelDescriptor::IOProcessor()) {
    std::ifstream f(dir + "/NSCBCRegisters", std::ios::binary);
    if (f.good()) {
      long esize = 0;
      long faces = -1;
      long layout = -1;
      f.read(reinterpret_cast<char*>(&esize), sizeof(esize));
      f.read(reinterpret_cast<char*>(&n_file), sizeof(n_file));
      f.read(reinterpret_cast<char*>(&faces), sizeof(faces));
      f.read(reinterpret_cast<char*>(&layout), sizeof(layout));
      if (
        f.good() && std::cmp_equal(esize, sizeof(reg::real_t)) &&
        std::cmp_equal(n_file, h.size()) && (faces == nscbc_reg_faces) &&
        (layout == reg::layout_version)) {
        f.read(
          reinterpret_cast<char*>(h.data()),
          static_cast<std::streamsize>(n_file * sizeof(reg::real_t)));
        have = f.good() ? 1 : -1;
      } else {
        have = -1;
      }
    }
  }
  amrex::ParallelDescriptor::Bcast(
    &have, 1, amrex::ParallelDescriptor::IOProcessorNumber());
  if (have != 1) {
    if (amrex::ParallelDescriptor::IOProcessor()) {
      if (have == 0) {
        amrex::Print() << "  NSCBC: no register file in the checkpoint; "
                          "registers re-seed on the first advance.\n";
      } else {
        amrex::Warning(
          "NSCBC: the checkpoint's register file holds " +
          std::to_string(n_file) + " values, not the " +
          std::to_string(h.size()) +
          " this domain needs (or other faces, an older layout, or could not "
          "be read); the "
          "boundary "
          "registers re-seed on the first advance.");
      }
    }
    return;
  }
  amrex::ParallelDescriptor::Bcast(
    h.data(), static_cast<int>(h.size()),
    amrex::ParallelDescriptor::IOProcessorNumber());
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, h.begin(), h.end(), regs.begin());
}

int
PeleC::nscbc_register_faces()
{
  int mask = 0;
  for (int idir = 0; idir < AMREX_SPACEDIM; ++idir) {
    for (int side = 0; side < 2; ++side) {
      const int t = (side == 0) ? phys_bc.lo(idir) : phys_bc.hi(idir);
      if ((t == PCPhysBCType::inflow) || (t == PCPhysBCType::user_bc)) {
        mask |= 1 << (2 * idir + side);
      }
    }
  }
  return mask;
}

pc_nscbc::Params
PeleC::nscbc_params(const int idir)
{
  pc_nscbc::Params p;
  p.sigma = bc_nscbc_sigma;
  p.relax_u = bc_nscbc_relax_u;
  p.relax_t = bc_nscbc_relax_t;
  p.order = bc_nscbc_order;
  p.beta = bc_nscbc_beta;
  p.beta_s = bc_nscbc_beta_s;
  p.pin_farfield = bc_nscbc_pin_farfield;
  // Only the ratio sigma/L_ref is physical.  L_ref is fixed to the domain
  // extent along the boundary normal so that sigma keeps the meaning it has
  // in the literature, rather than being one of two dials for one degree of
  // freedom.  Uses probhi - problo, not probhi: the legacy Fortran used
  // probhi(idir) and was therefore silently wrong for any domain not
  // anchored at the origin.
  const auto& geom = amrex::DefaultGeometry();
  p.extrap_temperature = bc_nscbc_extrap_temperature;
  p.extrap_material = bc_nscbc_extrap_material;
  p.backflow_material = bc_nscbc_backflow_material;
  p.L_ref = geom.ProbHi(idir) - geom.ProbLo(idir);
  return p;
}

int
PeleC::nscbc_fill_depth() const
{
  // The ghost depth of the level's widest FillPatch: the state's own ghost
  // cells, the hydro + explicit-filter border, Sborder (which also carries
  // the spray ghosts), and the dynamic Smagorinsky model's padded fill.
  return amrex::max<int>(
    amrex::max<int>(
      get_new_data(State_Type).nGrow(),
      amrex::max<int>(numGrow() + nGrowF, Sborder.nGrow())),
    les_dynamic_fill_width() + nscbc_border_pad());
}

int
PeleC::nscbc_last_report()
{
  return nscbc_last_report_step;
}

bool
PeleC::nscbc_needs_eb_mask()
{
  return bc_nscbc && eb_in_domain;
}

void
PeleC::nscbc_init_eb_mask()
{
#ifdef AMREX_USE_EB
  if (!nscbc_needs_eb_mask() || (nscbc_find_mask(geom.Domain()) != nullptr)) {
    return;
  }
  if (nscbc_masks_p == nullptr) {
    nscbc_masks_p = new amrex::Vector<std::unique_ptr<NSCBCCoveredMask>>();
    amrex::ExecOnFinalize([]() {
      delete nscbc_masks_p;
      nscbc_masks_p = nullptr;
    });
  }
  auto m = std::make_unique<NSCBCCoveredMask>();
  const amrex::Box& dom = geom.Domain();
  m->domain = dom;
  const auto& eb_level = amrex::EB2::IndexSpace::top().getLevel(geom);
  for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
    for (int side = 0; side < 2; ++side) {
      const int t = (side == 0) ? phys_bc.lo(dir) : phys_bc.hi(dir);
      if ((t != PCPhysBCType::inflow) && (t != PCPhysBCType::user_bc)) {
        continue; // not a face the characteristic treatment can reach
      }
      // The stencil's cells: three deep along the normal, the whole domain
      // across it (the fill only ever reads in-domain rows; a periodic
      // index is wrapped into the domain before the lookup).
      amrex::Box band = dom;
      if (side == 0) {
        band.setBig(
          dir, amrex::min<int>(dom.smallEnd(dir) + 2, dom.bigEnd(dir)));
      } else {
        band.setSmall(
          dir, amrex::max<int>(dom.bigEnd(dir) - 2, dom.smallEnd(dir)));
      }
      // Collective: every rank fills its share of the band's volume
      // fraction from the EB index space, and an all-reduce assembles the
      // whole band on every rank (a boundary fill may need any part of it).
      amrex::BoxArray ba(band);
      ba.maxSize(64);
      const amrex::DistributionMapping dm(ba);
      amrex::MultiFab vf(ba, dm, 1, 0);
      eb_level.fillVolFrac(vf, geom);
      const auto npts = static_cast<std::size_t>(band.numPts());
      amrex::Vector<int> h(npts, 0);
      for (amrex::MFIter mfi(vf); mfi.isValid(); ++mfi) {
        const amrex::Box& b = mfi.validbox();
        amrex::FArrayBox hf(b, 1, amrex::The_Pinned_Arena());
        hf.copy<amrex::RunOn::Device>(vf[mfi], b, 0, b, 0, 1);
        amrex::Gpu::streamSynchronize();
        const auto ha = hf.const_array();
        const auto ma = amrex::makeArray4<int>(h.data(), band, 1);
        amrex::LoopOnCpu(b, [&](int i, int j, int k) {
          ma(i, j, k) = (ha(i, j, k) > 0.0) ? 0 : 1;
        });
      }
      amrex::ParallelDescriptor::ReduceIntMax(h.data(), static_cast<int>(npts));
      // Stored one byte per cell: the mask is replicated on every rank.
      amrex::Vector<char> hc(npts);
      for (std::size_t i = 0; i < npts; ++i) {
        hc[i] = static_cast<char>(h[i] != 0);
      }
      const int f = 2 * dir + side;
      m->band[f] = band;
      m->mask[f].resize(npts);
      amrex::Gpu::copy(
        amrex::Gpu::hostToDevice, hc.begin(), hc.end(), m->mask[f].begin());
    }
  }
  amrex::Gpu::streamSynchronize();
  nscbc_masks_p->push_back(std::move(m));
#endif
}

void
PeleC::nscbc_init_diagnostics()
{
  if (nscbc_diag_p != nullptr) {
    return;
  }
  nscbc_diag_p = new amrex::Gpu::DeviceVector<amrex::Long>(nscbc_ncounters, 0);
  amrex::ExecOnFinalize([]() {
    // Whatever counted since the last report is reported here, before the
    // counters go: a run that ends between two reports, or before the
    // first, must not drop its fallbacks.  The finalize callbacks run before
    // AMReX tears down the arenas and MPI.
    nscbc_report_diagnostics(-1);
    delete nscbc_diag_p;
    nscbc_diag_p = nullptr;
  });
}

void
PeleC::nscbc_report_diagnostics(const int step)
{
  if (!bc_nscbc || (nscbc_diag_p == nullptr)) {
    return;
  }
  if (step >= 0) {
    nscbc_last_report_step = step;
  }
  // Settle any counter atomics still in flight BEFORE the copy: the fills
  // bump these counters from MFIter's rotating streams, and the blocking
  // Gpu::copy below synchronises only its own stream.  A count landing
  // between the copy and the reset would never be reported.
  amrex::Gpu::Device::synchronize();
  std::vector<amrex::Long> h(nscbc_ncounters, 0);
  amrex::Gpu::copy(
    amrex::Gpu::deviceToHost, nscbc_diag().begin(), nscbc_diag().end(),
    h.begin());
  amrex::ParallelDescriptor::ReduceLongSum(h.data(), nscbc_ncounters);

  // Which faces the treatment actually reached.  bc_nscbc = 1 with a hook
  // that is never called (an outlet left FOExtrap, or a bcnormal_nscbc that
  // is not a static member of the problem's ProblemSpecificFunctions) or
  // that returns off everywhere would otherwise look exactly like a healthy
  // boundary: only fallbacks print.
  static const char* face_name[6] = {"x-lo", "x-hi", "y-lo",
                                     "y-hi", "z-lo", "z-hi"};
  amrex::Long all_fills = 0;
  for (int f = 0; f < 2 * AMREX_SPACEDIM; ++f) {
    nscbc_face_fills_total[f] += h[pc_nscbc::Diag::count + f];
    all_fills += nscbc_face_fills_total[f];
    if (
      (nscbc_face_fills_total[f] > 0) && !nscbc_face_announced[f] &&
      amrex::ParallelDescriptor::IOProcessor()) {
      nscbc_face_announced[f] = true;
      amrex::Print() << "  NSCBC: characteristic fills active on the "
                     << face_name[f] << " face\n";
    }
  }
  // Warn once the run has advanced past the first report (the end-of-run
  // report passes -1) without a single characteristic fill.
  static int first_step = -2;
  if (first_step == -2) {
    first_step = step;
  }
  if (
    ((step < 0) || (step > first_step)) && (all_fills == 0) &&
    !nscbc_none_warned) {
    nscbc_none_warned = true;
    if (amrex::ParallelDescriptor::IOProcessor()) {
      amrex::Warning(
        "NSCBC: pelec.bc_nscbc = 1 but no boundary point has been filled by "
        "the characteristic treatment. It acts only on Hard/UserBC faces, "
        "and only where ProblemSpecificFunctions::bcnormal_nscbc -- a static "
        "member of the struct the problem's prob.H aliases to "
        "ProblemSpecificFunctions -- returns a type other than off.");
    }
  }

  // The supersonic path is exact, not a degradation, so it is reported but is
  // not a warning.  The others mean the boundary is being asked for something
  // it cannot cleanly provide.
  const amrex::Long total =
    h[pc_nscbc::Diag::reversed] + h[pc_nscbc::Diag::body_state] +
    h[pc_nscbc::Diag::eos_failure] + h[pc_nscbc::Diag::floored] +
    h[pc_nscbc::Diag::transverse_drop] + h[pc_nscbc::Diag::source_drop] +
    h[pc_nscbc::Diag::stencil_short] + h[pc_nscbc::Diag::target_incomplete] +
    h[pc_nscbc::Diag::passive_unset] + h[pc_nscbc::Diag::register_frozen];
  const amrex::Long structure = h[pc_nscbc::Diag::structure];
  if (
    amrex::ParallelDescriptor::IOProcessor() &&
    (total > 0 || structure > 0 || verbose > 1)) {
    amrex::Print() << "  NSCBC fallbacks since last report:" << "  supersonic "
                   << h[pc_nscbc::Diag::supersonic] << ",  flow reversal "
                   << h[pc_nscbc::Diag::reversed] << ",  EB covered stencil "
                   << h[pc_nscbc::Diag::body_state] << ",  EOS failure "
                   << h[pc_nscbc::Diag::eos_failure] << ",  floored "
                   << h[pc_nscbc::Diag::floored] << ",  transverse dropped "
                   << h[pc_nscbc::Diag::transverse_drop] << ",  source dropped "
                   << h[pc_nscbc::Diag::source_drop] << ",  short stencil "
                   << h[pc_nscbc::Diag::stencil_short]
                   << ",  target incomplete "
                   << h[pc_nscbc::Diag::target_incomplete]
                   << ",  passives unset " << h[pc_nscbc::Diag::passive_unset]
                   << ",  register frozen "
                   << h[pc_nscbc::Diag::register_frozen] << "\n";
    if (structure > 0) {
      // Advisory, not a fallback: a front is in the outflow boundary cells.
      // A flame there is what the flame closures exist for; a front without
      // heat release is not.  The advice depends on what is already set.
      const bool flame_recipe =
        bc_nscbc_extrap_temperature && (bc_nscbc_beta_s < 1.0);
      amrex::Print()
        << "  NSCBC: material structure (|dS| > 5% of rho per cell) sat in "
        << structure << " outflow boundary-cell fills since the last report.\n"
        << "         A front is on this outflow.";
      const bool eT = bc_nscbc_extrap_temperature;
      // sigma at or above the "raise toward 16" advice already.
      const bool high_sigma = (bc_nscbc_sigma >= 16.0);
      if (bc_nscbc_pin_farfield) {
        amrex::Print()
          << "  The outflow is pinned (pin_farfield = 1): bc_nscbc_sigma, "
             "beta_s and\n"
          << "         extrap_material do not act on it.";
        if (!eT) {
          amrex::Print() << "  If this front burns, set\n"
                         << "         bc_nscbc_extrap_temperature = 1; for "
                            "the other closures, unpin.\n";
        } else {
          amrex::Print() << "  extrap_temperature is on; for the other\n"
                         << "         closures, unpin.\n";
        }
      } else if (flame_recipe) {
        amrex::Print()
          << "  The flame closures are on (extrap_temperature = 1, beta_s = "
          << bc_nscbc_beta_s << ").\n";
        if (high_sigma) {
          amrex::Print()
            << "         At sigma >= 16 beta_s < 1 overshoots for a flame "
               "SITTING on the outflow\n"
            << "         (keep beta_s = 1 then; beta_s = 0 is for a front "
               "crossing it).  If it does not\n"
            << "         burn, turn extrap_temperature off.\n";
        } else {
          amrex::Print() << "         If this front does not burn, turn "
                            "extrap_temperature off and raise\n"
                         << "         bc_nscbc_sigma toward 16 instead.\n";
        }
      } else if (nscbc_reacting() && pc_nscbc::eos_has_reaction_rate) {
        // Name only the closure(s) still missing.  At sigma >= 16 the
        // pressure error of a flame SITTING on the outflow is already
        // small, and beta_s = 0 on top of it overshoots (do not stack
        // both); beta_s = 0 there is for a front crossing the outflow.
        if (!eT && !(bc_nscbc_beta_s < 1.0)) {
          if (high_sigma) {
            amrex::Print()
              << "  If it burns, set bc_nscbc_extrap_temperature = 1, and "
                 "bc_nscbc_beta_s = 0 only\n"
              << "         if the front will cross the outflow (for a flame "
                 "sitting on it, keep beta_s = 1\n"
              << "         at this sigma).\n";
          } else {
            amrex::Print()
              << "  If it burns, set bc_nscbc_extrap_temperature = 1 and\n"
              << "         bc_nscbc_beta_s = 0 before it crosses; if it does "
                 "not, raise bc_nscbc_sigma toward 16\n"
              << "         instead (extrap_temperature alone over-vents an "
                 "inert front at low sigma).\n";
          }
        } else if (eT) {
          if (high_sigma) {
            amrex::Print()
              << "  extrap_temperature is on.  If it burns and will cross the "
                 "outflow, also set\n"
              << "         bc_nscbc_beta_s = 0; for a flame sitting on it keep "
                 "beta_s = 1 at this sigma.\n"
              << "         If it does not burn, turn extrap_temperature off.\n";
          } else {
            amrex::Print()
              << "  extrap_temperature is on.  If it burns, also set\n"
              << "         bc_nscbc_beta_s = 0 before it crosses; if it does "
                 "not, turn extrap_temperature off\n"
              << "         and raise bc_nscbc_sigma toward 16 (alone it "
                 "over-vents an inert front at low sigma).\n";
          }
        } else {
          amrex::Print()
            << "  beta_s = " << bc_nscbc_beta_s
            << " is on.  If it burns, also set\n"
            << "         bc_nscbc_extrap_temperature = 1 before it crosses";
          if (high_sigma) {
            amrex::Print() << "; for a flame sitting on the outflow\n"
                           << "         at sigma >= 16, beta_s = 1 is "
                              "better.\n";
          } else {
            amrex::Print() << "; if it does not, raise\n"
                           << "         bc_nscbc_sigma toward 16 instead.\n";
          }
        }
      } else if (eT) {
        amrex::Print() << "  Without a reaction source, turn "
                          "bc_nscbc_extrap_temperature off";
        if (high_sigma) {
          amrex::Print() << ".\n";
        } else {
          amrex::Print() << " and raise\n"
                         << "         bc_nscbc_sigma toward 16 (alone it "
                            "over-vents an inert front at low sigma).\n";
        }
      } else if (high_sigma) {
        amrex::Print() << "  Without a reaction source, sigma = "
                       << bc_nscbc_sigma << " already suits an inert front.\n";
      } else {
        amrex::Print() << "  Without a reaction source, raise bc_nscbc_sigma "
                          "toward 16 "
                          "rather than enabling\n"
                       << "         bc_nscbc_extrap_temperature (alone it "
                          "over-vents an inert front at low sigma).\n";
      }
      if (bc_nscbc_extrap_material && !bc_nscbc_pin_farfield) {
        amrex::Print()
          << "         bc_nscbc_extrap_material is on: turn it off "
             "if this front is crossing the boundary.\n";
      }
    }
  }
  nscbc_diag().assign(nscbc_ncounters, 0);
  // The reset itself is a device fill on the current stream; the next
  // advance's fills bump these counters from MFIter's rotating streams,
  // which are not ordered against it.  Settle the reset before returning
  // so a zero can never land on top of a fresh count.
  amrex::Gpu::streamSynchronize();
}
