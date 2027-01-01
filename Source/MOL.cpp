#include "MOL.H"
#include "Godunov.H"
#include "prob.H"

void
pc_compute_hyp_mol_flux(
  const amrex::Box& cbox,
  const amrex::Array4<const amrex::Real>& q,
  const amrex::Array4<const amrex::Real>& qaux,
  const amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx,
  const amrex::GpuArray<GeomMetric, AMREX_SPACEDIM>& area,
  const int mol_iorder,
  const bool use_laxf_flux,
  const amrex::Array4<amrex::EBCellFlag const>& flags,
  const amrex::Geometry& geom,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> axis_loc,
  amrex::Real omega,
  int axisdir,
  bool do_rf,
  bool overwrite)
{
  const int bc_test_val = 1;
  const bool using_rotframe = do_rf; // local capture
  const auto geomdata = geom.data();
  int axisdir_captured = axisdir;
  amrex::Real omega_captured = omega;
  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> axisloc_captured = {
    AMREX_D_DECL(axis_loc[0], axis_loc[1], axis_loc[2])};

  for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
    amrex::FArrayBox dq_fab(cbox, QVAR, amrex::The_Async_Arena());
    auto const& dq = dq_fab.array();
    if (mol_iorder == 1) {
      // mol_slope writes every component otherwise
      setV(cbox, QVAR, dq, 0.0);
    }

    // dimensional indexing
    const amrex::GpuArray<const int, 3> bdim{
      {static_cast<int>(dir == 0), static_cast<int>(dir == 1),
       static_cast<int>(dir == 2)}};
    const amrex::GpuArray<const int, 3> q_idx{
      {bdim[0] * QU + bdim[1] * QV + bdim[2] * QW,
       bdim[0] * QV + bdim[1] * QU + bdim[2] * QU,
       bdim[0] * QW + bdim[1] * QW + bdim[2] * QV}};
    const amrex::GpuArray<const int, 3> f_idx{
      {bdim[0] * UMX + bdim[1] * UMY + bdim[2] * UMZ,
       bdim[0] * UMY + bdim[1] * UMX + bdim[2] * UMX,
       bdim[0] * UMZ + bdim[1] * UMZ + bdim[2] * UMY}};

    if (mol_iorder != 1) {
      amrex::ParallelFor(
        cbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          mol_slope(i, j, k, dir, q_idx, q, qaux, dq, flags);
        });
    }
    const amrex::Box tbox = amrex::grow(cbox, dir, -1);
    const amrex::Box ebox = amrex::surroundingNodes(tbox, dir);
    amrex::ParallelFor(
      ebox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const amrex::IntVect iv{AMREX_D_DECL(i, j, k)};
        const amrex::IntVect ivm(iv - amrex::IntVect::TheDimensionVector(dir));

        amrex::Real qtempl[R_NUM] = {0.0};
        qtempl[R_UN] =
          q(ivm, q_idx[0]) + 0.5 * ((dq(ivm, 1) - dq(ivm, 0)) / q(ivm, QRHO));
        qtempl[R_P] =
          q(ivm, QPRES) + 0.5 * (dq(ivm, 0) + dq(ivm, 1)) * qaux(ivm, QC);
        qtempl[R_UT1] = q(ivm, q_idx[1]) + 0.5 * dq(ivm, 2);
        qtempl[R_UT2] =
          AMREX_D_PICK(0.0, 0.0, q(ivm, q_idx[2]) + 0.5 * dq(ivm, 3));
        qtempl[R_RHO] = 0.0;
        for (int n = 0; n < NUM_SPECIES; n++) {
          qtempl[R_Y + n] =
            q(ivm, QFS + n) * q(ivm, QRHO) +
            0.5 * (dq(ivm, QFS + n) +
                   q(ivm, QFS + n) * (dq(ivm, 0) + dq(ivm, 1)) / qaux(ivm, QC));
          qtempl[R_RHO] += qtempl[R_Y + n];
        }

        for (int n = 0; n < NUM_SPECIES; n++) {
          qtempl[R_Y + n] = qtempl[R_Y + n] / qtempl[R_RHO];
        }

        amrex::Real qtempr[R_NUM] = {0.0};
        qtempr[R_UN] =
          q(iv, q_idx[0]) - 0.5 * ((dq(iv, 1) - dq(iv, 0)) / q(iv, QRHO));
        qtempr[R_P] =
          q(iv, QPRES) - 0.5 * (dq(iv, 0) + dq(iv, 1)) * qaux(iv, QC);
        qtempr[R_UT1] = q(iv, q_idx[1]) - 0.5 * dq(iv, 2);
        qtempr[R_UT2] =
          AMREX_D_PICK(0.0, 0.0, q(iv, q_idx[2]) - 0.5 * dq(iv, 3));
        qtempr[R_RHO] = 0.0;
        for (int n = 0; n < NUM_SPECIES; n++) {
          qtempr[R_Y + n] =
            q(iv, QFS + n) * q(iv, QRHO) -
            0.5 * (dq(iv, QFS + n) +
                   q(iv, QFS + n) * (dq(iv, 0) + dq(iv, 1)) / qaux(iv, QC));
          qtempr[R_RHO] += qtempr[R_Y + n];
        }
        for (int n = 0; n < NUM_SPECIES; n++) {
          qtempr[R_Y + n] = qtempr[R_Y + n] / qtempr[R_RHO];
        }

#if NUM_ADV > 0
        for (int n = 0; n < NUM_ADV; n++) {
          qtempl[R_ADV + n] = q(ivm, QFA + n) + 0.5 * dq(ivm, QFA + n);
          qtempr[R_ADV + n] = q(iv, QFA + n) - 0.5 * dq(iv, QFA + n);
        }
#endif
#if NUM_LIN > 0
        for (int n = 0; n < NUM_LIN; n++) {
          qtempl[R_LIN + n] = q(ivm, QLIN + n) + 0.5 * dq(ivm, QLIN + n);
          qtempr[R_LIN + n] = q(iv, QLIN + n) - 0.5 * dq(iv, QLIN + n);
        }
#endif

        const amrex::Real cavg = 0.5 * (qaux(iv, QC) + qaux(ivm, QC));

        amrex::Real* spl = &qtempl[R_Y];
        amrex::Real* spr = &qtempr[R_Y];

        amrex::Real flux_tmp[NVAR] = {0.0};
        amrex::Real ustar = 0.0;

        amrex::Real radl = 0.0;
        amrex::Real radr = 0.0;
        if (using_rotframe) {
          radr =
            get_rotaxis_dist(iv, axisdir_captured, axisloc_captured, geomdata);
          radl =
            get_rotaxis_dist(ivm, axisdir_captured, axisloc_captured, geomdata);
        }

        if (!use_laxf_flux) {
          amrex::Real qint_iu = 0.0, tmp1 = 0.0, tmp2 = 0.0, tmp3 = 0.0,
                      tmp4 = 0.0;
          riemann(
            qtempl[R_RHO], qtempl[R_UN], qtempl[R_UT1], qtempl[R_UT2],
            qtempl[R_P], spl, qtempr[R_RHO], qtempr[R_UN], qtempr[R_UT1],
            qtempr[R_UT2], qtempr[R_P], spr, bc_test_val, cavg, ustar,
            flux_tmp[URHO], &flux_tmp[UFS], flux_tmp[f_idx[0]],
            flux_tmp[f_idx[1]], flux_tmp[f_idx[2]], flux_tmp[UEDEN],
            flux_tmp[UEINT], qint_iu, tmp1, tmp2, tmp3, tmp4, omega_captured,
            radl, omega_captured, radr);
#if NUM_ADV > 0
          for (int n = 0; n < NUM_ADV; n++) {
            pc_cmpflx_passive(
              ustar, flux_tmp[URHO], qtempl[R_ADV + n], qtempr[R_ADV + n],
              flux_tmp[UFA + n]);
          }
#endif
#if NUM_LIN > 0
          for (int n = 0; n < NUM_LIN; n++) {
            pc_cmpflx_passive(
              ustar, qint_iu, qtempl[R_LIN + n], qtempr[R_LIN + n],
              flux_tmp[ULIN + n]);
          }
#endif
        } else {
          amrex::Real maxeigval = 0.0;
          laxfriedrich_flux(
            qtempl[R_RHO], qtempl[R_UN], qtempl[R_UT1], qtempl[R_UT2],
            qtempl[R_P], spl, qtempr[R_RHO], qtempr[R_UN], qtempr[R_UT1],
            qtempr[R_UT2], qtempr[R_P], spr, bc_test_val, cavg, ustar,
            maxeigval, flux_tmp[URHO], &flux_tmp[UFS], flux_tmp[f_idx[0]],
            flux_tmp[f_idx[1]], flux_tmp[f_idx[2]], flux_tmp[UEDEN],
            flux_tmp[UEINT], omega_captured, radl, omega_captured, radr);
#if NUM_ADV > 0
          for (int n = 0; n < NUM_ADV; n++) {
            pc_lax_cmpflx_passive(
              qtempl[R_UN], qtempr[R_UN], qtempl[R_RHO], qtempr[R_RHO],
              qtempl[R_ADV + n], qtempr[R_ADV + n], maxeigval,
              flux_tmp[UFA + n]);
          }
#endif
#if NUM_LIN > 0
          for (int n = 0; n < NUM_LIN; n++) {
            pc_lax_cmpflx_passive(
              qtempl[R_UN], qtempr[R_UN], 1., 1., qtempl[R_LIN + n],
              qtempr[R_LIN + n], maxeigval, flux_tmp[ULIN + n]);
          }
#endif
        }
        flux_tmp[UTEMP] = 0.0;
        if (overwrite) {
          for (int ivar = 0; ivar < NVAR; ivar++) {
            flx[dir](iv, ivar) = flux_tmp[ivar] * area[dir](i, j, k);
          }
        } else {
          for (int ivar = 0; ivar < NVAR; ivar++) {
            flx[dir](iv, ivar) += flux_tmp[ivar] * area[dir](i, j, k);
          }
        }
      });
  }
}

void
pc_compute_hyp_mol_flux_eb(
  amrex::Geometry const& geom,
  const amrex::Box& cbox,
  const amrex::Array4<const amrex::Real>& q,
  const amrex::Array4<const amrex::Real>& qaux,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& dx,
  const bool use_laxf_flux,
  const bool eb_problem_state,
  const amrex::Array4<const amrex::Real>& vfrac,
  const EBBndryGeom* ebg,
  const int /*Nebg*/,
  amrex::Real* ebflux,
  const int nebflux)
{

  const int nextra = 0;
  const int bc_test_val = 1;

  const amrex::Box bxg = amrex::grow(cbox, nextra - 1);
  const auto geomdata = geom.data();
  ProbParmDevice const* prob_parm = PeleC::d_prob_parm_device;

  amrex::ParallelFor(nebflux, [=] AMREX_GPU_DEVICE(int L) {
    const amrex::IntVect& iv = ebg[L].iv;
    if (bxg.contains(iv)) {
      amrex::Real ebnorm[AMREX_SPACEDIM] = {AMREX_D_DECL(
        ebg[L].eb_normal[0], ebg[L].eb_normal[1], ebg[L].eb_normal[2])};

      amrex::Real ebnorm_local[AMREX_SPACEDIM] = {
        AMREX_D_DECL(ebnorm[0] / dx[0], ebnorm[1] / dx[1], ebnorm[2] / dx[2])};
      const amrex::Real ebnorm_mag_local = std::sqrt(AMREX_D_TERM(
        ebnorm_local[0] * ebnorm_local[0], +ebnorm_local[1] * ebnorm_local[1],
        +ebnorm_local[2] * ebnorm_local[2]));
      for (amrex::Real& dir : ebnorm_local) {
        dir /= ebnorm_mag_local;
      }

      amrex::Real flux_tmp[NVAR] = {0.0};

      if (!eb_problem_state) {
        AMREX_D_TERM(
          flux_tmp[UMX] = -q(iv, QPRES) * ebnorm_local[0];
          , flux_tmp[UMY] = -q(iv, QPRES) * ebnorm_local[1];
          , flux_tmp[UMZ] = -q(iv, QPRES) * ebnorm_local[2];)
      } else {
        auto eos = pele::physics::PhysicsType::eos();
        amrex::Real qtempl[R_NUM] = {0.0};
        amrex::Real* spl = &qtempl[R_Y];
        qtempl[R_UN] = -(AMREX_D_TERM(
          q(iv, QU) * ebnorm_local[0], +q(iv, QV) * ebnorm_local[1],
          +q(iv, QW) * ebnorm_local[2]));
        qtempl[R_UT1] = 0.0;
        qtempl[R_UT2] = 0.0;
        qtempl[R_P] = q(iv, QPRES);
        qtempl[R_RHO] = q(iv, QRHO);
        for (int n = 0; n < NUM_SPECIES; n++) {
          qtempl[R_Y + n] = q(iv, QFS + n);
        }
        amrex::Real cavg = qaux(iv, QC);

        // Flip the velocity about the normal for the right state - will use
        // left  state for remainder of right state
        amrex::Real qtempr[R_NUM] = {0.0};
        qtempr[R_UN] = -1.0 * qtempl[R_UN];

        amrex::Real eos_state_rho = qtempl[R_RHO];
        amrex::Real eos_state_p = qtempl[R_P];

        amrex::Real eos_state_T;
        eos.RYP2T(eos_state_rho, spl, eos_state_p, eos_state_T);
        amrex::Real eos_state_e;
        eos.RTY2E(eos_state_rho, eos_state_T, spl, eos_state_e);
        amrex::Real rhoe_l = eos_state_rho * eos_state_e;
        amrex::Real gamc_l;
        eos.RTY2G(eos_state_rho, eos_state_T, spl, gamc_l);

        // Copy left state to right (default), except normal velocity which has
        // already been flipped
        qtempr[R_RHO] = qtempl[R_RHO];
        qtempr[R_UT1] = qtempl[R_UT1];
        qtempr[R_UT2] = qtempl[R_UT2];
        qtempr[R_P] = qtempl[R_P];
        for (int n = R_ADV; n < R_NUM; n++) {
          qtempr[n] = qtempl[n];
        }
        amrex::Real* spr = &qtempr[R_Y];
        amrex::Real rhoe_r = rhoe_l;
        amrex::Real gamc_r = gamc_l;

        const bool do_ebfill = ProblemSpecificFunctions::problem_eb_state(
          geomdata, vfrac(iv), iv,
          AMREX_D_DECL(ebnorm_local[0], ebnorm_local[1], ebnorm_local[2]),
          qtempl, spl, rhoe_l, gamc_l, qtempr, spr, rhoe_r, gamc_r, prob_parm);

        if (do_ebfill) {

          amrex::Real ustar = 0.0;
          if (!use_laxf_flux) {
            amrex::Real qint_iu = 0.0, tmp1 = 0.0, tmp2 = 0.0, tmp3 = 0.0,
                        tmp4 = 0.0;
            riemann(
              qtempl[R_RHO], qtempl[R_UN], qtempl[R_UT1], qtempl[R_UT2],
              qtempl[R_P], spl, qtempr[R_RHO], qtempr[R_UN], qtempr[R_UT1],
              qtempr[R_UT2], qtempr[R_P], spr, bc_test_val, cavg, ustar,
              flux_tmp[URHO], &flux_tmp[UFS], flux_tmp[UMX], flux_tmp[UMY],
              flux_tmp[UMZ], flux_tmp[UEDEN], flux_tmp[UEINT], qint_iu, tmp1,
              tmp2, tmp3, tmp4);
#if NUM_ADV > 0
            for (int n = 0; n < NUM_ADV; n++) {
              pc_cmpflx_passive(
                ustar, flux_tmp[URHO], qtempl[R_ADV + n], qtempr[R_ADV + n],
                flux_tmp[UFA + n]);
            }
#endif
#if NUM_LIN > 0
            for (int n = 0; n < NUM_LIN; n++) {
              pc_cmpflx_passive(
                ustar, qint_iu, qtempl[R_LIN + n], qtempr[R_LIN + n],
                flux_tmp[ULIN + n]);
            }
#endif
          } else {
            amrex::Real maxeigval = 0.0;
            laxfriedrich_flux(
              qtempl[R_RHO], qtempl[R_UN], qtempl[R_UT1], qtempl[R_UT2],
              qtempl[R_P], spl, qtempr[R_RHO], qtempr[R_UN], qtempr[R_UT1],
              qtempr[R_UT2], qtempr[R_P], spr, bc_test_val, cavg, ustar,
              maxeigval, flux_tmp[URHO], &flux_tmp[UFS], flux_tmp[UMX],
              flux_tmp[UMY], flux_tmp[UMZ], flux_tmp[UEDEN], flux_tmp[UEINT]);
#if NUM_ADV > 0
            for (int n = 0; n < NUM_ADV; n++) {
              pc_lax_cmpflx_passive(
                qtempl[R_UN], qtempr[R_UN], qtempl[R_RHO], qtempr[R_RHO],
                qtempl[R_ADV + n], qtempr[R_ADV + n], maxeigval,
                flux_tmp[UFA + n]);
            }
#endif
#if NUM_LIN > 0
            for (int n = 0; n < NUM_LIN; n++) {
              pc_lax_cmpflx_passive(
                qtempl[R_UN], qtempr[R_UN], 1., 1., qtempl[R_LIN + n],
                qtempr[R_LIN + n], maxeigval, flux_tmp[ULIN + n]);
            }
#endif
          }

          const amrex::Real tmp_flx_umx = flux_tmp[UMX];
          AMREX_D_TERM(
            flux_tmp[UMX] = -tmp_flx_umx * ebnorm_local[0];
            , flux_tmp[UMY] = -tmp_flx_umx * ebnorm_local[1];
            , flux_tmp[UMZ] = -tmp_flx_umx * ebnorm_local[2];)

        } else {
          AMREX_D_TERM(
            flux_tmp[UMX] = -q(iv, QPRES) * ebnorm_local[0];
            , flux_tmp[UMY] = -q(iv, QPRES) * ebnorm_local[1];
            , flux_tmp[UMZ] = -q(iv, QPRES) * ebnorm_local[2];)
        }
      }

      // Copy result into ebflux vector. Being a bit chicken here and only
      // copy values where ebg % iv is within box
#if AMREX_SPACEDIM == 1
      const amrex::Real full_area = 1.0;
#elif AMREX_SPACEDIM == 2
      const amrex::Real full_area = std::sqrt(
        (ebnorm[0] * ebnorm[0]) * dx[1] * dx[1]
        +(ebnorm[1] * ebnorm[1]) * dx[0] * dx[0]);
#elif AMREX_SPACEDIM == 3
      const amrex::Real full_area = std::sqrt(
        (ebnorm[0] * ebnorm[0]) * (dx[1] * dx[2]) * (dx[1] * dx[2])
        +(ebnorm[1] * ebnorm[1]) * (dx[0] * dx[2]) * (dx[0] * dx[2])
        +(ebnorm[2] * ebnorm[2]) * (dx[0] * dx[1]) * (dx[0] * dx[1]));
#endif
      for (int n = 0; n < NVAR; n++) {
        ebflux[n * nebflux + L] += flux_tmp[n] * ebg[L].eb_area * full_area;
      }
    }
  });
}
