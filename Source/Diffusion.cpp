#include "Diffusion.H"
#include "DifftermMC.H"
#include "Timestep.H"
#include "prob.H"
#include <AMReX_Reduce.H>

void
PeleC::getMOLSrcTerm(
  const amrex::MultiFab& S,
  amrex::MultiFab& MOLSrcTerm,
  const amrex::Real /*time*/,
  const amrex::Real dt,
  const amrex::Real reflux_factor)
{
  BL_PROFILE("PeleC::getMOLSrcTerm()");
  if (
    (!diffuse_temp) && (!diffuse_enth) && (!diffuse_spec) && (!diffuse_vel) &&
    (!do_hydro)) {
    MOLSrcTerm.setVal(0, 0, NVAR, MOLSrcTerm.nGrow());
    return;
  }

  bool using_rf = do_rf;
  amrex::Real omega = rf_omega;
  int axis = rf_axis;
  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> axis_loc = {
    AMREX_D_DECL(rf_axis_x, rf_axis_y, rf_axis_z)};
  const auto dx = geom.CellSizeArray();

  /*
     Across all conserved state components, compute the method of lines rhs
     = -Div(Flux). The input state, S, contained the conserved variables, and
     is "fill patched" in the usual AMReX way, where values at Dirichlet
     boundaries actually are assumed to live on the inflow face.

     1. Convert S to Q, primitive variables (since the transport coefficients
     typically depend on mass fractions and temperature).

     2. Evaluate transport coefficients

     3. Evaluate the diffusion operator over all components

     a. Compute face-centered transport coefficients
     b. Evaluate face-centered diffusion fluxes
     c. Zero fluxes and divergence after the fact if subset of components have
     diffuse shut off (this allows that T be diffused alone)

     4. (optional) evaluate face-centered MOL hydro fluxes

     5. Compute divergence of face-centered fluxes with hybrid divergence
     operator, include wall fluxes for diffusion and hydro,

     6. Perform weighted redistribution at the EB

     Extra notes:

     A. The face-based transport coefficients that are computed with face-based
     Fill-Patched data at Dirichlet boundaries.

     B. Within the routine that computes diffusion fluxes, there is a need for
     computing species enthalpies at cell faces.  In the EGLib model, species
     enthalpies are a function of temperature.  At the moment, in diffterm, we
     evaluate enthalpies at cell centers and then take the face values to be the
     arithmetic average of cell values on either side.  Similarly, mass
     fractions at cell faces are needed to compute the barodiffusion and
     correction velocity expressions. Arithmetic averages are used there as
     well.  Thus, these face values are thermodynamically inconsistent.  Not
     sure what are the consequences of that.
  */

  const int nCompTr =
    use_multicomponent_diffusion ? nCompTrMC : (dComp_lambda + 1);
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> dxinv =
    geom.InvCellSizeArray();

  auto const& fact =
    dynamic_cast<amrex::EBFArrayBoxFactory const&>(S.Factory());
  auto const& flags = fact.getMultiEBCellFlagFab();
  amrex::MultiFab* cost = nullptr;

  if (do_mol_load_balance) {
    cost = &(get_new_data(Work_Estimate_Type));
  }

  // Multicomponent diffusion: largest Gershgorin diffusivity bound over the
  // level, for the species-diffusion time-step limit of the next step
  amrex::Real mc_dmax_local = 0.0;
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
  {
    for (amrex::MFIter mfi(MOLSrcTerm, amrex::TilingIfNotGPU()); mfi.isValid();
         ++mfi) {
      const amrex::Box vbox = mfi.tilebox();
      const int ng = numGrow();
      auto const& MOLSrc = MOLSrcTerm.array(mfi);

      amrex::Real wt = amrex::ParallelDescriptor::second();
      const auto& flag_fab = flags[mfi];
      amrex::FabType typ = flag_fab.getType(vbox);
      if (typ == amrex::FabType::covered) {
        setV(vbox, NVAR, MOLSrc, 0);
        if (do_mol_load_balance && (cost != nullptr)) {
          wt = (amrex::ParallelDescriptor::second() - wt) / vbox.d_numPts();
          (*cost)[mfi].plus<amrex::RunOn::Device>(wt, vbox);
        }
        continue;
      }
      // Note on typ: if interior cells (vbox) are all covered, no need to
      // do anything. But otherwise, we need to do EB stuff if there are any
      // cut cells within 1 grow cell (cbox) due to EB redistribute
      typ = flag_fab.getType(amrex::grow(vbox, ng - 1));

      // The wide boxes serve the EB redistribution, the flux filter, the
      // diffusion stencils and a source term with ghost cells. Without any
      // of them only the hyperbolic fluxes on the faces of vbox are used:
      // they need slopes one cell out and primitives two cells out.
      const bool tight_boxes = (typ == amrex::FabType::regular) &&
                               (!use_explicit_filter) && (!do_diffuse) &&
                               (MOLSrcTerm.nGrow() == 0);
      const amrex::Box gbox = amrex::grow(vbox, tight_boxes ? 2 : ng);
      const amrex::Box cbox = amrex::grow(vbox, tight_boxes ? 1 : ng - 1);

      const amrex::Box ebfluxbox = amrex::grow(vbox, 3);

      const int local_i = mfi.LocalIndex();
      const auto Ncut =
        (!eb_in_domain)
          ? 0
          : static_cast<int>(sv_eb_bndry_grad_stencil[local_i].size());
      SparseData<amrex::Real, EBBndrySten> eb_flux_thdlocal;
      if (Ncut > 0) {
        eb_flux_thdlocal.define(sv_eb_bndry_grad_stencil[local_i], NVAR);
      }
      auto* d_sv_eb_bndry_geom =
        (Ncut > 0 ? sv_eb_bndry_geom[local_i].data() : nullptr);

      const int nqaux = NQAUX > 0 ? NQAUX : 1;
      amrex::FArrayBox q(gbox, QVAR, amrex::The_Async_Arena());
      amrex::FArrayBox qaux(gbox, nqaux, amrex::The_Async_Arena());
      // Allocated only when some diffusion is on; see the note at coe_cc
      amrex::FArrayBox coeff_cc;
      if (do_diffuse) {
        coeff_cc.resize(gbox, nCompTr, amrex::The_Async_Arena());
      }
      auto const& sar = S.array(mfi);
      auto const& qar = q.array();
      auto const& qauxar = qaux.array();

      // Get primitives, Q, including (Y, T, p, rho) from conserved state
      {
        const auto geomdata = geom.data();
        BL_PROFILE("PeleC::ctoprim()");
        amrex::ParallelFor(
          gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (using_rf) {
              amrex::IntVect iv(AMREX_D_DECL(i, j, k));
              amrex::Real rad = get_rotaxis_dist(iv, axis, axis_loc, geomdata);
              pc_ctoprim(i, j, k, sar, qar, qauxar, omega, rad);
            } else {
              pc_ctoprim(i, j, k, sar, qar, qauxar);
            }
          });
      }
      // Phase-2 NSCBC hook point for the diffusive (viscous) LODI terms; see
      // the corresponding note in Hydro.cpp.  Two facts about how this
      // operator meets the domain boundary matter for any boundary treatment:
      //
      //  * Ghost values are consumed at their CELL CENTRES over a full dx --
      //    pc_diffusion_flux forms every normal gradient as
      //    (q(iv) - q(ivm)) / dx with no boundary special-casing, so the
      //    boundary-face heat flux is lambda (T_int - T_ghost)/dx.  The
      //    value-on-the-face convention (dT = 2 (T_int - T_wall)/dx, as in
      //    the MLMG-based Pele codes) exists in PeleC only in the opt-in
      //    pc_isothermal_wall_fluxes path.
      //
      //  * The whole numGrow() ghost region is consumed, not just the first
      //    layer: this source feeds sources_for_hydro on cbox =
      //    grow(vbox, ng-1), so fluxes are formed at faces up to ng-1 cells
      //    OUTSIDE the domain, and the transverse gradients' four-point
      //    averages (straddling j+-1/k+-1) read the corner ghosts besides.

      // Compute transport coefficients, coincident with Q.  Every reader of
      // coe_cc below is behind a diffuse_* switch, so with all of them off
      // coeff_cc is neither allocated nor evaluated and coe_cc is an empty
      // handle that must not be dereferenced.
      auto const& coe_cc = coeff_cc.array();
      if (do_diffuse) {
        auto const& qar_yin = q.array(QFS);
        auto const& qar_Tin = q.array(QTEMP);
        auto const& qar_rhoin = q.array(QRHO);
        auto const& coe_rhoD = coeff_cc.array(dComp_rhoD);
        auto const& coe_mu = coeff_cc.array(dComp_mu);
        auto const& coe_xi = coeff_cc.array(dComp_xi);
        auto const& coe_lambda = coeff_cc.array(dComp_lambda);
        BL_PROFILE("PeleC::get_transport_coeffs()");
        auto const* ltransparm = trans_parms.device_parm();
        auto const& geomdata = geom.data();
        const ProbParmDevice* lprobparm = PeleC::d_prob_parm_device;
        const bool get_xi = true, get_mu = true, get_lam = true,
                   get_Ddiag = true, get_chi = false;
#ifdef PELEC_MULTICOMPONENT_DIFFUSION
        if (use_multicomponent_diffusion) {
          // Multicomponent path: flux diffusion matrix (and rescaled thermal
          // diffusion ratios) from PelePhysics; the mixture-averaged
          // coefficients are not used and set to zero.
          const bool l_use_soret = use_soret;
          amrex::ParallelFor(
            gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
              amrex::Real muloc = 0.0, xiloc = 0.0, lamloc = 0.0;
              amrex::Real Y[NUM_SPECIES] = {0.0};
              amrex::Real Dmat[NUM_SPECIES * NUM_SPECIES] = {0.0};
              amrex::Real chit[NUM_SPECIES] = {0.0};
              amrex::Real Ddiag_dummy[NUM_SPECIES] = {0.0};
              const amrex::Real T = qar_Tin(i, j, k);
              const amrex::Real rho = qar_rhoin(i, j, k);
              for (int n = 0; n < NUM_SPECIES; ++n) {
                Y[n] = qar_yin(i, j, k, n);
              }

              pele::physics::transport::TransportRequest req;
              req.xi = get_xi;
              req.mu = get_mu;
              req.lam = get_lam;
              req.Dmat = true;
              req.chit = l_use_soret;
              pele::physics::transport::TransportOutputs out;
              out.mu = &muloc;
              out.xi = &xiloc;
              out.lam = &lamloc;
              out.Dmat = Dmat;
              out.chit = chit;
              auto trans = pele::physics::PhysicsType::transport();
              trans.transport(req, T, rho, Y, out, ltransparm);

              // Problem-specific modifications of mu, xi and lambda only
              const amrex::RealVect x =
                pc_cmp_loc({AMREX_D_DECL(i, j, k)}, geomdata);
              ProblemSpecificFunctions::problem_modify_transport_coeffs(
                get_xi, get_mu, get_lam, false, false, T, rho, Y, Ddiag_dummy,
                nullptr, muloc, xiloc, lamloc, ltransparm, *lprobparm, x);

              for (int n = 0; n < NUM_SPECIES; ++n) {
                coe_rhoD(i, j, k, n) = 0.0;
                coe_cc(i, j, k, dComp_chit + n) = chit[n];
              }
              for (int n = 0; n < NUM_SPECIES * NUM_SPECIES; ++n) {
                coe_cc(i, j, k, dComp_Dmat + n) = Dmat[n];
              }
              coe_cc(i, j, k, dComp_mcDgersh) =
                pc_mc_gershgorin_diffusivity(rho, Y, Dmat);
              coe_mu(i, j, k) = muloc;
              coe_xi(i, j, k) = xiloc;
              coe_lambda(i, j, k) = lamloc;
            });

          // Largest diffusivity bound of this box (valid cells, covered
          // cells excluded), reused by estTimeStep instead of a second
          // evaluation of the matrix
          {
            auto const& flag_cc = flags.const_array(mfi);
            amrex::ReduceOps<amrex::ReduceOpMax> reduce_op;
            amrex::ReduceData<amrex::Real> reduce_data(reduce_op);
            reduce_op.eval(
              vbox, reduce_data,
              [=] AMREX_GPU_DEVICE(
                int i, int j, int k) -> amrex::GpuTuple<amrex::Real> {
                return {
                  flag_cc(i, j, k).isCovered()
                    ? 0.0
                    : coe_cc(i, j, k, dComp_mcDgersh)};
              });
            const amrex::Real dmax_fab =
              amrex::get<0>(reduce_data.value(reduce_op));
#ifdef AMREX_USE_OMP
#pragma omp critical(pelec_mc_dmax)
#endif
            {
              mc_dmax_local = amrex::max(mc_dmax_local, dmax_fab);
            }
          }
        } else
#endif
        {
          amrex::ParallelFor(
            gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
              amrex::Real muloc, xiloc, lamloc;
              amrex::Real Ddiag[NUM_SPECIES], Y[NUM_SPECIES] = {0.0};
              amrex::Real* chi_mix = nullptr;
              amrex::Real T = qar_Tin(i, j, k);
              amrex::Real rho = qar_rhoin(i, j, k);
              for (int n = 0; n < NUM_SPECIES; ++n) {
                Y[n] = qar_yin(i, j, k, n);
              }

              const amrex::RealVect x =
                pc_cmp_loc({AMREX_D_DECL(i, j, k)}, geomdata);
              pc_transcoeff(
                get_xi, get_mu, get_lam, get_Ddiag, get_chi, T, rho, Y, Ddiag,
                chi_mix, muloc, xiloc, lamloc, ltransparm, *lprobparm, x);

              for (int n = 0; n < NUM_SPECIES; ++n) {
                coe_rhoD(i, j, k, n) = Ddiag[n];
              }
              coe_mu(i, j, k) = muloc;
              coe_xi(i, j, k) = xiloc;
              coe_lambda(i, j, k) = lamloc;
            });
        }
      }

      amrex::FArrayBox flux_ec[AMREX_SPACEDIM];
      const amrex::Box eboxes[AMREX_SPACEDIM] = {AMREX_D_DECL(
        amrex::surroundingNodes(cbox, 0), amrex::surroundingNodes(cbox, 1),
        amrex::surroundingNodes(cbox, 2))};
      amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM> flx;
      const auto area_arr = areaMetrics(mfi);
      for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
        flux_ec[dir].resize(eboxes[dir], NVAR, amrex::The_Async_Arena());
        flx[dir] = flux_ec[dir].array();
        // On the tight path the hyperbolic fluxes overwrite every face
        // that is read, and so does the divergence below
        if (!tight_boxes) {
          setV(eboxes[dir], NVAR, flx[dir], 0);
        }
      }

      amrex::FArrayBox Dfab(cbox, NVAR, amrex::The_Async_Arena());
      auto const& Dterm = Dfab.array();
      if (!tight_boxes) {
        setV(cbox, NVAR, Dterm, 0.0);
      }
      auto flag_arr = flags.const_array(mfi);

      // With every diffuse_* switch off, each component these kernels write
      // (momentum, total energy, species) is zeroed again below, so the
      // fluxes need not be formed: flx stays at the zero it was set to above.
      if (do_diffuse) {
        // Compute Extensive diffusion fluxes for X, Y, Z
        BL_PROFILE("PeleC::diffusion_flux()");
        const bool l_transport_harmonic_mean = transport_harmonic_mean;
        const bool l_use_mc = use_multicomponent_diffusion;
        const bool l_use_soret = use_soret;
        const bool l_use_dufour = use_dufour;
        for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
          if (
            (typ == amrex::FabType::singlevalued) ||
            (typ == amrex::FabType::regular)) {
            amrex::ParallelFor(
              eboxes[dir], [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                amrex::GpuArray<amrex::Real, dComp_lambda + 1> cf = {0.0};
                if (
                  flag_arr(i, j, k).isRegular() ||
                  flag_arr(i, j, k).isSingleValued()) {
                  // With multicomponent diffusion the mixture-averaged
                  // coefficients stay zero so that the standard species
                  // flux functor contributes nothing
                  const int n0 = l_use_mc ? dComp_mu : 0;
                  for (int n = n0; n <= dComp_lambda; n++) {
                    pc_move_transcoefs_to_ec(
                      AMREX_D_DECL(i, j, k), n, coe_cc, cf.data(), dir,
                      l_transport_harmonic_mean);
                  }
                }
                if (typ == amrex::FabType::singlevalued) {
                  pc_diffusion_flux_eb(
                    i, j, k, qar, cf, flag_arr, area_arr[dir], flx[dir], dxinv,
                    dir);
                } else if (typ == amrex::FabType::regular) {
                  pc_diffusion_flux(
                    i, j, k, qar, cf, area_arr[dir], flx[dir], dxinv, dir);
                }
#ifdef PELEC_MULTICOMPONENT_DIFFUSION
                if (l_use_mc) {
                  pc_mc_species_energy_flux(
                    i, j, k, qar, coe_cc, flag_arr, area_arr[dir], flx[dir],
                    dxinv[dir], dir, l_use_soret, l_use_dufour);
                }
#else
                amrex::ignore_unused(l_use_soret, l_use_dufour);
#endif
              });
          } else if (typ == amrex::FabType::multivalued) {
            amrex::Abort("multi-valued cells are not supported");
          }
        }
      }

      if (do_isothermal_walls) {
        // Compute extensive diffusion flux at domain boundaries
        BL_PROFILE("PeleC::isothermal_wall_fluxes()");
        for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
          if (
            (typ == amrex::FabType::singlevalued) ||
            (typ == amrex::FabType::regular)) {
            int normalarr[2] = {-1, 1};
            amrex::Real bc_temp_arr[2] = {
              domlo_isothermal_temp[dir], domhi_isothermal_temp[dir]};
            for (int inorm = 0; inorm < 2; inorm++) {
              int normal = normalarr[inorm];
              amrex::Real bc_temp = bc_temp_arr[inorm];
              if (bc_temp > 0.0) {
                amrex::Box bbox = surroundingNodes(vbox, dir);
                if (normal == -1) {
                  bbox.setBig(dir, geom.Domain().smallEnd(dir));
                } else {
                  bbox.setSmall(dir, geom.Domain().bigEnd(dir) + 1);
                }
                if (bbox.ok()) {
                  amrex::FArrayBox tmpfabtemp(
                    bbox, 1, amrex::The_Async_Arena());
                  amrex::Array4<amrex::Real> temp_arr = tmpfabtemp.array();
                  const ProbParmDevice* lprobparm = PeleC::d_prob_parm_device;
                  auto const* ltransparm = trans_parms.device_parm();
                  const auto geomdata = geom.data();
                  amrex::ParallelFor(
                    bbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                      ProblemSpecificFunctions::set_isothermal_wall_temperature(
                        i, j, k, dir, normal, bc_temp, geomdata, *lprobparm,
                        qar, temp_arr);
                      pc_isothermal_wall_fluxes(
                        i, j, k, dir, normal, qar, temp_arr, flag_arr,
                        area_arr[dir], flx[dir], geomdata, ltransparm,
                        *lprobparm);
                    });
                }
              }
            }
          }
        }
      }

      // Shut off unwanted diffusion after the fact.
      //      Under normal conditions, you either have diffusion on all or
      //      none, so this shouldn't be done this way.  However, the regression
      //      test for diffusion works by diffusing only temperature through
      //      this process.  Ideally, we'd redo that test to diffuse a passive
      //      scalar instead....
      if (!tight_boxes) {
        if ((!diffuse_temp) && (!diffuse_enth)) {
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            setC(eboxes[dir], Eden, Eint, flx[dir], 0.0);
          }
        }
        if (!diffuse_spec) {
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            setC(
              eboxes[dir], FirstSpec, FirstSpec + NUM_SPECIES, flx[dir], 0.0);
          }
        }
        if (!diffuse_vel) {
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            setC(eboxes[dir], Xmom, Xmom + 3, flx[dir], 0.0);
          }
        }
      }

      // Compute and add in the hydro fluxes.
      if (do_hydro && do_mol) {
        // amrex::FArrayBox flatn(cbox, 1, amrex::The_Async_Arena());
        // flatn.setVal(1.0); // Set flattening to 1.0

        // If filtering, save off the diffusion fluxes (don't want to filter
        // these)
        amrex::FArrayBox diffusion_flux[AMREX_SPACEDIM];
        amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>
          diffusion_flux_arr;
        if (use_explicit_filter) {
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            diffusion_flux[dir].resize(
              flux_ec[dir].box(), NVAR, amrex::The_Async_Arena());
            diffusion_flux_arr[dir] = diffusion_flux[dir].array();
            copy_array4(
              flux_ec[dir].box(), flux_ec[dir].nComp(), flx[dir],
              diffusion_flux_arr[dir]);
          }
        }

        { // Get face-centered hyperbolic fluxes
          BL_PROFILE("PeleC::pc_hyp_mol_flux()");
          pc_compute_hyp_mol_flux(
            cbox, qar, qauxar, flx, area_arr, mol_iorder, use_laxf_flux,
            flags.array(mfi), geom, axis_loc, omega, axis, using_rf,
            tight_boxes);
        }

        // Filter hydro fluxes
        if (use_explicit_filter) {
          // Get the hydro term
          amrex::FArrayBox hydro_flux[AMREX_SPACEDIM];
          amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>
            hydro_flux_arr;
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            hydro_flux[dir].resize(
              flux_ec[dir].box(), NVAR, amrex::The_Async_Arena());
            hydro_flux_arr[dir] = hydro_flux[dir].array();
            lincomb_array4(
              flux_ec[dir].box(), Density, NVAR, flx[dir],
              diffusion_flux_arr[dir], 1.0, -1.0, hydro_flux_arr[dir]);
          }

          // Filter
          const amrex::Box fbox = amrex::grow(cbox, -nGrowF);
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            const amrex::Box& bxtmp = amrex::surroundingNodes(fbox, dir);
            amrex::FArrayBox filtered_hydro_flux(
              bxtmp, NVAR, amrex::The_Async_Arena());
            les_filter.apply_filter(
              bxtmp, hydro_flux[dir], filtered_hydro_flux, Density, NVAR);

            setV(bxtmp, hydro_flux[dir].nComp(), hydro_flux_arr[dir], 0.0);
            copy_array4(
              bxtmp, hydro_flux[dir].nComp(), filtered_hydro_flux.array(),
              hydro_flux_arr[dir]);
          }

          // Combine with diffusion
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            lincomb_array4(
              diffusion_flux[dir].box(), Density, NVAR, diffusion_flux_arr[dir],
              hydro_flux_arr[dir], 1.0, 1.0, flx[dir]);
          }
        }
      }

      // Compute divergence and refluxing
      if (typ == amrex::FabType::singlevalued) {

        // Set extensive diffusive flux at embedded boundary, potentially
        // non-zero only for heat flux on isothermal boundaries,
        // and momentum fluxes at no-slip walls
        const auto nFlux =
          sv_eb_flux.empty() ? 0 : sv_eb_flux[local_i].numPts();
        if (Ncut > 0) {
          eb_flux_thdlocal.setVal(0); // Default to Neumann for all fields

          const auto Nvals = sv_eb_bcval[local_i].numPts();

          AMREX_ASSERT(Nvals == Ncut);
          AMREX_ASSERT(nFlux == Ncut);

          if (eb_isothermal && (diffuse_temp || diffuse_enth)) {
            {
              BL_PROFILE("PeleC::pc_apply_eb_boundry_flux_stencil()");
              pc_apply_eb_boundry_flux_stencil(
                ebfluxbox, sv_eb_bndry_grad_stencil[local_i].data(), Ncut, qar,
                QTEMP, coe_cc, dComp_lambda,
                sv_eb_bcval[local_i].dataPtr(QTEMP), Nvals,
                eb_flux_thdlocal.dataPtr(Eden), nFlux, 1);
            }
          }
          // Compute momentum transfer at no-slip EB wall
          if (eb_noslip && diffuse_vel) {
            {
              BL_PROFILE("PeleC::pc_apply_eb_boundry_visc_flux_stencil()");
              pc_apply_eb_boundry_visc_flux_stencil(
                ebfluxbox, sv_eb_bndry_grad_stencil[local_i].data(), Ncut,
                d_sv_eb_bndry_geom, Ncut, qar, coe_cc,
                sv_eb_bcval[local_i].dataPtr(QU), Nvals,
                eb_flux_thdlocal.dataPtr(Xmom), nFlux);
            }
          }
          if (do_hydro && do_mol) {
            { // Get hyp flux at EB wall
              BL_PROFILE("PeleC::pc_hyp_mol_flux_eb()");
              amrex::Real* d_eb_flux_thdlocal =
                (nFlux > 0 ? eb_flux_thdlocal.dataPtr() : nullptr);
              pc_compute_hyp_mol_flux_eb(
                geom, cbox, qar, qauxar, dx, use_laxf_flux, eb_problem_state,
                vfrac.array(mfi), d_sv_eb_bndry_geom, Ncut, d_eb_flux_thdlocal,
                nFlux);
            }
          }
        }

        amrex::Gpu::DeviceVector<int> v_eb_tile_mask(Ncut, 0);
        int* eb_tile_mask = v_eb_tile_mask.dataPtr();
        amrex::ParallelFor(Ncut, [=] AMREX_GPU_DEVICE(int icut) {
          if (ebfluxbox.contains(d_sv_eb_bndry_geom[icut].iv)) {
            eb_tile_mask[icut] = 1;
          }
        });
        if (typ == amrex::FabType::singlevalued && Ncut > 0) {
          sv_eb_flux[local_i].merge(eb_flux_thdlocal, 0, NVAR, v_eb_tile_mask);
        }

        // Interpolate fluxes from face centers to face centroids
        // Note that hybrid divergence and redistribution algorithms require
        // that we be able to compute the conservative divergence on 2 grow
        // cells, so we need interpolated fluxes on 2 grow cells, and
        // therefore we need face centered fluxes on 3.
        {
          BL_PROFILE("PeleC::pc_apply_face_stencil()");
          for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            const auto Nsten =
              static_cast<int>(flux_interp_stencil[dir][local_i].size());
            const amrex::Box valid_interped_flux_box =
              amrex::Box(ebfluxbox).surroundingNodes(dir);
            if (Nsten > 0) {
              pc_apply_face_stencil(
                valid_interped_flux_box, stencil_volume_box,
                flux_interp_stencil[dir][local_i].data(), Nsten, dir, NVAR,
                flx[dir]);
            }
          }
          amrex::Gpu::Device::streamSynchronize();
        }

        // Compute flux divergence (1/Vol).Div(F.A)
        {
          BL_PROFILE("PeleC::pc_flux_div()");
          const auto vol = volMetric(mfi);
          amrex::ParallelFor(
            cbox, NVAR,
            [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
              pc_flux_div(
                i, j, k, n, AMREX_D_DECL(flx[0], flx[1], flx[2]), vol, Dterm);
            });
        }

        // Get "hybrid flux divergence"
        //
        // This operation takes as input centroid-centered fluxes and a
        // corresponding
        //  divergence on three grid cells.  Actually, we assume that
        //  div=(1/VOL)Div(flux) (VOL = volume of the full cells), and that
        //  flux is EXTENSIVE, weighted with the full face areas.
        //
        // Upon return:
        // div = kappa.(1/Vol) Div(FluxC.Area)  Vol = kappa.VOL,
        // Area=aperture.AREA, defined over the valid box

        // TODO: Rework this for r-z, if applicable
        amrex::Real vol = 1;
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
          vol *= geom.CellSize()[dir];
        }

        if (Ncut > 0) {
          BL_PROFILE("PeleC::pc_eb_div()");
          pc_eb_div(
            vbox, vol, NVAR, d_sv_eb_bndry_geom, Ncut,
            AMREX_D_DECL(flx[0], flx[1], flx[2]), sv_eb_flux[local_i].dataPtr(),
            vfrac.array(mfi), Dterm);
        }
      } else if (typ == amrex::FabType::regular) {
        // Compute flux divergence (1/Vol).Div(F.A)
        {
          BL_PROFILE("PeleC::pc_flux_div()");
          const auto vol = volMetric(mfi);
          amrex::ParallelFor(
            tight_boxes ? vbox : cbox, NVAR,
            [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
              pc_flux_div(
                i, j, k, n, AMREX_D_DECL(flx[0], flx[1], flx[2]), vol, Dterm);
            });
        }
      } else if (typ == amrex::FabType::multivalued) {
        amrex::Abort("multi-valued eb boundary fluxes to be implemented");
      }

      // Extrapolate to GhostCells
      if (MOLSrcTerm.nGrow() > 0) {
        BL_PROFILE("PeleC::diffextrap()");
        const int mg = MOLSrcTerm.nGrow();
        const auto* low = vbox.loVect();
        const auto* high = vbox.hiVect();
        auto dlo = amrex::lbound(Dterm);
        auto dhi = amrex::ubound(Dterm);
        const int AMREX_D_DECL(lx = low[0], ly = low[1], lz = low[2]);
        const int AMREX_D_DECL(hx = high[0], hy = high[1], hz = high[2]);
        amrex::ParallelFor(
          vbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            pc_diffextrap(
              i, j, k, Dterm, mg, UMX, UMZ + 1, AMREX_D_DECL(lx, ly, lz),
              AMREX_D_DECL(hx, hy, hz), dlo, dhi);
            pc_diffextrap(
              i, j, k, Dterm, mg, UFS, UFS + NUM_SPECIES,
              AMREX_D_DECL(lx, ly, lz), AMREX_D_DECL(hx, hy, hz), dlo, dhi);
            pc_diffextrap(
              i, j, k, Dterm, mg, UEDEN, UEDEN + 1, AMREX_D_DECL(lx, ly, lz),
              AMREX_D_DECL(hx, hy, hz), dlo, dhi);
          });
      }

      // EB redistribution
      amrex::FArrayBox dm_as_fine(
        amrex::Box::TheUnitBox(), MOLSrcTerm.nComp(), amrex::The_Async_Arena());
      if (eb_in_domain && (typ != amrex::FabType::regular)) {
        AMREX_D_TERM(
          auto apx = areafrac[0]->const_array(mfi);
          , auto apy = areafrac[1]->const_array(mfi);
          , auto apz = areafrac[2]->const_array(mfi););
        AMREX_D_TERM(
          auto fcx = facecent[0]->const_array(mfi);
          , auto fcy = facecent[1]->const_array(mfi);
          , auto fcz = facecent[2]->const_array(mfi););
        auto ccc = fact.getCentroid().const_array(mfi);

        amrex::FArrayBox tmpfab(
          Dfab.box(), S.nComp(), amrex::The_Async_Arena());
        if (redistribution_type == "FluxRedist") {
          tmpfab.setVal<amrex::RunOn::Device>(1.0, tmpfab.box());
        }
        amrex::Array4<amrex::Real> scratch = tmpfab.array();

        amrex::FArrayBox Dterm_tmpfab(
          Dfab.box(), S.nComp(), amrex::The_Async_Arena());
        amrex::Array4<amrex::Real> Dterm_tmp = Dterm_tmpfab.array();
        copy_array4(Dfab.box(), NVAR, Dterm, Dterm_tmp);

        const amrex::StateDescriptor* desc = state[State_Type].descriptor();
        const auto& bcs = desc->getBCs();
        amrex::Gpu::AsyncVector<amrex::BCRec> d_bcs(desc->nComp());
        amrex::Gpu::copy(
          amrex::Gpu::hostToDevice, bcs.begin(), bcs.end(), d_bcs.begin());

        amrex::EBFluxRegister* fr_as_crse =
          (do_reflux && (level < parent->finestLevel()))
            ? &getFluxReg(level + 1)
            : nullptr;
        amrex::EBFluxRegister* fr_as_fine =
          (do_reflux && (level > 0)) ? &getFluxReg(level) : nullptr;

        const int as_crse = static_cast<int>(fr_as_crse != nullptr);
        const int as_fine = static_cast<int>(fr_as_fine != nullptr);

        amrex::FArrayBox fab_drho_as_crse(
          amrex::Box::TheUnitBox(), MOLSrcTerm.nComp(),
          amrex::The_Async_Arena());
        amrex::IArrayBox fab_rrflag_as_crse(
          amrex::Box::TheUnitBox(), 1, amrex::The_Async_Arena());

        auto* drho_as_crse = (fr_as_crse != nullptr)
                               ? fr_as_crse->getCrseData(mfi)
                               : &fab_drho_as_crse;
        const auto* rrflag_as_crse = (fr_as_crse != nullptr)
                                       ? fr_as_crse->getCrseFlag(mfi)
                                       : &fab_rrflag_as_crse;

        if (fr_as_fine != nullptr) {
          const amrex::Box dbox1 = geom.growPeriodicDomain(1);
          const amrex::Box bx_for_dm(amrex::grow(vbox, 1) & dbox1);
          dm_as_fine.resize(bx_for_dm, MOLSrcTerm.nComp());
          dm_as_fine.setVal<amrex::RunOn::Device>(0.0);
        }

        const bool use_wts_in_divnc = false;

        const int level_mask_not_covered = constants::level_mask_notcovered();

        {
          BL_PROFILE("ApplyMLRedistribution()");
          const amrex::Real fac_for_redist = (do_mol) ? 0.5 : 1.0;
          ApplyMLRedistribution(
            vbox, S.nComp(), Dterm, Dterm_tmp, S.const_array(mfi), scratch,
            flag_arr, AMREX_D_DECL(apx, apy, apz), vfrac.const_array(mfi),
            AMREX_D_DECL(fcx, fcy, fcz), ccc, d_bcs.dataPtr(), geom, dt,
            redistribution_type, as_crse, drho_as_crse->array(),
            rrflag_as_crse->array(), as_fine, dm_as_fine.array(),
            level_mask.const_array(mfi), level_mask_not_covered, fac_for_redist,
            use_wts_in_divnc, 0, eb_srd_max_order);
        }

        pc_post_eb_redistribution(
          vbox, dt, eb_clean_massfrac, eb_clean_massfrac_threshold,
          S.const_array(mfi), typ, flag_arr, scratch, Dterm);
      }

      // Refluxing
      if (do_reflux && reflux_factor != 0) {
        if (typ == amrex::FabType::singlevalued) {
          for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
            const auto& ap = areafrac[dir]->const_array(mfi);
            amrex::ParallelFor(
              eboxes[dir], NVAR,
              [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                if (ap(i, j, k) > 0.0) {
                  flx[dir](i, j, k, n) /= ap(i, j, k);
                }
              });
          }
        }

        update_flux_registers(
          reflux_factor * dt, mfi, typ,
          {AMREX_D_DECL(&flux_ec[0], &flux_ec[1], &flux_ec[2])}, dm_as_fine);
      }

      copy_array4(vbox, NVAR, Dterm, MOLSrc);

      if (do_mol_load_balance && (cost != nullptr)) {
        amrex::Gpu::streamSynchronize();
        wt = (amrex::ParallelDescriptor::second() - wt) / vbox.d_numPts();
        (*cost)[mfi].plus<amrex::RunOn::Device>(wt, vbox);
      }
    }
  }

#ifdef PELEC_MULTICOMPONENT_DIFFUSION
  // The bound is read only by estTimeStep under diffuse_spec.  When no
  // coefficients were evaluated, leave it at its previous value rather than
  // recording a zero.
  if (use_multicomponent_diffusion && do_diffuse) {
    amrex::ParallelDescriptor::ReduceRealMax(mc_dmax_local);
    mc_specdif_dmax = mc_dmax_local;
  }
#else
  amrex::ignore_unused(mc_dmax_local);
#endif
}
