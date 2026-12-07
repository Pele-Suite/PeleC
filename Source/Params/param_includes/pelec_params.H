
// This file is automatically created by parse_pelec_params.py.  To update
// or add runtime parameters, please edit _cpp_parameters and then run
// mk_params.sh

static inline int state_interp_order = 1;
static inline int lin_limit_state_interp = 1;
static inline int state_nghost = 0;
static inline bool do_reflux = true;
static inline bool do_avg_down = true;
static inline std::string init_pltfile;
static inline amrex::Real init_pltfile_massfrac_tol = 1e-8;
static inline int init_pltfile_coarse_levels = 0;
static inline bool dump_old = false;
static inline amrex::Real difmag = 0.1;
static inline amrex::Real small_pres = 1.e-200;
static inline bool do_hydro = true;
static inline bool do_mol = false;
static inline bool use_hybrid_weno = false;
static inline int weno_scheme = 1;
static inline bool bc_nscbc = false;
static inline amrex::Real bc_nscbc_sigma = 0.25;
static inline amrex::Real bc_nscbc_relax_u = 2.0;
static inline amrex::Real bc_nscbc_relax_t = 0.2;
static inline amrex::Real bc_nscbc_beta = 1.0;
static inline amrex::Real bc_nscbc_beta_s = 1.0;
static inline int bc_nscbc_order = 2;
static inline bool bc_nscbc_pin_farfield = false;
static inline bool bc_nscbc_extrap_temperature = false;
static inline bool bc_nscbc_extrap_material = false;
static inline bool bc_nscbc_backflow_material = false;
static inline bool add_ext_src = false;
static inline amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> external_forcing = {
  0.0};
static inline bool add_forcing_src = false;
static inline amrex::Real forcing_u0 = 0.0;
static inline amrex::Real forcing_v0 = 0.0;
static inline amrex::Real forcing_w0 = 0.0;
static inline amrex::Real forcing_force = 0.0;
static inline int ppm_type = 0;
static inline bool ppm_trace_sources = false;
static inline int plm_iorder = 4;
static inline int mol_iorder = 2;
static inline bool use_laxf_flux = false;
static inline bool use_flattening = true;
static inline bool dual_energy_update_E_from_e = true;
static inline amrex::Real dual_energy_eta2 = 1.0e-4;
static inline bool allow_negative_energy = true;
static inline bool allow_small_energy = true;
static inline std::string xl_ext_bc_type;
static inline std::string xr_ext_bc_type;
static inline std::string yl_ext_bc_type;
static inline std::string yr_ext_bc_type;
static inline std::string zl_ext_bc_type;
static inline std::string zr_ext_bc_type;
static inline bool do_rf = false;
static inline amrex::Real rf_omega = 0.0;
static inline int rf_axis = 0;
static inline amrex::Real rf_axis_x = 0.0;
static inline amrex::Real rf_axis_y = 0.0;
static inline amrex::Real rf_axis_z = 0.0;
static inline amrex::Real rf_rad = 0.0;
static inline bool diffuse_temp = false;
static inline bool diffuse_enth = false;
static inline bool diffuse_spec = false;
static inline bool diffuse_vel = false;
static inline bool transport_harmonic_mean = true;
static inline bool use_multicomponent_diffusion = false;
static inline bool use_soret = false;
static inline bool use_dufour = false;
static inline bool do_isothermal_walls = false;
static inline amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>
  domlo_isothermal_temp = {-1.0};
static inline amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>
  domhi_isothermal_temp = {-1.0};
static inline bool do_les = false;
static inline bool use_explicit_filter = false;
static inline amrex::Real Cs = 0.0;
static inline amrex::Real Cw = 0.0;
static inline amrex::Real CI = 0.0;
static inline amrex::Real PrT = 1.0;
static inline amrex::Real eb_boundary_T = 1.0;
static inline bool eb_isothermal = true;
static inline bool eb_noslip = true;
static inline std::string redistribution_type = "StateRedist";
static inline bool eb_clean_massfrac = true;
static inline amrex::Real eb_clean_massfrac_threshold = 0.0;
static inline int eb_srd_max_order = 0;
static inline int eb_weights_type = 2;
static inline bool eb_zero_body_state = false;
static inline bool eb_problem_state = false;
static inline bool do_mms = false;
static inline std::string masa_solution_name = "ad_cns_3d_les";
static inline amrex::Real fixed_dt = -1.0;
static inline amrex::Real initial_dt = -1.0;
static inline amrex::Real dt_cutoff = 0.0;
static inline amrex::Real max_dt = 1.e200;
static inline amrex::Real cfl = 0.8;
static inline amrex::Real init_shrink = 1.0;
static inline amrex::Real change_max = 1.1;
static inline int sdc_iters = 1;
static inline int mol_iters = 1;
static inline bool do_react = false;
static inline std::string chem_integrator = "ReactorNull";
static inline bool bndry_func_thread_safe = true;
#ifdef AMREX_DEBUG
static inline bool print_energy_diagnostics = true;
#else
static inline bool print_energy_diagnostics = false;
#endif
static inline int sum_interval = -1;
static inline bool track_extrema = true;
static inline std::string extrema_spec_name;
static inline amrex::Real sum_per = -1.0e0;
static inline bool hard_cfl_limit = true;
static inline std::string job_name;
static inline std::string flame_trac_name;
static inline std::string fuel_name;
