!ifx hypic.f90 fun_b0.f90 fun_record_display.f90 fun_grid.f90 fun_ini.f90 fun_antenna_irf.f90 fun_particles.f90 fun_mcc.f90 fun_fdfd.f90 -qmkl -o zcal.x


module hypic_formats
    implicit none
contains
    function hypic_runtime_format(repetitions,descriptor) result(format_string)
        integer,intent(in) :: repetitions
        character(len=*),intent(in) :: descriptor
        character(len=128) :: format_string
        character(len=32) :: count
        write(count,'(i0)')repetitions
        format_string='('//trim(count)//descriptor//')'
    end function
end module hypic_formats

module types
    Type sparse
        Integer :: nzmax
        Integer :: n
        Integer,allocatable :: row(:)
        Integer,allocatable :: col(:)
        real*8,allocatable :: val(:)
    end Type sparse
    Type sparse_complex
        Integer :: nzmax
        Integer :: n
        Integer,allocatable :: row(:)
        Integer,allocatable :: col(:)
        Complex*16,allocatable :: val(:)
    end Type sparse_complex
end module types

module the_whole_varibles
    use types
    INTEGER*4 ::np_max
    ! real*8,parameter :: frequency=600e3 !@namelist
    real*8 :: frequency
    ! real*8,parameter :: trf=1/frequency; !@namelist indirect
    real*8 :: trf
    real*8,parameter :: frequency2=20e6

    real*8,parameter:: qe0=1.6022e-19,mp=1.6726231D-27;
    ! real*8,parameter:: mass_number   =40.0; !@namelist
    real*8 :: mass_number
    real*8,parameter:: charger_number=1.0;
    ! real*8,parameter:: mi=mass_number*mp !@namelist indirect
    real*8 :: mi
    real*8,parameter:: qi=charger_number*qe0
    ! real*8,parameter:: mass_q_i_05=0.5*mi/qi !@namelist indirect
    real*8 :: mass_q_i_05
    ! real*8,parameter:: q_mass_i=qi/mi !@namelist indirect
    real*8 :: q_mass_i
    INTEGER,allocatable :: np(:)
    INTEGER :: i_s


    !---------------constants---------------------!
    real*8,parameter::c=3e8,me=9.1e-31, qe_abs=qe0,qe=-qe_abs,  pi = 3.1415926,kB=1.3806505e-23;
    real*8,parameter:: epson0=8.8542e-12 ,mu0=pi*(4e-7),cm3=1e6
    real*8,parameter:: q_mass_e=qe/me,mass_q_e_05=0.5*me/qe_abs;
    real*8,parameter::sig_en=15e-20,sig_in=1e-18;
    complex*16,parameter::i=(0.0D0,1.0D0)
    !ln_A0 Coulomb logarithm;
    real*8,parameter::ln_A0=15.;
    real*8,parameter::qe_4=qe_abs**4,ep_2=epson0**2
    real*8,parameter::coeff_Te_1=(qe_abs**4*ln_A0)/(8.*sqrt(2.)*pi*ep_2*sqrt(me)), coeff_Te_4=sqrt(8.*qe_abs/(pi*me))
    real*8 :: coeff_Te_2, coeff_Te_3

    !maxwell_FDFD
    integer*4::maxwellcount=0
    type(sparse_complex) :: A_helicon
    real*8  :: dt_run_fdfd,time_call_fdfd=0.
    integer :: i3,ith,m,m_start,m_end,m_delta,iswitch_antenna_type,switch_z_boundary
    Integer :: switch_source_type,switch_plasma_vacuum_boundary,switch_divE
    Integer :: switch_boundary_half_variables,switch_r_0_boundary
    integer :: fdfdConservativeInterface=0
    ! Diagnostic branch: 0 preserves main; 1 removes only Region 9 div row;
    ! 2 uses curl-curl on Region 9; 3 also uses curl-curl in ordinary vacuum.
    integer :: region9AuditVariant=0
    integer :: region9CutCellInterface=0
    integer :: region9CellAxisConsistent=0
    Integer :: Region,jieshu,iswitch_output_Region,nzmax_pt=0
    Integer, allocatable :: FindRegion(:,:)
    Integer(kind=8) :: count1,count2,count0,count,count_rate,count_max
    real*8 :: om,omc2,ds,time_Maxwell,ptotal,ptotal_inside,ptotal_boundary,ptotal_applied,Res_p,m_real
    real*8 :: fdfd_relative_residual_max=0.0d0
    real*8 :: fdfd_axis_regularity_relative_error=0.0d0
    real*8 :: fdfd_species_tensor_relative_error=0.0d0
    real*8 :: ptotal_species(1:2)=0.0d0
    real*8 :: ptotal_species_applied(1:2)=0.0d0
    real*8 :: ptotal_species_positive(1:2)=0.0d0
    real*8 :: ptotal_species_negative(1:2)=0.0d0
    real*8 :: ptotal_unattributed_material=0.0d0, fdfd_current_peak=0.0d0
    real*8 :: fdfd_ion_min_dissipative_eigenvalue=0.0d0
    real*8 :: fdfd_ion_min_r=0.0d0, fdfd_ion_min_z=0.0d0
    real*8 :: fdfd_ion_min_zeta(1:3)=0.0d0
    real*8 :: fdfd_ion_min_t_parallel=0.0d0, fdfd_ion_min_t_perp=0.0d0
    real*8 :: fdfd_ion_min_v_parallel=0.0d0, fdfd_ion_min_n_depo=0.0d0
    real*8 :: closure_min_effective_particles=0.0d0
    real*8 :: fdfd_ion_min_density=0.0d0, fdfd_ion_min_b=0.0d0
    integer*4 :: fdfd_ion_min_ir=0, fdfd_ion_min_iz=0
    integer(kind=8) :: fdfd_duplicate_coo_count_max=0_8
    real*8, external :: DBesselJZero
    real*8, allocatable :: ni(:,:),b0_DC(:,:,:),te_in_FDFD(:,:)
    real*8, allocatable ::fvm(:,:),ptotm(:,:,:),power_depo_rthz(:,:,:),th(:),ptotal_m(:),max_eth(:)
    ! Unit-peak-current antenna source L2 norm for each solved Fourier mode.
    ! Index 1 is the vector total; indices 2:4 are r, theta, and z.
    real*8, allocatable :: antenna_source_norm_m(:,:)
    real*8, allocatable :: power_depo_species_m(:,:,:,:)
    complex*16:: im,imp,iom,m_max
    complex*16, allocatable ::eq_b(:),eq_xlast(:,:),ja_m_nor(:,:,:), ja_record(:,:,:,:),ja_AC(:,:,:,:)
    complex*16, allocatable :: e_m(:,:,:),e_record(:,:,:,:),e_AC(:,:,:,:),e_int(:,:,:)
    complex*16, allocatable :: jp_m(:,:,:), jp_record(:,:,:,:),jp_AC(:,:,:,:)
    complex*16, allocatable :: b_m(:,:,:), b_record(:,:,:,:),b_AC(:,:,:,:)
    complex*16, allocatable ::ep(:,:,:),si(:,:,:,:),power_depo_2D(:,:), Xkz_e(:,:,:)
    complex*16, allocatable :: si_species(:,:,:,:,:)
    Complex*16, allocatable :: e_output(:,:,:,:),Erf6(:,:,:)

    !initial
    integer:: iswitch_display,i_switch_B0,iswitch_dielectric,i_switch_power_mode,i_switch_MHD_Te,use_file_defined_density
    ! 0: open-flow VASIMR source with variable active-particle count.
    ! 1: closed magnetic-mirror population used by the original HYPIC model;
    !    every lost macroparticle is replaced in place from the volumetric
    !    Gaussian source and n_active remains exactly np_max.
    integer*4 :: iswitch_mirror_mode=0
    ! Background-field scan semantics.  Mode 1 preserves the historical
    ! behaviour (scale an imported/coil field to place the requested cold
    ! resonance on the nearest grid node).  Mode 0 keeps one physical field
    ! fixed while frequency changes.  The static factor is frequency
    ! independent and lets a fixed-B scan use the exact legacy 2 MHz field.
    integer*4 :: b0_scaling_mode=1
    integer:: export_real_B0
    ! This switch controls collisions only in the cold-electron part of
    ! iswitch_dielectric=3.  Cold models 1/2 retain their legacy collisional
    ! response, while the kinetic-electron model 4 remains collisionless.
    integer :: iswitch_fdfd_electron_collisions = 0
    integer :: iswitch_v_closure_type
    integer*4 :: refine_T_before_diel_type=0
    real*8 :: anisotropy_limit=9.0d0
    integer :: k_closure_type = 1
    real*8 :: bz_max,ti_ini,te_ini,pn,B0_correction_factor,B_resonance,t_power_on,nn,max_density_set,ni_ave_ratio
    real*8 :: b0_static_scale_factor=1.0d0,b0_auto_scale_factor=1.0d0
    real*8 :: b0_total_scale_factor=1.0d0,b0_lock_grid_z=0.0d0
    real*8 :: b0_lock_B_static_pre_axis=0.0d0,b0_lock_B_post_axis=0.0d0
    real*8 :: b0_nearest_root_requested=0.0d0,b0_nearest_root_antenna=0.0d0
    integer*4 :: b0_resonance_root_count=0,b0_resonance_active_root_count=0
    integer*4 :: b0_resonant_interval_count=0
    real*8 :: power,i_now,power_Joule,resistance,irf_set,irf2_set,t_power_end,Te_set,k_constant=20.0d0
    real*8 :: power_control_measured_rf_power=0.0d0
    real*8 :: power_control_effective_rf_power=0.0d0
    real*8 :: power_control_load_resistance=0.0d0
    real*8 :: power_control_requested_current=0.0d0
    real*8 :: power_control_estimated_total_power=0.0d0
    integer(kind=8) :: power_control_update_count=0_8
    ! 0: legacy Gaussian. 1: scaled weakly hollow mapped inlet (SI radii).
    integer :: inlet_shape=0
    real*8 :: inlet_scale=1d0
    real*8 :: width_ne_r,width_ne_z,z_inject_cener ,r_inject_cener,width_ne_source_r,width_ne_source_z
    real*8 :: z_inject_plane=huge(1.0d0)
    ! One-based grid node that represents the PIC inlet.  The physical PIC
    ! domain is z(iz_inject_plane:nz), with the source plane included.
    integer*4 :: iz_inject_plane=1, pic_initial_beam_fill=0
    real*8 :: pic_axial_length=0.0d0

    !!antenna and grid
    integer,parameter :: ns=3,nth=200,n3=3
    integer :: iswitch_RF_magnetic_field=0
    complex*16, allocatable :: b_output(:,:,:,:)
    integer iswitch_RF2
    integer::nr,nz,n_vac,nra,nza,i_vac,nz6
    integer*4 :: nzx2,nrd,nzs,nzd,nrp,nrp_source,nrp_max,itp,ir,iz,ierror
    integer:: Nrz_shield_region1(1:4),Nrz_shield_region2(1:4)
    integer, allocatable :: nr_met(:),nz_met(:),nr_vac(:),nz_vac(:)
    integer, allocatable::i_plasma_region(:,:),nr_wall(:)
    logical, allocatable :: plasma_active_mask(:,:)
    integer*4 :: iswitch_baffle=0, iswitch_zBaffle=0, iswitch_cancel_Erf_before_peak=0
    integer*4 :: iswitch_particle_baffle=0
    integer*4 :: iswitch_wall_expansion=0
    integer*4 :: iswitch_electrostatic_field=1, iswitch_cancel_Es_before_peak=0
    integer*4 :: iswitch_rf_solver=1, iswitch_online_diagnostics=1
    ! RF field algorithm selector.  Keep this separate from
    ! iswitch_rf_solver, which is the historical on/off switch used by the
    ! particle/RF coupling schedule.
    !   0: legacy FDFD field solve (default, backward compatible)
    !   1: QuanBO-CYL local-PDE full-wave solve
    integer*4 :: solverType=0
    ! QuanBO-CYL is released in validated physics levels.  Level 0 is the
    ! cold-plasma cylindrical Maxwell reference; higher levels are admitted
    ! only after their own causality/passivity gates are implemented.
    integer*4 :: quanboPhysicsLevel=0, quanboIonSck2=0
    ! 1 permits explicitly requested extrapolation outside the certified
    ! detuning and kappa boxes.  It never disables fit/passivity/pole or
    ! linear-solve audits, and every extrapolated solve is marked in health.
    integer*4 :: quanboFullAccess=0
    ! 0 uses the configured axial boundary; switch_z_boundary=1 is PEC.
    ! 1 extends Maxwell and every kinetic auxiliary PDE into one common
    !   complex-coordinate perfectly matched layer at both axial ends.
    integer*4 :: quanboOpenBoundary=0
    ! Axial PML controls.  quanboPmlCells is an upper grid-cell count while
    ! quanboPmlMaxThickness keeps the layer's physical thickness invariant
    ! under axial grid refinement.  The effective count is configured after
    ! grid_ini and is recorded explicitly in the run schema.
    ! s_z=1+i*strength*xi**order, with xi increasing from zero at the interface
    ! to one at the outer truncation.  No modal wave number enters this map.
    integer*4 :: quanboPmlCells=12,quanboPmlEffectiveCells=0,quanboPmlOrder=3
    real*8 :: quanboPmlMaxThickness=4.0d-2,quanboPmlStrength=6.0d0
    ! Level-1 coefficients are generated offline by fit_quanbo_response.py.
    ! The first kinetic implementation is deliberately restricted to a
    ! uniform, axial, no-flow background so every matrix block can be checked
    ! against the homogeneous Fourier symbol before WKB ordering is enabled.
    character*512 :: quanboFitFile=''
    real*8 :: quanboUniformTolerance=1.0d-6
    ! Level-2 parallel-flow selector.  A value of one preserves the released
    ! zero-flow operator exactly.  A value of zero admits the uniform
    ! iswitch_v_closure_type=1 / vl_in_FDFD closure.  Statistical flow is
    ! deliberately gated until its variable-coefficient ordering is released.
    integer*4 :: quanboAssumeZeroParallelFlow=0
    ! Explicit development-only gate for a uniform-T, zero-flow Level-3
    ! cold-limit regression.  Production paper runs keep the nonuniform PIC
    ! closure requirement unless this selector is deliberately enabled.
    integer*4 :: quanboColdLimitTest=0
    ! 0: keep the released Level-2 E+ kinetic channel only (default).
    ! 1: also replace the cold ion E- circular channel by an independent
    !    auxiliary-field kinetic closure with d_-=1+Omega_i/omega+i*nu/omega.
    integer*4 :: iswitch_kinetic_Eminus=0
    ! 0: retain the cold collisional electron parallel susceptibility.
    ! 1: replace only that parallel channel by a collisional Maxwellian
    !    Landau closure assembled from local second-order auxiliary PDEs.
    integer*4 :: iswitch_electron_landau=0
    character*512 :: quanboElectronLandauFitFile=''
    ! -1: evaluate the physical electron-neutral plus electron-ion rate.
    ! >=0: use this constant nu_e/omega for controlled damping studies.
    real*8 :: quanboElectronCollisionFractionOverride=-1.0d0
    ! 0: automatic (Level 1 direct, Level 2 restarted GMRES); 1: direct
    ! PARDISO reference; 2: restarted block-preconditioned GMRES.
    integer*4 :: quanboLinearSolver=0
    integer*4 :: quanboGmresRestart=40,quanboGmresMaxIterations=400
    real*8 :: quanboGmresTolerance=1.0d-10
    ! A posteriori upper bound on the fraction of kinetic circular-channel
    ! energy above the fitted
    ! kappa band.  This conservative Markov bound makes an undersized response
    ! bank fail closed; a deck may select a stricter value after convergence.
    real*8 :: quanboMaxOutOfBandEnergyFraction=0.6d0
    ! Require Level-2 ion closure moments from PIC before applying RF.  The
    ! moments are reduced to density-volume-weighted global scalars so the
    ! released uniform-coefficient auxiliary-PDE ordering remains unchanged.
    integer*4 :: quanboRequireStatisticalIonClosure=0
    integer*4 :: quanbo_ion_closure_from_statistics=0
    integer(kind=8) :: quanbo_ion_closure_node_count=0_8
    real*8 :: quanbo_ion_closure_parallel_flow=0.0d0
    real*8 :: quanbo_ion_closure_parallel_temperature=1.0d0
    real*8 :: quanbo_ion_closure_statistical_weight=0.0d0
    integer*4 :: quanbo_linear_iterations=0
    real*8 :: quanbo_preconditioned_residual=0.0d0
    real*8 :: quanbo_kappa_rms_max=0.0d0
    real*8 :: quanbo_out_of_band_energy_bound_max=0.0d0
    real*8 :: quanbo_electron_kappa_rms_max=0.0d0
    real*8 :: quanbo_electron_out_of_band_energy_bound_max=0.0d0
    integer*4 :: quanbo_detuning_outside_fit=0,quanbo_kappa_outside_fit=0
    real*8 :: quanbo_actual_detuning_min=0.0d0,quanbo_actual_detuning_max=0.0d0
    integer*4 :: quanbo_fit_schema=0
    integer*4 :: quanbo_fit_state_count=0
    real*8 :: quanbo_fit_detuning=0.0d0,quanbo_fit_kappa_min=0.0d0
    real*8 :: quanbo_fit_kappa_max=0.0d0,quanbo_fit_max_error=0.0d0
    real*8 :: quanbo_fit_passivity_margin=0.0d0
    real*8 :: quanbo_fit_detuning_min=0.0d0,quanbo_fit_detuning_max=0.0d0
    real*8 :: quanbo_fit_collision_fraction=0.0d0
    complex*16 :: quanbo_fit_direct=(0.0d0,0.0d0)
    complex*16, allocatable :: quanbo_fit_pole(:),quanbo_fit_residue(:)
    ! Level-3 paper realization.  The J-pole arrays above are reused as
    ! c_j and b_j respectively; these arrays hold the independent positive
    ! modified-Helmholtz approximation of |K_parallel|.
    integer*4 :: quanbo_paper_helmholtz_count=0
    real*8, allocatable :: quanbo_paper_alpha(:),quanbo_paper_beta(:)
    real*8 :: quanbo_paper_jpole_error=0.0d0
    real*8 :: quanbo_paper_temperature_parallel_min=0.0d0
    real*8 :: quanbo_paper_temperature_parallel_max=0.0d0
    real*8 :: quanbo_paper_temperature_perp_min=0.0d0
    real*8 :: quanbo_paper_temperature_perp_max=0.0d0
    real*8 :: quanbo_paper_flow_min=0.0d0,quanbo_paper_flow_max=0.0d0
    real*8 :: quanbo_paper_anisotropy_min=0.0d0
    real*8 :: quanbo_paper_anisotropy_max=0.0d0
    ! Level-3 axis audit.  The axis is a zero-measure continuum boundary, but
    ! its finite-volume diagnostic node must still use the kinetic E+ limit.
    real*8 :: quanbo_paper_axis_delta_power=0.0d0
    real*8 :: quanbo_paper_axis_total_power=0.0d0
    real*8 :: quanbo_paper_axis_power_min=0.0d0
    real*8 :: quanbo_paper_axis_power_max=0.0d0
    real*8 :: quanbo_paper_axis_auxiliary_peak=0.0d0
    real*8 :: quanbo_paper_axis_auxiliary_regularity_error=0.0d0
    integer*4 :: quanbo_paper_axis_negative_nodes=0
    integer*4 :: quanbo_electron_fit_state_count=0
    real*8 :: quanbo_electron_fit_detuning_min=0.0d0
    real*8 :: quanbo_electron_fit_detuning_max=0.0d0
    real*8 :: quanbo_electron_fit_collision_min=0.0d0
    real*8 :: quanbo_electron_fit_collision_max=0.0d0
    real*8 :: quanbo_electron_fit_kappa_max=0.0d0
    real*8 :: quanbo_electron_fit_max_error=0.0d0
    real*8 :: quanbo_electron_fit_passivity_margin=0.0d0
    complex*16, allocatable :: quanbo_electron_fit_pole(:)
    complex*16, allocatable :: quanbo_electron_fit_residue(:)
    type(sparse_complex) :: A_quanbo
    real*8 :: quanbo_auxiliary_peak=0.0d0,quanbo_delta_current_peak=0.0d0
    integer*4 :: diagnostic_interval_periods=10, power_window_periods=10
    integer*4 :: matching_loading_resolution=10, fdfd_update_periods=10, initial_Irf_type=1
    real*8 :: match_loading_tau=20.0d0, initial_loading_guess=0.0d0
    real*8 :: irf_mean,n_mean=1
    real*8 :: rp,rp_source,rp_max,zp,d2r,d2z
    real*8 :: dr,dz,rs,rd,rl,zs,zd,zl,ra,za,r1,drz,dr22,dz22,dr_2,dz_2
    real*8 :: pic_geometry_volume=0.0d0
    real*8 :: wall_expansion_z=0.0d0, wall_expansion_slope=0.0d0
    real*8 :: wall_expansion_max_radius=0.0d0
    real*8 :: wall_contraction_radius=0.0d0, wall_contraction_z=0.0d0
    real*8 :: zBaffle=-0.08d0, dzBaffle=0.01d0, rBaffle=-1.0d0, zBPeak=0.0d0
    real*8 :: tp1,tp2,tp3
    real*8, allocatable :: r(:),z(:),r2(:)
    real*8, allocatable :: r_vac(:),r_met(:) ,z_vac(:)

    !display and record
    character*10:: time_char(3,2),timefunc_char(3,2)
    integer :: date_time(8,2), timefunc_int(8,2),func_time_count(8,2),i_count=0;
    real*8 :: timefunc_int_real(8,2),time_run
    real*8 :: t=0,dt,td,run_time_0=0,run_time_1
    ! Periodic simulation events are scheduled by integer time-step counts.
    ! Physical time is reconstructed as t=it*dt, so binary floating-point
    ! roundoff cannot delay a one-period event by one full particle step.
    integer*4 :: steps_per_rf_period=1, total_run_steps=0
    integer*4 :: fdfd_interval_steps=1, diagnostic_interval_steps=1
    integer*4 :: power_window_steps=1, performance_interval_steps=1
    integer*4 :: rec_evolution_steps=1, rec_trajectory_steps=1
    integer*4 :: rf_power_on_step=0, rf_power_end_step=0
    Real*8 :: func_time(1:10)=0, time_diff(1:2)=0,fun_te_time(1:10)=0,time_te_diff(1:2)=0
    Real*8 :: tau_E_ave=1e-6,tau_p_ave=1e-6
    integer*4:: n_pic,ip_loss_rec=0 ,ip_loss_for_tau_p=0
    integer:: np_loss_rec
    !real*8:: xv_loss(1:np_loss_rec,1:7)=0.
    real*8,allocatable :: xv_loss(:,:)
    real*8:: t1_taup=0.
    real*8, allocatable :: life_and_ek(:,:)
    integer*4, allocatable :: particle_id(:)
    integer*4, allocatable :: particle_origin(:), mirror_passed(:), mirror_predicted_pass(:)
    ! 0: never observed downstream-going, 1: armed, 2: first pre-diagnostic turn counted.
    integer*4, allocatable :: mirror_turn_state(:)
    integer*4, parameter :: mirror_work_rf_index=1, mirror_work_es_net_index=2
    integer*4, parameter :: mirror_work_es_min_index=3
    integer*4, parameter :: mirror_outcome_crossed=1, mirror_outcome_source_return=2
    integer*4, parameter :: mirror_outcome_wall_before_diag=3
    ! Per physical ion, in eV: cumulative RF work, cumulative Es work, and the
    ! minimum cumulative Es work before the first resolved mirror outcome.
    real*8, allocatable :: mirror_pre_diag_work(:,:)
    integer*4 :: particle_id_counter=0
    real*8, allocatable :: vz_inject(:)
    real*8, allocatable :: x_previous(:,:)
    real*8 :: Ek_total_last_joules=0.0d0, Ek_total_current_joules=0.0d0
    real*8 :: thrust_source=0.0d0, thrust_total=0.0d0
    real*8 :: ISP_global=0.0d0, ISP_plume=0.0d0
    real*8 :: perf_exit_momentum_z=0.0d0, perf_inject_momentum_z=0.0d0
    real*8 :: perf_source_return_momentum_z=0.0d0, perf_wall_momentum_z=0.0d0
    real*8 :: perf_baffle_momentum_z=0.0d0
    real*8 :: perf_source_gain_z=0.0d0
    real*8 :: perf_exit_count=0.0d0, perf_inject_count=0.0d0, perf_t0=0.0d0
    real*8 :: perf_source_return_count=0.0d0, perf_wall_count=0.0d0
    real*8 :: perf_wall_before_expansion_count=0.0d0
    real*8 :: perf_baffle_count=0.0d0, perf_numerical_count=0.0d0
    real*8 :: wall_loss_percent=0.0d0, pre_expansion_wall_fraction_percent=0.0d0
    real*8 :: perf_inject_energy_eV=0.0d0, perf_source_return_energy_eV=0.0d0
    real*8 :: perf_exit_energy_eV=0.0d0, perf_wall_energy_eV=0.0d0
    real*8 :: perf_baffle_energy_eV=0.0d0
    real*8 :: particle_rf_power=0.0d0, particle_es_power=0.0d0, particle_numerical_power=0.0d0
    real*8 :: particle_collision_power=0.0d0
    real*8 :: particle_power_sample_t=0.0d0
    real*8 :: particle_rf_work_tol=0.0d0, particle_es_work_tol=0.0d0, particle_numerical_work_tol=0.0d0
    real*8 :: particle_collision_work_tol=0.0d0
    real*8 :: mirror_B_source=0.0d0, mirror_B_peak=0.0d0, mirror_ratio_axis=1.0d0
    real*8 :: mirror_diagnostic_z=0.0d0
    real*8 :: density_raw_particle_integral=0.0d0, density_particle_integral=0.0d0
    real*8 :: density_floor_added_integral=0.0d0, density_particle_relative_error=0.0d0
    real*8 :: max_abs_Er_near_axis=0.0d0, max_abs_Er_plasma=0.0d0, max_abs_Ez_plasma=0.0d0
    integer(kind=8) :: density_expected_particle_count=0_8
    real*8 :: density_expected_particle_weight=0.0d0
    integer(kind=8) :: diag_injected_cum=0_8, diag_predicted_pass_cum=0_8
    integer(kind=8) :: diag_peak_pass_cum=0_8, diag_source_return_cum=0_8
    integer(kind=8) :: diag_downstream_exit_cum=0_8, diag_wall_upstream_cum=0_8
    integer(kind=8) :: diag_wall_downstream_cum=0_8, diag_baffle_loss_cum=0_8
    ! The injected-only counter participates in the inlet fate closure.  The
    ! all-origin counter independently exposes numerical loss of initial fill.
    integer(kind=8) :: diag_numeric_loss_cum=0_8,diag_numeric_loss_all_cum=0_8
    ! Legacy mixed-failure counters remain allocated for source compatibility,
    ! but are no longer updated or written; use the split terminal counters.
    integer(kind=8) :: diag_pred_pass_actual_pass=0_8, diag_pred_pass_actual_reflect=0_8
    integer(kind=8) :: diag_pred_reflect_actual_pass=0_8, diag_pred_reflect_actual_reflect=0_8
    integer(kind=8) :: diag_turn_before_diag_cum=0_8
    integer(kind=8) :: diag_pred_pass_source_return_cum=0_8
    integer(kind=8) :: diag_pred_reflect_source_return_cum=0_8
    integer(kind=8) :: diag_pred_pass_wall_before_diag_cum=0_8
    integer(kind=8) :: diag_pred_reflect_wall_before_diag_cum=0_8
    ! First index is work component and second index is resolved outcome.
    real*8 :: diag_outcome_work_sum(1:3,1:3)=0.0d0
    ! particle loading, FDFD loading, kinetic energy per active particle,
    ! and active inventory.  An open source/loss system is not steady merely
    ! because its loading happens to be flat while its inventory still drifts.
    real*8 :: loading_stability_data(1:4,1:20)=0.0d0
    real*8 :: loading_cv_percent=0.0d0, loading_s_percent=0.0d0
    real*8 :: loading_cv3_percent=0.0d0, loading_s3_percent=0.0d0
    real*8 :: loading_cv_history(1:20)=0.0d0, loading_s_history(1:20)=0.0d0
    real*8 :: loading_cv3_history(1:20)=0.0d0, loading_s3_history(1:20)=0.0d0
    real*8 :: convergence_start_t=-1.0d0
    real*8 :: convergeGateCV=3.0d0, convergeGateS=3.0d0
    integer*4 :: loading_stability_count=0
    integer*4 :: convergeGateTrf=80
    integer*4 :: simulation_converged=0, convergence_prompt_done=0, convergence_exit_requested=0

    !particles
    integer*4,parameter:: iseed=1234567,nrec_t=42,nrec_p=20,te_update_interval=1000
    integer,parameter::nz_length=120
    integer,allocatable :: ir1_iz1_grid(:,:)
    integer*4::ifig=0
    integer*4::num_inject,it=0,ip,np_e,N_lost_particles
    real*8:: vtp(1:3),dseed=123457.D0, s_drz
    real*8:: coeff1,t_cyclotron,vi_ex,ve_ex,dt_trf,n_macro

    !v: ion velocity; ve: electron velocity; 1:3 -- x y z direction
    !real*8:: x(1:np_max,1:3)
    real*8, allocatable :: x(:,:)
    !real*8:: v(1:np_max,1:3)
    real*8, allocatable :: v(:,:)
    !real*8:: v_e(1:np_max,1:3)
    real*8, allocatable :: v_e(:,:)
    !real*8:: t_np(1:np_max)
    real*8, allocatable :: t_np(:)
    !real*8:: x_to_grid(1:np_max,1:2)
    real*8, allocatable :: x_to_grid(:,:)
    ! Statistical weight relative to the legacy global macro weight n_macro.
    ! A value of one exactly reproduces the historical equal-weight model.
    real*8, allocatable :: particle_weight_ratio(:)

    real*8:: rec_t(nrec_t)=0.,rec_p(nrec_p)=0.,vz0,state_power_on_off=0.
    real*8:: Ek_loss_ave(1:4)=0,power_loss_ave(1:4)=0,Ek_loss_tol(1:4)=0.,num_loss(1:4)=1e-2
    real*8 :: Ek_inject_tol=0.0d0
    real*8, allocatable :: pdf_ne_r(:),pdf_ne_source_r(:),pdf_ne_z(:),pdf_ne_source_z(:),r_particle_inj(:)
    real*8, allocatable :: pdf_ne_r_sample(:),pdf_ne_source_r_sample(:)
    Real*8:: t_rec_evolution,t_rec_trajectory,rz_ant_region(1:4),t_rec_profiles
    real*8, allocatable :: density_2D(:,:),Es_2D(:,:,:),Ek_ion_2D(:,:),Ek_ion_2D_r(:,:)
    real*8, allocatable :: te_2D(:,:),te_mhd(:,:),u_mhd(:,:,:),Q_ie(:,:),u_pic(:,:,:)
    complex*16::expt,expt2

    !fun_Te
    integer nrun
    real*8 ::Da_perp,Da,mue_i_brz,coeff_1_br2,coeff_1_bz2,coeff_1_mue2_br2
    real*8 ::coeff_1_mue2_bz2,coeff_1_mue2_b2,de

    !mcc
    INTEGER*2::iswitch_mcc
    Real*8:: s_tab(1:22),a_tab(1:22)
    Real*8:: ln_A=10.9,dt_mcc(1:4),time_to_run_mcc(1:4)=0.,dt_over_dt_mcc(1:4)=1e-2,ne_mcc,mu_ab,sab_part
    Real*8:: density_ave,te_ave,ti_ave,Ek_i_ave,Ek_e_ave,tau_ii,tau_ie,tau_ee,tau_ei
    Real*8:: Ek_i_ave_ini,Ek_e_ave_ini,absorbed_power=0.0d0,Ek_total_initial_joules=0.0d0,Ek_loss_cumulative=0.0d0

    ! change
    integer*4 :: iswitch_analytic_profile
    integer*4 :: iswitch_T_closure_type
    real*8, allocatable :: ni_read(:,:),ni_in_FDFD(:,:)
    real*8, allocatable :: kap_ll_read_raw(:,:)
    complex*16, allocatable :: kap_ll_read(:,:)
    real*8 :: till_uni
    real*8 :: tipp_uni
    real*8 :: tell_uni
    real*8 :: t2pp_uni
    real*8 :: TminLim
    ! change

    character(len=256) :: nmlfile
    character(len=256) :: outputDir
    character(len=256) :: b0Dir
    character(len=256) :: kapDir
    character(len=256) :: plasmaLoadDir

    ! Immutable release/case identity supplied by run.bat after it validates
    ! the tagged build manifest and hashes the executable and input NML.
    character(len=32)  :: build_version=''
    character(len=40)  :: build_tag=''
    character(len=64)  :: build_commit=''
    character(len=64)  :: build_exe_sha256=''
    character(len=64)  :: build_manifest_sha256=''
    character(len=32)  :: build_type=''
    character(len=64)  :: run_case_name=''
    character(len=64)  :: run_nml_sha256=''
    character(len=64)  :: b0_resource_sha256=''
    character(len=64)  :: kap_resource_sha256=''
    character(len=64)  :: plasma_load_resource_sha256=''
    character(len=64)  :: quanbo_fit_resource_sha256=''
    character(len=64)  :: quanbo_electron_fit_resource_sha256=''
    character(len=64)  :: dev_fdfd_density_snapshot_sha256=''
    character(len=64)  :: dev_fdfd_temperature_snapshot_sha256=''
    character(len=64)  :: dev_fdfd_velocity_snapshot_sha256=''

    integer*4 :: mTruncation

    integer :: iswitch_specific_mode
    integer :: m_specific

    real*8 :: vl_in_FDFD, alpha_v
    real*8 :: density_floor_fraction=1.0d-4

    integer*4 :: iswitch_log
    integer*4 :: iswitch_play_trajectory

    integer*4 :: dev_Only4CalMag

    integer*4 :: runHowManyPeriods
    integer*4 :: runRFonWhichPeriod

    real*8 :: Mig
    real*8 :: deltaN_real, inlet_flux_speed, injection_particle_carry=0.0d0
    real*8 :: source_effective_area=0.0d0, source_area_manual_ratio=1.0d0
    integer*4 :: deltaNtype
    integer*4 :: deltaN
    integer*4 :: CrCzType
    real*8 :: Cr_guess,Cz_guess,Cr,Cz
    real*8 :: n0_set
    ! Analytic inlet/FDFD guard density.  Keep the historical 1e17 m^-3
    ! default when old NML files omit the new injectionConfig field.
    real*8 :: inlet_background_density=1.0d17
    real*8 :: ntar_set
    ! Hara et al. PSST 2023 radial variable-weight importance sampling.
    ! w/W0=(1-alpha)r/R+alpha.  Mode 0 is the legacy equal-weight path.
    integer*4 :: radial_weighting_mode=0
    real*8 :: radial_weighting_alpha=1.0d0
    real*8 :: radial_weighting_radius=0.0d0
    real*8 :: radial_weighting_initial_multiplier=1.0d0
    real*8 :: radial_weighting_source_multiplier=1.0d0

    integer*4 :: n_active
    integer*4 :: n_capacity

    integer*4 :: rec_xv_loss
    integer*4 :: rec_plasma
    integer*4 :: rec_rf_field
    integer*4 :: rec_Ek_ave_z
    integer*4 :: rec_ions_rz
    integer*4 :: rec_density_Es_2D
    integer*4 :: rec_Erf_all_m
    integer*4 :: rec_dielectric_stat
    integer*4 :: rec_deposition
    integer :: rec_pic_rf_spatial=0


    !integer*4 :: recDensity
    !integer*4 :: recDeposition
    !integer*4 :: recTemperature
    !integer*4 :: recRFfield
    !integer*4 :: recEs
    !integer*4 :: recParticleEBF
    !integer*4 :: recEkDensity_PeriodAveraged
    !integer*4 :: recIons
    !integer*4 :: recDensityEs2D
    !integer*4 :: recErf

    integer*4 :: dev_Only4CalE
    integer*4 :: dev_fdfd_moment_override
    character(len=256) :: dev_fdfd_density_snapshot
    character(len=256) :: dev_fdfd_temperature_snapshot
    character(len=256) :: dev_rf_jz_snapshot=''
    character(len=256) :: dev_fdfd_velocity_snapshot
    integer*4 :: dev_only_replay
    integer*4 :: iswitch_frozen_field
    integer*4 :: replay_max_particles,replay_record_stride
    character(len=256) :: replayFieldDir
    character(len=256) :: replayTrajectoryDir

    integer*4 :: iswitch_vacum_dielectric_type
    
    real*8,allocatable :: nu_depo(:,:,:), u2_depo(:,:,:), t_depo(:,:,:), n_depo(:,:), n_eff_depo(:,:), vl_closure_prev(:,:)
    real*8,allocatable :: nu_depo_in_FDFD(:,:,:), t_in_dielectric(:,:,:)
    integer(kind=8) :: fdfd_refined_temperature_node_count=0_8
    real*8 :: fdfd_max_raw_ion_anisotropy=0.0d0
    ! The RF background is separate from the PIC accumulators and source state.
    integer :: quanboPicColdControl=0
    logical :: rf_pic_coupling=.false.
    integer :: rf_pic_samples=0, rf_pic_level=-1
    integer, parameter :: rf_n=1, rf_u=2, rf_tpar=3, rf_tperp=4, rf_te=5
    real*8, allocatable :: rf_pic_background(:,:,:), rf_pic_density_sum(:,:), rf_pic_te_sum(:,:)
    real*8 :: rf_pic_interval_work=0d0
    logical :: rf_pic_spatial_active=.false.
    real*8, allocatable :: rf_pic_spatial_work(:,:,:)
    integer :: rf_pic_interval_steps=0, rf_pic_work_first_step=0, rf_pic_work_last_step=0

    integer*4 :: statistic_trigger=0, statistic_acc_number=0, statistic_ready=0

    real*8 :: Ti_inj_perp, Ti_inj_para
    real*8 :: vi_ex_inj_perp, vi_ex_inj_para

    logical :: rf_material_vacuum_probe=.false.
contains

    pure real*8 function mapped_shape_mm(u)
        real*8, intent(in) :: u
        real*8 :: tail
        ! Beyond 100 mm at reference scale both components are below double precision range.
        mapped_shape_mm=0d0
        if(u>=100d0)return
        tail=exp(-11.46d0*((u/11.555d0)**2-1d0))
        mapped_shape_mm=(1d0-0.0538d0*exp(-(u/3.254d0)**2))* &
            (0.308d0*tail/(1d0+tail)+0.692d0*exp(-(u/15.823d0)**4.309d0))
    end function

    pure real*8 function inlet_profile(radius)
        real*8,intent(in)::radius
        if(inlet_shape==1)then
            inlet_profile=mapped_shape_mm(1000d0*abs(radius)/inlet_scale)/mapped_shape_mm(5.1d0)
        else
            inlet_profile=exp(-(radius-r_inject_cener)**2/(2*width_ne_r**2))
        endif
    end function

    pure real*8 function paper_ion_temperature(rr,zz,comp)
        integer,intent(in) :: rr,zz,comp
        if(rf_pic_coupling)then
            paper_ion_temperature=rf_pic_background(rr,zz,rf_tpar+comp-1)
        else
            paper_ion_temperature=t_depo(rr,zz,comp)
        endif
    end function

    pure real*8 function paper_ion_flow(rr,zz)
        integer,intent(in) :: rr,zz
        if(rf_pic_coupling)then
            paper_ion_flow=rf_pic_background(rr,zz,rf_u)
        else
            paper_ion_flow=vl_closure_prev(rr,zz)
        endif
    end function

    function rf_solve_file_label(mode) result(label)
        integer,intent(in) :: mode
        character(32) :: label
        if(rf_pic_coupling)then
            write(label,'(i0,a,i6.6)')mode,'_solve',maxwellcount+1
        else
            write(label,'(i0)')mode
        endif
    end function

    pure logical function scheduled_fraction_event(step,total_steps,event_count)
        implicit none
        integer(kind=8), intent(in) :: step,total_steps,event_count

        scheduled_fraction_event=.false.
        if(step<1 .or. step>total_steps .or. total_steps<1 .or. event_count<1)return
        scheduled_fraction_event=(step*event_count)/total_steps &
            > ((step-1_8)*event_count)/total_steps
    end function scheduled_fraction_event

    pure real*8 function wall_radius(z_query)
        implicit none
        real*8, intent(in) :: z_query

        wall_radius=rp_source
        if(iswitch_wall_expansion==1 .and. z_query>wall_expansion_z)then
            wall_radius=min(wall_expansion_max_radius, &
                rp_source+wall_expansion_slope*(z_query-wall_expansion_z))
        elseif(iswitch_wall_expansion==2)then
            if(z_query>=wall_expansion_z)then
                wall_radius=rp_max
            elseif(n_vac==3.and.z_query>=wall_contraction_z)then
                wall_radius=r_vac(2)
            endif
        endif
    end function wall_radius

    pure logical function particle_inside_wall(x_query,y_query,z_query)
        implicit none
        real*8, intent(in) :: x_query,y_query,z_query

        particle_inside_wall=sqrt(x_query*x_query+y_query*y_query)<wall_radius(z_query)
    end function particle_inside_wall

    pure logical function rf_cell_material_active()
        ! v6.1.34: integrate the complete cold tensor with the same
        ! primal-cell H(curl) reconstruction for assembly and RF work.
        ! Keep archived step/PML selectors on their documented paths.
        rf_cell_material_active=region9AuditVariant==7.and. &
            (iswitch_wall_expansion==0.or.(iswitch_wall_expansion==2.and.region9CellAxisConsistent==1)) &
            .and.quanboOpenBoundary==0.and.region9CutCellInterface==0
    end function rf_cell_material_active

    pure logical function rf_axisymmetric_cell_active(mode)
        integer,intent(in)::mode
        rf_axisymmetric_cell_active=mode==0.and.region9CellAxisConsistent==1.and.rf_cell_material_active()
    end function

    pure logical function rf_regular_pole_active()
        ! Regular |m|=1 first-cell space: Er=a(z), Etheta=i*m*a(z),
        ! Ez=r*b(z). Both axis and r=dr theta traces share a(z).
        ! Apply this one congruent projection to curl, material and kinetic C.
        rf_regular_pole_active=rf_cell_material_active().and.abs(m)==1
    end function

    pure logical function rf_higher_odd(mode)
        integer,intent(in)::mode
        rf_higher_odd=abs(mode)>1.and.abs(mode)<=9.and.mod(abs(mode),2)==1.and. &
            iswitch_specific_mode==2.and.any(iswitch_antenna_type==[11,12]).and.rf_cell_material_active()
    end function
    pure logical function rf_split_ion_plus_active()
        ! One channel, one discrete C: cold and kinetic E+ share node work.
        rf_split_ion_plus_active=(rf_regular_pole_active().or.rf_axisymmetric_cell_active(m).or.rf_higher_odd(m)).and. &
            (quanboPhysicsLevel==0.or.quanboPhysicsLevel==3).and..not.rf_material_vacuum_probe
    end function

    pure logical function rf_weak_eplus_active()
        rf_weak_eplus_active=rf_split_ion_plus_active()
    end function

    pure complex*16 function rf_ion_plus_chi(rr,zz)
        integer,intent(in)::rr,zz
        real*8::ba,br,bz
        rf_ion_plus_chi=0d0
        if(abs(om)<=tiny(1d0))return
        ba=b0_DC(rr,zz,4)
        if(ba<=tiny(1d0))return
        br=b0_DC(rr,zz,1)/ba;bz=b0_DC(rr,zz,3)/ba
        rf_ion_plus_chi=(i*si_species(rr,zz,1,2,2)+bz*si_species(rr,zz,1,1,2) &
            -br*si_species(rr,zz,1,3,2))/(epson0*om)
    end function

    pure function rf_ion_plus_sigma(rr,zz) result(tensor)
        integer,intent(in)::rr,zz
        complex*16::tensor(3,3),u(3),sig
        real*8::ba,br,bz
        integer::aa,bb
        tensor=0d0;ba=b0_DC(rr,zz,4)
        if(ba<=tiny(1d0))return
        br=b0_DC(rr,zz,1)/ba;bz=b0_DC(rr,zz,3)/ba
        u=(/dcmplx(bz,0d0),-i,dcmplx(-br,0d0)/)/sqrt(2d0)
        sig=-i*epson0*om*rf_ion_plus_chi(rr,zz)
        do aa=1,3
         do bb=1,3
          tensor(aa,bb)=sig*u(aa)*conjg(u(bb))
         enddo
        enddo
    end function

    pure function rf_cell_species_sigma(rr,zz,nw,species) result(tensor)
        ! Interpolate scalar gyrotropic responses, then rotate once at the
        ! same Gauss-point B as the regular weak E+ channel. Averaging
        ! already rotated tensors leaks the huge parallel response into
        ! the perpendicular subspace when the direction of B varies.
        integer,intent(in)::rr,zz,species
        real*8,intent(in)::nw(4)
        complex*16::tensor(3,3),basis(3,3),eigen(3),s(3,3),hall
        real*8::br,bz,ba
        integer::ra(4),za(4),t,a,b,k
        ra=(/rr,rr+1,rr,rr+1/);za=(/zz,zz,zz+1,zz+1/)
        eigen=0d0;br=0d0;bz=0d0
        do t=1,4
            ba=b0_DC(ra(t),za(t),4)
            br=b0_DC(ra(t),za(t),1)/ba;bz=b0_DC(ra(t),za(t),3)/ba
            s=si_species(ra(t),za(t),species,:,:)
            hall=i*(bz*s(2,1)-br*s(2,3))
            eigen(1)=eigen(1)+nw(t)*(s(2,2)+hall)
            eigen(2)=eigen(2)+nw(t)*(s(2,2)-hall)
            eigen(3)=eigen(3)+nw(t)*(br*br*s(1,1)+br*bz*(s(1,3)+s(3,1))+bz*bz*s(3,3))
        enddo
        ! Remove the replaced channel before tensor reconstruction, avoiding
        ! subtraction of two large nearly cancelling resonant tensors.
        if(species==1.and.rf_split_ion_plus_active())eigen(1)=0d0
        br=0d0;bz=0d0
        do t=1,4
            br=br+nw(t)*b0_DC(ra(t),za(t),1)
            bz=bz+nw(t)*b0_DC(ra(t),za(t),3)
        enddo
        ba=sqrt(br*br+bz*bz);br=br/ba;bz=bz/ba
        basis(:,1)=(/dcmplx(bz,0d0),-i,dcmplx(-br,0d0)/)/sqrt(2d0)
        basis(:,2)=conjg(basis(:,1))
        basis(:,3)=(/dcmplx(br,0d0),dcmplx(0d0,0d0),dcmplx(bz,0d0)/)
        tensor=0d0
        do k=1,3
            do a=1,3
                do b=1,3
                    tensor(a,b)=tensor(a,b)+eigen(k)*basis(a,k)*conjg(basis(b,k))
                enddo
            enddo
        enddo
    end function rf_cell_species_sigma

    pure subroutine rf_cell_trace(rr,zz,xi,eta,columns,shape,node_weights,weight,inside)
        ! Lowest-order cylindrical H(curl) traces on one primal r-z cell.
        integer,intent(in)::rr,zz
        real*8,intent(in)::xi,eta
        integer,intent(out)::columns(8)
        complex*16,intent(out)::shape(3,8)
        real*8,intent(out)::node_weights(4),weight
        logical,intent(out)::inside
        integer::node
        real*8::rho,rb
        node=(rr-1)*nz+zz;rho=r(rr)+xi*dr
        columns=(/3*node-2,3*(node+1)-2,3*node,3*(node+nz), &
            3*node-1,3*(node+nz)-1,3*(node+1)-1,3*(node+nz+1)-1/)
        node_weights=(/(1d0-xi)*(1d0-eta),xi*(1d0-eta),(1d0-xi)*eta,xi*eta/)
        shape=0d0
        shape(1,1:2)=(/dcmplx(1d0-eta,0d0),dcmplx(eta,0d0)/)
        shape(3,3:4)=(/dcmplx(1d0-xi,0d0),dcmplx(xi,0d0)/)
        shape(2,5:8)=node_weights*(/r(rr),r(rr+1),r(rr),r(rr+1)/)/rho
        if(rr==1.and.rf_axisymmetric_cell_active(m))then
            ! Axis parity for smooth m=0 vectors. The radial edge basis
            ! integrates to dr, and the axial basis is even in r.
            shape(1,1:2)=2d0*xi*shape(1,1:2)
            shape(3,3:4)=(/dcmplx(1d0-xi*xi,0d0),dcmplx(xi*xi,0d0)/)
            shape(2,5)=0d0;shape(2,6)=xi*(1d0-eta)
            shape(2,7)=0d0;shape(2,8)=xi*eta
        endif
        if(rr==1.and.rf_higher_odd(m))then
            ! p=|m|. The first Er unknown is an edge average, not the endpoint.
            ! Etheta(dr)=i*m*Er_avg enforces the leading circular polarization.
            shape(1,1:2)=dble(abs(m))*xi**(abs(m)-1)*shape(1,1:2)
            shape(2,5:8)=xi**(abs(m)-1)*shape(2,5:8)
            shape(3,3)=0d0;shape(3,4)=xi**abs(m)
        endif
        weight=rho*dr*dz/4d0
        if(iswitch_wall_expansion==0)then
            rb=rp_source
        elseif(iswitch_wall_expansion==2)then
            rb=wall_radius(z(zz)+dz/2d0)
        else
            rb=rp_max
            if(z(zz)+dz/2d0<wall_expansion_z)rb=rp_source
        endif
        inside=r(rr)+dr/2d0<rb
    end subroutine

    pure logical function rf_step_cut_node(rr,zz)
        integer,intent(in)::rr,zz
        rf_step_cut_node=.false.
        if(region9CutCellInterface==0.or.region9AuditVariant/=7.or.iswitch_wall_expansion/=2)return
        if(.not.allocated(nz_vac))return
        rf_step_cut_node=zz==nz_vac(1).and.rr>=nrp_source.and.rr<=nrp_max
        if(region9CutCellInterface>=3)rf_step_cut_node=rf_step_cut_node.or.rr==nr_wall(zz)
    end function

    pure logical function rf_radial_material_side(rr,zz)
        integer,intent(in)::rr,zz
        rf_radial_material_side=.false.
        if(region9CutCellInterface<3)return
        rf_radial_material_side=rr==nr_wall(zz).or.(zz==nz_vac(1).and.rr==nrp_source)
    end function

    pure subroutine rf_step_moments(rr,zz,volume,mean,covariance)
        ! Physical r dr dz moments of the plasma part of a nodal cell.
        ! Coordinates x=(rho-r_node)/dr and y=(zeta-z_node)/dz.
        integer,intent(in)::rr,zz
        real*8,intent(out)::volume,mean(2),covariance(2,2)
        real*8::mom(6),xa,xb,ya,yb,ycut,rbound,ar(0:2),az(0:2)
        integer::part
        mom=0d0;mean=0d0;covariance=0d0;volume=0d0
        ycut=(wall_expansion_z-z(zz))/dz
        do part=1,2
            ya=max(-.5d0,(z(1)-z(zz))/dz)
            yb=min(.5d0,(z(nz)-z(zz))/dz)
            if(part==1)then
                yb=min(yb,ycut);rbound=rp_source
            else
                ya=max(ya,ycut);rbound=rp_max
            endif
            xa=max(-.5d0,-r(rr)/dr)
            xb=min(.5d0,(rbound-r(rr))/dr,(r(nr)-r(rr))/dr)
            if(xb<=xa.or.yb<=ya)cycle
            ar(0)=r(rr)*(xb-xa)+dr*(xb**2-xa**2)/2d0
            ar(1)=r(rr)*(xb**2-xa**2)/2d0+dr*(xb**3-xa**3)/3d0
            ar(2)=r(rr)*(xb**3-xa**3)/3d0+dr*(xb**4-xa**4)/4d0
            az(0)=yb-ya;az(1)=(yb**2-ya**2)/2d0;az(2)=(yb**3-ya**3)/3d0
            mom=mom+(/ar(0)*az(0),ar(1)*az(0),ar(0)*az(1), &
                ar(2)*az(0),ar(0)*az(2),ar(1)*az(1)/)
        enddo
        if(mom(1)<=0d0)return
        volume=mom(1)*dr*dz;mean=mom(2:3)/mom(1)
        covariance(1,1)=max(0d0,mom(4)/mom(1)-mean(1)**2)
        covariance(2,2)=max(0d0,mom(5)/mom(1)-mean(2)**2)
        covariance(1,2)=mom(6)/mom(1)-mean(1)*mean(2)
        covariance(2,1)=covariance(1,2)
    end subroutine

    pure subroutine rf_material_trace(rr,zz,comp,n,columns,weights)
        ! Volume-mean electric trace; normal Ez uses plasma-side edges at a shoulder.
        integer,intent(in)::rr,zz,comp
        integer,intent(out)::n,columns(2)
        complex*16,intent(out)::weights(2)
        integer::node
        real*8::v,mean(2),cov(2,2)
        node=(rr-1)*nz+zz;n=2;columns=0;weights=.5d0;mean=0d0
        if(rf_step_cut_node(rr,zz))call rf_step_moments(rr,zz,v,mean,cov)
        select case(comp)
        case(1)
            columns=(/3*node-2,3*(node-nz)-2/)
            weights=(/dcmplx(.5d0+mean(1),0d0),dcmplx(.5d0-mean(1),0d0)/)
            if(rf_radial_material_side(rr,zz))then
                columns=(/3*(node-nz)-2,3*(node-2*nz)-2/)
                weights=(/dcmplx(1.5d0+mean(1),0d0),dcmplx(-.5d0-mean(1),0d0)/)
            elseif(rr==1)then
                columns=(/3*node-2,3*(node+nz)-2/)
                weights=(/dcmplx(1.5d0,0d0),dcmplx(-.5d0,0d0)/)
                if(rf_higher_odd(m))then
                    n=0;weights=0d0
                elseif(rf_regular_pole_active())then
                    n=1;columns(1)=3*node-2;weights(1)=1d0
                endif
            endif
        case(2)
            n=1;columns(1)=3*node-1;weights(1)=1d0
        case(3)
            columns=(/3*node,3*(node-1)/)
            if(region9CutCellInterface>=3.and.rf_step_cut_node(rr,zz).and.zz==nz)then
                columns=(/3*(node-1),3*(node-2)/)
                weights=(/dcmplx(1.5d0+mean(2),0d0),dcmplx(-.5d0-mean(2),0d0)/)
            elseif(rf_step_cut_node(rr,zz).and.(zz==nz_vac(1).or.zz==1))then
                columns=(/3*node,3*(node+1)/)
                weights=(/dcmplx(1.5d0-mean(2),0d0),dcmplx(mean(2)-.5d0,0d0)/)
            elseif(zz==1)then
                n=1;columns(1)=3*node;weights(1)=1d0
            endif
        end select
    end subroutine

    pure subroutine rf_material_slope(rr,zz,comp,columns,weights)
        integer,intent(in)::rr,zz,comp
        integer,intent(out)::columns(2)
        complex*16,intent(out)::weights(2)
        integer::node
        node=(rr-1)*nz+zz
        if(comp==1)then
            columns=(/3*node-2,3*(node-nz)-2/);weights=(/(1d0,0d0),(-1d0,0d0)/)
            if(rf_radial_material_side(rr,zz))columns=(/3*(node-nz)-2,3*(node-2*nz)-2/)
        else
            columns=(/3*node,3*(node-1)/);weights=(/(1d0,0d0),(-1d0,0d0)/)
            if(region9CutCellInterface>=3.and.rf_step_cut_node(rr,zz).and.zz==nz)then
                columns=(/3*(node-1),3*(node-2)/)
            elseif(rf_step_cut_node(rr,zz).and.(zz==nz_vac(1).or.zz==1))then
                columns=(/3*node,3*(node+1)/);weights=(/(-1d0,0d0),(1d0,0d0)/)
            endif
        endif
    end subroutine

    pure subroutine rf_cutcell_covariance_power(rr,zz,sigma,power)
        integer,intent(in)::rr,zz
        complex*16,intent(in)::sigma(3,3)
        complex*16,intent(out)::power(3)
        complex*16::slope(2),w(2)
        real*8::v,mean(2),cov(2,2)
        integer::a,b,ca,cb,cols(2),k,node
        call rf_step_moments(rr,zz,v,mean,cov)
        slope=0d0
        do a=1,2
            ca=2*a-1
            call rf_material_slope(rr,zz,ca,cols,w)
            do k=1,2
                node=(cols(k)-1)/3
                slope(a)=slope(a)+w(k)*e_m(node/nz+1,mod(node,nz)+1,ca)
            enddo
        enddo
        power=0d0
        do a=1,2
            ca=2*a-1
            do b=1,2
                cb=2*b-1
                power(ca)=power(ca)+pi*cov(a,b)*conjg(slope(a))*sigma(ca,cb)*slope(b)
            enddo
        enddo
    end subroutine

    pure real*8 function plasma_node_area(ir_query,iz_query)
        implicit none
        integer, intent(in) :: ir_query,iz_query
        real*8::cut_volume,cut_mean(2),cut_cov(2,2),inner,outer
        integer::interface,segment

        plasma_node_area=0.0d0
        if(ir_query<1 .or. ir_query>nr .or. iz_query<1 .or. iz_query>nz)return
        if(.not.plasma_active_mask(ir_query,iz_query))return
        if(n_vac==3)then
            ! The shared node owns a half axial cell from each adjoining bore.
            do interface=1,n_vac-1
                if(iz_query/=nz_vac(interface))cycle
                inner=max(0d0,r(ir_query)-0.5d0*dr)
                do segment=interface,interface+1
                    outer=max(inner,min(r(ir_query)+0.5d0*dr,r_vac(segment)))
                    plasma_node_area=plasma_node_area+0.5d0*pi*(outer**2-inner**2)
                enddo
                return
            enddo
        endif
        if(rf_step_cut_node(ir_query,iz_query))then
            call rf_step_moments(ir_query,iz_query,cut_volume,cut_mean,cut_cov)
            plasma_node_area=2d0*pi*cut_volume/dz
            ! Caller owns the global trapezoid factor; do not count it twice.
            if(iz_query==1.or.iz_query==nz)plasma_node_area=2d0*plasma_node_area
            return
        endif
        if(ir_query==1)then
            plasma_node_area=pi*(0.5d0*dr)**2
        elseif(ir_query==nr_wall(iz_query))then
            plasma_node_area=pi*(r(ir_query)**2-(r(ir_query)-0.5d0*dr)**2)
        else
            plasma_node_area=pi*(r2(ir_query)**2-r2(ir_query-1)**2)
        endif
    end function plasma_node_area

    pure real*8 function plasma_node_volume(ir_query,iz_query)
        implicit none
        integer, intent(in) :: ir_query,iz_query
        real*8 :: z_width

        plasma_node_volume=0.0d0
        if(iz_query<iz_inject_plane .or. iz_query>nz)return
        z_width=dz
        if(iz_query==iz_inject_plane .or. iz_query==nz)z_width=0.5d0*dz
        plasma_node_volume=plasma_node_area(ir_query,iz_query)*z_width
    end function plasma_node_volume

    pure real*8 function plasma_node_rz_weight(ir_query,iz_query)
        implicit none
        integer, intent(in) :: ir_query,iz_query

        ! Deposition fields already contain the azimuthal 2*pi factor, so their
        ! integration measure is r dr dz = dV/(2*pi).
        if((region9CutCellInterface>0.or.rf_cell_material_active()).and.region9AuditVariant==7)then
            plasma_node_rz_weight=plasma_node_area(ir_query,iz_query)*dz/(2d0*pi)
            if(iz_query==1.or.iz_query==nz)plasma_node_rz_weight=.5d0*plasma_node_rz_weight
        else
            plasma_node_rz_weight=plasma_node_volume(ir_query,iz_query)/(2.0d0*pi)
        endif
    end function plasma_node_rz_weight
    ! A single interpolation and its volume adjoint are shared by Maxwell,
    ! the kinetic response and J.E. Validated scope: m=0 cylindrical PEC box.
    pure real*8 function rf_e_mass(ir_query,iz_query,component)
        integer, intent(in) :: ir_query,iz_query,component
        real*8 :: radial_mass,z_width
        rf_e_mass=0.0d0
        if(ir_query<1.or.ir_query>nr.or.iz_query<1.or.iz_query>nz)return
        if(component==1)then
            if(ir_query==nr)return
            radial_mass=(r(ir_query)+0.5d0*dr)*dr
        else
            if(ir_query==1)then
                radial_mass=dr*dr/8.0d0
            elseif(ir_query==nr)then
                radial_mass=r(ir_query)*dr/2.0d0-dr*dr/8.0d0
            else
                radial_mass=r(ir_query)*dr
            endif
        endif
        z_width=dz
        if(component==3)then
            if(iz_query==nz)return
        elseif(iz_query==1.or.iz_query==nz)then
            z_width=dz/2.0d0
        endif
        rf_e_mass=radial_mass*z_width
    end function

    pure logical function rf_e_free(ir_query,iz_query,component)
        integer, intent(in) :: ir_query,iz_query,component
        rf_e_free=rf_e_mass(ir_query,iz_query,component)>0.0d0
        if(component<=2.and.(iz_query==1.or.iz_query==nz))rf_e_free=.false.
        if(component>=2.and.ir_query==nr)rf_e_free=.false.
        if(component==2.and.ir_query==1)rf_e_free=.false.
        if((rf_regular_pole_active().or.rf_higher_odd(m)).and.component==2.and.ir_query==2)rf_e_free=.false.
    end function

    pure real*8 function rf_row_mass(row_index)
        integer, intent(in) :: row_index
        integer :: node_index,ir_query,iz_query,component
        node_index=(row_index-1)/3+1
        ir_query=(node_index-1)/nz+1
        iz_query=node_index-nz*(ir_query-1)
        component=mod(row_index-1,3)+1
        rf_row_mass=rf_e_mass(ir_query,iz_query,component)
    end function

    pure logical function rf_row_free(row_index)
        integer, intent(in) :: row_index
        integer :: node_index,ir_query,iz_query,component
        node_index=(row_index-1)/3+1
        ir_query=(node_index-1)/nz+1
        iz_query=node_index-nz*(ir_query-1)
        component=mod(row_index-1,3)+1
        rf_row_free=rf_e_free(ir_query,iz_query,component)
    end function

    pure subroutine rf_plasma_stencil(ir_query,iz_query,component,ncols,columns,weights)
        integer, intent(in) :: ir_query,iz_query,component
        integer, intent(out) :: ncols,columns(2)
        complex*16, intent(out) :: weights(2)
        integer :: node_index
        node_index=nz*(ir_query-1)+iz_query
        columns=0;weights=(0.0d0,0.0d0);ncols=0
        select case(component)
        case(1)
            if(ir_query==1)return ! Physical m=0 radial axis field vanishes.
            ncols=2
            if(ir_query==nr_wall(iz_query))then
                ! Plasma-side trace: never average across the normal E jump.
                columns=(/3*(node_index-nz)-2,3*(node_index-2*nz)-2/)
                weights=(/dcmplx(1.5d0,0d0),dcmplx(-0.5d0,0d0)/)
            else
                columns=(/3*node_index-2,3*(node_index-nz)-2/)
                weights=dcmplx(0.5d0,0d0)
            endif
        case(2)
            ncols=1;columns(1)=3*node_index-1;weights(1)=(1d0,0d0)
        case(3)
            ncols=2
            if(iz_query==1)then
                columns=(/3*node_index,3*(node_index+1)/)
                weights=(/dcmplx(1.5d0,0d0),dcmplx(-0.5d0,0d0)/)
            elseif(iz_query==nz)then
                columns=(/3*(node_index-1),3*(node_index-2)/)
                weights=(/dcmplx(1.5d0,0d0),dcmplx(-0.5d0,0d0)/)
            else
                columns=(/3*node_index,3*(node_index-1)/)
                weights=dcmplx(0.5d0,0d0)
            endif
        end select
    end subroutine

    subroutine rf_eplus_stencil(ir_query,iz_query,ncols,columns,weights)
        integer, intent(in) :: ir_query,iz_query
        integer, intent(out) :: ncols,columns(5)
        complex*16, intent(out) :: weights(5)
        integer :: component,k,np_local,local_columns(2)
        complex*16 :: local_weights(2),polarization(3)
        real*8 :: ba
        ncols=0;columns=0;weights=(0d0,0d0)
        ba=b0_DC(ir_query,iz_query,4)
        polarization=(/dcmplx(b0_DC(ir_query,iz_query,3)/ba,0d0), &
            i,dcmplx(-b0_DC(ir_query,iz_query,1)/ba,0d0)/)/sqrt(2d0)
        do component=1,3
            call rf_plasma_stencil(ir_query,iz_query,component,np_local, &
                local_columns,local_weights)
            do k=1,np_local
                if(.not.rf_row_free(local_columns(k)))cycle
                ncols=ncols+1;columns(ncols)=local_columns(k)
                weights(ncols)=polarization(component)*local_weights(k)
            enddo
        enddo
    end subroutine

end module the_whole_varibles

module rf_fd_state
    use types
    implicit none
    integer :: fd_nr=0,fd_nz=0,fd_nq=0
    real*8,allocatable :: fd_mass(:),fd_br(:),fd_bz(:),fd_babs(:),fd_anis(:),fd_flow(:),fd_vth(:),fd_scale(:),fd_c0(:)
    real*8,allocatable :: fd_component_power(:,:)
    integer,allocatable :: fd_ncols(:,:),fd_cols(:,:,:)
    complex*16,allocatable :: fd_shape(:,:,:,:),fd_projection(:,:,:),fd_sigma(:,:,:,:),fd_chi(:),fd_sumw(:,:)
    type :: fd_factor
        type(sparse_complex) :: a
        integer*8 :: pt(64)=0_8
        integer :: iparm(64)=0
        integer,allocatable :: perm(:)
        complex*16,allocatable :: rhs(:),sol(:)
        logical :: ready=.false.
    end type
contains
    subroutine fd_clear
        deallocate(fd_mass,fd_br,fd_bz,fd_babs,fd_anis,fd_flow,fd_vth,fd_scale,fd_c0)
        deallocate(fd_ncols,fd_cols,fd_shape,fd_projection,fd_sigma,fd_chi,fd_sumw)
        deallocate(fd_component_power)
        fd_nr=0;fd_nz=0;fd_nq=0
    end subroutine
end module


module quanbo_regular_weak_state
 implicit none
 integer,parameter::regular_cmax=32
 real*8,allocatable::regular_mass(:),regular_g(:,:),regular_warm_density(:,:)
 complex*16,allocatable::regular_h(:,:),regular_c(:,:),regular_delta_current(:,:,:)
 integer,allocatable::regular_cc(:,:),regular_nc(:)
 logical,allocatable::regular_free(:)
contains
 pure subroutine regular_basis(r0,r1,z0,z1,gx,gy,rq,zq,wr,psi,pr,pz)
  use the_whole_varibles,only:rf_weak_eplus_active,rf_axisymmetric_cell_active,m
  real*8,intent(in)::r0,r1,z0,z1
  integer,intent(in)::gx,gy
  real*8,intent(out)::rq,zq,wr,psi(4),pr(4),pz(4)
  real*8::x,y,drho,dzz,gg(5),ww(5)
  gg=(/-.9061798459386639928d0,-.5384693101056830910d0,0d0,.5384693101056830910d0,.9061798459386639928d0/)
  ww=(/.1184634425280945438d0,.2393143352496832340d0,.2844444444444444444d0,.2393143352496832340d0,.1184634425280945438d0/)
  if(.not.rf_weak_eplus_active())then
   gg(1:3)=(/-.77459666924148337704d0,0d0,.77459666924148337704d0/)
   ww(1:3)=(/5d0/18d0,4d0/9d0,5d0/18d0/)
  endif
  x=(1d0+gg(gx))/2d0;y=(1d0+gg(gy))/2d0
  drho=r1*r1-r0*r0;dzz=z1-z0;rq=sqrt(r0*r0+x*drho);zq=z0+y*dzz
  wr=.5d0*drho*dzz*ww(gx)*ww(gy)
  psi=(/(1-x)*(1-y),x*(1-y),(1-x)*y,x*y/)
  pr=2d0*rq/drho*(/-(1-y),1-y,-y,y/)
  if(r0==0d0.and.rf_axisymmetric_cell_active(m))then
   ! E+ and all its auxiliary amplitudes have zero axis values and
   ! a linear leading radial term. Retain a partition of unity for work.
   x=rq/r1
   psi=(/(1-x)*(1-y),x*(1-y),(1-x)*y,x*y/)
   pr=(/-(1-y),1-y,-y,y/)/r1
  endif
  pz=(/-(1-x),-x,1-x,x/)/dzz
 end subroutine
end module


Program hypic
    use the_whole_varibles
    implicit none
    integer :: argc
    logical :: fdfd_refresh_due

    argc = command_argument_count()
    if (argc < 1) then
        print *, "Usage: app.exe input.nml"
        stop
    end if
    call get_command_argument(1, nmlfile)

    call start_ftime

    call initialize

    if(dev_only_replay==1 .and. iswitch_frozen_field/=1)then
        if(iswitch_display/=0) write(*,*)'dev_only_replay: loading frozen replay fields.'
        call load_replay_fields
        call play_trajectory
        close(42)
        close(43)
        write(*,*) 'dev_only_replay has finished !!! '
        stop
    endif
    
    if(iswitch_display/=0) write(*,*)'Fun_ini finished. Fun_fdfd is running.'
    if(rf_pic_coupling)then
        call refresh_pic_rf(.true.)
    elseif(iswitch_rf_solver==1)then
        call solve_rf_field
        if(iswitch_RF2==1 )call solve_rf_field
    else
        call set_0
        state_power_on_off=0.0d0
    endif
    call particles_initialization
    call power_ini

    it=0;t=0.0d0
    if(iswitch_display/=0) write(*,*)'Main loop is running.'
    do while(it<total_run_steps)
        it=it+1
        t=real(it,8)*dt

        if(i_switch_power_mode==1)then
            ! Apply the command computed at the end of a loading window on the
            ! immediately following particle step.  This removes one complete
            ! controller-window delay without changing fixed-current timing.
            fdfd_refresh_due=mod(it-1,fdfd_interval_steps)==0 .and. &
                it-1>rf_power_on_step .and. it-1<=rf_power_end_step
        else
            fdfd_refresh_due=mod(it,fdfd_interval_steps)==0 .and. &
                it>rf_power_on_step .and. it<=rf_power_end_step
        endif
        if(fdfd_refresh_due)then
            call prepareStatisticForFDFD
            ! Keep the physical density/temperature snapshot current even in a
            ! cold-background run where the RF field solve is intentionally off.
            call set_ne_Te
            if(rf_pic_coupling)then
                call refresh_pic_rf(.false.)
            elseif(iswitch_rf_solver==1)then
                call solve_rf_field
                if(iswitch_RF2==1 )call solve_rf_field
            endif
        endif

        ! RF time gating is independent of the comparatively infrequent FDFD
        ! refresh.  Otherwise the last cached field can remain on forever after
        ! t_power_end.
        state_power_on_off=0.0d0
        if(iswitch_rf_solver==1 .and. it>rf_power_on_step .and. &
            it<=rf_power_end_step)state_power_on_off=1.0d0
        if(solverType==1 .and. quanboPhysicsLevel==2 .and. &
            quanboRequireStatisticalIonClosure==1 .and. &
            quanbo_ion_closure_from_statistics/=1)state_power_on_off=0.0d0

        call escape_and_inject
        call mover
        ! Statistics are endpoint quantities.  Sampling after the mover also
        ! prevents newborn particles from appearing as a synchronous inlet sheet.
        call accumulateStatisticBeforeFDFD
        if(iswitch_mcc/=0)call mcc_main_accounted

        if(i_switch_MHD_Te==1 .and. mod(it, te_update_interval) == 0) then
        call find_te
        endif

        call find_power
        if(iswitch_online_diagnostics==1)then
            if(mod(it,diagnostic_interval_steps)==0)call record_online_diagnostics
        endif
        call rec_time_ave     
        call rec_time_trajectory        
        call record_profiles
        call display_main
        if(simulation_converged==1 .and. convergence_prompt_done==0) call handle_convergence_prompt
        if(convergence_exit_requested==1) exit
    enddo

    if(rf_pic_coupling)call record_pic_rf_interval

    ! call resetParameters
    ! call maxwell_FDFD

    if(iswitch_frozen_field==1)then
        call record_replay_fields
        ! A combined frozen+replay run deliberately reloads the artifact it
        ! just wrote.  This verifies the serialized field rather than replaying
        ! an in-memory state that might not match the file on disk.
        if(dev_only_replay==1 .or. iswitch_play_trajectory==1)call load_replay_fields
    endif
    close(42)
    close(43)
    call display_main
    if(iswitch_play_trajectory==1 .or. dev_only_replay==1) call play_trajectory
    call record_run_status
    write(*,*) 'code running has finished !!! '
End Program hypic
