subroutine initialize
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer:: I_r,I_z,i1,i2,nmlid,nml_status
    integer(kind=8) :: schedule_steps_8
    real*8  r_resonance,z_resonance,b0_set
    real*8  total_cycles,tau_ion_predicted


    !<4namelist>
    namelist /ini/ &
        & mass_number, &
        & frequency, &
        & runHowManyPeriods, &
        & runRFonWhichPeriod, &
        & np_max, &
        & iswitch_mirror_mode, &
        & iswitch_dielectric, &
        & iswitch_fdfd_electron_collisions, &
        & iswitch_v_closure_type, &
        & iswitch_T_closure_type, &
        & refine_T_before_diel_type, &
        & anisotropy_limit, &
        & k_closure_type, &
        & k_constant, &
        & till_uni, &
        & tipp_uni, &
        & tell_uni, &
        & t2pp_uni, &
        & Ti_inj_perp, &
        & Ti_inj_para, &
        & TminLim, &
        & iswitch_analytic_profile, &
        & iswitch_mcc, &
        & iswitch_antenna_type, iswitch_RF_magnetic_field, &
        & i_switch_power_mode, &
        & power, &
        & matching_loading_resolution, &
        & fdfd_update_periods, &
        & match_loading_tau, &
        & initial_Irf_type, &
        & initial_loading_guess, &
        & irf_set, &
        & resistance, &
        & i_switch_B0, &
        & b0_scaling_mode, &
        & b0_static_scale_factor, &
        & export_real_B0, &
        & iswitch_baffle, &
        & iswitch_cancel_Erf_before_peak, &
        & iswitch_electrostatic_field, &
        & iswitch_cancel_Es_before_peak, &
        & iswitch_rf_solver, &
        & iswitch_online_diagnostics, &
        & diagnostic_interval_periods, &
        & power_window_periods, &
        & max_density_set, &
        & vz0, &
        & vl_in_FDFD, &
        & alpha_v, &
        & closure_min_effective_particles, &
        & density_floor_fraction, &
        & n_pic, &
        & z_inject_cener, &
        & z_resonance, &
        & outputDir, &
        & b0Dir, &
        & kapDir, &
        & plasmaLoadDir, &
        & iswitch_log, &
        & iswitch_play_trajectory, &
        & convergeGateCV, &
        & convergeGateS, &
        & convergeGateTrf, &
        & iswitch_frozen_field, &
        & dev_only_replay, &
        & replay_max_particles, &
        & replay_record_stride, &
        & replayFieldDir, &
        & replayTrajectoryDir, &
        & dev_fdfd_moment_override, &
        & dev_fdfd_density_snapshot, &
        & dev_fdfd_temperature_snapshot, &
        & dev_fdfd_velocity_snapshot

    namelist /injectionConfig/ &
        & n0_set, &
        & inlet_background_density, &
        & ntar_set, &
        & deltaNtype, &
        & CrCzType, &
        & Cr_guess, &
        & Cz_guess, &
        & inlet_shape, inlet_scale, &
        & width_ne_r, &
        & width_ne_z, &
        & width_ne_source_z, &
        & z_inject_plane, &
        & pic_initial_beam_fill, &
        & radial_weighting_mode, &
        & radial_weighting_alpha, &
        & radial_weighting_radius
    
    namelist /dev/ &
        & dev_Only4CalMag, &
        & dev_Only4CalE, &
        & convergeGateCV, &
        & convergeGateS, &
        & convergeGateTrf, &
        & iswitch_frozen_field, &
        & dev_only_replay, &
        & replay_max_particles, &
        & replay_record_stride, &
        & replayFieldDir, &
        & replayTrajectoryDir, &
        & dev_fdfd_moment_override, &
        & dev_fdfd_density_snapshot, &
        & dev_fdfd_temperature_snapshot, &
        & dev_fdfd_velocity_snapshot

    namelist /configBaffle/ &
        & iswitch_zBaffle, &
        & zBaffle, &
        & dzBaffle, &
        & rBaffle, &
        & iswitch_particle_baffle
    

    call start_ftime

    dev_Only4CalMag=0
    dev_Only4CalE=0
    dev_only_replay=0
    iswitch_frozen_field=0
    replay_max_particles=4096
    replay_record_stride=5
    iswitch_baffle=0
    iswitch_cancel_Erf_before_peak=0
    iswitch_electrostatic_field=1
    iswitch_cancel_Es_before_peak=0
    iswitch_rf_solver=1
    iswitch_fdfd_electron_collisions=0
    iswitch_online_diagnostics=1
    diagnostic_interval_periods=10
    power_window_periods=10
    ! Keep old EM-baffle cases transport-compatible.  A particle-absorbing
    ! aperture is a separate physical model and must be enabled explicitly.
    iswitch_particle_baffle=0
    iswitch_zBaffle=0
    zBaffle=-0.08d0
    dzBaffle=0.01d0
    rBaffle=-1.0d0
    convergeGateCV=3.0d0
    convergeGateS=3.0d0
    convergeGateTrf=80
    replayFieldDir=''
    replayTrajectoryDir=''
    dev_fdfd_moment_override=0
    dev_fdfd_density_snapshot=''
    dev_fdfd_temperature_snapshot=''
    dev_fdfd_velocity_snapshot=''

    ! default value, can be changed by namelist
    iswitch_v_closure_type=1
    iswitch_T_closure_type=0
    refine_T_before_diel_type=0
    anisotropy_limit=9.0d0
    i_switch_power_mode=0
    power=1.0d3
    resistance=1.0d0
    matching_loading_resolution=10
    fdfd_update_periods=10
    match_loading_tau=20.0d0
    initial_Irf_type=1
    initial_loading_guess=0.0d0
    alpha_v=1.0d0
    closure_min_effective_particles=0.0d0
    density_floor_fraction=1.0d-4
    Ti_inj_perp=0.1d0
    Ti_inj_para=1.0d0
    TminLim=3.0d0
    inlet_shape=0; inlet_scale=1d0
    width_ne_r=0.005d0
    inlet_background_density=1.0d17
    z_inject_plane=huge(1.0d0)
    pic_initial_beam_fill=0
    radial_weighting_mode=0
    radial_weighting_alpha=1.0d0
    radial_weighting_radius=0.0d0
    width_ne_z=0.1d0
    width_ne_source_z=0.05d0
    ! Omitted fields in an old NML must reproduce the historical field lock.
    b0_scaling_mode=1
    b0_static_scale_factor=1.0d0
    export_real_B0=0
    iswitch_play_trajectory=0

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=ini)
    close(nmlid)

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=injectionConfig)
    close(nmlid)

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=dev)
    close(nmlid)

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=configBaffle, iostat=nml_status)
    close(nmlid)

    if(diagnostic_interval_periods<1)then
        write(*,*) 'FATAL ERROR: diagnostic_interval_periods must be at least 1.'
        error stop 22
    endif
    if(power_window_periods<1)then
        write(*,*) 'FATAL ERROR: power_window_periods must be at least 1.'
        error stop 27
    endif
    if(closure_min_effective_particles<0.0d0)then
        write(*,*) 'FATAL ERROR: closure_min_effective_particles must be non-negative.'
        error stop 96
    endif
    if(i_switch_power_mode<0 .or. i_switch_power_mode>1)then
        write(*,*) 'FATAL ERROR: i_switch_power_mode must be 0 (fixed current) or 1 (fixed total power).'
        error stop 100
    endif
    if(iswitch_mirror_mode<0 .or. iswitch_mirror_mode>1)then
        write(*,*) 'FATAL ERROR: iswitch_mirror_mode must be 0 (open flow) or 1 (fixed-N mirror).'
        error stop 113
    endif
    if(.not.ieee_is_finite(resistance) .or. resistance<=0.0d0)then
        write(*,*) 'FATAL ERROR: external circuit resistance must be finite and positive.'
        error stop 101
    endif
    if(i_switch_power_mode==1 .and. (.not.ieee_is_finite(power) .or. power<=0.0d0))then
        write(*,*) 'FATAL ERROR: fixed total power must be finite and positive.'
        error stop 102
    endif
    if(matching_loading_resolution<1)then
        write(*,*) 'FATAL ERROR: matching_loading_resolution must be at least 1 RF period.'
        error stop 107
    endif
    if(fdfd_update_periods<1)then
        write(*,*) 'FATAL ERROR: fdfd_update_periods must be at least 1 RF period.'
        error stop 112
    endif
    if(.not.ieee_is_finite(match_loading_tau) .or. match_loading_tau<=0.0d0)then
        write(*,*) 'FATAL ERROR: match_loading_tau must be finite and positive in RF periods.'
        error stop 108
    endif
    if(initial_Irf_type<0 .or. initial_Irf_type>2)then
        write(*,*) 'FATAL ERROR: initial_Irf_type must be 0, 1, or 2.'
        error stop 109
    endif
    if(.not.ieee_is_finite(initial_loading_guess) .or. initial_loading_guess<0.0d0)then
        write(*,*) 'FATAL ERROR: initial_loading_guess must be finite and non-negative.'
        error stop 110
    endif
    if(i_switch_power_mode==1 .and. initial_Irf_type==0 .and. &
        (.not.ieee_is_finite(irf_set) .or. irf_set<=0.0d0))then
        write(*,*) 'FATAL ERROR: initial_Irf_type=0 requires a finite positive irf_set.'
        error stop 111
    endif
    if(refine_T_before_diel_type<0 .or. refine_T_before_diel_type>3)then
        write(*,*) 'FATAL ERROR: refine_T_before_diel_type must be 0, 1, 2, or 3.'
        error stop 103
    endif
    if(.not.ieee_is_finite(anisotropy_limit) .or. anisotropy_limit<1.0d0)then
        write(*,*) 'FATAL ERROR: anisotropy_limit must be finite and at least 1.'
        error stop 104
    endif
    if(.not.(convergeGateCV>0.0d0) .or. .not.(convergeGateS>0.0d0) .or. &
        convergeGateTrf<0)then
        write(*,*) 'FATAL ERROR: convergence CV/S gates must be positive and hold periods non-negative.'
        error stop 49
    endif
    if(runHowManyPeriods<1)then
        write(*,*) 'FATAL ERROR: runHowManyPeriods must be at least 1.'
        error stop 29
    endif
    if(.not.ieee_is_finite(frequency) .or. frequency<=0.0d0 .or. &
        .not.ieee_is_finite(mass_number) .or. mass_number<=0.0d0)then
        write(*,*) 'FATAL ERROR: frequency and mass_number must be finite and positive.'
        write(*,*) 'frequency, mass_number = ',frequency,mass_number
        error stop 93
    endif
    if(i_switch_B0<1 .or. i_switch_B0>3)then
        write(*,*) 'FATAL ERROR: i_switch_B0 must be 1 (uniform), 2 (map), or 3 (coils).'
        error stop 94
    endif
    if(b0_scaling_mode<0 .or. b0_scaling_mode>1)then
        write(*,*) 'FATAL ERROR: b0_scaling_mode must be 0 (fixed B) or 1 (lock resonance).'
        error stop 95
    endif
    if(.not.ieee_is_finite(b0_static_scale_factor) .or. b0_static_scale_factor<=0.0d0)then
        write(*,*) 'FATAL ERROR: b0_static_scale_factor must be finite and positive.'
        error stop 96
    endif
    if(i_switch_B0==1 .and. abs(b0_static_scale_factor-1.0d0)>1.0d-12)then
        write(*,*) 'FATAL ERROR: the legacy uniform 1 T field does not accept a static scale.'
        write(*,*) 'Use a map/coil field for explicit fixed-B scaling.'
        error stop 97
    endif
    if(.not.ieee_is_finite(z_resonance))then
        write(*,*) 'FATAL ERROR: z_resonance must be finite.'
        error stop 98
    endif
    if(runRFonWhichPeriod<0)then
        write(*,*) 'FATAL ERROR: runRFonWhichPeriod must be non-negative.'
        error stop 30
    endif
    if(n_pic<1)then
        write(*,*) 'FATAL ERROR: n_pic must be at least 1.'
        error stop 31
    endif
    if(iswitch_electrostatic_field<0 .or. iswitch_electrostatic_field>1)then
        write(*,*) 'FATAL ERROR: iswitch_electrostatic_field must be 0 or 1.'
        error stop 23
    endif
    if(iswitch_rf_solver<0 .or. iswitch_rf_solver>1)then
        write(*,*) 'FATAL ERROR: iswitch_rf_solver must be 0 or 1.'
        error stop 24
    endif
    if(iswitch_fdfd_electron_collisions<0 .or. iswitch_fdfd_electron_collisions>1)then
        write(*,*) 'FATAL ERROR: iswitch_fdfd_electron_collisions must be 0 or 1.'
        error stop 46
    endif
    if(iswitch_fdfd_electron_collisions==1 .and. iswitch_dielectric/=3)then
        write(*,*) 'FATAL ERROR: iswitch_fdfd_electron_collisions controls only iswitch_dielectric=3.'
        write(*,*) 'Models 1/2 retain legacy collisions; model 4 is kinetic and collisionless.'
        error stop 47
    endif
    if(iswitch_rf_solver==1 .and. (iswitch_dielectric==3 .or. iswitch_dielectric==4))then
        ! Production kinetic runs admit either the antenna-imposed k_parallel or
        ! an immutable local-root table.  The historical in-place real secant
        ! (type 0) remains disabled: it discarded Im(D), had no iteration bound,
        ! and could not select the two spatially causal branches.
        if(k_closure_type/=1 .and. k_closure_type/=2)then
            write(*,*) 'FATAL ERROR: kinetic FDFD production runs require k_closure_type=1 or 2.'
            write(*,*) 'Use fixed antenna k_parallel or a precomputed, hashed local-root table.'
            error stop 57
        endif
        if(k_closure_type==1 .and. &
            (.not.ieee_is_finite(k_constant) .or. abs(k_constant)<=1.0d-12))then
            write(*,*) 'FATAL ERROR: fixed antenna k_parallel must be finite and nonzero.'
            write(*,*) 'k_constant [1/m] = ',k_constant
            error stop 58
        endif
        if(k_closure_type==2 .and. len_trim(kapDir)==0)then
            write(*,*) 'FATAL ERROR: local-root closure requires a nonempty kapDir.'
            error stop 64
        endif
    endif
    if(density_floor_fraction<0.0d0 .or. density_floor_fraction>=1.0d0)then
        write(*,*) 'FATAL ERROR: density_floor_fraction must satisfy 0 <= value < 1.'
        error stop 25
    endif
    if(iswitch_analytic_profile<0 .or. iswitch_analytic_profile>3)then
        write(*,*) 'FATAL ERROR: iswitch_analytic_profile must be 0, 1, 2, or 3.'
        error stop 27
    endif
    if(inlet_shape<0.or.inlet_shape>1)error stop 'Unknown inlet_shape'
    if(inlet_shape==1)then
        if(.not.ieee_is_finite(inlet_scale).or.inlet_scale<=0d0)error stop 'Invalid inlet_scale'
        if(iswitch_mirror_mode/=0.or.CrCzType/=2)error stop 'Mapped inlet needs integrated open flow'
        if(iswitch_analytic_profile==1.or.iswitch_analytic_profile==2) &
            error stop 'Incompatible RF density override for mapped inlet'
    endif
    if(pic_initial_beam_fill<0.or.pic_initial_beam_fill>1)then
        error stop 'pic_initial_beam_fill must be 0 or 1'
    endif
    if(iswitch_particle_baffle<0 .or. iswitch_particle_baffle>1)then
        write(*,*) 'FATAL ERROR: iswitch_particle_baffle must be 0 or 1.'
        error stop 26
    endif
    if(Ti_inj_perp<0.0d0 .or. Ti_inj_para<0.0d0)then
        write(*,*) 'FATAL ERROR: injection temperatures must be non-negative.'
        error stop 28
    endif
    if(.not.ieee_is_finite(n0_set) .or. n0_set<=0.0d0 .or. &
        .not.ieee_is_finite(max_density_set) .or. max_density_set<=0.0d0)then
        write(*,*) 'FATAL ERROR: n0_set and max_density_set must be finite and positive.'
        error stop 59
    endif
    if(.not.ieee_is_finite(inlet_background_density) .or. &
        inlet_background_density<=0.0d0)then
        write(*,*) 'FATAL ERROR: inlet_background_density must be finite and positive.'
        error stop 104
    endif
    if(.not.ieee_is_finite(ntar_set) .or. ntar_set<1.0d0 .or. &
        .not.ieee_is_finite(width_ne_r) .or. width_ne_r<=0.0d0 .or. &
        .not.ieee_is_finite(width_ne_z) .or. width_ne_z<=0.0d0 .or. &
        .not.ieee_is_finite(width_ne_source_z) .or. width_ne_source_z<=0.0d0 .or. &
        .not.ieee_is_finite(vz0) .or. &
        .not.ieee_is_finite(z_inject_plane))then
        write(*,*) 'FATAL ERROR: particle source controls must be finite and physically valid.'
        error stop 60
    endif
    if(iswitch_mirror_mode==0 .and. vz0<=0.0d0)then
        write(*,*) 'FATAL ERROR: open-flow inlet drift vz0 must be positive.'
        error stop 60
    endif
    if(CrCzType==2 .and. abs(max_density_set/n0_set-1.0d0)>1.0d-6)then
        write(*,*) 'FATAL ERROR: profile-integrated mode requires max_density_set=n0_set.'
        write(*,*) 'One peak-density convention is required for initial FDFD, PIC weight and inlet flux.'
        error stop 61
    endif
    if(n0_set<=inlet_background_density .or. &
        max_density_set<=inlet_background_density)then
        write(*,*) 'FATAL ERROR: analytic peak densities must exceed the inlet background.'
        write(*,*) 'background, n0_set, max_density_set = ', &
            inlet_background_density,n0_set,max_density_set
        error stop 62
    endif

    if(len_trim(replayFieldDir)==0)replayFieldDir=outputDir
    if(len_trim(replayTrajectoryDir)==0)replayTrajectoryDir=outputDir
    if((iswitch_frozen_field<0 .or. iswitch_frozen_field>1) .or. &
        (dev_only_replay<0 .or. dev_only_replay>1) .or. &
        (iswitch_play_trajectory<0 .or. iswitch_play_trajectory>1))then
        write(*,*) 'FATAL ERROR: frozen/replay switches must be 0 or 1.'
        error stop 105
    endif
    if(replay_max_particles<1 .or. replay_record_stride<1)then
        write(*,*) 'FATAL ERROR: replay_max_particles and replay_record_stride must be positive.'
        error stop 106
    endif

    ! Read the RF-solver selector before provenance validation.  Level 1 adds
    ! the fitted-response file as a required immutable input, so delaying this
    ! namelist read until after record_build_provenance would silently omit its
    ! path and SHA256 from an otherwise reproducible run.
    call fdfd_ini
    call load_and_validate_build_provenance
    call mkdir_if_not_exist
    call archive_input_nml
    call record_build_provenance
    call setRec

    !np_max = 10000 !@namelist

    mi=mass_number*mp
    mass_q_i_05=0.5*mi/qi
    q_mass_i=qi/mi
    coeff_Te_2=me/mi
    coeff_Te_3=8/(3*sqrt(pi))*coeff_Te_2

    trf=1.0d0/frequency
    
    !iswitch_dielectric=3 !@namelist
    !iswitch_T_closure_type = 1 !@namelist
    !k_closure_type=1 !@namelist
    ! k_closure_type=1: fixed antenna k_parallel from k_constant.
    ! k_closure_type=2: immutable local-root table from kapDir; every active
    ! node is checked against the local inverse dispersion before assembly.
    ! Historical value 0 (unbounded, real-only local secant) remains rejected.
    !k_constant=20.0d0 !@namelist
    

    !till_uni = 3.0 !@namelist
    !tipp_uni = 3.0 !@namelist
    !tell_uni = 3.0 !@namelist
    !t2pp_uni = 3.0 !@namelist
    ! eV

    !iswitch_analytic_profile = 1 !@namelist
    ! 0: nothing happens
    ! 1: analytic profile is set in fun_fdfd.f90

    !-----------------------discharge set-------------------------------!
    iswitch_display=1; !1--the running state display on screen; 0--write into a dat file
    
    !iswitch_mcc=1 !@namelist
    !0-monte carlo collsion off, 1-on  !energy conservation

    !iswitch_dielectric= 1: 冷等离子体，包含离子和电子电流
    !                    2: 冷等离子体，仅保留电子电流
    !                    3: 热等离子体，离子动力学 + 电子冷响应
    !                    4: 热等离子体，离子和电子都采用动力学响应
    !iswitch_dielectric=3 !@namelist
    !iswitch_v_closure_type= 0: no drift, vl=0
    !                        1: uniform preset drift, vl=vl_in_FDFD
    !                        2: period-averaged PIC statistic, vl=nu_depo(:,:,6)
    !iswitch_T_closure_type= 0: original temperature closure
    !                        1: uniform preset temperature
    !                        2: period-averaged PIC ion temperature statistic

    use_file_defined_density=0 !0-Gaussian profile; 1- read from file

    !iswitch_antenna_type= 0, single loop
    !                    =-1, left helical
    !                    = 1, right helical
    !                    = 2, half loop
    !                    = 3, Nagoya type-III
    !                    = 4, single-strip right helical quarter turn
    !                    =11, dual-strip right helical half turn
    !                    =12, dual-strip right helical quarter turn
    !iswitch_antenna_type=1 !@namelist

    ! i_switch_power_mode=1: feedback-control the peak antenna current so that
    ! circuit Joule power plus measured PIC ion RF power approaches power.
    ! i_switch_power_mode=0: hold the peak antenna current at irf_set.

    !irf_set=500; !@namelist
    !A    use when i_switch_power_mode=0;

    !resistance=1 !@namelist
    !ohm, antenna resistance,   use when i_switch_power_mode=1;

    iswitch_RF2=0        !0 - swtich off RF2
    irf2_set=1.1*irf_set;         !A


    !i_switch_B0=1: uniform b0_ci you specificly set;
    !           =2: load B0 from txt files;
    !           =3: B0 field generated by coils (subroutine background_b0)
    !i_switch_B0=2 ; !@namelist
    b0_set=1;             !T. Note: used only when i_switch_B0=1, i.e., i_switch_B0=2 or 3--not use;

    i_switch_MHD_Te=0;    !1-te_in_FDFD evolution by MHD; 0-te_in_FDFD evolution only by MCC; 2-constant te_in_FDFD
    Te_set=6;            !eV. Note: use only when i_switch_MHD_Te=2

    !max_density_set=1e19 !@namelist
    !m-3, maxium initial plasma density

    ti_ini=3;            !eV , initial teamperature of ion
    te_ini=3;            !eV

    !vz0=1d1; !@namelist
    !m/s, Ion orientation speed

    !vl_in_FDFD = 5e4 !@namelist

    !n_pic=6 !@namelist
    !total number of picture to record, i.e. record data at every td/n_pic

    !td=3.e-3; !@namelist indirect
    !s
    td = trf*real(runHowManyPeriods,8)
    ! t_power_on=1e-5; !@namelist
    !s
    t_power_on=trf*real(runRFonWhichPeriod,8)
    t_power_end=td*1.1d0
    dt_trf=1.0d-2 ! when zero, choose dt from tau_ion_predicted below
    tau_ion_predicted=1.0d-2 ! s; used to choose dt only when dt_trf=0
    dt_run_fdfd=real(fdfd_update_periods,8)*trf
    t_rec_evolution=1.0d0*trf
    t_rec_trajectory=trf/200.0d0

    if(iswitch_RF_magnetic_field<0.or.iswitch_RF_magnetic_field>1) error stop 'RF magnetic switch must be 0 or 1'
    if(iswitch_RF_magnetic_field==1)then
      if(iswitch_RF2/=0.or.dev_only_replay/=0.or.iswitch_analytic_profile/=0.or.solverType/=1.or. &
         iswitch_frozen_field/=0.or.iswitch_play_trajectory/=0.or. &
         .not.((iswitch_specific_mode==1.and.abs(m_specific)==1).or.iswitch_specific_mode==2)) &
          error stop 'RF B requires online |m|=1 or compatible odd modes'
    endif
    call grid_ini
    if(n_vac==3.and.region9CellAxisConsistent/=1) &
        error stop 'The upstream shoulder needs the compatible PEC cell-material path'
    ! Geometry is read by grid_ini, after fdfd_ini. Validate only now.
    if(region9CellAxisConsistent==1.and.iswitch_wall_expansion/=2)then
      write(*,*)'FATAL: explicit cell-axis geometry opt-in is for the aligned VASIMR step.'
      error stop 250
    endif
    if(region9CellAxisConsistent==1)then
      if(abs((wall_expansion_z-z(1))/dz-dble(nint((wall_expansion_z-z(1))/dz)))>1d-8.or. &
         abs(rp_source/dr-dble(nint(rp_source/dr)))>1d-8.or. &
         abs(rp_max/dr-dble(nint(rp_max/dr)))>1d-8)then
        write(*,*)'FATAL: consistent step cells require aligned radial and axial interfaces.'
        error stop 250
      endif
    endif
    if(region9CutCellInterface>0.and.iswitch_wall_expansion/=2)then
        write(*,*)'FATAL: cut-cell shoulder requires step geometry.'
        error stop 250
    endif
    if(region9CutCellInterface>=3.and.nrp_source<3)then
        write(*,*)'FATAL: plasma-side radial reconstruction requires at least 3 source radial nodes.'
        error stop 250
    endif
    call quanbo_configure_pml_grid
    if(z_inject_plane>0.5d0*huge(1.0d0))z_inject_plane=zs
    call configure_injection_plane_grid
    ! This call establishes antenna geometry and grid indices only.  No Fourier
    ! mode exists yet, so modal source construction must not inspect global m.
    call antenna(.false.)
    
    r_inject_cener=0.0;    !m, rc, central axial position of inject particle    

    !z_inject_cener=-0.17; !@namelist
    !m, zc, central axial position of inject particle   

    !width_ne_r=0.005      !@namelist
    width_ne_source_r=0.005
    r_resonance=r_inject_cener !m, radial resonant position,usually set r_resonance=r_inject_cener
    ! z_resonance=za !@namelist 
    !m,  axial resonant position,usually set z_resonance=za
    
    if(inlet_shape==1.and.0.0051d0*inlet_scale>=rp_source)error stop 'Mapped peak outside inlet'
    if(use_file_defined_density==1)then
        if(inlet_shape==1)error stop 'Cannot combine mapped inlet and file density'
        if(pic_initial_beam_fill==1)error stop 'Beam prefill requires the inlet radial density profile'
        call set_ne_Te_ini_file
    else
        call set_ne_Te_ini
    endif
    
    call mcc_constant
    
    if(i_switch_B0==2)then
        call load_B0
    elseif(i_switch_B0==3)then
        call background_b0
    else
        b0_DC(:,:,1)=0.
        b0_DC(:,:,2)=0.0D0
        b0_DC(:,:,3)=b0_set;
        b0_DC(:,:,4)=b0_set;
    endif
    B_resonance=2*pi*frequency/q_mass_i
    if(.not.ieee_is_finite(B_resonance) .or. B_resonance<=0.0d0)then
        write(*,*) 'FATAL ERROR: computed cold ion resonance field is invalid.'
        error stop 99
    endif
    if(z_resonance<z(1) .or. z_resonance>z(nz))then
        write(*,*) 'FATAL ERROR: z_resonance lies outside the axial grid.'
        write(*,*) 'z(1), z_resonance, z(nz) = ',z(1),z_resonance,z(nz)
        error stop 100
    endif

    I_r=minloc(abs(r_resonance-r),1)
    I_z=minloc(abs(z_resonance-z),1)
    b0_lock_grid_z=z(I_z)
    b0_auto_scale_factor=1.0d0
    b0_total_scale_factor=1.0d0
    if(i_switch_B0==1)then
        ! Preserve the legacy uniform 1 T path exactly.  A uniform field has
        ! no unique axial lock position, so the scaling mode is diagnostic
        ! only and B0_correction_factor retains its historical value zero.
        B0_correction_factor=0.0d0
        b0_lock_B_static_pre_axis=b0_DC(I_r,I_z,4)
    else
        ! The static factor is independent of frequency.  It can freeze the
        ! actual field of a legacy reference case for a genuine fixed-B scan.
        b0_DC=b0_DC*b0_static_scale_factor
        b0_lock_B_static_pre_axis=b0_DC(I_r,I_z,4)
        if(b0_scaling_mode==1)then
            if(.not.ieee_is_finite(b0_lock_B_static_pre_axis) .or. &
                b0_lock_B_static_pre_axis<=tiny(1.0d0))then
                write(*,*) 'FATAL ERROR: background field at the requested lock node is invalid.'
                write(*,*) 'z_grid, B_static = ',b0_lock_grid_z,b0_lock_B_static_pre_axis
                error stop 101
            endif
            b0_auto_scale_factor=B_resonance/b0_lock_B_static_pre_axis
            if(.not.ieee_is_finite(b0_auto_scale_factor) .or. b0_auto_scale_factor<=0.0d0)then
                write(*,*) 'FATAL ERROR: automatic B0 resonance scale is invalid.'
                error stop 102
            endif
        endif
        b0_total_scale_factor=b0_static_scale_factor*b0_auto_scale_factor
        B0_correction_factor=b0_total_scale_factor
        b0_DC=b0_DC*b0_auto_scale_factor
    endif
    if(.not.all(ieee_is_finite(b0_DC)))then
        write(*,*) 'FATAL ERROR: scaled background field contains nonfinite values.'
        error stop 103
    endif
    ! Axisymmetry requires Br(r=0)=0.  Some imported field maps retain a small
    ! interpolation residue on the axis, which otherwise creates a preferred
    ! transverse direction in the particle mover.
    b0_DC(1,:,1)=0.0d0
    b0_DC(1,:,4)=abs(b0_DC(1,:,3))
    b0_lock_B_post_axis=b0_DC(I_r,I_z,4)
    bz_max=maxval(b0_DC(1:2,1:nz,4))
    I_z=maxloc(b0_DC(1,1:nz,3),1)
    zBPeak=z(I_z)
    call setup_baffle
    I_z=minloc(abs(z-z_inject_plane),1)
    mirror_B_source=max(b0_DC(1,I_z,4),1.0d-30)
    mirror_B_peak=max(maxval(b0_DC(1:2,I_z:nz,4)),mirror_B_source)
    mirror_ratio_axis=mirror_B_peak/mirror_B_source
    i2=maxloc(b0_DC(1,I_z:nz,4),1)+I_z-1
    mirror_diagnostic_z=max(z_inject_plane,z(i2))
    if(export_real_B0==1)call record_real_B0
    

    te_ave=te_ini
    ti_ave=ti_ini
    te_2D=te_ini
    te_mhd=te_ini
    om=2*pi*frequency;
    omc2=(om/c)*(om/c)
    iom=i*om*mu0
    
    if(i_switch_power_mode==0)then
        i_now=irf_set
    else
        ! The controller uses peak sinusoidal current:
        ! <I(t)^2> = I_peak^2/2.
        select case(initial_Irf_type)
        case(0)
            i_now=irf_set
        case(1)
            ! Initial plasma loading is estimated equal to circuit resistance.
            i_now=sqrt(power/resistance)
        case(2)
            i_now=sqrt(2.0d0*power/(resistance+initial_loading_guess))
        end select
    endif
    power_control_requested_current=i_now

    power_Joule=0.5D0*i_now**2*resistance;  ! W  (峰值电流，时均欧姆功率带 0.5)
    nn=max_density_set*0.01;
    
    if(tau_ion_predicted>td)tau_ion_predicted=td !when tau_ion>td, use td
    total_cycles=tau_ion_predicted/trf
    if(dt_trf<1.0d-10)then
        !set dt (Trf), according to the nature of energy conservation (loss <1%) in the RK4 format
        if(total_cycles<50.0d0)then
            dt_trf=5.0d-2
        elseif(total_cycles<1200.0d0)then
            dt_trf=2.5d-2
        elseif(total_cycles<1.5d5)then
            dt_trf=1.0d-2
        elseif(total_cycles<1.5d6)then
            dt_trf=5.0d-3
        else
            dt_trf=2.5d-3
        endif
    endif

    ! All supported particle steps are an integer subdivision of one RF
    ! period.  Snap to that exact ratio once, then schedule every periodic
    ! event with integer step counts rather than MOD(t,period).
    steps_per_rf_period=nint(1.0d0/dt_trf)
    if(steps_per_rf_period<1 .or. &
        abs(real(steps_per_rf_period,8)*dt_trf-1.0d0)>1.0d-12)then
        write(*,*) 'FATAL ERROR: dt_trf must divide one RF period into an integer number of steps.'
        write(*,*) 'dt_trf, nearest steps/period = ',dt_trf,steps_per_rf_period
        error stop 32
    endif
    dt_trf=1.0d0/real(steps_per_rf_period,8)
    dt=trf/real(steps_per_rf_period,8)

    schedule_steps_8=int(runHowManyPeriods,8)*int(steps_per_rf_period,8)
    if(schedule_steps_8>int(huge(total_run_steps),8))then
        write(*,*) 'FATAL ERROR: requested run exceeds the integer step counter range.'
        error stop 33
    endif
    total_run_steps=int(schedule_steps_8,4)

    schedule_steps_8=int(diagnostic_interval_periods,8)*int(steps_per_rf_period,8)
    if(schedule_steps_8>int(huge(diagnostic_interval_steps),8))error stop 34
    diagnostic_interval_steps=int(schedule_steps_8,4)
    if(i_switch_power_mode==1)then
        schedule_steps_8=int(matching_loading_resolution,8)*int(steps_per_rf_period,8)
    else
        schedule_steps_8=int(power_window_periods,8)*int(steps_per_rf_period,8)
    endif
    if(schedule_steps_8>int(huge(power_window_steps),8))error stop 35
    power_window_steps=int(schedule_steps_8,4)

    performance_interval_steps=steps_per_rf_period
    fdfd_interval_steps=max(1,nint(dt_run_fdfd/dt))
    rec_evolution_steps=max(1,nint(t_rec_evolution/dt))
    rec_trajectory_steps=max(1,nint(t_rec_trajectory/dt))

    schedule_steps_8=int(runRFonWhichPeriod,8)*int(steps_per_rf_period,8)
    if(schedule_steps_8>int(huge(rf_power_on_step),8))error stop 36
    rf_power_on_step=int(schedule_steps_8,4)
    ! t_power_end is 11/10 of td; this integer expression preserves the
    ! original strict t<t_power_end condition without floating-point tests.
    schedule_steps_8=(11_8*int(total_run_steps,8)-1_8)/10_8
    if(schedule_steps_8>int(huge(rf_power_end_step),8))error stop 37
    rf_power_end_step=int(schedule_steps_8,4)

    ! Reconstruct reported physical times from the exact integer schedule.
    td=real(total_run_steps,8)*dt
    t_power_on=real(rf_power_on_step,8)*dt
    t_power_end=1.1d0*td

    if(iswitch_mirror_mode==1)then
        call configure_fixed_mirror_particles
    else
        call configure_variable_particles
    endif
    call allocate_particle_arrays
    ! A development replay overwrites frequency and B after initialize;
    ! writing the NML field here would create a stale/misleading summary.
    if(dev_only_replay==0)call record_physical_configuration(z_resonance)
    
    vi_ex=sqrt(qe_abs*ti_ini/mi);     ! one-component thermal speed used in legacy outputs
    ve_ex=sqrt(qe_abs*te_ini/me);     !expectation of ve :  average speed

    vi_ex_inj_perp=sqrt(qe_abs*Ti_inj_perp/mi);
    vi_ex_inj_para=sqrt(qe_abs*Ti_inj_para/mi);

    ek_ion_2D=ti_ini*1.5
    ek_ion_2D_r=ek_ion_2D/1.5
    t_rec_profiles=td/real(n_pic,8)


    call rec_para
    call record_profile_schema
    open (unit=42,file=trim(outputDir)//trim('1time_average.dat'),status='replace',iostat=ierror)
    open (unit=43,file=trim(outputDir)//trim('1time_trajectory.dat'),status='replace',iostat=ierror)
    if(iswitch_log==1)then
        open (unit=44,file=trim(outputDir)//trim('1loading_history.dat'),status='replace',iostat=ierror)
        close(44)
        open (unit=45,file=trim(outputDir)//trim('1performance_history.dat'),status='replace',iostat=ierror)
        close(45)
    endif

    if (iswitch_analytic_profile >= 1 .and. iswitch_analytic_profile <= 3) then
        call presetDensityProfile
    end if
    ni_in_FDFD=ni
    if(iswitch_analytic_profile==1 .or. iswitch_analytic_profile==2)then
        ni_in_FDFD=ni_read
    elseif(iswitch_analytic_profile==3 .and. iz_inject_plane>1)then
        ni_in_FDFD(:,1:iz_inject_plane)=ni_read(:,1:iz_inject_plane)
    endif

    if (dev_Only4CalMag==1) then
        stop 'Only for calculating magnetic field, stop after background_b0'
    end if
    
    if ((iswitch_dielectric == 3 .or. iswitch_dielectric == 4) .and. k_closure_type == 2) call readKapFromFile
end subroutine initialize

subroutine configure_injection_plane_grid
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: nearest_offset
    real*8 :: z_grid_node,alignment_tolerance,axial_scale

    if(z_inject_plane<zs .or. z_inject_plane>=zd)then
        write(*,*) 'FATAL ERROR: z_inject_plane must lie inside [zs,zd).'
        write(*,*) 'zs, z_inject_plane, zd = ',zs,z_inject_plane,zd
        error stop 75
    endif

    nearest_offset=nint((z_inject_plane-zs)/dz)
    iz_inject_plane=nearest_offset+1
    if(iz_inject_plane<1 .or. iz_inject_plane>=nz)then
        write(*,*) 'FATAL ERROR: z_inject_plane does not map to a valid inlet grid node.'
        write(*,*) 'z_inject_plane, iz_inject_plane, nz = ', &
            z_inject_plane,iz_inject_plane,nz
        error stop 75
    endif

    z_grid_node=z(iz_inject_plane)
    axial_scale=max(1.0d0,abs(zs),abs(zd),abs(z_inject_plane), &
        abs(dz)*real(nz-1,8),tiny(1.0d0))
    alignment_tolerance=64.0d0*epsilon(1.0d0)*axial_scale
    if(abs(z_inject_plane-z_grid_node)>alignment_tolerance)then
        write(*,*) 'FATAL ERROR: z_inject_plane must coincide with an axial grid node.'
        write(*,*) 'PIC, density, electrostatic and FDFD domains require one shared inlet node.'
        write(*,*) 'requested z, nearest grid z, difference, tolerance = ', &
            z_inject_plane,z_grid_node,z_inject_plane-z_grid_node,alignment_tolerance
        error stop 76
    endif

    ! Snap away harmless decimal-input roundoff after the strict check.  For the
    ! legacy inlet z_inject_plane=zs this gives index 1 and pic_axial_length=zl.
    z_inject_plane=z_grid_node
    pic_axial_length=zd-z_inject_plane
    if(.not.ieee_is_finite(pic_axial_length) .or. pic_axial_length<=0.0d0)then
        write(*,*) 'FATAL ERROR: effective PIC axial length must be finite and positive.'
        write(*,*) 'iz_inject_plane, z_inject_plane, pic_axial_length = ', &
            iz_inject_plane,z_inject_plane,pic_axial_length
        error stop 77
    endif

    if(iswitch_display/=0)then
        write(*,"('PIC inlet: iz=',i0,', z=',es13.5,' m, effective length=',es13.5,' m')") &
            iz_inject_plane,z_inject_plane,pic_axial_length
    endif
end subroutine configure_injection_plane_grid

subroutine setup_baffle
    use the_whole_varibles
    implicit none
    integer*4 :: iz_b1, iz_b2

    if(iswitch_baffle/=1 .and. iswitch_particle_baffle/=1)return

    if(iswitch_zBaffle==0)then
        zBaffle=zBPeak
    endif

    if(dzBaffle<=0.0d0)dzBaffle=dz
    zBaffle=max(zs,min(zd,zBaffle))
    if(rBaffle<0.0d0)rBaffle=rp
    rBaffle=max(rs,min(rd,rBaffle))

    call find_baffle_z_indices(iz_b1,iz_b2)
    if(iswitch_display/=0)then
        if(iswitch_zBaffle==0)then
            write(*,"('Baffle: auto z=',f10.5,' m, dz=',f10.5,' m, r=',f10.5,' m, iz=',i0,'...',i0)") &
                zBaffle,dzBaffle,rBaffle,iz_b1,iz_b2
        else
            write(*,"('Baffle: nml  z=',f10.5,' m, dz=',f10.5,' m, r=',f10.5,' m, iz=',i0,'...',i0)") &
                zBaffle,dzBaffle,rBaffle,iz_b1,iz_b2
        endif
    endif
end subroutine setup_baffle

subroutine record_real_B0
    use hypic_formats, only: hypic_runtime_format
    use the_whole_varibles
    implicit none

    open (unit=107,file=trim(outputDir)//trim('B0_real_load.txt'),status='unknown',iostat=ierror)
    write (107,hypic_runtime_format(nr,"(e12.4,' ')"))b0_DC(1:nr,1:nz,1)
    write (107,hypic_runtime_format(nr,"(e12.4,' ')"))b0_DC(1:nr,1:nz,3)
    close (107)
end subroutine record_real_B0

subroutine record_physical_configuration(z_requested)
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    real*8, intent(in) :: z_requested
    integer :: iu,profile_unit,kz,run_first,run_last,nroots,nintervals
    integer :: nactive_roots,nactive_intervals,axis_resonant_everywhere
    integer :: auto_lock_applied,scaling_mode_effective,active_flag
    integer :: io_status
    real*8 :: bscale,btol,ztol,y1,y2,zroot,b_requested,b_antenna
    real*8 :: ratio_requested,ratio_antenna,ratio_lock,nan_value
    real*8 :: particle_rate,flux_integral_rate,sccm_particle_rate
    real*8 :: particles_per_sccm,omega_ci,omega_ratio,antenna_b_slope
    real*8 :: antenna_b_normalized_slope
    real*8, allocatable :: roots(:),interval_start(:),interval_end(:)
    character(len=64) :: key

    allocate(roots(nz),interval_start(nz),interval_end(nz))
    roots=0.0d0
    interval_start=0.0d0
    interval_end=0.0d0
    nroots=0
    nintervals=0
    nan_value=ieee_value(0.0d0,ieee_quiet_nan)
    bscale=max(B_resonance,maxval(abs(b0_DC(1,1:nz,4))))
    btol=max(1.0d-12,1.0d-10*bscale)
    ztol=max(1.0d-12,1.0d-9*max(abs(dz),1.0d-12))

    ! Exact-node roots are grouped first.  A run of two or more resonant
    ! nodes is a finite interval, not nz independent roots (important for a
    ! uniform field with B=B_resonance).
    kz=1
    do while(kz<=nz)
        if(abs(b0_DC(1,kz,4)-B_resonance)<=btol)then
            run_first=kz
            run_last=kz
            do while(run_last<nz)
                if(abs(b0_DC(1,run_last+1,4)-B_resonance)>btol)exit
                run_last=run_last+1
            enddo
            if(run_last==run_first)then
                call add_root(z(run_first))
            else
                nintervals=nintervals+1
                interval_start(nintervals)=z(run_first)
                interval_end(nintervals)=z(run_last)
            endif
            kz=run_last+1
        else
            kz=kz+1
        endif
    enddo

    ! Strict sign changes supply the linearly interpolated roots between
    ! nodes.  Intervals and exact-node roots above cannot be duplicated here.
    do kz=1,nz-1
        y1=b0_DC(1,kz,4)-B_resonance
        y2=b0_DC(1,kz+1,4)-B_resonance
        if(abs(y1)>btol .and. abs(y2)>btol .and. y1*y2<0.0d0)then
            zroot=z(kz)-y1*(z(kz+1)-z(kz))/(y2-y1)
            call add_root(zroot)
        endif
    enddo
    call sort_roots

    nactive_roots=0
    do kz=1,nroots
        if(roots(kz)>=z_inject_plane-ztol .and. roots(kz)<=z(nz)+ztol) &
            nactive_roots=nactive_roots+1
    enddo
    nactive_intervals=0
    do kz=1,nintervals
        if(interval_end(kz)>=z_inject_plane-ztol .and. &
            interval_start(kz)<=z(nz)+ztol)nactive_intervals=nactive_intervals+1
    enddo
    axis_resonant_everywhere=0
    if(nintervals==1 .and. interval_start(1)<=z(1)+ztol .and. &
        interval_end(1)>=z(nz)-ztol)axis_resonant_everywhere=1

    b0_resonance_root_count=nroots
    b0_resonance_active_root_count=nactive_roots
    b0_resonant_interval_count=nintervals
    b0_nearest_root_requested=nearest_resonance_location(z_requested)
    b0_nearest_root_antenna=nearest_resonance_location(za)
    b_requested=axis_interpolate(z_requested)
    b_antenna=axis_interpolate(za)
    ratio_requested=safe_ratio(B_resonance,b_requested)
    ratio_antenna=safe_ratio(B_resonance,b_antenna)
    ratio_lock=safe_ratio(B_resonance,b0_lock_B_post_axis)
    if(nza<=1)then
        antenna_b_slope=(b0_DC(1,2,4)-b0_DC(1,1,4))/dz
    elseif(nza>=nz)then
        antenna_b_slope=(b0_DC(1,nz,4)-b0_DC(1,nz-1,4))/dz
    else
        antenna_b_slope=(b0_DC(1,nza+1,4)-b0_DC(1,nza-1,4))/(2.0d0*dz)
    endif
    antenna_b_normalized_slope=safe_ratio(antenna_b_slope,b_antenna)

    auto_lock_applied=0
    scaling_mode_effective=0
    if(i_switch_B0/=1)then
        scaling_mode_effective=b0_scaling_mode
        if(b0_scaling_mode==1)auto_lock_applied=1
    endif
    ! Injection count includes importance oversampling; report physical ions.
    particle_rate=deltaN_real*n_macro/dt/radial_weighting_source_multiplier
    flux_integral_rate=n0_set*source_effective_area*inlet_flux_speed
    ! Ion-equivalent flow only: Ilin reports neutral gas feed, so equality
    ! requires an explicit 100% ionisation/throughput assumption.
    particles_per_sccm=101325.0d0*(1.0d-6/60.0d0)/(kB*273.15d0)
    sccm_particle_rate=particle_rate/particles_per_sccm

    open(newunit=iu,file=trim(outputDir)//'1physical_configuration.dat', &
        status='replace',action='write',iostat=io_status)
    if(io_status/=0)then
        write(*,*) 'FATAL ERROR: cannot write 1physical_configuration.dat.'
        error stop 104
    endif
    write(iu,'(a)') '# VASIMR static physical configuration, schema 1'
    write(iu,'(a)') '# Cold roots use axis |B| and linear interpolation.'
    write(iu,'(a)') '# Warm-ion/Doppler absorption must still be interpreted with ' // &
        'zeta=(omega-k_parallel*v_parallel-Omega_i)/(k_parallel*vth_parallel).'
    write(iu,'(a)') '# ion_equivalent_sccm assumes 273.15 K, 1 atm and 100% conversion of neutral feed into modeled ions.'
    write(iu,'(a,i0)') 'schema=',1
    write(iu,'(a,es26.17e3)') 'frequency_Hz=',frequency
    write(iu,'(a,i0)') 'mirror_mode=',iswitch_mirror_mode
    write(iu,'(a,es26.17e3)') 'omega_radps=',2.0d0*pi*frequency
    write(iu,'(a,i0)') 'dielectric_model=',iswitch_dielectric
    write(iu,'(a,i0)') 'k_parallel_closure_type=',k_closure_type
    write(iu,'(a,es26.17e3)') 'antenna_k_parallel_m-1=',k_constant
    write(iu,'(a,i0)') 'rf_magnetic_field=',iswitch_RF_magnetic_field
    write(iu,'(a,i0)') 'rf_ion_sck2=',quanboIonSck2
    write(iu,'(a,3(1x,i0))') 'rf_first_last_stride=',m_start,m_end,m_delta
    write(iu,'(a,i0)') 'antenna_type=',iswitch_antenna_type
    write(iu,'(a,es26.17e3)') 'antenna_requested_peak_current_A=',irf_set
    write(iu,'(a,i0)') 'antenna_power_control_mode=',i_switch_power_mode
    write(iu,'(a,es26.17e3)') 'antenna_target_total_power_W=',power
    write(iu,'(a,es26.17e3)') 'external_circuit_resistance_ohm=',resistance
    write(iu,'(a,i0)') 'matching_loading_resolution_periods=',matching_loading_resolution
    write(iu,'(a,i0)') 'fdfd_update_periods=',fdfd_update_periods
    write(iu,'(a,es26.17e3)') 'match_loading_tau_periods=',match_loading_tau
    write(iu,'(a,i0)') 'initial_Irf_type=',initial_Irf_type
    write(iu,'(a,es26.17e3)') 'initial_loading_guess_ohm=',initial_loading_guess
    write(iu,'(a)') 'antenna_power_feedback=PIC_ion_RF_power_window'
    write(iu,'(a,i0)') 'refine_T_before_diel_type=',refine_T_before_diel_type
    write(iu,'(a,es26.17e3)') 'anisotropy_limit=',anisotropy_limit
    write(iu,'(a)') 'loading_definition=2P_over_requested_peak_current_squared'
    write(iu,'(a)') 'antenna_source_norm_history=1antenna_source_history.dat'
    write(iu,'(a)') 'antenna_source_norm_definition=2pi_integral_abs_Jm_squared_r_dr_dz_at_unit_peak_current'
    write(iu,'(a)') 'antenna_source_norm_unit=A2_per_m_at_1A_peak'
    if(any(iswitch_antenna_type==[11,12]))then
        write(iu,'(a)') 'antenna_current_convention=series_dual_strip_same_peak_current_per_strip'
    else
        write(iu,'(a)') 'antenna_current_convention=legacy_single_port_peak_current'
    endif
    write(iu,'(a,i0)') 'fdfd_m_start=',m_start
    write(iu,'(a,i0)') 'fdfd_m_end=',m_end
    write(iu,'(a,i0)') 'fdfd_m_delta=',m_delta
    write(iu,'(a,i0)') 'rf_field_solver_type=',solverType
    write(iu,'(a,i0)') 'quanbo_physics_level=',quanboPhysicsLevel
    write(iu,'(a,i0)') 'quanbo_full_access=',quanboFullAccess
    write(iu,'(a,i0)') 'region9_cut_cell_interface=',region9CutCellInterface
    write(iu,'(a,i0)') 'region9_cell_axis_consistent=',region9CellAxisConsistent
    write(iu,'(a,l1)') 'consistent_primal_cell_material=',rf_cell_material_active()
    write(iu,'(a,l1)') 'regular_first_cell_pole=',rf_regular_pole_active()
    write(iu,'(a,l1)') 'matched_ion_eplus_channel=',rf_split_ion_plus_active()
    write(iu,'(a,l1)') 'cell_integrated_eplus_projection=',rf_weak_eplus_active()
    write(iu,'(a)') 'dev_rf_jz_snapshot='//trim(dev_rf_jz_snapshot)
    write(iu,'(a,i0)') 'quanbo_open_boundary=',quanboOpenBoundary
    write(iu,'(a,i0)') 'quanbo_pml_requested_cells_per_side=',quanboPmlCells
    write(iu,'(a,i0)') 'quanbo_pml_cells_per_side=',quanboPmlEffectiveCells
    write(iu,'(a,es25.17)') 'quanbo_pml_max_physical_thickness_m=',quanboPmlMaxThickness
    write(iu,'(a,i0)') 'quanbo_pml_polynomial_order=',quanboPmlOrder
    write(iu,'(a,es25.17)') 'quanbo_pml_max_imaginary_stretch=',quanboPmlStrength
    if(solverType==1 .and. quanboOpenBoundary==1)then
        write(iu,'(a,es25.17)') 'quanbo_pml_physical_z_min_m=',z(quanboPmlEffectiveCells+1)
        write(iu,'(a,es25.17)') 'quanbo_pml_physical_z_max_m=',z(nz-quanboPmlEffectiveCells)
    endif
    write(iu,'(a,i0)') 'quanbo_assume_zero_parallel_flow=',quanboAssumeZeroParallelFlow
    write(iu,'(a,i0)') 'quanbo_cold_limit_test=',quanboColdLimitTest
    write(iu,'(a,i0)') 'quanbo_require_statistical_ion_closure=', &
        quanboRequireStatisticalIonClosure
    write(iu,'(a,i0)') 'quanbo_kinetic_Eminus=',iswitch_kinetic_Eminus
    write(iu,'(a,i0)') 'quanbo_electron_landau=',iswitch_electron_landau
    write(iu,'(a,i0)') 'quanbo_linear_solver=',quanboLinearSolver
    write(iu,'(a,i0)') 'quanbo_gmres_restart=',quanboGmresRestart
    write(iu,'(a,i0)') 'quanbo_gmres_max_iterations=',quanboGmresMaxIterations
    write(iu,'(a,es26.17e3)') 'quanbo_gmres_tolerance=',quanboGmresTolerance
    write(iu,'(a,es26.17e3)') 'quanbo_max_out_of_band_energy_fraction=', &
        quanboMaxOutOfBandEnergyFraction
    write(iu,'(a,es26.17e3)') 'ion_q_over_m_Cpkg=',q_mass_i
    write(iu,'(a,es26.17e3)') 'ion_mass_kg=',mi
    write(iu,'(a,es26.17e3)') 'peak_density_m-3=',max_density_set
    write(iu,'(a,es26.17e3)') 'source_peak_density_m-3=',n0_set
    write(iu,'(a,es26.17e3)') 'inlet_background_density_m-3=',inlet_background_density
    if(pic_initial_beam_fill==1)write(iu,'(a,i0)') 'pic_initial_beam_fill=',pic_initial_beam_fill
    write(iu,'(a,i0)') 'fdfd_target_profile_mode=',iswitch_analytic_profile
    if(iswitch_analytic_profile==3)then
        write(iu,'(a)') 'fdfd_upstream_target=flux_mapped_analytic'
        write(iu,'(a,es26.17e3)') 'fdfd_upstream_vparallel_mps=',vl_in_FDFD
        write(iu,'(a,es26.17e3)') 'fdfd_upstream_ti_parallel_eV=',till_uni
        write(iu,'(a,es26.17e3)') 'fdfd_upstream_ti_perpendicular_eV=',tipp_uni
        write(iu,'(a,es26.17e3)') 'fdfd_upstream_te_parallel_eV=',tell_uni
        write(iu,'(a,es26.17e3)') 'fdfd_upstream_te_perpendicular_eV=',t2pp_uni
    endif
    write(iu,'(a,es26.17e3)') 'macro_particle_weight=',n_macro
    write(iu,'(a,es26.17e3)') 'initial_macro_particle_target=',ntar_set
    write(iu,'(a,i0)') 'radial_weighting_mode=',radial_weighting_mode
    write(iu,'(a,es26.17e3)') 'radial_weighting_alpha=',radial_weighting_alpha
    write(iu,'(a,es26.17e3)') 'radial_weighting_radius_m=',radial_weighting_radius
    write(iu,'(a,es26.17e3)') 'radial_weighting_initial_multiplier=',radial_weighting_initial_multiplier
    write(iu,'(a,es26.17e3)') 'radial_weighting_source_multiplier=',radial_weighting_source_multiplier
    write(iu,'(a,es26.17e3)') 'closure_min_effective_particles=',closure_min_effective_particles
    write(iu,'(a,i0)') 'macro_particle_capacity=',np_max
    write(iu,'(a,es26.17e3)') 'injection_T_parallel_eV=',Ti_inj_para
    write(iu,'(a,es26.17e3)') 'injection_T_perpendicular_eV=',Ti_inj_perp
    write(iu,'(a,es26.17e3)') 'requested_injection_drift_mps=',vz0
    write(iu,'(a,i0)') 'grid_nr=',nr
    write(iu,'(a,i0)') 'grid_nz=',nz
    write(iu,'(a,es26.17e3)') 'plasma_radius_m=',rp
    if(n_vac==3)then
        write(iu,'(a,es26.17e3)') 'wall_contraction_z_m=',wall_contraction_z
        write(iu,'(a,es26.17e3)') 'inlet_bore_radius_m=',r_vac(1)
        write(iu,'(a,es26.17e3)') 'throat_bore_radius_m=',r_vac(2)
        write(iu,'(a,es26.17e3)') 'wall_expansion_z_m=',wall_expansion_z
        write(iu,'(a,es26.17e3)') 'outlet_bore_radius_m=',r_vac(3)
        if(inlet_shape==0)write(iu,'(a,es26.17e3)') 'inlet_gaussian_width_m=',width_ne_r
    endif
    write(iu,'(a,i0)') 'inlet_shape=',inlet_shape
    if(inlet_shape==1)then
        write(iu,'(a,es26.17e3)') 'inlet_scale=',inlet_scale
        write(iu,'(a,es26.17e3)') 'inlet_peak_radius_m=',0.0051d0*inlet_scale
        write(iu,'(a,es26.17e3)') 'inlet_axis_density_m3=',inlet_background_density+ &
            (n0_set-inlet_background_density)*inlet_profile(0d0)
    endif
    write(iu,'(a,es26.17e3)') 'radial_domain_end_m=',rd
    write(iu,'(a,es26.17e3)') 'axial_domain_start_m=',zs
    write(iu,'(a,es26.17e3)') 'axial_domain_end_m=',zd
    write(iu,'(a,es26.17e3)') 'cold_resonance_B_T=',B_resonance
    write(iu,'(a,i0)') 'i_switch_B0=',i_switch_B0
    write(iu,'(a)') 'b0_input_path='//trim(b0Dir)
    write(iu,'(a)') 'b0_input_sha256='//trim(b0_resource_sha256)
    write(iu,'(a)') 'kap_input_path='//trim(kapDir)
    write(iu,'(a)') 'kap_input_sha256='//trim(kap_resource_sha256)
    write(iu,'(a)') 'plasma_load_input_path='//trim(plasmaLoadDir)
    write(iu,'(a)') 'plasma_load_input_sha256='//trim(plasma_load_resource_sha256)
    if(solverType==1 .and. quanboPhysicsLevel>=1)then
        write(iu,'(a)') 'quanbo_fit_input_path='//trim(quanboFitFile)
        write(iu,'(a)') 'quanbo_fit_input_sha256='//trim(quanbo_fit_resource_sha256)
    endif
    if(solverType==1 .and. quanboPhysicsLevel==2 .and. iswitch_electron_landau==1)then
        write(iu,'(a)') 'quanbo_electron_fit_input_path='//trim(quanboElectronLandauFitFile)
        write(iu,'(a)') 'quanbo_electron_fit_input_sha256='// &
            trim(quanbo_electron_fit_resource_sha256)
    endif
    write(iu,'(a,i0)') 'b0_scaling_mode_requested=',b0_scaling_mode
    write(iu,'(a,i0)') 'b0_scaling_mode_effective=',scaling_mode_effective
    write(iu,'(a,i0)') 'auto_lock_applied=',auto_lock_applied
    write(iu,'(a,es26.17e3)') 'b0_static_scale_factor=',b0_static_scale_factor
    write(iu,'(a,es26.17e3)') 'b0_auto_scale_factor=',b0_auto_scale_factor
    write(iu,'(a,es26.17e3)') 'b0_total_scale_factor=',b0_total_scale_factor
    write(iu,'(a,es26.17e3)') 'requested_z_resonance_m=',z_requested
    write(iu,'(a,es26.17e3)') 'lock_grid_z_m=',b0_lock_grid_z
    write(iu,'(a,es26.17e3)') 'lock_B_static_pre_axis_T=',b0_lock_B_static_pre_axis
    write(iu,'(a,es26.17e3)') 'lock_B_post_axis_T=',b0_lock_B_post_axis
    write(iu,'(a,es26.17e3)') 'lock_omega_over_omega_ci=',ratio_lock
    write(iu,'(a,es26.17e3)') 'requested_B_interpolated_T=',b_requested
    write(iu,'(a,es26.17e3)') 'requested_omega_over_omega_ci=',ratio_requested
    write(iu,'(a,es26.17e3)') 'antenna_center_z_m=',za
    write(iu,'(a,es26.17e3)') 'antenna_center_B_interpolated_T=',b_antenna
    write(iu,'(a,es26.17e3)') 'antenna_center_omega_over_omega_ci=',ratio_antenna
    write(iu,'(a,es26.17e3)') 'antenna_center_B_slope_Tpm=',antenna_b_slope
    write(iu,'(a,es26.17e3)') 'antenna_center_normalized_B_slope_pm-1=',antenna_b_normalized_slope
    write(iu,'(a,i0)') 'cold_root_count_full_domain=',nroots
    write(iu,'(a,i0)') 'cold_root_count_active_pic=',nactive_roots
    write(iu,'(a,i0)') 'cold_resonant_interval_count_full_domain=',nintervals
    write(iu,'(a,i0)') 'cold_resonant_interval_count_active_pic=',nactive_intervals
    write(iu,'(a,i0)') 'axis_resonant_everywhere=',axis_resonant_everywhere
    write(iu,'(a,es26.17e3)') 'nearest_cold_resonance_to_requested_m=',b0_nearest_root_requested
    write(iu,'(a,es26.17e3)') 'nearest_cold_resonance_to_antenna_m=',b0_nearest_root_antenna
    do kz=1,nroots
        write(key,'("cold_root_",i0,"_m=")') kz
        write(iu,'(a,es26.17e3)') trim(key),roots(kz)
    enddo
    do kz=1,nintervals
        write(key,'("cold_interval_",i0,"_start_m=")') kz
        write(iu,'(a,es26.17e3)') trim(key),interval_start(kz)
        write(key,'("cold_interval_",i0,"_end_m=")') kz
        write(iu,'(a,es26.17e3)') trim(key),interval_end(kz)
    enddo
    write(iu,'(a,es26.17e3)') 'pic_source_z_m=',z_inject_plane
    write(iu,'(a,es26.17e3)') 'inlet_flux_speed_mps=',inlet_flux_speed
    write(iu,'(a,es26.17e3)') 'source_effective_area_m2=',source_effective_area
    write(iu,'(a,es26.17e3)') 'modeled_ion_rate_per_s=',particle_rate
    write(iu,'(a,es26.17e3)') 'flux_integral_ion_rate_per_s=',flux_integral_rate
    write(iu,'(a,es26.17e3)') 'particles_per_sccm_0C_1atm=',particles_per_sccm
    write(iu,'(a,es26.17e3)') 'ion_equivalent_sccm_0C_1atm=',sccm_particle_rate
    write(iu,'(a,es26.17e3)') 'requested_run_duration_s=',td
    write(iu,'(a,i0)') 'requested_run_periods=',runHowManyPeriods
    close(iu)

    open(newunit=profile_unit,file=trim(outputDir)//'1b0_axis_profile.dat', &
        status='replace',action='write',iostat=io_status)
    if(io_status/=0)then
        write(*,*) 'FATAL ERROR: cannot write 1b0_axis_profile.dat.'
        error stop 105
    endif
    write(profile_unit,'(a)') '# z_m Bz_T Babs_T omega_ci_radps omega_over_omega_ci cold_residual_T active_pic'
    do kz=1,nz
        omega_ci=q_mass_i*b0_DC(1,kz,4)
        omega_ratio=safe_ratio(2.0d0*pi*frequency,omega_ci)
        active_flag=0
        if(z(kz)>=z_inject_plane-ztol)active_flag=1
        write(profile_unit,'(6(es26.17e3,1x),i0)') z(kz),b0_DC(1,kz,3),b0_DC(1,kz,4), &
            omega_ci,omega_ratio,b0_DC(1,kz,4)-B_resonance,active_flag
    enddo
    close(profile_unit)

    if(iswitch_display/=0)then
        write(*,'(a,i0,a,i0,a,es11.3,a,i0,a,i0)') &
            ' B0 scan mode requested/effective=',b0_scaling_mode,'/',scaling_mode_effective, &
            ', total scale=',b0_total_scale_factor,', cold roots full/active=',nroots,'/',nactive_roots
        write(*,'(a,es11.3,a,es11.3)') ' Modeled ion rate=',particle_rate, &
            ' 1/s, ion-equivalent sccm=',sccm_particle_rate
    endif

    deallocate(roots,interval_start,interval_end)

contains

    subroutine add_root(value)
        real*8, intent(in) :: value
        integer :: kr
        do kr=1,nroots
            if(abs(roots(kr)-value)<=ztol)return
        enddo
        nroots=nroots+1
        roots(nroots)=value
    end subroutine add_root

    subroutine sort_roots
        integer :: ia,ib
        real*8 :: temp
        do ia=2,nroots
            temp=roots(ia)
            ib=ia-1
            do while(ib>=1)
                if(roots(ib)<=temp)exit
                roots(ib+1)=roots(ib)
                ib=ib-1
            enddo
            roots(ib+1)=temp
        enddo
    end subroutine sort_roots

    real*8 function axis_interpolate(z_query)
        real*8, intent(in) :: z_query
        real*8 :: fraction
        integer :: kz
        if(z_query<=z(1))then
            axis_interpolate=b0_DC(1,1,4)
            return
        elseif(z_query>=z(nz))then
            axis_interpolate=b0_DC(1,nz,4)
            return
        endif
        do kz=1,nz-1
            if(z_query>=z(kz) .and. z_query<=z(kz+1))then
                fraction=(z_query-z(kz))/(z(kz+1)-z(kz))
                axis_interpolate=(1.0d0-fraction)*b0_DC(1,kz,4)+ &
                    fraction*b0_DC(1,kz+1,4)
                return
            endif
        enddo
        axis_interpolate=nan_value
    end function axis_interpolate

    real*8 function safe_ratio(numerator,denominator)
        real*8, intent(in) :: numerator,denominator
        if(ieee_is_finite(denominator) .and. abs(denominator)>tiny(1.0d0))then
            safe_ratio=numerator/denominator
        else
            safe_ratio=nan_value
        endif
    end function safe_ratio

    real*8 function nearest_resonance_location(z_query)
        real*8, intent(in) :: z_query
        real*8 :: candidate,best_distance,distance
        integer :: kr
        nearest_resonance_location=nan_value
        best_distance=huge(1.0d0)
        do kr=1,nroots
            distance=abs(roots(kr)-z_query)
            if(distance<best_distance)then
                best_distance=distance
                nearest_resonance_location=roots(kr)
            endif
        enddo
        do kr=1,nintervals
            candidate=min(max(z_query,interval_start(kr)),interval_end(kr))
            distance=abs(candidate-z_query)
            if(distance<best_distance)then
                best_distance=distance
                nearest_resonance_location=candidate
            endif
        enddo
    end function nearest_resonance_location

end subroutine record_physical_configuration

subroutine rec_para
    use the_whole_varibles
    implicit none
    real*8:: para(1:40)=0
    para(1)=nr;para(2)=nz;para(3)=max_density_set;para(4)=density_ave;
    para(5)=rs;para(6)=dr;para(7)=rl;para(8)=zs;para(9)=dz;para(10)=zl;
    para(11)=dt;para(12)=td;para(13)=pn; para(14)=i_now;para(15)=power_Joule;para(16)=bz_max;para(17)=B0_correction_factor
    para(18)=i_switch_B0; para(19)=t_rec_evolution; para(20)=n_active;
    para(21)=iswitch_RF2;para(23)=dt;para(24)=td;para(25)=trf;
    para(29)=za;para(30)=ra;
    para(31)=z_inject_cener;para(32)=vi_ex;para(33)=ve_ex;para(34)=B_resonance
    para(35)=mi;para(36)=me;para(37)=n_macro;para(38)=power;para(39)=m_end;para(40)=rp

502 format(e12.4,' ')
    open (unit=75,file=trim(outputDir)//trim('1parameter.dat'),status='unknown',iostat=ierror)
    write (75,502)para
    close(75)
end subroutine rec_para

subroutine set_ne_Te_ini_file
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8  :: ni_int,volume,ni_bd
    real*8  :: sr(1:nr),sz(1:nz),sr_half(2:nr),sz_half(2:nz)
    real*8  :: source_shape(1:nrp),source_half(2:nrp),source_peak
    
    real*8, allocatable :: ni_custom_profile(:,:)

    integer :: file_unit, read_status,iz_source
    character(len=100) :: input_filename

    if(iswitch_wall_expansion==2)then
        write(*,*) 'FATAL ERROR: file-defined initial density is not yet supported for step geometry.'
        write(*,*) 'Use the analytic initial density until a masked full-radius file schema is implemented.'
        error stop 81
    endif

    allocate(ni_custom_profile(nrp, nz))

    input_filename = 'plasma_density_for_fortran.dat'
    file_unit = 10
    
    open(unit=file_unit, file=input_filename, status='old', action='read', iostat=read_status)

    if (read_status /= 0) then
        write(*,*) 'FATAL ERROR in set_ne_Te_ini: Cannot open file ', trim(input_filename)
        stop 1
    endif

    write(*,*) 'Reading custom plasma density from: ', trim(input_filename)
    do ir = 1, nrp
        read(file_unit, *, iostat=read_status) (ni_custom_profile(ir, iz), iz = 1, nz)
        if (read_status /= 0) then
            write(*,*) 'FATAL ERROR in set_ne_Te_ini: Error reading data, line:', ir
            stop 2
        endif
    enddo
    
    close(file_unit)
    write(*,*) 'Successfully read custom plasma density file.'

    if(.not.all(ieee_is_finite(ni_custom_profile)) .or. &
        minval(ni_custom_profile)<0.0d0 .or. maxval(ni_custom_profile)<=0.0d0)then
        write(*,*) 'FATAL ERROR: custom plasma density must be finite, non-negative and nonzero.'
        error stop 73
    endif
    ! The file covers only the plasma radius.  Give the outer computational
    ! vacuum a deterministic negligible floor instead of the previous
    ! uninitialised ni_bd value.
    ni_bd=max(1.0d-12*maxval(ni_custom_profile),1.0d7)


    do ir=1,nr
        do iz=1,nz
            if (ir <= nrp) then
                ni(ir,iz) = ni_custom_profile(ir, iz)
            else
                ni(ir,iz) = ni_bd
            endif
        enddo
    enddo
    if(iz_inject_plane>1)ni(:,1:iz_inject_plane-1)=1.0d7
    
    deallocate(ni_custom_profile)

    do ir = 1, nr
        sr(ir) = sum(ni(ir, iz_inject_plane:nz))
    enddo

    sz=0.0d0
    do iz = iz_inject_plane, nz
        sz(iz) = 0.0
        do ir = 1, nr
            ! 乘以 r 是因为柱坐标下的积分元是 2*pi*r*dr*dz
            sz(iz) = sz(iz) + ni(ir, iz) * r(ir) 
        enddo
    enddo
    
    ! Keep the legacy zs boundary taper only for the legacy inlet.  An internal
    ! source node is physical and contributes its downstream half-cell.
    if(iz_inject_plane==1)then
        sz(1)=0.0d0
        sz(nz)=0.0d0
    endif

    te_in_FDFD=te_ini

    sr_half(2:nr)=0.5*(sr(1:nr-1)+sr(2:nr))
    sz_half=0.0d0
    sz_half(iz_inject_plane+1:nz)=0.5d0* &
        (sz(iz_inject_plane:nz-1)+sz(iz_inject_plane+1:nz))
    
    if (maxval(sr_half) > 1.0e-20) sr_half=sr_half/maxval(sr_half)
    if (maxval(sz_half(iz_inject_plane+1:nz)) > 1.0e-20)then
        sz_half(iz_inject_plane+1:nz)=sz_half(iz_inject_plane+1:nz) / &
            maxval(sz_half(iz_inject_plane+1:nz))
    endif

    pdf_ne_r(1)=0.0d0
    do ir=2,nr
        pdf_ne_r(ir)=pdf_ne_r(ir-1)+pi*(r(ir)**2-r(ir-1)**2)*sr_half(ir)
    enddo
    pdf_ne_r=pdf_ne_r/pdf_ne_r(nr)

    ! The inlet source uses the radial shape at its own plane, normalised to
    ! unit peak.  n0_set is therefore the independently controlled peak source
    ! density, while the file supplies only its shape.
    iz_source=iz_inject_plane
    source_shape=ni(1:nrp,iz_source)
    source_peak=maxval(source_shape)
    if(.not.ieee_is_finite(source_peak) .or. source_peak<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: file-defined inlet plane has zero or invalid density.'
        error stop 69
    endif
    source_shape=source_shape/source_peak
    source_half(2:nrp)=0.5d0*(source_shape(1:nrp-1)+source_shape(2:nrp))
    pdf_ne_source_r(1)=0.0d0
    do ir=2,nrp
        pdf_ne_source_r(ir)=pdf_ne_source_r(ir-1) &
            +pi*(r_particle_inj(ir)**2-r_particle_inj(ir-1)**2)*source_half(ir)
    enddo
    source_effective_area=pdf_ne_source_r(nrp)
    if(.not.ieee_is_finite(source_effective_area) .or. source_effective_area<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: file-defined inlet radial CDF has zero effective area.'
        error stop 69
    endif
    pdf_ne_source_r=pdf_ne_source_r/source_effective_area

    pdf_ne_z=0.0d0
    iz=iz_inject_plane
    pdf_ne_z(iz)=0.0d0
    if(iz_inject_plane==1)then
        ! Preserve the historical boundary-source CDF exactly.  Internal
        ! sources instead use the same full-cell trapezoidal measure as ni_int.
        iz=2
        pdf_ne_z(iz)=0.5d0*dz*sz_half(iz)
        do iz=3,nz-1
            pdf_ne_z(iz)=pdf_ne_z(iz-1)+dz*sz_half(iz)
        enddo
        iz=nz
        pdf_ne_z(iz)=pdf_ne_z(iz-1)+0.5d0*dz*sz_half(iz)
    else
        do iz=iz_inject_plane+1,nz
            pdf_ne_z(iz)=pdf_ne_z(iz-1)+dz*sz_half(iz)
        enddo
    endif
    if(pdf_ne_z(nz)<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: file-defined axial CDF has zero effective measure.'
        error stop 78
    endif
    pdf_ne_z(iz_inject_plane:nz)=pdf_ne_z(iz_inject_plane:nz)/pdf_ne_z(nz)

    do iz=iz_inject_plane,nz
        if(abs(pdf_ne_z(iz)-1.)<1e-20)then
            pdf_ne_z(iz+1:nz)=2.0
            exit
        endif
    enddo

    pdf_ne_source_z = pdf_ne_z
    
    ds=dr*dz
    ni_int=0.
    max_density_set = maxval(ni(:,iz_inject_plane:nz))
    
    do iz=iz_inject_plane,nz-1
        do ir=1,nrp-1
            ni_int=ni_int+2*pi/max_density_set*1./4.*(ni(ir,iz)*r(ir)+ni(ir+1,iz)*r(ir+1) &
                &               +ni(ir,iz+1)*r(ir)+ni(ir+1,iz+1)*r(ir+1))*ds
        end do
    end do

    volume=pi*rp**2*pic_axial_length
    ni_ave_ratio=ni_int/volume
    density_ave=ni_ave_ratio*max_density_set  !m-3

end subroutine set_ne_Te_ini_file

subroutine set_ne_Te_ini
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8  :: ni_int,volume,ni_bd,source_beta
    real*8  :: sr(1:nr),sz(1:nz),sr_half(2:nr),sz_half(2:nz)

    ni_bd=inlet_background_density; !m-3
    if(max_density_set<=ni_bd)then
        write(*,*) 'FATAL ERROR: analytic peak density must exceed its background density.'
        error stop 74
    endif
    !set initial plasma
    ! Shared peak-normalized radial profile for prefill and continuous injection.
    ni=1e7; !initial set to avoid null value
    do ir=1,nr
        do iz=1,nz
            !if(i_plasma_region(ir,iz)>0.5)then
            tp1=inlet_profile(r(ir));
            if(pic_initial_beam_fill==1)then
                tp2=1.0d0
            else
                tp2=exp(-(z(iz)-z_inject_cener)**2/(2*width_ne_z**2))
            endif
            ni(ir,iz)=ni_bd+(max_density_set-ni_bd)*(tp1*tp2);

            !exp distribution
            sr(ir)=ni_bd/max_density_set+(1.0d0-ni_bd/max_density_set)*tp1
            sz(iz)=ni_bd/max_density_set+(1.0d0-ni_bd/max_density_set)*tp2

            !!uniform source term
            !sr(ir)=1
            !sz(iz)=1
            !endif
        enddo
    enddo
    if(iz_inject_plane>1)ni(:,1:iz_inject_plane-1)=1.0d7
    if(iz_inject_plane>1)sz(1:iz_inject_plane-1)=0.0d0
    if(iswitch_wall_expansion==2)then
        where(.not.plasma_active_mask)ni=0.0d0
    endif
    if(iz_inject_plane==1)then
        sz(1)=0.0d0
        sz(nz)=0.0d0
    endif

    !ni=ni;
    te_in_FDFD=te_ini

    sr_half(2:nr)=0.5*(sr(1:nr-1)+sr(2:nr))
    sz_half=0.0d0
    sz_half(iz_inject_plane+1:nz)=0.5d0* &
        (sz(iz_inject_plane:nz-1)+sz(iz_inject_plane+1:nz))
    sr_half=sr_half/maxval(sr_half)
    if(maxval(sz_half(iz_inject_plane+1:nz))<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: analytic axial CDF has zero effective measure.'
        error stop 79
    endif
    sz_half(iz_inject_plane+1:nz)=sz_half(iz_inject_plane+1:nz) / &
        maxval(sz_half(iz_inject_plane+1:nz))

    ! Radial CDF increments are the exact annular areas between adjacent
    ! interpolation nodes times the same face-centred source shape.  This makes
    ! the sampled radial distribution and the automatic inlet flux use one
    ! discrete measure instead of two only asymptotically equivalent rules.
    pdf_ne_r(1)=0.0d0
    do ir=2,nr
        pdf_ne_r(ir)=pdf_ne_r(ir-1)+pi*(r(ir)**2-r(ir-1)**2)*sr_half(ir)
    enddo
    pdf_ne_r=pdf_ne_r/pdf_ne_r(nr)

    pdf_ne_z=0.0d0
    iz=iz_inject_plane
    pdf_ne_z(iz)=0.0d0
    if(iz_inject_plane==1)then
        iz=2
        pdf_ne_z(iz)=0.5d0*dz*sz_half(iz)
        do iz=3,nz-1
            pdf_ne_z(iz)=pdf_ne_z(iz-1)+dz*sz_half(iz)
        enddo
        iz=nz
        pdf_ne_z(iz)=pdf_ne_z(iz-1)+0.5d0*dz*sz_half(iz)
    else
        do iz=iz_inject_plane+1,nz
            pdf_ne_z(iz)=pdf_ne_z(iz-1)+dz*sz_half(iz)
        enddo
    endif
    if(pdf_ne_z(nz)<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: analytic axial CDF has zero integrated measure.'
        error stop 79
    endif
    pdf_ne_z(iz_inject_plane:nz)=pdf_ne_z(iz_inject_plane:nz)/pdf_ne_z(nz)

    do iz=iz_inject_plane,nz
        if(abs(pdf_ne_z(iz)-1.)<1e-20)then
            pdf_ne_z(iz+1:nz)=2
            exit
        endif
    enddo

    !set plasma souce (inject with time)
    !plasma souce in z direction
    !set initial plasma
    ! Shared peak-normalized radial profile for prefill and continuous injection.
    !pdf_ne_source_r=pdf_ne_r

    ! Define n0_set as the peak inlet density.  The small analytic background
    ! is included in the source shape but the shape remains peak-normalised,
    ! so n0_set*A_eff and the radial CDF describe exactly the same profile even
    ! when n0_set differs from max_density_set.
    source_beta=ni_bd/n0_set
    do ir=1,nrp_source
        tp1=inlet_profile(r_particle_inj(ir));
        sr(ir)=source_beta+(1.0d0-source_beta)*tp1
    enddo
    sr_half(2:nrp_source)=0.5*(sr(1:nrp_source-1)+sr(2:nrp_source))

    pdf_ne_source_r(1)=0.0d0
    do ir=2,nrp_source
        pdf_ne_source_r(ir)=pdf_ne_source_r(ir-1) &
            +pi*(r_particle_inj(ir)**2-r_particle_inj(ir-1)**2)*sr_half(ir)
    enddo
    source_effective_area=pdf_ne_source_r(nrp_source)
    if(.not.ieee_is_finite(source_effective_area) .or. source_effective_area<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: analytic inlet radial CDF has zero effective area.'
        error stop 69
    endif
    pdf_ne_source_r(1:nrp_source)=pdf_ne_source_r(1:nrp_source)/source_effective_area


    sz=0.0d0
    do iz=iz_inject_plane,nz
        tp2=exp(-(z(iz)-z_inject_cener)**2/(2*width_ne_source_z**2));
        sz(iz)=1+max_density_set/ni_bd*tp2
    enddo
    sz_half=0.0d0
    sz_half(iz_inject_plane+1:nz)=0.5d0* &
        (sz(iz_inject_plane:nz-1)+sz(iz_inject_plane+1:nz))
    if(maxval(sz_half(iz_inject_plane+1:nz))<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: analytic source axial CDF has zero effective measure.'
        error stop 80
    endif
    sz_half(iz_inject_plane+1:nz)=sz_half(iz_inject_plane+1:nz) / &
        maxval(sz_half(iz_inject_plane+1:nz))

    pdf_ne_source_z=0.0d0
    iz=iz_inject_plane
    pdf_ne_source_z(iz)=0.0d0
    if(iz_inject_plane==1)then
        iz=2
        pdf_ne_source_z(iz)=0.5d0*dz*sz_half(iz)
        do iz=3,nz-1
            pdf_ne_source_z(iz)=pdf_ne_source_z(iz-1)+dz*sz_half(iz)
        enddo
        iz=nz
        pdf_ne_source_z(iz)=pdf_ne_source_z(iz-1)+0.5d0*dz*sz_half(iz)
    else
        do iz=iz_inject_plane+1,nz
            pdf_ne_source_z(iz)=pdf_ne_source_z(iz-1)+dz*sz_half(iz)
        enddo
    endif
    if(pdf_ne_source_z(nz)<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: analytic source axial CDF has zero integrated measure.'
        error stop 80
    endif
    pdf_ne_source_z(iz_inject_plane:nz)=pdf_ne_source_z(iz_inject_plane:nz) / &
        pdf_ne_source_z(nz)

    do iz=iz_inject_plane,nz
        if(abs(pdf_ne_source_z(iz)-1.)<1e-20)then
            pdf_ne_source_z(iz+1:nz)=2
            exit
        endif
    enddo

    !normalization
    ds=dr*dz
    ni_int=0.0d0
    if(iswitch_wall_expansion==2)then
        pic_geometry_volume=0.0d0
        do iz=iz_inject_plane,nz
            do ir=1,nr_wall(iz)
                volume=plasma_node_volume(ir,iz)
                ni_int=ni_int+ni(ir,iz)*volume/max_density_set
                pic_geometry_volume=pic_geometry_volume+volume
            enddo
        enddo
        volume=pic_geometry_volume
    else
        do iz=iz_inject_plane,nz-1
            do ir=1,nrp-1
                ni_int=ni_int+2*pi/max_density_set*1./4.*(ni(ir,iz)*r(ir)+ni(ir+1,iz)*r(ir+1) &
                    &               +ni(ir,iz+1)*r(ir)+ni(ir+1,iz+1)*r(ir+1))*ds
            end do
        end do
        volume=pi*rp**2*pic_axial_length
        pic_geometry_volume=volume
    endif
    ni_ave_ratio=ni_int/volume
    density_ave=ni_ave_ratio*max_density_set  !m-3

end subroutine set_ne_Te_ini

subroutine set_ne_Te
    use the_whole_varibles
    implicit none

    ni=1e7;te_in_FDFD=0.2
    do ir=1,nr
        do iz=1,nz
            if(i_plasma_region(ir,iz)>0.5 .and. iz>=iz_inject_plane)then
                tp1=exp(-r(ir)**2/(2*width_ne_source_r**2));
                tp2=exp(-(z(iz)-z_inject_cener)**2/(2*width_ne_source_z**2));
                !if(density_2D(ir,iz)>1.)then
                ni(ir,iz)=n_macro*density_2D(ir,iz);        !the area the PIC module not simulate
                te_in_FDFD(ir,iz)=te_2D(ir,iz) !te_low_density*(1.+tp1*tp2)  !the area the PIC module not simulate
                !else
                !    ni(ir,iz)=max_density_set*(tp1*tp2); !m-3  !the area of overlap with the PIC module
                !    te_in_FDFD(ir,iz)=te_low_density*(1.+tp1*tp2)  !eV
                !endif
            endif
        enddo
    enddo
end subroutine set_ne_Te

subroutine power_ini
    use the_whole_varibles
    implicit none
    real*8 :: Ek_i_initial, Ek_e_initial

    Ek_i_initial = 0.
    do ip=1,n_active
        Ek_i_initial = Ek_i_initial + particle_weight_ratio(ip)*mass_q_i_05*sum(v(ip,1:3)**2)
    enddo
    Ek_e_initial = mass_q_e_05 * sum(v_e(1:n_active,1:3)**2)

    ! Boundary injection/loss accounting is an ion balance.  The associated
    ! v_e array is a closure sample, not a pushed electron population.
    Ek_total_initial_joules = Ek_i_initial * n_macro * qe_abs
    Ek_total_last_joules = Ek_total_initial_joules
    Ek_total_current_joules = Ek_total_initial_joules
    
    Ek_loss_cumulative = 0.0
    Ek_inject_tol = 0.0d0
    absorbed_power = 0.0
    particle_rf_power = 0.0d0
    particle_es_power = 0.0d0
    particle_numerical_power = 0.0d0
    particle_collision_power = 0.0d0
    particle_power_sample_t = 0.0d0
    particle_rf_work_tol = 0.0d0
    particle_es_work_tol = 0.0d0
    particle_numerical_work_tol = 0.0d0
    particle_collision_work_tol = 0.0d0
    thrust_source = 0.0d0
    thrust_total = 0.0d0
    ISP_global = 0.0d0
    ISP_plume = 0.0d0
    perf_exit_momentum_z = 0.0d0
    perf_inject_momentum_z = 0.0d0
    perf_source_return_momentum_z = 0.0d0
    perf_wall_momentum_z = 0.0d0
    perf_baffle_momentum_z = 0.0d0
    perf_source_gain_z = 0.0d0
    perf_exit_count = 0.0d0
    perf_inject_count = 0.0d0
    perf_source_return_count = 0.0d0
    perf_wall_count = 0.0d0
    perf_wall_before_expansion_count = 0.0d0
    perf_baffle_count = 0.0d0
    perf_numerical_count = 0.0d0
    perf_inject_energy_eV = 0.0d0
    perf_source_return_energy_eV = 0.0d0
    perf_exit_energy_eV = 0.0d0
    perf_wall_energy_eV = 0.0d0
    perf_baffle_energy_eV = 0.0d0
    wall_loss_percent = 0.0d0
    pre_expansion_wall_fraction_percent = 0.0d0
    perf_t0 = t
    loading_stability_data(:,1:20)=0.0d0
    loading_cv_history(1:20)=0.0d0
    loading_s_history(1:20)=0.0d0
    loading_cv3_history(1:20)=0.0d0
    loading_s3_history(1:20)=0.0d0
    loading_cv_percent=0.0d0
    loading_s_percent=0.0d0
    loading_cv3_percent=0.0d0
    loading_s3_percent=0.0d0
    loading_stability_count=0
    convergence_start_t=-1.0d0
    simulation_converged=0
    convergence_prompt_done=0
    convergence_exit_requested=0
    diag_injected_cum=0_8
    diag_predicted_pass_cum=0_8
    diag_peak_pass_cum=0_8
    diag_source_return_cum=0_8
    diag_downstream_exit_cum=0_8
    diag_wall_upstream_cum=0_8
    diag_wall_downstream_cum=0_8
    diag_baffle_loss_cum=0_8
    diag_numeric_loss_cum=0_8
    diag_numeric_loss_all_cum=0_8
    diag_pred_pass_actual_pass=0_8
    diag_pred_pass_actual_reflect=0_8
    diag_pred_reflect_actual_pass=0_8
    diag_pred_reflect_actual_reflect=0_8
    diag_turn_before_diag_cum=0_8
    diag_pred_pass_source_return_cum=0_8
    diag_pred_reflect_source_return_cum=0_8
    diag_pred_pass_wall_before_diag_cum=0_8
    diag_pred_reflect_wall_before_diag_cum=0_8
    diag_outcome_work_sum=0.0d0
    if(iswitch_online_diagnostics==1)call initialize_online_diagnostics
    if(iswitch_log==1)call initialize_performance_history
end subroutine power_ini

subroutine configure_fixed_mirror_particles
    use the_whole_varibles
    implicit none
    real*8 :: represented_volume

    ! The original HYPIC magnetic-mirror model uses one equal-weight particle
    ! population.  Boundary losses are source events, not removals from an
    ! open-flow bank, so no inlet-flux capacity reserve is required.
    if(radial_weighting_mode/=0)then
        write(*,*) 'FATAL ERROR: fixed-N mirror mode requires equal-weight macroparticles.'
        error stop 114
    endif
    radial_weighting_alpha=1.0d0
    radial_weighting_radius=0.0d0
    radial_weighting_initial_multiplier=1.0d0
    radial_weighting_source_multiplier=1.0d0
    call configure_radial_importance_cdf(nr,pdf_ne_r,r,pdf_ne_r_sample, &
        radial_weighting_initial_multiplier)
    call configure_radial_importance_cdf(nrp_source,pdf_ne_source_r,r_particle_inj, &
        pdf_ne_source_r_sample,radial_weighting_source_multiplier)

    n_active=np_max
    ntar_set=real(n_active,8)
    if(iswitch_wall_expansion==2)then
        represented_volume=pic_geometry_volume
    else
        represented_volume=pi*rp**2*pic_axial_length
    endif
    Mig=max_density_set*ni_ave_ratio*represented_volume/real(n_active,8)
    n_macro=Mig
    n_capacity=np_max
    inlet_flux_speed=0.0d0
    deltaN_real=0.0d0
    deltaN=0
    injection_particle_carry=0.0d0
end subroutine configure_fixed_mirror_particles

subroutine configure_variable_particles
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8 :: sigma_parallel,a_flux,normal_pdf,normal_cdf

    if (deltaNtype /= 1) then
        write(*,*) 'FATAL ERROR: only deltaNtype=1 is implemented.'
        stop 10
    endif
    if (CrCzType /= 1 .and. CrCzType /= 2) then
        write(*,*) 'FATAL ERROR: CrCzType must be 1 (manual) or 2 (profile-integrated).'
        stop 11
    endif
    if (n0_set <= 0.0d0) then
        write(*,*) 'FATAL ERROR: n0_set must be positive.'
        stop 12
    endif
    if (ntar_set < 1.0d0) then
        write(*,*) 'FATAL ERROR: ntar_set must be at least 1.'
        stop 13
    endif
    if(width_ne_r<=0.0d0)then
        write(*,*) 'FATAL ERROR: width_ne_r must be positive.'
        stop 19
    endif
    if(radial_weighting_mode<0 .or. radial_weighting_mode>1)then
        write(*,*) 'FATAL ERROR: radial_weighting_mode must be 0 or 1.'
        error stop 92
    endif
    if(radial_weighting_mode==1 .and. &
        (radial_weighting_alpha<=0.0d0 .or. radial_weighting_alpha>1.0d0))then
        write(*,*) 'FATAL ERROR: radial_weighting_alpha must be in (0,1].'
        error stop 93
    endif
    if(radial_weighting_mode==1 .and. iswitch_mcc/=0)then
        write(*,*) 'FATAL ERROR: variable particle weights are not yet supported by the legacy MCC operator.'
        error stop 95
    endif
    if (vz0 <= 0.0d0) then
        write(*,*) 'FATAL ERROR: vz0 must be positive for inlet injection.'
        stop 14
    endif

    Cr = Cr_guess
    Cz = Cz_guess
    if (Cr <= 0.0d0 .or. Cz <= 0.0d0) then
        write(*,*) 'FATAL ERROR: Cr_guess and Cz_guess must be positive.'
        stop 15
    endif

    if (z_inject_plane<zs .or. z_inject_plane>=zd) then
        write(*,*) 'FATAL ERROR: z_inject_plane must lie inside [zs,zd).'
        write(*,*) 'zs, z_inject_plane, zd = ',zs,z_inject_plane,zd
        stop 16
    endif
    sigma_parallel=sqrt(max(qe_abs*Ti_inj_para/mi,0.0d0))
    if(sigma_parallel>tiny(1.0d0))then
        a_flux=vz0/sigma_parallel
        normal_cdf=0.5d0*(1.0d0+erf(a_flux/sqrt(2.0d0)))
        normal_pdf=exp(-0.5d0*a_flux*a_flux)/sqrt(2.0d0*pi)
        ! Number flux of a drifting Maxwellian reservoir through a plane:
        ! Gamma/n = u Phi(u/sigma) + sigma phi(u/sigma).
        inlet_flux_speed=vz0*normal_cdf+sigma_parallel*normal_pdf
    else
        inlet_flux_speed=vz0
    endif

    ! set_ne_Te_ini[_file] records the unnormalised total of the very same
    ! annular weights used to construct pdf_ne_source_r.
    if(.not.ieee_is_finite(source_effective_area) .or. source_effective_area<=0.0d0)then
        write(*,*) 'FATAL ERROR: inlet source effective area is nonfinite or nonpositive.'
        error stop 70
    endif
    source_area_manual_ratio=source_effective_area/max(2.0d0*pi*rp**2*Cr_guess,1.0d-30)

    if (z_inject_plane + max(vz0+6.0d0*sigma_parallel,inlet_flux_speed) * dt >= zd) then
        write(*,*) 'FATAL ERROR: inlet injection layer reaches or exceeds zd.'
        write(*,*) 'z_inject_plane, zd, inlet_extent = ',z_inject_plane,zd, &
            max(vz0+6.0d0*sigma_parallel,inlet_flux_speed)*dt
        stop 16
    endif

    call configure_radial_importance_cdf(nr,pdf_ne_r,r,pdf_ne_r_sample, &
        radial_weighting_initial_multiplier)
    call configure_radial_importance_cdf(nrp_source,pdf_ne_source_r,r_particle_inj, &
        pdf_ne_source_r_sample,radial_weighting_source_multiplier)

    n_active = nint(ntar_set*radial_weighting_initial_multiplier)
    if(iswitch_wall_expansion==2)then
        ! The step-domain initial fill represents the mask-integrated analytic
        ! density.  Inlet flux remains independently tied to nrp_source below.
        Mig=max_density_set*ni_ave_ratio*pic_geometry_volume/ntar_set
    elseif(CrCzType==1)then
        ! Cr/Cz describe the represented profile only on the active PIC
        ! interval.  Using the full electromagnetic length would overweight an
        ! internal-source case by including its deliberately empty upstream.
        Mig=2.0d0*pi*n0_set*rp**2*pic_axial_length*Cr*Cz/ntar_set
    else
        ! The automatic mode derives macro weight from the already-integrated
        ! initial density profile instead of independent Cr/Cz guesses.  The
        ! file-defined path may update max_density_set to its active-domain
        ! peak, so use that same peak that normalised ni_ave_ratio.
        Mig=max_density_set*ni_ave_ratio*pi*rp**2*pic_axial_length/ntar_set
    endif
    n_macro = Mig
    if(iswitch_wall_expansion==2)then
        deltaN_real=n0_set*source_effective_area*inlet_flux_speed*dt/n_macro &
            *radial_weighting_source_multiplier
    elseif(CrCzType==1)then
        deltaN_real=ntar_set*inlet_flux_speed*dt/(pic_axial_length*Cz) &
            *radial_weighting_source_multiplier
    else
        deltaN_real=n0_set*source_effective_area*inlet_flux_speed*dt/n_macro &
            *radial_weighting_source_multiplier
    endif
    injection_particle_carry=0.0d0
    deltaN=0

    if (n_macro <= 0.0d0) then
        write(*,*) 'FATAL ERROR: computed n_macro is not positive.'
        stop 17
    endif
    if (deltaN_real <= 0.0d0) then
        write(*,*) 'FATAL ERROR: computed deltaN_real is not positive.'
        write(*,*) 'deltaN_real = ', deltaN_real
        stop 18
    endif

    n_capacity = max(np_max, n_active + ceiling(deltaN_real))
end subroutine configure_variable_particles


subroutine configure_radial_importance_cdf(n,cdf_physical,r_nodes,cdf_sample,multiplier)
    use the_whole_varibles
    implicit none
    integer, intent(in) :: n
    real*8, intent(in) :: cdf_physical(n),r_nodes(n)
    real*8, intent(out) :: cdf_sample(n),multiplier
    integer :: i_node
    real*8 :: probability_increment,r_mid,weight_ratio
    real*8 :: hara_radial_weight_ratio

    cdf_sample=0.0d0
    multiplier=1.0d0
    if(radial_weighting_mode==0 .or. radial_weighting_alpha>=1.0d0)then
        cdf_sample=cdf_physical
        return
    endif

    multiplier=0.0d0
    do i_node=2,n
        probability_increment=max(cdf_physical(i_node)-cdf_physical(i_node-1),0.0d0)
        r_mid=0.5d0*(r_nodes(i_node)+r_nodes(i_node-1))
        weight_ratio=hara_radial_weight_ratio(r_mid)
        multiplier=multiplier+probability_increment/weight_ratio
        cdf_sample(i_node)=multiplier
    enddo
    if(multiplier<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: Hara radial importance CDF has zero measure.'
        error stop 94
    endif
    cdf_sample=cdf_sample/multiplier
end subroutine configure_radial_importance_cdf


real*8 function hara_radial_weight_ratio(r_query)
    use the_whole_varibles
    implicit none
    real*8, intent(in) :: r_query
    real*8 :: radius_used

    if(radial_weighting_mode==0)then
        hara_radial_weight_ratio=1.0d0
        return
    endif
    radius_used=radial_weighting_radius
    if(radius_used<=0.0d0)radius_used=max(r(nr),tiny(1.0d0))
    hara_radial_weight_ratio=radial_weighting_alpha+(1.0d0-radial_weighting_alpha) &
        *min(max(r_query,0.0d0)/radius_used,1.0d0)
end function hara_radial_weight_ratio

subroutine allocate_particle_arrays
    use the_whole_varibles
    implicit none

    allocate(np(1:n_capacity))
    allocate(life_and_ek(1:n_capacity,1:2))
    life_and_ek=0.
    allocate(ir1_iz1_grid(1:n_capacity,1:2))
    allocate(x(1:n_capacity,1:3))
    allocate(v(1:n_capacity,1:3))
    allocate(v_e(1:n_capacity,1:3))
    allocate(t_np(1:n_capacity))
    allocate(x_to_grid(1:n_capacity,1:2))
    allocate(particle_weight_ratio(1:n_capacity))
    allocate(particle_id(1:n_capacity))
    allocate(particle_origin(1:n_capacity),mirror_passed(1:n_capacity),mirror_predicted_pass(1:n_capacity))
    allocate(mirror_turn_state(1:n_capacity))
    allocate(mirror_pre_diag_work(1:n_capacity,1:3))
    allocate(vz_inject(1:n_capacity))
    allocate(x_previous(1:n_capacity,1:3))
    x=0.0d0
    v=0.0d0
    v_e=0.0d0
    t_np=0.0d0
    x_to_grid=0.0d0
    particle_weight_ratio=1.0d0
    ir1_iz1_grid=0
    particle_id=0
    particle_origin=0
    mirror_passed=0
    mirror_predicted_pass=0
    mirror_turn_state=0
    mirror_pre_diag_work=0.0d0
    vz_inject=0.0d0
    x_previous=0.0d0
    np_loss_rec = n_capacity
    if (rec_xv_loss == 1) then
        allocate(xv_loss(1:np_loss_rec,1:7))
        xv_loss=0.
    end if
end subroutine allocate_particle_arrays

subroutine presetDensityProfile
    use hypic_formats, only: hypic_runtime_format
    use the_whole_varibles
    implicit none
    integer :: nmlid
    real*8:: plasma_load(1:nr,1:4*nz)
    real*8 :: detRad, detPow, indVal, tpr
    real*8 :: b_inlet,b_ratio,r_mapped,analytic_background
    real*8 customProfile1
    external customProfile1

    namelist /profileCOnfig/ &
        & detRad, &
        & detPow

    !load the existing plasma profile data directly.
    !plasma_6.dat is written by record_profiles:
    !1: i_plasma_region
    !2: ni
    !3: te_in_FDFD
    !4: total power_depo_rthz

    if (iswitch_analytic_profile == 1) then
        open (unit=2006,file=trim(plasmaLoadDir),status='old',action='read',iostat=ierror)
        read (2006,hypic_runtime_format(nr,"(e12.5,1x)"))plasma_load
        close(2006)

        ni_read(1:nr,1:nz)=plasma_load(1:nr,nz+1:2*nz)

        if(iswitch_display==1)then
            write(*,*)'The plasma density has been loaded.'
        endif
    else if (iswitch_analytic_profile == 2) then
        open(newunit=nmlid, file=trim(nmlfile), status="old")
        read(nmlid, nml=profileCOnfig)
        close(nmlid)

        ni_read(1:nr,1:nz)=1e7

        do ir = 1, nrp
            indVal = r(ir)/rp
            tpr = customProfile1(indVal, detRad, detPow)
            ni_read(ir,1:nz) = n0_set * tpr
        enddo

    else if(iswitch_analytic_profile==3)then
        if(iz_inject_plane<=1)then
            write(*,*) 'FATAL ERROR: hybrid analytic/PIC target requires an internal PIC inlet.'
            error stop 39
        endif
        b_inlet=max(b0_DC(1,iz_inject_plane,4),tiny(1.0d0))
        analytic_background=inlet_background_density
        ni_read=1.0d7
        do iz=1,iz_inject_plane
            b_ratio=max(b0_DC(1,iz,4),tiny(1.0d0))/b_inlet
            do ir=1,nr_wall(iz)
                ! Map the local radius onto its inlet flux surface,
                ! r_inlet^2*B_inlet=r^2*B(z).  Constant prescribed parallel
                ! speed then gives n/B=constant along that flux tube.
                r_mapped=r(ir)*sqrt(b_ratio)
                ni_read(ir,iz)=analytic_background+(n0_set-analytic_background)* &
                    b_ratio*exp(-0.5d0*(r_mapped/width_ne_r)**2)
                if(inlet_shape==1)ni_read(ir,iz)=analytic_background+(n0_set-analytic_background)* &
                    b_ratio*inlet_profile(r_mapped)
            enddo
        enddo
    end if
    if((iswitch_analytic_profile==1 .or. iswitch_analytic_profile==2) .and. &
        iz_inject_plane>1)then
        ni_read(:,1:iz_inject_plane-1)=1.0d7
    endif
end subroutine presetDensityProfile

function customProfile1(indVal, detRad, detPow) result(depVal)
    implicit none
    real*8 :: indVal, detRad, detPow, depVal

    depVal = 0.0d0

    if (indVal < 0.0d0) then
        error stop 'FATAL ERROR in customProfile1: indVal must be non-negative.'
    endif

    depVal = exp(-((indVal/detRad)**detPow))

end function customProfile1

    
subroutine readKapFromFile
    use hypic_formats, only: hypic_runtime_format
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ierror2
    real*8 :: k_scale,k_floor

    open (unit=2007,file=trim(kapDir),status='old',action='read',iostat=ierror)
    if(ierror/=0)then
        write(*,*) 'FATAL ERROR: cannot open local k_parallel table: ',trim(kapDir)
        error stop 65
    endif
    read (2007,*,iostat=ierror)kap_ll_read_raw
    close(2007,iostat=ierror2)
    if(ierror/=0 .or. ierror2/=0)then
        write(*,*) 'FATAL ERROR: malformed or unreadable local k_parallel table.'
        write(*,*) 'path, read iostat, close iostat = ',trim(kapDir),ierror,ierror2
        error stop 66
    endif

    kap_ll_read(1:nr,1:nz)=dcmplx(kap_ll_read_raw(1:nr,1:nz),kap_ll_read_raw(1:nr,nz+1:2*nz))
    if(.not.all(ieee_is_finite(real(kap_ll_read,kind=8))) .or. &
        .not.all(ieee_is_finite(aimag(kap_ll_read))))then
        write(*,*) 'FATAL ERROR: local k_parallel table contains a nonfinite value.'
        error stop 67
    endif
    k_scale=max(abs(om/c),1.0d0/max(abs(zl),sqrt(tiny(1.0d0))))
    k_floor=max(1.0d-12,sqrt(epsilon(1.0d0))*k_scale)
    if(any(abs(kap_ll_read)<=k_floor))then
        write(*,*) 'FATAL ERROR: local k_parallel table contains a zero/singular root.'
        write(*,*) 'k_parallel scale/floor [1/m] = ',k_scale,k_floor
        error stop 68
    endif

    if(iswitch_display==1)then
        write(*,*)'The wavenumber has been loaded.'
    endif

end subroutine readKapFromFile

subroutine mkdir_if_not_exist
    use the_whole_varibles
    implicit none

    ! The primary output directory is an immutable case artifact.  Creating it
    ! unconditionally makes a concurrent/repeated launch fail instead of
    ! reaching the many legacy status='replace' output opens below.
    call mkdir_one_dir(outputDir,.true.)
    if(len_trim(replayFieldDir)>0)call mkdir_one_dir(replayFieldDir,.false.)
    if(len_trim(replayTrajectoryDir)>0)call mkdir_one_dir(replayTrajectoryDir,.false.)
end subroutine mkdir_if_not_exist

subroutine mkdir_one_dir(dir_name,must_be_new)
    use hypic_platform, only: posix_host
    implicit none
    character(len=*), intent(in) :: dir_name
    logical, intent(in) :: must_be_new
    integer :: cmdstat,exitstat
    integer :: n
    character(len=600) :: cmd, dir_path, probe_path

    dir_path = trim(dir_name)
    n = len_trim(dir_path)
    if(n<=0)return

    if(dir_path(n:n)=='\' .or. dir_path(n:n)=='/')then
        probe_path = trim(dir_path)//'.'
    else
        probe_path = trim(dir_path)//'\.'
    end if

    if(must_be_new)then
        cmd = 'mkdir "' // trim(dir_path) // '"'
    elseif(posix_host)then
        cmd = 'mkdir -p -- "' // trim(dir_path) // '"'
    else
        cmd = 'if not exist "' // trim(probe_path) // '" mkdir "' // trim(dir_path) // '"'
    endif
    cmdstat=0
    exitstat=0
    call execute_command_line(trim(cmd), wait=.true., exitstat=exitstat, cmdstat=cmdstat)
    if(cmdstat/=0 .or. exitstat/=0)then
        if(must_be_new)then
            write(*,*) 'FATAL ERROR: output directory already exists or could not be created.'
        else
            write(*,*) 'FATAL ERROR: replay directory could not be created.'
        endif
        write(*,*) 'directory = ',trim(dir_path)
        write(*,*) 'command status, exit status = ',cmdstat,exitstat
        error stop 71
    endif
end subroutine mkdir_one_dir

subroutine load_and_validate_build_provenance
    use the_whole_varibles
    implicit none
    integer :: at_position
    logical, external :: path_leaf_equals,path_has_trailing_separator,is_hex_identity

    call get_required_environment('HYPIC_BUILD_VERSION',build_version,72)
    call get_required_environment('HYPIC_BUILD_TAG',build_tag,73)
    call get_required_environment('HYPIC_BUILD_COMMIT',build_commit,74)
    call get_required_environment('HYPIC_EXE_SHA256',build_exe_sha256,75)
    call get_required_environment('HYPIC_MANIFEST_SHA256',build_manifest_sha256,76)
    call get_required_environment('HYPIC_BUILD_TYPE',build_type,77)
    call get_required_environment('HYPIC_CASE_NAME',run_case_name,78)
    call get_required_environment('HYPIC_NML_SHA256',run_nml_sha256,79)
    call get_required_environment('HYPIC_B0_RESOURCE_SHA256',b0_resource_sha256,106)
    call get_required_environment('HYPIC_KAP_RESOURCE_SHA256',kap_resource_sha256,107)
    call get_required_environment('HYPIC_PLASMA_LOAD_RESOURCE_SHA256',plasma_load_resource_sha256,108)
    if(solverType==1 .and. quanboPhysicsLevel>=1)then
        call get_required_environment('HYPIC_QUANBO_FIT_SHA256',quanbo_fit_resource_sha256,112)
    endif
    if(solverType==1 .and. quanboPhysicsLevel==2 .and. iswitch_electron_landau==1)then
        call get_required_environment('HYPIC_QUANBO_ELECTRON_FIT_SHA256', &
            quanbo_electron_fit_resource_sha256,113)
    endif
    if(dev_fdfd_moment_override==1)then
        call get_required_environment('HYPIC_DEV_FDFD_DENSITY_SNAPSHOT_SHA256', &
            dev_fdfd_density_snapshot_sha256,109)
        call get_required_environment('HYPIC_DEV_FDFD_TEMPERATURE_SNAPSHOT_SHA256', &
            dev_fdfd_temperature_snapshot_sha256,110)
        call get_required_environment('HYPIC_DEV_FDFD_VELOCITY_SNAPSHOT_SHA256', &
            dev_fdfd_velocity_snapshot_sha256,111)
    endif

    if(trim(build_tag)/='v'//trim(build_version))then
        write(*,*) 'FATAL ERROR: build tag/version identity mismatch.'
        write(*,*) 'version, tag = ',trim(build_version),' ',trim(build_tag)
        error stop 80
    endif
    at_position=index(trim(run_case_name),'@')
    if(at_position<=1 .or. at_position>=len_trim(run_case_name) .or. &
        trim(run_case_name(1:at_position-1))/=trim(build_version))then
        write(*,*) 'FATAL ERROR: case name does not match the executable build version.'
        write(*,*) 'case, version = ',trim(run_case_name),' ',trim(build_version)
        error stop 81
    endif
    if(.not.path_leaf_equals(nmlfile,trim(run_case_name)//'.nml'))then
        write(*,*) 'FATAL ERROR: NML filename does not match HYPIC_CASE_NAME.'
        write(*,*) 'NML, case = ',trim(nmlfile),' ',trim(run_case_name)
        error stop 82
    endif
    if(.not.path_leaf_equals(outputDir,run_case_name) .or. &
        .not.path_leaf_equals(replayFieldDir,run_case_name) .or. &
        .not.path_leaf_equals(replayTrajectoryDir,run_case_name))then
        write(*,*) 'FATAL ERROR: output/replay directory leaf must equal the case name.'
        write(*,*) 'case = ',trim(run_case_name)
        write(*,*) 'outputDir = ',trim(outputDir)
        write(*,*) 'replayFieldDir = ',trim(replayFieldDir)
        write(*,*) 'replayTrajectoryDir = ',trim(replayTrajectoryDir)
        error stop 83
    endif
    if(.not.path_has_trailing_separator(outputDir) .or. &
        .not.path_has_trailing_separator(replayFieldDir) .or. &
        .not.path_has_trailing_separator(replayTrajectoryDir))then
        write(*,*) 'FATAL ERROR: output/replay directories must end in a path separator.'
        write(*,*) 'Legacy output routines append filenames directly to these paths.'
        error stop 86
    endif
    if(.not.is_hex_identity(build_commit,40) .or. &
        .not.is_hex_identity(build_exe_sha256,64) .or. &
        .not.is_hex_identity(build_manifest_sha256,64) .or. &
        .not.is_hex_identity(run_nml_sha256,64) .or. &
        .not.is_hex_identity(b0_resource_sha256,64) .or. &
        .not.is_hex_identity(kap_resource_sha256,64) .or. &
        .not.is_hex_identity(plasma_load_resource_sha256,64) .or. &
        (solverType==1 .and. quanboPhysicsLevel>=1 .and. &
            .not.is_hex_identity(quanbo_fit_resource_sha256,64)) .or. &
        (solverType==1 .and. quanboPhysicsLevel==2 .and. &
            iswitch_electron_landau==1 .and. &
            .not.is_hex_identity(quanbo_electron_fit_resource_sha256,64)) .or. &
        (dev_fdfd_moment_override==1 .and. &
            (.not.is_hex_identity(dev_fdfd_density_snapshot_sha256,64) .or. &
             .not.is_hex_identity(dev_fdfd_temperature_snapshot_sha256,64) .or. &
             .not.is_hex_identity(dev_fdfd_velocity_snapshot_sha256,64))))then
        write(*,*) 'FATAL ERROR: malformed Git/SHA256 build provenance.'
        error stop 84
    endif
end subroutine load_and_validate_build_provenance

subroutine get_required_environment(variable_name,variable_value,error_code)
    implicit none
    character(len=*), intent(in) :: variable_name
    character(len=*), intent(out) :: variable_value
    integer, intent(in) :: error_code
    integer :: actual_length,env_status

    variable_value=''
    call get_environment_variable(trim(variable_name),variable_value, &
        length=actual_length,status=env_status,trim_name=.true.)
    if(env_status/=0 .or. actual_length<1 .or. actual_length>len(variable_value))then
        write(*,*) 'FATAL ERROR: missing or truncated release provenance environment.'
        write(*,*) 'variable = ',trim(variable_name)
        error stop error_code
    endif
end subroutine get_required_environment

logical function path_leaf_equals(path_value,expected_leaf)
    implicit none
    character(len=*), intent(in) :: path_value,expected_leaf
    integer :: first,last,j

    path_leaf_equals=.false.
    last=len_trim(path_value)
    do while(last>0 .and. (path_value(last:last)=='\' .or. path_value(last:last)=='/'))
        last=last-1
    enddo
    if(last<1)return
    first=1
    do j=last,1,-1
        if(path_value(j:j)=='\' .or. path_value(j:j)=='/')then
            first=j+1
            exit
        endif
    enddo
    if(first>last)return
    path_leaf_equals=trim(path_value(first:last))==trim(expected_leaf)
end function path_leaf_equals

logical function path_has_trailing_separator(path_value)
    implicit none
    character(len=*), intent(in) :: path_value
    integer :: last

    path_has_trailing_separator=.false.
    last=len_trim(path_value)
    if(last<1)return
    path_has_trailing_separator=path_value(last:last)=='\' .or. path_value(last:last)=='/'
end function path_has_trailing_separator

logical function is_hex_identity(value,required_length)
    implicit none
    character(len=*), intent(in) :: value
    integer, intent(in) :: required_length
    integer :: j

    is_hex_identity=.false.
    if(len_trim(value)/=required_length)return
    do j=1,required_length
        if(index('0123456789abcdefABCDEF',value(j:j))==0)return
    enddo
    is_hex_identity=.true.
end function is_hex_identity

subroutine archive_input_nml
    use hypic_platform, only: posix_host
    use the_whole_varibles
    implicit none
    integer :: cmdstat,exitstat
    character(len=900) :: copy_command,archive_path

    archive_path=trim(outputDir)//'1input.nml'
    if(posix_host)then
        copy_command='cp -- "'//trim(nmlfile)//'" "'//trim(archive_path)// &
            '" && chmod a-w -- "'//trim(archive_path)//'"'
    else
        copy_command='copy /B "'//trim(nmlfile)//'" "'//trim(archive_path)// &
            '" >nul && attrib +R "'//trim(archive_path)//'"'
    endif
    cmdstat=0
    exitstat=0
    call execute_command_line(trim(copy_command),wait=.true.,exitstat=exitstat,cmdstat=cmdstat)
    if(cmdstat/=0 .or. exitstat/=0)then
        write(*,*) 'FATAL ERROR: input NML could not be archived in the immutable case output.'
        write(*,*) 'source, destination = ',trim(nmlfile),' ',trim(archive_path)
        error stop 89
    endif
end subroutine archive_input_nml

subroutine record_build_provenance
    use hypic_platform, only: posix_host
    use the_whole_varibles
    implicit none
    integer :: provenance_unit,open_status,write_status,close_status,cmdstat,exitstat
    character(len=700) :: provenance_path,attrib_command

    if(outputDir(len_trim(outputDir):len_trim(outputDir))=='\' .or. &
        outputDir(len_trim(outputDir):len_trim(outputDir))=='/')then
        provenance_path=trim(outputDir)//'1build_provenance.dat'
    else
        provenance_path=trim(outputDir)//'\1build_provenance.dat'
    endif
    open(newunit=provenance_unit,file=trim(provenance_path),status='new', &
        action='write',iostat=open_status)
    if(open_status/=0)then
        write(*,*) 'FATAL ERROR: immutable build provenance file could not be created.'
        write(*,*) 'path, iostat = ',trim(provenance_path),open_status
        error stop 85
    endif
    write(provenance_unit,'(a)',iostat=write_status) 'schema=1'
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'case='//trim(run_case_name)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'version='//trim(build_version)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'tag='//trim(build_tag)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'commit='//trim(build_commit)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'exe_sha256='//trim(build_exe_sha256)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'manifest_sha256='//trim(build_manifest_sha256)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'build_type='//trim(build_type)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'nml_path='//trim(nmlfile)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'nml_sha256='//trim(run_nml_sha256)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'b0_resource_path='//trim(b0Dir)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'b0_resource_sha256='//trim(b0_resource_sha256)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'kap_resource_path='//trim(kapDir)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'kap_resource_sha256='//trim(kap_resource_sha256)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'plasma_load_resource_path='//trim(plasmaLoadDir)
    if(write_status/=0)goto 900
    write(provenance_unit,'(a)',iostat=write_status) 'plasma_load_resource_sha256='//trim(plasma_load_resource_sha256)
    if(write_status/=0)goto 900
    if(solverType==1 .and. quanboPhysicsLevel>=1)then
        write(provenance_unit,'(a)',iostat=write_status) &
            'quanbo_fit_resource_path='//trim(quanboFitFile)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'quanbo_fit_resource_sha256='//trim(quanbo_fit_resource_sha256)
        if(write_status/=0)goto 900
    endif
    if(solverType==1 .and. quanboPhysicsLevel==2 .and. iswitch_electron_landau==1)then
        write(provenance_unit,'(a)',iostat=write_status) &
            'quanbo_electron_fit_resource_path='//trim(quanboElectronLandauFitFile)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'quanbo_electron_fit_resource_sha256='//trim(quanbo_electron_fit_resource_sha256)
        if(write_status/=0)goto 900
    endif
    if(dev_fdfd_moment_override==1)then
        write(provenance_unit,'(a)',iostat=write_status) &
            'dev_fdfd_density_snapshot_path='//trim(dev_fdfd_density_snapshot)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'dev_fdfd_density_snapshot_sha256='//trim(dev_fdfd_density_snapshot_sha256)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'dev_fdfd_temperature_snapshot_path='//trim(dev_fdfd_temperature_snapshot)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'dev_fdfd_temperature_snapshot_sha256='//trim(dev_fdfd_temperature_snapshot_sha256)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'dev_fdfd_velocity_snapshot_path='//trim(dev_fdfd_velocity_snapshot)
        if(write_status/=0)goto 900
        write(provenance_unit,'(a)',iostat=write_status) &
            'dev_fdfd_velocity_snapshot_sha256='//trim(dev_fdfd_velocity_snapshot_sha256)
        if(write_status/=0)goto 900
    endif
    close(provenance_unit,iostat=close_status)
    if(close_status/=0)then
        write(*,*) 'FATAL ERROR: immutable build provenance file could not be closed.'
        error stop 87
    endif
    if(posix_host)then
        attrib_command='chmod a-w -- "'//trim(provenance_path)//'"'
    else
        attrib_command='attrib +R "'//trim(provenance_path)//'"'
    endif
    cmdstat=0
    exitstat=0
    call execute_command_line(trim(attrib_command),wait=.true.,exitstat=exitstat,cmdstat=cmdstat)
    if(cmdstat/=0 .or. exitstat/=0)then
        write(*,*) 'FATAL ERROR: build provenance file could not be marked read-only.'
        error stop 92
    endif
    return

900 continue
    close(provenance_unit,iostat=close_status)
    write(*,*) 'FATAL ERROR: immutable build provenance file could not be written.'
    write(*,*) 'path, iostat = ',trim(provenance_path),write_status
    error stop 88
end subroutine record_build_provenance

subroutine setRec
    use the_whole_varibles
    implicit none
    integer :: nmlid,nml_status

    namelist /recConfig/ &
        & rec_xv_loss, &
        & rec_plasma, &
        & rec_rf_field, &
        & rec_Ek_ave_z, &
        & rec_ions_rz, &
        & rec_density_Es_2D, &
        & rec_Erf_all_m, &
        & rec_dielectric_stat, &
        & rec_deposition, &
        & rec_pic_rf_spatial
    
    rec_xv_loss = 0
    rec_plasma = 1
    rec_rf_field = 1
    rec_Ek_ave_z = 1
    rec_ions_rz = 1
    rec_density_Es_2D = 1
    rec_Erf_all_m = 1
    rec_dielectric_stat = 1
    rec_deposition = 1
    rec_pic_rf_spatial = 0

    ! recConfig applies to normal runs as well.  The legacy condition silently
    ! ignored user settings and generated hundreds of MB of unwanted snapshots.
    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=recConfig, iostat=nml_status)
    close(nmlid)

    if(rec_pic_rf_spatial/=0.and.rec_pic_rf_spatial/=1)then
        error stop 'rec_pic_rf_spatial must be 0 or 1.'
    endif
    if(rec_pic_rf_spatial==1.and..not.rf_pic_coupling)then
        error stop 'rec_pic_rf_spatial requires the online RF/PIC path.'
    endif
end subroutine setRec
