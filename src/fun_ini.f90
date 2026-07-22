subroutine initialize
    use the_whole_varibles
    implicit none
    integer:: I_r,I_z,i1,i2,nmlid,nml_status
    real*8  r_resonance,z_resonance,b0_set
    real*8  total_cycles,tau_ion_predicted


    !<4namelist>
    namelist /ini/ &
        & mass_number, &
        & frequency, &
        & runHowManyPeriods, &
        & runRFonWhichPeriod, &
        & np_max, &
        & iswitch_dielectric, &
        & iswitch_v_closure_type, &
        & iswitch_T_closure_type, &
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
        & iswitch_antenna_type, &
        & irf_set, &
        & resistance, &
        & i_switch_B0, &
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
        & replayFieldDir, &
        & replayTrajectoryDir

    namelist /injectionConfig/ &
        & n0_set, &
        & ntar_set, &
        & deltaNtype, &
        & CrCzType, &
        & Cr_guess, &
        & Cz_guess, &
        & width_ne_r, &
        & z_inject_plane
    
    namelist /dev/ &
        & dev_Only4CalMag, &
        & dev_Only4CalE, &
        & convergeGateCV, &
        & convergeGateS, &
        & convergeGateTrf, &
        & iswitch_frozen_field, &
        & dev_only_replay, &
        & replayFieldDir, &
        & replayTrajectoryDir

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
    iswitch_baffle=0
    iswitch_cancel_Erf_before_peak=0
    iswitch_electrostatic_field=1
    iswitch_cancel_Es_before_peak=0
    iswitch_rf_solver=1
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

    ! default value, can be changed by namelist
    iswitch_v_closure_type=1
    iswitch_T_closure_type=0
    alpha_v=1.0d0
    density_floor_fraction=1.0d-4
    Ti_inj_perp=0.1d0
    Ti_inj_para=1.0d0
    TminLim=3.0d0
    width_ne_r=0.005d0
    z_inject_plane=huge(1.0d0)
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
    if(iswitch_electrostatic_field<0 .or. iswitch_electrostatic_field>1)then
        write(*,*) 'FATAL ERROR: iswitch_electrostatic_field must be 0 or 1.'
        error stop 23
    endif
    if(iswitch_rf_solver<0 .or. iswitch_rf_solver>1)then
        write(*,*) 'FATAL ERROR: iswitch_rf_solver must be 0 or 1.'
        error stop 24
    endif
    if(density_floor_fraction<0.0d0 .or. density_floor_fraction>=1.0d0)then
        write(*,*) 'FATAL ERROR: density_floor_fraction must satisfy 0 <= value < 1.'
        error stop 25
    endif
    if(iswitch_particle_baffle<0 .or. iswitch_particle_baffle>1)then
        write(*,*) 'FATAL ERROR: iswitch_particle_baffle must be 0 or 1.'
        error stop 26
    endif
    if(Ti_inj_perp<0.0d0 .or. Ti_inj_para<0.0d0)then
        write(*,*) 'FATAL ERROR: injection temperatures must be non-negative.'
        error stop 28
    endif
    if(iswitch_rf_solver==1 .and. CrCzType==2 .and. n0_set>0.0d0 .and. &
        abs(max_density_set/n0_set-1.0d0)>1.0d-6)then
        write(*,*) 'WARNING: max_density_set differs from n0_set in profile-integrated mode.'
        write(*,*) 'The first analytic FDFD density and later PIC refresh will use different scales.'
    endif

    if(len_trim(replayFieldDir)==0)replayFieldDir=outputDir
    if(len_trim(replayTrajectoryDir)==0)replayTrajectoryDir=outputDir

    call mkdir_if_not_exist
    call setRec

    !np_max = 10000 !@namelist

    mi=mass_number*mp
    mass_q_i_05=0.5*mi/qi
    q_mass_i=qi/mi
    coeff_Te_2=me/mi
    coeff_Te_3=8/(3*sqrt(pi))*coeff_Te_2

    trf=1/frequency
    
    !iswitch_dielectric=3 !@namelist
    !iswitch_T_closure_type = 1 !@namelist
    !k_closure_type=2 !@namelist
    !k_closure_type =1: 每一点用 find_kfc 闭合 k_parallel
    !               =0: 每一点用常数 k_constant 闭合 k_parallel
    !               =2: 每一点用自定义的 kap 文件闭合 k_parallel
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
    !                    =11, dual-strip right helical
    !iswitch_antenna_type=1 !@namelist

    !important: this version only tests i_switch_power_mode=0. !!!

    i_switch_power_mode=0;
    !1:set constant total power; 0: set constant current Irf

    !irf_set=500; !@namelist
    !A    use when i_switch_power_mode=0;

    power=1e3;             !W    use when i_switch_power_mode=1;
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
    td = trf * runHowManyPeriods
    ! t_power_on=1e-5; !@namelist
    !s
    t_power_on =  trf * runRFonWhichPeriod
    t_power_end=td*1.1
    dt_trf=1e-2;!when setting dt_trf=0, set dt according to tau_ion_predicted; others, use the value
    tau_ion_predicted=1e-2 !s, Predicted energy constraint time, or an typical ion existing time, used to find dt only when dt_trf=0.
    dt_run_fdfd=10*trf
    t_rec_evolution=1*trf !trf
    t_rec_trajectory=trf/200!trf

    call fdfd_ini
    call grid_ini
    if(z_inject_plane>0.5d0*huge(1.0d0))z_inject_plane=zs
    call antenna
    
    r_inject_cener=0.0;    !m, rc, central axial position of inject particle    

    !z_inject_cener=-0.17; !@namelist
    !m, zc, central axial position of inject particle   

    !width_ne_r=0.005      !@namelist
    width_ne_z=0.1         !m, zw
    width_ne_source_r=0.005
    width_ne_source_z=0.05
    r_resonance=r_inject_cener !m, radial resonant position,usually set r_resonance=r_inject_cener
    ! z_resonance=za !@namelist 
    !m,  axial resonant position,usually set z_resonance=za
    
    if(use_file_defined_density==1)then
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

    I_r=minloc(abs(r_resonance-r),1);
    I_z=minloc(abs(z_resonance-z),1);
    if(i_switch_B0==1)then
        B0_correction_factor=0.
    else
        B0_correction_factor=B_resonance/b0_DC(I_r,I_z,4)*1.0
        b0_DC=b0_DC*B0_correction_factor
    endif
    ! Axisymmetry requires Br(r=0)=0.  Some imported field maps retain a small
    ! interpolation residue on the axis, which otherwise creates a preferred
    ! transverse direction in the particle mover.
    b0_DC(1,:,1)=0.0d0
    b0_DC(1,:,4)=abs(b0_DC(1,:,3))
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
        ! irf_set is a peak sinusoidal current: <I(t)^2> = I_peak^2/2.
        irf_set=sqrt(2.0d0*power/resistance);
        i_now=irf_set;
    endif

    power_Joule=0.5D0*i_now**2*resistance;  ! W  (峰值电流，时均欧姆功率带 0.5)
    nn=max_density_set*0.01;
    
    if(tau_ion_predicted>td)tau_ion_predicted=td !when tau_ion>td, use td
    total_cycles=tau_ion_predicted/trf
    if(dt_trf<1e-10)then
        !set dt (Trf), according to the nature of energy conservation (loss <1%) in the RK4 format
        if(total_cycles<50)then
            dt_trf=5e-2
        elseif(total_cycles<1200)then
            dt_trf=2.5e-2
        elseif(total_cycles<1.5e5)then
            dt_trf=1e-2
        elseif(total_cycles<1.5e6)then
            dt_trf=5e-3
        else
            dt_trf=2.5e-3
        endif
    endif
    
    dt=dt_trf*trf;

    call configure_variable_particles
    call allocate_particle_arrays
    
    vi_ex=sqrt(qe_abs*ti_ini/mi);     ! one-component thermal speed used in legacy outputs
    ve_ex=sqrt(qe_abs*te_ini/me);     !expectation of ve :  average speed

    vi_ex_inj_perp=sqrt(qe_abs*Ti_inj_perp/mi);
    vi_ex_inj_para=sqrt(qe_abs*Ti_inj_para/mi);

    ek_ion_2D=ti_ini*1.5
    ek_ion_2D_r=ek_ion_2D/1.5
    t_rec_profiles=td/real(n_pic)


    call rec_para
    open (unit=42,file=trim(outputDir)//trim('1time_average.dat'),status='replace',iostat=ierror)
    open (unit=43,file=trim(outputDir)//trim('1time_trajectory.dat'),status='replace',iostat=ierror)
    if(iswitch_log==1)then
        open (unit=44,file=trim(outputDir)//trim('1loading_history.dat'),status='replace',iostat=ierror)
        close(44)
        open (unit=45,file=trim(outputDir)//trim('1performance_history.dat'),status='replace',iostat=ierror)
        close(45)
    endif

    if (iswitch_analytic_profile == 1 .or. iswitch_analytic_profile == 2) then
        call presetDensityProfile
    end if

    if (dev_Only4CalMag==1) then
        stop 'Only for calculating magnetic field, stop after background_b0'
    end if
    
    if ((iswitch_dielectric == 3 .or. iswitch_dielectric == 4) .and. k_closure_type == 2) call readKapFromFile
end subroutine initialize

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
    use the_whole_varibles
    implicit none

32  format(<nr>(e12.4,' '))
    open (unit=107,file=trim(outputDir)//trim('B0_real_load.txt'),status='unknown',iostat=ierror)
    write (107,32)b0_DC(1:nr,1:nz,1)
    write (107,32)b0_DC(1:nr,1:nz,3)
    close (107)
end subroutine record_real_B0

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
    implicit none
    real*8  :: ni_int,volume,ni_bd
    real*8  :: sr(1:nr),sz(1:nz),sr_half(2:nr),sz_half(2:nz)
    
    real*8, allocatable :: ni_custom_profile(:,:)

    integer :: file_unit, read_status
    character(len=100) :: input_filename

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


    do ir=1,nr
        do iz=1,nz
            if (ir <= nrp) then
                ni(ir,iz) = ni_custom_profile(ir, iz)
            else
                ni(ir,iz) = ni_bd
            endif
        enddo
    enddo
    
    deallocate(ni_custom_profile)

    do ir = 1, nr
        sr(ir) = sum(ni(ir, 1:nz))
    enddo

    do iz = 1, nz
        sz(iz) = 0.0
        do ir = 1, nr
            ! 乘以 r 是因为柱坐标下的积分元是 2*pi*r*dr*dz
            sz(iz) = sz(iz) + ni(ir, iz) * r(ir) 
        enddo
    enddo
    
    sr(1)=0;sr(nr)=0;
    sz(1)=0;sz(nz)=0;

    te_in_FDFD=te_ini

    sr_half(2:nr)=0.5*(sr(1:nr-1)+sr(2:nr))
    sz_half(2:nz)=0.5*(sz(1:nz-1)+sz(2:nz))
    
    if (maxval(sr_half) > 1.0e-20) sr_half=sr_half/maxval(sr_half)
    if (maxval(sz_half) > 1.0e-20) sz_half=sz_half/maxval(sz_half)

    ir=1;pdf_ne_r(ir)=0;
    ir=2;pdf_ne_r(ir)=pi*((dr*0.5)**2)*sr_half(ir)
    do ir=3,nr-1
        pdf_ne_r(ir)=pdf_ne_r(ir-1)+2*pi*(r2(ir)**2-r2(ir-1)**2)*sr_half(ir)
    enddo
    ir=nr;pdf_ne_r(ir)=pdf_ne_r(ir-1)+2*pi*(r(ir)**2-r2(ir-1)**2)*sr_half(ir)
    pdf_ne_r=pdf_ne_r/maxval(pdf_ne_r) !normalization
    do ir=1,nr
        if(abs(pdf_ne_r(ir)-1.)<1e-20)then
            pdf_ne_r(ir+1:nr)=2.0
            exit
        endif
    enddo

    iz=1;pdf_ne_z(iz)=0.
    iz=2;pdf_ne_z(iz)=0.5*dz*sz_half(iz)
    do iz=3,nz-1
        pdf_ne_z(iz)=pdf_ne_z(iz-1)+dz*sz_half(iz) !
    enddo
    iz=nz;pdf_ne_z(iz)=pdf_ne_z(iz-1)+0.5*dz*sz_half(iz)
    pdf_ne_z=pdf_ne_z/maxval(pdf_ne_z) !normalization

    do iz=1,nz
        if(abs(pdf_ne_z(iz)-1.)<1e-20)then
            pdf_ne_z(iz+1:nz)=2.0
            exit
        endif
    enddo

    pdf_ne_source_r = pdf_ne_r
    pdf_ne_source_z = pdf_ne_z
    
    ds=dr*dz
    ni_int=0.
    max_density_set = maxval(ni)
    
    do iz=1,nz-1
        do ir=1,nrp-1
            ni_int=ni_int+2*pi/max_density_set*1./4.*(ni(ir,iz)*r(ir)+ni(ir+1,iz)*r(ir+1) &
                &               +ni(ir,iz+1)*r(ir)+ni(ir+1,iz+1)*r(ir+1))*ds
        end do
    end do

    volume=pi*rp**2*zl
    ni_ave_ratio=ni_int/volume
    density_ave=ni_ave_ratio*max_density_set  !m-3

end subroutine set_ne_Te_ini_file

subroutine set_ne_Te_ini
    use the_whole_varibles
    implicit none
    real*8  :: ni_int,volume,ni_bd
    real*8  :: sr(1:nr),sz(1:nz),sr_half(2:nr),sz_half(2:nz)

    ni_bd=1e17; !m-3
    !set initial plasma
    ! Gaussian distribution: ni(r,z)=n0*exp(-r^2/(2*rw^2))*exp(-(z-zc)^2/(2*zw^2))
    ni=1e7; !initial set to avoid null value
    do ir=1,nr
        do iz=1,nz
            !if(i_plasma_region(ir,iz)>0.5)then
            tp1=exp(-(r(ir)-r_inject_cener)**2/(2*width_ne_r**2));
            tp2=exp(-(z(iz)-z_inject_cener)**2/(2*width_ne_z**2));
            ni(ir,iz)=ni_bd+max_density_set*(tp1*tp2);

            !exp distribution
            sr(ir)=1+max_density_set/ni_bd*tp1
            sz(iz)=1+max_density_set/ni_bd*tp2

            !!uniform source term
            !sr(ir)=1
            !sz(iz)=1
            !endif
        enddo
    enddo
    sr(1)=0;sr(nr)=0;
    sz(1)=0;sz(nz)=0;

    !ni=ni;
    te_in_FDFD=te_ini

    sr_half(2:nr)=0.5*(sr(1:nr-1)+sr(2:nr))
    sz_half(2:nz)=0.5*(sz(1:nz-1)+sz(2:nz))
    sr_half=sr_half/maxval(sr_half)
    sz_half=sz_half/maxval(sz_half)

    !PDF: density distribution probability
    ir=1;pdf_ne_r(ir)=0;
    ir=2;pdf_ne_r(ir)=pi*((dr*0.5)**2)*sr_half(ir)
    do ir=3,nr-1
        pdf_ne_r(ir)=pdf_ne_r(ir-1)+2*pi*(r2(ir)**2-r2(ir-1)**2)*sr_half(ir)
    enddo
    ir=nr;pdf_ne_r(ir)=pdf_ne_r(ir-1)+2*pi*(r(ir)**2-r2(ir-1)**2)*sr_half(ir)
    pdf_ne_r=pdf_ne_r/maxval(pdf_ne_r) !normalization
    do ir=1,nr
        if(abs(pdf_ne_r(ir)-1.)<1e-20)then
            pdf_ne_r(ir+1:nr)=2
            exit
        endif
    enddo

    iz=1;pdf_ne_z(iz)=0.
    iz=2;pdf_ne_z(iz)=0.5*dz*sz_half(iz)
    do iz=3,nz-1
        pdf_ne_z(iz)=pdf_ne_z(iz-1)+dz*sz_half(iz) !
    enddo
    iz=nz;pdf_ne_z(iz)=pdf_ne_z(iz-1)+0.5*dz*sz_half(iz)
    pdf_ne_z=pdf_ne_z/maxval(pdf_ne_z) !normalization

    do iz=1,nz
        if(abs(pdf_ne_z(iz)-1.)<1e-20)then
            pdf_ne_z(iz+1:nz)=2
            exit
        endif
    enddo

    !set plasma souce (inject with time)
    !plasma souce in z direction
    !set initial plasma
    ! Gaussian distribution: ni(r,z)=n0*exp(-r^2/(2*rw^2))*exp(-(z-zc)^2/(2*zw^2))
    !pdf_ne_source_r=pdf_ne_r

    do ir=1,nrp
        tp1=exp(-(r(ir)-r_inject_cener)**2/(2*width_ne_r**2)); !exp distribution
        sr(ir)=1+max_density_set/ni_bd*tp1
    enddo
    sr(1)=0;sr(nrp)=0;
    sr_half(2:nrp)=0.5*(sr(1:nrp-1)+sr(2:nrp))
    sr_half(2:nrp)=sr_half(2:nrp)/maxval(sr_half(2:nrp))

    !PDF: density distribution probability
    ir=1;pdf_ne_source_r(ir)=0;
    ir=2;pdf_ne_source_r(ir)=pi*((dr*0.5)**2)*sr_half(ir)
    do ir=3,nrp-1
        pdf_ne_source_r(ir)=pdf_ne_source_r(ir-1)+2*pi*(r2(ir)**2-r2(ir-1)**2)*sr_half(ir)
    enddo
    ir=nrp;pdf_ne_source_r(ir)=pdf_ne_source_r(ir-1)+2*pi*(r(ir)**2-r2(ir-1)**2)*sr_half(ir)
    pdf_ne_source_r=pdf_ne_source_r/maxval(pdf_ne_source_r) !normalization
    do ir=1,nrp
        if(abs(pdf_ne_source_r(ir)-1.)<1e-20)then
            pdf_ne_source_r(ir+1:nrp)=2
            exit
        endif
    enddo


    do iz=1,nz
        tp2=exp(-(z(iz)-z_inject_cener)**2/(2*width_ne_source_z**2));
        sz(iz)=1+max_density_set/ni_bd*tp2
    enddo
    sz_half(2:nz)=0.5*(sz(1:nz-1)+sz(2:nz))
    sz_half=sz_half/maxval(sz_half)

    iz=1;pdf_ne_source_z(iz)=0.
    iz=2;pdf_ne_source_z(iz)=0.5*dz*sz_half(iz)
    do iz=3,nz-1
        pdf_ne_source_z(iz)=pdf_ne_source_z(iz-1)+dz*sz_half(iz) !
    enddo
    iz=nz;pdf_ne_source_z(iz)=pdf_ne_source_z(iz-1)+0.5*dz*sz_half(iz)
    pdf_ne_source_z=pdf_ne_source_z/maxval(pdf_ne_source_z) !normalization

    do iz=1,nz
        if(abs(pdf_ne_source_z(iz)-1.)<1e-20)then
            pdf_ne_source_z(iz+1:nz)=2
            exit
        endif
    enddo

    !normalization
    ds=dr*dz
    ni_int=0.
    do iz=1,nz-1
        do ir=1,nrp-1
            ni_int=ni_int+2*pi/max_density_set*1./4.*(ni(ir,iz)*r(ir)+ni(ir+1,iz)*r(ir+1) &
                &               +ni(ir,iz+1)*r(ir)+ni(ir+1,iz+1)*r(ir+1))*ds
        end do
    end do

    volume=pi*rp**2*zl
    ni_ave_ratio=ni_int/volume
    density_ave=ni_ave_ratio*max_density_set  !m-3

end subroutine set_ne_Te_ini

subroutine set_ne_Te
    use the_whole_varibles
    implicit none

    ni=1e7;te_in_FDFD=0.2
    do ir=1,nr
        do iz=1,nz
            if(i_plasma_region(ir,iz)>0.5)then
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
        Ek_i_initial = Ek_i_initial + mass_q_i_05*sum(v(ip,1:3)**2)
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
    perf_source_gain_z = 0.0d0
    perf_exit_count = 0.0d0
    perf_inject_count = 0.0d0
    perf_t0 = t
    loading_stability_data(:,1:20)=0.0d0
    loading_cv_history(1:20)=0.0d0
    loading_s_history(1:20)=0.0d0
    loading_cv_percent=0.0d0
    loading_s_percent=0.0d0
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
    diag_pred_pass_actual_pass=0_8
    diag_pred_pass_actual_reflect=0_8
    diag_pred_reflect_actual_pass=0_8
    diag_pred_reflect_actual_reflect=0_8
    if(iswitch_online_diagnostics==1)call initialize_online_diagnostics
end subroutine power_ini

subroutine configure_variable_particles
    use the_whole_varibles
    implicit none
    real*8 :: sigma_parallel,a_flux,normal_pdf,normal_cdf
    real*8 :: source_shape_left,source_shape_right,background_ratio
    integer*4 :: ir_source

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

    ! Integrate the same Gaussian radial source shape used by the inlet CDF.
    ! The small analytic-profile background is included and normalized so
    ! n0_set denotes the on-axis inlet density.
    background_ratio=1.0d17/max(n0_set,1.0d-30)
    source_effective_area=0.0d0
    do ir_source=1,nrp-1
        source_shape_left=(background_ratio+exp(-(r(ir_source)-r_inject_cener)**2 &
            /(2.0d0*width_ne_r**2)))/(1.0d0+background_ratio)
        source_shape_right=(background_ratio+exp(-(r(ir_source+1)-r_inject_cener)**2 &
            /(2.0d0*width_ne_r**2)))/(1.0d0+background_ratio)
        ! Match the sampling CDF, which excludes the exact axis and wall nodes.
        if(ir_source==1)source_shape_left=0.0d0
        if(ir_source+1==nrp)source_shape_right=0.0d0
        source_effective_area=source_effective_area+pi*(r(ir_source+1)**2-r(ir_source)**2) &
            *0.5d0*(source_shape_left+source_shape_right)
    enddo
    source_area_manual_ratio=source_effective_area/max(2.0d0*pi*rp**2*Cr_guess,1.0d-30)

    if (z_inject_plane + max(vz0+6.0d0*sigma_parallel,inlet_flux_speed) * dt >= zd) then
        write(*,*) 'FATAL ERROR: inlet injection layer reaches or exceeds zd.'
        write(*,*) 'z_inject_plane, zd, inlet_extent = ',z_inject_plane,zd, &
            max(vz0+6.0d0*sigma_parallel,inlet_flux_speed)*dt
        stop 16
    endif

    n_active = nint(ntar_set)
    if(CrCzType==1)then
        Mig=2.0d0*pi*n0_set*rp**2*zl*Cr*Cz/ntar_set
    else
        ! The automatic mode derives macro weight from the already-integrated
        ! initial density profile instead of independent Cr/Cz guesses.
        Mig=n0_set*ni_ave_ratio*pi*rp**2*zl/ntar_set
    endif
    n_macro = Mig
    if(CrCzType==1)then
        deltaN_real=ntar_set*inlet_flux_speed*dt/(zl*Cz)
    else
        deltaN_real=n0_set*source_effective_area*inlet_flux_speed*dt/n_macro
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
    allocate(particle_id(1:n_capacity))
    allocate(particle_origin(1:n_capacity),mirror_passed(1:n_capacity),mirror_predicted_pass(1:n_capacity))
    allocate(vz_inject(1:n_capacity))
    allocate(x_previous(1:n_capacity,1:3))
    x=0.0d0
    v=0.0d0
    v_e=0.0d0
    t_np=0.0d0
    x_to_grid=0.0d0
    ir1_iz1_grid=0
    particle_id=0
    particle_origin=0
    mirror_passed=0
    mirror_predicted_pass=0
    vz_inject=0.0d0
    x_previous=0.0d0
    np_loss_rec = n_capacity
    if (rec_xv_loss == 1) then
        allocate(xv_loss(1:np_loss_rec,1:7))
        xv_loss=0.
    end if
end subroutine allocate_particle_arrays

subroutine presetDensityProfile
    use the_whole_varibles
    implicit none
    integer :: nmlid
    real*8:: plasma_load(1:nr,1:4*nz)
    real*8 :: detRad, detPow, indVal, tpr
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

202 format(<nr>(e12.5,' '))
    if (iswitch_analytic_profile == 1) then
        open (unit=2006,file=trim(plasmaLoadDir),status='old',action='read',iostat=ierror)
        read (2006,202)plasma_load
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

    end if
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
    use the_whole_varibles
    implicit none

203 format(<nr>(e12.5,' '))
    open (unit=2007,file=trim(kapDir),status='old',action='read',iostat=ierror)
    read (2007,*)kap_ll_read_raw
    close(2007)

    kap_ll_read(1:nr,1:nz)=dcmplx(kap_ll_read_raw(1:nr,1:nz),kap_ll_read_raw(1:nr,nz+1:2*nz))

    if(iswitch_display==1)then
        write(*,*)'The wavenumber has been loaded.'
    endif

end subroutine readKapFromFile

subroutine mkdir_if_not_exist
    use the_whole_varibles
    implicit none

    call mkdir_one_dir(outputDir)
    if(len_trim(replayFieldDir)>0)call mkdir_one_dir(replayFieldDir)
    if(len_trim(replayTrajectoryDir)>0)call mkdir_one_dir(replayTrajectoryDir)
end subroutine mkdir_if_not_exist

subroutine mkdir_one_dir(dir_name)
    implicit none
    character(len=*), intent(in) :: dir_name
    integer :: cmdstat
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

    cmd = 'if not exist "' // trim(probe_path) // '" mkdir "' // trim(dir_path) // '"'
    call execute_command_line(trim(cmd), exitstat=cmdstat)
end subroutine mkdir_one_dir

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
        & rec_deposition
    
    rec_xv_loss = 0
    rec_plasma = 1
    rec_rf_field = 1
    rec_Ek_ave_z = 1
    rec_ions_rz = 1
    rec_density_Es_2D = 1
    rec_Erf_all_m = 1
    rec_dielectric_stat = 1
    rec_deposition = 1

    ! recConfig applies to normal runs as well.  The legacy condition silently
    ! ignored user settings and generated hundreds of MB of unwanted snapshots.
    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=recConfig, iostat=nml_status)
    close(nmlid)

end subroutine setRec
