subroutine fdfd_ini
    use the_whole_varibles
    implicit none

    integer :: nmlid,fit_path_status

    namelist /fdfdConfig/ &
        & mTruncation, &
        & iswitch_specific_mode, &
        & m_specific, &
        & iswitch_vacum_dielectric_type, &
        & solverType, &
        & fdfdConservativeInterface, region9AuditVariant, region9CutCellInterface, region9CellAxisConsistent, &
        & quanboPhysicsLevel, quanboPicColdControl, quanboIonSck2, &
        & quanboFullAccess, &
        & quanboOpenBoundary, &
        & quanboPmlCells, &
        & quanboPmlMaxThickness, &
        & quanboPmlOrder, &
        & quanboPmlStrength, &
        & quanboFitFile, &
        & quanboUniformTolerance, &
        & quanboAssumeZeroParallelFlow, &
        & quanboColdLimitTest, &
        & iswitch_kinetic_Eminus, &
        & iswitch_electron_landau, &
        & quanboElectronLandauFitFile, &
        & quanboElectronCollisionFractionOverride, &
        & quanboLinearSolver, &
        & quanboGmresRestart, &
        & quanboGmresMaxIterations, &
        & quanboGmresTolerance, &
        & quanboMaxOutOfBandEnergyFraction, &
        & quanboRequireStatisticalIonClosure, dev_rf_jz_snapshot
    
    namelist /boundaryConfig/ &
        & switch_plasma_vacuum_boundary, &
        & switch_z_boundary, &
        & switch_boundary_half_variables, &
        & switch_r_0_boundary, &
        & switch_source_type, &
        & switch_divE

    ! Omitted selectors in historical NML files must retain the legacy FDFD
    ! path exactly.
    iswitch_specific_mode=0; mTruncation=1; m_specific=-1
    solverType=0
    region9AuditVariant=0
    region9CutCellInterface=0
    region9CellAxisConsistent=0
    fdfdConservativeInterface=0
    quanboPhysicsLevel=0
    quanboIonSck2=0
    quanboPicColdControl=0
    quanboFullAccess=0
    quanboOpenBoundary=0
    quanboPmlCells=12
    quanboPmlMaxThickness=4.0d-2
    quanboPmlOrder=3
    quanboPmlStrength=6.0d0
    quanboFitFile=''
    quanboUniformTolerance=1.0d-6
    quanboAssumeZeroParallelFlow=0
    quanboColdLimitTest=0
    iswitch_kinetic_Eminus=0
    iswitch_electron_landau=0
    quanboElectronLandauFitFile=''
    quanboElectronCollisionFractionOverride=-1.0d0
    quanboLinearSolver=0
    quanboGmresRestart=40
    quanboGmresMaxIterations=400
    quanboGmresTolerance=1.0d-10
    quanboMaxOutOfBandEnergyFraction=0.6d0
    quanboRequireStatisticalIonClosure=0
    dev_rf_jz_snapshot=''

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=fdfdConfig)
    close(nmlid)

    if(quanboIonSck2<0.or.quanboIonSck2>1)error stop 'quanboIonSck2 must be 0 or 1'
    if(quanboIonSck2==1.and.(solverType/=1.or.quanboPhysicsLevel/=3.or.quanboLinearSolver/=2.or. &
      .not.rf_cell_material_active()))error stop 'Ion SCK needs Level 3 regular PEC field-Schur solver'
    if(region9CellAxisConsistent<0.or.region9CellAxisConsistent>1)error stop 250
    if(region9CellAxisConsistent==1)then
      if(region9AuditVariant/=7.or.region9CutCellInterface/=0.or.quanboOpenBoundary/=0.or. &
         solverType/=1.or.(quanboPhysicsLevel/=0.and.quanboPhysicsLevel/=3))then
        write(*,*)'FATAL: consistent cell axis requires variant 7, selector 0, PEC and cold/paper E+.'
        error stop 250
      endif
    endif
    if(region9CutCellInterface<0.or.region9CutCellInterface>8)error stop 250
    if(region9CutCellInterface>0)then
        if(region9AuditVariant/=7.or.solverType/=1.or.quanboOpenBoundary/=0)then
            write(*,*)'FATAL: cut-cell shoulder requires compatible variant 7, PEC, and step geometry.'
            error stop 250
        endif
    endif

    if(iswitch_specific_mode==2)then
        if(.not.rf_cell_material_active().or.solverType/=1.or.quanboOpenBoundary/=0.or. &
            (quanboPhysicsLevel/=0.and.quanboPhysicsLevel/=3)) &
            error stop 'Odd modes require compatible PEC cells and Level 0 or 3'
        if(mTruncation<1.or.mTruncation>9.or.mod(mTruncation,2)/=1) &
            error stop 'mTruncation must be one of 1, 3, 5, 7, 9 for odd modes'
        if(.not.any(iswitch_antenna_type==[11,12]).and. &
           .not.(any(iswitch_antenna_type==[-1,1,4]).and.mTruncation==1)) &
            error stop 'Odd modes require type 11/12, or type +/-1/4 with mTruncation=1'
    endif
    if(iswitch_antenna_type==0)then
        m_start=0
        m_end=-m_start
        m_delta=+2
    else
        m_start=-mTruncation
        m_end=-m_start
        m_delta=+1

        if(iswitch_specific_mode == 1)then
            m_start = m_specific
            m_end = m_specific
            m_delta=+2
        else if(iswitch_specific_mode==2)then
            m_delta=2
            write(*,'(a,3i4)')'Odd-m RF range (first,last,step): ',m_start,m_end,m_delta
        end if
    endif

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=boundaryConfig)
    close(nmlid)

    ! The present matrix assembly implements one fixed plasma/vacuum interface:
    ! vacuum div(E)=0 at the shared radial face together with J_r=0 on the
    ! plasma tensor.  Historical input decks label that implementation 43/2,
    ! but the two switches never selected alternative equations.  Reject any
    ! other value instead of silently claiming an unimplemented boundary.
    if(switch_plasma_vacuum_boundary/=43)then
        write(*,*) 'FATAL ERROR: only the fixed plasma/vacuum boundary token 43 is implemented.'
        error stop 51
    endif
    if(switch_divE/=2)then
        write(*,*) 'FATAL ERROR: only the fixed div(E) boundary token 2 is implemented.'
        error stop 52
    endif
    if(switch_r_0_boundary/=1)then
        write(*,*) 'FATAL ERROR: only switch_r_0_boundary=1 is validated for production.'
        write(*,*) 'Mode 2 replaces the smooth-axis row with a pathological axis-point PDE.'
        error stop 53
    endif
    if(fdfdConservativeInterface<0.or.fdfdConservativeInterface>3.or.fdfdConservativeInterface==2)error stop 210
    if(fdfdConservativeInterface==1.and.solverType==1.and. &
        quanboPhysicsLevel/=0.and.quanboPhysicsLevel/=3)then
        write(*,*) 'FATAL: conservative interface supports cold or paper E+ only.'
        error stop 210
    endif
    if(solverType<0 .or. solverType>1)then
        write(*,*) 'FATAL ERROR: solverType must be 0 (FDFD) or 1 (QuanBO-CYL).'
        error stop 54
    endif
    if(quanboPhysicsLevel<0 .or. quanboPhysicsLevel>3)then
        write(*,*) 'FATAL ERROR: validated QuanBO-CYL physics levels are 0 through 3.'
        error stop 55
    endif
    if(quanboFullAccess<0 .or. quanboFullAccess>1)then
        write(*,*) 'FATAL ERROR: quanboFullAccess must be 0 or 1.'
        error stop 72
    endif
    if(quanboFullAccess==1 .and. &
        .not.(solverType==1 .and. (quanboPhysicsLevel==2 .or. quanboPhysicsLevel==3)))then
        write(*,*) 'FATAL ERROR: quanboFullAccess is defined only for QuanBO-CYL Levels 2 and 3.'
        error stop 73
    endif
    if(quanboOpenBoundary<0 .or. quanboOpenBoundary>1)then
        write(*,*) 'FATAL ERROR: quanboOpenBoundary must be 0 (legacy) or 1 (two-sided PML).'
        error stop 56
    endif
    if(solverType==1 .and. quanboOpenBoundary==1 .and. &
        (quanboPmlCells<4 .or. quanboPmlMaxThickness<=0.0d0 .or. &
        quanboPmlOrder<1 .or. &
        quanboPmlStrength<=0.0d0))then
        write(*,*) 'FATAL ERROR: PML requires cells>=4, positive max thickness/strength, and order>=1.'
        error stop 65
    endif
    if(.not.(quanboUniformTolerance>0.0d0))then
        write(*,*) 'FATAL ERROR: quanboUniformTolerance must be positive.'
        error stop 57
    endif
    if(solverType==1 .and. quanboPhysicsLevel==3 .and. len_trim(quanboFitFile)==0)then
        call get_environment_variable('HYPIC_QUANBO_LEVEL3_DEFAULT_FIT_PATH', &
            quanboFitFile,status=fit_path_status)
        if(fit_path_status/=0)quanboFitFile=''
    endif
    if(solverType==1 .and. quanboPhysicsLevel>=1 .and. len_trim(quanboFitFile)==0)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL kinetic levels require quanboFitFile.'
        error stop 58
    endif
    if(quanboAssumeZeroParallelFlow<0 .or. quanboAssumeZeroParallelFlow>1)then
        write(*,*) 'FATAL ERROR: quanboAssumeZeroParallelFlow must be 0 or 1.'
        error stop 59
    endif
    if(quanboColdLimitTest<0 .or. quanboColdLimitTest>1)then
        write(*,*) 'FATAL ERROR: quanboColdLimitTest must be 0 or 1.'
        error stop 74
    endif
    if(quanboColdLimitTest==1 .and. &
        .not.(solverType==1 .and. quanboPhysicsLevel==3 .and. &
        dev_Only4CalE==1 .and. quanboRequireStatisticalIonClosure==0))then
        write(*,*) 'FATAL ERROR: cold-limit test requires dev-only Level 3 without PIC closure.'
        error stop 75
    endif
    if(iswitch_kinetic_Eminus<0 .or. iswitch_kinetic_Eminus>1)then
        write(*,*) 'FATAL ERROR: iswitch_kinetic_Eminus must be 0 or 1.'
        error stop 63
    endif
    if(iswitch_kinetic_Eminus==1 .and. &
        .not.(solverType==1 .and. quanboPhysicsLevel==2))then
        write(*,*) 'FATAL ERROR: kinetic Eminus is implemented only for QuanBO-CYL Level 2.'
        error stop 64
    endif
    if(iswitch_electron_landau<0 .or. iswitch_electron_landau>1)then
        write(*,*) 'FATAL ERROR: iswitch_electron_landau must be 0 or 1.'
        error stop 66
    endif
    if(iswitch_electron_landau==1 .and. &
        .not.(solverType==1 .and. quanboPhysicsLevel==2))then
        write(*,*) 'FATAL ERROR: electron Landau closure is implemented only for QuanBO-CYL Level 2.'
        error stop 67
    endif
    if(iswitch_electron_landau==1 .and. len_trim(quanboElectronLandauFitFile)==0)then
        write(*,*) 'FATAL ERROR: electron Landau closure requires quanboElectronLandauFitFile.'
        error stop 68
    endif
    if(quanboElectronCollisionFractionOverride<0.0d0 .and. &
        abs(quanboElectronCollisionFractionOverride+1.0d0)>1.0d-12)then
        write(*,*) 'FATAL ERROR: quanboElectronCollisionFractionOverride must be -1 or nonnegative.'
        error stop 69
    endif
    if(quanboLinearSolver<0 .or. quanboLinearSolver>2)then
        write(*,*) 'FATAL ERROR: quanboLinearSolver must be 0, 1, or 2.'
        error stop 60
    endif
    if(quanboGmresRestart<5 .or. quanboGmresRestart>merge(1000,400,region9AuditVariant==7) .or. &
        quanboGmresMaxIterations<quanboGmresRestart .or. &
        quanboGmresTolerance<=0.0d0 .or. quanboGmresTolerance>=1.0d0)then
        write(*,*) 'FATAL ERROR: invalid QuanBO-CYL GMRES controls.'
        error stop 61
    endif
    if(quanboMaxOutOfBandEnergyFraction<=0.0d0 .or. &
        quanboMaxOutOfBandEnergyFraction>1.0d0)then
        write(*,*) 'FATAL ERROR: quanboMaxOutOfBandEnergyFraction must be in (0,1].'
        error stop 62
    endif
    if(quanboRequireStatisticalIonClosure<0 .or. &
        quanboRequireStatisticalIonClosure>1)then
        write(*,*) 'FATAL ERROR: quanboRequireStatisticalIonClosure must be 0 or 1.'
        error stop 70
    endif
    if(quanboRequireStatisticalIonClosure==1 .and. &
        .not.(solverType==1 .and. (quanboPhysicsLevel==2 .or. quanboPhysicsLevel==3) .and. &
        iswitch_v_closure_type==2 .and. iswitch_T_closure_type==2 .and. &
        quanboAssumeZeroParallelFlow==0))then
        write(*,*) 'FATAL ERROR: required PIC ion closure needs Level 2, statistical U/T, and flow enabled.'
        error stop 71
    endif

    if(quanboPicColdControl<0.or.quanboPicColdControl>1)error stop 252
    rf_pic_coupling=iswitch_rf_solver==1.and.solverType==1.and. &
        (quanboPhysicsLevel==3.or.quanboPicColdControl==1).and. &
        dev_Only4CalE==0.and.dev_Only4CalMag==0.and.dev_only_replay==0.and.iswitch_frozen_field==0
    if(quanboPicColdControl==1.and.(.not.rf_pic_coupling.or.quanboPhysicsLevel/=0))then
        write(*,*)'FATAL: quanboPicColdControl requires online PIC with Level 0.'
        error stop 252
    endif
    if(rf_pic_coupling)then
        if(iswitch_RF2/=0.or.iswitch_analytic_profile/=0.or.dev_fdfd_moment_override/=0.or. &
            len_trim(dev_rf_jz_snapshot)/=0.or.fdfdConservativeInterface==3.or. &
            iswitch_T_closure_type/=2.or.iswitch_v_closure_type/=2)then
            write(*,*)'FATAL: online cold/kinetic coupling requires a live single RF tone and statistical U/T.'
            error stop 252
        endif
    endif

    !switch_plasma_vacuum_boundary=43 !switch boundary of plasma-vacuum rp; 0:nothing more; 1:tangent continuous ;2:tangent continuous + Div(E)=0(vacuum);
    !3 :tangent continuous + Div(E)=0 + Jpn=0
    !4 :tangent continuous + Div(E)=0 + pdv{Dn}{r}continuous
    !5 :tangent continuous + Div(E)=0 + Dn condinuous
    !7 :tangent continuous + Div(E)=0[outside] + Div(D)=0[inside]
    !8 :tangent continuous + B_th continuous
    !1X : only Ez continuous + X[don't use]
    !2X : X + Ez continuous
    !switch_z_boundary=1 ! switch boundary condition of z=0/l; 1:conductor Boundary  ;  ; 3: z=0:conductor;z=zl:absorbing(For Vacuum Benchmark)
    !switch_boundary_half_variables=1 !Switch how to handle variables on half Grid in boundaries.
    !0 : by eqs(inside) or extrapolation (outside);
    !1: Interpolation/Extrapolation to find it's quantity or derivative at boundary
    !switch_r_0_boundary=2   !Switch how to handle the boundary condition of r=0. 1:old 2:new;
    !switch_source_type=1 !0: z=0 Source(For Benchmark) 1:Antenna
    !switch_divE=2!  0: ignore div(E) ; 1:not ignore div(E)(div(E) neq ===0); 2:ignore div(E) in Vacuum and nod ignore in Plasma Area
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!MUST NOT SET IT TO 0 (Except TESTing)
end subroutine fdfd_ini

subroutine maxwell_FDFD
    use the_whole_varibles
    IMPLICIT NONE
    real*8 :: axis_regularity_numerator,axis_regularity_denominator
    call find_func_cputime_1_of_2  !-------------------1/2


    if(iswitch_RF2==  1  .and. mod(maxwellcount,2)==1)then
        om=2*pi*frequency2;
    else
        om=2*pi*frequency;
    endif
    omc2=(om/c)**2
    iom=i*om*mu0

    if (dev_Only4CalE == 1) then
        call dev_FDFD_pre
    end if

    call find_Dielectric_tensor
    call set_0

    axis_regularity_numerator=0.0d0
    axis_regularity_denominator=0.0d0


    do m= m_start,m_end,m_delta
        m_real=dble(m)
        im=dcmplx(0.0d0,1.0d0)*m
        call antenna(.true.)
        if(region9AuditVariant==7)call region9_compatible_device_source
        if(region9AuditVariant==5.or.region9AuditVariant==6)call region9_compatible_antenna_source
        call calculate_antenna_source_norm
        call set_eq_b
        call set_A
        call do_reallocate
        if(region9AuditVariant==7.and.quanboLinearSolver==2)then
            call quanbo_complex_coo_gmres_solve(A_helicon,eq_xlast(m,:),eq_b)
        else
            call complex_coo_pardiso_solve(A_helicon,eq_xlast(m,:),eq_b)
        endif
        call totalsolve
        if(region9AuditVariant==7)then
            A_quanbo=A_helicon
            call region9_device_audit(eq_xlast(m,:))
            deallocate(A_quanbo.row,A_quanbo.col,A_quanbo.val)
        endif
        call record_region9_audit
        call record_region9_vacuum_operator
        if(fdfdConservativeInterface==1)call rf_record_conservative_balance
        call accumulate_axis_regularity(axis_regularity_numerator,axis_regularity_denominator)
    enddo
    if(axis_regularity_denominator>tiny(1.0d0))then
        fdfd_axis_regularity_relative_error=sqrt(axis_regularity_numerator/axis_regularity_denominator)
    else
        fdfd_axis_regularity_relative_error=0.0d0
    endif
    !call find_irf_now
    call update_and_calculate
    call record_antenna_source_history
    maxwellcount=maxwellcount+1
    call record_loading_history(2)
    call record_dielectric_health_history

    if (dev_Only4CalE == 1) then
        call dev_FDFD_post
    end if

    call find_func_cputime_2_of_2(func_time(9))  !-----2/2
end subroutine maxwell_FDFD

subroutine accumulate_axis_regularity(numerator,denominator)
    use the_whole_varibles
    implicit none
    real*8, intent(inout) :: numerator,denominator
    complex*16 :: er_axis,regularity_residual

    if(abs(m)/=1)return
    do iz=2,nz-1
        ! Er is radially staggered.  This is the same second-order axis
        ! extrapolation used by the explicit |m|=1 regularity boundary row.
        er_axis=1.5d0*e_m(1,iz,1)-0.5d0*e_m(2,iz,1)
        if(rf_regular_pole_active())er_axis=e_m(1,iz,1)
        regularity_residual=e_m(1,iz,2)-i*dble(m)*er_axis
        numerator=numerator+abs(regularity_residual)**2
        denominator=denominator+abs(e_m(1,iz,2))**2+abs(er_axis)**2
    enddo
end subroutine accumulate_axis_regularity

subroutine dev_FDFD_pre
    use the_whole_varibles
    implicit none
    integer :: snapshot_unit,snapshot_status,i_block,last_snapshot_block
    real*8, allocatable :: snapshot_block(:,:)

    if(dev_fdfd_moment_override==0)return
    if(dev_fdfd_moment_override/=1)then
        write(*,*) 'FATAL ERROR: dev_fdfd_moment_override must be 0 or 1.'
        error stop 91
    endif
    if(len_trim(dev_fdfd_density_snapshot)==0 .or. &
        len_trim(dev_fdfd_temperature_snapshot)==0 .or. &
        len_trim(dev_fdfd_velocity_snapshot)==0)then
        write(*,*) 'FATAL ERROR: FDFD moment override requires density, temperature, and velocity snapshots.'
        error stop 92
    endif

    allocate(snapshot_block(1:nr,1:nz))

    ! density_Es_2D block 8 is the physical ion density ni.  Reading the
    ! production snapshot directly avoids inventing a second conversion file.
    open(newunit=snapshot_unit,file=trim(dev_fdfd_density_snapshot), &
        status='old',action='read',iostat=snapshot_status)
    if(snapshot_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open density snapshot: ',trim(dev_fdfd_density_snapshot)
        error stop 93
    endif
    do i_block=1,8
        read(snapshot_unit,*,iostat=snapshot_status)snapshot_block
        if(snapshot_status/=0)then
            write(*,*) 'FATAL ERROR: malformed density snapshot block ',i_block
            error stop 94
        endif
    enddo
    close(snapshot_unit)
    ni=snapshot_block

    ! dielectric_stat blocks 8 and 9 are the ion parallel/perpendicular
    ! temperatures actually supplied to the dielectric calculation.
    open(newunit=snapshot_unit,file=trim(dev_fdfd_temperature_snapshot), &
        status='old',action='read',iostat=snapshot_status)
    if(snapshot_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open temperature snapshot: ',trim(dev_fdfd_temperature_snapshot)
        error stop 95
    endif
    last_snapshot_block=9
    if(iswitch_mirror_mode==1)last_snapshot_block=13
    do i_block=1,last_snapshot_block
        read(snapshot_unit,*,iostat=snapshot_status)snapshot_block
        if(snapshot_status/=0)then
            write(*,*) 'FATAL ERROR: malformed temperature snapshot block ',i_block
            error stop 96
        endif
        if(i_block==8)t_depo(:,:,1)=snapshot_block
        if(i_block==9)t_depo(:,:,2)=snapshot_block
        if(i_block==12)n_depo=snapshot_block
        if(i_block==13)n_eff_depo=snapshot_block
    enddo
    close(snapshot_unit)

    ! Mirror replays raw PIC statistics with its historical occupancy gate.
    ! VASIMR paper snapshots already contain the prescribed effective closure.
    ! Reapplying the mirror gate would change the archived VASIMR background.
    if(iswitch_mirror_mode==1)then
    ! Snapshot replay must use the same effective closure as an online solve.
    ! Raw moment files can contain zeros and noisy drifts in cells below the
    ! Kish-occupancy gate; those cells use the configured physical floor and the
    ! previous (initially zero) drift rather than inventing local kinetics.
    where(n_eff_depo<closure_min_effective_particles .or. n_depo<1.0d-10 &
        .or. t_depo(:,:,1)<TminLim)
        t_depo(:,:,1)=TminLim
    endwhere
    where(n_eff_depo<closure_min_effective_particles .or. n_depo<1.0d-10 &
        .or. t_depo(:,:,2)<TminLim)
        t_depo(:,:,2)=TminLim
    endwhere
    select case(refine_T_before_diel_type)
    case(1)
        t_depo(:,:,2)=t_depo(:,:,1)
    case(2)
        where(t_depo(:,:,2)/t_depo(:,:,1)>anisotropy_limit)
            t_depo(:,:,2)=t_depo(:,:,1)*anisotropy_limit
        endwhere
    case(3)
        t_depo(:,:,2)=(t_depo(:,:,1)+2.0d0*t_depo(:,:,2))/3.0d0
        t_depo(:,:,1)=t_depo(:,:,2)
    end select

    endif

    ! dielectric_stat block 6 is the field-aligned ion drift closure.
    open(newunit=snapshot_unit,file=trim(dev_fdfd_velocity_snapshot), &
        status='old',action='read',iostat=snapshot_status)
    if(snapshot_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open velocity snapshot: ',trim(dev_fdfd_velocity_snapshot)
        error stop 97
    endif
    do i_block=1,6
        read(snapshot_unit,*,iostat=snapshot_status)snapshot_block
        if(snapshot_status/=0)then
            write(*,*) 'FATAL ERROR: malformed velocity snapshot block ',i_block
            error stop 98
        endif
    enddo
    close(snapshot_unit)
    nu_depo(:,:,6)=snapshot_block
    if(iswitch_mirror_mode==1)then
    vl_closure_prev=0.0d0
    where(n_eff_depo>=closure_min_effective_particles .and. n_depo>=1.0d-10)
        vl_closure_prev=snapshot_block
    endwhere
    else
        vl_closure_prev=snapshot_block
    endif
    nu_depo_in_FDFD(:,:,6)=vl_closure_prev

    ! Make the override deterministic: all nodes use the supplied moments,
    ! independent of the historical macro-particle occupancy gate.
    n_depo=max(1.0d0,closure_min_effective_particles+1.0d0)
    n_eff_depo=n_depo
    statistic_ready=1
    deallocate(snapshot_block)

    write(*,'(a)') 'FDFD moment counterfactual override loaded.'
    write(*,'(a,a)') '  density:    ',trim(dev_fdfd_density_snapshot)
    write(*,'(a,a)') '  temperature:',trim(dev_fdfd_temperature_snapshot)
    write(*,'(a,a)') '  velocity:   ',trim(dev_fdfd_velocity_snapshot)

end subroutine dev_FDFD_pre

subroutine dev_FDFD_post
    use the_whole_varibles
    implicit none

    call record_dev_FDFD
    if(iswitch_frozen_field==1)call record_replay_fields
    stop 'stop after dev_FDFD_post for only calculating E and dielectric tensor'

end subroutine dev_FDFD_post

subroutine do_reallocate
    use the_whole_varibles
    IMPLICIT NONE
    integer i_reallocate

    if(iswitch_RF2 ==  1 )then
        i_reallocate=1
    else
        i_reallocate=2
    endif

    if(maxwellcount>i_reallocate) return   !only for the first calculation of FDFD
    if(maxwellcount==0)then
        nzmax_pt=merge(A_helicon.nzmax,nzmax_pt,A_helicon.nzmax>nzmax_pt)
        call reallocate(A_helicon,2*A_helicon.nzmax)
        ! *2 to make sure the A_helicon of other m modes would not overflow!!!
    endif
    if(maxwellcount==i_reallocate) call reallocate(A_helicon,nzmax_pt)

end subroutine do_reallocate

subroutine find_Dielectric_tensor
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*8::n_err,n_sec
    real*8::ikap,vl,vl_pic,fcr,err_kap,raw_ion_anisotropy,effective_ion_temperature
    real*8::tpp(1:2,1:2)! parallel or perp; i or e ; eV
    real*8::ti_ll,ti_perp,te_ll,te_perp
    complex*16::err_now,kap1,kap2,kapt,scat
    complex*16::kap_ll,func,fc1,fc2,kap_rec(1:nr,1:nz)
    complex*16::Ak(1:3,1:2),Bk(1:2) !(N=-1,0,+1;L=i,e),n_B=0
    Complex*16 :: omcr,omcz
    Complex*16 :: sigma_0,sigma_1,ve_iom2,ve_iom
    Complex*16 :: omce,omci,qim,qem !Defined and just used in find_Dielectric_tensor,mei
    Complex*16 :: ompi2,ompe2,omci2,omce2 !Defined and just used in find_Dielectric_tensor
    Complex*16 K_perp,K_phi,K_ll,coeff_ve_om,coeff_vi_om
    Complex*16 :: omega_d
    Complex*16 :: K_perp_i,K_phi_i,K_ll_i,K_perp_e,K_phi_e,K_ll_e
    real*8     b0r,b0z,b0_abs,b02,om2,ve,vi,coeff_ompi2,coeff_ompe2
    real*8     te_collision,b0_reference,b0_singularity_floor
    real*8 :: tensor_error_numerator,tensor_error_denominator
    logical :: active_plasma_node,interior_plasma_node
    real*8     ion_dissipative_eigenvalues(1:3),ion_min_local,vth_parallel
    complex*16 ion_zeta_diagnostic(1:3)
    logical :: tensor_coefficients_finite
    !--------------------------coefficient--------------------------!

    ! change
    ! Preserve the actual density state and assemble the density seen by the
    ! dielectric tensor separately.  Modes 1/2 retain their legacy all-domain
    ! prescribed target.  Mode 3 is the Ilin-style hybrid target: prescribed
    ! upstream of the internal PIC inlet and PIC-derived downstream.
    ni_in_FDFD=ni
    if(iswitch_analytic_profile==1 .or. iswitch_analytic_profile==2)then
        ni_in_FDFD=ni_read
    elseif(iswitch_analytic_profile==3 .and. iz_inject_plane>1)then
        ni_in_FDFD(:,1:iz_inject_plane)=ni_read(:,1:iz_inject_plane)
    endif

    if(rf_pic_coupling)ni_in_FDFD=rf_pic_background(:,:,rf_n)

    coeff_ompe2= qe_abs*qe_abs/(epson0*me)
    coeff_ompi2= qi*qi/(epson0*mi)
    !mei=me/mp
    qem=qe_abs/me
    qim=q_mass_i
    om2=om*om;

    ep=0.0D0*i
    si=0.0D0*i
    si_species=0.0D0*i
    ep(:,:,1)=1.0D0+0.0D0*i
    ep(:,:,5)=1.0D0+0.0D0*i
    ep(:,:,9)=1.0D0+0.0D0*i

    ! The cylindrical tensor rotation below uses B_i/|B| and B_i B_j/|B|^2.
    ! A magnetic null needs a separately derived unmagnetized limit; silently
    ! choosing a direction there would hide an undefined model.  The relative
    ! floor retains about eight reliable digits across the supplied field map,
    ! while the absolute floor also catches an identically zero map.
    if(iswitch_wall_expansion==2)then
        b0_reference=maxval(abs(b0_DC(:,:,4)),mask=plasma_active_mask)
    else
        b0_reference=maxval(abs(b0_DC(1:nrp,1:nz,4)))
    endif
    b0_singularity_floor=max(1.0d-12,sqrt(epsilon(1.0d0))*b0_reference)

    fdfd_ion_min_dissipative_eigenvalue=huge(1.0d0)
    fdfd_ion_min_ir=0
    fdfd_ion_min_iz=0
    fdfd_ion_min_r=0.0d0
    fdfd_ion_min_z=0.0d0
    fdfd_ion_min_zeta=0.0d0
    fdfd_ion_min_t_parallel=0.0d0
    fdfd_ion_min_t_perp=0.0d0
    fdfd_ion_min_v_parallel=0.0d0
    fdfd_ion_min_n_depo=0.0d0
    fdfd_ion_min_density=0.0d0
    fdfd_ion_min_b=0.0d0


    fdfd_refined_temperature_node_count=0_8
    fdfd_max_raw_ion_anisotropy=0.0d0

    do ir=1,nr
        do iz=1,nz
            active_plasma_node=plasma_active_mask(ir,iz)
            interior_plasma_node=active_plasma_node .and. ir<nr_wall(iz)

            if(iswitch_wall_expansion==2)then
                if(.not.active_plasma_node)cycle
                if(iswitch_vacum_dielectric_type==11)cycle
            else
                if (ir > nrp) then
                    if (iswitch_vacum_dielectric_type == 1 .or. iswitch_vacum_dielectric_type == 11) cycle
                else
                    if (iswitch_vacum_dielectric_type == 11) cycle
                end if
            endif

            if(active_plasma_node)then
                if(.not.(b0_DC(ir,iz,4)>b0_singularity_floor))then
                    write(*,*) 'FATAL ERROR: the plasma dielectric tensor is undefined near B=0.'
                    write(*,*) 'ir, iz, |B| [T] = ',ir,iz,b0_DC(ir,iz,4)
                    write(*,*) 'B reference/floor [T] = ',b0_reference,b0_singularity_floor
                    error stop 54
                endif
            endif

                

            ! Use the same electron-temperature closure for collision rates
            ! as for the dielectric tensor; mode 1 stores parallel/perpendicular Te.
            if(iswitch_T_closure_type==1)then
                te_collision=(tell_uni+2.0d0*t2pp_uni)/3.0d0
            else
                te_collision=te_in_FDFD(ir,iz)
                if(iswitch_analytic_profile==3 .and. iz<=iz_inject_plane) &
                    te_collision=(tell_uni+2.0d0*t2pp_uni)/3.0d0
            endif
            if(rf_pic_coupling)te_collision=rf_pic_background(ir,iz,rf_te)
            call find_ve_vi(te_collision,ve,vi)

            ! Warm-ion closures are collisionless.  The cold-electron part of
            ! model 3 may retain find_ve_vi's collision rate when requested.
            if(iswitch_dielectric==3)then
                vi=0.0d0
                if(iswitch_fdfd_electron_collisions==0)ve=0.0d0
            elseif(iswitch_dielectric==4)then
                ! The kinetic-electron model remains explicitly collisionless.
                ve=0.0d0
                vi=0.0d0
            endif

            ! Level 3 temporarily selects cold model 1 for its base tensor.
            ! Honor the electron switch there without changing ion collisions
            ! or the archived cold/Level-0 paths.
            if(iswitch_dielectric==1.and.solverType==1.and.(quanboPhysicsLevel==3.or.rf_pic_coupling) &
                .and.iswitch_fdfd_electron_collisions==0)ve=0.0d0

            b0r=b0_DC(ir,iz,1)
            b0z=b0_DC(ir,iz,3)
            b0_abs=b0_DC(ir,iz,4)
            b02=b0_abs*b0_abs
            coeff_ve_om=1.0D0+i*(ve/om)
            ompe2=coeff_ompe2*ni_in_FDFD(ir,iz)/coeff_ve_om
            omce=qem*b0_abs/coeff_ve_om
            omce2=omce*omce
            coeff_vi_om=1.0D0+i*(vi/om)
            ompi2=coeff_ompi2*ni_in_FDFD(ir,iz)/coeff_vi_om
            if(iswitch_dielectric==2)ompi2=0.0d0
            omci=qim*b0_abs/coeff_vi_om
            omci2=omci*omci

            !-------------start kinetics Kpp---------------!

            !vl = 5e4 ! m/s !test
            vl = 0.0d0
            kap_ll=dcmplx(0.0d0,0.0d0)
            omega_d=dcmplx(om,0.0d0)
            if (iswitch_dielectric==3 .or. iswitch_dielectric==4) then
                if(iswitch_analytic_profile==3 .and. iz<=iz_inject_plane)then
                    vl=vl_in_FDFD
                elseif(iswitch_v_closure_type==1)then
                    vl = vl_in_FDFD
                elseif(iswitch_v_closure_type==2)then
                    vl_pic = vl_closure_prev(ir,iz)
                    if(statistic_ready==1 .and. n_eff_depo(ir,iz)>=closure_min_effective_particles &
                        .and. n_depo(ir,iz)>=1.0d-10) vl_pic = nu_depo(ir,iz,6)
                    vl_closure_prev(ir,iz) = (1.0d0-alpha_v)*vl_closure_prev(ir,iz) + alpha_v*vl_pic
                    vl = vl_closure_prev(ir,iz)
                endif
            endif

            ti_perp = Ek_ion_2D_r(ir,iz)/1.5;
            ti_ll = (Ek_ion_2D(ir,iz)-Ek_ion_2D_r(ir,iz))/1.5
            if(Ek_ion_2D(ir,iz)<1.5 .or. Ek_ion_2D_r(ir,iz)<1.) then
                ti_perp=1.5/1.5; ti_ll=1.5/3.0
            endif

            te_ll = te_in_fdfd(ir,iz)/3.0; te_perp = te_in_fdfd(ir,iz)/1.5
            !if(te(ir,iz)<fv_te_limit) then
            !    te_ll=fv_te_limit/3.0; te_perp=fv_te_limit/1.5
            !endif

            tpp(1,1) = ti_ll; tpp(2,1) = ti_perp
            tpp(1,2) = te_ll; tpp(2,2) = te_perp

            if(iswitch_analytic_profile==3 .and. iz<=iz_inject_plane)then
                tpp(1,1)=till_uni
                tpp(2,1)=tipp_uni
                tpp(1,2)=tell_uni
                tpp(2,2)=t2pp_uni
            elseif (iswitch_T_closure_type == 1) then
                tpp(1,1) = till_uni; tpp(2,1) = tipp_uni
                tpp(1,2) = tell_uni; tpp(2,2) = t2pp_uni
            elseif (iswitch_T_closure_type == 2) then
                tpp(1,1) = TminLim
                tpp(2,1) = TminLim
                if (statistic_ready==1 .and. n_eff_depo(ir,iz)>=closure_min_effective_particles &
                    .and. n_depo(ir,iz)>=1.0d-10) then
                    if (t_depo(ir,iz,1)>=TminLim) tpp(1,1) = t_depo(ir,iz,1)
                    if (t_depo(ir,iz,2)>=TminLim) tpp(2,1) = t_depo(ir,iz,2)
                endif
            end if

            ! This optional refinement acts only on the temporary ion
            ! temperatures passed into the dielectric tensor.  It does not
            ! overwrite the accumulated PIC moments in t_depo.
            raw_ion_anisotropy=tpp(2,1)/max(tpp(1,1),tiny(1.0d0))
            fdfd_max_raw_ion_anisotropy=max(fdfd_max_raw_ion_anisotropy,raw_ion_anisotropy)
            select case(refine_T_before_diel_type)
            case(1)
                if(tpp(2,1)/=tpp(1,1))fdfd_refined_temperature_node_count= &
                    fdfd_refined_temperature_node_count+1_8
                tpp(2,1)=tpp(1,1)
            case(2)
                if(raw_ion_anisotropy>anisotropy_limit)then
                    tpp(2,1)=tpp(1,1)*anisotropy_limit
                    fdfd_refined_temperature_node_count=fdfd_refined_temperature_node_count+1_8
                endif
            case(3)
                effective_ion_temperature=(tpp(1,1)+2.0d0*tpp(2,1))/3.0d0
                if(tpp(2,1)/=tpp(1,1))fdfd_refined_temperature_node_count= &
                    fdfd_refined_temperature_node_count+1_8
                tpp(1,1)=effective_ion_temperature
                tpp(2,1)=effective_ion_temperature
            end select

            t_in_dielectric(ir,iz,1) = tpp(1,1)
            t_in_dielectric(ir,iz,2) = tpp(2,1)
            t_in_dielectric(ir,iz,3) = tpp(1,2)
            t_in_dielectric(ir,iz,4) = tpp(2,2)

            if (iswitch_dielectric==3 .or. iswitch_dielectric==4) then
                if (k_closure_type==0) then
                    kap1=200.0d0
                    kap2=kap1*(1.0d0+1.0d-5)
                    kapt=kap2
                    err_kap=1.0d-3
                    err_now=err_kap+1.0d0
                    n_err=0
                    n_sec=0

                    do while (n_err<3)
                        n_sec=n_sec+1
                        call find_kfc(kap1,tpp,vl,Ak,Bk,omci,omce,ompi2,ompe2,fc1)
                        call find_kfc(kap2,tpp,vl,Ak,Bk,omci,omce,ompi2,ompe2,fc2)
                        fc1=real(fc1)
                        fc2=real(fc2)
                        scat=(fc1-fc2)/(kap1-kap2)
                        kapt=kapt-fc2/scat
                        err_now=(kap2-kapt)/(kap2+kapt)
                        kap1=kap2
                        kap2=kapt
                        if (abs(err_now)==0.0d0) kap1=kapt*(1.0d0+1.0d-5)
                        if (abs(err_now)<err_kap) then
                            n_err=n_err+1
                        else
                            n_err=0
                        endif
                    enddo

                    kap_ll=kap1
                elseif (k_closure_type==1) then
                    kap_ll=dcmplx(k_constant,0.0d0)
                elseif (k_closure_type==2) then
                    kap_ll = kap_ll_read(ir,iz)
                endif

                kap_rec(ir,iz)=kap_ll
                call find_kfc(kap_ll,tpp,vl,Ak,Bk,omci,omce,ompi2,ompe2,func)
                if(k_closure_type==2 .and. abs(func)>1.0d-5)then
                    write(*,*) 'FATAL ERROR: tabulated k_parallel is not a root of the local dispersion.'
                    write(*,*) 'ir, iz, r, z = ',ir,iz,r(ir),z(iz)
                    write(*,*) 'k_parallel [1/m], normalized D(k) = ',kap_ll,func
                    write(*,*) 'Check root-table ordering and its density, temperature, flow, B, and frequency.'
                    error stop 69
                endif
            endif


            if(iswitch_dielectric==3)then
                ! ion kinetics and electron cold
                omega_d=om-kap_ll*vl
                if(abs(omega_d)<=sqrt(epsilon(1.0d0))*max(abs(om),abs(kap_ll*vl),1.0d0))then
                    write(*,*) 'FATAL ERROR: model-3 cold-electron Doppler denominator is singular.'
                    write(*,*) 'ir, iz, omega-k_parallel*v_parallel = ',ir,iz,omega_d
                    error stop 63
                endif
                K_perp=1.0d0+ompi2/(2.0d0*om)*(Ak(1,1)+Ak(3,1))&
                    &-ompe2/om2*omega_d**2/(omega_d**2-omce2)
                K_phi=ompi2/(2.0d0*om)*(Ak(1,1)-Ak(3,1))&
                    &-ompe2*omce/om2*omega_d/(omega_d**2-omce2)
                 K_ll=1.0d0+2.0d0*ompi2/(kap_ll*2.0d0*qi*tpp(2,1)/mi)*(vl/om+Bk(1))&
                   &-ompe2/(om*omega_d)
                !K_ll=1.0d0-ompi2/(om*om)&
                !    &-ompe2/(om*om)

            elseif(iswitch_dielectric==4)then
                ! ion and electron kinetics
                K_perp=1.0d0+ompi2/(2.0d0*om)*(Ak(1,1)+Ak(3,1))&
                    &+ompe2/(2.0d0*om)*(Ak(1,2)+Ak(3,2))
                K_phi=ompi2/(2.0d0*om)*(Ak(1,1)-Ak(3,1))&
                    &+ompe2/(2.0d0*om)*(Ak(1,2)-Ak(3,2))
                K_ll=1.0d0+2.0d0*ompi2/(kap_ll*2.0d0*qi*tpp(2,1)/mi)*(vl/om+Bk(1))&
                    &+2.0d0*ompe2/(kap_ll*2.0d0*qe_abs*tpp(2,2)/me)*(vl/om+Bk(2))

            else
                ! cold plasma
                K_perp=0.;K_phi=0.;K_ll=0.;

                coeff_ompi2= qi*qi/(epson0*mi)
                coeff_vi_om=1.0D0+i*(vi/om)
                ompi2=coeff_ompi2*ni_in_FDFD(ir,iz)/coeff_vi_om
                if(iswitch_dielectric==2)ompi2=0.0d0
                omci=q_mass_i*b0_abs/coeff_vi_om
                omci2=omci*omci

                K_perp=K_perp-ompi2/(om2-omci2)
                K_phi=K_phi+ompi2*omci/(om*(om2-omci2))
                K_ll=K_ll-ompi2/om2

                K_perp=K_perp+1-ompe2/(om2-omce2);
                K_phi=K_phi-ompe2*omce/(om*(om2-omce2))
                K_ll=K_ll+1-ompe2/om2;
            endif

            K_perp_i=0.0D0*i; K_phi_i=0.0D0*i; K_ll_i=0.0D0*i
            K_perp_e=0.0D0*i; K_phi_e=0.0D0*i; K_ll_e=0.0D0*i
            if(iswitch_dielectric==3)then
                K_perp_i=ompi2/(2.0D0*om)*(Ak(1,1)+Ak(3,1))
                K_phi_i=ompi2/(2.0D0*om)*(Ak(1,1)-Ak(3,1))
                K_ll_i=2.0D0*ompi2/(kap_ll*2.0D0*qi*tpp(2,1)/mi)*(vl/om+Bk(1))
                K_perp_e=-ompe2/om2*omega_d**2/(omega_d**2-omce2)
                K_phi_e=-ompe2*omce/om2*omega_d/(omega_d**2-omce2)
                K_ll_e=-ompe2/(om*omega_d)
            elseif(iswitch_dielectric==4)then
                K_perp_i=ompi2/(2.0D0*om)*(Ak(1,1)+Ak(3,1))
                K_phi_i=ompi2/(2.0D0*om)*(Ak(1,1)-Ak(3,1))
                K_ll_i=2.0D0*ompi2/(kap_ll*2.0D0*qi*tpp(2,1)/mi)*(vl/om+Bk(1))
                K_perp_e=ompe2/(2.0D0*om)*(Ak(1,2)+Ak(3,2))
                K_phi_e=ompe2/(2.0D0*om)*(Ak(1,2)-Ak(3,2))
                K_ll_e=2.0D0*ompe2/(kap_ll*2.0D0*qe_abs*tpp(2,2)/me)*(vl/om+Bk(2))
            else
                if(iswitch_dielectric==1)then
                    K_perp_i=-ompi2/(om2-omci2)
                    K_phi_i=ompi2*omci/(om*(om2-omci2))
                    K_ll_i=-ompi2/om2
                endif
                K_perp_e=-ompe2/(om2-omce2)
                K_phi_e=-ompe2*omce/(om*(om2-omce2))
                K_ll_e=-ompe2/om2
            endif

            if((iswitch_dielectric==3 .or. iswitch_dielectric==4) .and. &
                ((iswitch_wall_expansion==2 .and. interior_plasma_node) .or. &
                (iswitch_wall_expansion/=2 .and. ir<nrp)))then
                ! In the field-aligned basis the Hermitian ion conductivity has
                ! the two circular eigenvalues eps0*omega*Im(K_perp +/- K_phi)
                ! and the parallel eigenvalue eps0*omega*Im(K_parallel).  Record
                ! the least dissipative local direction before rotating the
                ! tensor; a negative value can then be tied to the exact closure
                ! state without replaying a multi-hour case.
                ion_dissipative_eigenvalues(1)=epson0*om*aimag(K_perp_i-K_phi_i)
                ion_dissipative_eigenvalues(2)=epson0*om*aimag(K_ll_i)
                ion_dissipative_eigenvalues(3)=epson0*om*aimag(K_perp_i+K_phi_i)
                ion_min_local=minval(ion_dissipative_eigenvalues)
                if(ion_min_local<fdfd_ion_min_dissipative_eigenvalue)then
                    vth_parallel=sqrt(2.0d0*qe_abs*tpp(1,1)/mi)
                    ion_zeta_diagnostic(1)=(om-kap_ll*vl+omci)/(kap_ll*vth_parallel)
                    ion_zeta_diagnostic(2)=(om-kap_ll*vl)/(kap_ll*vth_parallel)
                    ion_zeta_diagnostic(3)=(om-kap_ll*vl-omci)/(kap_ll*vth_parallel)
                    fdfd_ion_min_dissipative_eigenvalue=ion_min_local
                    fdfd_ion_min_ir=ir
                    fdfd_ion_min_iz=iz
                    fdfd_ion_min_r=r(ir)
                    fdfd_ion_min_z=z(iz)
                    fdfd_ion_min_zeta=real(ion_zeta_diagnostic,kind=8)
                    fdfd_ion_min_t_parallel=tpp(1,1)
                    fdfd_ion_min_t_perp=tpp(2,1)
                    fdfd_ion_min_v_parallel=vl
                    fdfd_ion_min_n_depo=n_depo(ir,iz)
                    fdfd_ion_min_density=ni_in_FDFD(ir,iz)
                    fdfd_ion_min_b=b0_abs
                endif
            endif
            tensor_coefficients_finite=finite_complex(K_perp) .and. &
                finite_complex(K_phi) .and. finite_complex(K_ll) .and. &
                finite_complex(K_perp_i) .and. finite_complex(K_phi_i) .and. &
                finite_complex(K_ll_i) .and. finite_complex(K_perp_e) .and. &
                finite_complex(K_phi_e) .and. finite_complex(K_ll_e)
            if(.not.tensor_coefficients_finite)then
                write(*,*) 'FATAL ERROR: dielectric tensor coefficients are nonfinite.'
                write(*,*) 'ir, iz, model, k_parallel, v_parallel = ', &
                    ir,iz,iswitch_dielectric,kap_ll,vl
                write(*,*) 'omega-k_parallel*v_parallel = ',omega_d
                error stop 64
            endif
            call set_species_si(1,K_perp_i,K_phi_i,K_ll_i)
            call set_species_si(2,K_perp_e,K_phi_e,K_ll_e)


            si(ir,iz,1,1)=b0z**2/b02*K_perp+b0r**2/b02*K_ll-1.0D0
            si(ir,iz,1,2)=-b0z/b0_abs*i*K_phi
            si(ir,iz,1,3)=b0r*b0z/b02*(K_ll-K_perp)
            si(ir,iz,2,2)=K_perp-1.0D0
            si(ir,iz,2,3)=-b0r/b0_abs*i*K_phi
            si(ir,iz,3,3)=b0z**2/b02*K_ll+b0r**2/b02*K_perp-1.0D0
            si(ir,iz,2,1)=-1.0D0*si(ir,iz,1,2)
            si(ir,iz,3,1)=si(ir,iz,1,3)
            si(ir,iz,3,2)=-1.0D0*si(ir,iz,2,3)
        enddo
    enddo
    si=-si*i*epson0*om
    si_species=-si_species*i*epson0*om
    if(.not.all(ieee_is_finite(real(si,kind=8))) .or. &
        .not.all(ieee_is_finite(aimag(si))) .or. &
        .not.all(ieee_is_finite(real(si_species,kind=8))) .or. &
        .not.all(ieee_is_finite(aimag(si_species))))then
        write(*,*) 'FATAL ERROR: assembled conductivity tensor is nonfinite.'
        error stop 65
    endif


    ! Cell H(curl) assembly integrates the full one-sided plasma tensor.
    ! A material interface is handled by the weak form and its vacuum cells;
    ! projecting a boundary-node tensor before interpolation creates a
    ! mesh-width anisotropic layer and breaks the parallel-field cancellation.
    if(fdfdConservativeInterface==0.and..not.rf_cell_material_active())then
    ! Remove the tensor direction normal to each plasma/vacuum face.  A step
    ! adds an axial shoulder in addition to the local cylindrical wall.
    if(iswitch_wall_expansion==2)then
        do iz=1,nz
            ir=nr_wall(iz)
            if(region9CutCellInterface>=2)cycle
            si(ir,iz,1,:)=0.0D0*i
            si(ir,iz,:,1)=0.0D0*i
            si_species(ir,iz,:,1,:)=0.0D0*i
            si_species(ir,iz,:,:,1)=0.0D0*i
        enddo
        iz=nz_vac(1)
        if(nrp_max>nrp_source.and.region9CutCellInterface==0)then
            si(nrp_source+1:nrp_max,iz,3,:)=0.0D0*i
            si(nrp_source+1:nrp_max,iz,:,3)=0.0D0*i
            si_species(nrp_source+1:nrp_max,iz,:,3,:)=0.0D0*i
            si_species(nrp_source+1:nrp_max,iz,:,:,3)=0.0D0*i
        endif
        do iz=1,nz
            do ir=1,nr
                if(.not.plasma_active_mask(ir,iz))then
                    si(ir,iz,:,:)=0.0D0*i
                    si_species(ir,iz,:,:,:)=0.0D0*i
                endif
            enddo
        enddo
    else
        si(nrp,:,1,:)=0.0D0*i
        si(nrp,:,:,1)=0.0D0*i
        si_species(nrp,:,:,1,:)=0.0D0*i
        si_species(nrp,:,:,:,1)=0.0D0*i
        if (iswitch_vacum_dielectric_type == 1) si(nrp+1:nr,:,:,:)=0.0D0*i
        if (iswitch_vacum_dielectric_type == 1) si_species(nrp+1:nr,:,:,:,:)=0.0D0*i
    endif
    if (iswitch_vacum_dielectric_type == 11) si(:,:,:,:)=0.0D0*i
    if (iswitch_vacum_dielectric_type == 11) si_species(:,:,:,:,:)=0.0D0*i
    endif
    if(iswitch_wall_expansion==2)then
        tensor_error_numerator=0.0d0
        tensor_error_denominator=0.0d0
        do iz=1,nz
            do ir=1,nr_wall(iz)
                tensor_error_numerator=max(tensor_error_numerator,maxval(abs(si(ir,iz,:,:) &
                    -si_species(ir,iz,1,:,:)-si_species(ir,iz,2,:,:))))
                tensor_error_denominator=max(tensor_error_denominator,maxval(abs(si(ir,iz,:,:))))
            enddo
        enddo
        fdfd_species_tensor_relative_error=tensor_error_numerator &
            /max(tensor_error_denominator,tiny(1.0d0))
    else
        fdfd_species_tensor_relative_error=maxval(abs(si(1:nrp-1,:,:,:) &
            -si_species(1:nrp-1,:,1,:,:)-si_species(1:nrp-1,:,2,:,:))) &
            /max(maxval(abs(si(1:nrp-1,:,:,:))),tiny(1.0d0))
    endif
    if (iswitch_baffle == 1) call apply_baffle_dielectric

    ep(:,:,1)=1.0D0+i/(epson0*om)*si(:,:,1,1)
    ep(:,:,5)=1.0D0+i/(epson0*om)*si(:,:,2,2)
    ep(:,:,9)=1.0D0+i/(epson0*om)*si(:,:,3,3)
    ep(:,:,4)=i/(epson0*om)*si(:,:,2,1)
    ep(:,:,7)=i/(epson0*om)*si(:,:,3,1)
    ep(:,:,8)=i/(epson0*om)*si(:,:,3,2)
    ep(:,:,2)=-ep(:,:,4)
    ep(:,:,3)=ep(:,:,7)
    ep(:,:,6)=-ep(:,:,8)
    if(.not.all(ieee_is_finite(real(ep,kind=8))) .or. &
        .not.all(ieee_is_finite(aimag(ep))))then
        write(*,*) 'FATAL ERROR: assembled relative-permittivity tensor is nonfinite.'
        error stop 66
    endif

    if(fdfd_ion_min_ir==0)fdfd_ion_min_dissipative_eigenvalue=0.0d0
    continue
contains
    logical function finite_complex(value)
        implicit none
        complex*16, intent(in) :: value

        finite_complex=ieee_is_finite(real(value,kind=8)) .and. &
            ieee_is_finite(aimag(value))
    end function finite_complex

    subroutine set_species_si(i_species,K_perp_s,K_phi_s,K_ll_s)
        implicit none
        integer*4 :: i_species
        Complex*16 :: K_perp_s,K_phi_s,K_ll_s

        si_species(ir,iz,i_species,1,1)=b0z**2/b02*K_perp_s+b0r**2/b02*K_ll_s
        si_species(ir,iz,i_species,1,2)=-b0z/b0_abs*i*K_phi_s
        si_species(ir,iz,i_species,1,3)=b0r*b0z/b02*(K_ll_s-K_perp_s)
        si_species(ir,iz,i_species,2,2)=K_perp_s
        si_species(ir,iz,i_species,2,3)=-b0r/b0_abs*i*K_phi_s
        si_species(ir,iz,i_species,3,3)=b0z**2/b02*K_ll_s+b0r**2/b02*K_perp_s
        si_species(ir,iz,i_species,2,1)=b0z/b0_abs*i*K_phi_s
        si_species(ir,iz,i_species,3,1)=si_species(ir,iz,i_species,1,3)
        si_species(ir,iz,i_species,3,2)=b0r/b0_abs*i*K_phi_s
    end subroutine set_species_si
end subroutine find_Dielectric_tensor


subroutine set_0
    use the_whole_varibles
    implicit none
    ptotal=0.0D0
    ptotal_applied=0.0D0
    ptotal_boundary=0.0D0
    ptotal_inside=0.0D0
    fdfd_relative_residual_max=0.0d0
    fdfd_axis_regularity_relative_error=0.0d0
    ptotal_species=0.0d0
    ptotal_species_applied=0.0d0
    ptotal_species_positive=0.0d0
    ptotal_species_negative=0.0d0
    ptotal_unattributed_material=0.0d0
    fdfd_current_peak=0.0d0
    antenna_source_norm_m=0.0d0
    fdfd_duplicate_coo_count_max=0_8
    !ptotal_BI=0.0D0
    power_depo_2D=0.0D0*i
    power_depo_rthz=0.
    power_depo_species_m=0.0D0
    ptotm=0.0D0
    A_helicon.col=0
    A_helicon.row=0
    A_helicon.val=0.0D0*i
    e_m=0.0D0; e_int=0.0D0; ja_m_nor=0.0D0;  ja_record=0.0D0;
    e_AC=0.0D0;e_record=0.0D0;ja_AC=0.0D0;!ptotm=0.0D0
    b_m=0.0D0;b_AC=0.0D0;b_record=0.0D0
    jp_m=0.0D0;jp_record=0.0D0;jp_AC=0.0D0

end subroutine set_0

subroutine set_eq_b
    use the_whole_varibles
    IMPLICIT NONE
    eq_b(:)=0.0D0*i
    if(switch_source_type==0)then
        ir=1;i3=1;
        if(m==1.or.m==-1)then
            eq_b(3*(nz*ir+iz-nz)-3+i3)=1.0D0/(2.0D0*DBesselJZero(abs(m)))+0.0D0*i!Er(ir,1)
        else
            eq_b(3*(nz*ir+iz-nz)-3+i3)=0.0D0*i!Er(ir,1)
        endif
        i3=2
        eq_b(3*(nz*ir+iz-nz)-3+i3)=i/(2.0D0*DBesselJZero(abs(m)))*(Bessel_Jn(m-1,DBesselJZero(abs(m))*r(ir)/rl)&
            &-Bessel_Jn(m+1,DBesselJZero(abs(m))*r(ir)/rl))+0.0D0*i!Eth(ir,1)
        Do ir=2,nr
            i3=1
            eq_b(3*(nz*ir+iz-nz)-3+i3)=m_real*rl/(DBesselJZero(abs(m))**2*r(ir)) &
                *Bessel_Jn(m,DBesselJZero(abs(m))*r(ir)/rl)+0.0D0*i!Er(ir,1)
            i3=2
            eq_b(3*(nz*ir+iz-nz)-3+i3)=i/(2.0D0*DBesselJZero(abs(m)))*(Bessel_Jn(m-1,DBesselJZero(abs(m))*r(ir)/rl)&
                &-Bessel_Jn(m+1,DBesselJZero(abs(m))*r(ir)/rl))+0.0D0*i!Eth(ir,1)
        EndDo
    elseif(switch_source_type==1)then
        Do ir=1,nr
            Do iz=1,nz
                Do i3=1,n3
                    eq_b(3*(nz*ir+iz-nz)-3+i3)=iom*ja_m_nor(ir,iz,i3)
                EndDo
            EndDo
        EndDo
    endif
    call quanbo_validate_pml_source_support
    continue
    !pause
end subroutine set_eq_b


subroutine quanbo_validate_pml_source_support
    use the_whole_varibles
    implicit none
    integer*4 :: node_ir,node_iz,component,equation_index
    real*8 :: pml_source_peak,source_peak
    logical, external :: quanbo_pml_enabled,quanbo_pml_physical_node

    if(.not.quanbo_pml_enabled())return
    pml_source_peak=0.0d0
    source_peak=maxval(abs(eq_b))
    do node_ir=1,nr
        do node_iz=1,nz
            if(quanbo_pml_physical_node(node_iz))cycle
            do component=1,3
                equation_index=3*(nz*(node_ir-1)+node_iz)-3+component
                pml_source_peak=max(pml_source_peak,abs(eq_b(equation_index)))
            enddo
        enddo
    enddo
    if(pml_source_peak>1.0d-12*max(source_peak,tiny(1.0d0)))then
        write(*,*) 'FATAL ERROR: RF source overlaps the nonphysical QuanBO PML buffer.'
        write(*,*) 'Move the antenna/source inside the physical PML interfaces.'
        error stop 168
    endif
end subroutine quanbo_validate_pml_source_support

function DBesselJZero(nbessel)
    implicit none
    integer*4 :: nbessel
    real*8 :: DBesselJZero
    real*8 :: listpt(6)=(/ 1.841D0, 3.054D0, 4.201D0, &
        &5.317D0, 6.415D0, 7.501D0 /)
    if(nbessel==0)then
        DBesselJZero=3.831705970207512D0
    elseif(nbessel>=1 .and. nbessel<=6)then
        DBesselJZero=listpt(nbessel)
    else
        write(*,*)'DBesselJZero(x_plasma) xmax=6!!!!!! Please Check'
        pause
        DBesselJZero=0
    endif
    return
end function DBesselJZero

logical function quanbo_pml_enabled()
    use the_whole_varibles
    implicit none

    quanbo_pml_enabled=solverType==1 .and. quanboOpenBoundary==1
end function quanbo_pml_enabled


subroutine quanbo_configure_pml_grid
    use the_whole_varibles
    implicit none
    integer*4 :: thickness_limited_cells

    quanboPmlEffectiveCells=quanboPmlCells
    if(.not.(solverType==1 .and. quanboOpenBoundary==1))return
    if(dz<=0.0d0)then
        write(*,*) 'FATAL ERROR: axial grid spacing is unavailable while configuring PML.'
        error stop 169
    endif

    ! A cell count alone changes the physical location of the PML interface
    ! when nz changes.  That was the source of the coarse-grid outlet gain:
    ! 12 cells meant 0.04 m on the 301-point grid but 0.12 m on the 101-point
    ! grid, so the layer swallowed a still-active part of the plasma column.
    ! Keep the requested count as an upper bound and preserve the independently
    ! specified physical thickness.  This changes only the complex-coordinate
    ! buffer; material coefficients and every physical-domain equation remain
    ! untouched.
    thickness_limited_cells=max(4,nint(quanboPmlMaxThickness/dz))
    quanboPmlEffectiveCells=min(quanboPmlCells,thickness_limited_cells)
    if(2*quanboPmlEffectiveCells+7>nz)then
        write(*,*) 'FATAL ERROR: axial grid is too short for two configured PML layers.'
        write(*,*) 'nz, effective PML cells per side = ',nz,quanboPmlEffectiveCells
        error stop 166
    endif
end subroutine quanbo_configure_pml_grid


complex*16 function quanbo_pml_stretch(grid_coordinate)
    use the_whole_varibles
    implicit none
    real*8, intent(in) :: grid_coordinate
    real*8 :: left_interface,right_interface,depth,sigma
    logical, external :: quanbo_pml_enabled,region9_passive_termination

    quanbo_pml_stretch=(1.0d0,0.0d0)
    if(.not.quanbo_pml_enabled())return
    if(region9_passive_termination())return
    left_interface=1.0d0+dble(quanboPmlEffectiveCells)
    right_interface=dble(nz-quanboPmlEffectiveCells)
    depth=0.0d0
    if(grid_coordinate<left_interface)then
        depth=(left_interface-grid_coordinate)/dble(quanboPmlEffectiveCells)
    elseif(grid_coordinate>right_interface)then
        depth=(grid_coordinate-right_interface)/dble(quanboPmlEffectiveCells)
    endif
    depth=max(0.0d0,min(1.0d0,depth))
    sigma=quanboPmlStrength*depth**quanboPmlOrder
    quanbo_pml_stretch=dcmplx(1.0d0,sigma)
end function quanbo_pml_stretch


complex*16 function quanbo_pml_inverse_stretch(grid_coordinate)
    implicit none
    real*8, intent(in) :: grid_coordinate
    complex*16, external :: quanbo_pml_stretch

    quanbo_pml_inverse_stretch=1.0d0/quanbo_pml_stretch(grid_coordinate)
end function quanbo_pml_inverse_stretch


logical function quanbo_pml_physical_node(node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_iz
    logical, external :: quanbo_pml_enabled

    quanbo_pml_physical_node=.true.
    if(quanbo_pml_enabled())then
        quanbo_pml_physical_node=node_iz>=quanboPmlEffectiveCells+1 .and. &
            node_iz<=nz-quanboPmlEffectiveCells
    endif
end function quanbo_pml_physical_node


logical function quanbo_pml_physical_cell(cell_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: cell_iz
    logical, external :: quanbo_pml_enabled

    quanbo_pml_physical_cell=.true.
    if(quanbo_pml_enabled())then
        quanbo_pml_physical_cell=cell_iz>=quanboPmlEffectiveCells+1 .and. &
            cell_iz<=nz-quanboPmlEffectiveCells-1
    endif
end function quanbo_pml_physical_cell


subroutine quanbo_validate_and_record_pml
    use the_whole_varibles
    implicit none
    integer*4 :: profile_unit,profile_status,node_iz
    complex*16 :: stretch
    complex*16, external :: quanbo_pml_stretch
    logical, external :: quanbo_pml_enabled,quanbo_pml_physical_node

    if(.not.quanbo_pml_enabled())return
    if(2*quanboPmlEffectiveCells+7>nz)then
        write(*,*) 'FATAL ERROR: axial grid is too short for two PML layers.'
        write(*,*) 'nz, effective PML cells per side = ',nz,quanboPmlEffectiveCells
        error stop 166
    endif
    if(maxwellcount/=0)return
    open(newunit=profile_unit,file=trim(outputDir)//'1quanbo_pml_profile.dat', &
        status='replace',action='write',iostat=profile_status)
    if(profile_status/=0)then
        write(*,*) 'FATAL ERROR: could not create QuanBO PML profile audit.'
        error stop 167
    endif
    write(profile_unit,'(a)') '# iz z_m Re_s_z Im_s_z physical_node'
    do node_iz=1,nz
        stretch=quanbo_pml_stretch(dble(node_iz))
        write(profile_unit,'(i8,3es24.16,1x,i1)') node_iz,z(node_iz), &
            real(stretch,8),aimag(stretch),merge(1,0,quanbo_pml_physical_node(node_iz))
    enddo
    close(profile_unit)
end subroutine quanbo_validate_and_record_pml

subroutine set_A
    use the_whole_varibles
    implicit none
    integer*4 :: lcount,scount
    real*8 :: axis_bc_scale,local_plasma_radius
    complex*16 :: kz_vacuum_outgoing
    complex*16 :: pml_q_node,pml_q_lower,pml_q_upper
    complex*16 :: pml_z_second_diagonal,pml_z_second_lower,pml_z_second_upper
    complex*16, external :: quanbo_pml_inverse_stretch
    if(region9AuditVariant==7)then
        call region9_compatible_device_A
        return
    endif
    if((region9AuditVariant==4.or.region9AuditVariant==5))then
        call region9_compatible_cold_A
        return
    endif
    if(fdfdConservativeInterface==1)then
        call rf_set_conservative_A
        return
    endif
    axis_bc_scale=1.0d0/dr22
    A_helicon.n=3*nr*nz
    A_helicon.nzmax=0
    A_helicon.row=0
    A_helicon.col=0
    A_helicon.val=0.0D0*i
    iswitch_output_Region=1


    if(iswitch_output_Region==1)open(unit=545,file=trim(outputDir)//trim('Region.txt'),status='REPLACE',iostat=ierror)
    Call Find_Region(nr,nz,n_vac,nr_vac,nr_met,nz_vac,FindRegion) !,nrz_diploe,iswtich_inner_dipole
    if(iswitch_wall_expansion==2)call repair_coupled_step_interface_regions(FindRegion)
    do ir=1,nr
        do iz=1,nz
            !!!plasma region(2 <= ir <= nrp-1)
            Region=FindRegion(ir,iz)
            ! Strong-form complex coordinate continuation.  A first axial
            ! derivative uses q=1/s_z at its staggered face; a second
            ! derivative is D_z(D_z E), preserving the coefficient between
            ! the two derivatives.  q=1 outside the QuanBO PML, so the legacy
            ! FDFD matrix remains bit-for-bit unchanged there.
            pml_q_node=quanbo_pml_inverse_stretch(dble(iz))
            pml_q_lower=quanbo_pml_inverse_stretch(dble(iz)-0.5d0)
            pml_q_upper=quanbo_pml_inverse_stretch(dble(iz)+0.5d0)
            pml_z_second_diagonal=pml_q_node*(pml_q_lower+pml_q_upper)/dz22
            pml_z_second_lower=-pml_q_node*pml_q_lower/dz22
            pml_z_second_upper=-pml_q_node*pml_q_upper/dz22
            if(iswitch_output_Region==1)then
                write(545,"(I5,I5,I5)")ir,iz,Region!TEST
            endif
            if(Region==1.or.(Region==9.and.region9AuditVariant>=2.and.region9AuditVariant<=3).or. &
                (Region==2.and.region9AuditVariant==3))then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(ir,iz)
                r(:)=r(:)+1.0D0/2.0D0 * dr
                call set(lcount,0,m_real**2/r(ir)**2+pml_z_second_diagonal-omc2*(ep(ir+1,iz,1)+ep(ir,iz,1))/2.0e0+0.0e0*i,A_helicon)!Er(ir,iz)
                call set(lcount,0+3,pml_z_second_upper,A_helicon)!Er(ir,iz+1)
                call set(lcount,0-3,pml_z_second_lower,A_helicon)!Er(ir,iz-1)
                call set(lcount,1,im/r(ir)**2 *(1.0D0/2.0D0-r(ir)/dr)-omc2*ep(ir,iz,2)/2.0D0+0.0D0*i,A_helicon)!Eth(ir,iz)
                call set(lcount,1+3*nz,im/r(ir)**2 *(1.0D0/2.0D0+r(ir)/dr)-omc2*ep(ir+1,iz,2)/2.0D0+0.0D0*i,A_helicon)!Eth(ir+1,iz)
                call set(lcount,2+3*nz,pml_q_lower/dr/dz-omc2*(ep(ir+1,iz,3)+ep(ir+1,iz+1,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                call set(lcount,2-3,pml_q_lower/dr/dz-omc2*(ep(ir,iz-1,3)+ep(ir+1,iz,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir,iz-1)
                call set(lcount,2,-pml_q_lower/dr/dz-omc2*(ep(ir,iz,3)+ep(ir,iz+1,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir,iz)
                call set(lcount,2+3*nz-3,-pml_q_lower/dr/dz-omc2*(ep(ir+1,iz-1,3)+ep(ir+1,iz,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir+1,iz-1)

                r(:)=r(:)-1.0D0/2.0D0 * dr


                lcount=3*(nz*ir+iz-nz)-1!!!Eth(ir,iz)
                call set(lcount,-1,im/r(ir)**2 *(-1.0D0/2.0D0+r(ir)/dr)-omc2*(ep(ir+1,iz,4)+ep(ir,iz,4))/4.0D0+0.0D0*i,A_helicon)!Er(ir,iz)
                call set(lcount,-1-3*nz,im/r(ir)**2 * (-1.0D0/2.0D0-r(ir)/dr)-omc2*(ep(ir,iz,4)+ep(ir-1,iz,4))/4.0D0+0.0D0*i,A_helicon)!Er(ir-1,iz)
                call set(lcount,0,1.0D0/r(ir)**2 + 2.0D0/dr22+pml_z_second_diagonal-omc2*ep(ir,iz,5)+0.0D0*i,A_helicon)!Eth(ir,iz)
                call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Eth(ir+1,iz)
                call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Eth(ir-1,iz)
                call set(lcount,0+3,pml_z_second_upper,A_helicon)!Eth(ir,iz+1)
                call set(lcount,0-3,pml_z_second_lower,A_helicon)!Eth(ir,iz-1)
                call set(lcount,1,pml_q_lower*im/(r(ir)*dz)-omc2*(ep(ir,iz,6)+ep(ir,iz+1,6))/4.0D0+0.0D0*i,A_helicon)!Ez(ir,iz)
                call set(lcount,1-3,-pml_q_lower*im/(r(ir)*dz)-omc2*(ep(ir,iz-1,6)+ep(ir,iz,6))/4.0D0+0.0D0*i,A_helicon)!Ez(ir,iz-1)


                lcount=3*(nz*ir+iz-nz)!!!Ez(ir,iz)
                call set(lcount,-2,pml_q_upper*(-1.0D0/(2.0D0*r(ir)*dz)-1.0D0/(dr*dz))-omc2*(ep(ir,iz,7)+ep(ir+1,iz,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir,iz)
                call set(lcount,-2-3*nz,pml_q_upper*(-1.0D0/(2.0D0*r(ir)*dz)+1.0D0/(dr*dz))-omc2*(ep(ir-1,iz,7)+ep(ir,iz,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir-1,iz)
                call set(lcount,-2+3,pml_q_upper*(1.0D0/(2.0D0*r(ir)*dz)+1.0D0/(dr*dz))-omc2*(ep(ir,iz+1,7)+ep(ir+1,iz+1,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir,iz+1)
                call set(lcount,-2-3*nz+3,pml_q_upper*(1.0D0/(2.0D0*r(ir)*dz)-1.0D0/(dr*dz))-omc2*(ep(ir-1,iz+1,7)+ep(ir,iz+1,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir-1,iz+1)
                call set(lcount,-1,-pml_q_upper*im/(r(ir)*dz)-omc2*ep(ir,iz,8)/2.0D0+0.0D0*i,A_helicon)!Eth(ir,iz)
                call set(lcount,-1+3,pml_q_upper*im/(r(ir)*dz)-omc2*ep(ir,iz+1,8)/2.0D0+0.0D0*i,A_helicon)!Eth(ir,iz+1)
                call set(lcount,0,m_real**2/(r(ir)**2)+2.0D0/dr22-omc2*(ep(ir,iz,9)+ep(ir,iz+1,9))/2.0D0+0.0D0*i,A_helicon)!Ez(ir,iz)
                call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir-1,iz)

                !!!Vacuum Region(nrp <= ir <= nr-1)
            elseif(Region==2 .or. Region==9 .or. Region==14)then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(ir,iz)
                r(:)=r(:)+1.0D0/2.0D0 * dr

                if(Region==9.and.region9AuditVariant/=1)then
                    local_plasma_radius=r(ir)-0.5d0*dr
                    call set(lcount,0+3*nz,1.0D0/(2.0D0*(local_plasma_radius+dr))+1.0D0/dr+0.0D0*i,A_helicon)
                    call set(lcount,0,1.0D0/(2.0D0*(local_plasma_radius+dr))-1.0D0/dr+0.0D0*i,A_helicon)
                    call set(lcount,1,im/local_plasma_radius+0.0D0*i,A_helicon)
                    call set(lcount,2,pml_q_lower/dz,A_helicon)
                    call set(lcount,2-3,-pml_q_lower/dz,A_helicon)
                else
                    call set(lcount,0,(1.0D0+m_real**2)/r(ir)**2+pml_z_second_diagonal+2.0D0/dr22-0.5D0*omc2*(ep(ir,iz,1)+ep(ir+1,iz,1))+0.0D0*i,A_helicon)!Er(ir,iz)
                    call set(lcount,0+3,pml_z_second_upper,A_helicon)!Er(ir,iz+1)
                    call set(lcount,0-3,pml_z_second_lower,A_helicon)!Er(ir,iz-1)
                    call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Er(ir+1,iz)
                    call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Er(ir-1,iz)
                    call set(lcount,1,im/r(ir)**2-0.25D0*omc2*(ep(ir,iz,2)+ep(ir+1,iz,2))+0.0D0*i,A_helicon)!Eth(ir,iz)
                    call set(lcount,1+3*nz,im/r(ir)**2-0.25D0*omc2*(ep(ir,iz,2)+ep(ir+1,iz,2))+0.0D0*i,A_helicon)!Eth(ir+1,iz)
                endif
                r(:)=r(:)-1.0D0/2.0D0 * dr

                lcount=3*(nz*ir+iz-nz)-1!!!Eth(ir,iz)
                call set(lcount,-1,-im/r(ir)**2-0.5D0*omc2*ep(ir,iz,4)+0.0D0*i,A_helicon)!Er(ir,iz)
                call set(lcount,-1-3*nz,-im/r(ir)**2-0.5D0*omc2*ep(ir,iz,4)+0.0D0*i,A_helicon)!Er(ir-1,iz)
                call set(lcount,0,(1.0D0+m_real**2)/r(ir)**2 + 2.0D0/dr22+pml_z_second_diagonal-omc2*ep(ir,iz,5)+0.0D0*i,A_helicon)!Eth(ir,iz)
                call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Eth(ir+1,iz)
                call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Eth(ir-1,iz)
                call set(lcount,0+3,pml_z_second_upper,A_helicon)!Eth(ir,iz+1)
                call set(lcount,0-3,pml_z_second_lower,A_helicon)!Eth(ir,iz-1)

                lcount=3*(nz*ir+iz-nz)!!!Ez(ir,iz)
                if(Region==2 .or. Region==9)then
                    call set(lcount,0,m_real**2/(r(ir)**2)+2.0D0/dr22+pml_z_second_diagonal-0.5D0*omc2*(ep(ir,iz,9)+ep(ir,iz+1,9))+0.0D0*i,A_helicon)!Ez(ir,iz)
                    call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                    call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir-1,iz)
                    call set(lcount,0+3,pml_z_second_upper,A_helicon)!Ez(ir,iz+1)
                    call set(lcount,0-3,pml_z_second_lower,A_helicon)!Ez(ir,iz-1)
                elseif(Region==14)then
                    call set(lcount,0,m_real**2/(r(ir)**2)+2.0D0/dr22+1.0D0/(3.0D0*dz22)-0.5D0*omc2*(ep(ir,iz,9)+ep(ir,iz+1,9))+0.0D0*i,A_helicon)!Ez(ir,iz)
                    call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                    call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir-1,iz)
                    call set(lcount,0-3,-2.0D0/(3.0D0*dz22)+0.0D0*i,A_helicon)!Ez(ir,iz-1)
                    call set(lcount,0-2*3,1.0D0/(3.0D0*dz22)+0.0D0*i,A_helicon)!Ez(ir,iz-2)
                endif
                !!!!!!!!!!!!!!!!!!!! Boundary Condition !!!!!!!!!!!!!!!!!!!!!!!!!!
                !----------------------   z=0 [z=0] (iz=1)   ----------------------!
            elseif(Region==4.or.Region==12.or.Region==22)then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(ir,1)
                if(switch_z_boundary==4)then
                    kz_vacuum_outgoing=sqrt(dcmplx((om/c)**2 &
                        -(DBesselJZero(abs(m))/rl)**2,0.0d0))
                    call set(lcount,0,23.0D0/24.0D0-i*dz/2.0D0*kz_vacuum_outgoing,A_helicon)
                    call set(lcount,3,-7.0D0/8.0D0-i*dz/2.0D0*kz_vacuum_outgoing,A_helicon)
                    call set(lcount,2*3,-1.0D0/8.0D0+0.0D0*i,A_helicon)
                    call set(lcount,3*3,1.0D0/24.0D0+0.0D0*i,A_helicon)
                else
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Er(ir,1)
                endif
                lcount=3*(nz*ir+iz-nz)-1!!!Eth(ir,1)
                if(switch_z_boundary==4)then
                    call set(lcount,0,11.0D0/6.0D0-i*dz*kz_vacuum_outgoing,A_helicon)
                    call set(lcount,3,-3.0D0+0.0D0*i,A_helicon)
                    call set(lcount,2*3,3.0D0/2.0D0+0.0D0*i,A_helicon)
                    call set(lcount,3*3,-1.0D0/3.0D0+0.0D0*i,A_helicon)
                else
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(ir,1)
                endif
                lcount=3*(nz*ir+iz-nz)!!!Ez(ir,1)
                if(switch_boundary_half_variables==0)then
                    call set(lcount,-2,-1.0D0/(2.0D0*r(ir)*dz)-1.0D0/(dr*dz)-omc2*(ep(ir,iz,7)+ep(ir+1,iz,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir,iz)
                    call set(lcount,-2-3*nz,-1.0D0/(2.0D0*r(ir)*dz)+1.0D0/(dr*dz)-omc2*(ep(ir-1,iz,7)+ep(ir,iz,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir-1,iz)
                    call set(lcount,-2+3,1.0D0/(2.0D0*r(ir)*dz)+1.0D0/(dr*dz)-omc2*(ep(ir,iz+1,7)+ep(ir+1,iz+1,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir,iz+1)
                    call set(lcount,-2-3*nz+3,+1.0D0/(2.0D0*r(ir)*dz)-1.0D0/(dr*dz)-omc2*(ep(ir-1,iz+1,7)+ep(ir,iz+1,7))/8.0D0+0.0D0*i,A_helicon)!Er(ir-1,iz+1)
                    call set(lcount,-1,-im/(r(ir)*dz)-omc2*ep(ir,iz,8)/2.0D0+0.0D0*i,A_helicon)!Eth(ir,iz)
                    call set(lcount,-1+3,im/(r(ir)*dz)-omc2*ep(ir,iz+1,8)/2.0D0+0.0D0*i,A_helicon)!Eth(ir,iz+1)
                    call set(lcount,0,m_real**2/(r(ir)**2)+2.0D0/dr22-omc2*(ep(ir,iz,9)+ep(ir,iz+1,9))/2.0D0+0.0D0*i,A_helicon)!Ez(ir,iz)
                    call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                    call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir-1,iz)
                elseif(switch_boundary_half_variables==1)then
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(ir,1)
                    if(jieshu==1)then
                        call set(lcount,0+3,-1.0D0+0.0D0*i,A_helicon)!Ez(ir,2)
                    else
                        call set(lcount,0+3,-26765.0d0/9129.0d0+0.0D0*i,A_helicon)!Ez(ir,2)
                        call set(lcount,0+3*2,11630.0d0/3043.0d0+0.0D0*i,A_helicon)!Ez(ir,3)
                        call set(lcount,0+3*3,-8590.0d0/3043.0D0+0.0D0*i,A_helicon)!Ez(ir,4)
                        call set(lcount,0+3*4,10205.0d0/9129.0d0+0.0D0*i,A_helicon)!Ez(ir,5)
                        call set(lcount,0+3*5,-563.0d0/3043.0d0+0.0D0*i,A_helicon)!Ez(ir,6)
                    endif
                else
                    write(*,*)'switch_boundary_half_variables ERROR PLEASECHECK'
                    pause
                endif
            elseif(Region==7)then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(ir,1)
                if(switch_z_boundary==4)then
                    kz_vacuum_outgoing=sqrt(dcmplx((om/c)**2 &
                        -(DBesselJZero(abs(m))/rl)**2,0.0d0))
                    call set(lcount,0,23.0D0/24.0D0-i*dz/2.0D0*kz_vacuum_outgoing,A_helicon)
                    call set(lcount,3,-7.0D0/8.0D0-i*dz/2.0D0*kz_vacuum_outgoing,A_helicon)
                    call set(lcount,2*3,-1.0D0/8.0D0+0.0D0*i,A_helicon)
                    call set(lcount,3*3,1.0D0/24.0D0+0.0D0*i,A_helicon)
                else
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Er(ir,1)
                endif
                lcount=3*(nz*ir+iz-nz)-1!!!Eth(ir,1)
                if(switch_z_boundary==4)then
                    call set(lcount,0,11.0D0/6.0D0-i*dz*kz_vacuum_outgoing,A_helicon)
                    call set(lcount,3,-3.0D0+0.0D0*i,A_helicon)
                    call set(lcount,2*3,3.0D0/2.0D0+0.0D0*i,A_helicon)
                    call set(lcount,3*3,-1.0D0/3.0D0+0.0D0*i,A_helicon)
                else
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(ir,1)
                endif
                lcount=3*(nz*ir+iz-nz)!!!Ez(ir,1)
                if(switch_boundary_half_variables==0)then
                    call set(lcount,0,m_real**2/(r(ir)**2)+2.0D0/dr22+2.0D0/dz22-0.5D0*omc2*(ep(ir,iz,9)+ep(ir,iz+1,9))+0.0D0*i,A_helicon)!Ez(ir,iz)
                    call set(lcount,0+3*nz,-1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                    call set(lcount,0-3*nz,1.0D0/(2.0D0*r(ir)*dr)-1.0D0/dr22+0.0D0*i,A_helicon)!Ez(ir-1,iz)
                    call set(lcount,0+3,-1.0D0/dz22+0.0D0*i,A_helicon)!Ez(ir,iz+1)
                    call set(lcount,0-3,-1.0D0/dz22+0.0D0*i,A_helicon)!Ez(ir,iz-1)
                elseif(switch_boundary_half_variables==1)then
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(ir,1)
                    if(jieshu==1)then
                        call set(lcount,0+3,-1.0D0+0.0D0*i,A_helicon)!Ez(ir,2)
                    else
                        call set(lcount,0+3,-26765.0d0/9129.0d0+0.0D0*i,A_helicon)!Ez(ir,2)
                        call set(lcount,0+3*2,11630.0d0/3043.0d0+0.0D0*i,A_helicon)!Ez(ir,3)
                        call set(lcount,0+3*3,-8590.0d0/3043.0D0+0.0D0*i,A_helicon)!Ez(ir,4)
                        call set(lcount,0+3*4,10205.0d0/9129.0d0+0.0D0*i,A_helicon)!Ez(ir,5)
                        call set(lcount,0+3*5,-563.0d0/3043.0d0+0.0D0*i,A_helicon)!Ez(ir,6)
                    endif
                else
                    write(*,*)'switch_boundary_half_variables ERROR PLEASECHECK'
                    pause
                endif
                !----------------------   z=0 [z=0] (iz=1)   ----------------------!



                !----------------------   z=zl [z=l] (iz=nz)   ----------------------!
            elseif(Region==5 .or. Region==8 .or. Region==13.or.Region==24)then
                if(switch_z_boundary==3 .or. switch_z_boundary==4)then
                    ! With exp(-i*omega*t), the outgoing +z branch has
                    ! Im(kz)>=0.  The principal complex root therefore turns
                    ! a below-cutoff mode into spatial decay instead of NaN.
                    kz_vacuum_outgoing=sqrt(dcmplx((om/c)**2 &
                        -(DBesselJZero(abs(m))/rl)**2,0.0d0))
                    call set(3*nz*ir-2,0,23.0D0/24.0D0-i*dz/2.0D0*kz_vacuum_outgoing,A_helicon)!!!Er(ir,nz)
                    call set(3*nz*ir-2,-3,-7.0D0/8.0D0-i*dz/2.0D0*kz_vacuum_outgoing,A_helicon)!Er(ir,nz-1)
                    call set(3*nz*ir-2,-2*3,-1.0D0/8.0D0+0.0D0*i,A_helicon)!Er(ir,nz-2)
                    call set(3*nz*ir-2,-3*3,1.0D0/24.0D0+0.0D0*i,A_helicon)!Er(ir,nz-3)

                    call set(3*nz*ir-1,0,11.0D0/6.0D0-i*dz*kz_vacuum_outgoing,A_helicon)!!!Eth(ir,nz)
                    call set(3*nz*ir-1,-3,-3.0D0+0.0D0*i,A_helicon)!Eth(ir,nz-1)
                    call set(3*nz*ir-1,-2*3,3.0D0/2.0D0+0.0D0*i,A_helicon)!Eth(ir,nz-2)
                    call set(3*nz*ir-1,-3*3,-1.0D0/3.0D0+0.0D0*i,A_helicon)!Eth(ir,nz-3)
                else
                    lcount=3*(nz*ir+iz-nz)-2!!!Er(ir,nz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Er(ir,nz)
                    lcount=3*(nz*ir+iz-nz)-1!!!Eth(ir,nz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(ir,nz)
                endif

                lcount=3*(nz*ir+iz-nz)!!!Ez(ir,nz)
                if(switch_boundary_half_variables==0)then
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(ir,nz)
                    call set(lcount,0-3,-2.0D0+0.0D0*i,A_helicon)!Ez(ir,nz-1)
                    call set(lcount,0-2*3,1.0D0+0.0D0*i,A_helicon)!Ez(ir,nz-2)
                elseif(switch_boundary_half_variables==1)then
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(ir,nz)
                    if(jieshu==1)then
                        call set(lcount,0-3,-1.0D0+0.0D0*i,A_helicon)!Ez(ir,nz-1)
                    else
                        call set(lcount,0-3,-335.0d0/563.0d0+0.0D0*i,A_helicon)!Ez(ir,nz-1)
                        call set(lcount,0-3*2,-1430.0d0/1689.0d0+0.0D0*i,A_helicon)!Ez(ir,nz-2)
                        call set(lcount,0-3*3,370.0d0/563.0d0+0.0D0*i,A_helicon)!Ez(ir,nz-3)
                        call set(lcount,0-3*4,-145.0d0/563.0d0+0.0D0*i,A_helicon)!Ez(ir,nz-4)
                        call set(lcount,0-3*5,71.0d0/1689.0d0+0.0D0*i,A_helicon)!Ez(ir,nz-5)
                    endif
                endif
                !----------------------   z=zl [z=l] (iz=nz)   ----------------------!



                !----------------------   r=rl [r=R] (ir=nr)   ----------------------!
            elseif(Region==3.or.Region==6.or.Region==21.or.Region==25.or.Region==26)then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(nr,iz)
                if(switch_boundary_half_variables==0)then
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Er(nr,iz)
                    call set(lcount,0-3*nz,-2.0D0+0.0D0*i,A_helicon)!Er(nr-1,iz)
                    call set(lcount,0-2*3*nz,1.0D0+0.0D0*i,A_helicon)!Er(nr-2,iz)
                elseif(switch_boundary_half_variables==1)then
                    call set(lcount,0,1.0D0/(2.0D0*rl) + 1.0D0/dr+0.0D0*i,A_helicon) !Er(nr,iz)
                    call set(lcount,0-3*nz,1.0D0/(2.0D0*rl) - 1.0D0/dr+0.0D0*i,A_helicon) !Er(nr-1,iz)
                endif

                lcount=3*(nz*ir+iz-nz)-1!!!Eth(nr,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(nr,iz)
                lcount=3*(nz*ir+iz-nz)!!!Ez(nr,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(nr,iz)
                !----------------------   r=rl [r=R] (ir=nr)   ----------------------!



                !----------------------   r=0 [r=0] (ir=1)   ----------------------!
            elseif(Region==10)then
                if(m==0)then
                    lcount=3*(nz*ir+iz-nz)-2!!!Er(1,iz)
                    if(switch_boundary_half_variables==1)then
                        call set(lcount,0,3.0D0/2.0D0+0.0D0*i,A_helicon)!Er(1,iz)
                        call set(lcount,0+3*nz,-1.0D0/2.0D0+0.0D0*i,A_helicon)!Er(2,iz)
                    endif
                    lcount=3*(nz*ir+iz-nz)-1!!!Eth(1,iz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(1,iz)
                    lcount=3*(nz*ir+iz-nz)!!!Ez(1,iz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(1,iz)
                    call set(lcount,0+3*nz,-1.0D0+0.0D0*i,A_helicon)!Ez(2,iz)
                elseif(m==-1.or.m==1)then
                    lcount=3*(nz*ir+iz-nz)-2!!!Er(1,iz)
                    if(switch_r_0_boundary==2)then
                        if(iz==1 .or. iz==nz)then
                            call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Er(1,1)
                        else
                            r(:)=r(:)+1.0D0/2.0D0 * dr
                            call set(lcount,0,m_real**2/r(ir)**2+2.0D0/dz22-0.5D0*omc2*(ep(ir,iz,1)+ep(ir+1,iz,1))+0.0D0*i,A_helicon)!Er(ir,iz)
                            call set(lcount,0+3,-1.0D0/dz22+0.0D0*i,A_helicon)!Er(ir,iz+1)
                            call set(lcount,0-3,-1.0D0/dz22+0.0D0*i,A_helicon)!Er(ir,iz-1)
                            call set(lcount,1,im/r(ir)**2 *(1.0D0/2.0D0-r(ir)/dr)-0.25D0*omc2*(ep(ir,iz,2)+ep(ir+1,iz,2))+0.0D0*i,A_helicon)!Eth(ir,iz)
                            call set(lcount,1+3*nz,im/r(ir)**2 *(1.0D0/2.0D0+r(ir)/dr)-0.25D0*omc2*(ep(ir,iz,2)+ep(ir+1,iz,2))+0.0D0*i,A_helicon)!Eth(ir+1,iz)
                            call set(lcount,2+3*nz,1.0D0/(dr*dz)+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                            call set(lcount,2-3,1.0D0/(dr*dz)+0.0D0*i,A_helicon)!Ez(ir,iz-1)
                            call set(lcount,2,-1.0D0/(dr*dz)+0.0D0*i,A_helicon)!Ez(ir,iz)
                            call set(lcount,2+3*nz-3,-1.0D0/(dr*dz)+0.0D0*i,A_helicon)!Ez(ir+1,iz-1)
                            r(:)=r(:)-1.0D0/2.0D0 * dr
                        endif
                    elseif(switch_r_0_boundary==1)then
                        if(switch_boundary_half_variables==1)then
                            call set(lcount,0,axis_bc_scale+0.0D0*i,A_helicon)!Er(1,iz)
                            call set(lcount,0+3*nz,-axis_bc_scale+0.0D0*i,A_helicon)!Er(2,iz)
                        endif
                    else
                        write(*,*)'switch_r_0_boundary ERROR please check(=1 or 2)'
                    endif
                    lcount=3*(nz*ir+iz-nz)-1!!!Eth(1,iz)
                    if(switch_r_0_boundary==2)then
                        ! Row scaling is algebraically neutral but essential:
                        ! neighbouring Maxwell rows are O(1/dr**2).  Leaving
                        ! this coupled regularity row O(1) lets the global
                        ! linear residual hide a percent-level axis violation.
                        call set(lcount,0,axis_bc_scale*m_real*i,A_helicon)!Eth(1,iz)
                        call set(lcount,-1,axis_bc_scale*3.0D0/2.0D0+0.0D0*i,A_helicon)!Er(1,iz)
                        call set(lcount,-1+3*nz,-axis_bc_scale/2.0D0+0.0D0*i,A_helicon)!Er(2,iz)
                    elseif(switch_r_0_boundary==1)then
                        ! Smooth |m|=1 vector fields satisfy Eth(0)=i*m*Er(0).
                        ! Retain the benign Er radial-regularity row above and
                        ! replace the redundant Eth Neumann row with that exact
                        ! coupled condition.  The second-order Er extrapolation
                        ! matches accumulate_axis_regularity; unlike historical
                        ! mode 2, no singular axis-point Maxwell PDE is inserted.
                        call set(lcount,0,axis_bc_scale*m_real*i,A_helicon)!Eth(1,iz)
                        call set(lcount,-1,axis_bc_scale*3.0D0/2.0D0+0.0D0*i,A_helicon)!Er(1,iz)
                        call set(lcount,-1+3*nz,-axis_bc_scale/2.0D0+0.0D0*i,A_helicon)!Er(2,iz)
                    endif
                    lcount=3*(nz*ir+iz-nz)!!!Ez(1,iz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(1,iz)
                else
                    lcount=3*(nz*ir+iz-nz)-2!!!Er(1,iz)
                    if(switch_boundary_half_variables==1)then
                        call set(lcount,0,3.0D0/2.0D0+0.0D0*i,A_helicon)!Er(1,iz)
                        call set(lcount,0+3*nz,-1.0D0/2.0D0+0.0D0*i,A_helicon)!Er(2,iz)
                    endif
                    lcount=3*(nz*ir+iz-nz)-1!!!Eth(1,iz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(1,iz)
                    lcount=3*(nz*ir+iz-nz)!!!Ez(1,iz)
                    call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(1,iz)
                endif
            elseif(Region==11)then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(ir,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Er(ir,iz)
                lcount=3*(nz*ir+iz-nz)-1!!!Eth(ir,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Erh(ir,iz)
                lcount=3*(nz*ir+iz-nz)!!!Ez(ir,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(ir,iz)

                !----------------------   dipole upper   ----------------------!
            elseif(Region==23)then
                lcount=3*(nz*ir+iz-nz)-2!!!Er(nr,iz)
                r(:)=r(:)+1.0D0/2.0D0 * dr
                call set(lcount,0,m_real**2/r(ir)**2+pml_z_second_diagonal-omc2*(ep(ir+1,iz,1)+ep(ir,iz,1))/2.0D0+0.0D0*i,A_helicon)!Er(ir,iz)
                call set(lcount,0+3,pml_z_second_upper,A_helicon)!Er(ir,iz+1)
                call set(lcount,0-3,pml_z_second_lower,A_helicon)!Er(ir,iz-1)
                call set(lcount,1,im/r(ir)**2 *(1.0D0/2.0D0-r(ir)/dr)-omc2*ep(ir,iz,2)/2.0D0+0.0D0*i,A_helicon)!Eth(ir,iz)
                call set(lcount,1+3*nz,im/r(ir)**2 *(1.0D0/2.0D0+r(ir)/dr)-omc2*ep(ir+1,iz,2)/2.0D0+0.0D0*i,A_helicon)!Eth(ir+1,iz)
                call set(lcount,2+3*nz,pml_q_lower/dr/dz-omc2*(ep(ir+1,iz,3)+ep(ir+1,iz+1,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir+1,iz)
                call set(lcount,2-3,pml_q_lower/dr/dz-omc2*(ep(ir,iz-1,3)+ep(ir+1,iz,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir,iz-1)
                call set(lcount,2,-pml_q_lower/dr/dz-omc2*(ep(ir,iz,3)+ep(ir,iz+1,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir,iz)
                call set(lcount,2+3*nz-3,-pml_q_lower/dr/dz-omc2*(ep(ir+1,iz-1,3)+ep(ir+1,iz,3))/8.0D0+0.0D0*i,A_helicon)!Ez(ir+1,iz-1)
                r(:)=r(:)-1.0D0/2.0D0 * dr
                lcount=3*(nz*ir+iz-nz)-1!!!Eth(nr,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Eth(nr,iz)
                lcount=3*(nz*ir+iz-nz)!!!Ez(nr,iz)
                call set(lcount,0,1.0D0+0.0D0*i,A_helicon)!Ez(nr,iz)
                !----------------------   dipole upper   ----------------------!

            endif
        enddo
    enddo
    !pause

    if(iswitch_output_Region==1) close(545)!pause;!TEST
    call findnzmax(A_helicon)
    !pause
end subroutine set_A

subroutine repair_coupled_step_interface_regions(region_map)
    use the_whole_varibles
    implicit none
    integer*4, intent(inout) :: region_map(nr,nz)

    ! Find_Region was written for conducting axial section changes.  Its
    ! transition table labels a 2->1 vacuum/plasma step as Region 4/14, whose
    ! set_A rows impose an axial PEC boundary.  r_var is instead the
    ! plasma/vacuum interface inside the unchanged r_met conductor: the
    ! Maxwell stencil must cross the material step, while the dielectric mask
    ! separately removes normal plasma conductivity at the shoulder.
    !
    ! Restore ordinary vacuum rows immediately upstream and ordinary plasma
    ! rows on the first expanded plane. Keep the two radial interfaces.
    block
        integer::plane,narrow
        plane=nz_vac(n_vac-1);narrow=nr_vac(n_vac-1)
        region_map(narrow,plane-1)=9
        region_map(narrow+1:nrp_max,plane-1)=2
        region_map(narrow:nrp_max-1,plane)=1
        region_map(nrp_max,plane)=9
        if(n_vac==3)then
            plane=nz_vac(1)
            region_map(narrow:nrp_source-1,plane-1)=1
            region_map(nrp_source,plane-1)=9
            region_map(2:narrow-1,plane)=1
            ! Zero the kinetic auxiliary DOF on the annular shoulder.
            ! The Maxwell field crosses the plasma/vacuum material face.
            region_map(narrow:nrp_source,plane)=9
        endif
    end block
end subroutine repair_coupled_step_interface_regions

subroutine set(l1,sml1,Als,A1)
    use Types
    implicit none
    integer*4 :: l1,sml1
    Complex*16 :: Als
    type(sparse_complex) :: A1
    call setTriplet(l1,l1+sml1,Als,A1)
end subroutine set

subroutine setTriplet(icount,jcount,value,A)
    use Types
    implicit none
    type(sparse_complex) :: A
    integer*4 :: icount,jcount
    Complex*16 :: value
    !type(sparse_complex) :: A(:)

    if(A.nzmax>=size(A.col))then
        write(*,*) 'FATAL ERROR: COO matrix capacity exhausted before reallocation.'
        write(*,*) 'capacity,row,col = ',size(A.col),icount,jcount
        error stop 32
    endif
    A.nzmax=A.nzmax+1
    A.row(A.nzmax)=icount
    A.col(A.nzmax)=jcount
    A.val(A.nzmax)=value

end subroutine setTriplet

subroutine findnzmax(A)
    use types
    implicit none
    type(sparse_complex) :: A
    integer*4 :: icount2
    ! A.n**2 overflows 32-bit integers on production grids.  The allocated
    ! COO capacity is the only valid scan bound.
    do icount2=1,size(A.col)
        if(A.col(icount2)==0)then
            A.nzmax=icount2-1
            return
        end if
    enddo
    A.nzmax=size(A.col)
    !write(*,*)A.nzmax;pause!TEST!!!FOR TEST ONLY
end subroutine findnzmax


recursive subroutine quicksort(A1, A2, A3, first, last)
    implicit none
    integer*4 ::  A1(*),A2(*), x1, x2, t1, t2
    Complex*16 :: A3(*),t3
    integer*4 :: first, last
    integer*4 :: i00, j00
    ! quicksort.f -*-f90-*-
    ! Author: t-nissie
    ! License: GPLv3
    ! Gist: https://gist.github.com/t-nissie/479f0f16966925fa29ea
    !!
    x1 = A1( (first+last) / 2 )
    x2 = A2( (first+last) / 2 )
    i00 = first
    j00 = last
    do
        do while ((A1(i00) < x1) .or. ((A1(i00)==x1).and.(A2(i00)<x2)))
            i00=i00+1
        end do
        do while ((A1(j00) > x1) .or. ((A1(j00)==x1).and.(A2(j00)>x2)))
            j00=j00-1
        end do
        if (i00 >= j00) exit
        t1 = A1(i00);  A1(i00) = A1(j00);  A1(j00) = t1
        t2 = A2(i00);  A2(i00) = A2(j00);  A2(j00) = t2
        t3 = A3(i00);  A3(i00) = A3(j00);  A3(j00) = t3
        i00=i00+1
        j00=j00-1
    end do
    if (first < i00-1) call quicksort(A1,A2,A3, first, i00-1)
    if (j00+1 < last)  call quicksort(A1,A2,A3, j00+1, last)
end subroutine quicksort

subroutine complex_coo_pardiso_solve(A,x_plasma,B_rf)
    use types
    use the_whole_varibles, only: fdfd_relative_residual_max
    use omp_lib
    IMPLICIT NONE
    type(sparse_complex) :: A
    Complex*16 :: x_plasma(A.n),B_rf(A.n)
    type(sparse_complex) :: A_csr3
    integer*8 :: pt(64)
    integer*4 :: maxfct,mnum,mtype,phase,msglvl,nrhs,iparm(64),error,solve_error,row_idx,k_nz
    real*8 :: residual_norm2,rhs_norm2,relative_residual
    complex*16 :: ax_row
    integer*4,allocatable :: perm(:)
    allocate (A_csr3.row(1:A.n+1),A_csr3.col(1:A.nzmax),A_csr3.val(1:A.nzmax))
    allocate (perm(1:A.n))
    call findnzmax(A)
    A_csr3.n=A.n;A_csr3.nzmax=A.nzmax
    call coo_to_csr(A,A_csr3)
    !maxfct=1;mnum=1;mtype=13;phase=13;nrhs=1;msglvl=0
    !call pardisoinit(pt, mtype, iparm)
    maxfct=1;mnum=1;mtype=13;phase=13;nrhs=1;iparm(:)=0;msglvl=0;pt(:)=0
    iparm(3)=omp_get_max_threads()
    call pardiso(pt,maxfct,mnum,mtype,phase,A_csr3.n,A_csr3.val,A_csr3.row,A_csr3.col,perm,nrhs,iparm,msglvl,B_rf,x_plasma,error)
    solve_error=error
    if(solve_error/=0)then
        write(*,*) 'FATAL ERROR: PARDISO solve failed, error = ',solve_error
        error stop 31
    endif

    residual_norm2=0.0d0
    rhs_norm2=sum(abs(B_rf)**2)
    do row_idx=1,A_csr3.n
        ax_row=(0.0d0,0.0d0)
        do k_nz=A_csr3.row(row_idx),A_csr3.row(row_idx+1)-1
            ax_row=ax_row+A_csr3.val(k_nz)*x_plasma(A_csr3.col(k_nz))
        enddo
        residual_norm2=residual_norm2+abs(ax_row-B_rf(row_idx))**2
    enddo
    relative_residual=sqrt(residual_norm2/max(rhs_norm2,tiny(1.0d0)))
    fdfd_relative_residual_max=max(fdfd_relative_residual_max,relative_residual)
    ! 释放 pardiso 内部内存(否则每次求解都泄漏因子内存，累积耗尽内存崩溃)
    phase=-1
    call pardiso(pt,maxfct,mnum,mtype,phase,A_csr3.n,A_csr3.val,A_csr3.row,A_csr3.col,perm,nrhs,iparm,msglvl,B_rf,x_plasma,error)
    deallocate(perm)
    deallocate(A_csr3.row,A_csr3.col,A_csr3.val)
end subroutine complex_coo_pardiso_solve

subroutine coo_to_csr(A,A_csr3)
    use types
    use the_whole_varibles, only: fdfd_duplicate_coo_count_max
    implicit none
    type(sparse_complex) :: A,A_csr3
    integer*4 :: rowcount,read_count,write_count,duplicate_count
    logical :: is_duplicate
    integer*4 :: rownum(1:A.n+1)
    rownum=0
    call quicksort(A.row,A.col,A.val,1,A.nzmax)
    write_count=0
    duplicate_count=0
    do read_count=1,A.nzmax
        if(A.row(read_count)<1 .or. A.row(read_count)>A.n .or. &
            A.col(read_count)<1 .or. A.col(read_count)>A.n)then
            write(*,*) 'FATAL ERROR: COO index outside matrix bounds.'
            write(*,*) 'entry,row,col,n = ',read_count,A.row(read_count),A.col(read_count),A.n
            error stop 33
        endif
        is_duplicate=.false.
        if(read_count>1)then
            is_duplicate=A.row(read_count)==A.row(read_count-1) .and. &
                A.col(read_count)==A.col(read_count-1)
        endif
        if(is_duplicate)then
            A_csr3.val(write_count)=A_csr3.val(write_count)+A.val(read_count)
            duplicate_count=duplicate_count+1
        else
            write_count=write_count+1
            A_csr3.col(write_count)=A.col(read_count)
            A_csr3.val(write_count)=A.val(read_count)
            rownum(A.row(read_count))=rownum(A.row(read_count))+1
        endif
    enddo
    A_csr3.nzmax=write_count
    fdfd_duplicate_coo_count_max=max(fdfd_duplicate_coo_count_max,int(duplicate_count,8))
    A_csr3.row(1)=1
    do rowcount=1,A.n
        A_csr3.row(rowcount+1)=A_csr3.row(rowcount)+rownum(rowcount)
    end do
end subroutine coo_to_csr

subroutine reallocate(A,nzmax_input)
    use Types
    implicit none
    type(sparse_complex) :: A
    integer :: nzmax_input
    integer*4,allocatable :: Arow(:),Acol(:)
    Complex*16,allocatable :: Aval(:)
    call findnzmax(A)
    allocate(Arow(1:A.nzmax),Acol(1:A.nzmax),Aval(1:A.nzmax))
    Arow(1:A.nzmax)=A.row(1:A.nzmax)
    Acol(1:A.nzmax)=A.col(1:A.nzmax)
    Aval(1:A.nzmax)=A.val(1:A.nzmax)
    Deallocate(A.row,A.col,A.val)
    Allocate(A.row(1:nzmax_input),A.col(1:nzmax_input),A.val(1:nzmax_input))
    A.row(1:A.nzmax)=Arow(1:A.nzmax)
    A.col(1:A.nzmax)=Acol(1:A.nzmax)
    A.val(1:A.nzmax)=Aval(1:A.nzmax)
    A.row(A.nzmax+1:nzmax_input)=0
    A.col(A.nzmax+1:nzmax_input)=0
    A.val(A.nzmax+1:nzmax_input)=0.0D0+0.0*(0.0D0,1.0D0)
    Deallocate(Acol,Arow,Aval)
    call findnzmax(A)
end subroutine reallocate

! subroutine find_fvm
    ! use the_whole_varibles
    ! implicit none
    ! real*8 :: tev,vte,ane,vei,ve,ven,ug
    ! ug=10.9D0; !ug Coulomb logarithm;vte is the electron thermal velocity
    ! fvm=0.0D0
    ! do iz=1,nz
    ! do ir=1,nrp !test!!!!!!!!!!!!!
    ! tev=te_in_FDFD(ir,iz)*qe_abs;
    ! if(te_in_FDFD(ir,iz)<fv_te_limit)tev=fv_te_limit*qe_abs;
    ! vte=sqrt(8.0D0*tev/(pi*me));ane=ni(ir,iz);
    ! ven=nn*sig_en*vte;
    ! vei=(tev/qe_abs)**(-1.5D0)*ug*(2.91D-12)*ane;
    ! ve=ven+vei;
    ! fvm(ir,iz)=ve;
    ! end do
    ! end do
    ! continue
! end subroutine find_fvm

subroutine find_ve_vi(te_collision,ve,vi)
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8, intent(in) :: te_collision
    real*8, intent(out) :: ve,vi
    real*8 tev,vte,ni_tp,vei,ven,ug
    real*8 ti_tp,vti,vie,vin
    ug=10.9D0; !ug Coulomb logarithm;vte is the electron thermal velocity

    if(.not.ieee_is_finite(te_collision) .or. te_collision<=0.0d0)then
        write(*,*) 'FATAL ERROR: electron collision temperature must be finite and positive.'
        write(*,*) 'ir, iz, Te_collision [eV] = ',ir,iz,te_collision
        error stop 48
    endif

    ni_tp=ni(ir,iz);
    tev=te_collision*qe_abs;
    vte=sqrt(8.0D0*tev/(pi*me));
    ven=nn*sig_en*vte;
    vei=(tev/qe_abs)**(-1.5D0)*ug*(2.91D-12)*ni_tp;
    ve=ven+vei;

    ti_tp=ek_ion_2D(ir,iz)/1.5d0 !eV
    if(ti_tp<1.)ti_tp=1.0d0
    vti=sqrt(8.d0*qe_abs*ti_tp/(pi*mi));

    !!Huba, NRL PLASMA FORMULARY,2002, Page 28
    !vie=4.80d-14*mass_number**(-0.5)*ti_tp**(-1.5)*ug*ni_tp;

    !Ma Tengcai, et,al, principle of plasma physics, 2012 revision,Page 127,eq (3.2.106)
    vie=2.*me/mi*(te_collision/ti_tp)**(1.5)*vei

    vin=nn*sig_in*vti;  !vi=500 m/s, 500K
    vi=vie+vin;
end subroutine find_ve_vi

subroutine totalsolve
    use the_whole_varibles
    implicit none
    integer*4 :: kcount3,ndirec1,ndirec2,cut_rr,cut_zz,cut_c,cut_n,cut_cols(2),cut_k,cut_node
    complex*16::cut_weights(2)
    real*8 :: ave_p
    complex*16,external :: quanbo_device_q
    ave_p=0.5D0

    DO kcount3=1, nr*nz
        e_m(((kcount3-1)/nz+1),(MOD(kcount3-1,nz)+1),1)=eq_xlast(m,3*kcount3-2)
        e_m((kcount3-1)/nz+1,MOD(kcount3-1,nz)+1,2)=eq_xlast(m,3*kcount3-1)
        e_m((kcount3-1)/nz+1,MOD(kcount3-1,nz)+1,3)=eq_xlast(m,3*kcount3)
    End DO

    e_int(2:nr,1:nz,1)=(0.5D0+0.0D0*i)*(e_m(2:nr,1:nz,1)+e_m(1:nr-1,1:nz,1))
    if(abs(m)==1 .and. nr>=2)then
        ! Er is radially staggered.  The physical |m|=1 axis value is the
        ! same second-order extrapolation used by the Maxwell regularity row.
        e_int(1,1:nz,1)=1.5d0*e_m(1,1:nz,1)-0.5d0*e_m(2,1:nz,1)
    else
        e_int(1,1:nz,1)=e_m(1,1:nz,1)
    endif

    if(rf_regular_pole_active())e_int(1,:,1)=e_m(1,:,1)

    e_int(1:nr,1:nz,2)=e_m(1:nr,1:nz,2)
    if(rf_axisymmetric_cell_active(m).or.rf_higher_odd(m))e_int(1,:,1:2)=0d0

    e_int(1:nr,2:nz,3)=(0.5D0+0.0D0*i)*(e_m(1:nr,2:nz,3)+e_m(1:nr,1:nz-1,3))
    e_int(1:nr,1,3)=e_m(1:nr,1,3)

    if(region9CutCellInterface>0)then
      do cut_rr=1,nr
        do cut_zz=1,nz
          if(.not.rf_step_cut_node(cut_rr,cut_zz))cycle
          do cut_c=1,3
            call rf_material_trace(cut_rr,cut_zz,cut_c,cut_n,cut_cols,cut_weights)
            e_int(cut_rr,cut_zz,cut_c)=0d0
            do cut_k=1,cut_n
              cut_node=(cut_cols(cut_k)-1)/3
              e_int(cut_rr,cut_zz,cut_c)=e_int(cut_rr,cut_zz,cut_c)+cut_weights(cut_k) &
                  *e_m(cut_node/nz+1,mod(cut_node,nz)+1,mod(cut_cols(cut_k)-1,3)+1)
            enddo
          enddo
        enddo
      enddo
    endif
    if(fdfdConservativeInterface==1)call rf_interpolate_plasma_field
    if(rf_higher_odd(m))e_int(1,:,:)=0d0
    call findb
    if((region9AuditVariant==4.or.region9AuditVariant==5))then
        do iz=1,nz-1
            b_m(1,iz,1)=(im/dr*e_m(2,iz,3) &
                -(e_m(1,iz+1,2)-e_m(1,iz,2))/dz)/(i*om)
        enddo
    endif
    if(region9AuditVariant==7)then
        do iz=1,nz-1
            b_m(1,iz,1)=(im/dr*e_m(2,iz,3) &
              -quanbo_device_q(dble(iz)+.5d0)*(e_m(1,iz+1,2)-e_m(1,iz,2))/dz)/(i*om)
        enddo
    endif
    if(rf_higher_odd(m))b_m(1,:,1)=0d0
    call findjp
    call ptotalsolve
    do ith=1,nth
        e_record(:,ith,:,:)=e_int(:,:,:)*exp(im*th(ith))
        b_record(:,ith,:,:)=b_m(:,:,:)*exp(im*th(ith))
        ja_record(:,ith,:,:)=ja_m_nor(:,:,:)*exp(im*th(ith))
        jp_record(:,ith,:,:)=jp_m(:,:,:)*exp(im*th(ith))
    enddo

    e_AC=e_AC+e_record
    b_AC=b_AC+b_record
    ja_AC=ja_AC+ja_record
    jp_AC=jp_AC+jp_record


    e_output(m,:,:,:)=e_int(:,:,:)
    if(iswitch_RF_magnetic_field==1)then
        ! Yee faces: Br at z+1/2, Btheta at (r+1/2,z+1/2), Bz at r+1/2.
        ! Use a one-sided sample at the outer edges and regular |m|=1 axis.
        block
          integer :: j,k,jm,km
          do k=1,nz
            km=max(1,k-1)
            do j=1,nr
              jm=max(1,j-1)
              b_output(m,j,k,1)=0.5d0*(b_m(j,k,1)+b_m(j,km,1))
              b_output(m,j,k,2)=0.25d0*(b_m(j,k,2)+b_m(jm,k,2)+b_m(j,km,2)+b_m(jm,km,2))
              b_output(m,j,k,3)=0.5d0*(b_m(j,k,3)+b_m(jm,k,3))
            enddo
            if(rf_higher_odd(m))b_output(m,1,k,1)=0d0
            b_output(m,1,k,2)=i*m*b_output(m,1,k,1)
            b_output(m,1,k,3)=0d0
          enddo
        end block
    endif
    if(iswitch_wall_expansion==2)then
        max_eth(m)=maxval(abs(e_output(m,:,:,2)),mask=plasma_active_mask)
    else
        max_eth(m)=maxval(abs(e_output(m,1:nrp,:,2)))
    endif

end subroutine totalsolve

subroutine findb
    use the_whole_varibles
    implicit none
    complex*16 :: pml_q_upper
    complex*16, external :: quanbo_pml_inverse_stretch

    do ir=1,nr-1
        do iz=1,nz-1
            pml_q_upper=quanbo_pml_inverse_stretch(dble(iz)+0.5d0)
            if(ir/=1)then
                b_m(ir,iz,1)=im/r(ir)*e_m(ir,iz,3) &
                    -pml_q_upper/dz*(e_m(ir,iz+1,2)-e_m(ir,iz,2))
            endif
            b_m(ir,iz,2)=pml_q_upper/dz*(e_m(ir,iz+1,1)-e_m(ir,iz,1)) &
                -1.0D0/dr*e_m(ir+1,iz,3)+1.0D0/dr*e_m(ir,iz,3)
            b_m(ir,iz,3)=1.0D0/(dr*(0.5D0*dr+r(ir)))*(r(ir+1)*e_m(ir+1,iz,2)-r(ir)*e_m(ir,iz,2))-im*e_m(ir,iz,1)/(r(ir)+0.5D0*dr)
        enddo
        if(m/=0)then
            b_m(1,:,1)=b_m(2,:,1)
        else
            b_m(1,:,1)=0.0D0+0.0D0*i
        endif
    enddo
    iz=nz
    do ir=1,nr-1
        b_m(ir,iz,1)=2.0D0*b_m(ir,iz-1,1)-b_m(ir,iz-2,1)
        b_m(ir,iz,2)=2.0D0*b_m(ir,iz-1,2)-b_m(ir,iz-2,2)
        b_m(ir,iz,3)=1.0D0/(dr*(0.5D0*dr+r(ir)))*(r(ir+1)*e_m(ir+1,iz,2)-r(ir)*e_m(ir,iz,2))-im*e_m(ir,iz,1)/(r(ir)+0.5D0*dr)
    enddo
    ir=nr
    do iz=1,nz-1
        pml_q_upper=quanbo_pml_inverse_stretch(dble(iz)+0.5d0)
        b_m(ir,iz,1)=im/r(ir)*e_m(ir,iz,3) &
            -pml_q_upper/dz*(e_m(ir,iz+1,2)-e_m(ir,iz,2))
        b_m(ir,iz,2)=2.0D0*b_m(ir-1,iz,2)-b_m(ir-2,iz,2)
        b_m(ir,iz,3)=2.0D0*b_m(ir-1,iz,3)-b_m(ir-2,iz,3)
    enddo
    ir=nr;iz=nz
    b_m(ir,iz,:)=-b_m(ir-1,iz-1,:)+b_m(ir,iz-1,:)+b_m(ir-1,iz,:)

    b_m(:,:,:)=b_m(:,:,:)/(i*om)
end subroutine findb

subroutine findjp
    use the_whole_varibles
    implicit none
    integer*4 :: ndirec1,ndirec2
    complex*16::plus_sigma(3,3)
    real*8::cold_plus_component(nr,nz,3)
    jp_m=0.0D0
    Do ndirec1=1,3
        Do ndirec2=1,3
            jp_m(:,:,ndirec1)=jp_m(:,:,ndirec1)+si(:,:,ndirec1,ndirec2)*e_int(:,:,ndirec2)
        EndDo
    EndDo
    if(rf_split_ion_plus_active())then
      do ir=1,nr
       do iz=1,nz
        plus_sigma=rf_ion_plus_sigma(ir,iz)
        jp_m(ir,iz,:)=jp_m(ir,iz,:)-matmul(plus_sigma,e_int(ir,iz,:))
       enddo
      enddo
    endif
    if(rf_weak_eplus_active().and.quanboPhysicsLevel==0)then
      call quanbo_regular_cold_work(cold_plus_component)
      block
       use quanbo_regular_weak_state,only:regular_delta_current
       jp_m=jp_m+regular_delta_current
      end block
    endif
end subroutine findjp

subroutine ptotalsolve
    use the_whole_varibles
    implicit none
    integer*4 :: ndirec1,ndirec2,n_boundary,i_species,local_boundary,qr,qz,qc
    real*8 :: ave_p,ptotal_pt,cell_power,species_cell_power,z_cell,node_weight
    real*8 :: subcell_variance(nr,nz,3)
    complex*16 :: subcell_power(nr,nz,3),cut_cov_power(3)
    real*8::cell_species(nr,nz,2),cell_component(nr,nz,3),old_component(nr,nz,3)
    logical, external :: quanbo_pml_enabled,quanbo_pml_physical_node
    logical, external :: quanbo_pml_physical_cell
    complex*16 :: power_mode_2D(nr,nz)     ! 本 m 这一份的 2D 沉积，只用于 ptotal 积分
    n_boundary=nint(0.8*nrp)
    ave_p=0.5D0
    power_depo_2D(:,:)=0.0D0
    power_mode_2D(:,:)=0.0D0
    do ndirec1=1,3
        do ndirec2=1,3
            power_depo_rthz(:,:,ndirec2)=power_depo_rthz(:,:,ndirec2)+ave_p*2.0D0*pi*(si(:,:,ndirec2,ndirec1)*e_int(:,:,ndirec1)*DCONJG(e_int(:,:,ndirec2)))
            power_mode_2D(:,:)=power_mode_2D(:,:)+ave_p*2.0D0*pi*(si(:,:,ndirec2,ndirec1)*e_int(:,:,ndirec1)*DCONJG(e_int(:,:,ndirec2)))
        end do
    end do
    subcell_variance=0d0
    if(region9AuditVariant==7)then
        do qr=1,nr-1
            do qz=1,nz
                if(qr>1)subcell_variance(qr,qz,1)=abs(e_m(qr,qz,1)-e_m(qr-1,qz,1))**2/12d0
                if(qz>1)subcell_variance(qr,qz,3)=abs(e_m(qr,qz,3)-e_m(qr,qz-1,3))**2/12d0
            enddo
        enddo
        do qc=1,3
            subcell_power(:,:,qc)=pi*si(:,:,qc,qc)*subcell_variance(:,:,qc)
        enddo
        if(region9CutCellInterface>0)then
          do qr=1,nr-1
            do qz=1,nz
              if(rf_step_cut_node(qr,qz))call rf_cutcell_covariance_power(qr,qz,si(qr,qz,:,:),subcell_power(qr,qz,:))
            enddo
          enddo
        endif
        power_depo_rthz=power_depo_rthz+subcell_power
        power_mode_2D=power_mode_2D+sum(subcell_power,dim=3)
    endif
    if(quanbo_pml_enabled())then
        do iz=1,nz
            if(quanbo_pml_physical_node(iz))cycle
            power_depo_rthz(:,iz,:)=0.0d0
            power_mode_2D(:,iz)=(0.0d0,0.0d0)
        enddo
    endif
    if(m>=m_start .and. m<=m_end)then
        do i_species=1,2
            do ndirec1=1,3
                do ndirec2=1,3
                    power_depo_species_m(:,:,i_species,m)=power_depo_species_m(:,:,i_species,m) &
                        + ave_p*2.0D0*pi*(si_species(:,:,i_species,ndirec2,ndirec1) &
                        * e_int(:,:,ndirec1)*DCONJG(e_int(:,:,ndirec2)))
                end do
            end do
        end do
        if(region9AuditVariant==7)then
            do i_species=1,2
                do qc=1,3
                    power_depo_species_m(:,:,i_species,m)=power_depo_species_m(:,:,i_species,m) &
                        +pi*si_species(:,:,i_species,qc,qc)*subcell_variance(:,:,qc)
                enddo
                if(region9CutCellInterface>0)then
                  do qr=1,nr-1
                    do qz=1,nz
                      if(.not.rf_step_cut_node(qr,qz))cycle
                      ! Replace the old full-cell diagonal covariance by the cut-cell form.
                      power_depo_species_m(qr,qz,i_species,m)=power_depo_species_m(qr,qz,i_species,m) &
                          -pi*sum(real((/si_species(qr,qz,i_species,1,1), &
                          si_species(qr,qz,i_species,2,2),si_species(qr,qz,i_species,3,3)/),8) &
                          *subcell_variance(qr,qz,:))
                      call rf_cutcell_covariance_power(qr,qz,si_species(qr,qz,i_species,:,:),cut_cov_power)
                      power_depo_species_m(qr,qz,i_species,m)=power_depo_species_m(qr,qz,i_species,m) &
                          +real(sum(cut_cov_power),8)
                    enddo
                  enddo
                endif
            enddo
        endif
        if(region9CutCellInterface>=4.or.rf_cell_material_active())then
          old_component=real(subcell_power,8)
          do ndirec1=1,3
           do ndirec2=1,3
            old_component(:,:,ndirec2)=old_component(:,:,ndirec2)+pi* &
              real(si(:,:,ndirec2,ndirec1)*e_int(:,:,ndirec1)*conjg(e_int(:,:,ndirec2)),8)
           enddo
          enddo
          call region9_cell_cold_power(cell_species,cell_component,.true.)
          power_depo_rthz=power_depo_rthz+cell_component-old_component
          power_mode_2D=sum(cell_component,dim=3)
          power_depo_species_m(:,:,:,m)=cell_species
        endif
        if(quanbo_pml_enabled())then
            do iz=1,nz
                if(quanbo_pml_physical_node(iz))cycle
                power_depo_species_m(:,iz,:,m)=(0.0d0,0.0d0)
            enddo
        endif
        if(iswitch_wall_expansion==2.or.fdfdConservativeInterface==1.or.(region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7))then
            do i_species=1,2
                do iz=merge(1,iz_inject_plane,(region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7)),nz
                    if(.not.quanbo_pml_physical_node(iz))cycle
                    do ir=1,nr_wall(iz)
                        node_weight=plasma_node_rz_weight(ir,iz)
                        if((region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7))then
                            node_weight=plasma_node_area(ir,iz)*dz/(2d0*pi)
                            if(iz==1.or.iz==nz)node_weight=.5d0*node_weight
                        endif
                        species_cell_power=real(power_depo_species_m(ir,iz,i_species,m))*node_weight
                        if(region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7) &
                            species_cell_power=real(power_depo_species_m(ir,iz,i_species,m),kind=8)*node_weight
                        ptotal_species(i_species)=ptotal_species(i_species)+species_cell_power
                        if(species_cell_power>=0.0d0)then
                            ptotal_species_positive(i_species)=ptotal_species_positive(i_species)+species_cell_power
                        else
                            ptotal_species_negative(i_species)=ptotal_species_negative(i_species)+species_cell_power
                        endif
                        if(iswitch_cancel_Erf_before_peak==0 .or. z(iz)>=zBPeak+1.0d-3)then
                            ptotal_species_applied(i_species)=ptotal_species_applied(i_species)+species_cell_power
                        endif
                    enddo
                enddo
            enddo
        else
            do i_species=1,2
                do ir=1,nrp-1
                    do iz=1,nz-1
                    if(.not.quanbo_pml_physical_cell(iz))cycle
                    species_cell_power=ds/4.0d0*real( &
                        power_depo_species_m(ir,iz,i_species,m)*r(ir) &
                        +power_depo_species_m(ir+1,iz,i_species,m)*r(ir+1) &
                        +power_depo_species_m(ir,iz+1,i_species,m)*r(ir) &
                        +power_depo_species_m(ir+1,iz+1,i_species,m)*r(ir+1))
                    ptotal_species(i_species)=ptotal_species(i_species)+species_cell_power
                    if(species_cell_power>=0.0d0)then
                        ptotal_species_positive(i_species)=ptotal_species_positive(i_species)+species_cell_power
                    else
                        ptotal_species_negative(i_species)=ptotal_species_negative(i_species)+species_cell_power
                    endif
                    z_cell=0.5d0*(z(iz)+z(iz+1))
                    if(iswitch_cancel_Erf_before_peak==0 .or. z_cell>=zBPeak+1.0d-3)then
                        ptotal_species_applied(i_species)=ptotal_species_applied(i_species)+species_cell_power
                    endif
                    enddo
                enddo
            enddo
        endif
    endif

    power_depo_2D(:,:)=power_depo_rthz(:,:,1)+power_depo_rthz(:,:,2)+power_depo_rthz(:,:,3)


    ptotal_pt=ptotal
    if(iswitch_wall_expansion==2.or.fdfdConservativeInterface==1.or.(region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7))then
        do iz=merge(1,iz_inject_plane,(region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7)),nz
            if(.not.quanbo_pml_physical_node(iz))cycle
            local_boundary=max(2,nint(0.8d0*real(nr_wall(iz)-1,8))+1)
            do ir=1,nr_wall(iz)
                node_weight=plasma_node_rz_weight(ir,iz)
                if((region9AuditVariant==4.or.region9AuditVariant==5.or.region9AuditVariant==7))then
                    node_weight=plasma_node_area(ir,iz)*dz/(2d0*pi)
                    if(iz==1.or.iz==nz)node_weight=.5d0*node_weight
                endif
                cell_power=real(power_mode_2D(ir,iz))*node_weight
                ptotal=ptotal+cell_power
                if(iswitch_cancel_Erf_before_peak==0 .or. z(iz)>=zBPeak+1.0d-3)then
                    ptotal_applied=ptotal_applied+cell_power
                endif
                if(ir<local_boundary)then
                    ptotal_inside=ptotal_inside+cell_power
                else
                    ptotal_boundary=ptotal_boundary+cell_power
                endif
            enddo
        enddo
    else
        do ir=1,nrp-1
            do iz=1,nz-1
                if(.not.quanbo_pml_physical_cell(iz))cycle
                cell_power=ds/4.0D0*real(power_mode_2D(ir,iz)*r(ir)+power_mode_2D(ir+1,iz)*r(ir+1)&
                    &+power_mode_2D(ir,iz+1)*r(ir)+power_mode_2D(ir+1,iz+1)*r(ir+1))
                ptotal=ptotal+cell_power
                z_cell=0.5d0*(z(iz)+z(iz+1))
                if(iswitch_cancel_Erf_before_peak==0 .or. z_cell>=zBPeak+1.0d-3)then
                    ptotal_applied=ptotal_applied+cell_power
                endif
            end do
        end do
        do ir=1,n_boundary-1
            do iz=1,nz-1
                if(.not.quanbo_pml_physical_cell(iz))cycle
                ptotal_inside=ptotal_inside+ds/4.0D0*real(power_mode_2D(ir,iz)*r(ir)+power_mode_2D(ir+1,iz)*r(ir+1)&
                    &+power_mode_2D(ir,iz+1)*r(ir)+power_mode_2D(ir+1,iz+1)*r(ir+1))
            end do
        end do
        do ir=n_boundary,nrp-1
            do iz=1,nz-1
                if(.not.quanbo_pml_physical_cell(iz))cycle
                ptotal_boundary=ptotal_boundary+ds/4.0D0*real(power_mode_2D(ir,iz)*r(ir)+power_mode_2D(ir+1,iz)*r(ir+1)&
                    &+power_mode_2D(ir,iz+1)*r(ir)+power_mode_2D(ir+1,iz+1)*r(ir+1))
            end do
        end do
    endif
    ptotal_m(m)=ptotal-ptotal_pt

    !do ir=1,nr
    !ptotal_BI=ptotal_BI+alpha_BI*(abs(B_m(ir,1,1))**2+abs(B_m(ir,1,2))**2&
    !    &+abs(B_m(ir,nz,1))**2+abs(B_m(ir,nz,2))**2)*r(ir)
    !enddo
end subroutine ptotalsolve

subroutine find_baffle_z_indices(iz_b1,iz_b2)
    use the_whole_varibles
    implicit none
    integer*4 :: iz_b1,iz_b2
    integer*4 :: iz_scan,iz_center
    real*8 :: z_left,z_right

    z_left=zBaffle-0.5d0*dzBaffle
    z_right=zBaffle+0.5d0*dzBaffle

    iz_b1=nz+1
    iz_b2=0
    do iz_scan=1,nz
        if(z(iz_scan)>=z_left .and. z(iz_scan)<=z_right)then
            iz_b1=min(iz_b1,iz_scan)
            iz_b2=max(iz_b2,iz_scan)
        endif
    enddo

    if(iz_b1>iz_b2)then
        iz_center=minloc(abs(zBaffle-z),1)
        iz_b1=iz_center
        iz_b2=iz_center
    endif

    iz_b1=max(1,min(nz,iz_b1))
    iz_b2=max(1,min(nz,iz_b2))
end subroutine find_baffle_z_indices

subroutine find_baffle_r_indices(iv,ir_b1,ir_b2)
    use the_whole_varibles
    implicit none
    integer*4 :: iv,ir_b1,ir_b2
    real*8 :: rb_inner

    rb_inner=max(rs,min(r_met(iv),rBaffle))
    ir_b1=1+nint(real(nr-1)*real((rb_inner-rs)/rl))
    ir_b1=max(1,min(nr,ir_b1))
    ir_b2=max(1,min(nr,nr_met(iv)))
end subroutine find_baffle_r_indices

subroutine apply_baffle_dielectric
    use the_whole_varibles
    implicit none
    real*8, parameter :: sigma_baffle=1.0d12
    integer*4 :: ir_b1,ir_b2,iz_b1,iz_b2,ir_b,iz_b,iv

    call find_baffle_z_indices(iz_b1,iz_b2)
    if(iz_b2-iz_b1<2)return

    do iv=1,n_vac
        call find_baffle_r_indices(iv,ir_b1,ir_b2)
        ir_b1=max(1,min(nr,ir_b1+1))
        ir_b2=max(1,min(nr,ir_b2-1))
        if(ir_b2<ir_b1)cycle
        do iz_b=iz_b1+1,iz_b2-1
            do ir_b=ir_b1,ir_b2
                si(ir_b,iz_b,:,:)=0.0d0*i
                si(ir_b,iz_b,1,1)=sigma_baffle
                si(ir_b,iz_b,2,2)=sigma_baffle
                si(ir_b,iz_b,3,3)=sigma_baffle
                si_species(ir_b,iz_b,:,:,:)=0.0d0*i
            enddo
        enddo
    enddo
end subroutine apply_baffle_dielectric


subroutine Find_Region(nr,nz,n_vac,nr_vac,nr_met,nz_vac,FindRegion)
    use the_whole_varibles, only: iswitch_baffle
    implicit none
    integer*4 :: nr,nz,ir,iz,nn,n_vac
    integer*4 :: nr_vac(n_vac),nz_vac(n_vac),nr_met(n_vac)!,nrz_diploe(n_vac),iswtich_inner_dipole
    integer*4 :: FindRegion(nr,nz),F1(nr,0:nz+1)
    integer*4 :: nz_vac1(0:n_vac)
    integer*4 :: ir_b1,ir_b2,iz_b1,iz_b2
    nz_vac1(0)=1;nz_vac1(1:n_vac)=nz_vac(:);

    FindRegion(:,:)=0;  F1(:,:)=0
    F1(:,0)=11; F1(:,nz+1)=11


    do nn=1,n_vac
        do iz=nz_vac1(nn-1),nz_vac1(nn)
            F1(1,iz)=10
            F1(2:nr_vac(nn)-1,iz)=1
            F1(nr_vac(nn),iz)=9
            F1(nr_vac(nn)+1:nr_met(nn)-1,iz)=2
            F1(nr_met(nn),iz)=6
            F1(nr_met(nn)+1:nr,iz)=11
            if(nr_vac(nn)==1)F1(1,iz)=10
            if(nr_met(nn)==nr)F1(nr,iz)=6
            if(nr_vac(nn)==nr_met(nn))F1(nr_vac(nn),iz)=3
        enddo
    enddo

    do nn=0,n_vac
        iz=nz_vac1(nn)
        do ir=2,nr

            if(F1(ir,iz-1)==1)then
                if(F1(ir,iz+1)==1)F1(ir,iz)=1
                if(F1(ir,iz+1)==9)F1(ir,iz)=7
                if(F1(ir,iz+1)==2)F1(ir,iz)=7
                if(F1(ir,iz+1)==6)F1(ir,iz)=6
                if(F1(ir,iz+1)==11)F1(ir,iz)=5
                if(F1(ir,iz+1)==3)F1(ir,iz)=13
            elseif(F1(ir,iz-1)==9)then
                if(F1(ir,iz+1)/=9)F1(ir,iz-1)=14!!!!!!TEST: Can it be deleted?
                if(F1(ir,iz+1)==1)F1(ir,iz)=4
                if(F1(ir,iz+1)==9)F1(ir,iz)=9
                if(F1(ir,iz+1)==2)F1(ir,iz)=7
                if(F1(ir,iz+1)==6)F1(ir,iz)=6
                if(F1(ir,iz+1)==11)F1(ir,iz)=11
                if(F1(ir,iz+1)==3)F1(ir,iz)=13
            elseif(F1(ir,iz-1)==2)then
                if(F1(ir,iz+1)/=2)F1(ir,iz-1)=14!!!!!!TEST: Can it be deleted?
                if(F1(ir,iz+1)==1)F1(ir,iz)=4
                if(F1(ir,iz+1)==9)F1(ir,iz)=7
                if(F1(ir,iz+1)==2)F1(ir,iz)=2
                if(F1(ir,iz+1)==6)F1(ir,iz)=6
                if(F1(ir,iz+1)==11)F1(ir,iz)=11
                if(F1(ir,iz+1)==3)F1(ir,iz)=13
            elseif(F1(ir,iz-1)==6)then
                if(F1(ir,iz+1)==1)F1(ir,iz)=4
                if(F1(ir,iz+1)==9)F1(ir,iz)=4
                if(F1(ir,iz+1)==2)F1(ir,iz)=7
                if(F1(ir,iz+1)==6)F1(ir,iz)=6
                if(F1(ir,iz+1)==11)F1(ir,iz)=11
                if(F1(ir,iz+1)==3)F1(ir,iz)=3
            elseif(F1(ir,iz-1)==11)then
                if(F1(ir,iz+1)==1)F1(ir,iz)=4
                if(F1(ir,iz+1)==9)F1(ir,iz)=4
                if(F1(ir,iz+1)==2)F1(ir,iz)=7
                if(F1(ir,iz+1)==6)F1(ir,iz)=6
                if(F1(ir,iz+1)==11)F1(ir,iz)=11
                if(F1(ir,iz+1)==3)F1(ir,iz)=3
            elseif(F1(ir,iz-1)==3)then
                if(F1(ir,iz+1)==1)F1(ir,iz)=12
                if(F1(ir,iz+1)==9)F1(ir,iz)=4
                if(F1(ir,iz+1)==2)F1(ir,iz)=12
                if(F1(ir,iz+1)==6)F1(ir,iz)=6
                if(F1(ir,iz+1)==11)F1(ir,iz)=3
                if(F1(ir,iz+1)==3)F1(ir,iz)=3
            endif
        enddo
    enddo

    if(iswitch_baffle==1)then
        call find_baffle_z_indices(iz_b1,iz_b2)
        do nn=1,n_vac
            call find_baffle_r_indices(nn,ir_b1,ir_b2)
            if(ir_b2<ir_b1)cycle
            F1(ir_b1:ir_b2,iz_b1)=11
            F1(ir_b1:ir_b2,iz_b2)=11
            F1(ir_b1,iz_b1:iz_b2)=11
            F1(ir_b2,iz_b1:iz_b2)=11
        enddo
    endif

    FindRegion(:,:)=F1(1:nr,1:nz)
    if(minval(FindRegion(:,:))==0)then
        write(*,*)'FindRegion ERROR, Please Check'
        pause
    endif
end subroutine Find_Region

subroutine find_kfc(kap_ll,tpp,vl,Ak,Bk,omci,omce,ompi2,ompe2,func)
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4::ia,ib,n_kinetic_species
    real*8::vl,zu,zv,zup,zvp,k_parallel_scale,k_parallel_singularity_floor
    real*8::n_l(1:3,1:2),vpp(1:2,1:2),tpp(1:2,1:2)! parallel or perp
    complex*16::xomci,xomce,xompi2,xompe2
    complex*16::omci,omce,omc,ompi2,ompe2,omp2
    complex*16::kap_ll,Z_tmp,Zp_tmp,func
    complex*16::zeta(1:3,1:2),Ak(1:3,1:2),Bk(1:2) !(n,l),n_B=0
    logical :: coefficients_finite


    if(.not.ieee_is_finite(real(kap_ll,kind=8)) .or. &
        & .not.ieee_is_finite(aimag(kap_ll)))then
        write(*,*) 'FATAL ERROR: kinetic dielectric closure requires finite k_parallel.'
        write(*,*) 'ir, iz, k_parallel [1/m] = ',ir,iz,kap_ll
        error stop 56
    endif
    if(.not.all(ieee_is_finite(tpp)) .or. any(tpp<=0.0d0))then
        write(*,*) 'FATAL ERROR: kinetic dielectric temperatures must be finite and positive.'
        write(*,*) 'ir, iz, T_parallel/perpendicular [eV] = ',ir,iz,tpp
        error stop 59
    endif
    if(.not.ieee_is_finite(vl))then
        write(*,*) 'FATAL ERROR: kinetic dielectric parallel drift must be finite.'
        write(*,*) 'ir, iz, v_parallel [m/s] = ',ir,iz,vl
        error stop 60
    endif

    ! Model 3 uses kinetic ions plus a cold-electron response.  Do not evaluate
    ! the unused kinetic-electron pole approximation there: at large electron
    ! zeta it can overflow even though no electron Ak/Bk enters the tensor.
    n_kinetic_species=2
    if(iswitch_dielectric==3)n_kinetic_species=1
    Ak=0.0d0*i
    Bk=0.0d0*i

    ! zeta, A_k and B_k all contain explicit divisions by k_parallel.
    ! Use the vacuum wavelength and axial-domain length as the numerical
    ! scales; values below sqrt(epsilon) of those scales are indistinguishable
    ! from the singular k_parallel=0 closure in this formulation.
    k_parallel_scale=max(abs(om/c),1.0d0/max(abs(zl),sqrt(tiny(1.0d0))))
    k_parallel_singularity_floor=max(1.0d-12,sqrt(epsilon(1.0d0))*k_parallel_scale)
    if(.not.(abs(kap_ll)>k_parallel_singularity_floor))then
        write(*,*) 'FATAL ERROR: kinetic dielectric closure requires nonzero k_parallel.'
        write(*,*) 'ir, iz, k_parallel [1/m] = ',ir,iz,kap_ll
        write(*,*) 'k_parallel scale/floor [1/m] = ',k_parallel_scale,k_parallel_singularity_floor
        error stop 55
    endif


    ! n_l(a,b)  a=1,2,3 for \pm; b=1,2 for i,e
    n_l(1,1)=-1.; n_l(2,1)=0.; n_l(3,1)=1.;
    n_l(1,2)=1.; n_l(2,2)=0.; n_l(3,2)=-1.;

    ! vpp(a,b)  a=1,2 for ll,perp; b=1,2 for i,e
    vpp(1:2,1)=sqrt(2*qe_abs*tpp(1:2,1)/mi);
    vpp(1:2,2)=sqrt(2*qe_abs*tpp(1:2,2)/me);
    if(.not.all(ieee_is_finite(vpp)) .or. any(vpp<=0.0d0))then
        write(*,*) 'FATAL ERROR: kinetic thermal speeds are nonfinite or nonpositive.'
        write(*,*) 'ir, iz, v_thermal [m/s] = ',ir,iz,vpp
        error stop 61
    endif

    ! zeta(a,b) a=1,2,3 for n=-1,0,1; b=1,2 for i,e
    zeta(1:3,1)=(om-kap_ll*vl-n_l(1:3,1)*omci)/(kap_ll*vpp(1,1))
    zeta(1:3,2)=(om-kap_ll*vl-n_l(1:3,2)*omce)/(kap_ll*vpp(1,2))

    ! A(a,b)    a=1,2,3 for n=-1,0,1; b=1,2 for i,e
    ! B(b)      n=0; b=1,2 for i,e
    do ib=1,n_kinetic_species
        do ia=1,3
            if (REAL(kap_ll)>0) then
                call zetaJpole(REAL(zeta(ia,ib)),IMAG(zeta(ia,ib)),zu,zv,zup,zvp)
                Z_tmp=DCMPLX(zu,zv)
            else
                call zetaJpole(-REAL(zeta(ia,ib)),-IMAG(zeta(ia,ib)),zu,zv,zup,zvp)
                Z_tmp=-DCMPLX(zu,zv)
            endif

            if (ib==1) then
                omc = omci
            else
                omc = omce
            endif
            Ak(ia,ib) = (tpp(2,ib)-tpp(1,ib))/(om*tpp(1,ib))+( zeta(ia,ib)*tpp(2,ib)/(om*tpp(1,ib))+n_l(ia,ib)*omc/(om*kap_ll*vpp(1,ib)) )*Z_tmp
            if (ia==2) then
                Bk(ib) = (om*tpp(2,ib)-kap_ll*vl*tpp(1,ib))/(om*kap_ll*tpp(1,ib))+zeta(ia,ib)*tpp(2,ib)/(kap_ll*tpp(1,ib))*Z_tmp
            endif
        enddo
    enddo

    if (iswitch_dielectric== 3) then
        func = om*om - kap_ll**2 * c**2 + ompi2*om*Ak(3,1) - ompe2*om/(om-kap_ll*vl-n_l(3,2)*omce)
    elseif (iswitch_dielectric== 4) then
        func = om*om - kap_ll**2 * c**2 + ompi2*om*Ak(3,1) + ompe2*om*Ak(3,2)
    endif
    func = func/(om*om)
    if(iswitch_dielectric==3)then
        coefficients_finite=all(ieee_is_finite(real(Ak(:,1),kind=8))) .and. &
            all(ieee_is_finite(aimag(Ak(:,1)))) .and. &
            ieee_is_finite(real(Bk(1),kind=8)) .and. ieee_is_finite(aimag(Bk(1)))
    else
        coefficients_finite=all(ieee_is_finite(real(Ak,kind=8))) .and. &
            all(ieee_is_finite(aimag(Ak))) .and. &
            all(ieee_is_finite(real(Bk,kind=8))) .and. &
            all(ieee_is_finite(aimag(Bk)))
    endif
    coefficients_finite=coefficients_finite .and. &
        ieee_is_finite(real(func,kind=8)) .and. ieee_is_finite(aimag(func))
    if(.not.coefficients_finite)then
        write(*,*) 'FATAL ERROR: kinetic dielectric closure produced nonfinite coefficients.'
        write(*,*) 'ir, iz, k_parallel [1/m] = ',ir,iz,kap_ll
        error stop 62
    endif

end subroutine find_kfc

subroutine find_te
    USE the_whole_varibles
    implicit none
    real*8::dt_te0,x_k1(1:nrp,1:nz),x_k2(1:nrp,1:nz),x_k3(1:nrp,1:nz),x_k4(1:nrp,1:nz)
    real*8:: x_k(1:nrp,1:nz),x0(1:nrp,1:nz),x_k_out(1:nrp,1:nz),pe(1:nrp,1:nz),dt_te,ni_bd
    integer irun
    call find_func_cputime_1_of_2

    ni(1:nrp,1:nz)=n_macro*(density_2D(1:nrp,1:nz)+1e-2*maxval(density_2D))
    call find_dTe(dt_te0)

    nrun=nint(dt/dt_te0)
    dt_te=dt/nrun
    do irun=1,nrun

        x0=ni*te_mhd;
        x_k=x0;             call te_RK4(x_k,x_k_out);  x_k1=x_k_out;
        pe(1:nrp,1:nz)=x0+dt_te*x_k1

        te_mhd(1:nrp,1:nz)=pe(1:nrp,1:nz)/ni(1:nrp,1:nz)
        te_mhd(1,:)=te_mhd(2,:)
        do iz=1,nz
            do ir=1,nrp
                if(te_mhd(ir,iz)<1.)te_mhd(ir,iz)=1.
                if(te_mhd(ir,iz)>1e4)te_mhd(ir,iz)=1e4
            end do
        enddo
    enddo


    te_2D=te_mhd
    call find_func_cputime_2_of_2(func_time(8))
    continue
end subroutine find_te

subroutine te_RK4(x_k,x_k_out)
    use the_whole_varibles
    implicit none
    real*8::x_k(1:nrp,1:nz),x_k_out(1:nrp,1:nz),te_k(1:nrp,1:nz),divqe(1:nrp,1:nz)
    real*8 :: dter,dtez,term1,term2,dner,dnez
    integer::nb_type
    real*8::ne_bd,te_bd
    integer::ib_type,ir1,ir2,iz1,iz2
    real*8::div_val,r_tp,dr_tp,dz_tp
    real*8:: nu_0(1:nrp,1:nz),ur_tp,uz_tp
    real*8::para_in(1:5),flux_qe(0:nrp,0:nz,1:3),flux_je(0:nrp,0:nz,1:3)

    divqe=0.;
    flux_je=0.;
    flux_qe=0.;
    te_k=abs(x_k/ni)

    do iz=1,nz
        do ir=1,nrp
            if(te_k(ir,iz)<1.)te_k(ir,iz)=1.
            if(te_k(ir,iz)>1e4)te_k(ir,iz)=1e4
        end do
    enddo

    !-----------------------------jr-----------------------------------------------!
    do iz=2,nz-1
        do ir=1,nrp-1
            para_in(1)=0.5*(b0_DC(ir,iz,1)+b0_DC(ir+1,iz,1))
            para_in(2)=0.5*(b0_DC(ir,iz,3)+b0_DC(ir+1,iz,3))
            para_in(3)=0.5*(te_k(ir,iz)+te_k(ir+1,iz))
            para_in(4)=0.5*(ni(ir,iz)+ni(ir+1,iz))
            para_in(5)=0.5*(ek_ion_2D(ir,iz)+ek_ion_2D(ir+1,iz))/1.5
            call MHD_coeff(para_in)        !calculate the coefficient
            !density flux and energy flux
            dner =(ni(ir+1,iz)-ni(ir,iz))/dr
            dter =(te_k(ir+1,iz)-te_k(ir,iz))/dr
            tp1 = (ni(ir,iz)+ni(ir+1,iz))/2.  !the corresponding ni on half grids
            tp2=ni(ir,iz-1)
            tp3=ni(ir,iz+1)
            dnez=(tp3-tp2)/d2z

            term1=-dner*Da_perp*coeff_1_br2        !--u by MHD----------!
            term2=-dnez*Da_perp*mue_i_brz
            flux_je(ir,iz,1)= (term1+term2)  !
            u_mhd(ir,iz,1)= (term1+term2)/tp1
            ur_tp=u_mhd(ir,iz,1)                   !--u by MHD----------!
            !ur_tp=0.5*(u_pic(ir,iz,1)+u_pic(ir+1,iz,1)) !--u by PIC----------!

            term1=-1.5*de*coeff_1_mue2_br2/coeff_1_mue2_b2*tp1*dter
            term2=2.5*ur_tp*tp1*(.5*(te_k(ir+1, iz)+te_k( ir,iz)))
            flux_qe(ir,iz,1)= term1+term2
        end do
    end do

    !-----------------------------jz----------------------------------------!
    do iz=1,nz-1
        do ir=2,nrp-1
            para_in(1)=0.5*(b0_DC(ir,iz,1)+b0_DC(ir,iz+1,1))
            para_in(2)=0.5*(b0_DC(ir,iz,3)+b0_DC(ir,iz+1,3))
            para_in(3)=0.5*(te_k(ir,iz)+te_k(ir,iz+1))
            para_in(4)=0.5*(ni(ir,iz)+ni(ir,iz+1))
            para_in(5)=0.5*(ek_ion_2D(ir,iz)+ek_ion_2D(ir,iz+1))/1.5
            call MHD_coeff(para_in)
            dnez=(ni(ir,iz+1)-ni(ir,iz))/dz
            dtez=(te_k(ir,iz+1)-te_k(ir,iz))/dz
            tp1 = (ni(ir,iz)+ni(ir,iz+1))/2.  !the corresponding ni on half grids
            tp2=ni(ir-1,iz)
            tp3=ni(ir+1,iz)
            dner=(tp3-tp2)/d2r
            !
            term1=-dner*Da_perp*mue_i_brz        !--u by MHD----------!
            term2=-dnez*Da_perp*coeff_1_bz2
            flux_je(ir,iz,3)= (term1+term2)
            u_mhd(ir,iz,2)= (term1+term2)/tp1
            uz_tp=u_mhd(ir,iz,2)                 !--u by MHD----------!
            !uz_tp=0.5*(u_pic(ir,iz,2)+u_pic(ir,iz+1,2)) !--u by PIC----------!

            term1=-1.5*de*coeff_1_mue2_bz2/coeff_1_mue2_b2*tp1*dtez
            term2=2.5*uz_tp*tp1*(.5*(te_k(ir,iz+1)+te_k(ir,iz)))
            flux_qe(ir,iz,3)= term1+term2
        end do
    end do

    !----------------jr jz boundary------------------!
    do ir=1,nrp
        do iz=1,nz
            ib_type=i_plasma_region(ir,iz)!-10
            if((ib_type>1 .and. ib_type<=4) .or. ib_type>=6 )call MHD_flux_boundary(ib_type,te_k,flux_qe) !,x_k,flux_je
        enddo
    enddo
    !!!--------------------find divJe , divJi , divqe start------------------------------!!
    do ir=1,nrp
        do iz=1,nz
            ib_type=i_plasma_region(ir,iz) !-10
            if(ib_type>=1)then
                call MHD_div(ib_type,r_tp,dr_tp,dz_tp)! .and. ib_type<=5
                tp1=   (flux_qe(ir,iz,1)-flux_qe(ir-1,iz,1))/dr_tp
                tp2=.5*(flux_qe(ir,iz,1)+flux_qe(ir-1,iz,1))/r_tp
                tp3=   (flux_qe(ir,iz,3)-flux_qe(ir,iz-1,3))/dz_tp
                divqe(ir,iz)=tp1+tp2+tp3
            endif
        enddo
    enddo


    nu_0(1:nrp,1:nz)=ni(1:nrp,1:nz)*coeff_Te_1/(qe_abs*te_k(1:nrp,1:nz))**1.5;
    Q_ie(1:nrp,1:nz)=(nu_0(1:nrp,1:nz)*coeff_Te_3*(1+coeff_Te_2*Ek_ion_2D(1:nrp,1:nz)/te_k(1:nrp,1:nz))**(-1.5))* &
        & (Ek_ion_2D(1:nrp,1:nz)/1.5-te_k(1:nrp,1:nz))
    x_k_out(1:nrp,1:nz)=2/3.*(-divqe(1:nrp,1:nz)+ni(1:nrp,1:nz)*Q_ie(1:nrp,1:nz)+real(power_depo_2D(1:nrp,1:nz))/qe_abs);
end subroutine te_RK4

subroutine MHD_flux_boundary(nb_type,te_k,flux_qe)
    use the_whole_varibles
    implicit none
    integer::irb,izb,nb_type
    real*8::te_k(1:nrp,1:nz),ur_tp,uz_tp,vte
    real*8::flux_qe(0:nrp,0:nz,1:3)
    !-----------nb_type----------------!
    !11,23: left boundary   |<-plasma
    !12,24: right boundary     plasma->|
    !13: up  boundary     -^plasma
    !14: bottom boundary  _vplasma
    !15: r=0 boundary
    !16: r and z shared boundary

    vte=coeff_Te_4*sqrt(te_k(ir,iz))

    ur_tp=vte
    uz_tp=vte

    !-----------nb_type=11----------------!
    if(nb_type==11 .or. nb_type==23 .or. nb_type==27  )then
        u_mhd(ir,iz-1,2)= -uz_tp
        flux_qe(ir,iz-1,3)=   -uz_tp*ni(ir,iz)*te_k(ir,iz)  !t2.0  ->2.5  or 5

        !-----------nb_type=2----------------!
    elseif(nb_type==12 .or. nb_type==24 .or. nb_type==28   )then
        u_mhd(ir,iz,2)= uz_tp
        flux_qe(ir,iz,3)=   uz_tp*ni(ir,iz)*te_k(ir,iz)  ! 2.0  ->2.5  or 5

        !-----------nb_type=3----------------!
    elseif(nb_type==13)then
        u_mhd(ir,iz,1)= ur_tp
        flux_qe(ir,iz,1)=   ur_tp*ni(ir,iz)*te_k(ir,iz)  !2.0  ->2.5  or 5

        !-----------nb_type=4----------------!
    elseif(nb_type==14)then
        u_mhd(ir-1,iz,1)= -ur_tp
        flux_qe(ir-1,iz,1)=   -ur_tp*ni(ir,iz)*te_k(ir,iz)  !2.0  ->2.5  or 5
    endif
end subroutine MHD_flux_boundary

subroutine MHD_div(nb_type,r_tp,dr_tp,dz_tp)
    use the_whole_varibles
    implicit none
    integer::nb_type !irb,izb,
    real*8::r_tp,dr_tp,dz_tp !,i1,i2,i4div_val,
    !-----------nb_type----------------!
    !1: left boundary   |<-plasma
    !2: right boundary     plasma->|
    !3: up  boundary     -^plasma
    !4: bottom boundary  _vplasma
    !5: r=0 boundary
    !6: r and z shared boundary

    dr_tp=dr;
    dz_tp=dz;
    r_tp=r(ir)

    !-----------nb_type=1 and nb_type=2----------------!
    if(nb_type==11 .or. nb_type==12 )then ! .or. nb_type==23 .or. nb_type==24
        dz_tp=dz_2

        !-----------nb_type=5----------------!
    elseif(nb_type==15 )then
        dr_tp=dr_2;
        r_tp=dr*0.25

        !-----------nb_type=3----------------!
    elseif(nb_type==13)then !.or. nb_type==23 .or. nb_type==24
        dr_tp=dr_2;
        r_tp=r(ir-1)+dr*0.75!r2(ir)

    elseif(nb_type==14)then
        dr_tp=dr_2;
        r_tp=r(ir)+dr*0.25!r2(ir)

    elseif(nb_type==27 .or.nb_type==28  )then
        dz_tp=dz_2
        dr_tp=dr_2;
        r_tp=r(ir)+dr*0.25!r2(ir)

    elseif( nb_type==25 .or. nb_type==26)then
        dr_tp=dr_2;
        dz_tp=dz_2
        r_tp=dr*0.25

    elseif( nb_type==23 .or. nb_type==24)then
        dr_tp=dr_2;
        dz_tp=dz_2
        r_tp=r(ir-1)+dr*0.75
    endif
end subroutine MHD_div

subroutine MHD_coeff(para_in)
    use the_whole_varibles
    implicit none
    real*8::para_in(1:5)
    real*8::br00,bz00,te00,ne00,bt2,vti,vi,vie,vin,vei,ven,ve,vte
    real*8 :: coeff_1_b2,mue_mui,mue2,di,mui,mue
    real*8:: te_tp,ni_tp,ti_tp
    br00=para_in(1)
    bz00=para_in(2)
    te_tp=para_in(3)
    ni_tp=para_in(4)
    ti_tp=para_in(5)

    bt2=br00**2+bz00**2+1e-10  !B_total^2
    vte=sqrt(8.*te_tp*qe_abs/(pi*me));
    ven=nn*sig_en*vte;
    vei=(te_tp)**(-1.5)*ln_A0*(2.91e-12)*ni_tp;
    ve=ven+vei+1e8; !to avoid De too low
    mue=qe_abs/(me*ve);
    de=te_tp*mue;

    ti_tp=ek_ion_2D(ir,iz)/1.5 !eV
    if(ti_tp<1.)ti_tp=1.
    vti=sqrt(8.*qe_abs*ti_tp/(pi*mi));
    vie=4.80e-14*mass_number**(-0.5)*ti_tp**(-1.5)*ln_A0*ni_tp;
    vin=nn*sig_in*vti;
    vi=vie+vin;
    mui=qe_abs/(mi*vi); !mui
    di=mui*ti_tp    !Di=qe_abs*Ti/(mi*vi);

    mue2=mue*mue
    coeff_1_mue2_br2=1+mue2*br00**2
    coeff_1_mue2_bz2=1+mue2*bz00**2
    coeff_1_mue2_b2=1+mue2*bt2

    mue_mui=mue*mui
    mue_i_brz=mue_mui*br00*bz00
    coeff_1_br2=1+mue_mui*br00**2
    coeff_1_bz2=1+mue_mui*bz00**2
    coeff_1_b2=1+mue_mui*bt2
    Da=(di*mue+de*mui)/(mui+mue) !Da ll
    Da_perp=Da/coeff_1_b2        !Da perp
end subroutine MHD_coeff


subroutine find_dTe(dt_te0)
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use the_whole_varibles
    implicit none
    real*8::para_in(1:5),dTe_2D(nrp,nz),dt_te0
    integer Nte_max
    Nte_max=300
    dTe_2D=ieee_value(0.0,ieee_quiet_nan)
    do iz=1,nz
        do ir=1,nrp
            if(i_plasma_region(ir,iz)>0.5)then
                para_in(1)=b0_DC(ir,iz,1)
                para_in(2)=b0_DC(ir,iz,3)
                para_in(3)=te_mhd(ir,iz)
                para_in(4)=ni(ir,iz)
                para_in(5)=ek_ion_2D(ir,iz)
                call MHD_coeff(para_in)
                dTe_2D(ir,iz)=3.*dr**2/(5.*De)
            endif
        enddo
    enddo

    dt_te0=0.5*minval(dTe_2D)    
    if(dt_te0>dt)dt_te0=dt
end subroutine find_dTe

subroutine rf_set_conservative_A
    use the_whole_varibles
    implicit none
    integer :: ir_local,iz_local,node_index,component,row_index,capacity
    integer :: p_count(3),p_cols(2,3),a,b,k,l
    integer :: curl_columns(4)
    complex*16 :: p_weights(2,3),curl_values(4),coefficient
    real*8 :: wb,wp,rhalf,wr,wz

    if(m/=0.or.iswitch_wall_expansion/=0.or.quanboOpenBoundary/=0.or. &
        iswitch_baffle/=0.or.switch_z_boundary/=1.or.iswitch_antenna_type/=0.or. &
        rs/=0d0.or.nrp<4.or.nrp>nr-2.or.nz<4)then
        write(*,*) 'FATAL: conservative RF interface scope is m=0 straight cylinder, PEC, loop source.'
        error stop 211
    endif
    omc2=om*om*epson0*mu0 ! Use the same eps0/mu0 as conductivity and source work.
    capacity=90*nr*nz
    if(size(A_helicon.row)<capacity)then
        deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
        allocate(A_helicon.row(capacity),A_helicon.col(capacity),A_helicon.val(capacity))
    endif
    A_helicon.n=3*nr*nz;A_helicon.nzmax=0
    A_helicon.row=0;A_helicon.col=0;A_helicon.val=(0d0,0d0)
    call Find_Region(nr,nz,n_vac,nr_vac,nr_met,nz_vac,FindRegion)
    open(unit=545,file=trim(outputDir)//'Region.txt',status='replace')
    do ir_local=1,nr
        do iz_local=1,nz
            write(545,'(3i5)')ir_local,iz_local,FindRegion(ir_local,iz_local)
            node_index=nz*(ir_local-1)+iz_local
            do component=1,3
                row_index=3*node_index-3+component
                if(rf_e_free(ir_local,iz_local,component))then
                    call setTriplet(row_index,row_index,dcmplx(-omc2,0d0),A_helicon)
                else
                    call setTriplet(row_index,row_index,(1d0,0d0),A_helicon)
                    eq_b(row_index)=(0d0,0d0)
                endif
            enddo
        enddo
    enddo
    close(545)

    ! Exactly W_E^-1 C^H W_B C. Fixed PEC dofs are eliminated in both rows
    ! and columns, leaving a real volume-self-adjoint vacuum operator.
    do ir_local=1,nr
        do iz_local=1,nz-1
            node_index=nz*(ir_local-1)+iz_local
            wb=rf_e_mass(ir_local,iz_local,3)
            curl_columns(1:2)=(/3*node_index-1,3*(node_index+1)-1/)
            curl_values(1:2)=(/dcmplx(1d0/dz,0d0),dcmplx(-1d0/dz,0d0)/)
            call add_curl(2,wb)
        enddo
    enddo
    do ir_local=1,nr-1
        rhalf=r(ir_local)+dr/2d0
        do iz_local=1,nz-1
            node_index=nz*(ir_local-1)+iz_local
            curl_columns=(/3*node_index-2,3*(node_index+1)-2, &
                3*node_index,3*(node_index+nz)/)
            curl_values=(/dcmplx(-1d0/dz,0d0),dcmplx(1d0/dz,0d0), &
                dcmplx(1d0/dr,0d0),dcmplx(-1d0/dr,0d0)/)
            call add_curl(4,rhalf*dr*dz)
        enddo
        do iz_local=1,nz
            node_index=nz*(ir_local-1)+iz_local
            wb=rf_e_mass(ir_local,iz_local,1)
            curl_columns(1:2)=(/3*node_index-1,3*(node_index+nz)-1/)
            curl_values(1:2)=(/dcmplx(-r(ir_local)/(dr*rhalf),0d0), &
                dcmplx(r(ir_local+1)/(dr*rhalf),0d0)/)
            call add_curl(2,wb)
        enddo
    enddo

    ! Complete species tensor, physical plasma volume, and the same P used
    ! by J.E and by E+ extraction/injection. No manufactured normal-free medium.
    do ir_local=1,nrp
        do iz_local=1,nz
            wp=plasma_node_rz_weight(ir_local,iz_local)
            if(wp<=0d0)cycle
            do component=1,3
                call rf_plasma_stencil(ir_local,iz_local,component,p_count(component), &
                    p_cols(:,component),p_weights(:,component))
            enddo
            do a=1,3
                do b=1,3
                    if(abs(si(ir_local,iz_local,a,b))==0d0)cycle
                    do k=1,p_count(a)
                        row_index=p_cols(k,a)
                        if(.not.rf_row_free(row_index))cycle
                        do l=1,p_count(b)
                            if(.not.rf_row_free(p_cols(l,b)))cycle
                            coefficient=-i*om*mu0*wp/rf_row_mass(row_index) &
                                *dconjg(p_weights(k,a))*si(ir_local,iz_local,a,b)*p_weights(l,b)
                            call setTriplet(row_index,p_cols(l,b),coefficient,A_helicon)
                        enddo
                    enddo
                enddo
            enddo
        enddo
    enddo
    call findnzmax(A_helicon)
contains
    subroutine add_curl(ncols,magnetic_mass)
        integer, intent(in) :: ncols
        real*8, intent(in) :: magnetic_mass
        integer :: u,v,rr
        do u=1,ncols
            rr=curl_columns(u)
            if(.not.rf_row_free(rr))cycle
            do v=1,ncols
                if(.not.rf_row_free(curl_columns(v)))cycle
                call setTriplet(rr,curl_columns(v),magnetic_mass/rf_row_mass(rr) &
                    *dconjg(curl_values(u))*curl_values(v),A_helicon)
            enddo
        enddo
    end subroutine
end subroutine

subroutine rf_interpolate_plasma_field
    use the_whole_varibles
    implicit none
    integer :: ir_local,iz_local,component,ncols,columns(2),k
    complex*16 :: weights(2)
    do ir_local=1,nrp
        do iz_local=1,nz
            do component=1,3
                call rf_plasma_stencil(ir_local,iz_local,component,ncols,columns,weights)
                e_int(ir_local,iz_local,component)=(0d0,0d0)
                do k=1,ncols
                    e_int(ir_local,iz_local,component)=e_int(ir_local,iz_local,component) &
                        +weights(k)*eq_xlast(m,columns(k))
                enddo
            enddo
        enddo
    enddo
end subroutine

subroutine rf_record_conservative_balance
    use the_whole_varibles
    implicit none
    integer :: ir_local,iz_local,component,node_index,unit_id,k
    real*8 :: psource,pwall,weight,scale,closure
    character*32 :: mode_text
    scale=i_now*i_now
    psource=0d0;pwall=0d0
    do ir_local=1,nr
        do iz_local=1,nz
            node_index=nz*(ir_local-1)+iz_local
            do component=1,3
                weight=rf_e_mass(ir_local,iz_local,component)
                psource=psource-pi*weight*real(dconjg(ja_m_nor(ir_local,iz_local,component)) &
                    *eq_xlast(m,3*node_index-3+component),8)
            enddo
        enddo
    enddo
    do iz_local=1,nz
        pwall=pwall+real(power_depo_species_m(nrp,iz_local,1,m),8) &
            *plasma_node_rz_weight(nrp,iz_local)
    enddo
    closure=psource-sum(ptotal_species)
    mode_text=rf_solve_file_label(m)
    open(newunit=unit_id,file=trim(outputDir)//'rf_conservative_balance_m'//trim(mode_text)//'.dat',status='replace')
    write(unit_id,'(a,es25.16e3)')'current_peak_A=',i_now
    write(unit_id,'(a,es25.16e3)')'source_work_W=',psource*scale
    write(unit_id,'(a,es25.16e3)')'ion_work_W=',ptotal_species(1)*scale
    write(unit_id,'(a,es25.16e3)')'electron_work_W=',ptotal_species(2)*scale
    write(unit_id,'(a,es25.16e3)')'wall_ion_work_W=',pwall*scale
    write(unit_id,'(a,es25.16e3)')'power_closure_W=',closure*scale
    write(unit_id,'(a,es25.16e3)')'relative_power_closure=',abs(closure)/max(abs(psource),tiny(1d0))
    close(unit_id)
    open(newunit=unit_id,file=trim(outputDir)//'Erf_staggered_m_'//trim(mode_text)//'.dat',status='replace')
    do component=1,3
        do k=1,2
            do iz_local=1,nz
                if(k==1)then
                    write(unit_id,'(*(es25.16e3,1x))')real(e_m(:,iz_local,component)*i_now,8)
                else
                    write(unit_id,'(*(es25.16e3,1x))')aimag(e_m(:,iz_local,component)*i_now)
                endif
            enddo
        enddo
    enddo
    close(unit_id)
    write(*,'(a,3es14.6)')'RF_CONSERVATIVE source, species, relative balance: ', &
        psource*scale,sum(ptotal_species)*scale,abs(closure)/max(abs(psource),tiny(1d0))
end subroutine

subroutine rf_fd_stencil(ir0,iz0,component,orientation,nc,columns,weights)
    use the_whole_varibles,only: nrp,nz,rf_row_free,dr,r
    implicit none
    integer,intent(in) :: ir0,iz0,component,orientation
    integer,intent(out) :: nc,columns(3)
    real*8,intent(out) :: weights(3)
    integer :: indices(3),last,target,a,b,row
    logical :: conservative_end
    real*8 :: end_weights(3),curvature
    real*8 :: offsets(3),coefficient
    columns=0;weights=0d0;nc=0
    if(component==2)then
        row=3*((ir0-1)*nz+iz0)-1
        if(rf_row_free(row))then
            nc=1;columns(1)=row;weights(1)=1d0
        endif
        return
    endif
    if(component==1.and.ir0==1)return ! Physical m=0 Er on the axis is zero.
    if(component==1)then
        target=ir0;last=nrp-1
    else
        target=iz0;last=nz-1
    endif
    if(orientation==1)then
        indices=(/target-1,target,target+1/)
    else
        indices=(/target,target-1,target-2/)
    endif
    ! One-sided quadratic FD traces at the physical domain ends. A radial
    ! plasma trace never contains an electric sample on the vacuum side.
    if(minval(indices)<1)indices=(/1,2,3/)
    if(maxval(indices)>last)indices=(/last,last-1,last-2/)
    ! End closure must preserve constant normal response under the SAME
    ! weighted adjoint used in Ampere. Quadratic endpoint extrapolation alone
    ! fails that condition and creates a shrinking but finite-amplitude layer.
    ! The trace is second-order; the adjacent row is a first-order SBP closure.
    ! Cylindrical correction follows from the exact annulus and edge volumes.
    conservative_end=.false.;curvature=0d0
    if(target==last+1.or.(component==3.and.target==1))then
        conservative_end=.true.;end_weights=(/1.5d0,-0.5d0,0d0/)
    elseif(target==last.or.(component==3.and.target==2))then
        conservative_end=.true.
        if(component==1)curvature=dr/(8d0*r(ir0))
        end_weights=(/5d0/16d0-curvature,12d0/16d0+curvature,-1d0/16d0/)
    endif
    offsets=dble(indices-target)+0.5d0
    do a=1,3
        coefficient=1d0
        do b=1,3
            if(a/=b)coefficient=coefficient*(-offsets(b))/(offsets(a)-offsets(b))
        enddo
        if(conservative_end)coefficient=end_weights(a)
        if(coefficient==0d0)cycle
        if(component==1)then
            row=3*((indices(a)-1)*nz+iz0)-2
        else
            row=3*((ir0-1)*nz+indices(a))
        endif
        if(.not.rf_row_free(row))cycle
        nc=nc+1;columns(nc)=row;weights(nc)=coefficient
    enddo
end subroutine

subroutine rf_fd_prepare
    use rf_fd_state
    use the_whole_varibles,only: nrp,nz,b0_DC,si_species,plasma_node_rz_weight,t_depo,vl_closure_prev, &
        ni_in_FDFD,qi,mi,epson0,om,q_mass_i,qe_abs,i,TminLim
    implicit none
    integer :: ir0,iz0,q,branch,sr,sz,component,nc,columns(3),a,slot
    real*8 :: weights(3),tp
    complex*16 :: polarization(3)
    fd_nr=nrp;fd_nz=nz;fd_nq=fd_nr*fd_nz
    allocate(fd_mass(fd_nq),fd_br(fd_nq),fd_bz(fd_nq),fd_babs(fd_nq),fd_anis(fd_nq),fd_flow(fd_nq), &
        fd_vth(fd_nq),fd_scale(fd_nq),fd_c0(fd_nq),fd_chi(fd_nq),fd_sumw(fd_nq,4))
    allocate(fd_ncols(4,fd_nq),fd_cols(7,4,fd_nq),fd_shape(3,7,4,fd_nq), &
        fd_projection(7,4,fd_nq),fd_sigma(3,3,2,fd_nq))
    fd_ncols=0;fd_cols=0;fd_shape=0d0;fd_projection=0d0;fd_sumw=0d0
    allocate(fd_component_power(fd_nq,3));fd_component_power=0d0
    do ir0=1,fd_nr
        do iz0=1,fd_nz
            q=(ir0-1)*fd_nz+iz0
            fd_mass(q)=plasma_node_rz_weight(ir0,iz0)
            fd_babs(q)=b0_DC(ir0,iz0,4);fd_br(q)=b0_DC(ir0,iz0,1)/fd_babs(q);fd_bz(q)=b0_DC(ir0,iz0,3)/fd_babs(q)
            fd_sigma(:,:,1,q)=si_species(ir0,iz0,1,:,:);fd_sigma(:,:,2,q)=si_species(ir0,iz0,2,:,:)
            fd_chi(q)=(i*fd_sigma(2,2,1,q)+fd_bz(q)*fd_sigma(1,2,1,q)-fd_br(q)*fd_sigma(3,2,1,q))/(epson0*om)
            tp=max(t_depo(ir0,iz0,1),TminLim)
            fd_anis(q)=max(t_depo(ir0,iz0,2),TminLim)/tp;fd_flow(q)=vl_closure_prev(ir0,iz0)
            fd_vth(q)=sqrt(2d0*qe_abs*tp/mi);fd_scale(q)=qi**2*ni_in_FDFD(ir0,iz0)/(epson0*mi*om**2)
            fd_c0(q)=fd_anis(q)+(1d0-fd_anis(q))*q_mass_i*fd_babs(q)/om
            polarization=(/dcmplx(fd_bz(q),0d0),i,dcmplx(-fd_br(q),0d0)/)/sqrt(2d0)
            do branch=1,4
                sr=1-2*mod(branch-1,2);sz=1-2*((branch-1)/2)
                slot=0
                do component=1,3
                    call rf_fd_stencil(ir0,iz0,component,merge(sr,sz,component==1),nc,columns,weights)
                    do a=1,nc
                        slot=slot+1;fd_cols(slot,branch,q)=columns(a)
                        fd_shape(component,slot,branch,q)=weights(a)
                        fd_projection(slot,branch,q)=polarization(component)*weights(a)
                    enddo
                enddo
                fd_ncols(branch,q)=slot
            enddo
        enddo
    enddo
end subroutine

subroutine rf_fd_project(field,eplus,branch)
    use rf_fd_state
    implicit none
    integer,intent(in) :: branch
    complex*16,intent(in) :: field(*)
    complex*16,intent(out) :: eplus(fd_nq)
    integer :: q,a
    eplus=0d0
    do q=1,fd_nq
        do a=1,fd_ncols(branch,q)
            eplus(q)=eplus(q)+fd_projection(a,branch,q)*field(fd_cols(a,branch,q))
        enddo
    enddo
end subroutine

subroutine rf_fd_inject(current,response,branch)
    use rf_fd_state
    use the_whole_varibles,only:nr,nz,rf_row_mass
    implicit none
    integer,intent(in) :: branch
    complex*16,intent(in) :: current(fd_nq)
    complex*16,intent(out) :: response(3*nr*nz)
    integer :: q,a,row
    response=0d0
    do q=1,fd_nq
        do a=1,fd_ncols(branch,q)
            row=fd_cols(a,branch,q)
            response(row)=response(row)+0.25d0*fd_mass(q)/rf_row_mass(row)*conjg(fd_projection(a,branch,q))*current(q)
        enddo
    enddo
end subroutine

subroutine rf_fd_assemble(warm,preconditioning)
    use the_whole_varibles
    use rf_fd_state
    implicit none
    logical,intent(in) :: warm,preconditioning
    complex*16 :: tensor(3,3),uplus(3),delta_sigma
    integer :: q,branch,aa,bb
    integer :: ir_local,iz_local,node_index,component,row_index,capacity
    integer :: p_count(3),p_cols(2,3),a,b,k,l
    integer :: curl_columns(4)
    complex*16 :: p_weights(2,3),curl_values(4),coefficient
    real*8 :: wb,wp,rhalf,wr,wz

    if(m/=0.or.iswitch_wall_expansion/=0.or.quanboOpenBoundary/=0.or. &
        iswitch_baffle/=0.or.switch_z_boundary/=1.or.iswitch_antenna_type/=0.or. &
        rs/=0d0.or.nrp<4.or.nrp>nr-2.or.nz<4)then
        write(*,*) 'FATAL: conservative RF interface scope is m=0 straight cylinder, PEC, loop source.'
        error stop 211
    endif
    omc2=om*om*epson0*mu0 ! Use the same eps0/mu0 as conductivity and source work.
    capacity=480*nr*nz
    if(size(A_helicon.row)<capacity)then
        deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
        allocate(A_helicon.row(capacity),A_helicon.col(capacity),A_helicon.val(capacity))
    endif
    A_helicon.n=3*nr*nz;A_helicon.nzmax=0
    A_helicon.row=0;A_helicon.col=0;A_helicon.val=(0d0,0d0)
    call Find_Region(nr,nz,n_vac,nr_vac,nr_met,nz_vac,FindRegion)
    open(unit=545,file=trim(outputDir)//'Region.txt',status='replace')
    do ir_local=1,nr
        do iz_local=1,nz
            write(545,'(3i5)')ir_local,iz_local,FindRegion(ir_local,iz_local)
            node_index=nz*(ir_local-1)+iz_local
            do component=1,3
                row_index=3*node_index-3+component
                if(rf_e_free(ir_local,iz_local,component))then
                    call setTriplet(row_index,row_index,dcmplx(-omc2,0d0),A_helicon)
                else
                    call setTriplet(row_index,row_index,(1d0,0d0),A_helicon)
                    eq_b(row_index)=(0d0,0d0)
                endif
            enddo
        enddo
    enddo
    close(545)

    ! Exactly W_E^-1 C^H W_B C. Fixed PEC dofs are eliminated in both rows
    ! and columns, leaving a real volume-self-adjoint vacuum operator.
    do ir_local=1,nr
        do iz_local=1,nz-1
            node_index=nz*(ir_local-1)+iz_local
            wb=rf_e_mass(ir_local,iz_local,3)
            curl_columns(1:2)=(/3*node_index-1,3*(node_index+1)-1/)
            curl_values(1:2)=(/dcmplx(1d0/dz,0d0),dcmplx(-1d0/dz,0d0)/)
            call add_curl(2,wb)
        enddo
    enddo
    do ir_local=1,nr-1
        rhalf=r(ir_local)+dr/2d0
        do iz_local=1,nz-1
            node_index=nz*(ir_local-1)+iz_local
            curl_columns=(/3*node_index-2,3*(node_index+1)-2, &
                3*node_index,3*(node_index+nz)/)
            curl_values=(/dcmplx(-1d0/dz,0d0),dcmplx(1d0/dz,0d0), &
                dcmplx(1d0/dr,0d0),dcmplx(-1d0/dr,0d0)/)
            call add_curl(4,rhalf*dr*dz)
        enddo
        do iz_local=1,nz
            node_index=nz*(ir_local-1)+iz_local
            wb=rf_e_mass(ir_local,iz_local,1)
            curl_columns(1:2)=(/3*node_index-1,3*(node_index+nz)-1/)
            curl_values(1:2)=(/dcmplx(-r(ir_local)/(dr*rhalf),0d0), &
                dcmplx(r(ir_local+1)/(dr*rhalf),0d0)/)
            call add_curl(2,wb)
        enddo
    enddo

    ! Three-point finite-difference sampling; average complete response
    ! operators, never average the four input fields before the response.
    do q=1,fd_nq
        ir_local=(q-1)/nz+1;iz_local=mod(q-1,nz)+1
        wp=fd_mass(q)
        if(preconditioning.and.warm)then
            call quanbo_conservative_schur_tensor(ir_local,iz_local,tensor)
        else
            tensor=fd_sigma(:,:,1,q)+fd_sigma(:,:,2,q)
            if(warm)then
                uplus=(/dcmplx(fd_bz(q),0d0),-i,dcmplx(-fd_br(q),0d0)/)/sqrt(2d0)
                delta_sigma=-i*epson0*om*(fd_scale(q)*(fd_anis(q)-1d0)-fd_chi(q))
                do a=1,3
                    do b=1,3
                        tensor(a,b)=tensor(a,b)+delta_sigma*uplus(a)*conjg(uplus(b))
                    enddo
                enddo
            endif
        endif
        do branch=1,4
            do aa=1,fd_ncols(branch,q)
                row_index=fd_cols(aa,branch,q)
                do bb=1,fd_ncols(branch,q)
                    coefficient=-i*om*mu0*0.25d0*wp/rf_row_mass(row_index)* &
                        sum(conjg(fd_shape(:,aa,branch,q))*matmul(tensor,fd_shape(:,bb,branch,q)))
                    call setTriplet(row_index,fd_cols(bb,branch,q),coefficient,A_helicon)
                enddo
            enddo
        enddo
    enddo
    call findnzmax(A_helicon)
contains
    subroutine add_curl(ncols,magnetic_mass)
        integer, intent(in) :: ncols
        real*8, intent(in) :: magnetic_mass
        integer :: u,v,rr
        do u=1,ncols
            rr=curl_columns(u)
            if(.not.rf_row_free(rr))cycle
            do v=1,ncols
                if(.not.rf_row_free(curl_columns(v)))cycle
                call setTriplet(rr,curl_columns(v),magnetic_mass/rf_row_mass(rr) &
                    *dconjg(curl_values(u))*curl_values(v),A_helicon)
            enddo
        enddo
    end subroutine
end subroutine


subroutine rf_fd_to_csr(coo,csr)
    use types
    implicit none
    type(sparse_complex),intent(inout) :: coo
    type(sparse_complex),intent(out) :: csr
    csr%n=coo%n;csr%nzmax=coo%nzmax
    allocate(csr%row(csr%n+1),csr%col(csr%nzmax),csr%val(csr%nzmax))
    call coo_to_csr(coo,csr)
end subroutine rf_fd_to_csr

subroutine rf_fd_csr_matvec(csr,x,y)
    use types
    implicit none
    type(sparse_complex),intent(in) :: csr
    complex*16,intent(in) :: x(csr%n)
    complex*16,intent(out) :: y(csr%n)
    integer :: row,k
    do row=1,csr%n
        y(row)=(0d0,0d0)
        do k=csr%row(row),csr%row(row+1)-1
            y(row)=y(row)+csr%val(k)*x(csr%col(k))
        enddo
    enddo
end subroutine rf_fd_csr_matvec

subroutine rf_fd_d_stencil(ir0,iz0,orientation,nc,columns,values)
    use rf_fd_state
    use the_whole_varibles,only:dr,dz
    implicit none
    integer,intent(in) :: ir0,iz0,orientation
    integer,intent(out) :: nc,columns(3)
    real*8,intent(out) :: values(3)
    integer :: q,neighbor
    real*8 :: coefficient,center
    q=(ir0-1)*fd_nz+iz0;nc=0;columns=0;values=0d0;center=0d0
    neighbor=ir0+orientation
    if(neighbor>=1.and.neighbor<=fd_nr)then
        coefficient=orientation*fd_br(q)/dr;nc=nc+1
        columns(nc)=(neighbor-1)*fd_nz+iz0;values(nc)=coefficient;center=center-coefficient
    endif
    neighbor=iz0+orientation
    if(neighbor>=1.and.neighbor<=fd_nz)then
        coefficient=orientation*fd_bz(q)/dz;nc=nc+1
        columns(nc)=(ir0-1)*fd_nz+neighbor;values(nc)=coefficient;center=center-coefficient
    endif
    nc=nc+1;columns(nc)=q;values(nc)=center
end subroutine

subroutine rf_fd_parallel_operators(kmat,lmat)
    use types
    use rf_fd_state
    implicit none
    type(sparse_complex),intent(out) :: kmat,lmat
    type(sparse_complex) :: kcoo,lcoo
    integer :: ir0,iz0,q,orientation,nc,columns(3),a,b
    real*8 :: values(3),ratio
    kcoo%n=fd_nq;kcoo%nzmax=0;lcoo%n=fd_nq;lcoo%nzmax=0
    allocate(kcoo%row(8*fd_nq),kcoo%col(8*fd_nq),kcoo%val(8*fd_nq))
    allocate(lcoo%row(20*fd_nq),lcoo%col(20*fd_nq),lcoo%val(20*fd_nq))
    kcoo%row=0;kcoo%col=0;kcoo%val=0d0;lcoo%row=0;lcoo%col=0;lcoo%val=0d0
    ! Same native forward/backward FD bulk closure as the previous paper
    ! auxiliary operator. The m=0 axis value is explicitly Dirichlet zero.
    do ir0=2,fd_nr
        do iz0=1,fd_nz
            q=(ir0-1)*fd_nz+iz0
            do orientation=-1,1,2
                call rf_fd_d_stencil(ir0,iz0,orientation,nc,columns,values)
                do a=1,nc
                    if(columns(a)<=fd_nz)cycle
                    if(orientation==1)then
                        call setTriplet(q,columns(a),dcmplx(0d0,-0.5d0*values(a)),kcoo)
                        call setTriplet(columns(a),q,dcmplx(0d0,0.5d0*values(a)*fd_mass(q)/fd_mass(columns(a))),kcoo)
                    endif
                    do b=1,nc
                        if(columns(b)<=fd_nz)cycle
                        ratio=fd_mass(q)/fd_mass(columns(a))
                        call setTriplet(columns(a),columns(b),dcmplx(0.5d0*ratio*values(a)*values(b),0d0),lcoo)
                    enddo
                enddo
            enddo
        enddo
    enddo
    call findnzmax(kcoo);call findnzmax(lcoo)
    call rf_fd_to_csr(kcoo,kmat);call rf_fd_to_csr(lcoo,lmat)
    deallocate(kcoo%row,kcoo%col,kcoo%val,lcoo%row,lcoo%col,lcoo%val)
end subroutine

subroutine rf_fd_auxiliary_matrix(jpole,kmat,lmat,coo)
    use types
    use rf_fd_state
    use the_whole_varibles,only: quanbo_paper_helmholtz_count,quanbo_fit_pole,quanbo_paper_alpha,quanbo_paper_beta,om,q_mass_i
    implicit none
    integer,intent(in) :: jpole
    type(sparse_complex),intent(in) :: kmat,lmat
    type(sparse_complex),intent(out) :: coo
    integer :: nh,q,entry,h,phiq,capacity
    complex*16 :: pole
    nh=quanbo_paper_helmholtz_count;pole=quanbo_fit_pole(jpole)
    coo%n=(1+nh)*fd_nq;coo%nzmax=0
    capacity=fd_nq*(1+3*nh)+kmat%nzmax+nh*lmat%nzmax
    allocate(coo%row(capacity),coo%col(capacity),coo%val(capacity));coo%row=0;coo%col=0;coo%val=0d0
    do q=1,fd_nq
        if(q<=fd_nz)then
            call setTriplet(q,q,(1d0,0d0),coo)
            do h=1,nh
                call setTriplet(h*fd_nq+q,h*fd_nq+q,(1d0,0d0),coo)
            enddo
            cycle
        endif
        call setTriplet(q,q,dcmplx(1d0-q_mass_i*fd_babs(q)/om,0d0)-pole*fd_vth(q)/om*sum(quanbo_paper_alpha),coo)
        do entry=kmat%row(q),kmat%row(q+1)-1
            call setTriplet(q,kmat%col(entry),-fd_flow(q)/om*kmat%val(entry),coo)
        enddo
        do h=1,nh
            phiq=h*fd_nq+q
            call setTriplet(q,phiq,pole*fd_vth(q)/om*quanbo_paper_alpha(h)*quanbo_paper_beta(h)**2,coo)
            call setTriplet(phiq,q,(-1d0,0d0),coo)
            call setTriplet(phiq,phiq,dcmplx(quanbo_paper_beta(h)**2,0d0),coo)
            do entry=lmat%row(q),lmat%row(q+1)-1
                call setTriplet(phiq,h*fd_nq+lmat%col(entry),lmat%val(entry),coo)
            enddo
        enddo
    enddo
    call findnzmax(coo)
end subroutine

subroutine rf_fd_factorize(factor,coo,label,out_of_core)
    use types
    use rf_fd_state
    use the_whole_varibles, only: outputDir
    use omp_lib
    use hypic_platform, only: setenvqq
    implicit none
    type(fd_factor),intent(inout) :: factor
    type(sparse_complex),intent(inout) :: coo
    character*(*),intent(in) :: label
    logical,intent(in) :: out_of_core
    integer :: phase,err
    logical :: env_status
    call rf_fd_to_csr(coo,factor%a)
    allocate(factor%perm(factor%a%n),factor%rhs(factor%a%n),factor%sol(factor%a%n))
    factor%perm=0;factor%rhs=0d0;factor%sol=0d0;factor%pt=0_8
    call pardisoinit(factor%pt,13,factor%iparm)
    factor%iparm(3)=omp_get_max_threads();factor%iparm(8)=2
    if(out_of_core)then
        factor%iparm(60)=2
        env_status=setenvqq('MKL_PARDISO_OOC_FILE_NAME='//trim(outputDir)//'fd_factor_'//trim(label))
        if(.not.env_status)error stop 'Cannot set unique PARDISO factor file prefix'
    endif
    phase=11
    call pardiso(factor%pt,1,1,13,phase,factor%a%n,factor%a%val,factor%a%row,factor%a%col, &
        factor%perm,1,factor%iparm,0,factor%rhs,factor%sol,err)
    if(err/=0)then
        write(*,*)'FD PARDISO analysis failed: ',label,err
        error stop 231
    endif
    write(*,'(a,a,a,3i12)')'FD factor ',label,' analysis memory kB (symbolic, permanent, OOC extra): ', &
        factor%iparm(15),factor%iparm(16),factor%iparm(63)
    flush(6)
    phase=22
    call pardiso(factor%pt,1,1,13,phase,factor%a%n,factor%a%val,factor%a%row,factor%a%col, &
        factor%perm,1,factor%iparm,0,factor%rhs,factor%sol,err)
    if(err/=0)then
        write(*,*)'FD PARDISO factorization failed: ',label,err
        error stop 232
    endif
    factor%ready=.true.
    write(*,'(a,a)')'FD factor complete: ',label
    flush(6)
end subroutine rf_fd_factorize

subroutine rf_fd_factor_solve(factor,rhs,solution)
    use rf_fd_state
    implicit none
    type(fd_factor),intent(inout) :: factor
    complex*16,intent(in) :: rhs(factor%a%n)
    complex*16,intent(out) :: solution(factor%a%n)
    integer :: err
    factor%rhs=rhs
    call pardiso(factor%pt,1,1,13,33,factor%a%n,factor%a%val,factor%a%row,factor%a%col, &
        factor%perm,1,factor%iparm,0,factor%rhs,factor%sol,err)
    if(err/=0)error stop 'FD PARDISO backsolve failed'
    solution=factor%sol
end subroutine rf_fd_factor_solve

subroutine rf_fd_factor_release(factor)
    use rf_fd_state
    implicit none
    type(fd_factor),intent(inout) :: factor
    integer :: err
    if(.not.factor%ready)return
    call pardiso(factor%pt,1,1,13,-1,factor%a%n,factor%a%val,factor%a%row,factor%a%col, &
        factor%perm,1,factor%iparm,0,factor%rhs,factor%sol,err)
    if(err/=0)error stop 'FD PARDISO release failed'
    deallocate(factor%a%row,factor%a%col,factor%a%val,factor%perm,factor%rhs,factor%sol)
    factor%ready=.false.
end subroutine rf_fd_factor_release

subroutine rf_fd_solve(warm,solution)
    use types
    use rf_fd_state
    use the_whole_varibles,only: nr,nz,A_helicon,eq_b,omc2,om,quanbo_fit_state_count,quanbo_fit_residue, &
        quanboGmresRestart,quanboGmresMaxIterations,quanboGmresTolerance,quanbo_linear_iterations, &
        quanbo_preconditioned_residual,fdfd_relative_residual_max,outputDir
    implicit none
    logical,intent(in) :: warm
    complex*16,intent(out) :: solution(3*nr*nz)
    type(sparse_complex) :: field,kmat,lmat,coo
    type(fd_factor) :: field_factor
    type(fd_factor),allocatable :: aux_factor(:)
    complex*16,allocatable :: basis(:,:),hessenberg(:,:),hcopy(:,:),least_rhs(:),lapack_work(:)
    complex*16,allocatable :: residual(:),field_work(:),field_pre(:),combination(:),eplus(:), &
        auxiliary_rhs(:),auxiliary_solution(:),ksum(:),injection(:),auxiliary_residual(:)
    real*8 :: beta,rhs_norm,actual,full_actual,aux_error_squared,basis_norm,estimate
    integer :: n,restart,iterations,jp,k,project,used,info,limit,lwork,unit_id,branch
    complex*16 :: projection
    character*16 :: label
    n=3*nr*nz;restart=quanboGmresRestart;lwork=max(1,4*(restart+1)**2)
    call rf_fd_to_csr(A_helicon,field)
    call rf_fd_assemble(warm,.true.)
    call rf_fd_factorize(field_factor,A_helicon,'field',.false.)
    if(.not.warm)then
        call rf_fd_factor_solve(field_factor,eq_b,solution)
        allocate(field_work(n));call rf_fd_csr_matvec(field,solution,field_work)
        actual=sqrt(sum(abs(field_work-eq_b)**2)/max(sum(abs(eq_b)**2),tiny(1d0)))
        fdfd_relative_residual_max=max(fdfd_relative_residual_max,actual)
        if(actual>quanboGmresTolerance)error stop 'FD cold residual gate failed'
        open(newunit=unit_id,file=trim(outputDir)//'rf_fd_solver.dat',status='replace')
        write(unit_id,'(a,i0)')'iterations=',0
        write(unit_id,'(a,es25.16)')'full_relative_residual=',actual
        close(unit_id)
        call rf_fd_factor_release(field_factor)
        deallocate(field_work,field%row,field%col,field%val)
        return
    endif
    call rf_fd_parallel_operators(kmat,lmat)
    allocate(aux_factor(quanbo_fit_state_count))
    do jp=1,quanbo_fit_state_count
        call rf_fd_auxiliary_matrix(jp,kmat,lmat,coo)
        write(label,'(a,i2.2)')'pole_',jp
        call rf_fd_factorize(aux_factor(jp),coo,label,.false.)
        deallocate(coo%row,coo%col,coo%val)
    enddo
    allocate(basis(n,restart+1),hessenberg(restart+1,restart),hcopy(restart+1,restart),least_rhs(restart+1),lapack_work(lwork))
    allocate(residual(n),field_work(n),field_pre(n),combination(n),injection(n),eplus(fd_nq),ksum(fd_nq))
    allocate(auxiliary_rhs(aux_factor(1)%a%n),auxiliary_solution(aux_factor(1)%a%n),auxiliary_residual(aux_factor(1)%a%n))
    rhs_norm=sqrt(sum(abs(eq_b)**2));solution=0d0;iterations=0;actual=1d0;estimate=1d0
    if(rhs_norm<=tiny(1d0))then
        actual=0d0
    else
        do while(iterations<quanboGmresMaxIterations.and.actual>quanboGmresTolerance)
            call schur_apply(solution,field_work)
            residual=eq_b-field_work;beta=sqrt(sum(abs(residual)**2));actual=beta/rhs_norm
            if(actual<=quanboGmresTolerance)exit
            basis=0d0;hessenberg=0d0;basis(:,1)=residual/beta
            limit=min(restart,quanboGmresMaxIterations-iterations);used=0
            do k=1,limit
                call rf_fd_factor_solve(field_factor,basis(:,k),field_pre)
                call schur_apply(field_pre,field_work)
                do project=1,k
                    projection=sum(conjg(basis(:,project))*field_work)
                    hessenberg(project,k)=projection;field_work=field_work-projection*basis(:,project)
                enddo
                do project=1,k
                    projection=sum(conjg(basis(:,project))*field_work)
                    hessenberg(project,k)=hessenberg(project,k)+projection
                    field_work=field_work-projection*basis(:,project)
                enddo
                basis_norm=sqrt(sum(abs(field_work)**2));hessenberg(k+1,k)=basis_norm
                used=k;iterations=iterations+1
                if(basis_norm<=100d0*epsilon(1d0))exit
                basis(:,k+1)=field_work/basis_norm
            enddo
            hcopy=hessenberg;least_rhs=0d0;least_rhs(1)=beta
            call zgels('N',used+1,used,1,hcopy,restart+1,least_rhs,restart+1,lapack_work,lwork,info)
            if(info/=0)error stop 'FD GMRES least-squares solve failed'
            estimate=abs(least_rhs(used+1))/rhs_norm
            combination=matmul(basis(:,:used),least_rhs(:used))
            call rf_fd_factor_solve(field_factor,combination,field_pre)
            solution=solution+field_pre
            call schur_apply(solution,field_work)
            actual=sqrt(sum(abs(field_work-eq_b)**2))/rhs_norm
            write(*,'(a,i0,2(a,es17.9))')'FD_GMRES iterations=',iterations, &
                ', actual residual=',actual,', inner estimate=',estimate
            flush(6)
            call rf_fd_checkpoint(warm,solution,iterations,actual)
            if(used==0)exit
        enddo
    endif
    ! Verify the ORIGINAL coupled field/auxiliary equations after backsolves;
    ! a Schur estimate alone never accepts a result.
    aux_error_squared=0d0;call rf_fd_csr_matvec(field,solution,field_work)
    do branch=1,4
        call rf_fd_project(solution,eplus,branch)
        auxiliary_rhs=0d0;auxiliary_rhs(:fd_nq)=eplus;fd_sumw(:,branch)=0d0
        do jp=1,quanbo_fit_state_count
            call rf_fd_factor_solve(aux_factor(jp),auxiliary_rhs,auxiliary_solution)
            call rf_fd_csr_matvec(aux_factor(jp)%a,auxiliary_solution,auxiliary_residual)
            aux_error_squared=aux_error_squared+sum(abs(auxiliary_residual-auxiliary_rhs)**2)
            fd_sumw(:,branch)=fd_sumw(:,branch)+quanbo_fit_residue(jp)*auxiliary_solution(:fd_nq)
        enddo
        call rf_fd_csr_matvec(kmat,fd_sumw(:,branch),ksum)
        call rf_fd_inject(fd_scale*(fd_c0*fd_sumw(:,branch)-fd_anis*fd_flow/om*ksum),injection,branch)
        field_work=field_work-omc2*injection
    enddo
    full_actual=sqrt((sum(abs(field_work-eq_b)**2)+aux_error_squared)/max(rhs_norm**2,tiny(1d0)))
    write(*,'(a,i0,2(a,es25.16))')'FD_FULL_RESIDUAL iterations=',iterations, &
        ', residual=',full_actual,', auxiliary squared norm=',aux_error_squared
    open(newunit=unit_id,file=trim(outputDir)//'rf_fd_solver.dat',status='replace')
    write(unit_id,'(a,i0)')'iterations=',iterations
    write(unit_id,'(a,es25.16)')'full_relative_residual=',full_actual
    write(unit_id,'(a,es25.16)')'Schur_relative_residual=',actual
    write(unit_id,'(a,es25.16)')'auxiliary_residual_squared=',aux_error_squared
    close(unit_id)
    if(full_actual>quanboGmresTolerance)error stop 'FD full augmented residual gate failed'
    quanbo_linear_iterations=iterations;quanbo_preconditioned_residual=estimate
    fdfd_relative_residual_max=max(fdfd_relative_residual_max,full_actual)
    call rf_fd_factor_release(field_factor)
    do jp=1,quanbo_fit_state_count
        call rf_fd_factor_release(aux_factor(jp))
    enddo
    deallocate(aux_factor,field%row,field%col,field%val,kmat%row,kmat%col,kmat%val,lmat%row,lmat%col,lmat%val)
    deallocate(basis,hessenberg,hcopy,least_rhs,lapack_work,residual,field_work,field_pre,combination,injection,eplus,ksum)
    deallocate(auxiliary_rhs,auxiliary_solution,auxiliary_residual)
contains
    subroutine schur_apply(x,y)
        complex*16,intent(in) :: x(n)
        complex*16,intent(out) :: y(n)
        integer :: pole_index,branch_index
        call rf_fd_csr_matvec(field,x,y)
        do branch_index=1,4
            call rf_fd_project(x,eplus,branch_index)
            auxiliary_rhs=0d0;auxiliary_rhs(:fd_nq)=eplus;fd_sumw(:,branch_index)=0d0
            do pole_index=1,quanbo_fit_state_count
                call rf_fd_factor_solve(aux_factor(pole_index),auxiliary_rhs,auxiliary_solution)
                fd_sumw(:,branch_index)=fd_sumw(:,branch_index)+quanbo_fit_residue(pole_index)*auxiliary_solution(:fd_nq)
            enddo
            call rf_fd_csr_matvec(kmat,fd_sumw(:,branch_index),ksum)
            call rf_fd_inject(fd_scale*(fd_c0*fd_sumw(:,branch_index)-fd_anis*fd_flow/om*ksum),injection,branch_index)
            y=y-omc2*injection
        enddo
    end subroutine
end subroutine rf_fd_solve

subroutine rf_fd_evaluate(warm,solution,samples,powers,native_current)
    use rf_fd_state
    use the_whole_varibles,only:nr,nz,om,epson0,i,rf_row_mass
    implicit none
    logical,intent(in) :: warm
    complex*16,intent(in) :: solution(3*nr*nz)
    complex*16,intent(out) :: samples(3,fd_nq,4),native_current(3*nr*nz,2)
    real*8,intent(out) :: powers(2,fd_nq,4)
    type(sparse_complex) :: kmat,lmat
    complex*16 :: ep,up(3),current(3),scalar
    complex*16,allocatable :: ksum(:)
    integer :: branch,q,a,s,row
    allocate(ksum(fd_nq));samples=0d0;native_current=0d0;powers=0d0
    fd_component_power=0d0
    if(warm)call rf_fd_parallel_operators(kmat,lmat)
    do branch=1,4
        ksum=0d0
        if(warm)call rf_fd_csr_matvec(kmat,fd_sumw(:,branch),ksum)
        do q=1,fd_nq
            do a=1,fd_ncols(branch,q)
                samples(:,q,branch)=samples(:,q,branch)+fd_shape(:,a,branch,q)*solution(fd_cols(a,branch,q))
            enddo
            ep=(fd_bz(q)*samples(1,q,branch)+i*samples(2,q,branch)-fd_br(q)*samples(3,q,branch))/sqrt(2d0)
            up=(/dcmplx(fd_bz(q),0d0),-i,dcmplx(-fd_br(q),0d0)/)/sqrt(2d0)
            do s=1,2
                current=matmul(fd_sigma(:,:,s,q),samples(:,q,branch))
                if(warm.and.s==1)then
                    scalar=fd_scale(q)*((fd_anis(q)-1d0)*ep+fd_c0(q)*fd_sumw(q,branch) &
                        -fd_anis(q)*fd_flow(q)/om*ksum(q))-fd_chi(q)*ep
                    current=current-i*epson0*om*scalar*up
                endif
                powers(s,q,branch)=0.5d0*real(sum(conjg(samples(:,q,branch))*current),8)
                fd_component_power(q,:)=fd_component_power(q,:)+0.125d0*real(conjg(samples(:,q,branch))*current,8)
                do a=1,fd_ncols(branch,q)
                    row=fd_cols(a,branch,q)
                    native_current(row,s)=native_current(row,s)+0.25d0*fd_mass(q)/rf_row_mass(row) &
                        *sum(conjg(fd_shape(:,a,branch,q))*current)
                enddo
            enddo
        enddo
    enddo
    if(warm)deallocate(kmat%row,kmat%col,kmat%val,lmat%row,lmat%col,lmat%val)
    deallocate(ksum)
end subroutine

subroutine rf_fd_write_raw(warm,solution,filename,iterations,residual,accepted)
    use rf_fd_state
    use the_whole_varibles,only:nr,nz,nrp,r,z,outputDir,i_now,pi,rf_row_mass,eq_b,om,mu0
    implicit none
    logical,intent(in) :: warm,accepted
    complex*16,intent(in) :: solution(3*nr*nz)
    character*(*),intent(in) :: filename
    integer,intent(in) :: iterations
    real*8,intent(in) :: residual
    complex*16,allocatable :: samples(:,:,:),current(:,:)
    real*8,allocatable :: powers(:,:,:)
    real*8 :: source,work(2),edgework(2)
    integer :: unit_id,q,s,row
    allocate(samples(3,fd_nq,4),powers(2,fd_nq,4),current(3*nr*nz,2))
    call rf_fd_evaluate(warm,solution,samples,powers,current)
    work=0d0;edgework=0d0;source=0d0
    do s=1,2
        do q=1,fd_nq
            work(s)=work(s)+0.25d0*2d0*pi*fd_mass(q)*sum(powers(s,q,:))
        enddo
        do row=1,3*nr*nz
            edgework(s)=edgework(s)+pi*rf_row_mass(row)*real(conjg(solution(row))*current(row,s),8)
        enddo
    enddo
    do row=1,3*nr*nz
        source=source-pi/(om*mu0)*rf_row_mass(row)*aimag(conjg(solution(row))*eq_b(row))
    enddo
    open(newunit=unit_id,file=trim(outputDir)//trim(filename)//'.bin',form='unformatted',access='stream',status='replace')
    write(unit_id)nr,nz,nrp,iterations,residual,merge(1,0,accepted),r,z,fd_mass,solution*i_now, &
        samples*i_now,powers*i_now**2,fd_br,fd_bz,fd_babs,current*i_now
    close(unit_id)
    open(newunit=unit_id,file=trim(outputDir)//trim(filename)//'.dat',status='replace')
    write(unit_id,'(a,l1)')'accepted=',accepted
    write(unit_id,'(a,i0)')'iterations=',iterations
    write(unit_id,'(a,es25.16)')'field_relative_residual=',residual
    write(unit_id,'(a,es25.16)')'source_work_W=',source*i_now**2
    write(unit_id,'(a,es25.16)')'ion_work_W=',work(1)*i_now**2
    write(unit_id,'(a,es25.16)')'electron_work_W=',work(2)*i_now**2
    write(unit_id,'(a,es25.16)')'relative_power_closure=',abs(source-sum(work))/max(abs(source),tiny(1d0))
    write(unit_id,'(a,es25.16)')'sample_edge_work_relative_error=',maxval(abs(edgework-work))/max(maxval(abs(work)),tiny(1d0))
    close(unit_id)
    if(maxval(abs(edgework-work))/max(maxval(abs(work)),tiny(1d0))>1d-10)error stop 'FD sample/edge work identity failed'
    if(accepted.and.abs(source-sum(work))/max(abs(source),tiny(1d0))>1d-6)error stop 'FD power closure failed'
    deallocate(samples,powers,current)
end subroutine

subroutine rf_fd_checkpoint(warm,solution,iterations,residual)
    use the_whole_varibles,only:nr,nz
    implicit none
    logical :: warm
    complex*16 :: solution(3*nr*nz)
    integer :: iterations
    real*8 :: residual
    call rf_fd_write_raw(warm,solution,'rf_fd_checkpoint',iterations,residual,.false.)
end subroutine

subroutine rf_fd_outputs(warm,solution)
    use the_whole_varibles
    use rf_fd_state
    implicit none
    logical,intent(in) :: warm
    complex*16,intent(in) :: solution(3*nr*nz)
    complex*16,allocatable :: samples(:,:,:),current(:,:),eplus(:),lw(:)
    real*8,allocatable :: powers(:,:,:)
    type(sparse_complex) :: kmat,lmat
    real*8 :: work(2),qe_norm,k_norm
    integer :: q,ir0,iz0,s,branch,row,a,k
    allocate(samples(3,fd_nq,4),powers(2,fd_nq,4),current(3*nr*nz,2),eplus(fd_nq),lw(fd_nq))
    call rf_fd_evaluate(warm,solution,samples,powers,current)
    call rf_fd_write_raw(warm,solution,'rf_fd_final',quanbo_linear_iterations,fdfd_relative_residual_max,.true.)
    power_depo_species_m=0d0;power_depo_rthz=0d0;work=0d0
    ptotal_species_positive=0d0;ptotal_species_negative=0d0
    jp_m=0d0
    do row=1,nr*nz
        ir0=(row-1)/nz+1;iz0=mod(row-1,nz)+1
        e_m(ir0,iz0,:)=solution(3*row-2:3*row)
        jp_m(ir0,iz0,:)=current(3*row-2:3*row,1)+current(3*row-2:3*row,2)
    enddo
    e_int(:,:,1)=e_m(:,:,1);e_int(:,:,2)=e_m(:,:,2);e_int(:,:,3)=e_m(:,:,3)
    do q=1,fd_nq
        ir0=(q-1)/nz+1;iz0=mod(q-1,nz)+1
        e_int(ir0,iz0,:)=samples(:,q,1) ! Explicit branch 1, never a ripple-filtering average.
        power_depo_rthz(ir0,iz0,:)=2d0*pi*fd_component_power(q,:)
        do s=1,2
            power_depo_species_m(ir0,iz0,s,0)=0.25d0*2d0*pi*sum(powers(s,q,:))
            work(s)=work(s)+real(power_depo_species_m(ir0,iz0,s,0),8)*fd_mass(q)
            ptotal_species_positive(s)=ptotal_species_positive(s)+0.25d0*2d0*pi*fd_mass(q)*sum(max(powers(s,q,:),0d0))
            ptotal_species_negative(s)=ptotal_species_negative(s)+0.25d0*2d0*pi*fd_mass(q)*sum(min(powers(s,q,:),0d0))
        enddo
    enddo
    power_depo_2D=real(sum(power_depo_species_m(:,:,1:2,0),dim=3),8)
    ptotal_species=work;ptotal_species_applied=work;ptotal=sum(work);ptotal_applied=ptotal
    ptotal_m=0d0;ptotal_m(0)=ptotal;ptotal_boundary=0d0
    do ir0=max(2,nint(0.8d0*dble(nrp-1))+1),nrp
        do iz0=1,nz
            ptotal_boundary=ptotal_boundary+power_depo_2D(ir0,iz0)*plasma_node_rz_weight(ir0,iz0)
        enddo
    enddo
    ptotal_inside=ptotal-ptotal_boundary
    if(warm)then
        call rf_fd_parallel_operators(kmat,lmat);qe_norm=0d0;k_norm=0d0
        do branch=1,4
            call rf_fd_project(solution,eplus,branch);call rf_fd_csr_matvec(lmat,eplus,lw)
            qe_norm=qe_norm+0.25d0*sum(fd_mass*abs(eplus)**2)
            k_norm=k_norm+0.25d0*real(sum(fd_mass*conjg(eplus)*lw),8)
        enddo
        quanbo_kappa_rms_max=sqrt(max(k_norm,0d0)/max(qe_norm,tiny(1d0)))
        quanbo_out_of_band_energy_bound_max=min(1d0,max(k_norm,0d0)/max(quanbo_fit_kappa_max**2*qe_norm,tiny(1d0)))
        deallocate(kmat%row,kmat%col,kmat%val,lmat%row,lmat%col,lmat%val)
    endif
    call findb
    e_output(0,:,:,:)=e_int;max_eth(0)=maxval(abs(e_int(1:nrp,:,2)))
    do k=1,nth
        e_AC(:,k,:,:)=e_int;b_AC(:,k,:,:)=b_m;ja_AC(:,k,:,:)=ja_m_nor;jp_AC(:,k,:,:)=jp_m
    enddo
    deallocate(samples,powers,current,eplus,lw)
end subroutine

subroutine maxwell_rf_fd_repair
    use the_whole_varibles
    use rf_fd_state
    implicit none
    logical :: warm
    integer :: requested_dielectric
    complex*16,allocatable :: solution(:)
    if(m_start/=0.or.m_end/=0.or.iswitch_antenna_type/=0.or.iswitch_wall_expansion/=0.or. &
        iswitch_baffle/=0.or.quanboOpenBoundary/=0.or.switch_z_boundary/=1.or.rs/=0d0.or.dev_Only4CalE/=1) &
        error stop 'FD repair scope: frozen m=0 cylinder, loop, PEC boundaries'
    warm=solverType==1.and.quanboPhysicsLevel==3
    if(solverType==1.and.quanboPhysicsLevel/=0.and.quanboPhysicsLevel/=3) &
        error stop 'FD repair response supports cold or paper Eplus kinetics'
    if(iswitch_dielectric/=1.and..not.warm)error stop 'FD cold run requires collisional cold dielectric'
    call find_func_cputime_1_of_2
    om=2d0*pi*frequency;iom=i*om*mu0;omc2=om**2*epson0*mu0
    call dev_FDFD_pre
    requested_dielectric=iswitch_dielectric;iswitch_dielectric=1
    call find_Dielectric_tensor
    call set_0
    if(warm)then
        call quanbo_read_paper_eplus_fit_file
        call quanbo_validate_paper_eplus_background
    endif
    m=0;m_real=0d0;im=(0d0,0d0)
    call antenna(.true.);call calculate_antenna_source_norm;call set_eq_b
    call rf_fd_prepare
    call rf_fd_assemble(warm,.false.)
    allocate(solution(3*nr*nz));call rf_fd_solve(warm,solution)
    eq_xlast(0,:)=solution;call rf_fd_outputs(warm,solution)
    if(warm.and.quanbo_out_of_band_energy_bound_max>quanboMaxOutOfBandEnergyFraction)then
        quanbo_kappa_outside_fit=1
        if(quanboFullAccess/=1)error stop 'FD physical k-band gate failed'
        write(*,*)'WARNING: original FULL_ACCESS extrapolation retained; bound=',quanbo_out_of_band_energy_bound_max
    endif
    call update_and_calculate
    call record_antenna_source_history
    maxwellcount=maxwellcount+1
    call record_loading_history(2);call record_dielectric_health_history
    iswitch_dielectric=requested_dielectric
    deallocate(solution);call fd_clear;call dev_FDFD_post
end subroutine

subroutine record_region9_audit
    use the_whole_varibles
    implicit none
    integer :: audit_u,audit_ir,audit_iz,audit_c
    character*32 :: audit_mode
    real*8,allocatable :: audit_mass(:,:,:),audit_plasma(:,:)
    allocate(audit_mass(nr,nz,3),audit_plasma(nr,nz))
    do audit_iz=1,nz
      do audit_ir=1,nr
        audit_plasma(audit_ir,audit_iz)=plasma_node_area(audit_ir,audit_iz)*dz/(2d0*pi)
        do audit_c=1,3
          if(audit_c==1)then
            audit_mass(audit_ir,audit_iz,audit_c)=(r(audit_ir)+dr/2d0)*dr*dz
            if(audit_ir==nr)audit_mass(audit_ir,audit_iz,audit_c)=0d0
          else
            audit_mass(audit_ir,audit_iz,audit_c)= &
              (min(r(nr),r(audit_ir)+dr/2d0)**2-max(0d0,r(audit_ir)-dr/2d0)**2)*dz/2d0
          endif
        enddo
      enddo
    enddo
    audit_mode=rf_solve_file_label(m)
    open(newunit=audit_u,file=trim(outputDir)//'region9_audit_m'//trim(audit_mode)//'.bin', &
      access='stream',form='unformatted',status='new')
    write(audit_u)nr,nz,m,region9AuditVariant,A_helicon.nzmax
    write(audit_u)om,mu0,i_now
    write(audit_u)r,z,audit_plasma,audit_mass,e_m,e_int,ja_m_nor,b_m,si_species
    write(audit_u)FindRegion,nr_wall,ep
    write(audit_u)A_helicon.row(:A_helicon.nzmax),A_helicon.col(:A_helicon.nzmax),A_helicon.val(:A_helicon.nzmax)
    write(audit_u)eq_b
    close(audit_u)
end subroutine record_region9_audit

subroutine record_region9_vacuum_operator
    use the_whole_varibles
    implicit none
    type(sparse_complex) :: audit_original_A
    complex*16,allocatable :: audit_original_ep(:,:,:),audit_original_rhs(:)
    real*8,allocatable :: audit_original_r(:)
    integer,allocatable :: audit_original_regions(:,:)
    integer :: audit_u,audit_indices(3)
    logical::saved_probe
    character*32 :: audit_mode
    audit_original_A=A_helicon
    audit_original_ep=ep;audit_original_rhs=eq_b;audit_original_r=r
    audit_original_regions=FindRegion;audit_indices=(/ir,iz,Region/)
    ep=(0d0,0d0);ep(:,:,1)=1d0;ep(:,:,5)=1d0;ep(:,:,9)=1d0
    saved_probe=rf_material_vacuum_probe;rf_material_vacuum_probe=.true.
    call set_A
    rf_material_vacuum_probe=saved_probe
    audit_mode=rf_solve_file_label(m)
    open(newunit=audit_u,file=trim(outputDir)//'region9_vacuum_operator_m'//trim(audit_mode)//'.bin', &
      access='stream',form='unformatted',status='new')
    write(audit_u)nr,nz,m,region9AuditVariant,A_helicon.nzmax
    write(audit_u)A_helicon.row(:A_helicon.nzmax),A_helicon.col(:A_helicon.nzmax),A_helicon.val(:A_helicon.nzmax)
    close(audit_u)
    A_helicon=audit_original_A
    ep=audit_original_ep;eq_b=audit_original_rhs;r=audit_original_r
    FindRegion=audit_original_regions;ir=audit_indices(1);iz=audit_indices(2);Region=audit_indices(3)
end subroutine record_region9_vacuum_operator

! Power-compatible cold |m|=1 straight PEC control, independently assembled
! from a single curl and the exact volume adjoint of totalsolve interpolation.
! Scope is deliberately checked; this is not the kinetic/open-device solver.
subroutine region9_compatible_cold_A
    use the_whole_varibles, only: m,iswitch_wall_expansion,quanboOpenBoundary,iswitch_baffle, &
        switch_z_boundary,rs,solverType,quanboPhysicsLevel,fdfdConservativeInterface,nr,nz,nrp, &
        A_helicon,omc2,om,epson0,mu0,eq_b,dr,dz,r,i,ja_m_nor,ep,plasma_node_area,pi,si_species, &
        rf_e_mass,rf_e_free,rf_row_mass
    implicit none
    integer :: ir0,iz0,c0,row0,a,b,k,l,na,nb,ca(4),cb(4),cap
    integer :: cc(4),nc,ac(8),an,indices(2),np
    complex*16 :: cw(4),aw(8),wa(4),wb(4),pw(2),tensor(3,3),coef
    complex*16,allocatable :: brhs(:)
    real*8 :: rw,zw,wt,rm,rm0,wr
    if(abs(m)/=1.or.iswitch_wall_expansion/=0.or.quanboOpenBoundary/=0.or. &
       iswitch_baffle/=0.or.switch_z_boundary/=1.or.rs/=0d0.or. &
       solverType/=1.or.quanboPhysicsLevel/=0.or.fdfdConservativeInterface/=0)then
        write(*,*)'FATAL: compatible audit supports |m|=1 straight closed PEC cold only.'
        error stop 212
    endif
    cap=600*nr*nz
    if(size(A_helicon.row)<cap)then
        deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
        allocate(A_helicon.row(cap),A_helicon.col(cap),A_helicon.val(cap))
    endif
    A_helicon.n=3*nr*nz;A_helicon.nzmax=0
    A_helicon.row=0;A_helicon.col=0;A_helicon.val=0d0
    allocate(brhs(3*nr*nz));brhs=0d0
    omc2=om*om*epson0*mu0
    ! Congruent elimination P^H[... ]P: fixed PEC, axis Etheta=i*m*Er_axis,
    ! and the zero-volume top Ez ghost reflected into its last physical edge.
    do ir0=1,nr
      do iz0=1,nz
        do c0=1,3
          row0=idx(ir0,iz0,c0)
          wt=rf_e_mass(ir0,iz0,c0)
          call proj(row0,np,indices,pw)
          if(wt>0d0.and.np>0)then
            do a=1,np
              brhs(indices(a))=brhs(indices(a))+conjg(pw(a))*wt*i*om*mu0*ja_m_nor(ir0,iz0,c0)
            enddo
            call outer(np,indices,pw,np,indices,pw,dcmplx(-omc2*wt,0d0))
          endif
          if(.not.free(row0))then
            call setTriplet(row0,row0,dcmplx(1d0/dr**2,0d0),A_helicon)
            do a=1,np
              call setTriplet(row0,indices(a),-pw(a)/dr**2,A_helicon)
            enddo
          endif
        enddo
      enddo
    enddo
    ! Br on radial nodes, axial edges. Axis uses the regular |m|=1 limit.
    do ir0=1,nr
      rw=(min(r(nr),r(ir0)+dr/2d0)**2-max(0d0,r(ir0)-dr/2d0)**2)/2d0
      do iz0=1,nz-1
        cc(1:2)=(/idx(ir0,iz0,2),idx(ir0,iz0+1,2)/)
        cw(1:2)=(/dcmplx(1d0/dz,0d0),dcmplx(-1d0/dz,0d0)/)
        nc=3
        if(ir0==1)then
          cc(3)=idx(2,iz0,3);cw(3)=i*dble(m)/dr
        else
          cc(3)=idx(ir0,iz0,3);cw(3)=i*dble(m)/r(ir0)
        endif
        call curl_form(nc,cc,cw,rw*dz)
      enddo
    enddo
    do ir0=1,nr-1
      rm=r(ir0)+dr/2d0
      do iz0=1,nz-1
        cc=(/idx(ir0,iz0,1),idx(ir0,iz0+1,1),idx(ir0,iz0,3),idx(ir0+1,iz0,3)/)
        cw=(/dcmplx(-1d0/dz,0d0),dcmplx(1d0/dz,0d0),dcmplx(1d0/dr,0d0),dcmplx(-1d0/dr,0d0)/)
        call curl_form(4,cc,cw,rm*dr*dz)
      enddo
      do iz0=1,nz
        zw=dz;if(iz0==1.or.iz0==nz)zw=dz/2d0
        cc(1:3)=(/idx(ir0,iz0,2),idx(ir0+1,iz0,2),idx(ir0,iz0,1)/)
        cw(1:3)=(/dcmplx(-r(ir0)/(rm*dr),0d0),dcmplx(r(ir0+1)/(rm*dr),0d0),-i*dble(m)/rm/)
        call curl_form(3,cc,cw,rm*dr*zw)
      enddo
    enddo
    ! Same point interpolation and physical volume as the independent J.E audit.
    ! Use ep-I so the saved ep=I diagnostic genuinely has zero material action.
    do ir0=1,nrp
      do iz0=1,nz
        zw=1d0;if(iz0==1.or.iz0==nz)zw=.5d0
        wt=plasma_node_area(ir0,iz0)*dz/(2d0*pi)*zw
        do a=1,3
          do b=1,3
            coef=ep(ir0,iz0,3*(a-1)+b)
            if(a==b)coef=coef-1d0
            if(abs(coef)==0d0)cycle
            call interp(ir0,iz0,a,na,ca,wa)
            call interp(ir0,iz0,b,nb,cb,wb)
            call outer(na,ca,wa,nb,cb,wb,-omc2*wt*coef)
          enddo
        enddo
      enddo
    enddo
    eq_b=brhs
    do row0=1,3*nr*nz
      if(free(row0))eq_b(row0)=eq_b(row0)/rf_row_mass(row0)
    enddo
    call findnzmax(A_helicon)
contains
    integer function idx(rr,zz,comp)
      integer,intent(in)::rr,zz,comp
      idx=3*((rr-1)*nz+zz)-3+comp
    end function
    logical function free(row)
      integer,intent(in)::row
      integer::rr,zz,comp,node
      node=(row-1)/3;rr=node/nz+1;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
      free=rf_e_free(rr,zz,comp)
      if(comp==3.and.rr==1)free=.false.
    end function
    subroutine proj(row,n,cols,weights)
      integer,intent(in)::row
      integer,intent(out)::n,cols(2)
      complex*16,intent(out)::weights(2)
      integer::rr,zz,comp,node
      n=0;cols=0;weights=0d0
      node=(row-1)/3;rr=node/nz+1;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
      if(free(row))then
        n=1;cols(1)=row;weights(1)=1d0
      elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        n=2;cols=(/idx(1,zz,1),idx(2,zz,1)/)
        weights=(/1.5d0*i*dble(m),-.5d0*i*dble(m)/)
      elseif(comp==3.and.zz==nz.and.rr>1.and.rr<nr)then
        n=1;cols(1)=idx(rr,nz-1,3);weights(1)=1d0
      endif
    end subroutine
    subroutine expand(n,cols,weights,ne,ce,we)
      integer,intent(in)::n,cols(n)
      complex*16,intent(in)::weights(n)
      integer,intent(out)::ne,ce(*)
      complex*16,intent(out)::we(*)
      integer::j,t,nt,ct(2)
      complex*16::wtmp(2)
      ne=0
      do j=1,n
        call proj(cols(j),nt,ct,wtmp)
        do t=1,nt
          ne=ne+1;ce(ne)=ct(t);we(ne)=weights(j)*wtmp(t)
        enddo
      enddo
    end subroutine
    subroutine outer(nu,cu,wu,nv,cv,wv,factor)
      integer,intent(in)::nu,nv,cu(nu),cv(nv)
      complex*16,intent(in)::wu(nu),wv(nv),factor
      integer::u,v
      do u=1,nu
        do v=1,nv
          call setTriplet(cu(u),cv(v),factor*conjg(wu(u))*wv(v)/rf_row_mass(cu(u)),A_helicon)
        enddo
      enddo
    end subroutine
    subroutine curl_form(n,cols,weights,mass)
      integer,intent(in)::n,cols(n)
      complex*16,intent(in)::weights(n)
      real*8,intent(in)::mass
      integer::ne,ce(8)
      complex*16::we(8)
      call expand(n,cols,weights,ne,ce,we)
      call outer(ne,ce,we,ne,ce,we,dcmplx(mass,0d0))
    end subroutine
    subroutine interp(rr,zz,comp,n,cols,weights)
      integer,intent(in)::rr,zz,comp
      integer,intent(out)::n,cols(4)
      complex*16,intent(out)::weights(4)
      integer::n0,c(2)
      complex*16::w0(2)
      n0=2;w0=.5d0
      select case(comp)
      case(1)
        if(rr==1)then
          c=(/idx(1,zz,1),idx(2,zz,1)/);w0=(/dcmplx(1.5d0,0d0),dcmplx(-.5d0,0d0)/)
        else
          c=(/idx(rr,zz,1),idx(rr-1,zz,1)/)
        endif
      case(2)
        n0=1;c(1)=idx(rr,zz,2);w0(1)=1d0
      case(3)
        if(zz==1)then
          n0=1;c(1)=idx(rr,zz,3);w0(1)=1d0
        else
          c=(/idx(rr,zz,3),idx(rr,zz-1,3)/)
        endif
      end select
      call expand(n0,c,w0,n,cols,weights)
    end subroutine
end subroutine region9_compatible_cold_A

! A closed type-11 winding with Jr=0 must satisfy im*Jtheta/r + Dz Jz=0.
! Keep the existing axial strip current and its peak-I normalisation; obtain
! the azimuthal winding/end-arc current on the actual staggered grid.
subroutine region9_compatible_antenna_source
    use the_whole_varibles,only: m,nr,nz,r,dz,i,ja_m_nor,iswitch_antenna_type, &
        solverType,quanboPhysicsLevel,iswitch_wall_expansion,quanboOpenBoundary
    implicit none
    integer :: rr,zz
    if(abs(m)/=1.or..not.any(iswitch_antenna_type==[4,11,12]).or.solverType/=1.or.quanboPhysicsLevel/=0.or. &
       iswitch_wall_expansion/=0.or.quanboOpenBoundary/=0)then
        write(*,*)'FATAL: unsupported compatible helical mode, antenna type or wall geometry.'
        error stop 213
    endif
    if(maxval(abs(ja_m_nor(:,:,1)))>0d0)error stop 214
    ja_m_nor(:,:,2)=0d0
    do rr=1,nr
        do zz=2,nz-1
            ja_m_nor(rr,zz,2)=i*r(rr)/dble(m)*(ja_m_nor(rr,zz,3)-ja_m_nor(rr,zz-1,3))/dz
        enddo
    enddo
end subroutine region9_compatible_antenna_source

subroutine region9_compatible_device_A
    use the_whole_varibles,only:nr,nz,ep
    implicit none
    complex*16::variance_ep(nr,nz,4)
    variance_ep(:,:,1)=ep(:,:,1)
    variance_ep(:,:,2)=ep(:,:,9)
    variance_ep(:,:,3)=ep(:,:,3)
    variance_ep(:,:,4)=ep(:,:,7)
    call region9_compatible_device_A_core(variance_ep)
end subroutine region9_compatible_device_A

subroutine region9_compatible_device_A_core(variance_ep)
    use the_whole_varibles, only: m,iswitch_wall_expansion,quanboOpenBoundary,iswitch_baffle, &
        switch_z_boundary,rs,solverType,quanboPhysicsLevel,fdfdConservativeInterface,nr,nz,nrp, &
        A_helicon,omc2,om,epson0,mu0,eq_b,dr,dz,r,i,ja_m_nor,ep,plasma_node_area,pi,si_species, &
        rf_e_mass,rf_e_free,rf_row_mass,FindRegion,n_vac,nr_vac,nr_met,nz_vac,region9AuditVariant, &
        rf_step_cut_node,rf_step_moments,rf_material_trace,rf_material_slope,rf_cell_trace,region9CutCellInterface, &
        rf_cell_material_active,rf_axisymmetric_cell_active,rf_split_ion_plus_active,rf_ion_plus_sigma, &
        rf_cell_species_sigma,rf_material_vacuum_probe,rf_higher_odd
    implicit none
    complex*16,intent(in)::variance_ep(nr,nz,4)
    integer :: ir0,iz0,c0,row0,a,b,k,l,na,nb,ca(4),cb(4),cap
    integer :: cc(4),nc,ac(8),an,indices(2),np,bc(8),bn,aa,bb,ia,ib,iv
    complex*16 :: cw(4),aw(8),wa(4),wb(4),pw(2),tensor(3,3),coef,bw(8)
    complex*16,allocatable :: brhs(:)
    real*8 :: rw,zw,wt,rm,rm0,wr,cut_volume,cut_mean(2),cut_cov(2,2)
    complex*16,external :: quanbo_pml_stretch,quanbo_pml_inverse_stretch,region9_absorber_epsilon,region9_absorber_mu
    if((abs(m)/=1.and..not.rf_higher_odd(m).and..not.rf_axisymmetric_cell_active(m)).or. &
       (iswitch_wall_expansion/=0.and.iswitch_wall_expansion/=2).or. &
       iswitch_baffle/=0.or.switch_z_boundary/=1.or.rs/=0d0.or. &
       solverType/=1.or.(quanboPhysicsLevel/=0.and.quanboPhysicsLevel/=3).or.fdfdConservativeInterface/=0)then
        write(*,*)'FATAL: unsupported device path or RF mode.'
        error stop 212
    endif
    call Find_Region(nr,nz,n_vac,nr_vac,nr_met,nz_vac,FindRegion)
    if(iswitch_wall_expansion==2)call repair_coupled_step_interface_regions(FindRegion)
    cap=600*nr*nz
    if(size(A_helicon.row)<cap)then
        deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
        allocate(A_helicon.row(cap),A_helicon.col(cap),A_helicon.val(cap))
    endif
    A_helicon.n=3*nr*nz;A_helicon.nzmax=0
    A_helicon.row=0;A_helicon.col=0;A_helicon.val=0d0
    allocate(brhs(3*nr*nz));brhs=0d0
    omc2=om*om*epson0*mu0
    ! Congruent elimination P^H[... ]P: fixed PEC, axis Etheta=i*m*Er_axis,
    ! and the zero-volume top Ez ghost reflected into its last physical edge.
    do ir0=1,nr
      do iz0=1,nz
        do c0=1,3
          row0=idx(ir0,iz0,c0)
          wt=rf_e_mass(ir0,iz0,c0)
          call proj(row0,np,indices,pw)
          if(wt>0d0.and.np>0)then
            do a=1,np
              brhs(indices(a))=brhs(indices(a))+conjg(pw(a))*wt*i*om*mu0*ja_m_nor(ir0,iz0,c0)*native_s(ir0,iz0,c0)
            enddo
            if(region9CutCellInterface<4.and..not.rf_cell_material_active())call outer(np,indices,pw,np,indices,pw,dcmplx(-omc2*wt,0d0)*native_s(ir0,iz0,c0) &
                *region9_absorber_epsilon(dble(iz0)+merge(.5d0,0d0,c0==3)))
          endif
          if(.not.free(row0))then
            call setTriplet(row0,row0,dcmplx(1d0/dr**2,0d0),A_helicon)
            do a=1,np
              call setTriplet(row0,indices(a),-pw(a)/dr**2,A_helicon)
            enddo
          endif
        enddo
      enddo
    enddo
    ! Br vanishes at the axis for p>1. Replace the first-cell
    ! contribution to the r=dr radial mass by integral xi**(2*p-1).
    do ir0=1,nr
      if(ir0==1.and.rf_higher_odd(m))cycle
      rw=(min(r(nr),r(ir0)+dr/2d0)**2-max(0d0,r(ir0)-dr/2d0)**2)/2d0
      if(ir0==2.and.rf_higher_odd(m))rw=rw+dr**2*(.5d0/dble(abs(m))-.375d0)
      do iz0=1,nz-1
        cc(1:2)=(/idx(ir0,iz0,2),idx(ir0,iz0+1,2)/)
        cw(1:2)=(/dcmplx(1d0/dz,0d0),dcmplx(-1d0/dz,0d0)/)
        nc=3
        if(ir0==1)then
          cc(3)=idx(2,iz0,3);cw(3)=i*dble(m)/dr
        else
          cc(3)=idx(ir0,iz0,3);cw(3)=i*dble(m)/r(ir0)
        endif
        call curl_form(nc,cc,cw,rw*dz*quanbo_pml_inverse_stretch(dble(iz0)+.5d0)/region9_absorber_mu(dble(iz0)+.5d0))
      enddo
    enddo
    do ir0=1,nr-1
      rm=r(ir0)+dr/2d0
      do iz0=1,nz-1
        cc=(/idx(ir0,iz0,1),idx(ir0,iz0+1,1),idx(ir0,iz0,3),idx(ir0+1,iz0,3)/)
        cw=(/dcmplx(-1d0/dz,0d0),dcmplx(1d0/dz,0d0),dcmplx(1d0/dr,0d0),dcmplx(-1d0/dr,0d0)/)
        ! In the first m=0 cell curl_theta has the same 2*r/dr basis as Er.
        ! Its cylindrical squared norm is twice the midpoint-weighted norm.
        wr=rm*dr*dz
        if(ir0==1.and.rf_axisymmetric_cell_active(m))wr=2d0*wr
        if(ir0==1.and.rf_higher_odd(m))wr=dble(abs(m))*wr
        call curl_form(4,cc,cw,wr*quanbo_pml_inverse_stretch(dble(iz0)+.5d0)/region9_absorber_mu(dble(iz0)+.5d0))
      enddo
      do iz0=1,nz
        zw=dz;if(iz0==1.or.iz0==nz)zw=dz/2d0
        cc(1:3)=(/idx(ir0,iz0,2),idx(ir0+1,iz0,2),idx(ir0,iz0,1)/)
        cw(1:3)=(/dcmplx(-r(ir0)/(rm*dr),0d0),dcmplx(r(ir0+1)/(rm*dr),0d0),-i*dble(m)/rm/)
        call curl_form(3,cc,cw,rm*dr*zw*quanbo_pml_stretch(dble(iz0))/region9_absorber_mu(dble(iz0)))
      enddo
    enddo
    if(region9CutCellInterface>=4.or.rf_cell_material_active())call cell_material
    if(region9CutCellInterface/=4.and..not.rf_cell_material_active())then
    ! Same point interpolation and physical volume as the independent J.E audit.
    ! Use ep-I so the saved ep=I diagnostic genuinely has zero material action.
    do ir0=1,nr-1
      if(region9CutCellInterface==8.and.ir0==1)cycle
      do iz0=1,nz
        zw=1d0;if(iz0==1.or.iz0==nz)zw=.5d0
        wt=plasma_node_area(ir0,iz0)*dz/(2d0*pi)*zw
        do a=1,3
          do b=1,3
            coef=ep(ir0,iz0,3*(a-1)+b)
            if(a==b)coef=coef-1d0
            if(region9CutCellInterface>=5)coef=i*si_species(ir0,iz0,1,a,b)/(epson0*om)
            if(abs(coef)==0d0)cycle
            call interp(ir0,iz0,a,na,ca,wa)
            call interp(ir0,iz0,b,nb,cb,wb)
            call outer(na,ca,wa,nb,cb,wb,-omc2*wt*coef*quanbo_pml_stretch(dble(iz0)) &
                /node_pullback(a,iz0)/node_pullback(b,iz0),.true.)
          enddo
        enddo
        ! Integrate the linear subcell reconstruction instead of sampling
        ! its midpoint only.  Independent centred radial/axial coordinates
        ! have variance 1/12 and zero cross moment in this nodal-volume rule.
        ! Coefficients and plasma cut-volume are frozen at the same node.
        ! The regular-axis and one-sided axial-end traces are left intact.
        if(rf_step_cut_node(ir0,iz0))then
          call rf_step_moments(ir0,iz0,cut_volume,cut_mean,cut_cov)
          do aa=1,2
            ia=2*aa-1
            call rf_material_slope(ir0,iz0,ia,ca(1:2),wa(1:2))
            call expand(2,ca,wa,an,ac,aw)
            do bb=1,2
              ib=2*bb-1
              if(abs(cut_cov(aa,bb))<tiny(1d0))cycle
              call rf_material_slope(ir0,iz0,ib,cb(1:2),wb(1:2))
              call expand(2,cb,wb,bn,bc,bw)
              iv=merge(1,2,aa==1)
              if(aa/=bb)iv=merge(3,4,aa==1)
              coef=variance_ep(ir0,iz0,iv)
              if(aa==bb)coef=coef-1d0
              if(region9CutCellInterface>=5)coef=i*si_species(ir0,iz0,1,ia,ib)/(epson0*om)
              call outer(an,ac,aw,bn,bc,bw,-omc2*wt*coef*cut_cov(aa,bb),.true.)
            enddo
          enddo
        else
        do c0=1,3,2
          if(c0==1.and.ir0==1)cycle
          if(c0==3.and.iz0==1)cycle
          cc(1)=idx(ir0,iz0,c0)
          if(c0==1)cc(2)=idx(ir0-1,iz0,c0)
          if(c0==3)cc(2)=idx(ir0,iz0-1,c0)
          cw(1)=1d0;cw(2)=-1d0
          call expand(2,cc,cw,an,ac,aw)
          coef=variance_ep(ir0,iz0,(c0+1)/2)-1d0
          if(region9CutCellInterface>=5)coef=i*si_species(ir0,iz0,1,c0,c0)/(epson0*om)
          call outer(an,ac,aw,an,ac,aw,-omc2*wt*coef*quanbo_pml_stretch(dble(iz0)) &
              /node_pullback(c0,iz0)**2/12d0,.true.)
        enddo
        endif
      enddo
    enddo
    endif
    eq_b=brhs
    do row0=1,3*nr*nz
      if(free(row0))eq_b(row0)=eq_b(row0)/rf_row_mass(row0)
    enddo
    if(rf_split_ion_plus_active().and.quanboPhysicsLevel==0)call region9_add_cold_plus_node
    call region9_restore_main_axis(A_helicon,eq_b)
    call findnzmax(A_helicon)
contains
    subroutine cell_material
      integer::rr,zz,gx,gy,cols(8),araw(8),braw(8),na0,nb0,ka,kb,a,b,k,t
      integer::ra(4),za(4),ae(16),be(16),nae,nbe,sp
      complex*16::S(3,8),tensor(3,3),aw0(8),bw0(8),awe(16),bwe(16),value,species_sigma(3,3)
      real*8::xi,eta,nw(4),volume,g(2)
      logical::inside
      g=(/-.57735026918962576451d0,.57735026918962576451d0/)
      do rr=1,nr-1
       do zz=1,nz-1
        ra=(/rr,rr+1,rr,rr+1/);za=(/zz,zz,zz+1,zz+1/)
        do gx=1,2
         do gy=1,2
          xi=(1d0+g(gx))/2d0;eta=(1d0+g(gy))/2d0
          if(rr==1.and.rf_higher_odd(m))xi=xi**(1d0/dble(abs(m)))
          call rf_cell_trace(rr,zz,xi,eta,cols,S,nw,volume,inside)
          if(rr==1.and.rf_higher_odd(m))volume=volume/(abs(m)*xi**(abs(m)-1))
          tensor=0d0
          if(inside.and.rf_cell_material_active())then
           do a=1,3
            tensor(a,a)=1d0
           enddo
           ! Geometry-only power audits must remain vacuum, independently
           ! of the stored species tensors.
           if(.not.rf_material_vacuum_probe)then
            do sp=1,2
             species_sigma=rf_cell_species_sigma(rr,zz,nw,sp)
             tensor=tensor+i*species_sigma/(epson0*om)
            enddo
           endif
          elseif(inside)then
           do a=1,3
            do b=1,3
             do t=1,4
              if(region9CutCellInterface>=5)then
                tensor(a,b)=tensor(a,b)+nw(t)*i*si_species(ra(t),za(t),2,a,b)/(epson0*om)
              else
                tensor(a,b)=tensor(a,b)+nw(t)*ep(ra(t),za(t),3*(a-1)+b)
              endif
             enddo
            enddo
           enddo
           if(region9CutCellInterface>=5)then
            do a=1,3
             tensor(a,a)=tensor(a,a)+1d0
            enddo
           endif
          else
           do a=1,3
            tensor(a,a)=1d0
           enddo
          endif
          if(inside.and..not.rf_cell_material_active().and.rf_split_ion_plus_active().and.abs(om)>tiny(1d0))then
            do t=1,4
              tensor=tensor-nw(t)*i*rf_ion_plus_sigma(ra(t),za(t))/(epson0*om)
            enddo
          endif
          do a=1,3
           na0=0
           do k=1,8
            if(abs(S(a,k))==0d0)cycle
            na0=na0+1;araw(na0)=cols(k);aw0(na0)=S(a,k)
           enddo
           call expand(na0,araw,aw0,nae,ae,awe)
           do b=1,3
            value=-omc2*volume*tensor(a,b)
            if(abs(value)==0d0)cycle
            nb0=0
            do k=1,8
             if(abs(S(b,k))==0d0)cycle
             nb0=nb0+1;braw(nb0)=cols(k);bw0(nb0)=S(b,k)
            enddo
            call expand(nb0,braw,bw0,nbe,be,bwe)
            call outer(nae,ae,awe,nbe,be,bwe,value,.true.)
           enddo
          enddo
         enddo
        enddo
       enddo
      enddo
    end subroutine

    integer function idx(rr,zz,comp)
      integer,intent(in)::rr,zz,comp
      idx=3*((rr-1)*nz+zz)-3+comp
    end function
    logical function free(row)
      integer,intent(in)::row
      integer::rr,zz,comp,node
      node=(row-1)/3;rr=node/nz+1;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
      free=rf_e_free(rr,zz,comp)
      if(comp==3.and.rr==1.and..not.rf_axisymmetric_cell_active(m))free=.false.
    end function
    subroutine proj(row,n,cols,weights)
      integer,intent(in)::row
      integer,intent(out)::n,cols(2)
      complex*16,intent(out)::weights(2)
      call region9_device_trace(row,n,cols,weights)
    end subroutine
    subroutine expand(n,cols,weights,ne,ce,we)
      integer,intent(in)::n,cols(n)
      complex*16,intent(in)::weights(n)
      integer,intent(out)::ne,ce(*)
      complex*16,intent(out)::we(*)
      integer::j,t,nt,ct(2)
      complex*16::wtmp(2)
      ne=0
      do j=1,n
        call proj(cols(j),nt,ct,wtmp)
        do t=1,nt
          ne=ne+1;ce(ne)=ct(t);we(ne)=weights(j)*wtmp(t)
        enddo
      enddo
    end subroutine
    subroutine outer(nu,cu,wu,nv,cv,wv,factor,mapped)
      integer,intent(in)::nu,nv,cu(nu),cv(nv)
      complex*16,intent(in)::wu(nu),wv(nv),factor
      logical,optional,intent(in)::mapped
      integer::u,v
      complex*16::sf
      do u=1,nu
        do v=1,nv
          sf=1d0
          if(present(mapped))then
            if(mapped)sf=pullback(cu(u))*pullback(cv(v))
          endif
          call setTriplet(cu(u),cv(v),factor*conjg(wu(u))*wv(v)*sf/rf_row_mass(cu(u)),A_helicon)
        enddo
      enddo
    end subroutine
    ! Coordinate-transformed Maxwell Hodge stars: B transverse 1/s,
    ! B axial s; E cochain pullback D=(1,1,s). Analytic D on both sides
    ! continues the PML; conjugating s here would cancel its absorption.
    ! Cold susceptibility is integrated in reference cochains.  At a node,
    ! physical Ez=(T D_edge E)_z/s_node; analytic test and trial factors
    ! are both retained, without conjugating the coordinate stretch.
    complex*16 function node_pullback(comp,zz)
      integer,intent(in)::comp,zz
      node_pullback=1d0
      if(comp==3)node_pullback=quanbo_pml_stretch(dble(zz))
    end function
    complex*16 function native_s(rr,zz,comp)
      integer,intent(in)::rr,zz,comp
      native_s=quanbo_pml_stretch(dble(zz)+merge(.5d0,0d0,comp==3))
    end function
    complex*16 function pullback(row)
      integer,intent(in)::row
      integer::node,zz,comp
      node=(row-1)/3;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
      pullback=1d0
      if(comp==3)pullback=quanbo_pml_stretch(dble(zz)+.5d0)
    end function
    subroutine curl_form(n,cols,weights,mass)
      integer,intent(in)::n,cols(n)
      complex*16,intent(in)::weights(n),mass
      integer::ne,ce(8),u,v
      complex*16::we(8)
      call expand(n,cols,weights,ne,ce,we)
      do u=1,ne
        do v=1,ne
          call setTriplet(ce(u),ce(v),mass*conjg(we(u))*we(v)*pullback(ce(u)) &
              *pullback(ce(v))/rf_row_mass(ce(u)),A_helicon)
        enddo
      enddo
    end subroutine
    subroutine interp(rr,zz,comp,n,cols,weights)
      integer,intent(in)::rr,zz,comp
      integer,intent(out)::n,cols(4)
      complex*16,intent(out)::weights(4)
      integer::n0,c(2)
      complex*16::w0(2)
      if(rf_step_cut_node(rr,zz))then
        call rf_material_trace(rr,zz,comp,n0,c,w0)
        call expand(n0,c,w0,n,cols,weights)
        return
      endif
      n0=2;w0=.5d0
      select case(comp)
      case(1)
        if(rr==1)then
          c=(/idx(1,zz,1),idx(2,zz,1)/);w0=(/dcmplx(1.5d0,0d0),dcmplx(-.5d0,0d0)/)
        else
          c=(/idx(rr,zz,1),idx(rr-1,zz,1)/)
        endif
      case(2)
        n0=1;c(1)=idx(rr,zz,2);w0(1)=1d0
      case(3)
        if(zz==1)then
          n0=1;c(1)=idx(rr,zz,3);w0(1)=1d0
        else
          c=(/idx(rr,zz,3),idx(rr,zz-1,3)/)
        endif
      end select
      call expand(n0,c,w0,n,cols,weights)
    end subroutine
end subroutine region9_compatible_device_A_core
! A closed type-11 winding with Jr=0 must satisfy im*Jtheta/r + Dz Jz=0.
! Keep the existing axial strip current and its peak-I normalisation; obtain
! the azimuthal winding/end-arc current on the actual staggered grid.
subroutine region9_compatible_device_source
    use the_whole_varibles,only: m,nr,nz,r,dz,i,ja_m_nor,iswitch_antenna_type, &
        solverType,quanboPhysicsLevel,iswitch_wall_expansion,dev_rf_jz_snapshot, &
        rf_axisymmetric_cell_active,rf_e_free,dr,rf_higher_odd
    implicit none
    integer :: rr,zz
    if(rf_axisymmetric_cell_active(m).and.iswitch_antenna_type==0)then
        ! An axisymmetric ring is closed without an axial return current.
        if(any(abs(ja_m_nor(:,:,1))>0d0).or.any(abs(ja_m_nor(:,:,3))>0d0))error stop 214
        if(len_trim(dev_rf_jz_snapshot)>0)error stop 214
        if(abs(sum(ja_m_nor(:,:,2))*dr*dz-1d0)>1d-10)error stop 'Single-loop source must integrate to 1 A'
        do rr=1,nr
            do zz=1,nz
                if(abs(ja_m_nor(rr,zz,2))==0d0)cycle
                if(.not.rf_e_free(rr,zz,2))error stop 'Single-loop source overlaps a constrained PEC or axis edge'
            enddo
        enddo
        return
    endif
    if((abs(m)/=1.and..not.rf_higher_odd(m)).or. &
       .not.any(iswitch_antenna_type==[-1,1,4,11,12]).or.solverType/=1.or. &
       (quanboPhysicsLevel/=0.and.quanboPhysicsLevel/=3).or. &
       (iswitch_wall_expansion/=0.and.iswitch_wall_expansion/=2))then
        write(*,*)'FATAL: unsupported compatible helical mode, antenna type or wall geometry.'
        error stop 213
    endif
    if(maxval(abs(ja_m_nor(:,:,1)))>0d0)error stop 214
    if(len_trim(dev_rf_jz_snapshot)>0)call region9_load_test_current
    ja_m_nor(:,:,2)=0d0
    do rr=1,nr
        do zz=2,nz-1
            ja_m_nor(rr,zz,2)=i*r(rr)/dble(m)*(ja_m_nor(rr,zz,3)-ja_m_nor(rr,zz-1,3))/dz
        enddo
    enddo
end subroutine region9_compatible_device_source

! Power-adjoint traces for the new device path. All returned columns are
! independent electric DOFs after PEC/axis/normal-ghost elimination.
subroutine region9_device_trace(row,n,cols,weights)
    use the_whole_varibles,only: nr,nz,m,i,rf_e_free,region9CutCellInterface,rf_regular_pole_active,rf_higher_odd, &
        rf_axisymmetric_cell_active
    implicit none
    integer,intent(in)::row
    integer,intent(out)::n,cols(2)
    complex*16,intent(out)::weights(2)
    integer::rr,zz,comp,node
    logical::isfree
    node=(row-1)/3;rr=node/nz+1;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
    n=0;cols=0;weights=0d0
    if(rf_higher_odd(m).and.comp==2.and.rr==1)return
    if((rf_regular_pole_active().or.rf_higher_odd(m)).and.comp==2.and.rr<=2)then
        if(zz>1.and.zz<nz)then
            n=1;cols(1)=3*zz-2;weights(1)=i*dble(m)
        endif
        return
    endif
    isfree=rf_e_free(rr,zz,comp)
    if(comp==3.and.rr==1.and..not.rf_axisymmetric_cell_active(m))isfree=.false.
    if(isfree)then
        n=1;cols(1)=row;weights(1)=1d0
    elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        if(rf_axisymmetric_cell_active(m))return
        if(region9CutCellInterface==8)then
          n=1;cols(1)=row;weights(1)=1d0
          return
        endif
        n=2;cols=(/3*zz-2,3*(nz+zz)-2/)
        weights=(/1.5d0*i*dble(m),-.5d0*i*dble(m)/)
    elseif(comp==3.and.zz==nz.and.rr<nr)then
        if(rr>1.or.rf_axisymmetric_cell_active(m))then
            n=1;cols(1)=row-3;weights(1)=1d0
        endif
    endif
end subroutine

subroutine region9_device_eplus_trace(rr,zz,n,cols,weights)
    use the_whole_varibles,only:nr,nz,m,b0_DC,i,rf_step_cut_node,rf_material_trace,rf_regular_pole_active,rf_higher_odd
    implicit none
    integer,intent(in)::rr,zz
    integer,intent(out)::n,cols(5)
    complex*16,intent(out)::weights(5)
    integer::rawcols(5),nt,ct(2),j,k,q,node,ccut(2),ncut
    complex*16::raw(5),wt(2),wcut(2)
    real*8::bz,br
    n=0;cols=0;weights=0d0
    if(rr<1.or.rr>=nr.or.zz<1.or.zz>nz)return
    if(rr==1.and.rf_higher_odd(m))return
    node=(rr-1)*nz+zz
    bz=b0_DC(rr,zz,3)/b0_DC(rr,zz,4);br=b0_DC(rr,zz,1)/b0_DC(rr,zz,4)
    rawcols=(/3*node-2,3*(node-nz)-2,3*node-1,3*node,3*(node-1)/)
    raw=(/dcmplx(.5d0*bz,0d0),dcmplx(.5d0*bz,0d0),i,dcmplx(-.5d0*br,0d0),dcmplx(-.5d0*br,0d0)/)/sqrt(2d0)
    if(rr==1)then
        rawcols(2)=3*(node+nz)-2
        raw(1)=1.5d0*bz/sqrt(2d0);raw(2)=-.5d0*bz/sqrt(2d0)
        if(rf_regular_pole_active())then
            raw(1)=bz/sqrt(2d0);raw(2)=0d0
        endif
    endif
    if(zz==1)then
        raw(4)=-br/sqrt(2d0);raw(5)=0d0
    endif
    if(rf_step_cut_node(rr,zz))then
        call rf_material_trace(rr,zz,1,ncut,ccut,wcut)
        rawcols(1:2)=ccut;raw(1:2)=bz*wcut/sqrt(2d0)
        call rf_material_trace(rr,zz,3,ncut,ccut,wcut)
        rawcols(4:5)=ccut;raw(4:5)=-br*wcut/sqrt(2d0)
    endif
    do j=1,5
        if(abs(raw(j))==0d0)cycle
        call region9_device_trace(rawcols(j),nt,ct,wt)
        do k=1,nt
            do q=1,n
                if(cols(q)==ct(k))exit
            enddo
            if(q>n)then
                n=n+1;if(n>5)error stop 215
                cols(n)=ct(k);weights(n)=0d0
            endif
            weights(q)=weights(q)+raw(j)*wt(k)
        enddo
    enddo
end subroutine

! Match the historical regular axis response: its signed W derivative is
! 4/3 of the first interior trace minus 1/3 of the second interior trace.
subroutine region9_device_signed_trace(rr,zz,n,cols,weights)
    use the_whole_varibles,only:nz
    implicit none
    integer,intent(in)::rr,zz
    integer,intent(out)::n,cols(16)
    complex*16,intent(out)::weights(16)
    integer::nc,cc(8),s,j,q
    complex*16::wc(8)
    real*8::factor
    n=0;cols=0;weights=0d0
    if(rr/=1)then
        call quanbo_paper_signed_k_stencil(rr,zz,n,cols(1:8),weights(1:8))
        return
    endif
    do s=2,3
        factor=merge(4d0/3d0,-1d0/3d0,s==2)
        call quanbo_paper_signed_k_stencil(s,zz,nc,cc,wc)
        do j=1,nc
            do q=1,n
                if(cols(q)==cc(j))exit
            enddo
            if(q>n)then
                n=n+1;if(n>16)error stop 216
                cols(n)=cc(j);weights(n)=0d0
            endif
            weights(q)=weights(q)+factor*wc(j)
        enddo
    enddo
end subroutine

complex*16 function quanbo_device_q(x)
    implicit none
    real*8,intent(in)::x
    complex*16,external :: quanbo_pml_inverse_stretch
    quanbo_device_q=quanbo_pml_inverse_stretch(x)
end function

subroutine region9_device_audit(solution)
    use types,only:sparse_complex
    use quanbo_regular_weak_state,only:regular_warm_density,regular_delta_current
    use the_whole_varibles,only:A_quanbo,A_helicon,nr,nz,m,om,mu0,i_now,region9AuditVariant, &
        quanboOpenBoundary,quanboPmlEffectiveCells,plasma_node_area,rf_e_mass,r,z,dr,dz,si_species, &
        e_m,e_int,ja_m_nor,b_m,jp_m,power_depo_species_m,ep,eq_b,FindRegion,ir,iz,Region, &
        pi,outputDir,fdfd_relative_residual_max,rf_step_cut_node,rf_cutcell_covariance_power,region9CutCellInterface, &
        quanboPhysicsLevel,rf_cell_material_active,rf_material_vacuum_probe,rf_split_ion_plus_active, &
        rf_ion_plus_sigma,rf_weak_eplus_active,rf_solve_file_label,rf_axisymmetric_cell_active,rf_higher_odd
    implicit none
    complex*16,intent(in)::solution(A_quanbo.n)
    type(sparse_complex)::saved_A
    complex*16,allocatable::saved_ep(:,:,:),saved_rhs(:),ax(:),av(:)
    real*8,allocatable::weights(:),cv(:),pm(:,:)
    integer,allocatable::saved_regions(:,:)
    logical::saved_probe
    complex*16::plus_sigma(3,3)
    integer::row,rr,zz,comp,k,jl,jr,u,save_indices(3),count_pml,sp
    real*8::qvariance(nr,nz,3),qpower(nr,nz,2),cell_species(nr,nz,2),cell_component(nr,nz,3)
    real*8::psource,pfull,pgeo,pgeo_cv,pcv,p_cv_source,p_species_cv(2),wz,wv
    real*8::pout,flux_left,flux_right,radial,wflux,er_mass,theta_mass
    complex*16::et,er,work_value,cut_cov_power(3)
    character*32::mode_str
    count_pml=0;if(quanboOpenBoundary==1)count_pml=quanboPmlEffectiveCells
    jl=max(2,count_pml+2);jr=min(nz-1,nz-count_pml-1)
    allocate(weights(3*nr*nz),cv(3*nr*nz),ax(3*nr*nz),av(3*nr*nz),pm(nr,nz))
    do rr=1,nr
      do zz=1,nz
        pm(rr,zz)=plasma_node_area(rr,zz)*dz/(2d0*pi)
        do comp=1,3
          row=3*((rr-1)*nz+zz)-3+comp
          weights(row)=rf_e_mass(rr,zz,comp);cv(row)=0d0
          if(comp/=3)then
            if(zz>=jl.and.zz<=jr)cv(row)=1d0
          else
            if(zz>=jl.and.zz<jr)cv(row)=1d0
            if(zz==jl-1.or.zz==jr)cv(row)=.5d0
          endif
        enddo
      enddo
    enddo
    ax=0d0
    do k=1,A_quanbo.nzmax
      row=A_quanbo.row(k)
      if(row<=3*nr*nz)ax(row)=ax(row)+A_quanbo.val(k)*solution(A_quanbo.col(k))
    enddo
    pfull=-pi/(om*mu0)*aimag(sum(conjg(solution(1:3*nr*nz))*weights*ax))
    pcv=-pi/(om*mu0)*aimag(sum(conjg(solution(1:3*nr*nz))*weights*cv*ax))
    psource=0d0;p_cv_source=0d0;p_species_cv=0d0
    do rr=1,nr
      do zz=1,nz
        do comp=1,3
          row=3*((rr-1)*nz+zz)-3+comp
          work_value=conjg(e_m(rr,zz,comp))*ja_m_nor(rr,zz,comp)*weights(row)
          psource=psource-pi*real(work_value,8)
          p_cv_source=p_cv_source-pi*real(work_value,8)*cv(row)
        enddo
        if(zz>=jl.and.zz<=jr)then
          p_species_cv=p_species_cv+pm(rr,zz)*power_depo_species_m(rr,zz,:,m)
        endif
      enddo
    enddo
    ! Evaluate geometry on this same field; restoring every changed global
    ! keeps the warm response and output independent of this diagnostic.
    saved_A=A_helicon;saved_ep=ep;saved_rhs=eq_b;saved_regions=FindRegion
    save_indices=(/ir,iz,Region/)
    ep=0d0;ep(:,:,1)=1d0;ep(:,:,5)=1d0;ep(:,:,9)=1d0
    saved_probe=rf_material_vacuum_probe;rf_material_vacuum_probe=.true.
    call set_A
    rf_material_vacuum_probe=saved_probe
    av=0d0
    do k=1,A_helicon.nzmax
      row=A_helicon.row(k)
      av(row)=av(row)+A_helicon.val(k)*solution(A_helicon.col(k))
    enddo
    pgeo=-pi/(om*mu0)*aimag(sum(conjg(solution(1:3*nr*nz))*weights*av))
    pgeo_cv=-pi/(om*mu0)*aimag(sum(conjg(solution(1:3*nr*nz))*weights*cv*av))
    A_helicon=saved_A;ep=saved_ep;eq_b=saved_rhs;FindRegion=saved_regions
    ir=save_indices(1);iz=save_indices(2);Region=save_indices(3)
    flux_left=0d0;flux_right=0d0
    do rr=1,nr
      radial=(min(r(nr),r(rr)+dr/2d0)**2-max(0d0,r(rr)-dr/2d0)**2)/2d0
      if(rr==2.and.rf_higher_odd(m))radial=radial+dr**2*(.5d0/dble(abs(m))-.375d0)
      et=.5d0*(e_m(rr,jl-1,2)+e_m(rr,jl,2))
      flux_left=flux_left-pi/mu0*radial*real(et*conjg(b_m(rr,jl-1,1)),8)
      et=.5d0*(e_m(rr,jr,2)+e_m(rr,jr+1,2))
      flux_right=flux_right-pi/mu0*radial*real(et*conjg(b_m(rr,jr,1)),8)
      if(rr==nr)cycle
      er_mass=(r(rr)+dr/2d0)*dr
      if(rr==1.and.rf_axisymmetric_cell_active(m))er_mass=2d0*er_mass
      if(rr==1.and.rf_higher_odd(m))er_mass=dble(abs(m))*er_mass
      er=.5d0*(e_m(rr,jl-1,1)+e_m(rr,jl,1))
      flux_left=flux_left+pi/mu0*er_mass*real(er*conjg(b_m(rr,jl-1,2)),8)
      er=.5d0*(e_m(rr,jr,1)+e_m(rr,jr+1,1))
      flux_right=flux_right+pi/mu0*er_mass*real(er*conjg(b_m(rr,jr,2)),8)
    enddo
    pout=flux_right-flux_left
    mode_str=rf_solve_file_label(m)
    open(newunit=u,file=trim(outputDir)//'compatible_power_m'//trim(mode_str)//'.dat',status='new')
    write(u,'(a,i0)')'mode=',m
    write(u,'(a,es25.16e3)')'source_W=',psource
    write(u,'(a,es25.16e3)')'matrix_total_work_W=',pfull
    write(u,'(a,es25.16e3)')'matrix_total_source_error_W=',psource-pfull
    write(u,'(a,es25.16e3)')'geometry_total_including_PML_W=',pgeo
    write(u,'(a,es25.16e3)')'material_total_including_PML_W=',pfull-pgeo
    write(u,'(a,es25.16e3)')'cv_left_face_z_m=',.5d0*(z(jl-1)+z(jl))
    write(u,'(a,es25.16e3)')'cv_right_face_z_m=',.5d0*(z(jr)+z(jr+1))
    write(u,'(a,es25.16e3)')'cv_source_W=',p_cv_source
    write(u,'(a,es25.16e3)')'cv_native_material_work_W=',pcv-pgeo_cv
    write(u,'(a,es25.16e3)')'cv_point_ion_work_W=',p_species_cv(1)
    write(u,'(a,es25.16e3)')'cv_point_electron_work_W=',p_species_cv(2)
    write(u,'(a,es25.16e3)')'cv_geometry_work_W=',pgeo_cv
    write(u,'(a,es25.16e3)')'cv_poynting_out_W=',pout
    write(u,'(a,es25.16e3)')'cv_native_balance_error_W=',p_cv_source-(pcv-pgeo_cv)-pout
    write(u,'(a,es25.16e3)')'cv_point_balance_error_W=',p_cv_source-sum(p_species_cv)-pout
    write(u,'(a,es25.16e3)')'cv_point_vs_native_material_W=',sum(p_species_cv)-(pcv-pgeo_cv)
    write(u,'(a,i0)')'cold_material_linear_quadrature=',1
    write(u,'(a,es25.16e3)')'linear_relative_residual=',fdfd_relative_residual_max
    close(u)
    open(newunit=u,file=trim(outputDir)//'compatible_fields_m'//trim(mode_str)//'.bin', &
      access='stream',form='unformatted',status='new')
    write(u)nr,nz,m,region9AuditVariant,count_pml
    write(u)om,mu0,i_now
    write(u)r,z,pm,e_m,e_int,ja_m_nor,b_m,jp_m,power_depo_species_m(:,:,:,m)
    close(u)
    qvariance=0d0;qpower=0d0
    do rr=1,nr-1
      do zz=1,nz
        if(rr>1)qvariance(rr,zz,1)=abs(e_m(rr,zz,1)-e_m(rr-1,zz,1))**2/12d0
        if(zz>1)qvariance(rr,zz,3)=abs(e_m(rr,zz,3)-e_m(rr,zz-1,3))**2/12d0
        do sp=1,2
          do comp=1,3
            qpower(rr,zz,sp)=qpower(rr,zz,sp)+pi*real(si_species(rr,zz,sp,comp,comp),8)*qvariance(rr,zz,comp)
          enddo
          if(rf_step_cut_node(rr,zz))then
            call rf_cutcell_covariance_power(rr,zz,si_species(rr,zz,sp,:,:),cut_cov_power)
            qpower(rr,zz,sp)=real(sum(cut_cov_power),8)
          endif
        enddo
      enddo
    enddo
    if(region9CutCellInterface>=4.or.rf_cell_material_active())then
      call region9_cell_cold_power(cell_species,cell_component,.false.)
      qpower=cell_species
      do sp=1,2
       do comp=1,3
        do k=1,3
         qpower(:,:,sp)=qpower(:,:,sp)-pi*real(conjg(e_int(:,:,comp))*si_species(:,:,sp,comp,k)*e_int(:,:,k),8)
        enddo
       enddo
      enddo
    endif
    if(rf_split_ion_plus_active())then
      do rr=1,nr
       do zz=1,nz
        plus_sigma=rf_ion_plus_sigma(rr,zz)
        qpower(rr,zz,1)=qpower(rr,zz,1)+pi*real(sum(conjg(e_int(rr,zz,:))* &
            matmul(plus_sigma,e_int(rr,zz,:))),8)
       enddo
      enddo
    endif
    if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
      qpower(:,:,1)=qpower(:,:,1)+regular_warm_density &
       -pi*real(sum(conjg(e_int)*regular_delta_current,dim=3),8)
    endif
    open(newunit=u,file=trim(outputDir)//'material_quadrature_m'//trim(mode_str)//'.bin', &
      access='stream',form='unformatted',status='new')
    write(u)nr,nz,m
    write(u)qpower
    close(u)
    write(*,'(a,i0,4(a,es12.4))')'COMPATIBLE DEVICE m=',m,': source=',psource, &
      ', point species CV=',sum(p_species_cv),', outward flux=',pout, &
      ', native balance error=',p_cv_source-(pcv-pgeo_cv)-pout
    flush(6)
end subroutine region9_device_audit

! Local-symbol Schur approximation only. The assembled A_quanbo and its
! full residual gate are untouched; this changes convergence, not the model.
subroutine region9_device_schur_csr(field_csr)
    use types,only:sparse_complex
    use the_whole_varibles,only:nr,nz,ep,eq_b,A_helicon,si,epson0,om,i,plasma_active_mask,region9CutCellInterface, &
        rf_cell_material_active,rf_weak_eplus_active,quanboIonSck2
    implicit none
    type(sparse_complex),intent(out)::field_csr
    type(sparse_complex)::saved_field
    complex*16,allocatable::saved_ep(:,:,:),saved_rhs(:),node_delta(:,:,:)
    complex*16::tensor(3,3)
    integer::rr,zz,a,b,variance_status,variance_length
    character*16::variance_env
    complex*16::cold_variance(nr,nz,4)
    logical,external::quanbo_paper_is_interior,quanbo_paper_axis_is_plasma,quanbo_paper_axis_mode_active
    saved_ep=ep;saved_rhs=eq_b
    saved_field.n=A_helicon.n;saved_field.nzmax=A_helicon.nzmax
    call move_alloc(A_helicon.row,saved_field.row)
    call move_alloc(A_helicon.col,saved_field.col)
    call move_alloc(A_helicon.val,saved_field.val)
    allocate(A_helicon.row(1),A_helicon.col(1),A_helicon.val(1))
    do rr=1,nr
      do zz=1,nz
        if(.not.plasma_active_mask(rr,zz))cycle
        call quanbo_conservative_schur_tensor(rr,zz,tensor)
        do a=1,3
          do b=1,3
            ep(rr,zz,3*(a-1)+b)=i*tensor(a,b)/(epson0*om)
            if(a==b)ep(rr,zz,3*(a-1)+b)=ep(rr,zz,3*(a-1)+b)+1d0
          enddo
        enddo
      enddo
    enddo
    call get_environment_variable('VASIMR_PRECONDITIONER_COLD_VARIANCE',variance_env, &
        length=variance_length,status=variance_status)
    if(region9CutCellInterface>=4.or.rf_cell_material_active())then
        ! A retains the cold cell Hodge plus a NODE warm delta. M must retain
        ! the same high-gradient cold principal part, not spread warm delta
        ! into a cell mass that is absent from the assembled Schur operator.
        node_delta=ep-saved_ep
        ep=saved_ep
        call region9_compatible_device_A
        do rr=1,nr
          do zz=1,nz
            if(rr==1)then
              if(region9CutCellInterface==6.or.region9CutCellInterface==8)node_delta(rr,zz,:)=0d0
              if(.not.(quanbo_paper_axis_is_plasma(zz).and.quanbo_paper_axis_mode_active(zz))) &
                node_delta(rr,zz,:)=0d0
            elseif(.not.quanbo_paper_is_interior(rr,zz))then
              node_delta(rr,zz,:)=0d0
            endif
          enddo
        enddo
        if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
          call quanbo_regular_local_mass(node_delta)
        else
          call region9_add_node_delta_mass(node_delta)
        endif
        deallocate(node_delta)
        if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
          write(*,*)'PRECONDITIONER: exact cold operator plus regular C-adjoint local response.'
        else
          write(*,*)'PRECONDITIONER: exact cold cell Hodge plus local NODE warm delta; A unchanged.'
        endif
        flush(6)
    elseif(variance_status==0.and.variance_length>0.and.trim(variance_env)=='1')then
        ! The true warm operator changes the node-mean susceptibility only;
        ! its 1/12 subcell variance remains the original cold material term.
        ! Match that principal high-gradient term in M, without changing A.
        cold_variance(:,:,1)=saved_ep(:,:,1)
        cold_variance(:,:,2)=saved_ep(:,:,9)
        cold_variance(:,:,3)=saved_ep(:,:,3)
        cold_variance(:,:,4)=saved_ep(:,:,7)
        call region9_compatible_device_A_core(cold_variance)
        write(*,*)'PRECONDITIONER: cold subcell variance retained; warm node-mean symbol only.'
        flush(6)
    else
        call region9_compatible_device_A
    endif
    if(quanboIonSck2==1)call quanbo_sck_add_field_preconditioner
    call region9_restore_main_axis(A_helicon,eq_b)
    field_csr.n=A_helicon.n;field_csr.nzmax=A_helicon.nzmax
    allocate(field_csr.row(field_csr.n+1),field_csr.col(field_csr.nzmax),field_csr.val(field_csr.nzmax))
    call coo_to_csr(A_helicon,field_csr)
    deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
    call move_alloc(saved_field.row,A_helicon.row)
    call move_alloc(saved_field.col,A_helicon.col)
    call move_alloc(saved_field.val,A_helicon.val)
    A_helicon.n=saved_field.n;A_helicon.nzmax=saved_field.nzmax
    ep=saved_ep;eq_b=saved_rhs
    write(*,*)'COMPATIBLE DEVICE: local-symbol warm Schur preconditioner (operator unchanged).'
    flush(6)
end subroutine

! Full coupled sparse LU, with 64-bit PARDISO indices and bounded OOC RAM.
! No auxiliary elimination approximation and no preconditioner are used.
subroutine region9_device_direct(A,x,rhs)
    use types,only:sparse_complex
    use the_whole_varibles,only:outputDir,m,quanboGmresTolerance,fdfd_relative_residual_max,rf_solve_file_label
    use hypic_platform, only: setenvqq
    implicit none
    type(sparse_complex),intent(inout)::A
    complex*16,intent(out)::x(A.n)
    complex*16,intent(in)::rhs(A.n)
    type(sparse_complex)::csr
    integer*8::pt(64),ip(64),maxfct,mnum,mtype,phase,n,nrhs,verbosity,err
    integer*8::minimum_kb,peak_ic_kb,j,k,entry,nnz64
    integer*8,allocatable::rows(:),cols(:),perm(:)
    integer*4::defaults(64),type32,u,env_status,env_len,analysis_only,core_mb
    complex*16,allocatable::ax(:),values(:)
    complex*16::v
    real*8::residual,rhsnorm
    logical::env_ok
    character*1024::name,prefix,env_value
    character*32::mode_str
    analysis_only=0;core_mb=10240
    call get_environment_variable('VASIMR_DIRECT_ANALYSIS_ONLY',env_value,length=env_len,status=env_status)
    if(env_status==0.and.env_len>0)read(env_value(1:env_len),*)analysis_only
    call get_environment_variable('MKL_PARDISO_OOC_MAX_CORE_SIZE',env_value,length=env_len,status=env_status)
    if(env_status==0.and.env_len>0)read(env_value(1:env_len),*)core_mb
    call findnzmax(A)
    allocate(csr.row(A.n+1),csr.col(A.nzmax),csr.val(A.nzmax))
    csr.n=A.n;csr.nzmax=A.nzmax
    call coo_to_csr(A,csr)
    n=int(csr.n,8);nnz64=int(csr.nzmax,8)
    allocate(rows(n+1),cols(nnz64),values(nnz64),perm(n))
    rows=int(csr.row,8);cols=int(csr.col(1:csr.nzmax),8);values=csr.val(1:csr.nzmax);perm=0_8
    deallocate(csr.row,csr.col,csr.val)
    ! Free the duplicate-rich COO storage before LU. Reconstruct the same
    ! summed matrix from the solved CSR after PARDISO releases its factors.
    deallocate(A.row,A.col,A.val)
    allocate(A.row(1),A.col(1),A.val(1));A.row=0;A.col=0;A.val=0d0;A.nzmax=0
    mode_str=rf_solve_file_label(m)
    prefix=trim(outputDir)//'direct_m'//trim(mode_str)
    env_ok=setenvqq('MKL_PARDISO_OOC_FILE_NAME='//trim(prefix))
    if(.not.env_ok)error stop 217
    pt=0_8;type32=13
    call pardisoinit(pt,type32,defaults)
    ip=int(defaults,8);ip(1)=1;ip(8)=10;ip(18)=-1;ip(19)=-1;ip(27)=1;ip(60)=2
    maxfct=1;mnum=1;mtype=13;nrhs=1;verbosity=0;x=0d0
    phase=11
    write(*,'(a,i0,a,i0,a,i0)')'DIRECT symbolic analysis: n=',n,', CSR nnz=',nnz64,', OOC core MB=',core_mb
    flush(6)
    call pardiso_64(pt,maxfct,mnum,mtype,phase,n,values,rows,cols,perm,nrhs,ip,verbosity,rhs,x,err)
    if(err/=0)then
        write(*,*)'DIRECT symbolic error=',err
        error stop 218
    endif
    minimum_kb=max(ip(15),ip(16)+ip(63));peak_ic_kb=max(ip(15),ip(16)+ip(17))
    name=trim(outputDir)//'direct_analysis_m'//trim(mode_str)//'.dat'
    open(newunit=u,file=trim(name),status='new')
    write(u,'(a,i0)')'unknowns=',n
    write(u,'(a,i0)')'CSR_nnz=',nnz64
    write(u,'(a,i0)')'symbolic_peak_KB=',ip(15)
    write(u,'(a,i0)')'symbolic_permanent_KB=',ip(16)
    write(u,'(a,i0)')'numeric_factor_KB=',ip(17)
    write(u,'(a,i0)')'LU_nnz=',ip(18)
    write(u,'(a,i0)')'factor_Mflop=',ip(19)
    write(u,'(a,i0)')'minimum_OOC_RAM_KB=',minimum_kb
    write(u,'(a,i0)')'peak_incore_RAM_KB=',peak_ic_kb
    write(u,'(a,i0)')'OOC_core_budget_MB=',core_mb
    write(u,'(a,i0)')'analysis_only=',analysis_only
    close(u)
    write(*,'(a,5i18)')'DIRECT analysis symbolic/permanent/factor/minOOC/LUnnz: ',ip(15),ip(16),ip(17),minimum_kb,ip(18)
    flush(6)
    if(analysis_only==1)then
        phase=-1
        call pardiso_64(pt,maxfct,mnum,mtype,phase,n,values,rows,cols,perm,nrhs,ip,verbosity,rhs,x,err)
        write(*,*)'DIRECT ANALYSIS ONLY COMPLETE: no field solution computed.'
        flush(6)
        stop 0
    endif
    if(minimum_kb>=int(core_mb,8)*1024_8)then
        write(*,*)'DIRECT minimum OOC RAM exceeds configured budget.'
        error stop 219
    endif
    phase=22;write(*,*)'DIRECT numerical sparse LU factorization started.';flush(6)
    call pardiso_64(pt,maxfct,mnum,mtype,phase,n,values,rows,cols,perm,nrhs,ip,verbosity,rhs,x,err)
    if(err/=0)then
        write(*,*)'DIRECT numerical factorization error=',err
        error stop 220
    endif
    phase=33;write(*,*)'DIRECT solve and refinement started.';flush(6)
    call pardiso_64(pt,maxfct,mnum,mtype,phase,n,values,rows,cols,perm,nrhs,ip,verbosity,rhs,x,err)
    if(err/=0)then
        write(*,*)'DIRECT solve error=',err
        error stop 221
    endif
    allocate(ax(n));rhsnorm=sqrt(sum(abs(rhs)**2))
    !$omp parallel do default(shared) private(j,entry,v) schedule(static)
    do j=1,n
        v=0d0
        do entry=rows(j),rows(j+1)-1
            v=v+values(entry)*x(cols(entry))
        enddo
        ax(j)=v
    enddo
    !$omp end parallel do
    residual=sqrt(sum(abs(ax-rhs)**2))/max(rhsnorm,tiny(1d0))
    fdfd_relative_residual_max=max(fdfd_relative_residual_max,residual)
    write(*,'(a,es24.16)')'DIRECT actual full residual=',residual;flush(6)
    name=trim(outputDir)//'direct_residual_m'//trim(mode_str)//'.dat'
    open(newunit=u,file=trim(name),status='new');write(u,'(a,es25.16e3)')'relative_residual=',residual;close(u)
    phase=-1
    call pardiso_64(pt,maxfct,mnum,mtype,phase,n,values,rows,cols,perm,nrhs,ip,verbosity,rhs,x,err)
    if(residual>quanboGmresTolerance)then
        write(*,*)'DIRECT residual failed unchanged acceptance gate.'
        error stop 222
    endif
    deallocate(A.row,A.col,A.val)
    allocate(A.row(nnz64),A.col(nnz64),A.val(nnz64));A.nzmax=int(nnz64,4)
    A.col=int(cols,4);A.val=values
    do j=1,n
        do entry=rows(j),rows(j+1)-1
            A.row(entry)=int(j,4)
        enddo
    enddo
end subroutine region9_device_direct

subroutine region9_device_checkpoint(solution,iterations,residual)
    use the_whole_varibles,only:nr,nz,m,outputDir
    implicit none
    complex*16,intent(in)::solution(*)
    integer,intent(in)::iterations
    real*8,intent(in)::residual
    integer::u
    character*32::mode_str
    write(mode_str,'(i0)')m
    open(newunit=u,file=trim(outputDir)//'iterative_checkpoint_m'//trim(mode_str)//'.bin', &
      access='stream',form='unformatted',status='replace')
    write(u)nr,nz,m,iterations,residual,solution(1:3*nr*nz)
    close(u)
end subroutine

! Reconstruct the original eight auxiliary responses for a saved electric
! field, one pole at a time. This is deposition postprocessing, not a new
! Maxwell solve. Each D_j is the exact original assembled auxiliary block.
subroutine region9_response_from_field(A,x,rhs,path)
    use types,only:sparse_complex
    use the_whole_varibles,only:nr,nz,m,outputDir,quanbo_fit_state_count,quanbo_paper_helmholtz_count, &
        quanbo_linear_iterations,fdfd_relative_residual_max
    use hypic_platform, only: setenvqq
    implicit none
    type(sparse_complex),intent(inout)::A
    complex*16,intent(out)::x(A.n)
    complex*16,intent(in)::rhs(A.n)
    character*(*),intent(in)::path
    type(sparse_complex)::csr
    integer::u,rr,zz,mm,it,base,nb,block,off,row,grow,k,col,count,phase,err
    integer::ip(64),maxfct,mnum,mtype,nrhs,verbose
    integer*8::pt(64)
    integer,allocatable::drw(:),dcl(:),perm(:),small_col(:)
    complex*16,allocatable::dv(:),db(:),dx(:),small_val(:)
    complex*16::v
    real*8::old_res,res,rn,rs
    character*64::suffix
    logical::ok
    base=3*nr*nz;x=0d0
    open(newunit=u,file=path,access='stream',form='unformatted',status='old',action='read')
    read(u)rr,zz,mm,it,old_res
    if(rr/=nr.or.zz/=nz.or.mm/=m)error stop 226
    read(u)x(1:base);close(u)
    call findnzmax(A)
    allocate(csr.row(A.n+1),csr.col(A.nzmax),csr.val(A.nzmax))
    csr.n=A.n;csr.nzmax=A.nzmax;call coo_to_csr(A,csr)
    allocate(small_col(csr.nzmax),small_val(csr.nzmax))
    small_col=csr.col(1:csr.nzmax);small_val=csr.val(1:csr.nzmax)
    call move_alloc(small_col,csr.col);call move_alloc(small_val,csr.val)
    deallocate(A.row,A.col,A.val)
    allocate(A.row(1),A.col(1),A.val(1));A.row=0;A.col=0;A.val=0d0;A.nzmax=0
    nb=(1+quanbo_paper_helmholtz_count)*nr*nz
    do block=1,quanbo_fit_state_count
        off=base+(block-1)*nb;count=0
        allocate(drw(nb+1),db(nb),dx(nb),perm(nb));drw(1)=1;db=0d0;dx=0d0;perm=0
        do row=1,nb
            grow=off+row
            do k=csr.row(grow),csr.row(grow+1)-1
                col=csr.col(k)
                if(col<=base)then
                    db(row)=db(row)-csr.val(k)*x(col)
                elseif(col>off.and.col<=off+nb)then
                    count=count+1
                elseif(abs(csr.val(k))>0d0)then
                    error stop 227
                endif
            enddo
            drw(row+1)=count+1
        enddo
        allocate(dcl(count),dv(count));count=0
        do row=1,nb
            grow=off+row
            do k=csr.row(grow),csr.row(grow+1)-1
                col=csr.col(k)
                if(col>off.and.col<=off+nb)then
                    count=count+1;dcl(count)=col-off;dv(count)=csr.val(k)
                endif
            enddo
        enddo
        pt=0_8;call pardisoinit(pt,13,ip);ip(1)=1;ip(60)=2;ip(8)=10
        write(suffix,'(a,i0,a,i0)')'response_m',m,'_pole',block
        ok=setenvqq('MKL_PARDISO_OOC_FILE_NAME='//trim(outputDir)//trim(suffix))
        if(.not.ok)error stop 228
        maxfct=1;mnum=1;mtype=13;nrhs=1;verbose=0;phase=13
        write(*,'(a,i0)')'DEPOSITION RESPONSE: restoring exact pole ',block;flush(6)
        call pardiso(pt,maxfct,mnum,mtype,phase,nb,dv,drw,dcl,perm,nrhs,ip,verbose,db,dx,err)
        if(err/=0)then
            write(*,*)'DEPOSITION auxiliary response error=',block,err
            error stop 229
        endif
        x(off+1:off+nb)=dx
        phase=-1
        call pardiso(pt,maxfct,mnum,mtype,phase,nb,dv,drw,dcl,perm,nrhs,ip,verbose,db,dx,err)
        deallocate(drw,dcl,dv,db,dx,perm)
    enddo
    rn=sum(abs(rhs)**2);rs=0d0
    do row=1,A.n
        v=0d0
        do k=csr.row(row),csr.row(row+1)-1
            v=v+csr.val(k)*x(csr.col(k))
        enddo
        rs=rs+abs(v-rhs(row))**2
    enddo
    res=sqrt(rs/max(rn,tiny(1d0)))
    fdfd_relative_residual_max=max(fdfd_relative_residual_max,res)
    quanbo_linear_iterations=it
    deallocate(A.row,A.col,A.val);allocate(A.row(csr.nzmax),A.col(csr.nzmax),A.val(csr.nzmax))
    A.nzmax=csr.nzmax;A.col=csr.col;A.val=csr.val
    do row=1,A.n
        A.row(csr.row(row):csr.row(row+1)-1)=row
    enddo
    open(newunit=u,file=trim(outputDir)//'response_only_info.dat',status='new')
    write(u,'(a)')'kind=intermediate_deposition_response_only'
    write(u,'(a,i0)')'source_iteration=',it
    write(u,'(a,es25.16e3)')'source_recorded_residual=',old_res
    write(u,'(a,es25.16e3)')'reconstructed_full_residual=',res
    close(u)
    write(*,'(a,i0,a,es12.4)')'DEPOSITION response restored; source iteration=',it,', full residual=',res
    flush(6)
end subroutine

logical function region9_passive_termination()
    use the_whole_varibles,only:region9AuditVariant,quanboOpenBoundary
    implicit none
    logical,save::initialized=.false.,enabled=.false.
    character*32::value
    integer::status,nchar
    if(.not.initialized)then
        call get_environment_variable('VASIMR_PASSIVE_TERMINATION',value,length=nchar,status=status)
        if(status==0.and.nchar>0)enabled=trim(value)=='1'
        initialized=.true.
    endif
    region9_passive_termination=enabled.and.region9AuditVariant==7.and.quanboOpenBoundary==1
end function

complex*16 function region9_absorber_epsilon(x)
    implicit none
    real*8,intent(in)::x
    real*8,external::region9_absorber_profile
    region9_absorber_epsilon=dcmplx(1d0,region9_absorber_profile(x,1))
end function

complex*16 function region9_absorber_mu(x)
    implicit none
    real*8,intent(in)::x
    real*8,external::region9_absorber_profile
    region9_absorber_mu=dcmplx(1d0,region9_absorber_profile(x,2))
end function

real*8 function region9_absorber_profile(x,kind)
    use the_whole_varibles,only:nz,quanboPmlEffectiveCells
    use,intrinsic::ieee_arithmetic,only:ieee_is_finite
    implicit none
    real*8,intent(in)::x
    integer,intent(in)::kind
    logical,external::region9_passive_termination
    logical,save::initialized=.false.
    real*8,save::gamma(2)=(/1d7,10d0/)
    real*8::depth
    character*64::value
    integer::status,nchar,io,k
    region9_absorber_profile=0d0
    if(.not.region9_passive_termination())return
    if(.not.initialized)then
        do k=1,2
            if(k==1)then
                call get_environment_variable('VASIMR_PASSIVE_EPS_IMAG',value,length=nchar,status=status)
            else
                call get_environment_variable('VASIMR_PASSIVE_MU_IMAG',value,length=nchar,status=status)
            endif
            if(status==0.and.nchar>0)then
                read(value,*,iostat=io)gamma(k)
                if(io/=0)error stop 219
            endif
            if(.not.ieee_is_finite(gamma(k)).or.gamma(k)<0d0)error stop 219
        enddo
        write(*,'(a,2es14.5)')'PASSIVE TERMINATION: real coordinates; max added Im(eps), Im(mu)=',gamma
        initialized=.true.
    endif
    if(quanboPmlEffectiveCells<=0)return
    depth=max((1d0+dble(quanboPmlEffectiveCells)-x)/dble(quanboPmlEffectiveCells), &
        (x-dble(nz-quanboPmlEffectiveCells))/dble(quanboPmlEffectiveCells),0d0)
    depth=min(1d0,depth)
    ! Add positive isotropic loss to vacuum epsilon/mu, not multiply the
    ! indefinite plasma tensor. Physical susceptibility and core are unchanged.
    region9_absorber_profile=gamma(kind)*depth**4
end function

subroutine region9_cell_cold_power(node_species,node_component,write_output)
    use the_whole_varibles,only:nr,nz,rf_cell_trace,e_m,si_species,pi,plasma_node_rz_weight, &
        m,outputDir,om,epson0,mu0,i_now,r,z,region9CutCellInterface, &
        rf_split_ion_plus_active,rf_ion_plus_sigma,quanboPhysicsLevel,e_int,rf_weak_eplus_active, &
        rf_cell_material_active,rf_cell_species_sigma,rf_solve_file_label,rf_higher_odd
    implicit none
    real*8,intent(out)::node_species(nr,nz,2),node_component(nr,nz,3)
    logical,intent(in)::write_output
    real*8,allocatable::qp(:,:,:,:)
    complex*16,allocatable::egout(:,:,:,:)
    integer::rr,zz,gx,gy,gq,cols(8),ra(4),za(4),a,b,k,t,sp,ri,zi,node,u
    real*8::xi,eta,nw(4),volume,vnode,pcomp(3),g(2),ion_component(nr,nz,3)
    complex*16::shape(3,8),ef(3),tensor(3,3),current(3)
    logical::inside
    character*32::mode_text
    node_species=0d0;node_component=0d0
    if(write_output)then
      allocate(qp(nr-1,nz-1,4,2),egout(nr-1,nz-1,4,3));qp=0d0;egout=0d0
    endif
    g=(/-.57735026918962576451d0,.57735026918962576451d0/)
    do rr=1,nr-1
     do zz=1,nz-1
      ra=(/rr,rr+1,rr,rr+1/);za=(/zz,zz,zz+1,zz+1/)
      do gx=1,2
       do gy=1,2
        gq=2*(gx-1)+gy
        xi=(1d0+g(gx))/2d0;eta=(1d0+g(gy))/2d0
        if(rr==1.and.rf_higher_odd(m))xi=xi**(1d0/dble(abs(m)))
          call rf_cell_trace(rr,zz,xi,eta,cols,shape,nw,volume,inside)
          if(rr==1.and.rf_higher_odd(m))volume=volume/(abs(m)*xi**(abs(m)-1))
        ef=0d0
        do k=1,8
         node=(cols(k)-1)/3
         ef=ef+shape(:,k)*e_m(node/nz+1,mod(node,nz)+1,mod(cols(k)-1,3)+1)
        enddo
        if(write_output)egout(rr,zz,gq,:)=ef
        if(.not.inside)cycle
        ri=rr;if(xi>.5d0)ri=rr+1
        zi=zz;if(eta>.5d0)zi=zz+1
        do sp=1,2
         if(region9CutCellInterface>=5.and.sp==1)cycle
         if(rf_cell_material_active())then
          tensor=rf_cell_species_sigma(rr,zz,nw,sp)
         else
          tensor=0d0
          do t=1,4
           tensor=tensor+nw(t)*si_species(ra(t),za(t),sp,:,:)
          enddo
         endif
         if(sp==1.and..not.rf_cell_material_active().and.rf_split_ion_plus_active())then
          do t=1,4
           tensor=tensor-nw(t)*rf_ion_plus_sigma(ra(t),za(t))
          enddo
         endif
         current=matmul(tensor,ef)
         pcomp=pi*volume*real(conjg(ef)*current,8)
         node_species(ri,zi,sp)=node_species(ri,zi,sp)+sum(pcomp)
         node_component(ri,zi,:)=node_component(ri,zi,:)+pcomp
         if(write_output)qp(rr,zz,gq,sp)=sum(pcomp)
        enddo
       enddo
      enddo
     enddo
    enddo
    do rr=1,nr
     do zz=1,nz
      vnode=plasma_node_rz_weight(rr,zz)
      if(vnode<=0d0)cycle
      node_species(rr,zz,:)=node_species(rr,zz,:)/vnode
      node_component(rr,zz,:)=node_component(rr,zz,:)/vnode
     enddo
    enddo
    if(rf_split_ion_plus_active().and.quanboPhysicsLevel==0)then
      ion_component=0d0
      do rr=1,nr
       do zz=1,nz
        tensor=rf_ion_plus_sigma(rr,zz)
        ion_component(rr,zz,:)=pi*real(conjg(e_int(rr,zz,:))*matmul(tensor,e_int(rr,zz,:)),8)
       enddo
      enddo
      if(rf_weak_eplus_active())call quanbo_regular_cold_work(ion_component)
      node_species(:,:,1)=node_species(:,:,1)+sum(ion_component,dim=3)
      node_component=node_component+ion_component
      if(write_output)then
        mode_text=rf_solve_file_label(m)
        open(newunit=u,file=trim(outputDir)//'material_cold_plus_node_m'//trim(mode_text)//'.bin', &
          access='stream',form='unformatted',status='new')
        write(u)nr,nz,m
        write(u)sum(ion_component,dim=3)
        close(u)
      endif
    endif
    if(region9CutCellInterface>=5)then
      call region9_ion_node_power(ion_component)
      node_species(:,:,1)=sum(ion_component,dim=3)
      node_component=node_component+ion_component
    endif
    if(write_output)then
      mode_text=rf_solve_file_label(m)
      open(newunit=u,file=trim(outputDir)//'material_cell_gauss_m'//trim(mode_text)//'.bin', &
        access='stream',form='unformatted',status='new')
      write(u)nr,nz,m,4
      write(u)om,epson0,mu0,i_now
      write(u)r,z,qp,egout
      close(u);deallocate(qp,egout)
      if(region9CutCellInterface>=5)then
        open(newunit=u,file=trim(outputDir)//'material_ion_cold_node_m'//trim(mode_text)//'.bin', &
          access='stream',form='unformatted',status='new')
        write(u)nr,nz,m
        write(u)node_species(:,:,1)
        close(u)
      endif
    endif
end subroutine

subroutine region9_add_node_delta_mass(delta_ep)
    use the_whole_varibles,only:nr,nz,om,epson0,mu0,pi,dz,A_helicon, &
        rf_material_trace,rf_row_mass,plasma_node_area
    implicit none
    complex*16,intent(in)::delta_ep(nr,nz,9)
    integer::rr,zz,a,b,na,nb,ca(4),cb(4),u,v
    complex*16::wa(4),wb(4),factor
    real*8::volume
    do rr=1,nr-1
     do zz=1,nz
      volume=plasma_node_area(rr,zz)*dz/(2d0*pi)
      if(volume<=0d0)cycle
      do a=1,3
       call projected_trace(rr,zz,a,na,ca,wa)
       do b=1,3
        factor=-om*om*epson0*mu0*volume*delta_ep(rr,zz,3*(a-1)+b)
        if(abs(factor)==0d0)cycle
        call projected_trace(rr,zz,b,nb,cb,wb)
        do u=1,na
         do v=1,nb
          call setTriplet(ca(u),cb(v),factor*conjg(wa(u))*wb(v)/rf_row_mass(ca(u)),A_helicon)
         enddo
        enddo
       enddo
      enddo
     enddo
    enddo
    call findnzmax(A_helicon)
contains
    subroutine projected_trace(rr,zz,comp,n,cols,weights)
      integer,intent(in)::rr,zz,comp
      integer,intent(out)::n,cols(4)
      complex*16,intent(out)::weights(4)
      integer::n0,c0(2),k,t,nt,ct(2)
      complex*16::w0(2),wt(2)
      call rf_material_trace(rr,zz,comp,n0,c0,w0)
      n=0;cols=0;weights=0d0
      do k=1,n0
       call region9_device_trace(c0(k),nt,ct,wt)
       do t=1,nt
        n=n+1;if(n>4)error stop 251
        cols(n)=ct(t);weights(n)=w0(k)*wt(t)
       enddo
      enddo
    end subroutine
end subroutine

subroutine region9_ion_node_power(component)
    use the_whole_varibles,only:nr,nz,e_m,e_int,si_species,pi, &
        plasma_node_rz_weight,rf_step_cut_node,rf_cutcell_covariance_power
    implicit none
    real*8,intent(out)::component(nr,nz,3)
    real*8::variance(3)
    complex*16::covpower(3)
    integer::rr,zz,a,b
    component=0d0
    do rr=1,nr-1
     do zz=1,nz
      if(plasma_node_rz_weight(rr,zz)<=0d0)cycle
      do a=1,3
       do b=1,3
        component(rr,zz,a)=component(rr,zz,a)+pi*real(conjg(e_int(rr,zz,a))* &
          si_species(rr,zz,1,a,b)*e_int(rr,zz,b),8)
       enddo
      enddo
      if(rf_step_cut_node(rr,zz))then
        call rf_cutcell_covariance_power(rr,zz,si_species(rr,zz,1,:,:),covpower)
        component(rr,zz,:)=component(rr,zz,:)+real(covpower,8)
      else
        variance=0d0
        if(rr>1)variance(1)=abs(e_m(rr,zz,1)-e_m(rr-1,zz,1))**2/12d0
        if(zz>1)variance(3)=abs(e_m(rr,zz,3)-e_m(rr,zz-1,3))**2/12d0
        do a=1,3
         component(rr,zz,a)=component(rr,zz,a)+pi*real(si_species(rr,zz,1,a,a),8)*variance(a)
        enddo
      endif
     enddo
    enddo
end subroutine

! Restore the STRONG Region==10 equations from main 3f9c8d6.
! This is deliberately not a new Galerkin/natural boundary condition.
subroutine region9_restore_main_axis(A,rhs)
 use types,only:sparse_complex
 use the_whole_varibles,only:nr,nz,dr,m,i,region9CutCellInterface,switch_r_0_boundary,switch_boundary_half_variables
 implicit none
 type(sparse_complex),intent(inout)::A
 complex*16,intent(inout)::rhs(*)
 integer::k,nkeep,row,zz,comp,er,et,ez
 real*8::axis_bc_scale
 if(region9CutCellInterface/=8)return
 if(abs(m)/=1.or.switch_r_0_boundary/=1.or.switch_boundary_half_variables/=1) &
  error stop 'legacy axis requires the original |m|=1 mode-1 staggered boundary'
 axis_bc_scale=1d0/(dr*dr)
 nkeep=0
 do k=1,A.nzmax
  row=A.row(k)
  if(row>=1.and.row<=3*nz)then
   zz=(row-1)/3+1
   if(zz>1.and.zz<nz)cycle
  endif
  nkeep=nkeep+1
  A.row(nkeep)=A.row(k);A.col(nkeep)=A.col(k);A.val(nkeep)=A.val(k)
 enddo
 A.nzmax=nkeep
 do zz=2,nz-1
  er=3*zz-2;et=er+1;ez=er+2
  call setTriplet(er,er,dcmplx(axis_bc_scale,0d0),A)
  call setTriplet(er,er+3*nz,dcmplx(-axis_bc_scale,0d0),A)
  call setTriplet(et,et,axis_bc_scale*dble(m)*i,A)
  call setTriplet(et,er,dcmplx(1.5d0*axis_bc_scale,0d0),A)
  call setTriplet(et,er+3*nz,dcmplx(-.5d0*axis_bc_scale,0d0),A)
  call setTriplet(ez,ez,(1d0,0d0),A)
  rhs(er:ez)=0d0
 enddo
end subroutine

! Dev-only source fixture: preserve a fixed current reconstruction while
! refining r or z. Native antenna construction remains the default.
subroutine region9_load_test_current
 use the_whole_varibles,only:nr,nz,m,r,z,ja_m_nor,dev_rf_jz_snapshot,dev_Only4CalE,rf_regular_pole_active
 implicit none
 integer::u,nri,nzi,mi,zz,status
 real*8,allocatable::ri(:),zi(:),jr(:,:),ji(:,:)
 if(dev_Only4CalE/=1.or..not.rf_regular_pole_active())error stop 'Frozen current is restricted to dev-only regular-pole RF validation'
 open(newunit=u,file=trim(dev_rf_jz_snapshot),status='old',action='read',iostat=status)
 if(status/=0)error stop 'Cannot open frozen current fixture'
 read(u,*,iostat=status)nri,nzi,mi
 if(status/=0.or.nri/=nr.or.nzi/=nz.or.mi/=m)error stop 'Frozen current mode/mesh mismatch'
 allocate(ri(nr),zi(nz),jr(nr,nz),ji(nr,nz))
 read(u,*)ri;read(u,*)zi
 if(maxval(abs(ri-r))>1d-12.or.maxval(abs(zi-z))>1d-12)error stop 'Frozen current coordinates mismatch'
 do zz=1,nz
  read(u,*)jr(:,zz)
 enddo
 do zz=1,nz
  read(u,*)ji(:,zz)
 enddo
 close(u)
 ja_m_nor(:,:,3)=cmplx(jr,ji,kind=8)
 write(*,'(a)')'DEV frozen Jz source: '//trim(dev_rf_jz_snapshot)
 deallocate(ri,zi,jr,ji)
end subroutine

subroutine region9_add_cold_plus_node
 use the_whole_varibles,only:nr,nz,omc2,A_helicon,plasma_node_rz_weight,rf_row_mass,rf_ion_plus_chi,rf_weak_eplus_active,om
 implicit none
 integer::rr,zz,n,cols(5),aa,bb
 complex*16::weights(5),factor
 if(rf_weak_eplus_active().and.abs(om)>tiny(1d0))then
  call quanbo_regular_add_cold_plus
  return
 endif
 do rr=1,nr-1
  do zz=1,nz
   call region9_device_eplus_trace(rr,zz,n,cols,weights)
   factor=-omc2*plasma_node_rz_weight(rr,zz)*rf_ion_plus_chi(rr,zz)
   do aa=1,n
    do bb=1,n
     call setTriplet(cols(aa),cols(bb),factor*conjg(weights(aa))*weights(bb)/rf_row_mass(cols(aa)),A_helicon)
    enddo
   enddo
  enddo
 enddo
end subroutine
