subroutine solve_rf_field
    use the_whole_varibles
    implicit none

    if(fdfdConservativeInterface==3)then
        call maxwell_rf_fd_repair
        return
    endif
    select case(solverType)
    case(0)
        call maxwell_FDFD
    case(1)
        call maxwell_quanbo_cyl
    case default
        write(*,*) 'FATAL ERROR: unsupported solverType = ',solverType
        error stop 120
    end select
end subroutine solve_rf_field


subroutine maxwell_quanbo_cyl
    use the_whole_varibles
    implicit none
    integer*4 :: requested_dielectric,requested_z_boundary

    requested_dielectric=iswitch_dielectric
    requested_z_boundary=switch_z_boundary
    iswitch_dielectric=1
    ! The physical/PML interface is an ordinary interior plane.  Only the far
    ! end of the added layer is truncated, with the historical PEC end row.
    if(quanboOpenBoundary==1)switch_z_boundary=1
    call quanbo_validate_and_record_pml
    if(maxwellcount==0 .and. quanboOpenBoundary==1)then
        write(*,'(a,i0,a,i0,a,es10.3)') 'QuanBO-CYL: unified two-sided axial PML: ', &
            quanboPmlEffectiveCells,' cells, polynomial order ',quanboPmlOrder, &
            ', max Im(s_z)=',quanboPmlStrength
        if(quanboPmlEffectiveCells/=quanboPmlCells)then
            write(*,'(a,i0,a,es10.3,a)') 'QuanBO-CYL: requested ',quanboPmlCells, &
                ' cells capped by max physical thickness ',quanboPmlMaxThickness,' m.'
        endif
    endif

    select case(quanboPhysicsLevel)
    case(0)
        if(maxwellcount==0)then
            write(*,'(a)') 'QuanBO-CYL: validated Level 0 cold-plasma Maxwell solve.'
            if(quanboOpenBoundary/=1)then
                write(*,'(a)') 'QuanBO-CYL: legacy axial boundary retained for exact regression.'
            endif
            if(requested_dielectric/=1)then
                write(*,'(a,i0,a)') 'QuanBO-CYL: requested dielectric model ',requested_dielectric, &
                    ' is intentionally replaced by cold model 1 at Level 0.'
            endif
        endif
        call maxwell_FDFD
    case(1)
        call maxwell_quanbo_cyl_level1
    case(2)
        call maxwell_quanbo_cyl_level2
    case(3)
        call maxwell_quanbo_cyl_paper_eplus
    case default
        write(*,*) 'FATAL ERROR: unvalidated QuanBO-CYL physics level = ',quanboPhysicsLevel
        error stop 121
    end select

    iswitch_dielectric=requested_dielectric
    switch_z_boundary=requested_z_boundary
end subroutine maxwell_quanbo_cyl


subroutine maxwell_quanbo_cyl_level1
    use the_whole_varibles
    implicit none
    integer*4 :: base_unknowns
    real*8 :: axis_regularity_numerator,axis_regularity_denominator
    complex*16, allocatable :: quanbo_rhs(:),quanbo_solution(:)

    call find_func_cputime_1_of_2
    if(iswitch_RF2==1 .and. mod(maxwellcount,2)==1)then
        om=2.0d0*pi*frequency2
    else
        om=2.0d0*pi*frequency
    endif
    omc2=(om/c)**2
    iom=i*om*mu0

    if(dev_Only4CalE==1)call dev_FDFD_pre
    call find_Dielectric_tensor
    call set_0
    call quanbo_read_fit_file
    call quanbo_validate_level1_background

    if(maxwellcount==0)then
        write(*,'(a,i0,a)') 'QuanBO-CYL: Level 1 ion n=+1 response with ', &
            quanbo_fit_state_count,' second-order auxiliary states.'
        write(*,'(a,2es12.4)') 'QuanBO-CYL: validated kappa band = ', &
            quanbo_fit_kappa_min,quanbo_fit_kappa_max
        write(*,'(a)') 'QuanBO-CYL: Level 1 scope is uniform Bz, uniform Ti_parallel, and U_parallel=0.'
    endif

    base_unknowns=3*nr*nz
    quanbo_auxiliary_peak=0.0d0
    quanbo_delta_current_peak=0.0d0
    quanbo_linear_iterations=0
    quanbo_preconditioned_residual=0.0d0
    axis_regularity_numerator=0.0d0
    axis_regularity_denominator=0.0d0
    do m=m_start,m_end,m_delta
        m_real=dble(m)
        im=dcmplx(0.0d0,1.0d0)*m
        call antenna(.true.)
        call calculate_antenna_source_norm
        call set_eq_b
        call set_A
        call do_reallocate
        call quanbo_assemble_level1_matrix

        allocate(quanbo_rhs(A_quanbo.n),quanbo_solution(A_quanbo.n))
        quanbo_rhs=(0.0d0,0.0d0)
        quanbo_solution=(0.0d0,0.0d0)
        quanbo_rhs(1:base_unknowns)=eq_b
        call quanbo_solve_linear_system(A_quanbo,quanbo_solution,quanbo_rhs)
        quanbo_auxiliary_peak=max(quanbo_auxiliary_peak, &
            maxval(abs(quanbo_solution(base_unknowns+1:A_quanbo.n))))
        if(maxwellcount==0)then
            write(*,'(a,i4,2(a,es12.4))') 'QuanBO-CYL mode ',m, &
                ': max|E dof|=',maxval(abs(quanbo_solution(1:base_unknowns))), &
                ', max|psi|=',maxval(abs(quanbo_solution(base_unknowns+1:A_quanbo.n)))
        endif
        eq_xlast(m,:)=quanbo_solution(1:base_unknowns)
        call totalsolve
        call quanbo_apply_level1_current_and_power(quanbo_solution)
        call accumulate_axis_regularity(axis_regularity_numerator,axis_regularity_denominator)
        deallocate(quanbo_rhs,quanbo_solution)
        deallocate(A_quanbo.row,A_quanbo.col,A_quanbo.val)
    enddo

    if(axis_regularity_denominator>tiny(1.0d0))then
        fdfd_axis_regularity_relative_error=sqrt( &
            axis_regularity_numerator/axis_regularity_denominator)
    else
        fdfd_axis_regularity_relative_error=0.0d0
    endif
    call quanbo_rebuild_power_ledger
    call update_and_calculate
    call record_antenna_source_history
    maxwellcount=maxwellcount+1
    call record_loading_history(2)
    call record_dielectric_health_history
    call quanbo_record_health_history
    if(dev_Only4CalE==1)call dev_FDFD_post
    call find_func_cputime_2_of_2(func_time(9))
end subroutine maxwell_quanbo_cyl_level1


subroutine maxwell_quanbo_cyl_level2
    use the_whole_varibles
    implicit none
    integer*4 :: base_unknowns,response_state_count,saved_statistic_ready
    real*8 :: axis_regularity_numerator,axis_regularity_denominator
    complex*16, allocatable :: quanbo_rhs(:),quanbo_solution(:)
    integer*4, external :: quanbo_level2_response_state_count

    call find_func_cputime_1_of_2
    if(iswitch_RF2==1 .and. mod(maxwellcount,2)==1)then
        om=2.0d0*pi*frequency2
    else
        om=2.0d0*pi*frequency
    endif
    omc2=(om/c)**2
    iom=i*om*mu0

    if(dev_Only4CalE==1)call dev_FDFD_pre
    call find_Dielectric_tensor
    ! A frozen field-only replay needs two distinct pieces of the final PIC
    ! state: the local moment fields used above by the dielectric tensor, and
    ! the scalar U_parallel/Ti_parallel closure recorded in the run history.
    ! Setting RequireStatisticalIonClosure=0 selects the latter from the NML
    ! without discarding the local snapshot moments from find_Dielectric_tensor.
    if(dev_Only4CalE==1 .and. dev_fdfd_moment_override==1 .and. &
        quanboRequireStatisticalIonClosure==0)then
        saved_statistic_ready=statistic_ready
        statistic_ready=0
        call quanbo_prepare_level2_ion_closure
        statistic_ready=saved_statistic_ready
    else
        call quanbo_prepare_level2_ion_closure
    endif
    call set_0
    call quanbo_read_fit_bank_file
    if(iswitch_electron_landau==1)call quanbo_read_electron_landau_fit_file
    quanbo_detuning_outside_fit=0
    quanbo_kappa_outside_fit=0
    quanbo_actual_detuning_min=0.0d0
    quanbo_actual_detuning_max=0.0d0
    call quanbo_validate_level2_background
    response_state_count=quanbo_level2_response_state_count()

    if(maxwellcount==0)then
        write(*,'(a,i0,a,i0,a)') 'QuanBO-CYL: Level 2 nonuniform circular response with ', &
            quanbo_fit_state_count,' fitted states and ',response_state_count, &
            ' assembled second-order response states.'
        if(iswitch_kinetic_Eminus==1)then
            write(*,'(a)') 'QuanBO-CYL: independent kinetic Eminus (n=-1) channel enabled.'
        else
            write(*,'(a)') 'QuanBO-CYL: Eminus remains in the cold collisional tensor.'
        endif
        if(iswitch_electron_landau==1)then
            write(*,'(a,i0,a)') 'QuanBO-CYL: collisional electron parallel Landau closure enabled with ', &
                quanbo_electron_fit_state_count,' second-order auxiliary states.'
            if(quanboElectronCollisionFractionOverride>=0.0d0)then
                write(*,'(a,es12.4)') 'QuanBO-CYL: constant electron nu/omega override=', &
                    quanboElectronCollisionFractionOverride
            endif
        else
            write(*,'(a)') 'QuanBO-CYL: electron parallel response remains cold and collisional.'
        endif
        if(quanboFullAccess==1)then
            write(*,'(a)') 'QuanBO-CYL: FULL_ACCESS extrapolation mode is enabled.'
            write(*,'(a)') 'QuanBO-CYL: detuning/kappa box stops become warnings; all other gates remain active.'
        endif
        write(*,'(a,3es12.4)') 'QuanBO-CYL: Delta_min,Delta_max,nu/omega = ', &
            quanbo_fit_detuning_min,quanbo_fit_detuning_max, &
            quanbo_fit_collision_fraction
        write(*,'(a,es12.4)') 'QuanBO-CYL: fitted kappa maximum = ', &
            quanbo_fit_kappa_max
        if(quanboAssumeZeroParallelFlow==1)then
            write(*,'(a)') 'QuanBO-CYL: Level 2 uses the exact legacy U_parallel=0 path.'
        elseif(quanbo_ion_closure_from_statistics==1)then
            write(*,'(a,i0,2(a,es12.4))') 'QuanBO-CYL: PIC-weighted ion closure from ', &
                quanbo_ion_closure_node_count,' nodes, U_parallel=', &
                quanbo_ion_closure_parallel_flow,' m/s, Ti_parallel=', &
                quanbo_ion_closure_parallel_temperature
        else
            write(*,'(a,es12.4,a,es12.4)') 'QuanBO-CYL: startup/fallback U_parallel=', &
                quanbo_ion_closure_parallel_flow,' m/s, Ti_parallel=', &
                quanbo_ion_closure_parallel_temperature
        endif
    endif

    base_unknowns=3*nr*nz
    quanbo_auxiliary_peak=0.0d0
    quanbo_delta_current_peak=0.0d0
    quanbo_linear_iterations=0
    quanbo_preconditioned_residual=0.0d0
    quanbo_kappa_rms_max=0.0d0
    quanbo_out_of_band_energy_bound_max=0.0d0
    quanbo_electron_kappa_rms_max=0.0d0
    quanbo_electron_out_of_band_energy_bound_max=0.0d0
    axis_regularity_numerator=0.0d0
    axis_regularity_denominator=0.0d0
    do m=m_start,m_end,m_delta
        m_real=dble(m)
        im=dcmplx(0.0d0,1.0d0)*m
        call antenna(.true.)
        call calculate_antenna_source_norm
        call set_eq_b
        call set_A
        call do_reallocate
        call quanbo_assemble_level2_matrix

        allocate(quanbo_rhs(A_quanbo.n),quanbo_solution(A_quanbo.n))
        quanbo_rhs=(0.0d0,0.0d0)
        quanbo_solution=(0.0d0,0.0d0)
        quanbo_rhs(1:base_unknowns)=eq_b
        call quanbo_solve_linear_system(A_quanbo,quanbo_solution,quanbo_rhs)
        quanbo_auxiliary_peak=max(quanbo_auxiliary_peak, &
            maxval(abs(quanbo_solution(base_unknowns+1:A_quanbo.n))))
        if(maxwellcount==0)then
            write(*,'(a,i4,2(a,es12.4))') 'QuanBO-CYL L2 mode ',m, &
                ': max|E dof|=',maxval(abs(quanbo_solution(1:base_unknowns))), &
                ', max|psi|=',maxval(abs(quanbo_solution(base_unknowns+1:A_quanbo.n)))
        endif
        eq_xlast(m,:)=quanbo_solution(1:base_unknowns)
        call totalsolve
        call quanbo_audit_level2_parallel_spectrum
        if(iswitch_electron_landau==1)call quanbo_audit_electron_parallel_spectrum
        call quanbo_apply_level2_current_and_power(quanbo_solution)
        if(iswitch_electron_landau==1)then
            call quanbo_apply_level2_electron_current_and_power(quanbo_solution)
        endif
        call accumulate_axis_regularity(axis_regularity_numerator,axis_regularity_denominator)
        deallocate(quanbo_rhs,quanbo_solution)
        deallocate(A_quanbo.row,A_quanbo.col,A_quanbo.val)
    enddo

    if(axis_regularity_denominator>tiny(1.0d0))then
        fdfd_axis_regularity_relative_error=sqrt( &
            axis_regularity_numerator/axis_regularity_denominator)
    else
        fdfd_axis_regularity_relative_error=0.0d0
    endif
    if(quanbo_out_of_band_energy_bound_max> &
        quanboMaxOutOfBandEnergyFraction)then
        quanbo_kappa_outside_fit=1
        if(quanboFullAccess==1)then
            write(*,*) 'WARNING: full_access accepts ion kappa-band extrapolation.'
        else
            write(*,*) 'FATAL ERROR: Level-2 solution exceeds the fitted kappa-band energy gate.'
        endif
        write(*,*) 'upper bound, allowed fraction = ', &
            quanbo_out_of_band_energy_bound_max,quanboMaxOutOfBandEnergyFraction
        if(quanboFullAccess/=1)error stop 150
    endif
    if(quanbo_electron_out_of_band_energy_bound_max> &
        quanboMaxOutOfBandEnergyFraction)then
        quanbo_kappa_outside_fit=1
        if(quanboFullAccess==1)then
            write(*,*) 'WARNING: full_access accepts electron kappa-band extrapolation.'
        else
            write(*,*) 'FATAL ERROR: electron solution exceeds the fitted kappa-band energy gate.'
        endif
        write(*,*) 'upper bound, allowed fraction = ', &
            quanbo_electron_out_of_band_energy_bound_max, &
            quanboMaxOutOfBandEnergyFraction
        if(quanboFullAccess/=1)error stop 167
    endif
    call quanbo_rebuild_power_ledger
    call update_and_calculate
    call record_antenna_source_history
    maxwellcount=maxwellcount+1
    call record_loading_history(2)
    call record_dielectric_health_history
    call quanbo_record_level2_health_history
    call quanbo_record_ion_closure_history
    if(dev_Only4CalE==1)call dev_FDFD_post
    call find_func_cputime_2_of_2(func_time(9))
end subroutine maxwell_quanbo_cyl_level2


subroutine quanbo_rebuild_power_ledger
    use the_whole_varibles
    implicit none
    integer*4 :: mode_index,species_index,node_ir,node_iz,n_boundary,local_boundary
    real*8 :: species_cell_power,positive_cell_power,negative_cell_power
    real*8 :: medium_cell_power,z_cell,node_weight,z_width
    logical, external :: quanbo_pml_physical_node,quanbo_pml_physical_cell

    ! The cold tensor and the QuanBO kinetic corrections are both part of the
    ! same Maxwell-domain current.  Rebuild every reported RF power from the
    ! final deposition fields so a PIC inlet cannot accidentally become an
    ! internal boundary for only the kinetic correction.
    ptotal=0.0d0
    ptotal_applied=0.0d0
    ptotal_inside=0.0d0
    ptotal_boundary=0.0d0
    ptotal_species=0.0d0
    ptotal_species_applied=0.0d0
    ptotal_species_positive=0.0d0
    ptotal_species_negative=0.0d0
    ptotal_m=0.0d0

    if(iswitch_wall_expansion==2.or.fdfdConservativeInterface==1.or.region9AuditVariant==7)then
        do node_iz=1,nz
            if(.not.quanbo_pml_physical_node(node_iz))cycle
            z_width=0.0d0
            if(node_iz>1)then
                if(quanbo_pml_physical_cell(node_iz-1))z_width=z_width+0.5d0*dz
            endif
            if(node_iz<nz)then
                if(quanbo_pml_physical_cell(node_iz))z_width=z_width+0.5d0*dz
            endif
            if(z_width<=0.0d0)cycle
            local_boundary=max(2,nint(0.8d0*real(nr_wall(node_iz)-1,8))+1)
            do node_ir=1,nr_wall(node_iz)
                if(.not.plasma_active_mask(node_ir,node_iz))cycle
                node_weight=plasma_node_area(node_ir,node_iz)*z_width/(2.0d0*pi)
                medium_cell_power=real(power_depo_2D(node_ir,node_iz),8)*node_weight
                ptotal=ptotal+medium_cell_power
                if(iswitch_cancel_Erf_before_peak==0 .or. &
                    z(node_iz)>=zBPeak+1.0d-3)ptotal_applied=ptotal_applied+medium_cell_power
                if(node_ir<local_boundary)then
                    ptotal_inside=ptotal_inside+medium_cell_power
                else
                    ptotal_boundary=ptotal_boundary+medium_cell_power
                endif
                do species_index=1,2
                    do mode_index=m_start,m_end
                        species_cell_power=power_depo_species_m(node_ir,node_iz, &
                            species_index,mode_index)*node_weight
                        ptotal_species(species_index)=ptotal_species(species_index) &
                            +species_cell_power
                        ptotal_species_positive(species_index)= &
                            ptotal_species_positive(species_index)+max(species_cell_power,0.0d0)
                        ptotal_species_negative(species_index)= &
                            ptotal_species_negative(species_index)+min(species_cell_power,0.0d0)
                        if(iswitch_cancel_Erf_before_peak==0 .or. &
                            z(node_iz)>=zBPeak+1.0d-3)then
                            ptotal_species_applied(species_index)= &
                                ptotal_species_applied(species_index)+species_cell_power
                        endif
                        ptotal_m(mode_index)=ptotal_m(mode_index)+species_cell_power
                    enddo
                enddo
            enddo
        enddo
    else
        n_boundary=nint(0.8d0*nrp)
        do node_ir=1,nrp-1
            do node_iz=1,nz-1
                if(.not.quanbo_pml_physical_cell(node_iz))cycle
                z_cell=0.5d0*(z(node_iz)+z(node_iz+1))
                medium_cell_power=ds/4.0d0*real( &
                    power_depo_2D(node_ir,node_iz)*r(node_ir) &
                    +power_depo_2D(node_ir+1,node_iz)*r(node_ir+1) &
                    +power_depo_2D(node_ir,node_iz+1)*r(node_ir) &
                    +power_depo_2D(node_ir+1,node_iz+1)*r(node_ir+1),8)
                ptotal=ptotal+medium_cell_power
                if(iswitch_cancel_Erf_before_peak==0 .or. &
                    z_cell>=zBPeak+1.0d-3)ptotal_applied=ptotal_applied+medium_cell_power
                if(node_ir<n_boundary)then
                    ptotal_inside=ptotal_inside+medium_cell_power
                else
                    ptotal_boundary=ptotal_boundary+medium_cell_power
                endif
                do species_index=1,2
                    do mode_index=m_start,m_end
                        species_cell_power=ds/4.0d0*( &
                            power_depo_species_m(node_ir,node_iz,species_index,mode_index) &
                                *r(node_ir) &
                            +power_depo_species_m(node_ir+1,node_iz,species_index,mode_index) &
                                *r(node_ir+1) &
                            +power_depo_species_m(node_ir,node_iz+1,species_index,mode_index) &
                                *r(node_ir) &
                            +power_depo_species_m(node_ir+1,node_iz+1,species_index,mode_index) &
                                *r(node_ir+1))
                        positive_cell_power=ds/4.0d0*( &
                            max(power_depo_species_m(node_ir,node_iz,species_index,mode_index),0.0d0) &
                                *r(node_ir) &
                            +max(power_depo_species_m(node_ir+1,node_iz,species_index,mode_index),0.0d0) &
                                *r(node_ir+1) &
                            +max(power_depo_species_m(node_ir,node_iz+1,species_index,mode_index),0.0d0) &
                                *r(node_ir) &
                            +max(power_depo_species_m(node_ir+1,node_iz+1,species_index,mode_index),0.0d0) &
                                *r(node_ir+1))
                        negative_cell_power=ds/4.0d0*( &
                            min(power_depo_species_m(node_ir,node_iz,species_index,mode_index),0.0d0) &
                                *r(node_ir) &
                            +min(power_depo_species_m(node_ir+1,node_iz,species_index,mode_index),0.0d0) &
                                *r(node_ir+1) &
                            +min(power_depo_species_m(node_ir,node_iz+1,species_index,mode_index),0.0d0) &
                                *r(node_ir) &
                            +min(power_depo_species_m(node_ir+1,node_iz+1,species_index,mode_index),0.0d0) &
                                *r(node_ir+1))
                        ptotal_species(species_index)=ptotal_species(species_index) &
                            +species_cell_power
                        ptotal_species_positive(species_index)= &
                            ptotal_species_positive(species_index)+positive_cell_power
                        ptotal_species_negative(species_index)= &
                            ptotal_species_negative(species_index)+negative_cell_power
                        if(iswitch_cancel_Erf_before_peak==0 .or. &
                            z_cell>=zBPeak+1.0d-3)then
                            ptotal_species_applied(species_index)= &
                                ptotal_species_applied(species_index)+species_cell_power
                        endif
                        ptotal_m(mode_index)=ptotal_m(mode_index)+species_cell_power
                    enddo
                enddo
            enddo
        enddo
    endif
    ptotal_unattributed_material=ptotal-sum(ptotal_species)
end subroutine quanbo_rebuild_power_ledger


subroutine quanbo_solve_linear_system(A,x_value,rhs_value)
    use types
    use the_whole_varibles
    implicit none
    type(sparse_complex) :: A
    complex*16, intent(out) :: x_value(A.n)
    complex*16, intent(in) :: rhs_value(A.n)
    integer*4 :: effective_solver,response_status,response_length
    character*1024 :: response_path

    if(region9AuditVariant==7)then
        call get_environment_variable('VASIMR_DEPOSITION_ONLY_FIELD',response_path, &
            length=response_length,status=response_status)
        if(response_status==0.and.response_length>0)then
            if(rf_pic_coupling)then
                write(*,*)'FATAL: online RF/PIC requires a full-wave solve at each accepted refresh.'
                error stop 252
            endif
            call region9_response_from_field(A,x_value,rhs_value,response_path(1:response_length))
            return
        endif
    endif
    effective_solver=quanboLinearSolver
    if(effective_solver==0)then
        if(quanboPhysicsLevel<=1)then
            effective_solver=1
        else
            effective_solver=2
        endif
    endif
    select case(effective_solver)
    case(1)
        if(region9AuditVariant==7)then
            call region9_device_direct(A,x_value,rhs_value)
        else
            call complex_coo_pardiso_solve(A,x_value,rhs_value)
        endif
        quanbo_linear_iterations=max(quanbo_linear_iterations,1)
    case(2)
        call quanbo_complex_coo_gmres_solve(A,x_value,rhs_value)
    case default
        write(*,*) 'FATAL ERROR: invalid effective QuanBO-CYL linear solver.'
        error stop 149
    end select
end subroutine quanbo_solve_linear_system


subroutine quanbo_complex_coo_gmres_solve(A,x_value,rhs_value)
    use types
    use the_whole_varibles
    use omp_lib
    use hypic_platform, only: setenvqq,posix_host
    implicit none
    type :: quanbo_pardiso_block
        integer*4 :: n=0,offset=0,nzmax=0
        integer*8 :: pt(64)
        integer*4 :: iparm(64)
        integer*4, allocatable :: row(:),col(:),perm(:)
        complex*16, allocatable :: val(:),rhs(:),solution(:)
        logical :: factored=.false.
    end type quanbo_pardiso_block
    type(sparse_complex) :: A
    complex*16, intent(out) :: x_value(A.n)
    complex*16, intent(in) :: rhs_value(A.n)
    type(sparse_complex) :: A_csr
    integer*4 :: inner_index,projection_index,krylov_n
    integer*4 :: inner_limit,used_columns,total_iterations
    real*8 :: rhs_norm,preconditioned_rhs_norm,beta
    real*8 :: actual_residual,estimated_residual,vector_norm,rotation_norm
    real*8 :: absolute_a,absolute_b
    complex*16 :: projection,rotation_alpha,temporary
    complex*16, allocatable :: residual(:),work(:),ax_value(:)
    complex*16, allocatable :: krylov_basis(:,:),hessenberg(:,:),rotation_s(:)
    complex*16, allocatable :: preconditioned_basis(:,:)
    complex*16, allocatable :: rotated_rhs(:),small_solution(:)
    real*8, allocatable :: rotation_c(:)
    type(quanbo_pardiso_block), allocatable :: preconditioner_blocks(:)
    logical :: converged,breakdown,right_preconditioning,reduced_field,field_left_preconditioning
    real*8 :: field_error_residual
    character*16 :: field_left_env
    integer :: field_left_status,field_left_length

    reduced_field=region9AuditVariant==7.and.quanboPhysicsLevel==3
    krylov_n=A.n
    if(reduced_field)then
        if(maxval(abs(rhs_value(3*nr*nz+1:A.n)))>0d0)reduced_field=.false.
    endif
    if(reduced_field)then
        krylov_n=3*nr*nz
        write(*,'(a,i0,a,i0)')'ITERATIVE exact auxiliary elimination: Krylov size=',krylov_n,', full size=',A.n
        flush(6)
    endif
    field_left_preconditioning=.false.
    call get_environment_variable('VASIMR_FIELD_LEFT_PRECONDITIONING',field_left_env, &
        length=field_left_length,status=field_left_status)
    if(field_left_status==0.and.field_left_length>0.and.reduced_field)then
        field_left_preconditioning=trim(field_left_env)=='1'
    endif
    if(field_left_preconditioning)then
        write(*,*)'ITERATIVE left field preconditioning; physical and field-error residual gates both required.'
        flush(6)
    endif
    field_error_residual=0d0
    call findnzmax(A)
    allocate(A_csr.row(A.n+1),A_csr.col(A.nzmax),A_csr.val(A.nzmax))
    A_csr.n=A.n
    A_csr.nzmax=A.nzmax
    call coo_to_csr(A,A_csr)
    if(quanboIonSck2==1)write(*,'(a,i0)')'SCK augmented CSR nnz=',A_csr.nzmax
    if(reduced_field)call quanbo_release_coo_for_krylov(A,A_csr)
    allocate(residual(A.n),work(A.n),ax_value(A.n))
    allocate(krylov_basis(krylov_n,quanboGmresRestart+1))
    right_preconditioning=iswitch_electron_landau==1 .or. quanboPhysicsLevel==3
    if(field_left_preconditioning)right_preconditioning=.false.
    if(right_preconditioning)then
        allocate(preconditioned_basis(krylov_n,quanboGmresRestart))
    endif
    allocate(hessenberg(quanboGmresRestart+1,quanboGmresRestart))
    allocate(rotation_s(quanboGmresRestart),rotation_c(quanboGmresRestart))
    allocate(rotated_rhs(quanboGmresRestart+1),small_solution(quanboGmresRestart))

    x_value=(0.0d0,0.0d0)
    rhs_norm=sqrt(sum(abs(rhs_value)**2))
    if(rhs_norm<=tiny(1.0d0))then
        preconditioned_rhs_norm=0.0d0
        actual_residual=0.0d0
        estimated_residual=0.0d0
        total_iterations=0
        converged=.true.
    else
        call build_block_preconditioner
        if(reduced_field)call load_initial_field
        if(field_left_preconditioning)then
            call apply_field_inverse(rhs_value(1:krylov_n),work)
            preconditioned_rhs_norm=sqrt(sum(abs(work(1:krylov_n))**2))
        elseif(right_preconditioning)then
            preconditioned_rhs_norm=rhs_norm
        else
            call apply_block_preconditioner(rhs_value,work)
            preconditioned_rhs_norm=sqrt(sum(abs(work)**2))
        endif
        total_iterations=0
        actual_residual=1.0d0
        estimated_residual=1.0d0
        converged=.false.
    endif

    do while(.not.converged .and. total_iterations<quanboGmresMaxIterations)
        call csr_matvec(x_value,ax_value)
        residual=rhs_value-ax_value
        actual_residual=sqrt(sum(abs(residual)**2))/rhs_norm
        field_error_residual=0d0
        if(field_left_preconditioning)then
            call apply_field_inverse(residual(1:krylov_n),work)
            field_error_residual=sqrt(sum(abs(work(1:krylov_n))**2)) &
                /max(preconditioned_rhs_norm,tiny(1d0))
        endif
        if(actual_residual<=quanboGmresTolerance.and.field_error_residual<=quanboGmresTolerance)then
            converged=.true.
            exit
        endif
        if(field_left_preconditioning)then
            residual=work
        elseif(.not.right_preconditioning)then
            call apply_block_preconditioner(residual,work)
            residual=work
        endif
        beta=sqrt(sum(abs(residual(1:krylov_n))**2))
        if(beta<=tiny(1.0d0))exit
        krylov_basis=(0.0d0,0.0d0)
        hessenberg=(0.0d0,0.0d0)
        rotation_s=(0.0d0,0.0d0)
        rotation_c=0.0d0
        rotated_rhs=(0.0d0,0.0d0)
        rotated_rhs(1)=dcmplx(beta,0.0d0)
        krylov_basis(:,1)=residual(1:krylov_n)/beta
        inner_limit=min(quanboGmresRestart, &
            quanboGmresMaxIterations-total_iterations)
        used_columns=0
        breakdown=.false.

        do inner_index=1,inner_limit
            if(reduced_field.and.field_left_preconditioning)then
                ax_value=0d0
                ax_value(1:krylov_n)=krylov_basis(:,inner_index)
                call recover_auxiliary(ax_value)
                call csr_field_matvec(ax_value,work)
                call apply_field_inverse(work(1:krylov_n),ax_value)
                work=ax_value
            elseif(reduced_field)then
                call apply_field_preconditioner(krylov_basis(:,inner_index),ax_value)
                preconditioned_basis(:,inner_index)=ax_value(1:krylov_n)
                call csr_field_matvec(ax_value,work)
            elseif(right_preconditioning)then
                call apply_block_preconditioner(krylov_basis(:,inner_index), &
                    preconditioned_basis(:,inner_index))
                call csr_matvec(preconditioned_basis(:,inner_index),work)
            else
                call csr_matvec(krylov_basis(:,inner_index),work)
                call apply_block_preconditioner(work,ax_value)
                work=ax_value
            endif
            do projection_index=1,inner_index
                projection=sum(dconjg(krylov_basis(:,projection_index))*work(1:krylov_n))
                hessenberg(projection_index,inner_index)=projection
                work(1:krylov_n)=work(1:krylov_n)-projection*krylov_basis(:,projection_index)
            enddo
            ! One reorthogonalization pass prevents loss of basis quality for
            ! the strongly row-scaled Maxwell/auxiliary arrow matrix.
            do projection_index=1,inner_index
                projection=sum(dconjg(krylov_basis(:,projection_index))*work(1:krylov_n))
                hessenberg(projection_index,inner_index)= &
                    hessenberg(projection_index,inner_index)+projection
                work(1:krylov_n)=work(1:krylov_n)-projection*krylov_basis(:,projection_index)
            enddo
            vector_norm=sqrt(sum(abs(work(1:krylov_n))**2))
            hessenberg(inner_index+1,inner_index)=dcmplx(vector_norm,0.0d0)
            if(vector_norm>100.0d0*epsilon(1.0d0))then
                krylov_basis(:,inner_index+1)=work(1:krylov_n)/vector_norm
            else
                breakdown=.true.
            endif

            do projection_index=1,inner_index-1
                temporary=rotation_c(projection_index) &
                    *hessenberg(projection_index,inner_index) &
                    +rotation_s(projection_index) &
                    *hessenberg(projection_index+1,inner_index)
                hessenberg(projection_index+1,inner_index)= &
                    -dconjg(rotation_s(projection_index)) &
                    *hessenberg(projection_index,inner_index) &
                    +rotation_c(projection_index) &
                    *hessenberg(projection_index+1,inner_index)
                hessenberg(projection_index,inner_index)=temporary
            enddo

            absolute_a=abs(hessenberg(inner_index,inner_index))
            absolute_b=abs(hessenberg(inner_index+1,inner_index))
            if(absolute_b<=tiny(1.0d0))then
                rotation_c(inner_index)=1.0d0
                rotation_s(inner_index)=(0.0d0,0.0d0)
            elseif(absolute_a<=tiny(1.0d0))then
                rotation_c(inner_index)=0.0d0
                rotation_s(inner_index)=dconjg(hessenberg(inner_index+1,inner_index)) &
                    /absolute_b
            else
                rotation_norm=sqrt(absolute_a*absolute_a+absolute_b*absolute_b)
                rotation_alpha=hessenberg(inner_index,inner_index)/absolute_a
                rotation_c(inner_index)=absolute_a/rotation_norm
                rotation_s(inner_index)=rotation_alpha &
                    *dconjg(hessenberg(inner_index+1,inner_index))/rotation_norm
            endif
            temporary=rotation_c(inner_index)*hessenberg(inner_index,inner_index) &
                +rotation_s(inner_index)*hessenberg(inner_index+1,inner_index)
            hessenberg(inner_index+1,inner_index)= &
                -dconjg(rotation_s(inner_index))*hessenberg(inner_index,inner_index) &
                +rotation_c(inner_index)*hessenberg(inner_index+1,inner_index)
            hessenberg(inner_index,inner_index)=temporary
            temporary=rotation_c(inner_index)*rotated_rhs(inner_index) &
                +rotation_s(inner_index)*rotated_rhs(inner_index+1)
            rotated_rhs(inner_index+1)= &
                -dconjg(rotation_s(inner_index))*rotated_rhs(inner_index) &
                +rotation_c(inner_index)*rotated_rhs(inner_index+1)
            rotated_rhs(inner_index)=temporary

            total_iterations=total_iterations+1
            used_columns=inner_index
            estimated_residual=abs(rotated_rhs(inner_index+1)) &
                /max(preconditioned_rhs_norm,tiny(1.0d0))
            if(reduced_field.and.mod(total_iterations,20)==0)then
                write(*,'(a,i0,a,es12.4)')'GMRES field-Schur iterations=',total_iterations, &
                    ', estimated residual=',estimated_residual
                flush(6)
            endif
            ! The block-preconditioned norm can be a few times smaller than
            ! the unscaled physical residual.  Use it only as an inner-loop
            ! predictor and demand one decade of margin; acceptance below is
            ! always based on ||A*x-b||/||b||.
            if(estimated_residual<=0.1d0*quanboGmresTolerance .or. breakdown)exit
        enddo

        small_solution=(0.0d0,0.0d0)
        if(used_columns>0)then
            do inner_index=used_columns,1,-1
                temporary=rotated_rhs(inner_index)
                if(inner_index<used_columns)then
                    temporary=temporary-sum(hessenberg(inner_index,inner_index+1:used_columns) &
                        *small_solution(inner_index+1:used_columns))
                endif
                if(abs(hessenberg(inner_index,inner_index))<=tiny(1.0d0))then
                    write(*,*) 'FATAL ERROR: singular GMRES triangular factor.'
                    error stop 150
                endif
                small_solution(inner_index)=temporary/hessenberg(inner_index,inner_index)
            enddo
            do inner_index=1,used_columns
                if(right_preconditioning)then
                    x_value(1:krylov_n)=x_value(1:krylov_n)+small_solution(inner_index) &
                        *preconditioned_basis(:,inner_index)
                else
                    x_value(1:krylov_n)=x_value(1:krylov_n)+small_solution(inner_index)*krylov_basis(:,inner_index)
                endif
            enddo
        endif
        if(reduced_field)call recover_auxiliary(x_value)
        call csr_matvec(x_value,ax_value)
        actual_residual=sqrt(sum(abs(ax_value-rhs_value)**2))/rhs_norm
        field_error_residual=0d0
        if(field_left_preconditioning)then
            residual=rhs_value-ax_value
            call apply_field_inverse(residual(1:krylov_n),work)
            field_error_residual=sqrt(sum(abs(work(1:krylov_n))**2)) &
                /max(preconditioned_rhs_norm,tiny(1d0))
            write(*,'(a,es12.4)')'GMRES normalized left field-error residual=',field_error_residual
            flush(6)
        endif
        converged=actual_residual<=quanboGmresTolerance.and.field_error_residual<=quanboGmresTolerance
        if(region9AuditVariant==7)call region9_device_checkpoint(x_value,total_iterations,actual_residual)
        if(maxwellcount==0)then
            write(*,'(a,i4,a,i0,2(a,es12.4))') 'QuanBO-CYL GMRES progress mode ',m, &
                ': iterations=',total_iterations,', relative residual=',actual_residual, &
                ', scaled estimate=',estimated_residual
            flush(6)
        endif
        if(used_columns==0)exit
    enddo

    quanbo_linear_iterations=max(quanbo_linear_iterations,total_iterations)
    quanbo_preconditioned_residual=max(quanbo_preconditioned_residual,estimated_residual)
    fdfd_relative_residual_max=max(fdfd_relative_residual_max,actual_residual)
    write(*,'(a,i4,a,i0,2(a,es12.4))') 'QuanBO-CYL GMRES mode ',m, &
        ': iterations=',total_iterations,', relative residual=',actual_residual, &
        ', scaled estimate=',estimated_residual
    if(.not.converged)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL GMRES failed to reach its residual gate.'
        error stop 151
    endif

    if(allocated(preconditioner_blocks))call release_block_preconditioner
    if(reduced_field)call quanbo_restore_coo_from_csr(A,A_csr)
    deallocate(A_csr.row,A_csr.col,A_csr.val)
    deallocate(residual,work,ax_value,krylov_basis,hessenberg)
    if(allocated(preconditioned_basis))deallocate(preconditioned_basis)
    deallocate(rotation_s,rotation_c,rotated_rhs,small_solution)

contains
    subroutine build_block_preconditioner
        implicit none
        type(sparse_complex) :: cold_field_csr
        integer*4 :: block_index,local_row,global_row,global_column
        integer*4 :: local_entry,write_entry,block_count,node_count,base_unknowns
        integer*4 :: auxiliary_block_size
        integer*4 :: maxfct,mnum,mtype,phase,msglvl,nrhs,pardiso_error
        logical :: use_cold_field_block,device_ooc_field,use_ooc_block,auxiliary_ooc,env_ok
        integer :: ooc_status,ooc_length
        character*32 :: ooc_value
        character*1024 :: factor_prefix
        character*32 :: factor_mode

        auxiliary_ooc=.false.
        call get_environment_variable('VASIMR_AUX_PRECONDITIONER_OOC',ooc_value,length=ooc_length,status=ooc_status)
        if(ooc_status==0.and.ooc_length>0)auxiliary_ooc=trim(ooc_value)=='1'
        if(auxiliary_ooc)write(*,'(a)')'ITERATIVE auxiliary preconditioner: exact factors may use disk; operator unchanged.'
        node_count=nr*nz
        base_unknowns=3*node_count
        if(mod(A_csr.n-base_unknowns,node_count)/=0)then
            write(*,*) 'FATAL ERROR: QuanBO-CYL auxiliary layout is not node-block aligned.'
            error stop 152
        endif
        if(quanboPhysicsLevel==3)then
            ! Each paper pole is one natural arrow block: W_j plus all of its
            ! shifted-Helmholtz fields.  Factoring this coupled block captures
            ! the strong W-Phi response while retaining only J independent
            ! auxiliary factors.
            auxiliary_block_size=(1+quanbo_paper_helmholtz_count)*node_count
            block_count=1+quanbo_fit_state_count*(1+quanboIonSck2)
        else
            auxiliary_block_size=node_count
            block_count=1+(A_csr.n-base_unknowns)/node_count
        endif
        use_cold_field_block=iswitch_electron_landau==1 .or. quanboPhysicsLevel==3
        if(use_cold_field_block)then
            if((fdfdConservativeInterface==1.or.region9AuditVariant==7).and.quanboPhysicsLevel==3)then
                call quanbo_build_conservative_schur_csr(cold_field_csr)
            else
            call findnzmax(A_helicon)
            allocate(cold_field_csr.row(A_helicon.n+1), &
                cold_field_csr.col(A_helicon.nzmax), &
                cold_field_csr.val(A_helicon.nzmax))
            cold_field_csr.n=A_helicon.n
            cold_field_csr.nzmax=A_helicon.nzmax
            call coo_to_csr(A_helicon,cold_field_csr)
            endif
        endif
        allocate(preconditioner_blocks(block_count))
        do block_index=1,block_count
            if(block_index==1)then
                preconditioner_blocks(block_index)%offset=0
                preconditioner_blocks(block_index)%n=base_unknowns
            else
                preconditioner_blocks(block_index)%offset=base_unknowns &
                    +(block_index-2)*auxiliary_block_size
                preconditioner_blocks(block_index)%n=auxiliary_block_size
            endif
            allocate(preconditioner_blocks(block_index)%row( &
                preconditioner_blocks(block_index)%n+1))
            if(block_index==1 .and. use_cold_field_block)then
                preconditioner_blocks(block_index)%row=cold_field_csr.row
                write_entry=cold_field_csr.nzmax
            else
                preconditioner_blocks(block_index)%row(1)=1
                write_entry=0
                do local_row=1,preconditioner_blocks(block_index)%n
                    global_row=preconditioner_blocks(block_index)%offset+local_row
                    do local_entry=A_csr.row(global_row),A_csr.row(global_row+1)-1
                        global_column=A_csr.col(local_entry)
                        if(global_column>preconditioner_blocks(block_index)%offset .and. &
                            global_column<=preconditioner_blocks(block_index)%offset &
                                +preconditioner_blocks(block_index)%n)then
                            write_entry=write_entry+1
                        endif
                    enddo
                    preconditioner_blocks(block_index)%row(local_row+1)=write_entry+1
                enddo
            endif
            preconditioner_blocks(block_index)%nzmax=write_entry
            if(write_entry<preconditioner_blocks(block_index)%n)then
                write(*,*) 'FATAL ERROR: empty row in QuanBO-CYL block preconditioner.'
                write(*,*) 'block,n,nnz = ',block_index, &
                    preconditioner_blocks(block_index)%n,write_entry
                error stop 152
            endif
            allocate(preconditioner_blocks(block_index)%col(write_entry))
            allocate(preconditioner_blocks(block_index)%val(write_entry))
            allocate(preconditioner_blocks(block_index)%perm( &
                preconditioner_blocks(block_index)%n))
            allocate(preconditioner_blocks(block_index)%rhs( &
                preconditioner_blocks(block_index)%n))
            allocate(preconditioner_blocks(block_index)%solution( &
                preconditioner_blocks(block_index)%n))
            if(block_index==1 .and. use_cold_field_block)then
                preconditioner_blocks(block_index)%col=cold_field_csr.col
                preconditioner_blocks(block_index)%val=cold_field_csr.val
            else
                write_entry=0
                do local_row=1,preconditioner_blocks(block_index)%n
                    global_row=preconditioner_blocks(block_index)%offset+local_row
                    do local_entry=A_csr.row(global_row),A_csr.row(global_row+1)-1
                        global_column=A_csr.col(local_entry)
                        if(global_column>preconditioner_blocks(block_index)%offset .and. &
                            global_column<=preconditioner_blocks(block_index)%offset &
                                +preconditioner_blocks(block_index)%n)then
                            write_entry=write_entry+1
                            preconditioner_blocks(block_index)%col(write_entry)= &
                                global_column-preconditioner_blocks(block_index)%offset
                            preconditioner_blocks(block_index)%val(write_entry)= &
                                A_csr.val(local_entry)
                        endif
                    enddo
                enddo
            endif
            preconditioner_blocks(block_index)%pt=0_8
            preconditioner_blocks(block_index)%iparm=0
            device_ooc_field=region9AuditVariant==7.and.block_index==1
            if(posix_host.and.iswitch_specific_mode==2)device_ooc_field=.false.
            use_ooc_block=device_ooc_field.or.(auxiliary_ooc.and.block_index>1)
            if(use_ooc_block)then
                call pardisoinit(preconditioner_blocks(block_index)%pt,13,preconditioner_blocks(block_index)%iparm)
                preconditioner_blocks(block_index)%iparm(1)=1
                preconditioner_blocks(block_index)%iparm(60)=2
                preconditioner_blocks(block_index)%iparm(18)=-1
                write(factor_mode,'(i0)')m
                factor_prefix=trim(outputDir)//'precond_field_m'//trim(factor_mode)
                if(block_index>1)then
                    write(factor_prefix,'(a,a,i0,a,i0)')trim(outputDir),'precond_aux_m',m,'_b',block_index
                endif
                env_ok=setenvqq('MKL_PARDISO_OOC_FILE_NAME='//trim(factor_prefix))
                if(.not.env_ok)error stop 223
            endif
            preconditioner_blocks(block_index)%iparm(3)=omp_get_max_threads()
            preconditioner_blocks(block_index)%perm=0
            preconditioner_blocks(block_index)%rhs=(0.0d0,0.0d0)
            preconditioner_blocks(block_index)%solution=(0.0d0,0.0d0)
            maxfct=1
            mnum=1
            mtype=13
            phase=12
            msglvl=0
            nrhs=1
            if(use_ooc_block)then
                phase=11
                call pardiso(preconditioner_blocks(block_index)%pt,maxfct,mnum,mtype,phase, &
                    preconditioner_blocks(block_index)%n,preconditioner_blocks(block_index)%val, &
                    preconditioner_blocks(block_index)%row,preconditioner_blocks(block_index)%col, &
                    preconditioner_blocks(block_index)%perm,nrhs,preconditioner_blocks(block_index)%iparm, &
                    msglvl,preconditioner_blocks(block_index)%rhs,preconditioner_blocks(block_index)%solution,pardiso_error)
                if(pardiso_error/=0)then
                    write(*,*)'ITERATIVE field symbolic analysis error=',pardiso_error
                    error stop 224
                endif
                write(*,'(a,i0,a,4i15)')'ITERATIVE preconditioner block ',block_index,' memory KB symbolic/permanent/factor/OOCextra: ', &
                    preconditioner_blocks(block_index)%iparm(15),preconditioner_blocks(block_index)%iparm(16), &
                    preconditioner_blocks(block_index)%iparm(17),preconditioner_blocks(block_index)%iparm(63)
                flush(6)
                phase=22
            endif
            call pardiso(preconditioner_blocks(block_index)%pt,maxfct,mnum,mtype,phase, &
                preconditioner_blocks(block_index)%n, &
                preconditioner_blocks(block_index)%val, &
                preconditioner_blocks(block_index)%row, &
                preconditioner_blocks(block_index)%col, &
                preconditioner_blocks(block_index)%perm,nrhs, &
                preconditioner_blocks(block_index)%iparm,msglvl, &
                preconditioner_blocks(block_index)%rhs, &
                preconditioner_blocks(block_index)%solution,pardiso_error)
            if(pardiso_error/=0)then
                write(*,*) 'FATAL ERROR: QuanBO-CYL block factorization failed.'
                write(*,*) 'block,error = ',block_index,pardiso_error
                error stop 153
            endif
            preconditioner_blocks(block_index)%factored=.true.
            if(region9AuditVariant==7)then
                write(*,'(a,i0)')'ITERATIVE preconditioner block ready: ',block_index
                flush(6)
            endif
        enddo
        if(use_cold_field_block)then
            deallocate(cold_field_csr.row,cold_field_csr.col,cold_field_csr.val)
        endif
    end subroutine build_block_preconditioner

    subroutine apply_block_preconditioner(input_value,output_value)
        implicit none
        complex*16, intent(in) :: input_value(A_csr.n)
        complex*16, intent(out) :: output_value(A_csr.n)
        integer*4 :: block_index,first_index,last_index
        integer*4 :: local_row,global_row,local_entry,global_column

        output_value=(0.0d0,0.0d0)
        if(iswitch_electron_landau/=1 .and. quanboPhysicsLevel/=3)then
            do block_index=1,size(preconditioner_blocks)
                first_index=preconditioner_blocks(block_index)%offset+1
                last_index=preconditioner_blocks(block_index)%offset &
                    +preconditioner_blocks(block_index)%n
                preconditioner_blocks(block_index)%rhs=input_value(first_index:last_index)
                call solve_preconditioner_block(block_index)
                output_value(first_index:last_index)= &
                    preconditioner_blocks(block_index)%solution
            enddo
            return
        endif

        ! Approximate block-LDU inverse for the Maxwell/auxiliary arrow.  The
        ! auxiliary factors are exact block solves.  The Schur complement is
        ! approximated by the cold Maxwell block, which restores the dominant
        ! parallel-electron stiffness omitted from the raw field diagonal.
        ! The J-pole auxiliary blocks are mutually independent.  Solve them in
        ! parallel while keeping each PARDISO solve single-threaded, so this is
        ! algebraically identical to the serial block-LDU application below.
        !$omp parallel do default(shared) private(block_index,first_index,last_index) schedule(static)
        do block_index=2,size(preconditioner_blocks)
            first_index=preconditioner_blocks(block_index)%offset+1
            last_index=preconditioner_blocks(block_index)%offset &
                +preconditioner_blocks(block_index)%n
            preconditioner_blocks(block_index)%rhs=input_value(first_index:last_index)
            call solve_preconditioner_block(block_index)
            output_value(first_index:last_index)= &
                preconditioner_blocks(block_index)%solution
        enddo
        !$omp end parallel do

        preconditioner_blocks(1)%rhs=input_value(1:preconditioner_blocks(1)%n)
        do local_row=1,preconditioner_blocks(1)%n
            do local_entry=A_csr.row(local_row),A_csr.row(local_row+1)-1
                global_column=A_csr.col(local_entry)
                if(global_column>preconditioner_blocks(1)%n)then
                    preconditioner_blocks(1)%rhs(local_row)= &
                        preconditioner_blocks(1)%rhs(local_row) &
                        -A_csr.val(local_entry)*output_value(global_column)
                endif
            enddo
        enddo
        call solve_preconditioner_block(1)
        output_value(1:preconditioner_blocks(1)%n)=preconditioner_blocks(1)%solution

        !$omp parallel do default(shared) &
        !$omp& private(block_index,first_index,last_index,local_row,global_row,local_entry,global_column) &
        !$omp& schedule(static)
        do block_index=2,size(preconditioner_blocks)
            first_index=preconditioner_blocks(block_index)%offset+1
            last_index=preconditioner_blocks(block_index)%offset &
                +preconditioner_blocks(block_index)%n
            preconditioner_blocks(block_index)%rhs=input_value(first_index:last_index)
            do local_row=1,preconditioner_blocks(block_index)%n
                global_row=preconditioner_blocks(block_index)%offset+local_row
                do local_entry=A_csr.row(global_row),A_csr.row(global_row+1)-1
                    global_column=A_csr.col(local_entry)
                    if(global_column<=preconditioner_blocks(1)%n)then
                        preconditioner_blocks(block_index)%rhs(local_row)= &
                            preconditioner_blocks(block_index)%rhs(local_row) &
                            -A_csr.val(local_entry)*output_value(global_column)
                    endif
                enddo
            enddo
            call solve_preconditioner_block(block_index)
            output_value(first_index:last_index)= &
                preconditioner_blocks(block_index)%solution
        enddo
        !$omp end parallel do
    end subroutine apply_block_preconditioner

    subroutine load_initial_field
        implicit none
        character*1024::path
        integer::status,nchar,u,rr,zz,mm,previous_iterations
        real*8::previous_residual
        call get_environment_variable('VASIMR_INITIAL_FIELD_PATH',path,length=nchar,status=status)
        if(status/=0.or.nchar==0)return
        open(newunit=u,file=path(1:nchar),access='stream',form='unformatted',status='old',action='read')
        read(u)rr,zz,mm,previous_iterations,previous_residual
        if(rr/=nr.or.zz/=nz.or.mm/=m)error stop 225
        read(u)x_value(1:krylov_n)
        close(u)
        call recover_auxiliary(x_value)
        write(*,'(a,i0,a,es12.4)')'ITERATIVE initial field loaded from step ',previous_iterations, &
            ', prior full residual=',previous_residual
        flush(6)
    end subroutine

    ! The inverse maps a Maxwell equation residual to electric-field units.
    ! No auxiliary recovery is needed for this residual norm.  In left GMRES
    ! the exact Schur operator still recovers all auxiliaries before its matvec.
    subroutine apply_field_inverse(input_field,full_value)
        implicit none
        complex*16,intent(in)::input_field(krylov_n)
        complex*16,intent(out)::full_value(A.n)
        full_value=0d0
        preconditioner_blocks(1)%rhs=input_field
        call solve_preconditioner_block(1)
        full_value(1:krylov_n)=preconditioner_blocks(1)%solution
    end subroutine

    subroutine apply_field_preconditioner(input_field,full_value)
        implicit none
        complex*16,intent(in)::input_field(krylov_n)
        complex*16,intent(out)::full_value(A.n)
        full_value=0d0
        preconditioner_blocks(1)%rhs=input_field
        call solve_preconditioner_block(1)
        full_value(1:krylov_n)=preconditioner_blocks(1)%solution
        call recover_auxiliary(full_value)
    end subroutine

    subroutine recover_auxiliary(full_value)
        implicit none
        complex*16,intent(inout)::full_value(A.n)
        integer::block_index,first_index,last_index,local_row,global_row,local_entry,global_column
        !$omp parallel do default(shared) &
        !$omp& private(block_index,first_index,last_index,local_row,global_row,local_entry,global_column) &
        !$omp& schedule(static)
        do block_index=2,size(preconditioner_blocks)
            first_index=preconditioner_blocks(block_index)%offset+1
            last_index=preconditioner_blocks(block_index)%offset+preconditioner_blocks(block_index)%n
            preconditioner_blocks(block_index)%rhs=rhs_value(first_index:last_index)
            do local_row=1,preconditioner_blocks(block_index)%n
                global_row=preconditioner_blocks(block_index)%offset+local_row
                do local_entry=A_csr.row(global_row),A_csr.row(global_row+1)-1
                    global_column=A_csr.col(local_entry)
                    if(global_column<=krylov_n)then
                        preconditioner_blocks(block_index)%rhs(local_row)= &
                            preconditioner_blocks(block_index)%rhs(local_row) &
                            -A_csr.val(local_entry)*full_value(global_column)
                    endif
                enddo
            enddo
            call solve_preconditioner_block(block_index)
            full_value(first_index:last_index)=preconditioner_blocks(block_index)%solution
        enddo
        !$omp end parallel do
    end subroutine

    subroutine solve_preconditioner_block(block_index)
        implicit none
        integer*4, intent(in) :: block_index
        integer*4 :: maxfct,mnum,mtype,phase,msglvl,nrhs,pardiso_error

        preconditioner_blocks(block_index)%solution=(0.0d0,0.0d0)
        maxfct=1
        mnum=1
        mtype=13
        phase=33
        msglvl=0
        nrhs=1
        call pardiso(preconditioner_blocks(block_index)%pt,maxfct,mnum,mtype,phase, &
            preconditioner_blocks(block_index)%n, &
            preconditioner_blocks(block_index)%val, &
            preconditioner_blocks(block_index)%row, &
            preconditioner_blocks(block_index)%col, &
            preconditioner_blocks(block_index)%perm,nrhs, &
            preconditioner_blocks(block_index)%iparm,msglvl, &
            preconditioner_blocks(block_index)%rhs, &
            preconditioner_blocks(block_index)%solution,pardiso_error)
        if(pardiso_error/=0)then
            write(*,*) 'FATAL ERROR: QuanBO-CYL block preconditioner solve failed.'
            write(*,*) 'block,error = ',block_index,pardiso_error
            error stop 154
        endif
    end subroutine solve_preconditioner_block

    subroutine release_block_preconditioner
        implicit none
        integer*4 :: block_index,maxfct,mnum,mtype,phase,msglvl,nrhs,pardiso_error

        do block_index=1,size(preconditioner_blocks)
            if(preconditioner_blocks(block_index)%factored)then
                maxfct=1
                mnum=1
                mtype=13
                phase=-1
                msglvl=0
                nrhs=1
                call pardiso(preconditioner_blocks(block_index)%pt,maxfct,mnum,mtype,phase, &
                    preconditioner_blocks(block_index)%n, &
                    preconditioner_blocks(block_index)%val, &
                    preconditioner_blocks(block_index)%row, &
                    preconditioner_blocks(block_index)%col, &
                    preconditioner_blocks(block_index)%perm,nrhs, &
                    preconditioner_blocks(block_index)%iparm,msglvl, &
                    preconditioner_blocks(block_index)%rhs, &
                    preconditioner_blocks(block_index)%solution,pardiso_error)
            endif
            if(allocated(preconditioner_blocks(block_index)%row))then
                deallocate(preconditioner_blocks(block_index)%row, &
                    preconditioner_blocks(block_index)%col, &
                    preconditioner_blocks(block_index)%perm, &
                    preconditioner_blocks(block_index)%val, &
                    preconditioner_blocks(block_index)%rhs, &
                    preconditioner_blocks(block_index)%solution)
            endif
        enddo
        deallocate(preconditioner_blocks)
    end subroutine release_block_preconditioner

    subroutine csr_field_matvec(input_value,output_value)
        implicit none
        complex*16,intent(in)::input_value(A_csr.n)
        complex*16,intent(out)::output_value(A_csr.n)
        integer::local_row,local_entry
        complex*16::v
        !$omp parallel do default(shared) private(local_row,local_entry,v) schedule(static)
        do local_row=1,krylov_n
            v=0d0
            do local_entry=A_csr.row(local_row),A_csr.row(local_row+1)-1
                v=v+A_csr.val(local_entry)*input_value(A_csr.col(local_entry))
            enddo
            output_value(local_row)=v
        enddo
        !$omp end parallel do
    end subroutine

    subroutine csr_matvec(input_value,output_value)
        implicit none
        complex*16, intent(in) :: input_value(A_csr.n)
        complex*16, intent(out) :: output_value(A_csr.n)
        integer*4 :: local_row,local_entry
        complex*16 :: local_sum

        !$omp parallel do default(shared) private(local_row,local_entry,local_sum) schedule(static)
        do local_row=1,A_csr.n
            local_sum=(0.0d0,0.0d0)
            do local_entry=A_csr.row(local_row),A_csr.row(local_row+1)-1
                local_sum=local_sum+A_csr.val(local_entry) &
                    *input_value(A_csr.col(local_entry))
            enddo
            output_value(local_row)=local_sum
        enddo
        !$omp end parallel do
    end subroutine csr_matvec
end subroutine quanbo_complex_coo_gmres_solve


subroutine quanbo_read_fit_file
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4, parameter :: audit_count=257
    integer*4 :: fit_unit,fit_status,fit_index,audit_index
    real*8 :: pole_real,pole_imag,residue_real,residue_imag,direct_real,direct_imag
    real*8 :: audit_kappa,audit_q,audit_ratio,zeta_real,zeta_imag
    real*8 :: z_value_real,z_value_imag,z_prime_real,z_prime_imag
    real*8 :: reference_peak,error_peak,minimum_imaginary,pole_distance
    real*8 :: interval_low,interval_high,interval_span,closest_q,zero_error
    complex*16 :: fitted_response,reference_response,zero_response
    character*64 :: fit_header

    open(newunit=fit_unit,file=trim(quanboFitFile),status='old',action='read',iostat=fit_status)
    if(fit_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open QuanBO-CYL fit file: ',trim(quanboFitFile)
        error stop 122
    endif
    read(fit_unit,'(a)',iostat=fit_status)fit_header
    if(fit_status/=0 .or. trim(fit_header)/='QUANBO_CYL_FIT_V1')then
        write(*,*) 'FATAL ERROR: invalid QuanBO-CYL fit-file header.'
        error stop 123
    endif
    quanbo_fit_schema=1
    read(fit_unit,*,iostat=fit_status)quanbo_fit_state_count
    if(fit_status/=0 .or. quanbo_fit_state_count<1 .or. quanbo_fit_state_count>16)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL fit state count must be in [1,16].'
        error stop 124
    endif
    read(fit_unit,*,iostat=fit_status)quanbo_fit_detuning,quanbo_fit_kappa_min, &
        quanbo_fit_kappa_max,quanbo_fit_max_error,quanbo_fit_passivity_margin
    if(fit_status/=0 .or. &
        .not.ieee_is_finite(quanbo_fit_detuning) .or. &
        .not.ieee_is_finite(quanbo_fit_kappa_min) .or. &
        .not.ieee_is_finite(quanbo_fit_kappa_max) .or. &
        .not.ieee_is_finite(quanbo_fit_max_error) .or. &
        .not.ieee_is_finite(quanbo_fit_passivity_margin) .or. &
        abs(quanbo_fit_detuning)<=sqrt(epsilon(1.0d0)) .or. &
        quanbo_fit_kappa_min<=0.0d0 .or. &
        quanbo_fit_kappa_max<=quanbo_fit_kappa_min .or. &
        quanbo_fit_max_error<0.0d0 .or. quanbo_fit_max_error>2.0d-4 .or. &
        quanbo_fit_passivity_margin< -10.0d0*epsilon(1.0d0))then
        write(*,*) 'FATAL ERROR: QuanBO-CYL fit metadata failed the runtime safety gate.'
        error stop 125
    endif
    read(fit_unit,*,iostat=fit_status)direct_real,direct_imag
    if(fit_status/=0)then
        write(*,*) 'FATAL ERROR: missing QuanBO-CYL direct coefficient.'
        error stop 126
    endif
    quanbo_fit_direct=dcmplx(direct_real,direct_imag)
    if(.not.ieee_is_finite(direct_real) .or. .not.ieee_is_finite(direct_imag))then
        write(*,*) 'FATAL ERROR: nonfinite QuanBO-CYL direct coefficient.'
        error stop 126
    endif
    if(allocated(quanbo_fit_pole))deallocate(quanbo_fit_pole,quanbo_fit_residue)
    allocate(quanbo_fit_pole(quanbo_fit_state_count))
    allocate(quanbo_fit_residue(quanbo_fit_state_count))
    do fit_index=1,quanbo_fit_state_count
        read(fit_unit,*,iostat=fit_status)pole_real,pole_imag,residue_real,residue_imag
        if(fit_status/=0)then
            write(*,*) 'FATAL ERROR: truncated QuanBO-CYL pole record ',fit_index
            error stop 127
        endif
        quanbo_fit_pole(fit_index)=dcmplx(pole_real,pole_imag)
        quanbo_fit_residue(fit_index)=dcmplx(residue_real,residue_imag)
        if(.not.ieee_is_finite(pole_real) .or. .not.ieee_is_finite(pole_imag) .or. &
            .not.ieee_is_finite(residue_real) .or. .not.ieee_is_finite(residue_imag))then
            write(*,*) 'FATAL ERROR: nonfinite QuanBO-CYL pole record ',fit_index
            error stop 127
        endif
    enddo
    close(fit_unit)

    ! Do not trust metadata alone.  Re-audit the compact coefficients against
    ! the same real-axis Landau branch used by the production dielectric, and
    ! reject poles that approach the represented real-q interval.  This makes
    ! a hand-edited or corrupted fit file fail before matrix assembly even if
    ! its provenance hash was supplied consistently.
    interval_low=quanbo_fit_kappa_min**2
    interval_high=quanbo_fit_kappa_max**2
    interval_span=interval_high-interval_low
    do fit_index=1,quanbo_fit_state_count
        closest_q=min(interval_high,max(interval_low,real(quanbo_fit_pole(fit_index),kind=8)))
        pole_distance=abs(quanbo_fit_pole(fit_index)-dcmplx(closest_q,0.0d0))
        if(pole_distance/interval_span<1.0d-8)then
            write(*,*) 'FATAL ERROR: QuanBO-CYL pole is too close to the physical q band.'
            write(*,*) 'state, relative distance = ',fit_index,pole_distance/interval_span
            error stop 132
        endif
    enddo
    audit_ratio=quanbo_fit_kappa_max/quanbo_fit_kappa_min
    reference_peak=0.0d0
    error_peak=0.0d0
    minimum_imaginary=huge(1.0d0)
    do audit_index=0,audit_count-1
        audit_kappa=quanbo_fit_kappa_min*audit_ratio** &
            (dble(audit_index)/dble(audit_count-1))
        audit_q=audit_kappa*audit_kappa
        zeta_real=quanbo_fit_detuning/audit_kappa
        zeta_imag=0.0d0
        call zetaJpole(zeta_real,zeta_imag,z_value_real,z_value_imag, &
            z_prime_real,z_prime_imag)
        reference_response=dcmplx(z_value_real,z_value_imag)/audit_kappa
        fitted_response=quanbo_fit_direct
        do fit_index=1,quanbo_fit_state_count
            fitted_response=fitted_response+quanbo_fit_residue(fit_index) &
                /(audit_q-quanbo_fit_pole(fit_index))
        enddo
        if(.not.ieee_is_finite(real(fitted_response,kind=8)) .or. &
            .not.ieee_is_finite(aimag(fitted_response)))then
            write(*,*) 'FATAL ERROR: nonfinite QuanBO-CYL fitted response in its audit band.'
            error stop 133
        endif
        reference_peak=max(reference_peak,abs(reference_response))
        error_peak=max(error_peak,abs(fitted_response-reference_response))
        minimum_imaginary=min(minimum_imaginary,aimag(fitted_response))
    enddo
    if(error_peak/max(reference_peak,tiny(1.0d0))>5.0d-4 .or. &
        minimum_imaginary< -100.0d0*epsilon(1.0d0)*max(1.0d0,reference_peak))then
        write(*,*) 'FATAL ERROR: QuanBO-CYL compact response failed runtime accuracy/passivity audit.'
        write(*,*) 'relative error, minimum Im(F) = ', &
            error_peak/max(reference_peak,tiny(1.0d0)),minimum_imaginary
        error stop 134
    endif
    zero_response=quanbo_fit_direct
    do fit_index=1,quanbo_fit_state_count
        zero_response=zero_response-quanbo_fit_residue(fit_index)/quanbo_fit_pole(fit_index)
    enddo
    zero_error=abs(zero_response+dcmplx(1.0d0/quanbo_fit_detuning,0.0d0)) &
        /max(1.0d0,abs(1.0d0/quanbo_fit_detuning))
    if(zero_error>5.0d-4)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL fit failed the k_parallel=0 cold-limit audit.'
        write(*,*) 'relative zero-limit error = ',zero_error
        error stop 135
    endif
end subroutine quanbo_read_fit_file


subroutine quanbo_validate_level1_background
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8 :: b_min,b_max,b_scale,br_max,actual_detuning

    if(iswitch_wall_expansion/=0 .or. iswitch_baffle/=0)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL Level 1 currently requires a straight cylindrical wall.'
        error stop 128
    endif
    if(iswitch_T_closure_type/=1)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL Level 1 currently requires uniform Ti (T closure 1).'
        error stop 129
    endif
    b_min=minval(b0_DC(2:nrp-1,:,4))
    b_max=maxval(b0_DC(2:nrp-1,:,4))
    b_scale=max(b_max,tiny(1.0d0))
    br_max=maxval(abs(b0_DC(2:nrp-1,:,1)))
    if(.not.ieee_is_finite(b_min) .or. b_min<=0.0d0 .or. &
        (b_max-b_min)/b_scale>quanboUniformTolerance .or. &
        br_max/b_scale>quanboUniformTolerance .or. &
        minval(b0_DC(2:nrp-1,:,3))<=0.0d0)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL Level 1 requires uniform positive Bz and Br=0.'
        write(*,*) 'Bmin,Bmax,max|Br| = ',b_min,b_max,br_max
        error stop 130
    endif
    actual_detuning=(om-q_mass_i*0.5d0*(b_min+b_max))/om
    if(abs(actual_detuning-quanbo_fit_detuning)>quanboUniformTolerance* &
        max(1.0d0,abs(actual_detuning),abs(quanbo_fit_detuning)))then
        write(*,*) 'FATAL ERROR: QuanBO-CYL fit detuning does not match the background.'
        write(*,*) 'actual,fit detuning = ',actual_detuning,quanbo_fit_detuning
        error stop 131
    endif
end subroutine quanbo_validate_level1_background


subroutine quanbo_assemble_level1_matrix
    use the_whole_varibles
    implicit none
    integer*4 :: base_unknowns,node_count,total_unknowns,capacity
    integer*4 :: fit_index,node_index,auxiliary_row,auxiliary_column
    integer*4 :: source_columns(3),output_rows(3),source_index,output_index
    integer*4 :: node_ir,node_iz,neighbor_index
    complex*16 :: source_weights(3),output_weights(3)
    complex*16 :: pml_q_node,pml_q_lower,pml_q_upper
    complex*16 :: chi_cold,coupling_direct,coupling_auxiliary
    real*8 :: inverse_sqrt_two,thermal_speed,kappa_grid,omega_pi_squared,response_scale
    logical :: output_active(3)
    complex*16, external :: quanbo_pml_inverse_stretch

    base_unknowns=3*nr*nz
    node_count=nr*nz
    total_unknowns=base_unknowns+quanbo_fit_state_count*node_count
    capacity=A_helicon.nzmax+(12+9*quanbo_fit_state_count)*node_count
    allocate(A_quanbo.row(capacity),A_quanbo.col(capacity),A_quanbo.val(capacity))
    A_quanbo.row=0
    A_quanbo.col=0
    A_quanbo.val=(0.0d0,0.0d0)
    A_quanbo.n=total_unknowns
    A_quanbo.nzmax=A_helicon.nzmax
    A_quanbo.row(1:A_helicon.nzmax)=A_helicon.row(1:A_helicon.nzmax)
    A_quanbo.col(1:A_helicon.nzmax)=A_helicon.col(1:A_helicon.nzmax)
    A_quanbo.val(1:A_helicon.nzmax)=A_helicon.val(1:A_helicon.nzmax)

    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    thermal_speed=sqrt(2.0d0*qe_abs*till_uni/mi)
    kappa_grid=(thermal_speed/(om*dz))**2

    ! Auxiliary Q blocks.  Kappa^2=-(v_t/omega)^2 D_Z(D_Z psi), using the
    ! same complex-coordinate D_Z=(1/s_z)d_Z as Maxwell.  The auxiliary field
    ! therefore continues through the physical/PML interface; only the far
    ! outer truncation is set to zero.
    do fit_index=1,quanbo_fit_state_count
        do node_ir=1,nr
            do node_iz=1,nz
                node_index=nz*(node_ir-1)+node_iz
                auxiliary_row=base_unknowns+(fit_index-1)*node_count+node_index
                pml_q_node=quanbo_pml_inverse_stretch(dble(node_iz))
                pml_q_lower=quanbo_pml_inverse_stretch(dble(node_iz)-0.5d0)
                pml_q_upper=quanbo_pml_inverse_stretch(dble(node_iz)+0.5d0)
                if(node_ir<2 .or. node_ir>nrp-1)then
                    call setTriplet(auxiliary_row,auxiliary_row,(1.0d0,0.0d0),A_quanbo)
                elseif(node_iz==1 .or. node_iz==nz)then
                    call setTriplet(auxiliary_row,auxiliary_row,(1.0d0,0.0d0),A_quanbo)
                else
                    call setTriplet(auxiliary_row,auxiliary_row, &
                        kappa_grid*pml_q_node*(pml_q_lower+pml_q_upper) &
                        -quanbo_fit_pole(fit_index),A_quanbo)
                    call setTriplet(auxiliary_row,auxiliary_row-1, &
                        -kappa_grid*pml_q_node*pml_q_lower,A_quanbo)
                    call setTriplet(auxiliary_row,auxiliary_row+1, &
                        -kappa_grid*pml_q_node*pml_q_upper,A_quanbo)
                    source_columns(1)=3*node_index-2
                    neighbor_index=node_index-nz
                    source_columns(2)=3*neighbor_index-2
                    source_columns(3)=3*node_index-1
                    source_weights(1:2)=dcmplx(0.5d0*inverse_sqrt_two,0.0d0)
                    source_weights(3)=i*inverse_sqrt_two
                    do source_index=1,3
                        call setTriplet(auxiliary_row,source_columns(source_index), &
                            -source_weights(source_index),A_quanbo)
                    enddo
                endif
            enddo
        enddo
    enddo

    ! T*(chi_cold-C*F)*S coupling.  S maps staggered Er/Etheta to E_+;
    ! T is its cylindrical mass-adjoint interpolation back to Maxwell rows.
    do node_ir=2,nrp-1
        do node_iz=2,nz-1
            node_index=nz*(node_ir-1)+node_iz
            neighbor_index=node_index-nz
            source_columns=(/3*node_index-2,3*neighbor_index-2,3*node_index-1/)
            source_weights(1:2)=dcmplx(0.5d0*inverse_sqrt_two,0.0d0)
            source_weights(3)=i*inverse_sqrt_two
            output_rows=(/3*node_index-2,3*neighbor_index-2,3*node_index-1/)
            output_weights(1:2)=dcmplx(0.5d0*inverse_sqrt_two,0.0d0)
            output_weights(3)=-i*inverse_sqrt_two
            output_active(1)=node_ir<=nrp-2 .and. FindRegion(node_ir,node_iz)==1
            output_active(2)=node_ir-1>=2 .and. FindRegion(node_ir-1,node_iz)==1
            output_active(3)=FindRegion(node_ir,node_iz)==1

            omega_pi_squared=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi)
            response_scale=omega_pi_squared/(om*om)
            chi_cold=(i*si_species(node_ir,node_iz,1,1,1) &
                +si_species(node_ir,node_iz,1,1,2))/(epson0*om)
            coupling_direct=omc2*(chi_cold-response_scale*quanbo_fit_direct)
            do output_index=1,3
                if(.not.output_active(output_index))cycle
                do source_index=1,3
                    call setTriplet(output_rows(output_index),source_columns(source_index), &
                        coupling_direct*output_weights(output_index)*source_weights(source_index), &
                        A_quanbo)
                enddo
                do fit_index=1,quanbo_fit_state_count
                    auxiliary_column=base_unknowns+(fit_index-1)*node_count+node_index
                    coupling_auxiliary=-omc2*response_scale*quanbo_fit_residue(fit_index)
                    call setTriplet(output_rows(output_index),auxiliary_column, &
                        coupling_auxiliary*output_weights(output_index),A_quanbo)
                enddo
            enddo
        enddo
    enddo
    call findnzmax(A_quanbo)
end subroutine quanbo_assemble_level1_matrix


subroutine quanbo_apply_level1_current_and_power(solution)
    use the_whole_varibles
    implicit none
    complex*16 :: solution(A_quanbo.n)
    integer*4 :: base_unknowns,node_count,node_index,fit_index
    integer*4 :: node_ir,node_iz,theta_index,local_boundary,n_boundary
    complex*16 :: e_plus,warm_scalar,cold_scalar,delta_scalar,phase
    complex*16 :: chi_cold
    complex*16, allocatable :: delta_current(:,:,:),delta_power_component(:,:,:)
    real*8 :: inverse_sqrt_two,omega_pi_squared,response_scale
    real*8 :: cell_power,z_cell,node_power,species_power
    logical, external :: quanbo_pml_physical_node,quanbo_pml_physical_cell

    base_unknowns=3*nr*nz
    node_count=nr*nz
    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    allocate(delta_current(nr,nz,3),delta_power_component(nr,nz,3))
    delta_current=(0.0d0,0.0d0)
    delta_power_component=(0.0d0,0.0d0)

    do node_ir=2,nrp-1
        do node_iz=2,nz-1
            node_index=nz*(node_ir-1)+node_iz
            e_plus=(e_int(node_ir,node_iz,1)+i*e_int(node_ir,node_iz,2))*inverse_sqrt_two
            omega_pi_squared=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi)
            response_scale=omega_pi_squared/(om*om)
            chi_cold=(i*si_species(node_ir,node_iz,1,1,1) &
                +si_species(node_ir,node_iz,1,1,2))/(epson0*om)
            warm_scalar=quanbo_fit_direct*e_plus
            do fit_index=1,quanbo_fit_state_count
                warm_scalar=warm_scalar+quanbo_fit_residue(fit_index)* &
                    solution(base_unknowns+(fit_index-1)*node_count+node_index)
            enddo
            warm_scalar=response_scale*warm_scalar
            cold_scalar=chi_cold*e_plus
            delta_scalar=warm_scalar-cold_scalar
            delta_current(node_ir,node_iz,1)=-i*epson0*om*inverse_sqrt_two*delta_scalar
            delta_current(node_ir,node_iz,2)=-epson0*om*inverse_sqrt_two*delta_scalar
            delta_power_component(node_ir,node_iz,1)=pi*delta_current(node_ir,node_iz,1) &
                *dconjg(e_int(node_ir,node_iz,1))
            delta_power_component(node_ir,node_iz,2)=pi*delta_current(node_ir,node_iz,2) &
                *dconjg(e_int(node_ir,node_iz,2))
        enddo
    enddo
    do node_iz=1,nz
        if(quanbo_pml_physical_node(node_iz))cycle
        delta_current(:,node_iz,:)=0.0d0
        delta_power_component(:,node_iz,:)=0.0d0
    enddo

    jp_m=jp_m+delta_current
    quanbo_delta_current_peak=max(quanbo_delta_current_peak,maxval(abs(delta_current)))
    if(maxwellcount==0)then
        write(*,'(a,i4,a,es12.4)') 'QuanBO-CYL mode ',m, &
            ': max|Delta J_ion,+|=',maxval(abs(delta_current))
    endif
    do theta_index=1,nth
        phase=exp(im*th(theta_index))
        jp_record(:,theta_index,:,:)=jp_record(:,theta_index,:,:)+delta_current*phase
        jp_AC(:,theta_index,:,:)=jp_AC(:,theta_index,:,:)+delta_current*phase
    enddo
    power_depo_rthz=power_depo_rthz+real(delta_power_component,kind=8)
    power_depo_species_m(:,:,1,m)=power_depo_species_m(:,:,1,m) &
        +sum(delta_power_component,dim=3)
    power_depo_2D=sum(power_depo_rthz,dim=3)

    n_boundary=nint(0.8d0*nrp)
    do node_ir=1,nrp-1
        do node_iz=1,nz-1
            if(.not.quanbo_pml_physical_cell(node_iz))cycle
            cell_power=ds/4.0d0*( &
                sum(real(delta_power_component(node_ir,node_iz,:),kind=8))*r(node_ir) &
                +sum(real(delta_power_component(node_ir+1,node_iz,:),kind=8))*r(node_ir+1) &
                +sum(real(delta_power_component(node_ir,node_iz+1,:),kind=8))*r(node_ir) &
                +sum(real(delta_power_component(node_ir+1,node_iz+1,:),kind=8))*r(node_ir+1))
            ptotal=ptotal+cell_power
            ptotal_species(1)=ptotal_species(1)+cell_power
            if(cell_power>=0.0d0)then
                ptotal_species_positive(1)=ptotal_species_positive(1)+cell_power
            else
                ptotal_species_negative(1)=ptotal_species_negative(1)+cell_power
            endif
            z_cell=0.5d0*(z(node_iz)+z(node_iz+1))
            if(iswitch_cancel_Erf_before_peak==0 .or. z_cell>=zBPeak+1.0d-3)then
                ptotal_applied=ptotal_applied+cell_power
                ptotal_species_applied(1)=ptotal_species_applied(1)+cell_power
            endif
            if(node_ir<n_boundary)then
                ptotal_inside=ptotal_inside+cell_power
            else
                ptotal_boundary=ptotal_boundary+cell_power
            endif
            ptotal_m(m)=ptotal_m(m)+cell_power
        enddo
    enddo
    deallocate(delta_current,delta_power_component)
end subroutine quanbo_apply_level1_current_and_power


subroutine quanbo_record_health_history
    use the_whole_varibles
    implicit none
    integer*4 :: health_unit,health_status
    integer(kind=8) :: health_size
    logical :: health_exists
    character*512 :: health_path

    if(iswitch_log/=1)return
    health_path=trim(outputDir)//'1quanbo_health_history.dat'
    health_size=0_8
    inquire(file=trim(health_path),exist=health_exists,size=health_size)
    open(newunit=health_unit,file=trim(health_path),status='unknown', &
        position='append',action='write',iostat=health_status)
    if(health_status/=0)return
    if(.not.health_exists .or. health_size==0_8)then
        write(health_unit,'(a)') '# QuanBO-CYL Level-1 monolithic auxiliary-field health.'
        write(health_unit,'(a)') '# t_s maxwellcount level states detuning kappa_min kappa_max ' // &
            'fit_max_error fit_passivity_margin linear_relative_residual axis_relative_error ' // &
            'max_auxiliary max_delta_ion_current_Apm2 ion_power_W electron_power_W'
    endif
    write(health_unit,'(es24.16e3,1x,3(i12,1x),12(es24.16e3,1x))') &
        t,maxwellcount,quanboPhysicsLevel,quanbo_fit_state_count, &
        quanbo_fit_detuning,quanbo_fit_kappa_min,quanbo_fit_kappa_max, &
        quanbo_fit_max_error,quanbo_fit_passivity_margin, &
        fdfd_relative_residual_max,fdfd_axis_regularity_relative_error, &
        quanbo_auxiliary_peak,quanbo_delta_current_peak, &
        ptotal_species(1),ptotal_species(2)
    close(health_unit)
end subroutine quanbo_record_health_history


subroutine quanbo_read_fit_bank_file
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4, parameter :: audit_detuning_count=33,audit_kappa_count=129
    integer*4 :: fit_unit,fit_status,fit_index,detuning_index,kappa_index
    real*8 :: pole_real,pole_imag,residue_real,residue_imag,direct_real,direct_imag
    real*8 :: detuning,kappa,ratio,z_value_real,z_value_imag,z_prime_real,z_prime_imag
    real*8 :: reference_peak,error_peak,minimum_imaginary,relative_error
    complex*16 :: d_value,y_value,h_value,fitted_response,reference_response
    character*64 :: fit_header

    open(newunit=fit_unit,file=trim(quanboFitFile),status='old',action='read',iostat=fit_status)
    if(fit_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open QuanBO-CYL response bank: ',trim(quanboFitFile)
        error stop 136
    endif
    read(fit_unit,'(a)',iostat=fit_status)fit_header
    if(fit_status/=0 .or. trim(fit_header)/='QUANBO_CYL_FIT_V2')then
        write(*,*) 'FATAL ERROR: Level 2 requires a QUANBO_CYL_FIT_V2 response bank.'
        error stop 137
    endif
    quanbo_fit_schema=2
    read(fit_unit,*,iostat=fit_status)quanbo_fit_state_count
    if(fit_status/=0 .or. quanbo_fit_state_count<1 .or. quanbo_fit_state_count>128)then
        ! Wide two-sided causal bands may need many poles to resolve the
        ! collision-broadened Landau cut without extrapolating a low-order
        ! bank.  The upper bound remains finite so malformed resources cannot
        ! drive an unbounded sparse allocation.
        write(*,*) 'FATAL ERROR: Level-2 response-bank state count must be in [1,128].'
        error stop 138
    endif
    read(fit_unit,*,iostat=fit_status)quanbo_fit_detuning_min, &
        quanbo_fit_detuning_max,quanbo_fit_collision_fraction, &
        quanbo_fit_kappa_min,quanbo_fit_kappa_max,quanbo_fit_max_error, &
        quanbo_fit_passivity_margin
    if(fit_status/=0 .or. &
        .not.ieee_is_finite(quanbo_fit_detuning_min) .or. &
        .not.ieee_is_finite(quanbo_fit_detuning_max) .or. &
        .not.ieee_is_finite(quanbo_fit_collision_fraction) .or. &
        .not.ieee_is_finite(quanbo_fit_kappa_min) .or. &
        .not.ieee_is_finite(quanbo_fit_kappa_max) .or. &
        .not.ieee_is_finite(quanbo_fit_max_error) .or. &
        .not.ieee_is_finite(quanbo_fit_passivity_margin) .or. &
        quanbo_fit_detuning_min>=0.0d0 .or. quanbo_fit_detuning_max<=0.0d0 .or. &
        quanbo_fit_collision_fraction<=0.0d0 .or. &
        quanbo_fit_kappa_min<=0.0d0 .or. &
        quanbo_fit_kappa_max<=quanbo_fit_kappa_min .or. &
        quanbo_fit_max_error<0.0d0 .or. quanbo_fit_max_error>5.0d-4 .or. &
        quanbo_fit_passivity_margin< -10.0d0*epsilon(1.0d0))then
        write(*,*) 'FATAL ERROR: Level-2 response-bank metadata failed its safety gate.'
        error stop 139
    endif
    read(fit_unit,*,iostat=fit_status)direct_real,direct_imag
    if(fit_status/=0 .or. .not.ieee_is_finite(direct_real) .or. &
        .not.ieee_is_finite(direct_imag))then
        write(*,*) 'FATAL ERROR: invalid Level-2 response-bank direct coefficient.'
        error stop 140
    endif
    quanbo_fit_direct=dcmplx(direct_real,direct_imag)
    if(allocated(quanbo_fit_pole))deallocate(quanbo_fit_pole,quanbo_fit_residue)
    allocate(quanbo_fit_pole(quanbo_fit_state_count))
    allocate(quanbo_fit_residue(quanbo_fit_state_count))
    do fit_index=1,quanbo_fit_state_count
        read(fit_unit,*,iostat=fit_status)pole_real,pole_imag,residue_real,residue_imag
        if(fit_status/=0 .or. .not.ieee_is_finite(pole_real) .or. &
            .not.ieee_is_finite(pole_imag) .or. &
            .not.ieee_is_finite(residue_real) .or. &
            .not.ieee_is_finite(residue_imag))then
            write(*,*) 'FATAL ERROR: invalid Level-2 response-bank state ',fit_index
            error stop 141
        endif
        quanbo_fit_pole(fit_index)=dcmplx(pole_real,pole_imag)
        quanbo_fit_residue(fit_index)=dcmplx(residue_real,residue_imag)
    enddo
    close(fit_unit)

    ! Independent compact-file audit on a tensor grid spanning both sides of
    ! resonance.  kappa=0 uses the analytic collisional cold limit -1/d.
    reference_peak=0.0d0
    error_peak=0.0d0
    minimum_imaginary=huge(1.0d0)
    ratio=quanbo_fit_kappa_max/quanbo_fit_kappa_min
    do detuning_index=0,audit_detuning_count-1
        detuning=quanbo_fit_detuning_min+ &
            (quanbo_fit_detuning_max-quanbo_fit_detuning_min) &
            *dble(detuning_index)/dble(audit_detuning_count-1)
        d_value=dcmplx(detuning,quanbo_fit_collision_fraction)
        do kappa_index=0,audit_kappa_count-1
            if(kappa_index==0)then
                kappa=0.0d0
                reference_response=-1.0d0/d_value
                y_value=(0.0d0,0.0d0)
            else
                kappa=quanbo_fit_kappa_min*ratio** &
                    (dble(kappa_index-1)/dble(audit_kappa_count-2))
                call zetaJpole(real(d_value,kind=8)/kappa,aimag(d_value)/kappa, &
                    z_value_real,z_value_imag,z_prime_real,z_prime_imag)
                reference_response=dcmplx(z_value_real,z_value_imag)/kappa
                y_value=(kappa/d_value)**2
            endif
            h_value=quanbo_fit_direct
            do fit_index=1,quanbo_fit_state_count
                h_value=h_value+quanbo_fit_residue(fit_index) &
                    /(y_value-quanbo_fit_pole(fit_index))
            enddo
            fitted_response=h_value/d_value
            if(.not.ieee_is_finite(real(fitted_response,kind=8)) .or. &
                .not.ieee_is_finite(aimag(fitted_response)))then
                write(*,*) 'FATAL ERROR: nonfinite Level-2 response during runtime audit.'
                error stop 142
            endif
            reference_peak=max(reference_peak,abs(reference_response))
            error_peak=max(error_peak,abs(fitted_response-reference_response))
            minimum_imaginary=min(minimum_imaginary,aimag(fitted_response))
        enddo
    enddo
    relative_error=error_peak/max(reference_peak,tiny(1.0d0))
    if(relative_error>7.5d-4 .or. &
        minimum_imaginary< -100.0d0*epsilon(1.0d0)*max(1.0d0,reference_peak))then
        write(*,*) 'FATAL ERROR: Level-2 response bank failed runtime accuracy/passivity audit.'
        write(*,*) 'relative error, minimum Im(F) = ',relative_error,minimum_imaginary
        error stop 143
    endif
end subroutine quanbo_read_fit_bank_file


subroutine quanbo_read_electron_landau_fit_file
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: fit_unit,fit_status,fit_index,detuning_index,collision_index,kappa_index
    real*8 :: pole_real,pole_imag,residue_real,residue_imag
    real*8 :: detuning,collision,kappa,z_real,z_imag,zp_real,zp_imag
    real*8 :: reference_peak,error_peak,minimum_imaginary,relative_error
    complex*16 :: d_value,y_value,g_value,fitted_response,reference_response,zeta_value
    character*64 :: fit_header

    open(newunit=fit_unit,file=trim(quanboElectronLandauFitFile),status='old', &
        action='read',iostat=fit_status)
    if(fit_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open electron Landau response bank: ', &
            trim(quanboElectronLandauFitFile)
        error stop 156
    endif
    read(fit_unit,'(a)',iostat=fit_status)fit_header
    if(fit_status/=0 .or. trim(fit_header)/='QUANBO_ELECTRON_LANDAU_FIT_V1')then
        write(*,*) 'FATAL ERROR: electron closure requires QUANBO_ELECTRON_LANDAU_FIT_V1.'
        error stop 157
    endif
    read(fit_unit,*,iostat=fit_status)quanbo_electron_fit_state_count
    if(fit_status/=0 .or. quanbo_electron_fit_state_count<1 .or. &
        quanbo_electron_fit_state_count>24)then
        write(*,*) 'FATAL ERROR: electron Landau state count must be in [1,24].'
        error stop 158
    endif
    read(fit_unit,*,iostat=fit_status)quanbo_electron_fit_detuning_min, &
        quanbo_electron_fit_detuning_max,quanbo_electron_fit_collision_min, &
        quanbo_electron_fit_collision_max,quanbo_electron_fit_kappa_max, &
        quanbo_electron_fit_max_error,quanbo_electron_fit_passivity_margin
    if(fit_status/=0 .or. &
        .not.ieee_is_finite(quanbo_electron_fit_detuning_min) .or. &
        .not.ieee_is_finite(quanbo_electron_fit_detuning_max) .or. &
        .not.ieee_is_finite(quanbo_electron_fit_collision_min) .or. &
        .not.ieee_is_finite(quanbo_electron_fit_collision_max) .or. &
        .not.ieee_is_finite(quanbo_electron_fit_kappa_max) .or. &
        .not.ieee_is_finite(quanbo_electron_fit_max_error) .or. &
        .not.ieee_is_finite(quanbo_electron_fit_passivity_margin) .or. &
        quanbo_electron_fit_detuning_min<=0.0d0 .or. &
        quanbo_electron_fit_detuning_max<=quanbo_electron_fit_detuning_min .or. &
        quanbo_electron_fit_collision_min<=0.0d0 .or. &
        quanbo_electron_fit_collision_max<=quanbo_electron_fit_collision_min .or. &
        quanbo_electron_fit_kappa_max<=0.0d0 .or. &
        quanbo_electron_fit_max_error<0.0d0 .or. &
        quanbo_electron_fit_max_error>1.0d-3 .or. &
        quanbo_electron_fit_passivity_margin< -100.0d0*epsilon(1.0d0))then
        write(*,*) 'FATAL ERROR: electron Landau response-bank metadata failed its safety gate.'
        error stop 159
    endif
    if(allocated(quanbo_electron_fit_pole))then
        deallocate(quanbo_electron_fit_pole,quanbo_electron_fit_residue)
    endif
    allocate(quanbo_electron_fit_pole(quanbo_electron_fit_state_count))
    allocate(quanbo_electron_fit_residue(quanbo_electron_fit_state_count))
    do fit_index=1,quanbo_electron_fit_state_count
        read(fit_unit,*,iostat=fit_status)pole_real,pole_imag,residue_real,residue_imag
        if(fit_status/=0 .or. .not.ieee_is_finite(pole_real) .or. &
            .not.ieee_is_finite(pole_imag) .or. &
            .not.ieee_is_finite(residue_real) .or. &
            .not.ieee_is_finite(residue_imag))then
            write(*,*) 'FATAL ERROR: invalid electron Landau response state ',fit_index
            error stop 160
        endif
        quanbo_electron_fit_pole(fit_index)=dcmplx(pole_real,pole_imag)
        quanbo_electron_fit_residue(fit_index)=dcmplx(residue_real,residue_imag)
    enddo
    close(fit_unit)

    ! Independent audit of the actual normalized susceptibility G(y)/d,
    ! including the collisional argument zeta=(omega+i*nu-k*U)/(k*v_te).
    reference_peak=0.0d0
    error_peak=0.0d0
    minimum_imaginary=huge(1.0d0)
    do detuning_index=0,8
        detuning=quanbo_electron_fit_detuning_min+ &
            (quanbo_electron_fit_detuning_max-quanbo_electron_fit_detuning_min) &
            *dble(detuning_index)/8.0d0
        do collision_index=0,8
            collision=quanbo_electron_fit_collision_min &
                *(quanbo_electron_fit_collision_max/quanbo_electron_fit_collision_min) &
                **(dble(collision_index)/8.0d0)
            d_value=dcmplx(detuning,collision)
            do kappa_index=0,32
                if(kappa_index==0)then
                    kappa=0.0d0
                else
                    kappa=quanbo_electron_fit_kappa_max*dble(kappa_index)/32.0d0
                endif
                y_value=(kappa/d_value)**2
                if(abs(y_value)<1.0d-3)then
                    g_value=-1.0d0-1.5d0*y_value-3.75d0*y_value**2 &
                        -13.125d0*y_value**3-59.0625d0*y_value**4
                    reference_response=g_value/d_value
                else
                    zeta_value=d_value/kappa
                    call zetaJpole(real(zeta_value,kind=8),aimag(zeta_value), &
                        z_real,z_imag,zp_real,zp_imag)
                    reference_response=2.0d0*d_value*(1.0d0+zeta_value &
                        *dcmplx(z_real,z_imag))/(kappa*kappa)
                endif
                g_value=(0.0d0,0.0d0)
                do fit_index=1,quanbo_electron_fit_state_count
                    g_value=g_value+quanbo_electron_fit_residue(fit_index) &
                        /(y_value-quanbo_electron_fit_pole(fit_index))
                enddo
                fitted_response=g_value/d_value
                if(.not.ieee_is_finite(real(fitted_response,kind=8)) .or. &
                    .not.ieee_is_finite(aimag(fitted_response)))then
                    write(*,*) 'FATAL ERROR: nonfinite electron Landau runtime response.'
                    error stop 161
                endif
                reference_peak=max(reference_peak,abs(reference_response))
                error_peak=max(error_peak,abs(fitted_response-reference_response))
                minimum_imaginary=min(minimum_imaginary,aimag(fitted_response))
            enddo
        enddo
    enddo
    relative_error=error_peak/max(reference_peak,tiny(1.0d0))
    if(relative_error>1.5d-3 .or. minimum_imaginary< &
        -100.0d0*epsilon(1.0d0)*max(1.0d0,reference_peak))then
        write(*,*) 'FATAL ERROR: electron Landau bank failed runtime accuracy/passivity audit.'
        write(*,*) 'relative error, minimum Im(chi_norm) = ',relative_error,minimum_imaginary
        error stop 162
    endif
end subroutine quanbo_read_electron_landau_fit_file


real*8 function quanbo_electron_collision_frequency(node_ir,node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    real*8 :: te_collision,vte_mean,nu_en,nu_ei

    if(quanboElectronCollisionFractionOverride>=0.0d0)then
        quanbo_electron_collision_frequency=quanboElectronCollisionFractionOverride*om
        return
    endif

    ! This exactly mirrors find_ve_vi's electron branch used to construct the
    ! cold tensor that is replaced by the Landau channel.  Keeping one nu_e in
    ! both operators makes the k_parallel -> 0 subtraction exact.
    te_collision=(tell_uni+2.0d0*t2pp_uni)/3.0d0
    vte_mean=sqrt(8.0d0*qe_abs*te_collision/(pi*me))
    nu_en=nn*sig_en*vte_mean
    nu_ei=te_collision**(-1.5d0)*10.9d0*2.91d-12*ni(node_ir,node_iz)
    quanbo_electron_collision_frequency=nu_en+nu_ei
end function quanbo_electron_collision_frequency


real*8 function quanbo_electron_auxiliary_scale()
    use the_whole_varibles
    implicit none
    real*8 :: maximum_density,maximum_response_scale

    maximum_density=maxval(ni_in_FDFD,mask=plasma_active_mask)
    maximum_response_scale=qe_abs*qe_abs*maximum_density &
        /(epson0*me*om*om)
    ! phi_l=scale*psi_l is a constant similarity transformation.  It balances
    ! the field-to-auxiliary and auxiliary-to-field arrow blocks without
    ! changing Q_l, chi_e, PML ordering, or any physical solution.
    quanbo_electron_auxiliary_scale=sqrt(max(1.0d0,maximum_response_scale))
end function quanbo_electron_auxiliary_scale


subroutine quanbo_prepare_level2_ion_closure
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: node_ir,node_iz
    integer(kind=8) :: valid_node_count
    real*8 :: node_volume,node_weight,total_weight
    real*8 :: weighted_flow,weighted_temperature
    real*8 :: flow_sample,temperature_sample

    quanbo_ion_closure_parallel_flow=vl_in_FDFD
    if(quanboAssumeZeroParallelFlow==1)quanbo_ion_closure_parallel_flow=0.0d0
    quanbo_ion_closure_parallel_temperature=till_uni
    quanbo_ion_closure_from_statistics=0
    quanbo_ion_closure_node_count=0_8
    quanbo_ion_closure_statistical_weight=0.0d0

    if(iswitch_v_closure_type/=2 .and. iswitch_T_closure_type/=2)return
    if(statistic_ready/=1)then
        if(quanboRequireStatisticalIonClosure==1 .and. maxwellcount>0)then
            write(*,*) 'FATAL ERROR: PIC ion closure was required but no completed statistic window exists.'
            error stop 170
        endif
        return
    endif

    total_weight=0.0d0
    weighted_flow=0.0d0
    weighted_temperature=0.0d0
    valid_node_count=0_8
    do node_iz=max(1,iz_inject_plane+1),nz
        do node_ir=1,nr
            if(.not.plasma_active_mask(node_ir,node_iz))cycle
            if(n_eff_depo(node_ir,node_iz)<closure_min_effective_particles)cycle
            if(n_depo(node_ir,node_iz)<=1.0d-10)cycle
            ! Use the completed PIC window itself.  The dielectric work arrays
            ! apply alpha_v smoothing and a temperature floor; neither is an
            ! actual particle moment and neither may define this closure.
            flow_sample=nu_depo(node_ir,node_iz,6)
            temperature_sample=t_depo(node_ir,node_iz,1)
            if(.not.ieee_is_finite(flow_sample) .or. &
                .not.ieee_is_finite(temperature_sample) .or. &
                temperature_sample<=0.0d0)cycle
            node_volume=plasma_node_volume(node_ir,node_iz)
            node_weight=n_depo(node_ir,node_iz)*node_volume
            if(.not.ieee_is_finite(node_weight) .or. node_weight<=0.0d0)cycle
            total_weight=total_weight+node_weight
            weighted_flow=weighted_flow+node_weight*flow_sample
            weighted_temperature=weighted_temperature+node_weight*temperature_sample
            valid_node_count=valid_node_count+1_8
        enddo
    enddo

    if(total_weight>tiny(1.0d0) .and. valid_node_count>0_8)then
        if(iswitch_v_closure_type==2)then
            quanbo_ion_closure_parallel_flow=weighted_flow/total_weight
        endif
        if(iswitch_T_closure_type==2)then
            quanbo_ion_closure_parallel_temperature=weighted_temperature/total_weight
        endif
        quanbo_ion_closure_from_statistics=1
        quanbo_ion_closure_node_count=valid_node_count
        quanbo_ion_closure_statistical_weight=total_weight
    elseif(quanboRequireStatisticalIonClosure==1 .and. maxwellcount>0)then
        write(*,*) 'FATAL ERROR: PIC ion closure has no statistically valid weighted nodes.'
        error stop 171
    endif

    if(quanbo_ion_closure_from_statistics==1)then
        write(*,'(a,i0,2(a,es12.4))') 'QuanBO-CYL PIC ion closure: nodes=', &
            quanbo_ion_closure_node_count,', U_parallel=', &
            quanbo_ion_closure_parallel_flow,', Ti_parallel=', &
            quanbo_ion_closure_parallel_temperature
    endif
end subroutine quanbo_prepare_level2_ion_closure


subroutine quanbo_validate_level2_background
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8, parameter :: direct_remote_pole=1.0d8
    real*8 :: b_min,b_max,detuning_min_actual,detuning_max_actual
    real*8 :: detuning_minus_min,detuning_minus_max
    real*8 :: parallel_temperature,thermal_speed,flow_speed,flow_ratio
    real*8 :: doppler_span,remote_pole_error
    real*8 :: electron_thermal_speed,electron_flow_ratio,electron_doppler_span
    real*8 :: electron_collision_min_actual,electron_collision_max_actual
    real*8 :: electron_collision,node_collision
    integer*4 :: node_ir,node_iz
    real*8, external :: quanbo_level2_parallel_flow
    real*8, external :: quanbo_level2_parallel_temperature
    real*8, external :: quanbo_electron_collision_frequency

    if(iswitch_T_closure_type/=1 .and. iswitch_T_closure_type/=2)then
        write(*,*) 'FATAL ERROR: QuanBO-CYL Level 2 requires preset or statistical Ti.'
        error stop 144
    endif
    parallel_temperature=quanbo_level2_parallel_temperature()
    if(.not.ieee_is_finite(parallel_temperature) .or. parallel_temperature<=0.0d0)then
        write(*,*) 'FATAL ERROR: Level-2 effective Ti_parallel must be finite and positive.'
        error stop 146
    endif
    if(quanboAssumeZeroParallelFlow/=1 .and. &
        iswitch_v_closure_type/=1 .and. iswitch_v_closure_type/=2)then
        write(*,*) 'FATAL ERROR: finite-flow Level 2 requires preset or statistical velocity.'
        error stop 145
    endif
    flow_speed=quanbo_level2_parallel_flow()
    if(.not.ieee_is_finite(flow_speed))then
        write(*,*) 'FATAL ERROR: Level-2 effective U_parallel must be finite.'
        error stop 145
    endif
    thermal_speed=sqrt(2.0d0*qe_abs*parallel_temperature/mi)
    flow_ratio=flow_speed/thermal_speed
    if(.not.any(plasma_active_mask))then
        write(*,*) 'FATAL ERROR: Level 2 found no active plasma nodes.'
        error stop 147
    endif
    b_min=minval(b0_DC(:,:,4),mask=plasma_active_mask)
    b_max=maxval(b0_DC(:,:,4),mask=plasma_active_mask)
    if(.not.ieee_is_finite(b_min) .or. .not.ieee_is_finite(b_max) .or. b_min<=0.0d0)then
        write(*,*) 'FATAL ERROR: Level 2 requires a finite nonzero magnetic field in plasma.'
        error stop 147
    endif
    detuning_min_actual=1.0d0-q_mass_i*b_max/om
    detuning_max_actual=1.0d0-q_mass_i*b_min/om
    doppler_span=abs(flow_ratio)*quanbo_fit_kappa_max
    detuning_min_actual=detuning_min_actual-doppler_span
    detuning_max_actual=detuning_max_actual+doppler_span
    if(iswitch_kinetic_Eminus==1)then
        detuning_minus_min=1.0d0+q_mass_i*b_min/om-doppler_span
        detuning_minus_max=1.0d0+q_mass_i*b_max/om+doppler_span
        detuning_min_actual=min(detuning_min_actual,detuning_minus_min)
        detuning_max_actual=max(detuning_max_actual,detuning_minus_max)
    endif
    quanbo_actual_detuning_min=detuning_min_actual
    quanbo_actual_detuning_max=detuning_max_actual
    if(detuning_min_actual<quanbo_fit_detuning_min-quanboUniformTolerance .or. &
        detuning_max_actual>quanbo_fit_detuning_max+quanboUniformTolerance)then
        quanbo_detuning_outside_fit=1
        if(quanboFullAccess==1)then
            write(*,*) 'WARNING: full_access accepts ion detuning extrapolation.'
        else
            write(*,*) 'FATAL ERROR: Level-2 local detuning exits the fitted response bank.'
        endif
        write(*,*) 'actual min,max = ',detuning_min_actual,detuning_max_actual
        write(*,*) 'bank min,max   = ',quanbo_fit_detuning_min,quanbo_fit_detuning_max
        if(quanboFullAccess/=1)error stop 148
    endif
    if(abs(flow_speed)>quanboUniformTolerance)then
        remote_pole_error=(quanbo_fit_kappa_max/ &
            max(quanbo_fit_collision_fraction,sqrt(epsilon(1.0d0))))**2 &
            /direct_remote_pole
        if(remote_pole_error>0.1d0*max(quanbo_fit_max_error,1.0d-8))then
            write(*,*) 'FATAL ERROR: flowed direct-term remote pole is not accurate enough.'
            write(*,*) 'estimated error, fit error = ',remote_pole_error,quanbo_fit_max_error
            error stop 149
        endif
    endif
    if(iswitch_electron_landau==1)then
        if(.not.ieee_is_finite(tell_uni) .or. tell_uni<=0.0d0)then
            write(*,*) 'FATAL ERROR: electron Landau closure requires positive uniform Te_parallel.'
            error stop 163
        endif
        electron_thermal_speed=sqrt(2.0d0*qe_abs*tell_uni/me)
        electron_flow_ratio=flow_speed/electron_thermal_speed
        electron_doppler_span=abs(electron_flow_ratio)*quanbo_electron_fit_kappa_max
        if(1.0d0-electron_doppler_span< &
            quanbo_electron_fit_detuning_min-quanboUniformTolerance .or. &
            1.0d0+electron_doppler_span> &
            quanbo_electron_fit_detuning_max+quanboUniformTolerance)then
            quanbo_detuning_outside_fit=1
            if(quanboFullAccess==1)then
                write(*,*) 'WARNING: full_access accepts electron detuning extrapolation.'
            else
                write(*,*) 'FATAL ERROR: electron Doppler detuning exits its fitted response bank.'
            endif
            write(*,*) 'actual min,max = ',1.0d0-electron_doppler_span, &
                1.0d0+electron_doppler_span
            if(quanboFullAccess/=1)error stop 164
        endif
        electron_collision_min_actual=huge(1.0d0)
        electron_collision_max_actual=0.0d0
        do node_ir=1,nr
            do node_iz=1,nz
                if(.not.plasma_active_mask(node_ir,node_iz))cycle
                electron_collision=quanbo_electron_collision_frequency(node_ir,node_iz)/om
                electron_collision_min_actual=min(electron_collision_min_actual, &
                    electron_collision)
                electron_collision_max_actual=max(electron_collision_max_actual, &
                    electron_collision)
            enddo
        enddo
        if(electron_collision_min_actual<quanbo_electron_fit_collision_min &
            -quanboUniformTolerance .or. &
            electron_collision_max_actual>quanbo_electron_fit_collision_max &
            +quanboUniformTolerance)then
            write(*,*) 'FATAL ERROR: electron collision fraction exits its fitted response bank.'
            write(*,*) 'actual min,max = ',electron_collision_min_actual, &
                electron_collision_max_actual
            write(*,*) 'bank min,max = ',quanbo_electron_fit_collision_min, &
                quanbo_electron_fit_collision_max
            error stop 165
        endif
    endif
end subroutine quanbo_validate_level2_background


logical function quanbo_level2_is_interior(node_ir,node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz

    if(fdfdConservativeInterface==1)then
        quanbo_level2_is_interior=.false.
        if(node_ir<2.or.node_ir>nrp.or.node_iz<1.or.node_iz>nz)return
        quanbo_level2_is_interior=plasma_active_mask(node_ir,node_iz)
        return
    endif
    quanbo_level2_is_interior=node_ir>=2 .and. node_ir<=nr-1 .and. &
        node_iz>=2 .and. node_iz<=nz-1
    if(quanbo_level2_is_interior)then
        quanbo_level2_is_interior=plasma_active_mask(node_ir,node_iz) .and. &
            FindRegion(node_ir,node_iz)==1
    endif
end function quanbo_level2_is_interior


logical function quanbo_level2_is_auxiliary_domain_node(node_ir,node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    logical, external :: quanbo_level2_is_interior,quanbo_pml_enabled

    quanbo_level2_is_auxiliary_domain_node= &
        quanbo_level2_is_interior(node_ir,node_iz)
    if(.not.quanbo_level2_is_auxiliary_domain_node .and. quanbo_pml_enabled())then
        quanbo_level2_is_auxiliary_domain_node=node_ir>=2 .and. node_ir<=nr-1 .and. &
            (node_iz==1 .or. node_iz==nz) .and. plasma_active_mask(node_ir,node_iz)
    endif
end function quanbo_level2_is_auxiliary_domain_node


subroutine quanbo_level2_kappa_stencil(node_ir,node_iz,orientation,stencil_count, &
    stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz,orientation
    integer*4, intent(out) :: stencil_count,stencil_nodes(4)
    complex*16, intent(out) :: stencil_values(4)
    integer*4 :: neighbor_ir,neighbor_iz,node_index
    real*8 :: b_abs,b_r,b_z
    real*8 :: thermal_speed,normalization
    complex*16 :: center_coefficient,pml_q_face
    complex*16, external :: quanbo_pml_inverse_stretch
    logical, external :: quanbo_level2_is_auxiliary_domain_node
    real*8, external :: quanbo_level2_parallel_temperature

    stencil_count=0
    stencil_nodes=0
    stencil_values=(0.0d0,0.0d0)
    if(.not.quanbo_level2_is_auxiliary_domain_node(node_ir,node_iz))return
    if(orientation/=1 .and. orientation/=-1)return
    b_abs=b0_DC(node_ir,node_iz,4)
    b_r=b0_DC(node_ir,node_iz,1)/b_abs
    b_z=b0_DC(node_ir,node_iz,3)/b_abs
    thermal_speed=sqrt(2.0d0*qe_abs*quanbo_level2_parallel_temperature()/mi)
    normalization=thermal_speed/om

    node_index=nz*(node_ir-1)+node_iz
    center_coefficient=(0.0d0,0.0d0)
    neighbor_ir=node_ir+orientation
    neighbor_iz=node_iz
    if(quanbo_level2_is_auxiliary_domain_node(neighbor_ir,neighbor_iz))then
        stencil_count=stencil_count+1
        stencil_nodes(stencil_count)=nz*(neighbor_ir-1)+neighbor_iz
        stencil_values(stencil_count)=dcmplx(orientation*normalization*b_r/dr,0.0d0)
        center_coefficient=center_coefficient-orientation*normalization*b_r/dr
    endif
    neighbor_ir=node_ir
    neighbor_iz=node_iz+orientation
    if(quanbo_level2_is_auxiliary_domain_node(neighbor_ir,neighbor_iz))then
        pml_q_face=quanbo_pml_inverse_stretch( &
            dble(node_iz)+0.5d0*dble(orientation))
        stencil_count=stencil_count+1
        stencil_nodes(stencil_count)=nz*(neighbor_ir-1)+neighbor_iz
        stencil_values(stencil_count)=orientation*normalization*b_z/dz*pml_q_face
        center_coefficient=center_coefficient &
            -orientation*normalization*b_z/dz*pml_q_face
    endif
    if(stencil_count>0)then
        stencil_count=stencil_count+1
        stencil_nodes(stencil_count)=node_index
        stencil_values(stencil_count)=center_coefficient
    endif
end subroutine quanbo_level2_kappa_stencil


real*8 function quanbo_level2_parallel_flow()
    use the_whole_varibles
    implicit none

    if(quanboAssumeZeroParallelFlow==1)then
        quanbo_level2_parallel_flow=0.0d0
    else
        quanbo_level2_parallel_flow=quanbo_ion_closure_parallel_flow
    endif
end function quanbo_level2_parallel_flow


real*8 function quanbo_level2_parallel_temperature()
    use the_whole_varibles
    implicit none

    quanbo_level2_parallel_temperature= &
        quanbo_ion_closure_parallel_temperature
end function quanbo_level2_parallel_temperature


integer*4 function quanbo_level2_states_per_channel()
    use the_whole_varibles
    implicit none
    real*8 :: flow_speed
    real*8, external :: quanbo_level2_parallel_flow

    flow_speed=quanbo_level2_parallel_flow()
    quanbo_level2_states_per_channel=quanbo_fit_state_count
    if(abs(flow_speed)>quanboUniformTolerance)then
        ! H(y)/a has a nonzero direct term D/a.  With flow, a=d-u*K is
        ! differential.  A remote pole represents D/a to within the response
        ! bank tolerance without introducing a dense inverse or a special
        ! first-order block.
        quanbo_level2_states_per_channel=quanbo_fit_state_count+1
    endif
end function quanbo_level2_states_per_channel


integer*4 function quanbo_level2_channel_count()
    use the_whole_varibles
    implicit none

    quanbo_level2_channel_count=1+iswitch_kinetic_Eminus
end function quanbo_level2_channel_count


integer*4 function quanbo_level2_response_state_count()
    use the_whole_varibles
    implicit none
    integer*4, external :: quanbo_level2_states_per_channel
    integer*4, external :: quanbo_level2_channel_count

    quanbo_level2_response_state_count=quanbo_level2_states_per_channel() &
        *quanbo_level2_channel_count()
    if(iswitch_electron_landau==1)then
        quanbo_level2_response_state_count=quanbo_level2_response_state_count &
            +quanbo_electron_fit_state_count
    endif
end function quanbo_level2_response_state_count


integer*4 function quanbo_level2_ion_response_state_count()
    implicit none
    integer*4, external :: quanbo_level2_states_per_channel
    integer*4, external :: quanbo_level2_channel_count

    quanbo_level2_ion_response_state_count=quanbo_level2_states_per_channel() &
        *quanbo_level2_channel_count()
end function quanbo_level2_ion_response_state_count


subroutine quanbo_level2_state_channel(state_index,local_state_index,channel_index, &
    polarization)
    implicit none
    integer*4, intent(in) :: state_index
    integer*4, intent(out) :: local_state_index,channel_index,polarization
    integer*4 :: states_per_channel,total_state_count
    integer*4, external :: quanbo_level2_states_per_channel
    integer*4, external :: quanbo_level2_ion_response_state_count

    states_per_channel=quanbo_level2_states_per_channel()
    total_state_count=quanbo_level2_ion_response_state_count()
    if(state_index<1 .or. state_index>total_state_count)then
        write(*,*) 'FATAL ERROR: invalid QuanBO-CYL response-state index ',state_index
        error stop 155
    endif
    channel_index=(state_index-1)/states_per_channel+1
    local_state_index=mod(state_index-1,states_per_channel)+1
    if(channel_index==1)then
        polarization=1
    else
        polarization=-1
    endif
end subroutine quanbo_level2_state_channel


subroutine quanbo_level2_state_coefficients(state_index,pole_value,residue_value)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: state_index
    integer*4 :: local_state_index,channel_index,polarization
    complex*16, intent(out) :: pole_value,residue_value
    real*8, parameter :: direct_remote_pole=1.0d8

    call quanbo_level2_state_channel(state_index,local_state_index,channel_index, &
        polarization)
    if(local_state_index<=quanbo_fit_state_count)then
        pole_value=quanbo_fit_pole(local_state_index)
        residue_value=quanbo_fit_residue(local_state_index)
    elseif(local_state_index==quanbo_fit_state_count+1)then
        pole_value=dcmplx(direct_remote_pole,0.0d0)
        residue_value=-quanbo_fit_direct*pole_value
    else
        write(*,*) 'FATAL ERROR: invalid QuanBO-CYL response-state index ',state_index
        error stop 155
    endif
end subroutine quanbo_level2_state_coefficients


subroutine quanbo_level2_signed_k_stencil(node_ir,node_iz,stencil_count, &
    stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    integer*4, intent(out) :: stencil_count,stencil_nodes(8)
    complex*16, intent(out) :: stencil_values(8)
    integer*4 :: local_count,local_nodes(4),candidate_nodes(3)
    integer*4 :: local_index,candidate_index,candidate_ir,candidate_iz
    integer*4 :: node_index,matched_index
    complex*16 :: local_values(4),coefficient
    real*8 :: mass_ratio
    logical, external :: quanbo_level2_is_interior,quanbo_level2_is_auxiliary_domain_node

    stencil_count=0
    stencil_nodes=0
    stencil_values=(0.0d0,0.0d0)
    if(.not.quanbo_level2_is_interior(node_ir,node_iz))return
    node_index=nz*(node_ir-1)+node_iz

    ! K_h=-i/2*(D_+-D_+^dagger_M), M=diag(R).  This is the signed,
    ! cylindrical-mass-self-adjoint companion of the positive Kappa_h^2
    ! energy operator used by the no-flow bank.
    call quanbo_level2_kappa_stencil(node_ir,node_iz,1,local_count, &
        local_nodes,local_values)
    do local_index=1,local_count
        coefficient=-0.5d0*i*local_values(local_index)
        call add_value(local_nodes(local_index),coefficient)
    enddo

    candidate_nodes=(/node_index,nz*(node_ir-2)+node_iz,node_index-1/)
    do candidate_index=1,3
        candidate_ir=(candidate_nodes(candidate_index)-1)/nz+1
        candidate_iz=candidate_nodes(candidate_index)-nz*(candidate_ir-1)
        if(.not.quanbo_level2_is_auxiliary_domain_node(candidate_ir,candidate_iz))cycle
        call quanbo_level2_kappa_stencil(candidate_ir,candidate_iz,1,local_count, &
            local_nodes,local_values)
        do local_index=1,local_count
            if(local_nodes(local_index)/=node_index)cycle
            mass_ratio=r(candidate_ir)/r(node_ir)
            ! Analytic transpose, not a Hermitian conjugate: conjugating the
            ! complex stretch would turn absorption into |1/s_z|**2 and break
            ! the coordinate continuation.  The unstretched coefficients are
            ! real, so this is identical to the released physical operator.
            coefficient=0.5d0*i*mass_ratio*local_values(local_index)
            call add_value(candidate_nodes(candidate_index),coefficient)
        enddo
    enddo

contains
    subroutine add_value(column_node,value)
        implicit none
        integer*4, intent(in) :: column_node
        complex*16, intent(in) :: value

        do matched_index=1,stencil_count
            if(stencil_nodes(matched_index)==column_node)then
                stencil_values(matched_index)=stencil_values(matched_index)+value
                return
            endif
        enddo
        stencil_count=stencil_count+1
        if(stencil_count>size(stencil_nodes))then
            write(*,*) 'FATAL ERROR: signed-K stencil capacity exceeded.'
            error stop 155
        endif
        stencil_nodes(stencil_count)=column_node
        stencil_values(stencil_count)=value
    end subroutine add_value
end subroutine quanbo_level2_signed_k_stencil


subroutine quanbo_level2_doppler_stencil(node_ir,node_iz,flow_ratio,polarization, &
    stencil_count, &
    stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz,polarization
    real*8, intent(in) :: flow_ratio
    integer*4, intent(out) :: stencil_count,stencil_nodes(8)
    complex*16, intent(out) :: stencil_values(8)
    integer*4 :: node_index,local_index,matched_index
    complex*16 :: d_value
    real*8 :: b_abs

    call quanbo_level2_signed_k_stencil(node_ir,node_iz,stencil_count, &
        stencil_nodes,stencil_values)
    stencil_values(1:stencil_count)=-flow_ratio*stencil_values(1:stencil_count)
    node_index=nz*(node_ir-1)+node_iz
    b_abs=b0_DC(node_ir,node_iz,4)
    d_value=dcmplx(1.0d0-dble(polarization)*q_mass_i*b_abs/om, &
        quanbo_fit_collision_fraction)
    do local_index=1,stencil_count
        if(stencil_nodes(local_index)==node_index)then
            stencil_values(local_index)=stencil_values(local_index)+d_value
            return
        endif
    enddo
    matched_index=stencil_count+1
    if(matched_index>size(stencil_nodes))then
        write(*,*) 'FATAL ERROR: Doppler stencil capacity exceeded.'
        error stop 155
    endif
    stencil_count=matched_index
    stencil_nodes(stencil_count)=node_index
    stencil_values(stencil_count)=d_value
end subroutine quanbo_level2_doppler_stencil


subroutine quanbo_level2_electron_kappa_stencil(node_ir,node_iz,orientation, &
    stencil_count,stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz,orientation
    integer*4, intent(out) :: stencil_count,stencil_nodes(4)
    complex*16, intent(out) :: stencil_values(4)
    real*8 :: ion_thermal_speed,electron_thermal_speed,scale
    real*8, external :: quanbo_level2_parallel_temperature

    call quanbo_level2_kappa_stencil(node_ir,node_iz,orientation,stencil_count, &
        stencil_nodes,stencil_values)
    ion_thermal_speed=sqrt(2.0d0*qe_abs*quanbo_level2_parallel_temperature()/mi)
    electron_thermal_speed=sqrt(2.0d0*qe_abs*tell_uni/me)
    scale=electron_thermal_speed/ion_thermal_speed
    stencil_values(1:stencil_count)=scale*stencil_values(1:stencil_count)
end subroutine quanbo_level2_electron_kappa_stencil


subroutine quanbo_level2_electron_signed_k_stencil(node_ir,node_iz,stencil_count, &
    stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    integer*4, intent(out) :: stencil_count,stencil_nodes(8)
    complex*16, intent(out) :: stencil_values(8)
    real*8 :: ion_thermal_speed,electron_thermal_speed,scale
    real*8, external :: quanbo_level2_parallel_temperature

    call quanbo_level2_signed_k_stencil(node_ir,node_iz,stencil_count,stencil_nodes, &
        stencil_values)
    ion_thermal_speed=sqrt(2.0d0*qe_abs*quanbo_level2_parallel_temperature()/mi)
    electron_thermal_speed=sqrt(2.0d0*qe_abs*tell_uni/me)
    scale=electron_thermal_speed/ion_thermal_speed
    stencil_values(1:stencil_count)=scale*stencil_values(1:stencil_count)
end subroutine quanbo_level2_electron_signed_k_stencil


subroutine quanbo_level2_electron_doppler_stencil(node_ir,node_iz,flow_ratio, &
    stencil_count,stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    real*8, intent(in) :: flow_ratio
    integer*4, intent(out) :: stencil_count,stencil_nodes(8)
    complex*16, intent(out) :: stencil_values(8)
    integer*4 :: node_index,local_index
    complex*16 :: d_value
    real*8, external :: quanbo_electron_collision_frequency

    call quanbo_level2_electron_signed_k_stencil(node_ir,node_iz,stencil_count, &
        stencil_nodes,stencil_values)
    stencil_values(1:stencil_count)=-flow_ratio*stencil_values(1:stencil_count)
    node_index=nz*(node_ir-1)+node_iz
    d_value=dcmplx(1.0d0,quanbo_electron_collision_frequency(node_ir,node_iz)/om)
    do local_index=1,stencil_count
        if(stencil_nodes(local_index)==node_index)then
            stencil_values(local_index)=stencil_values(local_index)+d_value
            return
        endif
    enddo
    stencil_count=stencil_count+1
    if(stencil_count>size(stencil_nodes))then
        write(*,*) 'FATAL ERROR: electron Doppler stencil capacity exceeded.'
        error stop 166
    endif
    stencil_nodes(stencil_count)=node_index
    stencil_values(stencil_count)=d_value
end subroutine quanbo_level2_electron_doppler_stencil


subroutine quanbo_assemble_level2_matrix
    use the_whole_varibles
    implicit none
    integer*4 :: base_unknowns,node_count,total_unknowns,capacity,response_state_count
    integer*4 :: ion_response_state_count,electron_state_start,electron_local_index
    integer*4 :: response_index,node_index,auxiliary_row,auxiliary_column
    integer*4 :: local_state_index,channel_index,polarization,states_per_channel
    integer*4 :: node_ir,node_iz,neighbor_index,source_index,output_index
    integer*4 :: source_columns(5),output_rows(5),stencil_count
    integer*4 :: stencil_nodes(4),stencil_row,stencil_column,row_ir,orientation
    integer*4 :: doppler_count,doppler_nodes(8),second_count,second_nodes(8)
    integer*4 :: doppler_index,second_index,intermediate_ir,intermediate_iz
    integer(kind=8) :: capacity_estimate,interior_node_count
    complex*16 :: source_weights(5),output_weights(5),stencil_values(4)
    complex*16 :: doppler_values(8),second_values(8)
    complex*16 :: d_value,local_direct,local_pole,local_residue
    complex*16 :: pole_value,residue_value
    complex*16 :: chi_cold,coupling_direct,coupling_auxiliary,field_line_theta_current
    real*8 :: inverse_sqrt_two,thermal_speed,omega_pi_squared,response_scale
    real*8 :: b_abs,b_r,b_z,mass_ratio,flow_speed,flow_ratio
    real*8 :: electron_thermal_speed,electron_flow_ratio,omega_pe_squared
    real*8 :: electron_auxiliary_scale
    logical :: flow_active
    logical :: output_active(5)
    logical, external :: quanbo_level2_is_interior
    integer*4, external :: quanbo_level2_response_state_count
    integer*4, external :: quanbo_level2_ion_response_state_count
    integer*4, external :: quanbo_level2_states_per_channel
    real*8, external :: quanbo_level2_parallel_flow
    real*8, external :: quanbo_level2_parallel_temperature
    real*8, external :: quanbo_electron_auxiliary_scale

    base_unknowns=3*nr*nz
    node_count=nr*nz
    response_state_count=quanbo_level2_response_state_count()
    ion_response_state_count=quanbo_level2_ion_response_state_count()
    electron_state_start=ion_response_state_count+1
    states_per_channel=quanbo_level2_states_per_channel()
    total_unknowns=base_unknowns+response_state_count*node_count
    interior_node_count=0_8
    do node_ir=1,nr
        do node_iz=1,nz
            if(quanbo_level2_is_interior(node_ir,node_iz))then
                interior_node_count=interior_node_count+1_8
            endif
        enddo
    enddo
    ! Every auxiliary state has one far-boundary/inactive diagonal, whereas
    ! its composed Doppler, Kappa-energy, source and output stencils exist
    ! only on active plasma nodes.  Counting all 140 possible triplets on the
    ! full R-Z rectangle wasted several gigabytes for narrow plasma columns.
    ! This is a conservative capacity estimate only; it does not alter any
    ! assembled matrix entry.
    capacity_estimate=int(A_helicon.nzmax,kind=8)+128_8*interior_node_count &
        +int(response_state_count,kind=8)*(int(node_count,kind=8) &
        +140_8*interior_node_count)
    if(capacity_estimate>int(huge(capacity),kind=8))then
        write(*,*) 'FATAL ERROR: QuanBO-CYL sparse capacity exceeds 32-bit storage.'
        error stop 172
    endif
    capacity=int(capacity_estimate,kind=4)
    allocate(A_quanbo.row(capacity),A_quanbo.col(capacity),A_quanbo.val(capacity))
    A_quanbo.row=0
    A_quanbo.col=0
    A_quanbo.val=(0.0d0,0.0d0)
    A_quanbo.n=total_unknowns
    A_quanbo.nzmax=A_helicon.nzmax
    A_quanbo.row(1:A_helicon.nzmax)=A_helicon.row(1:A_helicon.nzmax)
    A_quanbo.col(1:A_helicon.nzmax)=A_helicon.col(1:A_helicon.nzmax)
    A_quanbo.val(1:A_helicon.nzmax)=A_helicon.val(1:A_helicon.nzmax)

    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    thermal_speed=sqrt(2.0d0*qe_abs*quanbo_level2_parallel_temperature()/mi)
    flow_speed=quanbo_level2_parallel_flow()
    flow_ratio=flow_speed/thermal_speed
    electron_thermal_speed=sqrt(2.0d0*qe_abs*tell_uni/me)
    electron_flow_ratio=flow_speed/electron_thermal_speed
    electron_auxiliary_scale=quanbo_electron_auxiliary_scale()
    flow_active=abs(flow_speed)>quanboUniformTolerance

    ! Local pole/source rows.  Kappa^2 is added below as the squared,
    ! cylindrical-mass-self-adjoint field-line derivative.
    do response_index=1,ion_response_state_count
        call quanbo_level2_state_coefficients(response_index,pole_value,residue_value)
        call quanbo_level2_state_channel(response_index,local_state_index,channel_index, &
            polarization)
        do node_ir=1,nr
            do node_iz=1,nz
                node_index=nz*(node_ir-1)+node_iz
                auxiliary_row=base_unknowns+(response_index-1)*node_count+node_index
                if(quanbo_level2_is_interior(node_ir,node_iz))then
                    b_abs=b0_DC(node_ir,node_iz,4)
                    b_r=b0_DC(node_ir,node_iz,1)/b_abs
                    b_z=b0_DC(node_ir,node_iz,3)/b_abs
                    d_value=dcmplx(1.0d0-dble(polarization)*q_mass_i*b_abs/om, &
                        quanbo_fit_collision_fraction)
                    if(flow_active)then
                        ! Q_l=Kappa_h^2-P_l*(d-u*K_h)^2.  The two Doppler
                        ! factors are explicitly composed, preserving the
                        ! coefficient/derivative order in nonuniform B.
                        call quanbo_level2_doppler_stencil(node_ir,node_iz,flow_ratio, &
                            polarization,doppler_count,doppler_nodes,doppler_values)
                        do doppler_index=1,doppler_count
                            intermediate_ir=(doppler_nodes(doppler_index)-1)/nz+1
                            intermediate_iz=doppler_nodes(doppler_index) &
                                -nz*(intermediate_ir-1)
                            call quanbo_level2_doppler_stencil(intermediate_ir, &
                                intermediate_iz,flow_ratio,polarization,second_count, &
                                second_nodes,second_values)
                            do second_index=1,second_count
                                auxiliary_column=base_unknowns+(response_index-1) &
                                    *node_count+second_nodes(second_index)
                                call setTriplet(auxiliary_row,auxiliary_column, &
                                    -pole_value*doppler_values(doppler_index) &
                                    *second_values(second_index),A_quanbo)
                            enddo
                        enddo
                    else
                        local_pole=d_value*d_value*pole_value
                        call setTriplet(auxiliary_row,auxiliary_row,-local_pole,A_quanbo)
                    endif
                    neighbor_index=node_index-nz
                    source_columns=(/3*node_index-2,3*neighbor_index-2, &
                        3*node_index-1,3*node_index,3*(node_index-1)/)
                    source_weights(1:2)=dcmplx(0.5d0*b_z*inverse_sqrt_two,0.0d0)
                    source_weights(3)=dble(polarization)*i*inverse_sqrt_two
                    source_weights(4:5)=dcmplx(-0.5d0*b_r*inverse_sqrt_two,0.0d0)
                    do source_index=1,5
                        call setTriplet(auxiliary_row,source_columns(source_index), &
                            -source_weights(source_index),A_quanbo)
                    enddo
                else
                    ! Axis, radial plasma edge and the far PML truncation.  No
                    ! condition is applied at the physical/PML interface.
                    call setTriplet(auxiliary_row,auxiliary_row,(1.0d0,0.0d0),A_quanbo)
                endif
            enddo
        enddo
    enddo

    ! The paired forward/backward field-line differences remove directional
    ! bias.  Their R-weighted energy form M^-1 D^H M D is self-adjoint,
    ! preserves the coefficient-between-derivatives order, and has the
    ! checkerboard-free axial symbol 4*sin(k*dz/2)^2*(v_t/(omega*dz))^2.
    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
            node_index=nz*(node_ir-1)+node_iz
            do orientation=-1,1,2
                call quanbo_level2_kappa_stencil(node_ir,node_iz,orientation, &
                    stencil_count,stencil_nodes,stencil_values)
                do stencil_row=1,stencil_count
                    row_ir=(stencil_nodes(stencil_row)-1)/nz+1
                    intermediate_iz=stencil_nodes(stencil_row)-nz*(row_ir-1)
                    if(.not.quanbo_level2_is_interior(row_ir,intermediate_iz))cycle
                    mass_ratio=r(node_ir)/r(row_ir)
                    do stencil_column=1,stencil_count
                        do response_index=1,ion_response_state_count
                            auxiliary_row=base_unknowns+(response_index-1)*node_count &
                                +stencil_nodes(stencil_row)
                            auxiliary_column=base_unknowns+(response_index-1)*node_count &
                                +stencil_nodes(stencil_column)
                            call setTriplet(auxiliary_row,auxiliary_column, &
                                0.5d0*mass_ratio*stencil_values(stencil_row) &
                                *stencil_values(stencil_column),A_quanbo)
                        enddo
                    enddo
                enddo
            enddo
        enddo
    enddo

    ! Electron parallel Landau rows.  The collisional Doppler operator is
    ! A_e=1+i*nu_e/omega-(U_parallel/v_te)*K_e and is composed in the fixed
    ! order A_e*A_e.  Its K_e uses the same PML stretch as Maxwell and ions.
    if(iswitch_electron_landau==1)then
        do electron_local_index=1,quanbo_electron_fit_state_count
            response_index=electron_state_start+electron_local_index-1
            pole_value=quanbo_electron_fit_pole(electron_local_index)
            do node_ir=1,nr
                do node_iz=1,nz
                    node_index=nz*(node_ir-1)+node_iz
                    auxiliary_row=base_unknowns+(response_index-1)*node_count+node_index
                    if(quanbo_level2_is_interior(node_ir,node_iz))then
                        b_abs=b0_DC(node_ir,node_iz,4)
                        b_r=b0_DC(node_ir,node_iz,1)/b_abs
                        b_z=b0_DC(node_ir,node_iz,3)/b_abs
                        call quanbo_level2_electron_doppler_stencil(node_ir,node_iz, &
                            electron_flow_ratio,doppler_count,doppler_nodes,doppler_values)
                        do doppler_index=1,doppler_count
                            intermediate_ir=(doppler_nodes(doppler_index)-1)/nz+1
                            intermediate_iz=doppler_nodes(doppler_index) &
                                -nz*(intermediate_ir-1)
                            call quanbo_level2_electron_doppler_stencil(intermediate_ir, &
                                intermediate_iz,electron_flow_ratio,second_count, &
                                second_nodes,second_values)
                            do second_index=1,second_count
                                auxiliary_column=base_unknowns+(response_index-1) &
                                    *node_count+second_nodes(second_index)
                                call setTriplet(auxiliary_row,auxiliary_column, &
                                    -pole_value*doppler_values(doppler_index) &
                                    *second_values(second_index),A_quanbo)
                            enddo
                        enddo
                        neighbor_index=node_index-nz
                        source_columns=(/3*node_index-2,3*neighbor_index-2, &
                            3*node_index-1,3*node_index,3*(node_index-1)/)
                        source_weights=(/dcmplx(0.5d0*b_r,0.0d0), &
                            dcmplx(0.5d0*b_r,0.0d0),(0.0d0,0.0d0), &
                            dcmplx(0.5d0*b_z,0.0d0),dcmplx(0.5d0*b_z,0.0d0)/)
                        do source_index=1,5
                            call setTriplet(auxiliary_row,source_columns(source_index), &
                                -electron_auxiliary_scale*source_weights(source_index), &
                                A_quanbo)
                        enddo
                    else
                        call setTriplet(auxiliary_row,auxiliary_row,(1.0d0,0.0d0),A_quanbo)
                    endif
                enddo
            enddo
        enddo

        do node_ir=2,nr-1
            do node_iz=2,nz-1
                if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
                do orientation=-1,1,2
                    call quanbo_level2_electron_kappa_stencil(node_ir,node_iz,orientation, &
                        stencil_count,stencil_nodes,stencil_values)
                    do stencil_row=1,stencil_count
                        row_ir=(stencil_nodes(stencil_row)-1)/nz+1
                        intermediate_iz=stencil_nodes(stencil_row)-nz*(row_ir-1)
                        if(.not.quanbo_level2_is_interior(row_ir,intermediate_iz))cycle
                        mass_ratio=r(node_ir)/r(row_ir)
                        do stencil_column=1,stencil_count
                            do response_index=electron_state_start,response_state_count
                                auxiliary_row=base_unknowns+(response_index-1)*node_count &
                                    +stencil_nodes(stencil_row)
                                auxiliary_column=base_unknowns+(response_index-1)*node_count &
                                    +stencil_nodes(stencil_column)
                                call setTriplet(auxiliary_row,auxiliary_column, &
                                    0.5d0*mass_ratio*stencil_values(stencil_row) &
                                    *stencil_values(stencil_column),A_quanbo)
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    endif

    ! Replace the selected local cold ion circular susceptibilities with
    ! independent nonlocal bank responses in the local
    ! (g=e_theta x b,h=e_theta) frame.  Channel 1 is E+ (n=+1); optional
    ! channel 2 is E- (n=-1).  The source/output maps remain adjoints.
    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
            node_index=nz*(node_ir-1)+node_iz
            neighbor_index=node_index-nz
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            source_columns=(/3*node_index-2,3*neighbor_index-2, &
                3*node_index-1,3*node_index,3*(node_index-1)/)
            output_rows=source_columns
            output_active(1)=FindRegion(node_ir,node_iz)==1
            output_active(2)=FindRegion(node_ir-1,node_iz)==1
            output_active(3)=FindRegion(node_ir,node_iz)==1
            output_active(4)=FindRegion(node_ir,node_iz)==1
            output_active(5)=FindRegion(node_ir,node_iz-1)==1
            omega_pi_squared=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi)
            response_scale=omega_pi_squared/(om*om)
            field_line_theta_current=b_z*si_species(node_ir,node_iz,1,1,2) &
                -b_r*si_species(node_ir,node_iz,1,3,2)
            do channel_index=1,1+iswitch_kinetic_Eminus
                if(channel_index==1)then
                    polarization=1
                else
                    polarization=-1
                endif
                source_weights(1:2)=dcmplx(0.5d0*b_z*inverse_sqrt_two,0.0d0)
                source_weights(3)=dble(polarization)*i*inverse_sqrt_two
                source_weights(4:5)=dcmplx(-0.5d0*b_r*inverse_sqrt_two,0.0d0)
                output_weights=dconjg(source_weights)
                d_value=dcmplx(1.0d0-dble(polarization)*q_mass_i*b_abs/om, &
                    quanbo_fit_collision_fraction)
                if(flow_active)then
                    local_direct=(0.0d0,0.0d0)
                else
                    local_direct=quanbo_fit_direct/d_value
                endif
                chi_cold=(i*si_species(node_ir,node_iz,1,2,2) &
                    +dble(polarization)*field_line_theta_current)/(epson0*om)
                coupling_direct=omc2*(chi_cold-response_scale*local_direct)
                do output_index=1,5
                    if(.not.output_active(output_index))cycle
                    do source_index=1,5
                        call setTriplet(output_rows(output_index), &
                            source_columns(source_index),coupling_direct &
                            *output_weights(output_index)*source_weights(source_index), &
                            A_quanbo)
                    enddo
                    do response_index=(channel_index-1)*states_per_channel+1, &
                        channel_index*states_per_channel
                        call quanbo_level2_state_coefficients(response_index,pole_value, &
                            residue_value)
                        if(flow_active)then
                            call quanbo_level2_doppler_stencil(node_ir,node_iz,flow_ratio, &
                                polarization,doppler_count,doppler_nodes,doppler_values)
                            do doppler_index=1,doppler_count
                                auxiliary_column=base_unknowns+(response_index-1)*node_count &
                                    +doppler_nodes(doppler_index)
                                coupling_auxiliary=-omc2*response_scale*residue_value &
                                    *doppler_values(doppler_index)
                                call setTriplet(output_rows(output_index),auxiliary_column, &
                                    coupling_auxiliary*output_weights(output_index),A_quanbo)
                            enddo
                        else
                            auxiliary_column=base_unknowns+(response_index-1)*node_count &
                                +node_index
                            local_residue=d_value*residue_value
                            coupling_auxiliary=-omc2*response_scale*local_residue
                            call setTriplet(output_rows(output_index),auxiliary_column, &
                                coupling_auxiliary*output_weights(output_index),A_quanbo)
                        endif
                    enddo
                enddo
            enddo
        enddo
    enddo
    if(iswitch_electron_landau==1)then
        ! Remove the local cold electron parallel projection and insert
        ! chi_e=(omega_pe^2/omega^2)*sum_l R_l*A_e*Q_l^{-1}.
        do node_ir=2,nr-1
            do node_iz=2,nz-1
                if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
                node_index=nz*(node_ir-1)+node_iz
                neighbor_index=node_index-nz
                b_abs=b0_DC(node_ir,node_iz,4)
                b_r=b0_DC(node_ir,node_iz,1)/b_abs
                b_z=b0_DC(node_ir,node_iz,3)/b_abs
                source_columns=(/3*node_index-2,3*neighbor_index-2, &
                    3*node_index-1,3*node_index,3*(node_index-1)/)
                output_rows=source_columns
                source_weights=(/dcmplx(0.5d0*b_r,0.0d0), &
                    dcmplx(0.5d0*b_r,0.0d0),(0.0d0,0.0d0), &
                    dcmplx(0.5d0*b_z,0.0d0),dcmplx(0.5d0*b_z,0.0d0)/)
                output_weights=source_weights
                output_active(1)=FindRegion(node_ir,node_iz)==1
                output_active(2)=FindRegion(node_ir-1,node_iz)==1
                output_active(3)=FindRegion(node_ir,node_iz)==1
                output_active(4)=FindRegion(node_ir,node_iz)==1
                output_active(5)=FindRegion(node_ir,node_iz-1)==1
                chi_cold=i*(b_r*b_r*si_species(node_ir,node_iz,2,1,1) &
                    +b_r*b_z*(si_species(node_ir,node_iz,2,1,3) &
                    +si_species(node_ir,node_iz,2,3,1)) &
                    +b_z*b_z*si_species(node_ir,node_iz,2,3,3))/(epson0*om)
                omega_pe_squared=qe_abs*qe_abs*ni_in_FDFD(node_ir,node_iz)/(epson0*me)
                response_scale=omega_pe_squared/(om*om)
                call quanbo_level2_electron_doppler_stencil(node_ir,node_iz, &
                    electron_flow_ratio,doppler_count,doppler_nodes,doppler_values)
                do output_index=1,5
                    if(.not.output_active(output_index))cycle
                    do source_index=1,5
                        call setTriplet(output_rows(output_index),source_columns(source_index), &
                            omc2*chi_cold*output_weights(output_index) &
                            *source_weights(source_index),A_quanbo)
                    enddo
                    do electron_local_index=1,quanbo_electron_fit_state_count
                        response_index=electron_state_start+electron_local_index-1
                        residue_value=quanbo_electron_fit_residue(electron_local_index)
                        do doppler_index=1,doppler_count
                            auxiliary_column=base_unknowns+(response_index-1)*node_count &
                                +doppler_nodes(doppler_index)
                            coupling_auxiliary=-omc2*response_scale/electron_auxiliary_scale &
                                *residue_value &
                                *doppler_values(doppler_index)
                            call setTriplet(output_rows(output_index),auxiliary_column, &
                                coupling_auxiliary*output_weights(output_index),A_quanbo)
                        enddo
                    enddo
                enddo
            enddo
        enddo
    endif
    call findnzmax(A_quanbo)
end subroutine quanbo_assemble_level2_matrix


subroutine quanbo_apply_level2_current_and_power(solution)
    use the_whole_varibles
    implicit none
    complex*16 :: solution(A_quanbo.n)
    integer*4 :: base_unknowns,node_count,node_index,response_index
    integer*4 :: channel_index,polarization,states_per_channel
    integer*4 :: response_state_count,doppler_count,doppler_nodes(8),doppler_index
    integer*4 :: node_ir,node_iz,theta_index,n_boundary,radial_limit
    complex*16 :: e_g,e_polarized,warm_scalar,cold_scalar,delta_scalar,phase
    complex*16 :: d_value,local_direct,local_residue,chi_cold,field_line_theta_current
    complex*16 :: pole_value,residue_value,doppler_values(8),doppler_response
    complex*16 :: j_g,j_h
    complex*16, allocatable :: delta_current(:,:,:),delta_power_component(:,:,:)
    real*8 :: inverse_sqrt_two,omega_pi_squared,response_scale,b_abs,b_r,b_z
    real*8 :: thermal_speed,flow_speed,flow_ratio
    real*8 :: node_power,z_node
    logical, external :: quanbo_level2_is_interior
    logical, external :: quanbo_pml_physical_node
    integer*4, external :: quanbo_level2_response_state_count
    integer*4, external :: quanbo_level2_states_per_channel
    real*8, external :: quanbo_level2_parallel_flow
    real*8, external :: quanbo_level2_parallel_temperature

    base_unknowns=3*nr*nz
    node_count=nr*nz
    response_state_count=quanbo_level2_response_state_count()
    states_per_channel=quanbo_level2_states_per_channel()
    thermal_speed=sqrt(2.0d0*qe_abs*quanbo_level2_parallel_temperature()/mi)
    flow_speed=quanbo_level2_parallel_flow()
    flow_ratio=flow_speed/thermal_speed
    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    allocate(delta_current(nr,nz,3),delta_power_component(nr,nz,3))
    delta_current=(0.0d0,0.0d0)
    delta_power_component=(0.0d0,0.0d0)

    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
            node_index=nz*(node_ir-1)+node_iz
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            e_g=b_z*e_int(node_ir,node_iz,1)-b_r*e_int(node_ir,node_iz,3)
            omega_pi_squared=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi)
            response_scale=omega_pi_squared/(om*om)
            field_line_theta_current=b_z*si_species(node_ir,node_iz,1,1,2) &
                -b_r*si_species(node_ir,node_iz,1,3,2)
            do channel_index=1,1+iswitch_kinetic_Eminus
                if(channel_index==1)then
                    polarization=1
                else
                    polarization=-1
                endif
                e_polarized=(e_g+dble(polarization)*i*e_int(node_ir,node_iz,2)) &
                    *inverse_sqrt_two
                d_value=dcmplx(1.0d0-dble(polarization)*q_mass_i*b_abs/om, &
                    quanbo_fit_collision_fraction)
                if(abs(flow_speed)>quanboUniformTolerance)then
                    local_direct=(0.0d0,0.0d0)
                else
                    local_direct=quanbo_fit_direct/d_value
                endif
                chi_cold=(i*si_species(node_ir,node_iz,1,2,2) &
                    +dble(polarization)*field_line_theta_current)/(epson0*om)
                warm_scalar=local_direct*e_polarized
                do response_index=(channel_index-1)*states_per_channel+1, &
                    channel_index*states_per_channel
                    call quanbo_level2_state_coefficients(response_index,pole_value, &
                        residue_value)
                    if(abs(flow_speed)>quanboUniformTolerance)then
                        call quanbo_level2_doppler_stencil(node_ir,node_iz,flow_ratio, &
                            polarization,doppler_count,doppler_nodes,doppler_values)
                        doppler_response=(0.0d0,0.0d0)
                        do doppler_index=1,doppler_count
                            doppler_response=doppler_response &
                                +doppler_values(doppler_index) &
                                *solution(base_unknowns+(response_index-1)*node_count &
                                +doppler_nodes(doppler_index))
                        enddo
                        warm_scalar=warm_scalar+residue_value*doppler_response
                    else
                        local_residue=d_value*residue_value
                        warm_scalar=warm_scalar+local_residue &
                            *solution(base_unknowns+(response_index-1)*node_count+node_index)
                    endif
                enddo
                warm_scalar=response_scale*warm_scalar
                cold_scalar=chi_cold*e_polarized
                delta_scalar=warm_scalar-cold_scalar
                j_g=-i*epson0*om*inverse_sqrt_two*delta_scalar
                j_h=-dble(polarization)*i*j_g
                delta_current(node_ir,node_iz,1)=delta_current(node_ir,node_iz,1)+b_z*j_g
                delta_current(node_ir,node_iz,2)=delta_current(node_ir,node_iz,2)+j_h
                delta_current(node_ir,node_iz,3)=delta_current(node_ir,node_iz,3)-b_r*j_g
            enddo
            delta_power_component(node_ir,node_iz,1)=pi*delta_current(node_ir,node_iz,1) &
                *dconjg(e_int(node_ir,node_iz,1))
            delta_power_component(node_ir,node_iz,2)=pi*delta_current(node_ir,node_iz,2) &
                *dconjg(e_int(node_ir,node_iz,2))
            delta_power_component(node_ir,node_iz,3)=pi*delta_current(node_ir,node_iz,3) &
                *dconjg(e_int(node_ir,node_iz,3))
        enddo
    enddo
    do node_iz=1,nz
        if(quanbo_pml_physical_node(node_iz))cycle
        delta_current(:,node_iz,:)=0.0d0
        delta_power_component(:,node_iz,:)=0.0d0
    enddo

    jp_m=jp_m+delta_current
    quanbo_delta_current_peak=max(quanbo_delta_current_peak,maxval(abs(delta_current)))
    if(maxwellcount==0)then
        write(*,'(a,i4,a,es12.4)') 'QuanBO-CYL L2 mode ',m, &
            ': max|Delta J_ion,kinetic channels|=',maxval(abs(delta_current))
    endif
    do theta_index=1,nth
        phase=exp(im*th(theta_index))
        jp_record(:,theta_index,:,:)=jp_record(:,theta_index,:,:)+delta_current*phase
        jp_AC(:,theta_index,:,:)=jp_AC(:,theta_index,:,:)+delta_current*phase
    enddo
    power_depo_rthz=power_depo_rthz+real(delta_power_component,kind=8)
    power_depo_species_m(:,:,1,m)=power_depo_species_m(:,:,1,m) &
        +sum(delta_power_component,dim=3)
    power_depo_2D=sum(power_depo_rthz,dim=3)

    n_boundary=nint(0.8d0*nrp)
    do node_iz=1,nz
        if(.not.quanbo_pml_physical_node(node_iz))cycle
        radial_limit=nrp-1
        if(iswitch_wall_expansion==2)radial_limit=min(nr-1,nr_wall(node_iz))
        do node_ir=1,radial_limit
            if(.not.plasma_active_mask(node_ir,node_iz))cycle
            node_power=real(sum(delta_power_component(node_ir,node_iz,:)),kind=8) &
                *plasma_node_rz_weight(node_ir,node_iz)
            ptotal=ptotal+node_power
            ptotal_species(1)=ptotal_species(1)+node_power
            if(node_power>=0.0d0)then
                ptotal_species_positive(1)=ptotal_species_positive(1)+node_power
            else
                ptotal_species_negative(1)=ptotal_species_negative(1)+node_power
            endif
            z_node=z(node_iz)
            if(iswitch_cancel_Erf_before_peak==0 .or. z_node>=zBPeak+1.0d-3)then
                ptotal_applied=ptotal_applied+node_power
                ptotal_species_applied(1)=ptotal_species_applied(1)+node_power
            endif
            if(node_ir<n_boundary)then
                ptotal_inside=ptotal_inside+node_power
            else
                ptotal_boundary=ptotal_boundary+node_power
            endif
            ptotal_m(m)=ptotal_m(m)+node_power
        enddo
    enddo
    deallocate(delta_current,delta_power_component)
end subroutine quanbo_apply_level2_current_and_power


subroutine quanbo_apply_level2_electron_current_and_power(solution)
    use the_whole_varibles
    implicit none
    complex*16, intent(in) :: solution(A_quanbo.n)
    integer*4 :: base_unknowns,node_count,ion_state_count,response_index
    integer*4 :: electron_local_index,node_index,node_ir,node_iz
    integer*4 :: doppler_count,doppler_nodes(8),doppler_index
    integer*4 :: theta_index,n_boundary,radial_limit
    complex*16 :: doppler_values(8),doppler_response,residue_value
    complex*16 :: e_parallel,warm_scalar,cold_scalar,delta_scalar,j_parallel
    complex*16 :: chi_cold,phase
    complex*16, allocatable :: delta_current(:,:,:),delta_power_component(:,:,:)
    real*8 :: b_abs,b_r,b_z,flow_speed,electron_thermal_speed,electron_flow_ratio
    real*8 :: omega_pe_squared,response_scale,node_power,z_node
    real*8 :: electron_auxiliary_scale
    logical, external :: quanbo_level2_is_interior,quanbo_pml_physical_node
    integer*4, external :: quanbo_level2_ion_response_state_count
    real*8, external :: quanbo_level2_parallel_flow
    real*8, external :: quanbo_electron_auxiliary_scale

    base_unknowns=3*nr*nz
    node_count=nr*nz
    ion_state_count=quanbo_level2_ion_response_state_count()
    flow_speed=quanbo_level2_parallel_flow()
    electron_thermal_speed=sqrt(2.0d0*qe_abs*tell_uni/me)
    electron_flow_ratio=flow_speed/electron_thermal_speed
    electron_auxiliary_scale=quanbo_electron_auxiliary_scale()
    allocate(delta_current(nr,nz,3),delta_power_component(nr,nz,3))
    delta_current=(0.0d0,0.0d0)
    delta_power_component=(0.0d0,0.0d0)

    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
            node_index=nz*(node_ir-1)+node_iz
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            e_parallel=b_r*e_int(node_ir,node_iz,1)+b_z*e_int(node_ir,node_iz,3)
            chi_cold=i*(b_r*b_r*si_species(node_ir,node_iz,2,1,1) &
                +b_r*b_z*(si_species(node_ir,node_iz,2,1,3) &
                +si_species(node_ir,node_iz,2,3,1)) &
                +b_z*b_z*si_species(node_ir,node_iz,2,3,3))/(epson0*om)
            omega_pe_squared=qe_abs*qe_abs*ni_in_FDFD(node_ir,node_iz)/(epson0*me)
            response_scale=omega_pe_squared/(om*om)
            call quanbo_level2_electron_doppler_stencil(node_ir,node_iz, &
                electron_flow_ratio,doppler_count,doppler_nodes,doppler_values)
            warm_scalar=(0.0d0,0.0d0)
            do electron_local_index=1,quanbo_electron_fit_state_count
                response_index=ion_state_count+electron_local_index
                residue_value=quanbo_electron_fit_residue(electron_local_index)
                doppler_response=(0.0d0,0.0d0)
                do doppler_index=1,doppler_count
                    doppler_response=doppler_response+doppler_values(doppler_index) &
                        *solution(base_unknowns+(response_index-1)*node_count &
                        +doppler_nodes(doppler_index))
                enddo
                warm_scalar=warm_scalar+residue_value*doppler_response
            enddo
            warm_scalar=response_scale/electron_auxiliary_scale*warm_scalar
            cold_scalar=chi_cold*e_parallel
            delta_scalar=warm_scalar-cold_scalar
            j_parallel=-i*epson0*om*delta_scalar
            delta_current(node_ir,node_iz,1)=b_r*j_parallel
            delta_current(node_ir,node_iz,3)=b_z*j_parallel
            delta_power_component(node_ir,node_iz,1)=pi*delta_current(node_ir,node_iz,1) &
                *dconjg(e_int(node_ir,node_iz,1))
            delta_power_component(node_ir,node_iz,3)=pi*delta_current(node_ir,node_iz,3) &
                *dconjg(e_int(node_ir,node_iz,3))
        enddo
    enddo
    do node_iz=1,nz
        if(quanbo_pml_physical_node(node_iz))cycle
        delta_current(:,node_iz,:)=0.0d0
        delta_power_component(:,node_iz,:)=0.0d0
    enddo

    jp_m=jp_m+delta_current
    quanbo_delta_current_peak=max(quanbo_delta_current_peak,maxval(abs(delta_current)))
    if(maxwellcount==0)then
        write(*,'(a,i4,a,es12.4)') 'QuanBO-CYL L2 mode ',m, &
            ': max|Delta J_e,Landau|=',maxval(abs(delta_current))
    endif
    do theta_index=1,nth
        phase=exp(im*th(theta_index))
        jp_record(:,theta_index,:,:)=jp_record(:,theta_index,:,:)+delta_current*phase
        jp_AC(:,theta_index,:,:)=jp_AC(:,theta_index,:,:)+delta_current*phase
    enddo
    power_depo_rthz=power_depo_rthz+real(delta_power_component,kind=8)
    power_depo_species_m(:,:,2,m)=power_depo_species_m(:,:,2,m) &
        +sum(delta_power_component,dim=3)
    power_depo_2D=sum(power_depo_rthz,dim=3)

    n_boundary=nint(0.8d0*nrp)
    do node_iz=1,nz
        if(.not.quanbo_pml_physical_node(node_iz))cycle
        radial_limit=nrp-1
        if(iswitch_wall_expansion==2)radial_limit=min(nr-1,nr_wall(node_iz))
        do node_ir=1,radial_limit
            if(.not.plasma_active_mask(node_ir,node_iz))cycle
            node_power=real(sum(delta_power_component(node_ir,node_iz,:)),kind=8) &
                *plasma_node_rz_weight(node_ir,node_iz)
            ptotal=ptotal+node_power
            ptotal_species(2)=ptotal_species(2)+node_power
            if(node_power>=0.0d0)then
                ptotal_species_positive(2)=ptotal_species_positive(2)+node_power
            else
                ptotal_species_negative(2)=ptotal_species_negative(2)+node_power
            endif
            z_node=z(node_iz)
            if(iswitch_cancel_Erf_before_peak==0 .or. z_node>=zBPeak+1.0d-3)then
                ptotal_applied=ptotal_applied+node_power
                ptotal_species_applied(2)=ptotal_species_applied(2)+node_power
            endif
            if(node_ir<n_boundary)then
                ptotal_inside=ptotal_inside+node_power
            else
                ptotal_boundary=ptotal_boundary+node_power
            endif
            ptotal_m(m)=ptotal_m(m)+node_power
        enddo
    enddo
    deallocate(delta_current,delta_power_component)
end subroutine quanbo_apply_level2_electron_current_and_power


subroutine quanbo_audit_level2_parallel_spectrum
    use the_whole_varibles
    implicit none
    integer*4 :: node_ir,node_iz,orientation,stencil_count,stencil_index
    integer*4 :: channel_index,polarization
    integer*4 :: stencil_nodes(4),stencil_ir,stencil_iz
    complex*16 :: stencil_values(4),directional_value,e_g
    complex*16, allocatable :: e_polarized_grid(:,:)
    real*8 :: inverse_sqrt_two,b_abs,b_r,b_z
    real*8 :: spectral_numerator,spectral_denominator,kappa_rms,out_of_band_bound
    logical, external :: quanbo_level2_is_interior,quanbo_pml_physical_node

    allocate(e_polarized_grid(nr,nz))
    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    do channel_index=1,1+iswitch_kinetic_Eminus
        if(channel_index==1)then
            polarization=1
        else
            polarization=-1
        endif
        e_polarized_grid=(0.0d0,0.0d0)
        do node_ir=2,nr-1
            do node_iz=2,nz-1
                if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
                if(.not.quanbo_pml_physical_node(node_iz))cycle
                b_abs=b0_DC(node_ir,node_iz,4)
                b_r=b0_DC(node_ir,node_iz,1)/b_abs
                b_z=b0_DC(node_ir,node_iz,3)/b_abs
                e_g=b_z*e_int(node_ir,node_iz,1)-b_r*e_int(node_ir,node_iz,3)
                e_polarized_grid(node_ir,node_iz)= &
                    (e_g+dble(polarization)*i*e_int(node_ir,node_iz,2)) &
                    *inverse_sqrt_two
            enddo
        enddo

        spectral_numerator=0.0d0
        spectral_denominator=0.0d0
        do node_ir=2,nr-1
            do node_iz=2,nz-1
                if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
                if(.not.quanbo_pml_physical_node(node_iz))cycle
                spectral_denominator=spectral_denominator+r(node_ir) &
                    *abs(e_polarized_grid(node_ir,node_iz))**2
                do orientation=-1,1,2
                    call quanbo_level2_kappa_stencil(node_ir,node_iz,orientation, &
                        stencil_count,stencil_nodes,stencil_values)
                    directional_value=(0.0d0,0.0d0)
                    do stencil_index=1,stencil_count
                        stencil_ir=(stencil_nodes(stencil_index)-1)/nz+1
                        stencil_iz=stencil_nodes(stencil_index)-nz*(stencil_ir-1)
                        directional_value=directional_value+stencil_values(stencil_index) &
                            *e_polarized_grid(stencil_ir,stencil_iz)
                    enddo
                    spectral_numerator=spectral_numerator+0.5d0*r(node_ir) &
                        *abs(directional_value)**2
                enddo
            enddo
        enddo

        if(spectral_denominator>tiny(1.0d0))then
            kappa_rms=sqrt(max(0.0d0,spectral_numerator/spectral_denominator))
            out_of_band_bound=min(1.0d0,spectral_numerator/ &
                (quanbo_fit_kappa_max**2*spectral_denominator))
            quanbo_kappa_rms_max=max(quanbo_kappa_rms_max,kappa_rms)
            quanbo_out_of_band_energy_bound_max=max( &
                quanbo_out_of_band_energy_bound_max,out_of_band_bound)
            if(maxwellcount==0)then
                write(*,'(a,i4,a,i3,2(a,es12.4))') 'QuanBO-CYL L2 mode ',m, &
                    ', polarization=',polarization,': kappa_rms=',kappa_rms, &
                    ', out-of-band energy upper bound=',out_of_band_bound
            endif
        endif
    enddo
    deallocate(e_polarized_grid)
end subroutine quanbo_audit_level2_parallel_spectrum


subroutine quanbo_audit_electron_parallel_spectrum
    use the_whole_varibles
    implicit none
    integer*4 :: node_ir,node_iz,orientation,stencil_count,stencil_index
    integer*4 :: stencil_nodes(4),stencil_ir,stencil_iz
    complex*16 :: stencil_values(4),directional_value
    complex*16, allocatable :: e_parallel_grid(:,:)
    real*8 :: b_abs,b_r,b_z,spectral_numerator,spectral_denominator
    real*8 :: kappa_rms,out_of_band_bound
    logical, external :: quanbo_level2_is_interior,quanbo_pml_physical_node

    allocate(e_parallel_grid(nr,nz))
    e_parallel_grid=(0.0d0,0.0d0)
    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
            if(.not.quanbo_pml_physical_node(node_iz))cycle
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            e_parallel_grid(node_ir,node_iz)=b_r*e_int(node_ir,node_iz,1) &
                +b_z*e_int(node_ir,node_iz,3)
        enddo
    enddo
    spectral_numerator=0.0d0
    spectral_denominator=0.0d0
    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_level2_is_interior(node_ir,node_iz))cycle
            if(.not.quanbo_pml_physical_node(node_iz))cycle
            spectral_denominator=spectral_denominator+r(node_ir) &
                *abs(e_parallel_grid(node_ir,node_iz))**2
            do orientation=-1,1,2
                call quanbo_level2_electron_kappa_stencil(node_ir,node_iz,orientation, &
                    stencil_count,stencil_nodes,stencil_values)
                directional_value=(0.0d0,0.0d0)
                do stencil_index=1,stencil_count
                    stencil_ir=(stencil_nodes(stencil_index)-1)/nz+1
                    stencil_iz=stencil_nodes(stencil_index)-nz*(stencil_ir-1)
                    directional_value=directional_value+stencil_values(stencil_index) &
                        *e_parallel_grid(stencil_ir,stencil_iz)
                enddo
                spectral_numerator=spectral_numerator+0.5d0*r(node_ir) &
                    *abs(directional_value)**2
            enddo
        enddo
    enddo
    if(spectral_denominator>tiny(1.0d0))then
        kappa_rms=sqrt(max(0.0d0,spectral_numerator/spectral_denominator))
        out_of_band_bound=min(1.0d0,spectral_numerator/ &
            (quanbo_electron_fit_kappa_max**2*spectral_denominator))
        quanbo_electron_kappa_rms_max=max(quanbo_electron_kappa_rms_max,kappa_rms)
        quanbo_electron_out_of_band_energy_bound_max=max( &
            quanbo_electron_out_of_band_energy_bound_max,out_of_band_bound)
        if(maxwellcount==0)then
            write(*,'(a,i4,2(a,es12.4))') 'QuanBO-CYL L2 mode ',m, &
                ': electron kappa_rms=',kappa_rms, &
                ', out-of-band energy upper bound=',out_of_band_bound
        endif
    endif
    deallocate(e_parallel_grid)
end subroutine quanbo_audit_electron_parallel_spectrum


subroutine quanbo_record_level2_health_history
    use the_whole_varibles
    implicit none
    integer*4 :: health_unit,health_status,health_solver,response_state_count
    integer(kind=8) :: health_size
    logical :: health_exists
    character*512 :: health_path
    real*8, external :: quanbo_level2_parallel_flow
    real*8, external :: quanbo_level2_parallel_temperature
    integer*4, external :: quanbo_level2_response_state_count

    if(iswitch_log/=1)return
    health_solver=quanboLinearSolver
    if(health_solver==0)health_solver=2
    response_state_count=quanbo_level2_response_state_count()
    health_path=trim(outputDir)//'1quanbo_level2_health_history.dat'
    health_size=0_8
    inquire(file=trim(health_path),exist=health_exists,size=health_size)
    open(newunit=health_unit,file=trim(health_path),status='unknown', &
        position='append',action='write',iostat=health_status)
    if(health_status/=0)return
    if(.not.health_exists .or. health_size==0_8)then
        write(health_unit,'(a)') '# QuanBO-CYL Level-2 nonuniform auxiliary-field health.'
        write(health_unit,'(a)') '# t_s maxwellcount level states linear_solver iterations ' // &
            'full_access detuning_outside_fit kappa_outside_fit ' // &
            'detuning_min detuning_max ' // &
            'actual_detuning_min actual_detuning_max ' // &
            'collision_fraction kappa_max fit_max_error fit_passivity_margin ' // &
            'linear_relative_residual scaled_relative_residual axis_relative_error max_auxiliary ' // &
            'max_delta_ion_current_Apm2 ion_power_W electron_power_W ' // &
            'ion_kappa_rms_max ion_out_of_band_energy_upper_bound ' // &
            'electron_kappa_rms_max electron_out_of_band_energy_upper_bound ' // &
            'parallel_flow_mps ion_parallel_temperature_eV'
    endif
    write(health_unit,'(es24.16e3,1x,8(i12,1x),21(es24.16e3,1x))') &
        t,maxwellcount,quanboPhysicsLevel,response_state_count, &
        health_solver,quanbo_linear_iterations, &
        quanboFullAccess,quanbo_detuning_outside_fit,quanbo_kappa_outside_fit, &
        quanbo_fit_detuning_min,quanbo_fit_detuning_max, &
        quanbo_actual_detuning_min,quanbo_actual_detuning_max, &
        quanbo_fit_collision_fraction,quanbo_fit_kappa_max, &
        quanbo_fit_max_error,quanbo_fit_passivity_margin, &
        fdfd_relative_residual_max,quanbo_preconditioned_residual, &
        fdfd_axis_regularity_relative_error, &
        quanbo_auxiliary_peak,quanbo_delta_current_peak, &
        ptotal_species(1),ptotal_species(2), &
        quanbo_kappa_rms_max,quanbo_out_of_band_energy_bound_max, &
        quanbo_electron_kappa_rms_max, &
        quanbo_electron_out_of_band_energy_bound_max, &
        quanbo_level2_parallel_flow(),quanbo_level2_parallel_temperature()
    close(health_unit)
end subroutine quanbo_record_level2_health_history


subroutine quanbo_record_ion_closure_history
    use the_whole_varibles
    implicit none
    integer*4 :: closure_unit,closure_status
    integer(kind=8) :: closure_size
    logical :: closure_exists
    character*512 :: closure_path

    if(iswitch_log/=1)return
    closure_path=trim(outputDir)//'1quanbo_ion_closure_history.dat'
    closure_size=0_8
    inquire(file=trim(closure_path),exist=closure_exists,size=closure_size)
    open(newunit=closure_unit,file=trim(closure_path),status='unknown', &
        position='append',action='write',iostat=closure_status)
    if(closure_status/=0)return
    if(.not.closure_exists .or. closure_size==0_8)then
        write(closure_unit,'(a)') '# t_s maxwellcount from_pic valid_nodes ' // &
            'density_volume_weight U_parallel_mps Ti_parallel_eV'
    endif
    write(closure_unit,'(es24.16e3,1x,3(i12,1x),3(es24.16e3,1x))') &
        t,maxwellcount,quanbo_ion_closure_from_statistics, &
        quanbo_ion_closure_node_count,quanbo_ion_closure_statistical_weight, &
        quanbo_ion_closure_parallel_flow, &
        quanbo_ion_closure_parallel_temperature
    close(closure_unit)
end subroutine quanbo_record_ion_closure_history


! ---------------------------------------------------------------------------
! Paper Level 3: the published two-stage J-pole / positive-Helmholtz
! realization, restricted to the ion E+ channel.  All other tensor channels
! remain exactly in the cold A_helicon operator.
! ---------------------------------------------------------------------------

subroutine maxwell_quanbo_cyl_paper_eplus
    use the_whole_varibles
    implicit none
    integer*4 :: base_unknowns
    real*8 :: axis_regularity_numerator,axis_regularity_denominator
    complex*16, allocatable :: quanbo_rhs(:),quanbo_solution(:)

    call find_func_cputime_1_of_2
    if(iswitch_RF2==1 .and. mod(maxwellcount,2)==1)then
        om=2.0d0*pi*frequency2
    else
        om=2.0d0*pi*frequency
    endif
    omc2=(om/c)**2
    iom=i*om*mu0

    if(dev_Only4CalE==1)call dev_FDFD_pre
    call find_Dielectric_tensor
    call set_0
    call quanbo_read_paper_eplus_fit_file
    call quanbo_validate_paper_eplus_background

    if(maxwellcount==0.or.(rf_pic_coupling.and.rf_pic_level==0))then
        write(*,'(a,i0,a,i0,a)') 'QuanBO-CYL Level 3: paper E+ closure with J=', &
            quanbo_fit_state_count,', N_H=',quanbo_paper_helmholtz_count,'.'
        write(*,'(a,2es12.4,a,es12.4)') '  physical |k_parallel| band [1/m] = ', &
            quanbo_fit_kappa_min,quanbo_fit_kappa_max,', max relative error=', &
            quanbo_fit_max_error
        if(quanboIonSck2==1)then
            write(*,'(a,i0)')'  Ion SCK n=2 resonant plus, local counter-rotating FLR; independent pole blocks=', &
                2*quanbo_fit_state_count
        else
            write(*,'(a)') '  Ion Eminus, ion parallel, and every electron channel remain cold.'
        endif
        if(quanboColdLimitTest==1)then
            write(*,'(a)') '  Explicit cold-limit test: uniform isotropic Ti and zero U_parallel.'
        else
            write(*,'(a)') '  Local PIC T_parallel, T_perp, and U_parallel are left ordered.'
        endif
    endif

    base_unknowns=3*nr*nz
    quanbo_auxiliary_peak=0.0d0
    quanbo_delta_current_peak=0.0d0
    quanbo_paper_axis_delta_power=0.0d0
    quanbo_paper_axis_total_power=0.0d0
    quanbo_paper_axis_power_min=0.0d0
    quanbo_paper_axis_power_max=0.0d0
    quanbo_paper_axis_auxiliary_peak=0.0d0
    quanbo_paper_axis_auxiliary_regularity_error=0.0d0
    quanbo_paper_axis_negative_nodes=0
    quanbo_linear_iterations=0
    quanbo_preconditioned_residual=0.0d0
    quanbo_kappa_rms_max=0.0d0
    quanbo_out_of_band_energy_bound_max=0.0d0
    quanbo_detuning_outside_fit=0
    quanbo_kappa_outside_fit=0
    axis_regularity_numerator=0.0d0
    axis_regularity_denominator=0.0d0

    do m=m_start,m_end,m_delta
        m_real=dble(m)
        im=dcmplx(0.0d0,1.0d0)*m
        call antenna(.true.)
        if(region9AuditVariant==7)call region9_compatible_device_source
        call calculate_antenna_source_norm
        call set_eq_b
        call set_A
        call do_reallocate
        if(quanboIonSck2==1.and..not.rf_weak_eplus_active())error stop 'SCK requires regular mode trace'
        call quanbo_assemble_paper_eplus_matrix

        allocate(quanbo_rhs(A_quanbo.n),quanbo_solution(A_quanbo.n))
        quanbo_rhs=(0.0d0,0.0d0)
        quanbo_solution=(0.0d0,0.0d0)
        quanbo_rhs(1:base_unknowns)=eq_b
        call quanbo_solve_linear_system(A_quanbo,quanbo_solution,quanbo_rhs)
        quanbo_auxiliary_peak=max(quanbo_auxiliary_peak, &
            maxval(abs(quanbo_solution(base_unknowns+1:A_quanbo.n))))
        call quanbo_audit_paper_axis_auxiliary(quanbo_solution)
        if(maxwellcount==0)then
            write(*,'(a,i4,2(a,es12.4))') 'QuanBO-CYL paper E+ mode ',m, &
                ': max|E dof|=',maxval(abs(quanbo_solution(1:base_unknowns))), &
                ', max|aux|=',maxval(abs(quanbo_solution(base_unknowns+1:A_quanbo.n)))
        endif
        eq_xlast(m,:)=quanbo_solution(1:base_unknowns)
        call totalsolve
        call quanbo_audit_paper_parallel_spectrum
        call quanbo_apply_paper_eplus_current_and_power(quanbo_solution)
        if(quanboIonSck2==1)call quanbo_sck_diagnostics(quanbo_solution)
        if(fdfdConservativeInterface==1)call rf_record_conservative_balance
        if(region9AuditVariant==7)call region9_device_audit(quanbo_solution)
        call accumulate_axis_regularity(axis_regularity_numerator,axis_regularity_denominator)
        deallocate(quanbo_rhs,quanbo_solution)
        deallocate(A_quanbo.row,A_quanbo.col,A_quanbo.val)
    enddo

    if(axis_regularity_denominator>tiny(1.0d0))then
        fdfd_axis_regularity_relative_error=sqrt( &
            axis_regularity_numerator/axis_regularity_denominator)
    else
        fdfd_axis_regularity_relative_error=0.0d0
    endif
    if(quanbo_out_of_band_energy_bound_max>quanboMaxOutOfBandEnergyFraction)then
        quanbo_kappa_outside_fit=1
        if(quanboFullAccess==1)then
            write(*,*) 'WARNING: full_access accepts paper E+ k-band extrapolation.'
        else
            write(*,*) 'FATAL ERROR: paper E+ solution exceeds its fitted k-band gate.'
        endif
        write(*,*) 'upper bound, allowed fraction = ', &
            quanbo_out_of_band_energy_bound_max,quanboMaxOutOfBandEnergyFraction
        if(quanboFullAccess/=1)error stop 181
    endif
    call quanbo_rebuild_power_ledger
    call quanbo_audit_paper_axis_power
    call update_and_calculate
    call record_antenna_source_history
    maxwellcount=maxwellcount+1
    call record_loading_history(2)
    call record_dielectric_health_history
    call quanbo_record_paper_eplus_health_history
    call quanbo_record_paper_axis_history
    if(dev_Only4CalE==1)call dev_FDFD_post
    call find_func_cputime_2_of_2(func_time(9))
end subroutine maxwell_quanbo_cyl_paper_eplus


subroutine quanbo_read_paper_eplus_fit_file
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: fit_unit,fit_status,jpole_index,helmholtz_index,audit_index
    real*8 :: residue_real,residue_imag,pole_real,pole_imag
    real*8 :: alpha_value,beta_value,k_value,fit_value,relative_error
    complex*16 :: moment0,moment1,moment2
    character*64 :: fit_header

    open(newunit=fit_unit,file=trim(quanboFitFile),status='old',action='read',iostat=fit_status)
    if(fit_status/=0)then
        write(*,*) 'FATAL ERROR: cannot open paper E+ coefficient file: ',trim(quanboFitFile)
        error stop 173
    endif
    read(fit_unit,'(a)',iostat=fit_status)fit_header
    if(fit_status/=0 .or. trim(fit_header)/='QUANBO_PAPER_EPLUS_V1')then
        write(*,*) 'FATAL ERROR: Level 3 requires QUANBO_PAPER_EPLUS_V1.'
        error stop 174
    endif
    read(fit_unit,*,iostat=fit_status)quanbo_fit_state_count,quanbo_paper_helmholtz_count
    if(fit_status/=0 .or. quanbo_fit_state_count/=8 .or. &
        quanbo_paper_helmholtz_count<2 .or. quanbo_paper_helmholtz_count>16)then
        write(*,*) 'FATAL ERROR: paper E+ resource requires J=8 and 2<=N_H<=16.'
        error stop 175
    endif
    read(fit_unit,*,iostat=fit_status)quanbo_fit_kappa_min,quanbo_fit_kappa_max, &
        quanbo_fit_max_error,quanbo_paper_jpole_error
    if(fit_status/=0 .or. .not.ieee_is_finite(quanbo_fit_kappa_min) .or. &
        .not.ieee_is_finite(quanbo_fit_kappa_max) .or. &
        .not.ieee_is_finite(quanbo_fit_max_error) .or. &
        .not.ieee_is_finite(quanbo_paper_jpole_error) .or. &
        quanbo_fit_kappa_min<=0.0d0 .or. &
        quanbo_fit_kappa_max<=quanbo_fit_kappa_min .or. &
        quanbo_fit_max_error<0.0d0 .or. quanbo_fit_max_error>5.0d-4 .or. &
        quanbo_paper_jpole_error<0.0d0 .or. quanbo_paper_jpole_error>5.0d-6)then
        write(*,*) 'FATAL ERROR: paper E+ coefficient metadata failed its accuracy gate.'
        error stop 176
    endif

    if(allocated(quanbo_fit_pole))deallocate(quanbo_fit_pole,quanbo_fit_residue)
    allocate(quanbo_fit_pole(quanbo_fit_state_count))
    allocate(quanbo_fit_residue(quanbo_fit_state_count))
    do jpole_index=1,quanbo_fit_state_count
        read(fit_unit,*,iostat=fit_status)residue_real,residue_imag,pole_real,pole_imag
        if(fit_status/=0 .or. .not.ieee_is_finite(residue_real) .or. &
            .not.ieee_is_finite(residue_imag) .or. .not.ieee_is_finite(pole_real) .or. &
            .not.ieee_is_finite(pole_imag) .or. pole_imag>=0.0d0)then
            write(*,*) 'FATAL ERROR: invalid causal J-pole record ',jpole_index
            error stop 177
        endif
        quanbo_fit_residue(jpole_index)=dcmplx(residue_real,residue_imag)
        quanbo_fit_pole(jpole_index)=dcmplx(pole_real,pole_imag)
    enddo
    if(allocated(quanbo_paper_alpha))deallocate(quanbo_paper_alpha,quanbo_paper_beta)
    allocate(quanbo_paper_alpha(quanbo_paper_helmholtz_count))
    allocate(quanbo_paper_beta(quanbo_paper_helmholtz_count))
    do helmholtz_index=1,quanbo_paper_helmholtz_count
        read(fit_unit,*,iostat=fit_status)alpha_value,beta_value
        if(fit_status/=0 .or. .not.ieee_is_finite(alpha_value) .or. &
            .not.ieee_is_finite(beta_value) .or. alpha_value<=0.0d0 .or. &
            beta_value<=0.0d0)then
            write(*,*) 'FATAL ERROR: invalid positive Helmholtz record ',helmholtz_index
            error stop 178
        endif
        quanbo_paper_alpha(helmholtz_index)=alpha_value
        quanbo_paper_beta(helmholtz_index)=beta_value
    enddo
    close(fit_unit)

    moment0=sum(quanbo_fit_residue)
    moment1=sum(quanbo_fit_residue*quanbo_fit_pole)
    moment2=sum(quanbo_fit_residue*quanbo_fit_pole*quanbo_fit_pole)
    if(abs(moment0+1.0d0)>2.0d-12 .or. abs(moment1)>2.0d-12 .or. &
        abs(moment2+0.5d0)>2.0d-11)then
        write(*,*) 'FATAL ERROR: J=8 cold-moment constraints failed.'
        write(*,*) 'moments = ',moment0,moment1,moment2
        error stop 179
    endif
    relative_error=0.0d0
    do audit_index=0,4096
        k_value=quanbo_fit_kappa_min*(quanbo_fit_kappa_max/quanbo_fit_kappa_min) &
            **(dble(audit_index)/4096.0d0)
        fit_value=k_value*k_value*sum(quanbo_paper_alpha/ &
            (k_value*k_value+quanbo_paper_beta*quanbo_paper_beta))
        relative_error=max(relative_error,abs(fit_value/k_value-1.0d0))
    enddo
    if(relative_error>max(1.05d0*quanbo_fit_max_error,5.0d-7))then
        write(*,*) 'FATAL ERROR: positive |K| coefficients failed the runtime audit.'
        write(*,*) 'audited, declared error = ',relative_error,quanbo_fit_max_error
        error stop 180
    endif
    quanbo_fit_schema=3
    quanbo_fit_passivity_margin=minval(quanbo_paper_alpha)
end subroutine quanbo_read_paper_eplus_fit_file


subroutine quanbo_validate_paper_eplus_background
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: node_ir,node_iz,valid_nodes
    real*8 :: t_parallel,t_perp,flow_speed,anisotropy,scale
    real*8 :: axis_b_abs,axis_b_r,axis_b_z,axis_b_z_sign
    logical, external :: quanbo_paper_axis_is_plasma

    if(iswitch_kinetic_Eminus/=0 .or. iswitch_electron_landau/=0)then
        write(*,*) 'FATAL ERROR: Level 3 permits kinetic ions only in the E+ channel.'
        error stop 182
    endif
    if(iswitch_T_closure_type/=2 .or. iswitch_v_closure_type/=2)then
        write(*,*) 'FATAL ERROR: paper E+ run requires local statistical T and U closures.'
        error stop 183
    endif
    if(statistic_ready/=1)then
        write(*,*) 'FATAL ERROR: paper E+ run requires a completed PIC moment snapshot.'
        error stop 184
    endif
    if(nr<3)then
        write(*,*) 'FATAL ERROR: paper E+ axis closure requires at least three radial nodes.'
        error stop 193
    endif
    valid_nodes=0
    quanbo_paper_temperature_parallel_min=huge(1.0d0)
    quanbo_paper_temperature_parallel_max=-huge(1.0d0)
    quanbo_paper_temperature_perp_min=huge(1.0d0)
    quanbo_paper_temperature_perp_max=-huge(1.0d0)
    quanbo_paper_flow_min=huge(1.0d0)
    quanbo_paper_flow_max=-huge(1.0d0)
    quanbo_paper_anisotropy_min=huge(1.0d0)
    quanbo_paper_anisotropy_max=-huge(1.0d0)
    do node_ir=1,nr-1
        do node_iz=2,nz-1
            ! FindRegion is constructed later by the mode-specific Maxwell
            ! assembly; the geometry mask is already final here.
            if(.not.plasma_active_mask(node_ir,node_iz))cycle
            t_parallel=paper_ion_temperature(node_ir,node_iz,1)
            t_perp=paper_ion_temperature(node_ir,node_iz,2)
            flow_speed=paper_ion_flow(node_ir,node_iz)
            if(.not.ieee_is_finite(t_parallel) .or. .not.ieee_is_finite(t_perp) .or. &
                .not.ieee_is_finite(flow_speed) .or. t_parallel<=0.0d0 .or. &
                t_perp<=0.0d0)then
                write(*,*) 'FATAL ERROR: invalid local paper closure at ir,iz=',node_ir,node_iz
                error stop 185
            endif
            anisotropy=t_perp/t_parallel
            quanbo_paper_temperature_parallel_min=min( &
                quanbo_paper_temperature_parallel_min,t_parallel)
            quanbo_paper_temperature_parallel_max=max( &
                quanbo_paper_temperature_parallel_max,t_parallel)
            quanbo_paper_temperature_perp_min=min(quanbo_paper_temperature_perp_min,t_perp)
            quanbo_paper_temperature_perp_max=max(quanbo_paper_temperature_perp_max,t_perp)
            quanbo_paper_flow_min=min(quanbo_paper_flow_min,flow_speed)
            quanbo_paper_flow_max=max(quanbo_paper_flow_max,flow_speed)
            quanbo_paper_anisotropy_min=min(quanbo_paper_anisotropy_min,anisotropy)
            quanbo_paper_anisotropy_max=max(quanbo_paper_anisotropy_max,anisotropy)
            valid_nodes=valid_nodes+1
        enddo
    enddo
    if(valid_nodes<1)then
        write(*,*) 'FATAL ERROR: paper E+ run found no active plasma nodes.'
        error stop 186
    endif
    axis_b_z_sign=0.0d0
    do node_iz=2,nz-1
        if(.not.quanbo_paper_axis_is_plasma(node_iz))cycle
        axis_b_abs=b0_DC(1,node_iz,4)
        if(axis_b_abs<=tiny(1.0d0))then
            write(*,*) 'FATAL ERROR: paper E+ axis intersects a magnetic null at iz=',node_iz
            error stop 194
        endif
        axis_b_r=b0_DC(1,node_iz,1)/axis_b_abs
        axis_b_z=b0_DC(1,node_iz,3)/axis_b_abs
        if(abs(axis_b_r)>1.0d-12)then
            write(*,*) 'FATAL ERROR: paper E+ cylindrical axis requires b_r=0 at iz=',node_iz
            write(*,*) 'normalized b_r = ',axis_b_r
            error stop 195
        endif
        if(axis_b_z_sign==0.0d0)then
            axis_b_z_sign=sign(1.0d0,axis_b_z)
        elseif(axis_b_z*axis_b_z_sign<=0.0d0)then
            write(*,*) 'FATAL ERROR: paper E+ axis B_z reverses sign inside the response domain.'
            error stop 196
        endif
    enddo
    scale=max(1.0d0,abs(quanbo_paper_temperature_parallel_min), &
        abs(quanbo_paper_temperature_parallel_max))
    if(quanboColdLimitTest==1)then
        if(quanbo_paper_temperature_parallel_max- &
            quanbo_paper_temperature_parallel_min>quanboUniformTolerance*scale .or. &
            max(abs(quanbo_paper_anisotropy_min-1.0d0), &
            abs(quanbo_paper_anisotropy_max-1.0d0))>quanboUniformTolerance .or. &
            max(abs(quanbo_paper_flow_min),abs(quanbo_paper_flow_max))> &
            quanboUniformTolerance)then
            write(*,*) 'FATAL ERROR: cold-limit test requires uniform isotropic Ti and zero flow.'
            error stop 197
        endif
        write(*,'(a,es12.4)') '  Verified cold-limit Ti [eV] = ', &
            quanbo_paper_temperature_parallel_min
    else
        if(quanbo_paper_temperature_parallel_max- &
            quanbo_paper_temperature_parallel_min<=quanboUniformTolerance*scale)then
            write(*,*) 'Uniform-temperature control: preserving prescribed ion Ti.'
        endif
        scale=max(1.0d0,abs(quanbo_paper_flow_min),abs(quanbo_paper_flow_max))
        if(quanbo_paper_flow_max-quanbo_paper_flow_min<=quanboUniformTolerance*scale)then
            ! Uniform and zero drift use the same kinetic operator.
            write(*,'(a,es12.4)') '  Uniform U_parallel accepted [m/s] = ', &
                quanbo_paper_flow_min
        endif
    endif
    write(*,'(a,2es12.4)') '  PIC Ti_parallel min,max [eV] = ', &
        quanbo_paper_temperature_parallel_min,quanbo_paper_temperature_parallel_max
    write(*,'(a,2es12.4)') '  PIC Ti_perp min,max [eV]     = ', &
        quanbo_paper_temperature_perp_min,quanbo_paper_temperature_perp_max
    write(*,'(a,2es12.4)') '  PIC U_parallel min,max [m/s] = ', &
        quanbo_paper_flow_min,quanbo_paper_flow_max
end subroutine quanbo_validate_paper_eplus_background


integer*4 function quanbo_paper_w_state(jpole_index)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: jpole_index
    quanbo_paper_w_state=(jpole_index-1)*(1+quanbo_paper_helmholtz_count)+1
end function quanbo_paper_w_state


integer*4 function quanbo_paper_phi_state(jpole_index,helmholtz_index)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: jpole_index,helmholtz_index
    quanbo_paper_phi_state=(jpole_index-1)*(1+quanbo_paper_helmholtz_count) &
        +1+helmholtz_index
end function quanbo_paper_phi_state


integer*4 function quanbo_paper_state_unknown(state_index,node_index)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: state_index,node_index
    quanbo_paper_state_unknown=3*nr*nz+(state_index-1)*nr*nz+node_index
end function quanbo_paper_state_unknown


logical function quanbo_paper_axis_is_plasma(node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_iz

    quanbo_paper_axis_is_plasma=.false.
    if(nr<2 .or. node_iz<2 .or. node_iz>nz-1)return
    ! plasma_active_mask intentionally excludes the cylindrical axis because
    ! it is a boundary row.  The first positive-radius control volume defines
    ! whether that boundary belongs to the plasma response domain.
    quanbo_paper_axis_is_plasma=plasma_active_mask(2,node_iz)
end function quanbo_paper_axis_is_plasma


logical function quanbo_paper_axis_mode_active(node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_iz
    real*8 :: b_abs,b_z

    quanbo_paper_axis_mode_active=.false.
    if(node_iz<1 .or. node_iz>nz)return
    if(abs(m)/=1)return
    b_abs=b0_DC(1,node_iz,4)
    if(b_abs<=tiny(1.0d0))return
    b_z=b0_DC(1,node_iz,3)/b_abs
    ! At r=0, E_theta=i*m*E_r and therefore
    ! E_plus=(b_z-m)E_r/sqrt(2).  The helicity opposite to B_z is finite;
    ! the other helicity is a homogeneous Dirichlet auxiliary boundary.
    quanbo_paper_axis_mode_active=dble(m)*b_z<0.0d0
end function quanbo_paper_axis_mode_active


logical function quanbo_paper_is_interior(node_ir,node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    logical, external :: quanbo_level2_is_interior

    quanbo_paper_is_interior=.false.
    if(node_ir<1 .or. node_ir>nr .or. node_iz<1 .or. node_iz>nz)return
    ! The cylindrical axis is a regularity boundary, not a positive-measure
    ! interior PDE row.  Its finite E+ auxiliary value is supplied by a
    ! second-order even boundary equation in the Level-3 assembly.
    quanbo_paper_is_interior=quanbo_level2_is_interior(node_ir,node_iz)
end function quanbo_paper_is_interior


logical function quanbo_paper_is_auxiliary_domain_node(node_ir,node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    logical, external :: quanbo_level2_is_auxiliary_domain_node
    logical, external :: quanbo_paper_axis_is_plasma

    quanbo_paper_is_auxiliary_domain_node=.false.
    if(node_ir<1 .or. node_ir>nr .or. node_iz<1 .or. node_iz>nz)return
    if(node_ir>1)then
        quanbo_paper_is_auxiliary_domain_node= &
            quanbo_level2_is_auxiliary_domain_node(node_ir,node_iz)
        return
    endif
    ! Keep an explicit zero-valued axis boundary unknown for helicities whose
    ! regular limit vanishes.  This lets the adjacent L_parallel energy row
    ! see the correct Dirichlet value instead of an artificial zero flux.
    quanbo_paper_is_auxiliary_domain_node=quanbo_paper_axis_is_plasma(node_iz)
end function quanbo_paper_is_auxiliary_domain_node


real*8 function quanbo_paper_radial_mass(node_ir,node_iz)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz

    quanbo_paper_radial_mass=plasma_node_area(node_ir,node_iz)
    if(fdfdConservativeInterface==1) &
        quanbo_paper_radial_mass=plasma_node_volume(node_ir,node_iz)
    if(quanbo_paper_radial_mass<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: nonpositive paper radial mass at ir,iz=', &
            node_ir,node_iz
        error stop 191
    endif
end function quanbo_paper_radial_mass


subroutine quanbo_paper_eplus_source_stencil(node_ir,node_iz,stencil_count, &
    stencil_columns,stencil_weights)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    integer*4, intent(out) :: stencil_count,stencil_columns(5)
    complex*16, intent(out) :: stencil_weights(5)
    integer*4 :: node_index,neighbor_index
    real*8 :: inverse_sqrt_two,b_abs,b_r,b_z
    logical, external :: quanbo_paper_is_interior

    if(region9AuditVariant==7)then
        call region9_device_eplus_trace(node_ir,node_iz,stencil_count,stencil_columns,stencil_weights)
        return
    endif
    if(fdfdConservativeInterface==1)then
        call rf_eplus_stencil(node_ir,node_iz,stencil_count,stencil_columns,stencil_weights)
        return
    endif
    stencil_count=0
    stencil_columns=0
    stencil_weights=(0.0d0,0.0d0)
    if(.not.quanbo_paper_is_interior(node_ir,node_iz))return
    b_abs=b0_DC(node_ir,node_iz,4)
    if(b_abs<=tiny(1.0d0))return
    b_r=b0_DC(node_ir,node_iz,1)/b_abs
    b_z=b0_DC(node_ir,node_iz,3)/b_abs
    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    node_index=nz*(node_ir-1)+node_iz
    if(node_ir==1)then
        if(nr<2)then
            write(*,*) 'FATAL ERROR: paper axis projection requires nr>=2.'
            error stop 192
        endif
        ! Er is staggered.  Use Er(0)=3/2 Er_1/2-1/2 Er_3/2, exactly the
        ! extrapolation in the |m|=1 Maxwell regularity condition.
        stencil_count=3
        stencil_columns(1)=3*node_index-2
        stencil_columns(2)=3*(node_index+nz)-2
        stencil_columns(3)=3*node_index-1
        stencil_weights(1)=dcmplx(1.5d0*b_z*inverse_sqrt_two,0.0d0)
        stencil_weights(2)=dcmplx(-0.5d0*b_z*inverse_sqrt_two,0.0d0)
        stencil_weights(3)=i*inverse_sqrt_two
    else
        neighbor_index=node_index-nz
        stencil_count=5
        stencil_columns=(/3*node_index-2,3*neighbor_index-2, &
            3*node_index-1,3*node_index,3*(node_index-1)/)
        stencil_weights(1:2)=dcmplx(0.5d0*b_z*inverse_sqrt_two,0.0d0)
        stencil_weights(3)=i*inverse_sqrt_two
        stencil_weights(4:5)=dcmplx(-0.5d0*b_r*inverse_sqrt_two,0.0d0)
    endif
end subroutine quanbo_paper_eplus_source_stencil


subroutine quanbo_paper_d_stencil(node_ir,node_iz,orientation,stencil_count, &
    stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz,orientation
    integer*4, intent(out) :: stencil_count,stencil_nodes(4)
    complex*16, intent(out) :: stencil_values(4)
    integer*4 :: neighbor_ir,neighbor_iz,node_index
    real*8 :: b_abs,b_r,b_z
    complex*16 :: center_coefficient,pml_q_face
    complex*16, external :: quanbo_pml_inverse_stretch
    logical, external :: quanbo_paper_is_auxiliary_domain_node,region9_kinetic_pml_covariant

    stencil_count=0
    stencil_nodes=0
    stencil_values=(0.0d0,0.0d0)
    if(.not.quanbo_paper_is_auxiliary_domain_node(node_ir,node_iz))return
    if(orientation/=1 .and. orientation/=-1)return
    b_abs=b0_DC(node_ir,node_iz,4)
    if(b_abs<=tiny(1.0d0))return
    b_r=b0_DC(node_ir,node_iz,1)/b_abs
    b_z=b0_DC(node_ir,node_iz,3)/b_abs
    node_index=nz*(node_ir-1)+node_iz
    center_coefficient=(0.0d0,0.0d0)

    neighbor_ir=node_ir+orientation
    neighbor_iz=node_iz
    if(quanbo_paper_is_auxiliary_domain_node(neighbor_ir,neighbor_iz))then
        stencil_count=stencil_count+1
        stencil_nodes(stencil_count)=nz*(neighbor_ir-1)+neighbor_iz
        stencil_values(stencil_count)=dcmplx(orientation*b_r/dr,0.0d0)
        center_coefficient=center_coefficient-orientation*b_r/dr
    endif
    neighbor_ir=node_ir
    neighbor_iz=node_iz+orientation
    if(quanbo_paper_is_auxiliary_domain_node(neighbor_ir,neighbor_iz))then
        if(region9_kinetic_pml_covariant())then
            ! D_s=br D_r+bz q(node) D_z.  The test measure below is M*s.
            ! Sampling q at a different face destroys this cancellation.
            pml_q_face=quanbo_pml_inverse_stretch(dble(node_iz))
        else
            pml_q_face=quanbo_pml_inverse_stretch(dble(node_iz)+0.5d0*dble(orientation))
        endif
        stencil_count=stencil_count+1
        stencil_nodes(stencil_count)=nz*(neighbor_ir-1)+neighbor_iz
        stencil_values(stencil_count)=orientation*b_z/dz*pml_q_face
        center_coefficient=center_coefficient-orientation*b_z/dz*pml_q_face
    endif
    if(stencil_count>0)then
        stencil_count=stencil_count+1
        stencil_nodes(stencil_count)=node_index
        stencil_values(stencil_count)=center_coefficient
    endif
end subroutine quanbo_paper_d_stencil


subroutine quanbo_paper_signed_k_stencil(node_ir,node_iz,stencil_count, &
    stencil_nodes,stencil_values)
    use the_whole_varibles
    implicit none
    integer*4, intent(in) :: node_ir,node_iz
    integer*4, intent(out) :: stencil_count,stencil_nodes(8)
    complex*16, intent(out) :: stencil_values(8)
    integer*4 :: local_count,local_nodes(4),candidate_nodes(3),candidate_count
    integer*4 :: local_index,candidate_index,candidate_ir,candidate_iz
    integer*4 :: node_index,matched_index
    complex*16 :: local_values(4),coefficient
    real*8 :: mass_ratio
    complex*16,external::quanbo_pml_stretch
    logical,external::region9_kinetic_pml_covariant
    real*8, external :: quanbo_paper_radial_mass
    logical, external :: quanbo_paper_is_interior
    logical, external :: quanbo_paper_is_auxiliary_domain_node

    stencil_count=0
    stencil_nodes=0
    stencil_values=(0.0d0,0.0d0)
    if(.not.quanbo_paper_is_interior(node_ir,node_iz))return
    node_index=nz*(node_ir-1)+node_iz

    ! K_h=-i/2(D_+-D_+^dagger_M), exactly Eq. (rz_discrete_parallel_operators).
    call quanbo_paper_d_stencil(node_ir,node_iz,1,local_count,local_nodes,local_values)
    do local_index=1,local_count
        coefficient=-0.5d0*i*local_values(local_index)
        call add_value(local_nodes(local_index),coefficient)
    enddo
    candidate_count=1
    candidate_nodes(1)=node_index
    if(node_ir>1)then
        candidate_count=candidate_count+1
        candidate_nodes(candidate_count)=node_index-nz
    endif
    if(node_iz>1)then
        candidate_count=candidate_count+1
        candidate_nodes(candidate_count)=node_index-1
    endif
    do candidate_index=1,candidate_count
        candidate_ir=(candidate_nodes(candidate_index)-1)/nz+1
        candidate_iz=candidate_nodes(candidate_index)-nz*(candidate_ir-1)
        if(.not.quanbo_paper_is_auxiliary_domain_node(candidate_ir,candidate_iz))cycle
        call quanbo_paper_d_stencil(candidate_ir,candidate_iz,1,local_count, &
            local_nodes,local_values)
        do local_index=1,local_count
            if(local_nodes(local_index)/=node_index)cycle
            mass_ratio=quanbo_paper_radial_mass(candidate_ir,candidate_iz) &
                /quanbo_paper_radial_mass(node_ir,node_iz)
            ! Analytic transpose preserves the complex-coordinate PML map.
            coefficient=0.5d0*i*mass_ratio*local_values(local_index)
            if(region9_kinetic_pml_covariant())coefficient=coefficient &
                *quanbo_pml_stretch(dble(candidate_iz))/quanbo_pml_stretch(dble(node_iz))
            call add_value(candidate_nodes(candidate_index),coefficient)
        enddo
    enddo

contains
    subroutine add_value(column_node,value)
        implicit none
        integer*4, intent(in) :: column_node
        complex*16, intent(in) :: value
        do matched_index=1,stencil_count
            if(stencil_nodes(matched_index)==column_node)then
                stencil_values(matched_index)=stencil_values(matched_index)+value
                return
            endif
        enddo
        stencil_count=stencil_count+1
        if(stencil_count>size(stencil_nodes))then
            write(*,*) 'FATAL ERROR: paper signed-K stencil capacity exceeded.'
            error stop 189
        endif
        stencil_nodes(stencil_count)=column_node
        stencil_values(stencil_count)=value
    end subroutine add_value
end subroutine quanbo_paper_signed_k_stencil


subroutine quanbo_paper_axis_signed_sum_w(solution,node_iz,signed_sum_w)
    use the_whole_varibles
    implicit none
    complex*16, intent(in) :: solution(A_quanbo.n)
    integer*4, intent(in) :: node_iz
    complex*16, intent(out) :: signed_sum_w
    integer*4 :: sample_ir,signed_count,signed_nodes(8),signed_index
    integer*4 :: jpole_index,w_state
    real*8 :: extrapolation_weight
    complex*16 :: signed_values(8),sample_value
    integer*4, external :: quanbo_paper_w_state,quanbo_paper_state_unknown

    signed_sum_w=(0.0d0,0.0d0)
    do sample_ir=2,3
        if(sample_ir==2)then
            extrapolation_weight=4.0d0/3.0d0
        else
            extrapolation_weight=-1.0d0/3.0d0
        endif
        call quanbo_paper_signed_k_stencil(sample_ir,node_iz,signed_count, &
            signed_nodes,signed_values)
        sample_value=(0.0d0,0.0d0)
        do signed_index=1,signed_count
            do jpole_index=1,quanbo_fit_state_count
                w_state=quanbo_paper_w_state(jpole_index)
                sample_value=sample_value+signed_values(signed_index) &
                    *quanbo_fit_residue(jpole_index) &
                    *solution(quanbo_paper_state_unknown(w_state, &
                        signed_nodes(signed_index)))
            enddo
        enddo
        signed_sum_w=signed_sum_w+extrapolation_weight*sample_value
    enddo
end subroutine quanbo_paper_axis_signed_sum_w


subroutine quanbo_assemble_paper_eplus_matrix
    use the_whole_varibles
    implicit none
    integer*4 :: base_unknowns,node_count,total_states,total_unknowns,capacity
    integer*4 :: node_ir,node_iz,node_index,neighbor_index
    integer*4 :: jpole_index,helmholtz_index,w_state,phi_state
    integer*4 :: auxiliary_row,auxiliary_column,source_index,output_index,source_count
    integer*4 :: source_columns(5),output_rows(5)
    integer*4 :: signed_count,signed_nodes(16),signed_index
    integer*4 :: d_count,d_nodes(4),d_row,d_column,row_ir,row_iz,orientation
    integer(kind=8) :: interior_count,axis_regularity_count,capacity_estimate
    complex*16 :: source_weights(5),output_weights(5),signed_values(16)
    complex*16 :: d_values(4),pole_value,residue_value
    complex*16 :: chi_cold,field_line_theta_current,coupling,operator_value
    real*8 :: inverse_sqrt_two,b_abs,b_r,b_z,delta_value
    real*8 :: t_parallel,t_perp,thermal_speed,flow_speed,anisotropy
    real*8 :: alpha_sum,omega_pi_squared,response_scale,c0,mass_ratio
    logical :: output_active(5)
    logical, external :: quanbo_level2_is_interior,quanbo_paper_is_interior
    logical, external :: quanbo_paper_axis_is_plasma,quanbo_paper_axis_mode_active
    real*8, external :: quanbo_paper_radial_mass
    integer*4, external :: quanbo_paper_w_state,quanbo_paper_phi_state
    integer*4, external :: quanbo_paper_state_unknown

    complex*16,external :: quanbo_pml_stretch
    logical,external::region9_kinetic_pml_covariant
    if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
        call quanbo_assemble_regular_eplus
        return
    endif
    base_unknowns=3*nr*nz
    node_count=nr*nz
    total_states=quanbo_fit_state_count*(1+quanbo_paper_helmholtz_count)
    total_unknowns=base_unknowns+total_states*node_count
    interior_count=0_8
    axis_regularity_count=0_8
    do node_ir=1,nr
        do node_iz=1,nz
            if(quanbo_paper_is_interior(node_ir,node_iz))interior_count=interior_count+1_8
            if(node_ir==1 .and. quanbo_paper_axis_is_plasma(node_iz) .and. &
                quanbo_paper_axis_mode_active(node_iz))then
                axis_regularity_count=axis_regularity_count+1_8
            endif
        enddo
    enddo
    capacity_estimate=int(A_helicon.nzmax,8)+int(total_states,8)*int(node_count,8) &
        +2_8*int(total_states,8)*axis_regularity_count &
        +interior_count*(64_8+72_8*int(quanbo_fit_state_count,8) &
        +26_8*int(quanbo_fit_state_count,8)*int(quanbo_paper_helmholtz_count,8))
    if(capacity_estimate>int(huge(capacity),8))then
        write(*,*) 'FATAL ERROR: paper E+ sparse capacity exceeds 32-bit storage.'
        error stop 190
    endif
    capacity=int(capacity_estimate,4)
    allocate(A_quanbo.row(capacity),A_quanbo.col(capacity),A_quanbo.val(capacity))
    A_quanbo.row=0
    A_quanbo.col=0
    A_quanbo.val=(0.0d0,0.0d0)
    A_quanbo.n=total_unknowns
    A_quanbo.nzmax=A_helicon.nzmax
    A_quanbo.row(1:A_helicon.nzmax)=A_helicon.row(1:A_helicon.nzmax)
    A_quanbo.col(1:A_helicon.nzmax)=A_helicon.col(1:A_helicon.nzmax)
    A_quanbo.val(1:A_helicon.nzmax)=A_helicon.val(1:A_helicon.nzmax)

    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    alpha_sum=sum(quanbo_paper_alpha)

    ! Pole rows, written for Wbar_j=omega*W_j.  This constant similarity
    ! scaling leaves the paper operator unchanged while balancing it against E.
    do jpole_index=1,quanbo_fit_state_count
        w_state=quanbo_paper_w_state(jpole_index)
        pole_value=quanbo_fit_pole(jpole_index)
        do node_ir=1,nr
            do node_iz=1,nz
                node_index=nz*(node_ir-1)+node_iz
                auxiliary_row=quanbo_paper_state_unknown(w_state,node_index)
                if(.not.quanbo_paper_is_interior(node_ir,node_iz))then
                    if(node_ir==1 .and. quanbo_paper_axis_is_plasma(node_iz) .and. &
                        quanbo_paper_axis_mode_active(node_iz))then
                        ! Even finite helicity: d_r W=0 with a second-order
                        ! one-sided axis row, 3 W_0-4 W_1+W_2=0.
                        call setTriplet(auxiliary_row,auxiliary_row, &
                            (3.0d0,0.0d0),A_quanbo)
                        auxiliary_column=quanbo_paper_state_unknown(w_state, &
                            node_index+nz)
                        call setTriplet(auxiliary_row,auxiliary_column, &
                            (-4.0d0,0.0d0),A_quanbo)
                        auxiliary_column=quanbo_paper_state_unknown(w_state, &
                            node_index+2*nz)
                        call setTriplet(auxiliary_row,auxiliary_column, &
                            (1.0d0,0.0d0),A_quanbo)
                    else
                        call setTriplet(auxiliary_row,auxiliary_row, &
                            (1.0d0,0.0d0),A_quanbo)
                    endif
                    cycle
                endif
                b_abs=b0_DC(node_ir,node_iz,4)
                b_r=b0_DC(node_ir,node_iz,1)/b_abs
                b_z=b0_DC(node_ir,node_iz,3)/b_abs
                t_parallel=paper_ion_temperature(node_ir,node_iz,1)
                thermal_speed=sqrt(2.0d0*qe_abs*t_parallel/mi)
                flow_speed=paper_ion_flow(node_ir,node_iz)
                delta_value=1.0d0-q_mass_i*b_abs/om
                call setTriplet(auxiliary_row,auxiliary_row, &
                    dcmplx(delta_value,0.0d0)-pole_value*thermal_speed/om*alpha_sum, &
                    A_quanbo)
                call quanbo_paper_signed_k_stencil(node_ir,node_iz,signed_count, &
                    signed_nodes,signed_values)
                do signed_index=1,signed_count
                    auxiliary_column=quanbo_paper_state_unknown(w_state, &
                        signed_nodes(signed_index))
                    call setTriplet(auxiliary_row,auxiliary_column, &
                        -flow_speed/om*signed_values(signed_index),A_quanbo)
                enddo
                do helmholtz_index=1,quanbo_paper_helmholtz_count
                    phi_state=quanbo_paper_phi_state(jpole_index,helmholtz_index)
                    auxiliary_column=quanbo_paper_state_unknown(phi_state,node_index)
                    coupling=pole_value*thermal_speed/om &
                        *quanbo_paper_alpha(helmholtz_index) &
                        *quanbo_paper_beta(helmholtz_index)**2
                    call setTriplet(auxiliary_row,auxiliary_column,coupling,A_quanbo)
                enddo
                call quanbo_paper_eplus_source_stencil(node_ir,node_iz,source_count, &
                    source_columns,source_weights)
                do source_index=1,source_count
                    call setTriplet(auxiliary_row,source_columns(source_index), &
                        -source_weights(source_index),A_quanbo)
                enddo
            enddo
        enddo
    enddo

    ! Shifted modified-Helmholtz rows: (L_parallel+beta_l^2)Phibar=Wbar.
    do jpole_index=1,quanbo_fit_state_count
        w_state=quanbo_paper_w_state(jpole_index)
        do helmholtz_index=1,quanbo_paper_helmholtz_count
            phi_state=quanbo_paper_phi_state(jpole_index,helmholtz_index)
            do node_ir=1,nr
                do node_iz=1,nz
                    node_index=nz*(node_ir-1)+node_iz
                    auxiliary_row=quanbo_paper_state_unknown(phi_state,node_index)
                    if(quanbo_paper_is_interior(node_ir,node_iz))then
                        call setTriplet(auxiliary_row,auxiliary_row, &
                            dcmplx(quanbo_paper_beta(helmholtz_index)**2,0.0d0), &
                            A_quanbo)
                        auxiliary_column=quanbo_paper_state_unknown(w_state,node_index)
                        call setTriplet(auxiliary_row,auxiliary_column,(-1.0d0,0.0d0), &
                            A_quanbo)
                    else
                        if(node_ir==1 .and. quanbo_paper_axis_is_plasma(node_iz) .and. &
                            quanbo_paper_axis_mode_active(node_iz))then
                            call setTriplet(auxiliary_row,auxiliary_row, &
                                (3.0d0,0.0d0),A_quanbo)
                            auxiliary_column=quanbo_paper_state_unknown(phi_state, &
                                node_index+nz)
                            call setTriplet(auxiliary_row,auxiliary_column, &
                                (-4.0d0,0.0d0),A_quanbo)
                            auxiliary_column=quanbo_paper_state_unknown(phi_state, &
                                node_index+2*nz)
                            call setTriplet(auxiliary_row,auxiliary_column, &
                                (1.0d0,0.0d0),A_quanbo)
                        else
                            call setTriplet(auxiliary_row,auxiliary_row, &
                                (1.0d0,0.0d0),A_quanbo)
                        endif
                    endif
                enddo
            enddo
        enddo
    enddo

    ! Independent nonnegative L_parallel.  It deliberately is not K_h^dag K_h.
    do node_ir=2,nr-1
        do node_iz=1,nz
            if(.not.quanbo_paper_is_interior(node_ir,node_iz))cycle
            do orientation=-1,1,2
                call quanbo_paper_d_stencil(node_ir,node_iz,orientation,d_count, &
                    d_nodes,d_values)
                do d_row=1,d_count
                    row_ir=(d_nodes(d_row)-1)/nz+1
                    row_iz=d_nodes(d_row)-nz*(row_ir-1)
                    if(.not.quanbo_paper_is_interior(row_ir,row_iz))cycle
                    mass_ratio=quanbo_paper_radial_mass(node_ir,node_iz) &
                        /quanbo_paper_radial_mass(row_ir,row_iz)
                    do d_column=1,d_count
                        operator_value=0.5d0*mass_ratio*d_values(d_row)*d_values(d_column)
                        if(region9_kinetic_pml_covariant())operator_value=operator_value &
                            *quanbo_pml_stretch(dble(node_iz))/quanbo_pml_stretch(dble(row_iz))
                        do jpole_index=1,quanbo_fit_state_count
                            do helmholtz_index=1,quanbo_paper_helmholtz_count
                                phi_state=quanbo_paper_phi_state(jpole_index,helmholtz_index)
                                auxiliary_row=quanbo_paper_state_unknown(phi_state, &
                                    d_nodes(d_row))
                                auxiliary_column=quanbo_paper_state_unknown(phi_state, &
                                    d_nodes(d_column))
                                call setTriplet(auxiliary_row,auxiliary_column, &
                                    operator_value,A_quanbo)
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    enddo

    ! Replace only the cold ion E+ projection.  Extraction occurs before the
    ! response and mass-adjoint injection after it, so varying b0 is never
    ! commuted through K_parallel.
    do node_ir=merge(1,2,region9AuditVariant==7),nr-1
        do node_iz=1,nz
            if(node_ir==1)then
                if(region9CutCellInterface==6.or.region9CutCellInterface==8)cycle
                if(.not.quanbo_paper_axis_is_plasma(node_iz))cycle
                if(.not.quanbo_paper_axis_mode_active(node_iz))cycle
            elseif(.not.quanbo_level2_is_interior(node_ir,node_iz))then
                cycle
            endif
            node_index=nz*(node_ir-1)+node_iz
            neighbor_index=node_index-nz
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            t_parallel=paper_ion_temperature(node_ir,node_iz,1)
            t_perp=paper_ion_temperature(node_ir,node_iz,2)
            flow_speed=paper_ion_flow(node_ir,node_iz)
            anisotropy=t_perp/t_parallel
            if(region9AuditVariant==7)then
                call region9_device_eplus_trace(node_ir,node_iz,source_count,source_columns,source_weights)
                output_rows=source_columns
                output_weights=0d0;output_active=.false.
                do output_index=1,source_count
                    output_active(output_index)=.true.
                    output_weights(output_index)=dconjg(source_weights(output_index)) &
                        *plasma_node_area(node_ir,node_iz)*dz/(2d0*pi) &
                        /rf_row_mass(output_rows(output_index))*quanbo_pml_stretch(dble(node_iz))
                enddo
            elseif(fdfdConservativeInterface==1)then
                call rf_eplus_stencil(node_ir,node_iz,source_count,source_columns,source_weights)
                output_rows=source_columns
                output_weights=(0d0,0d0);output_active=.false.
                do output_index=1,source_count
                    output_active(output_index)=.true.
                    output_weights(output_index)=dconjg(source_weights(output_index)) &
                        *plasma_node_rz_weight(node_ir,node_iz)/rf_row_mass(output_rows(output_index))
                enddo
            else
            source_columns=(/3*node_index-2,3*neighbor_index-2, &
                3*node_index-1,3*node_index,3*(node_index-1)/)
            output_rows=source_columns
            source_weights(1:2)=dcmplx(0.5d0*b_z*inverse_sqrt_two,0.0d0)
            source_weights(3)=i*inverse_sqrt_two
            source_weights(4:5)=dcmplx(-0.5d0*b_r*inverse_sqrt_two,0.0d0)
            output_weights=dconjg(source_weights)
            output_active(1)=FindRegion(node_ir,node_iz)==1
            output_active(2)=FindRegion(node_ir-1,node_iz)==1
            output_active(3)=FindRegion(node_ir,node_iz)==1
            output_active(4)=FindRegion(node_ir,node_iz)==1
            output_active(5)=FindRegion(node_ir,node_iz-1)==1
                source_count=5
            endif
            omega_pi_squared=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi)
            response_scale=omega_pi_squared/(om*om)
            field_line_theta_current=b_z*si_species(node_ir,node_iz,1,1,2) &
                -b_r*si_species(node_ir,node_iz,1,3,2)
            chi_cold=(i*si_species(node_ir,node_iz,1,2,2) &
                +field_line_theta_current)/(epson0*om)
    if(rf_split_ion_plus_active())chi_cold=0d0
            coupling=omc2*(chi_cold-response_scale*(anisotropy-1.0d0))
            do output_index=1,5
                if(.not.output_active(output_index))cycle
                do source_index=1,source_count
                    call setTriplet(output_rows(output_index),source_columns(source_index), &
                        coupling*output_weights(output_index)*source_weights(source_index), &
                        A_quanbo)
                enddo
            enddo

            c0=anisotropy+(1.0d0-anisotropy)*q_mass_i*b_abs/om
            if(region9AuditVariant==7)then
                call region9_device_signed_trace(node_ir,node_iz,signed_count,signed_nodes,signed_values)
            else
                call quanbo_paper_signed_k_stencil(node_ir,node_iz,signed_count, &
                    signed_nodes(1:8),signed_values(1:8))
            endif
            do jpole_index=1,quanbo_fit_state_count
                w_state=quanbo_paper_w_state(jpole_index)
                residue_value=quanbo_fit_residue(jpole_index)
                do output_index=1,5
                    if(.not.output_active(output_index))cycle
                    auxiliary_column=quanbo_paper_state_unknown(w_state,node_index)
                    call setTriplet(output_rows(output_index),auxiliary_column, &
                        -omc2*response_scale*residue_value*c0 &
                        *output_weights(output_index),A_quanbo)
                    do signed_index=1,signed_count
                        auxiliary_column=quanbo_paper_state_unknown(w_state, &
                            signed_nodes(signed_index))
                        call setTriplet(output_rows(output_index),auxiliary_column, &
                            omc2*response_scale*residue_value*anisotropy*flow_speed/om &
                            *signed_values(signed_index)*output_weights(output_index), &
                            A_quanbo)
                    enddo
                enddo
            enddo
        enddo
    enddo
    call region9_restore_main_axis(A_quanbo,eq_b)
    call findnzmax(A_quanbo)
end subroutine quanbo_assemble_paper_eplus_matrix


subroutine quanbo_apply_paper_eplus_current_and_power(solution)
    use the_whole_varibles
    implicit none
    complex*16, intent(in) :: solution(A_quanbo.n)
    integer*4 :: node_ir,node_iz,node_index,jpole_index,w_state
    integer*4 :: signed_count,signed_nodes(8),signed_index
    integer*4 :: theta_index,n_boundary,radial_limit
    complex*16 :: signed_values(8),sum_w,signed_sum_w,e_g,e_plus
    complex*16 :: warm_scalar,cold_scalar,delta_scalar,chi_cold
    complex*16 :: field_line_theta_current,j_g,j_h,phase
    complex*16, allocatable :: delta_current(:,:,:),delta_power_component(:,:,:)
    real*8 :: inverse_sqrt_two,b_abs,b_r,b_z,t_parallel,t_perp
    real*8 :: anisotropy,flow_speed,c0,omega_pi_squared,response_scale
    real*8 :: node_power,z_node
    integer::cell_u
    character*32::cell_mode
    logical, external :: quanbo_paper_is_interior,quanbo_pml_physical_node
    logical, external :: quanbo_paper_axis_is_plasma,quanbo_paper_axis_mode_active
    integer*4, external :: quanbo_paper_w_state,quanbo_paper_state_unknown

    if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
        call quanbo_apply_regular_eplus(solution)
        return
    endif
    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    allocate(delta_current(nr,nz,3),delta_power_component(nr,nz,3))
    delta_current=(0.0d0,0.0d0)
    delta_power_component=(0.0d0,0.0d0)
    do node_ir=1,nr-1
        do node_iz=1,nz
            if(node_ir==1)then
                if(region9CutCellInterface==6)cycle
                if(.not.quanbo_paper_axis_is_plasma(node_iz))cycle
                if(.not.quanbo_paper_axis_mode_active(node_iz))cycle
            elseif(.not.quanbo_paper_is_interior(node_ir,node_iz))then
                cycle
            endif
            node_index=nz*(node_ir-1)+node_iz
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            t_parallel=paper_ion_temperature(node_ir,node_iz,1)
            t_perp=paper_ion_temperature(node_ir,node_iz,2)
            anisotropy=t_perp/t_parallel
            flow_speed=paper_ion_flow(node_ir,node_iz)
            e_g=b_z*e_int(node_ir,node_iz,1)-b_r*e_int(node_ir,node_iz,3)
            e_plus=(e_g+i*e_int(node_ir,node_iz,2))*inverse_sqrt_two

            sum_w=(0.0d0,0.0d0)
            do jpole_index=1,quanbo_fit_state_count
                w_state=quanbo_paper_w_state(jpole_index)
                sum_w=sum_w+quanbo_fit_residue(jpole_index) &
                    *solution(quanbo_paper_state_unknown(w_state,node_index))
            enddo
            if(node_ir==1)then
                call quanbo_paper_axis_signed_sum_w(solution,node_iz,signed_sum_w)
            else
                call quanbo_paper_signed_k_stencil(node_ir,node_iz,signed_count, &
                    signed_nodes,signed_values)
                signed_sum_w=(0.0d0,0.0d0)
                do signed_index=1,signed_count
                    do jpole_index=1,quanbo_fit_state_count
                        w_state=quanbo_paper_w_state(jpole_index)
                        signed_sum_w=signed_sum_w+signed_values(signed_index) &
                            *quanbo_fit_residue(jpole_index) &
                            *solution(quanbo_paper_state_unknown(w_state, &
                                signed_nodes(signed_index)))
                    enddo
                enddo
            endif
            omega_pi_squared=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi)
            response_scale=omega_pi_squared/(om*om)
            c0=anisotropy+(1.0d0-anisotropy)*q_mass_i*b_abs/om
            warm_scalar=response_scale*((anisotropy-1.0d0)*e_plus &
                +c0*sum_w-anisotropy*flow_speed/om*signed_sum_w)
            field_line_theta_current=b_z*si_species(node_ir,node_iz,1,1,2) &
                -b_r*si_species(node_ir,node_iz,1,3,2)
            chi_cold=(i*si_species(node_ir,node_iz,1,2,2) &
                +field_line_theta_current)/(epson0*om)
    if(rf_split_ion_plus_active())chi_cold=0d0
            cold_scalar=chi_cold*e_plus
            delta_scalar=warm_scalar-cold_scalar
            j_g=-i*epson0*om*inverse_sqrt_two*delta_scalar
            j_h=-i*j_g
            delta_current(node_ir,node_iz,1)=b_z*j_g
            delta_current(node_ir,node_iz,2)=j_h
            delta_current(node_ir,node_iz,3)=-b_r*j_g
            delta_power_component(node_ir,node_iz,1)=pi*delta_current(node_ir,node_iz,1) &
                *dconjg(e_int(node_ir,node_iz,1))
            delta_power_component(node_ir,node_iz,2)=pi*delta_current(node_ir,node_iz,2) &
                *dconjg(e_int(node_ir,node_iz,2))
            delta_power_component(node_ir,node_iz,3)=pi*delta_current(node_ir,node_iz,3) &
                *dconjg(e_int(node_ir,node_iz,3))
        enddo
    enddo
    do node_iz=1,nz
        if(quanbo_pml_physical_node(node_iz))cycle
        delta_current(:,node_iz,:)=0.0d0
        delta_power_component(:,node_iz,:)=0.0d0
    enddo

    jp_m=jp_m+delta_current
    quanbo_delta_current_peak=max(quanbo_delta_current_peak,maxval(abs(delta_current)))
    if(maxwellcount==0)then
        write(*,'(a,i4,a,es12.4)') 'QuanBO-CYL paper E+ mode ',m, &
            ': max|Delta J_ion,E+|=',maxval(abs(delta_current))
    endif
    do theta_index=1,nth
        phase=exp(im*th(theta_index))
        jp_record(:,theta_index,:,:)=jp_record(:,theta_index,:,:)+delta_current*phase
        jp_AC(:,theta_index,:,:)=jp_AC(:,theta_index,:,:)+delta_current*phase
    enddo
    power_depo_rthz=power_depo_rthz+real(delta_power_component,kind=8)
    power_depo_species_m(:,:,1,m)=power_depo_species_m(:,:,1,m) &
        +sum(delta_power_component,dim=3)
    power_depo_2D=sum(power_depo_rthz,dim=3)

    n_boundary=nint(0.8d0*nrp)
    do node_iz=1,nz
        if(.not.quanbo_pml_physical_node(node_iz))cycle
        radial_limit=nrp-1
        if(iswitch_wall_expansion==2.or.fdfdConservativeInterface==1) &
            radial_limit=min(nr-1,nr_wall(node_iz))
        do node_ir=1,radial_limit
            if(node_ir==1)then
                if(.not.quanbo_paper_axis_is_plasma(node_iz))cycle
            elseif(.not.plasma_active_mask(node_ir,node_iz))then
                cycle
            endif
            node_power=real(sum(delta_power_component(node_ir,node_iz,:)),kind=8) &
                *plasma_node_rz_weight(node_ir,node_iz)
            if(node_ir==1)then
                quanbo_paper_axis_delta_power=quanbo_paper_axis_delta_power+node_power
            endif
            ptotal=ptotal+node_power
            ptotal_species(1)=ptotal_species(1)+node_power
            if(node_power>=0.0d0)then
                ptotal_species_positive(1)=ptotal_species_positive(1)+node_power
            else
                ptotal_species_negative(1)=ptotal_species_negative(1)+node_power
            endif
            z_node=z(node_iz)
            if(iswitch_cancel_Erf_before_peak==0 .or. z_node>=zBPeak+1.0d-3)then
                ptotal_applied=ptotal_applied+node_power
                ptotal_species_applied(1)=ptotal_species_applied(1)+node_power
            endif
            if(node_ir<n_boundary)then
                ptotal_inside=ptotal_inside+node_power
            else
                ptotal_boundary=ptotal_boundary+node_power
            endif
            ptotal_m(m)=ptotal_m(m)+node_power
        enddo
    enddo
    if(region9CutCellInterface>=4.or.rf_cell_material_active())then
      cell_mode=rf_solve_file_label(m)
      open(newunit=cell_u,file=trim(outputDir)//'material_warm_node_m'//trim(cell_mode)//'.bin', &
        access='stream',form='unformatted',status='new')
      write(cell_u)nr,nz,m
      write(cell_u)real(sum(delta_power_component,dim=3),8)
      close(cell_u)
    endif
    deallocate(delta_current,delta_power_component)
end subroutine quanbo_apply_paper_eplus_current_and_power


subroutine quanbo_audit_paper_parallel_spectrum
    use the_whole_varibles
    implicit none
    integer*4 :: node_ir,node_iz,orientation,d_count,d_nodes(4),d_index
    integer*4 :: d_ir,d_iz
    complex*16 :: d_values(4),directional_value,e_g
    complex*16, allocatable :: e_plus_grid(:,:)
    real*8 :: inverse_sqrt_two,b_abs,b_r,b_z,radial_mass
    real*8 :: spectral_numerator,spectral_denominator,k_rms,out_of_band_bound
    logical, external :: quanbo_paper_is_interior,quanbo_pml_physical_node
    real*8, external :: quanbo_paper_radial_mass

    if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
        call quanbo_regular_spectrum
        return
    endif
    allocate(e_plus_grid(nr,nz))
    e_plus_grid=(0.0d0,0.0d0)
    inverse_sqrt_two=1.0d0/sqrt(2.0d0)
    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_paper_is_interior(node_ir,node_iz))cycle
            if(.not.quanbo_pml_physical_node(node_iz))cycle
            b_abs=b0_DC(node_ir,node_iz,4)
            b_r=b0_DC(node_ir,node_iz,1)/b_abs
            b_z=b0_DC(node_ir,node_iz,3)/b_abs
            e_g=b_z*e_int(node_ir,node_iz,1)-b_r*e_int(node_ir,node_iz,3)
            e_plus_grid(node_ir,node_iz)=(e_g+i*e_int(node_ir,node_iz,2)) &
                *inverse_sqrt_two
        enddo
    enddo
    spectral_numerator=0.0d0
    spectral_denominator=0.0d0
    do node_ir=2,nr-1
        do node_iz=2,nz-1
            if(.not.quanbo_paper_is_interior(node_ir,node_iz))cycle
            if(.not.quanbo_pml_physical_node(node_iz))cycle
            radial_mass=quanbo_paper_radial_mass(node_ir,node_iz)
            spectral_denominator=spectral_denominator+radial_mass &
                *abs(e_plus_grid(node_ir,node_iz))**2
            do orientation=-1,1,2
                call quanbo_paper_d_stencil(node_ir,node_iz,orientation,d_count, &
                    d_nodes,d_values)
                directional_value=(0.0d0,0.0d0)
                do d_index=1,d_count
                    d_ir=(d_nodes(d_index)-1)/nz+1
                    d_iz=d_nodes(d_index)-nz*(d_ir-1)
                    directional_value=directional_value+d_values(d_index) &
                        *e_plus_grid(d_ir,d_iz)
                enddo
                spectral_numerator=spectral_numerator+0.5d0*radial_mass &
                    *abs(directional_value)**2
            enddo
        enddo
    enddo
    if(spectral_denominator>tiny(1.0d0))then
        k_rms=sqrt(max(0.0d0,spectral_numerator/spectral_denominator))
        out_of_band_bound=min(1.0d0,spectral_numerator/ &
            (quanbo_fit_kappa_max**2*spectral_denominator))
        quanbo_kappa_rms_max=max(quanbo_kappa_rms_max,k_rms)
        quanbo_out_of_band_energy_bound_max=max( &
            quanbo_out_of_band_energy_bound_max,out_of_band_bound)
        if(maxwellcount==0)then
            write(*,'(a,i4,2(a,es12.4))') 'QuanBO-CYL paper E+ mode ',m, &
                ': k_L,rms [1/m]=',k_rms, &
                ', high-k energy upper bound=',out_of_band_bound
        endif
    endif
    deallocate(e_plus_grid)
end subroutine quanbo_audit_paper_parallel_spectrum


subroutine quanbo_audit_paper_axis_auxiliary(solution)
    use the_whole_varibles
    implicit none
    complex*16, intent(in) :: solution(A_quanbo.n)
    integer*4 :: node_iz,node_index,state_index,total_states,unknown_index
    complex*16 :: axis_value,radial_value_1,radial_value_2,regularity_residual
    real*8 :: regularity_numerator,regularity_denominator
    logical, external :: quanbo_paper_axis_is_plasma,quanbo_paper_axis_mode_active

    total_states=quanbo_fit_state_count*(1+quanbo_paper_helmholtz_count)
    regularity_numerator=0.0d0
    regularity_denominator=0.0d0
    do node_iz=2,nz-1
        if(.not.quanbo_paper_axis_is_plasma(node_iz))cycle
        if(.not.quanbo_paper_axis_mode_active(node_iz))cycle
        node_index=node_iz
        do state_index=1,total_states
            unknown_index=3*nr*nz+(state_index-1)*nr*nz+node_index
            axis_value=solution(unknown_index)
            radial_value_1=solution(unknown_index+nz)
            radial_value_2=solution(unknown_index+2*nz)
            regularity_residual=3.0d0*axis_value-4.0d0*radial_value_1 &
                +radial_value_2
            regularity_numerator=regularity_numerator+abs(regularity_residual)**2
            regularity_denominator=regularity_denominator+9.0d0*abs(axis_value)**2 &
                +16.0d0*abs(radial_value_1)**2+abs(radial_value_2)**2
            quanbo_paper_axis_auxiliary_peak=max( &
                quanbo_paper_axis_auxiliary_peak,abs(axis_value))
        enddo
    enddo
    if(region9CutCellInterface==7.or.rf_weak_eplus_active())then
        quanbo_paper_axis_auxiliary_regularity_error=0d0
        return
    endif
    if(regularity_denominator>tiny(1.0d0))then
        quanbo_paper_axis_auxiliary_regularity_error=max( &
            quanbo_paper_axis_auxiliary_regularity_error, &
            sqrt(regularity_numerator/regularity_denominator))
    endif
end subroutine quanbo_audit_paper_axis_auxiliary


subroutine quanbo_audit_paper_axis_power
    use the_whole_varibles
    implicit none
    integer*4 :: node_iz,mode_index,valid_nodes
    real*8 :: axis_power_density
    logical, external :: quanbo_paper_axis_is_plasma,quanbo_pml_physical_node

    quanbo_paper_axis_total_power=0.0d0
    quanbo_paper_axis_power_min=huge(1.0d0)
    quanbo_paper_axis_power_max=-huge(1.0d0)
    quanbo_paper_axis_negative_nodes=0
    valid_nodes=0
    do node_iz=1,nz
        if(.not.quanbo_pml_physical_node(node_iz))cycle
        if(.not.quanbo_paper_axis_is_plasma(node_iz))cycle
        axis_power_density=0.0d0
        do mode_index=m_start,m_end,m_delta
            axis_power_density=axis_power_density+real( &
                power_depo_species_m(1,node_iz,1,mode_index),kind=8)
        enddo
        quanbo_paper_axis_total_power=quanbo_paper_axis_total_power &
            +axis_power_density*plasma_node_rz_weight(1,node_iz)
        quanbo_paper_axis_power_min=min(quanbo_paper_axis_power_min,axis_power_density)
        quanbo_paper_axis_power_max=max(quanbo_paper_axis_power_max,axis_power_density)
        if(axis_power_density<0.0d0)then
            quanbo_paper_axis_negative_nodes=quanbo_paper_axis_negative_nodes+1
        endif
        valid_nodes=valid_nodes+1
    enddo
    if(valid_nodes==0)then
        quanbo_paper_axis_power_min=0.0d0
        quanbo_paper_axis_power_max=0.0d0
    endif
    if(maxwellcount==0)then
        write(*,'(a,4(a,es12.4),a,i0)') 'QuanBO-CYL paper E+ axis:', &
            ' delta power [W]=',quanbo_paper_axis_delta_power, &
            ', total power [W]=',quanbo_paper_axis_total_power, &
            ', q_min=',quanbo_paper_axis_power_min, &
            ', q_max=',quanbo_paper_axis_power_max, &
            ', negative nodes=',quanbo_paper_axis_negative_nodes
        write(*,'(a,2(a,es12.4))') 'QuanBO-CYL paper E+ axis auxiliary:', &
            ' max|aux|=',quanbo_paper_axis_auxiliary_peak, &
            ', regularity error=',quanbo_paper_axis_auxiliary_regularity_error
    endif
end subroutine quanbo_audit_paper_axis_power


subroutine quanbo_record_paper_axis_history
    use the_whole_varibles
    implicit none
    integer*4 :: axis_unit,axis_status,axis_mode,node_iz
    integer(kind=8) :: axis_size
    logical :: axis_exists
    character*512 :: axis_path
    real*8 :: b_abs,b_z

    if(iswitch_log/=1)return
    axis_mode=0
    do node_iz=2,nz-1
        b_abs=b0_DC(1,node_iz,4)
        if(b_abs<=tiny(1.0d0))cycle
        b_z=b0_DC(1,node_iz,3)/b_abs
        axis_mode=-nint(sign(1.0d0,b_z))
        exit
    enddo
    axis_path=trim(outputDir)//'1quanbo_paper_axis_history.dat'
    axis_size=0_8
    inquire(file=trim(axis_path),exist=axis_exists,size=axis_size)
    open(newunit=axis_unit,file=trim(axis_path),status='unknown', &
        position='append',action='write',iostat=axis_status)
    if(axis_status/=0)return
    if(.not.axis_exists .or. axis_size==0_8)then
        write(axis_unit,'(a)') '# Level-3 E+ cylindrical-axis audit.'
        write(axis_unit,'(a)') '# t_s maxwellcount active_axis_mode negative_nodes ' // &
            'kinetic_minus_cold_axis_power_W total_axis_ion_power_W ' // &
            'axis_q_min_Wm3 axis_q_max_Wm3 max_axis_auxiliary ' // &
            'axis_auxiliary_regularity_error'
    endif
    write(axis_unit,'(es24.16e3,1x,3(i12,1x),6(es24.16e3,1x))') &
        t,maxwellcount,axis_mode,quanbo_paper_axis_negative_nodes, &
        quanbo_paper_axis_delta_power,quanbo_paper_axis_total_power, &
        quanbo_paper_axis_power_min,quanbo_paper_axis_power_max, &
        quanbo_paper_axis_auxiliary_peak, &
        quanbo_paper_axis_auxiliary_regularity_error
    close(axis_unit)
end subroutine quanbo_record_paper_axis_history


subroutine quanbo_record_paper_eplus_health_history
    use the_whole_varibles
    implicit none
    integer*4 :: health_unit,health_status,health_solver,total_states
    integer(kind=8) :: health_size
    logical :: health_exists
    character*512 :: health_path

    if(iswitch_log/=1)return
    health_solver=quanboLinearSolver
    if(health_solver==0)health_solver=2
    total_states=quanbo_fit_state_count*(1+quanbo_paper_helmholtz_count)
    health_path=trim(outputDir)//'1quanbo_paper_eplus_health_history.dat'
    health_size=0_8
    inquire(file=trim(health_path),exist=health_exists,size=health_size)
    open(newunit=health_unit,file=trim(health_path),status='unknown', &
        position='append',action='write',iostat=health_status)
    if(health_status/=0)return
    if(.not.health_exists .or. health_size==0_8)then
        write(health_unit,'(a)') '# Paper two-stage E+ auxiliary-field health.'
        write(health_unit,'(a)') '# t_s maxwellcount level J NH states solver iterations ' // &
            'full_access k_outside_fit k_min_per_m k_max_per_m absolute_fit_error ' // &
            'jpole_error linear_relative_residual scaled_relative_residual ' // &
            'axis_relative_error max_auxiliary max_delta_ion_current_Apm2 ' // &
            'ion_power_W electron_power_W k_L_rms_per_m high_k_energy_bound ' // &
            'Ti_parallel_min_eV Ti_parallel_max_eV Ti_perp_min_eV Ti_perp_max_eV ' // &
            'U_parallel_min_mps U_parallel_max_mps anisotropy_min anisotropy_max'
    endif
    write(health_unit,'(es24.16e3,1x,9(i12,1x),21(es24.16e3,1x))') &
        t,maxwellcount,quanboPhysicsLevel,quanbo_fit_state_count, &
        quanbo_paper_helmholtz_count,total_states,health_solver, &
        quanbo_linear_iterations,quanboFullAccess,quanbo_kappa_outside_fit, &
        quanbo_fit_kappa_min,quanbo_fit_kappa_max,quanbo_fit_max_error, &
        quanbo_paper_jpole_error,fdfd_relative_residual_max, &
        quanbo_preconditioned_residual,fdfd_axis_regularity_relative_error, &
        quanbo_auxiliary_peak,quanbo_delta_current_peak,ptotal_species(1), &
        ptotal_species(2),quanbo_kappa_rms_max, &
        quanbo_out_of_band_energy_bound_max, &
        quanbo_paper_temperature_parallel_min, &
        quanbo_paper_temperature_parallel_max, &
        quanbo_paper_temperature_perp_min,quanbo_paper_temperature_perp_max, &
        quanbo_paper_flow_min,quanbo_paper_flow_max, &
        quanbo_paper_anisotropy_min,quanbo_paper_anisotropy_max
    close(health_unit)
end subroutine quanbo_record_paper_eplus_health_history

! Numerical preconditioner only: the assembled Maxwell/auxiliary matrix is
! unchanged. Both propagation directions enter the homogeneous symbol estimate.
subroutine quanbo_conservative_schur_tensor(node_ir,node_iz,tensor_value)
    use the_whole_varibles
    implicit none
    integer, intent(in) :: node_ir,node_iz
    complex*16, intent(out) :: tensor_value(3,3)
    integer :: direction,jpole,a,b
    real*8 :: b_abs,b_r,b_z,t_parallel,anisotropy,thermal_speed,flow_speed
    real*8 :: k_estimate,k_signed,response_scale,c0
    complex*16 :: sum_w,denominator,chi_estimate,chi_cold,uplus(3),delta_sigma
    b_abs=b0_DC(node_ir,node_iz,4)
    b_r=b0_DC(node_ir,node_iz,1)/b_abs;b_z=b0_DC(node_ir,node_iz,3)/b_abs
    t_parallel=paper_ion_temperature(node_ir,node_iz,1)
    anisotropy=paper_ion_temperature(node_ir,node_iz,2)/t_parallel
    thermal_speed=sqrt(2d0*qe_abs*t_parallel/mi)
    flow_speed=paper_ion_flow(node_ir,node_iz)
    k_estimate=max(quanbo_fit_kappa_min,min(quanbo_fit_kappa_max,abs(k_constant)))
    response_scale=qi*qi*ni_in_FDFD(node_ir,node_iz)/(epson0*mi*om*om)
    c0=anisotropy+(1d0-anisotropy)*q_mass_i*b_abs/om
    chi_estimate=(0d0,0d0)
    do direction=-1,1,2
        k_signed=direction*k_estimate
        sum_w=(0d0,0d0)
        do jpole=1,quanbo_fit_state_count
            denominator=1d0-q_mass_i*b_abs/om-flow_speed*k_signed/om &
                -quanbo_fit_pole(jpole)*thermal_speed*k_estimate/om
            sum_w=sum_w+quanbo_fit_residue(jpole)/denominator
        enddo
        chi_estimate=chi_estimate+0.5d0*response_scale &
            *(anisotropy-1d0+(c0-anisotropy*flow_speed*k_signed/om)*sum_w)
    enddo
    chi_cold=(i*si_species(node_ir,node_iz,1,2,2) &
        +b_z*si_species(node_ir,node_iz,1,1,2)-b_r*si_species(node_ir,node_iz,1,3,2))/(epson0*om)
    if(rf_split_ion_plus_active())chi_cold=0d0
    delta_sigma=-i*epson0*om*(chi_estimate-chi_cold)
    uplus=(/dcmplx(b_z,0d0),-i,dcmplx(-b_r,0d0)/)/sqrt(2d0)
    tensor_value=si(node_ir,node_iz,:,:)
    do a=1,3
        do b=1,3
            tensor_value(a,b)=tensor_value(a,b)+delta_sigma*uplus(a)*dconjg(uplus(b))
        enddo
    enddo
end subroutine quanbo_conservative_schur_tensor

subroutine quanbo_build_conservative_schur_csr(field_csr)
    use types
    use the_whole_varibles
    implicit none
    type(sparse_complex), intent(out) :: field_csr
    type(sparse_complex) :: saved_field
    complex*16, allocatable :: saved_sigma(:,:,:,:)
    complex*16 :: tensor_value(3,3)
    integer :: node_ir,node_iz
    if(region9AuditVariant==7)then
        call region9_device_schur_csr(field_csr)
        return
    endif
    allocate(saved_sigma(nr,nz,3,3));saved_sigma=si
    saved_field.n=A_helicon.n;saved_field.nzmax=A_helicon.nzmax
    call move_alloc(A_helicon.row,saved_field.row)
    call move_alloc(A_helicon.col,saved_field.col)
    call move_alloc(A_helicon.val,saved_field.val)
    allocate(A_helicon.row(1),A_helicon.col(1),A_helicon.val(1))
    do node_ir=1,nrp
        do node_iz=1,nz
            call quanbo_conservative_schur_tensor(node_ir,node_iz,tensor_value)
            si(node_ir,node_iz,:,:)=tensor_value
        enddo
    enddo
    call rf_set_conservative_A
    field_csr.n=A_helicon.n;field_csr.nzmax=A_helicon.nzmax
    allocate(field_csr.row(field_csr.n+1),field_csr.col(field_csr.nzmax),field_csr.val(field_csr.nzmax))
    call coo_to_csr(A_helicon,field_csr)
    deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
    call move_alloc(saved_field.row,A_helicon.row)
    call move_alloc(saved_field.col,A_helicon.col)
    call move_alloc(saved_field.val,A_helicon.val)
    A_helicon.n=saved_field.n;A_helicon.nzmax=saved_field.nzmax
    si=saved_sigma;deallocate(saved_sigma)
    if(maxwellcount==0)then
        write(*,'(a,es12.4)')'Conservative Schur preconditioner only, local-symbol |k| estimate: ', &
            max(quanbo_fit_kappa_min,min(quanbo_fit_kappa_max,abs(k_constant)))
        flush(6)
    endif
end subroutine quanbo_build_conservative_schur_csr

logical function region9_kinetic_pml_covariant()
    use the_whole_varibles,only:region9AuditVariant
    implicit none
    logical,save::initialized=.false.,enabled=.true.
    character*32::value
    integer::status,nchar
    region9_kinetic_pml_covariant=.false.
    if(region9AuditVariant/=7)return
    if(.not.initialized)then
        call get_environment_variable('VASIMR_LEGACY_KINETIC_PML',value,length=nchar,status=status)
        if(status==0.and.nchar>0)enabled=trim(value)/='1'
        initialized=.true.
    endif
    region9_kinetic_pml_covariant=enabled
end function

! Drop redundant triplet capacity only after the exact solver CSR exists.
! The operator, residual and preconditioner mathematics are unchanged.
subroutine quanbo_release_coo_for_krylov(A,csr)
    use types,only:sparse_complex
    use the_whole_varibles,only:A_helicon
    implicit none
    type(sparse_complex),intent(inout)::A,csr
    integer,allocatable::cols(:)
    complex*16,allocatable::vals(:)
    integer*8::freed,before
    if(A.n<=A_helicon.n)error stop 236
    freed=24_8*size(A.val,kind=8)
    deallocate(A.row,A.col,A.val)
    if(size(csr.col)>csr.nzmax)then
        freed=freed+20_8*(size(csr.col,kind=8)-int(csr.nzmax,8))
        allocate(cols(csr.nzmax),vals(csr.nzmax))
        cols=csr.col(1:csr.nzmax);vals=csr.val(1:csr.nzmax)
        call move_alloc(cols,csr.col);call move_alloc(vals,csr.val)
    endif
    before=size(A_helicon.val,kind=8)
    call quanbo_compact_coo_storage(A_helicon)
    freed=freed+24_8*(before-size(A_helicon.val,kind=8))
    write(*,'(a,f12.3)')'ITERATIVE redundant COO/CSR storage released [MiB]=',dble(freed)/1048576d0
    flush(6)
end subroutine

subroutine quanbo_compact_coo_storage(A)
    use types,only:sparse_complex
    implicit none
    type(sparse_complex),intent(inout)::A
    integer,allocatable::rows(:),cols(:)
    complex*16,allocatable::vals(:)
    integer::n
    n=A.nzmax
    if(size(A.col)<=n+1)return
    allocate(rows(n+1),cols(n+1),vals(n+1));rows=0;cols=0;vals=0d0
    rows(1:n)=A.row(1:n);cols(1:n)=A.col(1:n);vals(1:n)=A.val(1:n)
    call move_alloc(rows,A.row);call move_alloc(cols,A.col);call move_alloc(vals,A.val)
end subroutine

subroutine quanbo_restore_coo_from_csr(A,csr)
    use types,only:sparse_complex
    implicit none
    type(sparse_complex),intent(inout)::A
    type(sparse_complex),intent(in)::csr
    integer::row,first,last,n
    if(allocated(A.row).or.allocated(A.col).or.allocated(A.val))error stop 236
    if(A.n/=csr.n)error stop 236
    n=csr.nzmax;A.nzmax=n
    allocate(A.row(n+1),A.col(n+1),A.val(n+1));A.row=0;A.col=0;A.val=0d0
    A.col(1:n)=csr.col(1:n);A.val(1:n)=csr.val(1:n)
    do row=1,csr.n
        first=csr.row(row);last=csr.row(row+1)-1
        A.row(first:last)=row
    enddo
end subroutine


logical function quanbo_regular_is_free(rr,zz)
 use the_whole_varibles,only:nr,nz
 implicit none
 integer,intent(in)::rr,zz
 logical,external::quanbo_paper_is_interior,quanbo_paper_axis_is_plasma,quanbo_paper_axis_mode_active
 quanbo_regular_is_free=.false.
 if(rr<1.or.rr>=nr.or.zz<=1.or.zz>=nz)return
 if(rr==1)then
  quanbo_regular_is_free=quanbo_paper_axis_is_plasma(zz).and.quanbo_paper_axis_mode_active(zz)
 else
  quanbo_regular_is_free=quanbo_paper_is_interior(rr,zz)
 endif
end function

subroutine quanbo_regular_build
 use the_whole_varibles,only:nr,nz,r,z,dr,dz,b0_DC,rf_cell_trace,rf_weak_eplus_active,region9CellAxisConsistent, &
     rf_axisymmetric_cell_active,m
 use quanbo_regular_weak_state
 implicit none
 integer::rr,zz,gx,gy,a,b,k,l,q,node,nodes(4),ra(4),za(4),ec(8),pc(2),np,col,slot,off,nn
 real*8::rq,zq,w,psi(4),pr(4),pz(4),dp(4),nw(4),dummy,br,bz,ba,xi,eta
 complex*16::shape(3,8),tw(8),pw(2),v
 logical::inside
 logical,external::quanbo_regular_is_free
 nn=nr*nz
 if(allocated(regular_mass))deallocate(regular_mass,regular_g,regular_h,regular_c,regular_cc,regular_nc,regular_free)
 allocate(regular_mass(nn),regular_g(9,nn),regular_h(9,nn),regular_c(regular_cmax,nn), &
 regular_cc(regular_cmax,nn),regular_nc(nn),regular_free(nn))
 regular_mass=0d0;regular_g=0d0;regular_h=0d0;regular_c=0d0;regular_cc=0;regular_nc=0
 do rr=1,nr
  do zz=1,nz
   regular_free((rr-1)*nz+zz)=quanbo_regular_is_free(rr,zz)
  enddo
 enddo
 do rr=1,nr-1
  do zz=1,nz-1
   ra=(/rr,rr+1,rr,rr+1/);za=(/zz,zz,zz+1,zz+1/);nodes=(ra-1)*nz+za
   if(region9CellAxisConsistent==1)then
    ! B, M, H and G integrate the same physical plasma cells at the step.
    ! In particular, do not add an exterior-vacuum gradient penalty to the
    ! first expanded plane through a free boundary coefficient.
    call rf_cell_trace(rr,zz,.5d0,.5d0,ec,shape,nw,dummy,inside)
    if(.not.inside)cycle
   endif
   do gx=1,merge(5,3,rf_weak_eplus_active())
    do gy=1,merge(5,3,rf_weak_eplus_active())
     call regular_basis(r(rr),r(rr+1),z(zz),z(zz+1),gx,gy,rq,zq,w,psi,pr,pz)
     xi=(rq-r(rr))/dr;eta=(zq-z(zz))/dz
     call rf_cell_trace(rr,zz,xi,eta,ec,shape,nw,dummy,inside)
     if(.not.inside)cycle
     br=0d0;bz=0d0
     do a=1,4
      br=br+nw(a)*b0_DC(ra(a),za(a),1);bz=bz+nw(a)*b0_DC(ra(a),za(a),3)
     enddo
     ba=sqrt(br*br+bz*bz);br=br/ba;bz=bz/ba;dp=br*pr+bz*pz
     tw=(bz*shape(1,:)+dcmplx(0d0,1d0)*shape(2,:)-br*shape(3,:))/sqrt(2d0)
     do a=1,4
      node=nodes(a);regular_mass(node)=regular_mass(node)+w*psi(a)
      if(.not.regular_free(node))cycle
      do k=1,8
       if(abs(tw(k))==0d0)cycle
       call region9_device_trace(ec(k),np,pc,pw)
       do l=1,np
        col=pc(l);v=w*psi(a)*tw(k)*pw(l)
        do slot=1,regular_nc(node)
         if(regular_cc(slot,node)==col)exit
        enddo
        if(slot>regular_nc(node))then
         regular_nc(node)=slot
         if(slot>regular_cmax)error stop 'regular C support exceeds 3x3 electric neighborhood'
         regular_cc(slot,node)=col
        endif
        regular_c(slot,node)=regular_c(slot,node)+v
       enddo
      enddo
     enddo
    enddo
   enddo
   ! Tensor Gauss-Lobatto quadrature for the scalar mass/derivative forms.
   ! It retains independent field lines for straight B, and keeps G>=0.
   do k=1,4
    xi=merge(0d0,1d0,k==1.or.k==3);eta=merge(0d0,1d0,k<=2)
    rq=r(ra(k));w=(r(rr+1)**2-r(rr)**2)*dz/8d0
    psi=(/(1-xi)*(1-eta),xi*(1-eta),(1-xi)*eta,xi*eta/)
    pr=2d0*rq/(r(rr+1)**2-r(rr)**2)*(/-(1-eta),1-eta,-eta,eta/)
    if(rr==1.and.rf_axisymmetric_cell_active(m))pr=(/-(1-eta),1-eta,-eta,eta/)/dr
    pz=(/-(1-xi),-xi,1-xi,xi/)/dz
    ba=b0_DC(ra(k),za(k),4)
    br=b0_DC(ra(k),za(k),1)/ba;bz=b0_DC(ra(k),za(k),3)/ba;dp=br*pr+bz*pz
    do a=1,4
     node=nodes(a)
     if(.not.regular_free(node))cycle
     do b=1,4
      if(.not.regular_free(nodes(b)))cycle
      off=(ra(b)-ra(a)+1)*3+za(b)-za(a)+2
      regular_h(off,node)=regular_h(off,node)-dcmplx(0d0,.5d0)*w*(psi(a)*dp(b)-dp(a)*psi(b))
      regular_g(off,node)=regular_g(off,node)+w*dp(a)*dp(b)
     enddo
    enddo
   enddo
  enddo
 enddo
end subroutine

subroutine quanbo_regular_material(node,eta,anis,c0,flow,thermal,cold)
 use the_whole_varibles,only:nz,b0_DC,paper_ion_temperature,paper_ion_flow,qi,ni_in_FDFD, &
     epson0,mi,om,si_species,i,rf_split_ion_plus_active
 implicit none
 integer,intent(in)::node
 real*8,intent(out)::eta,anis,c0,flow,thermal
 complex*16,intent(out)::cold
 integer::rr,zz
 real*8::br,bz,ba
 rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
 ba=b0_DC(rr,zz,4);br=b0_DC(rr,zz,1)/ba;bz=b0_DC(rr,zz,3)/ba
 eta=qi*qi*ni_in_FDFD(rr,zz)/(epson0*mi*om*om)
 anis=paper_ion_temperature(rr,zz,2)/paper_ion_temperature(rr,zz,1)
 c0=anis+(1d0-anis)*qi*ba/(mi*om)
 flow=paper_ion_flow(rr,zz);thermal=sqrt(2d0*abs(qi)*paper_ion_temperature(rr,zz,1)/mi)
 cold=(i*si_species(rr,zz,1,2,2)+bz*si_species(rr,zz,1,1,2)-br*si_species(rr,zz,1,3,2))/(epson0*om)
 if(rf_split_ion_plus_active())cold=0d0

end subroutine

subroutine quanbo_assemble_regular_eplus
 use the_whole_varibles,only:nr,nz,A_helicon,A_quanbo,quanbo_fit_state_count,quanbo_paper_helmholtz_count, &
 quanbo_fit_pole,quanbo_fit_residue,quanbo_paper_alpha,quanbo_paper_beta,omc2,om,qi,b0_DC,mi,rf_row_mass, &
 quanboOpenBoundary,m,rf_axisymmetric_cell_active,quanboIonSck2,rf_higher_odd
 use quanbo_regular_weak_state
 implicit none
 integer::nn,ns,cap,node,rr,zz,j,l,ws,ps,k,a,b,off,nb,ir,jz,row,col,uindex,st
 real*8::eta,anis,c0,flow,thermal,weight
 complex*16::cold,delta,pole,res,val
 integer*8::total
 integer,external::quanbo_paper_w_state,quanbo_paper_phi_state,quanbo_paper_state_unknown
 if(quanboOpenBoundary/=0.or.(abs(m)/=1.and..not.rf_higher_odd(m).and..not.rf_axisymmetric_cell_active(m))) &
  error stop 'Regular auxiliary path needs PEC and a supported axis basis'
 call quanbo_regular_build
 nn=nr*nz;ns=quanbo_fit_state_count*(1+quanbo_paper_helmholtz_count)
 total=int(A_helicon.nzmax,8)+int(ns,8)*nn
 do node=1,nn
  if(.not.regular_free(node))cycle
  k=count(abs(regular_h(:,node))>0d0);l=count(abs(regular_g(:,node))>0d0)
  total=total+int(regular_nc(node),8)**2+int(quanbo_fit_state_count,8)* &
   (1+k+quanbo_paper_helmholtz_count+regular_nc(node)+regular_nc(node)*(1+k) &
    +quanbo_paper_helmholtz_count*(l+2))
 enddo
 if(quanboIonSck2==1)call quanbo_sck_capacity(total)
 if(total>=huge(cap))error stop 'Regular COO capacity exceeds 32-bit index'
 cap=int(total)
 allocate(A_quanbo.row(cap),A_quanbo.col(cap),A_quanbo.val(cap))
 A_quanbo.n=(3+ns*(1+quanboIonSck2))*nn;A_quanbo.nzmax=A_helicon.nzmax
 A_quanbo.row(1:A_helicon.nzmax)=A_helicon.row(1:A_helicon.nzmax)
 A_quanbo.col(1:A_helicon.nzmax)=A_helicon.col(1:A_helicon.nzmax)
 A_quanbo.val(1:A_helicon.nzmax)=A_helicon.val(1:A_helicon.nzmax)
 do node=1,nn
  rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
  if(.not.regular_free(node))then
   do st=1,ns
    row=quanbo_paper_state_unknown(st,node)
    call setTriplet(row,row,(1d0,0d0),A_quanbo)
   enddo
   cycle
  endif
  weight=regular_mass(node)
  call quanbo_regular_material(node,eta,anis,c0,flow,thermal,cold)
  delta=eta*(anis-1d0)-cold
  do a=1,regular_nc(node)
   row=regular_cc(a,node)
   val=-omc2*conjg(regular_c(a,node))/rf_row_mass(row)
   do b=1,regular_nc(node)
    call setTriplet(row,regular_cc(b,node),val*delta*regular_c(b,node)/weight,A_quanbo)
   enddo
   do j=1,quanbo_fit_state_count
    ws=quanbo_paper_w_state(j);res=quanbo_fit_residue(j)
    call setTriplet(row,quanbo_paper_state_unknown(ws,node),val*eta*c0*res,A_quanbo)
    do off=1,9
     if(abs(regular_h(off,node))==0d0)cycle
     ir=rr+(off-1)/3-1;jz=zz+mod(off-1,3)-1;nb=(ir-1)*nz+jz
     call setTriplet(row,quanbo_paper_state_unknown(ws,nb), &
      -val*eta*anis*flow/om*res*regular_h(off,node)/weight,A_quanbo)
    enddo
   enddo
  enddo
  do j=1,quanbo_fit_state_count
   ws=quanbo_paper_w_state(j);row=quanbo_paper_state_unknown(ws,node);pole=quanbo_fit_pole(j)
   val=1d0-qi*b0_DC(rr,zz,4)/(mi*om)-pole*thermal/om*sum(quanbo_paper_alpha)
   call setTriplet(row,row,val,A_quanbo)
   do off=1,9
    if(abs(regular_h(off,node))==0d0)cycle
    ir=rr+(off-1)/3-1;jz=zz+mod(off-1,3)-1;nb=(ir-1)*nz+jz
    call setTriplet(row,quanbo_paper_state_unknown(ws,nb), &
     -flow/om*regular_h(off,node)/weight,A_quanbo)
   enddo
   do a=1,regular_nc(node)
    call setTriplet(row,regular_cc(a,node),-regular_c(a,node)/weight,A_quanbo)
   enddo
   do l=1,quanbo_paper_helmholtz_count
    ps=quanbo_paper_phi_state(j,l);col=quanbo_paper_state_unknown(ps,node)
    call setTriplet(row,col,pole*thermal/om*quanbo_paper_alpha(l)*quanbo_paper_beta(l)**2,A_quanbo)
    call setTriplet(col,col,dcmplx(quanbo_paper_beta(l)**2,0d0),A_quanbo)
    call setTriplet(col,row,(-1d0,0d0),A_quanbo)
    do off=1,9
     if(regular_g(off,node)==0d0)cycle
     ir=rr+(off-1)/3-1;jz=zz+mod(off-1,3)-1;nb=(ir-1)*nz+jz
     call setTriplet(col,quanbo_paper_state_unknown(ps,nb),dcmplx(regular_g(off,node)/weight,0d0),A_quanbo)
    enddo
   enddo
  enddo
 enddo
 if(quanboIonSck2==1)call quanbo_assemble_sck
 if(any(A_quanbo.col(1:A_quanbo.nzmax)==0)) &
  error stop 'Regular auxiliary assembly produced a zero COO column'
 if(A_quanbo.nzmax<cap)A_quanbo.col(A_quanbo.nzmax+1)=0
 ! Preserve the exact entry count including the optional SCK triplets.
end subroutine

subroutine quanbo_regular_channel(solution,g,q)
 use the_whole_varibles,only:nr,nz,om,quanbo_fit_state_count,quanbo_fit_residue
 use quanbo_regular_weak_state
 implicit none
 complex*16,intent(in)::solution(*)
 complex*16,intent(out)::g(nr*nz),q(nr*nz)
 integer::node,a,j,ws,off,rr,zz,ir,jz,nb
 real*8::eta,anis,c0,flow,thermal
 complex*16::cold,sw,kw
 integer,external::quanbo_paper_w_state,quanbo_paper_state_unknown
 g=0d0;q=0d0
 do node=1,nr*nz
  if(.not.regular_free(node))cycle
  do a=1,regular_nc(node)
   g(node)=g(node)+regular_c(a,node)*solution(regular_cc(a,node))/regular_mass(node)
  enddo
  call quanbo_regular_material(node,eta,anis,c0,flow,thermal,cold)
  sw=0d0;kw=0d0;rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
  do j=1,quanbo_fit_state_count
   ws=quanbo_paper_w_state(j)
   sw=sw+quanbo_fit_residue(j)*solution(quanbo_paper_state_unknown(ws,node))
   do off=1,9
    if(abs(regular_h(off,node))==0d0)cycle
    ir=rr+(off-1)/3-1;jz=zz+mod(off-1,3)-1;nb=(ir-1)*nz+jz
    kw=kw+quanbo_fit_residue(j)*regular_h(off,node)/regular_mass(node) &
     *solution(quanbo_paper_state_unknown(ws,nb))
   enddo
  enddo
  q(node)=(eta*(anis-1d0)-cold)*g(node)+eta*(c0*sw-anis*flow/om*kw)
 enddo
end subroutine

subroutine quanbo_regular_integrate(solution,q,component,power,write_output)
 use the_whole_varibles,only:nr,nz,r,z,dr,dz,b0_DC,rf_cell_trace,pi,epson0,om,mu0,i_now, &
 plasma_node_rz_weight,outputDir,m,rf_weak_eplus_active
 use the_whole_varibles,only:rf_solve_file_label
 use quanbo_regular_weak_state
 implicit none
 complex*16,intent(in)::solution(*),q(nr*nz)
 real*8,intent(out)::component(nr,nz,3),power
 logical,intent(in)::write_output
 integer::rr,zz,gx,gy,a,k,l,nodes(4),ra(4),za(4),ec(8),pc(2),np,nn,gq,u,node,nquad,ngauss
 real*8::rq,zq,w,psi(4),pr(4),pz(4),nw(4),dummy,br,bz,ba,xi,eta,pm,pvec(3)
 complex*16::shape(3,8),pw(2),ef(3),jq(3),qs,unit(3)
 real*8,allocatable::qp(:,:,:)
 complex*16,allocatable::egp(:,:,:,:),jgp(:,:,:,:),scalar_gp(:,:,:)
 logical::inside
 character*32::mt
 nn=nr*nz;component=0d0;power=0d0
 ngauss=merge(5,3,rf_weak_eplus_active());nquad=ngauss*ngauss
 if(allocated(regular_delta_current))deallocate(regular_delta_current,regular_warm_density)
 allocate(regular_delta_current(nr,nz,3),regular_warm_density(nr,nz));regular_delta_current=0d0
 do rr=1,nr
  do zz=1,nz
   node=(rr-1)*nz+zz
   if(.not.regular_free(node))cycle
   ba=b0_DC(rr,zz,4);br=b0_DC(rr,zz,1)/ba;bz=b0_DC(rr,zz,3)/ba
   unit=(/dcmplx(bz,0d0),dcmplx(0d0,-1d0),dcmplx(-br,0d0)/)/sqrt(2d0)
   regular_delta_current(rr,zz,:)=-dcmplx(0d0,1d0)*epson0*om*unit*q(node)
  enddo
 enddo
 if(write_output)then
  allocate(qp(nr-1,nz-1,nquad),egp(nr-1,nz-1,nquad,3),jgp(nr-1,nz-1,nquad,3),scalar_gp(nr-1,nz-1,nquad))
  qp=0d0;egp=0d0;jgp=0d0;scalar_gp=0d0
 endif
 do rr=1,nr-1
  do zz=1,nz-1
   ra=(/rr,rr+1,rr,rr+1/);za=(/zz,zz,zz+1,zz+1/);nodes=(ra-1)*nz+za
   do gx=1,merge(5,3,rf_weak_eplus_active())
    do gy=1,merge(5,3,rf_weak_eplus_active())
     call regular_basis(r(rr),r(rr+1),z(zz),z(zz+1),gx,gy,rq,zq,w,psi,pr,pz)
     xi=(rq-r(rr))/dr;eta=(zq-z(zz))/dz
     call rf_cell_trace(rr,zz,xi,eta,ec,shape,nw,dummy,inside)
     if(.not.inside)cycle
     br=0d0;bz=0d0;qs=0d0
     do a=1,4
      br=br+nw(a)*b0_DC(ra(a),za(a),1);bz=bz+nw(a)*b0_DC(ra(a),za(a),3)
      qs=qs+psi(a)*q(nodes(a))
     enddo
     ba=sqrt(br*br+bz*bz);br=br/ba;bz=bz/ba
     unit=(/dcmplx(bz,0d0),dcmplx(0d0,-1d0),dcmplx(-br,0d0)/)/sqrt(2d0)
     jq=-dcmplx(0d0,1d0)*epson0*om*unit*qs
     ef=0d0
     do k=1,8
      call region9_device_trace(ec(k),np,pc,pw)
      do l=1,np
       ef=ef+shape(:,k)*pw(l)*solution(pc(l))
      enddo
     enddo
     pvec=pi*w*real(conjg(ef)*jq,8);power=power+sum(pvec)
     do a=1,4
      component(ra(a),za(a),:)=component(ra(a),za(a),:)+psi(a)*pvec
     enddo
     if(write_output)then
      gq=ngauss*(gx-1)+gy;qp(rr,zz,gq)=sum(pvec);egp(rr,zz,gq,:)=ef;jgp(rr,zz,gq,:)=jq;scalar_gp(rr,zz,gq)=qs
     endif
    enddo
   enddo
  enddo
 enddo
 do rr=1,nr
  do zz=1,nz
   pm=plasma_node_rz_weight(rr,zz)
   if(pm>0d0)component(rr,zz,:)=component(rr,zz,:)/pm
  enddo
 enddo
 regular_warm_density=sum(component,dim=3)
 if(write_output)then
  mt=rf_solve_file_label(m)
  open(newunit=u,file=trim(outputDir)//'material_regular_warm_gauss_m'//trim(mt)//'.bin', &
   access='stream',form='unformatted',status='new')
  write(u)nr,nz,m,nquad
  write(u)om,epson0,mu0,i_now,r,z,qp,egp,jgp,scalar_gp
  close(u)
  open(newunit=u,file=trim(outputDir)//'material_warm_node_m'//trim(mt)//'.bin', &
   access='stream',form='unformatted',status='new')
  write(u)nr,nz,m
  write(u)regular_warm_density
  close(u)
  deallocate(qp,egp,jgp,scalar_gp)
 endif
end subroutine

subroutine quanbo_apply_regular_eplus(solution)
 use the_whole_varibles,only:nr,nz,nth,th,im,jp_m,jp_record,jp_AC,power_depo_rthz, &
 power_depo_species_m,power_depo_2D,m,outputDir,quanbo_delta_current_peak,quanbo_paper_axis_delta_power, &
 plasma_node_rz_weight,quanbo_fit_state_count,quanbo_paper_helmholtz_count
 use the_whole_varibles,only:rf_solve_file_label
 use quanbo_regular_weak_state
 implicit none
 complex*16,intent(in)::solution(*)
 complex*16::g(nr*nz),q(nr*nz),phase
 real*8::component(nr,nz,3),power
 integer::tt,zz,u,j,ws,first,last
 integer,external::quanbo_paper_w_state
 character*32::mt
 call quanbo_regular_channel(solution,g,q)
 call quanbo_regular_integrate(solution,q,component,power,.true.)
 jp_m=jp_m+regular_delta_current
 do tt=1,nth
  phase=exp(im*th(tt))
  jp_record(:,tt,:,:)=jp_record(:,tt,:,:)+regular_delta_current*phase
  jp_AC(:,tt,:,:)=jp_AC(:,tt,:,:)+regular_delta_current*phase
 enddo
 power_depo_rthz=power_depo_rthz+component
 power_depo_species_m(:,:,1,m)=power_depo_species_m(:,:,1,m)+sum(component,dim=3)
 power_depo_2D=sum(power_depo_rthz,dim=3)
 quanbo_delta_current_peak=max(quanbo_delta_current_peak,maxval(abs(regular_delta_current)))
 do zz=1,nz
  quanbo_paper_axis_delta_power=quanbo_paper_axis_delta_power &
   +regular_warm_density(1,zz)*plasma_node_rz_weight(1,zz)
 enddo
 mt=rf_solve_file_label(m)
 open(newunit=u,file=trim(outputDir)//'regular_channel_m'//trim(mt)//'.bin', &
  access='stream',form='unformatted',status='new')
 write(u)nr,nz,m,quanbo_fit_state_count,quanbo_paper_helmholtz_count
 write(u)regular_mass,regular_free,g,q
 do j=1,quanbo_fit_state_count
  ws=quanbo_paper_w_state(j);first=3*nr*nz+(ws-1)*nr*nz+1;last=first+nr*nz-1
  write(u)solution(first:last)
 enddo
 close(u)
end subroutine

subroutine quanbo_regular_spectrum
 use the_whole_varibles,only:nr,nz,e_m,quanbo_fit_kappa_max,quanbo_kappa_rms_max, &
 quanbo_out_of_band_energy_bound_max,m,maxwellcount
 use quanbo_regular_weak_state
 implicit none
 complex*16::g(nr*nz),e(3*nr*nz),gg
 real*8::den,num,bound,krms
 integer::rr,zz,k,node,off,ir,jz,nb
 do rr=1,nr
  do zz=1,nz
   node=(rr-1)*nz+zz
   e(3*node-2:3*node)=e_m(rr,zz,:)
  enddo
 enddo
 g=0d0
 do node=1,nr*nz
  if(.not.regular_free(node))cycle
  do k=1,regular_nc(node)
   g(node)=g(node)+regular_c(k,node)*e(regular_cc(k,node))/regular_mass(node)
  enddo
 enddo
 den=sum(regular_mass*abs(g)**2);num=0d0
 do node=1,nr*nz
  if(.not.regular_free(node))cycle
  rr=(node-1)/nz+1;zz=mod(node-1,nz)+1;gg=0d0
  do off=1,9
   if(regular_g(off,node)==0d0)cycle
   ir=rr+(off-1)/3-1;jz=zz+mod(off-1,3)-1;nb=(ir-1)*nz+jz
   gg=gg+regular_g(off,node)*g(nb)
  enddo
  num=num+real(conjg(g(node))*gg,8)
 enddo
 if(den<=tiny(1d0))return
 krms=sqrt(max(0d0,num/den));bound=min(1d0,max(0d0,num)/(den*quanbo_fit_kappa_max**2))
 quanbo_kappa_rms_max=max(quanbo_kappa_rms_max,krms)
 quanbo_out_of_band_energy_bound_max=max(quanbo_out_of_band_energy_bound_max,bound)
 if(maxwellcount==0)write(*,'(a,i0,2(a,es12.4))')'REGULAR AUX m=',m,': k_L,rms=',krms,', band energy bound=',bound
end subroutine

subroutine quanbo_regular_local_mass(delta_ep)
 use types,only:sparse_complex
 use the_whole_varibles,only:nr,nz,b0_DC,omc2,rf_row_mass,A_helicon
 use quanbo_regular_weak_state
 implicit none
 complex*16,intent(in)::delta_ep(nr,nz,9)
 complex*16::unit(3),tensor(3,3),scalar,val
 complex*16,allocatable::nv(:)
 integer,allocatable::nrw(:),ncl(:)
 real*8::br,bz,ba
 integer::node,rr,zz,a,b,k,cap
 cap=A_helicon.nzmax+sum(regular_nc**2)
 if(size(A_helicon.row)<cap)then
  allocate(nrw(cap),ncl(cap),nv(cap));k=A_helicon.nzmax
  nrw(:k)=A_helicon.row(:k);ncl(:k)=A_helicon.col(:k);nv(:k)=A_helicon.val(:k)
  call move_alloc(nrw,A_helicon.row);call move_alloc(ncl,A_helicon.col);call move_alloc(nv,A_helicon.val)
 endif
 do node=1,nr*nz
  if(.not.regular_free(node))cycle
  rr=(node-1)/nz+1;zz=mod(node-1,nz)+1;ba=b0_DC(rr,zz,4)
  br=b0_DC(rr,zz,1)/ba;bz=b0_DC(rr,zz,3)/ba
  unit=(/dcmplx(bz,0d0),dcmplx(0d0,-1d0),dcmplx(-br,0d0)/)/sqrt(2d0)
  do a=1,3
   do b=1,3
    tensor(a,b)=delta_ep(rr,zz,3*(a-1)+b)
   enddo
  enddo
  scalar=sum(conjg(unit)*matmul(tensor,unit))
  do a=1,regular_nc(node)
   val=-omc2*conjg(regular_c(a,node))*scalar/(regular_mass(node)*rf_row_mass(regular_cc(a,node)))
   do b=1,regular_nc(node)
    call setTriplet(regular_cc(a,node),regular_cc(b,node),val*regular_c(b,node),A_helicon)
   enddo
  enddo
 enddo
end subroutine

subroutine quanbo_regular_add_cold_plus
 use the_whole_varibles,only:nr,nz,rf_ion_plus_sigma,om,epson0,i
 implicit none
 complex*16::tensor(3,3),delta_ep(nr,nz,9)
 integer::rr,zz,a,b
 call quanbo_regular_build
 do rr=1,nr
  do zz=1,nz
   tensor=i*rf_ion_plus_sigma(rr,zz)/(epson0*om)
   do a=1,3
    do b=1,3
     delta_ep(rr,zz,3*(a-1)+b)=tensor(a,b)
    enddo
   enddo
  enddo
 enddo
 call quanbo_regular_local_mass(delta_ep)
end subroutine

subroutine quanbo_regular_cold_work(component)
 use the_whole_varibles,only:nr,nz,e_m,rf_ion_plus_chi
 use quanbo_regular_weak_state
 implicit none
 real*8,intent(out)::component(nr,nz,3)
 complex*16::v(3*nr*nz),q(nr*nz),g
 real*8::power
 integer::rr,zz,node,a
 do rr=1,nr
  do zz=1,nz
   node=(rr-1)*nz+zz
   v(3*node-2:3*node)=e_m(rr,zz,:)
  enddo
 enddo
 q=0d0
 do node=1,nr*nz
  if(.not.regular_free(node))cycle
  rr=(node-1)/nz+1;zz=mod(node-1,nz)+1;g=0d0
  do a=1,regular_nc(node)
   g=g+regular_c(a,node)*v(regular_cc(a,node))/regular_mass(node)
  enddo
  q(node)=rf_ion_plus_chi(rr,zz)*g
 enddo
 call quanbo_regular_integrate(v,q,component,power,.false.)
end subroutine

! Online RF/PIC coupling. No feedback is applied through the frequency-domain
! power density: the particle mover uses the solved Lorentz field as before.
subroutine refresh_pic_rf(startup)
    use the_whole_varibles, module_count => count
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    logical,intent(in) :: startup
    real*8 :: raw(nr,nz,5), background(nr,nz,5), means(5), weight(nr,nz), volume(nr,nz)
    logical :: valid(nr,nz), anchors_ok, mapped
    integer :: anchor, requested_level, effective_level, last_sample, extrapolated, u
    integer :: rr,zz,j,k,left,right,first,last, support(nz)
    real*8 :: fraction, total_weight
    character(32) :: label

    anchor=iz_inject_plane+1
    if(anchor>=nz)error stop 253
    raw=0d0
    raw(:,:,rf_n)=ni
    raw(:,:,rf_te)=te_in_FDFD
    valid=.false.
    extrapolated=0
    if(startup)then
        allocate(rf_pic_background(nr,nz,5),rf_pic_density_sum(nr,nz),rf_pic_te_sum(nr,nz))
        rf_pic_samples=0
        raw(:,:,rf_u)=vl_in_FDFD
        raw(:,:,rf_tpar)=till_uni
        raw(:,:,rf_tperp)=tipp_uni
        background=raw
        open(newunit=u,file=trim(outputDir)//'1rf_pic_refresh.dat',status='new')
        write(u,'(a)')'# time_s step solve level samples first_sample last_sample anchor_index '// &
            'valid_total valid_anchor rf_tail_moments flux_edge_nodes used n_m3 U_mps Tpar_eV Tperp_eV Te_eV residual'
        close(u)
        last_sample=0
    else
        last_sample=it
        if(i_switch_power_mode/=1)last_sample=it-1
        if(statistic_ready==1.and.rf_pic_samples>0)then
            raw(:,:,rf_n)=rf_pic_density_sum/dble(rf_pic_samples)
            raw(:,:,rf_u)=nu_depo(:,:,6)
            raw(:,:,rf_tpar:rf_tperp)=t_depo
            raw(:,:,rf_te)=rf_pic_te_sum/dble(rf_pic_samples)
        endif
        valid=plasma_active_mask.and.n_eff_depo>=closure_min_effective_particles.and.n_depo>=1d-10 &
            .and.all(ieee_is_finite(raw),dim=3).and.raw(:,:,rf_n)>0d0 &
            .and.raw(:,:,rf_tpar)>0d0.and.raw(:,:,rf_tperp)>0d0.and.raw(:,:,rf_te)>0d0
        valid(:,1:iz_inject_plane)=.false.
        anchors_ok=count(valid(:,anchor))>=2.and.any(valid(1:min(3,nr),anchor))
        if(statistic_ready/=1.or.rf_pic_samples/=steps_per_rf_period.or..not.anchors_ok)then
            write(*,'(a,i0,a,i0,a,i0,a,i0)')'RF/PIC: holding field at step ',it, &
                '; samples=',rf_pic_samples,', anchor support=',count(valid(:,anchor)),', level=',rf_pic_level
            means=0d0
            call log_refresh(0)
            return
        endif
        background=raw
        ! Fill only the RF U/T closure in underresolved bins using the nearest
        ! sampled z plane and linear interpolation between its accepted radii.
        ! At radial endpoints use the one-sided limit of the sampled interval.
        ! The window density and all underlying PIC samples stay independent.
        support=count(valid,dim=1)
        do zz=anchor,nz
            j=zz
            if(support(j)==0)then
                j=minloc(abs(z-z(zz)),dim=1,mask=support>0)
            endif
            first=findloc(valid(:,j),.true.,dim=1)
            last=findloc(valid(:,j),.true.,dim=1,back=.true.)
            left=first
            right=first
            do rr=1,nr_wall(zz)
                if(valid(rr,zz))cycle
                do while(right<last.and.right<rr)
                    left=right
                    k=findloc(valid(right+1:last,j),.true.,dim=1)
                    right=right+k
                enddo
                fraction=0d0
                if(left/=right)fraction=max(0d0,min(1d0,(r(rr)-r(left))/(r(right)-r(left))))
                background(rr,zz,rf_u:rf_tperp)=(1d0-fraction)*raw(left,j,rf_u:rf_tperp) &
                    +fraction*raw(right,j,rf_u:rf_tperp)
            enddo
        enddo
    endif

    if(any(.not.ieee_is_finite(raw(:,:,rf_n)).and.plasma_active_mask))error stop 253
    if(any(raw(:,:,rf_n)<0d0.and.plasma_active_mask))error stop 253
    call extend_pic_rf(background,anchor,extrapolated,mapped)
    if(.not.mapped)then
        write(*,*)'RF/PIC: undefined magnetic flux mapping at anchor plane ',anchor
        error stop 253
    endif
    if(extrapolated>0)write(*,'(a,i0,a)')'RF/PIC: ',extrapolated, &
        ' wall-side nodes beyond the anchor plasma use one-sided flux continuation.'
    rf_pic_background=background
    do zz=1,nz
        do rr=1,nr
            volume(rr,zz)=plasma_node_area(rr,zz)*dz
        enddo
    enddo
    volume(:,1)=0.5d0*volume(:,1)
    volume(:,nz)=0.5d0*volume(:,nz)
    weight=volume*background(:,:,rf_n)
    total_weight=sum(weight)
    if(total_weight<=0d0)error stop 253
    means(rf_n)=sum(weight)/sum(volume)
    do k=rf_u,rf_te
        means(k)=sum(weight*background(:,:,k))/total_weight
    enddo

    call record_pic_rf_interval
    requested_level=quanboPhysicsLevel
    effective_level=requested_level
    if(startup)effective_level=0
    label=rf_solve_file_label(m_start)
    write(*,'(a,i0,3(a,i0),a,es13.5)')'RF/PIC: starting solve ',maxwellcount+1, &
        ', step=',it,', level=',effective_level,', samples=',rf_pic_samples,', t[s]=',t
    flush(6)
    quanboPhysicsLevel=effective_level
    call solve_rf_field
    quanboPhysicsLevel=requested_level
    if(effective_level==3.and.rf_pic_level/=3)write(*,'(a,i0,a,es13.5)') &
        'RF/PIC: switched to Level 3 at solve ',maxwellcount,', t[s]=',t
    rf_pic_level=effective_level
    call log_refresh(1)
    open(newunit=u,file=trim(outputDir)//'rf_pic_background_m'//trim(label)//'.bin', &
        status='new',access='stream',form='unformatted')
    write(u)nr,nz,anchor,rf_pic_samples
    write(u)r,z,raw,background,n_eff_depo
    close(u)
contains
    subroutine log_refresh(used)
        integer,intent(in) :: used
        integer :: first_sample, tail_nodes
        first_sample=max(0,last_sample-rf_pic_samples+1)
        if(rf_pic_samples==0)first_sample=0
        tail_nodes=count(plasma_active_mask(:,anchor:nz).and..not.valid(:,anchor:nz))
        if(startup)tail_nodes=0
        open(newunit=u,file=trim(outputDir)//'1rf_pic_refresh.dat',status='old',position='append')
        write(u,'(es24.16e3,12(1x,i0),6(1x,es24.16e3))')t,it,maxwellcount,rf_pic_level,rf_pic_samples, &
            first_sample,last_sample,anchor,count(valid),count(valid(:,anchor)),tail_nodes,extrapolated,used, &
            means,fdfd_relative_residual_max
        close(u)
    end subroutine log_refresh
end subroutine refresh_pic_rf

subroutine extend_pic_rf(background,anchor,extrapolated,mapped)
    use the_whole_varibles, only: nr,nz,iz_inject_plane,nr_wall,r,b0_DC,rf_n,rf_u,rf_te
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8,intent(inout) :: background(nr,nz,5)
    integer,intent(in) :: anchor
    integer,intent(out) :: extrapolated
    logical,intent(out) :: mapped
    real*8 :: flux(nr,anchor), direction, f, fraction, ba, na, gradient
    integer :: rr,zz,upper,edge

    extrapolated=0
    mapped=.false.
    edge=nr_wall(anchor)
    if(edge<2)return
    direction=sign(1d0,b0_DC(1,anchor,3))
    flux(1,:)=0d0
    do rr=2,nr
        flux(rr,:)=flux(rr-1,:)+0.5d0*(r(rr)-r(rr-1))*direction* &
            (r(rr)*b0_DC(rr,1:anchor,3)+r(rr-1)*b0_DC(rr-1,1:anchor,3))
    enddo
    if(any(flux(2:edge,anchor)<=flux(1:edge-1,anchor)))return
    if(any(background(1:edge,anchor,rf_n)<=0d0))return
    gradient=log(background(edge,anchor,rf_n))-log(background(edge-1,anchor,rf_n))
    do zz=1,iz_inject_plane
        if(any(flux(2:nr_wall(zz),zz)<flux(1:nr_wall(zz)-1,zz)))return
        upper=2
        do rr=1,nr_wall(zz)
            f=flux(rr,zz)
            do while(upper<edge.and.f>flux(upper,anchor))
                upper=upper+1
            enddo
            fraction=(f-flux(upper-1,anchor))/(flux(upper,anchor)-flux(upper-1,anchor))
            if(fraction>1d0)then
                ! The wall may cut the mapped flux tube before the anchor.
                ! Continue the anchor-edge logarithmic density slope and the
                ! one-sided finite U/T limits. The geometric B map still applies.
                extrapolated=extrapolated+1
                na=background(edge,anchor,rf_n)*exp(min(0d0,gradient)*(fraction-1d0))
                ba=b0_DC(edge,anchor,4)
                background(rr,zz,rf_u:rf_te)=background(edge,anchor,rf_u:rf_te)
            else
                na=(1d0-fraction)*background(upper-1,anchor,rf_n)+fraction*background(upper,anchor,rf_n)
                ba=(1d0-fraction)*b0_DC(upper-1,anchor,4)+fraction*b0_DC(upper,anchor,4)
                background(rr,zz,rf_u:rf_te)=(1d0-fraction)*background(upper-1,anchor,rf_u:rf_te) &
                    +fraction*background(upper,anchor,rf_u:rf_te)
            endif
            if(ba<=0d0.or..not.ieee_is_finite(na).or.na<=0d0)return
            background(rr,zz,rf_n)=na*b0_DC(rr,zz,4)/ba
        enddo
    enddo
    mapped=.true.
end subroutine extend_pic_rf

subroutine record_pic_rf_interval
    use the_whole_varibles
    implicit none
    integer :: u
    if(rf_pic_interval_steps==0)return
    open(newunit=u,file=trim(outputDir)//'1rf_pic_applied.dat',status='unknown',position='append')
    if(maxwellcount==1)write(u,'(a)')'# solve level first_step last_step steps RF_J RF_W'
    write(u,'(5(i0,1x),2(es24.16e3,1x))')maxwellcount,rf_pic_level,rf_pic_work_first_step, &
        rf_pic_work_last_step,rf_pic_interval_steps,rf_pic_interval_work*n_macro*qe_abs, &
        rf_pic_interval_work*n_macro*qe_abs/(dt*dble(rf_pic_interval_steps))
    close(u)
    if(rec_pic_rf_spatial==1)call record_pic_rf_spatial
    rf_pic_interval_work=0d0
    rf_pic_interval_steps=0
end subroutine record_pic_rf_interval

subroutine record_pic_rf_spatial
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: u,rr,zz,mode_index,mode_count
    real*8 :: work(nr,nz),volume(nr,nz),width,grid_j,ledger_j,closure_j,duration,exterior_j,exterior_abs_j
    character(32) :: label

    if( .not.allocated(rf_pic_spatial_work))then
        error stop 'Spatial PIC RF work requires an allocated interval.'
    endif
    work=sum(rf_pic_spatial_work,dim=3)*(n_macro*qe_abs)
    grid_j=sum(work)
    ledger_j=rf_pic_interval_work*n_macro*qe_abs
    closure_j=grid_j-ledger_j
    duration=dt*dble(rf_pic_interval_steps)
    if(.not.ieee_is_finite(closure_j).or.abs(closure_j)>1d-10*max(sum(abs(work)),1d-30))then
        write(*,*) 'RF/PIC spatial work failed closure. Solve, binned J, ledger J:',maxwellcount,grid_j,ledger_j
        error stop 'Spatial PIC RF work does not close.'
    endif

    ! Match the compatible field-audit annular volumes, including the axial
    ! end factors. Keep any work attributed to an exterior node in that node.
    exterior_j=0d0
    exterior_abs_j=0d0
    do zz=1,nz
        width=dz
        if(zz==1.or.zz==nz)width=0.5d0*dz
        do rr=1,nr
            volume(rr,zz)=plasma_node_area(rr,zz)*width
            if(volume(rr,zz)>0d0)cycle
            volume(rr,zz)=pi*(min(r(nr),r(rr)+0.5d0*dr)**2-max(0d0,r(rr)-0.5d0*dr)**2)*width
            exterior_j=exterior_j+work(rr,zz)
            exterior_abs_j=exterior_abs_j+abs(work(rr,zz))
        enddo
    enddo
    if(m_start==m_end)then
        write(label,'(i0,a,i6.6)')m_start,'_solve',maxwellcount
        open(newunit=u,file=trim(outputDir)//'rf_pic_spatial_m'//trim(label)//'.bin', &
            status='new',access='stream',form='unformatted')
        write(u)1,nr,nz,m_start,maxwellcount,rf_pic_level,rf_pic_work_first_step,rf_pic_work_last_step,rf_pic_interval_steps
    else
        ! Version 2 is the total PIC work of the combined RF field, with mode IDs.
        mode_count=1+(m_end-m_start)/m_delta
        write(label,'(a,i6.6)')'total_solve',maxwellcount
        open(newunit=u,file=trim(outputDir)//'rf_pic_spatial_'//trim(label)//'.bin', &
            status='new',access='stream',form='unformatted')
        write(u)2,nr,nz,mode_count,maxwellcount,rf_pic_level,rf_pic_work_first_step,rf_pic_work_last_step,rf_pic_interval_steps
        write(u)(mode_index,mode_index=m_start,m_end,m_delta)
    endif
    write(u)duration,ledger_j,closure_j,exterior_j,exterior_abs_j
    write(u)r,z,volume,work
    close(u)
    write(*,'(a,i0,a,es13.5,a,es13.5,a,es13.5)')'RF/PIC spatial solve ',maxwellcount, &
        ': PIC grid W=',grid_j/duration,', grid minus ledger W=',closure_j/duration,', exterior W=',exterior_j/duration
    flush(6)
    rf_pic_spatial_work=0d0
end subroutine record_pic_rf_spatial

subroutine record_pic_energy_window(window,inject)
    use the_whole_varibles
    implicit none
    real*8,intent(in) :: window,inject
    real*8 :: storage, closure
    integer :: u
    storage=(Ek_total_current_joules-Ek_total_last_joules)/window
    closure=absorbed_power-particle_rf_power-particle_es_power-particle_collision_power-particle_numerical_power
    open(newunit=u,file=trim(outputDir)//'1rf_pic_energy.dat',status='unknown',position='append')
    if(it==power_window_steps)write(u,'(a)')'# end_s step window_s kinetic_J dK_dt_W injection_W '// &
        'loss_1_W loss_2_W loss_3_W loss_4_W RF_W ES_W collision_W numerical_W residual_W'
    write(u,'(es24.16e3,1x,i0,13(1x,es24.16e3))')t,it,window,Ek_total_current_joules,storage,inject/window, &
        power_loss_ave(1:4),particle_rf_power,particle_es_power,particle_collision_power,particle_numerical_power,closure
    close(u)
end subroutine record_pic_energy_window

! Fixed transverse phases: e1=(bz,0,-br), e2=e_phi.  Differentiating
! projected circular amplitudes includes magnetic-frame rotation.  The
! azimuthal spin connection is -bz/r in both helicities.
subroutine quanbo_sck_drive(node,n,cols,grad)
 use the_whole_varibles,only:nr,nz,r,dr,dz,m,b0_DC,rf_material_trace,rf_axisymmetric_cell_active,nr_wall,rf_higher_odd
 implicit none
 integer,intent(in)::node
 integer,intent(out)::n,cols(32)
 complex*16,intent(out)::grad(32,2)
 integer::rr,zz,k,lo,hi
 real*8::br,bz
 rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
 n=0;cols=0;grad=0d0
 if(rr<=1.or.rr>=nr.or.zz<=1.or.zz>=nz)return
 br=b0_DC(rr,zz,1)/b0_DC(rr,zz,4);bz=b0_DC(rr,zz,3)/b0_DC(rr,zz,4)
 call add(rr,zz,(-m-bz)/r(rr),(m-bz)/r(rr))
 lo=rr-1;hi=min(rr+1,nr_wall(zz))
 call add(lo,zz,-bz/((hi-lo)*dr),-bz/((hi-lo)*dr))
 call add(hi,zz,bz/((hi-lo)*dr),bz/((hi-lo)*dr))
 lo=zz;hi=zz
 if(rr<=nr_wall(zz-1))lo=zz-1
 if(rr<=nr_wall(zz+1))hi=zz+1
 if(hi>lo)then
  call add(rr,lo,br/((hi-lo)*dz),br/((hi-lo)*dz))
  call add(rr,hi,-br/((hi-lo)*dz),-br/((hi-lo)*dz))
 endif
contains
 subroutine add(ir,jz,dp,dm)
  integer,intent(in)::ir,jz
  real*8,intent(in)::dp,dm
  integer::comp,j,l,count,nt,raw(2),ec(2),p
  complex*16::weights(2),tw(2),v(2),factor
  real*8::ba
  ! For |m| > 1 both transverse traces and Ez vanish at the pole.
  if(ir==1.and.rf_higher_odd(m))return
  if(dp==0d0.and.dm==0d0)return
  ba=b0_DC(ir,jz,4)
  do comp=1,3
   call rf_material_trace(ir,jz,comp,count,raw,weights)
   select case(comp)
   case(1)
    if(ir==1.and.rf_axisymmetric_cell_active(m))cycle
    if(ir==nr_wall(jz).and.ir>1)then
     count=1;raw(1)=3*((ir-2)*nz+jz)-2;weights(1)=1d0
    endif
    v=b0_DC(ir,jz,3)/ba
   case(2)
    v=(/(0d0,1d0),(0d0,-1d0)/)
   case(3)
    v=-b0_DC(ir,jz,1)/ba
   end select
   do j=1,count
    call region9_device_trace(raw(j),nt,ec,tw)
    do l=1,nt
     factor=weights(j)*tw(l)/sqrt(2d0)
     if(abs(factor)*maxval(abs(v))==0d0)cycle
     do p=1,n
      if(cols(p)==ec(l))exit
     enddo
     if(p>n)then
      if(p>size(cols))error stop 'SCK drive support'
      n=p;cols(p)=ec(l)
     endif
     grad(p,:)=grad(p,:)+factor*v*(/dp,dm/)
    enddo
   enddo
  enddo
 end subroutine
end subroutine

! q_lambda = local * Gplus + sum(coeff * W), W driven by dr*Gplus.
! From the v_perp^4 Maxwellian moment and the Vlasov force weight
! 1-kU/omega+(A-1)k(v_parallel-U)/omega. J-pole residues sum to -1.
subroutine quanbo_sck_response(node,local,rho,n,cols,coeff)
 use the_whole_varibles,only:nr,nz,dr,om,qi,mi,b0_DC,c,quanbo_fit_state_count,quanbo_fit_residue
 use quanbo_regular_weak_state
 implicit none
 integer,intent(in)::node
 integer,intent(out)::n,cols(80)
 complex*16,intent(out)::coeff(80)
 real*8,intent(out)::local,rho
 real*8::eta,anis,c0,flow,vt,ratio,f
 complex*16::cold,pole_weight
 integer::j,ws,rr,zz,off,nb
 integer,external::quanbo_paper_w_state,quanbo_paper_state_unknown
 rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
 call quanbo_regular_material(node,eta,anis,c0,flow,vt,cold)
 ratio=qi*b0_DC(rr,zz,4)/(mi*om)
 f=.5d0*eta*anis*(vt/(c*ratio))**2
 local=-f*(anis-1d0);rho=f/(1d0+2d0*ratio)
 c0=anis+(1d0-anis)*2d0*ratio
 n=0
 do j=1,quanbo_fit_state_count
  ws=quanbo_paper_w_state(j+quanbo_fit_state_count)
  pole_weight=-f*quanbo_fit_residue(j)/dr
  n=n+1;cols(n)=quanbo_paper_state_unknown(ws,node);coeff(n)=pole_weight*c0
  do off=1,9
   if(abs(regular_h(off,node))==0d0.or.flow==0d0)cycle
   nb=node+((off-1)/3-1)*nz+mod(off-1,3)-1
   if(nb<=nz)cycle
   n=n+1;cols(n)=quanbo_paper_state_unknown(ws,nb)
   coeff(n)=-pole_weight*anis*flow/om*regular_h(off,node)/regular_mass(node)
  enddo
 enddo
end subroutine

subroutine quanbo_sck_capacity(total)
 use the_whole_varibles,only:nr,nz,quanbo_fit_state_count,quanbo_paper_helmholtz_count
 use quanbo_regular_weak_state
 implicit none
 integer*8,intent(inout)::total
 integer::node,n,cols(32),h,g,j,nh
 complex*16::grad(32,2)
 j=quanbo_fit_state_count;nh=quanbo_paper_helmholtz_count
 do node=1,nr*nz
  if(node<=nz.or..not.regular_free(node))then
   total=total+j*(1+nh)
  else
   call quanbo_sck_drive(node,n,cols,grad)
   h=count(abs(regular_h(:,node))>0d0);g=count(regular_g(:,node)/=0d0)
   total=total+n*n+j*(n*(1+h)+1+h+n+nh*(3+g))
  endif
 enddo
end subroutine

subroutine quanbo_assemble_sck
 use the_whole_varibles,only:nr,nz,qi,mi,om,b0_DC,dr,A_quanbo,rf_row_mass,quanbo_fit_pole, &
  quanbo_fit_state_count,quanbo_paper_helmholtz_count,quanbo_paper_alpha,quanbo_paper_beta
 use quanbo_regular_weak_state
 implicit none
 integer::node,rr,zz,j,l,n,ng,gc(32),wc(80),a,b,row,ws,ps,wr,pr,nb,off
 complex*16::grad(32,2),coeff(80),fac,entry,pole,cold
 real*8::local,rho,eta,anis,c0,flow,vt,beta,alpha
 integer,external::quanbo_paper_w_state,quanbo_paper_state_unknown
 do node=1,nr*nz
  rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
  if(rr==1.or..not.regular_free(node))then
   do j=1,quanbo_fit_state_count
    ws=quanbo_paper_w_state(j+quanbo_fit_state_count)
    do l=0,quanbo_paper_helmholtz_count
     row=quanbo_paper_state_unknown(ws+l,node)
     call setTriplet(row,row,(1d0,0d0),A_quanbo)
    enddo
   enddo
   cycle
  endif
  call quanbo_sck_drive(node,ng,gc,grad)
  call quanbo_sck_response(node,local,rho,n,wc,coeff)
  do a=1,ng
   row=gc(a);fac=regular_mass(node)/rf_row_mass(row)
   do b=1,ng
    entry=fac*(local*conjg(grad(a,1))*grad(b,1)+rho*conjg(grad(a,2))*grad(b,2))
    if(abs(entry)>0d0)call setTriplet(row,gc(b),entry,A_quanbo)
   enddo
   do b=1,n
    entry=fac*conjg(grad(a,1))*coeff(b)
    if(abs(entry)>0d0)call setTriplet(row,wc(b),entry,A_quanbo)
   enddo
  enddo
  call quanbo_regular_material(node,eta,anis,c0,flow,vt,cold)
  do j=1,quanbo_fit_state_count
   ws=quanbo_paper_w_state(j+quanbo_fit_state_count);wr=quanbo_paper_state_unknown(ws,node)
   pole=quanbo_fit_pole(j)
   entry=1d0-2d0*qi*b0_DC(rr,zz,4)/(mi*om)-pole*vt/om*sum(quanbo_paper_alpha)
   call setTriplet(wr,wr,entry,A_quanbo)
   do a=1,ng
    call setTriplet(wr,gc(a),-dr*grad(a,1),A_quanbo)
   enddo
   do off=1,9
    if(abs(regular_h(off,node))==0d0)cycle
    nb=node+((off-1)/3-1)*nz+mod(off-1,3)-1
    if(nb<=nz)cycle
    call setTriplet(wr,quanbo_paper_state_unknown(ws,nb),-flow/om*regular_h(off,node)/regular_mass(node),A_quanbo)
   enddo
   do l=1,quanbo_paper_helmholtz_count
    beta=quanbo_paper_beta(l);alpha=quanbo_paper_alpha(l)
    ps=ws+l;pr=quanbo_paper_state_unknown(ps,node)
    call setTriplet(wr,pr,pole*vt/om*alpha*beta**2,A_quanbo)
    call setTriplet(pr,pr,dcmplx(beta**2,0d0),A_quanbo)
    call setTriplet(pr,wr,(-1d0,0d0),A_quanbo)
    do off=1,9
     if(regular_g(off,node)==0d0)cycle
     nb=node+((off-1)/3-1)*nz+mod(off-1,3)-1
     if(nb<=nz)cycle
     call setTriplet(pr,quanbo_paper_state_unknown(ps,nb),dcmplx(regular_g(off,node)/regular_mass(node),0d0),A_quanbo)
    enddo
   enddo
  enddo
 enddo
end subroutine

subroutine quanbo_sck_diagnostics(solution)
 use the_whole_varibles,only:nr,nz,m,pi,om,mu0,rf_row_mass,rf_material_trace,rf_solve_file_label, &
  jp_m,nth,th,im,jp_record,jp_ac,power_depo_rthz,power_depo_species_m,power_depo_2D, &
  plasma_node_rz_weight,outputDir,i_now,quanbo_fit_kappa_max,quanboMaxOutOfBandEnergyFraction
 use quanbo_regular_weak_state
 implicit none
 complex*16,intent(in)::solution(*)
 complex*16,allocatable::drive(:,:),native_j(:,:),node_j(:,:,:)
 real*8,allocatable::work(:,:,:)
 complex*16::grad(32,2),coeff(80),flux(2),v,w(2),tw(2),phase
 integer::node,ng,n,gc(32),wc(80),a,row,s,k,rr,zz,t,u,comp,raw(2),ec(2),nt,l,j,off,nb
 real*8::local,rho,weight,p_node,p_adj(2),p_weak(2),den,energy,bound,pm
 character*32::mt
 allocate(drive(nr*nz,2),native_j(3*nr*nz,2),node_j(nr,nz,3),work(nr,nz,2))
 drive=0d0;native_j=0d0;node_j=0d0;work=0d0;p_adj=0d0;p_weak=0d0
 do node=nz+1,nr*nz
  if(.not.regular_free(node))cycle
  rr=(node-1)/nz+1;zz=mod(node-1,nz)+1
  call quanbo_sck_drive(node,ng,gc,grad)
  call quanbo_sck_response(node,local,rho,n,wc,coeff)
  do a=1,ng
   drive(node,:)=drive(node,:)+grad(a,:)*solution(gc(a))
  enddo
  flux=(/local,rho/)*drive(node,:)
  do a=1,n
   flux(1)=flux(1)+coeff(a)*solution(wc(a))
  enddo
  weight=regular_mass(node);pm=plasma_node_rz_weight(rr,zz)
  do s=1,2
   work(rr,zz,s)=-pi*weight*aimag(conjg(drive(node,s))*flux(s))/(om*mu0)
   p_weak(s)=p_weak(s)+work(rr,zz,s)
   do a=1,ng
    row=gc(a);comp=mod(row-1,3)+1
    v=(0d0,1d0)*weight*conjg(grad(a,s))*flux(s)/(om*mu0)
    native_j(row,s)=native_j(row,s)+v/rf_row_mass(row)
    p_node=pi*real(conjg(solution(row))*v,8)/pm
    power_depo_rthz(rr,zz,comp)=power_depo_rthz(rr,zz,comp)+p_node
   enddo
  enddo
  power_depo_species_m(rr,zz,1,m)=power_depo_species_m(rr,zz,1,m)+sum(work(rr,zz,:))/pm
 enddo
 do row=1,3*nr*nz
  p_adj=p_adj+pi*rf_row_mass(row)*real(conjg(solution(row))*native_j(row,:),8)
 enddo
 do rr=1,nr
  do zz=1,nz
   node=(rr-1)*nz+zz
   if(plasma_node_rz_weight(rr,zz)<=0d0)cycle
   do comp=1,3
    call rf_material_trace(rr,zz,comp,n,raw,w)
    do k=1,n
     call region9_device_trace(raw(k),nt,ec,tw)
     do l=1,nt
      node_j(rr,zz,comp)=node_j(rr,zz,comp)+w(k)*tw(l)*sum(native_j(ec(l),:))
     enddo
    enddo
   enddo
   regular_warm_density(rr,zz)=regular_warm_density(rr,zz)+sum(work(rr,zz,:))/plasma_node_rz_weight(rr,zz)
  enddo
 enddo
 regular_delta_current=regular_delta_current+node_j
 jp_m=jp_m+node_j
 do t=1,nth
  phase=exp(im*th(t));jp_record(:,t,:,:)=jp_record(:,t,:,:)+phase*node_j
  jp_ac(:,t,:,:)=jp_ac(:,t,:,:)+phase*node_j
 enddo
 power_depo_2D=sum(power_depo_rthz,dim=3)
 den=sum(regular_mass*abs(drive(:,1))**2);energy=0d0
 do node=nz+1,nr*nz
  if(.not.regular_free(node))cycle
  do off=1,9
   if(regular_g(off,node)==0d0)cycle
   nb=node+((off-1)/3-1)*nz+mod(off-1,3)-1
   energy=energy+regular_g(off,node)*real(conjg(drive(node,1))*drive(nb,1),8)
  enddo
 enddo
 energy=max(0d0,energy)/max(tiny(1d0),den);bound=min(1d0,energy/quanbo_fit_kappa_max**2)
 write(*,'(a,i0)')'SCK azimuthal mode m=',m
 write(*,'(a,2es18.9)')'SCK drive k_parallel rms and upper-band energy bound=',sqrt(energy),bound
 write(*,'(a,2es18.9)')'SCK resonant and counter-rotating weak work [W]=',p_weak*i_now**2
 write(*,'(a,2es18.9)')'SCK native current work minus weak work [W]=',(p_adj-p_weak)*i_now**2
 if(bound>quanboMaxOutOfBandEnergyFraction)error stop 'SCK upper fitted-band gate'
 mt=rf_solve_file_label(m)
 open(newunit=u,file=trim(outputDir)//'ion_sck_m'//trim(mt)//'.bin',status='new',access='stream',form='unformatted')
 write(u)nr,nz,m,i_now,drive,work,native_j,p_weak,p_adj
 close(u)
end subroutine


! Field preconditioner only. Freeze the same ion SCK symbol at the two
! signed antenna wave numbers used by the n=1 field preconditioner.
subroutine quanbo_sck_add_field_preconditioner
 use the_whole_varibles,only:nr,nz,qi,mi,om,c,b0_DC,rf_row_mass,A_helicon,k_constant, &
  quanbo_fit_state_count,quanbo_fit_pole,quanbo_fit_residue,quanbo_fit_kappa_min,quanbo_fit_kappa_max, &
  quanbo_paper_alpha,quanbo_paper_beta
 use quanbo_regular_weak_state,only:regular_mass,regular_free
 implicit none
 integer :: node,rr,zz,j,a,b,sgn,n,cols(32),revised_capacity
 integer*8 :: required
 real*8 :: kabs,habs,n0,detuning,ratio,eta,anis,c1,flow,vt,scale,rho,weight
 complex*16 :: grad(32,2),lambda,resolvent,cold,value
 required=int(A_helicon%nzmax,8)
 do node=nz+1,nr*nz
    if(.not.regular_free(node))cycle
    call quanbo_sck_drive(node,n,cols,grad)
    required=required+int(n,8)*n
 enddo
 if(required>=huge(revised_capacity))error stop 'SCK field preconditioner exceeds LP64'
 revised_capacity=int(required)+1
 if(size(A_helicon%col)<revised_capacity)then
    if(A_helicon%nzmax<size(A_helicon%col))A_helicon%col(A_helicon%nzmax+1)=0
    call reallocate(A_helicon,revised_capacity)
 endif
 kabs=max(quanbo_fit_kappa_min,min(quanbo_fit_kappa_max,abs(k_constant)))
 habs=sum(quanbo_paper_alpha*kabs**2/(kabs**2+quanbo_paper_beta**2))
 do node=nz+1,nr*nz
    if(.not.regular_free(node))cycle
    rr=(node-1)/nz+1
    zz=mod(node-1,nz)+1
    ratio=qi*b0_DC(rr,zz,4)/(mi*om)
    call quanbo_regular_material(node,eta,anis,c1,flow,vt,cold)
    scale=.5d0*eta*anis*(vt/(c*ratio))**2
    rho=scale/(1d0+2d0*ratio)
    lambda=-scale*(anis-1d0)
    do sgn=-1,1,2
       n0=1d0-sgn*kabs*flow/om
       detuning=n0-2d0*ratio
       resolvent=0d0
       do j=1,quanbo_fit_state_count
          resolvent=resolvent+quanbo_fit_residue(j)/(detuning-quanbo_fit_pole(j)*vt*habs/om)
       enddo
       lambda=lambda-.5d0*scale*(n0+(anis-1d0)*detuning)*resolvent
    enddo
    call quanbo_sck_drive(node,n,cols,grad)
    do a=1,n
       weight=regular_mass(node)/rf_row_mass(cols(a))
       do b=1,n
          value=weight*(conjg(grad(a,1))*lambda*grad(b,1)+conjg(grad(a,2))*rho*grad(b,2))
          if(abs(value)>0d0)call setTriplet(cols(a),cols(b),value,A_helicon)
       enddo
    enddo
 enddo
 write(*,'(a,es14.6)')'Field preconditioner includes local ion SCK symbol at +/- k [1/m]: ',kabs
end subroutine
