subroutine display_main
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    USE the_whole_varibles
    implicit none
    integer,parameter::n6=6
    character(len=*),parameter::esc=achar(27)
    logical,save::first_log_display=.true.
    real*8::r_max(1:n6),tau_eq(1:nr,1:nz),nu_0,veq,loss_power
    real*8::eta_hours,absorbed_loading,deposited_loading
    real*8::ek_i_display,ek_e_display,ti_display,te_display
    call find_func_cputime_1_of_2  !-------------------1/2

    loss_power=power_loss_ave(3)
    !every 10 s display
    call end_ftime
    run_time_1=time_run*60.  !s
    if( (run_time_1-run_time_0)>10  .and. (iswitch_display/=0))then
        run_time_0=run_time_1

        !if((mod(t,t_show)<dt .or. it==1) .and. (iswitch_display/=0))then

        ek_i_display=0.0d0
        do ip=1,n_active
            ek_i_display=ek_i_display+particle_weight_ratio(ip)*mass_q_i_05*sum(v(ip,1:3)**2) !eV
        enddo
        ek_e_display=mass_q_e_05*sum(v_e(1:n_active,1:3)**2) !eV
        if(n_active>0)then
            ek_i_display=ek_i_display/max(sum(particle_weight_ratio(1:n_active)),tiny(1.0d0))
            ek_e_display=ek_e_display/real(n_active,8)
        else
            ek_i_display=0.0d0
            ek_e_display=0.0d0
        endif
        ti_display=ek_i_display/1.5d0
        te_display=ek_e_display/1.5d0

        tau_eq=ieee_value(0.0,ieee_quiet_nan)
        do ir=1,nr
            do iz=1,nz
                if(i_plasma_region(ir,iz)>0.5)then
                    nu_0=ni(ir,iz)*coeff_Te_1/(qe_abs*te_mhd(ir,iz))**1.5;
                    veq=nu_0*coeff_Te_3*(1+coeff_Te_2*Ek_ion_2D(ir,iz)/te_mhd(ir,iz))**(-1.5);
                    tau_eq(ir,iz)=1/veq
                endif
            enddo
        enddo

        tp1=t/td;

        if(iswitch_log == 0) then
                    
            write(*,*)'------------------------------------------------------------------------'
            write(*, "('--------- The start time is ', i4,'.',i2,'.',i2,' ',i2.2,':',i2.2,'-------')") date_time(1:3,1),date_time(5:6,1)
            write(*, "('--------- The time now is  ', i4,'.',i2,'.',i2,' ',i2.2,':',i2.2,'-------')") date_time(1:3,2),date_time(5:6,2)
            write(*, "('--- The calculation time is ', f8.2,'  min (',f8.2,' , hour)----')") time_run,time_run/60.
            write(*, "(' Program is running at', f12.2,3x,'%   (estimating',f12.2,' hours left )')") tp1*100, time_run/60./tp1*(1-tp1)
            write(*, "(' total records, already records', 3i5)") n_pic,ifig-1
            write(*,*)
            write(*, "(' t=', f7.1,'  trf   (',es9.2,' s)')") t/trf,t
            write(*, "(' nr, nz=', 2i5)") nr,nz
            if(iswitch_antenna_type==0) write(*,"('antenna type (',i2, ' ) : single loop ')")iswitch_antenna_type
            if(iswitch_antenna_type==-1)write(*,"('antenna type : left helical   (',i3, ' )')")iswitch_antenna_type
            if(iswitch_antenna_type==1) write(*,"('antenna type : right helical   (',i3, ' )')")iswitch_antenna_type
            if(iswitch_antenna_type==2) write(*,"('antenna type : half loop  (',i3, ' )')")iswitch_antenna_type
            if(iswitch_antenna_type==3) write(*,"('antenna type : Nagoya type-III  (',i3, ' )')")iswitch_antenna_type
            if(iswitch_antenna_type==4)write(*,'(a)') 'antenna type : single-strip right helical quarter turn (4)'
            if(iswitch_antenna_type==12)write(*,'(a)') 'antenna type : dual-strip right helical quarter turn (12)'
            if(iswitch_antenna_type==11)write(*,"('antenna type : dual-strip right helical  (',i3, ' )')")iswitch_antenna_type
            write(*, "('azimuthal mode m: [ ',i3,', ',i3,' ]')") m_start,m_end
            !write(*, "('mass_number=', f7.1,', f=',f7.2,' MHz')") mass_number ,frequency/1e6
            write(*, "('center B0 =', f7.0,', B_resonance=',f7.1,' G')") 1e4*bz_max, 1e4*B_resonance
            write(*, "('RF: ,f=',f7.2,' MHz')")frequency/1e6
            write(*, "('irf, resistance = ',f7.1,' A, ',es10.2,' ohm')")i_now,resistance
            if(iswitch_RF2 ==  1)then
                write(*,*)'The RF2 antenna is on:'
                write(*, "('RF2: ,f=',f7.2,' MHz')")frequency2/1e6
                write(*, "('irf, resistance = ',f7.1,' A, ',es10.2,' ohm')")irf2_set,resistance
            endif
            write(*, "('total power, power_loss, power_Joule= ', 3es10.2,' kW')") &
                &       (loss_power+power_Joule)/1e3,loss_power/1e3,power_Joule/1e3
            !统计能量吸收效率
            write(*, "('total absorbed power =', es10.2,' kW')") absorbed_power/1e3
            write(*, "('plasma absorped power efficiency =', f7.1,' %')") 100*absorbed_power/(absorbed_power+power_Joule+1e-10)

            write(*,*)
            write(*, "('triple product(n*T_i*Tau_E) =', es10.2,' m^-3*keV*s')")rec_t(40)
            write(*, "('Tau_E =', es10.2,' s,  ','Tau_p =', es10.2,' s')") tau_E_ave,tau_p_ave
            write(*,*) '   trf,     dt,    dt_mcc,  t_power_on, td'
            write(*, "(5es9.1, ' s')")   trf,   dt,   minval(dt_mcc),   t_power_on,   td
            write(*,*) '  i-i,     e-e,     i-e,     e-i   dt_mcc'
            write(*, "(4es9.1, ' s')")   dt_mcc
            write(*,*) 'tau_ii,   tau_ee,  tau_ie,   tau_ei, tau_eq (e-i thermal equilibrium time)'
            write(*, "(5es9.1,'  ~',es9.1, ' s')")tau_ii,tau_ee,tau_ie,tau_ei,minval(tau_eq),maxval(tau_eq)
            write(*, "('ln_A =', f10.2)") ln_A
            write(*,*)

            write(*, "('T_i =', es10.2,' eV,  ','T_e =', es10.2,' eV')") ti_display,te_display
            write(*, "('<Ek_ion> =', es10.2,' eV,  ','<Ek_ele> =', es10.2,' eV')") &
                ek_i_display,ek_e_display
            write(*, "('max te_in_FDFD =', es10.2,' eV,  ','min T_e =', es10.2,' eV')") maxval(te_mhd),minval(te_mhd)
            write(*, "('average kinetic energy of emitted ions =', es10.2,' eV')") Ek_loss_ave(4)
            !write(*, "('propulsive efficiency =', f7.1,' %')") 100*(power_loss_ave(2)+power_loss_ave(4))/(sum(power_loss_ave(1:4))+1e-10)
            write(*,*)

            write(*, "(' n_active=',i7,', n_capacity=',i7,', deltaN=',i7,', n_macro=',es10.2)") &
                & n_active,n_capacity,deltaN,n_macro
            write(*, "(' ni_max=',es9.2,', ni_min=',es9.2,'  m-3')")maxval(density_2D)*n_macro,minval(density_2D)*n_macro
            write(*, "(' inject, loss number', 2i5)") num_inject,N_lost_particles
            !write(*, "('function of mcc  has been called  =', f10.1,' times')")run_mcc_times
            write(*, "('function of FDFD has been called  =', f10.1,' times')")real(maxwellcount)
            write(*, "('dt/dTe  =', i8)")nrun
            write(*,*)

            tp1=sum(func_time(1:9))/100.;
            !write(*, "('cputime of fuction 1 (particles_inject)      =', f7.2,' %')")func_time(1)/tp1
            write(*, "('cputime of fuction 2 (escape_and_inject and inject)  =', f7.2,' %')")func_time(2)/tp1
            write(*, "('cputime of fuction 3 (mover->density_and_Es)         =', f7.2,' %')")func_time(3)/tp1
            write(*, "('cputime of fuction 4 (mover->push_RK4)               =', f7.2,' %')")func_time(4)/tp1
            if(iswitch_mcc==1)then
                write(*, "('cputime of fuction 5 (mcc)                           =', f7.2,' %')")func_time(5)/tp1
            else
                write(*, "('cputime of fuction 5 (mcc off)                       =', f7.2,' %')")func_time(5)/tp1
            endif
            write(*, "('cputime of fuction 6 (record_profiles)               =', f7.2,' %')")func_time(6)/tp1
            write(*, "('cputime of fuction 7 (display)                       =', f7.2,' %')")func_time(7)/tp1
            if(i_switch_MHD_Te==1)then
                write(*, "('cputime of fuction 8 (MHD on)                       =', f7.2,' %')")func_time(8)/tp1
            else
                write(*, "('cputime of fuction 8 (MHD off)                   =', f7.2,' %')")func_time(8)/tp1
            endif
            write(*, "('cputime of fuction 9 (FDFD)                          =', f7.2,' %')")func_time(9)/tp1
            write(*,*)
            write(*,*)
            write(*,*)
            write(*,*)
        
        else if (iswitch_log == 1) then
            if(tp1>1.0d-12)then
                eta_hours=time_run/60.0d0/tp1*(1.0d0-tp1)
            else
                eta_hours=0.0d0
            endif
            if(eta_hours<0.0d0)eta_hours=0.0d0
            if(eta_hours>9999.0d0)eta_hours=9999.0d0   ! 固定宽度，防止早期巨大ETA溢出成***
            absorbed_loading=0.0d0
            deposited_loading=0.0d0
            if(i_now**2>1.0d-30)then
                absorbed_loading=2.0d0*particle_rf_power/(i_now**2)*1.0d3
            endif
            if(fdfd_current_peak**2>1.0d-30) &
                deposited_loading=2.0d0*sum(ptotal_species_applied)/(fdfd_current_peak**2)*1.0d3

            if (.not. first_log_display) then
                write(*,'(a)',advance='no') esc//'[21A'
            endif

            ! 所有行固定宽度，每行恰好 72 列(=分隔线宽)，单位占最后5列(首列空格)
            write(*, "(a,'-VASIMR/ICRH/SIMULATION-------------------------------------------------')") esc//'[2K'
            write(*, "(a,1x,f6.2,'%  ETA ',f7.1,' h',40x,'REC ',i2.2,'/',i2.2)") &
                esc//'[2K', tp1*100.0d0, eta_hours, max(ifig-1,0), n_pic
            write(*, "(a)") esc//'[2K'
            write(*, "(a,'-PARAMETER--------------------------------------------------------VALUE-')") esc//'[2K'
            if(abs(absorbed_loading)<9999.995d0 .and. abs(deposited_loading)<9999.995d0)then
                write(*, "(a,' P/ABS, P/DEP',38x,f7.2,', ',f7.2,' mOhm')") &
                    esc//'[2K', absorbed_loading, deposited_loading
            else
                ! A deliberately pathological boundary regression can exceed
                ! the compact fixed-point field.  Scientific fallback keeps
                ! diagnostics alive instead of raising a formatted-I/O error.
                write(*, "(a,' P/ABS, P/DEP',32x,es10.2,', ',es10.2,' mOhm')") &
                    esc//'[2K', absorbed_loading, deposited_loading
            endif
            write(*, "(a,' T/ICR, T/ALL',38x,f7.3,', ',f7.2,' mN  ')") &
                esc//'[2K', thrust_source*1.0d3, thrust_total*1.0d3
            write(*, "(a,' ISP/G, ISP/P',38x,f7.1,', ',f7.1,' s   ')") &
                esc//'[2K', ISP_global, ISP_plume
            write(*, "(a,' N/ACT',53x,i8,' -   ')") esc//'[2K', n_active
            write(*, "(a,' IRF/N, IRF/T',38x,f7.1,', ',f7.1,' A   ')") &
                esc//'[2K', fdfd_current_peak, power_control_requested_current
            write(*, "(a,' W/LOS, R/LOS',38x,f7.2,', ',f7.2,' %   ')") &
                esc//'[2K', wall_loss_percent, pre_expansion_wall_fraction_percent
            write(*, "(a,' CV,    S',46x,i3,'%, ',f6.2,' %   ')") &
                esc//'[2K', nint(loading_cv_percent), loading_s_percent
            write(*, "(a,' CV3,  S3',46x,i3,'%, ',f6.2,' %   ')") &
                esc//'[2K', nint(loading_cv3_percent), loading_s3_percent
            write(*, "(a)") esc//'[2K'
            write(*, "(a,'-HISTORY--------OLD-------------------------------------------------NOW-')") esc//'[2K'
            call display_history_line(' CV [LONG]    ',loading_cv_history,loading_stability_count)
            call display_history_line(' S  [LONG]    ',loading_s_history,loading_stability_count)
            call display_history_line(' CV3[CONVERGE]',loading_cv3_history,loading_stability_count)
            call display_history_line(' S3           ',loading_s3_history,loading_stability_count)
            write(*, "(a)") esc//'[2K'
            write(*, "(a,'-MESSAGE----------------------------------------------------------------')") esc//'[2K'
            if(simulation_converged==1 .and. convergence_prompt_done==0)then
                write(*, "(a,' [!] SIMULATION CONVERGED')") esc//'[2K'
                write(*, "(a,'  -[1] TO STOP PROGRAM, TYPE',35x,'exit -   ')") esc//'[2K'
                write(*, "(a,'  -[2] TO KEEP RUNNING, TYPE',35x,'keep -   ')") esc//'[2K'
                write(*, "(a,'  -[3] AUTO EXIT COUNTDOWN',36x,i5,' s   ')") esc//'[2K', 120
            else
                write(*, "(a,' [ ] SIMULATION RUNNING')") esc//'[2K'
                write(*, "(a)") esc//'[2K'
                write(*, "(a)") esc//'[2K'
                write(*, "(a)") esc//'[2K'
            endif

            first_log_display=.false.
            
        end if

    endif
    call find_func_cputime_2_of_2(func_time(7))  !-----2/2
end subroutine display_main

subroutine display_history_line(label,history,n_hist)
    USE the_whole_varibles
    implicit none
    character(len=*),parameter::esc=achar(27)
    character(len=*),intent(in)::label
    real*8,intent(in)::history(1:20)
    integer*4,intent(in)::n_hist
    integer*4::i_hist,i_start

    write(*,'(a)',advance='no') esc//'[2K'
    write(*,'(a)',advance='no') label
    i_start=max(1,n_hist-13)
    do i_hist=i_start,n_hist
        write(*,'(1x,i3)',advance='no') nint(history(i_hist))
    enddo
    write(*,*)
end subroutine display_history_line

subroutine handle_convergence_prompt
    use hypic_platform, only: posix_host
    USE the_whole_varibles
    implicit none
    integer :: ierror_resp, ios
    character(len=256) :: response_file
    character(len=64) :: response
    character(len=2000) :: cmd

    if(posix_host)then
        ! Batch jobs follow the unattended timeout action immediately.
        convergence_prompt_done=1
        convergence_exit_requested=1
        return
    endif
    response_file=trim(outputDir)//trim('1convergence_response.tmp')
    cmd='powershell -NoProfile -Command "' // &
        '$p=''' // trim(response_file) // '''; ' // &
        '$deadline=(Get-Date).AddSeconds(120); $s=''''; ' // &
        'while((Get-Date) -lt $deadline){ ' // &
        'if([Console]::KeyAvailable){ $k=[Console]::ReadKey($true); ' // &
        'if($k.Key -eq ''Enter''){ break }; $s += $k.KeyChar; [Console]::Write($k.KeyChar) }; ' // &
        'Start-Sleep -Milliseconds 100 }; ' // &
        'if($s -eq ''''){ $s=''timeout'' }; Set-Content -Path $p -Value $s -Encoding ASCII"'

    call execute_command_line(trim(cmd), exitstat=ierror_resp)

    response='timeout'
    open(unit=91,file=trim(response_file),status='old',action='read',iostat=ios)
    if(ios==0)then
        read(91,'(a)',iostat=ios)response
        close(91)
    endif
    call lowercase_inplace(response)
    response=adjustl(response)

    convergence_prompt_done=1
    if(index(response,'keep')==1)then
        convergence_exit_requested=0
    else
        convergence_exit_requested=1
    endif
end subroutine handle_convergence_prompt


subroutine record_run_status
    USE the_whole_varibles
    implicit none
    integer :: ios_status
    character(len=32) :: completion_reason

    completion_reason='stopped'
    if(it>=total_run_steps)then
        completion_reason='max_steps'
    else if(simulation_converged==1 .and. convergence_exit_requested==1)then
        completion_reason='converged'
    endif

    ! This file is written only on the normal program epilogue.  Its absence
    ! distinguishes an interrupted/crashed run from a clean early convergence.
    open(unit=92,file=trim(outputDir)//trim('1run_status.dat'), &
        status='replace',action='write',iostat=ios_status)
    if(ios_status/=0)return
    write(92,'(a)') 'status clean_complete'
    write(92,'(a,1x,a)') 'reason',trim(completion_reason)
    write(92,'(a,1x,i0)') 'final_it',it
    write(92,'(a,1x,i0)') 'total_run_steps',total_run_steps
    write(92,'(a,1x,i0)') 'simulation_converged',simulation_converged
    close(92)
end subroutine record_run_status


subroutine lowercase_inplace(text)
    implicit none
    character(len=*),intent(inout)::text
    integer :: i_char,code_char

    do i_char=1,len_trim(text)
        code_char=iachar(text(i_char:i_char))
        if(code_char>=iachar('A') .and. code_char<=iachar('Z'))then
            text(i_char:i_char)=achar(code_char+32)
        endif
    enddo
end subroutine lowercase_inplace


subroutine record_loading_history(event_type)
    USE the_whole_varibles
    implicit none
    integer*4 :: event_type
    integer*4 :: ip_rec
    integer*4 :: ierror_log
    real*8 :: absorbed_loading, deposited_loading, Ek_per_active_particle_joules
    real*8 :: Ek_i_total, Ek_e_total

    Ek_i_total=0.0d0
    do ip_rec=1,n_active
        Ek_i_total=Ek_i_total+particle_weight_ratio(ip_rec)*mass_q_i_05*sum(v(ip_rec,1:3)**2)
    enddo
    Ek_e_total=mass_q_e_05*sum(v_e(1:n_active,1:3)**2)
    Ek_total_current_joules=Ek_i_total*n_macro*qe_abs
    ! Keep total kinetic energy in the history file for inventory and energy
    ! accounting, but use energy per active particle for stability so open-system
    ! particle accumulation is not mistaken for a thermal-energy drift.
    Ek_per_active_particle_joules=Ek_total_current_joules/ &
        max(n_macro*sum(particle_weight_ratio(1:n_active)),n_macro)

    absorbed_loading=0.0d0
    deposited_loading=0.0d0
    if(i_now**2>1.0d-30)then
        absorbed_loading=2.0d0*particle_rf_power/(i_now**2)*1.0d3
    endif
    if(fdfd_current_peak**2>1.0d-30) &
        deposited_loading=2.0d0*sum(ptotal_species_applied)/(fdfd_current_peak**2)*1.0d3
    ! Maxwell/FDFD refreshes can occur between particle power windows.  They are
    ! useful log events, but must not be mixed into the particle convergence CV.
    if(event_type==1)then
        call update_loading_stability(absorbed_loading,deposited_loading,Ek_per_active_particle_joules)
    endif

    ! Convergence is a runtime-control feature.  Keep updating it even when the
    ! optional history file is disabled; iswitch_log gates only the file write.
    if(iswitch_log/=1)return

300 format(i4,1x,e14.7,1x,i12,3(1x,e14.7))
    open(unit=44,file=trim(outputDir)//trim('1loading_history.dat'), &
        status='unknown',position='append',iostat=ierror_log)
    if(ierror_log/=0)return
    write(44,300)event_type,t,it,absorbed_loading,deposited_loading,Ek_total_current_joules
    close(44)
end subroutine record_loading_history


subroutine record_antenna_source_history
    use the_whole_varibles
    implicit none
    integer :: source_unit, source_ios, m_source
    integer(kind=8) :: source_size
    logical :: source_exists
    character(len=512) :: source_path
    real*8 :: applied_norm

    if(iswitch_log/=1)return
    source_path=trim(outputDir)//'1antenna_source_history.dat'
    source_size=0_8
    inquire(file=trim(source_path),exist=source_exists,size=source_size)
    open(newunit=source_unit,file=trim(source_path),status='unknown', &
        position='append',action='write',iostat=source_ios)
    if(source_ios/=0)return
    if(.not.source_exists .or. source_size==0_8)then
        write(source_unit,'(a)') '# One row per solved azimuthal Fourier mode and FDFD refresh.'
        write(source_unit,'(a)') '# unit_source_L2 = 2*pi*integral(|J_m|^2*r dr dz), using the r-z trapezoidal rule.'
        write(source_unit,'(a)') '# J_m is the complex antenna-current-density coefficient at 1 A peak current.'
        write(source_unit,'(a)') '# unit and component norms: A^2/m at 1 A peak; applied norm: A^2/m.'
        write(source_unit,'(a)') '# Parseval: summing retained modal norms gives the theta-integrated source L2 norm.'
        write(source_unit,'(a)') '# t_s periods maxwellcount m unit_source_L2_A2_per_m_at_1A ' // &
            'unit_Jr_L2 unit_Jtheta_L2 unit_Jz_L2 fdfd_peak_current_A applied_source_L2_A2_per_m'
    endif
    do m_source=m_start,m_end,m_delta
        applied_norm=antenna_source_norm_m(1,m_source)*fdfd_current_peak**2
        write(source_unit,'(2(es24.16e3,1x),2(i12,1x),6(es24.16e3,1x))') &
            t,t/trf,maxwellcount,m_source,antenna_source_norm_m(1,m_source), &
            antenna_source_norm_m(2,m_source),antenna_source_norm_m(3,m_source), &
            antenna_source_norm_m(4,m_source),fdfd_current_peak,applied_norm
    enddo
    close(source_unit)
end subroutine record_antenna_source_history


subroutine update_loading_stability(absorbed_loading,deposited_loading,ek_total)
    USE the_whole_varibles
    USE, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: n_hist,i_comp,i_hist
    real*8,intent(in) :: absorbed_loading,deposited_loading,ek_total
    real*8 :: values(1:4),mean_x,std_x,cv_x,s_x
    real*8 :: sum_i,sum_i2,sum_x,sum_ix,denom,a_fit,scale_x,mean_floor,variance_x
    logical :: window_valid,short_window_valid
    real*8,parameter :: invalid_stability_percent=99.0d0
    real*8,parameter :: relative_mean_floor=1.0d-12
    ! Loading components are in mOhm; energy is J per active macro-particle;
    ! the fourth component is the active macro-particle inventory.
    ! These floors reject numerical zero while staying many orders below the
    ! physical values in the production cases.
    real*8,parameter :: absolute_mean_floor(1:4)= &
        (/1.0d-12,1.0d-12,1.0d-30,1.0d0/)

    values(1)=absorbed_loading
    values(2)=deposited_loading
    values(3)=ek_total
    values(4)=real(n_active,8)
    if(.not. all(ieee_is_finite(values)))then
        error stop 'nonfinite input in update_loading_stability'
    endif

    ! An RF-off power window is not a zero-loading sample.  Reset the complete
    ! rolling state so the first powered window starts with a clean history.
    if(iswitch_rf_solver/=1 .or. state_power_on_off<=0.5d0)then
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
        return
    endif

    if(loading_stability_count<20)then
        loading_stability_count=loading_stability_count+1
    else
        loading_stability_data(:,1:19)=loading_stability_data(:,2:20)
        loading_cv_history(1:19)=loading_cv_history(2:20)
        loading_s_history(1:19)=loading_s_history(2:20)
        loading_cv3_history(1:19)=loading_cv3_history(2:20)
        loading_s3_history(1:19)=loading_s3_history(2:20)
    endif
    loading_stability_data(:,loading_stability_count)=values

    n_hist=loading_stability_count
    loading_cv_percent=0.0d0
    loading_s_percent=0.0d0
    if(n_hist<2)then
        if(any(values<=max(absolute_mean_floor, &
            relative_mean_floor*abs(values))))then
            loading_cv_percent=invalid_stability_percent
            loading_s_percent=invalid_stability_percent
        endif
        loading_cv_history(n_hist)=loading_cv_percent
        loading_s_history(n_hist)=loading_s_percent
        loading_cv3_percent=loading_cv_percent
        loading_s3_percent=loading_s_percent
        loading_cv3_history(n_hist)=loading_cv3_percent
        loading_s3_history(n_hist)=loading_s3_percent
        convergence_start_t=-1.0d0
        return
    endif
    if(.not. all(ieee_is_finite(loading_stability_data(:,1:n_hist))))then
        error stop 'nonfinite loading stability history'
    endif

    sum_i=0.0d0
    sum_i2=0.0d0
    do i_hist=1,n_hist
        sum_i=sum_i+real(i_hist,8)
        sum_i2=sum_i2+real(i_hist*i_hist,8)
    enddo
    denom=real(n_hist,8)*sum_i2-sum_i*sum_i
    if(.not. ieee_is_finite(denom) .or. denom<=0.0d0)then
        error stop 'invalid loading stability regression denominator'
    endif

    window_valid=.true.
    do i_comp=1,size(values)
        scale_x=maxval(abs(loading_stability_data(i_comp,1:n_hist)))
        sum_x=sum(loading_stability_data(i_comp,1:n_hist))
        mean_x=sum_x/real(n_hist,8)
        mean_floor=max(absolute_mean_floor(i_comp),relative_mean_floor*scale_x)
        if(.not. ieee_is_finite(scale_x) .or. .not. ieee_is_finite(sum_x) .or. &
            .not. ieee_is_finite(mean_x) .or. .not. ieee_is_finite(mean_floor))then
            error stop 'nonfinite loading stability mean'
        endif
        ! All four stability observables are physically positive.  A zero,
        ! negative, or cancellation-scale mean cannot demonstrate convergence.
        if(mean_x<=mean_floor)then
            window_valid=.false.
            exit
        endif

        variance_x=sum((loading_stability_data(i_comp,1:n_hist)-mean_x)**2) &
            /real(n_hist,8)
        if(.not. ieee_is_finite(variance_x) .or. variance_x<0.0d0)then
            error stop 'invalid loading stability variance'
        endif
        std_x=sqrt(variance_x)
        cv_x=std_x/abs(mean_x)
        loading_cv_percent=max(loading_cv_percent,100.0d0*cv_x)

        sum_ix=0.0d0
        do i_hist=1,n_hist
            sum_ix=sum_ix+real(i_hist,8)*loading_stability_data(i_comp,i_hist)
        enddo
        a_fit=(real(n_hist,8)*sum_ix-sum_i*sum_x)/denom
        s_x=abs(a_fit)*real(n_hist-1,8)/abs(mean_x)
        if(.not. ieee_is_finite(std_x) .or. .not. ieee_is_finite(cv_x) .or. &
            .not. ieee_is_finite(sum_ix) .or. .not. ieee_is_finite(a_fit) .or. &
            .not. ieee_is_finite(s_x))then
            error stop 'nonfinite derived loading stability statistic'
        endif
        loading_s_percent=max(loading_s_percent,100.0d0*s_x)
    enddo

    if(.not. window_valid)then
        loading_cv_percent=invalid_stability_percent
        loading_s_percent=invalid_stability_percent
        loading_cv3_percent=invalid_stability_percent
        loading_s3_percent=invalid_stability_percent
        loading_cv_history(n_hist)=loading_cv_percent
        loading_s_history(n_hist)=loading_s_percent
        loading_cv3_history(n_hist)=loading_cv3_percent
        loading_s3_history(n_hist)=loading_s3_percent
        convergence_start_t=-1.0d0
        return
    endif
    if(.not. ieee_is_finite(loading_cv_percent) .or. &
        .not. ieee_is_finite(loading_s_percent))then
        error stop 'nonfinite aggregate loading stability statistic'
    endif

    loading_cv_history(n_hist)=loading_cv_percent
    loading_s_history(n_hist)=loading_s_percent
    call calculate_loading_stability_tail(loading_stability_data,n_hist, &
        loading_cv3_percent,loading_s3_percent,short_window_valid)
    if(.not.short_window_valid)then
        loading_cv3_percent=invalid_stability_percent
        loading_s3_percent=invalid_stability_percent
    endif
    loading_cv3_history(n_hist)=loading_cv3_percent
    loading_s3_history(n_hist)=loading_s3_percent

    ! RF-loading convergence is undefined for transport-only cases and must not
    ! terminate a mirror test before particles have reached the diagnostic plane.
    if(iswitch_rf_solver==1 .and. state_power_on_off>0.5d0 .and. &
        convergence_prompt_done==0 .and. simulation_converged==0)then
        if(loading_stability_count>=7 .and. short_window_valid .and. &
            loading_cv3_percent<convergeGateCV .and. loading_s3_percent<convergeGateS)then
            if(convergence_start_t<0.0d0)convergence_start_t=t
            if(t-convergence_start_t>=real(convergeGateTrf,8)*trf)then
                simulation_converged=1
            endif
        else
            convergence_start_t=-1.0d0
        endif
    endif
end subroutine update_loading_stability


subroutine calculate_loading_stability_tail(data,n_hist,cv_percent,s_percent,window_valid)
    USE, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4,intent(in) :: n_hist
    real*8,intent(in) :: data(1:4,1:20)
    real*8,intent(out) :: cv_percent,s_percent
    logical,intent(out) :: window_valid
    integer*4 :: i_first,n_window,i_comp,i_hist,i_data
    real*8 :: mean_x,std_x,cv_x,s_x,sum_i,sum_i2,sum_x,sum_ix
    real*8 :: denom,a_fit,scale_x,mean_floor,variance_x
    real*8,parameter :: relative_mean_floor=1.0d-12
    real*8,parameter :: absolute_mean_floor(1:4)= &
        (/1.0d-12,1.0d-12,1.0d-30,1.0d0/)

    n_window=min(7,n_hist)
    i_first=n_hist-n_window+1
    cv_percent=0.0d0
    s_percent=0.0d0
    window_valid=n_window>=1
    if(n_window<1)return

    do i_comp=1,4
        scale_x=maxval(abs(data(i_comp,i_first:n_hist)))
        sum_x=sum(data(i_comp,i_first:n_hist))
        mean_x=sum_x/real(n_window,8)
        mean_floor=max(absolute_mean_floor(i_comp),relative_mean_floor*scale_x)
        if(.not.ieee_is_finite(scale_x) .or. .not.ieee_is_finite(sum_x) .or. &
            .not.ieee_is_finite(mean_x) .or. .not.ieee_is_finite(mean_floor))then
            error stop 'nonfinite short loading stability mean'
        endif
        if(mean_x<=mean_floor)then
            window_valid=.false.
            return
        endif
        variance_x=sum((data(i_comp,i_first:n_hist)-mean_x)**2)/real(n_window,8)
        if(.not.ieee_is_finite(variance_x) .or. variance_x<0.0d0)then
            error stop 'invalid short loading stability variance'
        endif
        std_x=sqrt(variance_x)
        cv_x=std_x/abs(mean_x)
        cv_percent=max(cv_percent,100.0d0*cv_x)
    enddo
    if(n_window<2)return

    sum_i=0.0d0
    sum_i2=0.0d0
    do i_hist=1,n_window
        sum_i=sum_i+real(i_hist,8)
        sum_i2=sum_i2+real(i_hist*i_hist,8)
    enddo
    denom=real(n_window,8)*sum_i2-sum_i*sum_i
    if(.not.ieee_is_finite(denom) .or. denom<=0.0d0)then
        error stop 'invalid short loading stability regression denominator'
    endif
    do i_comp=1,4
        sum_x=sum(data(i_comp,i_first:n_hist))
        mean_x=sum_x/real(n_window,8)
        sum_ix=0.0d0
        do i_hist=1,n_window
            i_data=i_first+i_hist-1
            sum_ix=sum_ix+real(i_hist,8)*data(i_comp,i_data)
        enddo
        a_fit=(real(n_window,8)*sum_ix-sum_i*sum_x)/denom
        s_x=abs(a_fit)*real(n_window-1,8)/abs(mean_x)
        if(.not.ieee_is_finite(sum_ix) .or. .not.ieee_is_finite(a_fit) .or. &
            .not.ieee_is_finite(s_x))then
            error stop 'nonfinite short loading stability statistic'
        endif
        s_percent=max(s_percent,100.0d0*s_x)
    enddo
end subroutine calculate_loading_stability_tail


subroutine initialize_online_diagnostics
    USE the_whole_varibles
    implicit none
    integer :: ios_diag

    open(unit=48,file=trim(outputDir)//trim('1online_diagnostics.dat'), &
        status='replace',action='write',iostat=ios_diag)
    if(ios_diag/=0)return
    write(48,'(a)') '# VASIMR 6.0 online physics diagnostics'
    write(48,'(a)') '# Fate counts include inlet-injected particles only; numerical_all and n_active include all origins.'
    write(48,'(a)') '# turn_before_diag is a nonterminal first-turn event and is excluded from resolved_fraction.'
    write(48,'(a)') '# resolved_fraction uses crossed_diag versus source-return and radial-wall terminal outcomes before diag.'
    write(48,'(a)') '# Particle powers are the most recent power-window sample; power_sample_age_periods reports its age.'
    write(48,'(a)') '# Outcome work is per injected physical ion in eV; Es_min is the most negative cumulative Es work.'
    write(48,'(a)') '# Loading CV/S are maxima over particle loading, FDFD loading, per-active energy, and active inventory.'
    write(48,'(a)') '# CV/S use 20 samples; CV3/S3 use the latest 7 samples and control automatic convergence.'
    write(48,'(a)') '# t_s periods it n_active active_initial injected predicted_mirror_pass crossed_diag returned_source ' // &
        'exit_downstream wall_upstream wall_downstream baffle numerical numerical_all active_unpassed active_passed ' // &
        'active_unpassed_vzneg turn_before_diag pred_pass_crossed_diag pred_reflect_crossed_diag ' // &
        'pred_pass_fail_source_return pred_reflect_fail_source_return pred_pass_fail_wall_before_diag ' // &
        'pred_reflect_fail_wall_before_diag density_expected_count coo_duplicate_count_max ' // &
        'active_upstream_endpoint ' // &
        'predicted_fraction resolved_fraction ' // &
        'B_source_T B_peak_T mirror_ratio ' // &
        'inlet_flux_speed_mps source_effective_area_m2 source_area_manual_ratio deltaN_real ' // &
        'phi_barrier_V phi_barrier_max_plasma_V max_abs_Er_axis_Vpm max_abs_Er_near_axis_Vpm ' // &
        'max_abs_Er_plasma_Vpm max_abs_Ez_plasma_Vpm ' // &
        'density_raw_count density_filtered_count density_floor_added_count density_filter_relative_error ' // &
        'power_sample_age_periods P_balance_W P_RF_W P_Es_W P_numeric_W P_collision_W ' // &
        'P_FDFD_medium_W P_FDFD_medium_spatial_W P_FDFD_ion_W P_FDFD_electron_W ' // &
        'P_FDFD_plasma_spatial_W P_FDFD_unattributed_material_W plasma_to_medium_ratio ' // &
        'species_tensor_relative_error R_RF_ohm R_FDFD_medium_ohm R_FDFD_plasma_ohm ' // &
        'R_FDFD_plasma_spatial_ohm FDFD_relative_residual ' // &
        'FDFD_axis_regularity_relative_error loading_stability_samples ' // &
        'loading_cv_percent loading_s_percent loading_cv3_percent loading_s3_percent ' // &
        'simulation_converged energy_closure_W ' // &
        'max_PIC_density_upstream max_FDFD_density_upstream ' // &
        'max_abs_Es_upstream_Vpm max_abs_Ez_source_Vpm ' // &
        'crossed_diag_mean_RF_work_eV crossed_diag_mean_Es_net_work_eV crossed_diag_mean_Es_min_work_eV ' // &
        'source_return_before_diag_mean_RF_work_eV source_return_before_diag_mean_Es_net_work_eV ' // &
        'source_return_before_diag_mean_Es_min_work_eV wall_before_diag_mean_RF_work_eV ' // &
        'wall_before_diag_mean_Es_net_work_eV wall_before_diag_mean_Es_min_work_eV'
    close(48)
end subroutine initialize_online_diagnostics


subroutine record_dielectric_health_history
    USE the_whole_varibles
    implicit none
    integer :: ios_diag

    if(iswitch_online_diagnostics/=1)return
    if(maxwellcount==1)then
        open(unit=49,file=trim(outputDir)//trim('1dielectric_health_history.dat'), &
            status='replace',action='write',iostat=ios_diag)
        if(ios_diag/=0)return
        write(49,'(a)') '# Local tensor health is evaluated before field rotation; powers are after antenna-current scaling.'
        write(49,'(a)') '# Negative species power is retained, never clipped.  zeta columns are n=-1,0,+1 ion harmonics.'
        write(49,'(a)') '# t_s periods it maxwellcount min_ir min_iz refine_T_type refined_node_count ' // &
            'max_raw_Tperp_over_Tparallel anisotropy_limit min_r_m min_z_m ' // &
            'min_ion_Hsigma_eigenvalue_Spm zeta_minus zeta_zero zeta_plus ' // &
            'Tion_parallel_eV Tion_perp_eV v_parallel_mps n_depo_cell_particles ' // &
            'density_m-3 B_T Pion_positive_W Pion_negative_W Pelectron_positive_W ' // &
            'Pelectron_negative_W Pion_total_W Pelectron_total_W'
    else
        open(unit=49,file=trim(outputDir)//trim('1dielectric_health_history.dat'), &
            status='unknown',position='append',action='write',iostat=ios_diag)
        if(ios_diag/=0)return
    endif

    write(49,'(2(es24.16e3,1x),6(i0,1x),20(es24.16e3,1x))') &
        t,t/trf,it,maxwellcount,fdfd_ion_min_ir,fdfd_ion_min_iz, &
        refine_T_before_diel_type,fdfd_refined_temperature_node_count, &
        fdfd_max_raw_ion_anisotropy,anisotropy_limit, &
        fdfd_ion_min_r,fdfd_ion_min_z,fdfd_ion_min_dissipative_eigenvalue, &
        fdfd_ion_min_zeta(1),fdfd_ion_min_zeta(2),fdfd_ion_min_zeta(3), &
        fdfd_ion_min_t_parallel,fdfd_ion_min_t_perp,fdfd_ion_min_v_parallel, &
        fdfd_ion_min_n_depo,fdfd_ion_min_density,fdfd_ion_min_b, &
        ptotal_species_positive(1),ptotal_species_negative(1), &
        ptotal_species_positive(2),ptotal_species_negative(2), &
        ptotal_species(1),ptotal_species(2)
    close(49)
end subroutine record_dielectric_health_history


subroutine record_online_diagnostics
    USE the_whole_varibles
    implicit none
    integer :: ios_diag,ip_diag,ir_diag,iz_diag,iz_limit,iz_source
    integer(kind=8) :: active_initial,active_unpassed,active_passed,active_unpassed_vzneg,resolved_count
    integer(kind=8) :: active_upstream_endpoint
    integer(kind=8) :: outcome_count(1:3)
    real*8 :: predicted_fraction,resolved_fraction,phi_now,phi_barrier,phi_barrier_max
    real*8 :: r_rf,r_fdfd_medium,r_fdfd_plasma,r_fdfd_plasma_spatial
    real*8 :: current_sq,fdfd_current_sq,energy_closure,species_power_ratio,power_sample_age
    real*8 :: max_pic_density_upstream,max_fdfd_density_upstream
    real*8 :: max_abs_es_upstream,max_abs_ez_source
    real*8 :: outcome_work_mean(1:3,1:3)

    active_initial=0_8
    active_unpassed=0_8
    active_passed=0_8
    active_unpassed_vzneg=0_8
    active_upstream_endpoint=0_8
    do ip_diag=1,n_active
        if(x(ip_diag,3)<=z_inject_plane)active_upstream_endpoint=active_upstream_endpoint+1_8
        if(particle_origin(ip_diag)/=1)then
            active_initial=active_initial+1_8
            cycle
        endif
        if(mirror_passed(ip_diag)==1)then
            active_passed=active_passed+1_8
        else
            active_unpassed=active_unpassed+1_8
            if(v(ip_diag,3)<0.0d0)active_unpassed_vzneg=active_unpassed_vzneg+1_8
        endif
    enddo

    predicted_fraction=0.0d0
    if(diag_injected_cum>0_8)predicted_fraction=real(diag_predicted_pass_cum,8)/real(diag_injected_cum,8)
    resolved_count=diag_pred_pass_actual_pass+diag_pred_reflect_actual_pass+ &
        diag_pred_pass_source_return_cum+diag_pred_reflect_source_return_cum+ &
        diag_pred_pass_wall_before_diag_cum+diag_pred_reflect_wall_before_diag_cum
    resolved_fraction=0.0d0
    if(resolved_count>0_8)then
        resolved_fraction=real(diag_pred_pass_actual_pass+diag_pred_reflect_actual_pass,8)/real(resolved_count,8)
    endif
    outcome_count(mirror_outcome_crossed)=diag_pred_pass_actual_pass+diag_pred_reflect_actual_pass
    outcome_count(mirror_outcome_source_return)= &
        diag_pred_pass_source_return_cum+diag_pred_reflect_source_return_cum
    outcome_count(mirror_outcome_wall_before_diag)= &
        diag_pred_pass_wall_before_diag_cum+diag_pred_reflect_wall_before_diag_cum
    outcome_work_mean=0.0d0
    do ip_diag=mirror_outcome_crossed,mirror_outcome_wall_before_diag
        if(outcome_count(ip_diag)>0_8)then
            outcome_work_mean(:,ip_diag)=diag_outcome_work_sum(:,ip_diag)/real(outcome_count(ip_diag),8)
        endif
    enddo

    phi_now=0.0d0
    phi_barrier=0.0d0
    phi_barrier_max=0.0d0
    iz_limit=minloc(abs(z-mirror_diagnostic_z),1)
    iz_source=minloc(abs(z-z_inject_plane),1)
    if(iswitch_electrostatic_field==1 .and. iswitch_cancel_Es_before_peak==0)then
        do iz_diag=iz_source+1,iz_limit
            phi_now=phi_now-0.5d0*(Es_2D(1,iz_diag-1,2)+Es_2D(1,iz_diag,2))*dz
            phi_barrier=max(phi_barrier,phi_now)
        enddo
        do ir_diag=1,nr_vac(1)
            phi_now=0.0d0
            do iz_diag=iz_source+1,iz_limit
                phi_now=phi_now-0.5d0*(Es_2D(ir_diag,iz_diag-1,2)+Es_2D(ir_diag,iz_diag,2))*dz
                phi_barrier_max=max(phi_barrier_max,phi_now)
            enddo
        enddo
    endif

    current_sq=i_now*i_now
    fdfd_current_sq=fdfd_current_peak*fdfd_current_peak
    r_rf=0.0d0
    r_fdfd_medium=0.0d0
    r_fdfd_plasma=0.0d0
    r_fdfd_plasma_spatial=0.0d0
    if(current_sq>1.0d-30)then
        r_rf=2.0d0*particle_rf_power/current_sq
    endif
    if(fdfd_current_sq>1.0d-30)then
        r_fdfd_medium=2.0d0*ptotal/fdfd_current_sq
        r_fdfd_plasma=2.0d0*sum(ptotal_species)/fdfd_current_sq
        r_fdfd_plasma_spatial=2.0d0*sum(ptotal_species_applied)/fdfd_current_sq
    endif
    energy_closure=absorbed_power-particle_rf_power-particle_es_power-particle_numerical_power &
        -particle_collision_power
    species_power_ratio=0.0d0
    if(abs(ptotal)>tiny(1.0d0))species_power_ratio=sum(ptotal_species)/ptotal
    power_sample_age=max(t-particle_power_sample_t,0.0d0)/trf
    max_pic_density_upstream=0.0d0
    max_fdfd_density_upstream=0.0d0
    max_abs_es_upstream=0.0d0
    if(iz_inject_plane>1)then
        max_pic_density_upstream=maxval(abs(density_2D(:,1:iz_inject_plane-1)))
        max_fdfd_density_upstream=maxval(abs(ni_in_FDFD(:,1:iz_inject_plane-1)))
        max_abs_es_upstream=maxval(abs(Es_2D(:,1:iz_inject_plane-1,:)))
    endif
    max_abs_ez_source=maxval(abs(Es_2D(1:nr_vac(1),iz_inject_plane,2)))

    open(unit=48,file=trim(outputDir)//trim('1online_diagnostics.dat'), &
        status='unknown',position='append',action='write',iostat=ios_diag)
    if(ios_diag/=0)return
    write(48,'(2(es24.16e3,1x),2(i0,1x),24(i0,1x),59(es24.16e3,1x))') &
        t,t/trf,it,n_active,active_initial,diag_injected_cum,diag_predicted_pass_cum,diag_peak_pass_cum, &
        diag_source_return_cum,diag_downstream_exit_cum,diag_wall_upstream_cum,diag_wall_downstream_cum, &
        diag_baffle_loss_cum,diag_numeric_loss_cum,diag_numeric_loss_all_cum, &
        active_unpassed,active_passed,active_unpassed_vzneg, &
        diag_turn_before_diag_cum,diag_pred_pass_actual_pass,diag_pred_reflect_actual_pass, &
        diag_pred_pass_source_return_cum,diag_pred_reflect_source_return_cum, &
        diag_pred_pass_wall_before_diag_cum,diag_pred_reflect_wall_before_diag_cum, &
        density_expected_particle_count,fdfd_duplicate_coo_count_max,active_upstream_endpoint, &
        predicted_fraction,resolved_fraction,mirror_B_source,mirror_B_peak,mirror_ratio_axis, &
        inlet_flux_speed,source_effective_area,source_area_manual_ratio,deltaN_real,phi_barrier,phi_barrier_max, &
        maxval(abs(Es_2D(1,:,1))),max_abs_Er_near_axis,max_abs_Er_plasma,max_abs_Ez_plasma, &
        density_raw_particle_integral,density_particle_integral,density_floor_added_integral, &
        density_particle_relative_error,power_sample_age, &
        absorbed_power,particle_rf_power,particle_es_power,particle_numerical_power,particle_collision_power, &
        ptotal,ptotal_applied, &
        ptotal_species(1),ptotal_species(2),sum(ptotal_species_applied),ptotal_unattributed_material, &
        species_power_ratio,fdfd_species_tensor_relative_error,r_rf,r_fdfd_medium,r_fdfd_plasma, &
        r_fdfd_plasma_spatial,fdfd_relative_residual_max,fdfd_axis_regularity_relative_error, &
        real(loading_stability_count,8), &
        loading_cv_percent,loading_s_percent,loading_cv3_percent,loading_s3_percent, &
        real(simulation_converged,8),energy_closure, &
        max_pic_density_upstream,max_fdfd_density_upstream,max_abs_es_upstream,max_abs_ez_source, &
        outcome_work_mean(mirror_work_rf_index,mirror_outcome_crossed), &
        outcome_work_mean(mirror_work_es_net_index,mirror_outcome_crossed), &
        outcome_work_mean(mirror_work_es_min_index,mirror_outcome_crossed), &
        outcome_work_mean(mirror_work_rf_index,mirror_outcome_source_return), &
        outcome_work_mean(mirror_work_es_net_index,mirror_outcome_source_return), &
        outcome_work_mean(mirror_work_es_min_index,mirror_outcome_source_return), &
        outcome_work_mean(mirror_work_rf_index,mirror_outcome_wall_before_diag), &
        outcome_work_mean(mirror_work_es_net_index,mirror_outcome_wall_before_diag), &
        outcome_work_mean(mirror_work_es_min_index,mirror_outcome_wall_before_diag)
    close(48)
end subroutine record_online_diagnostics


subroutine initialize_performance_history
    USE the_whole_varibles
    implicit none
    integer*4 :: ierror_log

    if(iswitch_log/=1)return
    open(unit=45,file=trim(outputDir)//trim('1performance_history.dat'), &
        status='replace',action='write',iostat=ierror_log)
    if(ierror_log/=0)return
    write(45,'(a)') '# Interval ledger contains continuously injected ions only; the startup fill is excluded.'
    write(45,'(a)') '# thrust_transmitted_increment_N is downstream sum m_i*(vz_exit-vz_inject)/dt.'
    write(45,'(a)') '# thrust_downstream_plume_N is downstream ion axial momentum flux only; electron/pressure terms are absent.'
    write(45,'(a)') '# particle_boundary_momentum_difference_N includes wall/baffle deposition and is not complete device thrust.'
    write(45,'(a)') '# Numerical losses are counted but excluded from physical momentum and energy fluxes.'
    write(45,'(a)') '# Window transmission can show transit-delay excursions; aggregate counts over a stable tail for comparison.'
    write(45,'(a)') '# t_s periods it n_active interval_dt_s injected_count source_return_count ' // &
        'downstream_count wall_count wall_before_expansion_count baffle_count numerical_count ' // &
        'wall_to_injected_percent wall_before_expansion_fraction_percent mdot_in_kgps mdot_downstream_kgps ' // &
        'window_transmission injection_momentum_flux_N source_return_momentum_flux_N ' // &
        'downstream_momentum_flux_N wall_momentum_flux_N baffle_momentum_flux_N ' // &
        'thrust_transmitted_increment_N thrust_downstream_plume_N isp_global_s isp_plume_s ' // &
        'particle_boundary_momentum_difference_N injection_kinetic_power_W ' // &
        'source_return_kinetic_power_W downstream_kinetic_power_W wall_kinetic_power_W ' // &
        'baffle_kinetic_power_W mean_injected_ion_energy_eV mean_source_return_ion_energy_eV ' // &
        'mean_downstream_ion_energy_eV mean_wall_ion_energy_eV mean_baffle_ion_energy_eV'
    close(45)
end subroutine initialize_performance_history


subroutine record_performance_history(perf_dt,mdot_in,mdot_out)
    USE the_whole_varibles
    implicit none
    integer*4 :: ierror_log
    real*8, intent(in) :: perf_dt,mdot_in,mdot_out
    real*8 :: count_transmission,momentum_scale,boundary_momentum_difference,energy_scale
    real*8 :: mean_injected_energy,mean_source_return_energy,mean_downstream_energy
    real*8 :: mean_wall_energy,mean_baffle_energy

    if(iswitch_log/=1)return

    count_transmission=0.0d0
    if(perf_inject_count>0.0d0)count_transmission=perf_exit_count/perf_inject_count
    momentum_scale=n_macro*mi/perf_dt
    boundary_momentum_difference=momentum_scale*(perf_source_return_momentum_z+ &
        perf_exit_momentum_z+perf_wall_momentum_z+perf_baffle_momentum_z-perf_inject_momentum_z)
    energy_scale=n_macro*qe_abs/perf_dt
    mean_injected_energy=0.0d0
    mean_source_return_energy=0.0d0
    mean_downstream_energy=0.0d0
    mean_wall_energy=0.0d0
    mean_baffle_energy=0.0d0
    if(perf_inject_count>0.0d0)mean_injected_energy=perf_inject_energy_eV/perf_inject_count
    if(perf_source_return_count>0.0d0)then
        mean_source_return_energy=perf_source_return_energy_eV/perf_source_return_count
    endif
    if(perf_exit_count>0.0d0)mean_downstream_energy=perf_exit_energy_eV/perf_exit_count
    if(perf_wall_count>0.0d0)mean_wall_energy=perf_wall_energy_eV/perf_wall_count
    if(perf_baffle_count>0.0d0)mean_baffle_energy=perf_baffle_energy_eV/perf_baffle_count

    open(unit=45,file=trim(outputDir)//trim('1performance_history.dat'), &
        status='unknown',position='append',action='write',iostat=ierror_log)
    if(ierror_log/=0)return
    write(45,'(2(es24.16e3,1x),2(i0,1x),33(es24.16e3,1x))') &
        t,t/trf,it,n_active,perf_dt,perf_inject_count,perf_source_return_count, &
        perf_exit_count,perf_wall_count,perf_wall_before_expansion_count, &
        perf_baffle_count,perf_numerical_count,wall_loss_percent, &
        pre_expansion_wall_fraction_percent, &
        mdot_in,mdot_out,count_transmission, &
        momentum_scale*perf_inject_momentum_z, &
        momentum_scale*perf_source_return_momentum_z, &
        momentum_scale*perf_exit_momentum_z, &
        momentum_scale*perf_wall_momentum_z, &
        momentum_scale*perf_baffle_momentum_z, &
        thrust_source,thrust_total,ISP_global,ISP_plume,boundary_momentum_difference, &
        energy_scale*perf_inject_energy_eV,energy_scale*perf_source_return_energy_eV, &
        energy_scale*perf_exit_energy_eV,energy_scale*perf_wall_energy_eV, &
        energy_scale*perf_baffle_energy_eV,mean_injected_energy,mean_source_return_energy, &
        mean_downstream_energy,mean_wall_energy,mean_baffle_energy
    close(45)
end subroutine record_performance_history



subroutine rec_time_ave
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    integer,parameter::nz_len=6
    integer::k1,k2,i1,i2
    INTEGER*4::ip2 ,ip_acceleration
    Real*8::ek_x,ek_y,ek_z,ek_acceleration,zb3,z_count,dzn,zk1,zk2,Ek_ion_tp
    real*8::ek_ave(1:nz_len),ek_tol(1:nz_len),density(1:nz_len),z_c(1:nz_len)
    real*8::ek_tp1=0, ek_tp2=0, ek_tp3=0, ek_tp4=0,ek_ave_
    real*8::triple_product

    if(mod(it,rec_evolution_steps)==0 .or. it==1)then
        z_count=zl/nz_len
        dzn=zl/(nz_len-1)
        do iz=1,nz_len
            z_c(iz)=zs+(iz-1)*dzn
        enddo
        density=0;
        ek_ave=0.;
        ek_tol=0.;
        ek_x=0.;ek_y=0.;ek_z=0.;
        do ip=1,n_active
            ! z_c is defined on [zs,ze].  The previous index formula silently
            ! assumed zs=0, which folded the negative-z half of the domain into
            ! the first/empty bins.  Use the exact centre interval instead.
            k1=ceiling((x(ip,3)-z_count-zs)/dzn)+1
            k2=floor((x(ip,3)+z_count-zs)/dzn)+1
            if(k1<1)k1=1
            if(k2>nz_len)k2=nz_len
            if(k1>k2)cycle
            density(k1:k2)=density(k1:k2)+1

            tp1=mass_q_i_05*v(ip,1)**2
            tp2=mass_q_i_05*v(ip,2)**2
            tp3=mass_q_i_05*v(ip,3)**2
            ek_tol(k1:k2)=ek_tol(k1:k2)+tp1+tp2+tp3

            ek_x=ek_x+tp1
            ek_y=ek_y+tp2
            ek_z=ek_z+tp3
        enddo
        ek_ave(:)=ek_tol(:)/(1e-5+density)
        if(n_active>0)then
            ek_x=ek_x/real(n_active,8)
            ek_y=ek_y/real(n_active,8)
            ek_z=ek_z/real(n_active,8)
            Ek_e_ave=mass_q_e_05*sum(v_e(1:n_active,1:3)**2)/real(n_active,8) !eV
        else
            Ek_e_ave=0.0d0
        endif

        ek_acceleration=0
        ip_acceleration=0
        ek_tp1=0
        ek_tp2=0
        ek_tp3=0
        ek_tp4=0
        do ip=1,n_active
            Ek_ion_tp=0.5/q_mass_i*(v(ip,1)**2+v(ip,2)**2+v(ip,3)**2) !eV
            if (Ek_ion_tp>100.)then
                ip_acceleration=ip_acceleration+1;
                ek_acceleration=ek_acceleration+Ek_ion_tp;
            endif
            if (Ek_ion_tp>100. .and. Ek_ion_tp<1e3 )ek_tp1=ek_tp1+Ek_ion_tp
            if (Ek_ion_tp>1e3  .and. Ek_ion_tp<5e3 )ek_tp2=ek_tp2+Ek_ion_tp
            if (Ek_ion_tp>5e3  .and. Ek_ion_tp<10e3)ek_tp3=ek_tp3+Ek_ion_tp
            if (Ek_ion_tp>10e3 )                    ek_tp4=ek_tp4+Ek_ion_tp
        enddo
        !ek_acceleration=ek_acceleration/(ip_acceleration+1e-5);

        ek_ave_=ek_x+ek_y+ek_z

        if(sum(power_loss_ave(1:4))>1e-3)then
            tau_E_ave=(ek_x+ek_y+ek_z)/1.5*n_active*n_macro*qe_abs/sum(power_loss_ave(1:4))
        else
            tau_E_ave=1e-6
        endif
        
        triple_product=maxval(density_2D*n_macro*Ek_ion_2D/(1.5*1e3)*tau_E_ave)


        rec_t(1)=t
        rec_t(2)=real(it)
        rec_t(3)=n_active
        rec_t(4)=ek_x
        rec_t(5)=ek_y
        rec_t(6)=ek_z
        rec_t(7)=ip_acceleration
        rec_t(8)=ek_acceleration
        rec_t(9:14)=ek_ave(:)
        rec_t(15:20)=density(:)
        rec_t(21:24)=power_loss_ave(1:4)
        rec_t(25:28)=Ek_loss_ave(1:4)
        rec_t(29)=Ek_e_ave
        rec_t(34)=i_now
        rec_t(35)=ek_tp1
        rec_t(36)=ek_tp2
        rec_t(37)=ek_tp3
        rec_t(38)=ek_tp4

        rec_t(39:39)=ek_ave_
        rec_t(40)=triple_product
        rec_t(41)=tau_E_ave
        rec_t(42)=tau_p_ave
        write (42,hypic_runtime_format(nrec_t,"(e14.7,' ')"))rec_t
    endif
end subroutine rec_time_ave

subroutine rec_time_trajectory
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    real*8:: B_mover(1:3),E_mover(1:3),Erf_mover(1:3),Es_mover(1:3)
    real*8::sinth,costh,xtp,ytp,rtp

    if(mod(it,rec_trajectory_steps)==0)then
        rec_p=0.0d0
        rec_p(1)=t/trf
        if(n_active>0)then
        ip=1
        ! The mover has already advanced x to time t, while interpolation_E_B
        ! uses the beginning-of-step cached cell weights.  Recompute the field
        ! at the recorded endpoint so trajectory position and E/B are collocated.
        call interpolation_E_B_at(x(ip,1:3),t,B_mover,E_mover,Erf_mover,Es_mover)
        xtp=x(ip,1)
        ytp=x(ip,2)
        rtp=sqrt(xtp**2+ytp**2)+1e-20
        sinth=ytp/rtp
        costh=xtp/rtp

        rec_p(2:4)=x(ip,1:3)
        rec_p(5:7)=v(ip,1:3)
        rec_p(8:10)=B_mover(1:3)
        !rec_p(8)=v(ip,1)*costh+v(ip,2)*sinth
        !rec_p(9)=-v(ip,1)*sinth+v(ip,2)*costh
        !rec_p(10)=E_mover(1)*costh+E_mover(2)*sinth  !Er
        !rec_p(11)=-E_mover(1)*sinth+E_mover(2)*costh !Eth
        ! Slot 1 can be replaced by swap-delete when another particle is lost.
        ! Record its stable identifier so a discontinuity is explicit instead
        ! of being misread as one physical trajectory.  Column 11 was unused.
        rec_p(11)=real(particle_id(ip),8)
        rec_p(12:14)=E_mover(1:3)

        if(n_active>=2)then
            ip=2
            rec_p(15:17)=x(ip,1:3)
            rec_p(18:20)=v(ip,1:3)
        endif
        endif
        write (43,hypic_runtime_format(nrec_p,"(e14.7,' ')"))rec_p
    endif
end subroutine rec_time_trajectory

subroutine record_profiles
    USE the_whole_varibles
    implicit none
    real*8 :: Es_z(1:nz)
    real*8, allocatable, save :: density_in_z(:),ek_ave(:,:)
    real*8, allocatable, save :: particle_count_z(:,:),ek_total_z(:,:,:)
    integer*4, save :: trigger=0
    integer*4, save :: acc_number=0
    call find_func_cputime_1_of_2  !-------------------1/2

    if(.not. allocated(density_in_z))then
        allocate(density_in_z(1:nz))
        allocate(ek_ave(1:nz,1:3))
        allocate(particle_count_z(1:nz,1:2))
        allocate(ek_total_z(1:nz,1:2,1:3))
        density_in_z=0.
        ek_ave=0.
        particle_count_z=0.
        ek_total_z=0.
        acc_number=0
        trigger=0
    endif


    ! Periodically averaged Ek and density is important
    ! Designed for not to be ignored
    if(scheduled_fraction_event(int(it,8)+int(steps_per_rf_period,8), &
        int(total_run_steps,8),int(n_pic,8)) .and. &
        it>1 .and. trigger==0)then
        trigger = 1
        acc_number=0
        ek_ave=0.
        density_in_z=0.
        particle_count_z=0.
        ek_total_z=0.
    endif

    call find_Ek_1D_new(density_in_z,ek_ave,acc_number,trigger)
    call find_Ek_total_1D_new(particle_count_z,ek_total_z,trigger)


    ! main program for profile recording
    if(scheduled_fraction_event(int(it,8),int(total_run_steps,8),int(n_pic,8)) .or. it==1)then
        trigger = 0
        !call escape_periodicity !energy conservation

        !---------------------------record the whole data at specific time---------------------------!

        if (rec_plasma == 1) call record_profile_plasma
        if (rec_rf_field == 1) call record_profile_rf_field
        call prepare_record_profile_Ek_ave_z(density_in_z,ek_ave,Es_z,acc_number,trigger)
        call prepare_record_profile_Ek_total_z(particle_count_z,ek_total_z,acc_number)
        if (rec_Ek_ave_z == 1) call record_profile_Ek_ave_z(density_in_z,ek_ave,Es_z)
        if (rec_Ek_ave_z == 1) call record_profile_Ek_total_z(particle_count_z,ek_total_z)
        if (rec_ions_rz == 1) call record_profile_ion_rz
        if (rec_density_Es_2D == 1) call record_profile_density_Es_2D
        if (rec_Erf_all_m == 1) call record_profile_Erf_all_m
        if (rec_xv_loss == 1) call record_profile_xv_loss
        if (rec_dielectric_stat == 1) call record_profile_dielectric_stat
        if (rec_deposition == 1) call record_profile_deposition

        ! call rec_para
        ! I dont think repeating rec_par makes sense
        ifig=ifig+1
    endif
    call find_func_cputime_2_of_2(func_time(6))  !-----2/2
end subroutine record_profiles

subroutine record_profile_plasma
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath

120 format('plasma_',i0,'.dat')

    write (fname,120)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=20,file=fullpath,status='unknown',iostat=ierror)
    write (20,hypic_runtime_format(nr,"(e12.5,' ')"))real(i_plasma_region(1:nr,1:nz))
    write (20,hypic_runtime_format(nr,"(e12.5,' ')"))ni_in_FDFD(1:nr,1:nz)
    write (20,hypic_runtime_format(nr,"(e12.5,' ')"))te_in_FDFD(1:nr,1:nz)
    write (20,hypic_runtime_format(nr,"(e12.5,' ')"))power_depo_rthz(1:nr,1:nz,1) &
        & +power_depo_rthz(1:nr,1:nz,2)+power_depo_rthz(1:nr,1:nz,3)
    close (20)
end subroutine record_profile_plasma


subroutine record_profile_schema
    USE the_whole_varibles
    implicit none
    integer*4 :: schema_unit,schema_status,mode_count,power_z_first_node,power_z_last_node

    ! rec_deposition writes every integer m slot, including unsolved zero
    ! slots when the field solver uses m_delta > 1.
    mode_count=1+m_end-m_start
    power_z_first_node=1
    power_z_last_node=nz
    if(solverType==1 .and. quanboOpenBoundary==1)then
        power_z_first_node=quanboPmlEffectiveCells+1
        power_z_last_node=nz-quanboPmlEffectiveCells
    endif
    open(newunit=schema_unit,file=trim(outputDir)//'1profile_schema.dat', &
        status='replace',action='write',iostat=schema_status)
    if(schema_status/=0)return
    write(schema_unit,'(a)') '# Machine-readable layout and units for text profile snapshots.'
    write(schema_unit,'(a)') '# Power fields already contain the azimuthal 2*pi factor.'
    write(schema_unit,'(a)') '# Integrate power as integral(q_2pi*r dr dz); never multiply by 2*pi again.'
    write(schema_unit,'(a)') '# Signed local species power is retained and must not be clipped before closure checks.'
    write(schema_unit,'(a)') 'schema=1'
    write(schema_unit,'(a,i0)') 'nr=',nr
    write(schema_unit,'(a,i0)') 'nz=',nz
    write(schema_unit,'(a,es26.17e3)') 'r_start_m=',rs
    write(schema_unit,'(a,es26.17e3)') 'dr_m=',dr
    write(schema_unit,'(a,es26.17e3)') 'plasma_radius_m=',rp
    write(schema_unit,'(a,i0)') 'plasma_radial_node_count=',nrp
    write(schema_unit,'(a,es26.17e3)') 'z_start_m=',zs
    write(schema_unit,'(a,es26.17e3)') 'dz_m=',dz
    write(schema_unit,'(a)') 'power_integration_z_policy=physical_domain_nodes'
    write(schema_unit,'(a,i0)') 'power_integration_z_first_node=',power_z_first_node
    write(schema_unit,'(a,i0)') 'power_integration_z_last_node=',power_z_last_node
    write(schema_unit,'(a)') 'text_row_axis=z'
    write(schema_unit,'(a)') 'text_column_axis=r'
    write(schema_unit,'(a,i0)') 'plasma_block_count=',4
    write(schema_unit,'(a)') 'plasma_block_1=region_code'
    write(schema_unit,'(a)') 'plasma_block_2=ion_density_m-3'
    write(schema_unit,'(a)') 'plasma_block_3=electron_temperature_eV'
    write(schema_unit,'(a)') 'plasma_block_4=medium_power_2pi_W_m-3'
    write(schema_unit,'(a)') &
        'plasma_power_integral=finite_volume_r_then_trapezoid_z_of_q_times_r'
    write(schema_unit,'(a)') &
        'power_integration_radial_policy=plasma_region_finite_volume_nodes'
    write(schema_unit,'(a,i0)') 'deposition_species_count=',2
    write(schema_unit,'(a)') 'deposition_species_1=ion'
    write(schema_unit,'(a)') 'deposition_species_2=electron'
    write(schema_unit,'(a,i0)') 'deposition_m_start=',m_start
    write(schema_unit,'(a,i0)') 'deposition_m_end=',m_end
    write(schema_unit,'(a,i0)') 'deposition_m_delta=',m_delta
    write(schema_unit,'(a)') 'deposition_recorded_m_stride=1'
    write(schema_unit,'(a)') 'deposition_unsolved_m_slots=recorded_as_zero'
    write(schema_unit,'(a,i0)') 'deposition_mode_count=',mode_count
    write(schema_unit,'(a,i0)') 'deposition_block_count=',2*mode_count
    write(schema_unit,'(a)') 'deposition_block_order=species_outer_m_inner'
    write(schema_unit,'(a)') 'deposition_power_field=species_power_2pi_W_m-3'
    write(schema_unit,'(a)') &
        'deposition_power_integral=finite_volume_r_then_trapezoid_z_of_q_times_r'
    write(schema_unit,'(a,i0)') 'record_plasma_enabled=',rec_plasma
    write(schema_unit,'(a,i0)') 'record_deposition_enabled=',rec_deposition
    close(schema_unit)
end subroutine record_profile_schema

subroutine record_profile_rf_field
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath

121 format('rf_field_',i0,'.dat')

    write (fname,121)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=21,file=fullpath,status='unknown',iostat=ierror)
    do itp=1,6
        write (21,hypic_runtime_format(nr,"(e12.5,' ')"))abs(Erf6(1:nr,1:nz,itp))
    enddo
    close (21)
end subroutine record_profile_rf_field

subroutine prepare_record_profile_Ek_ave_z(density_in_z,ek_ave,Es_z,acc_number,trigger)
    USE the_whole_varibles
    implicit none
    real*8 :: density_in_z(1:nz),ek_ave(1:nz,1:3)
    real*8 :: Es_z(1:nz)
    integer*4 :: acc_number,trigger

    do iz=1,nz
        Es_z(iz)=sum(Es_2D(:,iz,2))/nr
    enddo
    !call find_Ek_1D(density_in_z,ek_ave)

    if(acc_number>0)then
        ek_ave=ek_ave/(real(acc_number))
        density_in_z=density_in_z/(real(acc_number))
    else
        call find_Ek_1D(density_in_z,ek_ave)
    endif
    trigger = 0
end subroutine prepare_record_profile_Ek_ave_z

subroutine record_profile_Ek_ave_z(density_in_z,ek_ave,Es_z)
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    real*8 :: density_in_z(1:nz),ek_ave(1:nz,1:3)
    real*8 :: Es_z(1:nz)
    character*30 fname
    character*256 fullpath

122 format('Ek_ave_z_',i0,'.dat')

    write (fname,122)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=22,file=fullpath,status='unknown',iostat=ierror)
    write (22,hypic_runtime_format(nz,"(e12.5,' ')"))z
    write (22,hypic_runtime_format(nz,"(e12.5,' ')"))density_in_z
    write (22,hypic_runtime_format(nz,"(e12.5,' ')"))ek_ave
    write (22,hypic_runtime_format(nz,"(e12.5,' ')"))Es_z
    close(22)
end subroutine record_profile_Ek_ave_z

subroutine prepare_record_profile_Ek_total_z(particle_count_z,ek_total_z,acc_number)
    USE the_whole_varibles
    implicit none
    real*8 :: particle_count_z(1:nz,1:2),ek_total_z(1:nz,1:2,1:3)
    integer*4 :: acc_number

    if(acc_number>0)then
        particle_count_z=particle_count_z/(real(acc_number))
        ek_total_z=ek_total_z/(real(acc_number))
    else
        call find_Ek_total_1D(particle_count_z,ek_total_z)
    endif
end subroutine prepare_record_profile_Ek_total_z

subroutine record_profile_Ek_total_z(particle_count_z,ek_total_z)
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    real*8 :: particle_count_z(1:nz,1:2),ek_total_z(1:nz,1:2,1:3)
    character*30 fname
    character*256 fullpath

129 format('Ek_total_z_',i0,'.dat')

    write (fname,129)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=29,file=fullpath,status='unknown',iostat=ierror)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))z
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))particle_count_z(:,1)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))particle_count_z(:,2)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))ek_total_z(:,1,1)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))ek_total_z(:,1,2)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))ek_total_z(:,1,3)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))ek_total_z(:,2,1)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))ek_total_z(:,2,2)
    write (29,hypic_runtime_format(nz,"(e12.5,' ')"))ek_total_z(:,2,3)
    close(29)
end subroutine record_profile_Ek_total_z

subroutine record_profile_ion_rz
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath
    integer*4 :: ip_rec

323 format(8(e12.5,' '))
123 format('ion_rz_',i0,'.dat')

    write (fname,123)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=23,file=fullpath,status='unknown',iostat=ierror)
    do ip_rec=1,n_active
        write (23,323)sqrt(x(ip_rec,1)**2+x(ip_rec,2)**2), &
            & x(ip_rec,3), &
            & v(ip_rec,1), &
            & v(ip_rec,2), &
            & v(ip_rec,3), &
            & t-life_and_ek(ip_rec,1), &
            & life_and_ek(ip_rec,2), &
            & particle_weight_ratio(ip_rec)
    enddo
    close(23)
end subroutine record_profile_ion_rz

subroutine record_profile_density_Es_2D
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath

124 format('density_Es_2D_',i0,'.dat')

    write (fname,124)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=24,file=fullpath,status='unknown',iostat=ierror)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))density_2D
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))Es_2D(:,:,1)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))Es_2D(:,:,2)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))Ek_ion_2D
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))te_2D
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))u_mhd(1:nr,1:nz,1)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))u_mhd(1:nr,1:nz,2)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))ni
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))te_mhd
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))Q_ie(1:nr,1:nz)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))u_pic(1:nr,1:nz,1)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))u_pic(1:nr,1:nz,2)
    write (24,hypic_runtime_format(nr,"(e12.5,' ')"))density_2D*n_macro*Ek_ion_2D/(1.5*1e3)*tau_E_ave !triple_product
    close(24)
end subroutine record_profile_density_Es_2D

subroutine record_profile_Erf_all_m
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath

125 format('Erf_all_m_',i0,'.dat')

    write (fname,125)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=25,file=fullpath,status='unknown',iostat=ierror)
    do m=m_start,m_end
        do itp=1,3
            write (25,hypic_runtime_format(nr,"(e12.5,' ')"))real(e_output(m,1:nr,1:nz,itp))
            write (25,hypic_runtime_format(nr,"(e12.5,' ')"))imag(e_output(m,1:nr,1:nz,itp))
        enddo
    enddo
    close(25)
end subroutine record_profile_Erf_all_m

subroutine record_profile_xv_loss
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath

126 format('xv_loss_',i0,'.dat')

    write (fname,126)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=26,file=fullpath,status='unknown',iostat=ierror)
    write (26,hypic_runtime_format(np_loss_rec,"(e12.5,' ')"))xv_loss
    close(26)
end subroutine record_profile_xv_loss

subroutine record_profile_dielectric_stat
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath
    integer*4 :: i_comp

127 format('dielectric_stat_',i0,'.dat')

    write (fname,127)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=27,file=fullpath,status='unknown',iostat=ierror)
    do i_comp=1,7
        write (27,hypic_runtime_format(nr,"(e12.5,' ')"))nu_depo_in_FDFD(:,:,i_comp)
    enddo
    do i_comp=1,4
        write (27,hypic_runtime_format(nr,"(e12.5,' ')"))t_in_dielectric(:,:,i_comp)
    enddo
    ! Effective smoothed macro-particle occupancy used to decide whether the
    ! dynamic drift/temperature closure is statistically populated.
    write (27,hypic_runtime_format(nr,"(e12.5,' ')"))n_depo
    ! Time-average of the instantaneous Kish effective CIC population.  This
    ! deliberately does not count repeated RF-phase observations as independent.
    write (27,hypic_runtime_format(nr,"(e12.5,' ')"))n_eff_depo
    close(27)
end subroutine record_profile_dielectric_stat

subroutine record_profile_deposition
    use hypic_formats, only: hypic_runtime_format
    USE the_whole_varibles
    implicit none
    character*30 fname
    character*256 fullpath
    integer*4 :: i_species,m_rec

128 format('deposition_',i0,'.dat')

    write (fname,128)ifig
    fullpath=trim(outputDir)//trim(fname)
    open (unit=28,file=fullpath,status='unknown',iostat=ierror)
    do i_species=1,2
        do m_rec=m_start,m_end
            write (28,hypic_runtime_format(nr,"(e12.5,' ')"))power_depo_species_m(:,:,i_species,m_rec)
        enddo
    enddo
    close(28)
end subroutine record_profile_deposition

subroutine record_dev_FDFD
    use the_whole_varibles
    implicit none

    ifig=0
    call record_profile_plasma
    call record_profile_Erf_all_m
    call record_profile_dielectric_stat
    if(rec_deposition==1)call record_profile_deposition
    ! stop
end subroutine record_dev_FDFD


subroutine find_Ek_1D(density_x,ek_x) !,x_p,v_innz,np_max,z,
    USE the_whole_varibles
    implicit none
    !integer::np_max,nzip,
    integer::ix1,ix2,I_x,i_comp
    real*8::ek_x(1:nz,1:3),density_x(1:nz) !,x_p(np_max),v_in(1:np_max,1:3),z(1:nz)dz,
    real*8::xtp,s1,s2,min_x,dx_tp1,dx_tp2
    ek_x=0.
    density_x=1e-5

    do ip=1,n_active
        xtp=x(ip,3)
        I_x=minloc(abs(xtp-z),1);
        min_x=xtp-z(I_x);
        if (min_x<0)then
            ix1=I_x-1;
            ix2=I_x;
        else
            ix1=I_x;
            ix2=I_x+1;
        endif
        if(ix1<1)ix1=1
        if(ix2>nz)ix2=nz
        dx_tp1=abs(xtp-z(ix1)); !note abs()
        s1=dx_tp1/dz;
        s2=1.-s1;

        ek_x(ix1,1:3)=ek_x(ix1,1:3)+particle_weight_ratio(ip)*s2*mass_q_i_05*v(ip,1:3)**2
        ek_x(ix2,1:3)=ek_x(ix2,1:3)+particle_weight_ratio(ip)*s1*mass_q_i_05*v(ip,1:3)**2
        density_x(ix1)=density_x(ix1)+particle_weight_ratio(ip)*s2
        density_x(ix2)=density_x(ix2)+particle_weight_ratio(ip)*s1
    enddo
    do ix1=1,3
        ek_x(:,ix1)=ek_x(:,ix1)/density_x
    enddo
    density_x=density_x/(pi*rp**2*dz)
end subroutine find_Ek_1D

subroutine find_Ek_1D_new(density_x,ek_x,acc_number,trigger) !,x_p,v_innz,np_max,z,
    USE the_whole_varibles
    implicit none
    !integer::np_max,nzip,
    integer::ix1,ix2,I_x,i_comp
    real*8::ek_x(1:nz,1:3),density_x(1:nz) !,x_p(np_max),v_in(1:np_max,1:3),z(1:nz)dz,
    real*8::ek_x_inter(1:nz,1:3),density_x_inter(1:nz)
    real*8::xtp,s1,s2,min_x,dx_tp1,dx_tp2
    integer*4 :: acc_number,trigger
    
    if(trigger == 1) then
    
    acc_number=acc_number+1
    
    ek_x_inter=0.
    density_x_inter=1e-5

    do ip=1,n_active
        xtp=x(ip,3)
        I_x=minloc(abs(xtp-z),1);
        min_x=xtp-z(I_x);
        if (min_x<0)then
            ix1=I_x-1;
            ix2=I_x;
        else
            ix1=I_x;
            ix2=I_x+1;
        endif
        if(ix1<1)ix1=1
        if(ix2>nz)ix2=nz
        dx_tp1=abs(xtp-z(ix1)); !note abs()
        s1=dx_tp1/dz;
        s2=1.-s1;

        ek_x_inter(ix1,1:3)=ek_x_inter(ix1,1:3)+particle_weight_ratio(ip)*s2*mass_q_i_05*v(ip,1:3)**2
        ek_x_inter(ix2,1:3)=ek_x_inter(ix2,1:3)+particle_weight_ratio(ip)*s1*mass_q_i_05*v(ip,1:3)**2
        density_x_inter(ix1)=density_x_inter(ix1)+particle_weight_ratio(ip)*s2
        density_x_inter(ix2)=density_x_inter(ix2)+particle_weight_ratio(ip)*s1
    enddo
    do ix1=1,3
        ek_x_inter(:,ix1)=ek_x_inter(:,ix1)/density_x_inter
    enddo
    density_x_inter=density_x_inter/(pi*rp**2*dz)
    
    ek_x=ek_x+ek_x_inter
    density_x=density_x+density_x_inter
    
    endif
end subroutine find_Ek_1D_new

subroutine find_Ek_total_1D(particle_count_x,ek_total_x)
    USE the_whole_varibles
    implicit none
    real*8 :: particle_count_x(1:nz,1:2),ek_total_x(1:nz,1:2,1:3)

    particle_count_x=0.
    ek_total_x=0.
    call accumulate_Ek_total_1D(particle_count_x,ek_total_x)
end subroutine find_Ek_total_1D

subroutine find_Ek_total_1D_new(particle_count_x,ek_total_x,trigger)
    USE the_whole_varibles
    implicit none
    real*8 :: particle_count_x(1:nz,1:2),ek_total_x(1:nz,1:2,1:3)
    real*8 :: particle_count_inter(1:nz,1:2),ek_total_inter(1:nz,1:2,1:3)
    integer*4 :: trigger

    if(trigger == 1) then
        particle_count_inter=0.
        ek_total_inter=0.
        call accumulate_Ek_total_1D(particle_count_inter,ek_total_inter)
        particle_count_x=particle_count_x+particle_count_inter
        ek_total_x=ek_total_x+ek_total_inter
    endif
end subroutine find_Ek_total_1D_new

subroutine accumulate_Ek_total_1D(particle_count_x,ek_total_x)
    USE the_whole_varibles
    implicit none
    integer::ix1,ix2,I_x,dir_idx
    real*8 :: particle_count_x(1:nz,1:2),ek_total_x(1:nz,1:2,1:3)
    real*8::xtp,s1,s2,min_x,dx_tp1,ekz,ekxy,ekt

    do ip=1,n_active
        xtp=x(ip,3)
        I_x=minloc(abs(xtp-z),1);
        min_x=xtp-z(I_x);
        if (min_x<0)then
            ix1=I_x-1;
            ix2=I_x;
        else
            ix1=I_x;
            ix2=I_x+1;
        endif
        if(ix1<1)ix1=1
        if(ix2>nz)ix2=nz
        dx_tp1=abs(xtp-z(ix1)); !note abs()
        s1=dx_tp1/dz;
        s2=1.-s1;

        if(v(ip,3)>=0.D0)then
            dir_idx=1
        else
            dir_idx=2
        endif

        ekz=mass_q_i_05*v(ip,3)**2
        ekxy=mass_q_i_05*(v(ip,1)**2+v(ip,2)**2)
        ekt=ekxy+ekz

        particle_count_x(ix1,dir_idx)=particle_count_x(ix1,dir_idx)+particle_weight_ratio(ip)*s2
        particle_count_x(ix2,dir_idx)=particle_count_x(ix2,dir_idx)+particle_weight_ratio(ip)*s1
        ek_total_x(ix1,dir_idx,1)=ek_total_x(ix1,dir_idx,1)+particle_weight_ratio(ip)*s2*ekz
        ek_total_x(ix2,dir_idx,1)=ek_total_x(ix2,dir_idx,1)+particle_weight_ratio(ip)*s1*ekz
        ek_total_x(ix1,dir_idx,2)=ek_total_x(ix1,dir_idx,2)+particle_weight_ratio(ip)*s2*ekxy
        ek_total_x(ix2,dir_idx,2)=ek_total_x(ix2,dir_idx,2)+particle_weight_ratio(ip)*s1*ekxy
        ek_total_x(ix1,dir_idx,3)=ek_total_x(ix1,dir_idx,3)+particle_weight_ratio(ip)*s2*ekt
        ek_total_x(ix2,dir_idx,3)=ek_total_x(ix2,dir_idx,3)+particle_weight_ratio(ip)*s1*ekt
    enddo
end subroutine accumulate_Ek_total_1D

subroutine start_ftime
    USE the_whole_varibles
    implicit none
    call date_and_time(timefunc_char(1,1),timefunc_char(2,1), timefunc_char(3,1), timefunc_int(:,1))
end subroutine start_ftime

subroutine end_ftime
    USE the_whole_varibles
    implicit none
    call date_and_time(timefunc_char(1,2),timefunc_char(2,2), timefunc_char(3,2), timefunc_int(:,2))
    timefunc_int_real=real(timefunc_int)
    tp1=(timefunc_int_real(2,1)-1)*30.*24.*60.*60.+(timefunc_int_real(3,1)-1)*24.*60.*60.+timefunc_int_real(5,1)*60.*60.+ &
        &                timefunc_int_real(6,1)*60.+timefunc_int_real(7,1)+timefunc_int_real(8,1)*1e-3
    tp2=(timefunc_int_real(2,2)-1)*30.*24.*60.*60.+(timefunc_int_real(3,2)-1)*24.*60.*60.+timefunc_int_real(5,2)*60.*60.+ &
        &                timefunc_int_real(6,2)*60.+timefunc_int_real(7,2)+timefunc_int_real(8,2)*1e-3
    time_run=(tp2-tp1)/60.
    date_time=timefunc_int
end subroutine end_ftime



subroutine find_func_cputime_1_of_2
    USE the_whole_varibles
    implicit none
    call CPU_TIME(time_diff(1))
end subroutine find_func_cputime_1_of_2

subroutine find_func_cputime_2_of_2(time_used)
    USE the_whole_varibles
    implicit none
    real*8 time_used
    call CPU_TIME(time_diff(2))
    time_used=time_used+time_diff(2)-time_diff(1)
end subroutine find_func_cputime_2_of_2
