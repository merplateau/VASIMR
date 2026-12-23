subroutine interp_position(n_len,pdf_x,x_grid,x_out)
    implicit none
    integer::n_bef,n_len
    real*8::rand_0_1,x_out,pdf_x(1:n_len),x_grid(1:n_len)
    integer::I_x,ix_bef1,ix_bef2
    real*8::s1,s2,min_x,dx_tp1,dx_tp2

    call random_number(rand_0_1)
    I_x=minloc(abs(rand_0_1-pdf_x),1);
    min_x=rand_0_1-pdf_x(I_x);
    if (min_x<0)then
        ix_bef1=I_x-1;
        ix_bef2=I_x;
    else
        ix_bef1=I_x;
        ix_bef2=I_x+1;
    endif

    if(ix_bef1<1)then
        ix_bef1=1
        ix_bef2=2
    elseif(ix_bef2>n_len)then
        ix_bef2=n_len
        ix_bef1=ix_bef2-1
    endif

    dx_tp1=rand_0_1-pdf_x(ix_bef1);
    dx_tp2=pdf_x(ix_bef2)-rand_0_1;
    s1=dx_tp1/(dx_tp1+dx_tp2);
    s2=1.-s1;
    x_out=s2*x_grid(ix_bef1)+s1*x_grid(ix_bef2);
    continue
end subroutine interp_position


subroutine interp_position_from_plane(n_len,pdf_x,x_grid,i_start,x_out)
    implicit none
    integer, intent(in) :: n_len,i_start
    real*8, intent(in) :: pdf_x(1:n_len),x_grid(1:n_len)
    real*8, intent(out) :: x_out
    integer :: i_active,i_upper,i_lower,n_active_z
    real*8 :: rand_0_1,cdf_start,cdf_span,cdf_width,sample_fraction
    real*8 :: pdf_active(1:n_len-i_start+1)

    ! Conditional inversion of the existing axial CDF on [i_start,n_len].
    ! Values above one are legacy sentinels marking the end of compact support;
    ! cap them before shifting and renormalising the downstream sub-CDF.
    n_active_z=n_len-i_start+1
    if(i_start<1 .or. i_start>=n_len)then
        write(*,*) 'FATAL ERROR: invalid initial-particle injection-plane index.'
        write(*,*) 'i_start, n_len = ',i_start,n_len
        error stop 73
    endif
    cdf_start=max(0.0d0,min(1.0d0,pdf_x(i_start)))
    cdf_span=1.0d0-cdf_start
    if(cdf_span<=100.0d0*epsilon(1.0d0))then
        write(*,*) 'FATAL ERROR: initial density CDF has no support downstream of the injection plane.'
        write(*,*) 'i_start, z_start, CDF_start = ',i_start,x_grid(i_start),cdf_start
        error stop 73
    endif

    do i_active=1,n_active_z
        pdf_active(i_active)=(max(cdf_start,min(1.0d0,pdf_x(i_start+i_active-1)))-cdf_start)/cdf_span
    enddo
    pdf_active(1)=0.0d0
    pdf_active(n_active_z)=1.0d0

    ! Use exactly one random variate, as the legacy full-domain inversion does,
    ! while explicitly skipping zero-probability plateaus in the conditional CDF.
    call random_number(rand_0_1)
    i_upper=2
    do while(i_upper<n_active_z .and. pdf_active(i_upper)<=rand_0_1)
        i_upper=i_upper+1
    enddo
    do while(i_upper<n_active_z .and. &
        pdf_active(i_upper)-pdf_active(i_upper-1)<=tiny(1.0d0))
        i_upper=i_upper+1
    enddo
    i_lower=i_upper-1
    cdf_width=pdf_active(i_upper)-pdf_active(i_lower)
    if(cdf_width<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: downstream initial-density CDF is not invertible.'
        write(*,*) 'indices, CDF values = ',i_lower,i_upper,pdf_active(i_lower),pdf_active(i_upper)
        error stop 73
    endif
    sample_fraction=max(0.0d0,min(1.0d0,(rand_0_1-pdf_active(i_lower))/cdf_width))
    x_out=(1.0d0-sample_fraction)*x_grid(i_start+i_lower-1) &
        +sample_fraction*x_grid(i_start+i_upper-1)
end subroutine interp_position_from_plane


subroutine interp_radial_position(n_len,pdf_r,r_grid,r_out)
    implicit none
    integer, intent(in) :: n_len
    real*8, intent(in) :: pdf_r(1:n_len),r_grid(1:n_len)
    real*8, intent(out) :: r_out
    integer :: i_upper,i_lower
    real*8 :: rand_0_1,cdf_width,shell_fraction,r2_sample

    ! pdf_r stores annular probabilities.  Linear interpolation in r would be
    ! uniform in radius inside each shell and would therefore overpopulate its
    ! inner part.  Inverting r**2 makes the conditional sample uniform in area
    ! while consuming exactly the same one random number as interp_position.
    call random_number(rand_0_1)
    i_upper=2
    do while(i_upper<n_len .and. pdf_r(i_upper)<=rand_0_1)
        i_upper=i_upper+1
    enddo
    i_lower=i_upper-1
    cdf_width=pdf_r(i_upper)-pdf_r(i_lower)
    if(cdf_width<=tiny(1.0d0))then
        write(*,*) 'FATAL ERROR: radial source CDF is not strictly increasing at sampled shell.'
        write(*,*) 'indices, CDF values = ',i_lower,i_upper,pdf_r(i_lower),pdf_r(i_upper)
        error stop 72
    endif
    shell_fraction=max(0.0d0,min(1.0d0,(rand_0_1-pdf_r(i_lower))/cdf_width))
    r2_sample=r_grid(i_lower)**2+shell_fraction*(r_grid(i_upper)**2-r_grid(i_lower)**2)
    r_out=sqrt(max(r2_sample,0.0d0))
end subroutine interp_radial_position


subroutine normalize_active_cic(ir1,iz1,w11,w21,w22,w12,valid)
    USE the_whole_varibles
    implicit none
    integer, intent(in) :: ir1,iz1
    real*8, intent(inout) :: w11,w21,w22,w12
    logical, intent(out) :: valid
    real*8 :: weight_sum

    valid=.false.
    if(ir1<1 .or. ir1>=nr .or. iz1<1 .or. iz1>=nz)return
    if(iswitch_wall_expansion/=2)then
        valid=.true.
        return
    endif
    ! Preserve the exact legacy arithmetic when all four nodes are active.
    if(plasma_active_mask(ir1,iz1) .and. plasma_active_mask(ir1+1,iz1) .and. &
        plasma_active_mask(ir1+1,iz1+1) .and. plasma_active_mask(ir1,iz1+1))then
        valid=.true.
        return
    endif
    if(.not.plasma_active_mask(ir1,iz1))w11=0.0d0
    if(.not.plasma_active_mask(ir1+1,iz1))w21=0.0d0
    if(.not.plasma_active_mask(ir1+1,iz1+1))w22=0.0d0
    if(.not.plasma_active_mask(ir1,iz1+1))w12=0.0d0
    weight_sum=w11+w21+w22+w12
    if(weight_sum<=tiny(1.0d0))return
    w11=w11/weight_sum
    w21=w21/weight_sum
    w22=w22/weight_sum
    w12=w12/weight_sum
    valid=.true.
end subroutine normalize_active_cic


subroutine particles_initialization
    USE the_whole_varibles
    implicit none
    integer*4, allocatable :: nseed(:)
    integer :: seed_size
    real*8::rand_0_1,rand_1_1,xtp,ytp,rtp,th_tp
    real*8::vr_tp,vx_tp,vy_tp,vz_tp,br_tp,bz_tp,b0_tp,sinth_b0,costh_b0
    real*8::ztp,vz_ll,coeff_vx,hara_radial_weight_ratio

    call RANDOM_SEED(size=seed_size)
    allocate(nseed(seed_size))
    nseed=123456
    call RANDOM_SEED(put=nseed)
    deallocate(nseed)

    !change the seed for the pseudorandom number generator.
    !Uncomment and simulation won't repeat absolutly run to run.
    !call RANDOM_SEED()

    coeff_vx=1;
    particle_id_counter=0
    ip=1
    do while (ip<=n_active)
        !use PDF and random number to generate specific particle distribution

        call interp_radial_position(nr,pdf_ne_r_sample,r,rtp)
        if(pic_initial_beam_fill==1)then
            call random_number(rand_0_1)
            ztp=z_inject_plane+rand_0_1*pic_axial_length
        elseif(iz_inject_plane==1)then
            ! Preserve the legacy zs-source path, including call order and RNG
            ! consumption, so z_inject_plane=zs remains bitwise comparable.
            call interp_position(nz,pdf_ne_z,z,ztp)
        else
            call interp_position_from_plane(nz,pdf_ne_z,z,iz_inject_plane,ztp)
        endif

        if(rtp<0)rtp=abs(rtp)
        if((iswitch_wall_expansion/=2 .and. rtp<rp) .or. &
            (iswitch_wall_expansion==2 .and. particle_inside_wall(rtp,0.0d0,ztp)))then
            call random_number(rand_0_1)
            th_tp=2*pi*rand_0_1
            xtp=rtp*cos(th_tp);
            ytp=rtp*sin(th_tp);

            if(ztp<zs)ztp=2*zs-ztp
            if(ztp>zd)ztp=2*zd-ztp

            x(ip,1)=xtp
            x(ip,2)=ytp
            x(ip,3)=ztp
            if(inlet_shape==1)then
                particle_weight_ratio(ip)=hara_radial_weight_ratio((0.5d0+int(rtp/dr))*dr)
            else
                particle_weight_ratio(ip)=hara_radial_weight_ratio(rtp)
            endif

            ! A volume sample uses a Maxwellian, while the inlet sampler
            ! weights the axial distribution by crossing speed.
            call set_initial_particle_velocity(ip)
            t_np(ip)=0.0d0
            life_and_ek(ip,1)=0.0d0
            life_and_ek(ip,2)=mass_q_i_05*sum(v(ip,1:3)**2)
            particle_id_counter=particle_id_counter+1
            particle_id(ip)=particle_id_counter
            particle_origin(ip)=0
            mirror_passed(ip)=0
            mirror_predicted_pass(ip)=0
            mirror_turn_state(ip)=0
            mirror_pre_diag_work(ip,1:3)=0.0d0
            vz_inject(ip)=v(ip,3)
            x_previous(ip,1:3)=x(ip,1:3)

            !np_max=np_max+1
            ip=ip+1;
        endif
    end do
    ! Wall rejection changes the mean initial importance weight. Conserve
    ! the mask-integrated prefill inventory without rescaling later births.
    if(inlet_shape==1.and.radial_weighting_mode==1.and.n_active>0)then
        particle_weight_ratio(1:n_active)=particle_weight_ratio(1:n_active)* &
            (ntar_set/sum(particle_weight_ratio(1:n_active)))
    endif
    !x_e=x
    np_e=n_active
    if(pic_initial_beam_fill==1.and.iswitch_log==1)call record_initial_beam_fill

    continue
end subroutine particles_initialization

subroutine set_initial_particle_velocity(ip_set)
    USE the_whole_varibles
    implicit none
    integer*4 :: ip_set,i_comp
    real*8 :: normal_radius,normal_phase,thermal_speed(3)

    thermal_speed=vi_ex
    if(pic_initial_beam_fill==1)thermal_speed=(/vi_ex_inj_perp,vi_ex_inj_perp,vi_ex_inj_para/)
    do i_comp=1,3
        call random_number(tp1)
        call random_number(tp2)
        tp1=max(tp1,tiny(1.0d0))
        normal_radius=sqrt(-2.0d0*log(tp1))
        normal_phase=2.0d0*pi*tp2
        ! The cosine/sine Box-Muller pair gives two independent standard
        ! normals without advancing the RNG stream.  Reusing one normal made
        ! paired ion/electron velocities perfectly correlated and biased MCC.
        v(ip_set,i_comp)=thermal_speed(i_comp)*normal_radius*cos(normal_phase)
        v_e(ip_set,i_comp)=ve_ex*normal_radius*sin(normal_phase)
    enddo
    v(ip_set,3)=v(ip_set,3)+vz0
end subroutine set_initial_particle_velocity

subroutine record_initial_beam_fill
    use the_whole_varibles,only:n_active,iz_inject_plane,nz,dz,z_inject_plane,x,v, &
        particle_weight_ratio,n_macro,mi,qe_abs,outputDir
    implicit none
    integer::p,cell,unit,axial_count(iz_inject_plane:nz-1)
    real*8::weight,weight_sum,mean_velocity(3),mean_square(3),temperature(3)

    axial_count=0
    weight_sum=0d0;mean_velocity=0d0;mean_square=0d0
    do p=1,n_active
        cell=min(nz-1,iz_inject_plane+int((x(p,3)-z_inject_plane)/dz))
        axial_count(cell)=axial_count(cell)+1
        weight=particle_weight_ratio(p)
        weight_sum=weight_sum+weight
        mean_velocity=mean_velocity+weight*v(p,:)
        mean_square=mean_square+weight*v(p,:)**2
    enddo
    mean_velocity=mean_velocity/weight_sum
    temperature=mi/qe_abs*max(0d0,mean_square/weight_sum-mean_velocity**2)
    open(newunit=unit,file=trim(outputDir)//'1pic_initial_beam.dat',status='new')
    write(unit,'(a,i0)')'macro_particles=',n_active
    write(unit,'(a,i0)')'occupied_axial_cells=',count(axial_count>0)
    write(unit,'(a,i0)')'minimum_axial_cell_count=',minval(axial_count)
    write(unit,'(a,es24.16e3)')'physical_ions=',weight_sum*n_macro
    write(unit,'(a,es24.16e3)')'z_min_m=',minval(x(1:n_active,3))
    write(unit,'(a,es24.16e3)')'z_max_m=',maxval(x(1:n_active,3))
    write(unit,'(a,es24.16e3)')'axial_drift_mps=',mean_velocity(3)
    write(unit,'(a,es24.16e3)')'T_parallel_eV=',temperature(3)
    write(unit,'(a,es24.16e3)')'T_perp_eV=',0.5d0*sum(temperature(1:2))
    close(unit)
end subroutine record_initial_beam_fill

subroutine set_particle_velocity(ip_set)
    USE the_whole_varibles
    implicit none
    integer*4 :: ip_set
    real*8 :: normal_radius,normal_phase

    call random_number(tp1)
    call random_number(tp2)
    tp1=max(tp1,tiny(1.0d0))
    normal_radius=sqrt(-2.0d0*log(tp1))
    normal_phase=2.0d0*pi*tp2
    !v(ip_set,1)=vi_ex*tp3
    v(ip_set,1)=vi_ex_inj_perp*normal_radius*cos(normal_phase)
    v_e(ip_set,1)=ve_ex*normal_radius*sin(normal_phase)

    call random_number(tp1)
    call random_number(tp2)
    tp1=max(tp1,tiny(1.0d0))
    normal_radius=sqrt(-2.0d0*log(tp1))
    normal_phase=2.0d0*pi*tp2
    !v(ip_set,2)=vi_ex*tp3
    v(ip_set,2)=vi_ex_inj_perp*normal_radius*cos(normal_phase)
    v_e(ip_set,2)=ve_ex*normal_radius*sin(normal_phase)

    ! Electrons remain a volume Maxwellian proxy.  Ions crossing a plane must
    ! instead be sampled from v_z f(v_z), not from a merely truncated f(v_z).
    call random_number(tp1)
    call random_number(tp2)
    tp1=max(tp1,tiny(1.0d0))
    tp3=sqrt(-2*log(tp1))*cos(2*pi*tp2)
    v_e(ip_set,3)=ve_ex*tp3
    call sample_inlet_flux_vz(v(ip_set,3))
end subroutine set_particle_velocity

subroutine sample_inlet_flux_vz(vz_sample)
    USE the_whole_varibles
    implicit none
    real*8, intent(out) :: vz_sample
    integer*4 :: i_bisect
    real*8 :: rand_0_1,v_low,v_high,v_mid,y,a,cdf_numerator,target
    real*8 :: sigma_parallel,flux_speed,phi_a,erf_a

    sigma_parallel=vi_ex_inj_para
    if(sigma_parallel<=tiny(1.0d0))then
        vz_sample=vz0
        return
    endif

    a=vz0/sigma_parallel
    phi_a=exp(-0.5d0*a*a)/sqrt(2.0d0*pi)
    erf_a=erf(a/sqrt(2.0d0))
    flux_speed=vz0*0.5d0*(1.0d0+erf_a)+sigma_parallel*phi_a
    call random_number(rand_0_1)
    target=rand_0_1*flux_speed
    v_low=0.0d0
    v_high=max(vz0+12.0d0*sigma_parallel,12.0d0*sigma_parallel)

    do i_bisect=1,60
        v_mid=0.5d0*(v_low+v_high)
        y=(v_mid-vz0)/sigma_parallel
        cdf_numerator=0.5d0*vz0*(erf(y/sqrt(2.0d0))+erf_a) &
            +sigma_parallel*(phi_a-exp(-0.5d0*y*y)/sqrt(2.0d0*pi))
        if(cdf_numerator<target)then
            v_low=v_mid
        else
            v_high=v_mid
        endif
    enddo
    vz_sample=0.5d0*(v_low+v_high)
end subroutine sample_inlet_flux_vz


!subroutine particles_inject
    !USE the_whole_varibles
    !implicit none
    !integer::ip_inj
    !real*8::rand_0_1,rtp
    !!real*8::vr_tp,vx_tp,vy_tp,vz_tp,br_tp,bz_tp,b0_tp,sinth_b0,costh_b0
    !!real*8::ztp,vz_ll
    !
    !call find_func_cputime_1_of_2  !-------------------1/2
    !
    !!change the seed for the pseudorandom number generator.
    !!Uncomment and simulation won't repeat absolutly run to run.
    !!call RANDOM_SEED()
    !
    !!inject ion
    !ip_inj=0
    !num_inject=np_max-np_max
    !do while (ip_inj<num_inject)
    !    !call random_number(rand_0_1)
    !    call interp_position(nrp,pdf_ne_source_r,r_particle_inj,rtp)
    !    if(rtp<0)rtp=abs(rtp)
    !    if(rtp<rp)then
    !        ip_inj=ip_inj+1
    !        np_max=np_max+1
    !        ip=np_max;
    !        if( np_max>np_max) exit
    !        call injection_sub(rtp,x(ip,1:3),v(ip,1:3),vi_ex)
    !    endif
    !end do
    !N_inject_particles=num_inject
    !
    !call find_func_cputime_2_of_2(func_time(1))  !-----2/2
!end subroutine particles_inject

subroutine injection_sub(rtp,x3,v3,v_ex)
    USE the_whole_varibles
    implicit none
    real*8:: x3(1:3),v3(1:3),v_ex
    real*8::rand_0_1,xtp,ytp,ztp,rtp,th_tp


    call random_number(rand_0_1)
    th_tp=2*pi*rand_0_1
    xtp=rtp*cos(th_tp);
    ytp=rtp*sin(th_tp);

    !call random_number(rand_0_1)
    call interp_position(nz,pdf_ne_source_z,z,ztp)
    if(ztp<zs)ztp=2*zs-ztp
    if(ztp>zd)ztp=2*zd-ztp

    x3(1)=xtp
    x3(2)=ytp
    x3(3)=ztp

    call random_number(tp1)
    call random_number(tp2)
    tp3=sqrt(-2*log(tp1))*cos(2*pi*tp2)
    v3(1)=v_ex*tp3

    call random_number(tp1)
    call random_number(tp2)
    tp3=sqrt(-2*log(tp1))*cos(2*pi*tp2)
    v3(2)=v_ex*tp3

    call random_number(tp1)
    call random_number(tp2)
    tp3=sqrt(-2*log(tp1))*cos(2*pi*tp2)
    v3(3)=v_ex*tp3+vz0
end subroutine injection_sub

! Use the same shell weight as configure_radial_importance_cdf.
! Its inverse-probability correction is constant within each area-uniform shell.
subroutine mapped_birth_weight(radius,weight)
    use the_whole_varibles
    implicit none
    real*8,intent(in)::radius
    real*8,intent(out)::weight
    integer :: j,u
    integer,save :: births=0
    real*8,allocatable,save :: counts(:)
    real*8 :: hara_radial_weight_ratio,cumulative
    j=min(nrp_source,2+int(radius/dr))
    weight=hara_radial_weight_ratio(0.5d0*(r_particle_inj(j-1)+r_particle_inj(j)))
    if(iswitch_log/=1.or.births>=100000)return
    if(.not.allocated(counts))allocate(counts(nrp_source),source=0d0)
    counts(j)=counts(j)+weight
    births=births+1
    if(births/=100000)return
    open(newunit=u,file=trim(outputDir)//'1inlet_sampling.dat',status='replace',action='write')
    write(u,'(a)')'# First 100000 births: radius_m density_m-3 target_CDF importance_CDF weighted_CDF shell_weight'
    cumulative=0d0
    do j=1,nrp_source
        cumulative=cumulative+counts(j)
        write(u,'(6es24.15e3)')r_particle_inj(j),inlet_background_density+ &
            (n0_set-inlet_background_density)*inlet_profile(r_particle_inj(j)), &
            pdf_ne_source_r(j),pdf_ne_source_r_sample(j),cumulative/sum(counts),counts(j)
    enddo
    close(u)
    deallocate(counts)
end subroutine mapped_birth_weight

subroutine injection_inlet_sub(ip_set)
    USE the_whole_varibles
    implicit none
    integer*4 :: ip_set
    real*8 :: rand_0_1, rtp, th_tp, birth_time, v_parallel_source
    real*8 :: hara_radial_weight_ratio

    call interp_radial_position(nrp_source,pdf_ne_source_r_sample,r_particle_inj,rtp)
    if(rtp<0)rtp=abs(rtp)

    call random_number(rand_0_1)
    th_tp=2*pi*rand_0_1
    x(ip_set,1)=rtp*cos(th_tp)
    x(ip_set,2)=rtp*sin(th_tp)
    if(inlet_shape==1)then
        call mapped_birth_weight(rtp,particle_weight_ratio(ip_set))
    else
        particle_weight_ratio(ip_set)=hara_radial_weight_ratio(rtp)
    endif

    call set_particle_velocity(ip_set)
    ! Births are uniform over the current step.  The mover advances a newborn
    ! only from its own birth time to t; this avoids both a synchronous sheet at
    ! the inlet and the legacy double advance (random inlet layer plus full dt).
    call random_number(rand_0_1)
    birth_time=t-dt+dt*rand_0_1
    x(ip_set,3)=z_inject_plane

    t_np(ip_set)=birth_time
    particle_id_counter=particle_id_counter+1
    particle_id(ip_set)=particle_id_counter
    particle_origin(ip_set)=1
    mirror_passed(ip_set)=merge(1,0,z_inject_plane>=mirror_diagnostic_z)
    mirror_turn_state(ip_set)=0
    mirror_pre_diag_work(ip_set,1:3)=0.0d0
    vz_inject(ip_set)=v(ip_set,3)
    x_previous(ip_set,1:3)=x(ip_set,1:3)
    life_and_ek(ip_set,1)=birth_time
    life_and_ek(ip_set,2)=mass_q_i_05*sum(v(ip_set,1:3)**2)
    Ek_inject_tol=Ek_inject_tol+particle_weight_ratio(ip_set)*life_and_ek(ip_set,2)
    perf_inject_energy_eV=perf_inject_energy_eV+particle_weight_ratio(ip_set)*life_and_ek(ip_set,2)
    perf_inject_momentum_z=perf_inject_momentum_z+particle_weight_ratio(ip_set)*v(ip_set,3)
    perf_inject_count=perf_inject_count+particle_weight_ratio(ip_set)
    diag_injected_cum=diag_injected_cum+1_8
    call classify_mirror_prediction(ip_set,mirror_predicted_pass(ip_set),v_parallel_source)
    if(mirror_passed(ip_set)==0 .and. v_parallel_source>0.0d0)mirror_turn_state(ip_set)=1
    if(mirror_predicted_pass(ip_set)==1)then
        diag_predicted_pass_cum=diag_predicted_pass_cum+1_8
    endif
    if(mirror_passed(ip_set)==1)then
        diag_peak_pass_cum=diag_peak_pass_cum+1_8
        if(mirror_predicted_pass(ip_set)==1)then
            diag_pred_pass_actual_pass=diag_pred_pass_actual_pass+1_8
        else
            diag_pred_reflect_actual_pass=diag_pred_reflect_actual_pass+1_8
        endif
    endif
end subroutine injection_inlet_sub

subroutine find_downstream_vparallel(ip_test,v_parallel,bmag,valid)
    USE the_whole_varibles
    implicit none
    integer*4, intent(in) :: ip_test
    real*8, intent(out) :: v_parallel,bmag
    logical, intent(out) :: valid
    integer*4 :: ir1,ir2,iz1,iz2
    real*8 :: rloc,fr,fz,s1,s2,s3,s4,br,bz,costh,sinth
    real*8 :: bx,by,direction_sign

    valid=.false.
    v_parallel=0.0d0
    bmag=0.0d0
    if(isnan(x(ip_test,1)) .or. isnan(x(ip_test,2)) .or. isnan(x(ip_test,3)))return
    if(isnan(v(ip_test,1)) .or. isnan(v(ip_test,2)) .or. isnan(v(ip_test,3)))return
    rloc=sqrt(x(ip_test,1)**2+x(ip_test,2)**2)
    if(isnan(rloc))return
    if(rloc<r(1) .or. rloc>=r(nr) .or. x(ip_test,3)<z(1) .or. x(ip_test,3)>=z(nz))return
    ir1=int((rloc-r(1))/dr)+1
    iz1=int((x(ip_test,3)-z(1))/dz)+1
    ir2=ir1+1
    iz2=iz1+1
    if(ir1<1 .or. ir2>nr .or. iz1<1 .or. iz2>nz)return

    fr=max(0.0d0,min(1.0d0,(rloc-r(ir1))/dr))
    fz=max(0.0d0,min(1.0d0,(x(ip_test,3)-z(iz1))/dz))
    s1=fr*fz
    s2=fr*(1.0d0-fz)
    s3=(1.0d0-fr)*(1.0d0-fz)
    s4=(1.0d0-fr)*fz
    br=s3*b0_DC(ir1,iz1,1)+s1*b0_DC(ir2,iz2,1) &
        +s2*b0_DC(ir2,iz1,1)+s4*b0_DC(ir1,iz2,1)
    bz=s3*b0_DC(ir1,iz1,3)+s1*b0_DC(ir2,iz2,3) &
        +s2*b0_DC(ir2,iz1,3)+s4*b0_DC(ir1,iz2,3)
    bmag=sqrt(br*br+bz*bz)
    if(isnan(bmag) .or. bmag<=tiny(1.0d0))return
    if(abs(bz)<=1.0d-12*bmag)return
    if(rloc>1.0d-20)then
        costh=x(ip_test,1)/rloc
        sinth=x(ip_test,2)/rloc
    else
        costh=1.0d0
        sinth=0.0d0
    endif
    bx=br*costh
    by=br*sinth
    direction_sign=merge(1.0d0,-1.0d0,bz>=0.0d0)
    v_parallel=direction_sign*(v(ip_test,1)*bx+v(ip_test,2)*by+v(ip_test,3)*bz)/bmag
    if(isnan(v_parallel))return
    valid=.true.
end subroutine find_downstream_vparallel

subroutine classify_mirror_prediction(ip_set,predicted_pass,v_parallel_source)
    USE the_whole_varibles
    implicit none
    integer*4, intent(in) :: ip_set
    integer*4, intent(out) :: predicted_pass
    real*8, intent(out) :: v_parallel_source
    real*8 :: bmag,v_perp2
    logical :: valid

    predicted_pass=0
    call find_downstream_vparallel(ip_set,v_parallel_source,bmag,valid)
    if(.not.valid)return
    v_perp2=max(sum(v(ip_set,1:3)**2)-v_parallel_source*v_parallel_source,0.0d0)
    if(v_parallel_source>0.0d0 .and. v_parallel_source*v_parallel_source> &
        v_perp2*max(mirror_ratio_axis-1.0d0,0.0d0))predicted_pass=1
end subroutine classify_mirror_prediction

subroutine particle_segment_hits_baffle(ip_test,baffle_hit)
    USE the_whole_varibles
    implicit none
    integer*4, intent(in) :: ip_test
    logical, intent(out) :: baffle_hit
    real*8 :: rtp,baffle_half,lambda_hit,x_hit,y_hit,r_hit

    baffle_hit=.false.
    if(iswitch_particle_baffle/=1)return
    rtp=sqrt(x(ip_test,1)**2+x(ip_test,2)**2)
    baffle_half=0.5d0*dzBaffle
    if(abs(x(ip_test,3)-zBaffle)<=baffle_half .and. rtp>=rBaffle)baffle_hit=.true.
    if((x_previous(ip_test,3)-zBaffle)*(x(ip_test,3)-zBaffle)<=0.0d0 .and. &
        abs(x(ip_test,3)-x_previous(ip_test,3))>1.0d-30)then
        lambda_hit=(zBaffle-x_previous(ip_test,3))/(x(ip_test,3)-x_previous(ip_test,3))
        lambda_hit=max(0.0d0,min(1.0d0,lambda_hit))
        x_hit=x_previous(ip_test,1)+lambda_hit*(x(ip_test,1)-x_previous(ip_test,1))
        y_hit=x_previous(ip_test,2)+lambda_hit*(x(ip_test,2)-x_previous(ip_test,2))
        r_hit=sqrt(x_hit*x_hit+y_hit*y_hit)
        if(r_hit>=rBaffle)baffle_hit=.true.
    endif
end subroutine particle_segment_hits_baffle

pure subroutine particle_segment_plane_wall_test(ip_test,z_plane,inside_at_plane)
    USE the_whole_varibles
    implicit none
    integer*4, intent(in) :: ip_test
    real*8, intent(in) :: z_plane
    logical, intent(out) :: inside_at_plane
    real*8 :: dz_segment,lambda_hit,x_hit,y_hit

    inside_at_plane=.false.
    dz_segment=x(ip_test,3)-x_previous(ip_test,3)
    if(.not.(abs(dz_segment)>tiny(1.0d0)))return

    lambda_hit=(z_plane-x_previous(ip_test,3))/dz_segment
    if(.not.(lambda_hit>=0.0d0 .and. lambda_hit<=1.0d0))return

    x_hit=x_previous(ip_test,1)+lambda_hit*(x(ip_test,1)-x_previous(ip_test,1))
    y_hit=x_previous(ip_test,2)+lambda_hit*(x(ip_test,2)-x_previous(ip_test,2))
    inside_at_plane=particle_inside_wall(x_hit,y_hit,z_plane)
end subroutine particle_segment_plane_wall_test

logical function particle_segment_hits_contraction(ip_test)
    use the_whole_varibles,only:n_vac,x,x_previous,wall_contraction_z
    implicit none
    integer,intent(in)::ip_test
    logical::inside

    particle_segment_hits_contraction=.false.
    if(n_vac/=3)return
    if((x_previous(ip_test,3)<wall_contraction_z).eqv.(x(ip_test,3)<wall_contraction_z))return
    call particle_segment_plane_wall_test(ip_test,wall_contraction_z,inside)
    particle_segment_hits_contraction=.not.inside
end function particle_segment_hits_contraction

subroutine mover
    USE the_whole_varibles
    USE omp_lib, only: omp_get_max_threads
    USE, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8:: x_old(1:3)
    real*8:: particle_work_rf,particle_work_es,particle_work_numerical
    real*8:: particle_t_start,particle_dt
    real*8:: work_rf_step,work_es_step,work_numerical_step
    real*8:: vparallel_now,bmag_now,r_now,v2_now,v2_limit
    logical :: valid_vparallel,baffle_hit_turn,diag_plane_inside,particle_invalid
    integer :: ip_move,numerical_failure_count,first_failure_index

    call find_func_cputime_1_of_2  !-------------------1/2
    call find_x_to_grid
    call find_density_and_Es_2D
    call find_func_cputime_2_of_2(func_time(3))  !-----2/2

    call find_func_cputime_1_of_2  !-------------------1/2
    expt=exp(-i*2*pi*frequency*t)
    expt2=exp(-i*2*pi*frequency2*t)
    work_rf_step=0.0d0
    work_es_step=0.0d0
    work_numerical_step=0.0d0
    numerical_failure_count=0
    first_failure_index=n_active+1
    v2_limit=(0.1d0*c)**2
    rf_pic_spatial_active=rec_pic_rf_spatial==1.and.rf_pic_coupling.and.state_power_on_off/=0d0
    if(rf_pic_spatial_active.and..not.allocated(rf_pic_spatial_work))then
        allocate(rf_pic_spatial_work(nr,nz,omp_get_max_threads()),source=0d0)
    endif
    !$omp parallel do default(shared) private(ip_move,x_old,particle_work_rf,particle_work_es, &
    !$omp& particle_work_numerical,particle_t_start,particle_dt,vparallel_now,bmag_now,r_now, &
    !$omp& v2_now,particle_invalid,valid_vparallel,baffle_hit_turn,diag_plane_inside) &
    !$omp& reduction(+:work_rf_step,work_es_step,work_numerical_step,numerical_failure_count) &
    !$omp& reduction(min:first_failure_index) schedule(static)
    do ip_move=1,n_active
        x_old=x(ip_move,1:3)
        x_previous(ip_move,1:3)=x_old
        particle_t_start=max(t-dt,t_np(ip_move))
        particle_dt=max(0.0d0,t-particle_t_start)
        call push_RK4_particle(ip_move,particle_t_start,particle_dt, &
            particle_work_rf,particle_work_es,particle_work_numerical)
        particle_invalid=.not.all(ieee_is_finite(x(ip_move,1:3))) .or. &
            .not.all(ieee_is_finite(v(ip_move,1:3))) .or. &
            .not.ieee_is_finite(particle_work_rf) .or. &
            .not.ieee_is_finite(particle_work_es) .or. &
            .not.ieee_is_finite(particle_work_numerical)
        if(.not.particle_invalid)then
            ! Components above 0.1 c already imply an invalid state and are
            ! rejected before squaring, which also avoids overflow here.
            if(maxval(abs(v(ip_move,1:3)))>0.1d0*c)then
                particle_invalid=.true.
            else
                v2_now=sum(v(ip_move,1:3)**2)
                particle_invalid=.not.ieee_is_finite(v2_now) .or. v2_now>v2_limit
            endif
        endif
        if(particle_invalid)then
            numerical_failure_count=numerical_failure_count+1
            first_failure_index=min(first_failure_index,ip_move)
            cycle
        endif
        work_rf_step=work_rf_step+particle_weight_ratio(ip_move)*particle_work_rf
        work_es_step=work_es_step+particle_weight_ratio(ip_move)*particle_work_es
        work_numerical_step=work_numerical_step+particle_weight_ratio(ip_move)*particle_work_numerical
        if(particle_origin(ip_move)==1 .and. mirror_passed(ip_move)==0)then
            if(iswitch_online_diagnostics==1)then
                mirror_pre_diag_work(ip_move,mirror_work_rf_index)= &
                    mirror_pre_diag_work(ip_move,mirror_work_rf_index)+particle_work_rf
                mirror_pre_diag_work(ip_move,mirror_work_es_net_index)= &
                    mirror_pre_diag_work(ip_move,mirror_work_es_net_index)+particle_work_es
                mirror_pre_diag_work(ip_move,mirror_work_es_min_index)=min( &
                    mirror_pre_diag_work(ip_move,mirror_work_es_min_index), &
                    mirror_pre_diag_work(ip_move,mirror_work_es_net_index))
            endif
            call particle_segment_hits_baffle(ip_move,baffle_hit_turn)
            diag_plane_inside=.false.
            if(x_old(3)<mirror_diagnostic_z .and. x(ip_move,3)>=mirror_diagnostic_z)then
                call particle_segment_plane_wall_test(ip_move,mirror_diagnostic_z,diag_plane_inside)
            endif
            if(x_old(3)<mirror_diagnostic_z .and. x(ip_move,3)>=mirror_diagnostic_z .and. &
                diag_plane_inside .and. .not.baffle_hit_turn)then
                mirror_passed(ip_move)=1
                if(iswitch_online_diagnostics==1)then
                    call accumulate_mirror_outcome_work(ip_move,mirror_outcome_crossed)
                endif
                !$omp atomic update
                diag_peak_pass_cum=diag_peak_pass_cum+1_8
                if(mirror_predicted_pass(ip_move)==1)then
                    !$omp atomic update
                    diag_pred_pass_actual_pass=diag_pred_pass_actual_pass+1_8
                else
                    !$omp atomic update
                    diag_pred_reflect_actual_pass=diag_pred_reflect_actual_pass+1_8
                endif
            else
                r_now=sqrt(x(ip_move,1)**2+x(ip_move,2)**2)
                if(.not.isnan(r_now) .and. &
                    particle_inside_wall(x(ip_move,1),x(ip_move,2),x(ip_move,3)) .and. &
                    x(ip_move,3)>=z_inject_plane .and. &
                    x(ip_move,3)<mirror_diagnostic_z .and. .not.baffle_hit_turn)then
                    call find_downstream_vparallel(ip_move,vparallel_now,bmag_now,valid_vparallel)
                    if(valid_vparallel)then
                        if(mirror_turn_state(ip_move)==0 .and. vparallel_now>0.0d0)then
                            mirror_turn_state(ip_move)=1
                        elseif(mirror_turn_state(ip_move)==1 .and. vparallel_now<0.0d0)then
                            mirror_turn_state(ip_move)=2
                            !$omp atomic update
                            diag_turn_before_diag_cum=diag_turn_before_diag_cum+1_8
                        endif
                    endif
                endif
            endif
        endif
    enddo
    !$omp end parallel do
    rf_pic_spatial_active=.false.
    if(numerical_failure_count>0)then
        write(*,*) 'FATAL ERROR: particle mover produced nonfinite or superluminal state.'
        write(*,*) 'step, failures, first particle index = ',it,numerical_failure_count,first_failure_index
        error stop 71
    endif
    particle_rf_work_tol=particle_rf_work_tol+work_rf_step
    if(rf_pic_coupling.and.state_power_on_off/=0d0)then
        if(rf_pic_interval_steps==0)rf_pic_work_first_step=it
        rf_pic_work_last_step=it
        rf_pic_interval_steps=rf_pic_interval_steps+1
        rf_pic_interval_work=rf_pic_interval_work+work_rf_step
    endif
    particle_es_work_tol=particle_es_work_tol+work_es_step
    particle_numerical_work_tol=particle_numerical_work_tol+work_numerical_step
    call find_func_cputime_2_of_2(func_time(4))  !-----2/2
end subroutine mover


subroutine accumulate_mirror_outcome_work(ip_work,outcome_index)
    USE the_whole_varibles
    implicit none
    integer*4, intent(in) :: ip_work,outcome_index
    integer*4 :: component_index

    if(outcome_index<mirror_outcome_crossed .or. &
        outcome_index>mirror_outcome_wall_before_diag)return
    do component_index=mirror_work_rf_index,mirror_work_es_min_index
        !$omp atomic update
        diag_outcome_work_sum(component_index,outcome_index)= &
            diag_outcome_work_sum(component_index,outcome_index)+ &
            mirror_pre_diag_work(ip_work,component_index)
    enddo
end subroutine accumulate_mirror_outcome_work

subroutine find_x_to_grid !here x means (x,y,z)
    USE the_whole_varibles
    implicit none
    integer::ir_tp,iz_tp,ip_grid
    real*8::rtp,ztp

    !r: s1= x_to_grid(1:n_active,1),s2=1-s1; z: s3= x_to_grid(1:n_active,2),s4=1-s3;
    x_to_grid(1:n_active,1:2)=0.0d0
    ir1_iz1_grid(1:n_active,1:2)=0
    !$omp parallel do default(shared) private(ip_grid,ir_tp,iz_tp,rtp,ztp) schedule(static)
    do ip_grid=1,n_active
        rtp=sqrt(x(ip_grid,1)**2+x(ip_grid,2)**2)
        ztp=x(ip_grid,3)
        if(isnan(rtp) .or. isnan(ztp))cycle
        if(rtp<r(1) .or. rtp>=r(nr) .or. ztp<z(1) .or. ztp>=z(nz))cycle

        ir_tp=int((rtp-r(1))/dr)+1
        iz_tp=int((ztp-z(1))/dz)+1
        if(ir_tp<1 .or. ir_tp>=nr .or. iz_tp<1 .or. iz_tp>=nz)cycle

        ir1_iz1_grid(ip_grid,1)=ir_tp
        ir1_iz1_grid(ip_grid,2)=iz_tp
        x_to_grid(ip_grid,1)=(rtp-r(ir_tp))/dr
        x_to_grid(ip_grid,2)=(ztp-z(iz_tp))/dz
    enddo
    !$omp end parallel do
end subroutine find_x_to_grid

subroutine interpolation_E_B(ip_arg,B_mover,E_mover,Erf_cart,Es_cart)
    USE the_whole_varibles
    implicit none
    integer, intent(in) :: ip_arg
    INTEGER:: ir1,ir2,iz1,iz2,m_loc
    INTEGER  :: ixtp,iytp
    real*8::sinth,costh,erthz(1:3),xtp,ytp,rtp,th_tp
    complex*16::c1_6(1:6),Em_tp(1:3)
    complex*16::phase_factor !相位因子变量
    real*8:: B_mover(1:3),E_mover(1:3),Erf_cart(1:3),Es_cart(1:3)
    Real*8::s1,s2,s3,s4
    Real*8::br,bz
    Real*8::Es_dc(1:3),Erf_cyl(1:3)
    
    !B_mover,E_mover - Bx By Bz Ex Ey Ez
    B_mover=0.0d0
    E_mover=0.0d0
    Erf_cart=0.0d0
    Es_cart=0.0d0
    Es_dc=0.0d0
    Erf_cyl=0.0d0

    rtp=sqrt(x(ip_arg,1)**2+x(ip_arg,2)**2)+1e-20;
    xtp=x(ip_arg,1)
    ytp=x(ip_arg,2)
    sinth=ytp/rtp
    costh=xtp/rtp

    s1=x_to_grid(ip_arg,1)*x_to_grid(ip_arg,2)
    s2=x_to_grid(ip_arg,1)*(1.-x_to_grid(ip_arg,2))
    s3=(1.-x_to_grid(ip_arg,1))*(1.-x_to_grid(ip_arg,2))
    s4=(1.-x_to_grid(ip_arg,1))*x_to_grid(ip_arg,2)

    ir1=ir1_iz1_grid(ip_arg,1)
    iz1=ir1_iz1_grid(ip_arg,2)
    ir2=ir1+1
    iz2=iz1+1
    if(ir1<1 .or. ir2>nr .or. iz1<1 .or. iz2>nz)return

    br=s3*b0_DC(ir1,iz1,1)+s1*b0_DC(ir2,iz2,1)+s2*b0_DC(ir2,iz1,1)+s4*b0_DC(ir1,iz2,1);
    bz=s3*b0_DC(ir1,iz1,3)+s1*b0_DC(ir2,iz2,3)+s2*b0_DC(ir2,iz1,3)+s4*b0_DC(ir1,iz2,3);
    B_mover(1)=br*costh
    B_mover(2)=br*sinth;
    B_mover(3)=bz

    Es_dc(1)=s3*Es_2D(ir1,iz1,1)+s1*Es_2D(ir2,iz2,1)+s2*Es_2D(ir2,iz1,1)+s4*Es_2D(ir1,iz2,1);
    Es_dc(3)=s3*Es_2D(ir1,iz1,2)+s1*Es_2D(ir2,iz2,2)+s2*Es_2D(ir2,iz1,2)+s4*Es_2D(ir1,iz2,2);
    if(iswitch_electrostatic_field==0)Es_dc=0.0d0
    if(iswitch_cancel_Es_before_peak==1 .and. x(ip_arg,3)<zBPeak+1.0d-3)Es_dc=0.0d0
    
    c1_6 = (0.0d0, 0.0d0)

    th_tp = atan2(ytp, xtp)

    do m_loc = m_start, m_end,m_delta
        Em_tp = s3*e_output(m_loc,ir1,iz1,:) + s1*e_output(m_loc,ir2,iz2,:) + &
                s2*e_output(m_loc,ir2,iz1,:) + s4*e_output(m_loc,ir1,iz2,:)

        if(ir1==1.and.abs(m_loc)>1.and.iswitch_specific_mode==2)then
            ! The linear interpolation already has one power of r/dr.
            Em_tp(1:2)=Em_tp(1:2)*(s1+s2)**(abs(m_loc)-2)
            Em_tp(3)=Em_tp(3)*(s1+s2)**(abs(m_loc)-1)
        endif
        phase_factor = exp(cmplx(0.0d0, 1.0d0) * m_loc * th_tp) !计算相位因子 e^(im*theta)

        c1_6(1:3) = c1_6(1:3) + Em_tp * phase_factor
    enddo

    if(iswitch_RF2 == 1) then
        c1_6(4:6) = s3*Erf6(ir1,iz1,4:6)+s1*Erf6(ir2,iz2,4:6)+ &
                    s2*Erf6(ir2,iz1,4:6)+s4*Erf6(ir1,iz2,4:6)
    endif
    
    !state_power_on_off  on->1;  0->off
    Erf_cyl(1:3)=state_power_on_off*(real(expt*c1_6(1:3))+real(expt2*c1_6(4:6)))
    if(iswitch_cancel_Erf_before_peak==1 .and. x(ip_arg,3)<zBPeak+1.0d-3)Erf_cyl=0.0d0
    erthz(1:3)=Es_dc(1:3)+Erf_cyl(1:3)

    ! (r,th,z) ->(x,y,z)
    E_mover(1)=erthz(1)*costh-erthz(2)*sinth
    E_mover(2)=erthz(1)*sinth+erthz(2)*costh
    E_mover(3)=erthz(3)
    Es_cart(1)=Es_dc(1)*costh-Es_dc(2)*sinth
    Es_cart(2)=Es_dc(1)*sinth+Es_dc(2)*costh
    Es_cart(3)=Es_dc(3)
    Erf_cart(1)=Erf_cyl(1)*costh-Erf_cyl(2)*sinth
    Erf_cart(2)=Erf_cyl(1)*sinth+Erf_cyl(2)*costh
    Erf_cart(3)=Erf_cyl(3)
end subroutine interpolation_E_B


subroutine interpolation_E_B_at(position,time_field,B_mover,E_mover,Erf_cart,Es_cart)
    USE the_whole_varibles
    implicit none
    real*8, intent(in) :: position(1:3),time_field
    real*8, intent(out) :: B_mover(1:3),E_mover(1:3),Erf_cart(1:3),Es_cart(1:3)
    integer :: ir1,ir2,iz1,iz2,m_loc
    real*8 :: sinth,costh,erthz(1:3),xtp,ytp,rtp,th_tp
    real*8 :: s1,s2,s3,s4,fr,fz,br,bz
    real*8 :: Es_dc(1:3),Erf_cyl(1:3)
    complex*16 :: c1_6(1:6),Em_tp(1:3),phase_factor,phase_rf1,phase_rf2

    complex*16 :: Bwave(3),Bm_tp(3)
    real*8 :: Bosc(3)

    ! RK stages are evaluated away from the particle's beginning-of-step cell
    ! and at different RF phases, so the cached particle weights cannot be used.
    B_mover=0.0d0
    E_mover=0.0d0
    Erf_cart=0.0d0
    Es_cart=0.0d0
    Es_dc=0.0d0
    Erf_cyl=0.0d0

    xtp=position(1)
    ytp=position(2)
    rtp=sqrt(xtp*xtp+ytp*ytp)
    if(rtp<r(1) .or. rtp>=r(nr) .or. position(3)<z(1) .or. position(3)>=z(nz))return

    ir1=int((rtp-r(1))/dr)+1
    iz1=int((position(3)-z(1))/dz)+1
    ir2=ir1+1
    iz2=iz1+1
    if(ir1<1 .or. ir2>nr .or. iz1<1 .or. iz2>nz)return

    fr=max(0.0d0,min(1.0d0,(rtp-r(ir1))/dr))
    fz=max(0.0d0,min(1.0d0,(position(3)-z(iz1))/dz))
    s1=fr*fz
    s2=fr*(1.0d0-fz)
    s3=(1.0d0-fr)*(1.0d0-fz)
    s4=(1.0d0-fr)*fz

    rtp=max(rtp,1.0d-20)
    sinth=ytp/rtp
    costh=xtp/rtp

    br=s3*b0_DC(ir1,iz1,1)+s1*b0_DC(ir2,iz2,1)+s2*b0_DC(ir2,iz1,1)+s4*b0_DC(ir1,iz2,1)
    bz=s3*b0_DC(ir1,iz1,3)+s1*b0_DC(ir2,iz2,3)+s2*b0_DC(ir2,iz1,3)+s4*b0_DC(ir1,iz2,3)
    B_mover(1)=br*costh
    B_mover(2)=br*sinth
    B_mover(3)=bz

    Es_dc(1)=s3*Es_2D(ir1,iz1,1)+s1*Es_2D(ir2,iz2,1)+s2*Es_2D(ir2,iz1,1)+s4*Es_2D(ir1,iz2,1)
    Es_dc(3)=s3*Es_2D(ir1,iz1,2)+s1*Es_2D(ir2,iz2,2)+s2*Es_2D(ir2,iz1,2)+s4*Es_2D(ir1,iz2,2)
    if(iswitch_electrostatic_field==0)Es_dc=0.0d0
    if(iswitch_cancel_Es_before_peak==1 .and. position(3)<zBPeak+1.0d-3)Es_dc=0.0d0

    c1_6=(0.0d0,0.0d0)
    th_tp=atan2(ytp,xtp)
    if(iswitch_RF_magnetic_field==1)Bwave=0d0
    do m_loc=m_start,m_end,m_delta
        Em_tp=s3*e_output(m_loc,ir1,iz1,:)+s1*e_output(m_loc,ir2,iz2,:) &
            +s2*e_output(m_loc,ir2,iz1,:)+s4*e_output(m_loc,ir1,iz2,:)
        if(ir1==1.and.rf_axisymmetric_cell_active(m_loc))then
            ! Interpolate the axial component with the even first-cell basis.
            Em_tp(3)=Em_tp(3)-fr*(1d0-fr)*((1d0-fz)*(e_output(m_loc,ir2,iz1,3)-e_output(m_loc,ir1,iz1,3)) &
                +fz*(e_output(m_loc,ir2,iz2,3)-e_output(m_loc,ir1,iz2,3)))
        endif
        if(ir1==1.and.abs(m_loc)>1.and.iswitch_specific_mode==2)then
            ! The linear interpolation already has one power of r/dr.
            Em_tp(1:2)=Em_tp(1:2)*(s1+s2)**(abs(m_loc)-2)
            Em_tp(3)=Em_tp(3)*(s1+s2)**(abs(m_loc)-1)
        endif
        phase_factor=exp(cmplx(0.0d0,1.0d0)*m_loc*th_tp)
        c1_6(1:3)=c1_6(1:3)+Em_tp*phase_factor
        if(iswitch_RF_magnetic_field==1)then
            Bm_tp=s3*b_output(m_loc,ir1,iz1,:)+s1*b_output(m_loc,ir2,iz2,:) &
                 +s2*b_output(m_loc,ir2,iz1,:)+s4*b_output(m_loc,ir1,iz2,:)
            if(ir1==1.and.abs(m_loc)>1.and.iswitch_specific_mode==2)then
                Bm_tp(1:2)=Bm_tp(1:2)*fr**(abs(m_loc)-2)
                Bm_tp(3)=Bm_tp(3)*fr**(abs(m_loc)-1)
            endif
            Bwave=Bwave+phase_factor*Bm_tp
        endif
    enddo
    if(iswitch_RF2==1)then
        c1_6(4:6)=s3*Erf6(ir1,iz1,4:6)+s1*Erf6(ir2,iz2,4:6) &
            +s2*Erf6(ir2,iz1,4:6)+s4*Erf6(ir1,iz2,4:6)
    endif

    phase_rf1=exp(-i*2.0d0*pi*frequency*time_field)
    phase_rf2=exp(-i*2.0d0*pi*frequency2*time_field)
    Erf_cyl=state_power_on_off*(real(phase_rf1*c1_6(1:3))+real(phase_rf2*c1_6(4:6)))
    if(iswitch_cancel_Erf_before_peak==1 .and. position(3)<zBPeak+1.0d-3)Erf_cyl=0.0d0
    if(iswitch_RF_magnetic_field==1)then
        Bosc=state_power_on_off*real(phase_rf1*Bwave,8)
        if(iswitch_cancel_Erf_before_peak==1.and.position(3)<zBPeak+1d-3)Bosc=0d0
        B_mover=B_mover+[Bosc(1)*costh-Bosc(2)*sinth,Bosc(1)*sinth+Bosc(2)*costh,Bosc(3)]
    endif
    erthz=Es_dc+Erf_cyl

    E_mover(1)=erthz(1)*costh-erthz(2)*sinth
    E_mover(2)=erthz(1)*sinth+erthz(2)*costh
    E_mover(3)=erthz(3)
    Es_cart(1)=Es_dc(1)*costh-Es_dc(2)*sinth
    Es_cart(2)=Es_dc(1)*sinth+Es_dc(2)*costh
    Es_cart(3)=Es_dc(3)
    Erf_cart(1)=Erf_cyl(1)*costh-Erf_cyl(2)*sinth
    Erf_cart(2)=Erf_cyl(1)*sinth+Erf_cyl(2)*costh
    Erf_cart(3)=Erf_cyl(3)
end subroutine interpolation_E_B_at

subroutine interpolation_play_fields(B_mover,Erf_cart,Es_cart)
    USE the_whole_varibles
    implicit none
    INTEGER:: ir1,ir2,iz1,iz2,m_play
    real*8::sinth,costh,xtp,ytp,rtp,th_tp
    complex*16::c1_6(1:6),Em_tp(1:3)
    complex*16::phase_factor
    real*8:: B_mover(1:3),Erf_cart(1:3),Es_cart(1:3)
    Real*8::s1,s2,s3,s4
    Real*8::br,bz
    Real*8::Es_cyl(1:3),Erf_cyl(1:3)

    B_mover=0.0d0
    Erf_cart=0.0d0
    Es_cart=0.0d0
    Es_cyl=0.0d0
    Erf_cyl=0.0d0

    rtp=sqrt(x(ip,1)**2+x(ip,2)**2)+1e-20
    xtp=x(ip,1)
    ytp=x(ip,2)
    sinth=ytp/rtp
    costh=xtp/rtp

    s1=x_to_grid(ip,1)*x_to_grid(ip,2)
    s2=x_to_grid(ip,1)*(1.0d0-x_to_grid(ip,2))
    s3=(1.0d0-x_to_grid(ip,1))*(1.0d0-x_to_grid(ip,2))
    s4=(1.0d0-x_to_grid(ip,1))*x_to_grid(ip,2)

    ir1=ir1_iz1_grid(ip,1)
    iz1=ir1_iz1_grid(ip,2)
    ir2=ir1+1
    iz2=iz1+1
    if(ir1<1 .or. ir2>nr .or. iz1<1 .or. iz2>nz)return

    br=s3*b0_DC(ir1,iz1,1)+s1*b0_DC(ir2,iz2,1)+s2*b0_DC(ir2,iz1,1)+s4*b0_DC(ir1,iz2,1)
    bz=s3*b0_DC(ir1,iz1,3)+s1*b0_DC(ir2,iz2,3)+s2*b0_DC(ir2,iz1,3)+s4*b0_DC(ir1,iz2,3)
    B_mover(1)=br*costh
    B_mover(2)=br*sinth
    B_mover(3)=bz

    Es_cyl(1)=s3*Es_2D(ir1,iz1,1)+s1*Es_2D(ir2,iz2,1)+s2*Es_2D(ir2,iz1,1)+s4*Es_2D(ir1,iz2,1)
    Es_cyl(3)=s3*Es_2D(ir1,iz1,2)+s1*Es_2D(ir2,iz2,2)+s2*Es_2D(ir2,iz1,2)+s4*Es_2D(ir1,iz2,2)

    c1_6=(0.0d0,0.0d0)
    th_tp=atan2(ytp,xtp)
    do m_play=m_start,m_end,m_delta
        Em_tp=s3*e_output(m_play,ir1,iz1,:)+s1*e_output(m_play,ir2,iz2,:) &
            + s2*e_output(m_play,ir2,iz1,:)+s4*e_output(m_play,ir1,iz2,:)
        if(ir1==1.and.abs(m_play)>1.and.iswitch_specific_mode==2)then
            ! The linear interpolation already has one power of r/dr.
            Em_tp(1:2)=Em_tp(1:2)*(s1+s2)**(abs(m_play)-2)
            Em_tp(3)=Em_tp(3)*(s1+s2)**(abs(m_play)-1)
        endif
        phase_factor=exp(cmplx(0.0d0,1.0d0)*m_play*th_tp)
        c1_6(1:3)=c1_6(1:3)+Em_tp*phase_factor
    enddo
    if(iswitch_RF2==1)then
        c1_6(4:6)=s3*Erf6(ir1,iz1,4:6)+s1*Erf6(ir2,iz2,4:6) &
            + s2*Erf6(ir2,iz1,4:6)+s4*Erf6(ir1,iz2,4:6)
    endif
    Erf_cyl(1:3)=state_power_on_off*(real(expt*c1_6(1:3))+real(expt2*c1_6(4:6)))

    Es_cart(1)=Es_cyl(1)*costh-Es_cyl(2)*sinth
    Es_cart(2)=Es_cyl(1)*sinth+Es_cyl(2)*costh
    Es_cart(3)=Es_cyl(3)
    Erf_cart(1)=Erf_cyl(1)*costh-Erf_cyl(2)*sinth
    Erf_cart(2)=Erf_cyl(1)*sinth+Erf_cyl(2)*costh
    Erf_cart(3)=Erf_cyl(3)
end subroutine interpolation_play_fields

subroutine push_RK4(ip_arg,B_mover,E_mover)
    USE the_whole_varibles
    implicit none
    integer, intent(in) :: ip_arg
    real*8:: B_mover(1:3),E_mover(1:3) 
    real*8:: k1(1:6),k2(1:6),k3(1:6),k4(1:6)
    real*8:: xv(1:6)


    !find k1
    xv(1:3)=x(ip_arg,1:3)
    xv(4:6)=v(ip_arg,1:3)
    k1(1:3)=xv(4:6)
    k1(4)=q_mass_i*(E_mover(1)+xv(5)*B_mover(3)-xv(6)*B_mover(2));
    k1(5)=q_mass_i*(E_mover(2)+xv(6)*B_mover(1)-xv(4)*B_mover(3))
    k1(6)=q_mass_i*(E_mover(3)+xv(4)*B_mover(2)-xv(5)*B_mover(1))

    !find k2
    xv(1:3)=x(ip_arg,1:3)+dt*0.5*k1(1:3)
    xv(4:6)=v(ip_arg,1:3)+dt*0.5*k1(4:6)
    k2(1:3)=xv(4:6)
    k2(4)=q_mass_i*(E_mover(1)+xv(5)*B_mover(3)-xv(6)*B_mover(2));
    k2(5)=q_mass_i*(E_mover(2)+xv(6)*B_mover(1)-xv(4)*B_mover(3))
    k2(6)=q_mass_i*(E_mover(3)+xv(4)*B_mover(2)-xv(5)*B_mover(1))

    !find k3
    xv(1:3)=x(ip_arg,1:3)+dt*0.5*k2(1:3)
    xv(4:6)=v(ip_arg,1:3)+dt*0.5*k2(4:6)
    k3(1:3)=xv(4:6)
    k3(4)=q_mass_i*(E_mover(1)+xv(5)*B_mover(3)-xv(6)*B_mover(2));
    k3(5)=q_mass_i*(E_mover(2)+xv(6)*B_mover(1)-xv(4)*B_mover(3))
    k3(6)=q_mass_i*(E_mover(3)+xv(4)*B_mover(2)-xv(5)*B_mover(1))

    !find k4
    xv(1:3)=x(ip_arg,1:3)+dt*k3(1:3)
    xv(4:6)=v(ip_arg,1:3)+dt*k3(4:6)
    k4(1:3)=xv(4:6)
    k4(4)=q_mass_i*(E_mover(1)+xv(5)*B_mover(3)-xv(6)*B_mover(2));
    k4(5)=q_mass_i*(E_mover(2)+xv(6)*B_mover(1)-xv(4)*B_mover(3))
    k4(6)=q_mass_i*(E_mover(3)+xv(4)*B_mover(2)-xv(5)*B_mover(1))

    x(ip_arg,1:3)=x(ip_arg,1:3)+dt/6.*(k1(1:3)+2.*k2(1:3)+2.*k3(1:3)+k4(1:3))
    v(ip_arg,1:3)=v(ip_arg,1:3)+dt/6.*(k1(4:6)+2.*k2(4:6)+2.*k3(4:6)+k4(4:6))
end subroutine push_RK4


subroutine evaluate_particle_rhs(position,velocity,time_field,dxdt,dvdt,Erf_stage,Es_stage)
    USE the_whole_varibles
    implicit none
    real*8, intent(in) :: position(1:3),velocity(1:3),time_field
    real*8, intent(out) :: dxdt(1:3),dvdt(1:3),Erf_stage(1:3),Es_stage(1:3)
    real*8 :: B_stage(1:3),E_stage(1:3)

    call interpolation_E_B_at(position,time_field,B_stage,E_stage,Erf_stage,Es_stage)
    dxdt=velocity
    dvdt(1)=q_mass_i*(E_stage(1)+velocity(2)*B_stage(3)-velocity(3)*B_stage(2))
    dvdt(2)=q_mass_i*(E_stage(2)+velocity(3)*B_stage(1)-velocity(1)*B_stage(3))
    dvdt(3)=q_mass_i*(E_stage(3)+velocity(1)*B_stage(2)-velocity(2)*B_stage(1))
end subroutine evaluate_particle_rhs


subroutine push_RK4_particle(ip_arg,time_start,dt_step,work_rf,work_es,work_numerical)
    USE the_whole_varibles
    USE omp_lib, only: omp_get_thread_num
    implicit none
    integer, intent(in) :: ip_arg
    real*8, intent(in) :: time_start,dt_step
    real*8, intent(out) :: work_rf,work_es,work_numerical
    real*8 :: x0(1:3),v0(1:3),x_stage(1:3),v_stage(1:3)
    real*8 :: kx(1:3,1:4),kv(1:3,1:4)
    real*8 :: Erf_stage(1:3,1:4),Es_stage(1:3,1:4)
    real*8 :: delta_ek, rf_dot(4), weighted_step
    integer :: thread_slot

    work_rf=0.0d0
    work_es=0.0d0
    work_numerical=0.0d0
    if(dt_step<=0.0d0)return

    x0=x(ip_arg,1:3)
    v0=v(ip_arg,1:3)

    call evaluate_particle_rhs(x0,v0,time_start,kx(:,1),kv(:,1),Erf_stage(:,1),Es_stage(:,1))

    x_stage=x0+0.5d0*dt_step*kx(:,1)
    v_stage=v0+0.5d0*dt_step*kv(:,1)
    call evaluate_particle_rhs(x_stage,v_stage,time_start+0.5d0*dt_step, &
        kx(:,2),kv(:,2),Erf_stage(:,2),Es_stage(:,2))

    x_stage=x0+0.5d0*dt_step*kx(:,2)
    v_stage=v0+0.5d0*dt_step*kv(:,2)
    call evaluate_particle_rhs(x_stage,v_stage,time_start+0.5d0*dt_step, &
        kx(:,3),kv(:,3),Erf_stage(:,3),Es_stage(:,3))

    x_stage=x0+dt_step*kx(:,3)
    v_stage=v0+dt_step*kv(:,3)
    call evaluate_particle_rhs(x_stage,v_stage,time_start+dt_step, &
        kx(:,4),kv(:,4),Erf_stage(:,4),Es_stage(:,4))

    x(ip_arg,1:3)=x0+dt_step*(kx(:,1)+2.0d0*kx(:,2)+2.0d0*kx(:,3)+kx(:,4))/6.0d0
    v(ip_arg,1:3)=v0+dt_step*(kv(:,1)+2.0d0*kv(:,2)+2.0d0*kv(:,3)+kv(:,4))/6.0d0

    rf_dot(1)=dot_product(v0,Erf_stage(:,1))
    rf_dot(2)=dot_product(v0+0.5d0*dt_step*kv(:,1),Erf_stage(:,2))
    rf_dot(3)=dot_product(v0+0.5d0*dt_step*kv(:,2),Erf_stage(:,3))
    rf_dot(4)=dot_product(v0+dt_step*kv(:,3),Erf_stage(:,4))
    work_rf=charger_number*dt_step*(rf_dot(1)+2d0*rf_dot(2)+2d0*rf_dot(3)+rf_dot(4))/6d0
    if(rf_pic_spatial_active)then
        thread_slot=1+omp_get_thread_num()
        weighted_step=particle_weight_ratio(ip_arg)*charger_number*dt_step/6d0
        call bin_pic_rf_stage(thread_slot,x0,weighted_step*rf_dot(1))
        call bin_pic_rf_stage(thread_slot,x0+0.5d0*dt_step*kx(:,1),2d0*weighted_step*rf_dot(2))
        call bin_pic_rf_stage(thread_slot,x0+0.5d0*dt_step*kx(:,2),2d0*weighted_step*rf_dot(3))
        call bin_pic_rf_stage(thread_slot,x0+dt_step*kx(:,3),weighted_step*rf_dot(4))
    endif
    work_es=charger_number*dt_step*( &
        dot_product(v0,Es_stage(:,1)) &
        +2.0d0*dot_product(v0+0.5d0*dt_step*kv(:,1),Es_stage(:,2)) &
        +2.0d0*dot_product(v0+0.5d0*dt_step*kv(:,2),Es_stage(:,3)) &
        +dot_product(v0+dt_step*kv(:,3),Es_stage(:,4)))/6.0d0

    delta_ek=mass_q_i_05*(sum(v(ip_arg,1:3)**2)-sum(v0**2))
    work_numerical=delta_ek-work_rf-work_es
end subroutine push_RK4_particle

subroutine bin_pic_rf_stage(thread_slot,position,weighted_work)
    use the_whole_varibles, only: nr,nz,r,z,dr,dz,rf_pic_spatial_work
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: thread_slot
    real*8, intent(in) :: position(3), weighted_work
    integer :: rr,zz
    real*8 :: radius

    ! Zero RF work includes the mover's out-of-domain field return.
    if(weighted_work==0d0)return
    if(.not.ieee_is_finite(weighted_work).or..not.all(ieee_is_finite(position)))return
    radius=sqrt(position(1)**2+position(2)**2)
    rr=min(nr,max(1,1+nint((radius-r(1))/dr)))
    zz=min(nz,max(1,1+nint((position(3)-z(1))/dz)))
    rf_pic_spatial_work(rr,zz,thread_slot)=rf_pic_spatial_work(rr,zz,thread_slot)+weighted_work
end subroutine bin_pic_rf_stage

subroutine find_density_and_Es_2D
    USE the_whole_varibles
    implicit none
    real*8::dni_ni,ti_tmp,te_min_set,density_cri,N_te,Ek_ion_center,ratio_te !te_max_set,
    real*8::density_reference,density_regularization
    real*8::log_n_eff(1:nr,1:nz)
    !real*8::ni_int
    integer n_sm,ifilter,ir1,ir2,iz1,iz2,i0,i1,i2,iEs !,itp

    te_min_set=2. !eV
    call density_Ek_2D_sub
    if(i_switch_MHD_Te==0)then
        te_2D=te_ave
    elseif(i_switch_MHD_Te==2)then
        te_2D=Te_set
    else
        if(iswitch_electrostatic_field==1)then
            write(*,*) 'FATAL ERROR: nonuniform MHD Te is not supported by the isothermal Es closure.'
            write(*,*) 'Use i_switch_MHD_Te=0/2 or implement a face-centred -(1/n)*grad(n*Te) closure.'
            error stop 38
        endif
        te_2D=te_mhd
    endif

    ! Isothermal Boltzmann-electron closure: E=-Te*grad(log(n_eff)).
    ! The additive regularisation suppresses unresolved PIC holes without
    ! treating the numerical density floor as a sharp physical interface.
    ! Multiplying a node-local Te by grad(log(n)) is valid only while Te is
    ! spatially uniform.  A future nonuniform-Te closure must discretise
    ! -(1/n_e)*grad(n_e*Te), preferably as a face-centred pressure flux.
    if(iswitch_wall_expansion==2)then
        density_reference=max(maxval(density_2D(:,iz_inject_plane:nz), &
            mask=plasma_active_mask(:,iz_inject_plane:nz)),tiny(1.0d0))
    else
        density_reference=max(maxval(density_2D(1:nr_vac(1),iz_inject_plane:nz)),tiny(1.0d0))
    endif
    density_regularization=max(density_floor_fraction*density_reference,tiny(1.0d0))
    ! Subtract logarithms instead of taking the ratio first.  This remains
    ! finite when a user explicitly sets density_floor_fraction=0 and the
    ! absolute density scale would otherwise underflow during division.
    log_n_eff=0.0d0
    log_n_eff(:,iz_inject_plane:nz)= &
        log(max(density_2D(:,iz_inject_plane:nz),0.0d0)+density_regularization)-log(density_reference)
    Es_2D=0.

    if(iswitch_wall_expansion==2)then
        call find_masked_boltzmann_Es(log_n_eff)
        if(iz_inject_plane>1)Es_2D(:,1:iz_inject_plane-1,:)=0.0d0
        max_abs_Er_near_axis=0.0d0
        if(nr>=2)max_abs_Er_near_axis=maxval(abs(Es_2D(2,iz_inject_plane:nz,1)), &
            mask=plasma_active_mask(2,iz_inject_plane:nz))
        max_abs_Er_plasma=maxval(abs(Es_2D(:,iz_inject_plane:nz,1)), &
            mask=plasma_active_mask(:,iz_inject_plane:nz))
        max_abs_Ez_plasma=maxval(abs(Es_2D(:,iz_inject_plane:nz,2)), &
            mask=plasma_active_mask(:,iz_inject_plane:nz))
        return
    endif

    ir1=2;ir2=nr_vac(1)-1;iz1=iz_inject_plane;iz2=nz;
    if(ir1<=ir2 .and. iz1<=iz2)call find_Es_center(ir1,ir2,iz1,iz2,1,log_n_eff) !find Er
    ir1=1;ir2=nr_vac(1);iz1=iz_inject_plane+1;iz2=nz-1;
    if(ir1<=ir2 .and. iz1<=iz2)call find_Es_center(ir1,ir2,iz1,iz2,2,log_n_eff) !find Ez

    !ir1=nr_vac(1);ir2=nr_vac(2)-1;iz1=nz_vac(1);iz2=nz_vac(2);
    !call find_Es_center(ir1,ir2,iz1,iz2,1) !find Er
    !ir1=nr_vac(1);ir2=nr_vac(2);iz1=nz_vac(1)+1;iz2=nz_vac(2)-1;
    !call find_Es_center(ir1,ir2,iz1,iz2,2) !find Ez


    i0=1;i1=iz_inject_plane;i2=nz; !r=0
    Es_2D(1,iz_inject_plane:nz,1)=0.0d0 ! cylindrical-axis symmetry: d(n)/dr = 0 at r=0

    i0=nr_vac(1);i1=iz_inject_plane;i2=nz_vac(1); !r=r_vac(1)
    if(i1<=i2)call find_Es_bdry(i0,i1,i2,2,log_n_eff)
    !i0=nr_vac(2);i1=nz_vac(2);i2=nz_vac(2); !r=r_vac(2)
    !call find_Es_bdry(i0,i1,i2,2)

    ! The source plane is an imposed injection reservoir, not a statistically
    ! resolved normal-pressure boundary.  Upstream Es is identically zero.
    Es_2D(1:nr_vac(1),iz_inject_plane,2)=0.0d0
    !i0=nz_vac(1);i1=nr_vac(1);i2=nr_vac(2); !z=z_vac(1)
    !call find_Es_bdry(i0,i1,i2,3)

    i0=nz;i1=1;i2=nr_vac(1); !z=nz
    call find_Es_bdry(i0,i1,i2,4,log_n_eff)
    !i0=nz;i1=1;i2=nr_vac(2); !z=nz
    !call find_Es_bdry(i0,i1,i2,4)

    if(iz_inject_plane>1)Es_2D(:,1:iz_inject_plane-1,:)=0.0d0
    max_abs_Er_near_axis=0.0d0
    if(nr_vac(1)>=2)max_abs_Er_near_axis=maxval(abs(Es_2D(2,iz_inject_plane:nz,1)))
    if(nr_vac(1)>=3)then
        max_abs_Er_plasma=maxval(abs(Es_2D(2:nr_vac(1)-1,iz_inject_plane:nz,1)))
        if(iz_inject_plane+1<=nz-1)then
            max_abs_Ez_plasma=maxval(abs(Es_2D(1:nr_vac(1),iz_inject_plane+1:nz-1,2)))
        else
            max_abs_Ez_plasma=0.0d0
        endif
    else
        max_abs_Er_plasma=maxval(abs(Es_2D(1:nr_vac(1),iz_inject_plane:nz,1)))
        max_abs_Ez_plasma=maxval(abs(Es_2D(1:nr_vac(1),iz_inject_plane:nz,2)))
    endif
end subroutine find_density_and_Es_2D

subroutine find_masked_boltzmann_Es(log_n_eff)
    USE the_whole_varibles
    implicit none
    real*8, intent(in) :: log_n_eff(1:nr,1:nz)
    integer :: ir_mask,iz_mask
    logical :: has_r_minus,has_r_plus,has_z_minus,has_z_plus

    Es_2D=0.0d0
    do iz_mask=iz_inject_plane,nz
        do ir_mask=1,nr_wall(iz_mask)
            if(.not.plasma_active_mask(ir_mask,iz_mask))cycle
            has_r_minus=.false.
            has_r_plus=.false.
            has_z_minus=.false.
            has_z_plus=.false.
            if(ir_mask>1)has_r_minus=plasma_active_mask(ir_mask-1,iz_mask)
            if(ir_mask<nr)has_r_plus=plasma_active_mask(ir_mask+1,iz_mask)
            if(iz_mask>1)has_z_minus=plasma_active_mask(ir_mask,iz_mask-1)
            if(iz_mask<nz)has_z_plus=plasma_active_mask(ir_mask,iz_mask+1)
            if(ir_mask==1)then
                Es_2D(ir_mask,iz_mask,1)=0.0d0
            elseif(has_r_plus .and. has_r_minus)then
                Es_2D(ir_mask,iz_mask,1)=-te_2D(ir_mask,iz_mask) &
                    *(log_n_eff(ir_mask+1,iz_mask)-log_n_eff(ir_mask-1,iz_mask))/(2.0d0*dr)
            elseif(has_r_minus)then
                Es_2D(ir_mask,iz_mask,1)=-te_2D(ir_mask,iz_mask) &
                    *(log_n_eff(ir_mask,iz_mask)-log_n_eff(ir_mask-1,iz_mask))/dr
            elseif(has_r_plus)then
                Es_2D(ir_mask,iz_mask,1)=-te_2D(ir_mask,iz_mask) &
                    *(log_n_eff(ir_mask+1,iz_mask)-log_n_eff(ir_mask,iz_mask))/dr
            endif

            if(iz_mask==iz_inject_plane)then
                Es_2D(ir_mask,iz_mask,2)=0.0d0
            elseif(has_z_plus .and. has_z_minus)then
                Es_2D(ir_mask,iz_mask,2)=-te_2D(ir_mask,iz_mask) &
                    *(log_n_eff(ir_mask,iz_mask+1)-log_n_eff(ir_mask,iz_mask-1))/(2.0d0*dz)
            elseif(has_z_plus)then
                Es_2D(ir_mask,iz_mask,2)=-te_2D(ir_mask,iz_mask) &
                    *(log_n_eff(ir_mask,iz_mask+1)-log_n_eff(ir_mask,iz_mask))/dz
            elseif(has_z_minus)then
                Es_2D(ir_mask,iz_mask,2)=-te_2D(ir_mask,iz_mask) &
                    *(log_n_eff(ir_mask,iz_mask)-log_n_eff(ir_mask,iz_mask-1))/dz
            endif
        enddo
    enddo
end subroutine find_masked_boltzmann_Es

subroutine find_Es_center(ir1,ir2,iz1,iz2,iEs,log_n_eff)
    USE the_whole_varibles
    implicit none
    integer::ir1,ir2,iz1,iz2,iEs
    real*8, intent(in) :: log_n_eff(1:nr,1:nz)
    !iEs=1 ->find Er
    !iEs=2 ->find Ez

    if(iEs==1)then
        Es_2D(ir1:ir2,iz1:iz2,1)=-te_2D(ir1:ir2,iz1:iz2)*(log_n_eff(ir1+1:ir2+1,iz1:iz2)- &
            & log_n_eff(ir1-1:ir2-1,iz1:iz2))/(2*dr)
    endif

    if(iEs==2)then
        Es_2D(ir1:ir2,iz1:iz2,2)=-te_2D(ir1:ir2,iz1:iz2)*(log_n_eff(ir1:ir2,iz1+1:iz2+1)- &
            & log_n_eff(ir1:ir2,iz1-1:iz2-1))/(2*dz)
    endif
end subroutine find_Es_center

subroutine find_Es_bdry(i0,i1,i2,iEs,log_n_eff)
    USE the_whole_varibles
    implicit none
    integer::i1,i2,i0,iEs
    real*8, intent(in) :: log_n_eff(1:nr,1:nz)
    !iEs=1 ->find low BD for Er
    !iEs=2 ->find up BD for Er
    !iEs=3 ->find left BD for Ez
    !iEs=4 ->find right BD for Ez

    if(iEs==1)then
        Es_2D(i0,i1:i2,1)=-te_2D(i0,i1:i2)*(log_n_eff(i0+1,i1:i2)-log_n_eff(i0,i1:i2))/dr
    endif

    if(iEs==2)then
        Es_2D(i0,i1:i2,1)=-te_2D(i0,i1:i2)*(log_n_eff(i0,i1:i2)-log_n_eff(i0-1,i1:i2))/dr
    endif

    if(iEs==3)then
        Es_2D(i1:i2,i0,2)=-te_2D(i1:i2,i0)*(log_n_eff(i1:i2,i0+1)-log_n_eff(i1:i2,i0))/dz
    endif

    if(iEs==4)then
        Es_2D(i1:i2,i0,2)=-te_2D(i1:i2,i0)*(log_n_eff(i1:i2,i0)-log_n_eff(i1:i2,i0-1))/dz
    endif
end subroutine find_Es_bdry

subroutine density_Ek_2D_sub
    USE the_whole_varibles
    implicit none
    real*8::sinth,costh,rtp,ur_tp,cell_volume,cell_area,z_width,density_floor,filter_scale
    real*8::s1,s2,s3,s4,vtp2,weight_dep
    integer::ir2,ir1,iz2,iz1,ip_dep,n_sm,itp_s
    logical :: valid_cic
    real*8, allocatable :: density_loc(:,:), Ek_ion_loc(:,:), Ek_ion_r_loc(:,:), u_pic_loc(:,:,:)

    density_2D=0.0d0
    Ek_ion_2D=0.
    Ek_ion_2D_r=0.
    u_pic=0.
    density_expected_particle_count=0_8
    density_expected_particle_weight=0.0d0
    do ip_dep=1,n_active
        ! At this point the old cohort is at t-dt.  Particles born later in the
        ! current step do not yet exist on this field time level and must not be
        ! deposited as a delta-like sheet at z_inject_plane.
        if(particle_origin(ip_dep)==1 .and. t_np(ip_dep)>t-dt)cycle
        if(x(ip_dep,3)<=z_inject_plane)cycle
        ir1=ir1_iz1_grid(ip_dep,1)
        iz1=ir1_iz1_grid(ip_dep,2)
        if(ir1>=1 .and. ir1<nr .and. iz1>=iz_inject_plane .and. iz1<nz)then
            density_expected_particle_count=density_expected_particle_count+1_8
            density_expected_particle_weight=density_expected_particle_weight+particle_weight_ratio(ip_dep)
        endif
    enddo

    !s1-s4, squre of bottom left, bottom right, upper right, upper left
    ! ^
    ! |  Radial coordinates r, to up
    ! -> Axial coordinates  z, to right
    !  |s4| |s3|
    !   x(r,z)
    !  |s1| |s2|

    !$omp parallel default(shared) private(ip_dep,ir1,ir2,iz1,iz2,s1,s2,s3,s4,vtp2,weight_dep,rtp,sinth,costh,ur_tp,valid_cic) &
    !$omp& private(density_loc,Ek_ion_loc,Ek_ion_r_loc,u_pic_loc)
    allocate(density_loc(1:nr,1:nz), Ek_ion_loc(1:nr,1:nz), Ek_ion_r_loc(1:nr,1:nz), u_pic_loc(1:nr,1:nz,1:2))
    density_loc=0.0d0
    Ek_ion_loc=0.0d0
    Ek_ion_r_loc=0.0d0
    u_pic_loc=0.0d0

    !$omp do schedule(static)
    do ip_dep=1,n_active
        if(particle_origin(ip_dep)==1 .and. t_np(ip_dep)>t-dt)cycle
        if(x(ip_dep,3)<=z_inject_plane)cycle
        ir1=ir1_iz1_grid(ip_dep,1)
        iz1=ir1_iz1_grid(ip_dep,2)
        ir2=ir1+1
        iz2=iz1+1
        if(ir1<1 .or. ir2>nr .or. iz1<iz_inject_plane .or. iz2>nz)cycle

        s1=x_to_grid(ip_dep,1)*x_to_grid(ip_dep,2)
        s2=x_to_grid(ip_dep,1)*(1.-x_to_grid(ip_dep,2))
        s3=(1.-x_to_grid(ip_dep,1))*(1.-x_to_grid(ip_dep,2))
        s4=(1.-x_to_grid(ip_dep,1))*x_to_grid(ip_dep,2)
        call normalize_active_cic(ir1,iz1,s3,s2,s1,s4,valid_cic)
        if(.not.valid_cic)cycle
        weight_dep=particle_weight_ratio(ip_dep)
        s1=s1*weight_dep
        s2=s2*weight_dep
        s3=s3*weight_dep
        s4=s4*weight_dep

        density_loc(ir1,iz1)=density_loc(ir1,iz1)+s3
        density_loc(ir2,iz2)=density_loc(ir2,iz2)+s1
        density_loc(ir2,iz1)=density_loc(ir2,iz1)+s2
        density_loc(ir1,iz2)=density_loc(ir1,iz2)+s4

        vtp2=mass_q_i_05*(v(ip_dep,1)**2+v(ip_dep,2)**2+v(ip_dep,3)**2)
        Ek_ion_loc(ir1,iz1)=Ek_ion_loc(ir1,iz1)+s3*vtp2
        Ek_ion_loc(ir2,iz2)=Ek_ion_loc(ir2,iz2)+s1*vtp2
        Ek_ion_loc(ir2,iz1)=Ek_ion_loc(ir2,iz1)+s2*vtp2
        Ek_ion_loc(ir1,iz2)=Ek_ion_loc(ir1,iz2)+s4*vtp2

        vtp2=mass_q_i_05*(v(ip_dep,1)**2+v(ip_dep,2)**2)
        Ek_ion_r_loc(ir1,iz1)=Ek_ion_r_loc(ir1,iz1)+s3*vtp2
        Ek_ion_r_loc(ir2,iz2)=Ek_ion_r_loc(ir2,iz2)+s1*vtp2
        Ek_ion_r_loc(ir2,iz1)=Ek_ion_r_loc(ir2,iz1)+s2*vtp2
        Ek_ion_r_loc(ir1,iz2)=Ek_ion_r_loc(ir1,iz2)+s4*vtp2

        rtp=sqrt(x(ip_dep,1)**2+x(ip_dep,2)**2)+1e-20;
        sinth=x(ip_dep,2)/rtp
        costh=x(ip_dep,1)/rtp
        ur_tp=v(ip_dep,1)*costh+v(ip_dep,2)*sinth
        u_pic_loc(ir1,iz1,1)=u_pic_loc(ir1,iz1,1)+s3*ur_tp
        u_pic_loc(ir2,iz2,1)=u_pic_loc(ir2,iz2,1)+s1*ur_tp
        u_pic_loc(ir2,iz1,1)=u_pic_loc(ir2,iz1,1)+s2*ur_tp
        u_pic_loc(ir1,iz2,1)=u_pic_loc(ir1,iz2,1)+s4*ur_tp

        u_pic_loc(ir1,iz1,2)=u_pic_loc(ir1,iz1,2)+s3*v(ip_dep,3)
        u_pic_loc(ir2,iz2,2)=u_pic_loc(ir2,iz2,2)+s1*v(ip_dep,3)
        u_pic_loc(ir2,iz1,2)=u_pic_loc(ir2,iz1,2)+s2*v(ip_dep,3)
        u_pic_loc(ir1,iz2,2)=u_pic_loc(ir1,iz2,2)+s4*v(ip_dep,3)

    enddo
    !$omp end do

    !$omp critical
    density_2D=density_2D+density_loc
    Ek_ion_2D=Ek_ion_2D+Ek_ion_loc
    Ek_ion_2D_r=Ek_ion_2D_r+Ek_ion_r_loc
    u_pic=u_pic+u_pic_loc
    !$omp end critical

    deallocate(density_loc, Ek_ion_loc, Ek_ion_r_loc, u_pic_loc)
    !$omp end parallel
    ! Convert conservative particle moments to densities before smoothing.  The
    ! previous implementation normalised energy first and then box-smoothed it,
    ! which gave sparse/empty cells equal statistical weight and produced
    ! artificial temperature and drift ripples.
    do iz=iz_inject_plane,nz
        do ir=1,nr
            cell_area=plasma_node_area(ir,iz)
            z_width=dz
            if(iz==iz_inject_plane .or. iz==nz)z_width=0.5d0*dz
            cell_volume=cell_area*z_width
            if(cell_volume<=0.0d0)then
                density_2D(ir,iz)=0.0d0
                Ek_ion_2D(ir,iz)=0.0d0
                Ek_ion_2D_r(ir,iz)=0.0d0
                u_pic(ir,iz,:)=0.0d0
                cycle
            endif
            density_2D(ir,iz)=density_2D(ir,iz)/cell_volume
            Ek_ion_2D(ir,iz)=Ek_ion_2D(ir,iz)/cell_volume
            Ek_ion_2D_r(ir,iz)=Ek_ion_2D_r(ir,iz)/cell_volume
            u_pic(ir,iz,1)=u_pic(ir,iz,1)/cell_volume
            u_pic(ir,iz,2)=u_pic(ir,iz,2)/cell_volume
        enddo
    enddo

    density_raw_particle_integral=0.0d0
    do iz=iz_inject_plane,nz
        do ir=1,nr_wall(iz)
            density_raw_particle_integral=density_raw_particle_integral &
                +density_2D(ir,iz)*plasma_node_volume(ir,iz)
        enddo
    enddo

    if(iswitch_wall_expansion==2)then
        ir1=1;ir2=nrp_max;iz1=iz_inject_plane;iz2=nz
    else
        ir1=1;ir2=nr_vac(1);iz1=iz_inject_plane;iz2=nz
    endif
    do itp_s=1,2
        if(itp_s==1)n_sm=3
        if(itp_s==2)n_sm=2
        call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2,density_2D(ir1:ir2,iz1:iz2))
        call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2,Ek_ion_2D(ir1:ir2,iz1:iz2))
        call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2,Ek_ion_2D_r(ir1:ir2,iz1:iz2))
        call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2,u_pic(ir1:ir2,iz1:iz2,1))
        call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2,u_pic(ir1:ir2,iz1:iz2,2))
    enddo

    density_particle_integral=0.0d0
    do iz=iz_inject_plane,nz
        do ir=1,nr_wall(iz)
            density_particle_integral=density_particle_integral &
                +density_2D(ir,iz)*plasma_node_volume(ir,iz)
        enddo
    enddo
    if(density_expected_particle_weight>0.0d0)then
        density_particle_relative_error=(density_particle_integral &
            -density_expected_particle_weight)/density_expected_particle_weight
    else
        density_particle_relative_error=0.0d0
    endif
    ! The node-wise box filter is useful for PIC noise but cylindrical control
    ! volumes are unequal, so it does not preserve integral inventory by itself.
    ! Apply one common renormalisation to density and all conservative moments;
    ! local moment ratios are unchanged and sum(n*V) returns to its raw value.
    if(density_particle_integral>tiny(1.0d0))then
        filter_scale=density_raw_particle_integral/density_particle_integral
        density_2D(:,iz_inject_plane:nz)=density_2D(:,iz_inject_plane:nz)*filter_scale
        Ek_ion_2D(:,iz_inject_plane:nz)=Ek_ion_2D(:,iz_inject_plane:nz)*filter_scale
        Ek_ion_2D_r(:,iz_inject_plane:nz)=Ek_ion_2D_r(:,iz_inject_plane:nz)*filter_scale
        u_pic(:,iz_inject_plane:nz,:)=u_pic(:,iz_inject_plane:nz,:)*filter_scale
    endif

    density_floor=density_floor_fraction*maxval( &
        density_2D(:,iz_inject_plane:nz), &
        mask=plasma_active_mask(:,iz_inject_plane:nz))
    density_floor_added_integral=0.0d0
    do iz=iz_inject_plane,nz
        do ir=1,nr_wall(iz)
            density_floor_added_integral=density_floor_added_integral &
                +max(density_floor-density_2D(ir,iz),0.0d0)*plasma_node_volume(ir,iz)
        enddo
    enddo
    if(iswitch_wall_expansion==2)then
        do iz=iz_inject_plane,nz
            do ir=1,nr
                if(plasma_active_mask(ir,iz))then
                    density_2D(ir,iz)=max(density_2D(ir,iz),max(density_floor,1.0d-30))
                    Ek_ion_2D(ir,iz)=Ek_ion_2D(ir,iz)/density_2D(ir,iz)
                    Ek_ion_2D_r(ir,iz)=Ek_ion_2D_r(ir,iz)/density_2D(ir,iz)
                    u_pic(ir,iz,:)=u_pic(ir,iz,:)/density_2D(ir,iz)
                else
                    density_2D(ir,iz)=0.0d0
                    Ek_ion_2D(ir,iz)=0.0d0
                    Ek_ion_2D_r(ir,iz)=0.0d0
                    u_pic(ir,iz,:)=0.0d0
                endif
            enddo
        enddo
    else
        ! Preserve the straight-tube floor and array arithmetic exactly.
        density_2D(:,iz_inject_plane:nz)= &
            max(density_2D(:,iz_inject_plane:nz),max(density_floor,1.0d-30))
        Ek_ion_2D(:,iz_inject_plane:nz)=Ek_ion_2D(:,iz_inject_plane:nz) &
            /max(density_2D(:,iz_inject_plane:nz),1.0d-30)
        Ek_ion_2D_r(:,iz_inject_plane:nz)=Ek_ion_2D_r(:,iz_inject_plane:nz) &
            /max(density_2D(:,iz_inject_plane:nz),1.0d-30)
        u_pic(:,iz_inject_plane:nz,1)=u_pic(:,iz_inject_plane:nz,1) &
            /max(density_2D(:,iz_inject_plane:nz),1.0d-30)
        u_pic(:,iz_inject_plane:nz,2)=u_pic(:,iz_inject_plane:nz,2) &
            /max(density_2D(:,iz_inject_plane:nz),1.0d-30)
    endif
    if(iz_inject_plane>1)then
        density_2D(:,1:iz_inject_plane-1)=0.0d0
        Ek_ion_2D(:,1:iz_inject_plane-1)=0.0d0
        Ek_ion_2D_r(:,1:iz_inject_plane-1)=0.0d0
        u_pic(:,1:iz_inject_plane-1,:)=0.0d0
    endif
end subroutine density_Ek_2D_sub

subroutine smooth_2d_cylindrical(n_smr,n_smz,nr_sta,nr_end,nz_sta,nz_end,data_in)
    USE the_whole_varibles
    implicit none
    integer, intent(in) :: n_smr,n_smz,nr_sta,nr_end,nz_sta,nz_end
    real*8, intent(inout) :: data_in(nr_sta:nr_end,nz_sta:nz_end)
    integer :: ir_sm,iz_sm,k1,k2,k3,k4
    real*8 :: cell_area,z_width,weight_sum
    real*8 :: data_out(nr_sta:nr_end,nz_sta:nz_end)
    real*8 :: volume_weight(nr_sta:nr_end,nz_sta:nz_end)

    do ir_sm=nr_sta,nr_end
        do iz_sm=nz_sta,nz_end
            volume_weight(ir_sm,iz_sm)=plasma_node_volume(ir_sm,iz_sm)
        enddo
    enddo

    !$omp parallel do default(shared) private(ir_sm,iz_sm,k1,k2,k3,k4,weight_sum) collapse(2) schedule(static)
    do ir_sm=nr_sta,nr_end
        do iz_sm=nz_sta,nz_end
            if(.not.plasma_active_mask(ir_sm,iz_sm))then
                data_out(ir_sm,iz_sm)=0.0d0
                cycle
            endif
            ! Keep the requested half width and truncate only at a physical
            ! boundary.  The legacy symmetric-shrink rule reduced the r=0 and
            ! source-plane kernels to one node, precisely where PIC statistics
            ! are poorest and the density-gradient field is most sensitive.
            k1=max(nr_sta,ir_sm-n_smr)
            k2=min(nr_end,ir_sm+n_smr)
            k3=max(nz_sta,iz_sm-n_smz)
            k4=min(nz_end,iz_sm+n_smz)
            weight_sum=sum(volume_weight(k1:k2,k3:k4))
            data_out(ir_sm,iz_sm)=sum(data_in(k1:k2,k3:k4)*volume_weight(k1:k2,k3:k4)) &
                /max(weight_sum,tiny(1.0d0))
        enddo
    enddo
    !$omp end parallel do
    data_in=data_out
end subroutine smooth_2d_cylindrical

!subroutine smooth_1d(n_sm,n_data,data_in)
    !implicit none
    !integer::n_sm,n_data,n_total,k1,k2,k3,ix_sm
    !real*8::data_in(1:n_data),data_out(1:n_data)
    !
    !n_total=2*n_sm+1
    !do ix_sm=n_sm+1,n_data-n_sm
    !    k1=ix_sm-n_sm
    !    k2=ix_sm+n_sm
    !    data_out(ix_sm)=sum(data_in(k1:k2))/n_total
    !enddo
    !do ix_sm=2,n_sm
    !    k1=1
    !    k2=(ix_sm-1)*2+1
    !    k3=k2-k1+1
    !    data_out(ix_sm)=sum(data_in(k1:k2))/k3
    !enddo
    !do ix_sm=n_data-n_sm+1,n_data-1
    !    k1=ix_sm-(n_data-ix_sm)
    !    k2=n_data
    !    k3=k2-k1+1
    !    data_out(ix_sm)=sum(data_in(k1:k2))/k3
    !enddo
    !data_in(2:n_data-1)=data_out(2:n_data-1)
!end subroutine smooth_1d

subroutine smooth_2d(n_smr,n_smz,nr_sta,nr_end,nz_sta,nz_end,data_in)
    implicit none
    integer  n_smr,n_smz,nr_sta,nr_end,nz_sta,nz_end,n_total,k1,k2,k3,k4,ir_sm,iz_sm
    integer  ir_reg1,ir_reg2,iz_reg1,iz_reg2
    real*8   data_in(nr_sta:nr_end,nz_sta:nz_end),data_out(nr_sta:nr_end,nz_sta:nz_end)

    ir_reg1=n_smr+nr_sta-1
    ir_reg2=nr_end-n_smr
    iz_reg1=n_smz+nz_sta-1
    iz_reg2=nz_end-n_smz
    !$omp parallel do default(shared) private(ir_sm,iz_sm,k1,k2,k3,k4,n_total) collapse(2) schedule(static)
    do ir_sm=nr_sta,nr_end
        do iz_sm=nz_sta,nz_end
            if( ir_sm<=ir_reg1)then
                k1=1+nr_sta-1;k2=ir_sm+(ir_sm-k1)
            elseif(ir_sm>=ir_reg2)then
                k2=nr_end;k1=ir_sm-(nr_end-ir_sm);
            else
                k1=ir_sm-n_smr
                k2=ir_sm+n_smr
            endif

            if(nz_sta==1)then
                ! Preserve the legacy full-domain filter for a boundary source.
                if( iz_sm<=iz_reg1)then
                    k3=nz_sta;k4=iz_sm+(iz_sm-k3)
                elseif(iz_sm>=iz_reg2)then
                    k4=nz_end;k3=iz_sm-(nz_end-iz_sm)
                else
                    k3=iz_sm-n_smz
                    k4=iz_sm+n_smz
                endif
            else
                ! An internal source is a physical truncation boundary, not a
                ! zero-padding region.  Keep the requested window wherever
                ! possible and clip it safely for even very short active domains.
                k3=max(nz_sta,iz_sm-n_smz)
                k4=min(nz_end,iz_sm+n_smz)
            endif

            n_total=(k4-k3+1)*(k2-k1+1)
            data_out(ir_sm,iz_sm)=sum(data_in(k1:k2,k3:k4))/n_total
        enddo
    enddo
    !$omp end parallel do

    data_in=data_out;

end subroutine smooth_2d

subroutine escape_and_inject
    USE the_whole_varibles
    USE, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer::ip2,iloss
    real*8::zb0,rb1,zb1,zb2,rtp,ztp,v2_lim,vtp2!rb3,zb3,rb4,zb4,
    logical :: lost,baffle_hit,outlet_inside,numerically_invalid
    logical,external::particle_segment_hits_contraction

    if(iswitch_mirror_mode==1)then
        call escape_and_recycle_fixed_mirror
        return
    endif

    call find_func_cputime_1_of_2  !-------------------1/2

    v2_lim=(0.1*c)**2 !when ion velocity >0.1c (light velocity), make it escape.

    N_lost_particles=0
    ip=1
    do while(ip<=n_active)
        lost=.false.
        numerically_invalid=.not.all(ieee_is_finite(x(ip,1:3))) .or. &
            .not.all(ieee_is_finite(v(ip,1:3)))
        if(.not.numerically_invalid)then
            vtp2=v(ip,1)**2+v(ip,2)**2+v(ip,3)**2
            numerically_invalid=.not.ieee_is_finite(vtp2) .or. vtp2>v2_lim
        endif
        ! A numerically exploded particle often crosses a physical boundary in
        ! the same step.  Classify invalid phase-space state first so it cannot
        ! masquerade as a source return, outlet, baffle, or wall loss.
        if(numerically_invalid)then
            call register_particle_loss(4,0)
            call remove_particle(ip)
            cycle
        endif

        rtp=sqrt(x(ip,1)**2+x(ip,2)**2) !+1e-6;
        ztp=x(ip,3)
        call particle_segment_hits_baffle(ip,baffle_hit)
        
        if(mass_q_i_05*vtp2>life_and_ek(ip,2)) life_and_ek(ip,2)=mass_q_i_05*vtp2
        
        ! The injection plane is the physical upstream PIC boundary for every
        ! cohort.  particle_origin is retained only by the loss diagnostics.
        if(ztp<=z_inject_plane)then
            call register_particle_loss(1,0)
            lost=.true.
        elseif (  ztp>=zd )then
            call particle_segment_plane_wall_test(ip,zd,outlet_inside)
            if(outlet_inside)then
                call register_particle_loss(2,0)
            else
                call register_particle_loss(3,0)
            endif
            lost=.true.
        elseif (baffle_hit)then
            call register_particle_loss(3,1)
            lost=.true.
        elseif(particle_segment_hits_contraction(ip).or.(.not.isnan(rtp) .and. &
            .not.particle_inside_wall(x(ip,1),x(ip,2),ztp)))then
            call register_particle_loss(3,0)
            lost=.true.
        endif

        if(lost)then
            call remove_particle(ip)
        else
            ip=ip+1
        endif
    enddo
    ! Error-diffusion injection keeps the long-time source flux within one
    ! macro-particle of the requested non-integer deltaN_real.  Fixed NINT
    ! nearly doubled cases whose target was just above 0.5 particle/step.
    injection_particle_carry=injection_particle_carry+deltaN_real
    deltaN=int(injection_particle_carry)
    injection_particle_carry=injection_particle_carry-real(deltaN,8)
    call ensure_particle_capacity(n_active+deltaN)
    do ip=n_active+1,n_active+deltaN
        call injection_inlet_sub(ip)
    enddo
    n_active=n_active+deltaN
    np_e=n_active
    num_inject=deltaN
    call update_performance_period
    call find_func_cputime_2_of_2(func_time(2))  !-----2/2
end subroutine escape_and_inject

subroutine escape_and_recycle_fixed_mirror
    USE the_whole_varibles
    USE, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8 :: rtp,ztp,vtp2,v2_lim
    logical :: lost,baffle_hit,outlet_inside,numerically_invalid
    logical,external::particle_segment_hits_contraction

    call find_func_cputime_1_of_2
    v2_lim=(0.1d0*c)**2
    N_lost_particles=0
    do ip=1,n_active
        lost=.false.
        numerically_invalid=.not.all(ieee_is_finite(x(ip,1:3))) .or. &
            .not.all(ieee_is_finite(v(ip,1:3)))
        if(.not.numerically_invalid)then
            vtp2=sum(v(ip,1:3)**2)
            numerically_invalid=.not.ieee_is_finite(vtp2) .or. vtp2>v2_lim
        endif
        if(numerically_invalid)then
            call register_particle_loss(4,0)
            call recycle_fixed_mirror_particle(ip)
            cycle
        endif

        rtp=sqrt(x(ip,1)**2+x(ip,2)**2)
        ztp=x(ip,3)
        if(mass_q_i_05*vtp2>life_and_ek(ip,2))life_and_ek(ip,2)=mass_q_i_05*vtp2
        call particle_segment_hits_baffle(ip,baffle_hit)

        if(ztp<=zs)then
            call register_particle_loss(1,0)
            lost=.true.
        elseif(ztp>=zd)then
            call particle_segment_plane_wall_test(ip,zd,outlet_inside)
            if(outlet_inside)then
                call register_particle_loss(2,0)
            else
                call register_particle_loss(3,0)
            endif
            lost=.true.
        elseif(baffle_hit)then
            call register_particle_loss(3,1)
            lost=.true.
        elseif(particle_segment_hits_contraction(ip).or..not.particle_inside_wall(x(ip,1),x(ip,2),ztp))then
            call register_particle_loss(3,0)
            lost=.true.
        endif

        if(lost)call recycle_fixed_mirror_particle(ip)
    enddo
    np_e=n_active
    num_inject=N_lost_particles
    call update_performance_period
    call find_func_cputime_2_of_2(func_time(2))
end subroutine escape_and_recycle_fixed_mirror

subroutine recycle_fixed_mirror_particle(ip_set)
    USE the_whole_varibles
    implicit none
    integer*4, intent(in) :: ip_set
    real*8 :: rand_0_1,rtp,ztp,th_tp

    ! Match the original HYPIC replacement source: Gaussian radius and axial
    ! position, isotropic Maxwellian velocity, and zero net drift for the
    ! paper magnetic-mirror case.
    call interp_radial_position(nrp_source,pdf_ne_source_r_sample,r_particle_inj,rtp)
    call interp_position(nz,pdf_ne_source_z,z,ztp)
    call random_number(rand_0_1)
    th_tp=2.0d0*pi*rand_0_1
    x(ip_set,1)=rtp*cos(th_tp)
    x(ip_set,2)=rtp*sin(th_tp)
    x(ip_set,3)=ztp
    particle_weight_ratio(ip_set)=1.0d0
    call set_initial_particle_velocity(ip_set)

    t_np(ip_set)=max(0.0d0,t-dt)
    life_and_ek(ip_set,1)=t
    life_and_ek(ip_set,2)=mass_q_i_05*sum(v(ip_set,1:3)**2)
    Ek_inject_tol=Ek_inject_tol+life_and_ek(ip_set,2)
    particle_id_counter=particle_id_counter+1
    particle_id(ip_set)=particle_id_counter
    particle_origin(ip_set)=2
    mirror_passed(ip_set)=0
    mirror_predicted_pass(ip_set)=0
    mirror_turn_state(ip_set)=0
    mirror_pre_diag_work(ip_set,1:3)=0.0d0
    vz_inject(ip_set)=v(ip_set,3)
    x_previous(ip_set,1:3)=x(ip_set,1:3)
end subroutine recycle_fixed_mirror_particle


subroutine remove_particle(ip_remove)
    USE the_whole_varibles
    implicit none
    integer*4 :: ip_remove

    if(ip_remove<n_active)then
        x(ip_remove,1:3)=x(n_active,1:3)
        v(ip_remove,1:3)=v(n_active,1:3)
        v_e(ip_remove,1:3)=v_e(n_active,1:3)
        t_np(ip_remove)=t_np(n_active)
        life_and_ek(ip_remove,1:2)=life_and_ek(n_active,1:2)
        x_to_grid(ip_remove,1:2)=x_to_grid(n_active,1:2)
        particle_weight_ratio(ip_remove)=particle_weight_ratio(n_active)
        ir1_iz1_grid(ip_remove,1:2)=ir1_iz1_grid(n_active,1:2)
        particle_id(ip_remove)=particle_id(n_active)
        particle_origin(ip_remove)=particle_origin(n_active)
        mirror_passed(ip_remove)=mirror_passed(n_active)
        mirror_predicted_pass(ip_remove)=mirror_predicted_pass(n_active)
        mirror_turn_state(ip_remove)=mirror_turn_state(n_active)
        mirror_pre_diag_work(ip_remove,1:3)=mirror_pre_diag_work(n_active,1:3)
        vz_inject(ip_remove)=vz_inject(n_active)
        x_previous(ip_remove,1:3)=x_previous(n_active,1:3)
    endif
    n_active=n_active-1
end subroutine remove_particle

subroutine register_particle_loss(iloss,loss_detail)
    USE the_whole_varibles
    implicit none
    integer::iloss,loss_detail
    real*8::rtp,delat_t,kinetic_energy_eV
    !when the ion escapes and then inject a new particle
    !replace the information of old particle (ip) with new born particle  
    !Particle energy loss at the boundary is counted
    
    if (rec_xv_loss == 1) then
        ip_loss_rec=ip_loss_rec+1
        if(ip_loss_rec>np_loss_rec)ip_loss_rec=1
        xv_loss(ip_loss_rec,1:3)=x(ip,1:3)
        xv_loss(ip_loss_rec,4:6)=v(ip,1:3)
        xv_loss(ip_loss_rec,7)=iloss
    end if
    
    ip_loss_for_tau_p=ip_loss_for_tau_p+1
    if(t-t1_taup>1e-6)then
        tau_p_ave=n_active*(t-t1_taup)/(ip_loss_for_tau_p+1e-3) 
        
        t1_taup=t
        ip_loss_for_tau_p=0
    endif
 
    ! A numerical-loss state may contain NaN/Inf velocity.  It is not a
    ! physical boundary energy flux and must never poison the interval ledger.
    kinetic_energy_eV=0.0d0
    if(iloss/=4)then
        kinetic_energy_eV=mass_q_i_05*sum(v(ip,1:3)**2)
        Ek_loss_tol(iloss)=Ek_loss_tol(iloss)+particle_weight_ratio(ip)*kinetic_energy_eV
    endif
    num_loss(iloss)=num_loss(iloss)+particle_weight_ratio(ip)
    N_lost_particles=N_lost_particles+1
    if(iloss==4)diag_numeric_loss_all_cum=diag_numeric_loss_all_cum+1_8
    if(particle_origin(ip)==1)then
        if(iloss==4)diag_numeric_loss_cum=diag_numeric_loss_cum+1_8
        select case(iloss)
        case(1)
            diag_source_return_cum=diag_source_return_cum+1_8
            perf_source_return_momentum_z=perf_source_return_momentum_z+particle_weight_ratio(ip)*v(ip,3)
            perf_source_return_count=perf_source_return_count+particle_weight_ratio(ip)
            perf_source_return_energy_eV=perf_source_return_energy_eV+particle_weight_ratio(ip)*kinetic_energy_eV
        case(2)
            diag_downstream_exit_cum=diag_downstream_exit_cum+1_8
        case(3)
            if(loss_detail==1)then
                diag_baffle_loss_cum=diag_baffle_loss_cum+1_8
                perf_baffle_momentum_z=perf_baffle_momentum_z+particle_weight_ratio(ip)*v(ip,3)
                perf_baffle_count=perf_baffle_count+particle_weight_ratio(ip)
                perf_baffle_energy_eV=perf_baffle_energy_eV+particle_weight_ratio(ip)*kinetic_energy_eV
            elseif(x(ip,3)<mirror_diagnostic_z)then
                diag_wall_upstream_cum=diag_wall_upstream_cum+1_8
                perf_wall_momentum_z=perf_wall_momentum_z+particle_weight_ratio(ip)*v(ip,3)
                perf_wall_count=perf_wall_count+particle_weight_ratio(ip)
                perf_wall_energy_eV=perf_wall_energy_eV+particle_weight_ratio(ip)*kinetic_energy_eV
            else
                diag_wall_downstream_cum=diag_wall_downstream_cum+1_8
                perf_wall_momentum_z=perf_wall_momentum_z+particle_weight_ratio(ip)*v(ip,3)
                perf_wall_count=perf_wall_count+particle_weight_ratio(ip)
                perf_wall_energy_eV=perf_wall_energy_eV+particle_weight_ratio(ip)*kinetic_energy_eV
            endif
            if((iswitch_wall_expansion==1 .or. iswitch_wall_expansion==2) .and. &
                x(ip,3)<wall_expansion_z)then
                perf_wall_before_expansion_count=perf_wall_before_expansion_count+particle_weight_ratio(ip)
            endif
        case(4)
            perf_numerical_count=perf_numerical_count+particle_weight_ratio(ip)
        end select
        if(mirror_passed(ip)==0)then
            if(iloss==1)then
                if(iswitch_online_diagnostics==1)then
                    call accumulate_mirror_outcome_work(ip,mirror_outcome_source_return)
                endif
                if(mirror_predicted_pass(ip)==1)then
                    diag_pred_pass_source_return_cum=diag_pred_pass_source_return_cum+1_8
                else
                    diag_pred_reflect_source_return_cum=diag_pred_reflect_source_return_cum+1_8
                endif
            elseif(iloss==3 .and. loss_detail==0 .and. x(ip,3)<mirror_diagnostic_z)then
                if(iswitch_online_diagnostics==1)then
                    call accumulate_mirror_outcome_work(ip,mirror_outcome_wall_before_diag)
                endif
                if(mirror_predicted_pass(ip)==1)then
                    diag_pred_pass_wall_before_diag_cum=diag_pred_pass_wall_before_diag_cum+1_8
                else
                    diag_pred_reflect_wall_before_diag_cum=diag_pred_reflect_wall_before_diag_cum+1_8
                endif
            endif
        endif
    endif
    ! The initial fill has no corresponding inlet mass-flow record.  Including
    ! its early flush in thrust/ISP creates a large startup-only false thrust.
    if(iloss==2 .and. particle_origin(ip)==1)then
        perf_exit_momentum_z=perf_exit_momentum_z+particle_weight_ratio(ip)*v(ip,3)
        perf_source_gain_z=perf_source_gain_z+particle_weight_ratio(ip)*(v(ip,3)-vz_inject(ip))
        perf_exit_count=perf_exit_count+particle_weight_ratio(ip)
        perf_exit_energy_eV=perf_exit_energy_eV+particle_weight_ratio(ip)*kinetic_energy_eV
    endif

end subroutine register_particle_loss

subroutine update_performance_period
    USE the_whole_varibles
    implicit none
    real*8, parameter :: g0=9.80665d0
    real*8 :: perf_dt, mdot_in, mdot_out

    if(mod(it,performance_interval_steps)/=0)return

    perf_dt=real(performance_interval_steps,8)*dt
    thrust_total=perf_exit_momentum_z*n_macro*mi/perf_dt
    ! Ts：下游出口离子相对其注入时的 z 动量增益(ICRH 段对穿出束的净加速)
    thrust_source=perf_source_gain_z*n_macro*mi/perf_dt

    mdot_in=perf_inject_count*n_macro*mi/perf_dt
    mdot_out=perf_exit_count*n_macro*mi/perf_dt

    if(mdot_in>0.0d0)then
        ISP_global=thrust_source/(mdot_in*g0)
    else
        ISP_global=0.0d0
    endif

    if(mdot_out>0.0d0)then
        ISP_plume=thrust_total/(mdot_out*g0)
    else
        ISP_plume=0.0d0
    endif

    wall_loss_percent=0.0d0
    pre_expansion_wall_fraction_percent=0.0d0
    if(perf_inject_count>0.0d0)wall_loss_percent=100.0d0*perf_wall_count/perf_inject_count
    if(perf_wall_count>0.0d0)pre_expansion_wall_fraction_percent= &
        100.0d0*perf_wall_before_expansion_count/perf_wall_count

    call record_performance_history(perf_dt,mdot_in,mdot_out)

    perf_exit_momentum_z=0.0d0
    perf_inject_momentum_z=0.0d0
    perf_source_return_momentum_z=0.0d0
    perf_wall_momentum_z=0.0d0
    perf_baffle_momentum_z=0.0d0
    perf_source_gain_z=0.0d0
    perf_exit_count=0.0d0
    perf_inject_count=0.0d0
    perf_source_return_count=0.0d0
    perf_wall_count=0.0d0
    perf_wall_before_expansion_count=0.0d0
    perf_baffle_count=0.0d0
    perf_numerical_count=0.0d0
    perf_inject_energy_eV=0.0d0
    perf_source_return_energy_eV=0.0d0
    perf_exit_energy_eV=0.0d0
    perf_wall_energy_eV=0.0d0
    perf_baffle_energy_eV=0.0d0
    perf_t0=t
end subroutine update_performance_period

subroutine play_trajectory
    USE the_whole_varibles
    implicit none
    integer*4 :: n_inject_steps,max_steps,i_step,ip_new_start,ip_new_end,n_inject_step,id_play
    integer*4 :: n_lost_step,n_lost_total,n_injected_total
    integer*4 :: ierror_play
    real*8 :: t_save,t_play0,t_play_max,rtp,costh,sinth,vr,vph,br,bz,bb,vl,vpr
    real*8 :: state_power_save,replay_injection_carry
    real*8 :: B_play(1:3),Erf_play(1:3),Es_play(1:3),E_total(1:3)
    real*8 :: v_cross_b(1:3),force_lorentz(1:3),force_total(1:3)
    real*8 :: dW_Erf,dW_Es,dW_numeric,replay_injection_rate
    real*8,allocatable :: cumulative_work(:,:),interval_work(:,:)
    character*256 :: fullpath

300 format(i8,1x,i10,34(1x,e14.7))

    n_inject_steps=max(1,nint(trf/dt))
    t_play_max=1.2d0*pic_axial_length/max(abs(vz0),1.0d-30)
    max_steps=max(n_inject_steps,ceiling(t_play_max/dt))
    call ensure_particle_capacity(replay_max_particles)
    allocate(cumulative_work(1:replay_max_particles,1:3))
    allocate(interval_work(1:replay_max_particles,1:3))
    cumulative_work=0.0d0
    interval_work=0.0d0
    replay_injection_rate=real(replay_max_particles,8)/real(n_inject_steps,8)

    call make_replay_path(replayTrajectoryDir,'1play_trajectory.dat',fullpath)
    open(unit=46,file=fullpath,status='replace',iostat=ierror_play)
    if(ierror_play/=0)then
        write(*,*)'Cannot create replay trajectory file: ',trim(fullpath)
        error stop 110
    endif
    write(46,'(a)') '# Replay uses the production stage-consistent RK4 field interpolation and work quadrature.'
    write(46,'(a)') '# Work columns are single physical-particle eV; interval work spans replay_record_stride steps.'
    write(46,'(a)') '# step id t x y z vx vy vz vl vpr vph Bx By Bz ' // &
        'Erfx Erfy Erfz Esx Esy Esz FLx FLy FLz FTx FTy FTz ' // &
        'WErf_interval WEs_interval Wfield_interval Wnumeric_interval Wtotal_interval ' // &
        'WErf_cumulative WEs_cumulative Wnumeric_cumulative Wtotal_cumulative'

    t_save=t
    state_power_save=state_power_on_off
    t_play0=0.0d0
    state_power_on_off=1.0d0
    n_active=0
    np_e=0
    n_lost_total=0
    n_injected_total=0
    replay_injection_carry=0.0d0
    particle_id_counter=0   ! 重播粒子 id 从 1 重新计数

    do i_step=1,max_steps
        t=t_play0+real(i_step-1,8)*dt

        call escape_play_particles(n_lost_step)
        n_lost_total=n_lost_total+n_lost_step

        if(i_step<=n_inject_steps)then
            replay_injection_carry=replay_injection_carry+replay_injection_rate
            if(i_step==n_inject_steps)then
                n_inject_step=replay_max_particles-n_injected_total
                replay_injection_carry=0.0d0
            else
                n_inject_step=int(replay_injection_carry)
                replay_injection_carry=replay_injection_carry-real(n_inject_step,8)
            endif
            call ensure_particle_capacity(n_active+n_inject_step)
            ip_new_start=n_active+1
            ip_new_end=n_active+n_inject_step
            do ip=ip_new_start,ip_new_end
                call injection_inlet_sub(ip)
            enddo
            n_active=ip_new_end
            np_e=n_active
            n_injected_total=n_injected_total+n_inject_step
        endif

        if(i_step>n_inject_steps .and. n_injected_total>0)then
            if(real(n_lost_total,8)>=0.8d0*real(n_injected_total,8))exit
        endif

        call find_x_to_grid
        expt=exp(-i*2*pi*frequency*t)
        expt2=exp(-i*2*pi*frequency2*t)

        do ip=1,n_active
            id_play=particle_id(ip)
            if(mod(i_step-1,replay_record_stride)==0)then
                call interpolation_E_B_at(x(ip,1:3),t,B_play,E_total,Erf_play,Es_play)

                rtp=sqrt(x(ip,1)**2+x(ip,2)**2)+1.0d-20
                costh=x(ip,1)/rtp
                sinth=x(ip,2)/rtp
                vr=v(ip,1)*costh+v(ip,2)*sinth
                vph=-v(ip,1)*sinth+v(ip,2)*costh
                br=B_play(1)*costh+B_play(2)*sinth
                bz=B_play(3)
                bb=max(sqrt(br**2+bz**2),1.0d-20)
                vl=vr*br/bb+v(ip,3)*bz/bb
                vpr=vr*bz/bb-v(ip,3)*br/bb

                v_cross_b(1)=v(ip,2)*B_play(3)-v(ip,3)*B_play(2)
                v_cross_b(2)=v(ip,3)*B_play(1)-v(ip,1)*B_play(3)
                v_cross_b(3)=v(ip,1)*B_play(2)-v(ip,2)*B_play(1)
                force_lorentz=qi*v_cross_b
                force_total=qi*(E_total+v_cross_b)

                write(46,300)i_step,id_play,t,x(ip,1:3),v(ip,1:3),vl,vpr,vph, &
                    B_play,Erf_play,Es_play,force_lorentz,force_total, &
                    interval_work(id_play,1),interval_work(id_play,2), &
                    sum(interval_work(id_play,1:2)),interval_work(id_play,3), &
                    sum(interval_work(id_play,1:3)),cumulative_work(id_play,1), &
                    cumulative_work(id_play,2),cumulative_work(id_play,3), &
                    sum(cumulative_work(id_play,1:3))
                interval_work(id_play,:)=0.0d0
            endif

            call push_RK4_particle(ip,t,dt,dW_Erf,dW_Es,dW_numeric)
            interval_work(id_play,1)=interval_work(id_play,1)+dW_Erf
            interval_work(id_play,2)=interval_work(id_play,2)+dW_Es
            interval_work(id_play,3)=interval_work(id_play,3)+dW_numeric
            cumulative_work(id_play,1)=cumulative_work(id_play,1)+dW_Erf
            cumulative_work(id_play,2)=cumulative_work(id_play,2)+dW_Es
            cumulative_work(id_play,3)=cumulative_work(id_play,3)+dW_numeric
        enddo

        if(i_step>=n_inject_steps .and. n_active<=0)exit
    enddo

    close(46)
    deallocate(cumulative_work,interval_work)
    t=t_save
    state_power_on_off=state_power_save
end subroutine play_trajectory

subroutine escape_play_particles(n_lost_play)
    USE the_whole_varibles
    implicit none
    integer*4 :: n_lost_play
    real*8 :: rtp,ztp,vtp2,v2_lim
    logical :: lost

    v2_lim=(0.1d0*c)**2
    n_lost_play=0
    ip=1
    do while(ip<=n_active)
        rtp=sqrt(x(ip,1)**2+x(ip,2)**2)
        ztp=x(ip,3)
        vtp2=v(ip,1)**2+v(ip,2)**2+v(ip,3)**2
        lost=.false.

        if(ztp<=z_inject_plane)then
            lost=.true.
        elseif(ztp>=zd)then
            lost=.true.
        elseif(.not.isnan(rtp) .and. &
            .not.particle_inside_wall(x(ip,1),x(ip,2),ztp) .and. &
            ztp>z_inject_plane .and. ztp<zd)then
            lost=.true.
        elseif(isnan(x(ip,1)) .or. isnan(x(ip,2)) .or. isnan(x(ip,3)) .or. &
            & isnan(v(ip,1)) .or. isnan(v(ip,2)) .or. isnan(v(ip,3)) .or. vtp2>v2_lim)then
            lost=.true.
        endif

        if(lost)then
            n_lost_play=n_lost_play+1
            call remove_particle(ip)
        else
            ip=ip+1
        endif
    enddo
    np_e=n_active
end subroutine escape_play_particles

subroutine make_replay_path(dir_name,file_name,fullpath)
    implicit none
    character(len=*), intent(in) :: dir_name,file_name
    character(len=*), intent(out) :: fullpath
    integer :: len_dir
    character(len=1) :: last_char

    fullpath=trim(dir_name)
    len_dir=len_trim(fullpath)
    if(len_dir<=0)then
        fullpath=trim(file_name)
        return
    endif

    last_char=fullpath(len_dir:len_dir)
    if(last_char=='/' .or. last_char=='\')then
        fullpath=trim(fullpath)//trim(file_name)
    else
        fullpath=trim(fullpath)//'/'//trim(file_name)
    endif
end subroutine make_replay_path

subroutine record_replay_fields
    USE the_whole_varibles
    implicit none
    integer :: unit_replay,iostat_replay
    character*256 :: fullpath

    call make_replay_path(replayFieldDir,'replay_field.bin',fullpath)
    open(newunit=unit_replay,file=fullpath,status='replace',access='stream', &
        form='unformatted',iostat=iostat_replay)
    if(iostat_replay/=0)then
        write(*,*)'Cannot create frozen replay field file: ',trim(fullpath)
        error stop 107
    endif

    write(unit_replay,iostat=iostat_replay)nr,nz,m_start,m_end,m_delta,iswitch_RF2
    if(iostat_replay==0)write(unit_replay,iostat=iostat_replay)frequency,frequency2,state_power_on_off
    if(iostat_replay==0)write(unit_replay,iostat=iostat_replay)b0_DC
    if(iostat_replay==0)write(unit_replay,iostat=iostat_replay)Es_2D
    if(iostat_replay==0)write(unit_replay,iostat=iostat_replay)e_output
    if(iostat_replay==0)write(unit_replay,iostat=iostat_replay)Erf6
    close(unit_replay)
    if(iostat_replay/=0)then
        write(*,*)'Failed while writing frozen replay field file: ',trim(fullpath)
        error stop 108
    endif
    write(*,*)'Frozen replay field recorded: ',trim(fullpath)
end subroutine record_replay_fields

subroutine load_replay_fields
    USE the_whole_varibles
    implicit none
    integer :: unit_replay,iostat_replay
    integer :: nr_file,nz_file,m_start_file,m_end_file,m_delta_file,iswitch_RF2_file
    real*8 :: frequency_file,frequency2_file,state_power_file
    character*256 :: fullpath

    call make_replay_path(replayFieldDir,'replay_field.bin',fullpath)
    open(newunit=unit_replay,file=fullpath,status='old',access='stream', &
        form='unformatted',iostat=iostat_replay)
    if(iostat_replay/=0)then
        write(*,*)'Cannot open frozen replay field file: ',trim(fullpath)
        stop
    endif

    read(unit_replay)nr_file,nz_file,m_start_file,m_end_file,m_delta_file,iswitch_RF2_file
    if(nr_file/=nr .or. nz_file/=nz .or. m_start_file/=m_start .or. &
        & m_end_file/=m_end .or. m_delta_file/=m_delta)then
        write(*,*)'Frozen replay field grid/mode shape mismatch: ',trim(fullpath)
        stop
    endif

    read(unit_replay)frequency_file,frequency2_file,state_power_file
    frequency=frequency_file
    if(abs(frequency2_file-frequency2)>1.0d-12*max(abs(frequency2),1.0d0))then
        write(*,*)'Frozen replay secondary frequency mismatch: ',trim(fullpath)
        error stop 109
    endif
    state_power_on_off=state_power_file
    iswitch_RF2=iswitch_RF2_file
    read(unit_replay)b0_DC
    read(unit_replay)Es_2D
    read(unit_replay)e_output
    read(unit_replay)Erf6
    close(unit_replay)
end subroutine load_replay_fields

subroutine ensure_particle_capacity(required_capacity)
    USE the_whole_varibles
    implicit none
    integer*4 :: required_capacity, new_capacity
    integer, allocatable :: np_tmp(:), ir_tmp(:,:), id_tmp(:), origin_tmp(:), passed_tmp(:), predicted_tmp(:)
    integer, allocatable :: turn_tmp(:)
    real*8, allocatable :: x_tmp(:,:), xprev_tmp(:,:), v_tmp(:,:), v_e_tmp(:,:), t_tmp(:), xg_tmp(:,:), life_tmp(:,:), vzin_tmp(:)
    real*8, allocatable :: weight_tmp(:)
    real*8, allocatable :: mirror_work_tmp(:,:)

    if(required_capacity<=n_capacity)return

    new_capacity=max(required_capacity,n_capacity+max(deltaN,1)*100)

    allocate(np_tmp(1:new_capacity))
    allocate(id_tmp(1:new_capacity))
    allocate(origin_tmp(1:new_capacity),passed_tmp(1:new_capacity),predicted_tmp(1:new_capacity))
    allocate(turn_tmp(1:new_capacity))
    allocate(mirror_work_tmp(1:new_capacity,1:3))
    allocate(ir_tmp(1:new_capacity,1:2))
    allocate(x_tmp(1:new_capacity,1:3))
    allocate(xprev_tmp(1:new_capacity,1:3))
    allocate(v_tmp(1:new_capacity,1:3))
    allocate(v_e_tmp(1:new_capacity,1:3))
    allocate(t_tmp(1:new_capacity))
    allocate(xg_tmp(1:new_capacity,1:2))
    allocate(life_tmp(1:new_capacity,1:2))
    allocate(vzin_tmp(1:new_capacity))
    allocate(weight_tmp(1:new_capacity))

    np_tmp=0
    id_tmp=0
    origin_tmp=0
    passed_tmp=0
    predicted_tmp=0
    turn_tmp=0
    mirror_work_tmp=0.0d0
    ir_tmp=0
    x_tmp=0.0d0
    xprev_tmp=0.0d0
    v_tmp=0.0d0
    v_e_tmp=0.0d0
    t_tmp=0.0d0
    xg_tmp=0.0d0
    life_tmp=0.0d0
    vzin_tmp=0.0d0
    weight_tmp=1.0d0

    np_tmp(1:n_active)=np(1:n_active)
    id_tmp(1:n_active)=particle_id(1:n_active)
    origin_tmp(1:n_active)=particle_origin(1:n_active)
    passed_tmp(1:n_active)=mirror_passed(1:n_active)
    predicted_tmp(1:n_active)=mirror_predicted_pass(1:n_active)
    turn_tmp(1:n_active)=mirror_turn_state(1:n_active)
    mirror_work_tmp(1:n_active,1:3)=mirror_pre_diag_work(1:n_active,1:3)
    vzin_tmp(1:n_active)=vz_inject(1:n_active)
    ir_tmp(1:n_active,1:2)=ir1_iz1_grid(1:n_active,1:2)
    x_tmp(1:n_active,1:3)=x(1:n_active,1:3)
    xprev_tmp(1:n_active,1:3)=x_previous(1:n_active,1:3)
    v_tmp(1:n_active,1:3)=v(1:n_active,1:3)
    v_e_tmp(1:n_active,1:3)=v_e(1:n_active,1:3)
    t_tmp(1:n_active)=t_np(1:n_active)
    xg_tmp(1:n_active,1:2)=x_to_grid(1:n_active,1:2)
    life_tmp(1:n_active,1:2)=life_and_ek(1:n_active,1:2)
    weight_tmp(1:n_active)=particle_weight_ratio(1:n_active)

    deallocate(np,particle_id,particle_origin,mirror_passed,mirror_predicted_pass,mirror_turn_state, &
        mirror_pre_diag_work,vz_inject, &
        ir1_iz1_grid,x,x_previous,v,v_e,t_np,x_to_grid,life_and_ek,particle_weight_ratio)
    allocate(np(1:new_capacity))
    allocate(particle_id(1:new_capacity))
    allocate(particle_origin(1:new_capacity),mirror_passed(1:new_capacity),mirror_predicted_pass(1:new_capacity))
    allocate(mirror_turn_state(1:new_capacity))
    allocate(mirror_pre_diag_work(1:new_capacity,1:3))
    allocate(vz_inject(1:new_capacity))
    allocate(ir1_iz1_grid(1:new_capacity,1:2))
    allocate(x(1:new_capacity,1:3))
    allocate(x_previous(1:new_capacity,1:3))
    allocate(v(1:new_capacity,1:3))
    allocate(v_e(1:new_capacity,1:3))
    allocate(t_np(1:new_capacity))
    allocate(x_to_grid(1:new_capacity,1:2))
    allocate(life_and_ek(1:new_capacity,1:2))
    allocate(particle_weight_ratio(1:new_capacity))

    np=np_tmp
    particle_id=id_tmp
    particle_origin=origin_tmp
    mirror_passed=passed_tmp
    mirror_predicted_pass=predicted_tmp
    mirror_turn_state=turn_tmp
    mirror_pre_diag_work=mirror_work_tmp
    vz_inject=vzin_tmp
    ir1_iz1_grid=ir_tmp
    x=x_tmp
    x_previous=xprev_tmp
    v=v_tmp
    v_e=v_e_tmp
    t_np=t_tmp
    x_to_grid=xg_tmp
    life_and_ek=life_tmp
    particle_weight_ratio=weight_tmp
    n_capacity=new_capacity
end subroutine ensure_particle_capacity

subroutine mcc_main_accounted
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer*4 :: ip_mcc,numerical_failure_count,first_failure_index
    real*8 :: ek_before,ek_after,v2_ion,v2_electron,v2_limit
    logical :: particle_invalid

    ek_before=0.0d0
    !$omp parallel do default(shared) private(ip_mcc) reduction(+:ek_before) schedule(static)
    do ip_mcc=1,n_active
        ek_before=ek_before+particle_weight_ratio(ip_mcc)*mass_q_i_05*sum(v(ip_mcc,1:3)**2)
    enddo
    !$omp end parallel do
    if(.not.ieee_is_finite(ek_before))then
        write(*,*) 'FATAL ERROR: nonfinite particle energy immediately before MCC.'
        error stop 90
    endif

    call mcc_main

    ek_after=0.0d0
    numerical_failure_count=0
    first_failure_index=n_active+1
    v2_limit=(0.1d0*c)**2
    !$omp parallel do default(shared) private(ip_mcc,v2_ion,v2_electron,particle_invalid) &
    !$omp& reduction(+:ek_after,numerical_failure_count) reduction(min:first_failure_index) schedule(static)
    do ip_mcc=1,n_active
        particle_invalid=.not.all(ieee_is_finite(v(ip_mcc,1:3))) .or. &
            .not.all(ieee_is_finite(v_e(ip_mcc,1:3)))
        if(.not.particle_invalid)then
            if(maxval(abs(v(ip_mcc,1:3)))>0.1d0*c .or. &
                maxval(abs(v_e(ip_mcc,1:3)))>0.1d0*c)then
                particle_invalid=.true.
            else
                v2_ion=sum(v(ip_mcc,1:3)**2)
                v2_electron=sum(v_e(ip_mcc,1:3)**2)
                particle_invalid=.not.ieee_is_finite(v2_ion) .or. &
                    .not.ieee_is_finite(v2_electron) .or. &
                    v2_ion>v2_limit .or. v2_electron>v2_limit
            endif
        endif
        if(particle_invalid)then
            numerical_failure_count=numerical_failure_count+1
            first_failure_index=min(first_failure_index,ip_mcc)
            cycle
        endif
        ek_after=ek_after+particle_weight_ratio(ip_mcc)*mass_q_i_05*v2_ion
    enddo
    !$omp end parallel do
    if(numerical_failure_count>0 .or. .not.ieee_is_finite(ek_after))then
        write(*,*) 'FATAL ERROR: MCC produced nonfinite or superluminal particle state.'
        write(*,*) 'step, failures, first particle index = ',it,numerical_failure_count,first_failure_index
        error stop 91
    endif
    ! This is the ion-side energy exchanged by the MCC operator (including its
    ! finite-sample residual).  Keeping it separate prevents real i-e exchange
    ! from being mislabeled as RK4 numerical heating.
    particle_collision_work_tol=particle_collision_work_tol+ek_after-ek_before
end subroutine mcc_main_accounted

subroutine find_power
    use the_whole_varibles
    implicit none
    real*8 :: Ek_i_total, Ek_e_total
    real*8 :: Ek_loss_interval_joules, Ek_inject_interval_joules, energy_gain_interval
    real*8 :: power_window
    integer :: ip_power

    power_window=real(power_window_steps,8)*dt
    if(mod(it,power_window_steps)==0)then
        Ek_loss_interval_joules = sum(Ek_loss_tol(1:4)) * n_macro * qe_abs
        Ek_inject_interval_joules = Ek_inject_tol * n_macro * qe_abs

        power_loss_ave(1:4)=n_macro*qe_abs*Ek_loss_tol(1:4)/power_window
        Ek_loss_ave(1:4)=Ek_loss_tol(1:4)/num_loss(1:4)
        rec_t(30:33)=num_loss(1:4)
        Ek_loss_cumulative = Ek_loss_cumulative + sum(Ek_loss_tol(1:4))
        
        Ek_i_total = 0.0
        !$omp parallel do default(shared) private(ip_power) reduction(+:Ek_i_total) schedule(static)
        do ip_power=1,n_active
            Ek_i_total = Ek_i_total + particle_weight_ratio(ip_power)*mass_q_i_05*sum(v(ip_power,1:3)**2)
        enddo
        !$omp end parallel do
        Ek_e_total = mass_q_e_05 * sum(v_e(1:n_active,1:3)**2)
        Ek_total_current_joules = Ek_i_total * n_macro * qe_abs

        energy_gain_interval = (Ek_total_current_joules - Ek_total_last_joules) &
                             + Ek_loss_interval_joules - Ek_inject_interval_joules
        
        if (power_window > 1.0e-12) then
            absorbed_power = energy_gain_interval / power_window
            particle_rf_power=particle_rf_work_tol*n_macro*qe_abs/power_window
            particle_es_power=particle_es_work_tol*n_macro*qe_abs/power_window
            particle_numerical_power=particle_numerical_work_tol*n_macro*qe_abs/power_window
            particle_collision_power=particle_collision_work_tol*n_macro*qe_abs/power_window
        else
            absorbed_power = 0.0
            particle_rf_power=0.0d0
            particle_es_power=0.0d0
            particle_numerical_power=0.0d0
            particle_collision_power=0.0d0
        endif
        particle_power_sample_t=t

        if(rf_pic_coupling)call record_pic_energy_window(power_window,Ek_inject_interval_joules)
        Ek_total_last_joules = Ek_total_current_joules

        num_loss=1e-2
        Ek_loss_tol=0.
        Ek_inject_tol=0.0d0
        particle_rf_work_tol=0.0d0
        particle_es_work_tol=0.0d0
        particle_numerical_work_tol=0.0d0
        particle_collision_work_tol=0.0d0
        
        call find_irf_now
        call record_loading_history(1)
    endif
end subroutine find_power

!subroutine filter_1d(ndata,data_in)
    !implicit none
    !integer::ndata,idata
    !real*8::w,data_in(1:ndata),data_out(1:ndata)
    !w=0.5
    !
    !idata=1;      data_out(idata)=.5*(data_in(idata)+data_in(idata+1))
    !idata=ndata;  data_out(idata)=.5*(data_in(idata)+data_in(idata-1))
    !do idata=2,ndata-1
    !    data_out(idata)=.25*(data_in(idata-1)+2.*data_in(idata)+data_in(idata+1))
    !enddo
    !data_in=data_out
!end subroutine filter_1d


!subroutine filter_2d(nrdata,nzdata,data_in)
    !implicit none
    !integer::nrdata,nzdata,irdata,izdata
    !real*8::data_in(1:nrdata,1:nzdata),data_out(1:nrdata,1:nzdata)
    !
    !data_out=data_in
    !do irdata=2,nrdata-1
    !    do izdata=2,nzdata-1
    !        data_out(irdata,izdata)=1./6.*(2.*data_in(irdata,izdata)+data_in(irdata-1,izdata)+&
    !            & data_in(irdata+1,izdata)+data_in(irdata,izdata-1)+data_in(irdata,izdata+1))
    !    enddo
    !enddo
    !irdata=1 ;     data_out(irdata,2:nzdata-1)=0.25*data_in(irdata,1:nzdata-2)+&
    !    &        .5*data_in(irdata,2:nzdata-1)+0.25*data_in(irdata,3:nzdata)
    !irdata=nrdata; data_out(irdata,2:nzdata-1)=0.25*data_in(irdata,1:nzdata-2)+&
    !    &       0.5*data_in(irdata,2:nzdata-1)+0.25*data_in(irdata,3:nzdata)
    !izdata=1 ;     data_out(2:nrdata-1,izdata)=0.25*data_in(1:nrdata-2,izdata)+&
    !    &       0.5*data_in(2:nrdata-1,izdata)+0.25*data_in(3:nrdata,izdata)
    !izdata=nzdata; data_out(2:nrdata-1,izdata)=0.25*data_in(1:nrdata-2,izdata)+&
    !    &       0.5*data_in(2:nrdata-1,izdata)+0.25*data_in(3:nrdata,izdata)
    !
    !data_in(1:nrdata,1:nzdata)=data_out(1:nrdata,1:nzdata)
!end subroutine filter_2d

!subroutine interp_1d(n_bef,n_aft,x_bef,x_aft,data_bef,data_aft)
    !implicit none
    !integer::n_bef,n_aft
    !real*8::x_bef(1:n_bef),x_aft(1:n_aft),data_bef(1:n_bef),data_aft(1:n_aft)
    !integer::I_x,ix_aft,ix_bef1,ix_bef2
    !real*8::s1,s2,dx_bef,min_x,xtp,dx_tp1,dx_tp2
    !
    !dx_bef=x_bef(2)-x_bef(1)
    !do ix_aft=1,n_aft
    !    xtp=x_aft(ix_aft)
    !    I_x=minloc(abs(xtp-x_bef),1);
    !    min_x=xtp-x_bef(I_x);
    !    if (min_x<0)then
    !        ix_bef1=I_x-1;
    !        ix_bef2=I_x;
    !    else
    !        ix_bef1=I_x;
    !        ix_bef2=I_x+1;
    !    endif
    !    if(ix_bef1<1)ix_bef1=1
    !    if(ix_bef2>n_bef)ix_bef2=n_bef
    !    dx_tp1=xtp-x_bef(ix_bef1);
    !    dx_tp2=x_bef(ix_bef2)-xtp;
    !    s1=dx_tp1/dx_bef;
    !    s2=1.-s1;
    !    data_aft(ix_aft)=s2*data_bef(ix_bef1)+s1*data_bef(ix_bef2);
    !enddo
    !continue
!end subroutine interp_1d

!subroutine interp_0d(n_bef,x_bef,x_aft,data_bef,data_aft)
    !implicit none
    !integer::n_bef
    !real*8::x_bef(1:n_bef),x_aft,data_bef(1:n_bef),data_aft
    !integer::I_x,ix_bef1,ix_bef2
    !real*8::s1,s2,dx_bef,min_x,xtp,dx_tp1,dx_tp2
    !dx_bef=x_bef(2)-x_bef(1)
    !
    !xtp=x_aft
    !I_x=minloc(abs(xtp-x_bef),1);
    !min_x=xtp-x_bef(I_x);
    !if (min_x<0)then
    !    ix_bef1=I_x-1;
    !    ix_bef2=I_x;
    !else
    !    ix_bef1=I_x;
    !    ix_bef2=I_x+1;
    !endif
    !if(ix_bef1<1)ix_bef1=1
    !if(ix_bef2>n_bef)ix_bef2=n_bef
    !dx_tp1=xtp-x_bef(ix_bef1);
    !dx_tp2=x_bef(ix_bef2)-xtp;
    !s1=dx_tp1/dx_bef;
    !s2=1.-s1;
    !data_aft=s2*data_bef(ix_bef1)+s1*data_bef(ix_bef2);
    !continue
!end subroutine interp_0d


subroutine accumulateStatisticBeforeFDFD
    USE the_whole_varibles
    implicit none
    logical :: need_statistic

    need_statistic = iswitch_v_closure_type==2 .or. iswitch_T_closure_type==2 .or. rec_dielectric_stat==1
    if(.not. need_statistic)return

    if(mod(int(it,8)+int(steps_per_rf_period,8),int(fdfd_interval_steps,8))==0_8 .and. &
        it>rf_power_on_step .and. it<=rf_power_end_step .and. statistic_trigger==0)then
        statistic_trigger=1
        statistic_acc_number=0
        statistic_ready=0
        nu_depo=0.0d0
        u2_depo=0.0d0
        t_depo=0.0d0
        n_depo=0.0d0
        n_eff_depo=0.0d0
        if(rf_pic_coupling)then
            rf_pic_density_sum=0d0
            rf_pic_te_sum=0d0
        endif
    endif

    call findStatistic
    if(rf_pic_coupling.and.statistic_trigger==1)then
        rf_pic_density_sum=rf_pic_density_sum+n_macro*density_2D
        rf_pic_te_sum=rf_pic_te_sum+te_2D
    endif
end subroutine accumulateStatisticBeforeFDFD


subroutine prepareStatisticForFDFD
    USE the_whole_varibles
    implicit none
    logical :: need_statistic

    statistic_ready=0
    need_statistic = iswitch_v_closure_type==2 .or. iswitch_T_closure_type==2 .or. rec_dielectric_stat==1
    if(.not. need_statistic)return

    if(statistic_trigger==1 .and. statistic_acc_number>0)then
        nu_depo=nu_depo/real(statistic_acc_number)
        u2_depo=u2_depo/real(statistic_acc_number)
        n_depo=n_depo/real(statistic_acc_number)
        n_eff_depo=n_eff_depo/real(statistic_acc_number)
        call calculateTemperatureStatistic
        nu_depo_in_FDFD=nu_depo
        ! A background-only run has no subsequent dielectric assembly.  Apply
        ! the same occupancy gate, temperature floor, drift relaxation, and
        ! optional anisotropy refinement here so the recorded snapshot contains
        ! the effective local closure that an online RF solve would have used.
        t_in_dielectric(:,:,1)=TminLim
        t_in_dielectric(:,:,2)=TminLim
        where(n_eff_depo>=closure_min_effective_particles .and. n_depo>=1.0d-10 &
            .and. t_depo(:,:,1)>=TminLim)
            t_in_dielectric(:,:,1)=t_depo(:,:,1)
        endwhere
        where(n_eff_depo>=closure_min_effective_particles .and. n_depo>=1.0d-10 &
            .and. t_depo(:,:,2)>=TminLim)
            t_in_dielectric(:,:,2)=t_depo(:,:,2)
        endwhere
        select case(refine_T_before_diel_type)
        case(1)
            t_in_dielectric(:,:,2)=t_in_dielectric(:,:,1)
        case(2)
            where(t_in_dielectric(:,:,2)/t_in_dielectric(:,:,1)>anisotropy_limit)
                t_in_dielectric(:,:,2)=t_in_dielectric(:,:,1)*anisotropy_limit
            endwhere
        case(3)
            t_in_dielectric(:,:,2)=(t_in_dielectric(:,:,1)+ &
                2.0d0*t_in_dielectric(:,:,2))/3.0d0
            t_in_dielectric(:,:,1)=t_in_dielectric(:,:,2)
        end select
        if(iswitch_rf_solver==0)then
            where(n_eff_depo>=closure_min_effective_particles .and. n_depo>=1.0d-10)
                vl_closure_prev=(1.0d0-alpha_v)*vl_closure_prev+alpha_v*nu_depo(:,:,6)
            endwhere
            nu_depo_in_FDFD(:,:,6)=vl_closure_prev
        endif
        statistic_ready=1
    endif

    if(rf_pic_coupling)rf_pic_samples=statistic_acc_number
    statistic_trigger=0
    statistic_acc_number=0
end subroutine prepareStatisticForFDFD


subroutine calculateTemperatureStatistic
    USE the_whole_varibles
    implicit none

    t_depo(:,:,1)=2.0d0*mass_q_i_05*max(u2_depo(:,:,1)-nu_depo(:,:,6)**2,0.0d0)
    t_depo(:,:,2)=mass_q_i_05*max(u2_depo(:,:,2)-nu_depo(:,:,5)**2-nu_depo(:,:,7)**2,0.0d0)
end subroutine calculateTemperatureStatistic


subroutine findStatistic
    USE the_whole_varibles
    implicit none
    
    real*8 :: rtp, sinth, costh
    real*8 :: xx, yy, zz
    real*8 :: vx, vy, vz, vr, vth, vl, vpr
    !vcar    (vx, vy,  vz )
    !vcyl    (vr, vth, vz )
    !vmag    (vl, vpr, vth)
    !uip     (vx, vy, vz, vr, vth, vl, vpr)
    real*8 :: uip(7)
    real*8 :: u2ip(2)

    real*8 :: s1,s2,s3,s4,vtp2,particle_stat_weight
    integer*4 :: ir2,ir1,iz2,iz1

    real*8 :: magdir(1:3)
    real*8 :: br, bz, bb

    integer*4 :: n_sm
    integer*4 :: i_comp
    logical :: valid_particle
    logical, save :: phase_history_initialized=.false.
    real*8, allocatable, save :: nu_now(:,:,:), u2_now(:,:,:), n_now(:,:), n2_now(:,:), n_eff_now(:,:)

    if(statistic_trigger/=1)return

    if(.not. allocated(nu_now))then
        allocate(nu_now(1:nr,1:nz,1:7), u2_now(1:nr,1:nz,1:2), &
            n_now(1:nr,1:nz),n2_now(1:nr,1:nz),n_eff_now(1:nr,1:nz))
    endif

    call find_x_to_grid
    statistic_acc_number=statistic_acc_number+1

    nu_now=0.0d0
    u2_now=0.0d0
    n_now=0.0d0
    n2_now=0.0d0
    n_eff_now=0.0d0
    do ip = 1, n_active
        if(x(ip,3)<=z_inject_plane)cycle
        call calcRaw
        if(valid_particle)call depoStatistic
    end do
    ! Kish effective population is computed from one instantaneous deposition,
    ! before spatial smoothing.  Repeated appearances of the same particles in
    ! later RF-phase samples therefore do not falsely increase this diagnostic.
    where(n2_now>tiny(1.0d0))
        n_eff_now=n_now**2/n2_now
    end where
    n_eff_depo=n_eff_depo+n_eff_now
    call smooStatistic
    ! Smooth conservative particle moments and their weights first.  Smoothing
    ! already-normalised velocities gives empty cells the same weight as dense
    ! cells and biases both drift and temperature toward zero.
    call restStatistic
    if(rec_dielectric_stat==1)call recordPhaseStatistic

    nu_depo=nu_depo+nu_now
    u2_depo=u2_depo+u2_now
    n_depo=n_depo+n_now

contains
    subroutine calcRaw
        xx = x(ip,1)
        yy = x(ip,2)
        zz = x(ip,3)
        vx = v(ip,1)
        vy = v(ip,2)
        vz = v(ip,3)

        rtp = sqrt(xx**2 + yy**2) + 1e-20
        sinth = yy / rtp
        costh = xx / rtp

        vr = vx * costh + vy * sinth
        vth = -vx * sinth + vy * costh
        
        s1=x_to_grid(ip,1)*x_to_grid(ip,2)
        s2=x_to_grid(ip,1)*(1.-x_to_grid(ip,2))
        s3=(1.-x_to_grid(ip,1))*(1.-x_to_grid(ip,2))
        s4=(1.-x_to_grid(ip,1))*x_to_grid(ip,2)

        ir1=ir1_iz1_grid(ip,1)
        iz1=ir1_iz1_grid(ip,2)
        ir2=ir1+1
        iz2=iz1+1

        valid_particle = ir1>=1 .and. ir2<=nr .and. &
            iz1>=iz_inject_plane .and. iz2<=nz
        if(.not. valid_particle)return
        call normalize_active_cic(ir1,iz1,s3,s2,s1,s4,valid_particle)
        if(.not.valid_particle)return
        particle_stat_weight=particle_weight_ratio(ip)
        s1=s1*particle_stat_weight
        s2=s2*particle_stat_weight
        s3=s3*particle_stat_weight
        s4=s4*particle_stat_weight

        br=s3*b0_DC(ir1,iz1,1)+s1*b0_DC(ir2,iz2,1)+s2*b0_DC(ir2,iz1,1)+s4*b0_DC(ir1,iz2,1);
        bz=s3*b0_DC(ir1,iz1,3)+s1*b0_DC(ir2,iz2,3)+s2*b0_DC(ir2,iz1,3)+s4*b0_DC(ir1,iz2,3);
        bb=max(sqrt(br**2+bz**2),1.0d-20)

        magdir(1)=br/bb
        magdir(2)=0.0d0
        magdir(3)=bz/bb

        vl=vr*magdir(1)+vz*magdir(3)
        vpr=vr*magdir(3)-vz*magdir(1)
        
        uip = (/vx, vy, vz, vr, vth, vl, vpr/)
        u2ip = (/vl**2, vpr**2+vth**2/)
    end subroutine calcRaw

    subroutine depoStatistic
        nu_now(ir1,iz1,:)=nu_now(ir1,iz1,:)+s3*uip(:)
        nu_now(ir2,iz2,:)=nu_now(ir2,iz2,:)+s1*uip(:)
        nu_now(ir2,iz1,:)=nu_now(ir2,iz1,:)+s2*uip(:)
        nu_now(ir1,iz2,:)=nu_now(ir1,iz2,:)+s4*uip(:)

        u2_now(ir1,iz1,:)=u2_now(ir1,iz1,:)+s3*u2ip(:)
        u2_now(ir2,iz2,:)=u2_now(ir2,iz2,:)+s1*u2ip(:)
        u2_now(ir2,iz1,:)=u2_now(ir2,iz1,:)+s2*u2ip(:)
        u2_now(ir1,iz2,:)=u2_now(ir1,iz2,:)+s4*u2ip(:)

        n_now(ir1,iz1)=n_now(ir1,iz1)+s3
        n_now(ir2,iz2)=n_now(ir2,iz2)+s1
        n_now(ir2,iz1)=n_now(ir2,iz1)+s2
        n_now(ir1,iz2)=n_now(ir1,iz2)+s4
        n2_now(ir1,iz1)=n2_now(ir1,iz1)+s3*s3
        n2_now(ir2,iz2)=n2_now(ir2,iz2)+s1*s1
        n2_now(ir2,iz1)=n2_now(ir2,iz1)+s2*s2
        n2_now(ir1,iz2)=n2_now(ir1,iz2)+s4*s4
    end subroutine depoStatistic

    subroutine restStatistic
        do i_comp=1,7
            nu_now(:,iz_inject_plane:nz,i_comp)=nu_now(:,iz_inject_plane:nz,i_comp) &
                /max(n_now(:,iz_inject_plane:nz),1.0d-20)
        enddo
        do i_comp=1,2
            u2_now(:,iz_inject_plane:nz,i_comp)=u2_now(:,iz_inject_plane:nz,i_comp) &
                /max(n_now(:,iz_inject_plane:nz),1.0d-20)
        enddo
        if(iz_inject_plane>1)then
            nu_now(:,1:iz_inject_plane-1,:)=0.0d0
            u2_now(:,1:iz_inject_plane-1,:)=0.0d0
            n_now(:,1:iz_inject_plane-1)=0.0d0
        endif
    end subroutine restStatistic

    subroutine smooStatistic
        if(iswitch_wall_expansion==2)then
            ir1=1;ir2=nrp_max;iz1=iz_inject_plane;iz2=nz;
        else
            ir1=1;ir2=nr_vac(1);iz1=iz_inject_plane;iz2=nz;
        endif
        do itp=1,2
            if(itp==1)n_sm=3
            if(itp==2)n_sm=2
            if(iswitch_wall_expansion==2)then
                call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2,n_now(ir1:ir2,iz1:iz2))
                do i_comp=1,7
                    call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2, &
                        nu_now(ir1:ir2,iz1:iz2,i_comp))
                enddo
                do i_comp=1,2
                    call smooth_2d_cylindrical(n_sm,2*n_sm,ir1,ir2,iz1,iz2, &
                        u2_now(ir1:ir2,iz1:iz2,i_comp))
                enddo
            else
                call smooth_2d(n_sm,2*n_sm,ir1,nrp_source,iz1,iz2,n_now(ir1:nrp_source,iz1:iz2))
                do i_comp=1,7
                    call smooth_2d(n_sm,2*n_sm,ir1,nrp_source,iz1,iz2, &
                        nu_now(ir1:nrp_source,iz1:iz2,i_comp))
                enddo
                do i_comp=1,2
                    call smooth_2d(n_sm,2*n_sm,ir1,nrp_source,iz1,iz2, &
                        u2_now(ir1:nrp_source,iz1:iz2,i_comp))
                enddo
            endif
        enddo
    end subroutine smooStatistic

    subroutine recordPhaseStatistic
        integer :: phase_unit,ir_phase,iz_phase,iz_res_phase,n_populated
        real*8 :: phase_rf,t_para_axis,t_perp_axis,neff_min,neff_mean,neff_max

        if(.not.phase_history_initialized)then
            open(newunit=phase_unit,file=trim(outputDir)//'1statistic_phase_history.dat', &
                status='replace',action='write')
            write(phase_unit,'(a)') '# One line per PIC sample in each one-RF-period closure window.'
            write(phase_unit,'(a)') '# Repeated time samples do not increase n_eff; n_eff is instantaneous Kish CIC population.'
            write(phase_unit,'(a)') '# t_s period it maxwellcount window_sample rf_phase axis_iz axis_z_m ' // &
                'axis_n_eff axis_n_depo axis_vparallel_mps axis_Tparallel_eV axis_Tperp_eV ' // &
                'populated_n_eff_min populated_n_eff_mean populated_n_eff_max'
            phase_history_initialized=.true.
        else
            open(newunit=phase_unit,file=trim(outputDir)//'1statistic_phase_history.dat', &
                status='unknown',position='append',action='write')
        endif

        iz_res_phase=minloc(abs(b0_DC(1,:,4)-B_resonance),1)
        t_para_axis=2.0d0*mass_q_i_05*max(u2_now(1,iz_res_phase,1)-nu_now(1,iz_res_phase,6)**2,0.0d0)
        t_perp_axis=mass_q_i_05*max(u2_now(1,iz_res_phase,2)-nu_now(1,iz_res_phase,5)**2 &
            -nu_now(1,iz_res_phase,7)**2,0.0d0)
        phase_rf=modulo(t,trf)/trf
        neff_min=huge(1.0d0)
        neff_mean=0.0d0
        neff_max=0.0d0
        n_populated=0
        do iz_phase=iz_inject_plane,nz
            do ir_phase=1,nr_wall(iz_phase)
                if(n_eff_now(ir_phase,iz_phase)<=0.0d0)cycle
                neff_min=min(neff_min,n_eff_now(ir_phase,iz_phase))
                neff_mean=neff_mean+n_eff_now(ir_phase,iz_phase)
                neff_max=max(neff_max,n_eff_now(ir_phase,iz_phase))
                n_populated=n_populated+1
            enddo
        enddo
        if(n_populated>0)then
            neff_mean=neff_mean/real(n_populated,8)
        else
            neff_min=0.0d0
        endif
        write(phase_unit,'(2(es24.16e3,1x),4(i0,1x),10(es24.16e3,1x))') &
            t,t/trf,it,maxwellcount,statistic_acc_number,iz_res_phase,phase_rf,z(iz_res_phase), &
            n_eff_now(1,iz_res_phase),n_now(1,iz_res_phase),nu_now(1,iz_res_phase,6), &
            t_para_axis,t_perp_axis,neff_min,neff_mean,neff_max
        close(phase_unit)
    end subroutine recordPhaseStatistic
end subroutine findStatistic
