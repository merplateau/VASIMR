subroutine antenna(build_modal_source)
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    logical, intent(in) :: build_modal_source
    logical :: do_build_modal_source,dual_strip,quarter_turn
    real*8:: width_r,width_th,width_z,spacing_th,la,ra_p,z1_m,z2_p,elth,elz
    real*8:: z1,z2,z3,z4,ra1
    real*8:: sq_rz,sq_rth,j_loop,j_helical
    real*8 :: overlap_r,overlap_z
    real*8:: alpha,beta,band_factor,end_sinc
    integer::nz1m,nz2p1,nz2p,nz1m1,nrz_dz,nrz_dr,nz1,nz2,nz3,nz4,nra1
    complex*16 ::c1,c2,end_factor
    real*8 :: j_loop_nor,j_helical_nor !ja_value_nor,
    integer iswitch_right_antenna,nz1_right,nz2_right
    integer :: nmlid

    namelist /antennaConfig/ &
        & ra, &
        & za, &
        & width_r, &
        & width_z, &
        & width_th, &
        & spacing_th, &
        & la

    do_build_modal_source=build_modal_source
    dual_strip=iswitch_antenna_type==11.or.iswitch_antenna_type==12
    quarter_turn=iswitch_antenna_type==4.or.iswitch_antenna_type==12
    spacing_th=-1.0D0

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=antennaCOnfig)
    close(nmlid)
    if(iswitch_antenna_type==4)spacing_th=0d0 ! No pair spacing for one strip per side.
    if(dual_strip.or.quarter_turn)then
        if(.not.all(ieee_is_finite((/ra,za,width_r,width_z,width_th,spacing_th,la/))))then
            write(*,*) 'FATAL ERROR: helical antenna geometry must be finite.'
            error stop 63
        endif
        if(ra<=0.0d0 .or. width_r<=0.0d0 .or. width_z<=0.0d0 .or. &
            width_th<=0.0d0 .or. la<=0.0d0 .or. (dual_strip.and.spacing_th<=0.0d0))then
            write(*,*) 'FATAL ERROR: helical antenna radii, widths, length, and spacing must be positive.'
            error stop 64
        endif
        if(dual_strip.and.spacing_th<=width_th)then
            write(*,*) 'FATAL ERROR: helical antenna requires spacing_th > width_th.'
            error stop 65
        endif
        if(max(spacing_th,width_th)>=pi*ra)then
            write(*,*) 'FATAL ERROR: helical antenna requires strip width and spacing < pi*ra.'
            error stop 66
        endif
        if(ra<rs .or. ra+width_r>rs+rl .or. za-0.5d0*la-width_z<zs .or. &
            za+0.5d0*la+width_z>zs+zl)then
            write(*,*) 'FATAL ERROR: helical antenna source cross-section lies outside the FDFD domain.'
            error stop 67
        endif
    endif

    !1-on  0-off: another antenna (f=frequency) symmetrical to the main antenna.
    iswitch_right_antenna=0;
    
    !antenna set
    !ra=0.075 !@namelist
    !za=0.00 !@namelist
    !width_r=0.01 !@namelist
    !width_z=0.04 !@namelist
    !width_th=width_z; !@namelist
    !spacing_th: centerline arc spacing, required for types 11 and 12
    !la=0.1 !@namelist
    !---only for helical and Nagoya antenna---!

    if(iswitch_RF2==1 .and. mod(maxwellcount,2)==1)then
        za=-0.17
    endif


    ra1=ra+width_r
    z1=za-la/2;
    z2=z1+la;
    z3=za-width_z/2.;
    z4=za+width_z/2.
    z1_m=z1-width_z
    z2_p=z2+width_z
    !---only for helical antenna---!

    rz_ant_region(1)=ra-width_r
    rz_ant_region(2)=ra+width_r*2
    rz_ant_region(3)=za-width_z;
    rz_ant_region(4)=za+width_z;


    !===================== by Xuad =====================!
    nra=1+nint((nr-1)*(ra-rs)/rl);
    nra1=1+nint((nr-1)*(ra1-rs)/rl)
    !nra1=1+nint((nr-1)*ra_p/rl);

    nza=1+nint((nz-1)*(za-zs)/zl)  ;
    nz1=1+nint((nz-1)*(z1-zs)/zl);
    nz2=1+nint((nz-1)*(z2-zs)/zl);
    nz3=1+nint((nz-1)*(z3-zs)/zl)  ;
    nz4=1+nint((nz-1)*(z4-zs)/zl)
    nz1m=1+nint((nz-1)*(z1_m-zs)/zl);
    nz1m1=nz1-1;
    nz2p=1+nint((nz-1)*(z2_p-zs)/zl);
    nz2p1=nz2+1;
    !nzp1=1+nint((nz-1)*zp1/zl);
    !nzp2=1+nint((nz-1)*zp2/zl)

    nz1_right=nz-nz4
    nz2_right=nz-nz3

    if(dual_strip.or.quarter_turn)then
        if(nra<1 .or. nra1>nr .or. nra1<nra .or. nz1<1 .or. nz2>nz .or. &
            nz2<nz1 .or. nz1m<1 .or. nz1m1<nz1m .or. &
            nz2p1>nz2p .or. nz2p>nz)then
            write(*,*) 'FATAL ERROR: helical antenna snaps to an empty or out-of-range grid region.'
            write(*,*) 'radial indices = ',nra,nra1,' axial indices = ',nz1m,nz1m1,nz1,nz2,nz2p1,nz2p
            error stop 68
        endif
    endif

    !1:4  r1 r2 z1 z2
    !not use the shield_region
    Nrz_shield_region1(1)=1+nint((nr-1)*((ra-width_r-rs))/rl);
    Nrz_shield_region1(2)=nr;
    Nrz_shield_region1(3)=1+nint((nz-1)*((za-width_z*2-zs))/zl)  ;
    Nrz_shield_region1(4)=1+nint((nz-1)*((za+width_z*3-zs))/zl)  ;

    Nrz_shield_region2(1:2)=Nrz_shield_region1(1:2)
    Nrz_shield_region2(3)=nz-Nrz_shield_region1(4)
    Nrz_shield_region2(4)=nz-Nrz_shield_region1(3)


    !===================== by Xuad =====================!
    elth=pi*ra/sqrt((pi*ra)**2+la**2);
    elz=la/sqrt((pi*ra)**2+la**2);

    nrz_dr=nint(nr*width_r/rl)
    nrz_dz=nint(nz*width_z/zl)

    sq_rz=width_r*width_z
    sq_rth=width_r*width_th

    j_loop_nor=1./sq_rz
    j_helical_nor=1./sq_rth

    ! fun_ini calls this routine before the FDFD mode loop solely to establish
    ! geometry such as nza and antenna regions.  Return before the first access
    ! to global m so initialization is independent of undefined modal state.
    if(.not.do_build_modal_source)then
        ja_m_nor=0.0d0
        return
    endif

    im=m*i
    imp=im*pi
    ja_m_nor=0.D0;
    !--------------------------Antenna current set--------------------------!
    !!-----single loop----------!
    if(iswitch_antenna_type==0)then
        if (m==0) ja_m_nor(nra:nra1,nz3:nz4,2)=j_loop_nor;
        if(iswitch_right_antenna==1 .and. m==0) ja_m_nor(nra:nra1,nz1_right:nz2_right,2)=j_loop_nor;
    endif
    !!-----single loop----------!


    !-----half loop antenna----------!
    if(iswitch_antenna_type==2)then
        if (m==0) then
            !----------z=center---------!
            ja_m_nor(nra:nra1,nz3:nz4,2)=j_loop_nor/4
        else
            !----------z=center---------!
            ja_m_nor(nra:nra1,nz3:nz4,2)=j_loop_nor*(1-exp(-imp))/(4*imp) !!!
        endif
    endif
    !-----half loop antenna----------!


    if(iswitch_antenna_type==-1 .or. iswitch_antenna_type==1 .or. iswitch_antenna_type==3)then
        if (m==0) then
            !----------z=z1 &z=z2---------!
            ja_m_nor(nra:nra1,nz1m:nz1m1,2)=0.0D0
            ja_m_nor(nra:nra1,nz2p1:nz2p,2)=0.0D0
            !----------z1<z<z2---------!
            ja_m_nor(nra:nra1,nz1:nz2,2)=0;
            ja_m_nor(nra:nra1,nz1:nz2,3)=0;
        else
            !----------z=z1---------!
            ja_m_nor(nra:nra1,nz1m:nz1m1,2)=j_loop_nor*(1-exp(-imp))/(4*imp)
            !----------z=z2---------!
            if(iswitch_antenna_type /= 3) ja_m_nor(nra:nra1,nz2p1:nz2p,2)=j_loop_nor*(1-exp(-imp))/(4*imp)
            if(iswitch_antenna_type == 3) ja_m_nor(nra:nra1,nz2p1:nz2p,2)=-j_loop_nor*(1-exp(-imp))/(4*imp)

            !----------z1<z<z2---------!
            c1=im*width_th/(2*ra)

            !-----Right helical antenna----------!
            if(iswitch_antenna_type==1)then
                do ir=nra,nra1
                    do iz=nz1,nz2
                        c2=j_helical_nor/elz*(1-exp(-imp))*exp(-imp*(z(iz)-z1)/la)*( exp(-c1)-exp(c1)  )/(2*imp)
                        ja_m_nor(ir,iz,2)=elth*c2
                        ja_m_nor(ir,iz,3)=elz*c2
                    enddo
                enddo

                !-----Left helical antenna----------!
            elseif(iswitch_antenna_type==-1)then
                do ir=nra,nra1
                    do iz=nz1,nz2
                        c2=j_helical_nor/elz*(1-exp(-imp))*exp(imp*(z(iz)-z1)/la)*( exp(-c1)-exp(c1)  )/(2*imp)
                        ja_m_nor(ir,iz,2)=-elth*c2
                        ja_m_nor(ir,iz,3)=elz*c2
                    enddo
                enddo

                !-----Nagoya Type III antenna----------!
            elseif(iswitch_antenna_type==3)then
                do ir=nra,nra1
                    do iz=nz1,nz2
                        ja_m_nor(ir,iz,3)=j_helical_nor*(1-exp(-imp))*( exp(-c1)-exp(c1)  )/(2*imp)
                    enddo
                enddo
            endif

        endif
    endif

    ! Right-handed quarter turn. Opposite legs remain pi apart: only the
    ! axial winding phase changes. Use the same discrete solenoidal return
    ! as the compatible PEC source, including both ends of the winding.
    if(quarter_turn.and.mod(abs(m),2)==1)then
        band_factor=1d0
        if(dual_strip)band_factor=2d0*cos(dble(m)*spacing_th/(2d0*ra))
        c1=im*width_th/(2d0*ra)
        c2=band_factor*j_helical_nor*(1-exp(-imp))*(exp(-c1)-exp(c1))/(2d0*imp)
        do iz=nz1,nz2
            ja_m_nor(nra:nra1,iz,3)=c2*exp(-0.5d0*imp*(z(iz)-z1)/la)
        enddo
        do iz=nz1,nz2+1
            ja_m_nor(nra:nra1,iz,2)=i*r(nra:nra1)/dble(m)* &
                (ja_m_nor(nra:nra1,iz,3)-ja_m_nor(nra:nra1,iz-1,3))/dz
        enddo
    endif

    !-----Dual-strip right helical antenna----------!
    if(iswitch_antenna_type==11)then
        ! Current convention: both strips carry the same peak current i_now,
        ! as in a series-fed two-strip port.  band_factor sums their Fourier
        ! sources; it does not redefine i_now as the sum of branch currents.
        ! A parallel-fed port using total current 2*i_now must renormalise the
        ! reported R=2*P/i_now**2 accordingly before comparing antenna types.
        if (m/=0 .and. mod(abs(m),2)==1) then
            c1=im*width_th/(2*ra)
            alpha=spacing_th/ra
            beta=pi-alpha
            band_factor=2.D0*cos(dble(m)*alpha/2.D0)

            end_factor=0.D0
            if(abs(beta)>1.D-12)then
                end_sinc=sin(dble(m)*beta/2.D0)/(dble(m)*beta/2.D0)
                end_factor=(beta/(2.D0*pi))*end_sinc*exp(-im*(pi+alpha)/2.D0)*(exp(-imp)-1.D0)
            endif

            !----------z=z1 & z=z2 end arcs---------!
            ja_m_nor(nra:nra1,nz1m:nz1m1,2)=j_loop_nor*end_factor
            ja_m_nor(nra:nra1,nz2p1:nz2p,2)=j_loop_nor*end_factor

            !----------z1<z<z2 helical strips---------!
            do ir=nra,nra1
                do iz=nz1,nz2
                    c2=band_factor*j_helical_nor/elz*(1-exp(-imp))*exp(-imp*(z(iz)-z1)/la) &
                        & *( exp(-c1)-exp(c1)  )/(2*imp)
                    ja_m_nor(ir,iz,2)=elth*c2
                    ja_m_nor(ir,iz,3)=elz*c2
                enddo
            enddo
        endif
    endif
    !-----Dual-strip right helical antenna----------!

    if(((fdfdConservativeInterface==1.or.fdfdConservativeInterface==3).and.m==0).or. &
        (iswitch_antenna_type==0.and.rf_axisymmetric_cell_active(m)))then
        ja_m_nor=(0d0,0d0)
        do ir=1,nr
            overlap_r=max(0d0,min(r(ir)+dr/2d0,ra1)-max(r(ir)-dr/2d0,ra))
            do iz=1,nz
                overlap_z=max(0d0,min(z(iz)+dz/2d0,z4)-max(z(iz)-dz/2d0,z3))
                ja_m_nor(ir,iz,2)=j_loop_nor*overlap_r*overlap_z/(dr*dz)
            enddo
        enddo
    endif
    !ja_m_nor=ja_m_nor*1.0D0
    continue
    !pause
end subroutine antenna


subroutine calculate_antenna_source_norm
    use the_whole_varibles
    implicit none
    integer :: i_component
    real*8 :: cell_norm

    antenna_source_norm_m(:,m)=0.0d0
    do i_component=1,3
        do ir=1,nr-1
            do iz=1,nz-1
                ! ja_m_nor is the complex Fourier coefficient of current
                ! density for a 1 A peak current.  This is the cylindrical
                ! trapezoidal discretization of
                !   2*pi*integral(|J_m|^2*r dr dz).
                ! Its value has units A^2/m when the unit-current source is
                ! interpreted as a physical A/m^2 current density.
                cell_norm=0.5d0*pi*dr*dz*( &
                    abs(ja_m_nor(ir,iz,i_component))**2*r(ir) &
                    +abs(ja_m_nor(ir+1,iz,i_component))**2*r(ir+1) &
                    +abs(ja_m_nor(ir,iz+1,i_component))**2*r(ir) &
                    +abs(ja_m_nor(ir+1,iz+1,i_component))**2*r(ir+1))
                antenna_source_norm_m(i_component+1,m)= &
                    antenna_source_norm_m(i_component+1,m)+cell_norm
            enddo
        enddo
    enddo
    antenna_source_norm_m(1,m)=sum(antenna_source_norm_m(2:4,m))
end subroutine calculate_antenna_source_norm

subroutine find_irf_now
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real*8 :: i_t0,i_pre,i_min,i_max,ratio_dIrf,current_delta
    real*8 :: field_current_sq

    ! PIC RF work is the ion load seen during the completed power window.
    ! Convert it to an equivalent resistance for the next-current estimate:
    !   P_target = 0.5 I_peak^2 (R_circuit + R_ion),
    !   R_ion = 2 max(P_RF,0) / I_field_peak^2.
    ! Negative finite-sample RF work remains in the physics diagnostics but is
    ! not allowed to turn this passive source controller into positive gain.
    ratio_dIrf=min(max(real(matching_loading_resolution,8)/match_loading_tau,0.0d0),1.0d0)
    i_min=0.1d0
    i_max=5000.0d0

    if(i_switch_power_mode==0)then
        i_now=irf_set
    elseif(it<=rf_power_on_step)then
        ! Do not interpret the RF-off power window as a zero-load plasma
        ! measurement.  Hold the selected startup current until one complete
        ! powered sampling window is available.
        power_control_requested_current=i_now
    else
        i_t0=max(i_now,i_min)
        field_current_sq=fdfd_current_peak*fdfd_current_peak
        power_control_measured_rf_power=particle_rf_power
        if(.not.ieee_is_finite(power_control_measured_rf_power))then
            write(*,*) 'FATAL ERROR: nonfinite PIC RF power in fixed-power controller.'
            error stop 106
        endif
        power_control_effective_rf_power=max(particle_rf_power,0.0d0)
        power_control_load_resistance=0.0d0
        if(field_current_sq>1.0d-20)then
            power_control_load_resistance=2.0d0*power_control_effective_rf_power/field_current_sq
        endif
        if(.not.ieee_is_finite(power_control_load_resistance))then
            write(*,*) 'FATAL ERROR: nonfinite RF load resistance in fixed-power controller.'
            error stop 105
        endif

        i_pre=sqrt(2.0d0*power/(resistance+power_control_load_resistance))
        power_control_requested_current=min(max(i_pre,i_min),i_max)
        current_delta=ratio_dIrf*(power_control_requested_current-i_t0)
        i_now=min(max(i_t0+current_delta,i_min),i_max)
        power_control_estimated_total_power=0.5d0*i_now*i_now* &
            (resistance+power_control_load_resistance)
        power_control_update_count=power_control_update_count+1_8
        call record_power_control_history
    endif

    !find tau_E by set irf=0
    if(t>t_power_end)then
        i_now=0.
        irf2_set=0.
    endif

    power_Joule=0.5D0*i_now**2*resistance;  ! W  (峰值电流，时均欧姆功率带 0.5)
end subroutine find_irf_now

subroutine record_power_control_history
    use the_whole_varibles
    implicit none
    integer :: ios_power

    if(iswitch_log/=1 .or. i_switch_power_mode/=1)return
    if(power_control_update_count==1_8)then
        open(unit=51,file=trim(outputDir)//trim('1power_control_history.dat'), &
            status='replace',action='write',iostat=ios_power)
        if(ios_power/=0)return
        write(51,'(a)') '# Fixed-total-power feedback uses nonnegative PIC ion RF power as a passive load.'
        write(51,'(a)') '# t_s periods it target_W measured_P_RF_W effective_P_RF_W ' // &
            'R_load_ohm requested_Ipeak_A applied_Ipeak_A circuit_Joule_W estimated_total_W field_Ipeak_A'
    else
        open(unit=51,file=trim(outputDir)//trim('1power_control_history.dat'), &
            status='unknown',position='append',action='write',iostat=ios_power)
        if(ios_power/=0)return
    endif
    write(51,'(2(es24.16e3,1x),i0,1x,9(es24.16e3,1x))') &
        t,t/trf,it,power,power_control_measured_rf_power,power_control_effective_rf_power, &
        power_control_load_resistance,power_control_requested_current,i_now, &
        0.5d0*i_now*i_now*resistance,power_control_estimated_total_power,fdfd_current_peak
    close(51)
end subroutine record_power_control_history

subroutine update_and_calculate
    use hypic_formats, only: hypic_runtime_format
    use the_whole_varibles
    implicit none
    integer i1,i2,i4,ir1,ir2,iz1,iz2
    real*8  Erf_tmp(1:nr,1:nz6),irf_tmp
    complex*16:: Erf_PIC(1:nr,1:nz,1:3)


    if(iswitch_RF2 ==  1  .and. mod(maxwellcount,2)==1)then
        irf_tmp=irf2_set
    else
        irf_tmp=i_now
    endif
    fdfd_current_peak=abs(irf_tmp)

    e_AC=irf_tmp*e_AC
    b_AC=irf_tmp*b_AC
    ja_AC=irf_tmp*ja_AC
    jp_AC=irf_tmp*jp_AC
    e_int=irf_tmp*e_int

    !--use this won't repeat running absolutly because of small uncertainties caused by pardiso function in FDFD----!
    !Erf_PIC=e_int

    !--reduce the significance digit, to avoid small uncertainties caused by pardiso function in FDFD --------------!
    
    !将计算出的、包含微小噪音的复数电场数组 e_int 的实部和虚部分别写入到一个临时文本文件 Erf_tmp.txt 中。在写入的过程中，强制使用了 e12.5 格式。这导致所有数据都被截断，只保留了小数点后5位。那些存在于第10位或第15位小数的、不确定的噪音，在这个过程中被彻底抹掉。
    open (unit=201,file=trim(outputDir)//trim('Erf_tmp.txt'),status='unknown',iostat=ierror)
    do itp=1,3
        write (201,hypic_runtime_format(nr,"(e12.5,' ')"))real(e_int(1:nr,1:nz,itp))
        write (201,hypic_runtime_format(nr,"(e12.5,' ')"))imag(e_int(1:nr,1:nz,itp))
    enddo
    close(201)
    open (unit=2001,file=trim(outputDir)//trim('Erf_tmp.txt'),status='old',action='read',iostat=ierror)
    read (2001,hypic_runtime_format(nr,"(e12.5,1x)"))Erf_tmp
    close(2001)
    Erf_PIC=0.
    do itp=1,3
        i1=(itp-1)*(2*nz)+1
        i2=i1+nz-1
        i3=i2+1
        i4=i3+nz-1
        Erf_PIC(1:nr,1:nz,itp)=Erf_tmp(1:nr,i1:i2)+i*Erf_tmp(1:nr,i3:i4)
    enddo

    e_int=Erf_PIC

    if(iswitch_RF2 ==  1  .and. mod(maxwellcount,2)==1)then
        Erf6(:,:,4:6)=Erf_PIC
    else
        Erf6(:,:,1:3)=Erf_PIC
    endif

    power_depo_2D=irf_tmp*irf_tmp*power_depo_2D
    power_depo_rthz=irf_tmp*irf_tmp*power_depo_rthz
    power_depo_species_m=irf_tmp*irf_tmp*power_depo_species_m
    ptotm=irf_tmp*irf_tmp*ptotm
    ! This residual is evaluated before common current scaling so its sign and
    ! magnitude remain visible as a diagnostic rather than being clipped.
    ptotal_unattributed_material=ptotal-sum(ptotal_species)
    ptotal=irf_tmp*irf_tmp*ptotal
    ptotal_applied=irf_tmp*irf_tmp*ptotal_applied
    ptotal_species=irf_tmp*irf_tmp*ptotal_species
    ptotal_species_applied=irf_tmp*irf_tmp*ptotal_species_applied
    ptotal_species_positive=irf_tmp*irf_tmp*ptotal_species_positive
    ptotal_species_negative=irf_tmp*irf_tmp*ptotal_species_negative
    ptotal_unattributed_material=irf_tmp*irf_tmp*ptotal_unattributed_material
    ptotal_boundary=irf_tmp*irf_tmp*ptotal_boundary
    ptotal_inside=irf_tmp*irf_tmp*ptotal_inside
    ptotal_m(:)=irf_tmp*irf_tmp*ptotal_m(:)

    e_output=irf_tmp*e_output
    if(iswitch_RF_magnetic_field==1)b_output=irf_tmp*b_output
    Xkz_e=irf_tmp*Xkz_e
    max_eth(:)=irf_tmp*max_eth(:)

    if(t>t_power_on .and. t<t_power_end)then
        state_power_on_off=1.
    else
        state_power_on_off=0.
    endif
end subroutine update_and_calculate
