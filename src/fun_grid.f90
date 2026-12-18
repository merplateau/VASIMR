subroutine grid_ini
    use the_whole_varibles
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer::ir1,ir2,ir3,iz1,iz2,i1,i2,i4,iz_expansion,iz_contraction

    real*8 :: r_var_1, r_met_1, z_vac_1,r_grid_boundary,z_grid_boundary
    real*8 :: alignment_tolerance,z_alignment_tolerance
    integer :: nmlid

    namelist /gridConfig/ &
        & r_var_1, &
        & r_met_1, &
        & z_vac_1, &
        & nr,      &
        & nz, &
        & iswitch_wall_expansion, &
        & wall_expansion_z, &
        & wall_expansion_slope, &
        & wall_expansion_max_radius, &
        & wall_contraction_radius, &
        & wall_contraction_z

    ! default value, can be changed by namelist 
    nr=101
    nz=301
    iswitch_wall_expansion=0
    wall_expansion_z=0.0d0
    wall_expansion_slope=0.0d0
    wall_expansion_max_radius=0.0d0
    wall_contraction_radius=0.0d0
    wall_contraction_z=0.0d0

    open(newunit=nmlid, file=trim(nmlfile), status="old")
    read(nmlid, nml=gridConfig)
    close(nmlid)    

    if(.not.ieee_is_finite(r_var_1) .or. .not.ieee_is_finite(r_met_1) .or. &
        .not.ieee_is_finite(z_vac_1) .or. r_var_1<=0.0d0 .or. &
        r_met_1<=r_var_1 .or. z_vac_1<=0.0d0 .or. nr<3 .or. nz<3)then
        write(*,*) 'FATAL ERROR: grid dimensions must be finite, ordered, positive, and have at least 3 nodes.'
        error stop 39
    endif
    if(iswitch_wall_expansion<0 .or. iswitch_wall_expansion>2)then
        write(*,*) 'FATAL ERROR: iswitch_wall_expansion must be 0, 1 or 2.'
        error stop 40
    endif
    if(iswitch_wall_expansion==2)then
        if(.not.ieee_is_finite(wall_expansion_z) .or. &
            .not.ieee_is_finite(wall_expansion_slope) .or. &
            .not.ieee_is_finite(wall_expansion_max_radius))then
            write(*,*) 'FATAL ERROR: coupled step expansion controls must be finite.'
            error stop 48
        endif
        if(wall_expansion_z<=-z_vac_1 .or. wall_expansion_z>=z_vac_1)then
            write(*,*) 'FATAL ERROR: coupled step expansion z must lie strictly inside the axial domain.'
            error stop 41
        endif
        if(wall_expansion_max_radius<=r_var_1 .or. &
            wall_expansion_max_radius>=r_met_1)then
            write(*,*) 'FATAL ERROR: coupled step radius must lie between source and metal radii.'
            error stop 43
        endif
    endif


    if(.not.ieee_is_finite(wall_contraction_radius).or.wall_contraction_radius<0d0) &
        error stop 'Invalid upstream bore radius'
    if(wall_contraction_radius>0d0)then
        if(iswitch_wall_expansion/=2.or..not.ieee_is_finite(wall_contraction_z).or. &
            wall_contraction_z<=-z_vac_1.or.wall_contraction_z>=wall_expansion_z.or. &
            wall_contraction_radius<=r_var_1.or.wall_contraction_radius>=wall_expansion_max_radius) &
            error stop 'The contraction requires an upstream shoulder between the two existing bore radii'
    endif

    ! Device configuration, in metres.  Coupled step mode reuses the dormant
    ! two-cylinder region machinery.  The expansion plane is the common end
    ! node of the narrow segment and start node of the wide segment.
    n_vac=1
    if(iswitch_wall_expansion==2)n_vac=2
    if(wall_contraction_radius>0d0)n_vac=3
    allocate (r_vac(n_vac),r_met(n_vac),z_vac(n_vac))
    allocate (nr_vac(n_vac),nz_vac(n_vac),nr_met(n_vac),nz_met(n_vac))

    r_vac(1)=r_var_1
    r_met(1)=r_met_1
    z_vac(1)=z_vac_1
    if(iswitch_wall_expansion==2)then
        r_vac(n_vac-1)=r_var_1
        r_vac(n_vac)=wall_expansion_max_radius
        r_met(:)=r_met_1
        z_vac(n_vac-1)=wall_expansion_z
        z_vac(n_vac)=z_vac_1
    endif
    if(n_vac==3)then
        r_vac(1)=wall_contraction_radius
        z_vac(1)=wall_contraction_z
    endif


    !plasma region
    ! r_start  z_start  r_end z_end
    rs=0. ; zs=-z_vac_1;
    rd=maxval(r_met); !radial position of Al sheild window
    zd=z_vac_1

    rl=rd-rs;  !radial length
    zl=zd-zs;  ! axial length

    dr=rl/(real(nr)-1.) ;
    dz=zl/(real(nz)-1.);


    !drm=dr;dzm=dz;
    ds=dr*dz;
    do i_vac=1,n_vac
        nr_vac(i_vac)=1+nint(real(nr-1)*real((r_vac(i_vac)-rs)/rl));
        nz_vac(i_vac)=1+nint(real(nz-1)*real((z_vac(i_vac)-zs)/zl));
        nr_met(i_vac)=1+nint(real(nr-1)*real((r_met(i_vac)-rs)/rl));
        nz_met(i_vac)=1+nint(real(nz-1)*real((z_vac(i_vac)-zs)/zl));
    enddo

    !!r1,r2,z1,z2
    !rz_dipole(1)=0.05;
    !rz_dipole(2)=0.065;
    !rz_dipole(3)=1.267+0.085-0.12/2.;
    !rz_dipole(4)=1.267+0.085+0.12/2.;
    !
    !nrz_diploe(1)=nint(real(nr)*real((rz_dipole(1)-rs)/rl))-1;
    !nrz_diploe(2)=nint(real(nr)*real((rz_dipole(2)-rs)/rl))+1;
    !nrz_diploe(3)=nint(real(nz)*real((rz_dipole(3)-zs)/zl))-1;
    !nrz_diploe(4)=nint(real(nz)*real((rz_dipole(4)-zs)/zl))+1;
    !
    rp_source=r_vac(1)
    nrp_source=nr_vac(1)
    rp_max=maxval(r_vac)
    nrp_max=maxval(nr_vac)
    ! Preserve rp/nrp as the inlet/source radius.  Density, source CDF and
    ! macro-particle weighting still use this legacy meaning until the full
    ! geometry-aware coupled closure is implemented.
    rp=rp_source
    nrp=nrp_source
    if(nrp<2 .or. nrp>=nr)then
        write(*,*) 'FATAL ERROR: plasma-wall grid index must lie strictly inside the radial domain.'
        write(*,*) 'rp, nrp, nr = ',rp,nrp,nr
        error stop 46
    endif
    if(nrp_max<nrp_source .or. nrp_max>=nr)then
        write(*,*) 'FATAL ERROR: maximum plasma-wall grid index is invalid.'
        write(*,*) 'nrp_source, nrp_max, nr = ',nrp_source,nrp_max,nr
        error stop 49
    endif
    r_grid_boundary=rs+dr*real(nrp-1,8)
    alignment_tolerance=1.0d-10*max(abs(rp),abs(dr),tiny(1.0d0))
    if(abs(r_grid_boundary-rp)>alignment_tolerance)then
        write(*,*) 'FATAL ERROR: rp must coincide with a radial grid node.'
        write(*,*) 'Particle wall and FDFD/source boundary would otherwise disagree.'
        write(*,*) 'requested rp, nearest grid radius, difference = ', &
            rp,r_grid_boundary,r_grid_boundary-rp
        error stop 47
    endif


    allocate (r(1:nr),z(1:nz),r2(1:nr),th(1:nth),r_particle_inj(1:nrp))
    do ir=1,nr
        r(ir)=rs+dr*(real(ir)-1.)
        r2(ir)=rs+(real(ir)-0.5)*dr;
    end do
    do ir=1,nrp
        r_particle_inj(ir)=rs+dr*real(ir-1)
    enddo
    do ith=1,nth
        th(ith)=2*pi*real(ith-1)/real(nth-1.0D0)
    EndDo
    do iz=1,nz
        z(iz)=zs+dz*(real(iz)-1.)
    end do

    if(iswitch_wall_expansion==1 .or. iswitch_wall_expansion==2)then
        if(.not.ieee_is_finite(wall_expansion_z) .or. &
            .not.ieee_is_finite(wall_expansion_slope) .or. &
            .not.ieee_is_finite(wall_expansion_max_radius))then
            write(*,*) 'FATAL ERROR: particle-wall expansion controls must be finite.'
            error stop 48
        endif
        if(wall_expansion_z<zs .or. wall_expansion_z>=zd)then
            write(*,*) 'FATAL ERROR: wall_expansion_z must lie inside [zs,zd).'
            error stop 41
        endif
        if(iswitch_wall_expansion==1 .and. wall_expansion_slope<=0.0d0)then
            write(*,*) 'FATAL ERROR: wall_expansion_slope must be positive.'
            error stop 42
        endif
        if(wall_expansion_max_radius<=rp_source)then
            write(*,*) 'FATAL ERROR: wall_expansion_max_radius must exceed the source radius.'
            error stop 43
        endif
        if(wall_expansion_max_radius>r(nr)-dr)then
            write(*,*) 'FATAL ERROR: wall_expansion_max_radius exceeds r(nr)-dr.'
            error stop 44
        endif
        if(iswitch_wall_expansion==2)then
            iz_expansion=1+nint((wall_expansion_z-zs)/dz)
            z_grid_boundary=zs+dz*real(iz_expansion-1,8)
            z_alignment_tolerance=1.0d-10*max(abs(wall_expansion_z),abs(dz),tiny(1.0d0))
            if(abs(z_grid_boundary-wall_expansion_z)>z_alignment_tolerance)then
                write(*,*) 'FATAL ERROR: coupled step expansion z must coincide with an axial grid node.'
                write(*,*) 'requested z, nearest grid z, difference = ', &
                    wall_expansion_z,z_grid_boundary,z_grid_boundary-wall_expansion_z
                error stop 50
            endif
            r_grid_boundary=rs+dr*real(nrp_max-1,8)
            alignment_tolerance=1.0d-10*max(abs(rp_max),abs(dr),tiny(1.0d0))
            if(abs(r_grid_boundary-rp_max)>alignment_tolerance)then
                write(*,*) 'FATAL ERROR: coupled step maximum radius must coincide with a radial grid node.'
                write(*,*) 'requested radius, nearest grid radius, difference = ', &
                    rp_max,r_grid_boundary,r_grid_boundary-rp_max
                error stop 51
            endif
        endif
        if(iswitch_wall_expansion==1 .and. &
            (iswitch_electrostatic_field/=0 .or. iswitch_rf_solver/=0 .or. iswitch_mcc/=0))then
            write(*,*) 'FATAL ERROR: particle-only wall expansion requires Es, RF, and MCC off.'
            write(*,*) 'Set iswitch_electrostatic_field=0, iswitch_rf_solver=0, iswitch_mcc=0.'
            error stop 45
        endif
        if(iswitch_wall_expansion==2 .and. iswitch_mcc/=0)then
            write(*,*) 'FATAL ERROR: MCC is not released for coupled step geometry.'
            write(*,*) 'The current MCC pairing model is not local to the 2-D plasma mask.'
            write(*,*) 'Set iswitch_mcc=0 for the coupled step geometry.'
            error stop 52
        endif
    endif

    if(n_vac==3)then
        iz_contraction=nz_vac(1)
        if(iz_contraction<2.or.iz_contraction>=nz_vac(2)) &
            error stop 'Contraction must have its own interior axial face'
        if(abs(z(iz_contraction)-wall_contraction_z)>1d-10*dz.or. &
            abs(r(nr_vac(2))-r_vac(2))>1d-10*dr) &
            error stop 'Contraction axial face and throat radius must align with the grid'
        wall_contraction_z=z(iz_contraction)
        z_vac(1)=wall_contraction_z
    endif

    d2r=2.*dr ; d2z=2.*dz;
    dr22=dr**2; dz22=dz**2;
    dr_2=dr/2.; dz_2=dz/2.

    allocate(i_plasma_region(1:nr,1:nz),nr_wall(1:nz))
    allocate(plasma_active_mask(1:nr,1:nz))
    i_plasma_region=0;
    nr_wall=nrp_source
    if(iswitch_wall_expansion==2)then
        iz_expansion=nz_vac(n_vac-1)
        nr_wall(iz_expansion:nz)=nrp_max
        if(n_vac==3)nr_wall(iz_contraction+1:iz_expansion-1)=nr_vac(2)
    endif
    plasma_active_mask=.false.
    do iz=1,nz
        plasma_active_mask(1:nr_wall(iz),iz)=.true.
    enddo


    iz1=1;
    do i_vac=1,n_vac
        if(i_vac>1.5)iz1=nz_vac(i_vac-1)
        iz2=nz_vac(i_vac)
        ir2=nr_vac(i_vac)

        i_plasma_region(1:ir2,iz1:iz2)=1;
    enddo
    !1 :center region
    !11: left boundary   |<-plasma
    !12: right boundary     plasma->|
    !13: up  boundary     -^plasma
    !14: bottom boundary  _vplasma
    !15: r=0 boundary

    i_plasma_region(1,:)=i_plasma_region(1,:)-1+15 !ib_type=5; r=0 boundary
    i1=1;i2=nr_vac(1);i3=1;i4=i3;!ib_type=1;
    i_plasma_region(i1:i2,i3:i4)=i_plasma_region(i1:i2,i3:i4)-1+11  !left boundary   |<-plasma
    i1=1;i2=nr_vac(n_vac);i3=nz;i4=nz;!ib_type=2;
    i_plasma_region(i1:i2,i3:i4)=i_plasma_region(i1:i2,i3:i4)-1+12  !right boundary     plasma->|

    iz1=1;
    do i_vac=1,n_vac
        ir=nr_vac(i_vac)
        if(i_vac>1.5)iz1=nz_vac(i_vac-1)
        iz2=nz_vac(i_vac)
        i1=nr_vac(i_vac);i2=i1;i3=iz1;i4=iz2;!ib_type=3; !13: up  boundary     -^plasma
        i_plasma_region(i1:i2,i3:i4)=i_plasma_region(i1:i2,i3:i4)-1+13
    enddo
    do i_vac=1,n_vac-1
        if(nr_vac(i_vac)==nr_vac(i_vac+1))then
            ir=nr_vac(i_vac);
            iz=nz_vac(i_vac);
            i_plasma_region(ir,iz)=13
        endif
    enddo

    do i_vac=1,n_vac-1
        ir1=nr_vac(i_vac)
        ir2=nr_vac(i_vac+1)
        if(ir2>ir1)then
            i1=ir1;i2=ir2;i3=nz_vac(i_vac);i4=i3;!ib_type=1;
            i_plasma_region(i1:i2,i3:i4)=i_plasma_region(i1:i2,i3:i4)-1+11
        elseif(ir2<ir1)then
            i1=ir2;i2=ir1;i3=nz_vac(i_vac);i4=i3;!ib_type=2;
            i_plasma_region(i1:i2,i3:i4)=i_plasma_region(i1:i2,i3:i4)-1+12
        endif
    enddo


    !if(iswtich_inner_dipole==1)then
    !    i1=nrz_diploe(1);i2=nrz_diploe(2);i3=nrz_diploe(3);i4=nrz_diploe(4);
    !    i_plasma_region(i1+1:i2-1,i3+1:i4-1)=0
    !    !i_plasma_region(i1:i2,i3:i4)=0  !test!!!!!!!!!!!!!!!!!!!!!!
    !    i1=nrz_diploe(1);i2=nrz_diploe(2);i3=nrz_diploe(4);!ib_type=11;
    !    i_plasma_region(i1:i2,i3)=i_plasma_region(i1:i2,i3)+11-1
    !    i1=nrz_diploe(1);i2=nrz_diploe(2);i3=nrz_diploe(3);!ib_type=12;
    !    i_plasma_region(i1:i2,i3)=i_plasma_region(i1:i2,i3)+12-1
    !    i1=nrz_diploe(1);i3=nrz_diploe(3);i4=nrz_diploe(4);!ib_type=13;
    !    i_plasma_region(i1,i3:i4)=i_plasma_region(i1,i3:i4)+13-1
    !    i1=nrz_diploe(2);i3=nrz_diploe(3);i4=nrz_diploe(4);!ib_type=14;
    !    i_plasma_region(i1,i3:i4)=i_plasma_region(i1,i3:i4)+14-1
    !    i1=nrz_diploe(1);i2=nrz_diploe(2);i3=nrz_diploe(3);i4=nrz_diploe(4);
    !    i_plasma_region(i1,i3)=24
    !    i_plasma_region(i1,i4)=23
    !    i_plasma_region(i2,i3)=28
    !    i_plasma_region(i2,i4)=27
    !
    !endif


    !if(iswtich_inner_dipole==1)then
    !    i1=nrz_diploe(1);i2=nrz_diploe(2);i3=nrz_diploe(3);i4=nrz_diploe(4);
    !    i_plasma_region(i1+1:i2-1,i3+1:i4-1)=0
    !
    !    i1=nrz_diploe(1);i2=nrz_diploe(2);i3=nrz_diploe(4);!ib_type=11;
    !    i_gamma_center_region(i1:i2,i3,3)=1
    !    i1=nrz_diploe(1);i3=nrz_diploe(3);i4=nrz_diploe(4);!ib_type=13;
    !    i_gamma_center_region(i1,i3:i4,1)=1
    !    i1=nrz_diploe(2);i3=nrz_diploe(3);i4=nrz_diploe(4);!ib_type=13;
    !    i_gamma_center_region(i1,i3:i4,1)=1
    !endif

    !do ir=1,nr
    !    do iz=1,nz
    !        if(i_plasma_region(ir,iz)==1)i_gamma_center_region(ir,iz,1:3)=1
    !    end do
    !end do
    !i_gamma_center_region(1,2:nz-1,1)=1
    !
    !iz1=1;
    !ir1=1;
    !do i_vac=1,n_vac-1
    !    if(i_vac>1.5)ir1=nr_vac(i_vac-1)
    !    if(i_vac>1.5)iz1=nz_vac(i_vac-1)
    !    ir2=nr_vac(i_vac)
    !    iz2=nz_vac(i_vac)
    !
    !    if(ir1<ir2)i_gamma_center_region(2:ir2-1,iz1,3)=1
    !enddo
    !i_gamma_center_region(2:nrp-1,1,3)=1

    nzx2=nz*2
    nz6=nz*6
    allocate (b0_DC(1:nr,1:nz,1:4),FindRegion(1:nr,1:nz))
    allocate (fvm(1:nr,1:nz),ni(1:nr,1:nz),te_in_FDFD(1:nr,1:nz),Erf6(1:nr,1:nz,1:6))
    allocate (ja_m_nor(1:nr,1:nz,1:n3),ja_record(1:nr,1:nth,1:nz,1:n3),ja_AC(1:nr,1:nth,1:nz,1:n3))
    allocate (e_m(1:nr,1:nz,1:n3),e_record(1:nr,1:nth,1:nz,1:n3),e_AC(1:nr,1:nth,1:nz,1:n3),e_int(1:nr,1:nz,1:n3))
    allocate (jp_m(1:nr,1:nz,1:n3),jp_record(1:nr,1:nth,1:nz,1:n3),jp_AC(1:nr,1:nth,1:nz,1:n3))
    allocate (b_m(1:nr,1:nz,1:n3),b_record(1:nr,1:nth,1:nz,1:n3),b_AC(1:nr,1:nth,1:nz,1:n3))
    allocate (ep(1:nr,1:nz,1:9), si(1:nr,1:nz,1:n3,1:n3))
    allocate (si_species(1:nr,1:nz,1:2,1:n3,1:n3))
    allocate(A_helicon.col(1:30*nr*nz),A_helicon.row(1:30*nr*nz),A_helicon.val(1:30*nr*nz))
    allocate (eq_b(1:3*nr*nz),eq_xlast(m_start:m_end,1:3*nr*nz))
    allocate(power_depo_2D(1:nr,1:nz),ptotm(1:nr,1:nz,1:n3),power_depo_rthz(1:nr,1:nz,1:n3))
    allocate(power_depo_species_m(1:nr,1:nz,1:2,m_start:m_end))
    allocate(e_output(m_start:m_end,1:nr,1:nz,1:n3),Xkz_e(m_start:m_end,-(nz-1)/2:(nz-1)/2,1:n3)) 
    allocate(ptotal_m(m_start:m_end),max_eth(m_start:m_end))
    allocate(antenna_source_norm_m(1:4,m_start:m_end))
    allocate(pdf_ne_r(1:nr),pdf_ne_source_r(1:nrp),pdf_ne_z(1:nz),pdf_ne_source_z(1:nz))
    allocate(pdf_ne_r_sample(1:nr),pdf_ne_source_r_sample(1:nrp))
    allocate(density_2D(1:nr,1:nz),Es_2D(1:nr,1:nz,1:2),Ek_ion_2D(1:nr,1:nz),te_2D(1:nr,1:nz),Ek_ion_2D_r(1:nr,1:nz))
    allocate(te_mhd(1:nr,1:nz),u_mhd(0:nr,0:nz,1:2),Q_ie(1:nr,1:nz),u_pic(1:nr,1:nz,1:2))
    s_drz=dr*dz

    Erf6=0.
    e_output=0.0D0
    if(iswitch_RF_magnetic_field==1)then
        allocate(b_output(m_start:m_end,1:nr,1:nz,1:n3))
        b_output=0d0
    endif
    antenna_source_norm_m=0.0d0
    ni=0.;e_int=0.;Q_ie=0;
    e_AC=0.0D0; b_AC=0.0D0; jp_AC=0.0D0;
    ptotm=0.0D0;power_depo_rthz=0.
    si_species=0.0D0*i
    power_depo_species_m=0.0D0
    fvm=0.0D0
    Xkz_e=0.0D0+0.0*i

    ! change
    allocate(ni_read(1:nr,1:nz),ni_in_FDFD(1:nr,1:nz))
    allocate(kap_ll_read(1:nr,1:nz))
    allocate(kap_ll_read_raw(1:nr,1:2*nz))
    ni_read=0.0D0
    ni_in_FDFD=0.0D0
    ! change

    allocate (nu_depo(1:nr,1:nz,1:7), u2_depo(1:nr,1:nz,1:2), t_depo(1:nr,1:nz,1:2), &
        n_depo(1:nr,1:nz), n_eff_depo(1:nr,1:nz))
    allocate (nu_depo_in_FDFD(1:nr,1:nz,1:7), t_in_dielectric(1:nr,1:nz,1:4))
    allocate (vl_closure_prev(1:nr,1:nz))
    nu_depo=0.0d0
    u2_depo=0.0d0
    t_depo=0.0d0
    n_depo=0.0d0
    n_eff_depo=0.0d0
    nu_depo_in_FDFD=0.0d0
    t_in_dielectric=0.0d0
    vl_closure_prev=vz0
end subroutine grid_ini
