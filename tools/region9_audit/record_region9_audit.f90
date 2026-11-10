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
    write(audit_mode,'(i0)')m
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
