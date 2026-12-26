"""Exercise production Fourier sources on a grid with both endpoints aligned."""
from pathlib import Path
import subprocess
import tempfile

src = Path(__file__).resolve().parent
modules = (src / 'hypic.f90').read_text().split('end module the_whole_varibles')[0]
antenna = (src / 'fun_antenna_irf.f90').read_text().split('end subroutine antenna')[0]
test = """
program check
 use the_whole_varibles
 implicit none
 integer :: j,kind_id,mode
 complex*16 :: ref, phase
 real*8 :: turn, factor
 nr=151
 nz=1001
 rs=0d0
 zs=-0.5d0
 rl=0.15d0
 zl=1d0
 dr=rl/(nr-1)
 dz=zl/(nz-1)
 allocate(r(nr),z(nz),ja_m_nor(nr,nz,3))
 r=[(rs+j*dr,j=0,nr-1)]
 z=[(zs+j*dz,j=0,nz-1)]
 nmlfile='geometry.nml'
 iswitch_RF2=0
 maxwellcount=0
 fdfdConservativeInterface=0
 do kind_id=1,12
   if(.not.any(kind_id==[1,4,11,12]))cycle
   iswitch_antenna_type=kind_id
   turn=merge(pi/2d0,pi,kind_id==4.or.kind_id==12)
   call antenna(.false.)
   do mode=-9,9
     m=mode
     call antenna(.true.)
     if(mod(abs(m),2)==0)then
       if(kind_id/=1.and.any(abs(ja_m_nor)>0d0))error stop 'even harmonic'
       cycle
     endif
     factor=1d0
     if(kind_id>=11)factor=2d0*cos(m*0.025d0/(2d0*ra))
     ref=-2d0*factor*sin(m*0.015d0/(2d0*ra))/(m*pi*0.004d0*0.015d0)
     do j=536,686
       phase=exp(-i*m*turn*(j-536)/150d0)
       if(abs(ja_m_nor(38,j,3)/ref-phase)>2d-6)error stop 'amplitude or twist'
     enddo
     if(kind_id==4.or.kind_id==12)then
       do j=2,nz
         if(maxval(abs(i*m*ja_m_nor(:,j,2)+r*(ja_m_nor(:,j,3)-ja_m_nor(:,j-1,3))/dz))>1d-8) &
             error stop 'discrete continuity'
       enddo
     endif
   enddo
 enddo
 print *, 'PASS single/dual strip, half/quarter turns, m=-9..9 and discrete returns'
end program
"""
with tempfile.TemporaryDirectory() as tmp:
    Path(tmp, 'geometry.nml').write_text(
        '&antennaConfig ra=.037, za=.11, width_r=.004, width_z=.02, '
        'width_th=.015, spacing_th=.025, la=.15 /\n')
    Path(tmp, 'check.f90').write_text(modules + 'end module the_whole_varibles\n' +
                                      antenna + 'end subroutine antenna\n' + test)
    subprocess.run(['gfortran', '-fdec-structure', '-ffree-line-length-none', '-fcheck=all',
                    'check.f90', '-o', 'check'], cwd=tmp, check=True)
    subprocess.run(['./check'], cwd=tmp, check=True)
