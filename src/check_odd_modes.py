"""Check the production RK field interpolation against a Fourier sum without linking MKL."""
from pathlib import Path
import subprocess
import tempfile

SRC = Path(__file__).resolve().parent
MODULES = (SRC / "hypic.f90").read_text(encoding="utf-8").split("end module the_whole_varibles")[0]
PARTICLES = (SRC / "fun_particles.f90").read_text(encoding="utf-8")
START = "subroutine interpolation_E_B_at("
END = "end subroutine interpolation_E_B_at"
INTERPOLATION = PARTICLES[PARTICLES.index(START):PARTICLES.index(END) + len(END)]
TEST = r"""
program mode_test
  use the_whole_varibles
  implicit none
  integer :: mode, ncase, pass, p
  real*8 :: phi, radius, tref, phase, expected(3), scale(3), bx(3), ex(3), exrf(3), exdc(3), point(3)
  complex*16 :: amp(3)
  nr=3
  nz=2
  dr=1d0
  dz=1d0
  allocate(r(nr),z(nz),b0_DC(nr,nz,4),Es_2D(nr,nz,2))
  allocate(e_output(-9:9,nr,nz,3),b_output(-9:9,nr,nz,3))
  r=[0d0,1d0,2d0]
  z=[0d0,1d0]
  Es_2D=0d0
  b0_DC=0d0
  b0_DC(:,:,3)=1d0
  iswitch_RF2=0
  iswitch_electrostatic_field=0
  iswitch_cancel_Es_before_peak=0
  iswitch_cancel_Erf_before_peak=0
  zBPeak=0d0
  frequency=560000d0
  state_power_on_off=1
  iswitch_specific_mode=2
  m_delta=2
  m_specific=-1
  iswitch_antenna_type=11
  region9AuditVariant=7
  region9CellAxisConsistent=1
  region9CutCellInterface=0
  do ncase=1,9,2
    m_start=-ncase
    m_end=ncase
    do pass=0,1
      iswitch_RF_magnetic_field=pass
      do p=1,2
        radius=merge(0.73d0,1.3d0,p==1)
        phi=0.713d0
        tref=0.23d0/frequency
        point=[radius*cos(phi),radius*sin(phi),0.42d0]
        e_output=(999d0,0d0)
        b_output=(999d0,0d0)
        expected=0d0
        do mode=-ncase,ncase,2
          amp=[dcmplx(0.1d0*mode,0.3d0),dcmplx(0.1d0,0.2d0*mode),dcmplx(0.4d0,0.06d0*mode)]
          e_output(mode,:,:,:)=spread(spread(amp,1,nz),1,nr)
          if(abs(mode)>1)e_output(mode,1,:,:)=0d0
          e_output(mode,1,:,3)=0d0
          b_output(mode,:,:,:)=2d0*e_output(mode,:,:,:)
          scale(1:2)=min(1d0,radius)**(abs(mode)-1)
          scale(3)=min(1d0,radius)**abs(mode)
          phase=mode*phi-2d0*pi*frequency*tref
          expected=expected+scale*real(amp*exp(i*phase),8)
        enddo
        expected=[expected(1)*cos(phi)-expected(2)*sin(phi), &
                  expected(1)*sin(phi)+expected(2)*cos(phi),expected(3)]
        call interpolation_E_B_at(point,tref,bx,ex,exrf,exdc)
        if(.not.all(abs(ex-expected)<1d-11))error stop 'incorrect odd RF E'
        if(.not.all(abs(bx-[0d0,0d0,1d0]-pass*2d0*expected)<1d-11))error stop 'incorrect odd RF B'
      enddo
    enddo
  enddo
  print *, 'PASS odd RF phase sum, first cell, magnetic switch and even-mode exclusion'
end program
"""

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        code = Path(tmp, "check.f90")
        code.write_text(MODULES + "end module the_whole_varibles\n" + INTERPOLATION + "\n" + TEST)
        subprocess.run(["gfortran", "-fdec-structure", "-ffree-line-length-none", "-fcheck=all",
                        str(code), "-o", "check"], cwd=tmp, check=True)
        subprocess.run([str(Path(tmp, "check"))], cwd=tmp, check=True)
