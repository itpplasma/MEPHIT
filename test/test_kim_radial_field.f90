!> KIM's drive must be the physical radial field B_r along the outward e_r for every sign of
!> dpsi/dr and F. The MEPHIT quantities are built from a given B_r with MEPHIT's conventions
!> (COCOS 3: grad psi = sgn_dpsi |grad psi| e_r, B^phi = F / R^2) at R = R_O.
program test_kim_radial_field
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use mephit_kim, only: kim_periodic_drive, kim_kernel_radial_field
  implicit none
  complex(dp), parameter :: Br = (0.3d0, -0.7d0)
  real(dp), parameter :: R_O = 165d0, F_abs = 1.8d4 * 165d0, grad_psi_abs = 4.2d4
  integer :: sgn_dpsi, sgn_F
  real(dp) :: F, B0
  complex(dp) :: Bpsi, Bpsi_over_Bphi, drive, br_kernel
  logical :: ok

  ok = .true.
  do sgn_dpsi = -1, 1, 2
    do sgn_F = -1, 1, 2
      F = sgn_F * F_abs
      B0 = F_abs / R_O
      Bpsi = Br * sgn_dpsi * grad_psi_abs
      Bpsi_over_Bphi = Bpsi * R_O**2 / F
      ! |dr_eff/dpsi| = 1 / |grad psi| for a flux label with |grad r_eff| = 1
      drive = kim_periodic_drive(Bpsi_over_Bphi, 1d0 / grad_psi_abs, sgn_dpsi, F, R_O)
      br_kernel = kim_kernel_radial_field(Bpsi / grad_psi_abs, sgn_dpsi)
      if (abs(drive * B0 - Br) > 1d-12 * abs(Br)) then
        print '("periodic drive: sgn_dpsi = ", i2, ", sign(F) = ", i2, ": B_r = ", 2es12.4)', &
          sgn_dpsi, sgn_F, drive * B0
        ok = .false.
      end if
      if (abs(br_kernel - Br) > 1d-12 * abs(Br)) then
        print '("kernel field: sgn_dpsi = ", i2, ", sign(F) = ", i2, ": B_r = ", 2es12.4)', &
          sgn_dpsi, sgn_F, br_kernel
        ok = .false.
      end if
    end do
  end do
  if (.not. ok) error stop 'KIM radial field has the wrong sign'
  print '("KIM radial field: passed")'
end program test_kim_radial_field
