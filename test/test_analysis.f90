! Tests for pure physics diagnostics: energies and centre of mass.
module test_analysis
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, kinetic_energy, elastic_energy, centre_of_mass
   implicit none
   private
   public :: collect_analysis

   real(wp), parameter :: tol = 1.0e-12_wp

contains

   subroutine collect_analysis(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(2))
      testsuite = [ &
         new_unittest("kinetic energy and centre of mass, by hand", test_energy_centre), &
         new_unittest("elastic energy, pull and shear", test_elastic_energy)]
   end subroutine collect_analysis

   subroutine test_energy_centre(error)
      !! Masses 1 and 3. Speeds 5 (3, 4) and 1: energy 12.5 + 1.5. Centre three quarters of the way to the second.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: m(2) = [1.0_wp, 3.0_wp]
      real(wp), parameter :: vel(2, 2) = reshape([3.0_wp, 4.0_wp, 0.0_wp, -1.0_wp], [2, 2])
      real(wp), parameter :: x(2, 2) = reshape([0.0_wp, 0.0_wp, 4.0_wp, 8.0_wp], [2, 2])

      call check(error, abs(kinetic_energy(m, vel) - 14.0_wp) < tol, "wrong energy in 2D")
      if (allocated(error)) return
      call check(error, abs(kinetic_energy(m, [5.0_wp, 1.0_wp]) - 14.0_wp) < tol, "wrong energy in 1D")
      if (allocated(error)) return
      call check(error, all(abs(centre_of_mass(m, x) - [3.0_wp, 6.0_wp]) < tol), "wrong centre in 2D")
      if (allocated(error)) return
      call check(error, abs(centre_of_mass(m, x(1, :)) - 3.0_wp) < tol, "wrong centre in 1D")
   end subroutine test_energy_centre

   subroutine test_elastic_energy(error)
      !! Pulled in one direction: sig**2/(2 E). Sheared: tau**2/(2 G), with G = E/(2 (1 + nu)). Volumes 2 and 3.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: young = 10.0_wp, poisson = 0.25_wp
      real(wp) :: sig(6, 2)

      sig = 0.0_wp
      sig(2, 1) = 4.0_wp
      sig(4, 2) = 2.0_wp
      call check(error, abs(elastic_energy(sig, [2.0_wp, 3.0_wp], young, poisson) - (2*0.8_wp + 3*0.5_wp)) < tol)
   end subroutine test_elastic_energy

end module test_analysis
