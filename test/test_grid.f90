! Tests for the grid update. Each test prints its inputs and what the code returned.
module test_grid
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, update_grid
   implicit none
   private
   public :: collect_grid

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)
   real(wp), parameter :: min_mass = 1.0e-10_wp

contains

   subroutine collect_grid(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("grid update, node at rest (S4.1)", test_at_rest), &
         new_unittest("grid update, moving node", test_moving), &
         new_unittest("grid update, fixed node", test_fixed), &
         new_unittest("grid update, empty and nearly empty nodes", test_empty), &
         new_unittest("grid update, force changes total momentum", test_total_momentum)]
   end subroutine collect_grid

   subroutine test_at_rest(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[2.0_wp], mom=[0.0_wp], f=[10.0_wp], is_fixed=[.false.], &
                        acc_exact=[5.0_wp], vel_exact=[0.5_wp])
   end subroutine test_at_rest

   subroutine test_moving(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[2.0_wp], mom=[6.0_wp], f=[-10.0_wp], is_fixed=[.false.], &
                        acc_exact=[-5.0_wp], vel_exact=[2.5_wp])
   end subroutine test_moving

   subroutine test_fixed(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[2.0_wp, 2.0_wp], mom=[6.0_wp, 6.0_wp], f=[10.0_wp, 10.0_wp], &
                        is_fixed=[.true., .false.], acc_exact=[0.0_wp, 5.0_wp], vel_exact=[0.0_wp, 3.5_wp])
   end subroutine test_fixed

   subroutine test_empty(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[0.0_wp, 1.0e-16_wp, 2.0_wp], mom=[0.0_wp, 1.0e-16_wp, 0.0_wp], &
                        f=[0.0_wp, 10.0_wp, 10.0_wp], is_fixed=[.false., .false., .false.], &
                        acc_exact=[0.0_wp, 0.0_wp, 5.0_wp], vel_exact=[0.0_wp, 0.0_wp, 0.5_wp])
   end subroutine test_empty

   ! Compare with hand calculations for dt = 0.1

   subroutine check_update(error, mass, mom, f, is_fixed, acc_exact, vel_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: mass(:), mom(:), f(:), acc_exact(:), vel_exact(:)
      logical,  intent(in) :: is_fixed(:)
      real(wp) :: grid_acc(size(mass)), grid_vel(size(mass))
      integer  :: j

      grid_acc = 99.0_wp   ! leftovers from a previous step
      grid_vel = 99.0_wp
      call update_grid(mass, mom, f, 0.1_wp, is_fixed, min_mass, grid_acc, grid_vel)

      write(error_unit, '(a, es8.1)') "       dt = 0.1, min_mass =", min_mass
      do j = 1, size(mass)
         write(error_unit, '(a, i0, a, es9.2, a, es9.2, a, f8.3, a, l1)') "       node ", j, &
            ": mass =", mass(j), ", mom =", mom(j), ", f =", f(j), ", fixed = ", is_fixed(j)
      end do
      write(error_unit, '(a)') "          acceleration: got  expected    velocity: got  expected"
      do j = 1, size(mass)
         write(error_unit, '(a, i0, 9x, 2f10.4, 7x, 2f10.4)') &
            "       node ", j, grid_acc(j), acc_exact(j), grid_vel(j), vel_exact(j)
      end do

      call check(error, all(abs(grid_acc - acc_exact) < tol), "wrong nodal acceleration")
      if (allocated(error)) return
      call check(error, all(abs(grid_vel - vel_exact) < tol), "wrong nodal velocity")
   end subroutine check_update

   ! With no fixed or empty nodes, momentum changes by dt times the total force

   subroutine test_total_momentum(error)
      type(error_type), allocatable, intent(out) :: error
      integer,  parameter :: nn = 50
      real(wp), parameter :: dt = 0.01_wp
      real(wp) :: mass(nn), mom(nn), f(nn), grid_acc(nn), grid_vel(nn), expected
      logical  :: is_fixed(nn)

      call random_number(mass)
      call random_number(mom)
      call random_number(f)
      mass = mass + 0.1_wp
      mom  = 2*mom - 1
      f    = 20*f - 10
      is_fixed = .false.

      call update_grid(mass, mom, f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      expected = sum(mom) + dt*sum(f)

      write(error_unit, '(a, i0, a)') "       ", nn, " random nodes"
      write(error_unit, '(a, f12.6)') "       momentum before          ", sum(mom)
      write(error_unit, '(a, f12.6)') "       momentum after           ", sum(mass*grid_vel)
      write(error_unit, '(a, f12.6)') "       expected, before + dt*f  ", expected

      call check(error, abs(sum(mass*grid_vel) - expected) < tol*nn, "wrong total momentum")
   end subroutine test_total_momentum

end module test_grid
