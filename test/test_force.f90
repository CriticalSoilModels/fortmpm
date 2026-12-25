! Tests for the forces on the grid. Each test prints its inputs and what the code returned.
module test_force
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, internal_force, external_force
   implicit none
   private
   public :: collect_force

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_force(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(6))
      testsuite = [ &
         new_unittest("internal force, one particle (S3.1)", test_one_particle), &
         new_unittest("internal force, particle moved to 0.75", test_moved), &
         new_unittest("internal force, smaller cells", test_small_cells), &
         new_unittest("internal forces sum to zero", test_sum_zero), &
         new_unittest("external force, one particle", test_external_one), &
         new_unittest("external force keeps the total", test_external_total)]
   end subroutine collect_force

   subroutine test_one_particle(error)
      type(error_type), allocatable, intent(out) :: error
      call check_force(error, xp=[0.25_wp], volp=[1.0_wp], sigp=[10.0_wp], h=1.0_wp, &
                       f_exact=[10.0_wp, -10.0_wp])
   end subroutine test_one_particle

   subroutine test_moved(error)
      type(error_type), allocatable, intent(out) :: error
      call check_force(error, xp=[0.75_wp], volp=[1.0_wp], sigp=[10.0_wp], h=1.0_wp, &
                       f_exact=[10.0_wp, -10.0_wp])
   end subroutine test_moved

   subroutine test_small_cells(error)
      ! Second cell of a grid with h = 0.5, in compression; the outer nodes must stay zero
      type(error_type), allocatable, intent(out) :: error
      call check_force(error, xp=[0.6_wp], volp=[0.5_wp], sigp=[-10.0_wp], h=0.5_wp, &
                       f_exact=[0.0_wp, -10.0_wp, 10.0_wp, 0.0_wp])
   end subroutine test_small_cells

   ! Compare with hand calculations on a grid with x0 = 0

   subroutine check_force(error, xp, volp, sigp, h, f_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp(:), volp(:), sigp(:), h, f_exact(:)
      real(wp) :: grid_f_int(size(f_exact))
      integer  :: nn, p, j

      nn = size(f_exact)
      grid_f_int = 99.0_wp   ! leftovers from a previous step, which must be cleared
      call internal_force(xp, volp, sigp, 0.0_wp, h, nn, grid_f_int)

      do p = 1, size(xp)
         write(error_unit, '(a, i0, a, f7.4, a, f7.4, a, f9.4, a, f7.4)') &
            "       particle ", p, ": xp =", xp(p), ", volp =", volp(p), ", sigp =", sigp(p), ", h =", h
      end do
      write(error_unit, '(a)') "                 force: got  expected"
      do j = 1, nn
         write(error_unit, '(a, i0, 8x, 2f10.4)') "       node ", j, grid_f_int(j), f_exact(j)
      end do

      call check(error, all(abs(grid_f_int - f_exact) < tol), "wrong nodal internal force")
   end subroutine check_force

   ! Random particles on a grid that does not start at 0 and does not have h = 1

   subroutine test_sum_zero(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), volp(np), sigp(np), grid_f_int(nn)

      call random_number(xp)
      call random_number(volp)
      call random_number(sigp)
      xp = x0 + xp*h*(nn - 1)
      sigp = 2*sigp - 1   ! tension and compression

      call internal_force(xp, volp, sigp, x0, h, nn, grid_f_int)

      write(error_unit, '(a, i0, a, i0, a)') "       ", np, " random particles, ", nn, " nodes"
      write(error_unit, '(a, f12.6)')  "       largest nodal force  ", maxval(abs(grid_f_int))
      write(error_unit, '(a, es12.2)') "       sum over the nodes   ", sum(grid_f_int)

      call check(error, maxval(abs(grid_f_int)) > 0.0_wp, "all nodal forces are zero")
      if (allocated(error)) return
      call check(error, abs(sum(grid_f_int)) < tol*sum(abs(volp*sigp))/h, "internal forces do not sum to zero")
   end subroutine test_sum_zero

   ! x0 = 0, h = 0.5, force 10 at 0.6: a fifth of the way from node 2 to node 3, so 8 and 2

   subroutine test_external_one(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: f_exact(4) = [0.0_wp, 8.0_wp, 2.0_wp, 0.0_wp]
      real(wp) :: grid_f_ext(4)
      integer  :: j

      grid_f_ext = 99.0_wp   ! leftovers from a previous step, which must be cleared
      call external_force([0.6_wp], [10.0_wp], 0.0_wp, 0.5_wp, 4, grid_f_ext)

      write(error_unit, '(a)') "       particle at 0.6, force 10, h = 0.5"
      write(error_unit, '(a)') "                 force: got  expected"
      do j = 1, 4
         write(error_unit, '(a, i0, 8x, 2f10.4)') "       node ", j, grid_f_ext(j), f_exact(j)
      end do
      call check(error, all(abs(grid_f_ext - f_exact) < tol), "wrong nodal external force")
   end subroutine test_external_one

   subroutine test_external_total(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), fp(np), grid_f_ext(nn)

      call random_number(xp)
      call random_number(fp)
      xp = x0 + xp*h*(nn - 1)

      call external_force(xp, fp, x0, h, nn, grid_f_ext)

      write(error_unit, '(a, 2f12.6)') "       total force on the particles, on the nodes", sum(fp), sum(grid_f_ext)
      call check(error, abs(sum(grid_f_ext) - sum(fp)) < tol*sum(fp), "the total force changed")
   end subroutine test_external_total

end module test_force
