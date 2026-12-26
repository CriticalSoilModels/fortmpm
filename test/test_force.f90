! Tests for the forces on the grid. Each test prints its inputs and what the code returned.
module test_force
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, N_GHOST, BASIS_LINEAR, BASIS_QUADRATIC, internal_force, external_force
   use test_helpers, only: in_component_1
   implicit none
   private
   public :: collect_force

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_force(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(8))
      testsuite = [ &
         new_unittest("internal force, one particle (S3.1)", test_one_particle), &
         new_unittest("internal force, particle moved to 0.75", test_moved), &
         new_unittest("internal force, smaller cells", test_small_cells), &
         new_unittest("internal forces sum to zero", test_sum_zero), &
         new_unittest("external force, one particle", test_external_one), &
         new_unittest("external force keeps the total", test_external_total), &
         new_unittest("internal force, quadratic, one particle", test_internal_quadratic), &
         new_unittest("external force, quadratic, one particle", test_external_quadratic)]
   end subroutine collect_force

   subroutine test_one_particle(error)
      type(error_type), allocatable, intent(out) :: error
      call check_force(error, xp=[0.25_wp], volp=[1.0_wp], sig=[10.0_wp], h=1.0_wp, &
                       f_exact=[10.0_wp, -10.0_wp])
   end subroutine test_one_particle

   subroutine test_moved(error)
      type(error_type), allocatable, intent(out) :: error
      call check_force(error, xp=[0.75_wp], volp=[1.0_wp], sig=[10.0_wp], h=1.0_wp, &
                       f_exact=[10.0_wp, -10.0_wp])
   end subroutine test_moved

   subroutine test_small_cells(error)
      ! Second cell of a grid with h = 0.5, in compression; the outer nodes must stay zero
      type(error_type), allocatable, intent(out) :: error
      call check_force(error, xp=[0.6_wp], volp=[0.5_wp], sig=[-10.0_wp], h=0.5_wp, &
                       f_exact=[0.0_wp, -10.0_wp, 10.0_wp, 0.0_wp])
   end subroutine test_small_cells

   ! Compare with hand calculations on a grid with x0 = 0

   subroutine check_force(error, xp, volp, sig, h, f_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp(:), volp(:), sig(:), h, f_exact(:)
      real(wp) :: grid_f_int(1-N_GHOST:size(f_exact)+N_GHOST)
      integer  :: nn, p, j

      nn = size(f_exact)
      grid_f_int = 99.0_wp   ! leftovers from a previous step, which must be cleared
      ! 99 in the sideways and shear stresses: in 1D they must not push on the nodes
      call internal_force(xp, volp, in_component_1(sig, 99.0_wp), 0.0_wp, h, nn, BASIS_LINEAR, grid_f_int)

      do p = 1, size(xp)
         write(error_unit, '(a, i0, a, f7.4, a, f7.4, a, f9.4, a, f7.4)') &
            "       particle ", p, ": xp =", xp(p), ", volp =", volp(p), ", sig =", sig(p), ", h =", h
      end do
      write(error_unit, '(a)') "                 force: got  expected"
      do j = 1, nn
         write(error_unit, '(a, i0, 8x, 2f10.4)') "       node ", j, grid_f_int(j), f_exact(j)
      end do

      call check(error, all(abs(grid_f_int(1:size(f_exact)) - f_exact) < tol), "wrong nodal internal force")
   end subroutine check_force

   ! Random particles on a grid that does not start at 0 and does not have h = 1

   subroutine test_sum_zero(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), volp(np), sig(np), grid_f_int(1-N_GHOST:nn+N_GHOST)

      call random_number(xp)
      call random_number(volp)
      call random_number(sig)
      xp = x0 + xp*h*(nn - 1)
      sig = 2*sig - 1   ! tension and compression

      call internal_force(xp, volp, in_component_1(sig, 99.0_wp), x0, h, nn, BASIS_LINEAR, grid_f_int)

      write(error_unit, '(a, i0, a, i0, a)') "       ", np, " random particles, ", nn, " nodes"
      write(error_unit, '(a, f12.6)')  "       largest nodal force  ", maxval(abs(grid_f_int))
      write(error_unit, '(a, es12.2)') "       sum over the nodes   ", sum(grid_f_int)

      call check(error, maxval(abs(grid_f_int)) > 0.0_wp, "all nodal forces are zero")
      if (allocated(error)) return
      call check(error, abs(sum(grid_f_int)) < tol*sum(abs(volp*sig))/h, "internal forces do not sum to zero")
   end subroutine test_sum_zero

   ! x0 = 0, h = 0.5, force 10 at 0.6: a fifth of the way from node 2 to node 3, so 8 and 2

   subroutine test_external_one(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: f_exact(4) = [0.0_wp, 8.0_wp, 2.0_wp, 0.0_wp]
      real(wp) :: grid_f_ext(1-N_GHOST:4+N_GHOST)
      integer  :: j

      grid_f_ext = 99.0_wp   ! leftovers from a previous step, which must be cleared
      call external_force([0.6_wp], [10.0_wp], 0.0_wp, 0.5_wp, 4, BASIS_LINEAR, grid_f_ext)

      write(error_unit, '(a)') "       particle at 0.6, force 10, h = 0.5"
      write(error_unit, '(a)') "                 force: got  expected"
      do j = 1, 4
         write(error_unit, '(a, i0, 8x, 2f10.4)') "       node ", j, grid_f_ext(j), f_exact(j)
      end do
      call check(error, all(abs(grid_f_ext(1:size(f_exact)) - f_exact) < tol), "wrong nodal external force")
   end subroutine test_external_one

   subroutine test_external_total(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), fp(np), grid_f_ext(1-N_GHOST:nn+N_GHOST)

      call random_number(xp)
      call random_number(fp)
      xp = x0 + xp*h*(nn - 1)

      call external_force(xp, fp, x0, h, nn, BASIS_LINEAR, grid_f_ext)

      write(error_unit, '(a, 2f12.6)') "       total force on the particles, on the nodes", sum(fp), sum(grid_f_ext)
      call check(error, abs(sum(grid_f_ext) - sum(fp)) < tol*sum(fp), "the total force changed")
   end subroutine test_external_total

   ! The particle at xp = 2.25 worked out by hand, x0 = 0, h = 1: shape functions 1/32, 22/32 and 9/32 and
   ! gradients -1/4, -1/2 and 3/4 at nodes 2, 3 and 4

   subroutine test_internal_quadratic(error)
      !! Volume 2 and stress 10, so each nodal force is -20 times the gradient.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: f_exact(5) = [0.0_wp, 5.0_wp, 10.0_wp, -15.0_wp, 0.0_wp]
      real(wp) :: grid_f_int(1-N_GHOST:5+N_GHOST)

      grid_f_int = 99.0_wp
      call internal_force([2.25_wp], [2.0_wp], in_component_1([10.0_wp], 99.0_wp), 0.0_wp, 1.0_wp, 5, &
                          BASIS_QUADRATIC, grid_f_int)

      write(error_unit, '(a, 5f10.4)') "       got     ", grid_f_int(1:5)
      write(error_unit, '(a, 5f10.4)') "       expected", f_exact
      call check(error, all(abs(grid_f_int(1:size(f_exact)) - f_exact) < tol), "wrong nodal internal force")
   end subroutine test_internal_quadratic

   subroutine test_external_quadratic(error)
      !! Force 32, so the nodes get 1, 22 and 9.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: f_exact(5) = [0.0_wp, 1.0_wp, 22.0_wp, 9.0_wp, 0.0_wp]
      real(wp) :: grid_f_ext(1-N_GHOST:5+N_GHOST)

      grid_f_ext = 99.0_wp
      call external_force([2.25_wp], [32.0_wp], 0.0_wp, 1.0_wp, 5, BASIS_QUADRATIC, grid_f_ext)

      write(error_unit, '(a, 5f10.4)') "       got     ", grid_f_ext(1:5)
      write(error_unit, '(a, 5f10.4)') "       expected", f_exact
      call check(error, all(abs(grid_f_ext(1:size(f_exact)) - f_exact) < tol), "wrong nodal external force")
   end subroutine test_external_quadratic

end module test_force
