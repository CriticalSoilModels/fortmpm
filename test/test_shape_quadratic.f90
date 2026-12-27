! Tests for the quadratic B-spline shape functions.
module test_shape_quadratic
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, quadratic_shape_functions, linear_shape_functions, shape_functions, BASIS_LINEAR, BASIS_QUADRATIC, MAX_SHP
   implicit none
   private
   public :: collect_shape_quadratic

   real(wp), parameter :: tol = 100*epsilon(1.0_wp)

contains

   subroutine collect_shape_quadratic(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(6))
      testsuite = [ &
         new_unittest("on a node, xp = 2.0", test_on_node), &
         new_unittest("a quarter past a node, xp = 2.25", test_quarter), &
         new_unittest("identities at random points", test_identities), &
         new_unittest("no jump where the three nodes change", test_no_jump), &
         new_unittest("shape_functions with linear", test_choose_linear), &
         new_unittest("shape_functions with quadratic", test_choose_quadratic)]
   end subroutine collect_shape_quadratic

   subroutine test_on_node(error)
      type(error_type), allocatable, intent(out) :: error
      call check_row(error, 2.0_wp, 2, [1.0_wp, 6.0_wp, 1.0_wp]/8, [-0.5_wp, 0.0_wp, 0.5_wp])
   end subroutine test_on_node

   subroutine test_quarter(error)
      type(error_type), allocatable, intent(out) :: error
      call check_row(error, 2.25_wp, 2, [1.0_wp, 22.0_wp, 9.0_wp]/32, [-0.25_wp, -0.5_wp, 0.75_wp])
   end subroutine test_quarter

   subroutine check_row(error, xp, i_exact, shp_exact, dshp_exact)
      !! x_node_1 = 0, h = 1, 6 nodes
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp, shp_exact(3), dshp_exact(3)
      integer,  intent(in) :: i_exact
      real(wp) :: shp(3), dshp_by_dx(3)
      integer  :: i

      call quadratic_shape_functions(xp, 0.0_wp, 1.0_wp, 6, i, shp, dshp_by_dx)

      write(error_unit, '(a, f8.4, a)') "       inputs: xp =", xp, ", x_node_1 = 0, h = 1, nn = 6"
      write(error_unit, '(a, i10)')     "         i           got     ", i
      write(error_unit, '(a, i10)')     "                     expected", i_exact
      write(error_unit, '(a, 3f10.5)')  "         shp         got     ", shp
      write(error_unit, '(a, 3f10.5)')  "                     expected", shp_exact
      write(error_unit, '(a, 3f10.5)')  "         dshp_by_dx  got     ", dshp_by_dx
      write(error_unit, '(a, 3f10.5)')  "                     expected", dshp_exact

      call check(error, i, i_exact, "wrong first node i")
      if (allocated(error)) return
      call check(error, all(abs(shp - shp_exact) < tol), "wrong shp")
      if (allocated(error)) return
      call check(error, all(abs(dshp_by_dx - dshp_exact) < tol), "wrong dshp_by_dx")
   end subroutine check_row

   subroutine test_identities(error)
      !! A grid that does not start at 0 and does not have h = 1.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x_node_1 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, n_points = 1000
      real(wp) :: r, xp, x(3), shp(3), dshp_by_dx(3)
      integer  :: i, k

      do k = 1, n_points
         call random_number(r)
         xp = x_node_1 + h*(1 + r*(nn - 3))   ! between node 2 and node nn - 1
         call quadratic_shape_functions(xp, x_node_1, h, nn, i, shp, dshp_by_dx)
         x = x_node_1 + h*[i - 1, i, i + 1]   ! positions of the three nodes

         call check(error, i >= 1 .and. i <= nn - 2, "first node i is out of range")
         if (allocated(error)) return
         call check(error, all(shp >= -tol), "shp is negative")
         if (allocated(error)) return
         call check(error, abs(sum(shp) - 1) < tol, "shp does not sum to 1")
         if (allocated(error)) return
         call check(error, abs(sum(dshp_by_dx))*h < tol, "dshp_by_dx does not sum to 0")
         if (allocated(error)) return
         call check(error, abs(sum(shp*x) - xp) < tol, "shp does not reproduce xp")
         if (allocated(error)) return
         call check(error, abs(sum(dshp_by_dx*x) - 1) < tol, "dshp_by_dx does not give a slope of 1")
         if (allocated(error)) return
      end do
   end subroutine test_identities

   subroutine test_no_jump(error)
      !! Two points just left and right of x = 2.5, where the nearest node changes from 3 to 4.
      !! Every node must get almost the same shape function and gradient from both.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: delta = 1.0e-8_wp
      integer,  parameter :: nn = 6
      real(wp) :: shp(3), dshp_by_dx(3), shp_all(nn, 2), dshp_all(nn, 2), xp(2)
      integer  :: i, k

      xp = 2.5_wp + [-delta, delta]
      shp_all = 0.0_wp
      dshp_all = 0.0_wp
      do k = 1, 2
         call quadratic_shape_functions(xp(k), 0.0_wp, 1.0_wp, nn, i, shp, dshp_by_dx)
         call check(error, i, k + 1, "wrong first node i")
         if (allocated(error)) return
         shp_all(i:i+2, k) = shp
         dshp_all(i:i+2, k) = dshp_by_dx
      end do

      write(error_unit, '(a, 6f9.5)') "         gradient at every node, just left ", dshp_all(:, 1)
      write(error_unit, '(a, 6f9.5)') "                                 just right", dshp_all(:, 2)
      call check(error, all(abs(shp_all(:, 1) - shp_all(:, 2)) < 10*delta), "shp jumps")
      if (allocated(error)) return
      call check(error, all(abs(dshp_all(:, 1) - dshp_all(:, 2)) < 10*delta), "dshp_by_dx jumps")
   end subroutine test_no_jump

   subroutine test_choose_linear(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: shp(2), dshp_by_dx(2)
      integer  :: i
      call linear_shape_functions(2.25_wp, 0.0_wp, 1.0_wp, 6, i, shp, dshp_by_dx)
      call check_choice(error, BASIS_LINEAR, 2, i, shp, dshp_by_dx)
   end subroutine test_choose_linear

   subroutine test_choose_quadratic(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: shp(3), dshp_by_dx(3)
      integer  :: i
      call quadratic_shape_functions(2.25_wp, 0.0_wp, 1.0_wp, 6, i, shp, dshp_by_dx)
      call check_choice(error, BASIS_QUADRATIC, 3, i, shp, dshp_by_dx)
   end subroutine test_choose_quadratic

   subroutine check_choice(error, basis, n_exact, i_exact, shp_exact, dshp_exact)
      !! shape_functions must give the same as calling the routine of that basis directly.
      type(error_type), allocatable, intent(out) :: error
      integer,  intent(in) :: basis, n_exact, i_exact
      real(wp), intent(in) :: shp_exact(n_exact), dshp_exact(n_exact)
      real(wp) :: shp(MAX_SHP), dshp_by_dx(MAX_SHP)
      integer  :: n_shp, i

      call shape_functions(2.25_wp, 0.0_wp, 1.0_wp, 6, basis, n_shp, i, shp, dshp_by_dx)

      write(error_unit, '(a, i4, a, i4)') "         n_shp got", n_shp, ", expected", n_exact
      write(error_unit, '(a, i4, a, i4)') "         i     got", i, ", expected", i_exact
      call check(error, n_shp, n_exact, "wrong n_shp")
      if (allocated(error)) return
      call check(error, i, i_exact, "wrong first node i")
      if (allocated(error)) return
      call check(error, all(abs(shp(1:n_exact) - shp_exact) < tol), "wrong shp")
      if (allocated(error)) return
      call check(error, all(abs(dshp_by_dx(1:n_exact) - dshp_exact) < tol), "wrong dshp_by_dx")
   end subroutine check_choice

end module test_shape_quadratic
