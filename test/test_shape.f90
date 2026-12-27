! Tests for the 1D shape functions. Each test prints its inputs and what the code returned.
module test_shape
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, linear_shape_functions, is_inside
   implicit none
   private
   public :: collect_shape

   real(wp), parameter :: tol = 100*epsilon(1.0_wp)

contains

   subroutine collect_shape(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("inside a cell, xp = 0.25", test_in_cell), &
         new_unittest("on a node, xp = 1.0", test_on_node), &
         new_unittest("on the last node, xp = 3.0", test_last_node), &
         new_unittest("identities at random points", test_identities), &
         new_unittest("inside or outside the grid", test_is_inside)]
   end subroutine collect_shape

   ! The three rows of the table in exercise S1.2: x_node_1 = 0, h = 1, 4 nodes

   subroutine test_in_cell(error)
      type(error_type), allocatable, intent(out) :: error
      call check_row(error, 0.25_wp, 1, [0.75_wp, 0.25_wp])
   end subroutine test_in_cell

   subroutine test_on_node(error)
      type(error_type), allocatable, intent(out) :: error
      call check_row(error, 1.0_wp, 2, [1.0_wp, 0.0_wp])
   end subroutine test_on_node

   subroutine test_last_node(error)
      type(error_type), allocatable, intent(out) :: error
      call check_row(error, 3.0_wp, 3, [0.0_wp, 1.0_wp])
   end subroutine test_last_node

   subroutine check_row(error, xp, i_exact, shp_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp, shp_exact(2)
      integer,  intent(in) :: i_exact
      real(wp), parameter :: x_node_1 = 0.0_wp, h = 1.0_wp
      integer,  parameter :: nn = 4
      real(wp) :: shp(2), dshp_by_dx(2), dshp_exact(2)
      integer  :: i

      dshp_exact = [-1.0_wp, 1.0_wp]/h
      call linear_shape_functions(xp, x_node_1, h, nn, i, shp, dshp_by_dx)

      call print_inputs(xp, x_node_1, h, nn)
      write(error_unit, '(a)') "                         got                 expected"
      write(error_unit, '(a, i10, 10x, i10)')       "         i         ", i, i_exact
      write(error_unit, '(a, 2f10.4, 2x, 2f10.4)')  "         shp       ", shp, shp_exact
      write(error_unit, '(a, 2f10.4, 2x, 2f10.4)')  "         dshp_by_dx", dshp_by_dx, dshp_exact

      call check(error, i, i_exact, "wrong left node i")
      if (allocated(error)) return
      call check(error, all(abs(shp - shp_exact) < tol), "wrong shp")
      if (allocated(error)) return
      call check(error, all(abs(dshp_by_dx - dshp_exact) < tol), "wrong dshp_by_dx")
   end subroutine check_row

   ! A grid that does not start at 0 and does not have h = 1.
   ! Prints the first point, and the point that fails if there is one.

   subroutine test_identities(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x_node_1 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, n_points = 1000
      real(wp) :: r, xp, x(2), shp(2), dshp_by_dx(2)
      integer  :: i, k

      do k = 1, n_points
         call random_number(r)
         xp = x_node_1 + r*h*(nn - 1)
         call linear_shape_functions(xp, x_node_1, h, nn, i, shp, dshp_by_dx)
         x = x_node_1 + h*[i - 1, i]   ! positions of nodes i and i + 1

         call check_identities(error, xp, nn, h, i, x, shp, dshp_by_dx)
         if (k == 1 .or. allocated(error)) then
            write(error_unit, '(a, i0, a, i0)') "         point ", k, " of ", n_points
            call print_inputs(xp, x_node_1, h, nn)
            write(error_unit, '(a, i10)')           "         i                              ", i
            write(error_unit, '(a, 2f10.4)')        "         shp                            ", shp
            write(error_unit, '(a, 2f10.4)')        "         dshp_by_dx                     ", dshp_by_dx
            write(error_unit, '(a, f10.4, a)')      "         sum(shp)                       ", sum(shp), "   should be 1"
            write(error_unit, '(a, f10.4, a)')      "         sum(dshp_by_dx)                ", sum(dshp_by_dx), "   should be 0"
            write(error_unit, '(a, f10.4, a, f0.4)') "         shp(1)*x1 + shp(2)*x2          ", &
               sum(shp*x), "   should be xp = ", xp
            write(error_unit, '(a, f10.4, a)')      "         dshp(1)*x1 + dshp(2)*x2        ", &
               sum(dshp_by_dx*x), "   should be 1"
         end if
         if (allocated(error)) return
      end do
   end subroutine test_identities

   subroutine check_identities(error, xp, nn, h, i, x, shp, dshp_by_dx)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp, h, x(2), shp(2), dshp_by_dx(2)
      integer,  intent(in) :: nn, i

      call check(error, i >= 1 .and. i <= nn - 1, "left node i is out of range")
      if (allocated(error)) return
      call check(error, all(shp >= -tol .and. shp <= 1 + tol), "shp is not between 0 and 1")
      if (allocated(error)) return
      call check(error, abs(sum(shp) - 1) < tol, "shp does not sum to 1")
      if (allocated(error)) return
      call check(error, abs(sum(dshp_by_dx))*h < tol, "dshp_by_dx does not sum to 0")
      if (allocated(error)) return
      call check(error, abs(sum(shp*x) - xp) < tol, "shp does not reproduce xp")
      if (allocated(error)) return
      call check(error, abs(sum(dshp_by_dx*x) - 1) < tol, "dshp_by_dx does not give a slope of 1")
   end subroutine check_identities

   subroutine test_is_inside(error)
      type(error_type), allocatable, intent(out) :: error

      call check_inside(error, 1.5_wp, 0.0_wp, .true., "a point in the middle is inside")
      if (allocated(error)) return
      call check_inside(error, 0.0_wp, 0.0_wp, .true., "the first node is inside")
      if (allocated(error)) return
      call check_inside(error, 3.0_wp, 0.0_wp, .true., "the last node is inside")
      if (allocated(error)) return
      call check_inside(error, 3.7_wp, 0.0_wp, .false., "a point past the last node is outside")
      if (allocated(error)) return
      call check_inside(error, -0.1_wp, 0.0_wp, .false., "a point before the first node is outside")
      if (allocated(error)) return
      call check_inside(error, 0.5_wp, 1.0_wp, .false., "a point before x_min = 1 is outside")
   end subroutine test_is_inside

   subroutine check_inside(error, xp, x_min, expected, message)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp, x_min
      logical,  intent(in) :: expected
      character(len=*), intent(in) :: message
      real(wp), parameter :: h = 1.0_wp
      integer,  parameter :: nn = 4
      logical :: inside

      inside = is_inside(xp, x_min, x_min + (nn - 1)*h)
      call print_inputs(xp, x_min, h, nn)   ! no ghosts here, so node 1 is at x_min
      write(error_unit, '(a, l1, a, l1)') "         is_inside: got ", inside, ", expected ", expected
      call check(error, inside .eqv. expected, message)
   end subroutine check_inside

   subroutine print_inputs(xp, x_node_1, h, nn)
      real(wp), intent(in) :: xp, x_node_1, h
      integer,  intent(in) :: nn
      write(error_unit, '(a, f8.4, a, f8.4, a, f7.4, a, i0)') &
         "       inputs: xp =", xp, ", x_node_1 =", x_node_1, ", h =", h, ", nn = ", nn
   end subroutine print_inputs

end module test_shape
