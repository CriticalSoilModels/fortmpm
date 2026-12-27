! Tests for the 2D shape functions, made from two sets of 1D ones.
module test_shape_2d
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, shape_functions, combine_shape_functions, node_numbers, is_inside, &
                      BASIS_LINEAR, BASIS_QUADRATIC, MAX_SHP
   implicit none
   private
   public :: collect_shape_2d

   real(wp), parameter :: tol = 100*epsilon(1.0_wp)
   integer,  parameter :: bases(2) = [BASIS_LINEAR, BASIS_QUADRATIC]

contains

   subroutine collect_shape_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(7))
      testsuite = [ &
         new_unittest("2D, linear, the particle of S10.1", test_table), &
         new_unittest("2D, weights add up to 1, gradients to 0", test_sums), &
         new_unittest("2D, gradients against finite differences", test_gradients), &
         new_unittest("2D, node numbers (S10.4)", test_node_numbers), &
         new_unittest("2D, node numbers belong to the weights", test_node_positions), &
         new_unittest("2D, a ghost node has its own number", test_ghost_number), &
         new_unittest("2D and 3D, inside or outside the domain", test_inside)]
   end subroutine collect_shape_2d

   subroutine test_table(error)
      !! x = 0.25, y = 0.5 in a square cell of 1 m: the table of S10.2.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: shp_exact(4)  = [0.375_wp, 0.125_wp, 0.375_wp, 0.125_wp]
      real(wp), parameter :: dx_exact(4)   = [-0.5_wp, 0.5_wp, -0.5_wp, 0.5_wp]
      real(wp), parameter :: dy_exact(4)   = [-0.75_wp, -0.25_wp, 0.75_wp, 0.25_wp]
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      integer  :: n

      call shape_2d([0.25_wp, 0.5_wp], 1.0_wp, BASIS_LINEAR, n, shp, dshp)
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       shp:  got ", shp(1:4), "  expected ", shp_exact
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       d/dx: got ", dshp(1, 1:4), "  expected ", dx_exact
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       d/dy: got ", dshp(2, 1:4), "  expected ", dy_exact

      call check(error, all(abs(shp(1:4) - shp_exact) < tol), "wrong shape functions")
      if (allocated(error)) return
      call check(error, all(abs(dshp(1, 1:4) - dx_exact) < tol), "wrong gradient in x")
      if (allocated(error)) return
      call check(error, all(abs(dshp(2, 1:4) - dy_exact) < tol), "wrong gradient in y")
   end subroutine test_table

   subroutine test_sums(error)
      !! Any point, both bases, h = 0.5.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      integer  :: b, n

      do b = 1, size(bases)
         call shape_2d([1.13_wp, 0.82_wp], 0.5_wp, bases(b), n, shp, dshp)
         write(error_unit, '(a, i0, a, 3f9.4)') "       ", n**2, " nodes, sums of shp, d/dx, d/dy: ", &
            sum(shp), sum(dshp(1, :)), sum(dshp(2, :))
         call check(error, abs(sum(shp) - 1.0_wp) < tol, "the weights must add up to 1")
         if (allocated(error)) return
         call check(error, all(abs(sum(dshp, dim=2)) < tol), "the gradients must add up to 0")
         if (allocated(error)) return
      end do
   end subroutine test_sums

   subroutine test_gradients(error)
      !! Move the point a little in x, then in y, and compare the change of the shape functions. The step is small
      !! enough to stay with the same nodes.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: point(2) = [1.13_wp, 0.82_wp], h = 0.5_wp, step = 1.0e-5_wp
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), shp_plus(MAX_SHP**2), shp_minus(MAX_SHP**2)
      real(wp) :: unused(2, MAX_SHP**2), move(2), worst
      integer  :: b, d, n

      do b = 1, size(bases)
         call shape_2d(point, h, bases(b), n, shp, dshp)
         call check(error, any(dshp /= 0.0_wp), "the gradients are all zero")
         if (allocated(error)) return
         do d = 1, 2
            move    = 0.0_wp
            move(d) = step
            call shape_2d(point + move, h, bases(b), n, shp_plus, unused)
            call shape_2d(point - move, h, bases(b), n, shp_minus, unused)
            worst = maxval(abs((shp_plus - shp_minus)/(2*step) - dshp(d, :)))
            write(error_unit, '(a, i0, a, i0, a, es9.2)') "       ", n**2, " nodes, direction ", d, ": largest difference ", worst
            call check(error, worst < 1.0e-8_wp, "gradient does not match finite differences")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_gradients

   subroutine test_node_numbers(error)
      !! 5 nodes in a row. Linear from column 3, row 2; quadratic from column 2, row 1.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: linear(4) = [8, 9, 13, 14], quadratic(9) = [2, 3, 4, 7, 8, 9, 12, 13, 14]
      integer :: node(MAX_SHP**2)

      call node_numbers(2, 3, 2, 5, node)
      write(error_unit, '(a, 4i4, a, 4i4)') "       linear:    got ", node(1:4), "  expected ", linear
      call check(error, all(node(1:4) == linear), "wrong node numbers, 4 nodes")
      if (allocated(error)) return
      call node_numbers(3, 2, 1, 5, node)
      write(error_unit, '(a, 9i4, a, 9i4)') "       quadratic: got ", node(1:9), "  expected ", quadratic
      call check(error, all(node(1:9) == quadratic), "wrong node numbers, 9 nodes")
   end subroutine test_node_numbers

   subroutine test_node_positions(error)
      !! The weighted mean of the node positions is the point itself, but only if each weight goes with its own node.
      !! The position of a node follows from its number.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: point(2) = [1.13_wp, 0.82_wp], h = 0.5_wp
      integer,  parameter :: n_row = 5
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), unused(MAX_SHP), unused_2(MAX_SHP), mean(2)
      integer  :: node(MAX_SHP**2), a, b, n, n_id_x, n_id_y

      do b = 1, size(bases)
         call shape_2d(point, h, bases(b), n, shp, dshp)
         call shape_functions(point(1), 0.0_wp, h, n_row, bases(b), n, n_id_x, unused, unused_2)
         call shape_functions(point(2), 0.0_wp, h, n_row, bases(b), n, n_id_y, unused, unused_2)
         call node_numbers(n, n_id_x, n_id_y, n_row, node)
         mean = 0.0_wp
         do a = 1, n**2
            mean = mean + shp(a)*h*[real(modulo(node(a) - 1, n_row), wp), real((node(a) - 1)/n_row, wp)]
         end do
         write(error_unit, '(a, i0, a, 2f8.4, a, 2f8.4)') "       ", n**2, " nodes, mean position: got ", mean, "  expected ", point
         call check(error, all(abs(mean - point) < tol), "the node numbers do not belong to the weights")
         if (allocated(error)) return
      end do
   end subroutine test_node_positions

   subroutine test_ghost_number(error)
      !! Domain of 5 x 4 nodes from (0, 0), h = 1, with a layer of ghosts around it: 7 in a row, and node 1 at (-1, -1).
      !! The particle at (0.25, 1.1) feels columns 1 to 3, the first of them ghosts, and rows 2 to 4.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: expected(9) = [8, 9, 10, 15, 16, 17, 22, 23, 24]
      real(wp) :: unused(MAX_SHP), unused_2(MAX_SHP)
      integer  :: node(MAX_SHP**2), n, n_id_x, n_id_y

      call shape_functions(0.25_wp, -1.0_wp, 1.0_wp, 7, BASIS_QUADRATIC, n, n_id_x, unused, unused_2)
      call shape_functions(1.1_wp, -1.0_wp, 1.0_wp, 6, BASIS_QUADRATIC, n, n_id_y, unused, unused_2)
      call node_numbers(n, n_id_x, n_id_y, 7, node)
      write(error_unit, '(a, 9i4, a, 9i4)') "       got ", node(1:9), "  expected ", expected
      call check(error, all(node(1:9) == expected), "wrong node numbers next to the wall")
   end subroutine test_ghost_number

   subroutine test_inside(error)
      !! Domain of 4 x 3 from (0, 0), then 4 x 3 x 2. Outside in one direction is outside.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x_min(3) = [0.0_wp, 0.0_wp, 0.0_wp], x_max(3) = [4.0_wp, 3.0_wp, 2.0_wp]

      call check(error, all(is_inside([1.0_wp, 2.0_wp], x_min(1:2), x_max(1:2))), "2D, in the middle is inside")
      if (allocated(error)) return
      call check(error, all(is_inside([4.0_wp, 3.0_wp], x_min(1:2), x_max(1:2))), "2D, on the corner is inside")
      if (allocated(error)) return
      call check(error, .not. all(is_inside([3.5_wp, 3.5_wp], x_min(1:2), x_max(1:2))), "2D, too far in y only is outside")
      if (allocated(error)) return
      call check(error, .not. all(is_inside([-0.5_wp, 1.0_wp], x_min(1:2), x_max(1:2))), "2D, too far in x only is outside")
      if (allocated(error)) return
      call check(error, all(is_inside([1.0_wp, 2.0_wp, 1.5_wp], x_min, x_max)), "3D, in the middle is inside")
      if (allocated(error)) return
      call check(error, .not. all(is_inside([1.0_wp, 2.0_wp, 2.5_wp], x_min, x_max)), "3D, too far in z only is outside")
   end subroutine test_inside

   subroutine shape_2d(point, h, basis, n, shp, dshp)
      !! The way the solver will use it: the 1D functions once per direction, then combine. Grid from (0, 0), 5 x 5 nodes.
      real(wp), intent(in)  :: point(2), h
      integer,  intent(in)  :: basis
      integer,  intent(out) :: n
      real(wp), intent(out) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      real(wp) :: shp_x(MAX_SHP), dshp_by_dx(MAX_SHP), shp_y(MAX_SHP), dshp_by_dy(MAX_SHP)
      integer  :: n_id_x, n_id_y

      call shape_functions(point(1), 0.0_wp, h, 5, basis, n, n_id_x, shp_x, dshp_by_dx)
      call shape_functions(point(2), 0.0_wp, h, 5, basis, n, n_id_y, shp_y, dshp_by_dy)
      call combine_shape_functions(n, shp_x, dshp_by_dx, shp_y, dshp_by_dy, shp, dshp)
   end subroutine shape_2d

end module test_shape_2d
