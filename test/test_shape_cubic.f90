! Tests for cubic B-spline shape functions: hand values, identities, C^2 continuity, 2D weights, and wall mirror condition.
module test_shape_cubic
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_CUBIC, MAX_SHP, cubic_shape_functions, shape_functions, shape_functions_2d, &
                      grid_1d_t, create_grid, mirror_ghosts
   implicit none
   private
   public :: collect_shape_cubic

   real(wp), parameter :: tol = 1.0e-12_wp

contains

   subroutine collect_shape_cubic(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("cubic: on a node and at cell midpoint, by hand", test_by_hand), &
         new_unittest("cubic: partition of unity, gradients and linear reproduction", test_identities), &
         new_unittest("cubic: C^2 continuity across cell boundaries", test_c2_continuity), &
         new_unittest("cubic: 2D shape functions (16 nodes) and finite-difference gradients", test_2d_cubic), &
         new_unittest("cubic: mirrored ghost enforces v = 0 at a fixed wall", test_wall_zero)]
   end subroutine collect_shape_cubic

   subroutine test_by_hand(error)
      !! On a node (s = 0): shp = [1/6, 4/6, 1/6, 0], dshp = [-1/2, 0, 1/2, 0]/h.
      !! At cell midpoint (s = 0.5): shp = [1/48, 23/48, 23/48, 1/48], dshp = [-1/8, -5/8, 5/8, 1/8]/h.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: shp(4), dshp(4), exp_shp(4), exp_dshp(4)
      integer  :: n_id

      call cubic_shape_functions(1.0_wp, -1.0_wp, 1.0_wp, 7, n_id, shp, dshp)
      exp_shp  = [1.0_wp, 4.0_wp, 1.0_wp, 0.0_wp] / 6.0_wp
      exp_dshp = [-0.5_wp, 0.0_wp, 0.5_wp, 0.0_wp]
      call check(error, n_id == 2, "wrong n_id on node")
      if (allocated(error)) return
      call check(error, all(abs(shp - exp_shp) < tol) .and. all(abs(dshp - exp_dshp) < tol), "wrong values on node")
      if (allocated(error)) return

      call cubic_shape_functions(1.5_wp, -1.0_wp, 1.0_wp, 7, n_id, shp, dshp)
      exp_shp  = [1.0_wp, 23.0_wp, 23.0_wp, 1.0_wp] / 48.0_wp
      exp_dshp = [-1.0_wp, -5.0_wp, 5.0_wp, 1.0_wp] / 8.0_wp
      call check(error, n_id == 2, "wrong n_id at midpoint")
      if (allocated(error)) return
      call check(error, all(abs(shp - exp_shp) < tol) .and. all(abs(dshp - exp_dshp) < tol), "wrong values at midpoint")
   end subroutine test_by_hand

   subroutine test_identities(error)
      !! Sum(N) = 1, sum(dN) = 0, sum(N*x_i) = xp, sum(dN*x_i) = 1 across the domain including both walls.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x_min = -1.3_wp, h = 0.37_wp
      integer,  parameter :: n_cells = 10, nn = n_cells + 3
      real(wp), parameter :: x_node_1 = x_min - h
      real(wp) :: xp, shp(MAX_SHP), dshp(MAX_SHP), x_nodes(4)
      integer  :: k, n_shp, n_id

      do k = 0, 200
         xp = x_min + (real(k, wp)/200.0_wp)*n_cells*h
         call shape_functions(xp, x_node_1, h, nn, BASIS_CUBIC, n_shp, n_id, shp, dshp)
         call check(error, n_shp == 4 .and. n_id >= 1 .and. n_id + 3 <= nn, "cubic n_id out of bounds")
         if (allocated(error)) return
         x_nodes = x_node_1 + real([n_id - 1, n_id, n_id + 1, n_id + 2], wp)*h
         call check(error, abs(sum(shp(1:4)) - 1.0_wp) < tol, "partition of unity failed")
         if (allocated(error)) return
         call check(error, abs(sum(dshp(1:4))) < tol, "gradient sum failed")
         if (allocated(error)) return
         call check(error, abs(dot_product(shp(1:4), x_nodes) - xp) < tol, "linear reproduction failed")
         if (allocated(error)) return
         call check(error, abs(dot_product(dshp(1:4), x_nodes) - 1.0_wp) < tol, "gradient reproduction failed")
         if (allocated(error)) return
      end do
   end subroutine test_identities

   subroutine test_c2_continuity(error)
      !! Crossing a node: value, first derivative, and finite-difference second derivative must match on both sides.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp, eps = 1.0e-6_wp, x_node = 1.5_wp
      real(wp) :: shp_l(4), dshp_l(4), shp_r(4), dshp_r(4)
      real(wp) :: dshp_l2(4), dshp_r2(4), d2_l, d2_r
      integer  :: n_l, n_r

      call cubic_shape_functions(x_node - eps, -h, h, 10, n_l, shp_l, dshp_l)
      call cubic_shape_functions(x_node + eps, -h, h, 10, n_r, shp_r, dshp_r)
      call cubic_shape_functions(x_node - 2*eps, -h, h, 10, n_l, shp_l, dshp_l2)
      call cubic_shape_functions(x_node + 2*eps, -h, h, 10, n_r, shp_r, dshp_r2)

      ! Node n_r (which is n_l + 1) appears as slot 2 on the left and slot 1 on the right
      call check(error, n_r == n_l + 1, "cell index did not advance by 1")
      if (allocated(error)) return
      call check(error, abs(shp_l(2) - shp_r(1)) < 1.0e-5_wp, "value jump at node")
      if (allocated(error)) return
      call check(error, abs(dshp_l(2) - dshp_r(1)) < 1.0e-5_wp, "slope jump at node")
      if (allocated(error)) return
      d2_l = (dshp_l(2) - dshp_l2(2)) / eps
      d2_r = (dshp_r2(1) - dshp_r(1)) / eps
      write(error_unit, '(a, 2f12.6)') "       second derivative left / right of node: ", d2_l, d2_r
      call check(error, abs(d2_l - d2_r) < 1.0e-3_wp, "curvature jump at node (not C^2)")
   end subroutine test_c2_continuity

   subroutine test_2d_cubic(error)
      !! 16 nodes, weights sum to 1, gradients match central finite differences.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x_node_1(2) = [-0.5_wp, -0.5_wp], h = 0.5_wp, xp(2) = [1.13_wp, 0.77_wp], eps = 1.0e-6_wp
      integer,  parameter :: n_x = 8, n_y = 7
      integer  :: n_node, node(MAX_SHP**2), n_p, n_m, node_p(MAX_SHP**2), node_m(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), shp_p(MAX_SHP**2), shp_m(MAX_SHP**2), dummy(2, MAX_SHP**2)
      real(wp) :: fd_x(16), fd_y(16)

      call shape_functions_2d(xp, x_node_1, h, n_x, n_y, BASIS_CUBIC, n_node, node, shp, dshp)
      call check(error, n_node == 16, "2D cubic must feel 16 nodes")
      if (allocated(error)) return
      call check(error, abs(sum(shp(1:16)) - 1.0_wp) < tol, "2D cubic weights must sum to 1")
      if (allocated(error)) return

      call shape_functions_2d(xp + [eps, 0.0_wp], x_node_1, h, n_x, n_y, BASIS_CUBIC, n_p, node_p, shp_p, dummy)
      call shape_functions_2d(xp - [eps, 0.0_wp], x_node_1, h, n_x, n_y, BASIS_CUBIC, n_m, node_m, shp_m, dummy)
      fd_x = (shp_p(1:16) - shp_m(1:16)) / (2.0_wp*eps)

      call shape_functions_2d(xp + [0.0_wp, eps], x_node_1, h, n_x, n_y, BASIS_CUBIC, n_p, node_p, shp_p, dummy)
      call shape_functions_2d(xp - [0.0_wp, eps], x_node_1, h, n_x, n_y, BASIS_CUBIC, n_m, node_m, shp_m, dummy)
      fd_y = (shp_p(1:16) - shp_m(1:16)) / (2.0_wp*eps)

      call check(error, maxval(abs(dshp(1, 1:16) - fd_x)) < 1.0e-7_wp, "2D cubic dN/dx mismatch")
      if (allocated(error)) return
      call check(error, maxval(abs(dshp(2, 1:16) - fd_y)) < 1.0e-7_wp, "2D cubic dN/dy mismatch")
   end subroutine test_2d_cubic

   subroutine test_wall_zero(error)
      !! With a fixed left wall (node_min = 2) and mirror_ghosts, interpolated velocity at x = x_min must be 0.
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t) :: grid
      real(wp) :: shp(MAX_SHP), dshp(MAX_SHP), v_wall
      integer  :: n_shp, n_id

      call create_grid(grid, x_min=0.0_wp, h=0.5_wp, n_cells=4, basis=BASIS_CUBIC)
      grid%is_fixed(grid%node_min) = .true.
      grid%vel = [0.0_wp, 0.0_wp, 3.7_wp, -1.2_wp, 2.5_wp, 0.8_wp, 0.0_wp]
      call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%is_fixed, grid%acc, grid%vel)

      call shape_functions(0.0_wp, grid%x_node_1, grid%h, grid%nn, BASIS_CUBIC, n_shp, n_id, shp, dshp)
      v_wall = dot_product(shp(1:4), grid%vel(n_id:n_id + 3))
      call check(error, abs(v_wall) < tol, "cubic B-spline wall velocity must be 0")
   end subroutine test_wall_zero

end module test_shape_cubic
