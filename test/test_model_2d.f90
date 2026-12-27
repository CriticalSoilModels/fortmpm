! Tests for the 2D set-up.
module test_model_2d
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_2d_t, create_grid, mpm_status_t, MPM_BAD_INPUT
   implicit none
   private
   public :: collect_model_2d

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_model_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(3))
      testsuite = [ &
         new_unittest("create 2D grid, linear", test_linear), &
         new_unittest("create 2D grid, quadratic", test_quadratic), &
         new_unittest("create 2D grid, wrong input", test_wrong_input)]
   end subroutine collect_model_2d

   subroutine test_linear(error)
      !! 4 x 3 cells: the 5 x 4 nodes of S10.4, no ghosts.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[4, 3], basis=BASIS_LINEAR)
      call check(error, grid%n_x == 5 .and. grid%n_y == 4 .and. grid%nn == 20, "wrong number of nodes")
      if (allocated(error)) return
      call check(error, all(grid%node_min == [1, 1]) .and. all(grid%node_max == [5, 4]), "wrong ends of the domain")
      if (allocated(error)) return
      call check(error, all(abs(grid%x_node_1) < tol), "node 1 must be at the corner of the domain")
   end subroutine test_linear

   subroutine test_quadratic(error)
      !! The same cells with h = 0.5 from (-1, 2), and a layer of ghosts: 7 x 6 nodes.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid

      call create_grid(grid, x_min=[-1.0_wp, 2.0_wp], h=0.5_wp, n_cells=[4, 3], basis=BASIS_QUADRATIC)
      call check(error, grid%n_x == 7 .and. grid%n_y == 6 .and. grid%nn == 42, "wrong number of nodes")
      if (allocated(error)) return
      call check(error, all(grid%node_min == [2, 2]) .and. all(grid%node_max == [6, 5]), "wrong ends of the domain")
      if (allocated(error)) return
      call check(error, all(abs(grid%x_node_1 - [-1.5_wp, 1.5_wp]) < tol), "wrong position of node 1")
      if (allocated(error)) return
      call check(error, all(abs(grid%x_max - [1.0_wp, 3.5_wp]) < tol), "wrong top right corner")
      if (allocated(error)) return
      call check(error, size(grid%mass) == 42 .and. all(shape(grid%mom) == [2, 42]) .and. all(shape(grid%vel) == [2, 42]), &
                 "wrong array sizes")
      if (allocated(error)) return
      call check(error, all(grid%mass == 0.0_wp) .and. all(grid%mom == 0.0_wp), "the grid must start empty")
   end subroutine test_quadratic

   subroutine test_wrong_input(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t)    :: grid
      type(mpm_status_t) :: status(3)

      call create_grid(grid, [0.0_wp, 0.0_wp], 0.0_wp, [4, 3], BASIS_LINEAR, status(1))
      call create_grid(grid, [0.0_wp, 0.0_wp], 1.0_wp, [4, 0], BASIS_LINEAR, status(2))
      call create_grid(grid, [0.0_wp, 0.0_wp], 1.0_wp, [4, 3], 99, status(3))
      call check(error, all(status%code == MPM_BAD_INPUT), "wrong input must be reported")
   end subroutine test_wrong_input

end module test_model_2d
