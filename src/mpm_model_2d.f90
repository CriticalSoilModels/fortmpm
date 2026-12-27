! Set-up shared by every 2D model. The 1D counterpart is mpm_model_1d.f90, and the rules are the same.
module mod_mpm_model_2d
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC
   use mod_mpm_status, only: mpm_status_t, input_error, report
   use mod_mpm_shape, only: ghost_layers
   implicit none
   private
   public :: grid_2d_t, create_grid

   interface create_grid
      module procedure create_grid_2d
   end interface create_grid

   type :: grid_2d_t
      !! Uniform grid of square cells over the domain from x_min to x_max, each (x, y).
      !! Nodes are numbered from 1, left to right, row by row from the bottom, ghosts included: see node_numbers.
      !! The node in column i and row j is at x_node_1 + h*[i - 1, j - 1].
      real(wp) :: x_min(2)                   !! bottom left corner of the domain
      real(wp) :: x_max(2)                   !! top right corner of the domain
      integer  :: node_min(2)                !! column and row of the node at x_min
      integer  :: node_max(2)                !! column and row of the node at x_max
      real(wp) :: x_node_1(2)                !! position of node 1, a ghost if there are any
      real(wp) :: h                          !! node spacing, the same in x and y
      integer  :: n_x                        !! nodes in a row, ghosts included
      integer  :: n_y                        !! nodes in a column, ghosts included
      integer  :: nn                         !! number of nodes, n_x*n_y
      integer  :: basis                      !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp) :: min_mass = 1.0e-10_wp      !! nodes at or below this mass count as empty
      real(wp), allocatable :: mass(:)       !! nodal mass
      real(wp), allocatable :: mom(:,:)      !! nodal momentum (2, nn)
      real(wp), allocatable :: f(:,:)        !! total nodal force (2, nn), internal plus external
      real(wp), allocatable :: acc(:,:)      !! nodal acceleration (2, nn)
      real(wp), allocatable :: vel(:,:)      !! nodal velocity (2, nn) at the end of the step
   end type grid_2d_t

contains

   pure subroutine create_grid_2d(grid, x_min, h, n_cells, basis, status)
      !! Domain of n_cells(1) by n_cells(2) square cells with its bottom left corner at x_min, and every field zero.
      !! Adds the ghost nodes the basis needs around it.
      type(grid_2d_t), intent(out) :: grid
      real(wp), intent(in) :: x_min(2)    !! bottom left corner of the domain
      real(wp), intent(in) :: h           !! node spacing
      integer,  intent(in) :: n_cells(2)  !! number of cells in x and y, not counting the ones outside the domain
      integer,  intent(in) :: basis       !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: n_ghost   ! ghost nodes outside each side

      if (.not. h > 0.0_wp) then
         problem = input_error("create_grid", "h must be positive")
      else if (any(n_cells < 1)) then
         problem = input_error("create_grid", "n_cells must be at least 1")
      else if (basis /= BASIS_LINEAR .and. basis /= BASIS_QUADRATIC) then
         problem = input_error("create_grid", "basis must be BASIS_LINEAR or BASIS_QUADRATIC")
      end if
      call report(problem, status)
      if (problem%failed()) return

      n_ghost = ghost_layers(basis)

      grid%x_min    = x_min
      grid%x_max    = x_min + n_cells*h
      grid%node_min = n_ghost + 1
      grid%node_max = n_ghost + n_cells + 1
      grid%x_node_1 = x_min - n_ghost*h
      grid%h        = h
      grid%n_x      = n_cells(1) + 1 + 2*n_ghost
      grid%n_y      = n_cells(2) + 1 + 2*n_ghost
      grid%nn       = grid%n_x*grid%n_y
      grid%basis    = basis

      allocate(grid%mass(grid%nn), source = 0.0_wp)
      allocate(grid%mom(2, grid%nn), source = 0.0_wp)
      allocate(grid%f(2, grid%nn), source = 0.0_wp)
      allocate(grid%acc(2, grid%nn), source = 0.0_wp)
      allocate(grid%vel(2, grid%nn), source = 0.0_wp)
   end subroutine create_grid_2d

end module mod_mpm_model_2d
