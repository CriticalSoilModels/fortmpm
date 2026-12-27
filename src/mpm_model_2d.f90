! Set-up shared by every 2D model. The 1D counterpart is mpm_model_1d.f90, and the rules are the same.
module mod_mpm_model_2d
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC
   use mod_mpm_status, only: mpm_status_t, input_error, report
   use mod_mpm_shape, only: ghost_layers
   implicit none
   private
   public :: grid_2d_t, create_grid, set_wall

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
      integer,  allocatable :: ghost(:)      !! ghost nodes; empty for linear shape functions
      integer,  allocatable :: wall(:)       !! wall(k) is the node at the edge of the domain next to ghost(k)
      integer,  allocatable :: mirror(:)     !! mirror(k) is as far inside that edge as ghost(k) is outside
      integer,  allocatable :: normal(:)     !! direction from ghost(k) to wall(k): 1 is x, 2 is y
      logical,  allocatable :: is_fixed(:,:) !! (2, nn), true where the node cannot move in x or y: see set_wall
      real(wp) :: min_mass = 1.0e-10_wp      !! nodes at or below this mass count as empty
      real(wp), allocatable :: mass(:)       !! nodal mass
      real(wp), allocatable :: mom(:,:)      !! nodal momentum (2, nn)
      real(wp), allocatable :: f(:,:)        !! total nodal force (2, nn), internal plus external
      real(wp), allocatable :: acc(:,:)      !! nodal acceleration (2, nn)
      real(wp), allocatable :: vel(:,:)      !! nodal velocity (2, nn) at the end of the step
   end type grid_2d_t

contains

   pure subroutine create_grid_2d(grid, x_min, h, n_cells, basis, status)
      !! Domain of n_cells(1) by n_cells(2) square cells with its bottom left corner at x_min, every side open and every
      !! field zero.      !! Adds the ghost nodes the basis needs around it.
      type(grid_2d_t), intent(out) :: grid
      real(wp), intent(in) :: x_min(2)    !! bottom left corner of the domain
      real(wp), intent(in) :: h           !! node spacing
      integer,  intent(in) :: n_cells(2)  !! number of cells in x and y, not counting the ones outside the domain
      integer,  intent(in) :: basis       !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: n_ghost   ! ghost nodes outside each side
      integer :: n_pairs   ! length of the ghost, wall and mirror lists
      integer :: i, j, g, k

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

      ! Beside the left and right edges first, then below and above: see fold_ghosts
      n_pairs = 2*n_ghost*(grid%n_x + grid%n_y)
      allocate(grid%ghost(n_pairs), grid%wall(n_pairs), grid%mirror(n_pairs), grid%normal(n_pairs))
      k = 0
      do g = 1, n_ghost
         do j = 1, grid%n_y
            call add_pair(grid, k, 1, [grid%node_min(1) - g, j], [grid%node_min(1), j], [grid%node_min(1) + g, j])
            call add_pair(grid, k, 1, [grid%node_max(1) + g, j], [grid%node_max(1), j], [grid%node_max(1) - g, j])
         end do
      end do
      do g = 1, n_ghost
         do i = 1, grid%n_x
            call add_pair(grid, k, 2, [i, grid%node_min(2) - g], [i, grid%node_min(2)], [i, grid%node_min(2) + g])
            call add_pair(grid, k, 2, [i, grid%node_max(2) + g], [i, grid%node_max(2)], [i, grid%node_max(2) - g])
         end do
      end do

      allocate(grid%is_fixed(2, grid%nn), source = .false.)
      allocate(grid%mass(grid%nn), source = 0.0_wp)
      allocate(grid%mom(2, grid%nn), source = 0.0_wp)
      allocate(grid%f(2, grid%nn), source = 0.0_wp)
      allocate(grid%acc(2, grid%nn), source = 0.0_wp)
      allocate(grid%vel(2, grid%nn), source = 0.0_wp)
   end subroutine create_grid_2d

   pure subroutine add_pair(grid, k, normal, ghost, wall, mirror)
      !! Next entry of the ghost, wall and mirror lists.
      type(grid_2d_t), intent(inout) :: grid
      integer, intent(inout) :: k                              !! number of entries so far
      integer, intent(in)    :: normal                         !! direction from the ghost to the wall
      integer, intent(in)    :: ghost(2), wall(2), mirror(2)   !! column and row of each node

      k = k + 1
      grid%normal(k) = normal
      grid%ghost(k)  = (ghost(2) - 1)*grid%n_x + ghost(1)
      grid%wall(k)   = (wall(2) - 1)*grid%n_x + wall(1)
      grid%mirror(k) = (mirror(2) - 1)*grid%n_x + mirror(1)
   end subroutine add_pair

   pure subroutine set_wall(grid, side, kind, status)
      !! Puts a wall along a whole side of the domain. A side without one is open: nothing holds the soil there.
      !!    "fixed"   nothing moves at the wall, as if the soil were glued to it
      !!    "roller"  nothing moves through the wall, but the soil slides along it without friction
      type(grid_2d_t), intent(inout) :: grid
      character(*),    intent(in)    :: side   !! "left", "right", "bottom" or "top"
      character(*),    intent(in)    :: kind   !! "fixed" or "roller"
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: normal, line   ! direction through the wall, and its column or row
      integer :: k, n_i

      normal = 1
      line   = 0
      select case (side)
      case ("left")
         line = grid%node_min(1)
      case ("right")
         line = grid%node_max(1)
      case ("bottom")
         normal = 2
         line   = grid%node_min(2)
      case ("top")
         normal = 2
         line   = grid%node_max(2)
      case default
         problem = input_error("set_wall", "side must be left, right, bottom or top")
      end select
      if (kind /= "fixed" .and. kind /= "roller") problem = input_error("set_wall", "kind must be fixed or roller")
      call report(problem, status)
      if (problem%failed()) return

      ! The whole line of nodes, ghosts at its ends included: the corners need them
      do k = 1, merge(grid%n_y, grid%n_x, normal == 1)
         if (normal == 1) then
            n_i = (k - 1)*grid%n_x + line
         else
            n_i = (line - 1)*grid%n_x + k
         end if
         grid%is_fixed(normal, n_i) = .true.
         if (kind == "fixed") grid%is_fixed(:, n_i) = .true.
      end do
   end subroutine set_wall

end module mod_mpm_model_2d
