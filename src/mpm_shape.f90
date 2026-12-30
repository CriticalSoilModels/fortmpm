! Shape functions on a uniform 1D grid.
!
! Node j is at x_j = x_node_1 + (j - 1)*h, for j = 1, ..., nn.
! Ghost nodes are ordinary nodes here: a grid with ghosts starts at the outermost one, so x_node_1 is outside the domain.
! Cell i runs from node i to node i + 1, so there are nn - 1 cells.
module mod_mpm_shape
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, MAX_SHP
   use mod_mpm_status, only: stop_program
   implicit none
   private
   public :: linear_shape_functions, quadratic_shape_functions, cubic_shape_functions, shape_functions, &
             combine_shape_functions, node_numbers, is_inside
   public :: shape_functions_2d, ghost_layers

contains

   pure subroutine linear_shape_functions(xp, x_node_1, h, nn, n_id, shp, dshp_by_dx)
      !! Linear shape functions and their gradients at one point.
      !! Assumes the point is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp             !! position of the point
      real(wp), intent(in)  :: x_node_1       !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes
      integer,  intent(out) :: n_id           !! left node of the cell that owns the point
      real(wp), intent(out) :: shp(2)         !! shape functions of nodes n_id and n_id + 1
      real(wp), intent(out) :: dshp_by_dx(2)  !! their gradients with respect to x

      real(wp) :: x_left     ! position of node n_id
      real(wp) :: xp_local   ! distance from node n_id to the point

      ! Find the cell. min puts a point on the last node in the last cell.
      n_id = min(floor((xp - x_node_1)/h) + 1, nn - 1)

      x_left   = x_node_1 + (n_id - 1)*h
      xp_local = xp - x_left

      shp(2) = xp_local/h
      shp(1) = 1.0_wp - shp(2)

      ! Constant within a cell for linear shape functions
      dshp_by_dx = [-1.0_wp, 1.0_wp]/h
   end subroutine linear_shape_functions

   pure subroutine quadratic_shape_functions(xp, x_node_1, h, nn, n_id, shp, dshp_by_dx)
      !! Quadratic B-spline shape functions and their gradients at one point.
      !! Assumes the point is inside the grid. Within half a cell of a wall, one of the three nodes is a ghost.
      real(wp), intent(in)  :: xp             !! position of the point
      real(wp), intent(in)  :: x_node_1       !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes
      integer,  intent(out) :: n_id           !! first (left) of the three nodes the point feels
      real(wp), intent(out) :: shp(3)         !! shape functions of nodes n_id, n_id + 1 and n_id + 2
      real(wp), intent(out) :: dshp_by_dx(3)  !! their gradients with respect to x

      ! Local variables
      real(wp) :: x_middle, r

      ! This is the number of spaces and the node id of the furthest left node that influences the point
      n_id = nint((xp - x_node_1) / h )

      x_middle = x_node_1 + n_id * h ! Location of the middle node

      r = (xp - x_middle) / h ! Scaled distance to middle node

      shp(1) = 0.5_wp * ( 0.5_wp - r )**2
      shp(2) = 0.75_wp - r**2
      shp(3) = 0.5_wp * (0.5_wp + r)**2

      dshp_by_dx(1) = (r - 0.5_wp) / h
      dshp_by_dx(2) = - 2.0_wp * r / h
      dshp_by_dx(3) = (r + 0.5_wp) / h

   end subroutine quadratic_shape_functions

   pure subroutine cubic_shape_functions(xp, x_node_1, h, nn, n_id, shp, dshp_by_dx)
      !! Cubic B-spline shape functions and their gradients at one point (C^2 continuous).
      !! Assumes the point is inside the domain, with one ghost node outside each end.
      real(wp), intent(in)  :: xp             !! position of the point
      real(wp), intent(in)  :: x_node_1       !! position of node 1 (the left ghost)
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes, ghosts included
      integer,  intent(out) :: n_id           !! first (leftmost) of the four nodes the point feels
      real(wp), intent(out) :: shp(4)         !! shape functions of nodes n_id .. n_id + 3
      real(wp), intent(out) :: dshp_by_dx(4)  !! their gradients with respect to x

      integer  :: i_cell
      real(wp) :: s, one_m_s

      ! Cell [i_cell, i_cell + 1] owns the point; clamp on the right wall so n_id + 3 <= nn
      i_cell  = max(2, min(floor((xp - x_node_1)/h) + 1, nn - 2))
      n_id    = i_cell - 1
      s       = (xp - (x_node_1 + real(i_cell - 1, wp)*h)) / h
      one_m_s = 1.0_wp - s

      shp(1) = one_m_s**3 / 6.0_wp
      shp(2) = (3.0_wp*s**3 - 6.0_wp*s**2 + 4.0_wp) / 6.0_wp
      shp(3) = (-3.0_wp*s**3 + 3.0_wp*s**2 + 3.0_wp*s + 1.0_wp) / 6.0_wp
      shp(4) = s**3 / 6.0_wp

      dshp_by_dx(1) = -one_m_s**2 / (2.0_wp*h)
      dshp_by_dx(2) = (3.0_wp*s**2 - 4.0_wp*s) / (2.0_wp*h)
      dshp_by_dx(3) = (-3.0_wp*s**2 + 2.0_wp*s + 1.0_wp) / (2.0_wp*h)
      dshp_by_dx(4) = s**2 / (2.0_wp*h)
   end subroutine cubic_shape_functions

   pure subroutine shape_functions(xp, x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
      !! Shape functions and gradients at one point, for the chosen basis.
      !! Only shp(1:n_shp) and dshp_by_dx(1:n_shp) are used. Entry a belongs to node n_id + a - 1.
      real(wp), intent(in)  :: xp                   !! position of the point
      real(wp), intent(in)  :: x_node_1             !! position of node 1
      real(wp), intent(in)  :: h                    !! node spacing
      integer,  intent(in)  :: nn                   !! number of nodes
      integer,  intent(in)  :: basis                !! BASIS_LINEAR or BASIS_QUADRATIC
      integer,  intent(out) :: n_shp                !! number of nodes the point feels
      integer,  intent(out) :: n_id                 !! first (left) of those nodes
      real(wp), intent(out) :: shp(MAX_SHP)         !! shape functions
      real(wp), intent(out) :: dshp_by_dx(MAX_SHP)  !! their gradients with respect to x

      ! Zero the shape functions and their derivatives so they aren't full of garbage if all the values aren't used
      shp = 0.0_wp
      dshp_by_dx = 0.0_wp

      select case (basis)
      case(BASIS_LINEAR)
         n_shp = 2
         call linear_shape_functions(xp, x_node_1, h, nn, n_id, shp(1:2), dshp_by_dx(1:2))
      case(BASIS_QUADRATIC)
         n_shp = 3
         call quadratic_shape_functions(xp, x_node_1, h, nn, n_id, shp(1:3), dshp_by_dx(1:3))
      case(BASIS_CUBIC)
         n_shp = 4
         call cubic_shape_functions(xp, x_node_1, h, nn, n_id, shp(1:4), dshp_by_dx(1:4))
      case default
         ! create_grid checks the basis, so only a direct call can get here
         call stop_program("shape_functions: basis must be BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC")
      end select

   end subroutine shape_functions

   pure subroutine combine_shape_functions(n, shp_x, dshp_by_dx, shp_y, dshp_by_dy, shp, dshp)
      !! 2D shape functions and gradients at one point, from the 1D ones in x and in y.
      !! Entry a runs over the nodes the point feels: left to right, then row by row from the bottom.
      !! Only entries 1:n**2 are used.
      integer,  intent(in)  :: n                    !! nodes the point feels in each direction (n_shp in 1D)
      real(wp), intent(in)  :: shp_x(MAX_SHP)       !! 1D shape functions in x
      real(wp), intent(in)  :: dshp_by_dx(MAX_SHP)  !! their gradients with respect to x
      real(wp), intent(in)  :: shp_y(MAX_SHP)       !! 1D shape functions in y
      real(wp), intent(in)  :: dshp_by_dy(MAX_SHP)  !! their gradients with respect to y
      real(wp), intent(out) :: shp(MAX_SHP**2)      !! 2D shape functions
      real(wp), intent(out) :: dshp(2, MAX_SHP**2)  !! their gradients: row 1 with respect to x, row 2 to y

      integer :: i, j   ! column and row of the node
      integer :: a      ! number of the node among those the point feels

      shp  = 0.0_wp
      dshp = 0.0_wp

      a = 0
      do j = 1, n
         do i = 1, n
            a = a + 1
            shp(a)     = shp_x(i)  * shp_y(j)
            dshp(1, a) = dshp_by_dx(i) * shp_y(j)
            dshp(2, a) = shp_x(i) * dshp_by_dy(j) 
         end do
      end do
   end subroutine combine_shape_functions

   pure subroutine node_numbers(n, n_id_x, n_id_y, n_row, node)
      !! Numbers of the nodes a point feels on a 2D grid, in the same order as combine_shape_functions: node(a) is the
      !! node that shp(a) and dshp(:, a) belong to. Nodes are numbered from 1, left to right, row by row from the bottom.
      !! Only entries 1:n**2 are used, the rest are 0.
      integer, intent(in)  :: n                 !! nodes the point feels in each direction
      integer, intent(in)  :: n_id_x            !! column of the bottom left one, the first column is 1
      integer, intent(in)  :: n_id_y            !! row of the bottom left one, the first row is 1
      integer, intent(in)  :: n_row             !! nodes in one row of the grid
      integer, intent(out) :: node(MAX_SHP**2)  !! node numbers

      integer :: i, j         ! column and row among the nodes the point feels, both start at 1
      integer :: a            ! number of the node among those the point feels

      node = 0

      a = 0
      do j = 1, n
         do i = 1, n
            a = a + 1
            node(a) = (n_id_y + j - 2) * n_row + n_id_x + (i - 1)
         end do
      end do
   end subroutine node_numbers

   pure subroutine shape_functions_2d(xp, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)
      !! Everything a particle needs from a 2D grid: which nodes it feels, and their shape functions and gradients.
      !! Only entries 1:n_node are used.
      real(wp), intent(in)  :: xp(2)                !! position of the point
      real(wp), intent(in)  :: x_node_1(2)          !! position of node 1
      real(wp), intent(in)  :: h                    !! node spacing
      integer,  intent(in)  :: n_x                  !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y                  !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis                !! BASIS_LINEAR or BASIS_QUADRATIC
      integer,  intent(out) :: n_node               !! number of nodes the point feels
      integer,  intent(out) :: node(MAX_SHP**2)     !! their numbers
      real(wp), intent(out) :: shp(MAX_SHP**2)      !! shape functions
      real(wp), intent(out) :: dshp(2, MAX_SHP**2)  !! their gradients: row 1 with respect to x, row 2 to y

      integer :: n_shp            ! nodes the point feels in each direction
      integer :: n_id_x, n_id_y   ! column and row of the first one
      real(wp), dimension(MAX_SHP) :: shp_x, dshp_by_dx, shp_y, dshp_by_dy

      call shape_functions(xp(1), x_node_1(1), h, n_x, basis, n_shp, n_id_x, shp_x, dshp_by_dx)
      call shape_functions(xp(2), x_node_1(2), h, n_y, basis, n_shp, n_id_y, shp_y, dshp_by_dy)
      call combine_shape_functions(n_shp, shp_x, dshp_by_dx, shp_y, dshp_by_dy, shp, dshp)
      call node_numbers(n_shp, n_id_x, n_id_y, n_x, node)
      n_node = n_shp**2
   end subroutine shape_functions_2d

   pure integer function ghost_layers(basis)
      !! Ghost nodes a grid needs outside each end of the domain: how far the shape functions reach past a wall.
      integer, intent(in) :: basis   !! BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC

      ghost_layers = 0
      if (basis == BASIS_QUADRATIC .or. basis == BASIS_CUBIC) ghost_layers = 1
   end function ghost_layers

   elemental logical function is_inside(xp, x_min, x_max)
      !! True if the point is in the domain, including exactly on either end. False for NaN.
      !! The cells between a wall and its ghost node are outside.
      !! Checks one direction. In 2D and 3D, with arrays of 2 or 3: all(is_inside(x(:, p_i), x_min, x_max)).
      real(wp), intent(in) :: xp      !! position of the point
      real(wp), intent(in) :: x_min   !! left end of the domain
      real(wp), intent(in) :: x_max   !! right end of the domain

      is_inside = xp >= x_min .and. xp <= x_max
   end function is_inside

end module mod_mpm_shape
