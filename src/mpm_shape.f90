! Shape functions on a uniform 1D grid.
!
! Node j is at x_j = x0 + (j - 1)*h, for j = 1, ..., nn.
! Cell i runs from node i to node i + 1, so there are nn - 1 cells.
module mod_mpm_shape
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: linear_shape_functions, quadratic_shape_functions, shape_functions, is_inside
   public :: linear, quadratic, max_shp

   ! Values of basis: which shape functions to use
   integer, parameter :: linear = 1     !! 2 nodes per point
   integer, parameter :: quadratic = 2  !! 3 nodes per point

   integer, parameter :: max_shp = 4    !! most nodes per point of any basis (cubic, later)

contains

   pure subroutine linear_shape_functions(xp, x0, h, nn, n_id, shp, dshp_by_dx)
      !! Linear shape functions and their gradients at one point.
      !! Assumes the point is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp             !! position of the point
      real(wp), intent(in)  :: x0             !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes
      integer,  intent(out) :: n_id           !! left node of the cell that owns the point
      real(wp), intent(out) :: shp(2)         !! shape functions of nodes n_id and n_id + 1
      real(wp), intent(out) :: dshp_by_dx(2)  !! their gradients with respect to x

      real(wp) :: x_left     ! position of node n_id
      real(wp) :: xp_local   ! distance from node n_id to the point

      ! Find the cell. min puts a point on the last node in the last cell.
      n_id = min(floor((xp - x0)/h) + 1, nn - 1)

      x_left   = x0 + (n_id - 1)*h
      xp_local = xp - x_left

      shp(2) = xp_local/h
      shp(1) = 1.0_wp - shp(2)

      ! Constant within a cell for linear shape functions
      dshp_by_dx = [-1.0_wp, 1.0_wp]/h
   end subroutine linear_shape_functions

   pure subroutine quadratic_shape_functions(xp, x0, h, nn, n_id, shp, dshp_by_dx)
      !! Quadratic B-spline shape functions and their gradients at one point.
      !! Assumes the nearest node is neither the first nor the last, so all three nodes are on the grid.
      real(wp), intent(in)  :: xp             !! position of the point
      real(wp), intent(in)  :: x0             !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes
      integer,  intent(out) :: n_id           !! first (left) of the three nodes the point feels
      real(wp), intent(out) :: shp(3)         !! shape functions of nodes n_id, n_id + 1 and n_id + 2
      real(wp), intent(out) :: dshp_by_dx(3)  !! their gradients with respect to x

      ! Local variables
      real(wp) :: x_middle, r

      n_id = nint((xp - x0) / h ) ! This is the number of spaces and the node id of the furthest left node that influences the point

      x_middle = x0 + n_id * h ! Location of the middle node

      r = (xp - x_middle) / h ! Scaled distance to middle node

      shp(1) = 0.5_wp * ( 0.5_wp - r )**2
      shp(2) = 0.75_wp - r**2
      shp(3) = 0.5_wp * (0.5_wp + r)**2

      dshp_by_dx(1) = (r - 0.5_wp) / h
      dshp_by_dx(2) = - 2.0_wp * r / h
      dshp_by_dx(3) = (r + 0.5_wp) / h

   end subroutine quadratic_shape_functions

   pure subroutine shape_functions(xp, x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
      !! Shape functions and gradients at one point, for the chosen basis.
      !! Only shp(1:n_shp) and dshp_by_dx(1:n_shp) are used. Entry a belongs to node n_id + a - 1.
      real(wp), intent(in)  :: xp                   !! position of the point
      real(wp), intent(in)  :: x0                   !! position of node 1
      real(wp), intent(in)  :: h                    !! node spacing
      integer,  intent(in)  :: nn                   !! number of nodes
      integer,  intent(in)  :: basis                !! linear or quadratic
      integer,  intent(out) :: n_shp                !! number of nodes the point feels
      integer,  intent(out) :: n_id                 !! first (left) of those nodes
      real(wp), intent(out) :: shp(max_shp)         !! shape functions
      real(wp), intent(out) :: dshp_by_dx(max_shp)  !! their gradients with respect to x

      ! Zero the shape functions and their derivatives so they aren't full of garbage if all the values aren't used
      shp = 0.0_wp
      dshp_by_dx = 0.0_wp

      select case (basis)
      case(linear)
         n_shp = 2
         call linear_shape_functions(xp, x0, h, nn, n_id, shp(1:2), dshp_by_dx(1:2))
      case(quadratic)
         n_shp = 3
         call quadratic_shape_functions(xp, x0, h, nn, n_id, shp(1:3), dshp_by_dx(1:3))

      case default
         error stop "Basis option is not allowed"
      end select

   end subroutine shape_functions

   pure logical function is_inside(xp, x0, h, nn)
      !! True if the point is on the grid, including exactly on the first or last node.
      real(wp), intent(in) :: xp   !! position of the point
      real(wp), intent(in) :: x0   !! position of node 1
      real(wp), intent(in) :: h    !! node spacing
      integer,  intent(in) :: nn   !! number of nodes

      is_inside = .not. (xp < x0 .or. xp > x0 + (nn - 1)*h)
   end function is_inside

end module mod_mpm_shape
