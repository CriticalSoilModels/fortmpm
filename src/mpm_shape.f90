! Shape functions on a uniform 1D grid.
!
! Node j is at x_j = x0 + (j - 1)*h, for j = 1, ..., nn.
! Cell i runs from node i to node i + 1, so there are nn - 1 cells.
module mod_mpm_shape
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: linear_shape_functions, is_inside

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

   pure logical function is_inside(xp, x0, h, nn)
      !! True if the point is on the grid, including exactly on the first or last node.
      real(wp), intent(in) :: xp   !! position of the point
      real(wp), intent(in) :: x0   !! position of node 1
      real(wp), intent(in) :: h    !! node spacing
      integer,  intent(in) :: nn   !! number of nodes

      is_inside = .not. (xp < x0 .or. xp > x0 + (nn - 1)*h)
   end function is_inside

end module mod_mpm_shape
