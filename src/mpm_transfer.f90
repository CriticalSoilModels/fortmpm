! Transfers between the particles and the grid.
module mod_mpm_transfer
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP
   use mod_mpm_shape, only: shape_functions, combine_shape_functions, node_numbers
   implicit none
   private
   public :: particles_to_grid

   interface particles_to_grid   ! generic: xp(:) picks the 1D version, xp(:,:) the 2D one
      module procedure particles_to_grid_1d, particles_to_grid_2d
   end interface particles_to_grid

contains

   pure subroutine particles_to_grid_1d(xp, mp, vp, x_node_1, h, nn, basis, grid_mass, grid_mom)
      !! Map the particle mass and momentum to the grid (P2G).
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)          !! particle positions
      real(wp), intent(in)  :: mp(:)          !! particle masses
      real(wp), intent(in)  :: vp(:)          !! particle velocities
      real(wp), intent(in)  :: x_node_1       !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes, ghosts included
      integer,  intent(in)  :: basis          !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_mass(nn)  !! nodal mass
      real(wp), intent(out) :: grid_mom(nn)   !! nodal momentum

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      ! Start from an empty grid every step
      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp

      do p_i = 1, size(mp)
      
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         
         grid_mass(n_id:n_id_right) = grid_mass(n_id:n_id_right) + shp(1:n_shp) * mp(p_i)
         
         grid_mom(n_id:n_id_right) = grid_mom(n_id:n_id_right) + shp(1:n_shp) * mp(p_i) * vp(p_i)

      end do

   end subroutine particles_to_grid_1d

   pure subroutine particles_to_grid_2d(xp, mp, vp, x_node_1, h, n_x, n_y, basis, grid_mass, grid_mom)
      !! Map the particle mass and momentum to a 2D grid (P2G).
      !! Assumes every particle is inside the domain: check with is_inside first.
      real(wp), intent(in)  :: xp(:,:)        !! particle positions (2, np)
      real(wp), intent(in)  :: mp(:)          !! particle masses
      real(wp), intent(in)  :: vp(:,:)        !! particle velocities (2, np)
      real(wp), intent(in)  :: x_node_1(2)    !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: n_x            !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y            !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis          !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_mass(n_x*n_y)    !! nodal mass
      real(wp), intent(out) :: grid_mom(2, n_x*n_y)  !! nodal momentum

      ! Local variables
      integer  :: p_i, a, n_shp
      integer  :: n_id_x, n_id_y                                         ! column and row of the first node it feels
      integer  :: node(MAX_SHP**2)                                       ! numbers of the nodes it feels
      real(wp), dimension(MAX_SHP) :: shp_x, dshp_by_dx, shp_y, dshp_by_dy
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)

      ! Start from an empty grid every step
      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp

      ! Not do concurrent: particles share nodes, so two of them would add to the same entry at the same time
      do p_i = 1, size(mp)
         ! The 1D shape functions in each direction, then the 2D ones and the nodes they belong to
         call shape_functions(xp(1, p_i), x_node_1(1), h, n_x, basis, n_shp, n_id_x, shp_x, dshp_by_dx)
         call shape_functions(xp(2, p_i), x_node_1(2), h, n_y, basis, n_shp, n_id_y, shp_y, dshp_by_dy)
         call combine_shape_functions(n_shp, shp_x, dshp_by_dx, shp_y, dshp_by_dy, shp, dshp)
         call node_numbers(n_shp, n_id_x, n_id_y, n_x, node)

         do a = 1, n_shp**2
            grid_mass(node(a))   = grid_mass(node(a))   + shp(a) * mp(p_i)
            grid_mom(:, node(a)) = grid_mom(:, node(a)) + shp(a) * mp(p_i) * vp(:, p_i)
         end do
      end do

   end subroutine particles_to_grid_2d

end module mod_mpm_transfer
