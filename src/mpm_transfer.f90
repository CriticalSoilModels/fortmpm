! Transfers between the particles and the grid.
module mod_mpm_transfer
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP, N_GHOST
   use mod_mpm_shape, only: shape_functions
   implicit none
   private
   public :: particles_to_grid

contains

   pure subroutine particles_to_grid(xp, mp, vp, x0, h, nn, basis, grid_mass, grid_mom)
      !! Map the particle mass and momentum to the grid (P2G).
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)          !! particle positions
      real(wp), intent(in)  :: mp(:)          !! particle masses
      real(wp), intent(in)  :: vp(:)          !! particle velocities
      real(wp), intent(in)  :: x0             !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes, not counting ghosts
      integer,  intent(in)  :: basis          !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_mass(1-N_GHOST:nn+N_GHOST)  !! nodal mass
      real(wp), intent(out) :: grid_mom(1-N_GHOST:nn+N_GHOST)   !! nodal momentum

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      ! Start from an empty grid every step
      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp

      do p_i = 1, size(mp)
      
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         
         grid_mass(n_id:n_id_right) = grid_mass(n_id:n_id_right) + shp(1:n_shp) * mp(p_i)
         
         grid_mom(n_id:n_id_right) = grid_mom(n_id:n_id_right) + shp(1:n_shp) * mp(p_i) * vp(p_i)

      end do

   end subroutine particles_to_grid

end module mod_mpm_transfer
