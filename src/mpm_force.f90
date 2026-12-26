! Forces on the grid.
module mod_mpm_force
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP, N_GHOST
   use mod_mpm_shape, only: shape_functions
   implicit none
   private
   public :: internal_force, external_force

contains

   pure subroutine internal_force(xp, volp, sig, x0, h, nn, basis, grid_f_int)
      !! Force on the nodes from the stress in the particles: f_i = -sum_p V_p sig_p dN_i/dx(x_p).
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)           !! particle positions
      real(wp), intent(in)  :: volp(:)         !! current particle volumes
      real(wp), intent(in)  :: sig(:,:)        !! particle stresses (6, np), tension positive; 1D uses component 1
      real(wp), intent(in)  :: x0              !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: nn              !! number of nodes, not counting ghosts
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_int(1-N_GHOST:nn+N_GHOST)  !! nodal internal force

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: dshp_by_dx, shp
      
      grid_f_int = 0.0_wp

      do p_i = 1, size(xp)
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
         
         n_id_right = n_id + n_shp - 1
         grid_f_int(n_id:n_id_right) = grid_f_int(n_id:n_id_right) - volp(p_i) * sig(1, p_i) * dshp_by_dx(1:n_shp)
      end do
   end subroutine internal_force

   pure subroutine external_force(xp, fp, x0, h, nn, basis, grid_f_ext)
      !! Force on the nodes from the external forces on the particles: f_i = sum_p N_i(x_p) f_p.
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)           !! particle positions
      real(wp), intent(in)  :: fp(:)           !! external force on each particle, positive along +x
      real(wp), intent(in)  :: x0              !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: nn              !! number of nodes, not counting ghosts
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_ext(1-N_GHOST:nn+N_GHOST)  !! nodal external force

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: dshp_by_dx, shp

      grid_f_ext = 0.0_wp

      do p_i = 1, size(xp)
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
         
         n_id_right = n_id + n_shp - 1
         grid_f_ext(n_id:n_id_right) = grid_f_ext(n_id:n_id_right) + shp(1:n_shp) * fp(p_i)
      end do
   end subroutine external_force

end module mod_mpm_force
