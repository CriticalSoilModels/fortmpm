! Forces on the grid.
module mod_mpm_force
   use mod_mpm_kinds, only: wp
   use mod_mpm_shape, only: linear_shape_functions
   implicit none
   private
   public :: internal_force, external_force

   integer, parameter :: n_shp = 2

contains

   pure subroutine internal_force(xp, volp, sigp, x0, h, nn, grid_f_int)
      !! Force on the nodes from the stress in the particles: f_i = -sum_p V_p sig_p dN_i/dx(x_p).
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)           !! particle positions
      real(wp), intent(in)  :: volp(:)         !! current particle volumes
      real(wp), intent(in)  :: sigp(:)         !! particle stresses, tension positive
      real(wp), intent(in)  :: x0              !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: nn              !! number of nodes
      real(wp), intent(out) :: grid_f_int(nn)  !! nodal internal force

      ! Local variables
      integer :: p_i, n_id
      real(wp) :: dshp_by_dx(2), shp(2)
      
      grid_f_int = 0.0_wp

      do p_i = 1, size(xp)
         call linear_shape_functions(xp(p_i), x0, h, nn, n_id, shp, dshp_by_dx)

         grid_f_int(n_id) = grid_f_int(n_id) - volp(p_i) * sigp(p_i) * dshp_by_dx(1)
         grid_f_int(n_id+1) = grid_f_int(n_id+1) - volp(p_i) * sigp(p_i) * dshp_by_dx(2)
      end do
   end subroutine internal_force

   pure subroutine external_force(xp, fp, x0, h, nn, grid_f_ext)
      !! Force on the nodes from the external forces on the particles: f_i = sum_p N_i(x_p) f_p.
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)           !! particle positions
      real(wp), intent(in)  :: fp(:)           !! external force on each particle, positive along +x
      real(wp), intent(in)  :: x0              !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: nn              !! number of nodes
      real(wp), intent(out) :: grid_f_ext(nn)  !! nodal external force

      ! Local variables
      integer :: p_i, n_id
      real(wp) :: dshp_by_dx(2), shp(2)

      grid_f_ext = 0.0_wp

      do p_i = 1, size(xp)
         call linear_shape_functions(xp(p_i), x0, h, nn, n_id, shp, dshp_by_dx)

         grid_f_ext(n_id) = grid_f_ext(n_id) + shp(1) * fp(p_i)
         grid_f_ext(n_id+1) = grid_f_ext(n_id+1) + shp(2) * fp(p_i)
      end do
   end subroutine external_force

end module mod_mpm_force
