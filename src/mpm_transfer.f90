! Transfers between the particles and the grid.
module mod_mpm_transfer
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP
   use mod_mpm_shape, only: shape_functions, shape_functions_2d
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

      ! Particles share nodes. reduce gives each thread its own grid, and adds them up at the end
      do concurrent (p_i = 1:size(mp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx) &
         reduce(+: grid_mass, grid_mom)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         
         grid_mass(n_id:n_id_right) = grid_mass(n_id:n_id_right) + shp(1:n_shp) * mp(p_i)
         
         grid_mom(n_id:n_id_right) = grid_mom(n_id:n_id_right) + shp(1:n_shp) * mp(p_i) * vp(p_i)

      end do

   end subroutine particles_to_grid_1d

   pure subroutine particles_to_grid_2d(xp, mp, vp, x_node_1, h, n_x, n_y, basis, grid_mass, grid_mom)
      !! Map the particle mass and momentum to a 2D grid (P2G).
      !! Assumes every particle is inside the domain: check with is_inside first.
      real(wp), intent(in)  :: xp(:,:)        !! particle positions (np, 2)
      real(wp), intent(in)  :: mp(:)          !! particle masses
      real(wp), intent(in)  :: vp(:,:)        !! particle velocities (np, 2)
      real(wp), intent(in)  :: x_node_1(2)    !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: n_x            !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y            !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis          !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(out) :: grid_mass(n_x*n_y)    !! nodal mass
      real(wp), intent(out) :: grid_mom(2, n_x*n_y)  !! nodal momentum

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes it feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)

      ! Start from an empty grid every step
      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp

      ! Particles share nodes. reduce gives each thread its own grid, and adds them up at the end
      do concurrent (p_i = 1:size(mp)) local(a, n_node, node, shp, dshp, x_p) reduce(+: grid_mass, grid_mom)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         do a = 1, n_node
            grid_mass(node(a))   = grid_mass(node(a))   + shp(a) * mp(p_i)
            grid_mom(1, node(a)) = grid_mom(1, node(a)) + shp(a) * mp(p_i) * vp(p_i, 1)
            grid_mom(2, node(a)) = grid_mom(2, node(a)) + shp(a) * mp(p_i) * vp(p_i, 2)
         end do
      end do

   end subroutine particles_to_grid_2d

end module mod_mpm_transfer
