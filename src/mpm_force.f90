! Forces on the grid.
module mod_mpm_force
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP
   use mod_mpm_shape, only: shape_functions, shape_functions_2d
   implicit none
   private
   public :: internal_force_1d, internal_force_plane_strain, internal_force_axisymmetric, external_force

   ! Generic: xp(:) picks the 1D version, xp(:,:) the 2D one

   interface external_force
      module procedure external_force_1d, external_force_2d
   end interface external_force

contains

   pure subroutine internal_force_1d(xp, volp, sig, x_node_1, h, nn, basis, grid_f_int)
      !! Force on the nodes from the stress in the particles: f_i = -sum_p V_p sig_p dN_i/dx(x_p).
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)           !! particle positions
      real(wp), intent(in)  :: volp(:)         !! current particle volumes
      real(wp), intent(in)  :: sig(:,:)        !! particle stresses (np, 6), tension positive; 1D uses component 1
      real(wp), intent(in)  :: x_node_1        !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: nn              !! number of nodes, ghosts included
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_int(nn)  !! nodal internal force

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: dshp_by_dx, shp
      
      grid_f_int = 0.0_wp

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx) reduce(+: grid_f_int)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
         
         n_id_right = n_id + n_shp - 1
         grid_f_int(n_id:n_id_right) = grid_f_int(n_id:n_id_right) - volp(p_i) * sig(p_i, 1) * dshp_by_dx(1:n_shp)
      end do
   end subroutine internal_force_1d

   pure subroutine external_force_1d(xp, fp, x_node_1, h, nn, basis, grid_f_ext)
      !! Force on the nodes from the external forces on the particles: f_i = sum_p N_i(x_p) f_p.
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)           !! particle positions
      real(wp), intent(in)  :: fp(:)           !! external force on each particle, positive along +x
      real(wp), intent(in)  :: x_node_1        !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: nn              !! number of nodes, ghosts included
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_ext(nn)  !! nodal external force

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: dshp_by_dx, shp

      grid_f_ext = 0.0_wp

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx) reduce(+: grid_f_ext)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
         
         n_id_right = n_id + n_shp - 1
         grid_f_ext(n_id:n_id_right) = grid_f_ext(n_id:n_id_right) + shp(1:n_shp) * fp(p_i)
      end do
   end subroutine external_force_1d

   pure subroutine internal_force_plane_strain(xp, volp, sig, x_node_1, h, n_x, n_y, basis, grid_f_int)
      !! Force on the nodes from the stress in the particles, in plane strain. Each stress goes with the gradient in the
      !! direction its face points, and gives a force in the direction it pushes:
      !!    f_x = -sum_p V_p (dN/dx sig_11 + dN/dy sig_12)
      !!    f_y = -sum_p V_p (dN/dx sig_12 + dN/dy sig_22)
      !! sig_33 pushes in z only, and nothing changes in z (dN/dz = 0), so it gives no force.
      !! Assumes every particle is inside the domain: check with is_inside first.
      real(wp), intent(in)  :: xp(:,:)         !! particle positions (np, 2)
      real(wp), intent(in)  :: volp(:)         !! current particle volumes, per metre in z
      real(wp), intent(in)  :: sig(:,:)        !! particle stresses (np, 6) in the order 11, 22, 33, 12, 13, 23
      real(wp), intent(in)  :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_int(2, n_x*n_y)  !! nodal internal force

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)

      grid_f_int = 0.0_wp

      do concurrent (p_i = 1:size(volp)) local(a, n_node, node, shp, dshp, x_p) reduce(+: grid_f_int)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         do a = 1, n_node
            grid_f_int(1, node(a)) = grid_f_int(1, node(a)) &
                                     - volp(p_i) * (dshp(1, a) * sig(p_i, 1) + dshp(2, a) * sig(p_i, 4))
            grid_f_int(2, node(a)) = grid_f_int(2, node(a)) &
                                     - volp(p_i) * (dshp(1, a) * sig(p_i, 4) + dshp(2, a) * sig(p_i, 2))
         end do
      end do
   end subroutine internal_force_plane_strain

   pure subroutine internal_force_axisymmetric(xp, volp, sig, x_node_1, h, n_x, n_y, basis, grid_f_int)
      !! Force on the nodes from the stress in the particles, in axisymmetry (r, z, theta).
      !! Direction 1 is radius r > 0, direction 2 is axial z, direction 3 is hoop theta.
      !! Assumes every particle is inside the domain with xp(1, p_i) > 0.
      real(wp), intent(in)  :: xp(:,:)         !! particle positions (np, 2): col 1 = r, col 2 = z
      real(wp), intent(in)  :: volp(:)         !! current particle ring volumes
      real(wp), intent(in)  :: sig(:,:)        !! particle stresses (np, 6) in order rr, zz, tt, rz, rtheta, ztheta
      real(wp), intent(in)  :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: n_x             !! nodes in a row (r), ghosts included
      integer,  intent(in)  :: n_y             !! nodes in a column (z), ghosts included
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_int(2, n_x*n_y)  !! nodal internal force (r, z)

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)

      grid_f_int = 0.0_wp

      do concurrent (p_i = 1:size(volp)) local(a, n_node, node, shp, dshp, x_p) reduce(+: grid_f_int)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         do a = 1, n_node
            grid_f_int(1, node(a)) = grid_f_int(1, node(a)) &
                                     - volp(p_i) * (dshp(1, a) * sig(p_i, 1) + dshp(2, a) * sig(p_i, 4) &
                                                    + shp(a)/xp(p_i, 1) * sig(p_i, 3))
            grid_f_int(2, node(a)) = grid_f_int(2, node(a)) &
                                     - volp(p_i) * (dshp(1, a) * sig(p_i, 4) + dshp(2, a) * sig(p_i, 2))
         end do
      end do

   end subroutine internal_force_axisymmetric

   pure subroutine external_force_2d(xp, fp, x_node_1, h, n_x, n_y, basis, grid_f_ext)
      !! Force on the nodes from the external forces on the particles: f_i = sum_p N_i(x_p) f_p.
      !! Assumes every particle is inside the domain: check with is_inside first.
      real(wp), intent(in)  :: xp(:,:)         !! particle positions (np, 2)
      real(wp), intent(in)  :: fp(:,:)         !! external force on each particle (np, 2), per metre in z
      real(wp), intent(in)  :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)  :: h               !! node spacing
      integer,  intent(in)  :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(out) :: grid_f_ext(2, n_x*n_y)  !! nodal external force

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)

      grid_f_ext = 0.0_wp

      do concurrent (p_i = 1:size(fp, 1)) local(a, n_node, node, shp, dshp, x_p) reduce(+: grid_f_ext)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         do a = 1, n_node
            grid_f_ext(1, node(a)) = grid_f_ext(1, node(a)) + shp(a) * fp(p_i, 1)
            grid_f_ext(2, node(a)) = grid_f_ext(2, node(a)) + shp(a) * fp(p_i, 2)
         end do
      end do
   end subroutine external_force_2d

end module mod_mpm_force
