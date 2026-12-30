! Strain increments, total strain, particle volume update, and in-plane spin from the grid velocity.
!
! The per-particle helpers (particle_strain_plane_strain, particle_strain_axisymmetric) are shared
! with mod_mpm_bbar so that the velocity-gradient and spin formulas live in one place.
module mod_mpm_strain
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP
   use mod_mpm_shape, only: shape_functions, shape_functions_2d
   implicit none
   private
   public :: update_strain_1d, update_strain_plane_strain, update_strain_axisymmetric
   public :: particle_strain_plane_strain, particle_strain_axisymmetric

contains

   pure subroutine update_strain_1d(xp, x_node_1, h, nn, basis, grid_vel, dt, deps, eps, volp)
      !! Strain increment from the grid velocity, deps = dt sum_i dN_i/dx v_i.
      !! In 1D only component 1 is not zero: nothing strains sideways.
      !! Also adds it to the total strain, and updates the volume, vol = vol (1 + deps_11).
      !! Call before move_particles: the gradients must be at the start-of-step positions.
      real(wp), intent(in)    :: xp(:)        !! particle positions at the start of the step
      real(wp), intent(in)    :: x_node_1     !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, ghosts included
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(nn) !! nodal velocity
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(out)   :: deps(:,:)    !! particle strain increments (np, 6), tension positive
      real(wp), intent(inout) :: eps(:,:)     !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)      !! particle volumes

      ! Local variables
      integer  :: n_id, p_i, n_id_right, n_shp
      real(wp) :: deps_11
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx, deps_11)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         deps_11 = dt * sum(dshp_by_dx(1:n_shp) * grid_vel(n_id:n_id_right))

         deps(p_i, 1) = deps_11
         deps(p_i, 2) = 0.0_wp; deps(p_i, 3) = 0.0_wp
         deps(p_i, 4) = 0.0_wp; deps(p_i, 5) = 0.0_wp; deps(p_i, 6) = 0.0_wp

         eps(p_i, 1) = eps(p_i, 1) + deps_11

         volp(p_i) = volp(p_i) * (1.0_wp + deps_11)
      end do
   end subroutine update_strain_1d

   ! ---- 2D per-particle kernels ----------------------------------------------------------------

   pure subroutine particle_strain_plane_strain(x_p, x_node_1, h, n_x, n_y, basis, grid_vel, dt, &
                                                deps_11, deps_22, deps_12, domega_p)
      !! Velocity-gradient strain increment and in-plane spin at a single plane-strain particle.
      real(wp), intent(in)  :: x_p(2)                !! particle position (x, y)
      real(wp), intent(in)  :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)  :: h                     !! node spacing
      integer,  intent(in)  :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)  :: grid_vel(2, n_x*n_y)  !! nodal velocity
      real(wp), intent(in)  :: dt                    !! time step
      real(wp), intent(out) :: deps_11, deps_22, deps_12, domega_p

      integer  :: a, n_node
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)

      call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

      deps_11 = 0.0_wp; deps_22 = 0.0_wp; deps_12 = 0.0_wp; domega_p = 0.0_wp
      do a = 1, n_node
         deps_11  = deps_11  + dt * dshp(1, a) * grid_vel(1, node(a))
         deps_22  = deps_22  + dt * dshp(2, a) * grid_vel(2, node(a))
         deps_12  = deps_12  + dt * (dshp(2, a) * grid_vel(1, node(a)) + dshp(1, a) * grid_vel(2, node(a)))
         domega_p = domega_p + 0.5_wp * dt * (dshp(1, a) * grid_vel(2, node(a)) - dshp(2, a) * grid_vel(1, node(a)))
      end do
   end subroutine particle_strain_plane_strain

   pure subroutine particle_strain_axisymmetric(x_p, x_node_1, h, n_x, n_y, basis, grid_vel, dt, &
                                                deps_11, deps_22, deps_33, deps_12, domega_p)
      !! Velocity-gradient strain increment (including hoop strain) and in-plane spin at a single axisymmetric particle.
      real(wp), intent(in)  :: x_p(2)                !! particle position (r > 0, z)
      real(wp), intent(in)  :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)  :: h                     !! node spacing
      integer,  intent(in)  :: n_x                   !! nodes in a row (r), ghosts included
      integer,  intent(in)  :: n_y                   !! nodes in a column (z), ghosts included
      integer,  intent(in)  :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)  :: grid_vel(2, n_x*n_y)  !! nodal velocity (r, z)
      real(wp), intent(in)  :: dt                    !! time step
      real(wp), intent(out) :: deps_11, deps_22, deps_33, deps_12, domega_p

      integer  :: a, n_node
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)

      call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

      deps_11 = 0.0_wp; deps_22 = 0.0_wp; deps_33 = 0.0_wp; deps_12 = 0.0_wp; domega_p = 0.0_wp
      do a = 1, n_node
         deps_11  = deps_11  + dt * dshp(1, a) * grid_vel(1, node(a))
         deps_22  = deps_22  + dt * dshp(2, a) * grid_vel(2, node(a))
         deps_33  = deps_33  + dt * (shp(a) / x_p(1)) * grid_vel(1, node(a))
         deps_12  = deps_12  + dt * (dshp(2, a) * grid_vel(1, node(a)) + dshp(1, a) * grid_vel(2, node(a)))
         domega_p = domega_p + 0.5_wp * dt * (dshp(1, a) * grid_vel(2, node(a)) - dshp(2, a) * grid_vel(1, node(a)))
      end do
   end subroutine particle_strain_axisymmetric

   ! ---- 2D particle loops ----------------------------------------------------------------------

   pure subroutine update_strain_plane_strain(xp, x_node_1, h, n_x, n_y, basis, grid_vel, dt, deps, eps, volp, domega)
      !! Strain increment from the grid velocity, in plane strain:
      !!    deps_11 = dt sum_i dN_i/dx v_x,   deps_22 = dt sum_i dN_i/dy v_y,   deps_12 = dt sum_i (dN_i/dy v_x + dN_i/dx v_y)
      !! The shear is the engineering one, twice the tensor's. The soil models expect that, and then the sum of
      !! sig*deps over the six components is the work. Components 33, 13 and 23 are zero.
      !! Also adds it to the total strain, and updates the volume, vol = vol (1 + deps_11 + deps_22).
      !! The angle the particle turns uses the same gradients as the shear, with a minus: domega = dt (dv_y/dx - dv_x/dy)/2.
      !! The total strain is a plain sum that is not turned, so it means little after large rotations.
      !! Call before move_particles: the gradients must be at the start-of-step positions.
      real(wp), intent(in)    :: xp(:,:)               !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(out)   :: deps(:,:)             !! particle strain increments (np, 6) in order 11, 22, 33, 12, 13, 23
      real(wp), intent(inout) :: eps(:,:)              !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)               !! particle volumes, per metre in z
      real(wp), intent(out)   :: domega(:)             !! angle each particle turns, radians, positive anticlockwise

      integer  :: p_i
      real(wp) :: deps_11, deps_22, deps_12, domega_p, x_p(2)

      do concurrent (p_i = 1:size(volp)) local(deps_11, deps_22, deps_12, domega_p, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call particle_strain_plane_strain(x_p, x_node_1, h, n_x, n_y, basis, grid_vel, dt, &
                                           deps_11, deps_22, deps_12, domega_p)

         deps(p_i, 1) = deps_11; deps(p_i, 2) = deps_22; deps(p_i, 3) = 0.0_wp
         deps(p_i, 4) = deps_12; deps(p_i, 5) = 0.0_wp;  deps(p_i, 6) = 0.0_wp
         domega(p_i)  = domega_p

         eps(p_i, 1) = eps(p_i, 1) + deps_11
         eps(p_i, 2) = eps(p_i, 2) + deps_22
         eps(p_i, 4) = eps(p_i, 4) + deps_12

         volp(p_i) = volp(p_i) * (1.0_wp + deps_11 + deps_22)
      end do
   end subroutine update_strain_plane_strain

   pure subroutine update_strain_axisymmetric(xp, x_node_1, h, n_x, n_y, basis, grid_vel, dt, deps, eps, volp, domega)
      !! Strain increment, total strain, ring volume update, and in-plane spin from the grid velocity in axisymmetry.
      !! Call before move_particles: the gradients and r_p are at the start-of-step positions.
      real(wp), intent(in)    :: xp(:,:)               !! particle positions (np, 2): col 1 = r > 0, col 2 = z
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row (r), ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column (z), ghosts included
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity (r, z)
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(out)   :: deps(:,:)             !! particle strain increments (np, 6) in order rr, zz, tt, rz, rtheta, ztheta
      real(wp), intent(inout) :: eps(:,:)              !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)               !! particle ring volumes
      real(wp), intent(out)   :: domega(:)             !! angle each particle turns in the r-z plane, radians

      integer  :: p_i
      real(wp) :: deps_11, deps_22, deps_33, deps_12, domega_p, x_p(2)

      do concurrent (p_i = 1:size(volp)) local(deps_11, deps_22, deps_33, deps_12, domega_p, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call particle_strain_axisymmetric(x_p, x_node_1, h, n_x, n_y, basis, grid_vel, dt, &
                                           deps_11, deps_22, deps_33, deps_12, domega_p)

         deps(p_i, 1) = deps_11; deps(p_i, 2) = deps_22; deps(p_i, 3) = deps_33
         deps(p_i, 4) = deps_12; deps(p_i, 5) = 0.0_wp;  deps(p_i, 6) = 0.0_wp
         domega(p_i)  = domega_p

         eps(p_i, 1) = eps(p_i, 1) + deps_11
         eps(p_i, 2) = eps(p_i, 2) + deps_22
         eps(p_i, 3) = eps(p_i, 3) + deps_33
         eps(p_i, 4) = eps(p_i, 4) + deps_12

         volp(p_i) = volp(p_i) * (1.0_wp + deps_11 + deps_22 + deps_33)
      end do
   end subroutine update_strain_axisymmetric

end module mod_mpm_strain
