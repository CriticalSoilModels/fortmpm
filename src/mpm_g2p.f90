! Grid to particles (G2P): new particle velocities from the updated grid.
!
! PIC takes the new grid velocity directly: stable, but it smooths the motion and loses energy.
! FLIP adds the grid's change in velocity to the particle's own: keeps energy, but can be noisy.
! The blend mixes the two: flip_fraction = 0 is pure PIC, 1 is pure FLIP.
module mod_mpm_g2p
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP
   use mod_mpm_shape, only: shape_functions, shape_functions_2d
   implicit none
   private
   public :: pic_velocity, flip_velocity, update_particle_velocity
   public :: update_strain_1d, update_strain_plane_strain, update_strain_axisymmetric, move_particles

   ! Generic: grid_vel(:) picks the 1D version, grid_vel(:,:) the 2D one. The same for the others.

   interface pic_velocity
      module procedure pic_velocity_1d, pic_velocity_2d
   end interface pic_velocity

   interface flip_velocity
      module procedure flip_velocity_1d, flip_velocity_2d
   end interface flip_velocity

   interface update_particle_velocity
      module procedure update_particle_velocity_1d, update_particle_velocity_2d
   end interface update_particle_velocity

   interface move_particles
      module procedure move_particles_1d, move_particles_2d
   end interface move_particles

contains

   pure subroutine pic_velocity_1d(xp, x_node_1, h, nn, basis, grid_vel, vp)
      !! PIC: the particle velocity is the new grid velocity at the particle, v_p = sum_i N_i v_i.
      real(wp), intent(in)  :: xp(:)        !! particle positions
      real(wp), intent(in)  :: x_node_1     !! position of node 1
      real(wp), intent(in)  :: h            !! node spacing
      integer,  intent(in)  :: nn           !! number of nodes, ghosts included
      integer,  intent(in)  :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)  :: grid_vel(nn)  !! nodal velocity at the end of the step
      real(wp), intent(out) :: vp(:)        !! particle velocities

      ! Local variables
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx
      integer :: n_id, p_i, n_id_right, n_shp
      ! v_p = sum_i N_i v_i.

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
         
         n_id_right = n_id + n_shp - 1

         vp(p_i) = sum( shp(1:n_shp) * grid_vel(n_id:n_id_right) )
      end do


   end subroutine pic_velocity_1d

   pure subroutine flip_velocity_1d(xp, x_node_1, h, nn, basis, grid_acc, dt, vp)
      !! FLIP: the particle keeps its velocity and adds the grid's change, v_p = v_p + dt sum_i N_i a_i.
      real(wp), intent(in)    :: xp(:)        !! particle positions
      real(wp), intent(in)    :: x_node_1     !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, ghosts included
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_acc(nn)  !! nodal acceleration
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(inout) :: vp(:)        !! particle velocities: old on entry, new on exit

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1

         vp(p_i) = vp(p_i) + dt * sum( shp(1:n_shp) * grid_acc(n_id:n_id_right) )
      end do

   end subroutine flip_velocity_1d

   pure subroutine update_particle_velocity_1d(xp, x_node_1, h, nn, basis, grid_vel, grid_acc, dt, flip_fraction, vp)
      !! Blend of the two: v_p = (1 - flip_fraction) v_PIC + flip_fraction v_FLIP.
      !! Call pic_velocity and flip_velocity, each on its own copy of the velocities.
      real(wp), intent(in)    :: xp(:)          !! particle positions
      real(wp), intent(in)    :: x_node_1       !! position of node 1
      real(wp), intent(in)    :: h              !! node spacing
      integer,  intent(in)    :: nn             !! number of nodes, ghosts included
      integer,  intent(in)    :: basis          !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(nn)    !! nodal velocity at the end of the step
      real(wp), intent(in)    :: grid_acc(nn)    !! nodal acceleration
      real(wp), intent(in)    :: dt             !! time step
      real(wp), intent(in)    :: flip_fraction  !! 0 = pure PIC, 1 = pure FLIP; 0.99 is common
      real(wp), intent(inout) :: vp(:)          !! particle velocities: old on entry, new on exit

      ! Local variables
      real(wp), allocatable :: vp_pic(:), vp_flip(:)

      allocate(vp_pic(size(xp)), source = 0.0_wp)
      allocate(vp_flip(size(xp)), source = vp)

      call pic_velocity_1d(xp, x_node_1, h, nn, basis, grid_vel, vp_pic)

      call flip_velocity_1d(xp, x_node_1, h, nn, basis, grid_acc, dt, vp_flip)

      vp = (1.0_wp - flip_fraction) * vp_pic + flip_fraction * vp_flip

   end subroutine update_particle_velocity_1d

   pure subroutine update_strain_1d(xp, x_node_1, h, nn, basis, grid_vel, dt, deps, eps, volp)
      !! Strain increment from the grid velocity, deps = dt sum_i dN_i/dx v_i.
      !! In 1D only component 1 is not zero: nothing strains sideways.
      !! Also adds it to the total strain, and updates the volume, vol = vol (1 + deps_11).
      !! Call before move_particles: the gradients must be at the start-of-step positions.
      real(wp), intent(in)    :: xp(:)        !! particle positions at the start of the step
      real(wp), intent(in)    :: x_node_1     !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, ghosts included
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(nn)  !! nodal velocity
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(out)   :: deps(:,:)    !! particle strain increments (np, 6), tension positive
      real(wp), intent(inout) :: eps(:,:)     !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)      !! particle volumes

      ! Local variables
      integer  :: n_id, p_i, n_id_right, n_shp
      real(wp) :: de1
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx, de1)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         de1 = dt * sum( dshp_by_dx(1:n_shp) * grid_vel(n_id:n_id_right) )

         deps(p_i, 1) = de1
         deps(p_i, 2) = 0.0_wp; deps(p_i, 3) = 0.0_wp
         deps(p_i, 4) = 0.0_wp; deps(p_i, 5) = 0.0_wp; deps(p_i, 6) = 0.0_wp

         eps(p_i, 1) = eps(p_i, 1) + de1

         volp(p_i) = volp(p_i) * ( 1.0_wp + de1 )
      end do

   end subroutine update_strain_1d

   pure subroutine move_particles_1d(x_node_1, h, nn, basis, grid_vel, dt, xp)
      !! Moves each particle with the grid velocity at its position, x = x + dt sum_i N_i v_i.
      real(wp), intent(in)    :: x_node_1     !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, ghosts included
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(nn)  !! nodal velocity at the end of the step
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(inout) :: xp(:)        !! particle positions

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1

         xp(p_i) = xp(p_i) + dt * sum( shp(1:n_shp) * grid_vel(n_id:n_id_right) )
      end do
   end subroutine move_particles_1d

   ! ---- 2D -------------------------------------------------------------------------------------

   pure subroutine pic_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_vel, vp)
      !! PIC: the particle velocity is the new grid velocity at the particle, v_p = sum_i N_i v_i.
      real(wp), intent(in)    :: xp(:,:)         !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)    :: h               !! node spacing
      integer,  intent(in)    :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis           !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(out)   :: vp(:,:)         !! particle velocities (np, 2)

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), vx, vy, x_p(2)

      do concurrent (p_i = 1:size(xp, 1)) local(a, n_node, node, shp, dshp, vx, vy, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         vx = 0.0_wp
         vy = 0.0_wp
         do a = 1, n_node
            vx = vx + shp(a) * grid_vel(1, node(a))
            vy = vy + shp(a) * grid_vel(2, node(a))
         end do
         vp(p_i, 1) = vx
         vp(p_i, 2) = vy
      end do
   end subroutine pic_velocity_2d

   pure subroutine flip_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_acc, dt, vp)
      !! FLIP: the particle keeps its velocity and adds the grid's change, v_p = v_p + dt sum_i N_i a_i.
      real(wp), intent(in)    :: xp(:,:)         !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)    :: h               !! node spacing
      integer,  intent(in)    :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis           !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_acc(2, n_x*n_y)  !! nodal acceleration
      real(wp), intent(in)    :: dt              !! time step
      real(wp), intent(inout) :: vp(:,:)         !! particle velocities (np, 2): old on entry, new on exit

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), dvx, dvy, x_p(2)

      do concurrent (p_i = 1:size(xp, 1)) local(a, n_node, node, shp, dshp, dvx, dvy, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         dvx = 0.0_wp
         dvy = 0.0_wp
         do a = 1, n_node
            dvx = dvx + dt * shp(a) * grid_acc(1, node(a))
            dvy = dvy + dt * shp(a) * grid_acc(2, node(a))
         end do
         vp(p_i, 1) = vp(p_i, 1) + dvx
         vp(p_i, 2) = vp(p_i, 2) + dvy
      end do
   end subroutine flip_velocity_2d

   pure subroutine update_particle_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_vel, grid_acc, dt, flip_fraction, vp)
      !! Blend of the two: v_p = (1 - flip_fraction) v_PIC + flip_fraction v_FLIP.
      real(wp), intent(in)    :: xp(:,:)         !! particle positions (2, np)
      real(wp), intent(in)    :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)    :: h               !! node spacing
      integer,  intent(in)    :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(in)    :: grid_acc(2, n_x*n_y)  !! nodal acceleration
      real(wp), intent(in)    :: dt              !! time step
      real(wp), intent(in)    :: flip_fraction   !! 0 = pure PIC, 1 = pure FLIP; 0.99 is common
      real(wp), intent(inout) :: vp(:,:)         !! particle velocities (2, np): old on entry, new on exit

      real(wp), allocatable :: vp_pic(:,:), vp_flip(:,:)

      allocate(vp_pic(size(xp, 1), 2), source = 0.0_wp)
      allocate(vp_flip(size(xp, 1), 2), source = vp)

      call pic_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_vel, vp_pic)
      call flip_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_acc, dt, vp_flip)

      vp = (1.0_wp - flip_fraction) * vp_pic + flip_fraction * vp_flip
   end subroutine update_particle_velocity_2d

   pure subroutine update_strain_plane_strain(xp, x_node_1, h, n_x, n_y, basis, grid_vel, dt, deps, eps, volp, domega)
      !! Strain increment from the grid velocity, in plane strain:
      !!    deps_11 = dt sum_i dN_i/dx v_x,   deps_22 = dt sum_i dN_i/dy v_y,   deps_12 = dt sum_i (dN_i/dy v_x + dN_i/dx v_y)
      !! The shear is the engineering one, twice the tensor's. The soil models expect that, and then the sum of
      !! sig*deps over the six components is the work. Components 33, 13 and 23 are zero.
      !! Also adds it to the total strain, and updates the volume, vol = vol (1 + deps_11 + deps_22).
      !! The angle the particle turns uses the same gradients as the shear, with a minus: domega = dt (dv_y/dx - dv_x/dy)/2.
      !! The total strain is a plain sum that is not turned, so it means little after large rotations.
      !! Call before move_particles: the gradients must be at the start-of-step positions.
      real(wp), intent(in)    :: xp(:,:)         !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)    :: h               !! node spacing
      integer,  intent(in)    :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis           !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity
      real(wp), intent(in)    :: dt              !! time step
      real(wp), intent(out)   :: deps(:,:)       !! particle strain increments (np, 6) in the order 11, 22, 33, 12, 13, 23
      real(wp), intent(inout) :: eps(:,:)        !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)         !! particle volumes, per metre in z
      real(wp), intent(out)   :: domega(:)       !! angle each particle turns, radians, positive anticlockwise

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), de1, de2, de4, dw, x_p(2)

      do concurrent (p_i = 1:size(volp)) local(a, n_node, node, shp, dshp, de1, de2, de4, dw, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         de1 = 0.0_wp; de2 = 0.0_wp; de4 = 0.0_wp; dw = 0.0_wp
         do a = 1, n_node
            de1 = de1 + dt * dshp(1, a) * grid_vel(1, node(a))
            de2 = de2 + dt * dshp(2, a) * grid_vel(2, node(a))
            de4 = de4 + dt * (dshp(2, a) * grid_vel(1, node(a)) + dshp(1, a) * grid_vel(2, node(a)))
            dw  = dw  + 0.5_wp * dt * (dshp(1, a) * grid_vel(2, node(a)) - dshp(2, a) * grid_vel(1, node(a)))
         end do

         deps(p_i, 1) = de1; deps(p_i, 2) = de2; deps(p_i, 3) = 0.0_wp
         deps(p_i, 4) = de4; deps(p_i, 5) = 0.0_wp; deps(p_i, 6) = 0.0_wp
         domega(p_i)  = dw

         eps(p_i, 1) = eps(p_i, 1) + de1
         eps(p_i, 2) = eps(p_i, 2) + de2
         eps(p_i, 4) = eps(p_i, 4) + de4

         volp(p_i) = volp(p_i) * (1.0_wp + de1 + de2)
      end do
   end subroutine update_strain_plane_strain

   pure subroutine update_strain_axisymmetric(xp, x_node_1, h, n_x, n_y, basis, grid_vel, dt, deps, eps, volp, domega)
      !! Strain increment, total strain, ring volume update, and in-plane spin from the grid velocity in axisymmetry.
      !! Call before move_particles: the gradients and r_p are at the start-of-step positions.
      real(wp), intent(in)    :: xp(:,:)         !! particle positions (np, 2): col 1 = r > 0, col 2 = z
      real(wp), intent(in)    :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)    :: h               !! node spacing
      integer,  intent(in)    :: n_x             !! nodes in a row (r), ghosts included
      integer,  intent(in)    :: n_y             !! nodes in a column (z), ghosts included
      integer,  intent(in)    :: basis           !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity (r, z)
      real(wp), intent(in)    :: dt              !! time step
      real(wp), intent(out)   :: deps(:,:)       !! particle strain increments (np, 6) in order rr, zz, tt, rz, rtheta, ztheta
      real(wp), intent(inout) :: eps(:,:)        !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)         !! particle ring volumes
      real(wp), intent(out)   :: domega(:)       !! angle each particle turns in the r-z plane, radians

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), de1, de2, de3, de4, dw, x_p(2)

      do concurrent (p_i = 1:size(volp)) local(a, n_node, node, shp, dshp, de1, de2, de3, de4, dw, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         de1 = 0.0_wp; de2 = 0.0_wp; de3 = 0.0_wp; de4 = 0.0_wp; dw = 0.0_wp
         do a = 1, n_node
            de1 = de1 + dt * dshp(1, a) * grid_vel(1, node(a))
            de2 = de2 + dt * dshp(2, a) * grid_vel(2, node(a))
            de3 = de3 + dt * shp(a)/xp(p_i, 1) * grid_vel(1, node(a))
            de4 = de4 + dt * (dshp(2, a) * grid_vel(1, node(a)) + dshp(1, a) * grid_vel(2, node(a)))
            dw  = dw  + 0.5_wp * dt * (dshp(1, a) * grid_vel(2, node(a)) - dshp(2, a) * grid_vel(1, node(a)))
         end do

         deps(p_i, 1) = de1; deps(p_i, 2) = de2; deps(p_i, 3) = de3
         deps(p_i, 4) = de4; deps(p_i, 5) = 0.0_wp; deps(p_i, 6) = 0.0_wp
         domega(p_i)  = dw

         eps(p_i, 1) = eps(p_i, 1) + de1
         eps(p_i, 2) = eps(p_i, 2) + de2
         eps(p_i, 3) = eps(p_i, 3) + de3
         eps(p_i, 4) = eps(p_i, 4) + de4

         volp(p_i) = volp(p_i) * (1.0_wp + de1 + de2 + de3)
      end do
   end subroutine update_strain_axisymmetric

   pure subroutine move_particles_2d(x_node_1, h, n_x, n_y, basis, grid_vel, dt, xp)
      !! Moves each particle with the grid velocity at its position, x = x + dt sum_i N_i v_i.
      real(wp), intent(in)    :: x_node_1(2)     !! position of node 1
      real(wp), intent(in)    :: h               !! node spacing
      integer,  intent(in)    :: n_x             !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y             !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis           !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(in)    :: dt              !! time step
      real(wp), intent(inout) :: xp(:,:)         !! particle positions (np, 2)

      ! Local variables
      integer  :: p_i, a, n_node
      integer  :: node(MAX_SHP**2)   ! numbers of the nodes the particle feels
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      real(wp) :: v(2), x_p(2)       ! grid velocity and position at the particle

      do concurrent (p_i = 1:size(xp, 1)) local(a, n_node, node, shp, dshp, v, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         v = 0.0_wp
         do a = 1, n_node
            v = v + shp(a) * grid_vel(:, node(a))
         end do
         xp(p_i, 1) = xp(p_i, 1) + dt * v(1)
         xp(p_i, 2) = xp(p_i, 2) + dt * v(2)
      end do
   end subroutine move_particles_2d

end module mod_mpm_g2p
