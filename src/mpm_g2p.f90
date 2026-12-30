! Grid to particles (G2P): velocity and position updates from the solved grid.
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
   public :: pic_velocity, flip_velocity, update_particle_velocity, move_particles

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
      integer,  intent(in)  :: basis        !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)  :: grid_vel(nn) !! nodal velocity at the end of the step
      real(wp), intent(out) :: vp(:)        !! particle velocities

      ! Local variables
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx
      integer :: n_id, p_i, n_id_right, n_shp

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         vp(p_i) = sum(shp(1:n_shp) * grid_vel(n_id:n_id_right))
      end do
   end subroutine pic_velocity_1d

   pure subroutine flip_velocity_1d(xp, x_node_1, h, nn, basis, grid_acc, dt, vp)
      !! FLIP: the particle keeps its velocity and adds the grid's change, v_p = v_p + dt sum_i N_i a_i.
      real(wp), intent(in)    :: xp(:)        !! particle positions
      real(wp), intent(in)    :: x_node_1     !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, ghosts included
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_acc(nn) !! nodal acceleration
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(inout) :: vp(:)        !! particle velocities: old on entry, new on exit

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         vp(p_i) = vp(p_i) + dt * sum(shp(1:n_shp) * grid_acc(n_id:n_id_right))
      end do
   end subroutine flip_velocity_1d

   pure subroutine update_particle_velocity_1d(xp, x_node_1, h, nn, basis, grid_vel, grid_acc, dt, flip_fraction, vp)
      !! Blend of PIC and FLIP: v_p = (1 - flip_fraction) v_PIC + flip_fraction v_FLIP.
      !! Fast-paths pure PIC (0) and pure FLIP (1); otherwise fuses both in a single pass with zero allocations.
      real(wp), intent(in)    :: xp(:)          !! particle positions
      real(wp), intent(in)    :: x_node_1       !! position of node 1
      real(wp), intent(in)    :: h              !! node spacing
      integer,  intent(in)    :: nn             !! number of nodes, ghosts included
      integer,  intent(in)    :: basis          !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(nn)   !! nodal velocity at the end of the step
      real(wp), intent(in)    :: grid_acc(nn)   !! nodal acceleration
      real(wp), intent(in)    :: dt             !! time step
      real(wp), intent(in)    :: flip_fraction  !! 0 = pure PIC, 1 = pure FLIP; 0.99 is common
      real(wp), intent(inout) :: vp(:)          !! particle velocities: old on entry, new on exit

      integer  :: p_i, n_id, n_id_right, n_shp
      real(wp) :: shp(MAX_SHP), dshp_by_dx(MAX_SHP), v_pic, dv_flip, one_m_flip

      if (flip_fraction == 0.0_wp) then
         call pic_velocity_1d(xp, x_node_1, h, nn, basis, grid_vel, vp)
      else if (flip_fraction == 1.0_wp) then
         call flip_velocity_1d(xp, x_node_1, h, nn, basis, grid_acc, dt, vp)
      else
         one_m_flip = 1.0_wp - flip_fraction
         do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx, v_pic, dv_flip)
            call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

            n_id_right = n_id + n_shp - 1
            v_pic      = sum(shp(1:n_shp) * grid_vel(n_id:n_id_right))
            dv_flip    = dt * sum(shp(1:n_shp) * grid_acc(n_id:n_id_right))
            vp(p_i)    = one_m_flip * v_pic + flip_fraction * (vp(p_i) + dv_flip)
         end do
      end if
   end subroutine update_particle_velocity_1d

   pure subroutine move_particles_1d(x_node_1, h, nn, basis, grid_vel, dt, xp)
      !! Moves each particle with the grid velocity at its position, x = x + dt sum_i N_i v_i.
      real(wp), intent(in)    :: x_node_1     !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, ghosts included
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(nn) !! nodal velocity at the end of the step
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(inout) :: xp(:)        !! particle positions

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1
         xp(p_i) = xp(p_i) + dt * sum(shp(1:n_shp) * grid_vel(n_id:n_id_right))
      end do
   end subroutine move_particles_1d

   ! ---- 2D -------------------------------------------------------------------------------------

   pure subroutine pic_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_vel, vp)
      !! PIC: the particle velocity is the new grid velocity at the particle, v_p = sum_i N_i v_i.
      real(wp), intent(in)    :: xp(:,:)               !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(out)   :: vp(:,:)               !! particle velocities (np, 2)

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
      real(wp), intent(in)    :: xp(:,:)               !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_acc(2, n_x*n_y)  !! nodal acceleration
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(inout) :: vp(:,:)               !! particle velocities (np, 2): old on entry, new on exit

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
      !! Blend of PIC and FLIP: v_p = (1 - flip_fraction) v_PIC + flip_fraction v_FLIP.
      !! Fast-paths pure PIC (0) and pure FLIP (1); otherwise fuses both in a single pass with zero allocations.
      real(wp), intent(in)    :: xp(:,:)               !! particle positions (np, 2)
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(in)    :: grid_acc(2, n_x*n_y)  !! nodal acceleration
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(in)    :: flip_fraction         !! 0 = pure PIC, 1 = pure FLIP; 0.99 is common
      real(wp), intent(inout) :: vp(:,:)               !! particle velocities (np, 2): old on entry, new on exit

      integer  :: p_i, a, n_node, node_i
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)
      real(wp) :: vx_pic, vy_pic, dvx_flip, dvy_flip, w, one_m_flip

      if (flip_fraction == 0.0_wp) then
         call pic_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_vel, vp)
      else if (flip_fraction == 1.0_wp) then
         call flip_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_acc, dt, vp)
      else
         one_m_flip = 1.0_wp - flip_fraction
         do concurrent (p_i = 1:size(xp, 1)) local(a, n_node, node_i, node, shp, dshp, x_p, &
            vx_pic, vy_pic, dvx_flip, dvy_flip, w)
            x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
            call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

            vx_pic   = 0.0_wp
            vy_pic   = 0.0_wp
            dvx_flip = 0.0_wp
            dvy_flip = 0.0_wp
            do a = 1, n_node
               node_i   = node(a)
               w        = shp(a)
               vx_pic   = vx_pic   + w * grid_vel(1, node_i)
               vy_pic   = vy_pic   + w * grid_vel(2, node_i)
               dvx_flip = dvx_flip + w * grid_acc(1, node_i)
               dvy_flip = dvy_flip + w * grid_acc(2, node_i)
            end do
            vp(p_i, 1) = one_m_flip * vx_pic + flip_fraction * (vp(p_i, 1) + dt * dvx_flip)
            vp(p_i, 2) = one_m_flip * vy_pic + flip_fraction * (vp(p_i, 2) + dt * dvy_flip)
         end do
      end if
   end subroutine update_particle_velocity_2d

   pure subroutine move_particles_2d(x_node_1, h, n_x, n_y, basis, grid_vel, dt, xp)
      !! Moves each particle with the grid velocity at its position, x = x + dt sum_i N_i v_i.
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(inout) :: xp(:,:)               !! particle positions (np, 2)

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
         xp(p_i, 1) = xp(p_i, 1) + dt * vx
         xp(p_i, 2) = xp(p_i, 2) + dt * vy
      end do
   end subroutine move_particles_2d

end module mod_mpm_g2p
