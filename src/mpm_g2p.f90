! Grid to particles (G2P): new particle velocities from the updated grid.
!
! PIC takes the new grid velocity directly: stable, but it smooths the motion and loses energy.
! FLIP adds the grid's change in velocity to the particle's own: keeps energy, but can be noisy.
! The blend mixes the two: flip_fraction = 0 is pure PIC, 1 is pure FLIP.
module mod_mpm_g2p
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP, N_GHOST
   use mod_mpm_shape, only: shape_functions
   implicit none
   private
   public :: pic_velocity, flip_velocity, update_particle_velocity
   public :: update_strain, move_particles

contains

   pure subroutine pic_velocity(xp, x0, h, nn, basis, grid_vel, vp)
      !! PIC: the particle velocity is the new grid velocity at the particle, v_p = sum_i N_i v_i.
      real(wp), intent(in)  :: xp(:)        !! particle positions
      real(wp), intent(in)  :: x0           !! position of node 1
      real(wp), intent(in)  :: h            !! node spacing
      integer,  intent(in)  :: nn           !! number of nodes, not counting ghosts
      integer,  intent(in)  :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)  :: grid_vel(1-N_GHOST:nn+N_GHOST)  !! nodal velocity at the end of the step
      real(wp), intent(out) :: vp(:)        !! particle velocities

      ! Local variables
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx
      integer :: n_id, p_i, n_id_right, n_shp
      ! v_p = sum_i N_i v_i.

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)
         
         n_id_right = n_id + n_shp - 1

         vp(p_i) = sum( shp(1:n_shp) * grid_vel(n_id:n_id_right) )
      end do


   end subroutine pic_velocity

   pure subroutine flip_velocity(xp, x0, h, nn, basis, grid_acc, dt, vp)
      !! FLIP: the particle keeps its velocity and adds the grid's change, v_p = v_p + dt sum_i N_i a_i.
      real(wp), intent(in)    :: xp(:)        !! particle positions
      real(wp), intent(in)    :: x0           !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, not counting ghosts
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_acc(1-N_GHOST:nn+N_GHOST)  !! nodal acceleration
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(inout) :: vp(:)        !! particle velocities: old on entry, new on exit

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1

         vp(p_i) = vp(p_i) + dt * sum( shp(1:n_shp) * grid_acc(n_id:n_id_right) )
      end do

   end subroutine flip_velocity

   pure subroutine update_particle_velocity(xp, x0, h, nn, basis, grid_vel, grid_acc, dt, flip_fraction, vp)
      !! Blend of the two: v_p = (1 - flip_fraction) v_PIC + flip_fraction v_FLIP.
      !! Call pic_velocity and flip_velocity, each on its own copy of the velocities.
      real(wp), intent(in)    :: xp(:)          !! particle positions
      real(wp), intent(in)    :: x0             !! position of node 1
      real(wp), intent(in)    :: h              !! node spacing
      integer,  intent(in)    :: nn             !! number of nodes, not counting ghosts
      integer,  intent(in)    :: basis          !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(1-N_GHOST:nn+N_GHOST)    !! nodal velocity at the end of the step
      real(wp), intent(in)    :: grid_acc(1-N_GHOST:nn+N_GHOST)    !! nodal acceleration
      real(wp), intent(in)    :: dt             !! time step
      real(wp), intent(in)    :: flip_fraction  !! 0 = pure PIC, 1 = pure FLIP; 0.99 is common
      real(wp), intent(inout) :: vp(:)          !! particle velocities: old on entry, new on exit

      ! Local variables
      real(wp), allocatable :: vp_pic(:), vp_flip(:)

      allocate(vp_pic(size(xp)), source = 0.0_wp)
      allocate(vp_flip(size(xp)), source = vp)

      call pic_velocity(xp, x0, h, nn, basis, grid_vel, vp_pic)

      call flip_velocity(xp, x0, h, nn, basis, grid_acc, dt, vp_flip)

      vp = (1.0_wp - flip_fraction) * vp_pic + flip_fraction * vp_flip

   end subroutine update_particle_velocity

   pure subroutine update_strain(xp, x0, h, nn, basis, grid_vel, dt, deps, eps, volp)
      !! Strain increment from the grid velocity, deps = dt sum_i dN_i/dx v_i.
      !! In 1D only component 1 is not zero: nothing strains sideways.
      !! Also adds it to the total strain, and updates the volume, vol = vol (1 + deps_11).
      !! Call before move_particles: the gradients must be at the start-of-step positions.
      real(wp), intent(in)    :: xp(:)        !! particle positions at the start of the step
      real(wp), intent(in)    :: x0           !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, not counting ghosts
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(1-N_GHOST:nn+N_GHOST)  !! nodal velocity
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(out)   :: deps(:,:)    !! particle strain increments (6, np), tension positive
      real(wp), intent(inout) :: eps(:,:)     !! particle total strains (6, np)
      real(wp), intent(inout) :: volp(:)      !! particle volumes

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1

         deps(:, p_i) = 0.0_wp
         deps(1, p_i) = dt * sum( dshp_by_dx(1:n_shp) * grid_vel(n_id:n_id_right) )
         
         eps(:, p_i) = eps(:, p_i) + deps(:, p_i)

         volp(p_i) = volp(p_i) * ( 1.0_wp + deps(1, p_i) )
      end do

   end subroutine update_strain

   pure subroutine move_particles(x0, h, nn, basis, grid_vel, dt, xp)
      !! Moves each particle with the grid velocity at its position, x = x + dt sum_i N_i v_i.
      real(wp), intent(in)    :: x0           !! position of node 1
      real(wp), intent(in)    :: h            !! node spacing
      integer,  intent(in)    :: nn           !! number of nodes, not counting ghosts
      integer,  intent(in)    :: basis        !! shape functions: BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in)    :: grid_vel(1-N_GHOST:nn+N_GHOST)  !! nodal velocity at the end of the step
      real(wp), intent(in)    :: dt           !! time step
      real(wp), intent(inout) :: xp(:)        !! particle positions

      ! Local variables
      integer :: n_id, p_i, n_id_right, n_shp
      real(wp), dimension(MAX_SHP) :: shp, dshp_by_dx

      do concurrent (p_i = 1:size(xp)) local(n_id, n_id_right, n_shp, shp, dshp_by_dx)
         call shape_functions(xp(p_i), x0, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         n_id_right = n_id + n_shp - 1

         xp(p_i) = xp(p_i) + dt * sum( shp(1:n_shp) * grid_vel(n_id:n_id_right) )
      end do
   end subroutine move_particles

end module mod_mpm_g2p
