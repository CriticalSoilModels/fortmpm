! Newton's second law on the grid.
module mod_mpm_grid
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: fold_ghosts, update_grid, mirror_ghosts

contains

   pure subroutine update_grid(nn, grid_mass, grid_mom, grid_f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      !! Nodal acceleration, and nodal velocity at the end of the step.
      !! Both are zero at fixed nodes and at empty nodes (mass not above min_mass).
      integer,  intent(in)  :: nn            !! number of nodes, ghosts included
      real(wp), intent(in)  :: grid_mass(nn)  !! nodal mass
      real(wp), intent(in)  :: grid_mom(nn)   !! nodal momentum at the start of the step, from P2G
      real(wp), intent(in)  :: grid_f(nn)     !! total nodal force, internal plus external
      real(wp), intent(in)  :: dt            !! time step
      logical,  intent(in)  :: is_fixed(nn)   !! true where the node is held still
      real(wp), intent(in)  :: min_mass      !! nodes at or below this mass count as empty
      real(wp), intent(out) :: grid_acc(nn)   !! nodal acceleration
      real(wp), intent(out) :: grid_vel(nn)   !! nodal velocity at the end of the step

      ! Local variables
      integer  :: n_i
      real(wp) :: mass, mom

      ! Zero so we can cycle without values leaking from allocation
      grid_acc = 0.0_wp
      grid_vel = 0.0_wp

      ! Each node only touches its own entries, so the iterations are independent
      do concurrent (n_i = 1:nn) local(mass, mom)
         
         mass = grid_mass(n_i)
   
         if (mass <= min_mass .or. is_fixed(n_i)) then
            ! The mass is too small or zero OR the element is fixed and we don't need ot update, skip this element
            ! the reason we can skip for is_fixed is because we already zeroed the grid_vel and grid_acc above
            cycle
         end if

         grid_acc(n_i) = grid_f(n_i) / mass
         
         ! don't need to track momentum update since the grid is just for a scratch pad
         mom = grid_mom(n_i) + grid_f(n_i) * dt

         grid_vel(n_i) = mom / mass         
      end do

   end subroutine update_grid

   ! ---- Fixed walls ----------------------------------------------------------------------------
   !
   ! Quadratic shape functions spread a particle near a wall onto the ghost node behind it, so holding the wall node
   ! still is not enough. The ghost must move opposite to its mirror node, the first node inside:
   !
   !    node      1   |   2       3       4
   !            ghost | wall    mirror              v(1) = -v(3), so the wall itself stays still
   !
   ! Knowing one of the two gives the other, so they are solved as one node: fold_ghosts before update_grid, and
   ! mirror_ghosts after it. A wall is an end of the domain whose node is fixed. A free end needs neither.
   !
   ! Which nodes these are comes in as lists, made by create_grid: ghost(k) is behind wall(k) and mirrors mirror(k).

   pure subroutine fold_ghosts(ghost, wall, mirror, is_fixed, grid_mass, grid_mom, grid_f)
      !! At each fixed wall, add the ghost node's share to its mirror node. Call before update_grid.
      integer,  intent(in)    :: ghost(:)       !! ghost nodes
      integer,  intent(in)    :: wall(:)        !! the wall node of each
      integer,  intent(in)    :: mirror(:)      !! the mirror node of each
      logical,  intent(in)    :: is_fixed(:)    !! true where the node is held still
      real(wp), intent(inout) :: grid_mass(:)   !! nodal mass
      real(wp), intent(inout) :: grid_mom(:)    !! nodal momentum
      real(wp), intent(inout) :: grid_f(:)      !! total nodal force

      integer :: k

      do k = 1, size(ghost)
         if (.not. is_fixed(wall(k))) cycle
         ! Mass adds up. Momentum and force change sign, because the ghost moves the opposite way.
         grid_mass(mirror(k)) = grid_mass(mirror(k)) + grid_mass(ghost(k))
         grid_mom(mirror(k))  = grid_mom(mirror(k)) - grid_mom(ghost(k))
         grid_f(mirror(k))    = grid_f(mirror(k)) - grid_f(ghost(k))
      end do
   end subroutine fold_ghosts

   pure subroutine mirror_ghosts(ghost, wall, mirror, is_fixed, grid_acc, grid_vel)
      !! At each fixed wall, make the ghost node move opposite to its mirror node. Call after update_grid.
      integer,  intent(in)    :: ghost(:)      !! ghost nodes
      integer,  intent(in)    :: wall(:)       !! the wall node of each
      integer,  intent(in)    :: mirror(:)     !! the mirror node of each
      logical,  intent(in)    :: is_fixed(:)   !! true where the node is held still
      real(wp), intent(inout) :: grid_acc(:)   !! nodal acceleration
      real(wp), intent(inout) :: grid_vel(:)   !! nodal velocity at the end of the step

      integer :: k

      do k = 1, size(ghost)
         if (.not. is_fixed(wall(k))) cycle
         grid_acc(ghost(k)) = -grid_acc(mirror(k))
         grid_vel(ghost(k)) = -grid_vel(mirror(k))
      end do
   end subroutine mirror_ghosts

end module mod_mpm_grid
