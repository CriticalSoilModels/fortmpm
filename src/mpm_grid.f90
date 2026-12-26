! Newton's second law on the grid.
module mod_mpm_grid
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: N_GHOST
   implicit none
   private
   public :: fold_ghosts, update_grid, mirror_ghosts

contains

   pure subroutine update_grid(nn, grid_mass, grid_mom, grid_f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      !! Nodal acceleration, and nodal velocity at the end of the step.
      !! Both are zero at fixed nodes and at empty nodes (mass not above min_mass).
      integer,  intent(in)  :: nn            !! number of nodes, not counting ghosts
      real(wp), intent(in)  :: grid_mass(1-N_GHOST:nn+N_GHOST)  !! nodal mass
      real(wp), intent(in)  :: grid_mom(1-N_GHOST:nn+N_GHOST)   !! nodal momentum at the start of the step, from P2G
      real(wp), intent(in)  :: grid_f(1-N_GHOST:nn+N_GHOST)     !! total nodal force, internal plus external
      real(wp), intent(in)  :: dt            !! time step
      logical,  intent(in)  :: is_fixed(1-N_GHOST:nn+N_GHOST)   !! true where the node is held still
      real(wp), intent(in)  :: min_mass      !! nodes at or below this mass count as empty
      real(wp), intent(out) :: grid_acc(1-N_GHOST:nn+N_GHOST)   !! nodal acceleration
      real(wp), intent(out) :: grid_vel(1-N_GHOST:nn+N_GHOST)   !! nodal velocity at the end of the step

      ! Local variables
      integer  :: n_i
      real(wp) :: mass, mom

      ! Zero so we can cycle without values leaking from allocation
      grid_acc = 0.0_wp
      grid_vel = 0.0_wp

      ! Each node only touches its own entries, so the iterations are independent
      do concurrent (n_i = 1-N_GHOST:nn+N_GHOST) local(mass, mom)
         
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
   !    node      0   |   1       2       3
   !            ghost | wall    mirror              v(0) = -v(2), so the wall itself stays still
   !
   ! Knowing one of the two gives the other, so they are solved as one node: fold_ghosts before update_grid, and
   ! mirror_ghosts after it. A wall is an end node, 1 or nn, that is fixed. A free end needs neither.

   pure subroutine fold_ghosts(nn, is_fixed, grid_mass, grid_mom, grid_f)
      !! At each fixed wall, add the ghost node's share to its mirror node. Call before update_grid.
      integer,  intent(in)    :: nn                                 !! number of nodes, not counting ghosts
      logical,  intent(in)    :: is_fixed(1-N_GHOST:nn+N_GHOST)     !! true where the node is held still
      real(wp), intent(inout) :: grid_mass(1-N_GHOST:nn+N_GHOST)    !! nodal mass
      real(wp), intent(inout) :: grid_mom(1-N_GHOST:nn+N_GHOST)     !! nodal momentum
      real(wp), intent(inout) :: grid_f(1-N_GHOST:nn+N_GHOST)       !! total nodal force

      ! Mass adds up. Momentum and force change sign, because the ghost moves the opposite way.
      if (is_fixed(1)) then
         grid_mass(2) = grid_mass(0) + grid_mass(2)
         grid_mom(2) =  grid_mom(2) - grid_mom(0)
         grid_f(2) = grid_f(2) - grid_f(0) 
      end if

      if (is_fixed(nn)) then
         grid_mass(nn-1) = grid_mass(nn+1) + grid_mass(nn-1)
         grid_mom(nn-1) =  grid_mom(nn-1) - grid_mom(nn+1)
         grid_f(nn-1) = grid_f(nn-1) - grid_f(nn+1) 
      end if   

   end subroutine fold_ghosts

   pure subroutine mirror_ghosts(nn, is_fixed, grid_acc, grid_vel)
      !! At each fixed wall, make the ghost node move opposite to its mirror node. Call after update_grid.
      integer,  intent(in)    :: nn                                 !! number of nodes, not counting ghosts
      logical,  intent(in)    :: is_fixed(1-N_GHOST:nn+N_GHOST)     !! true where the node is held still
      real(wp), intent(inout) :: grid_acc(1-N_GHOST:nn+N_GHOST)     !! nodal acceleration
      real(wp), intent(inout) :: grid_vel(1-N_GHOST:nn+N_GHOST)     !! nodal velocity at the end of the step

      if (is_fixed(1)) then
         grid_acc(0) = - grid_acc(2)
         grid_vel(0) = - grid_vel(2)
      end if

      if (is_fixed(nn)) then
         grid_acc(nn+1) = - grid_acc(nn-1)
         grid_vel(nn+1) = - grid_vel(nn-1)
      end if
   end subroutine mirror_ghosts

end module mod_mpm_grid
