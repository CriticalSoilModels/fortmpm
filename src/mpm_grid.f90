! Newton's second law on the grid.
module mod_mpm_grid
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: update_grid

contains

   pure subroutine update_grid(grid_mass, grid_mom, grid_f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      !! Nodal acceleration, and nodal velocity at the end of the step.
      !! Both are zero at fixed nodes and at empty nodes (mass not above min_mass).
      real(wp), intent(in)  :: grid_mass(:)  !! nodal mass
      real(wp), intent(in)  :: grid_mom(:)   !! nodal momentum at the start of the step, from P2G
      real(wp), intent(in)  :: grid_f(:)     !! total nodal force, internal plus external
      real(wp), intent(in)  :: dt            !! time step
      logical,  intent(in)  :: is_fixed(:)   !! true where the node is held still
      real(wp), intent(in)  :: min_mass      !! nodes at or below this mass count as empty
      real(wp), intent(out) :: grid_acc(:)   !! nodal acceleration
      real(wp), intent(out) :: grid_vel(:)   !! nodal velocity at the end of the step

      ! Local variables
      integer  :: n_i
      real(wp) :: mass, mom

      ! Zero so we can cycle without values leaking from allocation
      grid_acc = 0.0_wp
      grid_vel = 0.0_wp

      ! Each node only touches its own entries, so the iterations are independent
      do concurrent (n_i = 1:size(grid_mass)) local(mass, mom)
         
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

end module mod_mpm_grid
