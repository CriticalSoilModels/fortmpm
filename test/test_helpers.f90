! Helpers shared by the tests.
module test_helpers
   use fortmpm, only: wp, N_GHOST
   implicit none
   private
   public :: with_ghosts, in_component_1

contains

   pure function with_ghosts(values) result(padded)
      !! The values at the real nodes, with zeros at the ghost nodes on both sides.
      real(wp), intent(in) :: values(:)
      real(wp) :: padded(1-N_GHOST:size(values)+N_GHOST)
      padded = 0.0_wp
      padded(1:size(values)) = values
   end function with_ghosts

   pure function in_component_1(values, others) result(tensor)
      !! A stress or strain per particle, (6, np), with values in component 1 and others in the other five.
      real(wp), intent(in) :: values(:)
      real(wp), intent(in) :: others
      real(wp) :: tensor(6, size(values))
      tensor = others
      tensor(1, :) = values
   end function in_component_1

end module test_helpers
