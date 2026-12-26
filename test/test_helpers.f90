! Helpers shared by the tests.
module test_helpers
   use fortmpm, only: wp, N_GHOST
   implicit none
   private
   public :: with_ghosts

contains

   pure function with_ghosts(values) result(padded)
      !! The values at the real nodes, with zeros at the ghost nodes on both sides.
      real(wp), intent(in) :: values(:)
      real(wp) :: padded(1-N_GHOST:size(values)+N_GHOST)
      padded = 0.0_wp
      padded(1:size(values)) = values
   end function with_ghosts

end module test_helpers
