! Helpers shared by the tests.
module test_helpers
   use fortmpm, only: wp
   implicit none
   private
   public :: in_component_1

contains

   pure function in_component_1(values, others) result(tensor)
      !! A stress or strain per particle, (6, np), with values in component 1 and others in the other five.
      real(wp), intent(in) :: values(:)
      real(wp), intent(in) :: others
      real(wp) :: tensor(6, size(values))
      tensor = others
      tensor(1, :) = values
   end function in_component_1

end module test_helpers
