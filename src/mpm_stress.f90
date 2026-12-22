! Stress update at the particles. Grid-free: it only sees the strain increment, like
! integrate_stress(model, sig, deps, ...) in critical-soil-models, which will replace it.
module mod_mpm_stress
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: update_stress_elastic

contains

   pure subroutine update_stress_elastic(depsp, young, sigp)
      !! Linear elastic 1D stress update, sig = sig + young deps.
      real(wp), intent(in)    :: depsp(:)  !! particle strain increments, tension positive
      real(wp), intent(in)    :: young     !! Young's modulus
      real(wp), intent(inout) :: sigp(:)   !! particle stresses, tension positive

      sigp = sigp + young * depsp
   end subroutine update_stress_elastic

end module mod_mpm_stress
