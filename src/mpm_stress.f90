! Stress update at the particles. Grid-free: it only sees the strain increment, like
! integrate_stress(model, sig, deps, ...) in critical-soil-models, which will replace it.
module mod_mpm_stress
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: update_stress_elastic

contains

   pure subroutine update_stress_elastic(deps, young, sig)
      !! Linear elastic 1D stress update, sig_11 = sig_11 + young deps_11.
      !! Leaves the other five components alone: with one modulus the sideways stresses are not known.
      real(wp), intent(in)    :: deps(:,:)  !! particle strain increments (6, np), tension positive
      real(wp), intent(in)    :: young      !! Young's modulus
      real(wp), intent(inout) :: sig(:,:)   !! particle stresses (6, np), tension positive

      sig(1, :) = sig(1, :) + young * deps(1, :)
   end subroutine update_stress_elastic

end module mod_mpm_stress
