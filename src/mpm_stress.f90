! Stress update at the particles. Grid-free: it only sees the strain increment, like
! integrate_stress(model, sig, deps, ...) in critical-soil-models, which will replace it.
module mod_mpm_stress
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: update_stress_elastic, rotate_stress

contains

   pure subroutine update_stress_elastic(deps, young, sig)
      !! Linear elastic 1D stress update, sig_11 = sig_11 + young deps_11.
      !! Leaves the other five components alone: with one modulus the sideways stresses are not known.
      real(wp), intent(in)    :: deps(:,:)  !! particle strain increments (6, np), tension positive
      real(wp), intent(in)    :: young      !! Young's modulus
      real(wp), intent(inout) :: sig(:,:)   !! particle stresses (6, np), tension positive

      sig(1, :) = sig(1, :) + young * deps(1, :)
   end subroutine update_stress_elastic

   pure subroutine rotate_stress(domega, sig)
      !! Turns the stress with the material in 2D: sig = R sig R^T, with R the rotation by domega in the x-y plane.
      !! Soil that turns without straining keeps its stress, but the components along x and y change. A soil model does not
      !! see this, because the strain increment is zero.
      !!
      !! For a small angle this is the Jaumann rate:
      !!    sig_11 = sig_11 - 2 domega sig_12,   sig_22 = sig_22 + 2 domega sig_12,   sig_12 = sig_12 + domega (sig_11 - sig_22)
      !! That version makes the stress a little larger every step. This one is exact, and keeps the principal stresses.
      !! sig_33 does not change. In plane strain sig_13 and sig_23 are zero, and they are left alone.
      real(wp), intent(in)    :: domega(:)  !! angle each particle turns, radians, positive anticlockwise
      real(wp), intent(inout) :: sig(:,:)   !! particle stresses (6, np) in the order 11, 22, 33, 12, 13, 23

      integer  :: p_i
      real(wp) :: mean, diff, shear   ! (sig_11 + sig_22)/2, (sig_11 - sig_22)/2 and sig_12, before turning
      real(wp) :: c, s

      do concurrent (p_i = 1:size(domega)) local(mean, diff, shear, c, s)
         mean  = 0.5_wp * (sig(1, p_i) + sig(2, p_i))
         diff  = 0.5_wp * (sig(1, p_i) - sig(2, p_i))
         shear = sig(4, p_i)
         c     = cos(2 * domega(p_i))
         s     = sin(2 * domega(p_i))

         sig(1, p_i) = mean + diff * c - shear * s
         sig(2, p_i) = mean - diff * c + shear * s
         sig(4, p_i) = shear * c + diff * s
      end do
   end subroutine rotate_stress

end module mod_mpm_stress
