! Stress update at the particles. Grid-free: it only sees the strain increment, like
! integrate_stress(model, sig, deps, ...) in critical-soil-models, which will replace it.
module mod_mpm_stress
   use mod_mpm_kinds, only: wp
   use mod_tensor_rotation, only: calc_rotation_matrix, calc_rotated_stress, calc_rotated_stress_2d
   implicit none
   private
   public :: update_stress_elastic, rotate_stress

   ! Generic: domega(:), one angle per particle, picks the 2D version, and domega(3,:) the 3D one

   interface rotate_stress
      module procedure rotate_stress_2d, rotate_stress_3d
   end interface rotate_stress

contains

   pure subroutine update_stress_elastic(deps, young, sig)
      !! Linear elastic 1D stress update, sig_11 = sig_11 + young deps_11.
      !! Leaves the other five components alone: with one modulus the sideways stresses are not known.
      real(wp), intent(in)    :: deps(:,:)  !! particle strain increments (6, np), tension positive
      real(wp), intent(in)    :: young      !! Young's modulus
      real(wp), intent(inout) :: sig(:,:)   !! particle stresses (6, np), tension positive

      sig(1, :) = sig(1, :) + young * deps(1, :)
   end subroutine update_stress_elastic

   pure subroutine rotate_stress_2d(domega, sig)
      !! Turns the stress of each particle with the material, in the x-y plane.
      !! Soil that turns without straining keeps its stress, but the components along x and y change. A soil model does not
      !! see this, because the strain increment is zero. The formulas are in csm-tensors, mod_tensor_rotation.
      real(wp), intent(in)    :: domega(:)  !! angle each particle turns (np), radians, positive anticlockwise
      real(wp), intent(inout) :: sig(:,:)   !! particle stresses (6, np) in the order 11, 22, 33, 12, 13, 23

      integer :: p_i

      do concurrent (p_i = 1:size(domega))
         sig(:, p_i) = calc_rotated_stress_2d(sig(:, p_i), domega(p_i))
      end do
   end subroutine rotate_stress_2d

   pure subroutine rotate_stress_3d(domega, sig)
      !! The same in 3D, for any axis.
      real(wp), intent(in)    :: domega(:,:)  !! angles each particle turns about x, y and z (3, np), radians
      real(wp), intent(inout) :: sig(:,:)     !! particle stresses (6, np) in the order 11, 22, 33, 12, 13, 23

      integer :: p_i

      do concurrent (p_i = 1:size(domega, 2))
         sig(:, p_i) = calc_rotated_stress(sig(:, p_i), calc_rotation_matrix(domega(:, p_i)))
      end do
   end subroutine rotate_stress_3d

end module mod_mpm_stress
