! Turning the stress of the particles with the material. New stress from strain comes from the soil models: see
! update_stress in mpm_material.
module mod_mpm_stress
   use mod_mpm_kinds, only: wp
   use mod_tensor_rotation, only: calc_rotation_matrix, calc_rotated_stress, calc_rotated_stress_2d
   implicit none
   private
   public :: rotate_stress

   ! Generic: domega(:), one angle per particle, picks the 2D version, and domega(3,:) the 3D one

   interface rotate_stress
      module procedure rotate_stress_2d, rotate_stress_3d
   end interface rotate_stress

contains

   pure subroutine rotate_stress_2d(domega, sig)
      !! Turns the stress of each particle with the material, in the x-y plane.
      !! Soil that turns without straining keeps its stress, but the components along x and y change. A soil model does not
      !! see this, because the strain increment is zero. The formulas are in csm-tensors, mod_tensor_rotation.
      real(wp), intent(in)    :: domega(:)  !! angle each particle turns (np), radians, positive anticlockwise
      real(wp), intent(inout) :: sig(:,:)   !! particle stresses (np, 6) in the order 11, 22, 33, 12, 13, 23

      integer  :: p_i
      real(wp) :: s(6)

      do concurrent (p_i = 1:size(domega)) local(s)
         s = [sig(p_i, 1), sig(p_i, 2), sig(p_i, 3), sig(p_i, 4), sig(p_i, 5), sig(p_i, 6)]
         s = calc_rotated_stress_2d(s, domega(p_i))
         sig(p_i, 1) = s(1); sig(p_i, 2) = s(2); sig(p_i, 3) = s(3)
         sig(p_i, 4) = s(4); sig(p_i, 5) = s(5); sig(p_i, 6) = s(6)
      end do
   end subroutine rotate_stress_2d

   pure subroutine rotate_stress_3d(domega, sig)
      !! The same in 3D, for any axis.
      real(wp), intent(in)    :: domega(:,:)  !! angles each particle turns about x, y and z (np, 3), radians
      real(wp), intent(inout) :: sig(:,:)     !! particle stresses (np, 6) in the order 11, 22, 33, 12, 13, 23

      integer  :: p_i
      real(wp) :: s(6), w(3)

      do concurrent (p_i = 1:size(domega, 1)) local(s, w)
         s = [sig(p_i, 1), sig(p_i, 2), sig(p_i, 3), sig(p_i, 4), sig(p_i, 5), sig(p_i, 6)]
         w = [domega(p_i, 1), domega(p_i, 2), domega(p_i, 3)]
         s = calc_rotated_stress(s, calc_rotation_matrix(w))
         sig(p_i, 1) = s(1); sig(p_i, 2) = s(2); sig(p_i, 3) = s(3)
         sig(p_i, 4) = s(4); sig(p_i, 5) = s(5); sig(p_i, 6) = s(6)
      end do
   end subroutine rotate_stress_3d

end module mod_mpm_stress
