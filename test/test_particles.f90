! Tests for the particle updates: strain and volume, position, and stress.
! Each test prints its inputs and what the code returned.
module test_particles
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, update_strain, move_particles, update_stress_elastic
   use test_helpers, only: with_ghosts, in_component_1
   implicit none
   private
   public :: collect_particles

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_particles(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(10))
      testsuite = [ &
         new_unittest("strain, one particle (S5.1)", test_strain_s51), &
         new_unittest("strain, rigid motion gives none", test_strain_rigid), &
         new_unittest("strain, uniform stretch", test_strain_stretch), &
         new_unittest("strain adds to the old strain and volume", test_strain_accumulates), &
         new_unittest("move, one particle (S5.1)", test_move_s51), &
         new_unittest("move, rigid motion and stretch", test_move_fields), &
         new_unittest("stress, elastic (S5.1)", test_stress_s51), &
         new_unittest("stress, adds to the old stress", test_stress_accumulates), &
         new_unittest("strain, quadratic, one particle", test_strain_quadratic), &
         new_unittest("move, quadratic, one particle", test_move_quadratic)]
   end subroutine collect_particles

   ! Strain. x0 = 0, dt = 0.1. S5.1: deps = 0.1*(-1*1 + 1*3) = 0.2

   subroutine test_strain_s51(error)
      type(error_type), allocatable, intent(out) :: error
      call check_strain(error, grid_vel=[1.0_wp, 3.0_wp], h=1.0_wp, xp=[0.25_wp], eps_old=[0.0_wp], &
                        vol_old=[1.0_wp], deps_exact=[0.2_wp], eps_exact=[0.2_wp], vol_exact=[1.2_wp])
   end subroutine test_strain_s51

   subroutine test_strain_rigid(error)
      type(error_type), allocatable, intent(out) :: error
      call check_strain(error, grid_vel=[2.0_wp, 2.0_wp, 2.0_wp], h=1.0_wp, xp=[0.25_wp, 0.75_wp, 1.5_wp], &
                        eps_old=[0.0_wp, 0.0_wp, 0.0_wp], vol_old=[1.0_wp, 1.0_wp, 1.0_wp], &
                        deps_exact=[0.0_wp, 0.0_wp, 0.0_wp], eps_exact=[0.0_wp, 0.0_wp, 0.0_wp], &
                        vol_exact=[1.0_wp, 1.0_wp, 1.0_wp])
   end subroutine test_strain_rigid

   ! Grid velocity v = x (nodes at 0, 0.5, 1, 1.5): every particle gets deps = 0.1

   subroutine test_strain_stretch(error)
      type(error_type), allocatable, intent(out) :: error
      call check_strain(error, grid_vel=[0.0_wp, 0.5_wp, 1.0_wp, 1.5_wp], h=0.5_wp, xp=[0.1_wp, 0.6_wp, 1.2_wp], &
                        eps_old=[0.0_wp, 0.0_wp, 0.0_wp], vol_old=[1.0_wp, 0.5_wp, 2.0_wp], &
                        deps_exact=[0.1_wp, 0.1_wp, 0.1_wp], eps_exact=[0.1_wp, 0.1_wp, 0.1_wp], &
                        vol_exact=[1.1_wp, 0.55_wp, 2.2_wp])
   end subroutine test_strain_stretch

   subroutine test_strain_accumulates(error)
      type(error_type), allocatable, intent(out) :: error
      call check_strain(error, grid_vel=[1.0_wp, 3.0_wp], h=1.0_wp, xp=[0.25_wp], eps_old=[0.05_wp], &
                        vol_old=[2.0_wp], deps_exact=[0.2_wp], eps_exact=[0.25_wp], vol_exact=[2.4_wp])
   end subroutine test_strain_accumulates

   subroutine check_strain(error, grid_vel, h, xp, eps_old, vol_old, deps_exact, eps_exact, vol_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: grid_vel(:), h, xp(:), eps_old(:), vol_old(:), deps_exact(:), eps_exact(:), vol_exact(:)
      real(wp) :: deps(6, size(xp)), eps(6, size(xp)), vol(size(xp))
      integer  :: p, j

      deps = 99.0_wp   ! leftovers from a previous step
      eps = in_component_1(eps_old, 0.0_wp)
      vol = vol_old
      call update_strain(xp, 0.0_wp, h, size(grid_vel), BASIS_LINEAR, with_ghosts(grid_vel), 0.1_wp, deps, eps, vol)

      write(error_unit, '(a, f5.2, a)') "       x0 = 0, h =", h, ", dt = 0.1"
      do j = 1, size(grid_vel)
         write(error_unit, '(a, i0, a, f8.4)') "       node ", j, ": velocity", grid_vel(j)
      end do
      write(error_unit, '(a)') "                                    deps: got  expected     eps: got  expected" // &
                               "     vol: got  expected"
      do p = 1, size(xp)
         write(error_unit, '(a, i0, a, f5.2, a, f6.3, a, f6.3, 3(2f10.4))') "       particle ", p, " at", xp(p), &
            ", eps", eps_old(p), ", vol", vol_old(p), deps(1, p), deps_exact(p), eps(1, p), eps_exact(p), vol(p), vol_exact(p)
      end do

      call check(error, all(abs(deps - in_component_1(deps_exact, 0.0_wp)) < tol), "wrong strain increment")
      if (allocated(error)) return
      call check(error, all(abs(eps - in_component_1(eps_exact, 0.0_wp)) < tol), "wrong total strain")
      if (allocated(error)) return
      call check(error, all(abs(vol - vol_exact) < tol), "wrong volume")
   end subroutine check_strain

   ! Moving. x0 = 0, dt = 0.1

   subroutine test_move_s51(error)
      type(error_type), allocatable, intent(out) :: error
      call check_move(error, grid_vel=[1.0_wp, 3.0_wp], h=1.0_wp, xp=[0.25_wp], x_exact=[0.4_wp])
   end subroutine test_move_s51

   subroutine test_move_fields(error)
      type(error_type), allocatable, intent(out) :: error
      call check_move(error, grid_vel=[2.0_wp, 2.0_wp, 2.0_wp], h=1.0_wp, xp=[0.25_wp, 0.95_wp, 1.5_wp], &
                      x_exact=[0.45_wp, 1.15_wp, 1.7_wp])
      if (allocated(error)) return
      call check_move(error, grid_vel=[0.0_wp, 0.5_wp, 1.0_wp, 1.5_wp], h=0.5_wp, xp=[0.1_wp, 0.6_wp, 1.2_wp], &
                      x_exact=[0.11_wp, 0.66_wp, 1.32_wp])
   end subroutine test_move_fields

   subroutine check_move(error, grid_vel, h, xp, x_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: grid_vel(:), h, xp(:), x_exact(:)
      real(wp) :: x(size(xp))
      integer  :: p, j

      x = xp
      call move_particles(0.0_wp, h, size(grid_vel), BASIS_LINEAR, with_ghosts(grid_vel), 0.1_wp, x)

      write(error_unit, '(a, f5.2, a)') "       x0 = 0, h =", h, ", dt = 0.1"
      do j = 1, size(grid_vel)
         write(error_unit, '(a, i0, a, f8.4)') "       node ", j, ": velocity", grid_vel(j)
      end do
      write(error_unit, '(a)') "                           x: got  expected"
      do p = 1, size(xp)
         write(error_unit, '(a, i0, a, f5.2, 2f10.4)') "       particle ", p, " from", xp(p), x(p), x_exact(p)
      end do
      call check(error, all(abs(x - x_exact) < tol), "wrong position")
   end subroutine check_move

   ! Stress

   subroutine test_stress_s51(error)
      type(error_type), allocatable, intent(out) :: error
      call check_stress(error, deps=[0.2_wp], sig_old=[0.0_wp], sig_exact=[20.0_wp])
   end subroutine test_stress_s51

   subroutine test_stress_accumulates(error)
      type(error_type), allocatable, intent(out) :: error
      call check_stress(error, deps=[0.1_wp, -0.05_wp, 0.0_wp], sig_old=[5.0_wp, 5.0_wp, -3.0_wp], &
                        sig_exact=[15.0_wp, 0.0_wp, -3.0_wp])
   end subroutine test_stress_accumulates

   subroutine check_stress(error, deps, sig_old, sig_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: deps(:), sig_old(:), sig_exact(:)
      real(wp) :: sig(6, size(deps))
      integer  :: p

      ! 7 in the other stresses, which must stay as they are
      sig = in_component_1(sig_old, 7.0_wp)
      call update_stress_elastic(in_component_1(deps, 0.0_wp), 100.0_wp, sig)

      write(error_unit, '(a)') "       young = 100                    sig: got  expected"
      do p = 1, size(deps)
         write(error_unit, '(a, i0, a, f6.3, a, f6.2, 2f10.4)') "       particle ", p, ": deps", deps(p), &
            ", old sig", sig_old(p), sig(1, p), sig_exact(p)
      end do
      call check(error, all(abs(sig - in_component_1(sig_exact, 7.0_wp)) < 100*tol), "wrong stress")
   end subroutine check_stress

   ! Quadratic, by hand: xp = 2.25, x0 = 0, h = 1, dt = 0.1, nodal velocities 1, 2, 4, 8, 16. At nodes 2, 3 and 4 the
   ! gradients are -1/4, -1/2 and 3/4, so deps = 0.1*3.5; the velocity at the particle is 5.0625

   subroutine test_strain_quadratic(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: deps(6, 1), eps(6, 1), vol(1)
      eps = 0.0_wp
      vol = 2.0_wp
      call update_strain([2.25_wp], 0.0_wp, 1.0_wp, 5, BASIS_QUADRATIC, with_ghosts([1.0_wp, 2.0_wp, 4.0_wp, 8.0_wp, 16.0_wp]), &
                         0.1_wp, deps, eps, vol)
      write(error_unit, '(a, 2f10.4)') "       deps: got, expected", deps(1, 1), 0.35_wp
      write(error_unit, '(a, 2f10.4)') "       vol:  got, expected", vol(1), 2.7_wp
      call check(error, abs(deps(1, 1) - 0.35_wp) < tol .and. abs(vol(1) - 2.7_wp) < tol, "wrong strain or volume")
   end subroutine test_strain_quadratic

   subroutine test_move_quadratic(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: x(1)
      x = 2.25_wp
      call move_particles(0.0_wp, 1.0_wp, 5, BASIS_QUADRATIC, with_ghosts([1.0_wp, 2.0_wp, 4.0_wp, 8.0_wp, 16.0_wp]), 0.1_wp, x)
      write(error_unit, '(a, 2f10.4)') "       x: got, expected", x(1), 2.75625_wp
      call check(error, abs(x(1) - 2.75625_wp) < tol, "wrong position")
   end subroutine test_move_quadratic

end module test_particles
