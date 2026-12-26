! Tests for the grid update. Each test prints its inputs and what the code returned.
module test_grid
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, N_GHOST, fold_ghosts, update_grid, mirror_ghosts
   use test_helpers, only: with_ghosts
   implicit none
   private
   public :: collect_grid

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)
   real(wp), parameter :: min_mass = 1.0e-10_wp

contains

   subroutine collect_grid(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(9))
      testsuite = [ &
         new_unittest("grid update, node at rest (S4.1)", test_at_rest), &
         new_unittest("grid update, moving node", test_moving), &
         new_unittest("grid update, fixed node", test_fixed), &
         new_unittest("grid update, empty and nearly empty nodes", test_empty), &
         new_unittest("grid update, force changes total momentum", test_total_momentum), &
         new_unittest("fold ghosts, left wall (S8.7)", test_fold_left), &
         new_unittest("fold ghosts, right wall", test_fold_right), &
         new_unittest("mirror ghosts, both walls", test_mirror), &
         new_unittest("fold and mirror ghosts, free ends", test_free_ends)]
   end subroutine collect_grid

   subroutine test_at_rest(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[2.0_wp], mom=[0.0_wp], f=[10.0_wp], is_fixed=[.false.], &
                        acc_exact=[5.0_wp], vel_exact=[0.5_wp])
   end subroutine test_at_rest

   subroutine test_moving(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[2.0_wp], mom=[6.0_wp], f=[-10.0_wp], is_fixed=[.false.], &
                        acc_exact=[-5.0_wp], vel_exact=[2.5_wp])
   end subroutine test_moving

   subroutine test_fixed(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[2.0_wp, 2.0_wp], mom=[6.0_wp, 6.0_wp], f=[10.0_wp, 10.0_wp], &
                        is_fixed=[.true., .false.], acc_exact=[0.0_wp, 5.0_wp], vel_exact=[0.0_wp, 3.5_wp])
   end subroutine test_fixed

   subroutine test_empty(error)
      type(error_type), allocatable, intent(out) :: error
      call check_update(error, mass=[0.0_wp, 1.0e-16_wp, 2.0_wp], mom=[0.0_wp, 1.0e-16_wp, 0.0_wp], &
                        f=[0.0_wp, 10.0_wp, 10.0_wp], is_fixed=[.false., .false., .false.], &
                        acc_exact=[0.0_wp, 0.0_wp, 5.0_wp], vel_exact=[0.0_wp, 0.0_wp, 0.5_wp])
   end subroutine test_empty

   ! Compare with hand calculations for dt = 0.1

   subroutine check_update(error, mass, mom, f, is_fixed, acc_exact, vel_exact)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: mass(:), mom(:), f(:), acc_exact(:), vel_exact(:)
      logical,  intent(in) :: is_fixed(:)
      real(wp), dimension(1-N_GHOST:size(mass)+N_GHOST) :: grid_acc, grid_vel
      logical  :: fixed(1-N_GHOST:size(mass)+N_GHOST)
      integer  :: j, nn

      nn = size(mass)
      fixed = .false.
      fixed(1:nn) = is_fixed

      grid_acc = 99.0_wp   ! leftovers from a previous step
      grid_vel = 99.0_wp
      call update_grid(nn, with_ghosts(mass), with_ghosts(mom), with_ghosts(f), 0.1_wp, fixed, min_mass, &
                       grid_acc, grid_vel)

      write(error_unit, '(a, es8.1)') "       dt = 0.1, min_mass =", min_mass
      do j = 1, size(mass)
         write(error_unit, '(a, i0, a, es9.2, a, es9.2, a, f8.3, a, l1)') "       node ", j, &
            ": mass =", mass(j), ", mom =", mom(j), ", f =", f(j), ", fixed = ", is_fixed(j)
      end do
      write(error_unit, '(a)') "          acceleration: got  expected    velocity: got  expected"
      do j = 1, size(mass)
         write(error_unit, '(a, i0, 9x, 2f10.4, 7x, 2f10.4)') &
            "       node ", j, grid_acc(j), acc_exact(j), grid_vel(j), vel_exact(j)
      end do

      call check(error, all(abs(grid_acc(1:nn) - acc_exact) < tol), "wrong nodal acceleration")
      if (allocated(error)) return
      call check(error, all(abs(grid_vel(1:nn) - vel_exact) < tol), "wrong nodal velocity")
   end subroutine check_update

   ! With no fixed or empty nodes, momentum changes by dt times the total force

   subroutine test_total_momentum(error)
      type(error_type), allocatable, intent(out) :: error
      integer,  parameter :: nn = 50
      real(wp), parameter :: dt = 0.01_wp
      real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: mass, mom, f, grid_acc, grid_vel   ! ghosts are free nodes too
      real(wp) :: expected
      logical  :: is_fixed(1-N_GHOST:nn+N_GHOST)

      call random_number(mass)
      call random_number(mom)
      call random_number(f)
      mass = mass + 0.1_wp
      mom  = 2*mom - 1
      f    = 20*f - 10
      is_fixed = .false.

      call update_grid(nn, mass, mom, f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      expected = sum(mom) + dt*sum(f)

      write(error_unit, '(a, i0, a)') "       ", nn, " random nodes"
      write(error_unit, '(a, f12.6)') "       momentum before          ", sum(mom)
      write(error_unit, '(a, f12.6)') "       momentum after           ", sum(mass*grid_vel)
      write(error_unit, '(a, f12.6)') "       expected, before + dt*f  ", expected

      call check(error, abs(sum(mass*grid_vel) - expected) < tol*nn, "wrong total momentum")
   end subroutine test_total_momentum

   ! Fixed walls. 5 nodes, so the ghosts are 0 and 6, listed first and last below

   subroutine test_fold_left(error)
      !! S8.7: ghost with mass 1 and momentum -2, mirror node with 3 and 10. Together 4 and 12, so v = 3.
      type(error_type), allocatable, intent(out) :: error
      call check_fold(error, is_left_fixed=.true., is_right_fixed=.false., &
                      mass=[1.0_wp, 5.0_wp, 3.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 2.0_wp], &
                      mom=[-2.0_wp, 0.0_wp, 10.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 7.0_wp], &
                      f=[4.0_wp, 0.0_wp, 6.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 8.0_wp], &
                      node=2, mass_exact=4.0_wp, mom_exact=12.0_wp, f_exact=2.0_wp, other=4, mass_other=1.0_wp)
   end subroutine test_fold_left

   subroutine test_fold_right(error)
      !! Right wall only: the left ghost must be left alone.
      type(error_type), allocatable, intent(out) :: error
      call check_fold(error, is_left_fixed=.false., is_right_fixed=.true., &
                      mass=[1.0_wp, 1.0_wp, 1.5_wp, 1.0_wp, 3.0_wp, 5.0_wp, 2.0_wp], &
                      mom=[7.0_wp, 0.0_wp, 1.0_wp, 1.0_wp, 6.0_wp, 0.0_wp, 4.0_wp], &
                      f=[8.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, -3.0_wp], &
                      node=4, mass_exact=5.0_wp, mom_exact=2.0_wp, f_exact=4.0_wp, other=2, mass_other=1.5_wp)
   end subroutine test_fold_right

   subroutine check_fold(error, is_left_fixed, is_right_fixed, mass, mom, f, &
                         node, mass_exact, mom_exact, f_exact, other, mass_other)
      type(error_type), allocatable, intent(out) :: error
      logical,  intent(in) :: is_left_fixed, is_right_fixed
      real(wp), intent(in) :: mass(:), mom(:), f(:)               ! ghost, 5 nodes, ghost
      integer,  intent(in) :: node, other                         ! the mirror node, and one that must not change
      real(wp), intent(in) :: mass_exact, mom_exact, f_exact, mass_other
      integer,  parameter  :: nn = 5
      real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: grid_mass, grid_mom, grid_f
      logical :: is_fixed(1-N_GHOST:nn+N_GHOST)

      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp
      grid_f    = 0.0_wp
      grid_mass(0:nn+1) = mass
      grid_mom(0:nn+1)  = mom
      grid_f(0:nn+1)    = f
      is_fixed = .false.
      is_fixed(1)  = is_left_fixed
      is_fixed(nn) = is_right_fixed

      call fold_ghosts(nn, is_fixed, grid_mass, grid_mom, grid_f)

      write(error_unit, '(a, i0, a)') "       mirror node ", node, ":       got  expected"
      write(error_unit, '(a, 2f10.4)') "         mass          ", grid_mass(node), mass_exact
      write(error_unit, '(a, 2f10.4)') "         momentum      ", grid_mom(node), mom_exact
      write(error_unit, '(a, 2f10.4)') "         force         ", grid_f(node), f_exact
      call check(error, abs(grid_mass(node) - mass_exact) < tol, "wrong mass at the mirror node")
      if (allocated(error)) return
      call check(error, abs(grid_mom(node) - mom_exact) < tol, "wrong momentum at the mirror node")
      if (allocated(error)) return
      call check(error, abs(grid_f(node) - f_exact) < tol, "wrong force at the mirror node")
      if (allocated(error)) return
      call check(error, abs(grid_mass(other) - mass_other) < tol, "the free end must not be folded")
   end subroutine check_fold

   subroutine test_mirror(error)
      type(error_type), allocatable, intent(out) :: error
      integer,  parameter :: nn = 5
      real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: grid_acc, grid_vel
      logical :: is_fixed(1-N_GHOST:nn+N_GHOST)

      grid_vel = with_ghosts([0.0_wp, 3.0_wp, 9.0_wp, -4.0_wp, 0.0_wp])
      grid_acc = with_ghosts([0.0_wp, 5.0_wp, 9.0_wp, 7.0_wp, 0.0_wp])
      is_fixed = .false.
      is_fixed(1)  = .true.
      is_fixed(nn) = .true.
      call mirror_ghosts(nn, is_fixed, grid_acc, grid_vel)

      write(error_unit, '(a, 2f10.4)') "       left ghost velocity:  got, expected", grid_vel(0), -3.0_wp
      write(error_unit, '(a, 2f10.4)') "       right ghost velocity: got, expected", grid_vel(nn+1), 4.0_wp
      call check(error, abs(grid_vel(0) + 3) < tol .and. abs(grid_acc(0) + 5) < tol, "wrong left ghost")
      if (allocated(error)) return
      call check(error, abs(grid_vel(nn+1) - 4) < tol .and. abs(grid_acc(nn+1) + 7) < tol, "wrong right ghost")
      if (allocated(error)) return
      call check(error, abs(grid_vel(2) - 3) < tol .and. abs(grid_vel(4) + 4) < tol, "the mirror nodes must not change")
   end subroutine test_mirror

   subroutine test_free_ends(error)
      !! No fixed node: nothing may change.
      type(error_type), allocatable, intent(out) :: error
      integer,  parameter :: nn = 5
      real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: a, b, c, a_old, b_old, c_old
      logical :: is_fixed(1-N_GHOST:nn+N_GHOST)

      call random_number(a)
      call random_number(b)
      call random_number(c)
      a_old = a
      b_old = b
      c_old = c
      is_fixed = .false.
      call fold_ghosts(nn, is_fixed, a, b, c)
      call mirror_ghosts(nn, is_fixed, b, c)
      call check(error, all(a == a_old) .and. all(b == b_old) .and. all(c == c_old), "a free end was changed")
   end subroutine test_free_ends

end module test_grid
