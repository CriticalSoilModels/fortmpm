! Tests for errors: each one gives its code and a message, and good calls give MPM_OK.
module test_status
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use fortmpm, only: wp, BASIS_LINEAR, mpm_status_t, MPM_OK, MPM_BAD_INPUT, MPM_OUTSIDE_GRID, is_inside, &
                      grid_1d_t, particles_1d_t, create_grid, create_particles, map_to_grid, solve_grid, map_to_particles
   implicit none
   private
   public :: collect_status

contains

   subroutine collect_status(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("wrong set-up input is reported", test_set_up), &
         new_unittest("good step, and a used status is reset", test_good_step), &
         new_unittest("particles that leave the grid", test_leave), &
         new_unittest("NaN position", test_nan), &
         new_unittest("wrong scheme changes nothing", test_scheme)]
   end subroutine collect_status

   subroutine small_model(grid, particles)
      !! Four particles between x = 1 and x = 3, on a grid from 0 to 4.
      type(grid_1d_t),      intent(out) :: grid
      type(particles_1d_t), intent(out) :: particles

      call create_grid(grid, x_min=0.0_wp, h=1.0_wp, n_cells=4, basis=BASIS_LINEAR)
      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=1.0_wp)
   end subroutine small_model

   subroutine test_set_up(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      type(mpm_status_t)   :: status(6)
      integer :: i

      call create_grid(grid, 0.0_wp, 0.0_wp, 4, BASIS_LINEAR, status(1))
      call create_grid(grid, 0.0_wp, 1.0_wp, 0, BASIS_LINEAR, status(2))
      call create_grid(grid, 0.0_wp, 1.0_wp, 4, 99, status(3))
      call create_particles(particles, 0.0_wp, -1.0_wp, 4, 1.0_wp, status(4))
      call create_particles(particles, 0.0_wp, 1.0_wp, 0, 1.0_wp, status(5))
      call create_particles(particles, 0.0_wp, 1.0_wp, 4, 0.0_wp, status(6))
      do i = 1, size(status)
         call check(error, status(i)%code, MPM_BAD_INPUT, "wrong input was accepted")
         if (allocated(error)) return
         call check(error, status(i)%failed() .and. len_trim(status(i)%message) > 0, "an error needs a message")
         if (allocated(error)) return
      end do
      call check(error, trim(status(3)%message), "create_grid: basis must be BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC")
   end subroutine test_set_up

   subroutine test_good_step(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      type(mpm_status_t)   :: status

      call create_grid(grid, 0.0_wp, 0.0_wp, 4, BASIS_LINEAR, status)   ! an error, to be cleared by the next call
      call small_model(grid, particles)
      call map_to_grid(grid, particles, status)
      call solve_grid(grid, 0.1_wp)
      call map_to_particles(grid, particles, 0.1_wp, "musl", 1.0_wp, status)
      call check(error, .not. status%failed() .and. status%code == MPM_OK .and. status%n_failed == 0 .and. &
                        status%message == "", "a good step must give a clean status")
   end subroutine test_good_step

   subroutine test_leave(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      type(mpm_status_t)   :: status
      real(wp) :: x(4)

      ! At speed 1, particles 3 (x = 2.25) and 4 (x = 2.75) pass x = 4 in a step of 1.9
      call small_model(grid, particles)
      particles%vel = 1.0_wp
      call map_to_grid(grid, particles, status)
      call solve_grid(grid, 1.9_wp)
      call map_to_particles(grid, particles, 1.9_wp, "usl", 1.0_wp, status)
      call check(error, status%code == MPM_OUTSIDE_GRID .and. status%n_failed == 2 .and. status%p_first == 3, &
                 trim(status%message))
      if (allocated(error)) return
      call check(error, trim(status%message), "map_to_particles: particle 3 left the grid (2 in total)")
      if (allocated(error)) return

      ! The next step must refuse to start, and move nothing
      x = particles%x
      call map_to_grid(grid, particles, status)
      call check(error, status%code == MPM_OUTSIDE_GRID .and. all(particles%x == x), "must refuse to start")
   end subroutine test_leave

   subroutine test_nan(error)
      !! NaN fails every comparison, so it must not count as inside.
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      type(mpm_status_t)   :: status
      real(wp) :: nan

      nan = ieee_value(1.0_wp, ieee_quiet_nan)
      call check(error, .not. is_inside(nan, 0.0_wp, 4.0_wp), "NaN is not inside")
      if (allocated(error)) return

      call small_model(grid, particles)
      particles%sig(2, 1) = nan          ! a stress that blew up reaches the positions through the grid
      call map_to_grid(grid, particles, status)
      call solve_grid(grid, 0.1_wp)
      call map_to_particles(grid, particles, 0.1_wp, "usl", 1.0_wp, status)
      call check(error, status%code, MPM_OUTSIDE_GRID, "a NaN position must be reported")
   end subroutine test_nan

   subroutine test_scheme(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      type(mpm_status_t)   :: status
      real(wp) :: x(4)

      call small_model(grid, particles)
      particles%vel = 1.0_wp
      x = particles%x
      call map_to_grid(grid, particles, status)
      call solve_grid(grid, 0.1_wp)
      call map_to_particles(grid, particles, 0.1_wp, "wrong", 1.0_wp, status)
      call check(error, status%code == MPM_BAD_INPUT .and. all(particles%x == x), trim(status%message))
   end subroutine test_scheme

end module test_status
