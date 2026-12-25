! Tests for the 1D set-up and step wrappers.
module test_model_1d
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, linear, quadratic, grid_1d, particles_1d, create_grid, create_particles, step_motion
   implicit none
   private
   public :: collect_model_1d

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_model_1d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(10))
      testsuite = [ &
         new_unittest("create grid", test_create_grid), &
         new_unittest("create particles away from the origin", test_create_particles), &
         new_unittest("step, rigid motion (USL)", test_step_rigid_usl), &
         new_unittest("step, rigid motion (MUSL)", test_step_rigid_musl), &
         new_unittest("step, free fall (USL)", test_step_fall_usl), &
         new_unittest("step, free fall (MUSL)", test_step_fall_musl), &
         new_unittest("step, rigid motion, quadratic (USL)", test_rigid_quadratic_usl), &
         new_unittest("step, rigid motion, quadratic (MUSL)", test_rigid_quadratic_musl), &
         new_unittest("step, free fall, quadratic (USL)", test_fall_quadratic_usl), &
         new_unittest("step, free fall, quadratic (MUSL)", test_fall_quadratic_musl)]
   end subroutine collect_model_1d

   subroutine test_create_grid(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d) :: grid

      call create_grid(grid, x0=-1.0_wp, h=0.5_wp, n_cells=4, basis=quadratic)
      call check(error, grid%nn, 5, "4 cells need 5 nodes")
      if (allocated(error)) return
      call check(error, size(grid%mass) == 5 .and. size(grid%is_fixed) == 5, "wrong array size")
      if (allocated(error)) return
      call check(error, grid%basis, quadratic, "basis was not stored")
      if (allocated(error)) return
      call check(error, .not. any(grid%is_fixed), "nodes must start free")
   end subroutine test_create_grid

   ! Length 2 from x = 1 in 4 particles: centres at 1.25, 1.75, 2.25, 2.75; volume 0.5, mass 3*0.5

   subroutine test_create_particles(error)
      type(error_type), allocatable, intent(out) :: error
      type(particles_1d) :: particles

      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=3.0_wp)
      call check(error, all(abs(particles%x - [1.25_wp, 1.75_wp, 2.25_wp, 2.75_wp]) < tol), "wrong positions")
      if (allocated(error)) return
      call check(error, all(abs(particles%vol - 0.5_wp) < tol), "wrong volumes")
      if (allocated(error)) return
      call check(error, all(abs(particles%m - 1.5_wp) < tol), "wrong masses")
      if (allocated(error)) return
      call check(error, all(particles%v == 0.0_wp) .and. all(particles%sig == 0.0_wp), "must start at rest, stress free")
   end subroutine test_create_particles

   subroutine test_step_rigid_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "usl", linear)
   end subroutine test_step_rigid_usl

   subroutine test_step_rigid_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "musl", linear)
   end subroutine test_step_rigid_musl

   subroutine test_rigid_quadratic_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "usl", quadratic)
   end subroutine test_rigid_quadratic_usl

   subroutine test_rigid_quadratic_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "musl", quadratic)
   end subroutine test_rigid_quadratic_musl

   subroutine test_fall_quadratic_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "usl", quadratic)
   end subroutine test_fall_quadratic_usl

   subroutine test_fall_quadratic_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "musl", quadratic)
   end subroutine test_fall_quadratic_musl

   subroutine check_step_rigid(error, scheme, basis)
      !! A free, stress-free bar moving at speed 2 must just move: 0.2 in a step of 0.1.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: scheme
      integer,      intent(in) :: basis
      type(grid_1d)      :: grid
      type(particles_1d) :: particles

      call create_grid(grid, x0=0.0_wp, h=1.0_wp, n_cells=4, basis=basis)
      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=3.0_wp)
      particles%v = 2.0_wp
      call step_motion(grid, particles, 0.1_wp, scheme, 1.0_wp)

      call check(error, all(abs(particles%x - particles%x_start - 0.2_wp) < tol), "wrong displacement")
      if (allocated(error)) return
      call check(error, all(abs(particles%v - 2.0_wp) < tol), "velocity must not change")
      if (allocated(error)) return
      call check(error, all(abs(particles%eps) < tol), "rigid motion must give no strain")
   end subroutine check_step_rigid

   subroutine test_step_fall_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "usl", linear)
   end subroutine test_step_fall_usl

   subroutine test_step_fall_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "musl", linear)
   end subroutine test_step_fall_musl

   subroutine check_step_fall(error, scheme, basis)
      !! A free bar under gravity falls without strain. From rest, after n steps: v = -g n dt, and
      !! u = -g dt**2 (1 + 2 + ... + n), since each step moves with the velocity at its end.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: scheme
      integer,      intent(in) :: basis
      real(wp), parameter :: g = 10.0_wp, dt = 0.01_wp
      integer,  parameter :: n = 5
      type(grid_1d)      :: grid
      type(particles_1d) :: particles
      integer :: step

      call create_grid(grid, x0=0.0_wp, h=1.0_wp, n_cells=4, basis=basis)
      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=3.0_wp)
      particles%f_ext = -particles%m*g
      do step = 1, n
         call step_motion(grid, particles, dt, scheme, 1.0_wp)
      end do

      call check(error, all(abs(particles%v + g*n*dt) < tol), "wrong velocity")
      if (allocated(error)) return
      call check(error, all(abs(particles%x - particles%x_start + g*dt**2*n*(n + 1)/2) < tol), "wrong displacement")
      if (allocated(error)) return
      call check(error, all(abs(particles%eps) < tol), "free fall must give no strain")
   end subroutine check_step_fall

end module test_model_1d
