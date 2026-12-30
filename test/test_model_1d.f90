! Tests for the 1D set-up and step wrappers.
module test_model_1d
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, &
                      create_grid, create_particles, map_to_grid, solve_grid, map_to_particles, &
                      material_t, create_material, assign_particles, update_stress
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   implicit none
   private
   public :: collect_model_1d

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_model_1d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(13))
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
         new_unittest("step, free fall, quadratic (MUSL)", test_fall_quadratic_musl), &
         new_unittest("step, quadratic, fixed wall stays still", test_wall_still), &
         new_unittest("vibrating bar, quadratic, finer grid is better", test_bar_refined), &
         new_unittest("vibrating bar, quadratic, crossing cells", test_bar_crossing)]
   end subroutine collect_model_1d

   subroutine test_create_grid(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t) :: grid

      call create_grid(grid, x_min=-1.0_wp, h=0.5_wp, n_cells=4, basis=BASIS_QUADRATIC)
      call check(error, grid%nn, 7, "4 cells need 5 nodes and 2 ghosts")
      if (allocated(error)) return
      call check(error, abs(grid%x_node_1 + 1.5_wp) < tol .and. abs(grid%x_max - 1.0_wp) < tol, "wrong ends")
      if (allocated(error)) return
      call check(error, grid%node_min == 2 .and. grid%node_max == 6, "wrong nodes at the ends of the domain")
      if (allocated(error)) return
      call check(error, all(grid%ghost == [1, 7]) .and. all(grid%wall == [2, 6]) .and. all(grid%mirror == [3, 5]), &
                 "wrong ghost, wall or mirror nodes")
      if (allocated(error)) return
      call check(error, lbound(grid%mass, 1) == 1 .and. ubound(grid%mass, 1) == 7, &
                 "wrong array bounds")
      if (allocated(error)) return
      call check(error, grid%basis, BASIS_QUADRATIC, "basis was not stored")
      if (allocated(error)) return
      call check(error, .not. any(grid%is_fixed), "nodes must start free")
      if (allocated(error)) return

      call create_grid(grid, x_min=-1.0_wp, h=0.5_wp, n_cells=4, basis=BASIS_LINEAR)
      call check(error, grid%nn == 5 .and. size(grid%ghost) == 0 .and. grid%node_min == 1 .and. grid%node_max == 5, &
                 "a linear grid needs no ghosts")
   end subroutine test_create_grid

   ! Length 2 from x = 1 in 4 particles: centres at 1.25, 1.75, 2.25, 2.75; volume 0.5, mass 3*0.5

   subroutine test_create_particles(error)
      type(error_type), allocatable, intent(out) :: error
      type(particles_1d_t) :: particles

      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=3.0_wp)
      call check(error, all(abs(particles%x - [1.25_wp, 1.75_wp, 2.25_wp, 2.75_wp]) < tol), "wrong positions")
      if (allocated(error)) return
      call check(error, all(abs(particles%vol - 0.5_wp) < tol), "wrong volumes")
      if (allocated(error)) return
      call check(error, all(abs(particles%m - 1.5_wp) < tol), "wrong masses")
      if (allocated(error)) return
      call check(error, all(particles%vel == 0.0_wp) .and. all(particles%sig == 0.0_wp), "must start at rest, stress free")
   end subroutine test_create_particles

   subroutine test_step_rigid_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "usl", BASIS_LINEAR)
   end subroutine test_step_rigid_usl

   subroutine test_step_rigid_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "musl", BASIS_LINEAR)
   end subroutine test_step_rigid_musl

   subroutine test_rigid_quadratic_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "usl", BASIS_QUADRATIC)
   end subroutine test_rigid_quadratic_usl

   subroutine test_rigid_quadratic_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_rigid(error, "musl", BASIS_QUADRATIC)
   end subroutine test_rigid_quadratic_musl

   subroutine test_fall_quadratic_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "usl", BASIS_QUADRATIC)
   end subroutine test_fall_quadratic_usl

   subroutine test_fall_quadratic_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "musl", BASIS_QUADRATIC)
   end subroutine test_fall_quadratic_musl

   subroutine check_step_rigid(error, scheme, basis)
      !! A free, stress-free bar moving at speed 2 must just move: 0.2 in a step of 0.1.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: scheme
      integer,      intent(in) :: basis
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles

      call create_grid(grid, x_min=0.0_wp, h=1.0_wp, n_cells=4, basis=basis)
      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=3.0_wp)
      particles%vel = 2.0_wp
      call map_to_grid(grid, particles)
      call solve_grid(grid, 0.1_wp)
      call map_to_particles(grid, particles, 0.1_wp, scheme, 1.0_wp)

      call check(error, all(abs(particles%x - particles%x_start - 0.2_wp) < tol), "wrong displacement")
      if (allocated(error)) return
      call check(error, all(abs(particles%vel - 2.0_wp) < tol), "velocity must not change")
      if (allocated(error)) return
      call check(error, all(abs(particles%deps) < tol), "rigid motion must give no strain")
   end subroutine check_step_rigid

   subroutine test_step_fall_usl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "usl", BASIS_LINEAR)
   end subroutine test_step_fall_usl

   subroutine test_step_fall_musl(error)
      type(error_type), allocatable, intent(out) :: error
      call check_step_fall(error, "musl", BASIS_LINEAR)
   end subroutine test_step_fall_musl

   subroutine check_step_fall(error, scheme, basis)
      !! A free bar under gravity falls without strain. From rest, after n steps: v = -g n dt, and
      !! u = -g dt**2 (1 + 2 + ... + n), since each step moves with the velocity at its end.
      type(error_type), allocatable, intent(out) :: error
      character(*), intent(in) :: scheme
      integer,      intent(in) :: basis
      real(wp), parameter :: g = 10.0_wp, dt = 0.01_wp
      integer,  parameter :: n = 5
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      integer :: step

      call create_grid(grid, x_min=0.0_wp, h=1.0_wp, n_cells=4, basis=basis)
      call create_particles(particles, x_left=1.0_wp, length=2.0_wp, np=4, rho=3.0_wp)
      particles%f_ext = -particles%m*g
      do step = 1, n
         call map_to_grid(grid, particles)
         call solve_grid(grid, dt)
         call map_to_particles(grid, particles, dt, scheme, 1.0_wp)
      end do

      call check(error, all(abs(particles%vel + g*n*dt) < tol), "wrong velocity")
      if (allocated(error)) return
      call check(error, all(abs(particles%x - particles%x_start + g*dt**2*n*(n + 1)/2) < tol), "wrong displacement")
      if (allocated(error)) return
      call check(error, all(abs(particles%deps) < tol), "free fall must give no strain")
   end subroutine check_step_fall

   subroutine test_wall_still(error)
      !! Particles right up to a fixed wall at x = 0. The velocity there must be zero: 1/8 of the ghost (node 1), 3/4 of
      !! the wall node (2) and 1/8 of the mirror node (3).
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: particles
      real(wp) :: v_wall

      call create_grid(grid, x_min=0.0_wp, h=1.0_wp, n_cells=4, basis=BASIS_QUADRATIC)
      grid%is_fixed(grid%node_min) = .true.
      call create_particles(particles, x_left=0.0_wp, length=3.0_wp, np=6, rho=3.0_wp)
      particles%vel = 2.0_wp
      call map_to_grid(grid, particles)
      call solve_grid(grid, 0.01_wp)
      call map_to_particles(grid, particles, 0.01_wp, "musl", 1.0_wp)

      v_wall = (grid%vel(1) + 6*grid%vel(2) + grid%vel(3))/8
      call check(error, abs(grid%vel(3)) > 0.1_wp, "the first node inside must move")
      if (allocated(error)) return
      call check(error, abs(v_wall) < tol, "the wall moves")
   end subroutine test_wall_still

   subroutine test_bar_refined(error)
      !! Halving the cell size must divide the error by about 4 (second order).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: error_10, error_20
      integer  :: n_crossings

      call run_vibrating_bar(BASIS_QUADRATIC, 10, 0.1_wp, error_10, n_crossings)
      call run_vibrating_bar(BASIS_QUADRATIC, 20, 0.1_wp, error_20, n_crossings)

      call check(error, error_20 < 0.04_wp, "tip error above 4% with 20 cells")
      if (allocated(error)) return
      call check(error, error_10/error_20 > 3.5_wp, "error must drop by about 4 when the cells are halved")
   end subroutine test_bar_refined

   subroutine test_bar_crossing(error)
      !! Large motion, where particles change cell. Linear shape functions give a tip error of 34% here.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: tip_error
      integer  :: n_crossings

      call run_vibrating_bar(BASIS_QUADRATIC, 20, 0.5_wp, tip_error, n_crossings)

      call check(error, n_crossings > 0, "no particle changed cell, so this tests nothing")
      if (allocated(error)) return
      call check(error, tip_error < 0.06_wp, "tip error above 6%")
   end subroutine test_bar_crossing

   subroutine run_vibrating_bar(basis, n_cells_bar, v0, tip_error, n_crossings)
      !! Bar of length 1, fixed at the left, free at the right, for 3.25 periods with 2 particles per cell.
      !! Exact for small strain: u(x, t) = v0/omega sin(pi x/2) sin(omega t), with omega = pi c/2.
      integer,  intent(in)  :: basis
      integer,  intent(in)  :: n_cells_bar
      real(wp), intent(in)  :: v0            !! starting velocity of the free end
      real(wp), intent(out) :: tip_error     !! largest error of the last particle, as a fraction of v0/omega
      integer,  intent(out) :: n_crossings   !! number of times a particle changed cell

      real(wp), parameter :: pi = acos(-1.0_wp), young = 100.0_wp, rho = 1.0_wp
      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: bar
      type(material_t) :: materials(1)
      integer, allocatable :: cell(:), cell_old(:)
      real(wp) :: h, c, omega, dt, x_tip, u_exact
      integer  :: step, n_steps

      h       = 1.0_wp/n_cells_bar
      c       = sqrt(young/rho)
      omega   = pi*c/2
      dt      = 0.5_wp*h/c
      n_steps = nint(3.25_wp*(2*pi/omega)/dt)

      call create_grid(grid, x_min=0.0_wp, h=h, n_cells=n_cells_bar + n_cells_bar/2, basis=basis)
      grid%is_fixed(grid%node_min) = .true.
      call create_particles(bar, x_left=0.0_wp, length=1.0_wp, np=2*n_cells_bar, rho=rho)
      bar%vel = v0*sin(pi*bar%x/2)
      ! Poisson's ratio 0 and G = young/2: Hooke's law with Young's modulus
      call create_material(materials(1), linear_elastic_model(G=young/2, nu=0.0_wp))
      call assign_particles(materials, bar%mat)
      x_tip = bar%x_start(bar%np)

      tip_error   = 0
      n_crossings = 0
      allocate(cell(bar%np), cell_old(bar%np))
      cell_old = floor(bar%x/h)
      do step = 1, n_steps
         call map_to_grid(grid, bar)
         call solve_grid(grid, dt)
         call map_to_particles(grid, bar, dt, "musl", 1.0_wp)
         call update_stress(materials, bar%deps, INTEGRATION_EULER, bar%sig)

         u_exact   = v0/omega*sin(pi*x_tip/2)*sin(omega*step*dt)
         tip_error = max(tip_error, abs(bar%x(bar%np) - x_tip - u_exact)/(v0/omega))

         cell        = floor(bar%x/h)
         n_crossings = n_crossings + count(cell /= cell_old)
         cell_old    = cell
      end do
   end subroutine run_vibrating_bar

end module test_model_1d
