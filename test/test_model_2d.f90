! Tests for the 2D set-up and the time step.
module test_model_2d
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, grid_2d_t, particles_2d_t, &
                      create_grid, set_wall, create_particles, disk_points, map_to_grid, solve_grid, map_to_particles, &
                      material_t, create_material, &
                      assign_particles, update_stress, mpm_status_t, MPM_BAD_INPUT, MPM_OUTSIDE_GRID
   implicit none
   private
   public :: collect_model_2d

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)
   integer,  parameter :: bases(2) = [BASIS_LINEAR, BASIS_QUADRATIC]
   character(4), parameter :: schemes(2) = ["usl ", "musl"]

contains

   subroutine collect_model_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(9))
      testsuite = [ &
         new_unittest("create 2D grid, linear", test_linear), &
         new_unittest("create 2D grid, quadratic", test_quadratic), &
         new_unittest("create 2D grid, wrong input", test_wrong_input), &
         new_unittest("create 2D particles", test_create_particles), &
         new_unittest("create 2D particles, two disks", test_disks), &
         new_unittest("step 2D, a collision keeps momentum and is symmetric", test_collision), &
         new_unittest("step 2D, thrown block", test_thrown_block), &
         new_unittest("step 2D, strip with rollers is the 1D column", test_strip), &
         new_unittest("step 2D, a particle that leaves is reported", test_leaves)]
   end subroutine collect_model_2d

   subroutine test_linear(error)
      !! 4 x 3 cells: the 5 x 4 nodes of S10.4, no ghosts.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[4, 3], basis=BASIS_LINEAR)
      call check(error, grid%n_x == 5 .and. grid%n_y == 4 .and. grid%nn == 20, "wrong number of nodes")
      if (allocated(error)) return
      call check(error, all(grid%node_min == [1, 1]) .and. all(grid%node_max == [5, 4]), "wrong ends of the domain")
      if (allocated(error)) return
      call check(error, all(abs(grid%x_node_1) < tol), "node 1 must be at the corner of the domain")
   end subroutine test_linear

   subroutine test_quadratic(error)
      !! The same cells with h = 0.5 from (-1, 2), and a layer of ghosts: 7 x 6 nodes.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid

      call create_grid(grid, x_min=[-1.0_wp, 2.0_wp], h=0.5_wp, n_cells=[4, 3], basis=BASIS_QUADRATIC)
      call check(error, grid%n_x == 7 .and. grid%n_y == 6 .and. grid%nn == 42, "wrong number of nodes")
      if (allocated(error)) return
      call check(error, all(grid%node_min == [2, 2]) .and. all(grid%node_max == [6, 5]), "wrong ends of the domain")
      if (allocated(error)) return
      call check(error, all(abs(grid%x_node_1 - [-1.5_wp, 1.5_wp]) < tol), "wrong position of node 1")
      if (allocated(error)) return
      call check(error, all(abs(grid%x_max - [1.0_wp, 3.5_wp]) < tol), "wrong top right corner")
      if (allocated(error)) return
      call check(error, size(grid%mass) == 42 .and. all(shape(grid%mom) == [2, 42]) .and. all(shape(grid%vel) == [2, 42]), &
                 "wrong array sizes")
      if (allocated(error)) return
      call check(error, all(grid%mass == 0.0_wp) .and. all(grid%mom == 0.0_wp), "the grid must start empty")
   end subroutine test_quadratic

   subroutine test_wrong_input(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t)    :: grid
      type(mpm_status_t) :: status(3)

      call create_grid(grid, [0.0_wp, 0.0_wp], 0.0_wp, [4, 3], BASIS_LINEAR, status(1))
      call create_grid(grid, [0.0_wp, 0.0_wp], 1.0_wp, [4, 0], BASIS_LINEAR, status(2))
      call create_grid(grid, [0.0_wp, 0.0_wp], 1.0_wp, [4, 3], 99, status(3))
      call check(error, all(status%code == MPM_BAD_INPUT), "wrong input must be reported")
   end subroutine test_wrong_input

   subroutine test_create_particles(error)
      !! 2 x 1 from (1, 2) in 4 x 2 particles: 0.5 x 0.5 each.
      type(error_type), allocatable, intent(out) :: error
      type(particles_2d_t) :: block

      call create_particles(block, x_min=[1.0_wp, 2.0_wp], length=[2.0_wp, 1.0_wp], np=[4, 2], rho=3.0_wp)
      call check(error, block%np, 8, "wrong number of particles")
      if (allocated(error)) return
      call check(error, all(abs(block%x(:, 1) - [1.25_wp, 1.75_wp, 2.25_wp, 2.75_wp, 1.25_wp, 1.75_wp, 2.25_wp, 2.75_wp]) < tol), &
                 "wrong positions in x")
      if (allocated(error)) return
      call check(error, all(abs(block%x(1:4, 2) - 2.25_wp) < tol) .and. all(abs(block%x(5:8, 2) - 2.75_wp) < tol), &
                 "wrong positions in y")
      if (allocated(error)) return
      call check(error, all(abs(block%vol - 0.25_wp) < tol) .and. all(abs(block%m - 0.75_wp) < tol), "wrong volume or mass")
   end subroutine test_create_particles

   subroutine test_disks(error)
      !! Area, centre and edge of a disk, and wrong input.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: pi = acos(-1.0_wp), centre(2) = [1.0_wp, -2.0_wp], radius = 0.5_wp, spacing = 0.01_wp
      type(particles_2d_t) :: disk
      type(mpm_status_t)   :: status

      call create_particles(disk, x=disk_points(centre, radius, spacing), vol=spacing**2, rho=2.0_wp)
      call check(error, abs(sum(disk%m) - 2*pi*radius**2) < 0.01_wp*2*pi*radius**2, "wrong mass")
      if (allocated(error)) return
      call check(error, all(abs(sum(disk%x, dim=1)/disk%np - centre) < tol), "wrong centre")
      if (allocated(error)) return
      call check(error, maxval(norm2(disk%x - spread(centre, 1, disk%np), dim=2)) <= radius, "a point outside the disk")
      if (allocated(error)) return
      call create_particles(disk, x=disk_points(centre, radius, spacing), vol=0.0_wp, rho=2.0_wp, status=status)
      call check(error, status%code, MPM_BAD_INPUT, "a volume of zero must be refused")
   end subroutine test_disks

   subroutine test_collision(error)
      !! Two equal disks meet head on. They must bounce back, as mirror images of each other, with no total momentum.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.05_wp, radius = 0.2_wp, spacing = h/2, speed = 0.1_wp, dt = 0.01_wp
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: disks
      type(material_t)     :: materials(1)
      real(wp), allocatable :: x1(:,:), x2(:,:), x_both(:,:)
      integer  :: n, step, b, p_i
      real(wp) :: mirrored

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[24, 12], basis=bases(b))
         x1 = disk_points([0.35_wp, 0.3_wp], radius, spacing)
         x2 = disk_points([0.85_wp, 0.3_wp], radius, spacing)
         n  = size(x1, 1)
         if (allocated(x_both)) deallocate(x_both)
         allocate(x_both(2*n, 2))
         x_both(1:n, :)     = x1
         x_both(n + 1:, :)  = x2
         call create_particles(disks, x=x_both, vol=spacing**2, rho=1.0_wp)
         disks%vel(:n, 1)     = speed
         disks%vel(n + 1:, 1) = -speed
         call create_material(materials(1), linear_elastic_model(G=0.4_wp, nu=0.3_wp))
         call assign_particles(materials, disks%mat)
         do step = 1, 200
            call map_to_grid(grid, disks)
            call solve_grid(grid, dt)
            call map_to_particles(grid, disks, dt, "musl", 1.0_wp)
            call update_stress(materials, disks%deps, INTEGRATION_EULER, disks%sig)
         end do
         call check(error, all(abs(matmul(disks%m, disks%vel)) < 1.0e-12_wp*speed), "total momentum must stay zero")
         if (allocated(error)) return
         call check(error, sum(disks%vel(:n, 1))/n < -0.5_wp*speed, "the disks must bounce back")
         if (allocated(error)) return
         mirrored = 0.0_wp                     ! points are stored row by row, so a row of the second disk runs the other way
         do p_i = 1, n
            mirrored = max(mirrored, minval(abs(disks%x(n + 1:, 1) - (1.2_wp - disks%x(p_i, 1))) + &
                                            abs(disks%x(n + 1:, 2) - disks%x(p_i, 2))))
         end do
         call check(error, mirrored < 1.0e-10_wp, "the disks must stay mirror images")
         if (allocated(error)) return
      end do
   end subroutine test_collision

   subroutine test_thrown_block(error)
      !! A free block thrown sideways under gravity moves without strain. After n steps v = (2, -g n dt), and it has moved
      !! by 2 n dt and -g dt**2 (1 + 2 + ... + n), since each step moves with the velocity at its end.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: g = 10.0_wp, dt = 0.01_wp
      integer,  parameter :: n = 10
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: block
      integer :: b, s, step

      do b = 1, size(bases)
         do s = 1, size(schemes)
            call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[6, 5], basis=bases(b))
            call create_particles(block, x_min=[0.6_wp, 0.9_wp], length=[1.0_wp, 0.8_wp], np=[4, 3], rho=3.0_wp)
            block%vel(:, 1)   = 2.0_wp
            block%f_ext(:, 2) = -block%m*g
            do step = 1, n
               call map_to_grid(grid, block)
               call solve_grid(grid, dt)
               call map_to_particles(grid, block, dt, trim(schemes(s)), 1.0_wp)
            end do
            call check(error, all(abs(block%vel(:, 1) - 2.0_wp) < tol) .and. all(abs(block%vel(:, 2) + g*n*dt) < tol), &
                       "wrong velocity")
            if (allocated(error)) return
            call check(error, all(abs(block%x(:, 1) - block%x_start(:, 1) - 2*n*dt) < tol), "wrong displacement in x")
            if (allocated(error)) return
            call check(error, all(abs(block%x(:, 2) - block%x_start(:, 2) + g*dt**2*n*(n + 1)/2) < tol), &
                       "wrong displacement in y")
            if (allocated(error)) return
            call check(error, all(abs(block%deps) < tol), "a thrown block must not strain")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_thrown_block

   subroutine test_strip(error)
      !! Soil with gravity switched on at once, in 1D and as a strip 3 cells wide with rollers on the sides. Every row of
      !! the strip must do what the 1D particle at that height does, and all the stresses must match.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp, rho = 1.8_wp, gravity = 9.81_wp, G = 5.0e3_wp, nu = 0.3_wp
      integer,  parameter :: n_cells = 6, n_wide = 3, ppc = 2, n_steps = 30   ! half a swing: the largest stress
      real(wp) :: dt, u_1d, worst_u, worst_sig, sig_expected(6)
      type(grid_1d_t)      :: grid_1d
      type(particles_1d_t) :: column
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: strip
      type(material_t)     :: mat_1d(1), mat_2d(1)
      integer :: b, step, p_i, row

      dt = 0.4_wp*h/sqrt(2*G*(1 - nu)/(1 - 2*nu)/rho)

      do b = 1, size(bases)
         call create_grid(grid_1d, x_min=0.0_wp, h=h, n_cells=n_cells+1, basis=bases(b))
         grid_1d%is_fixed(grid_1d%node_min) = .true.
         call create_particles(column, x_left=0.0_wp, length=n_cells*h, np=n_cells*ppc, rho=rho)
         column%f_ext = -column%m*gravity
         call create_material(mat_1d(1), linear_elastic_model(G=G, nu=nu))
         call assign_particles(mat_1d, column%mat)

         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[n_wide, n_cells+1], basis=bases(b))
         call set_wall(grid, "left", "roller")
         call set_wall(grid, "right", "roller")
         call set_wall(grid, "bottom", "fixed")
         call create_particles(strip, x_min=[0.0_wp, 0.0_wp], length=[n_wide*h, n_cells*h], np=[n_wide*ppc, n_cells*ppc], &
                               rho=rho)
         strip%f_ext(:, 2) = -strip%m*gravity
         call create_material(mat_2d(1), linear_elastic_model(G=G, nu=nu))
         call assign_particles(mat_2d, strip%mat)

         do step = 1, n_steps
            call map_to_grid(grid_1d, column)
            call solve_grid(grid_1d, dt)
            call map_to_particles(grid_1d, column, dt, "musl", 1.0_wp)
            call update_stress(mat_1d, column%deps, INTEGRATION_EULER, column%sig)
            call map_to_grid(grid, strip)
            call solve_grid(grid, dt)
            call map_to_particles(grid, strip, dt, "musl", 1.0_wp)
            call update_stress(mat_2d, strip%deps, INTEGRATION_EULER, strip%sig)
         end do

         worst_u   = 0.0_wp
         worst_sig = 0.0_wp
         do p_i = 1, strip%np
            row  = (p_i - 1)/(n_wide*ppc) + 1
            u_1d = column%x(row) - column%x_start(row)
            worst_u = max(worst_u, abs(strip%x(p_i, 1) - strip%x_start(p_i, 1)), &
                          abs(strip%x(p_i, 2) - strip%x_start(p_i, 2) - u_1d))
            ! Up is direction 1 in 1D and direction 2 here
            sig_expected = [column%sig(row, 2), column%sig(row, 1), column%sig(row, 3), 0.0_wp, 0.0_wp, 0.0_wp]
            worst_sig = max(worst_sig, maxval(abs(strip%sig(p_i, :) - sig_expected)))
         end do
         call check(error, minval(column%sig(:, 1)) < -10.0_wp, "nothing happened, so this tests nothing")
         if (allocated(error)) return
         call check(error, worst_u < 1.0e-12_wp, "the strip moves differently from the 1D column")
         if (allocated(error)) return
         call check(error, worst_sig < 1.0e-8_wp, "the stresses differ from the 1D column")
         if (allocated(error)) return
      end do
   end subroutine test_strip

   subroutine test_leaves(error)
      !! Moving at 10 in y only, from 0.3 below the top.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: block
      type(mpm_status_t)   :: status

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[4, 3], basis=BASIS_QUADRATIC)
      call create_particles(block, x_min=[1.0_wp, 1.7_wp], length=[1.0_wp, 1.0_wp], np=[2, 2], rho=1.0_wp)
      block%vel(:, 2) = 10.0_wp
      call map_to_grid(grid, block, status)
      call solve_grid(grid, 0.01_wp)
      call map_to_particles(grid, block, 0.01_wp, "musl", 1.0_wp, status)
      call check(error, .not. status%failed(), "nothing has left yet")
      if (allocated(error)) return
      call map_to_grid(grid, block, status)
      call solve_grid(grid, 0.05_wp)
      call map_to_particles(grid, block, 0.05_wp, "musl", 1.0_wp, status)
      call check(error, status%code, MPM_OUTSIDE_GRID, "a particle left the grid")
      if (allocated(error)) return
      call check(error, status%n_failed == 2 .and. status%p_first == 3, "the top two particles left")
   end subroutine test_leaves

end module test_model_2d
