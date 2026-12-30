! Tests for grid to particles in 2D. Each test prints what the code returned.
!
! Most use a grid velocity that is linear in x and y, v = v0 + grad*x. Both sets of shape functions reproduce it
! exactly, so the velocity and strain of every particle are known.
module test_g2p_2d
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, grid_2d_t, create_grid, internal_force_plane_strain, &
                      pic_velocity, flip_velocity, update_particle_velocity, update_strain_1d, update_strain_plane_strain, &
                      move_particles, &
                      rotate_stress, particles_2d_t, create_particles, map_to_grid, solve_grid, map_to_particles
   implicit none
   private
   public :: collect_g2p_2d

   real(wp), parameter :: tol = 1.0e-12_wp
   real(wp), parameter :: dt = 0.1_wp
   integer,  parameter :: bases(3) = [BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC]
   integer,  parameter :: np = 100   ! random particles

   real(wp), parameter :: v0(2) = [0.5_wp, -0.3_wp]
   real(wp), parameter :: grad(2, 2) = reshape([0.2_wp, 0.7_wp, 0.4_wp, -0.1_wp], [2, 2])   ! dvx/dx, dvy/dx, dvx/dy, dvy/dy

contains

   subroutine collect_g2p_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(8))
      testsuite = [ &
         new_unittest("G2P 2D, velocities and positions", test_velocity), &
         new_unittest("G2P 2D, strain and volume", test_strain), &
         new_unittest("G2P 2D, small rotation gives no strain", test_rotation), &
         new_unittest("G2P 2D, the stress turns with a spinning block", test_spin), &
         new_unittest("step 2D turns the stress", test_step_turns), &
         new_unittest("rotate_stress, 2D and 3D", test_rotate_3d), &
         new_unittest("G2P 2D, work of the forces is stress times strain", test_work), &
         new_unittest("G2P 2D, a uniform strip strains as in 1D", test_against_1d)]
   end subroutine collect_g2p_2d

   subroutine test_velocity(error)
      !! PIC takes the grid velocity, FLIP adds dt times the acceleration, the blend is in between.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(np, 2), x_new(np, 2), v_old(np, 2), v_pic(np, 2), v_flip(np, 2), v_blend(np, 2), v_grid(np, 2)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         grid%vel = linear_field(grid, v0, grad)
         grid%acc = linear_field(grid, v0, grad)   ! the same field, so FLIP must add dt times it
         v_grid = spread(v0, 1, np) + matmul(xp, transpose(grad))
         call random_number(v_old)

         v_pic = 99.0_wp   ! PIC must not use the old velocity
         call pic_velocity(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, v_pic)
         v_flip = v_old
         call flip_velocity(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%acc, dt, v_flip)
         v_blend = v_old
         call update_particle_velocity(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, grid%acc, dt, &
                                       0.75_wp, v_blend)
         x_new = xp
         call move_particles(grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, x_new)

         write(error_unit, '(a, i0, a, 4es9.2)') "       basis ", bases(b), ", largest errors, PIC, FLIP, blend, position: ", &
            maxval(abs(v_pic - v_grid)), maxval(abs(v_flip - v_old - dt*v_grid)), &
            maxval(abs(v_blend - 0.25_wp*v_grid - 0.75_wp*(v_old + dt*v_grid))), maxval(abs(x_new - xp - dt*v_grid))
         call check(error, all(abs(v_pic - v_grid) < tol), "wrong PIC velocity")
         if (allocated(error)) return
         call check(error, all(abs(v_flip - v_old - dt*v_grid) < tol), "wrong FLIP velocity")
         if (allocated(error)) return
         call check(error, all(abs(v_blend - 0.25_wp*v_grid - 0.75_wp*(v_old + dt*v_grid)) < tol), "wrong blend")
         if (allocated(error)) return
         call check(error, all(abs(x_new - xp - dt*v_grid) < tol), "wrong position")
         if (allocated(error)) return
      end do
   end subroutine test_velocity

   subroutine test_strain(error)
      !! deps = dt*(0.2, -0.1, 0, 0.4 + 0.7, 0, 0) everywhere, and the volume grows by dt*(0.2 - 0.1).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: expected(6) = dt*[0.2_wp, -0.1_wp, 0.0_wp, 1.1_wp, 0.0_wp, 0.0_wp]
      type(grid_2d_t) :: grid
      real(wp) :: xp(np, 2), deps(np, 6), eps(np, 6), volp(np), domega(np)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         grid%vel = linear_field(grid, v0, grad)
         deps = 99.0_wp   ! leftovers from a previous step
         eps  = 1.0_wp    ! the increment must be added to this
         volp = 2.0_wp
         call update_strain_plane_strain(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, deps, eps, volp, domega)

         write(error_unit, '(a, i0, a, 6f8.4)') "       basis ", bases(b), ", deps got      ", deps(1, :)
         write(error_unit, '(a, 6f8.4)')        "                deps expected ", expected
         call check(error, all(abs(deps - spread(expected, 1, np)) < tol), "wrong strain increment")
         if (allocated(error)) return
         call check(error, all(abs(eps - 1.0_wp - deps) < tol), "the increment was not added to the total strain")
         if (allocated(error)) return
         call check(error, all(abs(volp - 2.02_wp) < tol), "wrong volume")
         if (allocated(error)) return
      end do
   end subroutine test_strain

   subroutine test_rotation(error)
      !! Turning at 0.6 rad/s: dvx/dy = -0.6 and dvy/dx = 0.6 cancel.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: turn(2, 2) = reshape([0.0_wp, 0.6_wp, -0.6_wp, 0.0_wp], [2, 2])
      type(grid_2d_t) :: grid
      real(wp) :: xp(np, 2), deps(np, 6), eps(np, 6), volp(np), domega(np)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         grid%vel = linear_field(grid, v0, turn)
         eps  = 0.0_wp
         volp = 1.0_wp
         call update_strain_plane_strain(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, deps, eps, volp, domega)
         write(error_unit, '(a, i0, a, es9.2)') "       basis ", bases(b), ", largest strain ", maxval(abs(deps))
         call check(error, all(abs(deps) < tol), "a rotation must give no strain")
         if (allocated(error)) return
         call check(error, all(abs(domega - 0.6_wp*dt) < tol), "each particle must turn by 0.6 dt, anticlockwise")
         if (allocated(error)) return
         ! And with strain as well: dvx/dy = 0.4 and dvy/dx = 0.7
         grid%vel = linear_field(grid, v0, grad)
         call update_strain_plane_strain(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, deps, eps, volp, domega)
         call check(error, all(abs(domega - 0.5_wp*(0.7_wp - 0.4_wp)*dt) < tol), "wrong angle when the particle also strains")
         if (allocated(error)) return
      end do
   end subroutine test_rotation

   subroutine test_spin(error)
      !! A block with sig_11 = -10, sig_22 = -20 and sig_33 = -5 is spun through 90 degrees in 1000 steps, without strain.
      !! The stresses must swap: -20, -10, -5 and no shear. Halfway, at 45 degrees: -15, -15 and a shear of 5.
      !! Also prints what the small angle formula gives.
      type(error_type), allocatable, intent(out) :: error
      integer,  parameter :: n = 1000
      real(wp), parameter :: angle = 0.5_wp*acos(-1.0_wp)
      real(wp), parameter :: turn(2, 2) = reshape([0.0_wp, 1.0_wp, -1.0_wp, 0.0_wp], [2, 2])
      real(wp), parameter :: centre(2) = [4.0_wp, 4.0_wp]
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: block
      real(wp) :: small(3), old(3), half(6), dw
      integer  :: b, step

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[8, 8], basis=bases(b))
         call create_particles(block, x_min=centre - 1, length=[2.0_wp, 2.0_wp], np=[4, 4], rho=1.0_wp)
         grid%vel = linear_field(grid, -matmul(turn, centre), turn)   ! 1 rad/s about the centre
         block%sig = 0.0_wp
         block%sig(:, 1) = -10.0_wp
         block%sig(:, 2) = -20.0_wp
         block%sig(:, 3) =  -5.0_wp
         small = [-10.0_wp, -20.0_wp, 0.0_wp]
         dw    = angle/n
         do step = 1, n
            call update_strain_plane_strain(block%x, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dw, block%deps, &
                               block%eps, block%vol, block%domega)
            call rotate_stress(block%domega, block%sig)
            call move_particles(grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dw, block%x)
            if (step == n/2) half = block%sig(1, :)
            old   = small
            small = old + dw*[-2*old(3), 2*old(3), old(1) - old(2)]
         end do

         write(error_unit, '(a, i0, a, 3f12.6)') "       basis ", bases(b), ", 11, 22, 12 after 90 degrees: ", &
            block%sig(1, [1, 2, 4])
         write(error_unit, '(a, 3f12.6)') "                small angle formula: ", small
         call check(error, all(abs(half - [-15.0_wp, -15.0_wp, -5.0_wp, 5.0_wp, 0.0_wp, 0.0_wp]) < 1.0e-10_wp), &
                    "wrong stress after 45 degrees")
         if (allocated(error)) return
         call check(error, all(abs(block%sig - spread([-20.0_wp, -10.0_wp, -5.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], 1, block%np)) &
                               < 1.0e-10_wp), "the stresses must swap after 90 degrees")
         if (allocated(error)) return
         call check(error, all(abs(small - [-20.0_wp, -10.0_wp, 0.0_wp]) < 0.05_wp), "the small angle formula must be close")
         if (allocated(error)) return
      end do
   end subroutine test_spin

   subroutine test_step_turns(error)
      !! step_motion itself must turn the stress. One step of a block that spins at 2 rad/s, so heavy that its stress hardly
      !! moves it. Only particles away from the edge are checked: at the edge the grid velocity is not exactly linear.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: spin = 2.0_wp, step_dt = 1.0e-3_wp
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: block
      real(wp) :: expected
      logical  :: is_inner(256)
      integer  :: b, s

      do b = 1, size(bases)
         do s = 1, 2
            call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[10, 10], basis=bases(b))
            call create_particles(block, x_min=[1.0_wp, 1.0_wp], length=[8.0_wp, 8.0_wp], np=[16, 16], rho=1.0e9_wp)
            block%vel(:, 1) = -spin*(block%x(:, 2) - 5)
            block%vel(:, 2) =  spin*(block%x(:, 1) - 5)
            block%sig(:, 1) = -10.0_wp
            block%sig(:, 2) = -20.0_wp
            call map_to_grid(grid, block)
            call solve_grid(grid, step_dt)
            call map_to_particles(grid, block, step_dt, trim(merge("usl ", "musl", s == 1)), 1.0_wp)

            is_inner = all(abs(block%x_start - 5) < 1, dim=2)
            expected = 5*sin(2*spin*step_dt)
            write(error_unit, '(a, i0, a, 2f12.8)') "       basis ", bases(b), ", shear stress, and expected: ", &
               sum(block%sig(:, 4), mask=is_inner)/count(is_inner), expected
            call check(error, count(is_inner) == 16 .and. all(abs(block%sig(:, 4) - expected) < 1.0e-6_wp .or. .not. is_inner), &
                       "step_motion must turn the stress")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_step_turns

   subroutine test_rotate_3d(error)
      !! Every particle gets its own angle. In 3D, about z it must match 2D, and 90 degrees about x takes y to z.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: sig(np, 6), sig_2d(np, 6), sig_3d(np, 6), domega(np), domega_3d(np, 3)

      call random_number(sig)
      call random_number(domega)
      domega_3d       = 0.0_wp
      domega_3d(:, 3) = domega
      sig_2d = sig
      sig_3d = sig
      call rotate_stress(domega, sig_2d)
      call rotate_stress(domega_3d, sig_3d)
      write(error_unit, '(a, 2es9.2)') "       largest change, and difference between 2D and 3D: ", maxval(abs(sig_2d - sig)), &
         maxval(abs(sig_2d - sig_3d))
      call check(error, maxval(abs(sig_2d - sig)) > 0.1_wp .and. all(abs(sig_2d - sig_3d) < tol), "2D and 3D differ")
      if (allocated(error)) return

      domega_3d       = 0.0_wp
      domega_3d(:, 1) = 0.5_wp*acos(-1.0_wp)
      sig_3d = spread([-10.0_wp, -20.0_wp, -5.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], 1, np)
      call rotate_stress(domega_3d, sig_3d)
      call check(error, all(abs(sig_3d - spread([-10.0_wp, -5.0_wp, -20.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], 1, np)) < 1.0e-10_wp), &
                 "90 degrees about x must swap 22 and 33")
   end subroutine test_rotate_3d

   subroutine test_work(error)
      !! With any velocities and stresses, the internal forces do minus the work that goes into the particles:
      !! dt sum_i f_i.v_i = -sum_p V_p sig_p.deps_p. Only true if the shear strain is the engineering one.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(np, 2), deps(np, 6), eps(np, 6), volp(np), domega(np), vol_old(np), sig(np, 6), work_grid, work_p
      integer  :: b, p_i

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         call random_number(grid%vel)
         call random_number(sig)
         call random_number(volp)
         grid%vel = 2*grid%vel - 1
         sig      = 2*sig - 1
         vol_old  = volp
         eps      = 0.0_wp
         call internal_force_plane_strain(xp, volp, sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)
         call update_strain_plane_strain(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, deps, eps, volp, domega)

         work_grid = dt*sum(grid%f*grid%vel)
         work_p    = 0.0_wp
         do p_i = 1, np
            work_p = work_p + vol_old(p_i)*sum(sig(p_i, :)*deps(p_i, :))
         end do
         write(error_unit, '(a, i0, a, f12.8, a, f12.8)') "       basis ", bases(b), ", work: forces ", work_grid, &
            ", particles ", work_p
         call check(error, abs(work_grid + work_p) < tol*np, "the work does not match")
         if (allocated(error)) return
      end do
   end subroutine test_work

   subroutine test_against_1d(error)
      !! Every row of nodes with the same random velocities in x and none in y: each particle must get the 1D strain.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(np, 2), deps(np, 6), eps(np, 6), volp(np), domega(np), deps_1d(np, 6), eps_1d(np, 6), vol_1d(np)
      real(wp), allocatable :: v_row(:)
      integer  :: b, j

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         if (allocated(v_row)) deallocate(v_row)
         allocate(v_row(grid%n_x))
         call random_number(v_row)
         grid%vel = 0.0_wp
         do j = 1, grid%n_y
            grid%vel(1, (j - 1)*grid%n_x + 1:j*grid%n_x) = v_row
         end do
         eps     = 0.0_wp
         eps_1d  = 0.0_wp
         volp    = 1.0_wp
         vol_1d  = 1.0_wp
         call update_strain_plane_strain(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, deps, eps, volp, domega)
         call update_strain_1d(xp(:, 1), grid%x_node_1(1), grid%h, grid%n_x, grid%basis, v_row, dt, deps_1d, eps_1d, vol_1d)
         call check(error, all(abs(deps - deps_1d) < tol) .and. all(abs(volp - vol_1d) < tol), "not the same as in 1D")
         if (allocated(error)) return
      end do
   end subroutine test_against_1d

   subroutine random_case(basis, grid, xp)
      !! Random particles over the whole domain. It does not start at (0, 0), h is not 1, and x and y differ in length.
      integer,         intent(in)  :: basis
      type(grid_2d_t), intent(out) :: grid
      real(wp),        intent(out) :: xp(:,:)
      integer :: p_i

      call create_grid(grid, x_min=[-1.3_wp, 0.4_wp], h=0.37_wp, n_cells=[7, 4], basis=basis)
      call random_number(xp)
      do p_i = 1, size(xp, 1)
         xp(p_i, :) = grid%x_min + xp(p_i, :)*(grid%x_max - grid%x_min)
      end do
   end subroutine random_case

   function linear_field(grid, v_start, gradient) result(field)
      !! v = v_start + gradient*x at every node, ghosts included.
      type(grid_2d_t), intent(in)  :: grid
      real(wp),        intent(in)  :: v_start(2), gradient(2, 2)
      real(wp) :: field(2, grid%nn), x(2)
      integer  :: i, j

      do j = 1, grid%n_y
         do i = 1, grid%n_x
            x = grid%x_node_1 + grid%h*[i - 1, j - 1]
            field(:, (j - 1)*grid%n_x + i) = v_start + matmul(gradient, x)
         end do
      end do
   end function linear_field

end module test_g2p_2d
