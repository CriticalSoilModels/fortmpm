! Tests for the 2D grid update and the walls.
module test_grid_2d
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, MAX_SHP, grid_2d_t, create_grid, set_wall, particles_to_grid, &
                      internal_force_plane_strain, fold_ghosts, update_grid, mirror_ghosts, shape_functions_2d, mpm_status_t, MPM_BAD_INPUT
   implicit none
   private
   public :: collect_grid_2d

   real(wp), parameter :: tol = 1.0e-10_wp
   real(wp), parameter :: dt = 0.01_wp
   integer,  parameter :: bases(2) = [BASIS_LINEAR, BASIS_QUADRATIC]
   integer,  parameter :: np = 100   ! random particles

contains

   subroutine collect_grid_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("grid update 2D, by hand", test_update), &
         new_unittest("grid update 2D, open sides keep the momentum", test_open), &
         new_unittest("walls 2D, rollers are planes of symmetry", test_symmetry), &
         new_unittest("walls 2D, velocity at a fixed and a roller wall", test_wall_velocity), &
         new_unittest("walls 2D, wrong input", test_wrong_input)]
   end subroutine collect_grid_2d

   subroutine test_update(error)
      !! dt = 0.1. Node 1 is free, node 2 fixed in x only, node 3 fixed in both, node 4 empty.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: acc_x(4) = [5.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], vel_x(4) = [3.5_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      real(wp), parameter :: acc_y(4) = [-10.0_wp, -10.0_wp, 0.0_wp, 0.0_wp], vel_y(4) = [1.0_wp, 1.0_wp, 0.0_wp, 0.0_wp]
      real(wp) :: mass(4), mom(2, 4), f(2, 4), acc(2, 4), vel(2, 4)
      logical  :: is_fixed(2, 4)

      mass = [2.0_wp, 2.0_wp, 2.0_wp, 0.0_wp]
      mom(1, :) = 6.0_wp
      mom(2, :) = 4.0_wp
      f(1, :) = 10.0_wp
      f(2, :) = -20.0_wp
      is_fixed = .false.
      is_fixed(1, 2) = .true.
      is_fixed(:, 3) = .true.
      acc = 99.0_wp   ! leftovers from a previous step
      vel = 99.0_wp
      call update_grid(4, mass, mom, f, 0.1_wp, is_fixed, 1.0e-10_wp, acc, vel)

      write(error_unit, '(a, 4f8.3, a, 4f8.3)') "       v_x: got ", vel(1, :), "  expected ", vel_x
      write(error_unit, '(a, 4f8.3, a, 4f8.3)') "       v_y: got ", vel(2, :), "  expected ", vel_y
      call check(error, all(abs(acc(1, :) - acc_x) < tol) .and. all(abs(acc(2, :) - acc_y) < tol), "wrong acceleration")
      if (allocated(error)) return
      call check(error, all(abs(vel(1, :) - vel_x) < tol) .and. all(abs(vel(2, :) - vel_y) < tol), "wrong velocity")
   end subroutine test_update

   subroutine test_open(error)
      !! Internal forces only and no walls: the total momentum must not change, and the ghosts must not be folded.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), mp(np), vp(2, np), volp(np), sig(6, np), before(2), after(2)
      integer  :: b

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[4, 3], basis=bases(b))
         grid%min_mass = 0.0_wp   ! nodes that count as empty would lose their momentum
         call random_soil(grid, xp, mp, vp, volp, sig)
         call grid_step(grid, xp, mp, vp, volp, sig)
         before = matmul(vp, mp)
         after  = matmul(grid%vel, grid%mass)
         write(error_unit, '(a, i0, a, 2f11.6, a, 2f11.6)') "       basis ", bases(b), ", momentum before ", before, &
            ", after ", after
         call check(error, all(abs(after - before) < tol), "the momentum changed")
         if (allocated(error)) return
      end do
   end subroutine test_open

   subroutine test_symmetry(error)
      !! Soil in a domain of 4 x 3 cells with rollers on the left and at the bottom, against the full problem: 8 x 6 cells,
      !! no walls, and the soil mirrored in x, in y and in both. The nodes they share, ghosts included, must move the same.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp
      type(grid_2d_t) :: quarter, full
      real(wp) :: xp(2, np), mp(np), vp(2, np), volp(np), sig(6, np)
      real(wp) :: xp_4(2, 4*np), mp_4(4*np), vp_4(2, 4*np), volp_4(4*np), sig_4(6, 4*np)
      real(wp) :: flip(2), worst, largest
      integer  :: b, c, i, j, p_i, k, n_q, n_f

      do b = 1, size(bases)
         call create_grid(quarter, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[4, 3], basis=bases(b))
         call set_wall(quarter, "left", "roller")
         call set_wall(quarter, "bottom", "roller")
         call create_grid(full, x_min=[-4*h, -3*h], h=h, n_cells=[8, 6], basis=bases(b))
         call random_soil(quarter, xp, mp, vp, volp, sig)

         do c = 1, 4
            flip = [merge(-1.0_wp, 1.0_wp, c == 2 .or. c == 4), merge(-1.0_wp, 1.0_wp, c > 2)]
            do p_i = 1, np
               k = (c - 1)*np + p_i
               xp_4(:, k)  = flip*xp(:, p_i)
               vp_4(:, k)  = flip*vp(:, p_i)
               mp_4(k)     = mp(p_i)
               volp_4(k)   = volp(p_i)
               sig_4(:, k) = sig(:, p_i)
               sig_4(4, k) = flip(1)*flip(2)*sig(4, p_i)   ! the shear changes sign in a mirror
            end do
         end do

         call grid_step(quarter, xp, mp, vp, volp, sig)
         call grid_step(full, xp_4, mp_4, vp_4, volp_4, sig_4)

         worst   = 0.0_wp
         largest = maxval(abs(full%vel))
         do j = 1, quarter%n_y
            do i = 1, quarter%n_x
               n_q = (j - 1)*quarter%n_x + i
               n_f = (j + 3 - 1)*full%n_x + i + 4
               worst = max(worst, maxval(abs(quarter%vel(:, n_q) - full%vel(:, n_f))))
            end do
         end do
         write(error_unit, '(a, i0, a, es9.2, a, es9.2)') "       basis ", bases(b), ", largest velocity ", largest, &
            ", largest difference ", worst
         call check(error, worst < tol*largest, "a roller is not a plane of symmetry")
         if (allocated(error)) return
      end do
   end subroutine test_symmetry

   subroutine test_wall_velocity(error)
      !! Roller on the left, fixed at the bottom. Between the nodes too, the soil at the left wall may only slide up or
      !! down, and the soil at the bottom may not move at all.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), mp(np), vp(2, np), volp(np), sig(6, np), v_left(2), v_bottom(2), largest
      real(wp) :: through, along, bottom
      integer  :: b, k

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[4, 3], basis=bases(b))
         call set_wall(grid, "left", "roller")
         call set_wall(grid, "bottom", "fixed")
         call random_soil(grid, xp, mp, vp, volp, sig)
         call grid_step(grid, xp, mp, vp, volp, sig)

         through = 0.0_wp
         along   = 0.0_wp
         bottom  = 0.0_wp
         do k = 0, 20
            v_left   = velocity_at(grid, [0.0_wp, 1.5_wp*k/20])
            v_bottom = velocity_at(grid, [2.0_wp*k/20, 0.0_wp])
            through  = max(through, abs(v_left(1)))
            along    = max(along, abs(v_left(2)))
            bottom   = max(bottom, maxval(abs(v_bottom)))
         end do
         largest = maxval(abs(grid%vel))
         write(error_unit, '(a, i0, a, es9.2, a, es9.2, a, es9.2)') "       basis ", bases(b), ", left wall: through ", through, &
            ", along ", along, "; bottom: ", bottom
         call check(error, through < tol*largest, "soil moves through the roller wall")
         if (allocated(error)) return
         call check(error, along > 1.0e-3_wp, "soil must slide along the roller wall")
         if (allocated(error)) return
         call check(error, bottom < tol*largest, "soil moves at the fixed wall")
         if (allocated(error)) return
      end do
   end subroutine test_wall_velocity

   subroutine test_wrong_input(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t)    :: grid
      type(mpm_status_t) :: status(2)

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[4, 3], basis=BASIS_LINEAR)
      call set_wall(grid, "front", "fixed", status(1))
      call set_wall(grid, "left", "sticky", status(2))
      call check(error, all(status%code == MPM_BAD_INPUT), "wrong input must be reported")
      if (allocated(error)) return
      call check(error, .not. any(grid%is_fixed), "wrong input must not make a wall")
   end subroutine test_wrong_input

   subroutine random_soil(grid, xp, mp, vp, volp, sig)
      !! Random particles over the whole domain, with random stresses.
      type(grid_2d_t), intent(in)  :: grid
      real(wp),        intent(out) :: xp(:,:), mp(:), vp(:,:), volp(:), sig(:,:)
      integer :: p_i

      call random_number(xp)
      call random_number(mp)
      call random_number(vp)
      call random_number(volp)
      call random_number(sig)
      do p_i = 1, size(mp)
         xp(:, p_i) = grid%x_min + xp(:, p_i)*(grid%x_max - grid%x_min)
      end do
      mp  = mp + 0.1_wp
      vp  = 2*vp - 1
      sig = 2*sig - 1
   end subroutine random_soil

   subroutine grid_step(grid, xp, mp, vp, volp, sig)
      !! From particles to the new grid velocity, the way a time step does it.
      type(grid_2d_t), intent(inout) :: grid
      real(wp),        intent(in)    :: xp(:,:), mp(:), vp(:,:), volp(:), sig(:,:)

      call particles_to_grid(xp, mp, vp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%mass, grid%mom)
      call internal_force_plane_strain(xp, volp, sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)
      call fold_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%mass, grid%mom, grid%f)
      call update_grid(grid%nn, grid%mass, grid%mom, grid%f, dt, grid%is_fixed, grid%min_mass, grid%acc, grid%vel)
      call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%acc, grid%vel)
   end subroutine grid_step

   function velocity_at(grid, x) result(v)
      type(grid_2d_t), intent(in) :: grid
      real(wp),        intent(in) :: x(2)
      real(wp) :: v(2), shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      integer  :: node(MAX_SHP**2), n_node, a

      call shape_functions_2d(x, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, n_node, node, shp, dshp)
      v = 0.0_wp
      do a = 1, n_node
         v = v + shp(a)*grid%vel(:, node(a))
      end do
   end function velocity_at

end module test_grid_2d
