! Tests for 2D axisymmetric MPM: ring volumes, hoop strain, radial internal force, virtual work and cylindrical column.
module test_axisymmetric
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, GEOM_AXISYMMETRIC, PI, &
                      grid_1d_t, particles_1d_t, grid_2d_t, particles_2d_t, &
                      create_grid, set_wall, create_particles, create_particles_axisymmetric, &
                      map_to_grid, solve_grid, map_to_particles, &
                      internal_force_axisymmetric, update_strain_axisymmetric, fold_ghosts, mirror_ghosts, &
                      material_t, create_material, assign_particles, update_stress, mpm_status_t, MPM_BAD_INPUT
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   implicit none
   private
   public :: collect_axisymmetric

   real(wp), parameter :: tol = 1.0e-11_wp
   integer,  parameter :: bases(3) = [BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC]

contains

   subroutine collect_axisymmetric(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(7))
      testsuite = [ &
         new_unittest("axisymmetric particles: ring volumes, mass and input checks", test_create_axisymmetric), &
         new_unittest("axisymmetric strain: uniform radial and axial expansion", test_strain_uniform_expansion), &
         new_unittest("axisymmetric strain: spatially varying hoop strain, shear and spin", test_strain_hoop_and_shear), &
         new_unittest("axisymmetric internal force: one particle by hand", test_force_one_particle), &
         new_unittest("axisymmetric internal force: hydrostatic pressure balance", test_force_hydrostatic_balance), &
         new_unittest("axisymmetric virtual work identity (including r = 0 ghosts)", test_virtual_work_identity), &
         new_unittest("axisymmetric cylindrical column matches 1D column", test_cylindrical_column_matches_1d)]
   end subroutine collect_axisymmetric

   subroutine test_create_axisymmetric(error)
      !! Total volume of midpoint rings equals exact pi*(R2^2 - R1^2)*H for solid and hollow cylinders.
      type(error_type), allocatable, intent(out) :: error
      type(particles_2d_t) :: solid, hollow, bad
      type(mpm_status_t)   :: status
      real(wp) :: expected_vol

      call create_particles_axisymmetric(solid, x_min=[0.0_wp, 0.0_wp], length=[2.0_wp, 3.0_wp], np=[8, 12], rho=1.8_wp)
      expected_vol = PI * 2.0_wp**2 * 3.0_wp
      write(error_unit, '(a, 2f12.6)') "       solid cylinder vol got / expected: ", sum(solid%vol), expected_vol
      call check(error, solid%geometry == GEOM_AXISYMMETRIC, "geometry must be GEOM_AXISYMMETRIC")
      if (allocated(error)) return
      call check(error, abs(sum(solid%vol) - expected_vol) < tol, "wrong total volume for solid cylinder")
      if (allocated(error)) return
      call check(error, abs(sum(solid%m) - 1.8_wp*expected_vol) < tol, "wrong total mass for solid cylinder")
      if (allocated(error)) return

      call create_particles_axisymmetric(hollow, x_min=[1.0_wp, 0.5_wp], length=[2.0_wp, 2.0_wp], np=[4, 5], rho=2.0_wp)
      expected_vol = PI * (3.0_wp**2 - 1.0_wp**2) * 2.0_wp
      write(error_unit, '(a, 2f12.6)') "       hollow cylinder vol got / expected:", sum(hollow%vol), expected_vol
      call check(error, abs(sum(hollow%vol) - expected_vol) < tol, "wrong total volume for hollow cylinder")
      if (allocated(error)) return
      call check(error, abs(sum(hollow%m) - 2.0_wp*expected_vol) < tol, "wrong total mass for hollow cylinder")
      if (allocated(error)) return

      call create_particles_axisymmetric(bad, x_min=[-0.1_wp, 0.0_wp], length=[1.0_wp, 1.0_wp], np=[2, 2], rho=1.0_wp, &
                                         status=status)
      call check(error, status%code == MPM_BAD_INPUT, "negative r_min must fail with MPM_BAD_INPUT")
   end subroutine test_create_axisymmetric

   subroutine test_strain_uniform_expansion(error)
      !! v_r = alpha*r, v_z = beta*z gives uniform deps = dt*[alpha, beta, alpha, 0, 0, 0] and vol*(1 + (2*alpha + beta)*dt).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: alpha = 0.3_wp, beta = -0.15_wp, dt = 0.1_wp
      real(wp), parameter :: expected(6) = dt*[alpha, beta, alpha, 0.0_wp, 0.0_wp, 0.0_wp]
      type(grid_2d_t) :: grid
      real(wp), allocatable :: xp(:,:), deps(:,:), eps(:,:), volp(:), domega(:)
      integer :: b, n_p

      n_p = 40
      allocate(xp(2, n_p), deps(6, n_p), eps(6, n_p), volp(n_p), domega(n_p))

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[6, 4], basis=bases(b))
         call fill_linear_vel(grid, [0.0_wp, 0.0_wp], reshape([alpha, 0.0_wp, 0.0_wp, beta], [2, 2]))
         call sample_points(xp, [0.05_wp, 0.05_wp], [2.95_wp, 1.95_wp])

         deps = 99.0_wp
         eps  = 1.0_wp
         volp = 2.0_wp
         call update_strain_axisymmetric(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, &
                                         deps, eps, volp, domega)

         write(error_unit, '(a, i0, a, 6f8.4)') "       basis ", bases(b), ", deps got      ", deps(:, 1)
         write(error_unit, '(a, 6f8.4)')        "                deps expected ", expected
         call check(error, all(abs(deps - spread(expected, 2, n_p)) < tol), "wrong strain increment")
         if (allocated(error)) return
         call check(error, all(abs(eps - (1.0_wp + deps)) < tol), "deps was not added to eps")
         if (allocated(error)) return
         call check(error, all(abs(domega) < tol), "pure expansion must give zero spin")
         if (allocated(error)) return
         call check(error, all(abs(volp - 2.0_wp*(1.0_wp + (2.0_wp*alpha + beta)*dt)) < tol), "wrong axisymmetric volume update")
         if (allocated(error)) return
      end do
   end subroutine test_strain_uniform_expansion

   subroutine test_strain_hoop_and_shear(error)
      !! General linear velocity v_r = v0 + a*r + b*z, v_z = c*r + d*z tests r-dependent hoop strain, shear and spin.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: v0(2) = [0.4_wp, -0.2_wp]
      real(wp), parameter :: a = 0.2_wp, b_c = 0.5_wp, c_c = -0.3_wp, d = 0.1_wp, dt = 0.05_wp
      real(wp), parameter :: grad(2, 2) = reshape([a, c_c, b_c, d], [2, 2])
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, 25), deps(6, 25), eps(6, 25), volp(25), domega(25)
      real(wp) :: exp_deps(6, 25), exp_vol(25), v_r
      integer  :: b, p_i

      call sample_points(xp, [0.2_wp, 0.1_wp], [2.8_wp, 1.9_wp])
      exp_deps = 0.0_wp
      do p_i = 1, size(xp, 2)
         v_r = v0(1) + a*xp(1, p_i) + b_c*xp(2, p_i)
         exp_deps(1, p_i) = dt*a
         exp_deps(2, p_i) = dt*d
         exp_deps(3, p_i) = dt*v_r/xp(1, p_i)
         exp_deps(4, p_i) = dt*(b_c + c_c)
         exp_vol(p_i)     = 3.0_wp*(1.0_wp + exp_deps(1, p_i) + exp_deps(2, p_i) + exp_deps(3, p_i))
      end do

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[6, 4], basis=bases(b))
         call fill_linear_vel(grid, v0, grad)
         eps  = 0.0_wp
         volp = 3.0_wp
         call update_strain_axisymmetric(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, &
                                         deps, eps, volp, domega)

         write(error_unit, '(a, i0, a, 3es9.2)') "       basis ", bases(b), ", max errors deps, domega, vol: ", &
            maxval(abs(deps - exp_deps)), maxval(abs(domega - 0.5_wp*dt*(c_c - b_c))), maxval(abs(volp - exp_vol))
         call check(error, all(abs(deps - exp_deps) < tol), "wrong strain increment")
         if (allocated(error)) return
         call check(error, all(abs(domega - 0.5_wp*dt*(c_c - b_c)) < tol), "wrong spin domega")
         if (allocated(error)) return
         call check(error, all(abs(volp - exp_vol) < tol), "wrong volume update")
         if (allocated(error)) return
      end do
   end subroutine test_strain_hoop_and_shear

   subroutine test_force_one_particle(error)
      !! One particle in a unit cell [1,2] x [0,1] at (r=1.25, z=0.5), vol=2, sig=[10, 20, 30, 5, 0, 0].
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: xp(2, 1)  = reshape([1.25_wp, 0.5_wp], [2, 1])
      real(wp), parameter :: volp(1)   = [2.0_wp]
      real(wp), parameter :: sig(6, 1) = reshape([10.0_wp, 20.0_wp, 30.0_wp, 5.0_wp, 0.0_wp, 0.0_wp], [6, 1])
      real(wp), parameter :: shp(4)    = [0.375_wp, 0.125_wp, 0.375_wp, 0.125_wp]
      real(wp), parameter :: dndr(4)   = [-0.5_wp,  0.5_wp,  -0.5_wp,  0.5_wp]
      real(wp), parameter :: dndz(4)   = [-0.75_wp, -0.25_wp, 0.75_wp, 0.25_wp]
      real(wp) :: f_got(2, 4), f_exp(2, 4)

      f_exp(1, :) = -volp(1)*(dndr*sig(1, 1) + dndz*sig(4, 1) + (shp/xp(1, 1))*sig(3, 1))
      f_exp(2, :) = -volp(1)*(dndr*sig(4, 1) + dndz*sig(2, 1))

      call internal_force_axisymmetric(xp, volp, sig, [1.0_wp, 0.0_wp], 1.0_wp, 2, 2, BASIS_LINEAR, f_got)
      write(error_unit, '(a, 4f9.4)') "       f_r got     ", f_got(1, :)
      write(error_unit, '(a, 4f9.4)') "       f_r expected", f_exp(1, :)
      write(error_unit, '(a, 4f9.4)') "       f_z got     ", f_got(2, :)
      write(error_unit, '(a, 4f9.4)') "       f_z expected", f_exp(2, :)
      call check(error, all(abs(f_got - f_exp) < tol), "wrong axisymmetric internal force for one particle")
   end subroutine test_force_one_particle

   subroutine test_force_hydrostatic_balance(error)
      !! Uniform hydrostatic stress sig_rr = sig_zz = sig_tt = -100 kPa gives zero net force on every interior node.
      !! For linear shape functions, r*(dN/dr + N/r) is linear in r so midpoint particles integrate it exactly.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: cyl
      real(wp) :: max_f, f_top_z, exp_top_z
      integer  :: i, j, n_i

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[4, 4], basis=BASIS_LINEAR)
      call create_particles_axisymmetric(cyl, x_min=[0.0_wp, 0.0_wp], length=[4.0_wp, 4.0_wp], np=[8, 8], rho=1.0_wp)
      cyl%sig(1:3, :) = -100.0_wp

      call internal_force_axisymmetric(cyl%x, cyl%vol, cyl%sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)

      max_f = 0.0_wp
      do j = 2, grid%n_y - 1
         do i = 2, grid%n_x - 1
            n_i = (j - 1)*grid%n_x + i
            max_f = max(max_f, abs(grid%f(1, n_i)), abs(grid%f(2, n_i)))
         end do
      end do
      ! Top face (j = n_y) must carry the full upward pressure load +100 * pi * R^2 (non-zero check)
      f_top_z   = sum(grid%f(2, (grid%n_y - 1)*grid%n_x + 1 : grid%nn))
      exp_top_z = 100.0_wp * PI * 4.0_wp**2
      write(error_unit, '(a, es9.2, a, 2f12.4)') "       interior max |f|: ", max_f, ", top f_z got / exp: ", f_top_z, exp_top_z
      call check(error, abs(f_top_z - exp_top_z) < 1.0e-9_wp, "top boundary force must match pressure * pi * R^2")
      if (allocated(error)) return
      call check(error, max_f < tol, "interior nodal forces must cancel under uniform hydrostatic stress")
   end subroutine test_force_hydrostatic_balance

   subroutine test_virtual_work_identity(error)
      !! sum_i f_i . v_i * dt == -sum_p V_p (sig_p : deps_p) to machine precision, including folded ghosts at r = 0.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: dt = 0.07_wp
      integer,  parameter :: n_p = 80
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, n_p), volp(n_p), sig(6, n_p), deps(6, n_p), eps(6, n_p), domega(n_p)
      real(wp) :: work_raw, work_folded, work_particles
      logical, allocatable :: is_ghost(:)
      integer :: b, j, wall_n

      call sample_points(xp, [0.05_wp, 0.05_wp], [2.95_wp, 1.95_wp])
      call random_number(volp)
      volp = 0.5_wp + volp
      sig = 0.0_wp
      call random_number(sig(1:4, :))
      sig(1:4, :) = 20.0_wp*(sig(1:4, :) - 0.5_wp)

      do b = 1, size(bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[6, 4], basis=bases(b))
         call set_wall(grid, "left", "roller")

         call random_number(grid%vel)
         grid%vel = grid%vel - 0.5_wp
         ! Enforce roller wall at r = 0 (v_r = 0) and mirror ghost velocities
         do j = 1, grid%n_y
            wall_n = (j - 1)*grid%n_x + grid%node_min(1)
            grid%vel(1, wall_n) = 0.0_wp
         end do
         grid%acc = 0.0_wp
         call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%acc, grid%vel)

         call internal_force_axisymmetric(xp, volp, sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)
         eps = 0.0_wp
         call update_strain_axisymmetric(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, &
                                         deps, eps, volp, domega)
         ! Undo volume change since virtual work uses the start-of-step volume
         volp = volp / (1.0_wp + deps(1, :) + deps(2, :) + deps(3, :))

         work_raw       = sum(grid%f * grid%vel) * dt
         work_particles = -sum(volp * sum(sig * deps, dim=1))

         ! Fold ghosts and check that work over active (non-folded) nodes still matches
         grid%mass = 0.0_wp
         grid%mom  = 0.0_wp
         call fold_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%mass, grid%mom, grid%f)
         if (allocated(is_ghost)) deallocate(is_ghost)
         allocate(is_ghost(grid%nn), source = .false.)
         do j = 1, size(grid%ghost)
            if (grid%is_fixed(grid%normal(j), grid%wall(j))) is_ghost(grid%ghost(j)) = .true.
         end do
         work_folded = 0.0_wp
         do j = 1, grid%nn
            if (.not. is_ghost(j)) work_folded = work_folded + sum(grid%f(:, j)*grid%vel(:, j))*dt
         end do

         write(error_unit, '(a, i0, a, 3f14.8)') "       basis ", bases(b), ", work raw / folded / particles: ", &
            work_raw, work_folded, work_particles
         call check(error, abs(work_particles) > 1.0e-3_wp, "virtual work must be non-zero")
         if (allocated(error)) return
         call check(error, abs(work_raw - work_particles) < tol, "raw virtual work mismatch")
         if (allocated(error)) return
         call check(error, abs(work_folded - work_particles) < tol, "folded-ghost virtual work mismatch")
         if (allocated(error)) return
      end do
   end subroutine test_virtual_work_identity

   subroutine test_cylindrical_column_matches_1d(error)
      !! A cylinder with roller walls at r = 0 and r = R under gravity must match a 1D column identically.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp, height = 2.0_wp, radius = 1.5_wp
      real(wp), parameter :: rho = 1.8_wp, g_grav = 9.81_wp, shear_g = 5000.0_wp, nu = 0.25_wp, dt = 1.0e-3_wp
      integer,  parameter :: ppc = 2, n_steps = 20
      type(grid_1d_t)      :: g1
      type(particles_1d_t) :: p1
      type(grid_2d_t)      :: g2
      type(particles_2d_t) :: p2
      type(material_t)     :: mat1(1), mat2(1)
      real(wp) :: max_z_err, max_szz_err, max_srr_err, max_stt_err, col_tol
      integer  :: b, step, i, j, idx, n_r, n_z

      n_r = nint(radius/h)*ppc
      n_z = nint(height/h)*ppc

      do b = 1, size(bases)
         call create_grid(g1, x_min=0.0_wp, h=h, n_cells=nint(height/h), basis=bases(b))
         g1%is_fixed(g1%node_min) = .true.
         call create_particles(p1, x_left=0.0_wp, length=height, np=n_z, rho=rho)
         p1%f_ext = -p1%m*g_grav
         call create_material(mat1(1), linear_elastic_model(G=shear_g, nu=nu))
         call assign_particles(mat1, p1%mat)

         call create_grid(g2, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[nint(radius/h), nint(height/h)], basis=bases(b))
         call set_wall(g2, "left", "roller")
         call set_wall(g2, "right", "roller")
         call set_wall(g2, "bottom", "fixed")
         call create_particles_axisymmetric(p2, x_min=[0.0_wp, 0.0_wp], length=[radius, height], np=[n_r, n_z], rho=rho)
         p2%f_ext(2, :) = -p2%m*g_grav
         call create_material(mat2(1), linear_elastic_model(G=shear_g, nu=nu))
         call assign_particles(mat2, p2%mat)

         do step = 1, n_steps
            call map_to_grid(g1, p1)
            call solve_grid(g1, dt)
            call map_to_particles(g1, p1, dt, "musl", 1.0_wp)
            call update_stress(mat1, p1%deps, INTEGRATION_EULER, p1%sig)
            call map_to_grid(g2, p2)
            call solve_grid(g2, dt)
            call map_to_particles(g2, p2, dt, "musl", 1.0_wp)
            call update_stress(mat2, p2%deps, INTEGRATION_EULER, p2%sig)
         end do

         max_z_err   = 0.0_wp
         max_szz_err = 0.0_wp
         max_srr_err = 0.0_wp
         max_stt_err = 0.0_wp
         do j = 1, n_z
            do i = 1, n_r
               idx = (j - 1)*n_r + i
               max_z_err   = max(max_z_err,   abs(p2%x(2, idx)   - p1%x(j)))
               max_szz_err = max(max_szz_err, abs(p2%sig(2, idx) - p1%sig(1, j)))
               max_srr_err = max(max_srr_err, abs(p2%sig(1, idx) - p1%sig(2, j)))
               max_stt_err = max(max_stt_err, abs(p2%sig(3, idx) - p1%sig(3, j)))
            end do
         end do

         ! Linear reproduces r*(dN/dr + N/r) exactly with midpoint particles; quadratic has O(1/ppc^2) quadrature residual at r=0
         ! (at ppc = 2 this is ~0.3 um in z and ~0.1 kPa out of ~35 kPa in stress)
         col_tol = merge(tol, 0.2_wp, bases(b) == BASIS_LINEAR)
         write(error_unit, '(a, i0, a, 4es9.2)') "       basis ", bases(b), ", max diff z, szz, srr, stt: ", &
            max_z_err, max_szz_err, max_srr_err, max_stt_err
         call check(error, max_z_err < col_tol,   "axial positions do not match 1D column")
         if (allocated(error)) return
         call check(error, max_szz_err < col_tol, "axial stress sig_zz does not match 1D column")
         if (allocated(error)) return
         call check(error, max_srr_err < col_tol, "radial stress sig_rr does not match 1D column")
         if (allocated(error)) return
         call check(error, max_stt_err < col_tol, "hoop stress sig_tt does not match 1D column")
         if (allocated(error)) return
      end do
   end subroutine test_cylindrical_column_matches_1d

   ! ---- Helpers --------------------------------------------------------------------------------

   subroutine fill_linear_vel(grid, v0, grad)
      !! Sets grid%vel = v0 + grad*x at every node, ghosts included.
      type(grid_2d_t), intent(inout) :: grid
      real(wp), intent(in) :: v0(2), grad(2, 2)
      real(wp) :: xn(2)
      integer  :: i, j, n_i

      do j = 1, grid%n_y
         do i = 1, grid%n_x
            n_i = (j - 1)*grid%n_x + i
            xn  = grid%x_node_1 + grid%h*real([i - 1, j - 1], wp)
            grid%vel(:, n_i) = v0 + matmul(grad, xn)
         end do
      end do
   end subroutine fill_linear_vel

   subroutine sample_points(xp, lo, hi)
      !! Deterministic spread of points inside [lo, hi] (no random_number dependency on seed).
      real(wp), intent(out) :: xp(:,:)
      real(wp), intent(in)  :: lo(2), hi(2)
      integer :: k, n
      real(wp) :: s, t

      n = size(xp, 2)
      do k = 1, n
         s = modulo(real(k, wp)*0.61803398875_wp, 1.0_wp)
         t = modulo(real(k, wp)*0.38196601125_wp + 0.17_wp, 1.0_wp)
         xp(1, k) = lo(1) + s*(hi(1) - lo(1))
         xp(2, k) = lo(2) + t*(hi(2) - lo(2))
      end do
   end subroutine sample_points

end module test_axisymmetric
