! Tests for 1D and 2D Affine Particle-In-Cell (APIC) transfers on quadratic and cubic B-splines.
! Verifies conservation laws, exact affine field reproduction (column-major c_affine), multi-step
! rigid rotation vs pure PIC, and input validation.
module test_apic
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, TRANSFER_PIC_FLIP, TRANSFER_APIC, &
                      grid_1d_t, particles_1d_t, grid_2d_t, particles_2d_t, &
                      create_grid, create_particles, disk_points, map_to_grid, solve_grid, map_to_particles, &
                      particles_to_grid, particles_to_grid_apic, apic_velocity, &
                      material_t, create_material, assign_particles, update_stress, kinetic_energy, &
                      mpm_status_t, MPM_BAD_INPUT
   implicit none
   private
   public :: collect_apic

   real(wp), parameter :: tol = 1.0e-11_wp
   integer,  parameter :: apic_bases(2) = [BASIS_QUADRATIC, BASIS_CUBIC]

contains

   subroutine collect_apic(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(7))
      testsuite = [ &
         new_unittest("1D P2G linear momentum conservation", test_1d_p2g_momentum), &
         new_unittest("1D G2P exact linear velocity reproduction", test_1d_g2p_linear), &
         new_unittest("2D P2G linear momentum conservation", test_2d_p2g_momentum), &
         new_unittest("2D P2G angular momentum conservation and spin transfer", test_2d_p2g_angular_momentum), &
         new_unittest("2D G2P exact affine reproduction (column-major)", test_2d_g2p_affine), &
         new_unittest("2D multi-step spinning disk: APIC vs pure PIC", test_2d_spinning_disk), &
         new_unittest("validation: APIC rejects BASIS_LINEAR", test_validation_linear_rejected)]
   end subroutine collect_apic

   subroutine test_1d_p2g_momentum(error)
      !! Arbitrary 1D particles with non-zero velocities and affine gradients must conserve total mass and momentum.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp
      type(grid_1d_t) :: grid
      real(wp) :: xp(3), mp(3), vp(3), c_aff(3), p_part, p_grid, m_part, m_grid
      integer  :: b

      xp    = [1.15_wp, 2.40_wp, 3.72_wp]
      mp    = [1.2_wp,  0.8_wp,  2.5_wp]
      vp    = [0.4_wp, -1.1_wp,  0.7_wp]
      c_aff = [1.5_wp, -0.6_wp,  0.9_wp]
      m_part = sum(mp)
      p_part = sum(mp * vp)

      do b = 1, size(apic_bases)
         call create_grid(grid, x_min=0.0_wp, h=h, n_cells=10, basis=apic_bases(b), transfer=TRANSFER_APIC)
         call particles_to_grid_apic(xp, mp, vp, c_aff, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%mass, grid%mom)
         m_grid = sum(grid%mass)
         p_grid = sum(grid%mom)
         call check(error, abs(m_grid - m_part) < tol .and. m_grid > 0.0_wp, "1D APIC P2G did not conserve mass")
         if (allocated(error)) return
         call check(error, abs(p_grid - p_part) < tol, "1D APIC P2G did not conserve linear momentum")
         if (allocated(error)) return
      end do
   end subroutine test_1d_p2g_momentum

   subroutine test_1d_g2p_linear(error)
      !! Given v(x) = v0 + a*x on the 1D grid, APIC G2P must recover exact vp and c_affine = a.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.4_wp, v0 = 0.35_wp, a_grad = -1.75_wp
      type(grid_1d_t) :: grid
      real(wp) :: xp(4), vp(4), c_aff(4), x_i
      integer  :: b, i

      xp = [1.25_wp, 1.93_wp, 2.58_wp, 3.11_wp]

      do b = 1, size(apic_bases)
         call create_grid(grid, x_min=0.0_wp, h=h, n_cells=12, basis=apic_bases(b), transfer=TRANSFER_APIC)
         do i = 1, grid%nn
            x_i = grid%x_node_1 + real(i - 1, wp) * grid%h
            grid%vel(i) = v0 + a_grad * x_i
         end do
         call apic_velocity(xp, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%vel, vp, c_aff)
         call check(error, all(abs(vp - (v0 + a_grad * xp)) < tol), "1D APIC G2P wrong velocity")
         if (allocated(error)) return
         call check(error, all(abs(c_aff - a_grad) < tol), "1D APIC G2P wrong affine gradient")
         if (allocated(error)) return
      end do
   end subroutine test_1d_g2p_linear

   subroutine test_2d_p2g_momentum(error)
      !! Arbitrary 2D particles with non-zero velocities and c_affine must conserve mass and both momentum components.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp
      type(grid_2d_t) :: grid
      real(wp) :: xp(3, 2), mp(3), vp(3, 2), c_aff(3, 4)
      real(wp) :: m_part, p_part(2), p_grid(2)
      integer  :: b

      xp(1, :)    = [1.62_wp, 1.81_wp]; mp(1) = 1.3_wp; vp(1, :) = [ 0.5_wp, -0.8_wp]
      xp(2, :)    = [2.37_wp, 2.14_wp]; mp(2) = 0.9_wp; vp(2, :) = [-1.2_wp,  0.4_wp]
      xp(3, :)    = [3.08_wp, 2.79_wp]; mp(3) = 2.1_wp; vp(3, :) = [ 0.7_wp,  1.1_wp]
      c_aff(1, :) = [ 1.1_wp, -0.4_wp,  0.8_wp, -0.3_wp]
      c_aff(2, :) = [-0.5_wp,  1.2_wp, -0.7_wp,  0.6_wp]
      c_aff(3, :) = [ 0.3_wp,  0.9_wp, -1.3_wp,  0.2_wp]

      m_part    = sum(mp)
      p_part(1) = sum(mp * vp(:, 1))
      p_part(2) = sum(mp * vp(:, 2))

      do b = 1, size(apic_bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[10, 10], basis=apic_bases(b), transfer=TRANSFER_APIC)
         call particles_to_grid_apic(xp, mp, vp, c_aff, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, &
                                     grid%mass, grid%mom)
         p_grid(1) = sum(grid%mom(1, :))
         p_grid(2) = sum(grid%mom(2, :))
         call check(error, abs(sum(grid%mass) - m_part) < tol .and. sum(grid%mass) > 0.0_wp, &
                    "2D APIC P2G did not conserve mass")
         if (allocated(error)) return
         call check(error, all(abs(p_grid - p_part) < tol), "2D APIC P2G did not conserve linear momentum")
         if (allocated(error)) return
      end do
   end subroutine test_2d_p2g_momentum

   subroutine test_2d_p2g_angular_momentum(error)
      !! A spinning patch transfers strictly more angular momentum to the grid than pure PIC,
      !! and preserves grid angular momentum across a zero-force P2G -> solve -> G2P -> P2G round-trip.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp, centre(2) = [3.0_wp, 3.0_wp], omega = 2.0_wp, dt = 0.0_wp
      type(grid_2d_t)      :: grid, grid_pic
      type(particles_2d_t) :: part
      real(wp) :: lz_apic_0, lz_apic_1, lz_pic
      integer  :: b, p_i

      do b = 1, size(apic_bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[12, 12], basis=apic_bases(b), transfer=TRANSFER_APIC)
         call create_grid(grid_pic, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[12, 12], basis=apic_bases(b), transfer=TRANSFER_PIC_FLIP)
         call create_particles(part, x=disk_points(centre, 1.0_wp, 0.25_wp), vol=0.25_wp**2, rho=1.5_wp)

         do p_i = 1, part%np
            part%vel(p_i, 1)      = -omega * (part%x(p_i, 2) - centre(2))
            part%vel(p_i, 2)      =  omega * (part%x(p_i, 1) - centre(1))
            ! Column-major [c11, c21, c12, c22] for rigid CCW spin: dvx/dy = -omega, dvy/dx = +omega
            part%c_affine(p_i, 1) =  0.0_wp
            part%c_affine(p_i, 2) =  omega
            part%c_affine(p_i, 3) = -omega
            part%c_affine(p_i, 4) =  0.0_wp
         end do

         call particles_to_grid(part%x, part%m, part%vel, grid_pic%x_node_1, grid_pic%h, grid_pic%n_x, grid_pic%n_y, &
                                grid_pic%basis, grid_pic%mass, grid_pic%mom)
         lz_pic = grid_angular_momentum(grid_pic, centre)

         call map_to_grid(grid, part)
         lz_apic_0 = grid_angular_momentum(grid, centre)
         call check(error, lz_apic_0 > lz_pic, "APIC P2G angular momentum must exceed PIC on a spinning patch")
         if (allocated(error)) return

         ! Zero-force round-trip at dt = 0: P2G -> solve -> G2P -> P2G must preserve angular momentum exactly
         call solve_grid(grid, dt)
         call map_to_particles(grid, part, dt, scheme="usl", flip_fraction=0.0_wp)
         call map_to_grid(grid, part)
         lz_apic_1 = grid_angular_momentum(grid, centre)

         write(error_unit, '(a, i0, a, 3es14.6)') "       basis=", apic_bases(b), " Lz_pic, Lz_0, Lz_1 =", &
            lz_pic, lz_apic_0, lz_apic_1
         call check(error, abs(lz_apic_1 - lz_apic_0) < tol * max(1.0_wp, abs(lz_apic_0)), &
                    "APIC round-trip did not preserve angular momentum")
         if (allocated(error)) return
      end do
   end subroutine test_2d_p2g_angular_momentum

   subroutine test_2d_g2p_affine(error)
      !! Given an arbitrary affine nodal velocity field with distinct components, APIC G2P must recover
      !! exact vp and exact column-major c_affine = [a11, a21, a12, a22].
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.5_wp
      real(wp), parameter :: v0x = 0.25_wp, v0y = -0.45_wp
      real(wp), parameter :: a11 = 1.20_wp, a21 = -0.70_wp, a12 = 0.50_wp, a22 = -0.30_wp
      type(grid_2d_t) :: grid
      real(wp) :: xp(4, 2), vp(4, 2), c_aff(4, 4), exp_vp(4, 2), exp_c(4)
      real(wp) :: x_n, y_n
      integer  :: b, i, j, n_id, p_i

      xp(1, :) = [1.62_wp, 1.81_wp]
      xp(2, :) = [2.37_wp, 2.94_wp]
      xp(3, :) = [3.18_wp, 2.13_wp]
      xp(4, :) = [3.71_wp, 3.46_wp]
      exp_c = [a11, a21, a12, a22]
      do p_i = 1, size(xp, 1)
         exp_vp(p_i, 1) = v0x + a11 * xp(p_i, 1) + a12 * xp(p_i, 2)
         exp_vp(p_i, 2) = v0y + a21 * xp(p_i, 1) + a22 * xp(p_i, 2)
      end do

      do b = 1, size(apic_bases)
         call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[12, 12], basis=apic_bases(b), transfer=TRANSFER_APIC)
         do j = 1, grid%n_y
            y_n = grid%x_node_1(2) + real(j - 1, wp) * grid%h
            do i = 1, grid%n_x
               x_n = grid%x_node_1(1) + real(i - 1, wp) * grid%h
               n_id = (j - 1) * grid%n_x + i
               grid%vel(1, n_id) = v0x + a11 * x_n + a12 * y_n
               grid%vel(2, n_id) = v0y + a21 * x_n + a22 * y_n
            end do
         end do

         call apic_velocity(xp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, vp, c_aff)
         call check(error, all(abs(vp - exp_vp) < tol), "2D APIC G2P wrong velocity")
         if (allocated(error)) return
         do p_i = 1, size(xp, 1)
            call check(error, all(abs(c_aff(p_i, :) - exp_c) < tol), &
                       "2D APIC G2P wrong column-major c_affine [c11, c21, c12, c22]")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_2d_g2p_affine

   subroutine test_2d_spinning_disk(error)
      !! A free-spinning elastic disk run for 50 steps under APIC preserves > 99% of initial angular momentum
      !! and retains strictly more kinetic energy than pure PIC.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: h = 0.2_wp, radius = 0.6_wp, spacing = 0.1_wp
      real(wp), parameter :: centre(2) = [1.5_wp, 1.5_wp], omega = 0.5_wp, dt = 0.002_wp
      integer,  parameter :: n_steps = 80
      type(grid_2d_t)      :: grid_apic, grid_pic
      type(particles_2d_t) :: disk_apic, disk_pic
      type(material_t)     :: mats_apic(1), mats_pic(1)
      real(wp) :: lz0, lz_apic, ke_apic, ke_pic
      integer  :: p_i, step

      call create_grid(grid_apic, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[15, 15], basis=BASIS_QUADRATIC, transfer=TRANSFER_APIC)
      call create_grid(grid_pic,  x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[15, 15], basis=BASIS_QUADRATIC, transfer=TRANSFER_PIC_FLIP)
      call create_particles(disk_apic, x=disk_points(centre, radius, spacing), vol=spacing**2, rho=1000.0_wp)
      call create_particles(disk_pic,  x=disk_points(centre, radius, spacing), vol=spacing**2, rho=1000.0_wp)
      call create_material(mats_apic(1), linear_elastic_model(G=3.8e5_wp, nu=0.3_wp))
      call create_material(mats_pic(1),  linear_elastic_model(G=3.8e5_wp, nu=0.3_wp))
      call assign_particles(mats_apic, disk_apic%mat)
      call assign_particles(mats_pic,  disk_pic%mat)

      do p_i = 1, disk_apic%np
         disk_apic%vel(p_i, 1) = -omega * (disk_apic%x(p_i, 2) - centre(2))
         disk_apic%vel(p_i, 2) =  omega * (disk_apic%x(p_i, 1) - centre(1))
         disk_apic%c_affine(p_i, :) = [0.0_wp, omega, -omega, 0.0_wp]
         disk_pic%vel(p_i, :)  = disk_apic%vel(p_i, :)
      end do

      call map_to_grid(grid_apic, disk_apic)
      lz0 = grid_angular_momentum(grid_apic, centre)

      do step = 1, n_steps
         call map_to_grid(grid_apic, disk_apic)
         call solve_grid(grid_apic, dt)
         call map_to_particles(grid_apic, disk_apic, dt, scheme="usl", flip_fraction=0.0_wp)
         call update_stress(mats_apic, disk_apic%deps, INTEGRATION_EULER, disk_apic%sig)

         call map_to_grid(grid_pic, disk_pic)
         call solve_grid(grid_pic, dt)
         call map_to_particles(grid_pic, disk_pic, dt, scheme="usl", flip_fraction=0.0_wp)
         call update_stress(mats_pic, disk_pic%deps, INTEGRATION_EULER, disk_pic%sig)
      end do

      call map_to_grid(grid_apic, disk_apic)
      lz_apic = grid_angular_momentum(grid_apic, centre)
      ke_apic = kinetic_energy(disk_apic%m, disk_apic%vel)
      ke_pic  = kinetic_energy(disk_pic%m,  disk_pic%vel)

      write(error_unit, '(a, f8.4, a, 2es14.6)') "       Lz_apic/Lz0=", lz_apic / lz0, " KE_apic, KE_pic =", ke_apic, ke_pic
      call check(error, abs(lz_apic - lz0) < 0.01_wp * abs(lz0) .and. lz0 > 0.0_wp, &
                 "APIC spinning disk did not preserve angular momentum within 1%")
      if (allocated(error)) return
      call check(error, ke_apic > ke_pic, "APIC spinning disk must retain more kinetic energy than pure PIC")
   end subroutine test_2d_spinning_disk

   subroutine test_validation_linear_rejected(error)
      !! TRANSFER_APIC must be rejected on BASIS_LINEAR in both 1D and 2D, and invalid transfer constants rejected.
      type(error_type), allocatable, intent(out) :: error
      type(grid_1d_t)    :: g1
      type(grid_2d_t)    :: g2
      type(mpm_status_t) :: status(4)

      call create_grid(g1, 0.0_wp, 0.5_wp, 4, BASIS_LINEAR, status(1), transfer=TRANSFER_APIC)
      call create_grid(g1, 0.0_wp, 0.5_wp, 4, BASIS_QUADRATIC, status(2), transfer=99)
      call create_grid(g2, [0.0_wp, 0.0_wp], 0.5_wp, [4, 4], BASIS_LINEAR, status(3), transfer=TRANSFER_APIC)
      call create_grid(g2, [0.0_wp, 0.0_wp], 0.5_wp, [4, 4], BASIS_QUADRATIC, status(4), transfer=99)
      call check(error, all(status%code == MPM_BAD_INPUT), "invalid transfer mode or APIC+linear must return MPM_BAD_INPUT")
   end subroutine test_validation_linear_rejected

   pure real(wp) function grid_angular_momentum(grid, centre) result(lz)
      !! Total grid angular momentum around `centre`: sum_i (x_i - c) x p_i.
      type(grid_2d_t), intent(in) :: grid
      real(wp),        intent(in) :: centre(2)
      integer  :: i, j, n_id
      real(wp) :: rx, ry

      lz = 0.0_wp
      do j = 1, grid%n_y
         ry = grid%x_node_1(2) + real(j - 1, wp) * grid%h - centre(2)
         do i = 1, grid%n_x
            rx = grid%x_node_1(1) + real(i - 1, wp) * grid%h - centre(1)
            n_id = (j - 1) * grid%n_x + i
            lz = lz + rx * grid%mom(2, n_id) - ry * grid%mom(1, n_id)
         end do
      end do
   end function grid_angular_momentum

end module test_apic
