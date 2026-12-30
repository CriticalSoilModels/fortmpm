! Tests for cell-local B-bar volumetric locking mitigation: both BBAR_CELL_CENTRE and BBAR_CELL_AVERAGE,
! in plane strain and axisymmetry.
module test_bbar
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, GEOM_PLANE_STRAIN, GEOM_AXISYMMETRIC, &
                      BBAR_NONE, BBAR_CELL_CENTRE, BBAR_CELL_AVERAGE, &
                      grid_2d_t, particles_2d_t, create_grid, create_particles, &
                      map_to_grid, solve_grid, map_to_particles, &
                      update_strain_plane_strain_bbar, update_strain_axisymmetric_bbar, apply_bbar_cell_average
   implicit none
   private
   public :: collect_bbar

   real(wp), parameter :: tol = 1.0e-12_wp

contains

   subroutine collect_bbar(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(7))
      testsuite = [ &
         new_unittest("cell-centre B-bar plane strain: bilinear field by hand", test_centre_plane_strain), &
         new_unittest("cell-centre B-bar axisymmetric: uniform & bilinear field", test_centre_axisymmetric), &
         new_unittest("cell-average plane strain: 2 particles in 1 cell by hand", test_avg_plane_strain_hand), &
         new_unittest("cell-average axisymmetric: 2 particles in 1 cell by hand", test_avg_axisymmetric_hand), &
         new_unittest("cell-average preserves pure deviatoric / bending strain", test_avg_pure_deviatoric), &
         new_unittest("cell-average conserves cell volume across multiple cells", test_avg_volume_conservation), &
         new_unittest("map_to_particles: both modes match uniform expansion", test_step_uniform)]
   end subroutine collect_bbar

   subroutine test_centre_plane_strain(error)
      !! Unit cell [0,1]x[0,1], linear basis, bilinear velocity v_x = x*y, v_y = 0, dt = 0.1.
      !! At cell centre (0.5, 0.5): dv_bar = 0.5*dt = 0.05.
      !! Particle 1 at (0.25, 0.25): unsmoothed deps = [0.025, 0, 0, 0.025], shifted by +0.0125 -> [0.0375, 0.0125, 0, 0.025].
      !! Particle 2 at (0.25, 0.75): unsmoothed deps = [0.075, 0, 0, 0.025], shifted by -0.0125 -> [0.0625, -0.0125, 0, 0.025].
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: dt = 0.1_wp
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, 2), deps(2, 6), eps(2, 6), volp(2), domega(2)
      real(wp) :: exp_deps(2, 6), exp_vol(2)

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[1, 1], basis=BASIS_LINEAR)
      ! Nodes: 1=(0,0), 2=(1,0), 3=(0,1), 4=(1,1). Set v_x = x*y, v_y = 0 -> only node 4 has v_x = 1.
      grid%vel = 0.0_wp
      grid%vel(1, 4) = 1.0_wp

      xp(1, :) = [0.25_wp, 0.25_wp]
      xp(2, :) = [0.25_wp, 0.75_wp]
      eps  = 0.0_wp
      volp = [1.0_wp, 2.0_wp]

      call update_strain_plane_strain_bbar(xp, grid%x_node_1, grid%x_min, grid%h, grid%n_x, grid%n_y, [1, 1], &
                                           grid%basis, grid%vel, dt, deps, eps, volp, domega)

      exp_deps = 0.0_wp
      exp_deps(1, 1:4) = [0.0375_wp,  0.0125_wp, 0.0_wp, 0.025_wp]
      exp_deps(2, 1:4) = [0.0625_wp, -0.0125_wp, 0.0_wp, 0.025_wp]
      exp_vol = [1.0_wp*1.05_wp, 2.0_wp*1.05_wp]

      write(error_unit, '(a, 4f10.5)') "       centre PS p1 deps(1:4) got: ", deps(1, 1:4)
      write(error_unit, '(a, 4f10.5)') "       centre PS p1 deps(1:4) exp: ", exp_deps(1, 1:4)
      call check(error, all(abs(deps - exp_deps) < tol), "wrong cell-centre B-bar deps in plane strain")
      if (allocated(error)) return
      call check(error, all(abs(eps - exp_deps) < tol), "wrong eps in cell-centre B-bar plane strain")
      if (allocated(error)) return
      call check(error, all(abs(volp - exp_vol) < tol), "wrong volp in cell-centre B-bar plane strain")
      if (allocated(error)) return
      ! Spin at (0.25, y): domega = 0.5*dt*(0 - dv_x/dy) = -0.5*dt*x = -0.0125
      call check(error, all(abs(domega + 0.0125_wp) < tol), "wrong spin domega in cell-centre B-bar plane strain")
   end subroutine test_centre_plane_strain

   subroutine test_centre_axisymmetric(error)
      !! Unit cell [1,2]x[0,1] (r in [1,2], z in [0,1]), linear basis, v_r = r*z, v_z = 0, dt = 0.1.
      !! At cell centre (r_c=1.5, z_c=0.5): dv_r/dr = 0.5, v_r/r_c = 0.5 -> dv_bar = (0.5 + 0 + 0.5)*dt = 0.1.
      !! At particle (r=1.25, z=0.25): dv_r/dr = 0.25, v_r/r = 0.25 -> unsmoothed dv = 0.05;
      !! shift = (0.1 - 0.05)/3 = 0.05/3 on all 3 normal components (rr, zz, tt).
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: dt = 0.1_wp
      type(grid_2d_t) :: grid
      real(wp) :: xp(1, 2), deps(1, 6), eps(1, 6), volp(1), domega(1)
      real(wp) :: exp_deps(1, 6), shift

      call create_grid(grid, x_min=[1.0_wp, 0.0_wp], h=1.0_wp, n_cells=[1, 1], basis=BASIS_LINEAR)
      ! Nodes: 1=(1,0), 2=(2,0), 3=(1,1), 4=(2,1). Set v_r = r*z -> node 3 gets 1.0, node 4 gets 2.0.
      grid%vel = 0.0_wp
      grid%vel(1, 3) = 1.0_wp
      grid%vel(1, 4) = 2.0_wp

      xp(1, :) = [1.25_wp, 0.25_wp]
      eps  = 0.0_wp
      volp = [2.0_wp]

      call update_strain_axisymmetric_bbar(xp, grid%x_node_1, grid%x_min, grid%h, grid%n_x, grid%n_y, [1, 1], &
                                           grid%basis, grid%vel, dt, deps, eps, volp, domega)

      shift = (0.1_wp - 0.05_wp) / 3.0_wp
      exp_deps = 0.0_wp
      exp_deps(1, 1) = 0.025_wp + shift
      exp_deps(1, 2) = 0.0_wp   + shift
      exp_deps(1, 3) = 0.025_wp + shift
      exp_deps(1, 4) = 0.125_wp   ! dt * dv_r/dz = 0.1 * r = 0.125

      write(error_unit, '(a, 4f10.5)') "       centre AXI deps(1:4) got: ", deps(1, 1:4)
      write(error_unit, '(a, 4f10.5)') "       centre AXI deps(1:4) exp: ", exp_deps(1, 1:4)
      call check(error, all(abs(deps - exp_deps) < tol), "wrong cell-centre B-bar deps in axisymmetry")
      if (allocated(error)) return
      call check(error, all(abs(volp - 2.0_wp*1.1_wp) < tol), "wrong volp in cell-centre B-bar axisymmetry")
      if (allocated(error)) return
      call check(error, abs(domega(1) + 0.0625_wp) < tol, "wrong spin domega in cell-centre B-bar axisymmetry")
   end subroutine test_centre_axisymmetric

   subroutine test_avg_plane_strain_hand(error)
      !! Two particles in cell (1,1) with start volumes 1 and 3 and deps_v = 0.04 and 0.00.
      !! Volume-weighted average: (1*0.04 + 3*0.00) / (1 + 3) = 0.01.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: xp(2, 2), deps(2, 6), eps(2, 6), volp(2)
      real(wp) :: exp_deps(2, 6), exp_eps(2, 6), exp_vol(2)

      xp(1, :) = [0.25_wp, 0.5_wp]
      xp(2, :) = [0.75_wp, 0.5_wp]

      deps = 0.0_wp
      deps(1, :) = [0.03_wp,  0.01_wp, 0.0_wp, 0.02_wp, 0.0_wp, 0.0_wp]
      deps(2, :) = [0.01_wp, -0.01_wp, 0.0_wp, 0.05_wp, 0.0_wp, 0.0_wp]
      eps  = 0.5_wp + deps
      volp = [1.0_wp*1.04_wp, 3.0_wp*1.00_wp]

      call apply_bbar_cell_average(xp, [0.0_wp, 0.0_wp], 1.0_wp, [1, 1], GEOM_PLANE_STRAIN, deps, eps, volp)

      exp_deps = 0.0_wp
      exp_deps(1, :) = [0.015_wp, -0.005_wp, 0.0_wp, 0.02_wp, 0.0_wp, 0.0_wp]
      exp_deps(2, :) = [0.015_wp, -0.005_wp, 0.0_wp, 0.05_wp, 0.0_wp, 0.0_wp]
      exp_eps  = 0.5_wp + exp_deps
      exp_vol  = [1.0_wp*1.01_wp, 3.0_wp*1.01_wp]

      call check(error, all(abs(deps - exp_deps) < tol), "wrong smoothed deps in plane strain")
      if (allocated(error)) return
      call check(error, all(abs(deps(:, 3)) < tol), "plane strain must keep deps(:, 3) == 0")
      if (allocated(error)) return
      call check(error, all(abs(eps - exp_eps) < tol), "eps not updated consistently with smoothed deps")
      if (allocated(error)) return
      call check(error, all(abs(volp - exp_vol) < tol), "volp not updated consistently with smoothed deps")
   end subroutine test_avg_plane_strain_hand

   subroutine test_avg_axisymmetric_hand(error)
      !! Two particles in cell (1,1) with start volumes 2 and 2 and deps_v = 0.06 and 0.00 -> average 0.03.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: xp(2, 2), deps(2, 6), eps(2, 6), volp(2)
      real(wp) :: exp_deps(2, 6), exp_vol(2)

      xp(1, :) = [0.25_wp, 0.5_wp]
      xp(2, :) = [0.75_wp, 0.5_wp]

      deps = 0.0_wp
      deps(1, :) = [0.03_wp,  0.02_wp,  0.01_wp, 0.04_wp, 0.0_wp, 0.0_wp]
      deps(2, :) = [0.01_wp, -0.02_wp,  0.01_wp, 0.07_wp, 0.0_wp, 0.0_wp]
      eps  = deps
      volp = [2.0_wp*1.06_wp, 2.0_wp*1.00_wp]

      call apply_bbar_cell_average(xp, [0.0_wp, 0.0_wp], 1.0_wp, [1, 1], GEOM_AXISYMMETRIC, deps, eps, volp)

      exp_deps = 0.0_wp
      exp_deps(1, :) = [0.02_wp,  0.01_wp,  0.00_wp, 0.04_wp, 0.0_wp, 0.0_wp]
      exp_deps(2, :) = [0.02_wp, -0.01_wp,  0.02_wp, 0.07_wp, 0.0_wp, 0.0_wp]
      exp_vol  = [2.0_wp*1.03_wp, 2.0_wp*1.03_wp]

      call check(error, all(abs(deps - exp_deps) < tol), "wrong smoothed deps in axisymmetry")
      if (allocated(error)) return
      call check(error, all(abs(eps - exp_deps) < tol), "eps not updated consistently in axisymmetry")
      if (allocated(error)) return
      call check(error, all(abs(volp - exp_vol) < tol), "volp not updated consistently in axisymmetry")
   end subroutine test_avg_axisymmetric_hand

   subroutine test_avg_pure_deviatoric(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: xp(4, 2), deps(4, 6), deps_orig(4, 6), eps(4, 6), volp(4)

      xp(1, :) = [0.25_wp, 0.25_wp]
      xp(2, :) = [0.75_wp, 0.75_wp]
      xp(3, :) = [1.25_wp, 0.25_wp]
      xp(4, :) = [1.75_wp, 0.75_wp]

      deps = 0.0_wp
      deps(1, 1:4) = [ 0.02_wp, -0.02_wp, 0.0_wp, 0.03_wp]
      deps(2, 1:4) = [-0.01_wp,  0.01_wp, 0.0_wp, 0.01_wp]
      deps(3, 1:4) = [ 0.02_wp,  0.00_wp, 0.0_wp, 0.00_wp]
      deps(4, 1:4) = [-0.02_wp,  0.00_wp, 0.0_wp, 0.00_wp]
      deps_orig = deps
      eps  = deps
      volp = [1.0_wp, 1.0_wp, 1.02_wp, 0.98_wp]

      call apply_bbar_cell_average(xp, [0.0_wp, 0.0_wp], 1.0_wp, [2, 1], GEOM_PLANE_STRAIN, deps, eps, volp)

      call check(error, all(abs(deps(1:2, :) - deps_orig(1:2, :)) < tol), "pure deviatoric cell must not change")
      if (allocated(error)) return
      call check(error, abs(deps(3, 1) + deps(3, 2)) < tol .and. abs(deps(3, 1) - 0.01_wp) < tol, &
                 "opposing volumetric cell must smooth to dv = 0 while keeping deviatoric part")
   end subroutine test_avg_pure_deviatoric

   subroutine test_avg_volume_conservation(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: np = 60
      real(wp) :: xp(np, 2), deps(np, 6), eps(np, 6), volp(np), vol_before
      real(wp) :: dv_before(np), dv_after(np)

      call random_number(xp)
      xp(:, 1) = -1.0_wp + 3.0_wp*xp(:, 1)
      xp(:, 2) =  0.5_wp + 2.0_wp*xp(:, 2)
      deps = 0.0_wp
      call random_number(deps(:, 1:2))
      deps(:, 1:2) = 0.02_wp*(deps(:, 1:2) - 0.5_wp)
      call random_number(volp)
      volp = 0.5_wp + volp
      dv_before  = deps(:, 1) + deps(:, 2)
      vol_before = sum(volp)
      eps = deps

      call apply_bbar_cell_average(xp, [-1.0_wp, 0.5_wp], 0.5_wp, [6, 4], GEOM_PLANE_STRAIN, deps, eps, volp)

      dv_after = deps(:, 1) + deps(:, 2)
      call check(error, maxval(abs(dv_after - dv_before)) > 1.0e-4_wp, "smoothing must actually change non-uniform dv")
      if (allocated(error)) return
      call check(error, abs(sum(volp) - vol_before) < 1.0e-11_wp*vol_before, "total volume must be conserved")
   end subroutine test_avg_volume_conservation

   subroutine test_step_uniform(error)
      !! Under an exact uniform expansion grid velocity (v = 0.2*x), BBAR_CELL_CENTRE and BBAR_CELL_AVERAGE
      !! must both match BBAR_NONE identically through map_to_particles.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t)      :: g1, g2, g3
      type(particles_2d_t) :: p1, p2, p3
      real(wp), parameter  :: dt = 0.01_wp
      real(wp) :: xn(2)
      integer  :: i, j, n_i

      call create_grid(g1, x_min=[0.0_wp, 0.0_wp], h=0.5_wp, n_cells=[4, 4], basis=BASIS_QUADRATIC)
      do j = 1, g1%n_y
         do i = 1, g1%n_x
            n_i = (j - 1)*g1%n_x + i
            xn  = g1%x_node_1 + g1%h*real([i - 1, j - 1], wp)
            g1%vel(:, n_i) = 0.2_wp * xn
         end do
      end do
      call create_particles(p1, x_min=[0.5_wp, 0.5_wp], length=[1.0_wp, 1.0_wp], np=[4, 4], rho=1.0_wp)

      g2 = g1; p2 = p1
      g3 = g1; p3 = p1

      call map_to_particles(g1, p1, dt, "usl", 1.0_wp, bbar=BBAR_NONE)
      call map_to_particles(g2, p2, dt, "usl", 1.0_wp, bbar=BBAR_CELL_CENTRE)
      call map_to_particles(g3, p3, dt, "usl", 1.0_wp, bbar=BBAR_CELL_AVERAGE)

      call check(error, maxval(abs(p1%deps)) > 1.0e-4_wp, "uniform expansion must produce non-zero strain")
      if (allocated(error)) return
      call check(error, all(abs(p1%deps - p2%deps) < 1.0e-10_wp) .and. all(abs(p1%vol - p2%vol) < 1.0e-10_wp), &
                 "BBAR_CELL_CENTRE must match BBAR_NONE under uniform expansion")
      if (allocated(error)) return
      call check(error, all(abs(p1%deps - p3%deps) < 1.0e-10_wp) .and. all(abs(p1%vol - p3%vol) < 1.0e-10_wp), &
                 "BBAR_CELL_AVERAGE must match BBAR_NONE under uniform expansion")
   end subroutine test_step_uniform

end module test_bbar
