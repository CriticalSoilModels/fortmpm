! The soil column in 2D: a strip of soil between two walls it can slide along, against the 1D column.
! Run with: fpm run --example soil_strip
!
! Gravity is switched on at once, as in soil_column with start = "sudden". The rollers stop the soil from moving
! sideways, so every row of the strip must do exactly what the 1D particle at the same height does. Both are run here,
! for two soils:
!    elastic        three swings
!    Mohr-Coulomb   the first swing down, before the soil is pulled into tension (see soil_column_mc). With nu = 0.2 the
!                   soil yields at nearly every depth, and sideways / vertical stress should be close to Ka
program soil_strip
   use fortmpm, only: print_heading, print_result, &
                      wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, grid_2d_t, particles_2d_t, &
                      create_grid, set_wall, create_particles, step_motion, material_t, create_material, &
                      assign_particles, update_stress, mpm_status_t, &
                      frames_2d_t, create_frames, record_frame, draw_particles, make_folder
   use critical_soil_models, only: linear_elastic_model, mcss_model, INTEGRATION_EULER
   use fplotlib, only: figure, plot, subplot, constrained_layout, xlabel, ylabel, title, plot_grid => grid, legend, savefig, &
                       xlim, ylim, clf, subplots_adjust, add_frame, save_animation
   implicit none

   ! Soils. Units: m, s, t, kN, kPa, per metre in z
   integer,  parameter :: n_soils = 2
   character(12), parameter :: names(n_soils) = [character(12) :: "elastic", "Mohr-Coulomb"]
   real(wp), parameter :: poisson(n_soils)   = [0.3_wp, 0.2_wp]
   real(wp), parameter :: n_periods(n_soils) = [3.0_wp, 0.5_wp]   ! how long to run, in periods of the elastic column
   real(wp), parameter :: gravity = 9.81_wp, rho = 1.8_wp
   real(wp), parameter :: modulus = 20.0e3_wp         ! constrained (oedometric) modulus, kPa
   real(wp), parameter :: phi = 30.0_wp, cohesion = 0.1_wp   ! friction angle (degrees) and cohesion (kPa); no dilation
   real(wp), parameter :: sin_phi = sin(phi*acos(-1.0_wp)/180)
   real(wp), parameter :: height = 10.0_wp

   ! Resolution
   integer,  parameter :: basis = BASIS_QUADRATIC     ! BASIS_LINEAR or BASIS_QUADRATIC
   integer,  parameter :: n_cells = 20, n_wide = 4    ! cells in the height and in the width of the strip
   integer,  parameter :: ppc = 2                     ! particles per cell, in each direction
   integer,  parameter :: n_row = n_wide*ppc          ! particles in a row
   real(wp), parameter :: h = height/n_cells

   ! Time
   real(wp), parameter :: cfl = 0.5_wp
   character(*), parameter :: scheme = "musl"         ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp      ! 0 = PIC, 1 = FLIP

   character(*), parameter :: filename = "output/soil_strip/base_stress.png"
   integer :: i_soil

   ! For the GIFs: one per soil. The soil moves about 0.1 m in 10 m, so the movement is drawn larger.
   real(wp), parameter :: exaggerate = 10.0_wp
   character(*), parameter :: gifs(n_soils) = [character(12) :: "elastic", "mohr_coulomb"]
   type(frames_2d_t) :: strip_frames(n_soils)         ! 2D strip: positions, with the movement drawn larger, and vertical stress
   type(frames_2d_t) :: column_frames(n_soils)        ! 1D column: starting height, and stress

   call make_folder(filename)
   call figure(figsize=[11.0_wp, 4.5_wp], dpi=100.0_wp)
   call constrained_layout()
   do i_soil = 1, n_soils
      call run(i_soil)
   end do
   call savefig(filename)
   print '(a)', "Wrote "//filename
   do i_soil = 1, n_soils
      call make_animation(i_soil)
   end do

contains

   subroutine run(i_soil)
      !! The 1D column and the 2D strip side by side, for one soil.
      integer, intent(in) :: i_soil

      type(grid_1d_t)      :: grid_1d
      type(particles_1d_t) :: column
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: strip
      type(material_t)     :: mat_1d(1), mat_2d(1)
      type(mpm_status_t)   :: status_1d, status_2d
      real(wp), allocatable :: time(:), sig_1d(:), sig_2d(:)   ! vertical stress of the lowest particle, every step
      real(wp) :: worst_sig, worst_u, worst_side               ! largest differences from 1D in the whole run
      real(wp) :: c, dt, ratio
      integer  :: n_steps, step, n_failed, p_i, row

      c       = sqrt(modulus/rho)
      dt      = cfl*h/c
      n_steps = nint(n_periods(i_soil)*4*height/c/dt)

      call create_grid(grid_1d, x_min=0.0_wp, h=h, n_cells=n_cells+2, basis=basis)
      grid_1d%is_fixed(grid_1d%node_min) = .true.
      call create_particles(column, x_left=0.0_wp, length=height, np=n_cells*ppc, rho=rho)
      column%f_ext = -column%m*gravity
      call create_soil(i_soil, mat_1d(1))
      call assign_particles(mat_1d, column%mat)

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[n_wide, n_cells+2], basis=basis)
      call set_wall(grid, "left", "roller")
      call set_wall(grid, "right", "roller")
      call set_wall(grid, "bottom", "fixed")
      call create_particles(strip, x_min=[0.0_wp, 0.0_wp], length=[n_wide*h, height], np=[n_row, n_cells*ppc], rho=rho)
      strip%f_ext(2, :) = -strip%m*gravity
      call create_soil(i_soil, mat_2d(1))
      call assign_particles(mat_2d, strip%mat)

      allocate(time(0:n_steps), sig_1d(0:n_steps), sig_2d(0:n_steps))
      time(0)    = 0.0_wp
      sig_1d(0)  = 0.0_wp
      sig_2d(0)  = 0.0_wp
      worst_sig  = 0.0_wp
      worst_u    = 0.0_wp
      worst_side = 0.0_wp
      n_failed   = 0
      call create_frames(strip_frames(i_soil), strip%np, n_steps)
      call create_frames(column_frames(i_soil), column%np, n_steps)
      call record_frame(strip_frames(i_soil), 0, 0.0_wp, strip%x_start + exaggerate*(strip%x - strip%x_start), &
                        strip%sig(2, :))
      call record_frame(column_frames(i_soil), 0, 0.0_wp, spread(column%x_start, 1, 2), column%sig(1, :))

      do step = 1, n_steps
         call step_motion(grid_1d, column, dt, scheme, flip_fraction)
         call update_stress(mat_1d, column%deps, INTEGRATION_EULER, column%sig, status=status_1d)
         call step_motion(grid, strip, dt, scheme, flip_fraction)
         call update_stress(mat_2d, strip%deps, INTEGRATION_EULER, strip%sig, status=status_2d)
         n_failed = n_failed + status_1d%n_failed + status_2d%n_failed

         time(step)   = step*dt
         sig_1d(step) = column%sig(1, 1)
         sig_2d(step) = strip%sig(2, 1)
         call record_frame(strip_frames(i_soil), step, time(step), strip%x_start + exaggerate*(strip%x - strip%x_start), &
                           strip%sig(2, :))
         call record_frame(column_frames(i_soil), step, time(step), spread(column%x_start, 1, 2), column%sig(1, :))
         do p_i = 1, strip%np
            row = (p_i - 1)/n_row + 1
            worst_sig  = max(worst_sig, abs(strip%sig(2, p_i) - column%sig(1, row)))
            worst_u    = max(worst_u, abs(strip%x(2, p_i) - column%x(row)))
            worst_side = max(worst_side, abs(strip%x(1, p_i) - strip%x_start(1, p_i)))
         end do
      end do
      ratio = strip%sig(1, 1)/strip%sig(2, 1)

      call print_heading("Soil strip against the 1D column, "//trim(names(i_soil)))
      call print_result("steps", n_steps)
      call print_result("particles in 1D", column%np)
      call print_result("particles in 2D", strip%np)
      call print_result("failed stress updates", n_failed)
      call print_result("largest compression at the base, 1D and 2D", [minval(sig_1d), minval(sig_2d)], "kPa")
      call print_result("largest difference in vertical stress", worst_sig, "kPa")
      call print_result("largest difference in vertical displacement", worst_u, "m")
      call print_result("largest sideways motion, should be 0", worst_side, "m")
      call print_result("sideways / vertical stress at the base", ratio)
      call print_result("  elastic K0, and Ka", [poisson(i_soil)/(1 - poisson(i_soil)), (1 - sin_phi)/(1 + sin_phi)])

      call subplot(1, n_soils, i_soil)
      call plot(time, sig_1d, "k-", label="1D column")
      call plot(time, sig_2d, "b--", label="2D strip")
      call xlabel("time (s)")
      call ylabel("vertical stress (kPa)")
      call title("Lowest particle, "//trim(names(i_soil)))
      call ylim(-2.2_wp*rho*gravity*height, 0.7_wp*rho*gravity*height)   ! room for the legend
      call legend(loc="upper right")
      call plot_grid(.true.)
   end subroutine run

   subroutine make_animation(i_soil)
      !! Left: the strip, coloured by vertical stress. Right: the same stress over the height, against the 1D column.
      integer, intent(in) :: i_soil
      character(60) :: label, filename
      real(wp) :: lowest, y_start(n_cells*ppc)
      integer  :: f, p_i

      filename = "output/soil_strip/"//trim(gifs(i_soil))//".gif"
      lowest   = minval(strip_frames(i_soil)%values)
      call figure(figsize=[7.0_wp, 4.5_wp], dpi=85.0_wp)
      do f = 0, strip_frames(i_soil)%n_frames
         call clf()
         call subplots_adjust(left=0.09_wp, right=0.97_wp, bottom=0.13_wp, top=0.9_wp, wspace=0.35_wp)
         call subplot(1, 2, 1)
         call draw_particles(strip_frames(i_soil)%x(:, :, f), [0.0_wp, 0.0_wp], [n_wide*h, height + 2*h], &
                             strip_frames(i_soil)%values(:, f), lowest, 0.0_wp)
         write(label, '(a, i0, a)') "2D strip, movement x ", nint(exaggerate), ", kPa"
         call title(trim(label))

         call subplot(1, 2, 2)
         y_start = column_frames(i_soil)%x(2, :, f)
         call plot(column_frames(i_soil)%values(:, f), y_start, "k-", label="1D column")
         call plot(strip_frames(i_soil)%values(:, f), [(y_start((p_i - 1)/n_row + 1), p_i = 1, n_row*n_cells*ppc)], "bo", &
                   markersize=3.0_wp, label="2D strip")
         call xlim(1.1_wp*lowest, 0.1_wp*abs(lowest))
         call ylim(0.0_wp, height + 2*h)
         call xlabel("vertical stress (kPa)")
         write(label, '(a, f5.3, a)') trim(names(i_soil))//", t = ", strip_frames(i_soil)%time(f), " s"
         call title(trim(label))
         call legend(loc="upper left")
         call add_frame()
      end do
      call save_animation(trim(filename), fps=15.0_wp)
      print '(a)', "Wrote "//trim(filename)
   end subroutine make_animation

   subroutine create_soil(i_soil, material)
      !! The same constrained modulus for both, so the same wave speed. Mohr-Coulomb without softening: residual = peak.
      integer,          intent(in)  :: i_soil
      type(material_t), intent(out) :: material
      real(wp) :: shear_modulus

      shear_modulus = modulus*(1 - 2*poisson(i_soil))/(2*(1 - poisson(i_soil)))
      if (i_soil == 1) then
         call create_material(material, linear_elastic_model(G=shear_modulus, nu=poisson(i_soil)))
      else
         call create_material(material, mcss_model(G=shear_modulus, nu=poisson(i_soil), c_peak=cohesion, c_res=cohesion, &
                                                   phi_peak=phi, phi_res=phi, psi_peak=0.0_wp, psi_res=0.0_wp, &
                                                   factor=0.0_wp))
      end if
   end subroutine create_soil

end program soil_strip
