! Cantilever: an elastic beam held at its left end, with gravity switched on at once. It swings about its resting shape.
! Run with: fpm run --example cantilever
!
! This needs what 1D does not have: normal stress that changes sign over the height of the beam, and shear.
!
! Exact deflection of the tip for a thin beam and small deflections (Euler-Bernoulli), with m the mass and q the weight
! per metre of beam, and the bending stiffness of plane strain, EI = E/(1 - nu**2) H**3/12:
!   w(t) = sum_n a_n (1 - cos(omega_n t)),   omega_n = (b_n/L)**2 sqrt(EI/m),   a_n = q p_n/(m omega_n**2)
! The first three modes are enough. Shear makes the real beam a little softer: q L**2/(2 k G H) more at rest, k = 5/6.
program cantilever
   use fortmpm, only: print_heading, print_result, &
                      wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, set_wall, &
                      create_particles, step_motion, material_t, create_material, assign_particles, update_stress, &
                      frames_2d_t, create_frames, record_frame, animate_particles, draw_particles, make_folder
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fplotlib, only: figure, plot, subplot, subplots_adjust, xlabel, ylabel, title, plot_grid => grid, legend, savefig
   implicit none

   ! Beam. Units: m, s, t, kN, kPa, per metre in z
   real(wp), parameter :: young = 1.0e6_wp, poisson = 0.25_wp, rho = 2.0_wp, gravity = 9.81_wp
   real(wp), parameter :: length = 8.0_wp, height = 1.0_wp
   real(wp), parameter :: shear_modulus = young/(2*(1 + poisson))
   real(wp), parameter :: modulus = 2*shear_modulus*(1 - poisson)/(1 - 2*poisson)   ! constrained modulus, for the time step

   ! Resolution
   integer,  parameter :: basis = BASIS_QUADRATIC           ! BASIS_LINEAR or BASIS_QUADRATIC
   integer,  parameter :: n_high = 4, ppc = 2               ! cells in the height, particles per cell in each direction
   real(wp), parameter :: h = height/n_high
   real(wp), parameter :: bottom = 1.0_wp                   ! height of the beam's underside above the grid's edge

   real(wp), parameter :: picture(2) = [length + 2*h, bottom + height + 2*h]   ! top right corner of the plots

   ! Time
   real(wp), parameter :: n_periods = 1.5_wp, cfl = 0.4_wp
   character(*), parameter :: scheme = "musl"               ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp            ! 0 = PIC, 1 = FLIP

   ! Thin beam theory: b_n, and p_n, the share of an even load that goes to each mode, at the tip
   real(wp), parameter :: b(3) = [1.8751_wp, 4.6941_wp, 7.8548_wp]
   real(wp), parameter :: p(3) = [1.5660_wp, -0.8679_wp, 0.5088_wp]
   real(wp), parameter :: ei = young/(1 - poisson**2)*height**3/12
   real(wp), parameter :: m = rho*height, q = m*gravity
   real(wp), parameter :: rest_bending = q*length**4/(8*ei)
   real(wp), parameter :: rest_shear = q*length**2/(2*(5.0_wp/6.0_wp)*shear_modulus*height)

   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: beam
   type(material_t)     :: materials(1)
   real(wp), allocatable :: time(:), tip(:), tip_exact(:)   ! downward deflection of the tip
   real(wp), allocatable :: x_low(:,:), sig_low(:)          ! the beam at its lowest: positions and stress along it
   type(frames_2d_t) :: frames                              ! the same in every picture of the GIF
   real(wp) :: omega(3), dt
   integer  :: n_steps, step, first_low

   ! ---- Set up -------------------------------------------------------------------------------
   omega   = (b/length)**2*sqrt(ei/m)
   dt      = cfl*h/sqrt(modulus/rho)
   n_steps = nint(n_periods*2*acos(-1.0_wp)/omega(1)/dt)

   call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[nint(length/h) + 2, nint((bottom + height)/h) + 2], &
                    basis=basis)
   call set_wall(grid, "left", "fixed")
   call create_particles(beam, x_min=[0.0_wp, bottom], length=[length, height], np=[nint(length/h), n_high]*ppc, rho=rho)
   beam%f_ext(2, :) = -beam%m*gravity
   call create_material(materials(1), linear_elastic_model(G=shear_modulus, nu=poisson))
   call assign_particles(materials, beam%mat)

   allocate(time(0:n_steps), tip(0:n_steps), tip_exact(0:n_steps))
   call create_frames(frames, beam%np, n_steps)
   call record(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, beam, dt, scheme, flip_fraction)
      call update_stress(materials, beam%deps, INTEGRATION_EULER, beam%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   first_low = maxloc(tip(0:n_steps), dim=1) - 1
   call print_heading("Cantilever, against a thin beam")
   call print_result("steps", n_steps)
   call print_result("particles", beam%np)
   call print_result("largest deflection of the tip", 1000*maxval(tip), "mm", exact=1000*maxval(tip_exact))
   call print_result("  thin beam plus shear, about", 1000*maxval(tip_exact)*(1 + rest_shear/rest_bending), "mm")
   call print_result("time of the largest deflection", time(first_low), "s", &
                     exact=time(maxloc(tip_exact(0:n_steps), dim=1) - 1))
   call print_result("stress along the beam, largest pull and push", [maxval(sig_low), minval(sig_low)], "kPa")
   call make_plot()
   call animate_particles("output/cantilever/cantilever.gif", frames, [0.0_wp, 0.0_wp], picture, "Stress along the beam (kPa)", &
                          vmin=-maxval(abs(frames%values)), vmax=maxval(abs(frames%values)), cmap="coolwarm", &
                          marker_size=18.0_wp, fps=15.0_wp)

contains

   subroutine record(k)
      !! Stores the deflection of the tip at step k, and the whole beam if it is lower than ever before.
      integer, intent(in) :: k
      logical :: is_last(beam%np)

      is_last = beam%x_start(1, :) > length - h/ppc                ! the last column of particles
      time(k)      = k*dt
      tip(k)       = sum(beam%x_start(2, :) - beam%x(2, :), mask=is_last)/count(is_last)
      tip_exact(k) = sum(q*p/(m*omega**2)*(1 - cos(omega*time(k))))
      if (tip(k) >= maxval(tip(0:k))) then
         x_low   = beam%x
         sig_low = beam%sig(1, :)
      end if
      call record_frame(frames, k, time(k), beam%x, beam%sig(1, :))
   end subroutine record

   subroutine make_plot()
      character(*), parameter :: filename = "output/cantilever/cantilever.png"

      call make_folder(filename)
      call figure(figsize=[9.0_wp, 7.0_wp], dpi=100.0_wp)
      call subplots_adjust(left=0.1_wp, right=0.95_wp, bottom=0.08_wp, top=0.95_wp, hspace=0.35_wp)

      call subplot(2, 1, 1)
      call plot(time, 1000*tip_exact, "k-", label="thin beam, exact")
      call plot(time, 1000*tip, "b--", label="MPM")
      call xlabel("time (s)")
      call ylabel("deflection of the tip (mm)")
      call title("Cantilever under its own weight")
      call legend(loc="lower right")
      call plot_grid(.true.)

      call subplot(2, 1, 2)
      call draw_particles(x_low, [0.0_wp, 0.0_wp], picture, sig_low, -maxval(abs(sig_low)), maxval(abs(sig_low)), &
                          "coolwarm", marker_size=22.0_wp)
      call title("At its lowest: stress along the beam (kPa), pull at the top and push at the bottom")
      call savefig(filename)
      print '(a)', "Wrote "//filename
   end subroutine make_plot

end program cantilever
