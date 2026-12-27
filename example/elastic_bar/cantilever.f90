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
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, set_wall, &
                      create_particles, step_motion, material_t, create_material, assign_particles, update_stress
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fplotlib, only: figure, plot, scatter, colorbar, subplot, subplots_adjust, xlabel, ylabel, title, &
                       plot_grid => grid, legend, savefig, xlim, ylim, clf, add_frame, save_animation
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

   integer, parameter :: n_frames = 59                      ! pictures in the GIF after the first one

   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: beam
   type(material_t)     :: materials(1)
   real(wp), allocatable :: time(:), tip(:), tip_exact(:)   ! downward deflection of the tip
   real(wp), allocatable :: x_low(:,:), sig_low(:)          ! the beam at its lowest: positions and stress along it
   real(wp), allocatable :: x_frames(:,:,:), sig_frames(:,:)   ! the same in every picture of the GIF
   real(wp) :: omega(3), dt
   integer  :: n_steps, step, first_low, frame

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
   allocate(x_frames(2, beam%np, 0:n_frames), sig_frames(beam%np, 0:n_frames))
   frame = 0
   call record(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, beam, dt, scheme, flip_fraction)
      call update_stress(materials, beam%deps, INTEGRATION_EULER, beam%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   first_low = maxloc(tip(0:n_steps), dim=1) - 1
   print '(a, i0, a, i0)', "steps = ", n_steps, ", particles = ", beam%np
   print '(a, 2f9.3, a)', "largest deflection of the tip, MPM and thin beam: ", 1000*maxval(tip), 1000*maxval(tip_exact), " mm"
   print '(a, f9.3, a)',  "  thin beam plus shear, about:                    ", &
      1000*maxval(tip_exact)*(1 + rest_shear/rest_bending), " mm"
   print '(a, 2f9.4, a)', "time of the largest deflection, MPM and thin beam:", time(first_low), &
      time(maxloc(tip_exact(0:n_steps), dim=1) - 1), " s"
   print '(a, 2f9.1, a)', "stress along the beam, largest pull and push:     ", maxval(sig_low), minval(sig_low), " kPa"
   call make_plot()
   call make_animation()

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
      if (k == nint(real(frame, wp)*n_steps/n_frames)) then
         x_frames(:, :, frame) = beam%x
         sig_frames(:, frame)  = beam%sig(1, :)
         frame = frame + 1
      end if
   end subroutine record

   subroutine make_plot()
      character(*), parameter :: filename = "output/cantilever/cantilever.png"

      call execute_command_line("mkdir -p output/cantilever")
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
      call scatter(x_low(1, :), x_low(2, :), s=22.0_wp, cvals=sig_low, cmap="coolwarm", vmin=-maxval(abs(sig_low)), &
                   vmax=maxval(abs(sig_low)))
      call colorbar()
      call xlim(0.0_wp, length + 2*h)
      call ylim(0.0_wp, bottom + height + 2*h)
      call xlabel("x (m)")
      call ylabel("y (m)")
      call title("At its lowest: stress along the beam (kPa), pull at the top and push at the bottom")
      call savefig(filename)
      print '(a)', "Wrote "//filename
   end subroutine make_plot

   subroutine make_animation()
      character(*), parameter :: filename = "output/cantilever/cantilever.gif"
      character(60) :: label
      real(wp) :: largest
      integer  :: f

      largest = maxval(abs(sig_frames))
      call figure(figsize=[8.0_wp, 3.6_wp], dpi=90.0_wp)
      do f = 0, n_frames
         call clf()
         call subplots_adjust(left=0.08_wp, right=0.97_wp, bottom=0.15_wp, top=0.9_wp)
         call scatter(x_frames(1, :, f), x_frames(2, :, f), s=18.0_wp, cvals=sig_frames(:, f), cmap="coolwarm", &
                      vmin=-largest, vmax=largest)
         call colorbar()
         call xlim(0.0_wp, length + 2*h)
         call ylim(0.0_wp, bottom + height + 2*h)
         call xlabel("x (m)")
         call ylabel("y (m)")
         write(label, '(a, f5.3, a)') "Stress along the beam (kPa), t = ", f*n_steps*dt/n_frames, " s"
         call title(trim(label))
         call add_frame()
      end do
      call save_animation(filename, fps=15.0_wp)
      print '(a)', "Wrote "//filename
   end subroutine make_animation

end program cantilever
