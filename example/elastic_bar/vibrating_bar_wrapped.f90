! Vibrating bar, the same model as vibrating_bar.f90, written with the 1D set-up and step wrappers.
! Fixed at x = 0, free at x = L, started in its first mode.
! Run with: fpm run --example vibrating_bar_wrapped
!
! Exact solution (small strain, linear elastic), with c = sqrt(young/rho) and omega = pi c / (2 L):
!   v(x, t) = v0 sin(pi x / (2 L)) cos(omega t)
!   u(x, t) = (v0 / omega) sin(pi x / (2 L)) sin(omega t)
! The total energy, kinetic plus strain, should stay at its starting value.
program vibrating_bar_wrapped
   use fortmpm, only: wp, BASIS_LINEAR, grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion, update_stress_elastic
   use fplotlib, only: plot, xlabel, ylabel, title, plot_grid => grid, legend, savefig, figure
   implicit none

   ! Material and bar
   real(wp), parameter :: pi = acos(-1.0_wp)
   real(wp), parameter :: young = 100.0_wp, rho = 1.0_wp, bar_length = 1.0_wp
   real(wp), parameter :: v0 = 0.1_wp                ! starting velocity amplitude: small, so no cell crossing

   ! Resolution
   integer,  parameter :: n_cells_bar = 10, ppc = 2  ! cells in the bar, particles per cell
   real(wp), parameter :: h = bar_length/n_cells_bar

   ! Time
   real(wp), parameter :: cfl = 0.5_wp               ! fraction of the largest stable time step
   real(wp), parameter :: n_periods = 20.0_wp
   character(*), parameter :: scheme = "musl"        ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp     ! 0 = PIC, 1 = FLIP

   type(grid_1d_t)      :: grid
   type(particles_1d_t) :: bar

   ! Results, one value per step
   real(wp), allocatable :: time(:), tip_disp(:), tip_exact(:), kinetic(:), strain_energy(:)

   real(wp) :: c, omega, period, dt
   integer  :: n_steps, step

   ! ---- Set up -------------------------------------------------------------------------------
   c      = sqrt(young/rho)
   omega  = pi*c/(2*bar_length)
   period = 2*pi/omega                               ! = 4 L / c
   dt     = cfl*h/c
   n_steps = nint(n_periods*period/dt)

   ! One extra cell past the free end, so the bar can stretch without leaving the grid
   call create_grid(grid, x_min=0.0_wp, h=h, n_cells=n_cells_bar + 1, basis=BASIS_LINEAR)
   grid%is_fixed(grid%node_min) = .true.                         ! the node at x = 0, on the wall

   call create_particles(bar, x_left=0.0_wp, length=bar_length, np=n_cells_bar*ppc, rho=rho)
   bar%vel = v0*sin(pi*bar%x/(2*bar_length))           ! first mode

   allocate(time(0:n_steps), tip_disp(0:n_steps), tip_exact(0:n_steps), &
            kinetic(0:n_steps), strain_energy(0:n_steps))
   call record(0)

   print '(a, f8.4, a, es10.3, a, f8.4, a, i0)', "c =", c, ", dt =", dt, ", period =", period, ", steps = ", n_steps
   print '(a, a, a, f5.2)', "scheme = ", scheme, ", flip_fraction =", flip_fraction

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, bar, dt, scheme, flip_fraction)
      call update_stress_elastic(bar%deps, young, bar%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   print '(a, es10.3)', "largest relative change in total energy:", &
      maxval(abs(kinetic + strain_energy - kinetic(0) - strain_energy(0)))/(kinetic(0) + strain_energy(0))
   call write_csv()
   call make_plots()

contains

   subroutine record(k)
      !! Stores the tip displacement, the exact one, and the energies at step k.
      integer, intent(in) :: k
      time(k)          = k*dt
      tip_disp(k)      = bar%x(bar%np) - bar%x_start(bar%np)
      tip_exact(k)     = v0/omega*sin(pi*bar%x_start(bar%np)/(2*bar_length))*sin(omega*time(k))
      kinetic(k)       = 0.5_wp*sum(bar%m*bar%vel**2)
      strain_energy(k) = 0.5_wp*sum(bar%vol*bar%sig(1, :)*bar%eps(1, :))
   end subroutine record

   subroutine write_csv()
      integer :: u, k
      call execute_command_line("mkdir -p output/vibrating_bar_wrapped")
      open(newunit=u, file="output/vibrating_bar_wrapped/vibrating_bar_wrapped.csv", status="replace", action="write")
      write(u, '(a)') "time,tip_disp,tip_exact,kinetic,strain_energy,total"
      do k = 0, n_steps
         write(u, '(5(es16.8, ","), es16.8)') time(k), tip_disp(k), tip_exact(k), kinetic(k), strain_energy(k), &
            kinetic(k) + strain_energy(k)
      end do
      close(u)
      print '(a)', "Wrote output/vibrating_bar_wrapped/vibrating_bar_wrapped.csv"
   end subroutine write_csv

   subroutine make_plots()
      call figure()
      call plot(time, tip_exact, "k-", label="exact")
      call plot(time, tip_disp, "b--", label="MPM")
      call xlabel("time")
      call ylabel("tip displacement")
      call title("Vibrating bar, first mode")
      call legend()
      call plot_grid(.true.)
      call savefig("output/vibrating_bar_wrapped/vibrating_bar_wrapped_tip.png")

      call figure()
      call plot(time, kinetic, "r-", label="kinetic")
      call plot(time, strain_energy, "b-", label="strain")
      call plot(time, kinetic + strain_energy, "k-", label="total")
      call xlabel("time")
      call ylabel("energy")
      call title("Energy budget")
      call legend()
      call plot_grid(.true.)
      call savefig("output/vibrating_bar_wrapped/vibrating_bar_wrapped_energy.png")
      print '(a)', "Wrote output/vibrating_bar_wrapped/vibrating_bar_wrapped_tip.png", &
         "Wrote output/vibrating_bar_wrapped/vibrating_bar_wrapped_energy.png"
   end subroutine make_plots

end program vibrating_bar_wrapped
