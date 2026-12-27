! Vibrating bar, the same model as vibrating_bar.f90, written with the 1D set-up and step wrappers.
! Fixed at x = 0, free at x = L, started in its first mode.
! Run with: fpm run --example vibrating_bar_wrapped
!
! Exact solution (small strain, linear elastic), with c = sqrt(young/rho) and omega = pi c / (2 L):
!   v(x, t) = v0 sin(pi x / (2 L)) cos(omega t)
!   u(x, t) = (v0 / omega) sin(pi x / (2 L)) sin(omega t)
! The total energy, kinetic plus strain, should stay at its starting value.
program vibrating_bar_wrapped
   use fortmpm, only: print_heading, print_result, &
                      wp, BASIS_LINEAR, grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion, &
                      material_t, create_material, assign_particles, update_stress, &
                      kinetic_energy, write_csv, plot_history, plot_energy
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   implicit none

   character(*), parameter :: folder = "output/vibrating_bar_wrapped/"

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
   type(material_t)     :: materials(1)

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
   ! Poisson's ratio 0, so that the bar follows Hooke's law with Young's modulus: G = young/2
   call create_material(materials(1), linear_elastic_model(G=young/2, nu=0.0_wp))
   call assign_particles(materials, bar%mat)
   bar%vel = v0*sin(pi*bar%x/(2*bar_length))           ! first mode

   allocate(time(0:n_steps), tip_disp(0:n_steps), tip_exact(0:n_steps), &
            kinetic(0:n_steps), strain_energy(0:n_steps))
   call record(0)

   call print_heading("Vibrating bar, "//scheme)
   call print_result("wave speed", c)
   call print_result("time step", dt)
   call print_result("period", period)
   call print_result("steps", n_steps)
   call print_result("FLIP fraction", flip_fraction)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, bar, dt, scheme, flip_fraction)
      call update_stress(materials, bar%deps, INTEGRATION_EULER, bar%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   call print_result("largest relative change in total energy", &
                     maxval(abs(kinetic + strain_energy - kinetic(0) - strain_energy(0)))/(kinetic(0) + strain_energy(0)))
   call write_csv(folder//"vibrating_bar_wrapped.csv", "time,tip_disp,tip_exact,kinetic,strain_energy,total", &
                  reshape([time, tip_disp, tip_exact, kinetic, strain_energy, kinetic + strain_energy], [n_steps + 1, 6]))
   call plot_history(folder//"vibrating_bar_wrapped_tip.png", time, tip_disp, "tip displacement", "Vibrating bar, first mode", &
                     exact=tip_exact, x_label="time")
   call plot_energy(folder//"vibrating_bar_wrapped_energy.png", time, kinetic, strain_energy, x_label="time")

contains

   subroutine record(k)
      !! Stores the tip displacement, the exact one, and the energies at step k.
      integer, intent(in) :: k
      time(k)          = k*dt
      tip_disp(k)      = bar%x(bar%np) - bar%x_start(bar%np)
      tip_exact(k)     = v0/omega*sin(pi*bar%x_start(bar%np)/(2*bar_length))*sin(omega*time(k))
      kinetic(k)       = kinetic_energy(bar%m, bar%vel)
      strain_energy(k) = 0.5_wp*sum(bar%vol*bar%sig(1, :)*bar%eps(1, :))
   end subroutine record

end program vibrating_bar_wrapped
