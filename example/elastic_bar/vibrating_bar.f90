! Vibrating bar: fixed at x = 0, free at x = L, started in its first mode.
! Run with: fpm run --example vibrating_bar
!
! Exact solution (small strain, linear elastic), with c = sqrt(young/rho) and omega = pi c / (2 L):
!   v(x, t) = v0 sin(pi x / (2 L)) cos(omega t)
!   u(x, t) = (v0 / omega) sin(pi x / (2 L)) sin(omega t)
! The total energy, kinetic plus strain, should stay at its starting value.
program vibrating_bar
   use fortmpm, only: wp, BASIS_LINEAR, N_GHOST, particles_to_grid, internal_force, update_grid, update_particle_velocity, &
                      update_strain, move_particles, update_stress_elastic, is_inside
   use fplotlib, only: plot, xlabel, ylabel, title, grid, legend, savefig, figure
   implicit none

   ! Material and bar
   real(wp), parameter :: pi = acos(-1.0_wp)
   real(wp), parameter :: young = 100.0_wp, rho = 1.0_wp, bar_length = 1.0_wp
   real(wp), parameter :: v0 = 0.1_wp                ! starting velocity amplitude: small, so no cell crossing

   ! Grid: one extra cell past the free end, so the bar can stretch without leaving the grid
   integer,  parameter :: n_cells_bar = 10, ppc = 2  ! cells in the bar, particles per cell
   real(wp), parameter :: x0 = 0.0_wp, h = bar_length/n_cells_bar
   integer,  parameter :: nn = n_cells_bar + 2, np = n_cells_bar*ppc

   ! Time
   real(wp), parameter :: cfl = 0.5_wp               ! fraction of the largest stable time step
   real(wp), parameter :: n_periods = 20.0_wp
   character(*), parameter :: scheme = "musl"     ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp     ! 0 = PIC, 1 = FLIP
   real(wp), parameter :: min_mass = 1.0e-10_wp

   ! Particles
   real(wp) :: xp(np), x_start(np), mp(np), vp(np), volp(np), eps(6, np), sig(6, np), deps(6, np)

   ! Grid
   ! The arrays also hold N_GHOST ghost nodes at each end. Linear shape functions never reach them.
   real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: grid_mass, grid_mom, grid_f, grid_acc, grid_vel
   real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: grid_vel_strain           ! grid velocity used for the strain
   real(wp), dimension(1-N_GHOST:nn+N_GHOST) :: zero_f, grid_acc_unused   ! for the second P2G of MUSL
   logical,  dimension(1-N_GHOST:nn+N_GHOST) :: is_fixed

   ! Results, one value per step
   real(wp), allocatable :: time(:), tip_disp(:), tip_exact(:), kinetic(:), strain_energy(:)

   real(wp) :: c, omega, period, dt
   integer  :: n_steps, step, p_i

   ! ---- Set up -------------------------------------------------------------------------------
   c      = sqrt(young/rho)
   omega  = pi*c/(2*bar_length)
   period = 2*pi/omega                               ! = 4 L / c
   dt     = cfl*h/c
   n_steps = nint(n_periods*period/dt)

   ! Particles evenly spaced in each cell, at the centres of ppc equal pieces
   do p_i = 1, np
      xp(p_i) = (real(p_i, wp) - 0.5_wp)*bar_length/np
   end do
   x_start = xp
   volp = bar_length/np                              ! unit cross-section
   mp   = rho*volp
   vp   = v0*sin(pi*xp/(2*bar_length))               ! first mode
   eps = 0.0_wp
   sig = 0.0_wp

   zero_f = 0.0_wp

   is_fixed    = .false.
   is_fixed(1) = .true.                              ! node 1 is at x = 0, on the wall

   allocate(time(0:n_steps), tip_disp(0:n_steps), tip_exact(0:n_steps), &
            kinetic(0:n_steps), strain_energy(0:n_steps))
   call record(0)

   print '(a, f8.4, a, es10.3, a, f8.4, a, i0)', "c =", c, ", dt =", dt, ", period =", period, ", steps = ", n_steps
   print '(a, a, a, f5.2)', "scheme = ", scheme, ", flip_fraction =", flip_fraction

   ! ---- Time loop ----------------------------------------------------------------------------
   ! USL:  P2G, force, grid update, particle velocity, strain, stress, move.
   ! MUSL: the same, but before the strain the new particle velocities are mapped back to the grid
   !       (a second P2G), and the strain uses that smoother grid velocity. The move still uses the
   !       grid velocity from the grid update. Strain before move, so gradients are at the old positions.

   do step = 1, n_steps

      call particles_to_grid(xp, mp, vp, x0, h, nn, BASIS_LINEAR, grid_mass, grid_mom)

      ! Writing internal force to grid_f since there is no external forcing
      call internal_force(xp, volp, sig, x0, h, nn, BASIS_LINEAR, grid_f)

      call update_grid(nn, grid_mass, grid_mom, grid_f, dt, is_fixed, min_mass, grid_acc, grid_vel)

      call update_particle_velocity(xp, x0, h, nn, BASIS_LINEAR, grid_vel, grid_acc, dt, flip_fraction, vp)

      select case (scheme)
      case ("usl")
         grid_vel_strain = grid_vel
      case ("musl")
         ! Second P2G. update_grid with zero force gives momentum/mass, with fixed and empty nodes zeroed.
         call particles_to_grid(xp, mp, vp, x0, h, nn, BASIS_LINEAR, grid_mass, grid_mom)
         call update_grid(nn, grid_mass, grid_mom, zero_f, dt, is_fixed, min_mass, grid_acc_unused, grid_vel_strain)
      case default
         error stop "scheme must be usl or musl"
      end select

      call update_strain(xp, x0, h, nn, BASIS_LINEAR, grid_vel_strain, dt, deps, eps, volp)

      call update_stress_elastic(deps, young, sig)

      call move_particles(x0, h, nn, BASIS_LINEAR, grid_vel, dt, xp)

      do p_i = 1, np
         if (.not. is_inside(xp(p_i), x0, h, nn)) error stop "a particle left the grid"
      end do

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
      tip_disp(k)      = xp(np) - x_start(np)
      tip_exact(k)     = v0/omega*sin(pi*x_start(np)/(2*bar_length))*sin(omega*time(k))
      kinetic(k)       = 0.5_wp*sum(mp*vp**2)
      strain_energy(k) = 0.5_wp*sum(volp*sig(1, :)*eps(1, :))
   end subroutine record

   subroutine write_csv()
      integer :: u, k
      call execute_command_line("mkdir -p output/vibrating_bar")
      open(newunit=u, file="output/vibrating_bar/vibrating_bar.csv", status="replace", action="write")
      write(u, '(a)') "time,tip_disp,tip_exact,kinetic,strain_energy,total"
      do k = 0, n_steps
         write(u, '(5(es16.8, ","), es16.8)') time(k), tip_disp(k), tip_exact(k), kinetic(k), strain_energy(k), &
            kinetic(k) + strain_energy(k)
      end do
      close(u)
      print '(a)', "Wrote output/vibrating_bar/vibrating_bar.csv"
   end subroutine write_csv

   subroutine make_plots()
      call figure()
      call plot(time, tip_exact, "k-", label="exact")
      call plot(time, tip_disp, "b--", label="MPM")
      call xlabel("time")
      call ylabel("tip displacement")
      call title("Vibrating bar, first mode")
      call legend()
      call grid(.true.)
      call savefig("output/vibrating_bar/vibrating_bar_tip.png")

      call figure()
      call plot(time, kinetic, "r-", label="kinetic")
      call plot(time, strain_energy, "b-", label="strain")
      call plot(time, kinetic + strain_energy, "k-", label="total")
      call xlabel("time")
      call ylabel("energy")
      call title("Energy budget")
      call legend()
      call grid(.true.)
      call savefig("output/vibrating_bar/vibrating_bar_energy.png")
      print '(a)', "Wrote output/vibrating_bar/vibrating_bar_tip.png and output/vibrating_bar/vibrating_bar_energy.png"
   end subroutine make_plots

end program vibrating_bar
