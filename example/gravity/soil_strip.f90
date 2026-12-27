! The soil column in 2D: a strip of soil between two walls it can slide along, against the 1D column.
! Run with: fpm run --example soil_strip
!
! Gravity is switched on at once, as in soil_column with start = "sudden". The rollers stop the soil from moving
! sideways, so every row of the strip must do exactly what the 1D particle at the same height does. Both are run here.
program soil_strip
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, grid_2d_t, particles_2d_t, &
                      create_grid, set_wall, create_particles, step_motion, material_t, create_material, &
                      assign_particles, update_stress
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fplotlib, only: figure, plot, xlabel, ylabel, title, plot_grid => grid, legend, savefig, ylim
   implicit none

   ! Soil. Units: m, s, t, kN, kPa, per metre in z
   real(wp), parameter :: gravity = 9.81_wp, rho = 1.8_wp
   real(wp), parameter :: modulus = 20.0e3_wp         ! constrained (oedometric) modulus, kPa
   real(wp), parameter :: poisson = 0.3_wp
   real(wp), parameter :: shear_modulus = modulus*(1 - 2*poisson)/(2*(1 - poisson))
   real(wp), parameter :: height = 10.0_wp

   ! Resolution
   integer,  parameter :: basis = BASIS_QUADRATIC     ! BASIS_LINEAR or BASIS_QUADRATIC
   integer,  parameter :: n_cells = 20, n_wide = 4    ! cells in the height and in the width of the strip
   integer,  parameter :: ppc = 2                     ! particles per cell, in each direction
   integer,  parameter :: n_row = n_wide*ppc          ! particles in a row
   real(wp), parameter :: h = height/n_cells

   ! Time
   real(wp), parameter :: cfl = 0.5_wp, n_periods = 3.0_wp
   character(*), parameter :: scheme = "musl"         ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp      ! 0 = PIC, 1 = FLIP

   type(grid_1d_t)      :: grid_1d
   type(particles_1d_t) :: column
   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: strip
   type(material_t)     :: mat_1d(1), mat_2d(1)

   ! Results, one value per step
   real(wp), allocatable :: time(:), sig_1d(:), sig_2d(:)   ! vertical stress of the lowest particles
   real(wp) :: worst_sig, worst_u, worst_side               ! largest differences from 1D in the whole run

   real(wp) :: c, dt
   integer  :: n_steps, step

   ! ---- Set up -------------------------------------------------------------------------------
   c       = sqrt(modulus/rho)
   dt      = cfl*h/c
   n_steps = nint(n_periods*4*height/c/dt)

   call create_grid(grid_1d, x_min=0.0_wp, h=h, n_cells=n_cells+2, basis=basis)
   grid_1d%is_fixed(grid_1d%node_min) = .true.
   call create_particles(column, x_left=0.0_wp, length=height, np=n_cells*ppc, rho=rho)
   column%f_ext = -column%m*gravity
   call create_material(mat_1d(1), linear_elastic_model(G=shear_modulus, nu=poisson))
   call assign_particles(mat_1d, column%mat)

   call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=[n_wide, n_cells+2], basis=basis)
   call set_wall(grid, "left", "roller")
   call set_wall(grid, "right", "roller")
   call set_wall(grid, "bottom", "fixed")
   call create_particles(strip, x_min=[0.0_wp, 0.0_wp], length=[n_wide*h, height], np=[n_row, n_cells*ppc], rho=rho)
   strip%f_ext(2, :) = -strip%m*gravity
   call create_material(mat_2d(1), linear_elastic_model(G=shear_modulus, nu=poisson))
   call assign_particles(mat_2d, strip%mat)

   allocate(time(0:n_steps), sig_1d(0:n_steps), sig_2d(0:n_steps))
   worst_sig  = 0.0_wp
   worst_u    = 0.0_wp
   worst_side = 0.0_wp
   call record(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid_1d, column, dt, scheme, flip_fraction)
      call update_stress(mat_1d, column%deps, INTEGRATION_EULER, column%sig)

      call step_motion(grid, strip, dt, scheme, flip_fraction)
      call update_stress(mat_2d, strip%deps, INTEGRATION_EULER, strip%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   print '(a, i0, a, i0, a, i0)', "steps = ", n_steps, ", particles in 1D = ", column%np, ", in 2D = ", strip%np
   print '(a, 2f11.4, a)', "largest compression at the base, 1D and 2D: ", minval(sig_1d), minval(sig_2d), " kPa"
   print '(a)',            "largest difference from 1D, any particle at any time:"
   print '(a, es10.2, a)', "   vertical stress          ", worst_sig, " kPa"
   print '(a, es10.2, a)', "   vertical displacement    ", worst_u, " m"
   print '(a, es10.2, a)', "sideways motion, should be 0", worst_side, " m"
   call make_plot()

contains

   subroutine record(k)
      !! Stores the stress at the base at step k, and compares every particle of the strip with its 1D particle.
      integer, intent(in) :: k
      integer :: p_i, row

      time(k)   = k*dt
      sig_1d(k) = column%sig(1, 1)
      sig_2d(k) = strip%sig(2, 1)
      do p_i = 1, strip%np
         row = (p_i - 1)/n_row + 1
         worst_sig  = max(worst_sig, abs(strip%sig(2, p_i) - column%sig(1, row)))
         worst_u    = max(worst_u, abs(strip%x(2, p_i) - column%x(row)))
         worst_side = max(worst_side, abs(strip%x(1, p_i) - strip%x_start(1, p_i)))
      end do
   end subroutine record

   subroutine make_plot()
      character(*), parameter :: filename = "output/soil_strip/base_stress.png"

      call execute_command_line("mkdir -p output/soil_strip")
      call figure()
      call plot(time, sig_1d, "k-", label="1D column")
      call plot(time, sig_2d, "b--", label="2D strip")
      call xlabel("time (s)")
      call ylabel("vertical stress (kPa)")
      call title("Stress of the lowest particle")
      call ylim(-2.4_wp*rho*gravity*height, 0.4_wp*rho*gravity*height)
      call legend()
      call plot_grid(.true.)
      call savefig(filename)
      print '(a)', "Wrote "//filename
   end subroutine make_plot

end program soil_strip
