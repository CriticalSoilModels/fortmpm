! Mohr-Coulomb soil column under its own weight: does it yield, and what is the sideways stress?
! Run with: fpm run --example soil_column_mc
!
! The same column as soil_column, without softening. It runs twice, and only Poisson's ratio differs.
! Compressed from zero stress without sideways strain, an elastic soil keeps
!    sideways / vertical stress = K0 = nu/(1 - nu),
! and Mohr-Coulomb without cohesion yields when that ratio drops to Ka = (1 - sin(phi))/(1 + sin(phi)).
!    nu = 0.3:  K0 = 0.43 is above Ka = 0.33: no yielding
!    nu = 0.2:  K0 = 0.25 is below it: yields at every depth, and the ratio stays at Ka
!
! load = "ramped"   gravity grows slowly, so the column stays close to rest. The clean check of the ratio.
! load = "sudden"   gravity is switched on at once: the column swings, and unloads too.
!                   Near the top it is pulled into tension. The soil has no strength there and many stress updates
!                   fail: those particles keep their old stress, so only trust the first swing down.
program soil_column_mc
   use fortmpm, only: print_heading, print_result, print_columns, print_row, &
                      wp, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion, &
                      material_t, create_material, assign_particles, update_stress, mpm_status_t
   use critical_soil_models, only: mcss_model, integrator_params_t, INTEGRATION_EULER
   use fplotlib, only: plot, xlabel, ylabel, title, plot_grid => grid, legend, savefig, figure, subplot, constrained_layout, &
                       xlim, ylim
   implicit none

   character(*), parameter :: load = "ramped"         ! ramped or sudden

   ! Soil. Units: m, s, t, kN, kPa
   integer,  parameter :: n_cases = 2
   real(wp), parameter :: poisson(n_cases) = [0.3_wp, 0.2_wp]
   real(wp), parameter :: gravity  = 9.81_wp          ! m/s2
   real(wp), parameter :: rho      = 1.8_wp           ! density, t/m3
   real(wp), parameter :: modulus  = 20.0e3_wp        ! elastic constrained (oedometric) modulus, kPa
   real(wp), parameter :: phi      = 30.0_wp          ! friction angle, degrees
   real(wp), parameter :: psi      = 0.0_wp           ! dilation angle, degrees
   real(wp), parameter :: cohesion = 0.1_wp           ! kPa, nearly none. With 0, updates fail where the stress is near zero
   real(wp), parameter :: height   = 10.0_wp          ! m
   real(wp), parameter :: sin_phi  = sin(phi*acos(-1.0_wp)/180)
   real(wp), parameter :: ka       = (1 - sin_phi)/(1 + sin_phi)   ! sideways / vertical stress when yielding

   ! Resolution and time
   integer,  parameter :: n_cells = 20, ppc = 2       ! cells in the column, particles per cell
   integer,  parameter :: np = n_cells*ppc
   real(wp), parameter :: h = height/n_cells
   real(wp), parameter :: cfl = 0.5_wp                ! fraction of the largest stable time step
   real(wp), parameter :: ramp_periods = 10.0_wp      ! time to full gravity, in periods of the elastic column
   real(wp), parameter :: after_periods = 2.0_wp      ! and how long to go on after that

   real(wp) :: depth(np), sig_static(np)              ! starting depth, and exact vertical stress at rest

   ! Results, one column per case
   real(wp), allocatable :: time(:), sig_v(:,:), sig_h(:,:)   ! of the lowest particle, at every step
   real(wp) :: ratio(np, n_cases)                     ! sideways / vertical stress when the base is compressed most
   real(wp) :: plastic(np, n_cases)                   ! plastic strain at that moment
   real(wp) :: settlement(n_cases)                    ! of the top, largest
   integer  :: n_failed(n_cases)                      ! failed stress updates

   real(wp) :: c, period, dt, t_ramp
   integer  :: n_steps, i_case

   ! ---- Run ----------------------------------------------------------------------------------
   c       = sqrt(modulus/rho)
   period  = 4*height/c
   dt      = cfl*h/c
   select case (load)
   case ("ramped")
      t_ramp = ramp_periods*period
   case ("sudden")
      t_ramp = 0.0_wp
   case default
      error stop "load must be ramped or sudden"
   end select
   n_steps = nint((t_ramp + after_periods*period)/dt)

   allocate(time(0:n_steps), sig_v(0:n_steps, n_cases), sig_h(0:n_steps, n_cases))
   do i_case = 1, n_cases
      call run(i_case)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   call print_heading("Soil column with Mohr-Coulomb, load = "//load)
   call print_result("steps", n_steps)
   call print_result("vertical stress at rest, lowest particle", sig_static(1), "kPa")
   call print_result("sideways / vertical stress if it yields, Ka", ka)
   print '(a)', "When the base is compressed most:"
   call print_columns([character(17) :: "Poisson's ratio", "stress (kPa)", "settlement (mm)", "ratio, base", "elastic K0", &
                                        "yielded (%)", "failed updates"])
   do i_case = 1, n_cases
      call print_row([poisson(i_case), minval(sig_v(:, i_case)), 1000*settlement(i_case), ratio(1, i_case), &
                      k0_elastic(poisson(i_case)), 100*real(count(plastic(:, i_case) > 0.0_wp), wp)/np, &
                      real(n_failed(i_case), wp)])
   end do
   call make_plots()

contains

   pure real(wp) function k0_elastic(nu)
      !! Sideways / vertical stress of an elastic soil without sideways strain.
      real(wp), intent(in) :: nu
      k0_elastic = nu/(1 - nu)
   end function k0_elastic

   subroutine run(i_case)
      !! The whole simulation for one Poisson's ratio.
      integer, intent(in) :: i_case

      type(grid_1d_t)      :: grid
      type(particles_1d_t) :: soil
      type(material_t)     :: materials(1)
      type(mpm_status_t)   :: status
      real(wp), allocatable :: weight(:)
      real(wp) :: shear_modulus
      integer  :: step

      ! Two spare cells above the surface, for the soil to move into
      call create_grid(grid, x_min=0.0_wp, h=h, n_cells=n_cells+2, basis=BASIS_QUADRATIC)
      grid%is_fixed(grid%node_min) = .true.
      call create_particles(soil, x_left=0.0_wp, length=height, np=np, rho=rho)

      ! The same constrained modulus in both cases, so the same wave speed. Residual = peak: no softening
      shear_modulus = modulus*(1 - 2*poisson(i_case))/(2*(1 - poisson(i_case)))
      call create_material(materials(1), mcss_model(G=shear_modulus, nu=poisson(i_case), c_peak=cohesion, c_res=cohesion, &
                                                    phi_peak=phi, phi_res=phi, psi_peak=psi, psi_res=psi, factor=0.0_wp))
      call assign_particles(materials, soil%mat)

      depth      = height - soil%x_start
      sig_static = -rho*gravity*depth
      weight     = -soil%m*gravity

      settlement(i_case) = 0.0_wp
      n_failed(i_case)   = 0
      time(0) = 0.0_wp
      sig_v(0, i_case) = 0.0_wp
      sig_h(0, i_case) = 0.0_wp
      do step = 1, n_steps
         time(step) = step*dt
         soil%f_ext = load_fraction(time(step))*weight
         call step_motion(grid, soil, dt, "musl", 1.0_wp)
         call update_stress(materials, soil%deps, INTEGRATION_EULER, soil%sig, status=status)
         if (status%failed()) then
            if (n_failed(i_case) == 0) then
               call print_result("first failed stress update: Poisson's ratio", poisson(i_case))
               call print_result("  step", step)
               call print_result("  message", trim(status%message))
            end if
            n_failed(i_case) = n_failed(i_case) + status%n_failed
         end if

         sig_v(step, i_case) = soil%sig(1, 1)
         sig_h(step, i_case) = soil%sig(2, 1)
         settlement(i_case)  = max(settlement(i_case), soil%x_start(np) - soil%x(np))
         if (soil%sig(1, 1) <= minval(sig_v(0:step, i_case))) then
            ratio(:, i_case)   = soil%sig(2, :)/soil%sig(1, :)
            plastic(:, i_case) = materials(1)%state(10, :)     ! accumulated plastic strain, the last state variable
         end if
      end do
   end subroutine run

   pure real(wp) function load_fraction(t)
      !! Part of gravity that acts at time t: from 0 to 1 over t_ramp, starting and ending smoothly.
      real(wp), intent(in) :: t
      real(wp) :: s

      load_fraction = 1.0_wp
      if (t >= t_ramp) return
      s = t/t_ramp
      load_fraction = s**2*(3 - 2*s)
   end function load_fraction

   subroutine make_plots()
      character(*), parameter :: folder = "output/soil_column_mc/"//load//"/"
      character(*), parameter :: colours(n_cases) = ["#1f77b4", "#d95f02"]
      character(20) :: label
      real(wp) :: v_max
      integer  :: i

      v_max = 1.1_wp*maxval(-sig_v)
      call execute_command_line("mkdir -p "//folder)
      call figure(figsize=[13.0_wp, 4.8_wp], dpi=100.0_wp)
      call constrained_layout()

      call subplot(1, 3, 1)
      do i = 1, n_cases
         write(label, '(a, f3.1)') "nu = ", poisson(i)
         call plot(time, -sig_v(:, i), color=colours(i), label=trim(label))
      end do
      call plot([0.0_wp, time(n_steps)], -[sig_static(1), sig_static(1)], "k--", label="at rest")
      call xlabel("time (s)")
      call ylabel("vertical stress (kPa), compression positive")
      call title("Lowest particle")
      call legend(loc="lower right")
      call plot_grid(.true.)

      call subplot(1, 3, 2)
      do i = 1, n_cases
         write(label, '(a, f3.1)') "nu = ", poisson(i)
         call plot(-sig_v(:, i), -sig_h(:, i), color=colours(i), label=trim(label))
      end do
      call plot([0.0_wp, v_max], ka*[0.0_wp, v_max], "k--", label="yield, Ka")
      call xlabel("vertical stress (kPa)")
      call ylabel("sideways stress (kPa)")
      call title("Stress path of the lowest particle")
      call legend(loc="upper left")
      call plot_grid(.true.)

      call subplot(1, 3, 3)
      do i = 1, n_cases
         write(label, '(a, f3.1)') "nu = ", poisson(i)
         call plot(ratio(:, i), height - depth, "o", color=colours(i), label=trim(label))
      end do
      call plot([ka, ka], [0.0_wp, height], "k--", label="yield, Ka")
      call xlim(0.15_wp, 0.48_wp)
      call ylim(0.0_wp, height)
      call xlabel("sideways / vertical stress")
      call ylabel("height above the base (m)")
      call title("All particles, base compressed most")
      call legend(loc="upper left")
      call plot_grid(.true.)

      call savefig(folder//"stress.png")
      print '(a)', "Wrote "//folder//"stress.png"
   end subroutine make_plots

end program soil_column_mc
