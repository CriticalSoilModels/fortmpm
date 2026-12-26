! Soil column under its own weight: fixed at the bottom, free at the top, x pointing up from the base.
! Run with: fpm run --example soil_column
!
! start = "k0"      every particle starts with the stress of the soil above it, so the column should stay at rest.
! start = "sudden"  zero stress, and gravity is switched on at once: the column swings about the state above.
!
! The soil is a model from critical-soil-models, linear elastic for now. The exact stress is for small strain.
program soil_column
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, create_grid, create_particles, &
                      step_motion, material_t, create_material, assign_particles, update_stress
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER, status_message, CSM_OK
   use fplotlib, only: plot, xlabel, ylabel, title, plot_grid => grid, legend, savefig, figure, clf, xlim, ylim, &
                       add_frame, save_animation
   implicit none

   ! How the run starts
   character(*), parameter :: start = "sudden"            ! k0 or sudden

   ! Soil. Units: m, s, t, kN, kPa
   real(wp), parameter :: gravity = 9.81_wp           ! m/s2
   real(wp), parameter :: rho = 1.8_wp                ! density, t/m3
   real(wp), parameter :: modulus = 20.0e3_wp         ! constrained (oedometric) modulus, kPa: no sideways strain in 1D
   real(wp), parameter :: poisson = 0.3_wp            ! Poisson's ratio
   real(wp), parameter :: shear_modulus = modulus*(1 - 2*poisson)/(2*(1 - poisson))
   real(wp), parameter :: k0 = poisson/(1 - poisson)  ! sideways stress / vertical stress, elastic without sideways strain
   real(wp), parameter :: height = 10.0_wp            ! m

   ! Resolution
   integer,  parameter :: basis = BASIS_QUADRATIC     ! BASIS_LINEAR or BASIS_QUADRATIC
   integer,  parameter :: n_cells = 20, ppc = 2       ! cells in the column, particles per cell
   real(wp), parameter :: h = height/n_cells

   ! Time
   real(wp), parameter :: cfl = 0.5_wp                ! fraction of the largest stable time step
   real(wp), parameter :: n_periods = 3.0_wp
   character(*), parameter :: scheme = "musl"         ! usl or musl
   character(*), parameter :: integration = INTEGRATION_EULER   ! stress update: how the soil model is integrated
   real(wp), parameter :: flip_fraction = 1.0_wp      ! 0 = PIC, 1 = FLIP

   type(grid_1d_t)      :: grid
   type(particles_1d_t) :: soil
   type(material_t)     :: materials(1)               ! soil%mat is 1 for every particle
   real(wp), allocatable :: depth(:)                  ! starting depth of each particle below the surface
   real(wp), allocatable :: sig_static(:)             ! exact stress of the column at rest

   ! Results, one value per step
   real(wp), allocatable :: time(:), sig_base(:), top_disp(:), v_max(:)
   real(wp), allocatable :: sig_history(:,:)          ! stress of every particle at every step

   integer, allocatable :: status(:)                  ! stress update of each particle: CSM_OK, or why it failed
   integer  :: n_failed = 0                           ! failed updates in the whole run

   real(wp) :: c, period, dt
   integer  :: n_steps, step

   ! ---- Set up -------------------------------------------------------------------------------
   c       = sqrt(modulus/rho)
   period  = 4*height/c
   dt      = cfl*h/c
   n_steps = nint(n_periods*period/dt)

   ! Two spare cells above the surface, for the soil to move into
   call create_grid(grid, x0=0.0_wp, h=h, n_cells=n_cells+2, basis=basis)
   grid%is_fixed(1) = .true.
   call create_particles(soil, x_left=0.0_wp, length=height, np=n_cells*ppc, rho=rho)

   call create_material(materials(1), linear_elastic_model(G=shear_modulus, nu=poisson))
   call assign_particles(materials, soil%mat)

   allocate(depth(soil%np), sig_static(soil%np), status(soil%np))
   call set_gravity()
   call set_static_stress()
   select case (start)
   case ("k0")
      soil%sig(1, :) = sig_static
      soil%sig(2, :) = k0*sig_static
      soil%sig(3, :) = k0*sig_static
   case ("sudden")
      soil%sig = 0.0_wp
   case default
      error stop "start must be k0 or sudden"
   end select

   allocate(time(0:n_steps), sig_base(0:n_steps), top_disp(0:n_steps), v_max(0:n_steps))
   allocate(sig_history(soil%np, 0:n_steps))
   call record(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, soil, dt, scheme, flip_fraction)
      call update_stress(materials, soil%deps, integration, soil%sig, status=status)
      call note_failures(step)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   print '(a, a, a, i0)',  "start = ", start, ", steps = ", n_steps
   print '(a, f10.3, a)',  "static stress at the lowest particle: ", sig_static(1), " kPa"
   print '(a, f10.3, a)',  "largest compression there:            ", minval(sig_base), " kPa"
   print '(a, f10.3, a)',  "largest settlement of the top:        ", -1000*minval(top_disp), " mm"
   print '(a, es10.3, a)', "largest particle speed:               ", maxval(v_max), " m/s"
   print '(a, i0)',        "failed stress updates:                ", n_failed
   call make_plots()
   call make_animation()

contains

   subroutine set_gravity()
      !! Sets soil%f_ext, the external force on every particle, from its weight.
      soil%f_ext = - soil%m * gravity
   end subroutine set_gravity

   subroutine set_static_stress()
      !! Sets depth and sig_static, the exact stress of the column at rest, for every particle.
      depth      = height - soil%x_start
      sig_static = - soil%m / soil%vol * gravity * depth
   end subroutine set_static_stress

   subroutine note_failures(k)
      !! Counts the particles whose stress update failed in step k, and prints the first one of the run.
      !! They kept their old stress, so results after a failure need a second look.
      integer, intent(in) :: k
      integer :: p_i

      if (all(status == CSM_OK)) return
      if (n_failed == 0) then
         p_i = findloc(status /= CSM_OK, .true., dim=1)
         print '(a, i0, a, i0, a, a)', "Stress update failed: step ", k, ", particle ", p_i, ": ", status_message(status(p_i))
      end if
      n_failed = n_failed + count(status /= CSM_OK)
   end subroutine note_failures

   subroutine record(k)
      !! Stores the results of step k.
      integer, intent(in) :: k

      time(k)           = k*dt
      sig_base(k)       = soil%sig(1, 1)
      top_disp(k)       = soil%x(soil%np) - soil%x_start(soil%np)
      v_max(k)          = maxval(abs(soil%vel))
      sig_history(:, k) = soil%sig(1, :)
   end subroutine record

   subroutine make_plots()
      character(*), parameter :: folder = "output/soil_column/"//start//"/"

      call execute_command_line("mkdir -p "//folder)
      call figure()
      call plot(time, sig_base, "b-", label="MPM")
      call plot([0.0_wp, time(n_steps)], [sig_static(1), sig_static(1)], "k--", label="at rest")
      call xlabel("time (s)")
      call ylabel("stress (kPa)")
      call title("Stress of the lowest particle, start = "//start)
      call ylim(2.4_wp*sig_static(1), 0.4_wp*abs(sig_static(1)))
      call legend()
      call plot_grid(.true.)
      call savefig(folder//"base_stress.png")
      print '(a)', "Wrote "//folder//"base_stress.png"
   end subroutine make_plots

   subroutine make_animation()
      !! Stress against height. Particles are drawn at the height where they started.
      character(*), parameter :: filename = "output/soil_column/"//start//"/column.gif"
      integer, parameter :: n_frames = 60
      character(60) :: label
      integer :: frame, k

      call figure(figsize=[5.0_wp, 6.0_wp], dpi=80.0_wp)
      do frame = 0, n_frames
         k = nint(real(frame, wp)*n_steps/n_frames)
         call clf()
         call plot(sig_static, soil%x_start, "k-", label="at rest")
         call plot(sig_history(:, k), soil%x_start, "bo", label="MPM particles")
         call xlim(2.4_wp*sig_static(1), 0.4_wp*abs(sig_static(1)))
         call ylim(0.0_wp, height)
         call xlabel("stress (kPa)")
         call ylabel("height above the base (m)")
         write(label, '(a, f5.3, a)') "start = "//start//", t = ", time(k), " s"
         call title(trim(label))
         call legend(loc="upper left")
         call add_frame()
      end do
      call save_animation(filename, fps=10.0_wp)
      print '(a)', "Wrote "//filename
   end subroutine make_animation

end program soil_column
