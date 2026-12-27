! Soil block that collapses sideways when the wall holding it is taken away. Mohr-Coulomb, plane strain.
! Run with: fpm run --example soil_collapse
!
! Half of the block is modelled: the left side is a roller, the plane of symmetry. The base is fixed (rough), the right side
! is free. The block starts with the stresses it has at rest between walls, then the wall is gone.
!
! There is no exact solution. One limit of the code matters here:
!    - there is no tension cut-off. Where the soil is pulled apart the stress update fails, and such a particle would keep its
!      old stress. Here it is set to zero stress instead, as if it had come loose: see release_loose_soil
! So this shows that the pieces work together. It is not a validated result.
program soil_collapse
   use fortmpm, only: print_heading, print_result, print_columns, print_row, &
                      wp, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, set_wall, create_particles, step_motion, &
                      material_t, create_material, assign_particles, update_stress, mpm_status_t, &
                      frames_2d_t, create_frames, record_frame, animate_particles, draw_particles, make_folder
   use critical_soil_models, only: mcss_model, integrator_params_t, INTEGRATION_EULER, CSM_OK
   use fplotlib, only: figure, plot, subplot, subplots_adjust, title, savefig
   implicit none

   ! Soil. Units: m, s, t, kN, kPa, per metre in z
   real(wp), parameter :: gravity = 9.81_wp, rho = 1.8_wp
   real(wp), parameter :: modulus = 5.0e3_wp, poisson = 0.3_wp    ! constrained modulus (kPa) and Poisson's ratio
   real(wp), parameter :: shear_modulus = modulus*(1 - 2*poisson)/(2*(1 - poisson))
   real(wp), parameter :: k0 = poisson/(1 - poisson)
   real(wp), parameter :: phi = 30.0_wp, cohesion = 0.5_wp        ! friction angle (degrees), cohesion (kPa); no dilation

   ! Block and grid
   real(wp), parameter :: half_width = 2.0_wp, height = 2.0_wp
   real(wp), parameter :: domain(2) = [7.0_wp, 2.4_wp]
   real(wp), parameter :: outline(2, 3) = reshape([0.0_wp, height, half_width, height, half_width, 0.0_wp], [2, 3])
   real(wp), parameter :: h = 0.1_wp
   integer,  parameter :: ppc = 2                                 ! particles per cell in each direction

   ! Time
   real(wp), parameter :: t_end = 2.0_wp, cfl = 0.4_wp
   character(*), parameter :: scheme = "musl"                     ! usl or musl
   real(wp), parameter :: flip_fraction = 0.99_wp                 ! a little PIC, to calm the noise

   type(integrator_params_t), parameter :: iparams = integrator_params_t(max_substeps=50)   ! give up early on loose soil
   real(wp), parameter :: p_loose = 0.5_wp                        ! kPa: a failed particle below this pressure is loose

   integer,  parameter :: n_shots = 4                             ! pictures, start and end included
   character(*), parameter :: filename = "output/soil_collapse/soil_collapse.png"

   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: soil
   type(material_t)     :: materials(1)
   type(mpm_status_t)   :: status
   real(wp), allocatable :: sig_v(:)                              ! vertical stress at the start
   type(frames_2d_t) :: frames
   real(wp) :: dt
   integer  :: n_steps, step
   integer, allocatable :: codes(:)                               ! of the stress update, one per particle
   integer  :: n_loose, n_failed                                  ! failed updates so far: loose soil, and any other

   ! ---- Set up -------------------------------------------------------------------------------
   n_steps = ceiling(t_end/(cfl*h/sqrt(modulus/rho)))
   n_steps = (n_steps/(n_shots - 1) + 1)*(n_shots - 1)            ! so the pictures are evenly spaced
   dt      = t_end/n_steps

   call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=nint(domain/h), basis=BASIS_QUADRATIC)
   call set_wall(grid, "left", "roller")
   call set_wall(grid, "bottom", "fixed")
   call create_particles(soil, x_min=[0.0_wp, 0.0_wp], length=[half_width, height], np=nint([half_width, height]/h)*ppc, &
                         rho=rho)
   soil%f_ext(2, :) = -soil%m*gravity

   sig_v = -rho*gravity*(height - soil%x(2, :))
   soil%sig(1, :) = k0*sig_v
   soil%sig(2, :) = sig_v
   soil%sig(3, :) = k0*sig_v

   call create_material(materials(1), mcss_model(G=shear_modulus, nu=poisson, c_peak=cohesion, c_res=cohesion, &
                                                 phi_peak=phi, phi_res=phi, psi_peak=0.0_wp, psi_res=0.0_wp, factor=0.0_wp))
   call assign_particles(materials, soil%mat)

   call make_folder(filename)
   call figure(figsize=[9.0_wp, 11.0_wp], dpi=90.0_wp)
   call subplots_adjust(left=0.08_wp, right=0.97_wp, bottom=0.05_wp, top=0.96_wp, hspace=0.35_wp)
   call print_heading("Soil collapse")
   call print_result("steps", n_steps)
   call print_result("particles", soil%np)
   call print_result("time step", dt, "s")
   call print_columns([character(17) :: "time (s)", "front (m)", "top, middle (m)", "fastest (m/s)", "loose so far", &
                                        "other failures"])
   allocate(codes(soil%np))
   n_loose  = 0
   n_failed = 0
   call show(1)
   call create_frames(frames, soil%np, n_steps)
   call record_frame(frames, 0, 0.0_wp, soil%x, distance_moved())

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, soil, dt, scheme, flip_fraction)
      call update_stress(materials, soil%deps, INTEGRATION_EULER, soil%sig, iparams, status, codes)
      if (status%failed()) call release_loose_soil()
      if (modulo(step*(n_shots - 1), n_steps) == 0) call show(step*(n_shots - 1)/n_steps + 1)
      call record_frame(frames, step, step*dt, soil%x, distance_moved())
   end do

   call savefig(filename)
   call print_result("stress updates of loose soil, of all", 100*real(n_loose, wp)/(real(n_steps, wp)*soil%np), "%")
   call print_result("other failed stress updates, of all", 100*real(n_failed, wp)/(real(n_steps, wp)*soil%np), "%")
   print '(a)', "Wrote "//filename
   call animate_particles("output/soil_collapse/soil_collapse.gif", frames, [0.0_wp, 0.0_wp], domain, "Distance moved (m)", &
                          vmin=0.0_wp, vmax=2.0_wp, marker_size=5.0_wp, line=outline, line_label="start")

contains

   pure function distance_moved() result(moved)
      !! How far each particle is from where it started.
      real(wp) :: moved(soil%np)

      moved = norm2(soil%x - soil%x_start, dim=1)
   end function distance_moved

   subroutine release_loose_soil()
      !! A particle whose stress update failed at almost no pressure, or in tension, has come loose: zero stress.
      !! Other failed particles keep their old stress, and are counted separately.
      integer :: p_i

      do p_i = 1, soil%np
         if (codes(p_i) == CSM_OK) cycle
         if (sum(soil%sig(1:3, p_i))/3 > -p_loose) then
            soil%sig(:, p_i) = 0.0_wp
            n_loose = n_loose + 1
         else
            n_failed = n_failed + 1
         end if
      end do
   end subroutine release_loose_soil

   subroutine show(shot)
      !! Prints the state, and draws it: the particles, coloured by how far they moved.
      integer, intent(in) :: shot
      real(wp) :: t
      character(40) :: label

      t     = (shot - 1)*t_end/(n_shots - 1)
      call print_row([t, maxval(soil%x(1, :)), maxval(soil%x(2, :), mask=soil%x(1, :) < 2*h), &
                      maxval(norm2(soil%vel, dim=1)), real(n_loose, wp), real(n_failed, wp)])

      call subplot(n_shots, 1, shot)
      call draw_particles(soil%x, [0.0_wp, 0.0_wp], domain, distance_moved(), 0.0_wp, 2.0_wp, marker_size=5.0_wp)
      call plot(outline(1, :), outline(2, :), "k--")
      write(label, '(a, f4.2, a)') "Distance moved (m), t = ", t, " s"
      call title(trim(label))
   end subroutine show

end program soil_collapse
