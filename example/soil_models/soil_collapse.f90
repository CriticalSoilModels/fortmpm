! Soil block that collapses sideways when the wall holding it is taken away. Mohr-Coulomb, plane strain.
! Run with: fpm run --example soil_collapse
!
! Half of the block is modelled: the left side is a roller, the plane of symmetry. The base is fixed (rough), the right side
! is free. The block starts with the stresses it has at rest between walls, then the wall is gone.
!
! There is no exact solution. Two limits of the code matter here:
!    - the stress does not rotate with the soil yet, and this soil does turn
!    - there is no tension cut-off. Where the soil is pulled apart the stress update fails, and such a particle would keep its
!      old stress. Here it is set to zero stress instead, as if it had come loose: see release_loose_soil
! So this shows that the pieces work together. It is not a validated result.
program soil_collapse
   use fortmpm, only: wp, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, set_wall, create_particles, step_motion, &
                      material_t, create_material, assign_particles, update_stress, mpm_status_t
   use critical_soil_models, only: mcss_model, integrator_params_t, INTEGRATION_EULER, CSM_OK
   use fplotlib, only: figure, scatter, plot, colorbar, subplot, subplots_adjust, xlabel, ylabel, title, xlim, ylim, &
                       legend, savefig, clf, add_frame, save_animation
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
   real(wp), parameter :: h = 0.1_wp
   integer,  parameter :: ppc = 2                                 ! particles per cell in each direction

   ! Time
   real(wp), parameter :: t_end = 2.0_wp, cfl = 0.4_wp
   character(*), parameter :: scheme = "musl"                     ! usl or musl
   real(wp), parameter :: flip_fraction = 0.99_wp                 ! a little PIC, to calm the noise

   type(integrator_params_t), parameter :: iparams = integrator_params_t(max_substeps=50)   ! give up early on loose soil
   real(wp), parameter :: p_loose = 0.5_wp                        ! kPa: a failed particle below this pressure is loose

   integer,  parameter :: n_shots = 4                             ! pictures, start and end included
   integer, parameter :: n_frames = 59                      ! pictures in the GIF after the first one
   character(*), parameter :: filename = "output/soil_collapse/soil_collapse.png"

   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: soil
   type(material_t)     :: materials(1)
   type(mpm_status_t)   :: status
   real(wp), allocatable :: sig_v(:)                              ! vertical stress at the start
   real(wp), allocatable :: x_frames(:,:,:)                       ! particle positions in every picture of the GIF
   real(wp) :: dt
   integer  :: frame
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

   call execute_command_line("mkdir -p output/soil_collapse")
   call figure(figsize=[9.0_wp, 11.0_wp], dpi=90.0_wp)
   call subplots_adjust(left=0.08_wp, right=0.97_wp, bottom=0.05_wp, top=0.96_wp, hspace=0.35_wp)
   print '(a, i0, a, i0, a, es9.2)', "steps = ", n_steps, ", particles = ", soil%np, ", dt = ", dt
   print '(a)', "  time (s)   front (m)   top at the middle (m)   fastest particle (m/s)   loose so far   other failures"
   allocate(codes(soil%np))
   n_loose  = 0
   n_failed = 0
   call show(1)
   allocate(x_frames(2, soil%np, 0:n_frames))
   x_frames(:, :, 0) = soil%x
   frame = 1

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, soil, dt, scheme, flip_fraction)
      call update_stress(materials, soil%deps, INTEGRATION_EULER, soil%sig, iparams, status, codes)
      if (status%failed()) call release_loose_soil()
      if (modulo(step*(n_shots - 1), n_steps) == 0) call show(step*(n_shots - 1)/n_steps + 1)
      if (step == nint(real(frame, wp)*n_steps/n_frames)) then
         x_frames(:, :, frame) = soil%x
         frame = frame + 1
      end if
   end do

   call savefig(filename)
   print '(a, f7.3, a, f7.3, a)', "stress updates of loose soil: ", 100*real(n_loose, wp)/(real(n_steps, wp)*soil%np), &
      " % of all, other failures: ", 100*real(n_failed, wp)/(real(n_steps, wp)*soil%np), " %"
   print '(a)', "Wrote "//filename
   call make_animation()

contains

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
      real(wp) :: moved(soil%np), t
      character(40) :: label

      t     = (shot - 1)*t_end/(n_shots - 1)
      moved = norm2(soil%x - soil%x_start, dim=1)
      print '(f10.3, f12.3, f24.3, f25.3, i15, i17)', t, maxval(soil%x(1, :)), &
         maxval(soil%x(2, :), mask=soil%x(1, :) < 2*h), maxval(norm2(soil%vel, dim=1)), n_loose, n_failed

      call subplot(n_shots, 1, shot)
      call scatter(soil%x(1, :), soil%x(2, :), s=5.0_wp, cvals=moved, cmap="viridis", vmin=0.0_wp, vmax=2.0_wp)
      call colorbar(label="moved (m)")
      call plot([0.0_wp, half_width, half_width], [height, height, 0.0_wp], "k--", label="start")
      call xlim(0.0_wp, domain(1))
      call ylim(0.0_wp, domain(2))
      call ylabel("y (m)")
      if (shot == n_shots) call xlabel("x (m)")
      write(label, '(a, f4.2, a)') "t = ", t, " s"
      call title(trim(label))
   end subroutine show

   subroutine make_animation()
      character(*), parameter :: gif = "output/soil_collapse/soil_collapse.gif"
      character(40) :: label
      integer :: f

      call figure(figsize=[8.0_wp, 3.6_wp], dpi=90.0_wp)
      do f = 0, n_frames
         call clf()
         call subplots_adjust(left=0.08_wp, right=0.97_wp, bottom=0.15_wp, top=0.9_wp)
         call scatter(x_frames(1, :, f), x_frames(2, :, f), s=5.0_wp, cvals=norm2(x_frames(:, :, f) - soil%x_start, dim=1), &
                      cmap="viridis", vmin=0.0_wp, vmax=2.0_wp)
         call colorbar()
         call plot([0.0_wp, half_width, half_width], [height, height, 0.0_wp], "k--", label="start")
         call xlim(0.0_wp, domain(1))
         call ylim(0.0_wp, domain(2))
         call xlabel("x (m)")
         call ylabel("y (m)")
         write(label, '(a, f4.2, a)') "Distance moved (m), t = ", f*t_end/n_frames, " s"
         call title(trim(label))
         call add_frame()
      end do
      call save_animation(gif, fps=20.0_wp)
      print '(a)', "Wrote "//gif
   end subroutine make_animation

end program soil_collapse
