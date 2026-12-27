! Thrown block: an elastic block in 2D, thrown sideways and up, with nothing for it to hit.
! Run with: fpm run --example thrown_block
!
! Every particle has the same acceleration, so the block flies without straining or turning. Exact solution, with t = n dt:
!   x(t) = x(0) + vx t,   y(t) = y(0) + vy t - g t**2 / 2
! The move uses the velocity at the end of the step, so the MPM block ends up g t dt / 2 too low, as in free_fall.
program thrown_block
   use fortmpm, only: wp, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, create_particles, step_motion, &
                      material_t, create_material, assign_particles, update_stress
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fplotlib, only: figure, plot, hlines, vlines, xlabel, ylabel, title, xlim, ylim, legend, savefig, clf, &
                       add_frame, save_animation
   implicit none

   ! Material. Units: m, s, t, kN, kPa, per metre in z
   real(wp), parameter :: shear_modulus = 400.0_wp, poisson = 0.25_wp, rho = 1.0_wp, g = 9.81_wp
   real(wp), parameter :: modulus = 2*shear_modulus*(1 - poisson)/(1 - 2*poisson)   ! constrained modulus, for the time step

   ! Block and grid
   real(wp), parameter :: block_size(2) = [1.0_wp, 0.5_wp]
   real(wp), parameter :: corner(2) = [0.5_wp, 0.5_wp]      ! bottom left corner of the block at the start
   real(wp), parameter :: v_start(2) = [5.0_wp, 6.0_wp]
   real(wp), parameter :: h = 0.25_wp
   integer,  parameter :: n_cells(2) = [32, 14], ppc = 2    ! cells in the grid, particles per cell in each direction

   ! Time
   real(wp), parameter :: t_end = 1.1_wp
   real(wp), parameter :: cfl = 0.4_wp                      ! fraction of the largest stable time step
   character(*), parameter :: scheme = "musl"               ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp            ! 0 = PIC, 1 = FLIP

   integer, parameter :: n_shots = 6                        ! pictures of the block, start and end included
   integer, parameter :: n_frames = 59                      ! pictures in the GIF after the first one

   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: block
   type(material_t)     :: materials(1)

   ! Results
   real(wp), allocatable :: x_centre(:,:), x_exact(:,:)     ! centre of mass (2, step)
   real(wp), allocatable :: x_shots(:,:,:)                  ! particle positions in each picture
   real(wp), allocatable :: x_frames(:,:,:)                 ! and in each picture of the GIF

   real(wp) :: dt, t
   integer  :: n_steps, step, shot, frame

   ! ---- Set up -------------------------------------------------------------------------------
   n_steps = ceiling(t_end/(cfl*h/sqrt(modulus/rho)))
   n_steps = (n_steps/(n_shots - 1) + 1)*(n_shots - 1)      ! so the pictures are evenly spaced
   dt      = t_end/n_steps

   call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=n_cells, basis=BASIS_QUADRATIC)
   call create_particles(block, x_min=corner, length=block_size, np=nint(block_size/h)*ppc, rho=rho)
   block%vel(1, :)   = v_start(1)
   block%vel(2, :)   = v_start(2)
   block%f_ext(2, :) = -block%m*g

   call create_material(materials(1), linear_elastic_model(G=shear_modulus, nu=poisson))
   call assign_particles(materials, block%mat)

   allocate(x_centre(2, 0:n_steps), x_exact(2, 0:n_steps), x_shots(2, block%np, n_shots), &
            x_frames(2, block%np, 0:n_frames))
   frame = 0
   call record(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, block, dt, scheme, flip_fraction)
      call update_stress(materials, block%deps, INTEGRATION_EULER, block%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   t = n_steps*dt
   print '(a, es10.3, a, i0, a, i0)', "dt =", dt, ", steps = ", n_steps, ", particles = ", block%np
   print '(a, 2f10.5)',  "final centre, MPM:                  ", x_centre(:, n_steps)
   print '(a, 2f10.5)',  "final centre, exact:                ", x_exact(:, n_steps)
   print '(a, 2es12.4)', "error in y, and expected -g t dt/2: ", x_centre(2, n_steps) - x_exact(2, n_steps), -g*t*dt/2
   print '(a, es12.4)',  "error in x, should be zero:         ", x_centre(1, n_steps) - x_exact(1, n_steps)
   print '(a, es12.4)',  "largest strain, should be zero:     ", maxval(abs(block%eps))
   call make_plot()
   call make_animation()

contains

   subroutine record(k)
      !! Stores the centre of mass at step k, the exact one, and the particles if it is time for a picture.
      integer, intent(in) :: k
      real(wp) :: t_k

      t_k = k*dt
      x_centre(:, k) = matmul(block%x, block%m)/sum(block%m)
      x_exact(:, k)  = corner + block_size/2 + v_start*t_k
      x_exact(2, k)  = x_exact(2, k) - g*t_k**2/2

      if (modulo(k*(n_shots - 1), n_steps) == 0) then
         shot = k*(n_shots - 1)/n_steps + 1
         x_shots(:, :, shot) = block%x
      end if
      if (k == nint(real(frame, wp)*n_steps/n_frames)) then
         x_frames(:, :, frame) = block%x
         frame = frame + 1
      end if
   end subroutine record

   subroutine make_plot()
      character(*), parameter :: blue = "#2a78d6", ink = "#0b0b0b", gray = "#e3e2da"
      character(*), parameter :: filename = "output/thrown_block/thrown_block.png"
      integer :: i, s

      call execute_command_line("mkdir -p output/thrown_block")
      call figure(figsize=[9.0_wp, 4.6_wp], dpi=110.0_wp)
      call vlines([(i*h, i = 0, n_cells(1))], 0.0_wp, grid%x_max(2), color=gray, lw=0.6_wp)
      call hlines([(i*h, i = 0, n_cells(2))], 0.0_wp, grid%x_max(1), color=gray, lw=0.6_wp)
      call plot(x_exact(1, :), x_exact(2, :), color=ink, lw=1.5_wp, label="centre, exact")
      call plot(x_shots(1, :, 1), x_shots(2, :, 1), color=blue, linestyle="none", marker="o", markersize=3.0_wp, &
                label="MPM particles")
      do s = 2, n_shots
         call plot(x_shots(1, :, s), x_shots(2, :, s), color=blue, linestyle="none", marker="o", markersize=3.0_wp)
      end do
      call xlim(0.0_wp, grid%x_max(1))
      call ylim(0.0_wp, grid%x_max(2))
      call xlabel("x (m)")
      call ylabel("y (m)")
      call title("Thrown block, every 0.22 s")
      call legend(loc="upper right")
      call savefig(filename)
      print '(a)', "Wrote "//filename
   end subroutine make_plot

   subroutine make_animation()
      character(*), parameter :: filename = "output/thrown_block/thrown_block.gif"
      character(20) :: label
      integer :: f

      call figure(figsize=[8.0_wp, 3.6_wp], dpi=90.0_wp)
      do f = 0, n_frames
         call clf()
         call plot(x_exact(1, :), x_exact(2, :), "k-", label="centre, exact")
         call plot(x_frames(1, :, f), x_frames(2, :, f), "bo", markersize=3.0_wp, label="MPM particles")
         call xlim(0.0_wp, grid%x_max(1))
         call ylim(0.0_wp, grid%x_max(2))
         call xlabel("x (m)")
         call ylabel("y (m)")
         write(label, '(a, f4.2, a)') "t = ", f*t_end/n_frames, " s"
         call title(trim(label))
         call legend(loc="upper right")
         call add_frame()
      end do
      call save_animation(filename, fps=20.0_wp)
      print '(a)', "Wrote "//filename
   end subroutine make_animation

end program thrown_block
