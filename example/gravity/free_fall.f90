! Free fall: an elastic block dropped from rest, with nothing for it to hit.
! Run with: fpm run --example free_fall
!
! Every particle has the same acceleration, so the block falls without straining. Exact solution:
!   v(t) = -g t,   height(t) = height(0) - g t**2 / 2
! The move uses the velocity at the end of the step, so after n steps, with t = n dt, the MPM block has fallen
! g t (t + dt) / 2: too far by g t dt / 2, which halves when dt is halved.
program free_fall
   use fortmpm, only: print_heading, print_result, &
                      wp, BASIS_LINEAR, grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion, &
                      material_t, create_material, assign_particles, update_stress, &
                      centre_of_mass, write_csv
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   use fplotlib, only: figure, clf, subplot, subplots_adjust, plot, add_rectangle, hlines, xlabel, ylabel, title, &
                       xlim, ylim, xticks, plot_grid => grid, legend, savefig, add_frame, save_animation
   implicit none

   ! Material and block. x is the height above the bottom of the grid.
   ! Units: m, s, t, kN, kPa
   real(wp), parameter :: young = 1.0e3_wp, rho = 1.0_wp, g = 9.81_wp
   real(wp), parameter :: block_length = 1.0_wp
   real(wp), parameter :: start_gap = 5.0_wp         ! height of the bottom of the block at the start
   real(wp), parameter :: fall = 4.5_wp              ! how far it falls; it must stay on the grid

   ! Resolution
   integer,  parameter :: n_cells_block = 4, ppc = 2 ! cells in the block, particles per cell
   integer,  parameter :: np = n_cells_block*ppc
   real(wp), parameter :: h = block_length/n_cells_block
   real(wp), parameter :: grid_top = start_gap + block_length

   ! Time
   real(wp), parameter :: cfl = 0.5_wp               ! fraction of the largest stable time step
   character(*), parameter :: scheme = "musl"        ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp     ! 0 = PIC, 1 = FLIP

   ! Animation, in slow motion: the fall takes just under 1 s and is shown over 3 s
   ! Keep the whole GIF under 16 million pixels (frames x width x height): beyond that, fplotlib's single precision
   ! colour sums lose accuracy and the white background turns grey. This one is 50 x 720 x 400 = 14.4 million.
   integer,  parameter :: n_frames = 40, n_hold = 9  ! frames after the first, and extra copies of the last one
   real(wp), parameter :: fps = 12.5_wp

   type(grid_1d_t)      :: grid
   type(particles_1d_t) :: block
   type(material_t)     :: materials(1)

   ! Results, one value per step
   real(wp), allocatable :: time(:), height(:), height_exact(:), x_history(:,:)

   real(wp) :: dt, t_end
   integer  :: n_steps, step

   ! ---- Set up -------------------------------------------------------------------------------
   dt      = cfl*h/sqrt(young/rho)
   t_end   = sqrt(2*fall/g)
   n_steps = nint(t_end/dt)

   call create_grid(grid, x_min=0.0_wp, h=h, n_cells=nint(grid_top/h), basis=BASIS_LINEAR)
   call create_particles(block, x_left=start_gap, length=block_length, np=np, rho=rho)
   ! Poisson's ratio 0, so that the bar follows Hooke's law with Young's modulus: G = young/2
   call create_material(materials(1), linear_elastic_model(G=young/2, nu=0.0_wp))
   call assign_particles(materials, block%mat)
   block%f_ext = -block%m*g

   allocate(time(0:n_steps), height(0:n_steps), height_exact(0:n_steps), x_history(np, 0:n_steps))
   call record(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, block, dt, scheme, flip_fraction)
      call update_stress(materials, block%deps, INTEGRATION_EULER, block%sig)
      call record(step)
   end do

   ! ---- Results ------------------------------------------------------------------------------
   call print_heading("Free fall")
   call print_result("time step", dt, "s")
   call print_result("steps", n_steps)
   call print_result("final velocity", sum(block%m*block%vel)/sum(block%m), "m/s", exact=-g*time(n_steps))
   call print_result("final height", height(n_steps), "m", exact=height_exact(n_steps))
   call print_result("height error", height(n_steps) - height_exact(n_steps), "m")
   call print_result("  expected, -g t dt/2", -g*time(n_steps)*dt/2, "m")
   call print_result("largest strain, should be zero", maxval(abs(block%eps)))
   call write_csv("output/free_fall/free_fall.csv", "time,height,height_exact", &
                  reshape([time, height, height_exact], [n_steps + 1, 3]))
   call make_animation()

contains

   subroutine record(k)
      !! Stores the particle positions, the height of the centre of mass, and the exact height at step k.
      integer, intent(in) :: k
      time(k)         = k*dt
      x_history(:, k) = block%x
      height(k)       = centre_of_mass(block%m, block%x)
      height_exact(k) = start_gap + block_length/2 - g*time(k)**2/2
   end subroutine record

   subroutine make_animation()
      integer :: frame

      call figure(figsize=[9.0_wp, 5.0_wp], dpi=80.0_wp)
      do frame = 0, n_frames
         call draw(nint(real(frame, wp)*n_steps/n_frames))
         call add_frame()
      end do
      do frame = 1, n_hold
         call add_frame()
      end do
      call save_animation("output/free_fall/free_fall.gif", fps=fps)
      call savefig("output/free_fall/free_fall.png")
      print '(a)', "Wrote output/free_fall/free_fall.gif, and its last frame to output/free_fall/free_fall.png"
   end subroutine make_animation

   subroutine draw(k)
      !! The state at step k: the block on the left, height against time up to now on the right.
      integer, intent(in) :: k
      character(*), parameter :: blue = "#2a78d6", ink = "#0b0b0b", gray = "#c3c2b7"
      real(wp) :: nodes(grid%node_max - grid%node_min + 1), middle(np), spacing
      character(40) :: label
      integer  :: j

      nodes   = [(grid%x_node_1 + (j - 1)*grid%h, j = grid%node_min, grid%node_max)]
      middle  = 0.3_wp                               ! left of centre, clear of the legend
      spacing = block_length/np                      ! each particle sits at the centre of a piece this long
      write(label, '(a, f4.2, a)') "Falling block, t = ", time(k), " s"

      call clf()
      call subplots_adjust(left=0.08_wp, right=0.97_wp, bottom=0.12_wp, top=0.91_wp, wspace=0.25_wp)

      call subplot(1, 2, 1)
      call hlines(nodes, 0.0_wp, 1.0_wp, color=gray, lw=0.8_wp, label="grid nodes")
      call add_rectangle([0.1_wp, x_history(1, k) - spacing/2], 0.4_wp, &
                         x_history(np, k) - x_history(1, k) + spacing, facecolor=blue, edgecolor=blue, alpha=0.3_wp)
      call plot(middle, x_history(:, k), color=blue, linestyle="none", marker="o", markersize=5.0_wp, &
                label="particles")
      call xlim(0.0_wp, 1.0_wp)
      call ylim(0.0_wp, grid_top)
      call xticks([real(wp) ::])
      call ylabel("height (m)")
      call title(trim(label))
      call legend(loc="lower right")

      call subplot(1, 2, 2)
      call plot(time, height_exact, color=ink, lw=1.5_wp, label="exact")
      call plot(time(0:k), height(0:k), color=blue, linestyle="none", marker="o", markersize=5.0_wp, &
                markevery=max(1, n_steps/20), label="MPM")
      call xlim(0.0_wp, time(n_steps))
      call ylim(0.0_wp, grid_top)
      call xlabel("time (s)")
      call ylabel("height of the block's centre (m)")
      call title("MPM against the exact solution")
      call plot_grid(.true.)
      call legend(loc="lower left")
   end subroutine draw

end program free_fall
