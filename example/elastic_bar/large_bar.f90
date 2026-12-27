! Large-amplitude bar: the vibrating bar again, but moving far enough that particles cross cells.
! Run with: fpm run --example large_bar
!
! Set basis to BASIS_LINEAR or BASIS_QUADRATIC below to compare the two. Each writes to its own folder,
! output/large_bar/linear/ or output/large_bar/quadratic/.
!
! The exact solution is for small strain. The largest strain is v0/c, so it is still close at v0 = 0.5 (5%).
program large_bar
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion, &
                      update_stress_elastic
   use fplotlib, only: plot, xlabel, ylabel, title, plot_grid => grid, legend, savefig, figure, &
                       clf, axes, subplot2grid, subplots_adjust, vlines, add_rectangle, xlim, ylim, yticks, &
                       add_frame, save_animation
   implicit none

   ! Material and bar
   real(wp), parameter :: pi = acos(-1.0_wp)
   real(wp), parameter :: young = 100.0_wp, rho = 1.0_wp, bar_length = 1.0_wp
   real(wp), parameter :: v0 = 0.5_wp                ! starting velocity amplitude: the number to play with

   ! Shape functions
   integer,  parameter :: basis = BASIS_QUADRATIC    ! BASIS_LINEAR or BASIS_QUADRATIC

   ! Resolution
   integer,  parameter :: n_cells_bar = 20, ppc = 100  ! cells in the bar, particles per cell
   real(wp), parameter :: h = bar_length/n_cells_bar
   integer,  parameter :: n_cells_extra = n_cells_bar/2  ! room past the free end for the bar to stretch into

   ! Time. Ending a quarter period past a whole number catches the bar at its longest, where the stress is largest.
   real(wp), parameter :: cfl = 0.5_wp               ! fraction of the largest stable time step
   real(wp), parameter :: n_periods = 3.25_wp
   character(*), parameter :: scheme = "musl"        ! usl or musl
   real(wp), parameter :: flip_fraction = 1.0_wp     ! 0 = PIC, 1 = FLIP

   character(:), allocatable :: basis_name, folder   ! "linear" or "quadratic", and where the results go

   type(grid_1d_t)      :: grid
   type(particles_1d_t) :: bar
   integer, allocatable :: cell(:), cell_old(:)      ! the cell each particle is in, now and one step ago

   ! Results, one value per step
   real(wp), allocatable :: time(:), tip_disp(:), tip_exact(:), energy(:)
   integer,  allocatable :: crossings(:)             ! total number of cell crossings so far

   ! For the animation: position and stress of every particle at every step, or of 200 of them if there are more
   integer,  parameter :: stride = max(1, n_cells_bar*ppc/200)
   real(wp), allocatable :: x_history(:,:), sig_history(:,:)

   real(wp) :: c, omega, dt
   integer  :: n_steps, step

   ! ---- Set up -------------------------------------------------------------------------------
   basis_name = "linear"
   if (basis == BASIS_QUADRATIC) basis_name = "quadratic"
   folder = "output/large_bar/"//basis_name//"/"

   c       = sqrt(young/rho)
   omega   = pi*c/(2*bar_length)
   dt      = cfl*h/c
   n_steps = nint(n_periods*(2*pi/omega)/dt)

   call create_grid(grid, x_min=0.0_wp, h=h, n_cells=n_cells_bar+n_cells_extra, basis=basis)
   grid%is_fixed(grid%node_min) = .true.

   call create_particles(bar, x_left=0.0_wp, length=bar_length, np=n_cells_bar*ppc, rho=rho)
   bar%vel = v0*sin(pi*bar%x/(2*bar_length))

   allocate(cell(bar%np), cell_old(bar%np))
   cell_old = cell_of(bar%x)

   allocate(time(0:n_steps), tip_disp(0:n_steps), tip_exact(0:n_steps), energy(0:n_steps), crossings(0:n_steps))
   crossings = 0
   allocate(x_history(size(bar%x(::stride)), 0:n_steps), sig_history(size(bar%x(::stride)), 0:n_steps))
   call record(0)


   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps

      call step_motion(grid, bar, dt, scheme, flip_fraction)
      call update_stress_elastic(bar%deps, young, bar%sig)
      call record(step)

      cell = cell_of(bar%x)
      
      ! crossings start at index 0, instead of fortrans standard of 1
      crossings(step) = crossings(step - 1) + count(cell /= cell_old)
      
      call record(step)

      cell_old = cell
   end do

   ! ---- Results ------------------------------------------------------------------------------
   print '(a)',            "shape functions: "//basis_name
   print '(a, f6.2, a, i0, a, i0)', "v0 =", v0, ", cells in the bar = ", n_cells_bar, ", steps = ", n_steps
   print '(a, i0)',        "cell crossings:                             ", crossings(n_steps)
   print '(a, f8.2, a)',   "largest tip error, of the amplitude:   ", &
      100*maxval(abs(tip_disp - tip_exact))/(v0/omega), " %"
   print '(a, f8.2, a)',   "largest change in total energy:        ", &
      100*maxval(abs(energy - energy(0)))/energy(0), " %"
   call make_plots()
   call make_animation()

contains

   elemental integer function cell_of(x)
      !! Number of the cell that holds position x. Cell 1 is the first one in the domain.
      !! elemental: written for one x, but it can be called with a whole array.
      real(wp), intent(in) :: x

      ! Local variable
      integer :: i

      cell_of = min(floor((x - grid%x_min)/grid%h) + 1, grid%node_max - grid%node_min)

   end function cell_of

   subroutine record(k)
      !! Stores the tip displacement, the exact one, and the total energy at step k.
      integer, intent(in) :: k
      time(k)      = k*dt
      tip_disp(k)  = bar%x(bar%np) - bar%x_start(bar%np)
      tip_exact(k) = v0/omega*sin(pi*bar%x_start(bar%np)/(2*bar_length))*sin(omega*time(k))
      energy(k)    = 0.5_wp*sum(bar%m*bar%vel**2) + 0.5_wp*sum(bar%vol*bar%sig(1, :)*bar%eps(1, :))
      x_history(:, k)   = bar%x(::stride)
      sig_history(:, k) = bar%sig(1, ::stride)
   end subroutine record

   subroutine make_plots()
      call execute_command_line("mkdir -p "//folder)

      call figure()
      call plot(time, tip_exact, "k-", label="exact, small strain")
      call plot(time, tip_disp, "b--", label="MPM")
      call xlabel("time")
      call ylabel("tip displacement")
      call title("Tip of the bar")
      call legend()
      call plot_grid(.true.)
      call savefig(folder//"tip.png")

      ! Stress at the end of the run, against where each particle started
      call figure()
      call plot(bar%x_start, young*v0/c*cos(pi*bar%x_start/(2*bar_length))*sin(omega*time(n_steps)), "k-", &
                label="exact, small strain")
      call plot(bar%x_start, bar%sig(1, :), "bo", label="MPM particles")
      call xlabel("starting position")
      call ylabel("stress")
      call title("Stress along the bar at the end")
      call legend()
      call plot_grid(.true.)
      call savefig(folder//"stress.png")

      call figure()
      call plot(time, 100*(energy/energy(0) - 1), "b-")
      call xlabel("time")
      call ylabel("change in total energy (%)")
      call title("Energy error")
      call plot_grid(.true.)
      call savefig(folder//"energy.png")

      call figure()
      call plot(time, real(crossings, wp), "b-")
      call xlabel("time")
      call ylabel("cell crossings so far")
      call title("Cell crossings")
      call plot_grid(.true.)
      call savefig(folder//"crossings.png")
      print '(a)', "Wrote tip.png, stress.png, energy.png and crossings.png to "//folder
   end subroutine make_plots

   subroutine make_animation()
      !! One GIF per choice of v0, cells and ppc, named after them, so that runs can be compared.
      ! fplotlib turns the background of a GIF grey above about 16 million pixels in total (fplotlib issue 157).
      ! This one is 61 frames x 640 x 400 = 15.6 million.
      integer, parameter :: n_frames = 60
      character(100) :: filename
      integer :: frame, k, k_old

      write(filename, '(a, f4.2, a, i0, a, i0, a)') "v0_", v0, "_cells_", n_cells_bar, "_ppc_", ppc, ".gif"
      call figure(figsize=[8.0_wp, 5.0_wp], dpi=80.0_wp)
      k_old = 0
      do frame = 0, n_frames
         k = nint(real(frame, wp)*n_steps/n_frames)
         call draw(k, k_old)
         call add_frame()
         k_old = k
      end do
      call save_animation(folder//trim(filename), fps=10.0_wp)
      print '(a)', "Wrote "//folder//trim(filename)
   end subroutine make_animation

   subroutine draw(k, k_old)
      !! The bar at step k above, and the stress along it below. Particles that changed cell since step k_old, the
      !! last frame, are orange.
      integer, intent(in) :: k, k_old
      character(*), parameter :: blue = "#257de0", orange = "#f47230", ink = "#191919", gray = "#c3c2b7"
      integer,  parameter :: n_exact = 100
      real(wp) :: nodes(grid%node_max - grid%node_min + 1), middle(size(x_history, 1)), x_exact(n_exact), sig_exact(n_exact)
      real(wp) :: x_max, sig_max, bar_end
      logical  :: crossed(size(x_history, 1))
      type(axes) :: panel
      character(100) :: label
      integer  :: j

      nodes   = [(grid%x_node_1 + (j - 1)*grid%h, j = grid%node_min, grid%node_max)]
      middle  = 0.5_wp
      crossed = cell_of(x_history(:, k)) /= cell_of(x_history(:, k_old))

      ! Exact solution, drawn where the material is now
      x_exact   = [(bar_length*real(j - 1, wp)/(n_exact - 1), j = 1, n_exact)]
      sig_exact = young*v0/c*cos(pi*x_exact/(2*bar_length))*sin(omega*time(k))
      x_exact   = x_exact + v0/omega*sin(pi*x_exact/(2*bar_length))*sin(omega*time(k))

      ! The same limits in every frame
      x_max   = max(maxval(x_history), bar_length + v0/omega) + h/2
      sig_max = 1.1_wp*max(maxval(abs(sig_history)), young*v0/c)
      bar_end = bar_length + tip_disp(k)

      call clf()
      call subplots_adjust(left=0.1_wp, right=0.97_wp, bottom=0.11_wp, top=0.92_wp, hspace=0.6_wp)

      panel = subplot2grid([4, 1], [0, 0])               ! the top quarter; it becomes the current plot
      call vlines(nodes, 0.0_wp, 1.0_wp, color=gray, lw=0.8_wp)
      call add_rectangle([0.0_wp, 0.25_wp], bar_end, 0.5_wp, facecolor=blue, edgecolor=blue, alpha=0.25_wp)
      call plot(x_history(:, k), middle, color=blue, linestyle="none", marker="o", markersize=5.0_wp)
      if (any(crossed)) call plot(pack(x_history(:, k), crossed), pack(middle, crossed), color=orange, &
                                  linestyle="none", marker="o", markersize=8.0_wp)
      call xlim(0.0_wp, x_max)
      call ylim(0.0_wp, 1.0_wp)
      call yticks([real(wp) ::])
      write(label, '(a, f4.2, a, i0, a)') &
         basis_name//", t = ", time(k), ", cell crossings so far: ", crossings(k), " (orange: just crossed)"
      call title(trim(label))

      panel = subplot2grid([4, 1], [1, 0], rowspan=3)
      call vlines(nodes, -sig_max, sig_max, color=gray, lw=0.8_wp)
      call plot(x_exact, sig_exact, color=ink, lw=1.5_wp, label="exact, small strain")
      call plot(x_history(:, k), sig_history(:, k), color=blue, linestyle="none", marker="o", markersize=5.0_wp, &
                label="MPM particles")
      if (any(crossed)) call plot(pack(x_history(:, k), crossed), pack(sig_history(:, k), crossed), color=orange, &
                                  linestyle="none", marker="o", markersize=8.0_wp)
      call xlim(0.0_wp, x_max)
      call ylim(-sig_max, sig_max)
      call xlabel("position")
      call ylabel("stress")
      call legend(loc="lower right", ncol=2)
   end subroutine draw

end program large_bar
