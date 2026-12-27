! Bouncy castle: ten elastic balls that bounce around in a closed box for 15 seconds. No gravity. Plane strain.
! Run with: fpm run --example bouncy_castle
!
! There is no contact algorithm: see two_disks.f90. The balls touch each other and the walls through the grid.
! Nothing takes energy out except the numerical method, so the total energy should stay the same.
! It does, but each bounce turns some of the motion of the balls into vibration and noise inside them, so they slow down.
!
! Stiff balls, slow enough to deform little. Softer or faster ones come apart: pure FLIP lets every particle keep some velocity
! of its own, that noise grows with each bounce, and a loose particle has nothing to pull it back.
program bouncy_castle
   use fortmpm, only: wp, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, set_wall, create_particles, disk_points, &
                      step_motion, material_t, create_material, assign_particles, update_stress, kinetic_energy, elastic_energy, &
                      frames_2d_t, create_frames, record_frame, film_particles, print_heading, print_result, print_columns, &
                      print_row
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   implicit none

   ! Balls. Units: m, s, t, kN, kPa, per metre in z
   integer,  parameter :: n_balls = 10
   real(wp), parameter :: radius = 0.3_wp
   real(wp), parameter :: young = 2500.0_wp, poisson = 0.3_wp, rho = 1.0_wp
   real(wp), parameter :: shear_modulus = young/(2*(1 + poisson))
   real(wp), parameter :: modulus = 2*shear_modulus*(1 - poisson)/(1 - 2*poisson)   ! constrained modulus, for the time step
   real(wp), parameter :: centres(2, n_balls) = reshape([ &
      0.7_wp, 1.4_wp,   1.9_wp, 1.7_wp,   3.0_wp, 1.3_wp,   4.1_wp, 1.8_wp,   5.3_wp, 1.5_wp, &
      0.8_wp, 2.9_wp,   1.8_wp, 3.2_wp,   3.1_wp, 2.8_wp,   4.2_wp, 3.3_wp,   5.2_wp, 3.0_wp], [2, n_balls])
   real(wp), parameter :: v_start(2, n_balls) = reshape([ &
      1.5_wp, 1.0_wp,  -1.0_wp, 2.0_wp,   2.0_wp, 0.5_wp,  -1.5_wp, 1.5_wp,  -2.0_wp, 0.0_wp, &
      1.0_wp, -1.5_wp,  1.5_wp, 0.5_wp,  -2.0_wp, 1.0_wp,   0.5_wp, -2.0_wp, -1.0_wp, 1.0_wp], [2, n_balls])

   ! Box and grid
   real(wp), parameter :: box(2) = [6.0_wp, 4.0_wp]
   real(wp), parameter :: h = 0.05_wp
   integer,  parameter :: ppc = 2                           ! particles per cell in each direction

   ! Time
   real(wp), parameter :: t_end = 15.0_wp
   real(wp), parameter :: cfl = 0.4_wp                      ! fraction of the largest stable time step
   character(*), parameter :: scheme = "musl"
   real(wp), parameter :: flip_fraction = 1.0_wp            ! 0 = PIC, 1 = FLIP
   integer,  parameter :: fps = 25                          ! pictures per second: the film runs in real time
   integer,  parameter :: n_rows = 15                       ! rows in the printed table

   type(grid_2d_t)      :: grid
   type(particles_2d_t) :: balls
   type(material_t)     :: materials(1)
   type(frames_2d_t)    :: frames

   real(wp), allocatable :: x(:,:)          ! points of all balls
   real(wp), allocatable :: ball(:)         ! the ball each particle belongs to, for its colour
   real(wp), allocatable :: energy(:,:)     ! kinetic, strain and total energy (3, step), kJ per metre in z
   real(wp) :: dt
   integer  :: n, b, n_steps, step

   ! ---- Set up -------------------------------------------------------------------------------
   n_steps = ceiling(t_end/(cfl*h/sqrt(modulus/rho)))
   dt      = t_end/n_steps

   call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=h, n_cells=nint(box/h), basis=BASIS_QUADRATIC)
   call set_wall(grid, "left", "fixed")
   call set_wall(grid, "right", "fixed")
   call set_wall(grid, "bottom", "fixed")
   call set_wall(grid, "top", "fixed")

   n = size(disk_points(centres(:, 1), radius, h/ppc), 2)   ! the same for every ball
   allocate(x(2, n*n_balls), ball(n*n_balls))
   do b = 1, n_balls
      x(:, (b - 1)*n + 1:b*n)  = disk_points(centres(:, b), radius, h/ppc)
      ball((b - 1)*n + 1:b*n) = b
   end do
   call create_particles(balls, x=x, vol=(h/ppc)**2, rho=rho)
   do b = 1, n_balls
      balls%vel(:, (b - 1)*n + 1:b*n) = spread(v_start(:, b), 2, n)
   end do
   call create_material(materials(1), linear_elastic_model(G=shear_modulus, nu=poisson))
   call assign_particles(materials, balls%mat)

   call create_frames(frames, balls%np, n_steps, n_frames=nint(t_end*fps))
   allocate(energy(3, 0:n_steps))
   call record(0)

   call print_heading("Bouncy castle")
   call print_result("balls", n_balls)
   call print_result("particles", balls%np)
   call print_result("steps", n_steps)
   call print_columns([character(16) :: "time (s)", "energy left (%)", "speed (m/s)", "stray (radii)", "volume, min (%)"])
   call report_state(0)

   ! ---- Time loop ----------------------------------------------------------------------------
   do step = 1, n_steps
      call step_motion(grid, balls, dt, scheme, flip_fraction)
      call update_stress(materials, balls%deps, INTEGRATION_EULER, balls%sig)
      call record(step)
      if (step*n_rows/n_steps > (step - 1)*n_rows/n_steps) call report_state(step)
   end do

   call film_particles("output/bouncy_castle/bouncy_castle.html", frames, grid%x_min, grid%x_max, "Bouncy castle", &
                       particle_size=0.95_wp*h/ppc, bodies=.true., history=1000*energy, &
                       history_names=["kinetic", "strain ", "total  "], history_label="energy (J per m)")

contains

   subroutine record(k)
      integer, intent(in) :: k
      energy(1, k) = kinetic_energy(balls%m, balls%vel)
      energy(2, k) = elastic_energy(balls%sig, balls%vol, young, poisson)
      energy(3, k) = energy(1, k) + energy(2, k)
      call record_frame(frames, k, k*dt, balls%x, ball)
   end subroutine record

   subroutine report_state(k)
      !! Energy, mean speed of the balls, the particle that is furthest from the centre of its ball, and the most squeezed one.
      integer, intent(in) :: k
      real(wp) :: centre(2), vel(2), speed, stray
      integer  :: i, first, last

      speed = 0.0_wp
      stray = 0.0_wp
      do i = 1, n_balls
         first  = (i - 1)*n + 1
         last   = i*n
         centre = sum(balls%x(:, first:last), dim=2)/n
         vel    = sum(balls%vel(:, first:last), dim=2)/n
         speed  = speed + norm2(vel)/n_balls
         stray  = max(stray, maxval(hypot(balls%x(1, first:last) - centre(1), balls%x(2, first:last) - centre(2)))/radius)
      end do
      call print_row([k*dt, 100*energy(3, k)/energy(3, 0), speed, stray, 100*minval(balls%vol)/(h/ppc)**2])
   end subroutine report_state

end program bouncy_castle
