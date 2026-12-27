! Two elastic disks that collide head on, after Sulsky, Chen and Schreyer (1994). Plane strain, so really two long cylinders.
! Run with: fpm run --example two_disks
!
! There is no contact algorithm. Both disks use the same grid, and a node has only one velocity, so particles near the same
! node move together: they cannot pass through each other. The price: they touch too early, while still a cell or two apart,
! and they cannot slide along each other freely.
!
! What must hold, whatever the disks do while they touch:
!   before contact   no stress, and each centre moves at constant speed
!   always           no total momentum, and the energy stays the same
!   touching         from t = (distance of the centres - 2 radius) / closing speed, if contact were at the real surface
! There is no simple exact solution for the bounce itself.
!
! The walls are fixed. After the bounce the disks hit the corners behind them, come back, and meet again.
program two_disks
   use fortmpm, only: wp, BASIS_QUADRATIC, grid_2d_t, particles_2d_t, create_grid, create_particles, disk_points, step_motion, &
                      material_t, create_material, assign_particles, update_stress, kinetic_energy, elastic_energy, set_wall, &
                      frames_2d_t, create_frames, record_frame, film_particles, &
                      print_heading, print_result, print_columns, print_row
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   implicit none

   ! Units: m, s, t, kN, kPa, per metre in z
   real(wp), parameter :: young = 1.0_wp, poisson = 0.3_wp, rho = 1.0_wp
   real(wp), parameter :: shear_modulus = young/(2*(1 + poisson))
   real(wp), parameter :: modulus = 2*shear_modulus*(1 - poisson)/(1 - 2*poisson)   ! constrained modulus, for the time step

   real(wp), parameter :: radius = 0.2_wp
   real(wp), parameter :: centre_1(2) = [0.2_wp, 0.2_wp], centre_2(2) = [0.8_wp, 0.8_wp]
   real(wp), parameter :: v_start(2) = [0.1_wp, 0.1_wp]                             ! of disk 1; disk 2 has the opposite
   real(wp), parameter :: corner(2) = [-0.1_wp, -0.1_wp], width = 1.2_wp            ! of the grid: wider than the disks

   integer,  parameter :: cells_per_m(3) = [20, 40, 80]     ! the grids; the pictures are of the first, as in the paper
   integer,  parameter :: ppc = 2                           ! particles per cell in each direction
   real(wp), parameter :: t_end = 24.0_wp
   real(wp), parameter :: t_check = 3.5_wp                  ! for the table: after the first bounce, before the walls
   real(wp), parameter :: cfl = 0.4_wp                      ! fraction of the largest stable time step
   character(*), parameter :: scheme = "musl"
   real(wp), parameter :: flip_fraction = 1.0_wp            ! 0 = PIC, 1 = FLIP

   real(wp), parameter :: distance = norm2(centre_2 - centre_1)
   real(wp), parameter :: t_touch  = (distance - 2*radius)/(2*norm2(v_start))

   integer :: k

   call print_heading("Two elastic disks")
   call print_result("starting speed of each disk", norm2(v_start), "m/s")
   call print_result("the surfaces meet at", t_touch, "s")
   call print_columns([character(16) :: "cell size (m)", "particles", "touch at (s)", "gap then (cells)", "speed kept", &
                       "energy left (%)", "at the end (%)", "momentum error"])
   do k = 1, size(cells_per_m)
      call run(1.0_wp/cells_per_m(k), with_pictures=(k == 1))
   end do

contains

   subroutine run(h, with_pictures)
      real(wp), intent(in) :: h
      logical,  intent(in) :: with_pictures

      type(grid_2d_t)       :: grid
      type(particles_2d_t)  :: disks
      type(material_t)      :: materials(1)
      type(frames_2d_t)     :: frames
      real(wp), allocatable :: x_1(:,:), x_2(:,:)              ! points of each disk
      real(wp), allocatable :: time(:), kinetic(:), strain(:)  ! per step
      real(wp) :: dt, touched, momentum, speed
      integer  :: n_1, n_steps, step, check_step

      n_steps = ceiling(t_end/(cfl*h/sqrt(modulus/rho)))
      dt      = t_end/n_steps
      check_step = nint(t_check/dt)
      call create_grid(grid, x_min=corner, h=h, n_cells=[nint(width/h), nint(width/h)], basis=BASIS_QUADRATIC)
      call set_wall(grid, "left", "fixed")
      call set_wall(grid, "right", "fixed")
      call set_wall(grid, "bottom", "fixed")
      call set_wall(grid, "top", "fixed")

      x_1 = disk_points(centre_1, radius, h/ppc)
      x_2 = disk_points(centre_2, radius, h/ppc)
      n_1 = size(x_1, 2)
      call create_particles(disks, x=reshape([x_1, x_2], [2, n_1 + size(x_2, 2)]), vol=(h/ppc)**2, rho=rho)
      disks%vel(:, :n_1)     = spread(v_start, 2, n_1)
      disks%vel(:, n_1 + 1:) = spread(-v_start, 2, size(x_2, 2))

      call create_material(materials(1), linear_elastic_model(G=shear_modulus, nu=poisson))
      call assign_particles(materials, disks%mat)

      allocate(time(0:n_steps), kinetic(0:n_steps), strain(0:n_steps))
      call create_frames(frames, disks%np, n_steps, n_frames=400)
      touched  = -1.0_wp
      momentum = 0.0_wp
      do step = 0, n_steps
         if (step > 0) then
            call step_motion(grid, disks, dt, scheme, flip_fraction)
            call update_stress(materials, disks%deps, INTEGRATION_EULER, disks%sig)
         end if
         time(step)    = step*dt
         kinetic(step) = kinetic_energy(disks%m, disks%vel)
         strain(step)  = elastic_energy(disks%sig, disks%vol, young, poisson)
         momentum      = max(momentum, maxval(abs(matmul(disks%vel, disks%m))))
         ! Before they touch, the stress is only rounding error
         if (touched < 0 .and. strain(step) > 1.0e-6_wp*kinetic(0)) touched = time(step)
         call record_frame(frames, step, time(step), disks%x, -sum(disks%sig(1:3, :), dim=1)/3)
         if (step == check_step) speed = -dot_product(sum(disks%vel(:, :n_1), dim=2)/n_1, v_start)/norm2(v_start)
      end do

      call print_row([h, real(disks%np, wp), touched, (t_touch - touched)*2*norm2(v_start)/h, speed/norm2(v_start), &
                      100*(kinetic(check_step) + strain(check_step))/kinetic(0), &
                      100*(kinetic(n_steps) + strain(n_steps))/kinetic(0), momentum/(sum(disks%m(:n_1))*norm2(v_start))])

      if (with_pictures) then
         call film_particles("output/two_disks/two_disks.html", frames, grid%x_min, grid%x_max, "Two elastic disks", &
                             particle_size=0.9_wp*h/ppc, value_label="pressure (kPa)", seconds=16.0_wp, &
                             history=reshape(1000*[kinetic, strain, kinetic + strain], [3, n_steps + 1], order=[2, 1]), &
                             history_names=["kinetic", "strain ", "total  "], history_label="energy (J per m)")
      end if
   end subroutine run

end program two_disks
