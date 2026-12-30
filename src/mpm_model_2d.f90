! Set-up and time step shared by every 2D model, in plane strain. The 1D counterpart is mpm_model_1d.f90, and the rules
! are the same.
!
! Names: _2d is for code that works for any 2D problem. Code that is only right in plane strain ends in _plane_strain:
! create_particles, update_strain and internal_force. Not _ps, which could also mean plane stress.
module mod_mpm_model_2d
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, GEOM_PLANE_STRAIN, GEOM_AXISYMMETRIC, &
                                BBAR_NONE, BBAR_CELL_CENTRE, BBAR_CELL_AVERAGE, TRANSFER_PIC_FLIP, TRANSFER_APIC, PI
   use mod_mpm_status, only: mpm_status_t, MPM_OUTSIDE_GRID, input_error, particle_error, report
   use mod_mpm_shape, only: ghost_layers, is_inside
   use mod_mpm_transfer, only: particles_to_grid
   use mod_mpm_apic, only: particles_to_grid_apic, apic_velocity
   use mod_mpm_force, only: internal_force_plane_strain, internal_force_axisymmetric, external_force
   use mod_mpm_grid, only: fold_ghosts, update_grid, mirror_ghosts
   use mod_mpm_g2p, only: update_particle_velocity, move_particles
   use mod_mpm_strain, only: update_strain_plane_strain, update_strain_axisymmetric
   use mod_mpm_bbar, only: update_strain_plane_strain_bbar, update_strain_axisymmetric_bbar, apply_bbar_cell_average
   use mod_mpm_stress, only: rotate_stress
   implicit none
   private
   public :: grid_2d_t, particles_2d_t
   public :: create_grid, set_wall, create_particles, create_particles_axisymmetric, create_particles_axisymmetric_at_points, &
             disk_points, map_to_grid, solve_grid, map_to_particles

   interface create_grid
      module procedure create_grid_2d
   end interface create_grid

   interface create_particles
      module procedure create_particles_plane_strain
      module procedure create_particles_at_points
   end interface create_particles

   interface map_to_grid
      module procedure map_to_grid_2d
   end interface map_to_grid

   interface solve_grid
      module procedure solve_grid_2d
   end interface solve_grid

   interface map_to_particles
      module procedure map_to_particles_2d
   end interface map_to_particles

   type :: grid_2d_t
      !! Uniform grid of square cells over the domain from x_min to x_max, each (x, y).
      !! Nodes are numbered from 1, left to right, row by row from the bottom, ghosts included: see node_numbers.
      !! The node in column i and row j is at x_node_1 + h*[i - 1, j - 1].
      real(wp) :: x_min(2)                   !! bottom left corner of the domain
      real(wp) :: x_max(2)                   !! top right corner of the domain
      integer  :: node_min(2)                !! column and row of the node at x_min
      integer  :: node_max(2)                !! column and row of the node at x_max
      real(wp) :: x_node_1(2)                !! position of node 1, a ghost if there are any
      real(wp) :: h                          !! node spacing, the same in x and y
      integer  :: n_x                        !! nodes in a row, ghosts included
      integer  :: n_y                        !! nodes in a column, ghosts included
      integer  :: nn                         !! number of nodes, n_x*n_y
      integer  :: basis                      !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      integer  :: transfer = TRANSFER_PIC_FLIP !! TRANSFER_PIC_FLIP or TRANSFER_APIC
      integer,  allocatable :: ghost(:)      !! ghost nodes; empty for linear shape functions
      integer,  allocatable :: wall(:)       !! wall(k) is the node at the edge of the domain next to ghost(k)
      integer,  allocatable :: mirror(:)     !! mirror(k) is as far inside that edge as ghost(k) is outside
      integer,  allocatable :: normal(:)     !! direction from ghost(k) to wall(k): 1 is x, 2 is y
      logical,  allocatable :: is_fixed(:,:) !! (2, nn), true where the node cannot move in x or y: see set_wall
      real(wp) :: min_mass = 1.0e-10_wp      !! nodes at or below this mass count as empty
      real(wp), allocatable :: mass(:)       !! nodal mass
      real(wp), allocatable :: mom(:,:)      !! nodal momentum (2, nn)
      real(wp), allocatable :: f(:,:)        !! total nodal force (2, nn), internal plus external
      real(wp), allocatable :: acc(:,:)      !! nodal acceleration (2, nn)
      real(wp), allocatable :: vel(:,:)      !! nodal velocity (2, nn) at the end of the step
      real(wp), allocatable :: f_ext(:,:)    !! work array: nodal external force (or zero force for MUSL)
      real(wp), allocatable :: vel_strain(:,:) !! work array: nodal velocity used for strain
      real(wp), allocatable :: acc_work(:,:) !! work array: unused acceleration for MUSL
   end type grid_2d_t

   type :: particles_2d_t
      !! Multi-component particle arrays use (np, ncomp) ordering so particle index is stride-1 (GPU-coalesced).
      !! Stress and strain have six components in the order 11, 22, 33, 12, 13, 23, with the engineering shear strain.
      !! Plane strain: x = 1, y = 2, z = 3. Axisymmetric: r = 1, z = 2, theta = 3.
      integer :: np                          !! number of particles
      integer :: geometry = GEOM_PLANE_STRAIN !! GEOM_PLANE_STRAIN or GEOM_AXISYMMETRIC
      real(wp), allocatable :: x(:,:)        !! positions (np, 2)
      real(wp), allocatable :: x_start(:,:)  !! positions at the start of the run (np, 2)
      real(wp), allocatable :: m(:)          !! masses (per metre in z for plane strain; full 2*pi ring for axisymmetric)
      real(wp), allocatable :: vel(:,:)      !! velocities (np, 2)
      real(wp), allocatable :: c_affine(:,:) !! affine velocity matrices (np, 4), column-major: [c11, c21, c12, c22]
      real(wp), allocatable :: vol(:)        !! volumes (per metre in z for plane strain; full 2*pi ring for axisymmetric)
      real(wp), allocatable :: eps(:,:)      !! total strains (np, 6), tension positive
      real(wp), allocatable :: deps(:,:)     !! strain increments of the last step (np, 6)
      real(wp), allocatable :: domega(:)     !! angles turned in the last step, radians, positive anticlockwise
      real(wp), allocatable :: sig(:,:)      !! stresses (np, 6), tension positive
      integer,  allocatable :: mat(:)        !! material numbers, 1 unless changed
      real(wp), allocatable :: f_ext(:,:)    !! external forces (np, 2), per metre in z
   end type particles_2d_t

contains

   pure subroutine create_grid_2d(grid, x_min, h, n_cells, basis, status, transfer)
      !! Domain of n_cells(1) by n_cells(2) square cells with its bottom left corner at x_min, every side open and every
      !! field zero. Adds the ghost nodes the basis needs around it.
      type(grid_2d_t), intent(out) :: grid
      real(wp), intent(in) :: x_min(2)    !! bottom left corner of the domain
      real(wp), intent(in) :: h           !! node spacing
      integer,  intent(in) :: n_cells(2)  !! number of cells in x and y, not counting the ones outside the domain
      integer,  intent(in) :: basis       !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      type(mpm_status_t), intent(out), optional :: status    !! left out: the program stops on an error
      integer,            intent(in),  optional :: transfer  !! TRANSFER_PIC_FLIP (default) or TRANSFER_APIC

      type(mpm_status_t) :: problem
      integer :: n_ghost         ! ghost nodes outside each side
      integer :: transfer_mode   ! chosen transfer scheme
      integer :: n_pairs         ! length of the ghost, wall and mirror lists
      integer :: i, j, g, k

      transfer_mode = TRANSFER_PIC_FLIP
      if (present(transfer)) transfer_mode = transfer

      if (.not. h > 0.0_wp) then
         problem = input_error("create_grid", "h must be positive")
      else if (any(n_cells < 1)) then
         problem = input_error("create_grid", "n_cells must be at least 1")
      else if (basis /= BASIS_LINEAR .and. basis /= BASIS_QUADRATIC .and. basis /= BASIS_CUBIC) then
         problem = input_error("create_grid", "basis must be BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC")
      else if (transfer_mode /= TRANSFER_PIC_FLIP .and. transfer_mode /= TRANSFER_APIC) then
         problem = input_error("create_grid", "transfer must be TRANSFER_PIC_FLIP or TRANSFER_APIC")
      else if (transfer_mode == TRANSFER_APIC .and. basis == BASIS_LINEAR) then
         problem = input_error("create_grid", "APIC requires BASIS_QUADRATIC or BASIS_CUBIC")
      end if
      call report(problem, status)
      if (problem%failed()) return

      n_ghost = ghost_layers(basis)

      grid%x_min    = x_min
      grid%x_max    = x_min + n_cells*h
      grid%node_min = n_ghost + 1
      grid%node_max = n_ghost + n_cells + 1
      grid%x_node_1 = x_min - n_ghost*h
      grid%h        = h
      grid%n_x      = n_cells(1) + 1 + 2*n_ghost
      grid%n_y      = n_cells(2) + 1 + 2*n_ghost
      grid%nn       = grid%n_x*grid%n_y
      grid%basis    = basis
      grid%transfer = transfer_mode

      ! Beside the left and right edges first, then below and above: see fold_ghosts
      n_pairs = 2*n_ghost*(grid%n_x + grid%n_y)
      allocate(grid%ghost(n_pairs), grid%wall(n_pairs), grid%mirror(n_pairs), grid%normal(n_pairs))
      k = 0
      do g = 1, n_ghost
         do j = 1, grid%n_y
            call add_pair(grid, k, 1, [grid%node_min(1) - g, j], [grid%node_min(1), j], [grid%node_min(1) + g, j])
            call add_pair(grid, k, 1, [grid%node_max(1) + g, j], [grid%node_max(1), j], [grid%node_max(1) - g, j])
         end do
      end do
      do g = 1, n_ghost
         do i = 1, grid%n_x
            call add_pair(grid, k, 2, [i, grid%node_min(2) - g], [i, grid%node_min(2)], [i, grid%node_min(2) + g])
            call add_pair(grid, k, 2, [i, grid%node_max(2) + g], [i, grid%node_max(2)], [i, grid%node_max(2) - g])
         end do
      end do

      allocate(grid%is_fixed(2, grid%nn), source = .false.)
      allocate(grid%mass(grid%nn), source = 0.0_wp)
      allocate(grid%mom(2, grid%nn), source = 0.0_wp)
      allocate(grid%f(2, grid%nn), source = 0.0_wp)
      allocate(grid%acc(2, grid%nn), source = 0.0_wp)
      allocate(grid%vel(2, grid%nn), source = 0.0_wp)
      allocate(grid%f_ext(2, grid%nn), source = 0.0_wp)
      allocate(grid%vel_strain(2, grid%nn), source = 0.0_wp)
      allocate(grid%acc_work(2, grid%nn), source = 0.0_wp)
   end subroutine create_grid_2d

   pure subroutine add_pair(grid, k, normal, ghost, wall, mirror)
      !! Next entry of the ghost, wall and mirror lists.
      type(grid_2d_t), intent(inout) :: grid
      integer, intent(inout) :: k                              !! number of entries so far
      integer, intent(in)    :: normal                         !! direction from the ghost to the wall
      integer, intent(in)    :: ghost(2), wall(2), mirror(2)   !! column and row of each node

      k = k + 1
      grid%normal(k) = normal
      grid%ghost(k)  = (ghost(2) - 1)*grid%n_x + ghost(1)
      grid%wall(k)   = (wall(2) - 1)*grid%n_x + wall(1)
      grid%mirror(k) = (mirror(2) - 1)*grid%n_x + mirror(1)
   end subroutine add_pair

   pure subroutine set_wall(grid, side, kind, status)
      !! Puts a wall along a whole side of the domain. A side without one is open: nothing holds the soil there.
      !!    "fixed"   nothing moves at the wall, as if the soil were glued to it
      !!    "roller"  nothing moves through the wall, but the soil slides along it without friction
      type(grid_2d_t), intent(inout) :: grid
      character(*),    intent(in)    :: side   !! "left", "right", "bottom" or "top"
      character(*),    intent(in)    :: kind   !! "fixed" or "roller"
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: normal, line   ! direction through the wall, and its column or row
      integer :: k, n_i

      normal = 1
      line   = 0
      select case (side)
      case ("left")
         line = grid%node_min(1)
      case ("right")
         line = grid%node_max(1)
      case ("bottom")
         normal = 2
         line   = grid%node_min(2)
      case ("top")
         normal = 2
         line   = grid%node_max(2)
      case default
         problem = input_error("set_wall", "side must be left, right, bottom or top")
      end select
      if (kind /= "fixed" .and. kind /= "roller") problem = input_error("set_wall", "kind must be fixed or roller")
      call report(problem, status)
      if (problem%failed()) return

      ! The whole line of nodes, ghosts at its ends included: the corners need them
      do k = 1, merge(grid%n_y, grid%n_x, normal == 1)
         if (normal == 1) then
            n_i = (k - 1)*grid%n_x + line
         else
            n_i = (line - 1)*grid%n_x + k
         end if
         grid%is_fixed(normal, n_i) = .true.
         if (kind == "fixed") grid%is_fixed(:, n_i) = .true.
      end do
   end subroutine set_wall

   pure subroutine create_particles_plane_strain(particles, x_min, length, np, rho, status)
      !! Fills a rectangle with np(1) by np(2) equal particles, each at the centre of its share. They are numbered left to
      !! right, row by row from the bottom. They start at rest, free of stress and with no external force: set
      !! particles%vel, particles%sig or particles%f_ext afterwards to change that.
      type(particles_2d_t), intent(out) :: particles
      real(wp), intent(in) :: x_min(2)   !! bottom left corner of the rectangle
      real(wp), intent(in) :: length(2)  !! its width and height
      integer,  intent(in) :: np(2)      !! number of particles in x and y: cells filled times particles per cell
      real(wp), intent(in) :: rho        !! density
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      real(wp), allocatable :: x(:,:)
      integer :: i, j, p_i

      if (.not. all(length > 0.0_wp)) then
         problem = input_error("create_particles", "length must be positive")
      else if (any(np < 1)) then
         problem = input_error("create_particles", "np must be at least 1")
      else if (.not. rho > 0.0_wp) then
         problem = input_error("create_particles", "rho must be positive")
      end if
      call report(problem, status)
      if (problem%failed()) return

      allocate(x(np(1)*np(2), 2))
      p_i = 0
      do j = 1, np(2)
         do i = 1, np(1)
            p_i = p_i + 1
            x(p_i, 1) = x_min(1) + (real(i, wp) - 0.5_wp)*length(1)/np(1)
            x(p_i, 2) = x_min(2) + (real(j, wp) - 0.5_wp)*length(2)/np(2)
         end do
      end do
      call create_particles_at_points(particles, x, (length(1)/np(1))*(length(2)/np(2)), rho, status)
   end subroutine create_particles_plane_strain

   pure subroutine create_particles_at_points(particles, x, vol, rho, status)
      !! Equal particles at the given positions, for any shape and for several bodies: put their points in one array.
      !! At rest, free of stress and with no external force, as for a rectangle.
      type(particles_2d_t), intent(out) :: particles
      real(wp), intent(in) :: x(:,:)   !! positions (np, 2)
      real(wp), intent(in) :: vol      !! volume of each particle, per metre in z in plane strain
      real(wp), intent(in) :: rho      !! density
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: n

      n = size(x, 1)
      if (size(x, 2) /= 2 .or. n < 1) then
         problem = input_error("create_particles", "x must be (np, 2), with at least one particle")
      else if (.not. vol > 0.0_wp) then
         problem = input_error("create_particles", "vol must be positive")
      else if (.not. rho > 0.0_wp) then
         problem = input_error("create_particles", "rho must be positive")
      end if
      call report(problem, status)
      if (problem%failed()) return

      particles%np       = n
      particles%geometry = GEOM_PLANE_STRAIN
      allocate(particles%x(n, 2), source = x)
      allocate(particles%x_start(n, 2), source = x)
      allocate(particles%vol(n), source = vol)
      allocate(particles%m(n), source = rho*vol)
      allocate(particles%vel(n, 2), source = 0.0_wp)
      allocate(particles%c_affine(n, 4), source = 0.0_wp)
      allocate(particles%eps(n, 6), source = 0.0_wp)
      allocate(particles%deps(n, 6), source = 0.0_wp)
      allocate(particles%domega(n), source = 0.0_wp)
      allocate(particles%sig(n, 6), source = 0.0_wp)
      allocate(particles%f_ext(n, 2), source = 0.0_wp)
      allocate(particles%mat(n), source = 1)
   end subroutine create_particles_at_points

   pure subroutine create_particles_axisymmetric(particles, x_min, length, np, rho, status)
      !! Fills a cylindrical cross-section [r_min, r_min + dr_tot] x [z_min, z_min + dz_tot] with np(1) by np(2) particles
      !! at cell centres. Each particle represents a full 2*pi ring around r = 0.
      type(particles_2d_t), intent(out) :: particles
      real(wp), intent(in) :: x_min(2)   !! bottom left corner (r_min >= 0, z_min)
      real(wp), intent(in) :: length(2)  !! radial thickness and axial height
      integer,  intent(in) :: np(2)      !! number of particles in r and z
      real(wp), intent(in) :: rho        !! density
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      real(wp), allocatable :: x(:,:)
      integer :: i, j, p_i

      if (.not. x_min(1) >= 0.0_wp) then
         problem = input_error("create_particles_axisymmetric", "r_min must be >= 0")
      else if (.not. all(length > 0.0_wp)) then
         problem = input_error("create_particles_axisymmetric", "length must be positive")
      else if (any(np < 1)) then
         problem = input_error("create_particles_axisymmetric", "np must be at least 1")
      else if (.not. rho > 0.0_wp) then
         problem = input_error("create_particles_axisymmetric", "rho must be positive")
      end if
      call report(problem, status)
      if (problem%failed()) return

      allocate(x(np(1)*np(2), 2))
      p_i = 0
      do j = 1, np(2)
         do i = 1, np(1)
            p_i = p_i + 1
            x(p_i, 1) = x_min(1) + (real(i, wp) - 0.5_wp)*length(1)/np(1)
            x(p_i, 2) = x_min(2) + (real(j, wp) - 0.5_wp)*length(2)/np(2)
         end do
      end do
      call create_particles_axisymmetric_at_points(particles, x, (length(1)/np(1))*(length(2)/np(2)), rho, status)
   end subroutine create_particles_axisymmetric

   pure subroutine create_particles_axisymmetric_at_points(particles, x, area, rho, status)
      !! Axisymmetric ring particles at the given (r, z) points, each with cross-sectional area `area` in the r-z plane.
      !! Volume of particle p is 2*pi*r_p*area, mass is rho*vol_p.
      type(particles_2d_t), intent(out) :: particles
      real(wp), intent(in) :: x(:,:)   !! positions (np, 2): col 1 = r > 0, col 2 = z
      real(wp), intent(in) :: area     !! cross-sectional area dr*dz of each particle in the r-z plane
      real(wp), intent(in) :: rho      !! density
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: n

      n = size(x, 1)
      if (size(x, 2) /= 2 .or. n < 1) then
         problem = input_error("create_particles_axisymmetric", "x must be (np, 2), with at least one particle")
      else if (.not. all(x(:, 1) > 0.0_wp)) then
         problem = input_error("create_particles_axisymmetric", "every particle radius r must be > 0")
      else if (.not. area > 0.0_wp) then
         problem = input_error("create_particles_axisymmetric", "area must be positive")
      else if (.not. rho > 0.0_wp) then
         problem = input_error("create_particles_axisymmetric", "rho must be positive")
      end if
      call report(problem, status)
      if (problem%failed()) return

      particles%np       = n
      particles%geometry = GEOM_AXISYMMETRIC
      allocate(particles%x(n, 2), source = x)
      allocate(particles%x_start(n, 2), source = x)
      allocate(particles%vol(n), source = 2.0_wp * PI * x(:, 1) * area)
      allocate(particles%m(n), source = rho * particles%vol)
      allocate(particles%vel(n, 2), source = 0.0_wp)
      allocate(particles%c_affine(n, 4), source = 0.0_wp)
      allocate(particles%eps(n, 6), source = 0.0_wp)
      allocate(particles%deps(n, 6), source = 0.0_wp)
      allocate(particles%domega(n), source = 0.0_wp)
      allocate(particles%sig(n, 6), source = 0.0_wp)
      allocate(particles%f_ext(n, 2), source = 0.0_wp)
      allocate(particles%mat(n), source = 1)
   end subroutine create_particles_axisymmetric_at_points

   pure function disk_points(centre, radius, spacing) result(x)
      !! The points of a square pattern that lie inside a disk. Each stands for an area of spacing**2.
      real(wp), intent(in) :: centre(2), radius
      real(wp), intent(in) :: spacing          !! distance between points
      real(wp), allocatable :: x(:,:)          !! positions (number of points, 2)

      real(wp) :: d(2)
      integer  :: i, j, k, n, pass

      n = ceiling(radius/spacing)
      do pass = 1, 2                           ! count them, then store them
         k = 0
         do j = 1 - n, n
            do i = 1 - n, n
               d = (real([i, j], wp) - 0.5_wp)*spacing
               if (sum(d**2) > radius**2) cycle
               k = k + 1
               if (pass == 2) x(k, :) = centre + d
            end do
         end do
         if (pass == 1) allocate(x(k, 2))
      end do
   end function disk_points

   pure subroutine map_to_grid_2d(grid, particles, status)
      !! Phase 1 of a step: map particle mass, momentum, internal and external forces to the grid, and fold ghosts.
      !! Call solve_grid next (or add contact/drag forces to grid%f first).
      type(grid_2d_t),      intent(inout) :: grid
      type(particles_2d_t), intent(in)    :: particles
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem

      if (particles%geometry /= GEOM_PLANE_STRAIN .and. particles%geometry /= GEOM_AXISYMMETRIC) then
         problem = input_error("map_to_grid", "geometry must be GEOM_PLANE_STRAIN or GEOM_AXISYMMETRIC")
      else
         problem = particle_error(MPM_OUTSIDE_GRID, "map_to_grid", "is outside the grid before the step", &
                                  is_outside(grid, particles))
      end if
      call report(problem, status)
      if (problem%failed()) return

      call p2g_transfer(grid, particles)

      select case (particles%geometry)
      case (GEOM_PLANE_STRAIN)
         call internal_force_plane_strain(particles%x, particles%vol, particles%sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, &
                                          grid%basis, grid%f)
      case (GEOM_AXISYMMETRIC)
         call internal_force_axisymmetric(particles%x, particles%vol, particles%sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, &
                                          grid%basis, grid%f)
      end select
      call external_force(particles%x, particles%f_ext, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f_ext)
      grid%f = grid%f + grid%f_ext
      call fold_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%mass, grid%mom, grid%f)
   end subroutine map_to_grid_2d

   pure subroutine solve_grid_2d(grid, dt)
      !! Phase 2 of a step: update nodal accelerations and velocities, and mirror ghost nodes.
      !! Call map_to_particles next (or apply surface-contact velocity constraints to grid%vel first).
      type(grid_2d_t), intent(inout) :: grid
      real(wp),        intent(in)    :: dt     !! time step

      call update_grid(grid%nn, grid%mass, grid%mom, grid%f, dt, grid%is_fixed, grid%min_mass, grid%acc, grid%vel)
      call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%acc, grid%vel)
   end subroutine solve_grid_2d

   pure subroutine map_to_particles_2d(grid, particles, dt, scheme, flip_fraction, status, bbar)
      !! Phase 3 of a step: update particle velocities, strains, volumes, rotated stresses and positions from the solved grid.
      !! The caller must then update particles%sig from particles%deps with its material model.
      type(grid_2d_t),      intent(inout) :: grid
      type(particles_2d_t), intent(inout) :: particles
      real(wp),     intent(in) :: dt             !! time step
      character(*), intent(in) :: scheme         !! "usl" or "musl"
      real(wp),     intent(in) :: flip_fraction  !! 0 = PIC, 1 = FLIP
      type(mpm_status_t), intent(out), optional :: status !! left out: the program stops on an error
      integer,            intent(in),  optional :: bbar   !! BBAR_NONE (default), BBAR_CELL_CENTRE, or BBAR_CELL_AVERAGE

      type(mpm_status_t) :: problem
      integer :: bbar_mode

      bbar_mode = BBAR_NONE
      if (present(bbar)) bbar_mode = bbar

      if (scheme /= "usl" .and. scheme /= "musl") then
         problem = input_error("map_to_particles", "scheme must be usl or musl")
      else if (particles%geometry /= GEOM_PLANE_STRAIN .and. particles%geometry /= GEOM_AXISYMMETRIC) then
         problem = input_error("map_to_particles", "geometry must be GEOM_PLANE_STRAIN or GEOM_AXISYMMETRIC")
      else if (bbar_mode /= BBAR_NONE .and. bbar_mode /= BBAR_CELL_CENTRE .and. bbar_mode /= BBAR_CELL_AVERAGE) then
         problem = input_error("map_to_particles", "bbar must be BBAR_NONE, BBAR_CELL_CENTRE or BBAR_CELL_AVERAGE")
      end if
      if (problem%failed()) then
         call report(problem, status)
         return
      end if

      call g2p_velocity(grid, particles, dt, flip_fraction)

      select case (scheme)
      case ("usl")
         grid%vel_strain = grid%vel
      case ("musl")
         grid%f_ext = 0.0_wp
         call p2g_transfer(grid, particles)
         call fold_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%mass, grid%mom, grid%f_ext)
         call update_grid(grid%nn, grid%mass, grid%mom, grid%f_ext, dt, grid%is_fixed, grid%min_mass, &
                          grid%acc_work, grid%vel_strain)
         call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%normal, grid%is_fixed, grid%acc_work, grid%vel_strain)
      end select

      ! Strain before move, so the gradients are at the old positions. Dispatch once per step (no branch inside hot loop).
      select case (bbar_mode)
      case (BBAR_CELL_CENTRE)
         select case (particles%geometry)
         case (GEOM_PLANE_STRAIN)
            call update_strain_plane_strain_bbar(particles%x, grid%x_node_1, grid%x_min, grid%h, grid%n_x, grid%n_y, &
                                                 grid%node_max - grid%node_min, grid%basis, grid%vel_strain, dt, &
                                                 particles%deps, particles%eps, particles%vol, particles%domega)
         case (GEOM_AXISYMMETRIC)
            call update_strain_axisymmetric_bbar(particles%x, grid%x_node_1, grid%x_min, grid%h, grid%n_x, grid%n_y, &
                                                 grid%node_max - grid%node_min, grid%basis, grid%vel_strain, dt, &
                                                 particles%deps, particles%eps, particles%vol, particles%domega)
         end select
      case default
         select case (particles%geometry)
         case (GEOM_PLANE_STRAIN)
            call update_strain_plane_strain(particles%x, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, &
                                            grid%vel_strain, dt, particles%deps, particles%eps, particles%vol, particles%domega)
         case (GEOM_AXISYMMETRIC)
            call update_strain_axisymmetric(particles%x, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, &
                                            grid%vel_strain, dt, particles%deps, particles%eps, particles%vol, particles%domega)
         end select
         if (bbar_mode == BBAR_CELL_AVERAGE) then
            call apply_bbar_cell_average(particles%x, grid%x_min, grid%h, grid%node_max - grid%node_min, &
                                   particles%geometry, particles%deps, particles%eps, particles%vol)
         end if
      end select

      ! The soil model adds the stress from the strain. Turning with the material comes first, and is done here
      call rotate_stress(particles%domega, particles%sig)

      call move_particles(grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, dt, particles%x)

      problem = particle_error(MPM_OUTSIDE_GRID, "map_to_particles", "left the grid", is_outside(grid, particles))
      call report(problem, status)
   end subroutine map_to_particles_2d

   pure subroutine p2g_transfer(grid, particles)
      !! Dispatch particle-to-grid mass/momentum transfer to plain-array kernels once per step.
      type(grid_2d_t),      intent(inout) :: grid
      type(particles_2d_t), intent(in)    :: particles

      select case (grid%transfer)
      case (TRANSFER_APIC)
         call particles_to_grid_apic(particles%x, particles%m, particles%vel, particles%c_affine, &
                                     grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%mass, grid%mom)
      case default
         call particles_to_grid(particles%x, particles%m, particles%vel, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, &
                                grid%mass, grid%mom)
      end select
   end subroutine p2g_transfer

   pure subroutine g2p_velocity(grid, particles, dt, flip_fraction)
      !! Dispatch grid-to-particle velocity update to plain-array kernels once per step.
      type(grid_2d_t),      intent(in)    :: grid
      type(particles_2d_t), intent(inout) :: particles
      real(wp),             intent(in)    :: dt
      real(wp),             intent(in)    :: flip_fraction

      select case (grid%transfer)
      case (TRANSFER_APIC)
         call apic_velocity(particles%x, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, &
                            particles%vel, particles%c_affine)
      case default
         call update_particle_velocity(particles%x, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%vel, &
                                       grid%acc, dt, flip_fraction, particles%vel)
      end select
   end subroutine g2p_velocity

   pure function is_outside(grid, particles) result(outside)
      !! True for every particle that is not in the domain.
      type(grid_2d_t),      intent(in) :: grid
      type(particles_2d_t), intent(in) :: particles
      logical, allocatable :: outside(:)   ! allocated, because many particles would not fit on the stack
      integer  :: p_i
      real(wp) :: x_p(2)

      allocate(outside(particles%np))
      do concurrent (p_i = 1:particles%np) local(x_p)
         x_p(1) = particles%x(p_i, 1); x_p(2) = particles%x(p_i, 2)
         outside(p_i) = .not. all(is_inside(x_p, grid%x_min, grid%x_max))
         if (particles%geometry == GEOM_AXISYMMETRIC) then
            outside(p_i) = outside(p_i) .or. (.not. x_p(1) > 0.0_wp)
         end if
      end do
   end function is_outside

end module mod_mpm_model_2d
