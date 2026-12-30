! Set-up and time step shared by every 1D model, so that a model script only holds what is specific to it.
!
! The types only bundle the plain arrays. The kernels (P2G, forces, G2P) still take plain arrays and do not
! know about them.
module mod_mpm_model_1d
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, TRANSFER_PIC_FLIP, TRANSFER_APIC
   use mod_mpm_status, only: mpm_status_t, MPM_OUTSIDE_GRID, input_error, particle_error, report
   use mod_mpm_shape, only: ghost_layers, is_inside
   use mod_mpm_transfer, only: particles_to_grid
   use mod_mpm_apic, only: particles_to_grid_apic, apic_velocity
   use mod_mpm_force, only: internal_force_1d, external_force
   use mod_mpm_grid, only: fold_ghosts, update_grid, mirror_ghosts
   use mod_mpm_g2p, only: update_particle_velocity, move_particles
   use mod_mpm_strain, only: update_strain_1d
   implicit none
   private
   public :: grid_1d_t, particles_1d_t
   public :: create_grid, create_particles, map_to_grid, solve_grid, map_to_particles

   interface create_grid   ! generic: the type of grid picks the 1D or the 2D version
      module procedure create_grid_1d
   end interface create_grid

   interface create_particles
      module procedure create_particles_1d
   end interface create_particles

   interface map_to_grid
      module procedure map_to_grid_1d
   end interface map_to_grid

   interface solve_grid
      module procedure solve_grid_1d
   end interface solve_grid

   interface map_to_particles
      module procedure map_to_particles_1d
   end interface map_to_particles

   type :: grid_1d_t
      !! Uniform grid over the domain from x_min to x_max. Node j is at x_node_1 + (j - 1)*h, for j = 1, ..., nn.
      !! For quadratic shape functions there is a ghost node outside each end: node 1 and node nn. Ghosts are numbered
      !! like any other node, so only the ends of the domain and the wall conditions need to know about them.
      real(wp) :: x_min                      !! left end of the domain
      real(wp) :: x_max                      !! right end of the domain
      integer  :: node_min                   !! node at x_min; fix it to make a wall there
      integer  :: node_max                   !! node at x_max
      real(wp) :: x_node_1                   !! position of node 1, a ghost if there are any
      real(wp) :: h                          !! node spacing
      integer  :: nn                         !! number of nodes, ghosts included
      integer  :: basis                      !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      integer  :: transfer = TRANSFER_PIC_FLIP !! TRANSFER_PIC_FLIP or TRANSFER_APIC
      integer,  allocatable :: ghost(:)      !! ghost nodes; empty for linear shape functions
      integer,  allocatable :: wall(:)       !! wall(k) is the end of the domain next to ghost(k)
      integer,  allocatable :: mirror(:)     !! mirror(k) is as far inside that wall as ghost(k) is outside
      real(wp) :: min_mass = 1.0e-10_wp      !! nodes at or below this mass count as empty
      logical,  allocatable :: is_fixed(:)   !! true where the node is held still
      real(wp), allocatable :: mass(:)       !! nodal mass
      real(wp), allocatable :: mom(:)        !! nodal momentum
      real(wp), allocatable :: f(:)          !! total nodal force, internal plus external
      real(wp), allocatable :: acc(:)        !! nodal acceleration
      real(wp), allocatable :: vel(:)        !! nodal velocity at the end of the step
      real(wp), allocatable :: f_ext(:)      !! work array: nodal external force (or zero force for MUSL)
      real(wp), allocatable :: vel_strain(:) !! work array: nodal velocity used for strain
      real(wp), allocatable :: acc_work(:)   !! work array: unused acceleration for MUSL
   end type grid_1d_t

   type :: particles_1d_t
      !! Stress and strain have six components, second index (np, 6), in the order 11, 22, 33, 12, 13, 23.
      !! The 1D axis is direction 1.
      integer :: np                          !! number of particles
      real(wp), allocatable :: x(:)          !! positions
      real(wp), allocatable :: x_start(:)    !! positions at the start of the run
      real(wp), allocatable :: m(:)          !! masses
      real(wp), allocatable :: vel(:)        !! velocities
      real(wp), allocatable :: c_affine(:)   !! affine velocity gradients for APIC (np)
      real(wp), allocatable :: vol(:)        !! volumes, for a unit cross-section
      real(wp), allocatable :: eps(:,:)      !! total strains (np, 6), tension positive
      real(wp), allocatable :: deps(:,:)     !! strain increments of the last step (np, 6)
      real(wp), allocatable :: sig(:,:)      !! stresses (np, 6), tension positive
      integer,  allocatable :: mat(:)        !! material numbers, 1 unless changed
      real(wp), allocatable :: f_ext(:)      !! external forces, positive along +x
   end type particles_1d_t

contains

   pure subroutine create_grid_1d(grid, x_min, h, n_cells, basis, status, transfer)
      !! Domain of n_cells cells starting at x_min, with every node free and every field zero.
      !! Adds the ghost nodes the basis needs outside it.
      type(grid_1d_t), intent(out) :: grid
      real(wp), intent(in) :: x_min    !! left end of the domain
      real(wp), intent(in) :: h        !! node spacing
      integer,  intent(in) :: n_cells  !! number of cells in the domain, not counting the ones outside it
      integer,  intent(in) :: basis    !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      type(mpm_status_t), intent(out), optional :: status    !! left out: the program stops on an error
      integer,            intent(in),  optional :: transfer  !! TRANSFER_PIC_FLIP (default) or TRANSFER_APIC

      type(mpm_status_t) :: problem
      integer :: n_ghost         ! ghost nodes outside each end
      integer :: transfer_mode   ! chosen transfer scheme
      integer :: k

      transfer_mode = TRANSFER_PIC_FLIP
      if (present(transfer)) transfer_mode = transfer

      if (.not. h > 0.0_wp) then
         problem = input_error("create_grid", "h must be positive")
      else if (n_cells < 1) then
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
      grid%nn       = n_cells + 1 + 2*n_ghost
      grid%basis    = basis
      grid%transfer = transfer_mode

      ! Left ghosts, then right ones
      allocate(grid%ghost(2*n_ghost), grid%wall(2*n_ghost), grid%mirror(2*n_ghost))
      do k = 1, n_ghost
         grid%ghost(k)  = grid%node_min - k
         grid%wall(k)   = grid%node_min
         grid%mirror(k) = grid%node_min + k
         grid%ghost(n_ghost + k)  = grid%node_max + k
         grid%wall(n_ghost + k)   = grid%node_max
         grid%mirror(n_ghost + k) = grid%node_max - k
      end do

      allocate(grid%is_fixed(grid%nn), source = .false.)
      allocate(grid%mass(grid%nn), source = 0.0_wp)
      allocate(grid%mom(grid%nn), source = 0.0_wp)
      allocate(grid%f(grid%nn), source = 0.0_wp)
      allocate(grid%acc(grid%nn), source = 0.0_wp)
      allocate(grid%vel(grid%nn), source = 0.0_wp)
      allocate(grid%f_ext(grid%nn), source = 0.0_wp)
      allocate(grid%vel_strain(grid%nn), source = 0.0_wp)
      allocate(grid%acc_work(grid%nn), source = 0.0_wp)
   end subroutine create_grid_1d

   pure subroutine create_particles_1d(particles, x_left, length, np, rho, status)
      !! Fills the piece from x_left to x_left + length with np equal particles, each at the centre of its share.
      !! They start at rest, free of stress and with no external force: set particles%vel, particles%sig or
      !! particles%f_ext afterwards to change that.
      type(particles_1d_t), intent(out) :: particles
      real(wp), intent(in) :: x_left  !! left end of the piece
      real(wp), intent(in) :: length  !! its length
      integer,  intent(in) :: np      !! number of particles: cells filled times particles per cell
      real(wp), intent(in) :: rho     !! density
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: p_i

      if (.not. length > 0.0_wp) then
         problem = input_error("create_particles", "length must be positive")
      else if (np < 1) then
         problem = input_error("create_particles", "np must be at least 1")
      else if (.not. rho > 0.0_wp) then
         problem = input_error("create_particles", "rho must be positive")
      end if
      call report(problem, status)
      if (problem%failed()) return

      particles%np = np
      allocate(particles%x(np), particles%x_start(np))
      do p_i = 1, np
         particles%x(p_i) = x_left + (real(p_i, wp) - 0.5_wp)*length/np
      end do
      particles%x_start = particles%x

      allocate(particles%vol(np), source = length/np)
      allocate(particles%m(np), source = rho*(length/np))
      allocate(particles%vel(np), source = 0.0_wp)
      allocate(particles%c_affine(np), source = 0.0_wp)
      allocate(particles%eps(np, 6), source = 0.0_wp)
      allocate(particles%deps(np, 6), source = 0.0_wp)
      allocate(particles%sig(np, 6), source = 0.0_wp)
      allocate(particles%f_ext(np), source = 0.0_wp)
      allocate(particles%mat(np), source = 1)
   end subroutine create_particles_1d

   pure subroutine map_to_grid_1d(grid, particles, status)
      !! Phase 1 of a step: map particle mass, momentum, internal and external forces to the grid, and fold ghosts.
      !! Call solve_grid next (or add contact/drag forces to grid%f first).
      type(grid_1d_t),      intent(inout) :: grid
      type(particles_1d_t), intent(in)    :: particles
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem

      problem = particle_error(MPM_OUTSIDE_GRID, "map_to_grid", "is outside the grid before the step", &
                               is_outside(grid, particles))
      call report(problem, status)
      if (problem%failed()) return

      call p2g_transfer(grid, particles)
      call internal_force_1d(particles%x, particles%vol, particles%sig, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%f)
      call external_force(particles%x, particles%f_ext, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%f_ext)
      grid%f = grid%f + grid%f_ext
      call fold_ghosts(grid%ghost, grid%wall, grid%mirror, grid%is_fixed, grid%mass, grid%mom, grid%f)
   end subroutine map_to_grid_1d

   pure subroutine solve_grid_1d(grid, dt)
      !! Phase 2 of a step: update nodal accelerations and velocities, and mirror ghost nodes.
      !! Call map_to_particles next (or apply surface-contact velocity constraints to grid%vel first).
      type(grid_1d_t), intent(inout) :: grid
      real(wp),        intent(in)    :: dt     !! time step

      call update_grid(grid%nn, grid%mass, grid%mom, grid%f, dt, grid%is_fixed, grid%min_mass, grid%acc, grid%vel)
      call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%is_fixed, grid%acc, grid%vel)
   end subroutine solve_grid_1d

   pure subroutine map_to_particles_1d(grid, particles, dt, scheme, flip_fraction, status)
      !! Phase 3 of a step: update particle velocities, strains, volumes and positions from the solved grid.
      !! The caller must then update particles%sig from particles%deps with its material model.
      type(grid_1d_t),      intent(inout) :: grid
      type(particles_1d_t), intent(inout) :: particles
      real(wp),     intent(in) :: dt             !! time step
      character(*), intent(in) :: scheme         !! "usl" or "musl"
      real(wp),     intent(in) :: flip_fraction  !! 0 = PIC, 1 = FLIP
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem

      if (scheme /= "usl" .and. scheme /= "musl") then
         problem = input_error("map_to_particles", "scheme must be usl or musl")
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
         call fold_ghosts(grid%ghost, grid%wall, grid%mirror, grid%is_fixed, grid%mass, grid%mom, grid%f_ext)
         call update_grid(grid%nn, grid%mass, grid%mom, grid%f_ext, dt, grid%is_fixed, grid%min_mass, &
                          grid%acc_work, grid%vel_strain)
         call mirror_ghosts(grid%ghost, grid%wall, grid%mirror, grid%is_fixed, grid%acc_work, grid%vel_strain)
      end select

      ! Strain before move, so the gradients are at the old positions
      call update_strain_1d(particles%x, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%vel_strain, dt, &
                            particles%deps, particles%eps, particles%vol)

      call move_particles(grid%x_node_1, grid%h, grid%nn, grid%basis, grid%vel, dt, particles%x)

      problem = particle_error(MPM_OUTSIDE_GRID, "map_to_particles", "left the grid", is_outside(grid, particles))
      call report(problem, status)
   end subroutine map_to_particles_1d

   pure subroutine p2g_transfer(grid, particles)
      !! Dispatch particle-to-grid mass/momentum transfer to plain-array kernels once per step.
      type(grid_1d_t),      intent(inout) :: grid
      type(particles_1d_t), intent(in)    :: particles

      select case (grid%transfer)
      case (TRANSFER_APIC)
         call particles_to_grid_apic(particles%x, particles%m, particles%vel, particles%c_affine, &
                                     grid%x_node_1, grid%h, grid%nn, grid%basis, grid%mass, grid%mom)
      case default
         call particles_to_grid(particles%x, particles%m, particles%vel, grid%x_node_1, grid%h, grid%nn, grid%basis, &
                                grid%mass, grid%mom)
      end select
   end subroutine p2g_transfer

   pure subroutine g2p_velocity(grid, particles, dt, flip_fraction)
      !! Dispatch grid-to-particle velocity update to plain-array kernels once per step.
      type(grid_1d_t),      intent(in)    :: grid
      type(particles_1d_t), intent(inout) :: particles
      real(wp),             intent(in)    :: dt
      real(wp),             intent(in)    :: flip_fraction

      select case (grid%transfer)
      case (TRANSFER_APIC)
         call apic_velocity(particles%x, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%vel, &
                            particles%vel, particles%c_affine)
      case default
         call update_particle_velocity(particles%x, grid%x_node_1, grid%h, grid%nn, grid%basis, grid%vel, &
                                       grid%acc, dt, flip_fraction, particles%vel)
      end select
   end subroutine g2p_velocity

   pure function is_outside(grid, particles) result(outside)
      !! True for every particle that is not in the domain.
      type(grid_1d_t),      intent(in) :: grid
      type(particles_1d_t), intent(in) :: particles
      logical, allocatable :: outside(:)   ! allocated, because many particles would not fit on the stack
      integer :: p_i

      allocate(outside(particles%np))
      do concurrent (p_i = 1:particles%np)
         outside(p_i) = .not. is_inside(particles%x(p_i), grid%x_min, grid%x_max)
      end do
   end function is_outside

end module mod_mpm_model_1d
