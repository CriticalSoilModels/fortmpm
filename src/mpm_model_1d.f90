! Set-up and time step shared by every 1D model, so that a model script only holds what is specific to it.
!
! The types only bundle the plain arrays. The kernels (P2G, forces, G2P) still take plain arrays and do not
! know about them.
module mod_mpm_model_1d
   use mod_mpm_kinds, only: wp
   use mod_mpm_shape, only: is_inside, quadratic
   use mod_mpm_transfer, only: particles_to_grid
   use mod_mpm_force, only: internal_force, external_force
   use mod_mpm_grid, only: update_grid
   use mod_mpm_g2p, only: update_particle_velocity, update_strain, move_particles
   implicit none
   private
   public :: grid_1d, particles_1d
   public :: create_grid, create_particles, step_motion

   type :: grid_1d
      !! Uniform grid: node j is at x0 + (j - 1)*h.
      real(wp) :: x0                         !! position of node 1
      real(wp) :: h                          !! node spacing
      integer  :: nn                         !! number of nodes
      integer  :: basis                      !! shape functions: linear or quadratic
      real(wp) :: min_mass = 1.0e-10_wp      !! nodes at or below this mass count as empty
      logical,  allocatable :: is_fixed(:)   !! true where the node is held still
      real(wp), allocatable :: mass(:)       !! nodal mass
      real(wp), allocatable :: mom(:)        !! nodal momentum
      real(wp), allocatable :: f(:)          !! total nodal force, internal plus external
      real(wp), allocatable :: acc(:)        !! nodal acceleration
      real(wp), allocatable :: vel(:)        !! nodal velocity at the end of the step
   end type grid_1d

   type :: particles_1d
      integer :: np                          !! number of particles
      real(wp), allocatable :: x(:)          !! positions
      real(wp), allocatable :: x_start(:)    !! positions at the start of the run
      real(wp), allocatable :: m(:)          !! masses
      real(wp), allocatable :: v(:)          !! velocities
      real(wp), allocatable :: vol(:)        !! volumes, for a unit cross-section
      real(wp), allocatable :: eps(:)        !! total strains, tension positive
      real(wp), allocatable :: deps(:)       !! strain increments of the last step
      real(wp), allocatable :: sig(:)        !! stresses, tension positive
      real(wp), allocatable :: f_ext(:)      !! external forces, positive along +x
   end type particles_1d

contains

   pure subroutine create_grid(grid, x0, h, n_cells, basis)
      !! Uniform grid of n_cells cells starting at x0, with every node free and every field zero.
      type(grid_1d), intent(out) :: grid
      real(wp), intent(in) :: x0       !! position of node 1
      real(wp), intent(in) :: h        !! node spacing
      integer,  intent(in) :: n_cells  !! number of cells, one less than the number of nodes
      integer,  intent(in) :: basis    !! shape functions: linear or quadratic

      grid%x0 = x0
      grid%h  = h
      grid%nn = n_cells + 1
      grid%basis = basis

      allocate(grid%is_fixed(grid%nn), source = .false.)
      allocate(grid%mass(grid%nn), source = 0.0_wp)
      allocate(grid%mom(grid%nn), source = 0.0_wp)
      allocate(grid%f(grid%nn), source = 0.0_wp)
      allocate(grid%acc(grid%nn), source = 0.0_wp)
      allocate(grid%vel(grid%nn), source = 0.0_wp)
   end subroutine create_grid

   pure subroutine create_particles(particles, x_left, length, np, rho)
      !! Fills the piece from x_left to x_left + length with np equal particles, each at the centre of its share.
      !! They start at rest, free of stress and with no external force: set particles%v, particles%sig or
      !! particles%f_ext afterwards to change that.
      type(particles_1d), intent(out) :: particles
      real(wp), intent(in) :: x_left  !! left end of the piece
      real(wp), intent(in) :: length  !! its length
      integer,  intent(in) :: np      !! number of particles: cells filled times particles per cell
      real(wp), intent(in) :: rho     !! density

      integer :: p_i

      particles%np = np
      allocate(particles%x(np), particles%x_start(np))
      do p_i = 1, np
         particles%x(p_i) = x_left + (real(p_i, wp) - 0.5_wp)*length/np
      end do
      particles%x_start = particles%x

      allocate(particles%vol(np), source = length/np)
      allocate(particles%m(np), source = rho*(length/np))
      allocate(particles%v(np), source = 0.0_wp)
      allocate(particles%eps(np), source = 0.0_wp)
      allocate(particles%deps(np), source = 0.0_wp)
      allocate(particles%sig(np), source = 0.0_wp)
      allocate(particles%f_ext(np), source = 0.0_wp)
   end subroutine create_particles

   subroutine step_motion(grid, particles, dt, scheme, flip_fraction)
      !! One time step of everything except the stress: velocities, strains, volumes and positions.
      !! The caller must then update particles%sig from particles%deps, with its own material model.
      !!
      !! External force: particles%f_ext is applied as it stands, so set it once for a constant load, or before each
      !! call for one that changes. Gravity is particles%f_ext = -particles%m*9.81 with x pointing up.
      !!
      !! USL:  P2G, force, grid update, particle velocity, strain, move.
      !! MUSL: the same, but the strain uses the new particle velocities mapped back to the grid (a second P2G).
      !!       The move still uses the grid velocity from the grid update.
      type(grid_1d),      intent(inout) :: grid
      type(particles_1d), intent(inout) :: particles
      real(wp),     intent(in) :: dt             !! time step
      character(*), intent(in) :: scheme         !! "usl" or "musl"
      real(wp),     intent(in) :: flip_fraction  !! 0 = PIC, 1 = FLIP

      ! Local variables
      real(wp) :: vel_strain(grid%nn)                   ! grid velocity used for the strain
      real(wp) :: f_ext(grid%nn)                        ! nodal external force
      real(wp) :: zero_f(grid%nn), acc_unused(grid%nn)  ! for the second P2G of MUSL
      integer  :: p_i, n_id

      ! Until the walls are treated, a quadratic particle needs all three of its nodes on the grid
      if (grid%basis == quadratic) then
         do p_i = 1, particles%np
            n_id = nint((particles%x(p_i) - grid%x0)/grid%h)
            if (n_id < 1 .or. n_id + 2 > grid%nn) error stop "quadratic: a particle is within half a cell of a wall"
         end do
      end if

      call particles_to_grid(particles%x, particles%m, particles%v, grid%x0, grid%h, grid%nn, grid%basis, &
                             grid%mass, grid%mom)

      call internal_force(particles%x, particles%vol, particles%sig, grid%x0, grid%h, grid%nn, grid%basis, grid%f)
      call external_force(particles%x, particles%f_ext, grid%x0, grid%h, grid%nn, grid%basis, f_ext)
      grid%f = grid%f + f_ext

      call update_grid(grid%mass, grid%mom, grid%f, dt, grid%is_fixed, grid%min_mass, grid%acc, grid%vel)

      call update_particle_velocity(particles%x, grid%x0, grid%h, grid%nn, grid%basis, grid%vel, &
                                    grid%acc, dt, flip_fraction, particles%v)

      select case (scheme)
      case ("usl")
         vel_strain = grid%vel
      case ("musl")
         ! update_grid with zero force gives momentum/mass, with fixed and empty nodes zeroed
         zero_f = 0.0_wp
         call particles_to_grid(particles%x, particles%m, particles%v, grid%x0, grid%h, grid%nn, grid%basis, &
                                grid%mass, grid%mom)
         call update_grid(grid%mass, grid%mom, zero_f, dt, grid%is_fixed, grid%min_mass, acc_unused, vel_strain)
      case default
         error stop "scheme must be usl or musl"
      end select

      ! Strain before move, so the gradients are at the old positions
      call update_strain(particles%x, grid%x0, grid%h, grid%nn, grid%basis, vel_strain, dt, &
                         particles%deps, particles%eps, particles%vol)

      call move_particles(grid%x0, grid%h, grid%nn, grid%basis, grid%vel, dt, particles%x)

      do p_i = 1, particles%np
         if (.not. is_inside(particles%x(p_i), grid%x0, grid%h, grid%nn)) error stop "a particle left the grid"
      end do
   end subroutine step_motion

end module mod_mpm_model_1d
