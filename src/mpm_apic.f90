! Affine Particle-In-Cell (APIC) transfers between particles and grid in 1D and 2D.
! Supported for BASIS_QUADRATIC and BASIS_CUBIC.
module mod_mpm_apic
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP, BASIS_QUADRATIC, BASIS_CUBIC
   use mod_mpm_shape, only: shape_functions, shape_functions_2d
   use mod_mpm_status, only: stop_program
   implicit none
   private
   public :: particles_to_grid_apic, apic_velocity
   public :: particles_to_grid_apic_1d, apic_velocity_1d
   public :: particles_to_grid_apic_2d, apic_velocity_2d

   interface particles_to_grid_apic
      module procedure particles_to_grid_apic_1d, particles_to_grid_apic_2d
   end interface particles_to_grid_apic

   interface apic_velocity
      module procedure apic_velocity_1d, apic_velocity_2d
   end interface apic_velocity

contains

   pure subroutine particles_to_grid_apic_1d(xp, mp, vp, c_affine, x_node_1, h, nn, basis, grid_mass, grid_mom)
      !! Map particle mass and affine momentum to a 1D grid (APIC P2G).
      !! Assumes every particle is inside the grid: check with is_inside first.
      real(wp), intent(in)  :: xp(:)          !! particle positions
      real(wp), intent(in)  :: mp(:)          !! particle masses
      real(wp), intent(in)  :: vp(:)          !! particle velocities
      real(wp), intent(in)  :: c_affine(:)    !! particle affine velocity gradients (np)
      real(wp), intent(in)  :: x_node_1       !! position of node 1
      real(wp), intent(in)  :: h              !! node spacing
      integer,  intent(in)  :: nn             !! number of nodes, ghosts included
      integer,  intent(in)  :: basis          !! BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(out) :: grid_mass(nn)  !! nodal mass
      real(wp), intent(out) :: grid_mom(nn)   !! nodal momentum

      ! TODO: map particle mass and affine momentum to the 1D grid
      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp
   end subroutine particles_to_grid_apic_1d

   pure subroutine apic_velocity_1d(xp, x_node_1, h, nn, basis, grid_vel, vp, c_affine)
      !! Update 1D particle velocities and affine velocity gradients from the grid (APIC G2P).
      real(wp), intent(in)  :: xp(:)         !! particle positions
      real(wp), intent(in)  :: x_node_1      !! position of node 1
      real(wp), intent(in)  :: h             !! node spacing
      integer,  intent(in)  :: nn            !! number of nodes, ghosts included
      integer,  intent(in)  :: basis         !! BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)  :: grid_vel(nn)  !! nodal velocity at the end of the step
      real(wp), intent(out) :: vp(:)         !! particle velocities
      real(wp), intent(out) :: c_affine(:)   !! particle affine velocity gradients (np)

      ! TODO: update particle velocity and affine velocity gradient from grid_vel
      vp       = 0.0_wp
      c_affine = 0.0_wp
   end subroutine apic_velocity_1d

   pure subroutine particles_to_grid_apic_2d(xp, mp, vp, c_affine, x_node_1, h, n_x, n_y, basis, grid_mass, grid_mom)
      !! Map particle mass and affine momentum to a 2D grid (APIC P2G).
      !! c_affine stores the 2x2 affine velocity matrix in column-major order: (c11, c21, c12, c22).
      !! Assumes every particle is inside the domain: check with is_inside first.
      real(wp), intent(in)  :: xp(:,:)               !! particle positions (np, 2)
      real(wp), intent(in)  :: mp(:)                 !! particle masses
      real(wp), intent(in)  :: vp(:,:)               !! particle velocities (np, 2)
      real(wp), intent(in)  :: c_affine(:,:)         !! particle affine velocity matrices (np, 4): [c11, c21, c12, c22]
      real(wp), intent(in)  :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)  :: h                     !! node spacing
      integer,  intent(in)  :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis                 !! BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(out) :: grid_mass(n_x*n_y)    !! nodal mass
      real(wp), intent(out) :: grid_mom(2, n_x*n_y)  !! nodal momentum

      ! TODO: map particle mass and affine momentum to the 2D grid
      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp
   end subroutine particles_to_grid_apic_2d

   pure subroutine apic_velocity_2d(xp, x_node_1, h, n_x, n_y, basis, grid_vel, vp, c_affine)
      !! Update 2D particle velocities and affine velocity matrices from the grid (APIC G2P).
      !! c_affine stores the 2x2 affine velocity matrix in column-major order: (c11, c21, c12, c22).
      real(wp), intent(in)  :: xp(:,:)               !! particle positions (np, 2)
      real(wp), intent(in)  :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)  :: h                     !! node spacing
      integer,  intent(in)  :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)  :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)  :: basis                 !! BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)  :: grid_vel(2, n_x*n_y)  !! nodal velocity at the end of the step
      real(wp), intent(out) :: vp(:,:)               !! particle velocities (np, 2)
      real(wp), intent(out) :: c_affine(:,:)         !! particle affine velocity matrices (np, 4): [c11, c21, c12, c22]

      ! TODO: update particle velocity and affine velocity matrix from grid_vel
      vp       = 0.0_wp
      c_affine = 0.0_wp
   end subroutine apic_velocity_2d

end module mod_mpm_apic
