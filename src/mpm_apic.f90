! Affine Particle-In-Cell (APIC) transfers between particles and grid in 1D and 2D.
! Supported for BASIS_QUADRATIC (D_p = h^2/4 I) and BASIS_CUBIC (D_p = h^2/3 I).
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

   pure real(wp) function apic_inv_d(basis, h) result(inv_d)
      !! Inverse of the scalar B-spline inertia factor D_p on a uniform grid of spacing h.
      integer,  intent(in) :: basis  !! BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in) :: h      !! node spacing

      select case (basis)
      case (BASIS_QUADRATIC)
         inv_d = 4.0_wp / h**2
      case (BASIS_CUBIC)
         inv_d = 3.0_wp / h**2
      case default
         inv_d = 0.0_wp
         call stop_program("apic_inv_d: APIC requires BASIS_QUADRATIC or BASIS_CUBIC")
      end select
   end function apic_inv_d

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

      integer  :: p_i, a, n_id, n_shp, node_i
      real(wp) :: shp(MAX_SHP), dshp_by_dx(MAX_SHP), dx, w, x_p, v_p, c_p

      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp

      do concurrent (p_i = 1:size(mp)) local(a, n_id, n_shp, node_i, shp, dshp_by_dx, dx, w, x_p, v_p, c_p) &
         reduce(+: grid_mass, grid_mom)
         x_p = xp(p_i)
         v_p = vp(p_i)
         c_p = c_affine(p_i)
         call shape_functions(x_p, x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         do a = 1, n_shp
            node_i = n_id + a - 1
            dx = x_node_1 + real(node_i - 1, wp) * h - x_p
            w  = shp(a) * mp(p_i)
            grid_mass(node_i) = grid_mass(node_i) + w
            grid_mom(node_i)  = grid_mom(node_i)  + w * (v_p + c_p * dx)
         end do
      end do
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

      integer  :: p_i, a, n_id, n_shp, node_i
      real(wp) :: shp(MAX_SHP), dshp_by_dx(MAX_SHP), dx, inv_d, x_p, vx, bp, w_vel

      inv_d = apic_inv_d(basis, h)

      do concurrent (p_i = 1:size(xp)) local(a, n_id, n_shp, node_i, shp, dshp_by_dx, dx, x_p, vx, bp, w_vel)
         x_p = xp(p_i)
         call shape_functions(x_p, x_node_1, h, nn, basis, n_shp, n_id, shp, dshp_by_dx)

         vx = 0.0_wp
         bp = 0.0_wp
         do a = 1, n_shp
            node_i = n_id + a - 1
            dx     = x_node_1 + real(node_i - 1, wp) * h - x_p
            w_vel  = shp(a) * grid_vel(node_i)
            vx     = vx + w_vel
            bp     = bp + w_vel * dx
         end do
         vp(p_i)       = vx
         c_affine(p_i) = inv_d * bp
      end do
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

      integer  :: p_i, a, n_node, col, row, node_i
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)
      real(wp) :: vx, vy, c11, c21, c12, c22, dx, dy, w

      grid_mass = 0.0_wp
      grid_mom  = 0.0_wp

      do concurrent (p_i = 1:size(mp)) local(a, n_node, col, row, node_i, node, shp, dshp, x_p, &
         vx, vy, c11, c21, c12, c22, dx, dy, w) reduce(+: grid_mass, grid_mom)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         vx  = vp(p_i, 1);       vy  = vp(p_i, 2)
         c11 = c_affine(p_i, 1); c21 = c_affine(p_i, 2)
         c12 = c_affine(p_i, 3); c22 = c_affine(p_i, 4)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         do a = 1, n_node
            node_i = node(a)
            col    = mod(node_i - 1, n_x) + 1
            row    = (node_i - 1) / n_x + 1
            dx     = x_node_1(1) + real(col - 1, wp) * h - x_p(1)
            dy     = x_node_1(2) + real(row - 1, wp) * h - x_p(2)
            w      = shp(a) * mp(p_i)
            grid_mass(node_i)   = grid_mass(node_i)   + w
            grid_mom(1, node_i) = grid_mom(1, node_i) + w * (vx + c11 * dx + c12 * dy)
            grid_mom(2, node_i) = grid_mom(2, node_i) + w * (vy + c21 * dx + c22 * dy)
         end do
      end do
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

      integer  :: p_i, a, n_node, col, row, node_i
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2), x_p(2)
      real(wp) :: inv_d, dx, dy, vi_x, vi_y, w_vx, w_vy
      real(wp) :: vx, vy, b11, b21, b12, b22

      inv_d = apic_inv_d(basis, h)

      do concurrent (p_i = 1:size(xp, 1)) local(a, n_node, col, row, node_i, node, shp, dshp, x_p, &
         dx, dy, vi_x, vi_y, w_vx, w_vy, vx, vy, b11, b21, b12, b22)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call shape_functions_2d(x_p, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         vx  = 0.0_wp; vy  = 0.0_wp
         b11 = 0.0_wp; b21 = 0.0_wp
         b12 = 0.0_wp; b22 = 0.0_wp
         do a = 1, n_node
            node_i = node(a)
            col    = mod(node_i - 1, n_x) + 1
            row    = (node_i - 1) / n_x + 1
            dx     = x_node_1(1) + real(col - 1, wp) * h - x_p(1)
            dy     = x_node_1(2) + real(row - 1, wp) * h - x_p(2)
            vi_x   = grid_vel(1, node_i)
            vi_y   = grid_vel(2, node_i)
            w_vx   = shp(a) * vi_x
            w_vy   = shp(a) * vi_y
            vx     = vx  + w_vx
            vy     = vy  + w_vy
            b11    = b11 + w_vx * dx
            b21    = b21 + w_vy * dx
            b12    = b12 + w_vx * dy
            b22    = b22 + w_vy * dy
         end do
         vp(p_i, 1)       = vx
         vp(p_i, 2)       = vy
         c_affine(p_i, 1) = inv_d * b11
         c_affine(p_i, 2) = inv_d * b21
         c_affine(p_i, 3) = inv_d * b12
         c_affine(p_i, 4) = inv_d * b22
      end do
   end subroutine apic_velocity_2d

end module mod_mpm_apic
