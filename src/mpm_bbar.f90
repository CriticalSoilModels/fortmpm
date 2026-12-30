! Volumetric locking mitigation (B-bar): cell-centre B-bar and volume-weighted cell-averaged smoothing.
!
! Both methods replace each particle's volumetric strain increment with a cell-constant value while
! leaving the deviatoric part and in-plane spin untouched.
module mod_mpm_bbar
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: MAX_SHP, GEOM_AXISYMMETRIC
   use mod_mpm_shape, only: shape_functions_2d
   use mod_mpm_strain, only: particle_strain_plane_strain, particle_strain_axisymmetric
   implicit none
   private
   public :: update_strain_plane_strain_bbar, update_strain_axisymmetric_bbar, apply_bbar_cell_average

contains

   pure subroutine particle_cell(x_p, x_min, h, n_cells, cell_x, cell_y)
      !! Clamped 1-based background cell indices (cell_x, cell_y) containing x_p.
      real(wp), intent(in)  :: x_p(2), x_min(2), h
      integer,  intent(in)  :: n_cells(2)
      integer,  intent(out) :: cell_x, cell_y

      cell_x = max(1, min(n_cells(1), floor((x_p(1) - x_min(1)) / h) + 1))
      cell_y = max(1, min(n_cells(2), floor((x_p(2) - x_min(2)) / h) + 1))
   end subroutine particle_cell

   pure subroutine update_strain_plane_strain_bbar(xp, x_node_1, x_min, h, n_x, n_y, n_cells, basis, grid_vel, dt, &
                                                   deps, eps, volp, domega)
      !! Plane-strain update with cell-centre B-bar volumetric smoothing (1 pass over particles).
      !! Computes the deviatoric strain and spin at each particle, and replaces the volumetric strain
      !! with the divergence evaluated at the centre of the particle's background cell.
      !! Note: non-symmetric on partially filled/boundary cells; kept temporarily for 3D testing and likely to be removed.
      real(wp), intent(in)    :: xp(:,:)               !! particle positions at the start of the step (np, 2)
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: x_min(2)              !! bottom-left corner of the domain
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row, ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column, ghosts included
      integer,  intent(in)    :: n_cells(2)            !! number of domain cells in x and y
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(out)   :: deps(:,:)             !! smoothed particle strain increments (np, 6)
      real(wp), intent(inout) :: eps(:,:)              !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)               !! particle volumes, per metre in z
      real(wp), intent(out)   :: domega(:)             !! angle each particle turns, radians, positive anticlockwise

      ! Local variables
      integer  :: p_i, a, n_node, cell_x, cell_y
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      real(wp) :: deps_11, deps_22, deps_12, domega_p, deps_vol_bar, deps_vol_shift, x_p(2), x_cell(2)

      do concurrent (p_i = 1:size(volp)) &
         local(a, n_node, cell_x, cell_y, node, shp, dshp, deps_11, deps_22, deps_12, domega_p, &
               deps_vol_bar, deps_vol_shift, x_p, x_cell)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call particle_strain_plane_strain(x_p, x_node_1, h, n_x, n_y, basis, grid_vel, dt, &
                                           deps_11, deps_22, deps_12, domega_p)

         call particle_cell(x_p, x_min, h, n_cells, cell_x, cell_y)
         x_cell(1) = x_min(1) + (real(cell_x, wp) - 0.5_wp) * h
         x_cell(2) = x_min(2) + (real(cell_y, wp) - 0.5_wp) * h
         call shape_functions_2d(x_cell, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         deps_vol_bar = 0.0_wp
         do a = 1, n_node
            deps_vol_bar = deps_vol_bar + dt * (dshp(1, a) * grid_vel(1, node(a)) + dshp(2, a) * grid_vel(2, node(a)))
         end do

         deps_vol_shift = 0.5_wp * (deps_vol_bar - (deps_11 + deps_22))
         deps_11 = deps_11 + deps_vol_shift
         deps_22 = deps_22 + deps_vol_shift

         deps(p_i, 1) = deps_11; deps(p_i, 2) = deps_22; deps(p_i, 3) = 0.0_wp
         deps(p_i, 4) = deps_12; deps(p_i, 5) = 0.0_wp;  deps(p_i, 6) = 0.0_wp
         domega(p_i)  = domega_p

         eps(p_i, 1) = eps(p_i, 1) + deps_11
         eps(p_i, 2) = eps(p_i, 2) + deps_22
         eps(p_i, 4) = eps(p_i, 4) + deps_12

         volp(p_i) = volp(p_i) * (1.0_wp + deps_vol_bar)
      end do
   end subroutine update_strain_plane_strain_bbar

   pure subroutine update_strain_axisymmetric_bbar(xp, x_node_1, x_min, h, n_x, n_y, n_cells, basis, grid_vel, dt, &
                                                   deps, eps, volp, domega)
      !! Axisymmetric strain update with cell-centre B-bar volumetric smoothing (1 pass over particles).
      !! Computes the deviatoric strain and spin at each particle, and replaces the volumetric strain
      !! with the axisymmetric divergence (including hoop term) evaluated at the cell centre.
      !! Note: non-symmetric on non-uniform/axisymmetric cells; kept temporarily for 3D testing and likely to be removed.
      real(wp), intent(in)    :: xp(:,:)               !! particle positions at the start of the step (np, 2): r > 0, z
      real(wp), intent(in)    :: x_node_1(2)           !! position of node 1
      real(wp), intent(in)    :: x_min(2)              !! bottom-left corner of the domain
      real(wp), intent(in)    :: h                     !! node spacing
      integer,  intent(in)    :: n_x                   !! nodes in a row (r), ghosts included
      integer,  intent(in)    :: n_y                   !! nodes in a column (z), ghosts included
      integer,  intent(in)    :: n_cells(2)            !! number of domain cells in r and z
      integer,  intent(in)    :: basis                 !! shape functions: BASIS_LINEAR, BASIS_QUADRATIC or BASIS_CUBIC
      real(wp), intent(in)    :: grid_vel(2, n_x*n_y)  !! nodal velocity (r, z)
      real(wp), intent(in)    :: dt                    !! time step
      real(wp), intent(out)   :: deps(:,:)             !! smoothed particle strain increments (np, 6)
      real(wp), intent(inout) :: eps(:,:)              !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)               !! particle ring volumes
      real(wp), intent(out)   :: domega(:)             !! angle each particle turns in the r-z plane, radians

      ! Local variables
      integer  :: p_i, a, n_node, cell_x, cell_y
      integer  :: node(MAX_SHP**2)
      real(wp) :: shp(MAX_SHP**2), dshp(2, MAX_SHP**2)
      real(wp) :: deps_11, deps_22, deps_33, deps_12, domega_p, deps_vol_bar, deps_vol_shift, x_p(2), x_cell(2)

      do concurrent (p_i = 1:size(volp)) &
         local(a, n_node, cell_x, cell_y, node, shp, dshp, deps_11, deps_22, deps_33, deps_12, domega_p, &
               deps_vol_bar, deps_vol_shift, x_p, x_cell)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call particle_strain_axisymmetric(x_p, x_node_1, h, n_x, n_y, basis, grid_vel, dt, &
                                           deps_11, deps_22, deps_33, deps_12, domega_p)

         call particle_cell(x_p, x_min, h, n_cells, cell_x, cell_y)
         x_cell(1) = x_min(1) + (real(cell_x, wp) - 0.5_wp) * h
         x_cell(2) = x_min(2) + (real(cell_y, wp) - 0.5_wp) * h
         call shape_functions_2d(x_cell, x_node_1, h, n_x, n_y, basis, n_node, node, shp, dshp)

         deps_vol_bar = 0.0_wp
         do a = 1, n_node
            deps_vol_bar = deps_vol_bar + dt * (dshp(1, a) * grid_vel(1, node(a)) + dshp(2, a) * grid_vel(2, node(a)) &
                                                + (shp(a) / x_cell(1)) * grid_vel(1, node(a)))
         end do

         deps_vol_shift = (deps_vol_bar - (deps_11 + deps_22 + deps_33)) / 3.0_wp
         deps_11 = deps_11 + deps_vol_shift
         deps_22 = deps_22 + deps_vol_shift
         deps_33 = deps_33 + deps_vol_shift

         deps(p_i, 1) = deps_11; deps(p_i, 2) = deps_22; deps(p_i, 3) = deps_33
         deps(p_i, 4) = deps_12; deps(p_i, 5) = 0.0_wp;  deps(p_i, 6) = 0.0_wp
         domega(p_i)  = domega_p

         eps(p_i, 1) = eps(p_i, 1) + deps_11
         eps(p_i, 2) = eps(p_i, 2) + deps_22
         eps(p_i, 3) = eps(p_i, 3) + deps_33
         eps(p_i, 4) = eps(p_i, 4) + deps_12

         volp(p_i) = volp(p_i) * (1.0_wp + deps_vol_bar)
      end do
   end subroutine update_strain_axisymmetric_bbar

   pure subroutine apply_bbar_cell_average(xp, x_min, h, n_cells, geometry, deps, eps, volp)
      !! Volume-weighted cell-averaged B-bar to relieve volumetric locking (always symmetric PSD).
      !! Replaces each particle's volumetric strain increment with the volume-weighted average
      !! over its background cell, preserving the deviatoric part and updating eps and volp.
      real(wp), intent(in)    :: xp(:,:)      !! particle positions at the start of the step (np, 2)
      real(wp), intent(in)    :: x_min(2)     !! bottom-left corner of the domain
      real(wp), intent(in)    :: h            !! cell size
      integer,  intent(in)    :: n_cells(2)   !! number of domain cells in x and y
      integer,  intent(in)    :: geometry     !! GEOM_PLANE_STRAIN or GEOM_AXISYMMETRIC
      real(wp), intent(inout) :: deps(:,:)    !! particle strain increments (np, 6)
      real(wp), intent(inout) :: eps(:,:)     !! particle total strains (np, 6)
      real(wp), intent(inout) :: volp(:)      !! particle volumes (already updated by unsmoothed deps)

      ! Local variables
      integer  :: p_i, cell_x, cell_y, cell_id, n_cells_total
      real(wp) :: hoop_weight, inv_n_normal, deps_vol, vol_start, deps_vol_bar, deps_vol_shift, x_p(2)
      real(wp), allocatable :: cell_vol(:), cell_vol_deps(:)

      n_cells_total = n_cells(1) * n_cells(2)
      allocate(cell_vol(n_cells_total), source = 0.0_wp)
      allocate(cell_vol_deps(n_cells_total), source = 0.0_wp)

      hoop_weight  = merge(1.0_wp, 0.0_wp, geometry == GEOM_AXISYMMETRIC)
      inv_n_normal = merge(1.0_wp / 3.0_wp, 0.5_wp, geometry == GEOM_AXISYMMETRIC)

      ! Pass 1: accumulate start-of-step volume and volume-weighted volumetric strain per cell
      do concurrent (p_i = 1:size(volp)) local(cell_x, cell_y, cell_id, deps_vol, vol_start, x_p) &
         reduce(+: cell_vol, cell_vol_deps)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call particle_cell(x_p, x_min, h, n_cells, cell_x, cell_y)
         cell_id = (cell_y - 1) * n_cells(1) + cell_x

         deps_vol  = deps(p_i, 1) + deps(p_i, 2) + hoop_weight * deps(p_i, 3)
         vol_start = volp(p_i) / (1.0_wp + deps_vol)

         cell_vol(cell_id)      = cell_vol(cell_id)      + vol_start
         cell_vol_deps(cell_id) = cell_vol_deps(cell_id) + vol_start * deps_vol
      end do

      do concurrent (cell_id = 1:n_cells_total)
         if (cell_vol(cell_id) > 0.0_wp) cell_vol_deps(cell_id) = cell_vol_deps(cell_id) / cell_vol(cell_id)
      end do

      ! Pass 2: replace each particle's volumetric part with its cell average, keeping deviatoric intact
      do concurrent (p_i = 1:size(volp)) local(cell_x, cell_y, cell_id, deps_vol, vol_start, deps_vol_bar, deps_vol_shift, x_p)
         x_p(1) = xp(p_i, 1); x_p(2) = xp(p_i, 2)
         call particle_cell(x_p, x_min, h, n_cells, cell_x, cell_y)
         cell_id = (cell_y - 1) * n_cells(1) + cell_x

         deps_vol       = deps(p_i, 1) + deps(p_i, 2) + hoop_weight * deps(p_i, 3)
         vol_start      = volp(p_i) / (1.0_wp + deps_vol)
         deps_vol_bar   = cell_vol_deps(cell_id)
         deps_vol_shift = inv_n_normal * (deps_vol_bar - deps_vol)

         deps(p_i, 1) = deps(p_i, 1) + deps_vol_shift
         deps(p_i, 2) = deps(p_i, 2) + deps_vol_shift
         deps(p_i, 3) = deps(p_i, 3) + hoop_weight * deps_vol_shift

         eps(p_i, 1)  = eps(p_i, 1) + deps_vol_shift
         eps(p_i, 2)  = eps(p_i, 2) + deps_vol_shift
         eps(p_i, 3)  = eps(p_i, 3) + hoop_weight * deps_vol_shift

         volp(p_i)    = vol_start * (1.0_wp + deps_vol_bar)
      end do
   end subroutine apply_bbar_cell_average

end module mod_mpm_bbar
