! Constants shared by the whole code. Upper case, following critical-soil-models. The precision wp is in mpm_kinds.
module mod_mpm_constants
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, MAX_SHP
   public :: GEOM_PLANE_STRAIN, GEOM_AXISYMMETRIC
   public :: VOL_NONE, VOL_CELL_CENTRE, VOL_CELL_AVERAGE
   public :: PI

   ! Values of basis: which shape functions to use
   integer, parameter :: BASIS_LINEAR    = 1   !! 2 nodes per point
   integer, parameter :: BASIS_QUADRATIC = 2   !! 3 nodes per point
   integer, parameter :: BASIS_CUBIC     = 3   !! 4 nodes per point

   ! Sizes, large enough for every basis up to cubic
   integer, parameter :: MAX_SHP = 4   !! most nodes a point can feel; size of the local shp arrays

   ! Values of geometry in 2D: what the out-of-plane direction 3 means
   integer, parameter :: GEOM_PLANE_STRAIN = 1   !! z is out of plane, unit thickness, deps_33 = 0
   integer, parameter :: GEOM_AXISYMMETRIC = 2   !! (r, z, theta), direction 1 is r > 0, direction 3 is hoop

   ! Values of vol_smooth: volumetric strain smoothing (B-bar) to relieve volumetric locking
   integer, parameter :: VOL_NONE         = 0   !! standard unsmoothed strain increment
   integer, parameter :: VOL_CELL_CENTRE  = 1   !! cell-centre B-bar (volumetric strain evaluated at cell centre)
   integer, parameter :: VOL_CELL_AVERAGE = 2   !! cell-averaged particle volumetric strain

   real(wp), parameter :: PI = acos(-1.0_wp)
end module mod_mpm_constants
