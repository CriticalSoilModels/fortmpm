! Constants shared by the whole code. Upper case, following critical-soil-models. The precision wp is in mpm_kinds.
module mod_mpm_constants
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, MAX_SHP
   public :: GEOM_PLANE_STRAIN, GEOM_AXISYMMETRIC
   public :: BBAR_NONE, BBAR_CELL_CENTRE, BBAR_CELL_AVERAGE
   public :: TRANSFER_PIC_FLIP, TRANSFER_APIC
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

   ! Values of bbar: cell-local B-bar volumetric locking mitigation
   integer, parameter :: BBAR_NONE         = 0   !! standard unsmoothed strain increment
   integer, parameter :: BBAR_CELL_CENTRE  = 1   !! cell-centre B-bar (kept temporarily for comparison/3D; likely remove later)
   integer, parameter :: BBAR_CELL_AVERAGE = 2   !! volume-weighted cell-averaged B-bar (symmetric PSD on all cells/bases)

   ! Values of transfer: particle-grid velocity/momentum transfer scheme
   integer, parameter :: TRANSFER_PIC_FLIP = 1   !! standard PIC/FLIP momentum transfer
   integer, parameter :: TRANSFER_APIC     = 2   !! Affine Particle-In-Cell (Quadratic/Cubic B-splines)

   real(wp), parameter :: PI = acos(-1.0_wp)
end module mod_mpm_constants
