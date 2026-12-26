! Constants shared by the whole code. Upper case, following critical-soil-models. The precision wp is in mpm_kinds.
module mod_mpm_constants
   implicit none
   private
   public :: BASIS_LINEAR, BASIS_QUADRATIC, MAX_SHP, N_GHOST

   ! Values of basis: which shape functions to use
   integer, parameter :: BASIS_LINEAR    = 1   !! 2 nodes per point
   integer, parameter :: BASIS_QUADRATIC = 2   !! 3 nodes per point

   ! Sizes, large enough for every basis up to cubic
   integer, parameter :: MAX_SHP = 4   !! most nodes a point can feel; size of the local shp arrays
   integer, parameter :: N_GHOST = 1   !! ghost nodes outside each end of the grid. Grid arrays run from 1 - N_GHOST to nn + N_GHOST
end module mod_mpm_constants
