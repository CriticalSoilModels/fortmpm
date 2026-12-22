! Working precision for the whole code. Change it here to try single precision.
module mod_mpm_kinds
   use, intrinsic :: iso_fortran_env, only: real32, real64
   implicit none
   private
   public :: wp

   integer, parameter :: wp = real64
end module mod_mpm_kinds
