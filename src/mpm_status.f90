! How fortMPM reports errors. This is the only place in fortMPM that stops the program.
!
! The routines a model calls (create_grid, map_to_grid, map_to_particles, update_stress, ...) take an optional argument,
! type(mpm_status_t) :: status. With it, the routine returns and the caller decides what to do:
!
!    call map_to_particles(grid, particles, dt, scheme, flip_fraction, status)
!    if (status%failed()) then
!       print '(a)', trim(status%message)
!       exit
!    end if
!
! Without it, the program stops with the same message.
!
! Inside a routine: make the error with input_error or particle_error, then hand it to report, once, at the end.
! Loops over particles only set integers. The message is made once, after the loop.
module mod_mpm_status
   implicit none
   private
   public :: mpm_status_t, MPM_OK, MPM_BAD_INPUT, MPM_OUTSIDE_GRID, MPM_STRESS_FAILED
   public :: input_error, particle_error, report, stop_program

   integer, parameter :: MPM_OK            = 0
   integer, parameter :: MPM_BAD_INPUT     = 1   !! an argument makes no sense; nothing was done
   integer, parameter :: MPM_OUTSIDE_GRID  = 2   !! particles are outside the grid, or their position is NaN
   integer, parameter :: MPM_STRESS_FAILED = 3   !! the material model failed for some particles

   type :: mpm_status_t
      integer :: code       = MPM_OK    !! one of the constants above
      integer :: n_failed   = 0         !! number of particles that failed
      integer :: p_first    = 0         !! the first of them, 0 if the error is not about particles
      character(len=200) :: message = ""   !! what went wrong and where, blank if nothing did
   contains
      procedure :: failed => status_failed
   end type mpm_status_t

contains

   pure logical function status_failed(self)
      class(mpm_status_t), intent(in) :: self
      status_failed = self%code /= MPM_OK
   end function status_failed

   pure function input_error(routine, what) result(problem)
      !! An argument that makes no sense.
      character(*), intent(in) :: routine   !! where it was found
      character(*), intent(in) :: what      !! what is wrong with it
      type(mpm_status_t) :: problem

      problem%code    = MPM_BAD_INPUT
      problem%message = routine//": "//what
   end function input_error

   pure function particle_error(code, routine, what, is_bad) result(problem)
      !! An error of single particles. No error if is_bad is false for all of them.
      integer,      intent(in) :: code
      character(*), intent(in) :: routine     !! where it was found
      character(*), intent(in) :: what        !! what happened to the first bad particle
      logical,      intent(in) :: is_bad(:)   !! one per particle
      type(mpm_status_t) :: problem

      integer :: p_i

      do p_i = 1, size(is_bad)
         if (.not. is_bad(p_i)) cycle
         problem%n_failed = problem%n_failed + 1
         if (problem%p_first == 0) problem%p_first = p_i
      end do
      if (problem%n_failed == 0) return

      problem%code = code
      write(problem%message, '(a, a, i0, a, a, a, i0, a)') routine, ": particle ", problem%p_first, " ", what, &
         " (", problem%n_failed, " in total)"
   end function particle_error

   pure subroutine report(problem, status)
      !! The end of a routine: gives the status to the caller, or stops if there is an error and nobody asked for it.
      type(mpm_status_t), intent(in) :: problem
      type(mpm_status_t), intent(out), optional :: status

      if (present(status)) then
         status = problem
      else if (problem%failed()) then
         call stop_program(problem%message)
      end if
   end subroutine report

   pure subroutine stop_program(message)
      !! For report, and for kernels without a status where going on would give wrong numbers.
      character(*), intent(in) :: message
      error stop trim(message)
   end subroutine stop_program

end module mod_mpm_status
