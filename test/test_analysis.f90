! Tests for the numbers taken from a run: energies, centre of mass, and which steps are kept for an animation.
module test_analysis
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, kinetic_energy, elastic_energy, centre_of_mass, frames_2d_t, create_frames, record_frame, film_particles
   implicit none
   private
   public :: collect_analysis

   real(wp), parameter :: tol = 1.0e-12_wp

contains

   subroutine collect_analysis(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("kinetic energy and centre of mass, by hand", test_energy_centre), &
         new_unittest("elastic energy, pull and shear", test_elastic_energy), &
         new_unittest("frames, evenly spaced, first and last step included", test_frames), &
         new_unittest("film, a whole web page with every picture", test_film), &
         new_unittest("frames, fewer steps than pictures", test_short_run)]
   end subroutine collect_analysis

   subroutine test_energy_centre(error)
      !! Masses 1 and 3. Speeds 5 (3, 4) and 1: energy 12.5 + 1.5. Centre three quarters of the way to the second.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: m(2) = [1.0_wp, 3.0_wp]
      real(wp), parameter :: vel(2, 2) = reshape([3.0_wp, 4.0_wp, 0.0_wp, -1.0_wp], [2, 2])
      real(wp), parameter :: x(2, 2) = reshape([0.0_wp, 0.0_wp, 4.0_wp, 8.0_wp], [2, 2])

      call check(error, abs(kinetic_energy(m, vel) - 14.0_wp) < tol, "wrong energy in 2D")
      if (allocated(error)) return
      call check(error, abs(kinetic_energy(m, [5.0_wp, 1.0_wp]) - 14.0_wp) < tol, "wrong energy in 1D")
      if (allocated(error)) return
      call check(error, all(abs(centre_of_mass(m, x) - [3.0_wp, 6.0_wp]) < tol), "wrong centre in 2D")
      if (allocated(error)) return
      call check(error, abs(centre_of_mass(m, x(1, :)) - 3.0_wp) < tol, "wrong centre in 1D")
   end subroutine test_energy_centre

   subroutine test_elastic_energy(error)
      !! Pulled in one direction: sig**2/(2 E). Sheared: tau**2/(2 G), with G = E/(2 (1 + nu)). Volumes 2 and 3.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: young = 10.0_wp, poisson = 0.25_wp
      real(wp) :: sig(6, 2)

      sig = 0.0_wp
      sig(2, 1) = 4.0_wp
      sig(4, 2) = 2.0_wp
      call check(error, abs(elastic_energy(sig, [2.0_wp, 3.0_wp], young, poisson) - (2*0.8_wp + 3*0.5_wp)) < tol)
   end subroutine test_elastic_energy

   subroutine test_frames(error)
      !! 100 steps and 4 pictures after the first: steps 0, 25, 50, 75 and 100.
      type(error_type), allocatable, intent(out) :: error
      type(frames_2d_t) :: frames

      call run(frames, n_steps=100, n_frames=4)
      call check(error, frames%next, 5, "wrong number of pictures")
      if (allocated(error)) return
      call check(error, all(abs(frames%time - [0.0_wp, 25.0_wp, 50.0_wp, 75.0_wp, 100.0_wp]) < tol), "wrong steps")
      if (allocated(error)) return
      call check(error, all(abs(frames%x(2, 3, :) - frames%time) < tol) .and. &
                 all(abs(frames%values(1, :) + frames%time) < tol), "a picture does not hold the state of its step")
   end subroutine test_frames

   subroutine test_film(error)
      !! The file must be complete and hold the particles of all 5 pictures. How it looks is checked by eye.
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: filename = "output/test/film.html"
      type(frames_2d_t) :: frames
      character(:), allocatable :: text
      integer :: io, n

      call run(frames, n_steps=100, n_frames=4)
      call film_particles(filename, frames, [0.0_wp, 0.0_wp], [100.0_wp, 100.0_wp], "Test", particle_size=1.0_wp)
      open(newunit=io, file=filename, access="stream", form="unformatted", status="old", action="read")
      inquire(unit=io, size=n)
      allocate(character(n) :: text)
      read(io) text
      close(io)
      call check(error, index(text, "</html>") > 0 .and. index(text, "http://") + index(text, "https://") == 0, &
                 "the page is not complete, or needs the network")
      if (allocated(error)) return
      call check(error, index(text, "const positions") > 0 .and. index(text, "NaN") == 0, "no positions in the page")
      if (allocated(error)) return

      ! 401 pictures in one second: at most 60 may be in the file. A picture ends with a quote and a comma
      call run(frames, n_steps=400, n_frames=400)
      call film_particles(filename, frames, [0.0_wp, 0.0_wp], [400.0_wp, 400.0_wp], "Test", particle_size=1.0_wp, seconds=1.0_wp)
      open(newunit=io, file=filename, access="stream", form="unformatted", status="old", action="read")
      inquire(unit=io, size=n)
      deallocate(text)
      allocate(character(n) :: text)
      read(io) text
      close(io)
      text = text(index(text, "const positions"):index(text, "const colours"))
      n = count([(text(io:io+1) == '",', io = 1, len(text) - 1)])
      call check(error, n > 40 .and. n <= 60, "the film must have at most 60 pictures per second")
   end subroutine test_film

   subroutine test_short_run(error)
      type(error_type), allocatable, intent(out) :: error
      type(frames_2d_t) :: frames

      call run(frames, n_steps=3, n_frames=59)
      call check(error, frames%next == 4 .and. frames%n_frames == 3, "each step must be a picture, once")
   end subroutine test_short_run

   subroutine run(frames, n_steps, n_frames)
      !! A pretend run: at each step, every position is the step number and every value minus that.
      type(frames_2d_t), intent(out) :: frames
      integer, intent(in) :: n_steps, n_frames
      real(wp) :: x(2, 3), values(3)
      integer  :: step

      call create_frames(frames, 3, n_steps, n_frames)
      do step = 0, n_steps
         x      = step
         values = -step
         call record_frame(frames, step, real(step, wp), x, values)
      end do
   end subroutine run

end module test_analysis
