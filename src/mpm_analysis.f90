! Numbers taken from a run: energies, centre of mass, pictures kept for an animation, and CSV files. No plotting: that is
! in mpm_plot.f90.
module mod_mpm_analysis
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: kinetic_energy, elastic_energy, centre_of_mass
   public :: frames_2d_t, create_frames, record_frame
   public :: make_folder, write_csv

   ! Generic: vel(:) or x(:) picks the 1D version, vel(:,:) or x(:,:) the 2D one

   interface kinetic_energy
      module procedure kinetic_energy_1d, kinetic_energy_2d
   end interface kinetic_energy

   interface centre_of_mass
      module procedure centre_of_mass_1d, centre_of_mass_2d
   end interface centre_of_mass

   integer, parameter, public :: MAX_FPS = 60   !! no film shows more pictures per second

   type :: frames_2d_t
      !! States of the particles at evenly spaced steps, for an animation. Picture 0 is the start of the run.
      integer :: n_steps                        !! steps in the run
      integer :: n_frames                       !! pictures after the first one
      integer :: next                           !! number of the picture to store next
      real(wp), allocatable :: time(:)          !! (0:n_frames)
      real(wp), allocatable :: x(:,:,:)         !! positions (2, np, 0:n_frames)
      real(wp), allocatable :: values(:,:)      !! one number per particle, for its colour (np, 0:n_frames)
   end type frames_2d_t

contains

   pure function kinetic_energy_1d(m, vel) result(energy)
      !! Sum of m v**2/2 over the particles.
      real(wp), intent(in) :: m(:)     !! particle masses
      real(wp), intent(in) :: vel(:)   !! particle velocities
      real(wp) :: energy

      energy = 0.5_wp * sum(m * vel**2)
   end function kinetic_energy_1d

   pure function kinetic_energy_2d(m, vel) result(energy)
      !! Sum of m |v|**2/2 over the particles.
      real(wp), intent(in) :: m(:)       !! particle masses
      real(wp), intent(in) :: vel(:,:)   !! particle velocities (2, np)
      real(wp) :: energy

      energy = 0.5_wp * sum(m * (vel(1, :)**2 + vel(2, :)**2))
   end function kinetic_energy_2d

   pure function elastic_energy(sig, vol, young, poisson) result(energy)
      !! Energy stored in linear elastic particles, from their stress. Not for soil that yields.
      real(wp), intent(in) :: sig(:,:)         !! stresses (6, np)
      real(wp), intent(in) :: vol(:)           !! volumes (np)
      real(wp), intent(in) :: young, poisson   !! Young's modulus and Poisson's ratio
      real(wp) :: energy
      integer  :: p_i

      energy = 0.0_wp
      do concurrent (p_i = 1:size(vol)) reduce(+: energy)
         energy = energy + vol(p_i)*((1 + poisson)*(sum(sig(1:3, p_i)**2) + 2*sum(sig(4:6, p_i)**2)) &
                                     - poisson*sum(sig(1:3, p_i))**2)/(2*young)
      end do
   end function elastic_energy

   pure function centre_of_mass_1d(m, x) result(centre)
      real(wp), intent(in) :: m(:)   !! particle masses
      real(wp), intent(in) :: x(:)   !! particle positions
      real(wp) :: centre

      centre = sum(m * x) / sum(m)
   end function centre_of_mass_1d

   pure function centre_of_mass_2d(m, x) result(centre)
      real(wp), intent(in) :: m(:)     !! particle masses
      real(wp), intent(in) :: x(:,:)   !! particle positions (2, np)
      real(wp) :: centre(2)

      centre = matmul(x, m) / sum(m)
   end function centre_of_mass_2d

   pure subroutine create_frames(frames, np, n_steps, n_frames)
      !! Room for the pictures. Then call record_frame at step 0 and after every step.
      type(frames_2d_t), intent(out) :: frames
      integer, intent(in) :: np                   !! number of particles
      integer, intent(in) :: n_steps              !! steps in the run
      integer, intent(in), optional :: n_frames   !! pictures after the first one; left out: 59, or n_steps if that is less

      frames%n_steps  = n_steps
      frames%n_frames = 59
      if (present(n_frames)) frames%n_frames = n_frames
      frames%n_frames = max(1, min(frames%n_frames, n_steps))
      frames%next     = 0
      allocate(frames%time(0:frames%n_frames), source = 0.0_wp)
      allocate(frames%x(2, np, 0:frames%n_frames), source = 0.0_wp)
      allocate(frames%values(np, 0:frames%n_frames), source = 0.0_wp)
   end subroutine create_frames

   pure subroutine record_frame(frames, step, time, x, values)
      !! Stores the particles if this step is one of the pictures, and does nothing otherwise.
      type(frames_2d_t), intent(inout) :: frames
      integer,  intent(in) :: step                  !! 0 at the start of the run
      real(wp), intent(in) :: time
      real(wp), intent(in) :: x(:,:)                !! particle positions (2, np)
      real(wp), intent(in), optional :: values(:)   !! one number per particle, for its colour (np)

      if (frames%next > frames%n_frames) return
      if (step /= nint(real(frames%next, wp) * frames%n_steps / frames%n_frames)) return

      frames%time(frames%next) = time
      frames%x(:, :, frames%next) = x
      if (present(values)) frames%values(:, frames%next) = values
      frames%next = frames%next + 1
   end subroutine record_frame

   subroutine make_folder(filename)
      !! Makes the folder that a file goes into, if there is none.
      character(*), intent(in) :: filename   !! e.g. output/free_fall/free_fall.png
      integer :: last_slash

      last_slash = index(filename, "/", back=.true.)
      if (last_slash > 1) call execute_command_line("mkdir -p '"//filename(:last_slash - 1)//"'")
   end subroutine make_folder

   subroutine write_csv(filename, header, columns)
      !! Writes a table, and makes its folder.
      character(*), intent(in) :: filename
      character(*), intent(in) :: header         !! names of the columns, with commas in between
      real(wp),     intent(in) :: columns(:,:)   !! (row, column)
      integer :: u, row

      call make_folder(filename)
      open(newunit=u, file=filename, status="replace", action="write")
      write(u, '(a)') header
      do row = 1, size(columns, 1)
         write(u, '(*(es16.8, :, ","))') columns(row, :)
      end do
      close(u)
      print '(a)', "Wrote "//filename
   end subroutine write_csv

end module mod_mpm_analysis
