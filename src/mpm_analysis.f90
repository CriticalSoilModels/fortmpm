! Pure physics quantities taken from a run: energies and centre of mass.
! Plotting, animations, tables and CSV output live in fortMPM-analysis.
module mod_mpm_analysis
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: kinetic_energy, elastic_energy, centre_of_mass

   ! Generic: vel(:) or x(:) picks the 1D version, vel(:,:) or x(:,:) the 2D one

   interface kinetic_energy
      module procedure kinetic_energy_1d, kinetic_energy_2d
   end interface kinetic_energy

   interface centre_of_mass
      module procedure centre_of_mass_1d, centre_of_mass_2d
   end interface centre_of_mass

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

end module mod_mpm_analysis
