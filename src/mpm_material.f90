! Materials: a soil model from critical-soil-models, the particles made of it, and their state variables.
!
! Each material keeps the state of its own particles only, because models need very different numbers of state
! variables (elastic 0, softening Mohr-Coulomb 10). Stress stays with the particles: every particle has six, and the
! grid forces need them whatever the material.
module mod_mpm_material
   use mod_mpm_kinds, only: wp
   use critical_soil_models, only: csm_model_t, integrate_stress, integrator_params_t, status_message, CSM_OK
   implicit none
   private
   public :: material_t, create_material, assign_particles, update_stress

   type :: material_t
      class(csm_model_t), allocatable :: model    !! soil model: parameters only, shared by all the particles
      integer               :: n_state = 0        !! state variables per particle
      integer,  allocatable :: p_id(:)            !! the particles made of this material
      real(wp), allocatable :: state(:,:)         !! (n_state, size(p_id)): column i belongs to particle p_id(i)
   end type material_t

contains

   subroutine create_material(material, model)
      !! A material that follows the given soil model, with no particles yet.
      type(material_t),   intent(out) :: material
      class(csm_model_t), intent(in)  :: model

      allocate(material%model, source = model)
      material%n_state = model%n_state()

      allocate(material%p_id(0), material%state(material%n_state, 0))
   end subroutine create_material

   subroutine assign_particles(materials, mat)
      !! Gives each material the list of its particles, and sets the state of all of them to the starting state.
      !! For the set-up only: calling it during a run would erase the state.
      type(material_t), intent(inout) :: materials(:)
      integer,          intent(in)    :: mat(:)       !! material number of each particle, an index into materials

      integer :: m, p_i, i, n_mat

      if (any(mat < 1 .or. mat > size(materials))) error stop "assign_particles: a particle has a material that does not exist"

      do m = 1, size(materials)
         n_mat = count(mat == m)
         deallocate(materials(m)%p_id, materials(m)%state)
         allocate(materials(m)%p_id(n_mat), materials(m)%state(materials(m)%n_state, n_mat))

         i = 0
         do p_i = 1, size(mat)
            if (mat(p_i) /= m) cycle
            i = i + 1
            materials(m)%p_id(i) = p_i
            call materials(m)%model%initial_state(materials(m)%state(:, i))
         end do
      end do
   end subroutine assign_particles

   subroutine update_stress(materials, deps, method, sig, iparams, status)
      !! New stress and state of every particle, from its strain increment and its soil model.
      !! A particle whose update fails keeps its old stress and state; the others are updated as usual.
      type(material_t), intent(inout) :: materials(:)
      real(wp), intent(in)    :: deps(:,:)   !! particle strain increments (6, np), tension positive
      character(*), intent(in) :: method     !! an INTEGRATION_* constant of critical-soil-models
      real(wp), intent(inout) :: sig(:,:)    !! particle stresses (6, np), tension positive
      type(integrator_params_t), intent(in), optional :: iparams
         !! tolerances and limits; its ftol is in the units of sig. Left out: the defaults of critical-soil-models
      integer, intent(out), optional :: status(:)
         !! one code per particle (np): CSM_OK or why it failed, see status_message in critical-soil-models.
         !! Left out: the program stops after the update if any particle failed

      ! Local variables
      integer :: m, i, p_i
      integer, allocatable :: codes(:)

      allocate(codes(size(sig, 2)), source=CSM_OK)

      do m = 1, size(materials)
         ! Parallel when compiled with OpenMP: each particle only changes its own stress and state
         ! Shared out 64 particles at a time, because particles that yield take longer than elastic ones
         !$omp parallel do default(shared) private(i, p_i) schedule(dynamic, 64)
         do i = 1, size(materials(m)%p_id)
            p_i = materials(m)%p_id(i)

            ! Stress and strain are stored for all the particles (column p_i), the state only for this material's (column i)
            call integrate_stress(materials(m)%model, sig(:, p_i), materials(m)%state(:, i), deps(:, p_i), method, iparams, codes(p_i))
         end do
         !$omp end parallel do
      end do

      if (present(status)) then
         status = codes
      else if (any(codes /= CSM_OK)) then
         call stop_on_failure(codes)
      end if
   end subroutine update_stress

   subroutine stop_on_failure(codes)
      !! Stops the program, naming the first particle that failed and why.
      integer, intent(in) :: codes(:)
      character(len=240) :: message
      integer :: p_i

      do p_i = 1, size(codes)
         if (codes(p_i) /= CSM_OK) exit
      end do
      write(message, '(a, i0, a, i0, a, a)') "update_stress: failed for ", count(codes /= CSM_OK), &
         " particle(s), the first is particle ", p_i, ": ", status_message(codes(p_i))
      error stop trim(message)
   end subroutine stop_on_failure

end module mod_mpm_material
