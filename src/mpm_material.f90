! Materials: a material model (any extension of csm_model_t), the particles made of it, and their state variables.
!
! Each material keeps the state of its own particles only, because models need very different numbers of state
! variables (elastic 0, softening Mohr-Coulomb 10). Stress stays with the particles: every particle has six, and the
! grid forces need them whatever the material.
module mod_mpm_material
   use mod_mpm_kinds, only: wp
   use mod_mpm_status, only: mpm_status_t, MPM_STRESS_FAILED, input_error, particle_error, report
   use critical_soil_models, only: csm_model_t, integrate_stress, integrator_params_t, status_message, CSM_OK
   implicit none
   private
   public :: material_t, create_material, assign_particles, update_stress

   integer, parameter :: MAX_STATE = 64

   type :: material_t
      class(csm_model_t), allocatable :: model    !! material model: parameters only, shared by all the particles
      integer               :: n_state = 0        !! state variables per particle
      integer,  allocatable :: p_id(:)            !! the particles made of this material
      real(wp), allocatable :: state(:,:)         !! (size(p_id), n_state): row i belongs to particle p_id(i)
   end type material_t

contains

   subroutine create_material(material, model)
      !! A material that follows the given material model, with no particles yet.
      type(material_t),   intent(out) :: material
      class(csm_model_t), intent(in)  :: model

      allocate(material%model, source = model)
      material%n_state = model%n_state()

      allocate(material%p_id(0), material%state(0, material%n_state))
   end subroutine create_material

   subroutine assign_particles(materials, mat, status)
      !! Gives each material the list of its particles, and sets the state of all of them to the starting state.
      !! For the set-up only: calling it during a run would erase the state.
      type(material_t), intent(inout) :: materials(:)
      integer,          intent(in)    :: mat(:)       !! material number of each particle, an index into materials
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops on an error

      type(mpm_status_t) :: problem
      integer :: m, p_i, i, n_mat
      real(wp), allocatable :: st_init(:)

      if (any(mat < 1 .or. mat > size(materials))) then
         problem = input_error("assign_particles", "a particle has a material that does not exist")
      end if
      call report(problem, status)
      if (problem%failed()) return

      do m = 1, size(materials)
         n_mat = count(mat == m)
         deallocate(materials(m)%p_id, materials(m)%state)
         allocate(materials(m)%p_id(n_mat), materials(m)%state(n_mat, materials(m)%n_state))
         if (allocated(st_init)) deallocate(st_init)
         allocate(st_init(materials(m)%n_state))

         i = 0
         do p_i = 1, size(mat)
            if (mat(p_i) /= m) cycle
            i = i + 1
            materials(m)%p_id(i) = p_i
            call materials(m)%model%initial_state(st_init)
            if (materials(m)%n_state > 0) materials(m)%state(i, :) = st_init
         end do
      end do
   end subroutine assign_particles

   subroutine update_stress(materials, deps, method, sig, iparams, status, codes)
      !! New stress and state of every particle, from its strain increment and its material model.
      !! A particle whose update fails keeps its old stress and state; the others are updated as usual.
      type(material_t), intent(inout) :: materials(:)
      real(wp), intent(in)    :: deps(:,:)   !! particle strain increments (np, 6), tension positive
      character(*), intent(in) :: method     !! an INTEGRATION_* constant of critical-soil-models
      real(wp), intent(inout) :: sig(:,:)    !! particle stresses (np, 6), tension positive
      type(integrator_params_t), intent(in), optional :: iparams
         !! tolerances and limits; its ftol is in the units of sig. Left out: the defaults of critical-soil-models
      type(mpm_status_t), intent(out), optional :: status  !! left out: the program stops, after the update, on an error
      integer, intent(out), optional :: codes(:)
         !! one per particle (np): CSM_OK or why it failed, see status_message in critical-soil-models

      ! Local variables
      type(mpm_status_t) :: problem
      integer :: m, i, p_i, ns, k
      integer, allocatable :: code(:)   ! of every particle
      real(wp) :: sig_p(6), deps_p(6), st_p(MAX_STATE)

      do m = 1, size(materials)
         if (materials(m)%n_state > MAX_STATE) then
            problem = input_error("update_stress", "material n_state exceeds MAX_STATE")
            call report(problem, status)
            return
         end if
      end do

      allocate(code(size(sig, 1)), source=CSM_OK)

      do m = 1, size(materials)
         ns = materials(m)%n_state
         ! The particles are independent: each one only changes its own stress and state, so the compiler may run them in
         ! any order or in parallel. This needs integrate_stress to be pure
         do concurrent (i = 1:size(materials(m)%p_id)) local(p_i, k, sig_p, deps_p, st_p)
            p_i = materials(m)%p_id(i)
            do k = 1, 6
               sig_p(k)  = sig(p_i, k)
               deps_p(k) = deps(p_i, k)
            end do
            do k = 1, ns
               st_p(k) = materials(m)%state(i, k)
            end do

            call integrate_stress(materials(m)%model, sig_p, st_p(1:ns), deps_p, method, iparams, code(p_i))

            do k = 1, 6
               sig(p_i, k) = sig_p(k)
            end do
            do k = 1, ns
               materials(m)%state(i, k) = st_p(k)
            end do
         end do
      end do

      if (present(codes)) codes = code
      if (any(code /= CSM_OK)) then
         p_i = findloc(code /= CSM_OK, .true., dim=1)
         problem = particle_error(MPM_STRESS_FAILED, "update_stress", "failed, "//status_message(code(p_i)), code /= CSM_OK)
      end if
      call report(problem, status)
   end subroutine update_stress

end module mod_mpm_material
