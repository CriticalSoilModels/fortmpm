! Tests for the materials: which particles they own, the state of those particles, and the stress update.
module test_material
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use critical_soil_models, only: linear_elastic_model, mcss_model, integrator_params_t, &
                                   INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, CSM_OK, CSM_MAX_SUBSTEPS
   use fortmpm, only: wp, material_t, create_material, assign_particles, update_stress, mpm_status_t, &
                      MPM_STRESS_FAILED, MPM_BAD_INPUT
   implicit none
   private
   public :: collect_material

contains

   subroutine collect_material(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(9))
      testsuite = [ &
         new_unittest("number of state variables", test_n_state), &
         new_unittest("particles go to their material", test_lists), &
         new_unittest("state starts from the model", test_state_start), &
         new_unittest("random materials, every particle once", test_every_particle), &
         new_unittest("stress update: elastic, no sideways strain", test_stress_elastic), &
         new_unittest("stress update: each particle its own material", test_stress_own_material), &
         new_unittest("stress update: state of the right particle", test_stress_own_state), &
         new_unittest("stress update: a failed particle is reported and kept", test_stress_failed), &
         new_unittest("stress update: confined compression, elastic and yielding", test_stress_confined)]
   end subroutine collect_material

   subroutine two_materials(materials)
      !! 1 is elastic (no state), 2 is softening Mohr-Coulomb (10 state variables, the first is the cohesion).
      type(material_t), intent(out) :: materials(2)

      call create_material(materials(1), linear_elastic_model(G=1000.0_wp, nu=0.25_wp))
      call create_material(materials(2), mcss_model(G=1000.0_wp, nu=0.25_wp, c_peak=5.0_wp, c_res=1.0_wp, &
         phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=5.0_wp, psi_res=0.0_wp, factor=50.0_wp))
   end subroutine two_materials

   subroutine test_n_state(error)
      type(error_type), allocatable, intent(out) :: error
      type(material_t) :: materials(2)

      call two_materials(materials)
      call check(error, materials(1)%n_state, 0, "elastic must have no state")
      if (allocated(error)) return
      call check(error, materials(2)%n_state, 10, "Mohr-Coulomb must have 10 state variables")
   end subroutine test_n_state

   subroutine test_lists(error)
      type(error_type), allocatable, intent(out) :: error
      type(material_t) :: materials(2)

      call two_materials(materials)
      call assign_particles(materials, mat=[1, 2, 1, 2, 2])

      call check(error, size(materials(1)%p_id), 2, "material 1 has 2 particles")
      if (allocated(error)) return
      call check(error, size(materials(2)%p_id), 3, "material 2 has 3 particles")
      if (allocated(error)) return
      call check(error, all(materials(1)%p_id == [1, 3]) .and. all(materials(2)%p_id == [2, 4, 5]), "wrong particles")
      if (allocated(error)) return
      call check(error, size(materials(1)%state), 0, "elastic must take no memory for state")
      if (allocated(error)) return
      call check(error, all(shape(materials(2)%state) == [10, 3]), "state must be (n_state, particles)")

      ! Everything elastic: material 2 is left without particles
      if (allocated(error)) return
      call assign_particles(materials, mat=[1, 1])
      call check(error, size(materials(2)%p_id), 0, "material 2 must be empty")
   end subroutine test_lists

   subroutine test_state_start(error)
      type(error_type), allocatable, intent(out) :: error
      type(material_t) :: materials(2)
      integer :: i

      call two_materials(materials)
      call assign_particles(materials, mat=[2, 1, 2])
      do i = 1, 2
         call check(error, abs(materials(2)%state(1, i) - 5.0_wp) < 1.0e-12_wp, "cohesion must start at its peak")
         if (allocated(error)) return
         call check(error, all(materials(2)%state(4:10, i) == 0.0_wp), "plastic strain must start at zero")
         if (allocated(error)) return
      end do
   end subroutine test_state_start

   subroutine test_every_particle(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: np = 200
      type(material_t) :: materials(2)
      real(wp) :: r(np)
      integer  :: mat(np), n_found(np), m, i, p_i

      call random_number(r)
      mat = 1
      where (r > 0.5_wp) mat = 2

      call two_materials(materials)
      call assign_particles(materials, mat)

      n_found = 0
      do m = 1, 2
         do i = 1, size(materials(m)%p_id)
            p_i = materials(m)%p_id(i)
            n_found(p_i) = n_found(p_i) + 1
            call check(error, mat(p_i), m, "particle is in the wrong material")
            if (allocated(error)) return
         end do
      end do
      call check(error, all(n_found == 1), "every particle must be in exactly one material")
   end subroutine test_every_particle

   subroutine test_stress_elastic(error)
      !! 1D strain: stress along the axis from the constrained modulus, and a sideways stress as well.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: G = 1000.0_wp, nu = 0.25_wp
      real(wp), parameter :: modulus = 2*G*(1 - nu)/(1 - 2*nu), lambda = 2*G*nu/(1 - 2*nu)
      type(material_t) :: materials(1)
      real(wp) :: deps(6, 1), sig(6, 1), expected(6)

      call create_material(materials(1), linear_elastic_model(G=G, nu=nu))
      call assign_particles(materials, mat=[1])
      deps = 0.0_wp
      deps(1, 1) = 1.0e-3_wp
      sig = 0.0_wp
      sig(1, 1) = -5.0_wp                ! the new stress must be added to the old one
      call update_stress(materials, deps, INTEGRATION_EULER, sig)

      expected = [-5.0_wp + modulus*1.0e-3_wp, lambda*1.0e-3_wp, lambda*1.0e-3_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      call check(error, all(abs(sig(:, 1) - expected) < 1.0e-10_wp), "wrong elastic stress")
   end subroutine test_stress_elastic

   subroutine test_stress_own_material(error)
      !! Three elastic materials, mixed up, each particle with its own shear strain: shear stress = G*strain.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: G(3) = [100.0_wp, 200.0_wp, 400.0_wp]
      integer,  parameter :: mat(6) = [3, 1, 2, 1, 3, 2]
      type(material_t) :: materials(3)
      real(wp) :: deps(6, 6), sig(6, 6)
      integer  :: m, p_i

      do m = 1, 3
         call create_material(materials(m), linear_elastic_model(G=G(m), nu=0.25_wp))
      end do
      call assign_particles(materials, mat)
      deps = 0.0_wp
      do p_i = 1, 6
         deps(4, p_i) = p_i*1.0e-3_wp
      end do
      sig = 0.0_wp
      call update_stress(materials, deps, INTEGRATION_EULER, sig)

      do p_i = 1, 6
         call check(error, abs(sig(4, p_i) - G(mat(p_i))*deps(4, p_i)) < 1.0e-10_wp, &
                    "a particle got the wrong material or the wrong strain")
         if (allocated(error)) return
      end do
   end subroutine test_stress_own_material

   subroutine test_stress_own_state(error)
      !! Mohr-Coulomb particles 2, 4 and 5 are columns 1, 2 and 3 of the state. Only particle 5 is sheared past
      !! its strength, so only column 3 may change.
      type(error_type), allocatable, intent(out) :: error
      type(material_t) :: materials(2)
      real(wp) :: deps(6, 5), sig(6, 5)
      real(wp), allocatable :: state_start(:,:)

      call two_materials(materials)
      call assign_particles(materials, mat=[1, 2, 1, 2, 2])
      state_start = materials(2)%state
      sig = 0.0_wp
      sig(1:3, :) = -100.0_wp
      deps = 0.0_wp
      deps(4, 5) = 0.06_wp               ! elastic would give 1000*0.06 = 60; the strength is about 50
      call update_stress(materials, deps, INTEGRATION_CUTTING_PLANE, sig, integrator_params_t(ftol=1.0e-6_wp))

      call check(error, sig(4, 5) > 0.0_wp .and. sig(4, 5) < 55.0_wp, "particle 5 must have yielded")
      if (allocated(error)) return
      call check(error, materials(2)%state(10, 3) > 0.0_wp, "column 3 must have plastic strain")
      if (allocated(error)) return
      call check(error, all(materials(2)%state(:, 1:2) == state_start(:, 1:2)), "columns 1 and 2 must not change")
      if (allocated(error)) return
      call check(error, all(sig(1:3, 1:4) == -100.0_wp), "particles without strain must keep their stress")
   end subroutine test_stress_own_state

   subroutine test_stress_failed(error)
      !! Particles 2, 4 and 5 are Mohr-Coulomb. Only particle 4 yields, and one substep is not enough for it.
      type(error_type), allocatable, intent(out) :: error
      type(material_t) :: materials(2)
      real(wp) :: deps(6, 5), sig(6, 5)
      real(wp), allocatable :: state_start(:,:)
      type(mpm_status_t) :: status
      integer :: codes(5)

      call two_materials(materials)
      call assign_particles(materials, mat=[1, 2, 1, 2, 2])
      state_start = materials(2)%state
      sig = 0.0_wp
      sig(1:3, :) = -100.0_wp
      deps = 0.0_wp
      deps(4, :) = 1.0e-3_wp
      deps(4, 4) = 0.2_wp
      call update_stress(materials, deps, INTEGRATION_EULER, sig, integrator_params_t(max_substeps=1), status, codes)

      call check(error, all(codes == [CSM_OK, CSM_OK, CSM_OK, CSM_MAX_SUBSTEPS, CSM_OK]), "only particle 4 must fail")
      if (allocated(error)) return
      call check(error, status%code == MPM_STRESS_FAILED .and. status%n_failed == 1 .and. status%p_first == 4, &
                 "status must name particle 4: "//trim(status%message))
      if (allocated(error)) return
      call check(error, all(sig(:, 4) == [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]), &
                 "particle 4 must keep its stress")
      if (allocated(error)) return
      call check(error, all(materials(2)%state(:, 2) == state_start(:, 2)), "particle 4 must keep its state")
      if (allocated(error)) return
      call check(error, all(abs(sig(4, [1, 2, 3, 5]) - 1.0_wp) < 1.0e-10_wp), "the other particles must be updated")
      if (allocated(error)) return

      ! A material that does not exist: reported, and the particle lists stay as they were
      call assign_particles(materials, mat=[1, 3], status=status)
      call check(error, status%code == MPM_BAD_INPUT .and. size(materials(2)%p_id) == 3, trim(status%message))
   end subroutine test_stress_failed

   subroutine test_stress_confined(error)
      !! Compression without sideways strain, from almost no stress. Friction angle 30 degrees: yields when
      !! sideways / vertical stress is down to Ka = 1/3. Elastic it would be nu/(1 - nu): 0.43 and 0.25.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: nu(2) = [0.3_wp, 0.2_wp], expected(2) = [3.0_wp/7, 1.0_wp/3]
      type(material_t) :: materials(2)
      real(wp) :: deps(6, 2), sig(6, 2)
      integer  :: m, step

      do m = 1, 2
         call create_material(materials(m), mcss_model(G=5000.0_wp, nu=nu(m), c_peak=0.01_wp, c_res=0.01_wp, &
            phi_peak=30.0_wp, phi_res=30.0_wp, psi_peak=0.0_wp, psi_res=0.0_wp, factor=0.0_wp))
      end do
      call assign_particles(materials, mat=[1, 2])
      sig  = 0.0_wp
      deps = 0.0_wp
      deps(1, :) = -1.0e-4_wp
      do step = 1, 100
         call update_stress(materials, deps, INTEGRATION_EULER, sig)
      end do

      ! 1%: the model rounds the corners of the yield surface a little
      call check(error, all(abs(sig(2, :)/sig(1, :) - expected) < 0.01_wp*expected), "wrong sideways stress")
      if (allocated(error)) return
      call check(error, materials(1)%state(10, 1) == 0.0_wp .and. materials(2)%state(10, 1) > 0.0_wp, &
                 "only the material with nu = 0.2 may yield")
   end subroutine test_stress_confined

end module test_material
