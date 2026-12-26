! Tests for the particle-grid transfers. Each test prints its inputs and what the code returned.
module test_transfer
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, N_GHOST, BASIS_LINEAR, BASIS_QUADRATIC, particles_to_grid
   implicit none
   private
   public :: collect_transfer

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

contains

   subroutine collect_transfer(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(5))
      testsuite = [ &
         new_unittest("P2G, one particle (S2.1)", test_one_particle), &
         new_unittest("P2G, two particles (S2.2)", test_two_particles), &
         new_unittest("P2G, untouched nodes are zero", test_untouched_nodes), &
         new_unittest("P2G conserves mass and momentum", test_conservation), &
         new_unittest("P2G, quadratic, one particle", test_quadratic_particle)]
   end subroutine collect_transfer

   subroutine test_one_particle(error)
      type(error_type), allocatable, intent(out) :: error
      call check_p2g(error, xp=[0.25_wp], mp=[2.0_wp], vp=[3.0_wp], &
                     mass_exact=[1.5_wp, 0.5_wp], mom_exact=[4.5_wp, 1.5_wp])
   end subroutine test_one_particle

   subroutine test_two_particles(error)
      type(error_type), allocatable, intent(out) :: error
      call check_p2g(error, xp=[0.25_wp, 0.75_wp], mp=[2.0_wp, 2.0_wp], vp=[3.0_wp, -1.0_wp], &
                     mass_exact=[2.0_wp, 2.0_wp], mom_exact=[4.0_wp, 0.0_wp])
   end subroutine test_two_particles

   subroutine test_untouched_nodes(error)
      type(error_type), allocatable, intent(out) :: error
      call check_p2g(error, xp=[1.5_wp], mp=[2.0_wp], vp=[3.0_wp], &
                     mass_exact=[0.0_wp, 1.0_wp, 1.0_wp, 0.0_wp], &
                     mom_exact=[0.0_wp, 3.0_wp, 3.0_wp, 0.0_wp])
   end subroutine test_untouched_nodes

   subroutine test_quadratic_particle(error)
      !! The particle at xp = 2.25 worked out by hand: shape functions 1/32, 22/32 and 9/32 at nodes 2, 3 and 4.
      type(error_type), allocatable, intent(out) :: error
      call check_p2g(error, xp=[2.25_wp], mp=[32.0_wp], vp=[2.0_wp], &
                     mass_exact=[0.0_wp, 1.0_wp, 22.0_wp, 9.0_wp, 0.0_wp], &
                     mom_exact=[0.0_wp, 2.0_wp, 44.0_wp, 18.0_wp, 0.0_wp], basis=BASIS_QUADRATIC)
   end subroutine test_quadratic_particle

   ! Compare with hand calculations on a grid with x0 = 0 and h = 1

   subroutine check_p2g(error, xp, mp, vp, mass_exact, mom_exact, basis)
      type(error_type), allocatable, intent(out) :: error
      real(wp), intent(in) :: xp(:), mp(:), vp(:), mass_exact(:), mom_exact(:)
      integer,  intent(in), optional :: basis   !! BASIS_LINEAR if left out
      real(wp) :: grid_mass(1-N_GHOST:size(mass_exact)+N_GHOST), grid_mom(1-N_GHOST:size(mass_exact)+N_GHOST)
      integer  :: nn, p, j, basis_used

      nn = size(mass_exact)
      basis_used = BASIS_LINEAR
      if (present(basis)) basis_used = basis
      grid_mass = 99.0_wp   ! leftovers from a previous step, which P2G must clear
      grid_mom  = 99.0_wp
      call particles_to_grid(xp, mp, vp, 0.0_wp, 1.0_wp, nn, basis_used, grid_mass, grid_mom)

      do p = 1, size(xp)
         write(error_unit, '(a, i0, a, f7.4, a, f7.4, a, f7.4)') &
            "       particle ", p, ": xp =", xp(p), ", mp =", mp(p), ", vp =", vp(p)
      end do
      write(error_unit, '(a)') "                  mass: got  expected    momentum: got  expected"
      do j = 1, nn
         write(error_unit, '(a, i0, 8x, 2f10.4, 7x, 2f10.4)') &
            "       node ", j, grid_mass(j), mass_exact(j), grid_mom(j), mom_exact(j)
      end do

      call check(error, all(abs(grid_mass(1:nn) - mass_exact) < tol), "wrong nodal mass")
      if (allocated(error)) return
      call check(error, all(abs(grid_mom(1:nn) - mom_exact) < tol), "wrong nodal momentum")
   end subroutine check_p2g

   ! Random particles on a grid that does not start at 0 and does not have h = 1

   subroutine test_conservation(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), mp(np), vp(np), grid_mass(1-N_GHOST:nn+N_GHOST), grid_mom(1-N_GHOST:nn+N_GHOST)

      call random_number(xp)
      call random_number(mp)
      call random_number(vp)
      xp = x0 + xp*h*(nn - 1)
      vp = 2*vp - 1   ! both directions

      call particles_to_grid(xp, mp, vp, x0, h, nn, BASIS_LINEAR, grid_mass, grid_mom)

      write(error_unit, '(a, i0, a, i0, a)') "       ", np, " random particles, ", nn, " nodes"
      write(error_unit, '(a)')           "                    particles        grid"
      write(error_unit, '(a, 2f12.6)')   "       mass      ", sum(mp), sum(grid_mass)
      write(error_unit, '(a, 2f12.6)')   "       momentum  ", sum(mp*vp), sum(grid_mom)

      call check(error, abs(sum(grid_mass) - sum(mp)) < tol*sum(mp), "mass is not conserved")
      if (allocated(error)) return
      call check(error, abs(sum(grid_mom) - sum(mp*vp)) < tol*sum(mp), "momentum is not conserved")
   end subroutine test_conservation

end module test_transfer
