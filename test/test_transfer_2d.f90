! Tests for the 2D particle-grid transfers. Each test prints what the code returned.
module test_transfer_2d
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_2d_t, create_grid, particles_to_grid
   implicit none
   private
   public :: collect_transfer_2d

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)
   integer,  parameter :: bases(2) = [BASIS_LINEAR, BASIS_QUADRATIC]
   integer,  parameter :: np = 200   ! random particles

contains

   subroutine collect_transfer_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(4))
      testsuite = [ &
         new_unittest("P2G 2D, the particle of S10.4", test_one_particle), &
         new_unittest("P2G 2D conserves mass and momentum", test_conservation), &
         new_unittest("P2G 2D keeps the centre of mass", test_centre), &
         new_unittest("P2G 2D, columns add up to the 1D result", test_against_1d)]
   end subroutine collect_transfer_2d

   subroutine test_one_particle(error)
      !! At (2.25, 1.5) on 5 x 4 nodes, linear: weights 3/8, 1/8, 3/8, 1/8 at nodes 8, 9, 13, 14. Mass 8, velocity (2, -1).
      type(error_type), allocatable, intent(out) :: error
      integer,  parameter :: touched(4) = [8, 9, 13, 14]
      real(wp), parameter :: share(4) = [3.0_wp, 1.0_wp, 3.0_wp, 1.0_wp]
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, 1), vp(2, 1), mass_exact(20)
      real(wp) :: mass(4), mom(2, 4)      ! of the touched nodes, to print

      xp(:, 1) = [2.25_wp, 1.5_wp]
      vp(:, 1) = [2.0_wp, -1.0_wp]
      mass_exact = 0.0_wp
      mass_exact(touched) = share

      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[4, 3], basis=BASIS_LINEAR)
      grid%mass = 99.0_wp   ! leftovers from a previous step, which P2G must clear
      grid%mom  = 99.0_wp
      call p2g(grid, xp, [8.0_wp], vp)

      ! Copied first: with its checks on, ifx warns about temporary arrays, and a warning in the middle of a write crashed
      mass = grid%mass(touched)
      mom  = grid%mom(:, touched)
      write(error_unit, '(a, 4i9)')              "       node                    ", touched
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       mass:       got         ", mass, "  expected ", share
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       x momentum: got         ", mom(1, :), "  expected ", 2*share
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       y momentum: got         ", mom(2, :), "  expected ", -share

      call check(error, all(abs(grid%mass - mass_exact) < tol), "wrong nodal mass")
      if (allocated(error)) return
      call check(error, all(abs(grid%mom(1, :) - 2*mass_exact) < tol), "wrong nodal momentum in x")
      if (allocated(error)) return
      call check(error, all(abs(grid%mom(2, :) + mass_exact) < tol), "wrong nodal momentum in y")
   end subroutine test_one_particle

   subroutine test_conservation(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), mp(np), vp(2, np), mom_exact(2)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp, mp, vp)
         call p2g(grid, xp, mp, vp)
         mom_exact = [sum(mp*vp(1, :)), sum(mp*vp(2, :))]
         write(error_unit, '(a, i0, a, 3f11.5)') "       basis ", bases(b), ", particles: mass, momentum ", sum(mp), mom_exact
         write(error_unit, '(a, i0, a, 3f11.5)') "       basis ", bases(b), ", grid:      mass, momentum ", &
            sum(grid%mass), sum(grid%mom, dim=2)
         call check(error, abs(sum(grid%mass) - sum(mp)) < tol*sum(mp), "mass is not conserved")
         if (allocated(error)) return
         call check(error, all(abs(sum(grid%mom, dim=2) - mom_exact) < tol*sum(mp)), "momentum is not conserved")
         if (allocated(error)) return
      end do
   end subroutine test_conservation

   subroutine test_centre(error)
      !! The centre of mass is the same for the particles and the grid, but only if each share goes to its own node.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), mp(np), vp(2, np), centre_p(2), centre_grid(2)
      integer  :: b, i, j, n_i

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp, mp, vp)
         call p2g(grid, xp, mp, vp)
         centre_p    = [sum(mp*xp(1, :)), sum(mp*xp(2, :))]/sum(mp)
         centre_grid = 0.0_wp
         n_i = 0
         do j = 1, grid%n_y
            do i = 1, grid%n_x
               n_i = n_i + 1
               centre_grid = centre_grid + grid%mass(n_i)*(grid%x_node_1 + grid%h*[i - 1, j - 1])/sum(mp)
            end do
         end do
         write(error_unit, '(a, i0, a, 2f10.6, a, 2f10.6)') "       basis ", bases(b), ", centre: grid ", centre_grid, &
            "  particles ", centre_p
         call check(error, all(abs(centre_grid - centre_p) < tol), "the centre of mass moved")
         if (allocated(error)) return
      end do
   end subroutine test_centre

   subroutine test_against_1d(error)
      !! Adding up each column of nodes leaves only x, so it must give what the 1D P2G gives.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), mp(np), vp(2, np)
      real(wp), allocatable :: mass_1d(:), mom_1d(:), columns(:)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp, mp, vp)
         call p2g(grid, xp, mp, vp)
         if (allocated(mass_1d)) deallocate(mass_1d, mom_1d, columns)
         allocate(mass_1d(grid%n_x), mom_1d(grid%n_x), columns(grid%n_x))
         call particles_to_grid(xp(1, :), mp, vp(1, :), grid%x_node_1(1), grid%h, grid%n_x, bases(b), mass_1d, mom_1d)

         columns = sum(reshape(grid%mass, [grid%n_x, grid%n_y]), dim=2)
         call check(error, all(abs(columns - mass_1d) < tol*sum(mp)), "wrong mass in a column")
         if (allocated(error)) return
         columns = sum(reshape(grid%mom(1, :), [grid%n_x, grid%n_y]), dim=2)
         call check(error, all(abs(columns - mom_1d) < tol*sum(mp)), "wrong momentum in a column")
         if (allocated(error)) return
      end do
   end subroutine test_against_1d

   subroutine random_case(basis, grid, xp, mp, vp)
      !! Random particles over the whole domain. It does not start at (0, 0), h is not 1, and x and y differ in length.
      integer,         intent(in)  :: basis
      type(grid_2d_t), intent(out) :: grid
      real(wp),        intent(out) :: xp(:,:), mp(:), vp(:,:)
      integer :: p_i

      call create_grid(grid, x_min=[-1.3_wp, 0.4_wp], h=0.37_wp, n_cells=[7, 4], basis=basis)
      call random_number(xp)
      call random_number(mp)
      call random_number(vp)
      do p_i = 1, size(mp)
         xp(:, p_i) = grid%x_min + xp(:, p_i)*(grid%x_max - grid%x_min)
      end do
      vp = 2*vp - 1   ! both directions
   end subroutine random_case

   subroutine p2g(grid, xp, mp, vp)
      type(grid_2d_t), intent(inout) :: grid
      real(wp),        intent(in)    :: xp(:,:), mp(:), vp(:,:)
      call particles_to_grid(xp, mp, vp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%mass, grid%mom)
   end subroutine p2g

end module test_transfer_2d
