! Tests for the 2D forces on the grid. Each test prints what the code returned.
module test_force_2d
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, grid_2d_t, create_grid, internal_force_plane_strain, external_force
   implicit none
   private
   public :: collect_force_2d

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)
   integer,  parameter :: bases(2) = [BASIS_LINEAR, BASIS_QUADRATIC]
   integer,  parameter :: np = 200   ! random particles

contains

   subroutine collect_force_2d(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(4))
      testsuite = [ &
         new_unittest("internal force 2D, one particle (S10.7)", test_internal_one), &
         new_unittest("internal force 2D, total and moments", test_internal_moments), &
         new_unittest("external force 2D, one particle", test_external_one), &
         new_unittest("external force 2D, total and moments", test_external_moments)]
   end subroutine collect_force_2d

   subroutine test_internal_one(error)
      !! At (0.25, 0.5) in one cell, volume 1, stresses 10, -20 and shear 4. By hand, with the gradients of S10.2.
      !! 99 in sig_33, sig_13 and sig_23, which must not push on the nodes.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: fx_exact(4) = [8.0_wp, -4.0_wp, 2.0_wp, -6.0_wp]
      real(wp), parameter :: fy_exact(4) = [-13.0_wp, -7.0_wp, 17.0_wp, 3.0_wp]
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, 1), sig(6, 1)

      xp(:, 1)  = [0.25_wp, 0.5_wp]
      sig(:, 1) = [10.0_wp, -20.0_wp, 99.0_wp, 4.0_wp, 99.0_wp, 99.0_wp]
      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[1, 1], basis=BASIS_LINEAR)
      grid%f = 99.0_wp   ! leftovers from a previous step, which must be cleared
      call internal_force_plane_strain(xp, [1.0_wp], sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)

      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       f_x: got ", grid%f(1, :), "  expected ", fx_exact
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       f_y: got ", grid%f(2, :), "  expected ", fy_exact
      call check(error, all(abs(grid%f(1, :) - fx_exact) < tol), "wrong force in x")
      if (allocated(error)) return
      call check(error, all(abs(grid%f(2, :) - fy_exact) < tol), "wrong force in y")
   end subroutine test_internal_one

   subroutine test_internal_moments(error)
      !! The forces add up to zero, and the sum of force times node position is minus the sum of volume times stress,
      !! for each pair of directions. So every stress must be in the right place, with the right sign.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), volp(np), sig(6, np), total(2), moment(2, 2), expected(2, 2)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         call random_number(volp)
         call random_number(sig)
         sig = 2*sig - 1   ! tension and compression
         call internal_force_plane_strain(xp, volp, sig, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)

         call sums(grid, total, moment)
         expected(1, 1) = -sum(volp*sig(1, :))
         expected(2, 2) = -sum(volp*sig(2, :))
         expected(1, 2) = -sum(volp*sig(4, :))
         expected(2, 1) = expected(1, 2)
         write(error_unit, '(a, i0, a, 2es10.2)') "       basis ", bases(b), ", total force  ", total
         write(error_unit, '(a, 4f10.5)') "         moments xx, yx, xy, yy: got      ", moment
         write(error_unit, '(a, 4f10.5)') "                                 expected ", expected
         call check(error, all(abs(total) < tol*np/grid%h), "internal forces do not add up to zero")
         if (allocated(error)) return
         call check(error, all(abs(moment - expected) < tol*np), "the forces do not match the stresses")
         if (allocated(error)) return
      end do
   end subroutine test_internal_moments

   subroutine test_external_one(error)
      !! The particle of S10.2 with force (8, -16): weights 3/8, 1/8, 3/8, 1/8.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: fx_exact(4) = [3.0_wp, 1.0_wp, 3.0_wp, 1.0_wp]
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, 1), fp(2, 1)

      xp(:, 1) = [0.25_wp, 0.5_wp]
      fp(:, 1) = [8.0_wp, -16.0_wp]
      call create_grid(grid, x_min=[0.0_wp, 0.0_wp], h=1.0_wp, n_cells=[1, 1], basis=BASIS_LINEAR)
      grid%f = 99.0_wp
      call external_force(xp, fp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)

      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       f_x: got ", grid%f(1, :), "  expected ", fx_exact
      write(error_unit, '(a, 4f9.4, a, 4f9.4)') "       f_y: got ", grid%f(2, :), "  expected ", -2*fx_exact
      call check(error, all(abs(grid%f(1, :) - fx_exact) < tol), "wrong force in x")
      if (allocated(error)) return
      call check(error, all(abs(grid%f(2, :) + 2*fx_exact) < tol), "wrong force in y")
   end subroutine test_external_one

   subroutine test_external_moments(error)
      !! The total force and its moments are the same on the particles and on the grid.
      type(error_type), allocatable, intent(out) :: error
      type(grid_2d_t) :: grid
      real(wp) :: xp(2, np), fp(2, np), total(2), moment(2, 2)
      integer  :: b

      do b = 1, size(bases)
         call random_case(bases(b), grid, xp)
         call random_number(fp)
         call external_force(xp, fp, grid%x_node_1, grid%h, grid%n_x, grid%n_y, grid%basis, grid%f)

         call sums(grid, total, moment)
         write(error_unit, '(a, i0, a, 2f10.5, a, 2f10.5)') "       basis ", bases(b), ", total force: grid ", total, &
            "  particles ", sum(fp, dim=2)
         call check(error, all(abs(total - sum(fp, dim=2)) < tol*np), "the total force changed")
         if (allocated(error)) return
         call check(error, all(abs(moment - matmul(fp, transpose(xp))) < tol*np), "the force moved")
         if (allocated(error)) return
      end do
   end subroutine test_external_moments

   subroutine random_case(basis, grid, xp)
      !! Random particles over the whole domain. It does not start at (0, 0), h is not 1, and x and y differ in length.
      integer,         intent(in)  :: basis
      type(grid_2d_t), intent(out) :: grid
      real(wp),        intent(out) :: xp(:,:)
      integer :: p_i

      call create_grid(grid, x_min=[-1.3_wp, 0.4_wp], h=0.37_wp, n_cells=[7, 4], basis=basis)
      call random_number(xp)
      do p_i = 1, size(xp, 2)
         xp(:, p_i) = grid%x_min + xp(:, p_i)*(grid%x_max - grid%x_min)
      end do
   end subroutine random_case

   subroutine sums(grid, total, moment)
      !! Total of the nodal forces, and moment(a, b): the sum of force component a times node position b.
      type(grid_2d_t), intent(in)  :: grid
      real(wp),        intent(out) :: total(2), moment(2, 2)
      real(wp) :: x(2)
      integer  :: i, j, n_i

      total  = sum(grid%f, dim=2)
      moment = 0.0_wp
      n_i = 0
      do j = 1, grid%n_y
         do i = 1, grid%n_x
            n_i = n_i + 1
            x = grid%x_node_1 + grid%h*[i - 1, j - 1]
            moment(:, 1) = moment(:, 1) + grid%f(:, n_i)*x(1)
            moment(:, 2) = moment(:, 2) + grid%f(:, n_i)*x(2)
         end do
      end do
   end subroutine sums

end module test_force_2d
