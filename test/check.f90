! Runs every test suite. Use: fpm test --profile debug
program check
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_shape, only: collect_shape
   use test_shape_quadratic, only: collect_shape_quadratic
   use test_shape_cubic, only: collect_shape_cubic
   use test_shape_2d, only: collect_shape_2d
   use test_transfer, only: collect_transfer
   use test_transfer_2d, only: collect_transfer_2d
   use test_force, only: collect_force
   use test_force_2d, only: collect_force_2d
   use test_grid, only: collect_grid
   use test_grid_2d, only: collect_grid_2d
   use test_g2p, only: collect_g2p
   use test_g2p_2d, only: collect_g2p_2d
   use test_analysis, only: collect_analysis
   use test_particles, only: collect_particles
   use test_model_1d, only: collect_model_1d
   use test_model_2d, only: collect_model_2d
   use test_material, only: collect_material
   use test_status, only: collect_status
   use test_axisymmetric, only: collect_axisymmetric
   use test_bbar, only: collect_bbar
   use test_apic, only: collect_apic
   implicit none
   type(testsuite_type), allocatable :: suites(:)
   integer :: stat, is

   stat = 0
   allocate(suites(21))
   suites(1) = new_testsuite("shape", collect_shape)
   suites(2) = new_testsuite("transfer", collect_transfer)
   suites(3) = new_testsuite("force", collect_force)
   suites(4) = new_testsuite("grid", collect_grid)
   suites(5) = new_testsuite("g2p", collect_g2p)
   suites(6) = new_testsuite("particles", collect_particles)
   suites(7) = new_testsuite("model_1d", collect_model_1d)
   suites(8) = new_testsuite("shape_quadratic", collect_shape_quadratic)
   suites(9) = new_testsuite("material", collect_material)
   suites(10) = new_testsuite("status", collect_status)
   suites(11) = new_testsuite("shape_2d", collect_shape_2d)
   suites(12) = new_testsuite("model_2d", collect_model_2d)
   suites(13) = new_testsuite("transfer_2d", collect_transfer_2d)
   suites(14) = new_testsuite("force_2d", collect_force_2d)
   suites(15) = new_testsuite("grid_2d", collect_grid_2d)
   suites(16) = new_testsuite("g2p_2d", collect_g2p_2d)
   suites(17) = new_testsuite("analysis", collect_analysis)
   suites(18) = new_testsuite("axisymmetric", collect_axisymmetric)
   suites(19) = new_testsuite("shape_cubic", collect_shape_cubic)
   suites(20) = new_testsuite("bbar", collect_bbar)
   suites(21) = new_testsuite("apic", collect_apic)

   do is = 1, size(suites)
      write(error_unit, '("# Testing: ", a)') suites(is)%name
      call run_testsuite(suites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write(error_unit, '(i0, " test(s) failed")') stat
      error stop
   end if
end program check
