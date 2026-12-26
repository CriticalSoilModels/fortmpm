! Tests for grid to particles. Each test prints its inputs and what the code returned.
module test_g2p
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use fortmpm, only: wp, N_GHOST, BASIS_LINEAR, BASIS_QUADRATIC, particles_to_grid, &
                      pic_velocity, flip_velocity, update_particle_velocity
   use test_helpers, only: with_ghosts
   implicit none
   private
   public :: collect_g2p

   real(wp), parameter :: tol = 1000*epsilon(1.0_wp)

   ! S5.1: one cell with h = 1, node velocities 1 and 3, accelerations 0 and 10, dt = 0.1
   real(wp), parameter :: vel_s51(2) = [1.0_wp, 3.0_wp], acc_s51(2) = [0.0_wp, 10.0_wp]
   real(wp), parameter :: dt_s51 = 0.1_wp

   real(wp), parameter :: NODAL(5) = [1.0_wp, 2.0_wp, 4.0_wp, 8.0_wp, 16.0_wp]   ! for the quadratic tests

contains

   subroutine collect_g2p(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      allocate(testsuite(11))
      testsuite = [ &
         new_unittest("PIC velocity (S5.1)", test_pic), &
         new_unittest("FLIP velocity (S5.1)", test_flip), &
         new_unittest("blend, flip_fraction = 0, 0.5, 0.99, 1 (S5.1)", test_blend), &
         new_unittest("PIC, uniform grid velocity", test_pic_uniform), &
         new_unittest("FLIP, no acceleration changes nothing", test_flip_no_acc), &
         new_unittest("PIC keeps the grid's momentum", test_pic_momentum), &
         new_unittest("FLIP adds dt times the grid's force", test_flip_momentum), &
         new_unittest("fast particle: FLIP remembers, PIC forgets", test_memory), &
         new_unittest("opposite velocities: PIC loses energy, FLIP keeps it", test_energy), &
         new_unittest("PIC, quadratic, one particle", test_pic_quadratic), &
         new_unittest("FLIP, quadratic, one particle", test_flip_quadratic)]
   end subroutine collect_g2p

   subroutine test_pic(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: vp(1)
      vp = 99.0_wp   ! PIC must not use the old velocity
      call pic_velocity([0.25_wp], 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, with_ghosts(vel_s51), vp)
      call report_s51("PIC", -1.0_wp, vp(1), 1.5_wp)
      call check(error, abs(vp(1) - 1.5_wp) < tol, "wrong PIC velocity")
   end subroutine test_pic

   subroutine test_flip(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: vp(1)
      vp = 1.5_wp
      call flip_velocity([0.25_wp], 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, with_ghosts(acc_s51), dt_s51, vp)
      call report_s51("FLIP", -1.0_wp, vp(1), 1.75_wp)
      call check(error, abs(vp(1) - 1.75_wp) < tol, "wrong FLIP velocity")
   end subroutine test_flip

   subroutine test_blend(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: fractions(4) = [0.0_wp, 0.5_wp, 0.99_wp, 1.0_wp]
      real(wp) :: vp(1), expected
      integer  :: k

      do k = 1, size(fractions)
         vp = 1.5_wp
         call update_particle_velocity([0.25_wp], 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, &
                                       with_ghosts(vel_s51), with_ghosts(acc_s51), dt_s51, fractions(k), vp)
         expected = (1 - fractions(k))*1.5_wp + fractions(k)*1.75_wp
         call report_s51("blend", fractions(k), vp(1), expected)
         call check(error, abs(vp(1) - expected) < tol, "wrong blended velocity")
         if (allocated(error)) return
      end do
   end subroutine test_blend

   subroutine report_s51(name, flip_fraction, got, expected)
      character(*), intent(in) :: name
      real(wp), intent(in) :: flip_fraction, got, expected
      write(error_unit, '(a)') "       particle at 0.25, old velocity 1.5; node velocities 1, 3; accelerations 0, 10; dt 0.1"
      if (flip_fraction >= 0) then
         write(error_unit, '(a, a, a, f5.2, a, f8.4, a, f8.4)') "       ", name, ", flip_fraction =", flip_fraction, &
            ": got", got, ", expected", expected
      else
         write(error_unit, '(a, a, a, f8.4, a, f8.4)') "       ", name, ": got", got, ", expected", expected
      end if
   end subroutine report_s51

   ! Properties, with random particles on a grid that does not start at 0 and does not have h = 1

   subroutine random_particles(xp, x0, h, nn)
      real(wp), intent(out) :: xp(:)
      real(wp), intent(in)  :: x0, h
      integer,  intent(in)  :: nn
      call random_number(xp)
      xp = x0 + xp*h*(nn - 1)
   end subroutine random_particles

   subroutine test_pic_uniform(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), vp(np), grid_vel(1-N_GHOST:nn+N_GHOST)

      call random_particles(xp, x0, h, nn)
      grid_vel = 2.5_wp
      call pic_velocity(xp, x0, h, nn, BASIS_LINEAR, grid_vel, vp)

      write(error_unit, '(a)')        "       200 random particles, every node at velocity 2.5"
      write(error_unit, '(a, 2f10.6)') "       smallest and largest particle velocity", minval(vp), maxval(vp)
      call check(error, all(abs(vp - 2.5_wp) < tol), "PIC does not reproduce a uniform velocity")
   end subroutine test_pic_uniform

   subroutine test_flip_no_acc(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), vp(np), vp_old(np), grid_acc(1-N_GHOST:nn+N_GHOST)

      call random_particles(xp, x0, h, nn)
      call random_number(vp)
      vp_old = vp
      grid_acc = 0.0_wp
      call flip_velocity(xp, x0, h, nn, BASIS_LINEAR, grid_acc, 0.1_wp, vp)

      write(error_unit, '(a)')         "       200 random particles and velocities, every node with zero acceleration"
      write(error_unit, '(a, es10.2)') "       largest change in particle velocity", maxval(abs(vp - vp_old))
      call check(error, all(abs(vp - vp_old) < tol), "FLIP changed the velocity without any acceleration")
   end subroutine test_flip_no_acc

   subroutine test_pic_momentum(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), mp(np), vp(np)
      real(wp) :: grid_mass(1-N_GHOST:nn+N_GHOST), grid_mom(1-N_GHOST:nn+N_GHOST), grid_vel(1-N_GHOST:nn+N_GHOST)

      call random_particles(xp, x0, h, nn)
      call random_number(mp)
      vp = 0.0_wp
      call particles_to_grid(xp, mp, vp, x0, h, nn, BASIS_LINEAR, grid_mass, grid_mom)
      call random_number(grid_vel)
      grid_vel = 2*grid_vel - 1
      call pic_velocity(xp, x0, h, nn, BASIS_LINEAR, grid_vel, vp)

      write(error_unit, '(a)')         "       200 random particles, random grid velocities"
      write(error_unit, '(a, f12.6)')  "       grid momentum, sum m_i v_i      ", sum(grid_mass*grid_vel)
      write(error_unit, '(a, f12.6)')  "       particle momentum, sum m_p v_p  ", sum(mp*vp)
      call check(error, abs(sum(mp*vp) - sum(grid_mass*grid_vel)) < tol*np, "PIC changed the total momentum")
   end subroutine test_pic_momentum

   subroutine test_flip_momentum(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: x0 = -1.3_wp, h = 0.37_wp, dt = 0.1_wp
      integer,  parameter :: nn = 12, np = 200
      real(wp) :: xp(np), mp(np), vp(np), vp_old(np)
      real(wp) :: grid_mass(1-N_GHOST:nn+N_GHOST), grid_mom(1-N_GHOST:nn+N_GHOST), grid_acc(1-N_GHOST:nn+N_GHOST)

      call random_particles(xp, x0, h, nn)
      call random_number(mp)
      call random_number(vp)
      vp_old = vp
      call particles_to_grid(xp, mp, vp, x0, h, nn, BASIS_LINEAR, grid_mass, grid_mom)
      call random_number(grid_acc)
      grid_acc = 2*grid_acc - 1
      call flip_velocity(xp, x0, h, nn, BASIS_LINEAR, grid_acc, dt, vp)

      write(error_unit, '(a)')        "       200 random particles, random grid accelerations, dt = 0.1"
      write(error_unit, '(a, f12.6)') "       change in particle momentum     ", sum(mp*(vp - vp_old))
      write(error_unit, '(a, f12.6)') "       dt * grid force, dt sum m_i a_i  ", dt*sum(grid_mass*grid_acc)
      call check(error, abs(sum(mp*(vp - vp_old)) - dt*sum(grid_mass*grid_acc)) < tol*np, &
                 "FLIP momentum change does not match the grid force")
   end subroutine test_flip_momentum

   ! S5.1 grid again, but the particle was moving at 5. PIC only sees the grid; FLIP adds to the particle's own velocity.

   subroutine test_memory(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: v_pic(1), v_flip(1), v_blend(1)

      v_pic = 5.0_wp
      call pic_velocity([0.25_wp], 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, with_ghosts(vel_s51), v_pic)
      v_flip = 5.0_wp
      call flip_velocity([0.25_wp], 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, with_ghosts(acc_s51), dt_s51, v_flip)
      v_blend = 5.0_wp
      call update_particle_velocity([0.25_wp], 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, &
                                       with_ghosts(vel_s51), with_ghosts(acc_s51), dt_s51, 0.99_wp, v_blend)

      write(error_unit, '(a)') "       particle at 0.25, old velocity 5; node velocities 1, 3; accelerations 0, 10; dt 0.1"
      write(error_unit, '(a, f8.4, a)') "       PIC          got", v_pic(1),   ", expected  1.5000 (forgets the 5)"
      write(error_unit, '(a, f8.4, a)') "       FLIP         got", v_flip(1),  ", expected  5.2500 (5 + 0.25)"
      write(error_unit, '(a, f8.4, a)') "       blend, 0.99  got", v_blend(1), ", expected  5.2125"

      call check(error, abs(v_pic(1) - 1.5_wp) < tol, "PIC used the old particle velocity")
      if (allocated(error)) return
      call check(error, abs(v_flip(1) - 5.25_wp) < tol, "FLIP did not keep the old particle velocity")
      if (allocated(error)) return
      call check(error, abs(v_blend(1) - 5.2125_wp) < tol, "wrong blended velocity")
   end subroutine test_memory

   ! Two particles of mass 1 in one cell, moving apart at +1 and -1, with no force. Total momentum 0, kinetic energy 1.
   ! P2G gives node velocities 0.5 and -0.5. PIC then gives the particles 0.25 and -0.25: energy falls to 0.0625.
   ! FLIP, with zero acceleration, keeps +1 and -1.

   subroutine test_energy(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: xp(2) = [0.25_wp, 0.75_wp], mp(2) = [1.0_wp, 1.0_wp], v_old(2) = [1.0_wp, -1.0_wp]
      real(wp) :: grid_mass(1-N_GHOST:2+N_GHOST)
      real(wp) :: grid_mom(1-N_GHOST:2+N_GHOST), grid_vel(1-N_GHOST:2+N_GHOST), grid_acc(1-N_GHOST:2+N_GHOST), v_pic(2), v_flip(2)

      call particles_to_grid(xp, mp, v_old, 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, grid_mass, grid_mom)
      grid_vel = 0.0_wp
      grid_vel(1:2) = grid_mom(1:2)/grid_mass(1:2)
      grid_acc = 0.0_wp
      call pic_velocity(xp, 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, grid_vel, v_pic)
      v_flip = v_old
      call flip_velocity(xp, 0.0_wp, 1.0_wp, 2, BASIS_LINEAR, grid_acc, 0.1_wp, v_flip)

      write(error_unit, '(a)')          "       particles at 0.25 and 0.75, mass 1, velocities +1 and -1, no force"
      write(error_unit, '(a, 2f9.4)')   "       node velocities         ", grid_vel(1:2)
      write(error_unit, '(a, 2f9.4, a, f8.4)') "       PIC velocities          ", v_pic,  ",  energy", 0.5_wp*sum(mp*v_pic**2)
      write(error_unit, '(a, 2f9.4, a, f8.4)') "       FLIP velocities         ", v_flip, ",  energy", 0.5_wp*sum(mp*v_flip**2)
      write(error_unit, '(a)')          "       expected: PIC 0.25, -0.25, energy 0.0625; FLIP 1, -1, energy 1"

      call check(error, all(abs(v_pic - [0.25_wp, -0.25_wp]) < tol), "wrong PIC velocities")
      if (allocated(error)) return
      call check(error, all(abs(v_flip - v_old) < tol), "FLIP changed the velocities without a force")
   end subroutine test_energy

   ! Quadratic, by hand: xp = 2.25, x0 = 0, h = 1, nodal values 1, 2, 4, 8, 16. Shape functions 1/32, 22/32 and
   ! 9/32 at nodes 2, 3 and 4, so the value at the particle is (2 + 88 + 72)/32 = 5.0625

   subroutine test_pic_quadratic(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: vp(1)
      vp = 99.0_wp
      call pic_velocity([2.25_wp], 0.0_wp, 1.0_wp, 5, BASIS_QUADRATIC, with_ghosts(NODAL), vp)
      write(error_unit, '(a, 2f10.4)') "       vp: got, expected", vp(1), 5.0625_wp
      call check(error, abs(vp(1) - 5.0625_wp) < tol, "wrong PIC velocity")
   end subroutine test_pic_quadratic

   subroutine test_flip_quadratic(error)
      !! From velocity 1 with dt = 0.1: 1 + 0.1*5.0625
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: vp(1)
      vp = 1.0_wp
      call flip_velocity([2.25_wp], 0.0_wp, 1.0_wp, 5, BASIS_QUADRATIC, with_ghosts(NODAL), &
                         0.1_wp, vp)
      write(error_unit, '(a, 2f10.4)') "       vp: got, expected", vp(1), 1.50625_wp
      call check(error, abs(vp(1) - 1.50625_wp) < tol, "wrong FLIP velocity")
   end subroutine test_flip_quadratic

end module test_g2p
