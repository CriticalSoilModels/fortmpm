! The cantilever of example/elastic_bar/cantilever.f90, with the mesh, the particles and the stiffness chosen at run time.
! No window in here: see app/cantilever_gui.f90.
module cantilever_model
   use fortmpm, only: wp, grid_2d_t, particles_2d_t, create_grid, set_wall, create_particles, step_motion, material_t, &
                      create_material, assign_particles, update_stress, mpm_status_t
   use critical_soil_models, only: linear_elastic_model, INTEGRATION_EULER
   implicit none
   private
   public :: cantilever_t, create_cantilever, advance_cantilever, thin_beam_tip

   ! Units: m, s, t, kN, kPa, per metre in z
   real(wp), parameter, public :: BEAM_LENGTH = 8.0_wp, BEAM_HEIGHT = 1.0_wp
   real(wp), parameter, public :: BEAM_BOTTOM = 2.0_wp      ! height of the underside above the edge of the grid
   real(wp), parameter :: POISSON = 0.25_wp, RHO = 2.0_wp, GRAVITY = 9.81_wp, CFL = 0.4_wp

   type :: cantilever_t
      type(grid_2d_t)      :: grid
      type(particles_2d_t) :: beam
      type(material_t)     :: materials(1)
      real(wp) :: young             !! Young's modulus, kPa
      real(wp) :: dt                !! time step, s
      real(wp) :: time              !! s
      integer  :: step              !! steps done
      integer  :: n_tip             !! number of particles in the last column, whose mean is the tip
      real(wp) :: tip               !! downward deflection of the tip, m
   end type cantilever_t

contains

   subroutine create_cantilever(model, n_high, ppc, basis, young, status)
      !! A straight beam at rest, held at its left end. Gravity acts from the first step.
      type(cantilever_t), intent(out) :: model
      integer,  intent(in) :: n_high   !! cells in the height of the beam
      integer,  intent(in) :: ppc      !! particles per cell in each direction
      integer,  intent(in) :: basis    !! BASIS_LINEAR or BASIS_QUADRATIC
      real(wp), intent(in) :: young    !! Young's modulus, kPa
      type(mpm_status_t), intent(out) :: status

      real(wp) :: h, shear_modulus, modulus

      h             = BEAM_HEIGHT/n_high
      shear_modulus = young/(2*(1 + POISSON))
      modulus       = 2*shear_modulus*(1 - POISSON)/(1 - 2*POISSON)   ! constrained modulus: its wave is the fastest

      model%young = young
      model%dt    = CFL*h/sqrt(modulus/RHO)
      model%time  = 0.0_wp
      model%step  = 0
      model%n_tip = n_high*ppc
      model%tip   = 0.0_wp

      call create_grid(model%grid, x_min=[0.0_wp, 0.0_wp], h=h, &
                       n_cells=[nint(BEAM_LENGTH/h) + 2, nint((BEAM_BOTTOM + BEAM_HEIGHT)/h) + 2], basis=basis, status=status)
      if (status%failed()) return
      call set_wall(model%grid, "left", "fixed")
      call create_particles(model%beam, x_min=[0.0_wp, BEAM_BOTTOM], length=[BEAM_LENGTH, BEAM_HEIGHT], &
                            np=[nint(BEAM_LENGTH/h), n_high]*ppc, rho=RHO, status=status)
      if (status%failed()) return
      model%beam%f_ext(2, :) = -model%beam%m*GRAVITY
      call create_material(model%materials(1), linear_elastic_model(G=shear_modulus, nu=POISSON))
      call assign_particles(model%materials, model%beam%mat, status)
   end subroutine create_cantilever

   subroutine advance_cantilever(model, duration, max_seconds, status)
      !! Runs the model until `duration` later, or until it has worked for max_seconds, so that a window stays responsive.
      type(cantilever_t), intent(inout) :: model
      real(wp), intent(in) :: duration      !! time in the model, s
      real(wp), intent(in) :: max_seconds   !! time on the clock, s
      type(mpm_status_t), intent(out) :: status

      real(wp) :: t_end
      integer  :: clock_start, clock_now, clock_rate, row, n_row

      t_end = model%time + duration
      call system_clock(clock_start, clock_rate)
      do while (model%time < t_end - 0.5_wp*model%dt)
         call step_motion(model%grid, model%beam, model%dt, "musl", 1.0_wp, status)
         if (status%failed()) return
         call update_stress(model%materials, model%beam%deps, INTEGRATION_EULER, model%beam%sig, status=status)
         if (status%failed()) return
         model%step = model%step + 1
         model%time = model%step*model%dt

         call system_clock(clock_now)
         if (real(clock_now - clock_start, wp) > max_seconds*clock_rate) exit
      end do

      ! Particles are numbered row by row, so the last one of each row is at the tip
      n_row     = model%beam%np/model%n_tip
      model%tip = 0.0_wp
      do row = 1, model%n_tip
         model%tip = model%tip + (model%beam%x_start(2, row*n_row) - model%beam%x(2, row*n_row))/model%n_tip
      end do
   end subroutine advance_cantilever

   pure function thin_beam_tip(young, time) result(tip)
      !! Exact deflection of the tip for a thin beam and small deflections, first three modes: see the example.
      real(wp), intent(in) :: young, time
      real(wp) :: tip

      real(wp), parameter :: b(3) = [1.8751_wp, 4.6941_wp, 7.8548_wp]
      real(wp), parameter :: p(3) = [1.5660_wp, -0.8679_wp, 0.5088_wp]
      real(wp) :: omega(3)

      omega = (b/BEAM_LENGTH)**2*sqrt(young/(1 - POISSON**2)*BEAM_HEIGHT**2/(12*RHO))
      tip   = sum(GRAVITY*p/omega**2*(1 - cos(omega*time)))
   end function thin_beam_tip

end module cantilever_model
