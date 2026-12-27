! The model of the GUI must give the same as example/elastic_bar/cantilever.f90, and restarting must start afresh.
program check_model
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, mpm_status_t
   use cantilever_model, only: cantilever_t, create_cantilever, advance_cantilever, thin_beam_tip
   implicit none
   type(cantilever_t) :: model
   type(mpm_status_t) :: status
   real(wp) :: largest, largest_exact
   integer  :: k, run, n_high, ppc, basis

   do run = 1, 2
      call create_cantilever(model, n_high=4, ppc=2, basis=BASIS_QUADRATIC, young=1.0e6_wp, status=status)
      largest       = 0
      largest_exact = 0
      do k = 1, 3000
         call advance_cantilever(model, model%dt, 1.0_wp, status)
         if (status%failed()) error stop "the model failed"
         largest       = max(largest, model%tip)
         largest_exact = max(largest_exact, thin_beam_tip(model%young, model%time))
      end do
      print '(a, 2f10.4)', "largest deflection of the tip, MPM and thin beam (mm): ", 1000*largest, 1000*largest_exact
      if (abs(1000*largest - 232.1214_wp) > 1.0e-3_wp) error stop "not the deflection of the example"
      if (abs(1000*largest_exact - 228.895_wp) > 1.0e-2_wp) error stop "not the exact deflection of the example"
   end do

   ! Every mesh the window offers must at least run
   do n_high = 1, 12
      do ppc = 1, 4
         do basis = min(BASIS_LINEAR, BASIS_QUADRATIC), max(BASIS_LINEAR, BASIS_QUADRATIC)
            call create_cantilever(model, n_high, ppc, basis, 1.0e6_wp, status)
            if (status%failed()) error stop "a mesh could not be made"
            call advance_cantilever(model, 5*model%dt, 1.0_wp, status)
            if (status%failed() .or. model%step /= 5) error stop "a mesh does not run"
         end do
      end do
   end do
   print '(a)', "All checks passed"
end program check_model
