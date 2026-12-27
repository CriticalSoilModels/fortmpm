! Plots that most runs need, drawn with fplotlib. For anything else, use fplotlib directly: draw_particles draws into the
! current plot, so it can be combined with other calls.
!
!   plot_history       one quantity over time, against the exact solution if there is one
!   plot_energy        kinetic, strain and total energy over time
!   draw_particles     2D particles, coloured by a value, in the current plot
!   animate_particles  a GIF of a frames_2d_t, see mpm_analysis.f90
module mod_mpm_plot
   use mod_mpm_kinds, only: wp
   use mod_mpm_analysis, only: frames_2d_t, make_folder, MAX_FPS
   use fplotlib, only: figure, clf, plot, scatter, colorbar, xlabel, ylabel, xlim, ylim, legend, savefig, set_aspect, &
                       subplots_adjust, &
                       add_frame, save_animation, draw_title => title, draw_grid => grid
   implicit none
   private
   public :: plot_history, plot_energy, draw_particles, animate_particles

   ! fplotlib turns the background of a GIF grey above about 16 million pixels in total (fplotlib issue 157)
   real(wp), parameter :: MAX_GIF_PIXELS = 15.5e6_wp

contains

   subroutine plot_history(filename, time, mpm, y_label, title, exact, x_label)
      !! One quantity over time. MPM is a dashed blue line, the exact solution a black one.
      character(*), intent(in) :: filename              !! its folder is made if needed
      real(wp),     intent(in) :: time(:), mpm(:)
      character(*), intent(in) :: y_label, title
      real(wp),     intent(in), optional :: exact(:)
      character(*), intent(in), optional :: x_label     !! left out: time (s)

      call make_folder(filename)
      call figure()
      if (present(exact)) then
         call plot(time, exact, "k-", label="exact")
         call plot(time, mpm, "b--", label="MPM")
         call legend()
      else
         call plot(time, mpm, "b-")
      end if
      if (present(x_label)) then
         call xlabel(x_label)
      else
         call xlabel("time (s)")
      end if
      call ylabel(y_label)
      call draw_title(title)
      call draw_grid(.true.)
      call savefig(filename)
      print '(a)', "Wrote "//filename
   end subroutine plot_history

   subroutine plot_energy(filename, time, kinetic, strain, x_label)
      !! Kinetic and strain energy over time, and their sum, which should stay the same if nothing takes energy out.
      character(*), intent(in) :: filename              !! its folder is made if needed
      real(wp),     intent(in) :: time(:), kinetic(:), strain(:)
      character(*), intent(in), optional :: x_label     !! left out: time (s)

      call make_folder(filename)
      call figure()
      call plot(time, kinetic, "r-", label="kinetic")
      call plot(time, strain, "b-", label="strain")
      call plot(time, kinetic + strain, "k-", label="total")
      if (present(x_label)) then
         call xlabel(x_label)
      else
         call xlabel("time (s)")
      end if
      call ylabel("energy")
      call draw_title("Energy budget")
      call legend()
      call draw_grid(.true.)
      call savefig(filename)
      print '(a)', "Wrote "//filename
   end subroutine plot_energy

   subroutine draw_particles(x, x_min, x_max, values, vmin, vmax, cmap, marker_size)
      !! 2D particles in the current plot, with the limits and axis names set. With values they get colours and a colour bar.
      real(wp), intent(in) :: x(:,:)                    !! particle positions (2, np)
      real(wp), intent(in) :: x_min(2), x_max(2)        !! corners of the picture
      real(wp), intent(in), optional :: values(:)       !! one number per particle (np); left out: all blue
      real(wp), intent(in), optional :: vmin, vmax      !! values at the ends of the colour bar; left out: smallest and largest
      character(*), intent(in), optional :: cmap        !! colour map; left out: viridis
      real(wp), intent(in), optional :: marker_size     !! area of a marker; left out: 8

      real(wp) :: low, high, area

      area = 8.0_wp
      if (present(marker_size)) area = marker_size

      if (present(values)) then
         low  = minval(values)
         high = maxval(values)
         if (present(vmin)) low  = vmin
         if (present(vmax)) high = vmax
         if (.not. high > low) high = low + 1.0_wp      ! all the same: any range will do
         if (present(cmap)) then
            call scatter(x(1, :), x(2, :), s=area, cvals=values, cmap=cmap, vmin=low, vmax=high)
         else
            call scatter(x(1, :), x(2, :), s=area, cvals=values, cmap="viridis", vmin=low, vmax=high)
         end if
         call colorbar()
      else
         call scatter(x(1, :), x(2, :), s=area, c="blue")
      end if

      call xlim(x_min(1), x_max(1))
      call ylim(x_min(2), x_max(2))
      call xlabel("x (m)")
      call ylabel("y (m)")
   end subroutine draw_particles

   subroutine animate_particles(filename, frames, x_min, x_max, title, with_values, vmin, vmax, cmap, marker_size, &
                                line, line_label, fps)
      !! GIF of the recorded pictures. The colours mean the same in all of them, and x and y have the same scale.
      character(*),      intent(in) :: filename              !! its folder is made if needed
      type(frames_2d_t), intent(in) :: frames
      real(wp),          intent(in) :: x_min(2), x_max(2)    !! corners of the picture
      character(*),      intent(in) :: title                 !! the time is added to it
      logical,           intent(in), optional :: with_values !! .false.: all particles blue
      real(wp),          intent(in), optional :: vmin, vmax  !! left out: smallest and largest value of all pictures
      character(*),      intent(in), optional :: cmap
      real(wp),          intent(in), optional :: marker_size
      real(wp),          intent(in), optional :: line(:,:)   !! a line in every picture (2, n), e.g. the shape at the start
      character(*),      intent(in), optional :: line_label
      real(wp),          intent(in), optional :: fps         !! pictures per second, at most 60; left out: 20

      real(wp) :: figsize(2)
      character(20) :: time_text
      real(wp) :: low, high, rate
      logical  :: has_colours
      integer  :: f

      has_colours = .true.
      if (present(with_values)) has_colours = with_values
      rate = 20.0_wp
      if (present(fps)) rate = min(fps, real(MAX_FPS, wp))
      low  = minval(frames%values)
      high = maxval(frames%values)
      if (present(vmin)) low  = vmin
      if (present(vmax)) high = vmax

      figsize = [8.0_wp, max(3.0_wp, min(8.0_wp, 6.4_wp*(x_max(2) - x_min(2))/(x_max(1) - x_min(1)) + 1.0_wp))]
      call make_folder(filename)
      call figure(figsize=figsize, dpi=min(90.0_wp, sqrt(MAX_GIF_PIXELS/((frames%n_frames + 1)*product(figsize)))))
      do f = 0, frames%next - 1
         call clf()
         call subplots_adjust(left=0.08_wp, right=0.97_wp, bottom=0.15_wp, top=0.9_wp)
         if (has_colours) then
            call draw_particles(frames%x(:, :, f), x_min, x_max, frames%values(:, f), low, high, cmap, marker_size)
         else
            call draw_particles(frames%x(:, :, f), x_min, x_max, marker_size=marker_size)
         end if
         call set_aspect(1.0_wp)
         if (present(line)) then
            if (present(line_label)) then
               call plot(line(1, :), line(2, :), "k--", label=line_label)
               call legend(loc="upper right")
            else
               call plot(line(1, :), line(2, :), "k--")
            end if
         end if
         write(time_text, '(a, f0.3, a)') "t = ", frames%time(f), " s"
         if (time_text(5:5) == ".") time_text = "t = 0"//time_text(5:)
         call draw_title(title//", "//trim(time_text))
         call add_frame()
      end do
      call save_animation(filename, fps=rate)
      print '(a)', "Wrote "//filename
   end subroutine animate_particles

end module mod_mpm_plot
