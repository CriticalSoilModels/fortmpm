! Window for the cantilever: change the mesh, the particles or the stiffness, and watch it swing. No recompiling.
! Run with: pixi run gui
!
! cantilever_gui --screenshot file.png   runs for a moment, saves a picture of the window and stops
module cantilever_window
   use qt
   use fortmpm, only: wp, BASIS_LINEAR, BASIS_QUADRATIC, mpm_status_t
   use cantilever_model, only: cantilever_t, create_cantilever, advance_cantilever, thin_beam_tip, &
                               BEAM_LENGTH, BEAM_HEIGHT, BEAM_BOTTOM
   implicit none

   integer,  parameter :: TICK_MS = 33               ! milliseconds between pictures
   real(wp), parameter :: WORK_SECONDS = 0.025_wp    ! of those, at most this long for the model
   integer,  parameter :: MAX_HISTORY = 20000

   type :: gui_t
      ! Window
      type(QMainWindow)    :: window
      type(QtfWidget)      :: canvas
      type(QTimer)         :: timer
      type(QSpinBox)       :: n_high, ppc
      type(QComboBox)      :: basis
      type(QDoubleSpinBox) :: young, speed
      type(QPushButton)    :: run_button, restart_button
      type(QLabel)         :: info
      type(QStatusBar)     :: message
      logical :: is_running = .false.
      character(:), allocatable :: screenshot
      integer :: ticks_left = 40

      ! Model and what is drawn of it
      type(cantilever_t) :: model
      real(wp) :: sig_max = 1.0_wp                   ! largest stress so far, for the colours
      integer  :: n = 0                              ! points in the history
      real(wp) :: time(MAX_HISTORY), tip(MAX_HISTORY), exact(MAX_HISTORY)
   end type gui_t

contains

   ! ---- Model --------------------------------------------------------------------------------

   subroutine restart(s)
      !! A new model with the numbers in the window.
      type(gui_t), intent(inout) :: s
      type(mpm_status_t) :: status

      call create_cantilever(s%model, s%n_high%value(), s%ppc%value(), &
                             merge(BASIS_QUADRATIC, BASIS_LINEAR, s%basis%currentIndex() == 0), &
                             1.0e6_wp*s%young%value(), status)
      s%sig_max  = 1.0_wp
      s%n        = 1
      s%time(1)  = 0.0_wp
      s%tip(1)   = 0.0_wp
      s%exact(1) = 0.0_wp
      if (status%failed()) call stop_with(s, status%message)
      call show_info(s)
      call s%canvas%update()
   end subroutine restart

   subroutine stop_with(s, text)
      type(gui_t),  intent(inout) :: s
      character(*), intent(in)    :: text
      call set_running(s, .false.)
      call s%message%showMessage(trim(text))
   end subroutine stop_with

   subroutine set_running(s, is_running)
      type(gui_t), intent(inout) :: s
      logical,     intent(in)    :: is_running
      s%is_running = is_running
      if (is_running) then
         call s%run_button%setText("Pause")
         call s%message%showMessage("Running")
      else
         call s%run_button%setText("Run")
         call s%message%showMessage("Paused")
      end if
   end subroutine set_running

   subroutine show_info(s)
      type(gui_t), intent(inout) :: s
      character(200) :: text

      write(text, '(a, i0, a, f6.4, a, es9.2, a, i0, a, f6.3, a, f7.1, a)') "Particles: ", s%model%beam%np, &
         new_line("a")//"Cell size: ", s%model%grid%h, " m"//new_line("a")//"Time step: ", s%model%dt, &
         " s"//new_line("a")//"Steps: ", s%model%step, new_line("a")//"Time: ", s%model%time, &
         " s"//new_line("a")//"Tip: ", 1000*s%model%tip, " mm"
      call s%info%setText(trim(text))
   end subroutine show_info

   ! ---- What the buttons and the timer do ----------------------------------------------------

   subroutine on_tick(data)
      class(*), intent(inout), optional :: data
      type(mpm_status_t) :: status
      type(QPixmap) :: picture

      select type (s => data)
      type is (gui_t)
         if (s%is_running) then
            call advance_cantilever(s%model, 0.01_wp*s%speed%value()*TICK_MS/1000.0_wp, WORK_SECONDS, status)
            if (status%failed()) call stop_with(s, status%message)
            s%sig_max = max(s%sig_max, maxval(abs(s%model%beam%sig(1, :))))
            if (s%n < MAX_HISTORY) then
               s%n = s%n + 1
               s%time(s%n)  = s%model%time
               s%tip(s%n)   = s%model%tip
               s%exact(s%n) = thin_beam_tip(s%model%young, s%model%time)
            else
               call stop_with(s, "The graph is full: press Restart")
            end if
            call show_info(s)
            call s%canvas%update()
         end if
         if (allocated(s%screenshot)) then
            s%ticks_left = s%ticks_left - 1
            if (s%ticks_left == 0) then
               picture = s%window%grab()
               if (.not. picture%save(s%screenshot)) print '(a)', "Could not write "//s%screenshot
               call picture%delete()
               call QApplication_quit()
            end if
         end if
      end select
   end subroutine on_tick

   subroutine on_run(data)
      class(*), intent(inout), optional :: data
      select type (s => data)
      type is (gui_t)
         call set_running(s, .not. s%is_running)
      end select
   end subroutine on_run

   subroutine on_restart(data)
      class(*), intent(inout), optional :: data
      select type (s => data)
      type is (gui_t)
         call restart(s)
      end select
   end subroutine on_restart

   subroutine on_new_integer(value, data)
      !! A new mesh, number of particles or basis: start again with it.
      integer,  intent(in) :: value
      class(*), intent(inout), optional :: data
      select type (s => data)
      type is (gui_t)
         call restart(s)
      end select
   end subroutine on_new_integer

   subroutine on_new_real(value, data)
      real(wp), intent(in) :: value
      class(*), intent(inout), optional :: data
      select type (s => data)
      type is (gui_t)
         call restart(s)
      end select
   end subroutine on_new_real

   ! ---- Drawing ------------------------------------------------------------------------------

   subroutine on_paint(painter, data)
      type(QPainter), intent(inout) :: painter
      class(*), intent(inout), optional :: data
      integer :: w, h

      select type (s => data)
      type is (gui_t)
         w = painter%deviceWidth()
         h = painter%deviceHeight()
         call painter%setRenderHint(QPainter_Antialiasing)
         call painter%fillRect(0, 0, w, h, Qt_white)
         call painter%setFont(QFont(pointSize=9.0_wp))
         call draw_beam(painter, s, real(w, wp), 0.55_wp*h)
         call draw_history(painter, s, real(w, wp), 0.55_wp*h, real(h, wp))
      end select
   end subroutine on_paint

   subroutine draw_beam(painter, s, width, height)
      !! The grid and the particles, at the same scale in both directions, in the top part of the canvas.
      type(QPainter), intent(inout) :: painter
      type(gui_t),    intent(in)    :: s
      real(wp),       intent(in)    :: width, height

      real(wp), parameter :: margin = 30.0_wp
      real(wp) :: scale, x0, y0, x, y, d, red_blue
      integer  :: i, p_i, n_x, n_y
      type(QColor) :: colour

      associate (grid => s%model%grid, beam => s%model%beam)
         scale = min((width - 2*margin)/grid%x_max(1), (height - 2*margin)/grid%x_max(2))
         x0    = margin
         y0    = height - 0.5_wp*(height - scale*grid%x_max(2)) + 0.5_wp*margin

         ! Grid
         call painter%setPen(QPen(QColor(225, 224, 218), 1.0_wp))
         n_x = nint(grid%x_max(1)/grid%h)
         n_y = nint(grid%x_max(2)/grid%h)
         do i = 0, n_x
            x = x0 + scale*i*grid%h
            call painter%drawLine(x, y0, x, y0 - scale*grid%x_max(2))
         end do
         do i = 0, n_y
            y = y0 - scale*i*grid%h
            call painter%drawLine(x0, y, x0 + scale*grid%x_max(1), y)
         end do

         ! Wall
         call painter%setPen(QPen(Qt_black, 4.0_wp))
         call painter%drawLine(x0, y0, x0, y0 - scale*grid%x_max(2))

         ! Particles: red is pull, blue is push, grey is no stress
         call painter%setPen(QPen(style=Qt_NoPen))
         d = max(2.0_wp, 0.7_wp*scale*BEAM_HEIGHT/s%model%n_tip)
         do p_i = 1, beam%np
            red_blue = max(-1.0_wp, min(1.0_wp, beam%sig(1, p_i)/s%sig_max))
            if (red_blue >= 0) then
               colour = QColor(nint(200 - 20*red_blue), nint(200 - 196*red_blue), nint(200 - 162*red_blue))
            else
               colour = QColor(nint(200 + 141*red_blue), nint(200 + 124*red_blue), nint(200 - 8*red_blue))
            end if
            call painter%setBrush(colour)
            call painter%drawEllipse(x0 + scale*beam%x(1, p_i) - d/2, y0 - scale*beam%x(2, p_i) - d/2, d, d)
         end do
      end associate

      call painter%setPen(Qt_black)
      call painter%drawText(margin, 18.0_wp, "Stress along the beam: red is pull, blue is push")
   end subroutine draw_beam

   subroutine draw_history(painter, s, width, top, bottom)
      !! Deflection of the tip over time, against the thin beam.
      type(QPainter), intent(inout) :: painter
      type(gui_t),    intent(in)    :: s
      real(wp),       intent(in)    :: width, top, bottom

      real(wp) :: x0, x1, y0, y1, t_max, w_max, y, x
      character(20) :: label
      integer :: i

      x0 = 60
      x1 = width - 20
      y0 = top + 30
      y1 = bottom - 35
      t_max = max(0.5_wp, 1.05_wp*s%time(s%n))
      w_max = 1.1_wp*max(0.05_wp, maxval(s%tip(:s%n)), maxval(s%exact(:s%n)))

      do i = 0, 4
         call painter%setPen(QPen(Qt_lightGray, 1.0_wp))
         y = y1 - i*(y1 - y0)/4
         x = x0 + i*(x1 - x0)/4
         call painter%drawLine(x0, y, x1, y)
         call painter%drawLine(x, y0, x, y1)
         call painter%setPen(Qt_black)
         write(label, '(f8.0)') 1000*w_max*i/4
         label = adjustl(label)
         call painter%drawText(8.0_wp, y + 4, label(:index(label, ".") - 1))
         write(label, '(f8.2)') t_max*i/4
         call painter%drawText(x - 12, y1 + 15, trim(adjustl(label)))
      end do
      call painter%drawText(x0, y0 - 10, "Deflection of the tip (mm) over time (s)")

      call painter%setPen(QPen(Qt_black, 1.5_wp))
      call painter%drawPolyline(x0 + s%time(:s%n)/t_max*(x1 - x0), y1 - s%exact(:s%n)/w_max*(y1 - y0))
      call painter%drawText(x1 - 180, y0 - 10, "black: thin beam")
      call painter%setPen(QPen(QColor(37, 125, 224), 2.0_wp))
      call painter%drawPolyline(x0 + s%time(:s%n)/t_max*(x1 - x0), y1 - s%tip(:s%n)/w_max*(y1 - y0))
      call painter%drawText(x1 - 70, y0 - 10, "blue: MPM")
   end subroutine draw_history

   ! ---- The window ---------------------------------------------------------------------------

   subroutine build_window(s)
      type(gui_t), intent(inout), target :: s
      type(QWidget)     :: centre, panel
      type(QHBoxLayout) :: columns
      type(QVBoxLayout) :: rows
      type(QFormLayout) :: form

      s%window = QMainWindow()
      call s%window%setWindowTitle("fortMPM: cantilever")
      centre  = QWidget()
      columns = QHBoxLayout(centre)
      panel   = QWidget()
      call panel%setFixedWidth(270)
      rows = QVBoxLayout(panel)
      form = QFormLayout()

      s%n_high = QSpinBox()
      call s%n_high%setRange(1, 12)
      call s%n_high%setValue(4)
      call s%n_high%setToolTip("The cell size is the height of the beam, 1 m, divided by this")
      call form%addRow("Cells in the height", s%n_high)

      s%ppc = QSpinBox()
      call s%ppc%setRange(1, 4)
      call s%ppc%setValue(2)
      call s%ppc%setToolTip("In each direction: 2 means 4 particles in a cell")
      call form%addRow("Particles per cell side", s%ppc)

      s%basis = QComboBox()
      call s%basis%addItems([character(9) :: "Quadratic", "Linear"])
      call form%addRow("Shape functions", s%basis)

      s%young = QDoubleSpinBox()
      call s%young%setRange(0.3_wp, 10.0_wp)
      call s%young%setSingleStep(0.1_wp)
      call s%young%setValue(1.0_wp)
      call s%young%setSuffix(" GPa")
      call form%addRow("Young's modulus", s%young)

      s%speed = QDoubleSpinBox()
      call s%speed%setRange(1.0_wp, 100.0_wp)
      call s%speed%setSingleStep(5.0_wp)
      call s%speed%setDecimals(0)
      call s%speed%setValue(20.0_wp)
      call s%speed%setSuffix(" %")
      call s%speed%setToolTip("A fine mesh can be slower than this")
      call form%addRow("Speed, of real time", s%speed)
      call rows%addLayout(form)

      s%run_button     = QPushButton("Run")
      s%restart_button = QPushButton("Restart")
      s%info           = QLabel("")
      call rows%addWidget(s%run_button)
      call rows%addWidget(s%restart_button)
      call rows%addWidget(s%info)
      call rows%addStretch()

      s%canvas = QtfWidget()
      call s%canvas%setMinimumSize(560, 460)
      call columns%addWidget(panel)
      call columns%addWidget(s%canvas, stretch=1)
      call s%window%setCentralWidget(centre)
      s%message = s%window%statusBar()

      call restart(s)
      call s%run_button%clicked%connect(on_run, s)
      call s%restart_button%clicked%connect(on_restart, s)
      call s%n_high%valueChanged%connect(on_new_integer, s)
      call s%ppc%valueChanged%connect(on_new_integer, s)
      call s%basis%currentIndexChanged%connect(on_new_integer, s)
      call s%young%valueChanged%connect(on_new_real, s)
      call s%canvas%paintEvent%connect(on_paint, s)
      s%timer = QTimer()
      call s%timer%timeout%connect(on_tick, s)
      call s%timer%start(TICK_MS)
      call s%message%showMessage("Press Run")
      call s%window%resize(1050, 640)
      call s%window%show()
   end subroutine build_window

end module cantilever_window

program cantilever_gui
   use qt
   use cantilever_window, only: gui_t, build_window, set_running
   implicit none
   type(QApplication) :: app
   type(gui_t), allocatable, target :: s
   character(1024) :: argument
   integer :: code

   app = QApplication()
   allocate(s)
   call build_window(s)

   call get_command_argument(1, argument)
   if (argument == "--screenshot") then
      call get_command_argument(2, argument)
      s%screenshot = trim(argument)
      call s%speed%setValue(100.0_8)
      call s%n_high%setValue(5)            ! as if someone changed it in the window
      call set_running(s, .true.)
   end if
   code = app%exec()
end program cantilever_gui
