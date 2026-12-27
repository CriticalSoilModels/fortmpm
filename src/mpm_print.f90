! Printing results, so that every program prints them the same way: a label, the value and its unit, lined up.
!
!   call print_heading("Cantilever")
!   call print_result("steps", n_steps)
!   call print_result("largest deflection", w, "mm", exact=w_exact)
!
!   call print_columns([character(12) :: "time (s)", "front (m)"])
!   call print_row([t, front])
module mod_mpm_print
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: print_heading, print_result, print_columns, print_row

   ! Generic: the type of the value picks the version. An array prints its values next to each other

   interface print_result
      module procedure print_real, print_reals, print_integer, print_text
   end interface print_result

   integer, parameter :: LABEL_WIDTH = 48, NUMBER_WIDTH = 13, COLUMN_WIDTH = 17

contains

   subroutine print_heading(text)
      character(*), intent(in) :: text

      print '(a)', "---- "//text//" ----"
   end subroutine print_heading

   subroutine print_real(label, value, unit, exact)
      character(*), intent(in) :: label
      real(wp),     intent(in) :: value
      character(*), intent(in), optional :: unit
      real(wp),     intent(in), optional :: exact   !! printed after it, to compare with

      if (present(exact)) then
         call print_reals(label, [value], unit, [exact])
      else
         call print_reals(label, [value], unit)
      end if
   end subroutine print_real

   subroutine print_reals(label, values, unit, exact)
      character(*), intent(in) :: label
      real(wp),     intent(in) :: values(:)
      character(*), intent(in), optional :: unit
      real(wp),     intent(in), optional :: exact(:)

      character(:), allocatable :: line, unit_text
      integer :: i

      unit_text = ""
      if (present(unit)) unit_text = " "//unit

      line = padded(label)
      do i = 1, size(values)
         line = line//number_text(values(i))
      end do
      line = line//unit_text
      if (present(exact)) then
         line = line//"   exact"
         do i = 1, size(exact)
            line = line//number_text(exact(i))
         end do
         line = line//unit_text
      end if
      print '(a)', line
   end subroutine print_reals

   subroutine print_integer(label, value, unit)
      character(*), intent(in) :: label
      integer,      intent(in) :: value
      character(*), intent(in), optional :: unit

      character(NUMBER_WIDTH) :: number

      write(number, '(i0)') value
      number = adjustr(number)
      if (present(unit)) then
         print '(a)', padded(label)//number//" "//unit
      else
         print '(a)', padded(label)//number
      end if
   end subroutine print_integer

   subroutine print_text(label, value)
      character(*), intent(in) :: label
      character(*), intent(in) :: value

      print '(a)', padded(label)//" "//value
   end subroutine print_text

   subroutine print_columns(names)
      !! The names above a table. Then call print_row for each row.
      character(*), intent(in) :: names(:)

      character(:), allocatable :: line
      character(COLUMN_WIDTH) :: name
      integer :: i

      line = ""
      do i = 1, size(names)
         name = names(i)
         line = line//adjustr(name)
      end do
      print '(a)', line
   end subroutine print_columns

   subroutine print_row(values)
      real(wp), intent(in) :: values(:)   !! one per column

      character(:), allocatable :: line
      integer :: i

      line = ""
      do i = 1, size(values)
         line = line//repeat(" ", COLUMN_WIDTH - NUMBER_WIDTH)//number_text(values(i))
      end do
      print '(a)', line
   end subroutine print_row

   pure function padded(label) result(text)
      !! The label, filled up with spaces so that the values line up. A longer label is kept whole.
      character(*), intent(in) :: label
      character(max(LABEL_WIDTH, len(label))) :: text

      text = label
   end function padded

   pure function number_text(value) result(text)
      !! Whole numbers without decimals, numbers of ordinary size with four, and very small or large ones with an exponent.
      real(wp), intent(in) :: value
      character(NUMBER_WIDTH) :: text

      if (abs(value) < 1.0e7_wp .and. abs(value - anint(value)) <= 0.0_wp) then
         write(text, '(i0)') nint(value)
      else if (abs(value) >= 1.0e-2_wp .and. abs(value) < 1.0e6_wp) then
         write(text, '(f13.4)') value
      else
         write(text, '(es13.3)') value
      end if
      text = adjustr(text)
   end function number_text

end module mod_mpm_print
