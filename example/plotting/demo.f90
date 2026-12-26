! Checks that plotting works. Run with: fpm run --example demo
! Model scripts go in the other folders of example/, grouped by what they test, one program per file.
program demo
   use fplotlib, only: dp, plot, xlabel, ylabel, title, grid, savefig
   implicit none
   integer, parameter :: n = 200
   real(dp), parameter :: pi = acos(-1.0_dp)
   real(dp) :: x(n)
   integer :: i

   x = [(2*pi*real(i - 1, dp)/real(n - 1, dp), i=1, n)]

   call plot(x, sin(x), "b-")
   call xlabel("$x$")
   call ylabel("$\sin(x)$")
   call title("fplotlib works")
   call grid(.true.)
   call execute_command_line("mkdir -p output/demo")
   call savefig("output/demo/demo.png")
   print *, "Wrote output/demo/demo.png"
end program demo
