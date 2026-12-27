! Newton's second law on the grid.
module mod_mpm_grid
   use mod_mpm_kinds, only: wp
   implicit none
   private
   public :: fold_ghosts, update_grid, mirror_ghosts

   ! Generic: grid_mom(:) picks the 1D version, grid_mom(:,:) the 2D one. The same for the others.

   interface fold_ghosts
      module procedure fold_ghosts_1d, fold_ghosts_2d
   end interface fold_ghosts

   interface update_grid
      module procedure update_grid_1d, update_grid_2d
   end interface update_grid

   interface mirror_ghosts
      module procedure mirror_ghosts_1d, mirror_ghosts_2d
   end interface mirror_ghosts

contains

   pure subroutine update_grid_1d(nn, grid_mass, grid_mom, grid_f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      !! Nodal acceleration, and nodal velocity at the end of the step.
      !! Both are zero at fixed nodes and at empty nodes (mass not above min_mass).
      integer,  intent(in)  :: nn            !! number of nodes, ghosts included
      real(wp), intent(in)  :: grid_mass(nn)  !! nodal mass
      real(wp), intent(in)  :: grid_mom(nn)   !! nodal momentum at the start of the step, from P2G
      real(wp), intent(in)  :: grid_f(nn)     !! total nodal force, internal plus external
      real(wp), intent(in)  :: dt            !! time step
      logical,  intent(in)  :: is_fixed(nn)   !! true where the node is held still
      real(wp), intent(in)  :: min_mass      !! nodes at or below this mass count as empty
      real(wp), intent(out) :: grid_acc(nn)   !! nodal acceleration
      real(wp), intent(out) :: grid_vel(nn)   !! nodal velocity at the end of the step

      ! Local variables
      integer  :: n_i
      real(wp) :: mass, mom

      ! Zero so we can cycle without values leaking from allocation
      grid_acc = 0.0_wp
      grid_vel = 0.0_wp

      ! Each node only touches its own entries, so the iterations are independent
      do concurrent (n_i = 1:nn) local(mass, mom)
         
         mass = grid_mass(n_i)
   
         if (mass <= min_mass .or. is_fixed(n_i)) then
            ! The mass is too small or zero OR the element is fixed and we don't need ot update, skip this element
            ! the reason we can skip for is_fixed is because we already zeroed the grid_vel and grid_acc above
            cycle
         end if

         grid_acc(n_i) = grid_f(n_i) / mass
         
         ! don't need to track momentum update since the grid is just for a scratch pad
         mom = grid_mom(n_i) + grid_f(n_i) * dt

         grid_vel(n_i) = mom / mass         
      end do

   end subroutine update_grid_1d

   ! ---- Fixed walls ----------------------------------------------------------------------------
   !
   ! Quadratic shape functions spread a particle near a wall onto the ghost node behind it, so holding the wall node
   ! still is not enough. The ghost must move opposite to its mirror node, the first node inside:
   !
   !    node      1   |   2       3       4
   !            ghost | wall    mirror              v(1) = -v(3), so the wall itself stays still
   !
   ! Knowing one of the two gives the other, so they are solved as one node: fold_ghosts before update_grid, and
   ! mirror_ghosts after it. A wall is an end of the domain whose node is fixed. A free end needs neither.
   !
   ! Which nodes these are comes in as lists, made by create_grid: ghost(k) is behind wall(k) and mirrors mirror(k).

   pure subroutine fold_ghosts_1d(ghost, wall, mirror, is_fixed, grid_mass, grid_mom, grid_f)
      !! At each fixed wall, add the ghost node's share to its mirror node. Call before update_grid.
      integer,  intent(in)    :: ghost(:)       !! ghost nodes
      integer,  intent(in)    :: wall(:)        !! the wall node of each
      integer,  intent(in)    :: mirror(:)      !! the mirror node of each
      logical,  intent(in)    :: is_fixed(:)    !! true where the node is held still
      real(wp), intent(inout) :: grid_mass(:)   !! nodal mass
      real(wp), intent(inout) :: grid_mom(:)    !! nodal momentum
      real(wp), intent(inout) :: grid_f(:)      !! total nodal force

      integer :: k

      do k = 1, size(ghost)
         if (.not. is_fixed(wall(k))) cycle
         ! Mass adds up. Momentum and force change sign, because the ghost moves the opposite way.
         grid_mass(mirror(k)) = grid_mass(mirror(k)) + grid_mass(ghost(k))
         grid_mom(mirror(k))  = grid_mom(mirror(k)) - grid_mom(ghost(k))
         grid_f(mirror(k))    = grid_f(mirror(k)) - grid_f(ghost(k))
      end do
   end subroutine fold_ghosts_1d

   pure subroutine mirror_ghosts_1d(ghost, wall, mirror, is_fixed, grid_acc, grid_vel)
      !! At each fixed wall, make the ghost node move opposite to its mirror node. Call after update_grid.
      integer,  intent(in)    :: ghost(:)      !! ghost nodes
      integer,  intent(in)    :: wall(:)       !! the wall node of each
      integer,  intent(in)    :: mirror(:)     !! the mirror node of each
      logical,  intent(in)    :: is_fixed(:)   !! true where the node is held still
      real(wp), intent(inout) :: grid_acc(:)   !! nodal acceleration
      real(wp), intent(inout) :: grid_vel(:)   !! nodal velocity at the end of the step

      integer :: k

      do k = 1, size(ghost)
         if (.not. is_fixed(wall(k))) cycle
         grid_acc(ghost(k)) = -grid_acc(mirror(k))
         grid_vel(ghost(k)) = -grid_vel(mirror(k))
      end do
   end subroutine mirror_ghosts_1d

   ! ---- 2D -------------------------------------------------------------------------------------

   pure subroutine update_grid_2d(nn, grid_mass, grid_mom, grid_f, dt, is_fixed, min_mass, grid_acc, grid_vel)
      !! Nodal acceleration, and nodal velocity at the end of the step.
      !! Both are zero at empty nodes (mass not above min_mass), and in every direction in which a node is fixed.
      integer,  intent(in)  :: nn                !! number of nodes, ghosts included
      real(wp), intent(in)  :: grid_mass(nn)     !! nodal mass
      real(wp), intent(in)  :: grid_mom(2, nn)   !! nodal momentum at the start of the step, from P2G
      real(wp), intent(in)  :: grid_f(2, nn)     !! total nodal force, internal plus external
      real(wp), intent(in)  :: dt                !! time step
      logical,  intent(in)  :: is_fixed(2, nn)   !! true where the node cannot move in x (row 1) or y (row 2)
      real(wp), intent(in)  :: min_mass          !! nodes at or below this mass count as empty
      real(wp), intent(out) :: grid_acc(2, nn)   !! nodal acceleration
      real(wp), intent(out) :: grid_vel(2, nn)   !! nodal velocity at the end of the step

      integer :: n_i, d   ! node and direction

      grid_acc = 0.0_wp
      grid_vel = 0.0_wp

      ! Each node only touches its own entries, so the iterations are independent
      do concurrent (n_i = 1:nn) local(d)
         if (grid_mass(n_i) <= min_mass) cycle

         do d = 1, 2
            if (is_fixed(d, n_i)) cycle
            grid_acc(d, n_i) = grid_f(d, n_i) / grid_mass(n_i)
            grid_vel(d, n_i) = (grid_mom(d, n_i) + grid_f(d, n_i) * dt) / grid_mass(n_i)
         end do
      end do
   end subroutine update_grid_2d

   ! Walls in 2D follow the 1D rule, one direction at a time. A node is on a wall if it is fixed in the normal direction,
   ! the one pointing through the wall. Then, for each component of the motion:
   !    fixed at the wall:  the ghost moves opposite to its mirror node, so the velocity at the wall is zero
   !    free at the wall:   the ghost moves with its mirror node, so the soil slides along the wall without friction
   !
   ! The lists hold the ghosts beside the left and right walls first, for every row, then those below and above, for
   ! every column. That order takes care of the corners: a corner ghost goes through both.

   pure subroutine fold_ghosts_2d(ghost, wall, mirror, normal, is_fixed, grid_mass, grid_mom, grid_f)
      !! At each wall, add the ghost node's share to its mirror node. Call before update_grid.
      integer,  intent(in)    :: ghost(:)         !! ghost nodes
      integer,  intent(in)    :: wall(:)          !! the wall node of each
      integer,  intent(in)    :: mirror(:)        !! the mirror node of each
      integer,  intent(in)    :: normal(:)        !! direction through the wall: 1 for left and right, 2 for bottom and top
      logical,  intent(in)    :: is_fixed(:,:)    !! true where the node cannot move in x (row 1) or y (row 2)
      real(wp), intent(inout) :: grid_mass(:)     !! nodal mass
      real(wp), intent(inout) :: grid_mom(:,:)    !! nodal momentum (2, nn)
      real(wp), intent(inout) :: grid_f(:,:)      !! total nodal force (2, nn)

      integer  :: k, d
      real(wp) :: sgn

      do k = 1, size(ghost)
         if (.not. is_fixed(normal(k), wall(k))) cycle

         grid_mass(mirror(k)) = grid_mass(mirror(k)) + grid_mass(ghost(k))
         do d = 1, 2
            sgn = merge(-1.0_wp, 1.0_wp, is_fixed(d, wall(k)))
            grid_mom(d, mirror(k)) = grid_mom(d, mirror(k)) + sgn * grid_mom(d, ghost(k))
            grid_f(d, mirror(k))   = grid_f(d, mirror(k))   + sgn * grid_f(d, ghost(k))
         end do
      end do
   end subroutine fold_ghosts_2d

   pure subroutine mirror_ghosts_2d(ghost, wall, mirror, normal, is_fixed, grid_acc, grid_vel)
      !! At each wall, make the ghost node follow its mirror node. Call after update_grid.
      integer,  intent(in)    :: ghost(:)         !! ghost nodes
      integer,  intent(in)    :: wall(:)          !! the wall node of each
      integer,  intent(in)    :: mirror(:)        !! the mirror node of each
      integer,  intent(in)    :: normal(:)        !! direction through the wall: 1 for left and right, 2 for bottom and top
      logical,  intent(in)    :: is_fixed(:,:)    !! true where the node cannot move in x (row 1) or y (row 2)
      real(wp), intent(inout) :: grid_acc(:,:)    !! nodal acceleration (2, nn)
      real(wp), intent(inout) :: grid_vel(:,:)    !! nodal velocity (2, nn) at the end of the step

      integer  :: k, d
      real(wp) :: sgn

      do k = 1, size(ghost)
         if (.not. is_fixed(normal(k), wall(k))) cycle

         do d = 1, 2
            sgn = merge(-1.0_wp, 1.0_wp, is_fixed(d, wall(k)))
            grid_acc(d, ghost(k)) = sgn * grid_acc(d, mirror(k))
            grid_vel(d, ghost(k)) = sgn * grid_vel(d, mirror(k))
         end do
      end do
   end subroutine mirror_ghosts_2d

end module mod_mpm_grid
