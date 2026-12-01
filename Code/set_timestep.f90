      
      subroutine set_timestep(av,g,bcs)

!     This subroutine sets a local time step for each cell using its average
!     velocity and speed of sound and its minimum length scale

!     Explicitly declare the required variables
      use types
      implicit none
      type(t_appvars), intent(inout) :: av
      type(t_grid), intent(inout) :: g
      type(t_bconds), intent(in) :: bcs
      integer :: i, j, ni, nj
      real :: ro_avg, roe_avg, vx_avg, vy_avg, p_avg
      real :: a_avg, v_avg, mach_avg

      ni = g%ni
      nj = g%nj

      do i = 1, ni-1
          do j = 1, nj-1
              ro_avg = 0.25 * (g%ro(i,j) + g%ro(i+1,j) + &
                               g%ro(i+1,j+1) + g%ro(i,j+1))
              roe_avg = 0.25 * (g%roe(i,j) + g%roe(i+1,j) + &
                                g%roe(i+1,j+1) + g%roe(i,j+1))
              vx_avg = 0.25 * (g%vx(i,j) + g%vx(i+1,j) + &
                               g%vx(i+1,j+1) + g%vx(i,j+1))
              vy_avg = 0.25 * (g%vy(i,j) + g%vy(i+1,j) + &
                               g%vy(i+1,j+1) + g%vy(i,j+1))

              p_avg = (av%gam - 1.0) * (roe_avg - &
                      0.5 * ro_avg * (vx_avg**2 + vy_avg**2))
              a_avg = sqrt(av%gam * p_avg / ro_avg)
              v_avg = sqrt(vx_avg**2 + vy_avg**2)
              mach_avg = v_avg / a_avg

              g%dt_total(i,j) = av%cfl * g%l_min(i,j) / &
                                 (2.0 * a_avg * (1.0 + mach_avg))
          end do
      end do
      
!     Print the calculated timestep and some intermediate values
!     INSERT
      write(6,*) 'Calculated timestep to use'
      write(6,*) '  Minimum local dt_total = ', minval(g%dt_total)
      write(6,*) '  Maximum local dt_total = ', maxval(g%dt_total)
      write(6,*)
!     END INSERT

      end subroutine set_timestep


