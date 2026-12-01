      
      module apply_bconds_stencil
      contains
      
      subroutine apply_bconds(av,g,bcs)

!     This subroutine applies both the inlet and outlet boundary conditions, as
!     it modifies both the primary and secondary flow variables they must be
!     calculated first

!     Explicitly declare the required variables
      use types
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(inout) :: g(:)
      type(t_bconds), intent(inout) :: bcs

      real, allocatable :: t_stat(:), t(:), v(:), p(:)

      if (av%nn > 1) then
!     Declare the other variables you need here
!     INSERT
      allocate(t_stat(g(bcs%n_in)%nj), t(g(bcs%n_in)%nj), v(g(bcs%n_in)%nj), p(g(bcs%n_in)%nj))
!     END INSERT

!     At the inlet boundary the change in density is driven towards "rostag",
!     which is then used to obtain the other flow properties to match the
!     specified stagnation pressure, temperature and flow angle.

!     To help prevent instabilities forming at the inlet boundary condition the 
!     changes in inlet density are relaxed by a factor "rfin" normally set to 
!     0.25 but it can be reduced further.

!     It is also worth checking if "ro" is greater than "rostag" and limiting 
!     the values to be slightly less than "rostag". This can prevent the solver 
!     crashing during severe transients.
      if(av%nstep == 1) then
          bcs%ro = g(bcs%n_in)%ro(1,:)
      else
          bcs%ro = bcs%rfin * g(bcs%n_in)%ro(1,:) + (1 - bcs%rfin) * bcs%ro
      endif
      bcs%ro = min(bcs%ro,0.9999 * bcs%rostag)

!     Calculate "p(1,:)", "rovx(1,:)", "rovy(1,:)" and "roe(1,:)" from the inlet 
!     "ro(:)", "pstag", "tstag" and "alpha". Also set "vx(1,:)", "vy(1,:)" and 
!     "hstag(1,:)"
!     INSERT
      t = bcs%tstag * (bcs%ro / bcs%rostag)**(av%gam - 1)
      v = (2 * av%cp * (bcs%tstag - t))**0.5
      g(bcs%n_in)%p(1,:) = bcs%ro * av%rgas * t
      g(bcs%n_in)%vx(1,:) = v * cos(bcs%alpha)
      g(bcs%n_in)%vy(1,:) = v * sin(bcs%alpha)
      g(bcs%n_in)%rovx(1,:) = bcs%ro * g(bcs%n_in)%vx(1,:)
      g(bcs%n_in)%rovy(1,:) = bcs%ro * g(bcs%n_in)%vy(1,:)
      g(bcs%n_in)%roe(1,:) = bcs%ro * (av%cv * t + 0.5 * v**2)
      g(bcs%n_in)%hstag(1,:) = av%cp * bcs%tstag
!     END INSERT

!     For the outlet boundary condition set the value of "p(ni,:)" to the
!     specified value of static pressure "p_out" in "bcs"
!     INSERT
      g(bcs%n_out)%p(g(bcs%n_out)%ni,:) = bcs%p_out
!     END INSERT
      else
            
      allocate(t_stat(g(1)%nj), t(g(1)%nj), v(g(1)%nj), p(g(1)%nj))

      if(av%nstep == 1) then
          bcs%ro = g(bcs%n_in)%ro(1,:)
      else
          bcs%ro = bcs%rfin * g(bcs%n_in)%ro(1,:) + (1 - bcs%rfin) * bcs%ro
      endif
      bcs%ro = min(bcs%ro,0.9999 * bcs%rostag)

      t = bcs%tstag * (bcs%ro / bcs%rostag)**(av%gam - 1)
      v = (2 * av%cp * (bcs%tstag - t))**0.5
      g(1)%p(1,:) = bcs%ro * av%rgas * t
      g(1)%vx(1,:) = v * cos(bcs%alpha)
      g(1)%vy(1,:) = v * sin(bcs%alpha)
      g(1)%rovx(1,:) = bcs%ro * g(1)%vx(1,:)
      g(1)%rovy(1,:) = bcs%ro * g(1)%vy(1,:)
      g(1)%roe(1,:) = bcs%ro * (av%cv * t + 0.5 * v**2)
      g(1)%hstag(1,:) = av%cp * bcs%tstag

      g(1)%p(g(1)%ni,:) = bcs%p_out

      end if


      end subroutine apply_bconds

      end module apply_bconds_stencil
