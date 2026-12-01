      module check_conv_stencil
      contains
      
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      
      subroutine check_conv(av,g,d_avg,d_max)

!     This subroutine checks the residuals in all primary flow variables and
!     prints their values, you should not need to change this subroutine

!     Explicitly declare the required variables
      use types
      use routines
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(in) :: g(:)
      real, intent(out) :: d_avg, d_max
      real, allocatable :: dro(:,:), droe(:,:), drovx(:,:), drovy(:,:)
      integer :: n, ni, nj, ijx_max(2), ijy_max(2), ij_max(2), ncells
      real :: dro_max, drovx_max, drovy_max, droe_max, dro_avg, drovx_avg, &
          drovy_avg, droe_avg, flow_ratio
      character(len=100) :: fmt_step

!     write avg. residual values from each block to the arrays below, weight according to nx
      real, dimension(av%nn) :: block_dro_avg, block_droe_avg, block_drovx_avg, block_drovy_avg
      real, dimension(av%nn) :: block_dro_max, block_droe_max, block_drovx_max, block_drovy_max
      real, dimension(av%nn) :: block_dro_ijmax, block_droe_ijmax, block_drovx_ijmax, block_drovy_ijmax
      real, dimension(av%nn) :: block_ncells
      
!     initialise maximum residual values to zero, then update in the loop below
      dro_max = 0; droe_max = 0; drovx_max = 0; drovy_max = 0

!     loop over blocks to find the maximum and average residuals for each primary variable, then store in the arrays above
      do n = 1, av%nn
      !     Allocate arrays
            ni = g(n)%ni; nj = g(n)%nj
            allocate(dro(ni-1,nj-1), droe(ni-1,nj-1), &
                drovx(ni-1,nj-1), drovy(ni-1,nj-1))

      !     Get the number of cells from the size of the residual arrays
            ncells = size(g(n)%dro)
            block_ncells(n) = ncells

      !     Use "abs" to make all residual values positive and store locally
            dro = abs(g(n)%dro); droe = abs(g(n)%droe);
            drovx = abs(g(n)%drovx); drovy = abs(g(n)%drovy);

      !     Calculate the mean changes for each variable
            dro_avg = sum(abs(dro)) / (ncells * av%ro_ref)
            droe_avg = sum(abs(droe)) / (ncells * av%roe_ref)
            drovx_avg = sum(abs(drovx)) / (ncells * av%rov_ref)
            drovy_avg = sum(abs(drovy)) / (ncells * av%rov_ref)

      !     Store the average values in the arrays for each block
            block_dro_avg(n) = dro_avg;
            block_droe_avg(n) = droe_avg
            block_drovx_avg(n) = drovx_avg;
            block_drovy_avg(n) = drovy_avg

      !     Find the maximum value of change for the momenta and the positions
            dro_max = maxval(dro) / av%ro_ref; droe_max = maxval(droe) / av%roe_ref;
            ijx_max = maxloc(drovx); ijy_max = maxloc(drovy);
            drovx_max = drovx(ijx_max(1),ijx_max(2)) / av%rov_ref
            drovy_max = drovy(ijy_max(1),ijy_max(2)) / av%rov_ref

      !     Store the maximum values in the arrays for each block
            block_dro_max(n) = dro_max;
            block_droe_max(n) = droe_max
            block_drovx_max(n) = drovx_max;
            block_drovy_max(n) = drovy_max

            deallocate(dro, droe, drovx, drovy)

      end do

!     Calculate the average values of the residuals across all blocks, weighted by the number of cells in each block
      if (av%nn > 1) then
          dro_avg = sum(block_dro_avg * block_ncells) / sum(block_ncells)
          droe_avg = sum(block_droe_avg * block_ncells) / sum(block_ncells)
          drovx_avg = sum(block_drovx_avg * block_ncells) / sum(block_ncells)
          drovy_avg = sum(block_drovy_avg * block_ncells) / sum(block_ncells)

          dro_max = maxval(block_dro_max)
          droe_max = maxval(block_droe_max)
          drovx_max = maxval(block_drovx_max)
          drovy_max = maxval(block_drovy_max)
      else
          dro_avg = block_dro_avg(1)
          droe_avg = block_droe_avg(1)
          drovx_avg = block_drovx_avg(1)
          drovy_avg = block_drovy_avg(1)

          dro_max = block_dro_max(1)
          droe_max = block_droe_max(1)
          drovx_max = block_drovx_max(1)
          drovy_max = block_drovy_max(1)
      end if

      d_max = max(drovx_max, drovy_max)
      d_avg = max(drovx_avg, drovy_avg)
      write(6,*) '  d_max =', d_max, ', d_avg =', d_avg

!     Write the average and maximum changes in the primary variables to unit 3
!     for convergenge plotting
      write(3,'(i13,8e15.6)') av%nstep, dro_avg, droe_avg, drovx_avg, &
          drovy_avg, dro_max, droe_max, drovx_max, drovy_max

!     Write a short human readable output summary to the screen.
      write(6,*) 'Time step number ', av%nstep
      fmt_step = '(a,e10.3,a,e10.3)'
      write(*,fmt_step) '   d_max =', d_max, ', d_avg =', d_avg
      end subroutine check_conv

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      end module check_conv_stencil